"""Fast in-stream HERV-K (HML-2) provirus and LTR5_Hs solo-LTR scanner for new assemblies.

Designed to run directly on newly released haplotype assemblies (such as the 145
net-new HPRC Release 3 Verkko v2.3.2 individuals) while each FASTA is streamed
through node-local ``$TMPDIR``.

Maps canonical ``KCON`` components (``KCON_LTR5_Hs`` + ``KCON_HERVK_int``) onto
the haplotype assembly with ``minimap2 -x asm20``, clusters proviruses and
solo-LTRs (tolerating nested Alu/L1/SVA insertions), maps 3 kb left/right
flanking anchors back to GRCh38 or CHM13v2.0, and classifies every locus into:
  * ``NOVEL_NONREF_HML2_PROVIRUS``      (empty pre-integration site in ref -> provirus in hap)
  * ``SOLO_LTR_HIDING_HML2_PROVIRUS``   (solo LTR5* in ref -> full provirus in hap)
  * ``NOVEL_NONREF_LTR5_HS_SOLO_LTR``   (empty pre-integration site in ref -> solo LTR5_Hs in hap)
  * ``REF_PROVIRUS_REDUCED_TO_SOLO_LTR``(provirus in ref -> solo LTR5_Hs in hap)
  * ``REF_HML2_PROVIRUS_MATCH``         (matches ref HERVK-int provirus)
  * ``REF_LTR5_HS_SOLO_LTR_MATCH``      (matches ref solo LTR5*)
  * ``UNANCHORED_HML2``                 (flanks unmapped / segdup-ambiguous)

Pure Python 3.9+ standard library implementation (+ optional ``minimap2`` subprocess).
"""
from __future__ import annotations

import argparse
import csv
import logging
import statistics
import subprocess
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple, Union

from pan_herv.extraction.assembly_extract import PafHit, parse_paf_lines
from pan_herv.extraction.flank_anchors import FastaReader
from pan_herv.extraction.repeat_mask import RepeatIndex, is_erv_internal, is_ltr_component
from pan_herv.orf.orf_caller import write_fasta
from pan_herv.schema import LocusRecord, atomic_write_tsv, load_locus_catalog

LOG = logging.getLogger(__name__)

HML2_SCAN_COLUMNS: Tuple[str, ...] = (
    "haplotype_id",
    "hit_id",
    "element_type",
    "classification",
    "matched_catalog_id",
    "ref_build",
    "ref_chrom",
    "ref_start",
    "ref_end",
    "ref_span",
    "asm_contig",
    "asm_start",
    "asm_end",
    "asm_span",
    "span_delta",
    "strand",
    "ltr_bp",
    "internal_bp",
    "has_5p_ltr",
    "has_3p_ltr",
    "ref_rmsk_summary",
    "flank_mapq_min",
    "notes",
)


@dataclass(frozen=True)
class AssemblyHML2Hit:
    """One stitched HML-2 provirus or LTR5_Hs solo-LTR located on an assembly contig."""

    hit_id: str
    contig: str
    asm_start: int
    asm_end: int
    strand: str
    element_type: str        # HML2_PROVIRUS | HML2_SOLO_LTR
    ltr_bp: int
    internal_bp: int
    has_5p_ltr: bool
    has_3p_ltr: bool
    n_segments: int

    @property
    def asm_span(self) -> int:
        return max(0, self.asm_end - self.asm_start)


def _merged_span_bp(intervals: Sequence[Tuple[int, int]]) -> int:
    if not intervals:
        return 0
    s_ivs = sorted(intervals)
    cur_s, cur_e = s_ivs[0]
    total = 0
    for s, e in s_ivs[1:]:
        if s <= cur_e:
            if e > cur_e:
                cur_e = e
        else:
            total += max(0, cur_e - cur_s)
            cur_s, cur_e = s, e
    total += max(0, cur_e - cur_s)
    return total


def cluster_kcon_paf_hits(
    paf_hits: Iterable[PafHit],
    *,
    min_ltr_match_bp: int = 350,
    min_int_match_bp: int = 500,
    max_stitch_gap: int = 12000,
    min_provirus_int_bp: int = 800,
    min_solo_ltr_bp: int = 650,
) -> List[AssemblyHML2Hit]:
    """Stitch ``KCON_LTR5_Hs`` + ``KCON_HERVK_int`` PAF hits on assembly contigs."""
    by_contig: Dict[str, List[Tuple[int, int, str, str, int]]] = defaultdict(list)

    for h in paf_hits:
        q_up = h.qname.upper()
        if "LTR5" in q_up or "LTR" in q_up:
            kind = "ltr"
            if h.nmatch < min_ltr_match_bp:
                continue
        elif "INT" in q_up or "KCON" in q_up:
            kind = "int"
            if h.nmatch < min_int_match_bp:
                continue
        else:
            continue
        by_contig[h.ctg].append((h.ts, h.te, h.strand, kind, h.nmatch))

    stitched: List[AssemblyHML2Hit] = []
    idx = 0
    for contig in sorted(by_contig.keys()):
        segs = sorted(by_contig[contig], key=lambda x: (x[0], x[1]))
        clusters: List[List[Tuple[int, int, str, str, int]]] = []
        cur: List[Tuple[int, int, str, str, int]] = []
        cur_end = -1

        for seg in segs:
            s, e, st, kind, nm = seg
            if not cur:
                cur = [seg]
                cur_end = e
            elif s <= cur_end + max_stitch_gap:
                # Only bridge multi-kb gaps if at least one side involves an internal body
                # (prevents fusing two independent nearby solo-LTRs 5 kb apart).
                has_int_cur = any(x[3] == "int" for x in cur)
                if (s - cur_end) > 1200 and not (has_int_cur or kind == "int"):
                    clusters.append(cur)
                    cur = [seg]
                    cur_end = e
                else:
                    cur.append(seg)
                    if e > cur_end:
                        cur_end = e
            else:
                clusters.append(cur)
                cur = [seg]
                cur_end = e
        if cur:
            clusters.append(cur)

        for cl in clusters:
            asm_s = min(x[0] for x in cl)
            asm_e = max(x[1] for x in cl)
            ltr_ivs = [(x[0], x[1]) for x in cl if x[3] == "ltr"]
            int_ivs = [(x[0], x[1]) for x in cl if x[3] == "int"]
            ltr_bp = _merged_span_bp(ltr_ivs)
            int_bp = _merged_span_bp(int_ivs)

            if int_bp >= min_provirus_int_bp:
                etype = "HML2_PROVIRUS"
            elif ltr_bp >= min_solo_ltr_bp:
                etype = "HML2_SOLO_LTR"
            else:
                continue

            # Strand weighted by matched bases
            plus_score = sum(x[4] for x in cl if x[2] == "+")
            minus_score = sum(x[4] for x in cl if x[2] == "-")
            strand = "+" if plus_score >= minus_score else "-"

            has_5p = False
            has_3p = False
            if int_ivs and ltr_ivs:
                int_min = min(s for s, _ in int_ivs)
                int_max = max(e for _, e in int_ivs)
                left_ltr = any(e <= int_min + 300 for _, e in ltr_ivs)
                right_ltr = any(s >= int_max - 300 for s, _ in ltr_ivs)
                has_5p = left_ltr if strand == "+" else right_ltr
                has_3p = right_ltr if strand == "+" else left_ltr

            idx += 1
            stitched.append(
                AssemblyHML2Hit(
                    hit_id=f"HML2_{idx:05d}",
                    contig=contig,
                    asm_start=asm_s,
                    asm_end=asm_e,
                    strand=strand,
                    element_type=etype,
                    ltr_bp=ltr_bp,
                    internal_bp=int_bp,
                    has_5p_ltr=has_5p,
                    has_3p_ltr=has_3p,
                    n_segments=len(cl),
                )
            )
    return stitched


def classify_projected_hml2_hits(
    haplotype_id: str,
    asm_hits: Sequence[AssemblyHML2Hit],
    flank_paf_hits: Iterable[PafHit],
    ref_repeat_index: RepeatIndex,
    *,
    catalog: Sequence[LocusRecord] = (),
    ref_build: str = "GRCh38",
    min_flank_mapq: int = 10,
    max_ref_span: int = 40000,
    ref_slop: int = 400,
) -> List[Dict[str, object]]:
    """Pair mapped left/right assembly flanks on reference coordinates and classify each HML-2."""
    by_hit_side: Dict[str, Dict[str, List[PafHit]]] = defaultdict(lambda: {"L": [], "R": []})
    for h in flank_paf_hits:
        if h.is_secondary or h.mapq < min_flank_mapq:
            continue
        if "|side=" not in h.qname:
            continue
        hid, side = h.qname.rsplit("|side=", 1)
        if side in {"L", "R"}:
            by_hit_side[hid][side].append(h)

    cat_by_chrom: Dict[str, List[LocusRecord]] = defaultdict(list)
    for rec in catalog:
        if rec.subfamily.upper() == "HML-2" or rec.locus_id.startswith("HML-2_") or "LTR5" in rec.ltr_rmsk_names.upper():
            cat_by_chrom[rec.chrom].append(rec)

    rows: List[Dict[str, object]] = []
    for hit in asm_hits:
        sides = by_hit_side.get(hit.hit_id, {"L": [], "R": []})
        best_pair: Optional[Tuple[int, str, int, int, str, int]] = None  # (score, chrom, rs, re, strand, min_mq)
        for hl in sides["L"]:
            for hr in sides["R"]:
                if hl.ctg != hr.ctg or hl.strand != hr.strand:
                    continue
                if hl.strand == "+":
                    rs, re = hl.te, hr.ts
                else:
                    rs, re = hr.te, hl.ts
                if re < rs - 300:
                    continue
                if re < rs:
                    mid = (rs + re) // 2
                    rs, re = mid, mid
                span = re - rs
                if span > max_ref_span:
                    continue
                score = hl.nmatch + hr.nmatch
                min_mq = min(hl.mapq, hr.mapq)
                if best_pair is None or score > best_pair[0]:
                    proj_strand = hit.strand if hl.strand == "+" else ("-" if hit.strand == "+" else "+")
                    best_pair = (score, hl.ctg, rs, re, proj_strand, min_mq)

        if best_pair is None:
            rows.append(
                {
                    "haplotype_id": haplotype_id,
                    "hit_id": hit.hit_id,
                    "element_type": hit.element_type,
                    "classification": "UNANCHORED_HML2",
                    "matched_catalog_id": "",
                    "ref_build": ref_build,
                    "ref_chrom": "",
                    "ref_start": "NA",
                    "ref_end": "NA",
                    "ref_span": "NA",
                    "asm_contig": hit.contig,
                    "asm_start": hit.asm_start,
                    "asm_end": hit.asm_end,
                    "asm_span": hit.asm_span,
                    "span_delta": "NA",
                    "strand": hit.strand,
                    "ltr_bp": hit.ltr_bp,
                    "internal_bp": hit.internal_bp,
                    "has_5p_ltr": str(hit.has_5p_ltr).lower(),
                    "has_3p_ltr": str(hit.has_3p_ltr).lower(),
                    "ref_rmsk_summary": "",
                    "flank_mapq_min": 0,
                    "notes": "flanks_unpaired_or_low_mapq",
                }
            )
            continue

        _, rchr, rs, re, rstrand, min_mq = best_pair
        rspan = re - rs
        sdelta = hit.asm_span - rspan

        # Check reference RepeatMasker overlap for HERVK-int / LTR5*
        ref_hits = ref_repeat_index.overlaps(
            rchr,
            max(0, rs - ref_slop),
            re + ref_slop,
            predicate=lambda r: (
                "HERVK" in r.rep_name.upper()
                or r.rep_name.upper().startswith("LTR5")
            ),
        )
        ref_has_int = any(is_erv_internal(r) or "HERVK-INT" in r.rep_name.upper() for r in ref_hits)
        ref_has_ltr5 = any(r.rep_name.upper().startswith("LTR5") or is_ltr_component(r) for r in ref_hits)
        ref_rmsk_sum = ";".join(sorted({f"{r.rep_name}({r.length}bp)" for r in ref_hits}))

        # Match existing catalog entry if within 500 bp
        matched_cat = ""
        for rec in cat_by_chrom.get(rchr, []):
            if rec.end >= rs - 500 and rec.start <= re + 500:
                matched_cat = rec.locus_id
                break

        if hit.element_type == "HML2_PROVIRUS":
            if not ref_has_int and not ref_has_ltr5 and rspan <= 500:
                cls = "NOVEL_NONREF_HML2_PROVIRUS"
            elif not ref_has_int and ref_has_ltr5 and rspan <= 2500:
                cls = "SOLO_LTR_HIDING_HML2_PROVIRUS"
            elif not ref_has_int and rspan <= 500:
                cls = "NOVEL_NONREF_HML2_PROVIRUS"
            else:
                cls = "REF_HML2_PROVIRUS_MATCH"
        else:
            # HML2_SOLO_LTR in assembly
            if not ref_has_int and not ref_has_ltr5 and rspan <= 500:
                cls = "NOVEL_NONREF_LTR5_HS_SOLO_LTR"
            elif ref_has_int and rspan >= 4000 and hit.asm_span <= 1600:
                cls = "REF_PROVIRUS_REDUCED_TO_SOLO_LTR"
            else:
                cls = "REF_LTR5_HS_SOLO_LTR_MATCH"

        rows.append(
            {
                "haplotype_id": haplotype_id,
                "hit_id": hit.hit_id,
                "element_type": hit.element_type,
                "classification": cls,
                "matched_catalog_id": matched_cat,
                "ref_build": ref_build,
                "ref_chrom": rchr,
                "ref_start": rs,
                "ref_end": re,
                "ref_span": rspan,
                "asm_contig": hit.contig,
                "asm_start": hit.asm_start,
                "asm_end": hit.asm_end,
                "asm_span": hit.asm_span,
                "span_delta": sdelta,
                "strand": rstrand,
                "ltr_bp": hit.ltr_bp,
                "internal_bp": hit.internal_bp,
                "has_5p_ltr": str(hit.has_5p_ltr).lower(),
                "has_3p_ltr": str(hit.has_3p_ltr).lower(),
                "ref_rmsk_summary": ref_rmsk_sum,
                "flank_mapq_min": min_mq,
                "notes": f"segments={hit.n_segments}",
            }
        )

    rows.sort(
        key=lambda r: (
            str(r["classification"]),
            str(r["ref_chrom"]),
            int(r["ref_start"]) if isinstance(r["ref_start"], int) else 10**12,
            str(r["hit_id"]),
        )
    )
    return rows


def run_hml2_assembly_scan(
    *,
    haplotype_id: str,
    asm_fasta: Path | str,
    kcon_query_fasta: Path | str,
    ref_fasta: Path | str,
    ref_rmsk: Path | str,
    out_tsv: Path | str,
    catalog_path: Optional[Path | str] = None,
    ref_build: str = "GRCh38",
    minimap2_exe: str = "minimap2",
    threads: int = 8,
    flank_bp: int = 3000,
) -> List[Dict[str, object]]:
    """Run full minimap2 KCON scan + flank projection + classification on one haplotype."""
    cmd_scan = [
        minimap2_exe,
        "-x", "asm20",
        "-c",
        "-N", "2500",
        "-p", "0.3",
        "--secondary=yes",
        "-t", str(threads),
        str(asm_fasta),
        str(kcon_query_fasta),
    ]
    proc = subprocess.run(cmd_scan, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    kcon_hits = parse_paf_lines(proc.stdout.splitlines())
    asm_hits = cluster_kcon_paf_hits(kcon_hits)
    LOG.info("HML-2 KCON scan on %s found %d stitched elements.", haplotype_id, len(asm_hits))

    flank_records: List[Tuple[str, str]] = []
    with FastaReader(asm_fasta) as reader:
        for hit in asm_hits:
            if not reader.has_chrom(hit.contig):
                continue
            ctg_len = reader.get_length(hit.contig)
            ls = max(0, hit.asm_start - flank_bp)
            le = hit.asm_start
            rs = hit.asm_end
            re = min(ctg_len, hit.asm_end + flank_bp)
            if le - ls >= 500:
                flank_records.append((f"{hit.hit_id}|side=L", reader.fetch(hit.contig, ls, le)))
            if re - rs >= 500:
                flank_records.append((f"{hit.hit_id}|side=R", reader.fetch(hit.contig, rs, re)))

    flank_paf_hits: List[PafHit] = []
    if flank_records:
        with tempfile.TemporaryDirectory(prefix="pan_herv_hml2scan_") as tmp:
            flank_fa = Path(tmp) / "flanks.fa"
            write_fasta(flank_fa, flank_records)
            cmd_ref = [
                minimap2_exe,
                "-x", "asm5",
                "--secondary=no",
                "-t", str(threads),
                str(ref_fasta),
                str(flank_fa),
            ]
            proc2 = subprocess.run(cmd_ref, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            flank_paf_hits = parse_paf_lines(proc2.stdout.splitlines())

    ref_idx = RepeatIndex.from_file(ref_rmsk)
    catalog = load_locus_catalog(catalog_path) if catalog_path else []
    rows = classify_projected_hml2_hits(
        haplotype_id,
        asm_hits,
        flank_paf_hits,
        ref_idx,
        catalog=catalog,
        ref_build=ref_build,
    )
    atomic_write_tsv(out_tsv, rows, HML2_SCAN_COLUMNS)
    return rows


HML2_AGG_SUMMARY_COLUMNS: Tuple[str, ...] = (
    "cluster_id",
    "classification",
    "element_type",
    "ref_build",
    "ref_chrom",
    "ref_start_min",
    "ref_end_max",
    "matched_catalog_id",
    "n_haplotypes",
    "n_unique_donors",
    "median_asm_span",
    "median_span_delta",
    "median_ltr_bp",
    "median_internal_bp",
    "n_with_both_ltrs",
    "ref_rmsk_summary",
    "sample_preview",
)


def aggregate_hml2_scan_dir(
    scan_dir: Path | str,
    *,
    out_all_tsv: Path | str,
    out_summary_tsv: Path | str,
    cluster_gap_bp: int = 500,
) -> Dict[str, int]:
    """Aggregate per-haplotype ``hml2_scan.tsv`` files and cluster projected loci."""
    in_root = Path(scan_dir)
    scan_files = sorted(in_root.glob("*.hml2_scan.tsv"))
    all_rows: List[Dict[str, object]] = []
    for fp in scan_files:
        if fp.stat().st_size == 0:
            continue
        with fp.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                all_rows.append(dict(row))

    atomic_write_tsv(out_all_tsv, all_rows, HML2_SCAN_COLUMNS)

    # Cluster anchored hits by (classification, ref_build, ref_chrom) within cluster_gap_bp
    grouped: Dict[Tuple[str, str, str], List[Dict[str, object]]] = defaultdict(list)
    for row in all_rows:
        rchr = str(row.get("ref_chrom", "")).strip()
        rs_raw = str(row.get("ref_start", "")).strip()
        if not rchr or not rs_raw or rs_raw == "NA":
            continue
        grouped[(str(row.get("classification", "")), str(row.get("ref_build", "")), rchr)].append(row)

    summary_rows: List[Dict[str, object]] = []
    cidx = 0
    for (cls, rbuild, rchr), items in sorted(grouped.items()):
        items.sort(key=lambda r: (int(r["ref_start"]), int(r["ref_end"])))
        clusters: List[List[Dict[str, object]]] = []
        cur: List[Dict[str, object]] = []
        cur_end = -1
        for it in items:
            s = int(it["ref_start"])
            e = int(it["ref_end"])
            if not cur:
                cur = [it]
                cur_end = e
            elif s <= cur_end + cluster_gap_bp:
                cur.append(it)
                if e > cur_end:
                    cur_end = e
            else:
                clusters.append(cur)
                cur = [it]
                cur_end = e
        if cur:
            clusters.append(cur)

        for cl in clusters:
            cidx += 1
            haps = sorted({str(r["haplotype_id"]) for r in cl})
            donors = sorted({h.split("#", 1)[0] for h in haps})
            cat_ids = sorted({str(r.get("matched_catalog_id", "")).strip() for r in cl if str(r.get("matched_catalog_id", "")).strip()})
            rmsk_vals = sorted({str(r.get("ref_rmsk_summary", "")).strip() for r in cl if str(r.get("ref_rmsk_summary", "")).strip()})
            etype_top = Counter(str(r.get("element_type", "")) for r in cl).most_common(1)[0][0]
            asm_spans = [int(r["asm_span"]) for r in cl if str(r.get("asm_span", "")).lstrip("-").isdigit()]
            deltas = [int(r["span_delta"]) for r in cl if str(r.get("span_delta", "")).lstrip("-").isdigit()]
            ltrs = [int(r["ltr_bp"]) for r in cl if str(r.get("ltr_bp", "")).lstrip("-").isdigit()]
            ints = [int(r["internal_bp"]) for r in cl if str(r.get("internal_bp", "")).lstrip("-").isdigit()]
            both_ltr = sum(
                1 for r in cl
                if str(r.get("has_5p_ltr", "")).lower() == "true"
                and str(r.get("has_3p_ltr", "")).lower() == "true"
            )
            summary_rows.append({
                "cluster_id": f"HML2_SCAN_{cidx:05d}",
                "classification": cls,
                "element_type": etype_top,
                "ref_build": rbuild,
                "ref_chrom": rchr,
                "ref_start_min": min(int(r["ref_start"]) for r in cl),
                "ref_end_max": max(int(r["ref_end"]) for r in cl),
                "matched_catalog_id": ";".join(cat_ids),
                "n_haplotypes": len(haps),
                "n_unique_donors": len(donors),
                "median_asm_span": int(statistics.median(asm_spans)) if asm_spans else 0,
                "median_span_delta": int(statistics.median(deltas)) if deltas else 0,
                "median_ltr_bp": int(statistics.median(ltrs)) if ltrs else 0,
                "median_internal_bp": int(statistics.median(ints)) if ints else 0,
                "n_with_both_ltrs": both_ltr,
                "ref_rmsk_summary": ";".join(rmsk_vals[:3]),
                "sample_preview": ",".join(haps[:8]) + (f",+{len(haps)-8}" if len(haps) > 8 else ""),
            })

    summary_rows.sort(key=lambda r: (str(r["classification"]), -int(r["n_haplotypes"]), str(r["ref_chrom"]), int(r["ref_start_min"])))
    atomic_write_tsv(out_summary_tsv, summary_rows, HML2_AGG_SUMMARY_COLUMNS)
    return {
        "scan_files": len(scan_files),
        "total_hits": len(all_rows),
        "clustered_loci": len(summary_rows),
    }


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Fast in-stream HML-2 provirus & LTR5_Hs solo-LTR discovery scanner (or aggregator)."
    )
    p.add_argument("--aggregate-dir", default="", help="If set, aggregate *.hml2_scan.tsv in this dir instead of scanning one assembly.")
    p.add_argument("--out-all-tsv", default="", help="Output merged hits TSV when --aggregate-dir is set.")
    p.add_argument("--out-summary-tsv", default="", help="Output clustered loci summary TSV when --aggregate-dir is set.")
    p.add_argument("--haplotype-id", default="")
    p.add_argument("--asm", default="", help="Haplotype assembly FASTA (with .fai).")
    p.add_argument("--kcon-query", default="", help="2-record FASTA with KCON_LTR5_Hs and KCON_HERVK_int.")
    p.add_argument("--ref", default="", help="Reference FASTA or minimap2 .mmi index (GRCh38 or CHM13).")
    p.add_argument("--ref-rmsk", default="", help="Reference RepeatMasker file.")
    p.add_argument("--catalog", default=None, help="Optional existing loci_catalog.tsv.")
    p.add_argument("--ref-build", default="GRCh38")
    p.add_argument("--minimap2", default="minimap2")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--flank-bp", type=int, default=3000)
    p.add_argument("--out-tsv", default="")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _build_arg_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
    if args.aggregate_dir:
        if not args.out_all_tsv or not args.out_summary_tsv:
            raise SystemExit("--aggregate-dir requires --out-all-tsv and --out-summary-tsv")
        stats = aggregate_hml2_scan_dir(
            args.aggregate_dir,
            out_all_tsv=args.out_all_tsv,
            out_summary_tsv=args.out_summary_tsv,
        )
        print(
            f"Aggregated {stats['scan_files']} HML-2 scans: {stats['total_hits']} total hits -> "
            f"{stats['clustered_loci']} clustered loci ({args.out_summary_tsv})"
        )
        return 0
    for req_name in ("haplotype_id", "asm", "kcon_query", "ref", "ref_rmsk", "out_tsv"):
        if not getattr(args, req_name):
            raise SystemExit(f"Missing required argument --{req_name.replace('_', '-')}")
    rows = run_hml2_assembly_scan(
        haplotype_id=args.haplotype_id,
        asm_fasta=args.asm,
        kcon_query_fasta=args.kcon_query,
        ref_fasta=args.ref,
        ref_rmsk=args.ref_rmsk,
        out_tsv=args.out_tsv,
        catalog_path=args.catalog,
        ref_build=args.ref_build,
        minimap2_exe=args.minimap2,
        threads=args.threads,
        flank_bp=args.flank_bp,
    )
    counts = dict(sorted(Counter(r["classification"] for r in rows).items()))
    print(f"HML-2 scan for {args.haplotype_id}: {len(rows)} hits -> {args.out_tsv} | {counts}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
