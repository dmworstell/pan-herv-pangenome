"""Assembly-first batched flank-anchored locus extractor.

Maps a single prebuilt multi-FASTA of flank anchors (across configurable flank
tiers) ONCE per haplotype assembly via ``minimap2 -x asm20 --secondary=yes -N 5``
(or ingests a precomputed PAF for offline / test execution), resolves every
locus from narrowest to widest flank tier with optional positional priors for
segmental duplications (e.g. ERVV-1/2, AMY1/HERV-E, PNMA6 on Xq28), applies
fail-closed ``Insertion_Absent`` vs ``Technical_Error`` semantics from
``pan_herv.schema``, extracts orientation-normalized padded sequences, and
writes an atomic manifest TSV matching ``EXTRACTION_MANIFEST_COLUMNS``.
"""
from __future__ import annotations

import argparse
import logging
import os
import re
import subprocess
import tempfile
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple, Union

from pan_herv.extraction.flank_anchors import (
    FastaReader,
    _atomic_write_fasta,
    make_anchor_name,
    revcomp,
)
from pan_herv.extraction.repeat_mask import open_text_maybe_gzip
from pan_herv.schema import (
    BIOLOGICAL_ABSENCE,
    EXTRACTION_MANIFEST_COLUMNS,
    TECHNICAL_ERROR,
    atomic_write_tsv,
    read_tsv,
)

LOG = logging.getLogger(__name__)

_CIGAR_TOKEN_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_SAFE_FILENAME_RE = re.compile(r"[^A-Za-z0-9._-]+")


@dataclass(frozen=True)
class PafHit:
    """Single parsed PAF alignment record."""

    qname: str
    qlen: int
    qs: int
    qe: int
    strand: str
    ctg: str
    tlen: int
    ts: int
    te: int
    nmatch: int
    blen: int
    mapq: int
    tags: Dict[str, str] = field(default_factory=dict)

    @property
    def is_secondary(self) -> bool:
        return self.tags.get("tp") == "S"

    @property
    def cigar(self) -> str:
        return self.tags.get("cg", "")


@dataclass(frozen=True)
class PositionalPrior:
    """Approximate assembly contig coordinate prior (e.g. from global BAM/PAF)."""

    locus_id: str
    expect_pos: int
    contig: str = ""
    expect_tol: int = 40000


@dataclass(frozen=True)
class AnchorTierMeta:
    """Metadata for one locus at one flank tier (from flank_anchors.py TSV)."""

    locus_id: str
    flank_tier: int
    a5_start: int
    a5_end: int
    a3_start: int
    a3_end: int
    ref_gap: int
    chrom: str
    ref_build: str
    expected_strand: str
    a5_name: str
    a3_name: str
    locus_start: Optional[int] = None
    locus_end: Optional[int] = None
    ref_state: str = ""
    anchor_status: str = "OK"

    def inner_overhead(self, default_inner: int = 500) -> int:
        """Return total reference bp between anchor inner edges and element bounds."""
        if self.locus_start is not None and self.locus_end is not None:
            return max(0, (self.locus_start - self.a5_end) + (self.a3_start - self.locus_end))
        return max(0, 2 * default_inner)


@dataclass(frozen=True)
class PairSelection:
    """Resolved 5'/3' anchor pair on a single assembly contig."""

    h5: PafHit
    h3: PafHit
    contig: str
    lo: int
    hi: int
    strand: str
    span: int
    span_delta: int
    used_prior: bool


def _sanitize_filename(text: str) -> str:
    return _SAFE_FILENAME_RE.sub("_", text.strip()) or "item"


def parse_paf_lines(lines: Iterable[str]) -> List[PafHit]:
    """Parse PAF lines into a list of ``PafHit`` records."""
    hits: List[PafHit] = []
    for raw in lines:
        line = raw.rstrip("\r\n")
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 12:
            continue
        tags: Dict[str, str] = {}
        for tok in cols[12:]:
            parts = tok.split(":", 2)
            if len(parts) == 3:
                tags[parts[0]] = parts[2]
        hits.append(
            PafHit(
                qname=cols[0],
                qlen=int(cols[1]),
                qs=int(cols[2]),
                qe=int(cols[3]),
                strand=cols[4],
                ctg=cols[5],
                tlen=int(cols[6]),
                ts=int(cols[7]),
                te=int(cols[8]),
                nmatch=int(cols[9]),
                blen=int(cols[10]),
                mapq=int(cols[11]),
                tags=tags,
            )
        )
    return hits


def parse_paf(path: Path | str) -> Dict[str, List[PafHit]]:
    """Parse a PAF or PAF.gz file into ``{qname: [PafHit, ...]}``."""
    grouped: Dict[str, List[PafHit]] = defaultdict(list)
    with open_text_maybe_gzip(path) as handle:
        for hit in parse_paf_lines(handle):
            grouped[hit.qname].append(hit)
    return dict(grouped)


def run_minimap2_batch(
    anchor_fa: Path | str,
    asm_target: Path | str,
    *,
    minimap2: str = "minimap2",
    threads: int = 4,
    secondary_n: int = 5,
    save_paf: Optional[Path | str] = None,
) -> Dict[str, List[PafHit]]:
    """Map the entire batched anchor multi-FASTA once against one haplotype assembly."""
    cmd = [
        minimap2,
        "-x",
        "asm20",
        "-t",
        str(int(threads)),
        "--secondary=yes",
        "-N",
        str(int(secondary_n)),
        str(asm_target),
        str(anchor_fa),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        stderr_snip = (proc.stderr or "").strip()[:500]
        raise RuntimeError(f"minimap2 failed (exit {proc.returncode}): {stderr_snip}")

    if save_paf is not None:
        out_paf = Path(save_paf)
        out_paf.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp_name = tempfile.mkstemp(
            prefix=f".{out_paf.name}.",
            suffix=".tmp",
            dir=str(out_paf.parent),
        )
        try:
            with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(proc.stdout)
                fh.flush()
                os.fsync(fh.fileno())
            os.replace(tmp_name, out_paf)
        except BaseException:
            try:
                os.unlink(tmp_name)
            except OSError:
                pass
            raise

    grouped: Dict[str, List[PafHit]] = defaultdict(list)
    for hit in parse_paf_lines(proc.stdout.splitlines()):
        grouped[hit.qname].append(hit)
    return dict(grouped)


def load_anchor_metadata(path: Path | str) -> Dict[str, List[AnchorTierMeta]]:
    """Load anchor metadata TSV grouped by ``locus_id`` sorted narrowest -> widest flank tier."""
    by_locus: Dict[str, List[AnchorTierMeta]] = defaultdict(list)
    for row in read_tsv(path):
        locus_id = row["locus_id"]
        tier = int(row["flank_tier"])
        a5_name = row.get("a5_name") or make_anchor_name(locus_id, tier, "5p")
        a3_name = row.get("a3_name") or make_anchor_name(locus_id, tier, "3p")
        locus_start = int(row["locus_start"]) if row.get("locus_start", "") != "" else None
        locus_end = int(row["locus_end"]) if row.get("locus_end", "") != "" else None
        meta = AnchorTierMeta(
            locus_id=locus_id,
            flank_tier=tier,
            a5_start=int(row["a5_start"]),
            a5_end=int(row["a5_end"]),
            a3_start=int(row["a3_start"]),
            a3_end=int(row["a3_end"]),
            ref_gap=int(row["ref_gap"]),
            chrom=row["chrom"],
            ref_build=row.get("ref_build", "GRCh38") or "GRCh38",
            expected_strand=row.get("expected_strand", "+") or "+",
            a5_name=a5_name,
            a3_name=a3_name,
            locus_start=locus_start,
            locus_end=locus_end,
            ref_state=row.get("ref_state", ""),
            anchor_status=row.get("anchor_status", "OK") or "OK",
        )
        by_locus[locus_id].append(meta)

    for locus_id in by_locus:
        by_locus[locus_id].sort(key=lambda m: m.flank_tier)
    return dict(by_locus)


def load_positional_priors(
    path: Path | str,
    *,
    id_full: Optional[str] = None,
    sample_id: Optional[str] = None,
    haplotype: Optional[str] = None,
    default_tol: int = 40000,
) -> Dict[str, PositionalPrior]:
    """Load per-locus positional priors from TSV (columns: locus_id, expect_pos, [contig, expect_tol, id_full])."""
    priors: Dict[str, PositionalPrior] = {}
    for row in read_tsv(path):
        row_id_full = row.get("id_full", "").strip()
        row_sample = row.get("sample_id", "").strip()
        row_hap = row.get("haplotype", "").strip()
        if id_full and row_id_full and row_id_full != id_full:
            continue
        if sample_id and row_sample and row_sample != sample_id:
            continue
        if haplotype and row_hap and row_hap != haplotype:
            continue

        locus_id = row["locus_id"].strip()
        expect_pos_raw = row.get("expect_pos", "").strip()
        if not locus_id or not expect_pos_raw:
            continue
        expect_pos = int(expect_pos_raw)
        if expect_pos < 0:
            continue
        contig = (row.get("contig") or row.get("ctg") or "").strip()
        tol_raw = row.get("expect_tol", "").strip()
        tol = int(tol_raw) if tol_raw else default_tol
        priors[locus_id] = PositionalPrior(
            locus_id=locus_id,
            expect_pos=expect_pos,
            contig=contig,
            expect_tol=tol,
        )
    return priors


def _project_ref_point_to_contig(hit: PafHit, ref_pos: int) -> int:
    """Project a reference target coordinate onto a query assembly contig coordinate."""
    if hit.cigar:
        t = hit.ts
        q = hit.qs if hit.strand == "+" else hit.qe
        for length_s, op in _CIGAR_TOKEN_RE.findall(hit.cigar):
            length = int(length_s)
            if op in {"M", "=", "X"}:
                if t <= ref_pos <= t + length:
                    delta = ref_pos - t
                    return (q + delta) if hit.strand == "+" else (q - delta)
                t += length
                q = (q + length) if hit.strand == "+" else (q - length)
            elif op in {"D", "N"}:
                if t <= ref_pos <= t + length:
                    return q
                t += length
            elif op == "I":
                q = (q + length) if hit.strand == "+" else (q - length)
        return q

    t_span = max(1, hit.te - hit.ts)
    frac = max(0.0, min(1.0, (ref_pos - hit.ts) / float(t_span)))
    q_span = hit.qe - hit.qs
    if hit.strand == "+":
        return int(round(hit.qs + frac * q_span))
    return int(round(hit.qe - frac * q_span))


def derive_priors_from_global_paf(
    global_paf: Path | str,
    anchor_meta: Dict[str, List[AnchorTierMeta]],
    *,
    expect_tol: int = 40000,
    min_mapq: int = 0,
) -> Dict[str, PositionalPrior]:
    """Derive per-locus contig positional priors from a global assembly-to-reference PAF.

    Expects ``query = assembly contig`` and ``target = reference chromosome``.
    """
    by_chrom: Dict[str, List[PafHit]] = defaultdict(list)
    with open_text_maybe_gzip(global_paf) as handle:
        for hit in parse_paf_lines(handle):
            if hit.mapq < min_mapq:
                continue
            by_chrom[hit.ctg].append(hit)

    priors: Dict[str, PositionalPrior] = {}
    for locus_id, tiers in anchor_meta.items():
        if not tiers:
            continue
        meta = tiers[0]
        hits = by_chrom.get(meta.chrom, [])
        if not hits:
            continue
        mid = (
            (meta.locus_start + meta.locus_end) // 2
            if meta.locus_start is not None and meta.locus_end is not None
            else (meta.a5_end + meta.a3_start) // 2
        )
        covering = [h for h in hits if h.ts <= mid <= h.te]
        if not covering:
            continue
        covering.sort(key=lambda h: (not h.is_secondary, h.mapq, h.blen), reverse=True)
        best = covering[0]
        est_pos = _project_ref_point_to_contig(best, mid)
        priors[locus_id] = PositionalPrior(
            locus_id=locus_id,
            expect_pos=max(0, est_pos),
            contig=best.qname,
            expect_tol=expect_tol,
        )
    return priors


def anchor_inner_in_asm(hit: PafHit, which: str) -> int:
    """Assembly coordinate of the anchor edge facing the element ('5p' or '3p').

    Anchor sequences are extracted 5'->3' along the reference. On a '+' strand
    mapping the inner edge of the 5' anchor is ``te`` and of the 3' anchor is
    ``ts``; on a '-' strand mapping their roles reverse.
    """
    if which == "5p":
        return hit.te if hit.strand == "+" else hit.ts
    if which == "3p":
        return hit.ts if hit.strand == "+" else hit.te
    raise ValueError(f"which must be '5p' or '3p', got {which!r}")


def best_unique(
    hits: Sequence[PafHit],
    *,
    min_mapq: int = 20,
    min_frac: float = 0.5,
    expect_pos: Optional[int] = None,
    expect_tol: int = 40000,
    expect_contig: Optional[str] = None,
) -> Tuple[Optional[PafHit], str]:
    """Select the single best anchor hit globally or within a positional prior window."""
    if not hits:
        return (None, "no_hit")
    ranked = sorted(hits, key=lambda h: (-h.nmatch, -h.mapq))
    if expect_pos is not None:
        near = [
            h
            for h in ranked
            if (not expect_contig or h.ctg == expect_contig)
            and abs(((h.ts + h.te) // 2) - expect_pos) <= expect_tol
        ]
        if not near:
            return (None, "none_near_expect")
        top = near[0]
        if top.qlen <= 0 or top.nmatch < min_frac * top.qlen:
            return (None, f"low_cov({top.nmatch}/{top.qlen})")
        return (top, "ok_localized")

    top = ranked[0]
    if top.mapq < min_mapq:
        return (None, f"low_mapq({top.mapq})")
    if top.qlen <= 0 or top.nmatch < min_frac * top.qlen:
        return (None, f"low_cov({top.nmatch}/{top.qlen})")
    if len(ranked) > 1 and ranked[1].nmatch > 0.66 * top.nmatch:
        return (None, "ambiguous(2nd_hit_close)")
    return (top, "ok")


def select_pair(
    h5s: Sequence[PafHit],
    h3s: Sequence[PafHit],
    ref_gap: int,
    *,
    expect_pos: Optional[int] = None,
    expect_tol: int = 40000,
    expect_contig: Optional[str] = None,
    min_ins: int = -12000,
    max_ins: int = 40000,
    min_frac: float = 0.5,
    min_mapq: int = 20,
    max_span: int = 80000,
    max_inner_overlap: int = 250,
) -> Optional[PairSelection]:
    """Joint 5'/3' anchor-pair selection handling unique loci and segmental duplications.

    Enforces same-contig, same-strand, consistent 5'->3' orientation order, and
    bounded span/insertion delta.
      * When ``expect_pos`` is provided (positional prior from global alignment),
        MAPQ is not required so identical segdup paralogs (mapq=0) are cleanly
        disambiguated by proximity to ``expect_pos`` and tightest ``|span_delta|``.
      * When ``expect_pos`` is None, fails closed on ambiguous segdup pairs
        (requiring confident mapping quality and no equally strong competing pair)
        so the caller can advance to a wider flank tier or emit Technical_Error.
    """
    good5 = [
        h
        for h in h5s
        if h.qlen > 0
        and h.nmatch >= min_frac * h.qlen
        and (not expect_contig or h.ctg == expect_contig)
    ]
    good3 = [
        h
        for h in h3s
        if h.qlen > 0
        and h.nmatch >= min_frac * h.qlen
        and (not expect_contig or h.ctg == expect_contig)
    ]
    if not good5 or not good3:
        return None

    # Allow complete deletion / empty pre-integration site even for >12kb reference elements,
    # and allow reference loci whose own ref_gap already exceeds default max_span (e.g. >80 kb host genes).
    eff_min_ins = min(min_ins, -max(0, ref_gap))
    eff_max_span = max(max_span, max(0, ref_gap) + max(0, max_ins))

    candidates: List[Tuple[int, int, int, PairSelection]] = []
    for h5 in good5:
        for h3 in good3:
            if h5.ctg != h3.ctg or h5.strand != h3.strand:
                continue
            p5 = anchor_inner_in_asm(h5, "5p")
            p3 = anchor_inner_in_asm(h3, "3p")
            signed_span = (p3 - p5) if h5.strand == "+" else (p5 - p3)
            if signed_span < -max_inner_overlap:
                continue
            if signed_span < 0:
                mid_overlap = (p5 + p3) // 2
                lo, hi = mid_overlap, mid_overlap
            else:
                lo, hi = (p5, p3) if h5.strand == "+" else (p3, p5)

            span = hi - lo
            if span > eff_max_span:
                continue
            ins = span - ref_gap
            if ins < eff_min_ins or ins > max_ins:
                continue

            mid = (lo + hi) // 2
            prox = abs(mid - expect_pos) if expect_pos is not None else 0
            if expect_pos is not None and prox > expect_tol:
                continue

            sel = PairSelection(
                h5=h5,
                h3=h3,
                contig=h5.ctg,
                lo=lo,
                hi=hi,
                strand=h5.strand,
                span=span,
                span_delta=ins,
                used_prior=(expect_pos is not None),
            )
            candidates.append((prox, abs(ins), h5.nmatch + h3.nmatch, sel))

    if not candidates:
        return None

    if expect_pos is not None:
        candidates.sort(key=lambda item: (item[0], item[1], -item[2]))
        return candidates[0][3]

    # Global (no prior): fail closed on ambiguous multi-copy segdup pairs.
    confident = [
        item
        for item in candidates
        if max(item[3].h5.mapq, item[3].h3.mapq) >= min_mapq
    ]
    if not confident:
        return None

    confident.sort(
        key=lambda item: (
            0 if min(item[3].h5.mapq, item[3].h3.mapq) >= min_mapq else 1,
            -item[2],
            item[1],
        )
    )
    best_item = confident[0]
    best_sel = best_item[3]
    best_mid = (best_sel.lo + best_sel.hi) // 2

    # Check whether an alternative distant pair is comparably strong (segdup ambiguity).
    for runner in confident[1:]:
        r_sel = runner[3]
        r_mid = (r_sel.lo + r_sel.hi) // 2
        if r_sel.contig == best_sel.contig and abs(r_mid - best_mid) <= 1000:
            continue
        best_both_hq = min(best_sel.h5.mapq, best_sel.h3.mapq) >= min_mapq
        runner_both_hq = min(r_sel.h5.mapq, r_sel.h3.mapq) >= min_mapq
        if best_both_hq and not runner_both_hq:
            continue
        if runner[2] > 0.66 * best_item[2]:
            return None

    return best_sel


def _diagnose_failure(
    h5s: Sequence[PafHit],
    h3s: Sequence[PafHit],
    *,
    min_frac: float = 0.5,
    max_span: int = 80000,
) -> Tuple[str, str]:
    """Classify a failed locus extraction into a canonical schema TECHNICAL_ERROR_FLAGS code."""
    g5 = [h for h in h5s if h.qlen > 0 and h.nmatch >= min_frac * h.qlen]
    g3 = [h for h in h3s if h.qlen > 0 and h.nmatch >= min_frac * h.qlen]
    if not g5 and not g3:
        return ("FAIL_both_anchors", f"5p_hits={len(h5s)};3p_hits={len(h3s)}")
    if not g5 or not g3:
        missing = "5p" if not g5 else "3p"
        return ("FAIL_one_anchor", f"missing_{missing}(5p={len(g5)},3p={len(g3)})")

    same_ctg_pairs = [(a, b) for a in g5 for b in g3 if a.ctg == b.ctg]
    if not same_ctg_pairs:
        return ("FAIL_split_contigs", f"5p={g5[0].ctg};3p={g3[0].ctg}")

    same_strand_pairs = [(a, b) for a, b in same_ctg_pairs if a.strand == b.strand]
    if not same_strand_pairs:
        return ("FAIL_strand_mismatch", f"contig={same_ctg_pairs[0][0].ctg}")

    spans = []
    for a, b in same_strand_pairs:
        p5 = anchor_inner_in_asm(a, "5p")
        p3 = anchor_inner_in_asm(b, "3p")
        spans.append(abs(p3 - p5))
    if spans and min(spans) > max_span:
        return ("FAIL_span_too_big", f"min_span={min(spans)}")

    return ("FAIL_no_pair", f"5p={len(g5)};3p={len(g3)};ambiguous_or_out_of_bounds")


def extract_assembly_batch(
    anchor_meta_path: Union[Path, str, Dict[str, List[AnchorTierMeta]]],
    paf_hits: Union[Path, str, Dict[str, List[PafHit]]],
    *,
    sample_id: str,
    haplotype: str,
    out_manifest: Path | str,
    asm_fasta: Optional[Union[Path, str, FastaReader]] = None,
    slices_dir: Optional[Path | str] = None,
    slices_fasta: Optional[Path | str] = None,
    priors: Optional[Dict[str, PositionalPrior]] = None,
    pad: int = 1500,
    min_mapq: int = 20,
    min_frac: float = 0.5,
    min_ins: int = -12000,
    max_ins: int = 40000,
    max_span: int = 80000,
    default_inner_buffer: int = 500,
    absent_max_element_bp: int = 100,
    orient_mode: str = "element",
    write_empty_slices: bool = True,
    use_pysam: bool = True,
) -> List[Dict[str, object]]:
    """Resolve all loci from batched PAF hits, extract FASTA slices, and write manifest TSV.

    Parameters
    ----------
    orient_mode:
        ``"element"`` normalizes extracted sequences into the element's 5'->3'
        sense strand using ``expected_strand`` and the assembly alignment strand.
        ``"ref"`` normalizes extracted sequences to reference ``+`` orientation.
    """
    if orient_mode not in {"element", "ref"}:
        raise ValueError(f"orient_mode must be 'element' or 'ref', got {orient_mode!r}")

    meta_by_locus = (
        load_anchor_metadata(anchor_meta_path)
        if isinstance(anchor_meta_path, (Path, str))
        else anchor_meta_path
    )
    hits_by_qname = (
        parse_paf(paf_hits)
        if isinstance(paf_hits, (Path, str))
        else paf_hits
    )
    priors = priors or {}
    id_full = f"{sample_id}#{haplotype}"

    own_reader = asm_fasta is not None and not isinstance(asm_fasta, FastaReader)
    asm_reader: Optional[FastaReader] = (
        FastaReader(asm_fasta, use_pysam=use_pysam)
        if own_reader and asm_fasta is not None
        else (asm_fasta if isinstance(asm_fasta, FastaReader) else None)
    )
    slices_path = Path(slices_dir) if slices_dir is not None else None
    if slices_path is not None:
        slices_path.mkdir(parents=True, exist_ok=True)
    slices_multi_path = Path(slices_fasta) if slices_fasta is not None else None
    multi_fasta_records: List[Tuple[str, str]] = []

    manifest_rows: List[Dict[str, object]] = []

    try:
        for locus_id, tiers in meta_by_locus.items():
            if not tiers:
                continue
            first_meta = tiers[0]

            if first_meta.anchor_status == "FAIL_chrom_not_in_ref":
                manifest_rows.append(
                    {
                        "locus_id": locus_id,
                        "sample_id": sample_id,
                        "haplotype": haplotype,
                        "id_full": id_full,
                        "ref_build": first_meta.ref_build,
                        "extraction_status": TECHNICAL_ERROR,
                        "status_detail": "FAIL_chrom_not_in_ref",
                        "contig": "",
                        "qstart": 0,
                        "qend": 0,
                        "inner_lo": 0,
                        "inner_hi": 0,
                        "strand": ".",
                        "ref_gap": first_meta.ref_gap,
                        "extracted_span": 0,
                        "span_delta": 0,
                        "anchor_flank_bp": 0,
                        "used_bam_prior": "false",
                        "fasta_path": "",
                        "seq_header": "",
                    }
                )
                continue

            prior = priors.get(locus_id)
            resolved_pair: Optional[PairSelection] = None
            resolved_meta: Optional[AnchorTierMeta] = None
            last_h5s: List[PafHit] = []
            last_h3s: List[PafHit] = []

            for meta in tiers:
                h5s = hits_by_qname.get(meta.a5_name, [])
                h3s = hits_by_qname.get(meta.a3_name, [])
                last_h5s, last_h3s = h5s, h3s
                eff_max_span = max(max_span, meta.ref_gap + max_ins)
                pair = select_pair(
                    h5s,
                    h3s,
                    meta.ref_gap,
                    expect_pos=prior.expect_pos if prior else None,
                    expect_tol=prior.expect_tol if prior else 40000,
                    expect_contig=(prior.contig or None) if prior else None,
                    min_ins=min_ins,
                    max_ins=max_ins,
                    min_frac=min_frac,
                    min_mapq=min_mapq,
                    max_span=eff_max_span,
                )
                if pair is not None:
                    resolved_pair = pair
                    resolved_meta = meta
                    break

            if resolved_pair is None or resolved_meta is None:
                eff_diag_max_span = max(max_span, first_meta.ref_gap + max_ins)
                fail_code, fail_info = _diagnose_failure(
                    last_h5s, last_h3s, min_frac=min_frac, max_span=eff_diag_max_span
                )
                manifest_rows.append(
                    {
                        "locus_id": locus_id,
                        "sample_id": sample_id,
                        "haplotype": haplotype,
                        "id_full": id_full,
                        "ref_build": first_meta.ref_build,
                        "extraction_status": TECHNICAL_ERROR,
                        "status_detail": fail_code,
                        "contig": "",
                        "qstart": 0,
                        "qend": 0,
                        "inner_lo": 0,
                        "inner_hi": 0,
                        "strand": ".",
                        "ref_gap": first_meta.ref_gap,
                        "extracted_span": 0,
                        "span_delta": 0,
                        "anchor_flank_bp": 0,
                        "used_bam_prior": "true" if prior is not None else "false",
                        "fasta_path": "",
                        "seq_header": "",
                    }
                )
                LOG.debug("Locus %s failed (%s: %s)", locus_id, fail_code, fail_info)
                continue

            # Fail-closed separation: biological absence (anchored empty site) vs present.
            overhead = resolved_meta.inner_overhead(default_inner=default_inner_buffer)
            inferred_element_span = resolved_pair.span - overhead
            if inferred_element_span <= absent_max_element_bp:
                extraction_status = BIOLOGICAL_ABSENCE
                status_detail = "empty_preintegration_site"
            else:
                extraction_status = "OK"
                status_detail = (
                    "ok_batch_pair_prior" if resolved_pair.used_prior else "ok_batch_pair"
                )

            if asm_reader is not None and asm_reader.has_chrom(resolved_pair.contig):
                ctglen = asm_reader.get_length(resolved_pair.contig)
            else:
                ctglen = max(resolved_pair.hi, resolved_pair.h5.tlen)

            qstart = max(0, resolved_pair.lo - pad)
            qend = min(ctglen, resolved_pair.hi + pad)

            fasta_path_str = ""
            seq_header = ""
            should_write_slice = (
                asm_reader is not None
                and (slices_path is not None or slices_multi_path is not None)
                and asm_reader.has_chrom(resolved_pair.contig)
                and (extraction_status == "OK" or write_empty_slices)
            )
            if should_write_slice:
                assert asm_reader is not None
                seq = asm_reader.fetch(resolved_pair.contig, qstart, qend)
                need_revcomp = (
                    (resolved_pair.strand == "-") ^ (resolved_meta.expected_strand == "-")
                    if orient_mode == "element"
                    else (resolved_pair.strand == "-")
                )
                if need_revcomp:
                    seq = revcomp(seq)

                seq_header = (
                    f"{locus_id}|{id_full} "
                    f"{resolved_pair.contig}:{qstart}-{qend} "
                    f"asm_strand={resolved_pair.strand} "
                    f"expected_strand={resolved_meta.expected_strand} "
                    f"orient_mode={orient_mode} "
                    f"revcomp={'true' if need_revcomp else 'false'} "
                    f"span={resolved_pair.span} "
                    f"span_delta={resolved_pair.span_delta} "
                    f"status={extraction_status}"
                )
                if slices_multi_path is not None:
                    multi_fasta_records.append((seq_header, seq))
                    fasta_path_str = str(slices_multi_path)
                elif slices_path is not None:
                    slice_file = (
                        slices_path
                        / f"{_sanitize_filename(locus_id)}__{_sanitize_filename(id_full)}.fa"
                    )
                    _atomic_write_fasta(slice_file, [(seq_header, seq)])
                    fasta_path_str = str(slice_file)

            manifest_rows.append(
                {
                    "locus_id": locus_id,
                    "sample_id": sample_id,
                    "haplotype": haplotype,
                    "id_full": id_full,
                    "ref_build": resolved_meta.ref_build,
                    "extraction_status": extraction_status,
                    "status_detail": status_detail,
                    "contig": resolved_pair.contig,
                    "qstart": qstart,
                    "qend": qend,
                    "inner_lo": resolved_pair.lo,
                    "inner_hi": resolved_pair.hi,
                    "strand": resolved_pair.strand,
                    "ref_gap": resolved_meta.ref_gap,
                    "extracted_span": resolved_pair.span,
                    "span_delta": resolved_pair.span_delta,
                    "anchor_flank_bp": resolved_meta.flank_tier,
                    "used_bam_prior": "true" if resolved_pair.used_prior else "false",
                    "fasta_path": fasta_path_str,
                    "seq_header": seq_header,
                }
            )
    finally:
        if own_reader and asm_reader is not None:
            asm_reader.close()

    if slices_multi_path is not None:
        _atomic_write_fasta(slices_multi_path, multi_fasta_records)
    atomic_write_tsv(out_manifest, manifest_rows, EXTRACTION_MANIFEST_COLUMNS)
    return manifest_rows


def main(argv: Optional[Sequence[str]] = None) -> int:
    """CLI entry point for assembly-first batched locus extraction."""
    ap = argparse.ArgumentParser(
        description="Extract all catalog loci from a haplotype assembly using one batched anchor minimap2 pass or precomputed PAF."
    )
    ap.add_argument("--anchor-meta", required=True, help="Anchor metadata TSV from flank_anchors.py")
    ap.add_argument("--anchor-fasta", default="", help="Batched anchor multi-FASTA (required if --paf is omitted)")
    ap.add_argument("--asm", default="", help="Haplotype assembly FASTA (used for sequence extraction and mapping if --asm-idx omitted)")
    ap.add_argument("--asm-idx", default="", help="Optional prebuilt minimap2 .mmi index for the assembly")
    ap.add_argument("--paf", default="", help="Optional precomputed anchor-to-assembly PAF (skips minimap2)")
    ap.add_argument("--save-paf", default="", help="Optional path to save minimap2 PAF output")
    ap.add_argument("--priors-tsv", default="", help="Optional positional priors TSV (locus_id, expect_pos, [contig, expect_tol])")
    ap.add_argument("--global-paf", default="", help="Optional global assembly-to-reference PAF to derive positional priors")
    ap.add_argument("--sample-id", required=True, help="Sample identifier (e.g. HG002)")
    ap.add_argument("--haplotype", required=True, help="Haplotype identifier (e.g. 1, 2, pat, mat)")
    ap.add_argument("--out-manifest", required=True, help="Output manifest TSV matching EXTRACTION_MANIFEST_COLUMNS")
    ap.add_argument("--slices-dir", default="", help="Output directory for extracted per-locus FASTA slices")
    ap.add_argument("--slices-fasta", default="", help="Optional single multi-FASTA file for all extracted slices of this assembly (avoids per-locus inode explosion)")
    ap.add_argument("--minimap2", default="minimap2", help="Path to minimap2 binary")
    ap.add_argument("--threads", type=int, default=4, help="minimap2 threads")
    ap.add_argument("--secondary-n", type=int, default=5, help="minimap2 -N secondary hit cap")
    ap.add_argument("--pad", type=int, default=1500, help="Extraction padding around inner edges (bp)")
    ap.add_argument("--min-mapq", type=int, default=20, help="Minimum MAPQ without positional prior")
    ap.add_argument("--min-frac", type=float, default=0.5, help="Minimum anchor matched fraction")
    ap.add_argument("--min-ins", type=int, default=-12000, help="Minimum insertion delta (bp)")
    ap.add_argument("--max-ins", type=int, default=40000, help="Maximum insertion delta (bp)")
    ap.add_argument("--max-span", type=int, default=80000, help="Maximum allowed extracted span (bp)")
    ap.add_argument(
        "--absent-max-element-bp",
        type=int,
        default=100,
        help="Maximum residual element bp classified as Insertion_Absent (default: 100)",
    )
    ap.add_argument(
        "--orient-mode",
        default="element",
        choices=("element", "ref"),
        help="Output sequence orientation normalization: 'element' (5'->3' sense) or 'ref' (+ strand)",
    )
    args = ap.parse_args(argv)

    meta_by_locus = load_anchor_metadata(args.anchor_meta)

    if args.paf:
        hits = parse_paf(args.paf)
    else:
        if not args.anchor_fasta:
            raise SystemExit("Either --paf or --anchor-fasta must be provided")
        asm_target = args.asm_idx or args.asm
        if not asm_target:
            raise SystemExit("Either --asm or --asm-idx must be provided when running minimap2")
        hits = run_minimap2_batch(
            args.anchor_fasta,
            asm_target,
            minimap2=args.minimap2,
            threads=args.threads,
            secondary_n=args.secondary_n,
            save_paf=args.save_paf or None,
        )

    priors: Dict[str, PositionalPrior] = {}
    if args.global_paf:
        priors.update(derive_priors_from_global_paf(args.global_paf, meta_by_locus))
    if args.priors_tsv:
        priors.update(
            load_positional_priors(
                args.priors_tsv,
                id_full=f"{args.sample_id}#{args.haplotype}",
                sample_id=args.sample_id,
                haplotype=args.haplotype,
            )
        )

    rows = extract_assembly_batch(
        meta_by_locus,
        hits,
        sample_id=args.sample_id,
        haplotype=args.haplotype,
        out_manifest=args.out_manifest,
        asm_fasta=args.asm or None,
        slices_dir=args.slices_dir or None,
        slices_fasta=args.slices_fasta or None,
        priors=priors,
        pad=args.pad,
        min_mapq=args.min_mapq,
        min_frac=args.min_frac,
        min_ins=args.min_ins,
        max_ins=args.max_ins,
        max_span=args.max_span,
        absent_max_element_bp=args.absent_max_element_bp,
        orient_mode=args.orient_mode,
    )
    ok_n = sum(1 for r in rows if r["extraction_status"] == "OK")
    abs_n = sum(1 for r in rows if r["extraction_status"] == BIOLOGICAL_ABSENCE)
    err_n = sum(1 for r in rows if r["extraction_status"] == TECHNICAL_ERROR)
    print(
        f"Extracted {len(rows)} loci for {args.sample_id}#{args.haplotype}: "
        f"OK={ok_n}, Insertion_Absent={abs_n}, Technical_Error={err_n} -> {args.out_manifest}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
