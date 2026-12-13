#!/usr/bin/env python3
"""Lane C: Raw long-read Kinnex BAM CIGAR/splice-junction audit (Kopah HPRCv2) AND
strand-separated 5-zone WashU BigWig expression profiling for priority expressed retroelements.

Distinguishes true internal or chimeric retroelement transcription from host-gene intron
skipping/readthrough (following the native_longread_hml2_transcript_screen_v1 standard):
  - INTRON_SKIP_OVER_ELEMENT: CIGAR N intron skips completely across the retroelement (0 bp internal exon).
  - CHIMERIC_SPLICED_INTO_ELEMENT: >=50 bp exonic alignment inside the element AND a CIGAR N splice
    junction linking the element to a flanking host exon outside the element!
  - BOUNDARY_CROSSING_UNSPLICED: >=100 bp exonic inside element extending >=50 bp continuously across
    the 5' or 3' element boundary into flanking host sequence.
  - ELEMENT_INTERNAL_EXONIC_UNIQUE: Strictly inside element, >=100 bp exonic, MAPQ >= 20 (also detects
    internal retroelement splice junctions such as HML-2 Env/Rec/Np9!).
  - ELEMENT_INTERNAL_MULTIMAP: Strictly inside element with MAPQ < 20 (kept strictly separate).
  - FLANK_ONLY: Overlaps +/-5 kb flanking region without touching or spanning the element.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import shutil
import sys
import tempfile
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from pan_herv.functional.epigenome_chromatin_screen import (
    GENOMEALIGN_RE,
    HPRC_EPI_BASE,
    load_traits_and_haplotypes,
    map_donor_hap_indices,
    open_text,
)


KOPAH_BUCKET_BASE = "https://s3.kopah.uw.edu/stergachis"
KOPAH_KINNEX_PREFIX = "public/HPRCv2/kinnex_aligned_crams/"

PRIORITY_KINNEX_TRAITS = [
    ("HML2_1p31.1b_SLC44A5", "GEVE_HML-2_chr1_75377926::STRUCT::PRESENT"),
    ("HERVR_chr7_WDR91_pol", "GEVE_HERVR_chr7_135177417::pol::RESTORED_ORF"),
    ("HML2_19q13.12_ZNF585A", "GEVE_HML-2_chr19_37109545::pol::RESTORED_ORF"),
    ("HML2_1q22_gag_666aa", "GEVE_HML-2_chr1_155627590::gag::RESTORED_ORF"),
    ("L1HS_chr16_SMG1_intron", "LINE1_L1HS_chr16_18821266::L1_BOTH_INTACT"),
    ("L1HS_chr13_intergenic_FIRE", "LINE1_L1HS_chr13_29641706::L1_BOTH_INTACT"),
    ("L1HS_chr2_ARHGAP15_intron", "DISCOV_LINE_1_chr2_143253209_143253210::L1_BOTH_INTACT"),
    ("LTR10A_chr19_ZNF554", "POLYLTR_LTR10A_chr19_2817464::SOLOLTR::PRESENT"),
    ("LTR5_Hs_chr4_platelet", "POLYLTR_LTR5_Hs_chr4_119342533::SOLOLTR::PRESENT"),
]


def classify_aligned_read(
    blocks: Sequence[Tuple[int, int]],
    introns: Sequence[Tuple[int, int]],
    elem_start: int,
    elem_end: int,
    mapq: int,
    read_is_reverse: bool,
    elem_on_asm_strand: str,
) -> dict:
    """Classify a single spliced/unspliced long read relative to [elem_start, elem_end].

    Pure geometry function (unit-testable without BAM/network!).
    blocks: list of (start, end) 0-based half-open aligned exonic segments.
    introns: list of (start, end) 0-based half-open CIGAR N skipped segments.
    """
    if not blocks:
        return {"read_class": "UNALIGNED", "internal_bp": 0, "flank_bp": 0, "rel_strand": "NA", "chimeric_junctions": [], "internal_junctions": []}

    internal_bp = 0
    flank_left_bp = 0
    flank_right_bp = 0
    crosses_5p = False
    crosses_3p = False
    has_ext_exon_left = False
    has_ext_exon_right = False

    for b_st, b_en in blocks:
        ov_st = max(b_st, elem_start)
        ov_en = min(b_en, elem_end)
        if ov_en > ov_st:
            internal_bp += ov_en - ov_st
            if b_st <= elem_start - 50 and ov_en - ov_st >= 50:
                crosses_5p = True
            if b_en >= elem_end + 50 and ov_en - ov_st >= 50:
                crosses_3p = True
        if b_st < elem_start:
            l_bp = min(b_en, elem_start) - b_st
            flank_left_bp += l_bp
            if l_bp >= 25:
                has_ext_exon_left = True
        if b_en > elem_end:
            r_bp = b_en - max(b_st, elem_end)
            flank_right_bp += r_bp
            if r_bp >= 25:
                has_ext_exon_right = True

    # Classify splice junctions (CIGAR N)
    skip_over = False
    chimeric_juncs: List[Tuple[int, int, str]] = []
    internal_juncs: List[Tuple[int, int]] = []
    for j_st, j_en in introns:
        if j_st <= elem_start and j_en >= elem_end:
            skip_over = True
        elif j_st >= elem_start and j_en <= elem_end:
            internal_juncs.append((j_st, j_en))
        elif (elem_start <= j_st <= elem_end) and (j_en > elem_end):
            chimeric_juncs.append((j_st, j_en, "ELEM_TO_RIGHT_FLANK"))
        elif (j_st < elem_start) and (elem_start <= j_en <= elem_end):
            chimeric_juncs.append((j_st, j_en, "LEFT_FLANK_TO_ELEM"))

    read_strand = "-" if read_is_reverse else "+"
    rel_strand = "SENSE" if read_strand == elem_on_asm_strand else "ANTISENSE"

    if internal_bp == 0:
        rclass = "INTRON_SKIP_OVER_ELEMENT" if skip_over else "FLANK_ONLY"
    elif internal_bp >= 50 and (chimeric_juncs or ((has_ext_exon_left or has_ext_exon_right) and len(introns) > 0 and not (crosses_5p or crosses_3p))):
        rclass = "CHIMERIC_SPLICED_INTO_ELEMENT"
    elif internal_bp >= 100 and (crosses_5p or crosses_3p):
        rclass = "BOUNDARY_CROSSING_UNSPLICED"
    elif internal_bp >= 100 and mapq >= 20:
        rclass = "ELEMENT_INTERNAL_EXONIC_UNIQUE"
    elif internal_bp >= 50 and mapq < 20:
        rclass = "ELEMENT_INTERNAL_MULTIMAP"
    else:
        rclass = "SHORT_INTERNAL_OVERLAP"

    return {
        "read_class": rclass,
        "internal_bp": internal_bp,
        "flank_bp": flank_left_bp + flank_right_bp,
        "crosses_5p": crosses_5p,
        "crosses_3p": crosses_3p,
        "rel_strand": rel_strand,
        "read_strand": read_strand,
        "chimeric_junctions": chimeric_juncs,
        "internal_junctions": internal_juncs,
    }


def extract_blocks_and_introns(read) -> Tuple[List[Tuple[int, int]], List[Tuple[int, int]]]:
    """Extract aligned exonic blocks (M/=/X/D) and CIGAR N introns from a pysam AlignedSegment."""
    blocks: List[Tuple[int, int]] = []
    introns: List[Tuple[int, int]] = []
    pos = read.reference_start
    blk_start = pos
    in_blk = False
    for op, length in (read.cigartuples or []):
        if op in (0, 2, 7, 8):  # M, D, =, X consume reference inside exon
            if not in_blk:
                blk_start = pos
                in_blk = True
            pos += length
        elif op == 3:  # N = intron skip
            if in_blk and pos > blk_start:
                blocks.append((blk_start, pos))
                in_blk = False
            introns.append((pos, pos + length))
            pos += length
        # I (1), S (4), H (5), P (6) do not consume reference
    if in_blk and pos > blk_start:
        blocks.append((blk_start, pos))
    return blocks, introns


def list_kopah_kinnex_bams() -> Dict[Tuple[str, str], str]:
    """List all indexed .bam files on Kopah HPRCv2 kinnex_aligned_crams/ keyed by (sample_id, '1'|'2')."""
    out: Dict[Tuple[str, str], str] = {}
    token = None
    while True:
        url = f"{KOPAH_BUCKET_BASE}?list-type=2&prefix={KOPAH_KINNEX_PREFIX}&max-keys=1000"
        if token:
            url += f"&continuation-token={urllib.parse.quote(token, safe='')}"
        xml_txt = urllib.request.urlopen(url, timeout=20).read()
        root = ET.fromstring(xml_txt)
        ns = {"s": "http://s3.amazonaws.com/doc/2006-03-01/"}
        for el in root.findall(".//s:Key", ns):
            k = el.text or ""
            if k.endswith(".bam"):
                fn = os.path.basename(k)
                m = re.match(r"^([^_]+)_(hap1|hap2|mat|pat)\.", fn)
                if m:
                    hk = "1" if m.group(2) in ("hap1", "mat") else "2"
                    out[(m.group(1), hk)] = f"{KOPAH_BUCKET_BASE}/{k}"
        trunc = root.find(".//s:IsTruncated", ns)
        if trunc is not None and trunc.text == "true":
            nt = root.find(".//s:NextContinuationToken", ns)
            token = nt.text if nt is not None else None
            if not token:
                break
        else:
            break
    return out


def lift_loci_for_sample_hap(
    sample_id: str,
    hap: str,
    loci_items: Sequence[dict],
    tmp_root: str,
) -> Dict[str, dict]:
    """Lift GRCh38 coordinates to native HPRC v2 assembly coordinates using WashU hap{1,2}_vs_hg38.gz."""
    import pysam
    out: Dict[str, dict] = {}
    url = f"{HPRC_EPI_BASE}/{sample_id}/hap{hap}_vs_hg38.gz"
    sub = os.path.join(tmp_root, f"lift_{sample_id}_h{hap}")
    os.makedirs(sub, exist_ok=True)
    tb = None
    try:
        # Save index locally in sub to prevent .tbi collisions
        tbi_local = os.path.join(sub, f"hap{hap}_vs_hg38.gz.tbi")
        urllib.request.urlretrieve(url + ".tbi", tbi_local)
        tb = pysam.TabixFile(url, index=tbi_local)
        for tr in loci_items:
            chrom, st, en = tr["chrom"], int(tr["start"]), int(tr["end"])
            pad = 2500
            l_hits = []
            r_hits = []
            try:
                for row in tb.fetch(chrom, max(0, st - pad), st + 200):
                    m = GENOMEALIGN_RE.search(row)
                    if m:
                        l_hits.append((m.group(1), int(m.group(2)), int(m.group(3)), m.group(4)))
                for row in tb.fetch(chrom, max(0, en - 200), en + pad):
                    m = GENOMEALIGN_RE.search(row)
                    if m:
                        r_hits.append((m.group(1), int(m.group(2)), int(m.group(3)), m.group(4)))
            except Exception:
                continue
            if not l_hits or not r_hits:
                continue
            # Match on same contig and same strand with reasonable span
            best = None
            for lc, ls, le, lst in l_hits:
                for rc, rs, re_, rst in r_hits:
                    if lc == rc and lst == rst:
                        lo = min(ls, rs)
                        hi = max(le, re_)
                        span = hi - lo
                        if 50 <= span <= 40000:
                            # Refine to inner boundary (exclude flank anchor stretch)
                            if lst == "+":
                                a_st = min(le, rs) if le <= rs else ls
                                a_en = max(le, rs) if le <= rs else re_
                            else:
                                a_st = min(re_, ls) if re_ <= ls else rs
                                a_en = max(re_, ls) if re_ <= ls else le
                            if a_en <= a_st:
                                a_st, a_en = lo, hi
                            best = {"asm_chr": lc, "asm_start": a_st, "asm_end": a_en, "asm_strand": lst, "asm_span": a_en - a_st}
                            break
                if best:
                    break
            if best:
                out[tr["trait_id"]] = best
    except Exception:
        pass
    finally:
        if tb is not None:
            try:
                tb.close()
            except Exception:
                pass
    return out


def _audit_single_bam(payload: Tuple[str, str, str, List[dict], str]) -> Tuple[str, str, List[dict], List[dict]]:
    """Worker to inspect all priority loci in one Kopah remote Kinnex BAM file."""
    import pysam
    sid, hap, bam_url, items, tmp_root = payload
    sub = os.path.join(tmp_root, f"bam_{sid}_h{hap}")
    os.makedirs(sub, exist_ok=True)
    bai_local = os.path.join(sub, f"{sid}_h{hap}.bai")
    locus_counts: List[dict] = []
    junction_examples: List[dict] = []

    af = None
    try:
        urllib.request.urlretrieve(bam_url + ".bai", bai_local)
        af = pysam.AlignmentFile(bam_url, "rb", index_filename=bai_local)
        refs = set(af.references)
        for it in items:
            ac = it["asm_chr"]
            if ac not in refs:
                continue
            ast = int(it["asm_start"])
            aen = int(it["asm_end"])
            elem_on_asm = "+" if it["elem_strand"] == it["asm_strand"] else "-"
            q_lo = max(0, ast - 5000)
            q_hi = aen + 5000

            cls_counter = Counter()
            strand_counter = Counter()
            chim_junc_counter = Counter()
            int_junc_counter = Counter()
            total_reads = 0
            mapq_ge20_internal = 0

            for rd in af.fetch(ac, q_lo, q_hi):
                if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
                    continue
                total_reads += 1
                blks, intrs = extract_blocks_and_introns(rd)
                cl = classify_aligned_read(blks, intrs, ast, aen, rd.mapping_quality, rd.is_reverse, elem_on_asm)
                rc = cl["read_class"]
                cls_counter[rc] += 1
                if rc not in ("FLANK_ONLY", "UNALIGNED"):
                    strand_counter[(rc, cl["rel_strand"])] += 1
                if cl["internal_bp"] >= 100 and rd.mapping_quality >= 20:
                    mapq_ge20_internal += 1
                for js, je, jdir in cl["chimeric_junctions"]:
                    # Normalize coordinates relative to element start
                    chim_junc_counter[(js - ast, je - ast, jdir, cl["rel_strand"])] += 1
                for js, je in cl["internal_junctions"]:
                    int_junc_counter[(js - ast, je - ast, cl["rel_strand"])] += 1

            locus_counts.append({
                "label": it["label"],
                "trait_id": it["trait_id"],
                "sample_id": sid,
                "hap": hap,
                "allele": it["allele"],
                "asm_chr": ac,
                "asm_start": ast,
                "asm_end": aen,
                "asm_span": aen - ast,
                "elem_on_asm_strand": elem_on_asm,
                "total_reads_5kb": total_reads,
                "n_intron_skip": cls_counter["INTRON_SKIP_OVER_ELEMENT"],
                "n_chimeric_spliced": cls_counter["CHIMERIC_SPLICED_INTO_ELEMENT"],
                "n_boundary_unspliced": cls_counter["BOUNDARY_CROSSING_UNSPLICED"],
                "n_internal_unique": cls_counter["ELEMENT_INTERNAL_EXONIC_UNIQUE"],
                "n_internal_multimap": cls_counter["ELEMENT_INTERNAL_MULTIMAP"],
                "n_short_internal": cls_counter["SHORT_INTERNAL_OVERLAP"],
                "n_flank_only": cls_counter["FLANK_ONLY"],
                "n_mapq20_internal_ge100bp": mapq_ge20_internal,
                "n_elem_sense": sum(v for (k, st), v in strand_counter.items() if k in ("CHIMERIC_SPLICED_INTO_ELEMENT", "BOUNDARY_CROSSING_UNSPLICED", "ELEMENT_INTERNAL_EXONIC_UNIQUE") and st == "SENSE"),
                "n_elem_antisense": sum(v for (k, st), v in strand_counter.items() if k in ("CHIMERIC_SPLICED_INTO_ELEMENT", "BOUNDARY_CROSSING_UNSPLICED", "ELEMENT_INTERNAL_EXONIC_UNIQUE") and st == "ANTISENSE"),
                "n_skip_sense": strand_counter[("INTRON_SKIP_OVER_ELEMENT", "SENSE")],
                "n_skip_antisense": strand_counter[("INTRON_SKIP_OVER_ELEMENT", "ANTISENSE")],
            })
            for (r_js, r_je, jdir, rst), cnt in chim_junc_counter.most_common(5):
                junction_examples.append({
                    "label": it["label"],
                    "sample_id": sid,
                    "hap": hap,
                    "allele": it["allele"],
                    "junc_type": "CHIMERIC",
                    "junc_dir": jdir,
                    "rel_strand": rst,
                    "rel_start_bp": r_js,
                    "rel_end_bp": r_je,
                    "intron_len_bp": r_je - r_js,
                    "read_count": cnt,
                })
            for (r_js, r_je, rst), cnt in int_junc_counter.most_common(5):
                junction_examples.append({
                    "label": it["label"],
                    "sample_id": sid,
                    "hap": hap,
                    "allele": it["allele"],
                    "junc_type": "INTERNAL_ELEM_SPLICE",
                    "junc_dir": "INTERNAL",
                    "rel_strand": rst,
                    "rel_start_bp": r_js,
                    "rel_end_bp": r_je,
                    "intron_len_bp": r_je - r_js,
                    "read_count": cnt,
                })
    except Exception as e:
        print(f"[laneC-bam] WARNING {sid}_hap{hap} failed: {e}", file=sys.stderr, flush=True)
    finally:
        if af is not None:
            try:
                af.close()
            except Exception:
                pass
        shutil.rmtree(sub, ignore_errors=True)
    return sid, hap, locus_counts, junction_examples


def run_bam_junction_audit(args) -> int:
    traits, haps, hap_geno, donor_meta = load_traits_and_haplotypes(
        args.traits_catalog, args.hap_genotypes, args.donor_metadata
    )
    dh_idx = map_donor_hap_indices(haps)
    tid_to_label = {tid: lbl for lbl, tid in PRIORITY_KINNEX_TRAITS}
    priority_tids = set(tid_to_label.keys())

    # 1. Load already-lifted coordinates from Mode 2 (64 donors)
    lifted_by_sh: Dict[Tuple[str, str], Dict[str, dict]] = defaultdict(dict)
    with open_text(args.lifted_obs) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tid = row["trait_id"]
            if tid in priority_tids:
                lifted_by_sh[(row["sample_id"], row["hap"])][tid] = {
                    "asm_chr": row["asm_chr"],
                    "asm_start": int(row["asm_start"]),
                    "asm_end": int(row["asm_end"]),
                    "asm_strand": row["asm_strand"],
                    "allele": int(row["allele"]),
                }

    # 2. List all Kopah Kinnex BAMs (102 haplotype BAMs!)
    print("[laneC-bam] Listing Kopah Kinnex BAM files...", file=sys.stderr, flush=True)
    bam_map = list_kopah_kinnex_bams()
    print(f"[laneC-bam] Found {len(bam_map)} Kopah Kinnex .bam haplotypes", file=sys.stderr, flush=True)

    # Filter to BAMs present in our 754-haplotype panel
    usable_bams = [(sid, hk, url) for (sid, hk), url in sorted(bam_map.items()) if (sid, hk) in dh_idx]
    print(f"[laneC-bam] Overlapping our 754-hap genotype panel: {len(usable_bams)} haplotype BAMs", file=sys.stderr, flush=True)

    tmp_root = tempfile.mkdtemp(prefix="laneC_bam_")
    try:
        # Lift any missing (sid, hk) BAMs for our 9 priority traits using hprc-epigenome hap{1,2}_vs_hg38.gz!
        need_lift = [(sid, hk) for sid, hk, _ in usable_bams if len(lifted_by_sh.get((sid, hk), {})) < len(priority_tids)]
        print(f"[laneC-bam] Lifting missing native coords for {len(need_lift)} BAM haplotypes...", file=sys.stderr, flush=True)
        priority_trait_objs = [traits[tid] for _, tid in PRIORITY_KINNEX_TRAITS if tid in traits]

        with ThreadPoolExecutor(max_workers=8) as ex:
            futs = {ex.submit(lift_loci_for_sample_hap, sid, hk, priority_trait_objs, tmp_root): (sid, hk) for sid, hk in need_lift}
            for fut in as_completed(futs):
                sid, hk = futs[fut]
                res_l = fut.result()
                hi = dh_idx[(sid, hk)]
                for tid, coords in res_l.items():
                    if tid not in lifted_by_sh[(sid, hk)]:
                        al = int(hap_geno[tid][hi]) if tid in hap_geno else -1
                        if al in (0, 1):
                            coords["allele"] = al
                            lifted_by_sh[(sid, hk)][tid] = coords

        # Build work payloads
        payloads = []
        for sid, hk, url in usable_bams:
            lmap = lifted_by_sh.get((sid, hk), {})
            items = []
            for lbl, tid in PRIORITY_KINNEX_TRAITS:
                if tid in lmap and tid in traits:
                    c = dict(lmap[tid])
                    c["label"] = lbl
                    c["trait_id"] = tid
                    c["elem_strand"] = traits[tid].get("strand", "+")
                    items.append(c)
            if items:
                payloads.append((sid, hk, url, items, tmp_root))

        print(f"[laneC-bam] Auditing raw Kinnex BAM alignments across {len(payloads)} haplotypes...", file=sys.stderr, flush=True)
        all_hap_rows: List[dict] = []
        all_juncs: List[dict] = []
        with ThreadPoolExecutor(max_workers=8) as ex:
            futs = {ex.submit(_audit_single_bam, p): (p[0], p[1]) for p in payloads}
            done = 0
            for fut in as_completed(futs):
                done += 1
                sid, hk, hrows, jrows = fut.result()
                all_hap_rows.extend(hrows)
                all_juncs.extend(jrows)
                if done % 10 == 0 or done == len(payloads):
                    print(f"[laneC-bam] Completed {done}/{len(payloads)} BAMs (obs={len(all_hap_rows)}, juncs={len(all_juncs)})", file=sys.stderr, flush=True)
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)

    # Write per-haplotype BAM audit table & junction table
    def _write_tsv(path: str, rows: List[dict]) -> None:
        if not rows:
            open(path, "w").close()
            return
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in rows:
                w.writerow(r)

    _write_tsv(os.path.join(args.outdir, "laneC_kinnex_bam_per_hap_audit.tsv"), all_hap_rows)
    _write_tsv(os.path.join(args.outdir, "laneC_kinnex_bam_splice_junctions.tsv"), all_juncs)

    # Aggregate summary per (label, allele)
    agg_rows: List[dict] = []
    by_la = defaultdict(list)
    for r in all_hap_rows:
        by_la[(r["label"], r["allele"])].append(r)

    for lbl, tid in PRIORITY_KINNEX_TRAITS:
        for al in (1, 0):
            recs = by_la.get((lbl, al), [])
            if not recs:
                continue
            n_h = len(recs)
            tot_skip = sum(r["n_intron_skip"] for r in recs)
            tot_chim = sum(r["n_chimeric_spliced"] for r in recs)
            tot_bnd = sum(r["n_boundary_unspliced"] for r in recs)
            tot_uniq = sum(r["n_internal_unique"] for r in recs)
            tot_multi = sum(r["n_internal_multimap"] for r in recs)
            tot_sense = sum(r["n_elem_sense"] for r in recs)
            tot_anti = sum(r["n_elem_antisense"] for r in recs)
            n_haps_ge1_true = sum(1 for r in recs if (r["n_chimeric_spliced"] + r["n_boundary_unspliced"] + r["n_internal_unique"]) >= 1)
            n_haps_ge1_chim = sum(1 for r in recs if r["n_chimeric_spliced"] >= 1)
            n_haps_ge1_skip = sum(1 for r in recs if r["n_intron_skip"] >= 1)

            # Top recurrent junctions for this (label, allele)
            jc = Counter()
            for j in all_juncs:
                if j["label"] == lbl and j["allele"] == al:
                    jc[(j["junc_type"], j["junc_dir"], j["rel_strand"], j["rel_start_bp"], j["rel_end_bp"])] += j["read_count"]
            top_j_str = "; ".join(f"{t}:{d}:{s}({a}->{b},n={c})" for (t, d, s, a, b), c in jc.most_common(4))

            agg_rows.append({
                "label": lbl,
                "trait_id": tid,
                "allele": al,
                "n_bams_audited": n_h,
                "mean_span_bp": round(float(np.mean([r["asm_span"] for r in recs])), 1),
                "n_haps_with_true_elem_reads": n_haps_ge1_true,
                "n_haps_with_chimeric_splice": n_haps_ge1_chim,
                "n_haps_with_intron_skip": n_haps_ge1_skip,
                "sum_chimeric_spliced_reads": tot_chim,
                "sum_boundary_unspliced_reads": tot_bnd,
                "sum_internal_unique_reads": tot_uniq,
                "sum_internal_multimap_reads": tot_multi,
                "sum_intron_skip_reads": tot_skip,
                "sum_true_elem_sense": tot_sense,
                "sum_true_elem_antisense": tot_anti,
                "top_splice_junctions": top_j_str or "none",
            })

    _write_tsv(os.path.join(args.outdir, "laneC_kinnex_bam_locus_summary.tsv"), agg_rows)
    with open(os.path.join(args.outdir, "laneC_bam_summary.json"), "w") as f:
        json.dump({"n_bams_audited": len(payloads), "n_hap_locus_obs": len(all_hap_rows), "locus_summary": agg_rows}, f, indent=2)
    print("[laneC-bam] DONE.", file=sys.stderr)
    return 0


def _bw_profile_worker(payload: Tuple[str, Dict[str, List[dict]]]) -> Tuple[str, List[dict]]:
    """Compute strand-separated 5-zone WashU BigWig expression profile in an isolated OS process."""
    import pyBigWig
    eid, hap_items = payload
    out_recs: List[dict] = []
    for hk in ("1", "2"):
        items = hap_items.get(hk, [])
        if not items:
            continue
        bws = {}
        try:
            for st_tag in ("plus", "minus"):
                for mode in ("specific", "combined"):
                    bws[(st_tag, mode)] = pyBigWig.open(f"{HPRC_EPI_BASE}/{eid}/expression.{st_tag}.hap{hk}.{mode}.bw")
        except Exception:
            for b in bws.values():
                try:
                    b.close()
                except Exception:
                    pass
            continue

        chroms = bws[("plus", "combined")].chroms()

        def _m(bw, c, a, b):
            if b <= a:
                return 0.0
            try:
                v = bw.stats(c, a, b, type="mean")[0]
                return 0.0 if v is None else abs(float(v))
            except Exception:
                return 0.0

        for it in items:
            c = it["asm_chr"]
            if c not in chroms:
                continue
            clen = chroms[c]
            st = max(0, min(it["asm_start"], clen - 1))
            en = max(st + 1, min(it["asm_end"], clen))
            span = en - st
            elem_on_asm = "+" if it["elem_strand"] == it["asm_strand"] else "-"
            sense_tag = "plus" if elem_on_asm == "+" else "minus"
            anti_tag = "minus" if elem_on_asm == "+" else "plus"

            # Define 5 anatomical zones ordered 5' -> 3' along the retroelement!
            w_end = min(1000, max(100, span // 3))
            if elem_on_asm == "+":
                zones = {
                    "up3kb": (max(0, st - 3000), st),
                    "elem_5p": (st, min(en, st + w_end)),
                    "elem_mid": (min(en, st + w_end), max(st, en - w_end)) if span > 2 * w_end else (st, en),
                    "elem_3p": (max(st, en - w_end), en),
                    "dn3kb": (en, min(clen, en + 3000)),
                }
            else:
                zones = {
                    "up3kb": (en, min(clen, en + 3000)),
                    "elem_5p": (max(st, en - w_end), en),
                    "elem_mid": (min(en, st + w_end), max(st, en - w_end)) if span > 2 * w_end else (st, en),
                    "elem_3p": (st, min(en, st + w_end)),
                    "dn3kb": (max(0, st - 3000), st),
                }

            rec = {
                "label": it["label"],
                "trait_id": it["trait_id"],
                "sample_id": eid,
                "hap": hk,
                "allele": it["allele"],
                "elem_on_asm": elem_on_asm,
            }
            for zname, (za, zb) in zones.items():
                rec[f"sense_comb_{zname}"] = _m(bws[(sense_tag, "combined")], c, za, zb)
                rec[f"anti_comb_{zname}"] = _m(bws[(anti_tag, "combined")], c, za, zb)
                rec[f"sense_spec_{zname}"] = _m(bws[(sense_tag, "specific")], c, za, zb)
                rec[f"anti_spec_{zname}"] = _m(bws[(anti_tag, "specific")], c, za, zb)
            out_recs.append(rec)

        for b in bws.values():
            b.close()
    return eid, out_recs


def run_bw_profile_audit(args) -> int:
    traits: Dict[str, dict] = {}
    with open_text(args.traits_catalog) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            traits[row["trait_id"]] = row

    tid_to_label = {tid: lbl for lbl, tid in PRIORITY_KINNEX_TRAITS}
    by_sample: Dict[str, Dict[str, List[dict]]] = defaultdict(lambda: defaultdict(list))
    with open_text(args.lifted_obs) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tid = row["trait_id"]
            if tid in tid_to_label:
                by_sample[row["sample_id"]][row["hap"]].append({
                    "label": tid_to_label[tid],
                    "trait_id": tid,
                    "allele": int(row["allele"]),
                    "asm_chr": row["asm_chr"],
                    "asm_start": int(row["asm_start"]),
                    "asm_end": int(row["asm_end"]),
                    "asm_strand": row["asm_strand"],
                    "elem_strand": traits.get(tid, {}).get("strand", "+"),
                })

    all_recs: List[dict] = []
    n_workers = min(8, os.cpu_count() or 4)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(_bw_profile_worker, (sid, dict(hmap))): sid for sid, hmap in sorted(by_sample.items())}
        for fut in as_completed(futs):
            _, recs = fut.result()
            all_recs.extend(recs)

    # Aggregate mean strand-resolved profile per (label, allele)
    by_la = defaultdict(list)
    for r in all_recs:
        by_la[(r["label"], r["allele"])].append(r)

    zones = ["up3kb", "elem_5p", "elem_mid", "elem_3p", "dn3kb"]
    summary_rows: List[dict] = []
    for lbl, tid in PRIORITY_KINNEX_TRAITS:
        for al in (1, 0):
            recs = by_la.get((lbl, al), [])
            if not recs:
                continue
            row = {"label": lbl, "trait_id": tid, "allele": al, "n_haps": len(recs)}
            for mode in ("comb", "spec"):
                for st in ("sense", "anti"):
                    for z in zones:
                        k = f"{st}_{mode}_{z}"
                        row[k] = round(float(np.mean([r[k] for r in recs])), 4)
            summary_rows.append(row)

    out_tsv = os.path.join(args.outdir, "laneC_bw_strand_5zone_profile.tsv")
    if summary_rows:
        with open(out_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in summary_rows:
                w.writerow(r)
    print(f"[laneC-bw] Wrote {len(summary_rows)} strand-resolved 5-zone profiles from {len(all_recs)} haplotype obs.", file=sys.stderr)
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Lane C: Long-read Kinnex BAM junction & strand-resolved BigWig audit.")
    ap.add_argument("--mode", choices=["bam_junctions", "bw_profiles"], required=True)
    ap.add_argument("--traits-catalog", required=True)
    ap.add_argument("--hap-genotypes", default="")
    ap.add_argument("--donor-metadata", default="")
    ap.add_argument("--lifted-obs", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)
    if args.mode == "bam_junctions":
        return run_bam_junction_audit(args)
    return run_bw_profile_audit(args)


if __name__ == "__main__":
    raise SystemExit(main())
