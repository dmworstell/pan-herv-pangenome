#!/usr/bin/env python3
"""Lane M3: High-resolution mechanistic epigenomic & transcript-architecture profiling:
  1. 11-zone spatial within-heterozygote PacBio 5mC methylation spreading curves
     ([-3..-2kb], [-2..-1kb], [-1..-0.5kb], [-0.5..0kb], [elem_5p], [elem_mid], [elem_3p],
      [0..+0.5kb], [+0.5..+1kb], [+1..+2kb], [+2..+3kb], oriented 5'->3' along each element)
     comparing hypomethylating HML-2 LTR5_Hs vs hypermethylating HERV-E LTR2 / L1HS!
  2. Kopah HPRCv2 Fiber-seq FIRE chromatin accessibility peak footprints (+/- 3 kb across 39 donors):
     exact peak midpoint offsets, accessibility %, carrier vs non-carrier differences, and ASCA.
  3. Raw Kopah Kinnex BAM 5'-TSS / 3'-TES transcript coordinate anatomy for our top expressed
     retroelements (HERV-R chr7:135.18 Mb WDR91, HML-2 1q22, HML-2 19q13.12, HML-2 1p31.1b,
     L1HS chr16:18.82 Mb SMG1) — directly revealing whether reads initiate inside the element
     promoter/5' LTR or read through from an upstream host exon!
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
import sys
import tempfile
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pysam
from scipy import stats

from pan_herv.functional.epigenome_chromatin_screen import (
    FIRE_HG38_URL,
    HPRC_EPI_BASE,
    load_traits_and_haplotypes,
    map_donor_hap_indices,
    open_text,
)
from pan_herv.functional.longread_junction_audit import (
    extract_blocks_and_introns,
    list_kopah_kinnex_bams,
)


SPATIAL_5MC_LEADS = [
    ("LTR5_Hs_chr4_platelet", "POLYLTR_LTR5_Hs_chr4_119342533::SOLOLTR::PRESENT"),
    ("HML2_1p31.1b_SLC44A5", "GEVE_HML-2_chr1_75377926::STRUCT::PRESENT"),
    ("HML2_SCAN_00010_TPM1_LACTB", "HML2_SCAN_00010::HML2SCAN::HML2_SOLO_LTR"),
    ("LTR2_chr3_HERVE_hyper5mC", "POLYLTR_LTR2_chr3_119700927::SOLOLTR::PRESENT"),
    ("L1HS_chr6_129Mb_hyper5mC", "GEVE_L1HS_chr6_129000346::L1_BOTH_INTACT"),
    ("L1HS_chr3_130Mb_hyper5mC", "LINE1_L1HS_chr3_130628808::L1_BOTH_INTACT"),
    ("L1HS_chr4_111Mb_hypo5mC", "LINE1_L1HS_chr4_111894801::L1_BOTH_INTACT"),
    ("LTR10A_VNTR_chr19_ZNF554", "POLYLTR_LTR10A_chr19_2817464::SOLOLTR::PRESENT"),
    ("HERVW_chr7_NRCAM_gag", "GEVE_HERVW_chr7_108340386::gag::RESTORED_ORF"),
    ("HERVR_chr7_WDR91_pol", "GEVE_HERVR_chr7_135177417::pol::RESTORED_ORF"),
    ("L1HS_chr2_ARHGAP15_intron", "DISCOV_LINE_1_chr2_143253209_143253210::L1_BOTH_INTACT"),
    ("L1HS_chr13_intergenic_FIRE", "LINE1_L1HS_chr13_29641706::L1_BOTH_INTACT"),
]

ZONES_11 = [
    "up_3000_2000", "up_2000_1000", "up_1000_500", "up_500_0",
    "elem_5p", "elem_mid", "elem_3p",
    "dn_0_500", "dn_500_1000", "dn_1000_2000", "dn_2000_3000",
]

TSS_AUDIT_LEADS = [
    ("HERVR_chr7_WDR91_pol", "GEVE_HERVR_chr7_135177417::pol::RESTORED_ORF"),
    ("HML2_1q22_gag_666aa", "GEVE_HML-2_chr1_155627590::gag::RESTORED_ORF"),
    ("HML2_19q13.12_ZNF585A", "GEVE_HML-2_chr19_37109545::pol::RESTORED_ORF"),
    ("HML2_1p31.1b_SLC44A5", "GEVE_HML-2_chr1_75377926::STRUCT::PRESENT"),
    ("L1HS_chr16_SMG1_intron", "LINE1_L1HS_chr16_18821266::L1_BOTH_INTACT"),
]


def assign_11zone_bin(pos: int, asm_start: int, asm_end: int, elem_on_asm: str) -> Optional[str]:
    """Map a CpG position on native assembly contig to one of 11 spatial zones oriented 5'->3' along element."""
    span = max(1, asm_end - asm_start)
    if elem_on_asm == "+":
        if pos < asm_start:
            d = asm_start - pos
            if d <= 500:
                return "up_500_0"
            if d <= 1000:
                return "up_1000_500"
            if d <= 2000:
                return "up_2000_1000"
            if d <= 3000:
                return "up_3000_2000"
            return None
        if pos >= asm_end:
            d = pos - asm_end
            if d < 500:
                return "dn_0_500"
            if d < 1000:
                return "dn_500_1000"
            if d < 2000:
                return "dn_1000_2000"
            if d < 3000:
                return "dn_2000_3000"
            return None
        frac = (pos - asm_start) / float(span)
        if frac < 1.0 / 3.0:
            return "elem_5p"
        if frac < 2.0 / 3.0:
            return "elem_mid"
        return "elem_3p"
    else:
        # Element 5' end is at asm_end, 3' end is at asm_start
        if pos >= asm_end:
            d = pos - asm_end
            if d < 500:
                return "up_500_0"
            if d < 1000:
                return "up_1000_500"
            if d < 2000:
                return "up_2000_1000"
            if d < 3000:
                return "up_3000_2000"
            return None
        if pos < asm_start:
            d = asm_start - pos
            if d <= 500:
                return "dn_0_500"
            if d <= 1000:
                return "dn_500_1000"
            if d <= 2000:
                return "dn_1000_2000"
            if d <= 3000:
                return "dn_2000_3000"
            return None
        frac = (asm_end - pos) / float(span)
        if frac < 1.0 / 3.0:
            return "elem_5p"
        if frac < 2.0 / 3.0:
            return "elem_mid"
        return "elem_3p"


def _fetch_5mc_sample_worker(payload: Tuple[str, Dict[str, List[dict]], str]) -> Tuple[str, List[dict]]:
    """Fetch 11-zone 5mC methylation across priority leads for one HPRC Epigenome donor."""
    sid, hap_items, tmp_root = payload
    sub = os.path.join(tmp_root, f"m5c_{sid}")
    os.makedirs(sub, exist_ok=True)
    recs: List[dict] = []
    try:
        for hk in ("1", "2"):
            items = hap_items.get(hk, [])
            if not items:
                continue
            url = f"{HPRC_EPI_BASE}/{sid}/methylation.PacBio.hap{hk}.methylc.gz"
            tbi_local = os.path.join(sub, f"{sid}_h{hk}.methylc.gz.tbi")
            tb = None
            try:
                urllib.request.urlretrieve(url + ".tbi", tbi_local)
                tb = pysam.TabixFile(url, index=tbi_local)
                contigs = set(tb.contigs)
                for it in items:
                    ac = it["asm_chr"]
                    if ac not in contigs:
                        continue
                    ast, aen = it["asm_start"], it["asm_end"]
                    elem_on_asm = "+" if it["elem_strand"] == it["asm_strand"] else "-"
                    q_lo = max(0, ast - 3000)
                    q_hi = aen + 3000
                    sums = defaultdict(float)
                    cnts = defaultdict(int)
                    try:
                        for line in tb.fetch(ac, q_lo, q_hi):
                            parts = line.split("\t")
                            if len(parts) < 5:
                                continue
                            pos = int(parts[1])
                            val = float(parts[4])
                            if math.isnan(val):
                                continue
                            z = assign_11zone_bin(pos, ast, aen, elem_on_asm)
                            if z is not None:
                                sums[z] += val
                                cnts[z] += 1
                    except Exception:
                        continue
                    row = {
                        "label": it["label"],
                        "trait_id": it["trait_id"],
                        "sample_id": sid,
                        "hap": hk,
                        "allele": it["allele"],
                        "asm_span": it["asm_span"],
                    }
                    for z in ZONES_11:
                        row[z] = (sums[z] / cnts[z]) if cnts[z] >= 1 else float("nan")
                        row[f"n_{z}"] = cnts[z]
                    recs.append(row)
            except Exception:
                continue
            finally:
                if tb is not None:
                    try:
                        tb.close()
                    except Exception:
                        pass
    finally:
        shutil.rmtree(sub, ignore_errors=True)
    return sid, recs


def run_spatial_5mc_curves(lifted_obs_path: str, traits: Dict[str, dict], outdir: str) -> List[dict]:
    tid_to_lbl = {tid: lbl for lbl, tid in SPATIAL_5MC_LEADS}
    by_sample: Dict[str, Dict[str, List[dict]]] = defaultdict(lambda: defaultdict(list))
    with open_text(lifted_obs_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tid = row["trait_id"]
            if tid in tid_to_lbl:
                by_sample[row["sample_id"]][row["hap"]].append({
                    "label": tid_to_lbl[tid],
                    "trait_id": tid,
                    "allele": int(row["allele"]),
                    "asm_chr": row["asm_chr"],
                    "asm_start": int(row["asm_start"]),
                    "asm_end": int(row["asm_end"]),
                    "asm_span": int(row["asm_span"]),
                    "asm_strand": row["asm_strand"],
                    "elem_strand": traits.get(tid, {}).get("strand", "+"),
                })

    print(f"[laneM3-5mC] Fetching 11-zone 5mC profiles across {len(by_sample)} donors (16 threads)...", file=sys.stderr, flush=True)
    tmp_root = tempfile.mkdtemp(prefix="laneM3_5mc_")
    all_obs: List[dict] = []
    try:
        with ThreadPoolExecutor(max_workers=16) as ex:
            futs = {ex.submit(_fetch_5mc_sample_worker, (sid, dict(hmap), tmp_root)): sid for sid, hmap in sorted(by_sample.items())}
            done = 0
            for fut in as_completed(futs):
                done += 1
                _, recs = fut.result()
                all_obs.extend(recs)
                if done % 16 == 0 or done == len(by_sample):
                    print(f"[laneM3-5mC] Completed {done}/{len(by_sample)} donors (obs={len(all_obs)})", file=sys.stderr, flush=True)
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)

    # Compute paired heterozygote delta (allele1 - allele0) & mean a1/a0 across all 11 zones!
    by_lbl = defaultdict(list)
    for r in all_obs:
        by_lbl[r["label"]].append(r)

    summary_rows: List[dict] = []
    for lbl, tid in SPATIAL_5MC_LEADS:
        obs = by_lbl.get(lbl, [])
        by_s = defaultdict(dict)
        for o in obs:
            by_s[o["sample_id"]][o["hap"]] = o
        for z in ZONES_11:
            a1_vals = [o[z] for o in obs if o["allele"] == 1 and not math.isnan(o[z])]
            a0_vals = [o[z] for o in obs if o["allele"] == 0 and not math.isnan(o[z])]
            het_diffs = []
            for sid, hm in by_s.items():
                if "1" in hm and "2" in hm and (hm["1"]["allele"] + hm["2"]["allele"] == 1):
                    # Guard against HPRC R2 vs R3 hap1/hap2 phase switching on structural presence/absence loci:
                    # when the two native haplotypes differ by >=250 bp in lifted span, the longer span is the insertion (allele1).
                    sp1, sp2 = hm["1"]["asm_span"], hm["2"]["asm_span"]
                    if abs(sp1 - sp2) >= 250:
                        o1 = hm["1"] if sp1 > sp2 else hm["2"]
                        o0 = hm["2"] if sp1 > sp2 else hm["1"]
                    else:
                        o1 = hm["1"] if hm["1"]["allele"] == 1 else hm["2"]
                        o0 = hm["2"] if hm["1"]["allele"] == 1 else hm["1"]
                    if not math.isnan(o1[z]) and not math.isnan(o0[z]):
                        het_diffs.append(o1[z] - o0[z])
            p_het = stats.wilcoxon(het_diffs)[1] if len(het_diffs) >= 6 and any(abs(x) > 1e-8 for x in het_diffs) else float("nan")
            summary_rows.append({
                "label": lbl,
                "trait_id": tid,
                "zone": z,
                "n_a1": len(a1_vals),
                "n_a0": len(a0_vals),
                "mean_5mc_a1": round(float(np.mean(a1_vals)), 4) if a1_vals else float("nan"),
                "mean_5mc_a0": round(float(np.mean(a0_vals)), 4) if a0_vals else float("nan"),
                "n_het_pairs": len(het_diffs),
                "het_delta_5mc": round(float(np.mean(het_diffs)), 4) if het_diffs else float("nan"),
                "p_het_wilcoxon": p_het,
            })

    out_tsv = os.path.join(outdir, "laneM3_spatial_11zone_5mc_curves.tsv")
    with open(out_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in summary_rows:
            rf = dict(r)
            for k, v in r.items():
                if isinstance(v, float):
                    rf[k] = "NA" if math.isnan(v) else (f"{v:.3e}" if k == "p_het_wilcoxon" else f"{v:.4f}")
            w.writerow(rf)
    return summary_rows


def run_fire_peak_footprints(traits: Dict[str, dict], haps: Sequence[str], hap_geno: Dict[str, np.ndarray], outdir: str) -> dict:
    """Query exact Kopah FIRE open-chromatin peak positions & accessibility within +/-3 kb of flagship leads."""
    dh_idx = map_donor_hap_indices(haps)
    tmp_sub = tempfile.mkdtemp(prefix="laneM3_fire_")
    results = {}
    try:
        tbi_local = os.path.join(tmp_sub, "peaks-hg38.bed.gz.tbi")
        urllib.request.urlretrieve(FIRE_HG38_URL + ".tbi", tbi_local)
        tb = pysam.TabixFile(FIRE_HG38_URL, index=tbi_local)
        cols = list(tb.header)[-1].lstrip("#").strip().split("\t")
        ci = {c: i for i, c in enumerate(cols)}
        for lbl, tid in SPATIAL_5MC_LEADS:
            tr = traits.get(tid)
            if not tr or tid not in hap_geno:
                continue
            ch, st, en = tr["chrom"], int(tr["start"]), int(tr["end"])
            # Cluster FIRE peaks by 500-bp offset bin from element midpoint
            mid = 0.5 * (st + en)
            by_bin = defaultdict(lambda: {"a1_acc": [], "a0_acc": [], "hap_sel_n": 0, "offsets": []})
            try:
                for line in tb.fetch(ch, max(0, st - 3000), en + 3000):
                    p = line.split("\t")
                    if p[ci["is_primary_sample"]].upper() != "TRUE":
                        continue
                    ind = p[ci["Individual_ID"]]
                    h_raw = p[ci["Haplotype"]] if "Haplotype" in ci else ""
                    hk = "1" if ("1" in h_raw or "MAT" in h_raw.upper()) else ("2" if ("2" in h_raw or "PAT" in h_raw.upper()) else "")
                    if (ind, hk) not in dh_idx:
                        continue
                    al = int(hap_geno[tid][dh_idx[(ind, hk)]])
                    if al not in (0, 1):
                        continue
                    ps, pe = int(p[1]), int(p[2])
                    pm = 0.5 * (ps + pe)
                    off = int(round(pm - mid))
                    b = int(round(off / 500.0)) * 500
                    acc = float(p[ci["frac_accessible"]]) if "frac_accessible" in ci and p[ci["frac_accessible"]] != "NA" else float(p[ci["score"]]) if "score" in ci else 1.0
                    hs = p[ci["haplotype_distinct"]] if "haplotype_distinct" in ci else ""
                    by_bin[b]["offsets"].append(off)
                    if al == 1:
                        by_bin[b]["a1_acc"].append(acc)
                    else:
                        by_bin[b]["a0_acc"].append(acc)
                    if "selective" in hs.lower():
                        by_bin[b]["hap_sel_n"] += 1
            except Exception:
                pass
            bin_summ = []
            for b, d in sorted(by_bin.items()):
                bin_summ.append({
                    "offset_bin_bp": b,
                    "n_a1_peaks": len(d["a1_acc"]),
                    "mean_a1_acc": round(float(np.mean(d["a1_acc"])), 3) if d["a1_acc"] else 0.0,
                    "n_a0_peaks": len(d["a0_acc"]),
                    "mean_a0_acc": round(float(np.mean(d["a0_acc"])), 3) if d["a0_acc"] else 0.0,
                    "n_hap_selective_calls": d["hap_sel_n"],
                })
            results[lbl] = {"coords": f"{ch}:{st}-{en}", "fire_peak_bins_3kb": bin_summ}
        tb.close()
    finally:
        shutil.rmtree(tmp_sub, ignore_errors=True)
    return results


def run_kinnex_tss_tes_anatomy(lifted_obs_path: str, traits: Dict[str, dict], outdir: str) -> dict:
    """Inspect exact 5'-TSS and 3'-TES coordinates of true element-overlapping Kinnex BAM reads
    relative to each retroelement's 5' and 3' ends (oriented 5'->3' along the retroelement!).
    """
    bam_map = list_kopah_kinnex_bams()
    tid_to_lbl = {tid: lbl for lbl, tid in TSS_AUDIT_LEADS}
    by_sh: Dict[Tuple[str, str], List[dict]] = defaultdict(list)
    with open_text(lifted_obs_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tid = row["trait_id"]
            if tid in tid_to_lbl and (row["sample_id"], row["hap"]) in bam_map:
                by_sh[(row["sample_id"], row["hap"])].append({
                    "label": tid_to_lbl[tid],
                    "trait_id": tid,
                    "allele": int(row["allele"]),
                    "asm_chr": row["asm_chr"],
                    "asm_start": int(row["asm_start"]),
                    "asm_end": int(row["asm_end"]),
                    "asm_span": int(row["asm_span"]),
                    "asm_strand": row["asm_strand"],
                    "elem_strand": traits.get(tid, {}).get("strand", "+"),
                })

    # Query up to 16 BAMs with rich coverage across these 5 expressed loci!
    chosen_sh = sorted(by_sh.keys())[:16]
    print(f"[laneM3-TSS] Auditing exact 5'-TSS / 3'-TES coordinates across {len(chosen_sh)} Kopah Kinnex BAMs...", file=sys.stderr, flush=True)
    tmp_root = tempfile.mkdtemp(prefix="laneM3_tss_")

    tss_data: Dict[str, List[dict]] = defaultdict(list)

    def _worker(sh):
        sid, hk = sh
        sub = os.path.join(tmp_root, f"tss_{sid}_h{hk}")
        os.makedirs(sub, exist_ok=True)
        local_obs = []
        af = None
        try:
            url = bam_map[sh]
            bai = os.path.join(sub, "x.bai")
            urllib.request.urlretrieve(url + ".bai", bai)
            af = pysam.AlignmentFile(url, "rb", index_filename=bai)
            refs = set(af.references)
            for it in by_sh[sh]:
                ac = it["asm_chr"]
                if ac not in refs:
                    continue
                ast, aen = it["asm_start"], it["asm_end"]
                span = aen - ast
                elem_on_asm = "+" if it["elem_strand"] == it["asm_strand"] else "-"
                for rd in af.fetch(ac, max(0, ast - 2000), aen + 2000):
                    if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
                        continue
                    blks, intrs = extract_blocks_and_introns(rd)
                    int_bp = sum(max(0, min(be, aen) - max(bs, ast)) for bs, be in blks)
                    if int_bp < 100 or rd.mapping_quality < 20:
                        continue
                    r_st = "-" if rd.is_reverse else "+"
                    rel_st = "SENSE" if r_st == elem_on_asm else "ANTISENSE"
                    # Compute 5' TSS and 3' TES relative to retroelement 5' end (0 = elem 5' start, span = elem 3' end)
                    r_lo, r_hi = rd.reference_start, rd.reference_end
                    if elem_on_asm == "+":
                        tss_rel = (r_lo - ast) if not rd.is_reverse else (r_hi - ast)
                        tes_rel = (r_hi - ast) if not rd.is_reverse else (r_lo - ast)
                    else:
                        tss_rel = (aen - r_hi) if rd.is_reverse else (aen - r_lo)
                        tes_rel = (aen - r_lo) if rd.is_reverse else (aen - r_hi)
                    local_obs.append({
                        "label": it["label"],
                        "allele": it["allele"],
                        "span": span,
                        "rel_strand": rel_st,
                        "tss_rel_elem5p": tss_rel,
                        "tes_rel_elem5p": tes_rel,
                        "read_span_bp": r_hi - r_lo,
                        "n_exons": len(blks),
                        "int_bp": int_bp,
                    })
        except Exception:
            pass
        finally:
            if af is not None:
                try:
                    af.close()
                except Exception:
                    pass
            shutil.rmtree(sub, ignore_errors=True)
        return local_obs

    try:
        with ThreadPoolExecutor(max_workers=8) as ex:
            for obs in ex.map(_worker, chosen_sh):
                for r in obs:
                    tss_data[r["label"]].append(r)
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)

    summary = {}
    for lbl, _ in TSS_AUDIT_LEADS:
        recs = tss_data.get(lbl, [])
        sense = [r for r in recs if r["rel_strand"] == "SENSE"]
        anti = [r for r in recs if r["rel_strand"] == "ANTISENSE"]
        if not recs:
            summary[lbl] = {"n_unique_elem_reads": 0}
            continue
        span_med = int(np.median([r["span"] for r in recs]))
        def _summ_group(grp):
            if not grp:
                return None
            tsss = [r["tss_rel_elem5p"] for r in grp]
            tess = [r["tes_rel_elem5p"] for r in grp]
            n_init_upstream = sum(1 for x in tsss if x < -200)
            n_init_in_5p_ltr = sum(1 for x in tsss if -200 <= x <= 1000)
            n_init_internal = sum(1 for x in tsss if 1000 < x <= span_med)
            n_term_in_elem = sum(1 for x in tess if 0 <= x <= span_med + 200)
            n_term_downstream = sum(1 for x in tess if x > span_med + 200)
            return {
                "n_reads": len(grp),
                "n_spliced": sum(1 for r in grp if r["n_exons"] >= 2),
                "tss_quantiles_bp": np.quantile(tsss, [0.1, 0.25, 0.5, 0.75, 0.9]).astype(int).tolist(),
                "tes_quantiles_bp": np.quantile(tess, [0.1, 0.25, 0.5, 0.75, 0.9]).astype(int).tolist(),
                "n_init_upstream_gt200bp": n_init_upstream,
                "n_init_in_5p_region": n_init_in_5p_ltr,
                "n_init_internal_body": n_init_internal,
                "n_term_within_elem": n_term_in_elem,
                "n_term_downstream_host": n_term_downstream,
            }
        summary[lbl] = {
            "elem_span_median_bp": span_med,
            "n_unique_elem_reads": len(recs),
            "sense_anatomy": _summ_group(sense),
            "antisense_anatomy": _summ_group(anti),
        }
    return summary


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Lane M3: 11-zone 5mC spreading, FIRE footprints, and Kinnex TSS/TES anatomy.")
    ap.add_argument("--traits-catalog", required=True)
    ap.add_argument("--hap-genotypes", required=True)
    ap.add_argument("--donor-metadata", required=True)
    ap.add_argument("--lifted-obs", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)
    traits, haps, hap_geno, _ = load_traits_and_haplotypes(
        args.traits_catalog, args.hap_genotypes, args.donor_metadata
    )

    spatial_rows = run_spatial_5mc_curves(args.lifted_obs, traits, args.outdir)
    fire_res = run_fire_peak_footprints(traits, haps, hap_geno, args.outdir)
    tss_res = run_kinnex_tss_tes_anatomy(args.lifted_obs, traits, args.outdir)

    with open(os.path.join(args.outdir, "laneM3_mechanistic_epigenome_summary.json"), "w") as f:
        json.dump({
            "n_spatial_5mc_zone_rows": len(spatial_rows),
            "fire_peak_footprints": fire_res,
            "kinnex_tss_tes_anatomy": tss_res,
        }, f, indent=2)
    print("[laneM3] DONE.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
