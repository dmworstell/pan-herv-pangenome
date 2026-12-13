#!/usr/bin/env python3
"""Lane M1: Complete 217-locus POLYMORPHIC_SOLO_LTR DNA sequence-purity & structural audit.

Separates genuine canonical retroviral solo-LTR insertions (bimodal, non-tandem, 200-1500 bp,
canonical TG..CA termini and/or 4-8 bp TSD) from:
  - LTR-adjacent hyperpolymorphic VNTRs (high tandem-repeat periodicity or multimodal ladder,
    e.g., POLYLTR_LTR10A_chr19_2817464 57-bp VNTR),
  - Large non-LTR structural insertions or proviral expansions (>1600 bp,
    e.g., POLYLTR_THE1B_chr9_101358787 +9.57 kb SV),
  - Small indels or fragments (<200 bp).

Cross-joins the purified 217-locus classification against GWAS, MAGE eQTL/sQTL, and HPRC 5mC hits.
"""

from __future__ import annotations

import argparse
import csv
import difflib
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from pan_herv.functional.conditional_finemap_sololtr import revcomp
from pan_herv.functional.direct_expression_phenotype_screen import open_text


HML2_LTR5HS_SIG = "TGTGGGGAAAAGCAAG"
HML2_LTR5HS_SIG_RC = revcomp(HML2_LTR5HS_SIG)


def compute_tandem_periodicity(seq: str, min_period: int = 10, max_period: int = 80) -> Tuple[int, float]:
    """Return (best_period_bp, max_self_similarity_fraction) across periods [min_period..max_period]."""
    s = seq.upper()
    n = len(s)
    if n < 2 * min_period:
        return (0, 0.0)
    best_p = 0
    best_f = 0.0
    hi = min(max_period, n // 2)
    for per in range(min_period, hi + 1):
        denom = n - per
        matches = sum(1 for i in range(denom) if s[i] == s[i + per])
        frac = matches / float(denom)
        if frac > best_f:
            best_f = frac
            best_p = per
    return (best_p, round(best_f, 4))


def count_span_delta_modes(deltas: Sequence[int], bin_bp: int = 25, min_haps: int = 10) -> Tuple[int, List[Tuple[int, int]]]:
    """Count distinct span_delta modes (merging adjacent populated bins within 2*bin_bp)."""
    if not deltas:
        return (0, [])
    bins = Counter(int(round(d / float(bin_bp))) * bin_bp for d in deltas)
    sig_bins = sorted([(b, c) for b, c in bins.items() if c >= min_haps])
    if not sig_bins:
        # Fallback for low-MAF loci (at least 3 haps)
        sig_bins = sorted([(b, c) for b, c in bins.items() if c >= 3])
    clusters: List[List[Tuple[int, int]]] = []
    for b, c in sig_bins:
        if not clusters or b - clusters[-1][-1][0] > 2 * bin_bp:
            clusters.append([(b, c)])
        else:
            clusters[-1].append((b, c))
    modes = []
    for cl in clusters:
        tot = sum(c for _, c in cl)
        peak_b = max(cl, key=lambda x: x[1])[0]
        modes.append((peak_b, tot))
    modes.sort(key=lambda x: -x[1])
    return (len(modes), modes)


def _anchor_trim_pair(m0: str, m1: str, k: int = 31) -> Tuple[str, str]:
    """Shrink long homologous flanking sequences down to the exact divergent core using k-mer anchors.

    Makes SequenceMatcher O(L_ins^2) instead of O(L_slice^2) on 20-40 kb slices while keeping
    >=80 bp of exact homologous context on both sides for TSD and TG..CA boundary detection.
    """
    if max(len(m0), len(m1)) <= 3500:
        return m0, m1
    # Build k-mer index on shorter string (m0) with stride 15 bp for speed
    idx0: Dict[str, int] = {}
    for p in range(0, len(m0) - k + 1, 15):
        km = m0[p : p + k]
        if km not in idx0:
            idx0[km] = p
        else:
            idx0[km] = -1  # non-unique

    # Walk from left to find last collinear unique anchor before the big gap
    lo0, lo1 = 0, 0
    for p1 in range(0, len(m1) - k + 1, 15):
        p0 = idx0.get(m1[p1 : p1 + k], -1)
        if p0 >= 0 and abs((p1 - lo1) - (p0 - lo0)) <= 40:
            lo0, lo1 = p0, p1
        elif p1 - lo1 > 200:
            break

    # Walk from right to find first collinear unique anchor after the big gap
    hi0, hi1 = len(m0), len(m1)
    for p1 in range(len(m1) - k, lo1, -15):
        p0 = idx0.get(m1[p1 : p1 + k], -1)
        if p0 >= lo0 and abs((hi1 - p1) - (hi0 - p0)) <= 40:
            hi0, hi1 = p0 + k, p1 + k
        elif hi1 - p1 > 200:
            break

    pad = 120
    a0, b0 = max(0, lo0 - pad), min(len(m0), hi0 + pad)
    a1, b1 = max(0, lo1 - pad), min(len(m1), hi1 + pad)
    if b0 > a0 and b1 > a1:
        return m0[a0:b0], m1[a1:b1]
    return m0, m1


def inspect_inserted_sequence(seq_present: str, seq_empty: str) -> dict:
    """Align trimmed present vs empty slices and extract the primary net insertion, TSD, TG..CA, and periodicity."""
    sp = seq_present.upper()
    se = seq_empty.upper()
    trim = 1800 if min(len(sp), len(se)) > 4200 else (500 if min(len(sp), len(se)) > 1500 else 0)
    m1 = sp[trim : len(sp) - trim] if trim > 0 else sp
    m0 = se[trim : len(se) - trim] if trim > 0 else se
    m0, m1 = _anchor_trim_pair(m0, m1)

    # Fast path for huge SVs (>4.5 kb trimmed core): avoid O(N^2) difflib and inspect unmatched middle directly!
    if max(len(m0), len(m1)) > 4500:
        net_est = len(sp) - len(se)
        mid_ins = m1[120 : len(m1) - 120] if len(m1) > 300 else m1
        per_bp, per_sim = compute_tandem_periodicity(mid_ins[:2000])
        gc = (mid_ins.count("G") + mid_ins.count("C")) / float(len(mid_ins)) if mid_ins else float("nan")
        return {
            "n_ins_blocks": 1,
            "total_net_ins_bp": net_est,
            "primary_ins_bp": max(abs(net_est), len(mid_ins) - len(m0)),
            "pure_elem_bp": abs(net_est),
            "tandem_period_bp": per_bp,
            "tandem_self_sim": per_sim,
            "tsd": "",
            "tg_ca_termini": "none",
            "gc_frac": round(gc, 4) if not math.isnan(gc) else float("nan"),
            "cpg_count": mid_ins.count("CG"),
            "hml2_ltr5hs_sig": (HML2_LTR5HS_SIG in mid_ins) or (HML2_LTR5HS_SIG_RC in mid_ins),
            "ins_5p_25bp": mid_ins[:25],
            "ins_3p_25bp": mid_ins[-25:],
        }

    sm = difflib.SequenceMatcher(None, m0, m1, autojunk=False)
    blocks = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        net = (j2 - j1) - (i2 - i1)
        if tag in ("insert", "replace") and net >= 20:
            blocks.append((net, tag, i1, i2, j1, j2, m1[j1:j2], m0[i1:i2]))

    if not blocks:
        return {
            "n_ins_blocks": 0,
            "total_net_ins_bp": len(sp) - len(se),
            "primary_ins_bp": 0,
            "tandem_period_bp": 0,
            "tandem_self_sim": 0.0,
            "tsd": "",
            "tg_ca_termini": "none",
            "gc_frac": float("nan"),
            "cpg_count": 0,
            "hml2_ltr5hs_sig": False,
            "ins_5p_25bp": "",
            "ins_3p_25bp": "",
        }

    blocks.sort(key=lambda x: -x[0])
    total_net = sum(b[0] for b in blocks)
    net, tag, i1, i2, j1, j2, ins_s, del_s = blocks[0]
    left_ctx = m1[max(0, j1 - 15) : j1]
    right_ctx = m1[j2 : min(len(m1), j2 + 15)]

    # Check tandem periodicity on the primary inserted block (cap at first 2000 bp for speed on huge SVs)
    per_bp, per_sim = compute_tandem_periodicity(ins_s[:2000])

    # First try canonical retroviral 5'-TG...CA-3' termini with exact flanking TSD (4-8 bp),
    # allowing +/- 8 bp shift across TSD repeat boundary so we never steal the terminal 'A' of CA!
    tsd = ""
    pure = ins_s
    tg_ca = "none"
    for sh in range(-8, 9):
        a = j1 + sh
        b = j2 + sh
        # Pure element length is ins_len - tsd_len; check shifts for TSD length 4..8
        for tk in (6, 5, 4, 7, 8):
            for (el_a, el_b, tsd_a, tsd_b) in [
                (a, b - tk, a - tk, b - tk),      # TSD is on right end of inserted block
                (a + tk, b, a, b),                # TSD is on left end of inserted block
            ]:
                if 0 <= tsd_a and el_a < el_b and tsd_b + tk <= len(m1) and (el_b - el_a) >= 50:
                    if m1[tsd_a : tsd_a + tk] == m1[tsd_b : tsd_b + tk]:
                        cand = m1[el_a:el_b]
                        is_f = cand.startswith("TG") and cand.endswith("CA")
                        is_r = (not is_f) and revcomp(cand).startswith("TG") and revcomp(cand).endswith("CA")
                        if is_f or is_r:
                            tsd = m1[tsd_a : tsd_a + tk]
                            pure = cand
                            tg_ca = "TG..CA_fwd" if is_f else "TG..CA_rev"
                            break
            if tg_ca != "none":
                break
        if tg_ca != "none":
            break

    # Fallback: generic flanking TSD (4-10 bp) if termini are degraded/non-canonical
    if tg_ca == "none":
        for tk in range(10, 3, -1):
            if len(ins_s) >= tk + 20 and len(left_ctx) >= tk and ins_s[-tk:] == left_ctx[-tk:]:
                tsd = ins_s[-tk:]
                pure = ins_s[:-tk]
                break
            if len(ins_s) >= tk + 20 and len(right_ctx) >= tk and ins_s[:tk] == right_ctx[:tk]:
                tsd = ins_s[:tk]
                pure = ins_s[tk:]
                break
        if len(pure) >= 50:
            if pure.startswith("TG") and pure.endswith("CA"):
                tg_ca = "TG..CA_fwd"
            elif revcomp(pure).startswith("TG") and revcomp(pure).endswith("CA"):
                tg_ca = "TG..CA_rev"

    el_len = len(pure)
    gc = (pure.count("G") + pure.count("C")) / float(el_len) if el_len > 0 else float("nan")
    cpg = pure.count("CG")
    hml2_sig = (HML2_LTR5HS_SIG in pure) or (HML2_LTR5HS_SIG_RC in pure)

    return {
        "n_ins_blocks": len(blocks),
        "total_net_ins_bp": total_net,
        "primary_ins_bp": len(ins_s),
        "pure_elem_bp": el_len,
        "tandem_period_bp": per_bp,
        "tandem_self_sim": per_sim,
        "tsd": tsd,
        "tg_ca_termini": tg_ca,
        "gc_frac": round(gc, 4) if not math.isnan(gc) else float("nan"),
        "cpg_count": cpg,
        "hml2_ltr5hs_sig": hml2_sig,
        "ins_5p_25bp": pure[:25],
        "ins_3p_25bp": pure[-25:],
    }


def classify_sololtr_purity(
    n_modes: int,
    q90_minus_q10_bp: int,
    net_ins_bp: int,
    primary_ins_bp: int,
    tandem_self_sim: float,
    tsd: str,
    tg_ca: str,
    hml2_sig: bool,
    n_ins_blocks: int,
) -> str:
    """Deterministic sequence-purity classification for a candidate polymorphic solo-LTR locus."""
    eff_len = primary_ins_bp if primary_ins_bp > 0 else abs(net_ins_bp)
    # 1. Tandem-repeat / VNTR check first!
    if tandem_self_sim >= 0.65:
        return "LTR_ADJACENT_VNTR"
    if n_modes >= 4 and (tandem_self_sim >= 0.50 or n_ins_blocks >= 2):
        return "LTR_ADJACENT_VNTR"
    # 2. Large SV or full provirus (>1,600 bp)
    if eff_len > 1600 or q90_minus_q10_bp > 1800:
        return "LARGE_SV_OR_PROVIRUS"
    # 3. Small indel / fragment (<200 bp)
    if eff_len < 200:
        return "SMALL_INDEL_OR_FRAGMENT"
    # 4. Canonical solo-LTR (200-1600 bp, non-tandem, <=3 modes)
    if n_modes <= 3 and tandem_self_sim < 0.60:
        if tg_ca != "none" or len(tsd) >= 4 or hml2_sig:
            return "CANONICAL_SOLO_LTR_HIGH"
        return "CANONICAL_SOLO_LTR_LIKELY"
    return "COMPLEX_OR_MULTIMODAL"


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Lane M1: Complete 217-locus POLYMORPHIC_SOLO_LTR purity audit.")
    ap.add_argument("--traits-catalog", required=True)
    ap.add_argument("--extraction-manifest", required=True)
    ap.add_argument("--gwas-hits", required=True)
    ap.add_argument("--eqtl-hits", required=True)
    ap.add_argument("--sqtl-hits", required=True)
    ap.add_argument("--meth-summary", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)

    # 1. Load all POLYMORPHIC_SOLO_LTR traits
    solo_traits: List[dict] = []
    with open_text(args.traits_catalog) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["trait_category"] == "POLYMORPHIC_SOLO_LTR":
                solo_traits.append(row)
    wanted_loci = {r["locus_id"] for r in solo_traits}
    print(f"[laneM1] Loaded {len(solo_traits)} POLYMORPHIC_SOLO_LTR traits ({len(wanted_loci)} unique loci)", file=sys.stderr)

    # 2. Index functional hits per trait_id
    gwas_cnt = Counter()
    with open_text(args.gwas_hits) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("ld_tier") == "GOLD" and row.get("gw_sig") == "1":
                gwas_cnt[row["trait_id"]] += 1
    eqtl_genes = defaultdict(set)
    with open_text(args.eqtl_hits) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("ld_tier") in ("GOLD", "SILVER"):
                eqtl_genes[row["trait_id"]].add(row["mage_gene_symbol"])
    sqtl_genes = defaultdict(set)
    with open_text(args.sqtl_hits) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("ld_tier") in ("GOLD", "SILVER"):
                sqtl_genes[row["trait_id"]].add(row["mage_gene_symbol"])
    meth_map = {}
    with open_text(args.meth_summary) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            meth_map[row["trait_id"]] = row

    # 3. Single-pass scan of extraction manifest for wanted solo-LTR loci
    by_locus: Dict[str, List[dict]] = defaultdict(list)
    with open_text(args.extraction_manifest) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["locus_id"] in wanted_loci:
                by_locus[row["locus_id"]].append(row)

    # Select one clean (present, empty) pair per locus and batch-read their FASTA slices!
    pair_by_locus: Dict[str, Tuple[dict, dict]] = {}
    stats_by_locus: Dict[str, dict] = {}
    wanted_by_file: Dict[str, List[Tuple[str, str, str]]] = defaultdict(list)  # fasta_path -> [(locus_id, 'pres'|'empt', seq_key)]

    for lid in sorted(wanted_loci):
        rows = by_locus.get(lid, [])
        ok_rows = [r for r in rows if r["extraction_status"] == "OK" and os.path.exists(r["fasta_path"])]
        ab_rows = [r for r in rows if r["extraction_status"] == "Insertion_Absent" and os.path.exists(r["fasta_path"])]
        deltas = sorted(int(r["span_delta"]) for r in ok_rows + ab_rows)
        n_modes, modes = count_span_delta_modes(deltas)
        q10 = int(np.quantile(deltas, 0.10)) if deltas else 0
        q50 = int(np.quantile(deltas, 0.50)) if deltas else 0
        q90 = int(np.quantile(deltas, 0.90)) if deltas else 0
        med_ok = int(np.median([int(r["span_delta"]) for r in ok_rows])) if ok_rows else 0
        med_ab = int(np.median([int(r["span_delta"]) for r in ab_rows])) if ab_rows else 0

        stats_by_locus[lid] = {
            "n_ok": len(ok_rows),
            "n_absent": len(ab_rows),
            "n_modes": n_modes,
            "top_modes": ";".join(f"{b}bp(n={c})" for b, c in modes[:5]),
            "q10_delta": q10,
            "q50_delta": q50,
            "q90_delta": q90,
            "med_ok_minus_ab": med_ok - med_ab,
        }

        # Pick representative present & empty rows closest to their respective group medians (preferring a heterozygous donor!)
        by_s = defaultdict(list)
        for r in ok_rows + ab_rows:
            by_s[r["sample_id"]].append(r)
        best_pair = None
        best_score = 10**9
        for sid, srows in by_s.items():
            s_ok = [r for r in srows if r["extraction_status"] == "OK"]
            s_ab = [r for r in srows if r["extraction_status"] == "Insertion_Absent"]
            if s_ok and s_ab:
                r1 = min(s_ok, key=lambda r: abs(int(r["span_delta"]) - med_ok))
                r0 = min(s_ab, key=lambda r: abs(int(r["span_delta"]) - med_ab))
                sc = abs(int(r1["span_delta"]) - med_ok) + abs(int(r0["span_delta"]) - med_ab)
                if sc < best_score:
                    best_score = sc
                    best_pair = (r1, r0)
        if not best_pair and ok_rows and ab_rows:
            r1 = min(ok_rows, key=lambda r: abs(int(r["span_delta"]) - med_ok))
            r0 = min(ab_rows, key=lambda r: abs(int(r["span_delta"]) - med_ab))
            best_pair = (r1, r0)
        if best_pair:
            pair_by_locus[lid] = best_pair
            wanted_by_file[best_pair[0]["fasta_path"]].append((lid, "pres", best_pair[0]["seq_header"].split()[0]))
            wanted_by_file[best_pair[1]["fasta_path"]].append((lid, "empt", best_pair[1]["seq_header"].split()[0]))

    print(f"[laneM1] Reading representative slices from {len(wanted_by_file)} FASTA files...", file=sys.stderr, flush=True)
    seqs_loaded: Dict[Tuple[str, str], str] = {}
    for fpath, reqs in wanted_by_file.items():
        need = {k for _, _, k in reqs}
        found = {}
        cur = None
        chunks = []
        with open(fpath, "r") as fh:
            for line in fh:
                if line.startswith(">"):
                    if cur in need:
                        found[cur] = "".join(chunks)
                    cur = line[1:].strip().split()[0]
                    chunks = []
                elif cur in need:
                    chunks.append(line.strip())
            if cur in need:
                found[cur] = "".join(chunks)
        for lid, side, k in reqs:
            if k in found:
                seqs_loaded[(lid, side)] = found[k]

    # 4. Run exact sequence-diff & purity classification across all 217 traits
    out_rows: List[dict] = []
    class_counts = Counter()
    gwas_by_class = Counter()
    qtl_by_class = Counter()
    meth_by_class = Counter()

    for tr in solo_traits:
        tid = tr["trait_id"]
        lid = tr["locus_id"]
        st = stats_by_locus.get(lid, {"n_ok": 0, "n_absent": 0, "n_modes": 0, "top_modes": "", "q10_delta": 0, "q50_delta": 0, "q90_delta": 0, "med_ok_minus_ab": 0})
        s1 = seqs_loaded.get((lid, "pres"), "")
        s0 = seqs_loaded.get((lid, "empt"), "")

        if s1 and s0:
            diff = inspect_inserted_sequence(s1, s0)
            pclass = classify_sololtr_purity(
                st["n_modes"],
                st["q90_delta"] - st["q10_delta"],
                diff["total_net_ins_bp"],
                diff["primary_ins_bp"],
                diff["tandem_self_sim"],
                diff["tsd"],
                diff["tg_ca_termini"],
                diff["hml2_ltr5hs_sig"],
                diff["n_ins_blocks"],
            )
            p_hap = pair_by_locus[lid][0]["id_full"]
            e_hap = pair_by_locus[lid][1]["id_full"]
        else:
            diff = {
                "n_ins_blocks": 0, "total_net_ins_bp": st["med_ok_minus_ab"], "primary_ins_bp": 0,
                "pure_elem_bp": 0, "tandem_period_bp": 0, "tandem_self_sim": 0.0,
                "tsd": "", "tg_ca_termini": "none", "gc_frac": float("nan"), "cpg_count": 0,
                "hml2_ltr5hs_sig": False, "ins_5p_25bp": "", "ins_3p_25bp": "",
            }
            pclass = "UNRESOLVED_OR_COMPLEX"
            p_hap = e_hap = "NA"

        n_gw = gwas_cnt.get(tid, 0)
        eq_g = sorted(eqtl_genes.get(tid, set()))
        sq_g = sorted(sqtl_genes.get(tid, set()))
        mr = meth_map.get(tid, {})
        het_d5mc = mr.get("het_delta_5mc_flank", "NA")
        q_5mc = mr.get("q_bh_het_flank", "NA")

        class_counts[pclass] += 1
        if n_gw > 0:
            gwas_by_class[pclass] += 1
        if eq_g or sq_g:
            qtl_by_class[pclass] += 1
        if q_5mc != "NA" and float(q_5mc) < 0.05:
            meth_by_class[pclass] += 1

        out_rows.append({
            "trait_id": tid,
            "locus_id": lid,
            "chrom": tr["chrom"],
            "start": tr["start"],
            "end": tr["end"],
            "family": tr["family"],
            "subfamily": tr["subfamily"],
            "af_allele1": tr["af_allele1"],
            "purity_class": pclass,
            "n_ok": st["n_ok"],
            "n_absent": st["n_absent"],
            "n_span_modes": st["n_modes"],
            "top_span_modes": st["top_modes"],
            "med_ok_minus_ab_bp": st["med_ok_minus_ab"],
            "primary_ins_bp": diff["primary_ins_bp"],
            "pure_elem_bp": diff.get("pure_elem_bp", 0),
            "tandem_period_bp": diff["tandem_period_bp"],
            "tandem_self_sim": diff["tandem_self_sim"],
            "tsd": diff["tsd"] or "none",
            "tg_ca_termini": diff["tg_ca_termini"],
            "gc_frac": "NA" if isinstance(diff["gc_frac"], float) and math.isnan(diff["gc_frac"]) else diff["gc_frac"],
            "cpg_count": diff["cpg_count"],
            "hml2_ltr5hs_sig": int(diff["hml2_ltr5hs_sig"]),
            "n_gwas_gold": n_gw,
            "mage_eqtl_genes": ";".join(eq_g) or "none",
            "mage_sqtl_genes": ";".join(sq_g) or "none",
            "het_delta_5mc_flank": het_d5mc,
            "q_bh_het_flank_5mc": q_5mc,
            "rep_present_hap": p_hap,
            "rep_empty_hap": e_hap,
        })

    # Sort: functional hits first, then canonical purity
    out_rows.sort(key=lambda r: (
        -(1 if (r["n_gwas_gold"] > 0 or r["mage_eqtl_genes"] != "none" or r["mage_sqtl_genes"] != "none") else 0),
        -r["n_gwas_gold"],
        r["purity_class"],
        r["chrom"],
        int(r["start"]),
    ))

    out_tsv = os.path.join(args.outdir, "sololtr_purity_audit_217.tsv")
    with open(out_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)

    summary = {
        "n_total_sololtr_traits": len(out_rows),
        "purity_class_counts": dict(class_counts),
        "gwas_gold_loci_by_class": dict(gwas_by_class),
        "mage_qtl_loci_by_class": dict(qtl_by_class),
        "het_5mc_q005_loci_by_class": dict(meth_by_class),
        "functional_loci_reclassified_non_canonical": [
            {
                "trait_id": r["trait_id"],
                "purity_class": r["purity_class"],
                "primary_ins_bp": r["primary_ins_bp"],
                "tandem_period_bp": r["tandem_period_bp"],
                "tandem_self_sim": r["tandem_self_sim"],
                "n_gwas_gold": r["n_gwas_gold"],
                "eqtl": r["mage_eqtl_genes"],
                "sqtl": r["mage_sqtl_genes"],
                "het_5mc": r["het_delta_5mc_flank"],
            }
            for r in out_rows
            if r["purity_class"] not in ("CANONICAL_SOLO_LTR_HIGH", "CANONICAL_SOLO_LTR_LIKELY")
            and (r["n_gwas_gold"] > 0 or r["mage_eqtl_genes"] != "none" or r["mage_sqtl_genes"] != "none" or (r["q_bh_het_flank_5mc"] != "NA" and float(r["q_bh_het_flank_5mc"]) < 0.05))
        ],
        "canonical_functional_sololtrs": [
            {
                "trait_id": r["trait_id"],
                "family": r["family"],
                "subfamily": r["subfamily"],
                "purity_class": r["purity_class"],
                "pure_elem_bp": r["pure_elem_bp"],
                "tsd": r["tsd"],
                "tg_ca": r["tg_ca_termini"],
                "cpg_count": r["cpg_count"],
                "n_gwas_gold": r["n_gwas_gold"],
                "eqtl": r["mage_eqtl_genes"],
                "sqtl": r["mage_sqtl_genes"],
                "het_5mc": r["het_delta_5mc_flank"],
            }
            for r in out_rows
            if r["purity_class"] in ("CANONICAL_SOLO_LTR_HIGH", "CANONICAL_SOLO_LTR_LIKELY")
            and (r["n_gwas_gold"] > 0 or r["mage_eqtl_genes"] != "none" or r["mage_sqtl_genes"] != "none" or (r["q_bh_het_flank_5mc"] != "NA" and float(r["q_bh_het_flank_5mc"]) < 0.05))
        ],
    }
    with open(os.path.join(args.outdir, "sololtr_purity_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps({k: v for k, v in summary.items() if k not in ("functional_loci_reclassified_non_canonical", "canonical_functional_sololtrs")}, indent=2), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
