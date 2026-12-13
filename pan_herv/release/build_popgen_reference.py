#!/usr/bin/env python3
"""Build the Pan-HERV & Human Retroelement Population Genetic Variation Reference (v1.0).

Computes full 5-superpopulation allele frequencies (AFR, AMR, EAS, EUR, SAS), Bhatia/Hudson
unbiased pairwise & global F_ST, observed/expected heterozygosity, Wigginton exact autosomal
Hardy-Weinberg Equilibrium p-values, 1KGP 30x tag-SNP LD cross-references, and multi-omic
functional/epigenetic annotations across all 377 HPRC R2+R3 donors (754 phased haplotypes).

Outputs:
  - 11 structured TSV reference tables under <outdir>/tables/
  - Phased 377-donor VCF 4.2 (<outdir>/genomic_tracks/pan_herv_v1.0_polymorphic_traits_GRCh38.vcf.gz)
  - Color-coded UCSC/IGV BED9 track (<outdir>/genomic_tracks/pan_herv_v1.0_all_loci_GRCh38.bed.gz)
  - Reconciliation summary JSON (<outdir>/reference_build_summary.json)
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
from collections import Counter, defaultdict
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
CHROM_ORDER = {f"chr{i}": i for i in range(1, 23)}
CHROM_ORDER.update({"chrX": 23, "chrY": 24, "chrM": 25})
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def chrom_sort_key(chrom: str, start: int = 0) -> Tuple[int, str, int]:
    return (CHROM_ORDER.get(chrom, 99), chrom, int(start))


def hudson_fst_pair(p1: float, n1: int, p2: float, n2: int) -> float:
    """Bhatia et al. (2013) unbiased Hudson pairwise F_ST estimator, floored at 0.0."""
    if n1 < 2 or n2 < 2:
        return float("nan")
    num = (p1 - p2) ** 2 - (p1 * (1.0 - p1)) / (n1 - 1.0) - (p2 * (1.0 - p2)) / (n2 - 1.0)
    den = p1 * (1.0 - p2) + p2 * (1.0 - p1)
    if den <= 1e-12:
        return 0.0
    return max(0.0, min(1.0, num / den))


def compute_superpop_fst(pop_counts: Dict[str, Tuple[int, int]]) -> Tuple[float, float, str]:
    """Return (global_mean_hudson_fst, max_pairwise_fst, max_pair_label) across SUPERPOPS.
    pop_counts maps superpop -> (n_allele1, n_called_haps).
    """
    valid = [(sp, c1 / float(nt), nt) for sp, (c1, nt) in pop_counts.items() if nt >= 10]
    if len(valid) < 2:
        return (float("nan"), float("nan"), "NA")
    # Bhatia multi-population F_ST = ratio of average numerator / average denominator across all pairs
    num_sum = 0.0
    den_sum = 0.0
    max_fst = -1.0
    max_pair = "NA"
    for i in range(len(valid)):
        sp1, p1, n1 = valid[i]
        for j in range(i + 1, len(valid)):
            sp2, p2, n2 = valid[j]
            num = (p1 - p2) ** 2 - (p1 * (1.0 - p1)) / (n1 - 1.0) - (p2 * (1.0 - p2)) / (n2 - 1.0)
            den = p1 * (1.0 - p2) + p2 * (1.0 - p1)
            num_sum += num
            den_sum += den
            pf = max(0.0, min(1.0, num / den)) if den > 1e-12 else 0.0
            if pf > max_fst:
                max_fst = pf
                max_pair = f"{sp1}-{sp2}"
    glob_fst = max(0.0, min(1.0, num_sum / den_sum)) if den_sum > 1e-12 else 0.0
    return (glob_fst, max(0.0, max_fst), max_pair)


def wigginton_hwe_exact(obs_het: int, obs_hom1: int, obs_hom2: int) -> float:
    """Exact autosomal Hardy-Weinberg Equilibrium p-value (Wigginton, Cutler & Abecasis 2005)."""
    if obs_het < 0 or obs_hom1 < 0 or obs_hom2 < 0:
        return float("nan")
    obs_homr = min(obs_hom1, obs_hom2)
    obs_homc = max(obs_hom1, obs_hom2)
    rare_copies = 2 * obs_homr + obs_het
    genotypes = obs_het + obs_homc + obs_homr
    if genotypes == 0 or rare_copies == 0:
        return 1.0

    het_probs = [0.0] * (rare_copies + 1)
    mid = int(rare_copies * (2 * genotypes - rare_copies) / (2 * genotypes))
    if (rare_copies % 2) != (mid % 2):
        mid += 1
    if mid > rare_copies:
        mid -= 2

    curr_hets = mid
    curr_homr = (rare_copies - mid) // 2
    curr_homc = genotypes - curr_hets - curr_homr
    het_probs[mid] = 1.0
    total = 1.0

    c_h, c_r, c_c = curr_hets, curr_homr, curr_homc
    while c_h > 1:
        het_probs[c_h - 2] = het_probs[c_h] * c_h * (c_h - 1.0) / (4.0 * (c_r + 1.0) * (c_c + 1.0))
        total += het_probs[c_h - 2]
        c_h -= 2
        c_r += 1
        c_c += 1

    c_h, c_r, c_c = curr_hets, curr_homr, curr_homc
    while c_h <= rare_copies - 2:
        het_probs[c_h + 2] = het_probs[c_h] * 4.0 * c_r * c_c / ((c_h + 2.0) * (c_h + 1.0))
        total += het_probs[c_h + 2]
        c_h += 2
        c_r -= 1
        c_c -= 1

    if total <= 0:
        return 1.0
    target = het_probs[obs_het]
    p_hwe = sum(p for p in het_probs if p <= target * (1.0 + 1e-12)) / total
    return min(1.0, max(0.0, p_hwe))


def classify_pop_specificity(af_by_sp: Dict[str, float]) -> Tuple[float, str]:
    """Classify population differentiation pattern from superpopulation allele frequencies."""
    vals = [(sp, af) for sp, af in af_by_sp.items() if not math.isnan(af)]
    if len(vals) < 2:
        return (float("nan"), "insufficient_data")
    vals.sort(key=lambda x: x[1])
    min_sp, min_af = vals[0]
    max_sp, max_af = vals[-1]
    diff = max_af - min_af
    other_max = vals[-2][1]
    if max_af >= 0.02 and other_max < 0.005:
        return (diff, f"{max_sp}-private")
    if diff >= 0.25:
        return (diff, f"{max_sp}-enriched_high")
    if diff >= 0.12:
        return (diff, f"{max_sp}-enriched")
    return (diff, "shared_cosmopolitan")


def bed9_color_for_locus(element_class: str, family: str, subfamily: str, is_poly: bool, is_sololtr: bool) -> str:
    """Return UCSC/IGV RGB color string for a locus in the BED9 track."""
    if not is_poly:
        return "148,163,184"  # slate grey (fixed / monomorphic)
    if is_sololtr:
        return "217,119,6"    # amber (polymorphic solo-LTR)
    if element_class == "LTR_Retrotransposon_Metaviridae":
        return "109,76,158"   # purple (domesticated PNMA/RTL/ARC)
    if family == "HML-2" or subfamily in ("HML-2", "LTR5_Hs"):
        return "192,57,43"    # crimson (polymorphic HML-2)
    if element_class == "NonLTR_Retrotransposon_LINE1":
        return "31,138,112"   # teal (polymorphic LINE-1)
    return "29,91,155"        # deep blue (other polymorphic HERVs)


def vcf_symbolic_alt(trait_category: str, element_class: str) -> str:
    if trait_category == "POLYMORPHIC_SOLO_LTR":
        return "<INS:ME:SOLOLTR>"
    if trait_category == "HERV_PROVIRUS_STRUCTURAL":
        return "<INS:ME:HERV>"
    if element_class == "NonLTR_Retrotransposon_LINE1":
        return "<VAR:ME:LINE1_ORF>"
    if element_class == "LTR_Retrotransposon_Metaviridae":
        return "<VAR:METAVIRIDAE_ORF>"
    return "<VAR:ME:HERV_ORF>"


def sanitize_vcf_info(val: str) -> str:
    """Ensure VCF INFO string contains no whitespace, semicolons, or equals signs."""
    if not val:
        return "NA"
    s = re.sub(r"[\s;=,]+", "_", str(val).strip())
    return s[:80] if s else "NA"


def _safe_float(v, default: float = 0.0) -> float:
    if v in (None, "", "NA", "NaN", "nan"):
        return default
    try:
        fv = float(v)
        return default if math.isnan(fv) else fv
    except Exception:
        return default


def _safe_int(v, default: int = 0) -> int:
    if v in (None, "", "NA"):
        return default
    try:
        return int(float(v))
    except Exception:
        return default


def _fmt_f(v: float, prec: int = 4) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "NA"
    return f"{v:.{prec}f}"


def _fmt_p(v: float) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "NA"
    return f"{v:.3e}"


def write_tsv(path: str, rows: List[dict], fieldnames: Optional[List[str]] = None) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if not rows:
        cols = fieldnames or []
        with open(path, "w", newline="") as f:
            if cols:
                csv.writer(f, delimiter="\t").writerow(cols)
        return
    cols = fieldnames or list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def build_reference_release(args: argparse.Namespace) -> dict:
    os.makedirs(os.path.join(args.outdir, "tables"), exist_ok=True)
    os.makedirs(os.path.join(args.outdir, "genomic_tracks"), exist_ok=True)

    # ------------------------------------------------------------------
    # 1. Load 377-donor metadata + clean_v2 per-donor Pfam ORF burdens + poly burdens
    # ------------------------------------------------------------------
    donor_meta: Dict[str, dict] = {}
    with open_text(args.donor_metadata) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            donor_meta[r["sample_id"]] = r

    poly_burdens: Dict[str, dict] = {}
    with open_text(args.donor_poly_burdens) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            poly_burdens[r["sample_id"]] = r

    # Aggregate clean_v2 per-donor Pfam intact ORF counts by major class & HML-2/HERV-K/LINE-1
    clean_b_cls: Dict[str, Counter] = defaultdict(Counter)
    clean_b_fam: Dict[str, Counter] = defaultdict(Counter)
    clean_b_restored: Dict[str, Counter] = defaultdict(Counter)
    with open_text(args.clean_donor_burden) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sid = r["sample_id"]
            ec = r["element_class"]
            fam = r["family"]
            n_int = int(r["n_pfam_intact_orfs"])
            n_rest = int(r["n_true_restored_orfs"])
            clean_b_cls[sid][ec] += n_int
            clean_b_fam[sid][fam] += n_int
            clean_b_restored[sid][ec] += n_rest

    cohort_rows: List[dict] = []
    for sid in sorted(donor_meta):
        m = donor_meta[sid]
        pb = poly_burdens.get(sid, {})
        cohort_rows.append({
            "sample_id": sid,
            "superpopulation": m["superpopulation"],
            "population": m["population"],
            "sex": m["sex"],
            "epigenome_id": m.get("epigenome_id", "NA"),
            "in_1kgp_vcf": m.get("in_1kgp_vcf", "0"),
            "in_hprc_epigenome": m.get("in_hprc_epigenome", "0"),
            "in_fire_asm": m.get("in_fire_asm", "0"),
            "in_mage": m.get("in_mage", "0"),
            "has_mandage_ebv": "1" if m.get("mandage_ebv", "NA") not in ("NA", "") else "0",
            "has_houldcroft_ebv": "1" if m.get("houldcroft_ebv", "NA") not in ("NA", "") else "0",
            "diploid_pfam_herv_orfs": clean_b_cls[sid]["HERV_Retroviridae"],
            "diploid_pfam_hervk_orfs": clean_b_fam[sid]["HERV-K"],
            "diploid_pfam_hervh_orfs": clean_b_fam[sid]["HERV-H"],
            "diploid_pfam_hervw_orfs": clean_b_fam[sid]["HERV-W"],
            "diploid_pfam_herve_orfs": clean_b_fam[sid]["HERV-E"],
            "diploid_pfam_metaviridae_orfs": clean_b_cls[sid]["LTR_Retrotransposon_Metaviridae"],
            "diploid_pfam_line1_orfs": clean_b_cls[sid]["NonLTR_Retrotransposon_LINE1"],
            "diploid_restored_herv_orfs": clean_b_restored[sid]["HERV_Retroviridae"],
            "diploid_restored_line1_orfs": clean_b_restored[sid]["NonLTR_Retrotransposon_LINE1"],
            "poly_herv_provirus_burden": pb.get("BURDEN_HERV_PROVIRUS_POLY", "NA"),
            "poly_sololtr_all_burden": pb.get("BURDEN_POLYLTR_ALL", "NA"),
            "poly_hml2_ltr5hs_sololtr_burden": pb.get("BURDEN_POLYLTR_HML2_LTR5HS", "NA"),
            "poly_l1_both_intact_burden": pb.get("BURDEN_L1_BOTH_INTACT_POLY", "NA"),
        })
    write_tsv(os.path.join(args.outdir, "tables", "01_cohort_377_donors.tsv"), cohort_rows)
    print(f"[ref] Wrote 01_cohort_377_donors.tsv ({len(cohort_rows)} donors)", file=sys.stderr)

    # ------------------------------------------------------------------
    # 2. Load auxiliary functional / LD / epigenome / purity lookups
    # ------------------------------------------------------------------
    best_markers: Dict[str, dict] = {}
    with open_text(args.best_markers) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            best_markers[r["trait_id"]] = r

    gwas_gold_by_tid: Dict[str, List[dict]] = defaultdict(list)
    with open_text(args.gwas_hits) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("ld_tier") == "GOLD_LD_08" and r.get("gw_sig_5e8") == "1":
                gwas_gold_by_tid[r["trait_id"]].append(r)

    eqtl_gold_by_tid: Dict[str, List[dict]] = defaultdict(list)
    with open_text(args.mage_eqtl_hits) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("ld_tier") == "GOLD_LD_08":
                eqtl_gold_by_tid[r["trait_id"]].append(r)

    sqtl_gold_by_tid: Dict[str, List[dict]] = defaultdict(list)
    with open_text(args.mage_sqtl_hits) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("ld_tier") == "GOLD_LD_08":
                sqtl_gold_by_tid[r["trait_id"]].append(r)

    direct_eqtl_by_tid: Dict[str, List[dict]] = defaultdict(list)
    if os.path.exists(args.direct_mage_hits):
        with open_text(args.direct_mage_hits) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                direct_eqtl_by_tid[r["trait_id"]].append(r)

    fire_by_tid: Dict[str, dict] = {}
    with open_text(args.fire_results) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            fire_by_tid[r["trait_id"]] = r

    mc5_by_tid: Dict[str, dict] = {}
    with open_text(args.mc5_summary) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            mc5_by_tid[r["trait_id"]] = r

    purity_by_tid: Dict[str, dict] = {}
    with open_text(args.sololtr_purity) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            purity_by_tid[r["trait_id"]] = r

    c1_127_by_tid: Dict[str, dict] = {}
    if os.path.exists(args.c1_127_atlas):
        with open_text(args.c1_127_atlas) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                c1_127_by_tid[r["trait_id"]] = r

    # ------------------------------------------------------------------
    # 3. Compute full 5-superpop AFs, Hudson F_ST, H_obs/H_exp/HWE_P across all 2,489 traits
    #    AND simultaneously write phased 377-donor VCF 4.2!
    # ------------------------------------------------------------------
    traits_cat: Dict[str, dict] = {}
    with open_text(args.traits_catalog) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            traits_cat[r["trait_id"]] = r

    # Load haplotype genotypes header -> map columns to (donor_id, hap_slot, superpop)
    with open_text(args.hap_genotypes) as f:
        hap_cols = f.readline().rstrip("\n").split("\t")[1:]

    donor_order = sorted(donor_meta.keys())
    donor_hap_cols: Dict[str, List[int]] = defaultdict(list)
    col_superpop: List[str] = []
    for idx_c, hname in enumerate(hap_cols):
        sid = hname.split("#")[0]
        if sid == "hg002v1":
            sid = "HG002"
        sp = donor_meta.get(sid, {}).get("superpopulation", "UNK")
        col_superpop.append(sp)
        if sid in donor_meta:
            donor_hap_cols[sid].append(idx_c)

    # Precompute column index arrays per superpopulation for vectorized popgen stats!
    sp_col_idxs = {sp: np.array([i for i, s in enumerate(col_superpop) if s == sp], dtype=np.int32) for sp in SUPERPOPS}
    # Precompute paired hap index arrays for all 377 donors (2 haps per donor)
    donor_h1 = np.array([donor_hap_cols[s][0] if len(donor_hap_cols[s]) >= 1 else -1 for s in donor_order], dtype=np.int32)
    donor_h2 = np.array([donor_hap_cols[s][1] if len(donor_hap_cols[s]) >= 2 else -1 for s in donor_order], dtype=np.int32)

    popgen_rows: List[dict] = []
    popgen_by_tid: Dict[str, dict] = {}
    popgen_by_locus: Dict[str, List[dict]] = defaultdict(list)
    vcf_records: List[Tuple[Tuple[int, str, int], str]] = []

    with open_text(args.hap_genotypes) as f:
        _ = f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            tid = parts[0]
            tr = traits_cat.get(tid)
            if not tr:
                continue
            vals = np.array([-1 if x in ("NA", "", ".") else int(x) for x in parts[1:]], dtype=np.int8)
            valid_mask = vals >= 0
            n_called = int(valid_mask.sum())
            n_a1 = int((vals == 1).sum())
            af_all = n_a1 / float(n_called) if n_called > 0 else float("nan")
            maf_all = min(af_all, 1.0 - af_all) if not math.isnan(af_all) else float("nan")

            # Per-superpopulation AFs & Hudson F_ST
            pop_counts: Dict[str, Tuple[int, int]] = {}
            af_by_sp: Dict[str, float] = {}
            n_by_sp: Dict[str, int] = {}
            for sp in SUPERPOPS:
                sub = vals[sp_col_idxs[sp]]
                vm = sub >= 0
                nt = int(vm.sum())
                c1 = int((sub == 1).sum())
                n_by_sp[sp] = nt
                pop_counts[sp] = (c1, nt)
                af_by_sp[sp] = (c1 / float(nt)) if nt > 0 else float("nan")

            glob_fst, max_fst, max_pair = compute_superpop_fst(pop_counts)
            af_diff, pop_spec = classify_pop_specificity(af_by_sp)

            # Diploid H_obs, H_exp, Wigginton exact HWE_P (autosomes only)
            g1 = np.where(donor_h1 >= 0, vals[np.maximum(donor_h1, 0)], -1)
            g2 = np.where(donor_h2 >= 0, vals[np.maximum(donor_h2, 0)], -1)
            both_ok = (g1 >= 0) & (g2 >= 0)
            hom0 = int(((g1 == 0) & (g2 == 0) & both_ok).sum())
            het = int((((g1 + g2) == 1) & both_ok).sum())
            hom1 = int(((g1 == 1) & (g2 == 1) & both_ok).sum())
            n_dip = hom0 + het + hom1
            h_obs = het / float(n_dip) if n_dip > 0 else float("nan")
            h_exp = (2.0 * af_all * (1.0 - af_all)) if not math.isnan(af_all) else float("nan")
            hwe_p = wigginton_hwe_exact(het, hom0, hom1) if (tr["chrom"] in AUTOSOMES and n_dip >= 20) else float("nan")

            # Join functional annotations
            bm = best_markers.get(tid, {})
            gw = gwas_gold_by_tid.get(tid, [])
            eq = eqtl_gold_by_tid.get(tid, [])
            sq = sqtl_gold_by_tid.get(tid, [])
            deq = direct_eqtl_by_tid.get(tid, [])
            fr = fire_by_tid.get(tid, {})
            mc = c1_127_by_tid.get(tid) or mc5_by_tid.get(tid) or {}
            pur = purity_by_tid.get(tid, {})

            top_gw = "none"
            if gw:
                gw_s = sorted(gw, key=lambda x: float(x["gwas_pval"]))
                top_gw = f"{gw_s[0]['gwas_trait']} (P={gw_s[0]['gwas_pval']})"
            top_eq = "none"
            if eq:
                eq_s = sorted(eq, key=lambda x: -float(x["mage_variant_pip"]))
                top_eq = f"{eq_s[0]['mage_gene_symbol']} (PIP={eq_s[0]['mage_variant_pip']})"

            fire_q = "NA"
            if fr:
                qvals = [float(fr[c]) for c in ("q_bh_diploid_flank", "q_bh_diploid_exact", "q_bh_het_asca") if fr.get(c) not in (None, "", "NA")]
                if qvals:
                    fire_q = _fmt_p(min(qvals))

            mc_delta = mc.get("het_delta_flk_1500", mc.get("het_delta_5mc_flank", "NA"))
            mc_p = mc.get("p_het_flk", mc.get("p_het_flank", "NA"))

            rec = {
                "trait_id": tid,
                "locus_id": tr["locus_id"],
                "trait_category": tr["trait_category"],
                "panel_tier": tr["panel_tier"],
                "chrom": tr["chrom"],
                "start": int(tr["start"]),
                "end": int(tr["end"]),
                "strand": tr["strand"],
                "element_class": tr["element_class"],
                "family": tr["family"],
                "subfamily": tr["subfamily"],
                "gene_symbol": tr["gene_symbol"] or "NA",
                "feature_name": tr["feature_name"] or "NA",
                "gencode_v41_gene": tr["gencode_v41_gene"] or "NA",
                "allele1_def": tr["allele1_def"],
                "n_called_haps": n_called,
                "n_allele1_haps": n_a1,
                "AF_ALL": _fmt_f(af_all),
                "MAF_ALL": _fmt_f(maf_all),
                "AF_AFR": _fmt_f(af_by_sp["AFR"]),
                "AF_AMR": _fmt_f(af_by_sp["AMR"]),
                "AF_EAS": _fmt_f(af_by_sp["EAS"]),
                "AF_EUR": _fmt_f(af_by_sp["EUR"]),
                "AF_SAS": _fmt_f(af_by_sp["SAS"]),
                "pop_max_AF_diff": _fmt_f(af_diff),
                "pop_specificity": pop_spec,
                "global_Fst": _fmt_f(glob_fst),
                "max_pairwise_Fst": _fmt_f(max_fst),
                "max_Fst_pair": max_pair,
                "n_hom0": hom0,
                "n_het": het,
                "n_hom1": hom1,
                "H_obs": _fmt_f(h_obs),
                "H_exp": _fmt_f(h_exp),
                "HWE_P_autosome": _fmt_p(hwe_p),
                "best_1kgp_tag_vid": bm.get("best_marker_vid", "NA"),
                "tag_r_signed": bm.get("r_signed", "NA"),
                "tag_r2_anc_resid": bm.get("r2_anc_resid", "NA"),
                "tag_r2_AFR": bm.get("r2_AFR", "NA"),
                "tag_r2_EUR": bm.get("r2_EUR", "NA"),
                "tag_tier": bm.get("tag_tier", "NA"),
                "sololtr_purity_class": pur.get("purity_class", "NA"),
                "n_gwas_gold": len(gw),
                "top_gwas_gold": top_gw,
                "n_mage_eqtl_gold": len(eq),
                "top_mage_eqtl_gold": top_eq,
                "n_mage_sqtl_gold": len(sq),
                "n_direct_mage_eqtl": len(deq),
                "fire_min_q": fire_q,
                "mc5_het_delta_flank": mc_delta,
                "mc5_het_p_flank": mc_p,
            }
            popgen_rows.append(rec)
            popgen_by_tid[tid] = rec
            popgen_by_locus[tr["locus_id"]].append(rec)

            # Build phased VCF 4.2 line for this polymorphic trait
            ch = tr["chrom"]
            pos = max(1, int(tr["start"]))
            end_pos = max(pos, int(tr["end"]))
            alt_sym = vcf_symbolic_alt(tr["trait_category"], tr["element_class"])
            info_parts = [
                f"END={end_pos}",
                f"SVLEN={end_pos - pos}",
                f"TRAIT_ID={sanitize_vcf_info(tid)}",
                f"LOCUS_ID={sanitize_vcf_info(tr['locus_id'])}",
                f"CAT={sanitize_vcf_info(tr['trait_category'])}",
                f"CLASS={sanitize_vcf_info(tr['element_class'])}",
                f"FAMILY={sanitize_vcf_info(tr['family'])}",
                f"SUBFAMILY={sanitize_vcf_info(tr['subfamily'])}",
                f"AF={_fmt_f(af_all)}",
                f"AF_AFR={_fmt_f(af_by_sp['AFR'])}",
                f"AF_AMR={_fmt_f(af_by_sp['AMR'])}",
                f"AF_EAS={_fmt_f(af_by_sp['EAS'])}",
                f"AF_EUR={_fmt_f(af_by_sp['EUR'])}",
                f"AF_SAS={_fmt_f(af_by_sp['SAS'])}",
                f"FST={_fmt_f(glob_fst)}",
                f"MAX_FST={_fmt_f(max_fst)}",
                f"HWE_P={_fmt_p(hwe_p)}",
                f"TAG_SNP={sanitize_vcf_info(bm.get('best_marker_vid', 'NA'))}",
                f"TAG_R2={bm.get('r2_anc_resid', 'NA') if bm.get('r2_anc_resid') not in (None, '') else 'NA'}",
                f"GWAS_GOLD={len(gw)}",
            ]
            gts = []
            for a, b in zip(g1.tolist(), g2.tolist()):
                ga = "." if a < 0 else str(a)
                gb = "." if b < 0 else str(b)
                gts.append(f"{ga}|{gb}")
            vcf_line = "\t".join([
                ch, str(pos), sanitize_vcf_info(tid), "N", alt_sym, ".", "PASS",
                ";".join(info_parts), "GT", *gts
            ])
            vcf_records.append((chrom_sort_key(ch, pos), vcf_line))

    popgen_rows.sort(key=lambda r: chrom_sort_key(r["chrom"], r["start"]))
    write_tsv(os.path.join(args.outdir, "tables", "03_polymorphic_traits_popgen_754hap.tsv"), popgen_rows)
    print(f"[ref] Wrote 03_polymorphic_traits_popgen_754hap.tsv ({len(popgen_rows)} traits)", file=sys.stderr)

    # Write sorted phased VCF 4.2
    vcf_records.sort(key=lambda x: x[0])
    vcf_path = os.path.join(args.outdir, "genomic_tracks", "pan_herv_v1.0_polymorphic_traits_GRCh38.vcf.gz")
    with gzip.open(vcf_path, "wt") as vf:
        vf.write("##fileformat=VCFv4.2\n")
        vf.write("##source=PanHERV_Retroelement_Pangenome_Reference_v1.0_HPRC_R2R3_377donors\n")
        vf.write("##reference=GRCh38\n")
        for c in [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]:
            vf.write(f"##contig=<ID={c}>\n")
        vf.write('##ALT=<ID=INS:ME:HERV,Description="Polymorphic HERV provirus structural allele">\n')
        vf.write('##ALT=<ID=INS:ME:SOLOLTR,Description="Polymorphic solo-LTR or LTR-adjacent structural allele">\n')
        vf.write('##ALT=<ID=VAR:ME:HERV_ORF,Description="Polymorphic HERV Pfam-verified coding ORF allele">\n')
        vf.write('##ALT=<ID=VAR:ME:LINE1_ORF,Description="Polymorphic LINE-1 ORF1/ORF2 Pfam-verified coding allele">\n')
        vf.write('##ALT=<ID=VAR:METAVIRIDAE_ORF,Description="Polymorphic domesticated Metaviridae (PNMA/RTL) coding allele">\n')
        for iid, itype, idesc in [
            ("END", "Integer", "GRCh38 end position of element/locus"),
            ("SVLEN", "Integer", "Reference locus span in bp"),
            ("TRAIT_ID", "String", "Unique pan_herv trait identifier"),
            ("LOCUS_ID", "String", "Master retroelement locus identifier"),
            ("CAT", "String", "Trait category"),
            ("CLASS", "String", "Retroelement class"),
            ("FAMILY", "String", "Retroelement family"),
            ("SUBFAMILY", "String", "Retroelement subfamily"),
            ("AF", "String", "Overall allele1 frequency across 754 haplotypes"),
            ("AF_AFR", "String", "African superpopulation allele1 frequency"),
            ("AF_AMR", "String", "Admixed American superpopulation allele1 frequency"),
            ("AF_EAS", "String", "East Asian superpopulation allele1 frequency"),
            ("AF_EUR", "String", "European superpopulation allele1 frequency"),
            ("AF_SAS", "String", "South Asian superpopulation allele1 frequency"),
            ("FST", "String", "Global Bhatia/Hudson unbiased F_ST across 5 superpopulations"),
            ("MAX_FST", "String", "Maximum pairwise Hudson F_ST across 10 superpopulation pairs"),
            ("HWE_P", "String", "Wigginton exact autosomal HWE p-value"),
            ("TAG_SNP", "String", "Best 1KGP 30x marker variant ID"),
            ("TAG_R2", "String", "Ancestry-residualized r2 with best 1KGP marker"),
            ("GWAS_GOLD", "Integer", "Count of GOLD-LD (r2>=0.8) genome-wide significant GWAS hits"),
        ]:
            vf.write(f'##INFO=<ID={iid},Number=1,Type={itype},Description="{idesc}">\n')
        vf.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased haplotype genotype (1=allele1, 0=allele0)">\n')
        vf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(donor_order) + "\n")
        for _, vline in vcf_records:
            vf.write(vline + "\n")
    print(f"[ref] Wrote phased VCF 4.2 {vcf_path} ({len(vcf_records)} records x {len(donor_order)} donors)", file=sys.stderr)

    # ------------------------------------------------------------------
    # 4. Build Table 02 (Master Locus Catalog: GRCh38 primary + R3 net-new) + BED9 track
    # ------------------------------------------------------------------
    # Coordinate lookup from main catalog + R3 delta catalog
    coord_map: Dict[str, dict] = {}
    for cp in (args.main_catalog, args.r3delta_catalog):
        if os.path.exists(cp):
            with open_text(cp) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    coord_map[r["locus_id"]] = r

    clean_by_locus: Dict[str, List[dict]] = defaultdict(list)
    clean_rows_all: List[dict] = []
    with open_text(args.clean_locus_summary) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            clean_by_locus[r["locus_id"]].append(r)
            clean_rows_all.append(r)

    master_rows: List[dict] = []
    bed_rows: List[Tuple[Tuple[int, str, int], str]] = []
    seen_loci = set()
    for src_tag, lpath in [("GRCh38_primary", args.v1_locus_summary), ("HPRC_R3_netnew", args.r3delta_locus_summary)]:
        if not os.path.exists(lpath):
            continue
        with open_text(lpath) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                lid = r["locus_id"]
                if lid in seen_loci:
                    continue
                seen_loci.add(lid)
                cm = coord_map.get(lid, {})
                cf_list = clean_by_locus.get(lid, [])
                ch = cm.get("chrom") or (cf_list[0]["chrom"] if cf_list else "")
                st = int(cm["start"]) if cm.get("start") else (int(cf_list[0]["start"]) if cf_list else 0)
                en = int(cm["end"]) if cm.get("end") else (int(cf_list[0]["end"]) if cf_list else 0)
                strand = cm.get("strand") or (cf_list[0]["strand"] if cf_list else ".")
                ptraits = popgen_by_locus.get(lid, [])
                bio_abs_f = _safe_float(r.get("biological_absence_frequency"), 0.0)
                pres_f = _safe_float(r.get("presence_frequency"), float("nan"))
                is_poly = len(ptraits) > 0 or (bio_abs_f >= 0.005)
                best_pt = max(ptraits, key=lambda x: _safe_float(x["global_Fst"], -1.0)) if ptraits else None
                feats = sorted({x["feature_name"] for x in cf_list})
                g41 = cf_list[0]["gencode_v41_gene"] if cf_list else cm.get("gencode_v41_gene", "NA")
                master_rows.append({
                    "locus_id": lid,
                    "catalog_source": src_tag,
                    "chrom": ch or "NA",
                    "start": st,
                    "end": en,
                    "strand": strand,
                    "element_class": r["element_class"],
                    "family": r["family"],
                    "subfamily": r["subfamily"],
                    "gene_symbol": r["gene_symbol"] or "NA",
                    "gencode_v41_gene": g41 or "NA",
                    "ref_state": r["ref_state"],
                    "n_interrogated_haps": _safe_int(r["n_interrogated_haplotypes"]),
                    "n_present_haps": _safe_int(r["n_present_haplotypes"]),
                    "n_bio_absent_haps": _safe_int(r["n_biological_absent"]),
                    "presence_freq": _fmt_f(pres_f),
                    "n_provirus": _safe_int(r["n_provirus"]),
                    "n_solo_ltr": _safe_int(r["n_solo_ltr"]),
                    "n_multi_copy": _safe_int(r["n_multi_copy"]),
                    "n_pfam_intact_features": len(feats),
                    "pfam_intact_features": ",".join(feats) or "none",
                    "n_polymorphic_traits": len(ptraits),
                    "top_trait_AF_ALL": best_pt["AF_ALL"] if best_pt else "NA",
                    "top_trait_global_Fst": best_pt["global_Fst"] if best_pt else "NA",
                    "top_trait_tag_r2": best_pt["tag_r2_anc_resid"] if best_pt else "NA",
                    "any_gwas_gold": sum(_safe_int(x["n_gwas_gold"]) for x in ptraits),
                    "any_mage_qtl_gold": sum(_safe_int(x["n_mage_eqtl_gold"]) + _safe_int(x["n_mage_sqtl_gold"]) for x in ptraits),
                })
                if ch and ch != "NA" and en > st:
                    rgb = bed9_color_for_locus(r["element_class"], r["family"], r["subfamily"], is_poly, r["ref_state"] == "solo_ltr" or lid.startswith("POLYLTR_"))
                    score = min(1000, int(round(_safe_float(r.get("presence_frequency"), 0.0) * 1000)))
                    bstrand = strand if strand in ("+", "-") else "."
                    bname = f"{lid}|{r['family']}|{r['subfamily']}|{'POLY' if is_poly else 'FIXED'}"
                    bline = f"{ch}\t{st}\t{en}\t{bname}\t{score}\t{bstrand}\t{st}\t{en}\t{rgb}"
                    bed_rows.append((chrom_sort_key(ch, st), bline))

    master_rows.sort(key=lambda r: chrom_sort_key(r["chrom"], r["start"]))
    write_tsv(os.path.join(args.outdir, "tables", "02_master_locus_catalog_GRCh38.tsv"), master_rows)
    bed_rows.sort(key=lambda x: x[0])
    bed_path = os.path.join(args.outdir, "genomic_tracks", "pan_herv_v1.0_all_loci_GRCh38.bed.gz")
    with gzip.open(bed_path, "wt") as bf:
        bf.write('track name="PanHERV_v1.0_GRCh38" description="Pan-HERV & Retroelement Pangenome Reference v1.0 (377 donors, 754 haps)" itemRgb="On"\n')
        for _, bline in bed_rows:
            bf.write(bline + "\n")
    print(f"[ref] Wrote 02_master_locus_catalog_GRCh38.tsv ({len(master_rows)} loci) & BED9 ({len(bed_rows)} intervals)", file=sys.stderr)

    # ------------------------------------------------------------------
    # 5. Build Table 04 (ORF Intactness By Locus) & Table 05 (Ref-Disrupted Rescued ORFs)
    # ------------------------------------------------------------------
    orf_rows: List[dict] = []
    rescued_rows: List[dict] = []
    for r in clean_rows_all:
        lid = r["locus_id"]
        feat = r["feature_name"]
        # Match linked polymorphic trait if present
        pt = next((x for x in popgen_by_locus.get(lid, []) if x["feature_name"] == feat), None)
        n_haps = int(r["n_haplotypes_with_pfam_orf"])
        n_rest = int(r["n_true_restored_haps"])
        rec = {
            "locus_id": lid,
            "chrom": r["chrom"],
            "start": int(r["start"]),
            "end": int(r["end"]),
            "strand": r["strand"],
            "element_class": r["element_class"],
            "family": r["family"],
            "subfamily": r["subfamily"],
            "gene_symbol": r["gene_symbol"] or "NA",
            "gencode_v41_gene": r["gencode_v41_gene"] or "NA",
            "feature_name": feat,
            "top_domain_hits": r["top_domain_hits"],
            "ref_state": r["ref_state"],
            "ref_core_max_aa": int(r["ref_core_max_aa"]),
            "hap_min_aa": int(r["hap_min_aa"]),
            "hap_modal_aa": int(r["hap_modal_aa"]),
            "hap_max_aa": int(r["hap_max_aa"]),
            "n_haplotypes_intact": n_haps,
            "n_unique_donors_intact": int(r["n_unique_donors"]),
            "intact_freq_754": _fmt_f(n_haps / 754.0),
            "n_ref_intact_hap_intact": int(r["n_ref_intact_hap_intact"]),
            "n_true_restored_haps": n_rest,
            "n_true_lost_haps": int(r["n_true_lost_haps"]),
            "n_novel_expanded_haps": int(r["n_novel_expanded_haps"]),
            "is_polymorphic_coding": r["is_polymorphic_coding"],
            "AF_AFR": pt["AF_AFR"] if pt else "NA",
            "AF_AMR": pt["AF_AMR"] if pt else "NA",
            "AF_EAS": pt["AF_EAS"] if pt else "NA",
            "AF_EUR": pt["AF_EUR"] if pt else "NA",
            "AF_SAS": pt["AF_SAS"] if pt else "NA",
            "global_Fst": pt["global_Fst"] if pt else "NA",
            "best_1kgp_tag_vid": pt["best_1kgp_tag_vid"] if pt else "NA",
            "tag_r2_anc_resid": pt["tag_r2_anc_resid"] if pt else "NA",
        }
        orf_rows.append(rec)
        if n_rest >= 2 or (r["ref_state"] == "empty_site" and n_haps >= 2):
            rescued_rows.append(rec)

    orf_rows.sort(key=lambda r: chrom_sort_key(r["chrom"], r["start"]))
    rescued_rows.sort(key=lambda r: (-r["n_true_restored_haps"], -r["n_haplotypes_intact"]))
    write_tsv(os.path.join(args.outdir, "tables", "04_orf_intactness_by_locus_GRCh38.tsv"), orf_rows)
    write_tsv(os.path.join(args.outdir, "tables", "05_ref_disrupted_rescued_orfs_GRCh38.tsv"), rescued_rows)
    print(f"[ref] Wrote 04_orf_intactness ({len(orf_rows)}) & 05_ref_disrupted_rescued ({len(rescued_rows)})", file=sys.stderr)

    # ------------------------------------------------------------------
    # 6. Build Table 06: Dedicated LINE-1 ORF1 + ORF2 Replication-Competent Catalog
    # ------------------------------------------------------------------
    l1_by_loc: Dict[str, Dict[str, dict]] = defaultdict(dict)
    for r in clean_rows_all:
        if r["element_class"] == "NonLTR_Retrotransposon_LINE1":
            l1_by_loc[r["locus_id"]][r["feature_name"]] = r

    l1_rows: List[dict] = []
    for lid, fmap in l1_by_loc.items():
        base_r = fmap.get("orf2p") or fmap.get("orf1p") or next(iter(fmap.values()))
        o1 = fmap.get("orf1p")
        o2 = fmap.get("orf2p")
        o2_rt = fmap.get("pol")
        o2_en = fmap.get("orf2p_en")
        dual_intact = 1 if (o1 and o2) else 0
        # Full-length replication-competent tier: ORF1p >= 300 aa AND ORF2p >= 1100 aa!
        o1_max = int(o1["hap_max_aa"]) if o1 else 0
        o2_max = int(o2["hap_max_aa"]) if o2 else 0
        rc_tier = "FULL_DUAL_INTACT_RC" if (o1_max >= 300 and o2_max >= 1100) else ("DUAL_INTACT_PARTIAL" if dual_intact else "SINGLE_ORF_INTACT")
        ptraits = popgen_by_locus.get(lid, [])
        pt_best = next((x for x in ptraits if "BOTH_INTACT" in x["trait_id"]), ptraits[0] if ptraits else None)
        l1_rows.append({
            "locus_id": lid,
            "chrom": base_r["chrom"],
            "start": int(base_r["start"]),
            "end": int(base_r["end"]),
            "strand": base_r["strand"],
            "subfamily": base_r["subfamily"],
            "gencode_v41_gene": base_r["gencode_v41_gene"] or "NA",
            "ref_state": base_r["ref_state"],
            "rc_tier": rc_tier,
            "orf1p_intact_haps": int(o1["n_haplotypes_with_pfam_orf"]) if o1 else 0,
            "orf1p_modal_aa": int(o1["hap_modal_aa"]) if o1 else 0,
            "orf1p_max_aa": o1_max,
            "orf1p_restored_haps": int(o1["n_true_restored_haps"]) if o1 else 0,
            "orf2p_intact_haps": int(o2["n_haplotypes_with_pfam_orf"]) if o2 else 0,
            "orf2p_modal_aa": int(o2["hap_modal_aa"]) if o2 else 0,
            "orf2p_max_aa": o2_max,
            "orf2p_restored_haps": int(o2["n_true_restored_haps"]) if o2 else 0,
            "has_intact_RT_domain": 1 if o2_rt else 0,
            "has_intact_EN_domain": 1 if o2_en else 0,
            "poly_trait_id": pt_best["trait_id"] if pt_best else "NA",
            "AF_ALL": pt_best["AF_ALL"] if pt_best else "NA",
            "AF_AFR": pt_best["AF_AFR"] if pt_best else "NA",
            "AF_AMR": pt_best["AF_AMR"] if pt_best else "NA",
            "AF_EAS": pt_best["AF_EAS"] if pt_best else "NA",
            "AF_EUR": pt_best["AF_EUR"] if pt_best else "NA",
            "AF_SAS": pt_best["AF_SAS"] if pt_best else "NA",
            "global_Fst": pt_best["global_Fst"] if pt_best else "NA",
            "best_1kgp_tag_vid": pt_best["best_1kgp_tag_vid"] if pt_best else "NA",
            "tag_r2_anc_resid": pt_best["tag_r2_anc_resid"] if pt_best else "NA",
            "fire_min_q": pt_best["fire_min_q"] if pt_best else "NA",
        })
    l1_rows.sort(key=lambda r: (0 if r["rc_tier"] == "FULL_DUAL_INTACT_RC" else (1 if r["rc_tier"] == "DUAL_INTACT_PARTIAL" else 2), 0 if r["subfamily"] == "L1HS" else 1, -r["orf2p_intact_haps"]))
    write_tsv(os.path.join(args.outdir, "tables", "06_line1_replication_competent_catalog.tsv"), l1_rows)
    n_rc_full = sum(1 for r in l1_rows if r["rc_tier"] == "FULL_DUAL_INTACT_RC")
    print(f"[ref] Wrote 06_line1_replication_competent_catalog.tsv ({len(l1_rows)} L1 loci; {n_rc_full} FULL_DUAL_INTACT_RC)", file=sys.stderr)

    # ------------------------------------------------------------------
    # 7. Build Table 07: Purified 217 Polymorphic Solo-LTR Atlas (joined with C1c 5mC + GTEx + PopGen)
    # ------------------------------------------------------------------
    solo_rows: List[dict] = []
    with open_text(args.sololtr_purity) as f:
        for pr in csv.DictReader(f, delimiter="\t"):
            tid = pr["trait_id"]
            pg = popgen_by_tid.get(tid, {})
            c1 = c1_127_by_tid.get(tid, {})
            solo_rows.append({
                "trait_id": tid,
                "locus_id": pr["locus_id"],
                "chrom": pg.get("chrom", pr.get("chrom", "NA")),
                "start": pg.get("start", pr.get("start", 0)),
                "end": pg.get("end", pr.get("end", 0)),
                "strand": pg.get("strand", "."),
                "family": pr["family"],
                "subfamily": pr["subfamily"],
                "purity_class": pr["purity_class"],
                "pure_elem_bp": pr.get("pure_elem_bp", "NA"),
                "tsd": pr.get("tsd", "none"),
                "hml2_ltr5hs_sig": pr.get("hml2_ltr5hs_sig", "0"),
                "AF_ALL": pg.get("AF_ALL", "NA"),
                "AF_AFR": pg.get("AF_AFR", "NA"),
                "AF_AMR": pg.get("AF_AMR", "NA"),
                "AF_EAS": pg.get("AF_EAS", "NA"),
                "AF_EUR": pg.get("AF_EUR", "NA"),
                "AF_SAS": pg.get("AF_SAS", "NA"),
                "global_Fst": pg.get("global_Fst", "NA"),
                "max_pairwise_Fst": pg.get("max_pairwise_Fst", "NA"),
                "best_1kgp_tag_vid": pg.get("best_1kgp_tag_vid", "NA"),
                "tag_r2_anc_resid": pg.get("tag_r2_anc_resid", "NA"),
                "n_het_5mc_flk": c1.get("n_het_flk", "NA"),
                "het_delta_5mc_flk_1500": c1.get("het_delta_flk_1500", "NA"),
                "p_het_5mc_flk": c1.get("p_het_flk", "NA"),
                "het_delta_5mc_5p_500": c1.get("het_delta_5p_500", "NA"),
                "p_het_5mc_5p": c1.get("p_het_5p", "NA"),
                "gtex_eqtl_n_pairs": c1.get("gtex_eqtl_n_pairs", "NA"),
                "gtex_eqtl_top": c1.get("gtex_eqtl_top", "none"),
                "gtex_sqtl_n_pairs": c1.get("gtex_sqtl_n_pairs", "NA"),
                "gtex_sqtl_top": c1.get("gtex_sqtl_top", "none"),
                "encode_ccre_1kb": c1.get("encode_ccre_1kb", "none"),
                "encode_tf_direct_top": c1.get("encode_tf_direct_top", "none"),
                "top_gwas_gold": pg.get("top_gwas_gold", "none"),
            })
    solo_rows.sort(key=lambda r: (0 if "CANONICAL_SOLO_LTR" in r["purity_class"] else 1, chrom_sort_key(r["chrom"], r["start"])))
    write_tsv(os.path.join(args.outdir, "tables", "07_polymorphic_sololtr_217_purified_atlas.tsv"), solo_rows)
    print(f"[ref] Wrote 07_polymorphic_sololtr_217_purified_atlas.tsv ({len(solo_rows)} loci)", file=sys.stderr)

    # ------------------------------------------------------------------
    # 8. Build Table 08: HML-2 Updated 377-Donor / 754-Haplotype Reference (Direct v0.5.0 Upgrade)
    # ------------------------------------------------------------------
    hml2_rows: List[dict] = []
    # A) All HML-2 loci in master catalog
    for m in master_rows:
        if m["family"] == "HML-2" or m["subfamily"] in ("HML-2", "LTR5_Hs") or "HML-2" in m["locus_id"] or "LTR5_Hs" in m["locus_id"]:
            ptraits = popgen_by_locus.get(m["locus_id"], [])
            pt0 = ptraits[0] if ptraits else {}
            hml2_rows.append({
                "hml2_id": m["locus_id"],
                "source_type": m["catalog_source"],
                "element_type": m["ref_state"],
                "chrom": m["chrom"],
                "start": m["start"],
                "end": m["end"],
                "strand": m["strand"],
                "gencode_v41_gene": m["gencode_v41_gene"],
                "n_interrogated_haps": m["n_interrogated_haps"],
                "n_present_haps": m["n_present_haps"],
                "presence_freq_754": m["presence_freq"],
                "n_provirus": m["n_provirus"],
                "n_solo_ltr": m["n_solo_ltr"],
                "n_multi_copy": m["n_multi_copy"],
                "pfam_intact_features": m["pfam_intact_features"],
                "AF_AFR": pt0.get("AF_AFR", "NA"),
                "AF_AMR": pt0.get("AF_AMR", "NA"),
                "AF_EAS": pt0.get("AF_EAS", "NA"),
                "AF_EUR": pt0.get("AF_EUR", "NA"),
                "AF_SAS": pt0.get("AF_SAS", "NA"),
                "global_Fst": pt0.get("global_Fst", "NA"),
                "best_1kgp_tag_vid": pt0.get("best_1kgp_tag_vid", "NA"),
                "tag_r2_anc_resid": pt0.get("tag_r2_anc_resid", "NA"),
                "top_gwas_gold": pt0.get("top_gwas_gold", "none"),
                "top_mage_eqtl_gold": pt0.get("top_mage_eqtl_gold", "none"),
            })
    # B) Add all HML2_SCAN clustered non-reference discoveries not already matched above
    existing_hml2_ids = {r["hml2_id"] for r in hml2_rows}
    if os.path.exists(args.hml2_clusters):
        with open_text(args.hml2_clusters) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cid = r["cluster_id"]
                matched = r.get("matched_catalog_id", "")
                if matched in existing_hml2_ids:
                    continue
                pt0 = popgen_by_tid.get(f"{cid}::HML2SCAN::HML2_SOLO_LTR") or popgen_by_tid.get(f"{cid}::HML2SCAN::HML2_PROVIRUS") or {}
                hml2_rows.append({
                    "hml2_id": cid,
                    "source_type": r["classification"],
                    "element_type": r["element_type"],
                    "chrom": r["ref_chrom"],
                    "start": int(r["ref_start_min"]),
                    "end": int(r["ref_end_max"]),
                    "strand": ".",
                    "gencode_v41_gene": pt0.get("gencode_v41_gene", "NA"),
                    "n_interrogated_haps": 754,
                    "n_present_haps": int(r["n_haplotypes"]),
                    "presence_freq_754": _fmt_f(int(r["n_haplotypes"]) / 754.0),
                    "n_provirus": int(r["n_haplotypes"]) if "PROVIRUS" in r["element_type"] else 0,
                    "n_solo_ltr": int(r["n_haplotypes"]) if "SOLO" in r["element_type"] else 0,
                    "n_multi_copy": 0,
                    "pfam_intact_features": "nonref_scan",
                    "AF_AFR": pt0.get("AF_AFR", "NA"),
                    "AF_AMR": pt0.get("AF_AMR", "NA"),
                    "AF_EAS": pt0.get("AF_EAS", "NA"),
                    "AF_EUR": pt0.get("AF_EUR", "NA"),
                    "AF_SAS": pt0.get("AF_SAS", "NA"),
                    "global_Fst": pt0.get("global_Fst", "NA"),
                    "best_1kgp_tag_vid": pt0.get("best_1kgp_tag_vid", "NA"),
                    "tag_r2_anc_resid": pt0.get("tag_r2_anc_resid", "NA"),
                    "top_gwas_gold": pt0.get("top_gwas_gold", "none"),
                    "top_mage_eqtl_gold": pt0.get("top_mage_eqtl_gold", "none"),
                })
    hml2_rows.sort(key=lambda r: chrom_sort_key(r["chrom"], r["start"]))
    write_tsv(os.path.join(args.outdir, "tables", "08_hml2_updated_377donor_reference.tsv"), hml2_rows)
    print(f"[ref] Wrote 08_hml2_updated_377donor_reference.tsv ({len(hml2_rows)} HML-2 loci)", file=sys.stderr)

    # ------------------------------------------------------------------
    # 9. Build Table 09: Unified GOLD-LD GWAS + MAGE eQTL/sQTL + Direct MAGE cis-eQTL Atlas
    # ------------------------------------------------------------------
    func_rows: List[dict] = []
    for tid, lst in gwas_gold_by_tid.items():
        pg = popgen_by_tid.get(tid, {})
        # Keep top 3 distinct GWAS traits per retroelement locus to stay crisp & readable
        seen_tr = set()
        for r in sorted(lst, key=lambda x: float(x["gwas_pval"])):
            if r["gwas_trait"] in seen_tr:
                continue
            seen_tr.add(r["gwas_trait"])
            func_rows.append({
                "evidence_type": "GWAS_GOLD_5e8",
                "trait_id": tid,
                "element_class": r["element_class"],
                "family": r["family"],
                "subfamily": r["subfamily"],
                "chrom": r["chrom"],
                "pos": int(r["elem_start"]),
                "AF_ALL": pg.get("AF_ALL", r["af_allele1"]),
                "global_Fst": pg.get("global_Fst", "NA"),
                "marker_vid": r["marker_vid"],
                "marker_rsid": r["marker_rsid"],
                "r2_anc_resid": r["r2_anc_resid"],
                "target_gene_or_trait": r["gwas_trait"],
                "stat_detail": f"P={r['gwas_pval']};OR/B={r['gwas_or_or_beta']};PMID={r['gwas_pubmedid']}",
            })
            if len(seen_tr) >= 3:
                break
    for etype, dmap in [("MAGE_eQTL_GOLD", eqtl_gold_by_tid), ("MAGE_sQTL_GOLD", sqtl_gold_by_tid)]:
        for tid, lst in dmap.items():
            pg = popgen_by_tid.get(tid, {})
            by_g = {}
            for r in lst:
                g = r["mage_gene_symbol"]
                pip_cur = _safe_float(r.get("mage_variant_pip"), _safe_float(r.get("r2_anc_resid"), 0.0))
                pip_old = _safe_float(by_g[g].get("mage_variant_pip"), _safe_float(by_g[g].get("r2_anc_resid"), 0.0)) if g in by_g else -1.0
                if g not in by_g or pip_cur > pip_old:
                    by_g[g] = r
            for g, r in sorted(by_g.items(), key=lambda kv: -_safe_float(kv[1].get("mage_variant_pip"), _safe_float(kv[1].get("r2_anc_resid"), 0.0)))[:4]:
                detail = (
                    f"PIP={r['mage_variant_pip']};CS={r.get('mage_credible_set', 'NA')}"
                    if "mage_variant_pip" in r
                    else f"CS={r.get('mage_credible_set', 'NA')};introns={r.get('mage_intron_ids', 'NA')[:50]}"
                )
                func_rows.append({
                    "evidence_type": etype,
                    "trait_id": tid,
                    "element_class": r["element_class"],
                    "family": r["family"],
                    "subfamily": r["subfamily"],
                    "chrom": r["chrom"],
                    "pos": _safe_int(r["elem_start"]),
                    "AF_ALL": pg.get("AF_ALL", r["af_allele1"]),
                    "global_Fst": pg.get("global_Fst", "NA"),
                    "marker_vid": r["marker_vid"],
                    "marker_rsid": r["marker_rsid"],
                    "r2_anc_resid": r["r2_anc_resid"],
                    "target_gene_or_trait": g,
                    "stat_detail": detail,
                })
    for tid, lst in direct_eqtl_by_tid.items():
        pg = popgen_by_tid.get(tid, {})
        for r in lst:
            qv = min(_safe_float(r.get("q_bh_all"), 1.0), _safe_float(r.get("q_bh_category"), 1.0))
            if qv < 0.10:
                func_rows.append({
                    "evidence_type": "DIRECT_MAGE_cis_eQTL",
                    "trait_id": tid,
                    "element_class": pg.get("element_class", r.get("element_class", "NA")),
                    "family": pg.get("family", r.get("family", "NA")),
                    "subfamily": pg.get("subfamily", r.get("subfamily", "NA")),
                    "chrom": pg.get("chrom", r.get("chrom", "NA")),
                    "pos": pg.get("start", _safe_int(r.get("elem_start"))),
                    "AF_ALL": pg.get("AF_ALL", "NA"),
                    "global_Fst": pg.get("global_Fst", "NA"),
                    "marker_vid": "DIRECT_ASSEMBLY",
                    "marker_rsid": "DIRECT",
                    "r2_anc_resid": "1.0",
                    "target_gene_or_trait": r.get("target_gene_symbol", r.get("target_ensembl_id", "NA")),
                    "stat_detail": f"beta={r.get('beta_full', 'NA')};P={r.get('pval_full', 'NA')};q_all={r.get('q_bh_all', 'NA')}",
                })
    write_tsv(os.path.join(args.outdir, "tables", "09_tagsnps_gwas_qtl_functional_atlas.tsv"), func_rows)
    print(f"[ref] Wrote 09_tagsnps_gwas_qtl_functional_atlas.tsv ({len(func_rows)} rows)", file=sys.stderr)

    # ------------------------------------------------------------------
    # 10. Build Table 10: Unified Epigenome (FIRE + 5mC + Hi-C + Kinnex) Atlas
    # ------------------------------------------------------------------
    epi_rows: List[dict] = []
    for tid, r in fire_by_tid.items():
        qs = [float(r[c]) for c in ("q_bh_diploid_flank", "q_bh_diploid_exact", "q_bh_het_asca") if r.get(c) not in (None, "", "NA")]
        if qs and min(qs) < 0.10:
            epi_rows.append({
                "modality": "FiberSeq_FIRE",
                "trait_id": tid,
                "element_class": r["element_class"],
                "family": r["family"],
                "subfamily": r["subfamily"],
                "chrom": r["chrom"],
                "start": int(r["start"]),
                "AF_ALL": r["af_allele1"],
                "effect_size": r.get("rho_diploid_flank", r.get("delta_fire_flank", "NA")),
                "pval": r.get("p_diploid_flank", r.get("p_mwu_flank", "NA")),
                "qval_bh": _fmt_p(min(qs)),
                "notes": f"het_ASCA_p={r.get('p_het_asca_fisher', 'NA')};n_het={r.get('n_het_donors', 'NA')}",
            })
    for tid, r in mc5_by_tid.items():
        qs = [float(r[c]) for c in ("q_bh_dip_flank", "q_bh_het_flank", "q_bh_flank") if r.get(c) not in (None, "", "NA")]
        if qs and min(qs) < 0.10:
            epi_rows.append({
                "modality": "PacBio_5mC_Screen",
                "trait_id": tid,
                "element_class": r["element_class"],
                "family": r["family"],
                "subfamily": r["subfamily"],
                "chrom": r["chrom"],
                "start": int(r["start"]),
                "AF_ALL": popgen_by_tid.get(tid, {}).get("AF_ALL", "NA"),
                "effect_size": r.get("het_delta_5mc_flank", r.get("delta_5mc_flank", "NA")),
                "pval": r.get("p_het_flank", r.get("p_dip_flank", "NA")),
                "qval_bh": _fmt_p(min(qs)),
                "notes": f"n_het={r.get('n_het_flank', 'NA')};rho_dip={r.get('rho_dip_flank', 'NA')}",
            })
    for tid, r in c1_127_by_tid.items():
        pf = float(r["p_het_flk"]) if r.get("p_het_flk") not in (None, "", "NA") else 1.0
        p5 = float(r["p_het_5p"]) if r.get("p_het_5p") not in (None, "", "NA") else 1.0
        if pf < 0.05 or p5 < 0.05:
            epi_rows.append({
                "modality": "PacBio_5mC_127SoloLTR",
                "trait_id": tid,
                "element_class": "HERV_Retroviridae",
                "family": r["family"],
                "subfamily": r["subfamily"],
                "chrom": r["chrom"],
                "start": int(r["start"]),
                "AF_ALL": r["af_allele1"],
                "effect_size": f"flk={r['het_delta_flk_1500']};5p={r['het_delta_5p_500']}",
                "pval": _fmt_p(min(pf, p5)),
                "qval_bh": r.get("q_het_5p") if p5 <= pf else r.get("q_het_flk", "NA"),
                "notes": f"n_het={r['n_het_flk']};GTEx={r['gtex_eqtl_top'][:45]}",
            })
    for mod, ep in [("HiC_TAD_Insulation", args.hic_summary), ("Kinnex_LongRead_RNA", args.kinnex_summary)]:
        if os.path.exists(ep):
            with open_text(ep) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    qcols = [c for c in r if c.startswith("q_")]
                    qs = [_safe_float(r[c], float("nan")) for c in qcols]
                    qs = [x for x in qs if not math.isnan(x)]
                    pcols = [c for c in r if c.startswith("p_") or c.startswith("pval_")]
                    ps = [_safe_float(r[c], float("nan")) for c in pcols]
                    ps = [x for x in ps if not math.isnan(x)]
                    if (qs and min(qs) < 0.15) or (ps and min(ps) < 0.005):
                        tid = r["trait_id"]
                        pg = popgen_by_tid.get(tid, {})
                        eff = r.get("delta_insul_carrier_minus_non") or r.get("het_delta_int_spec") or r.get("rho_dip_int_comb") or "NA"
                        epi_rows.append({
                            "modality": mod,
                            "trait_id": tid,
                            "element_class": r.get("element_class", pg.get("element_class", "NA")),
                            "family": r.get("family", pg.get("family", "NA")),
                            "subfamily": r.get("subfamily", pg.get("subfamily", "NA")),
                            "chrom": r.get("chrom", pg.get("chrom", "NA")),
                            "start": _safe_int(r.get("start", pg.get("start", 0))),
                            "AF_ALL": pg.get("AF_ALL", "NA"),
                            "effect_size": eff,
                            "pval": _fmt_p(min(ps)) if ps else "NA",
                            "qval_bh": _fmt_p(min(qs)) if qs else "NA",
                            "notes": f"gene={r.get('gencode_v41_gene', 'NA')};priority={r.get('priority_tags', 'NA')}",
                        })
    write_tsv(os.path.join(args.outdir, "tables", "10_epigenome_fire_5mc_hic_kinnex_atlas.tsv"), epi_rows)
    print(f"[ref] Wrote 10_epigenome_fire_5mc_hic_kinnex_atlas.tsv ({len(epi_rows)} rows)", file=sys.stderr)

    # ------------------------------------------------------------------
    # 11. Build Table 11: Curated Validated Mechanistic Leads & Honest Killer-Test Verdicts
    # ------------------------------------------------------------------
    curated_leads = [
        ("Tier1_Flagship", "HML2_SCAN_00010", "chr15:63082393", "HML-2 LTR5_Hs (968 bp, TSD=TTTTTC)", "LACTB (+16 tissues, Muscle P=2.7e-17) / TPM1 (-11 tissues, Heart/Adipose sQTL)", "eGFR P=3.6e-36; IDL Chol % P=6.5e-25 (PIP=0.42); MVP 19%-AFR eGFR P=4.7e-17; H4(TPM1)=0.996", "STRONG_CANDIDATE (r2_EUR=1.0, r2_AFR=0.80 natural fine-mapping; AluJr/AluJb flank)"),
        ("Tier1_Companion", "CURATED_PNMA8B", "chr19:46499500", "Metaviridae Gag (Q9ULN7, 635->637 aa)", "p.Gly163Ser (PKA/PKC/AKT site) + +GR aa564 (PRMT RGG/RG) + Frontal Cortex/Hypothalamus (92/63 TPM)", "Chronotype GWAS (n=450k, P=5.0e-10, PIP=0.212); Frontal Cortex eQTL Coloc H4=0.996", "STRONG_CANDIDATE (coding + brain eQTL convergence)"),
        ("Tier1_Companion", "POLYLTR_LTR5_Hs_chr4_119342533", "chr4:119342533", "HML-2 LTR5_Hs (966 bp, TSD=GGTAG)", "-42.3% 5'-face 5mC valley (P=2.7e-5); Whole Blood GTF2IP12/C4orf3(ARLN) + Arterial PDE5A sQTL + indep. USP53", "Platelet count (n=543k, P=1.6e-25); Plateletcrit (P=5.1e-23); SEPTIN7P14 sQTL H4=0.947", "STRONG_CANDIDATE (direct 5mC valley + multi-tissue QTL)"),
        ("Tier1_DirectProof", "GEVE_HML-2_chr1_75377926 (1p31.1b)", "chr1:75377926", "HML-2 Provirus (8.5 kb)", "-24% 5' 5mC valley; 9/9 MAGE discordant donors track provirus (P=0.0039, P_cond=1.9e-7); GEUVADIS non-MAGE P=3.0e-5", "SLC44A5 pan-tissue cis-eQTL (GTEx Skin P=2.0e-157)", "PROVEN_CIS_CAUSAL (discordant-donor + independent replication)"),
        ("Tier2_Epigenetic", "POLYLTR_LTR2_chr3_119700927", "chr3:119700927", "HERV-E LTR2 (411 bp)", "+38.5% symmetric +/-1kb NuRD (CHD4/MTA2/GATAD2B) + TRIM22 dome 79 bp from dELS; represses CFAP91 in 32 tissues", "111 QTL credible sets (Thyroid CFAP91 P=6.4e-125, E2G=0.795)", "PROVEN_EPIGENETIC_SILENCER (opposite polarity to HML-2)"),
        ("Tier2_Splicing", "GEVE_HML-2_chr19_37101326 (19q13.12)", "chr19:37101326", "HML-2 Provirus", "Direct Kinnex BAM reads: ZNF585A TSS (-58 kb) -> splices into provirus -> polyA trap at +3,303 bp (35 GTEx tissues P=7.5e-185)", "Standing Height (n=929k, P=1.0e-32); ROSMAP DLPFC sQTL P=1.1e-94", "PROVEN_TRANSCRIPT_TRAP (raw long-read splice-to-polyA proof)"),
        ("Tier2_New127Atlas", "POLYLTR_LTR36_chr18_4813632", "chr18:4813632", "ERV1 LTR36 (682 bp)", "+39.8% 5'-face 5mC hypermethylation dome (P=1.95e-3, q=0.021) directly on ENCODE CTCF-only (0 bp)", "DLGAP1 Tibial Artery eQTL (P=1.7e-16, NES=+0.35, r2=1.0)", "NEW_CANONICAL_SOLOLTR_DISCOVERY"),
        ("Tier2_NonRetroVNTR", "POLYLTR_LTR10A_chr19_2817464", "chr19:2817464", "57-bp CACCTG/ZEB1 VNTR (non-retrotransposon)", "2,841 bp range (24-109 ZEB1 motifs, r=0.949); continuous length beats rs2537856 on ZNF554 (MAGE P=1.4e-5 dAIC=-4.9; GEUVADIS P=8.3e-6)", "ZNF554 eQTL (34 GTEx tissues); THOP1 absorbed by rs2537856", "VALIDATED_REGULATORY_VNTR (reclassified out of solo-LTRs)"),
        ("KillerTest_Nuanced", "GEVE_HERVW_chr7_108340388", "chr7:108340388", "HERV-W gag FS (7:108340388:G:GT)", "NEUROD1/RCOR1/BAF ChIP; CommonMind DLPFC cortical NRCAM sQTL PIP=0.186 (27x above rs12056165)", "Plasma NRCAM GWAS (n=58k) & UKB-PPP pQTL & LCL eQTL ALL driven by rs12056165 (PIP=0.824 vs 0.000)", "RULED_OUT_FOR_EXPRESSION_AND_PQTL (brain sQTL only)"),
        ("KillerTest_Falsified", "GEVE_HML-3_chr15_89236044", "chr15:89236044", "HML-3 Pol Intact vs Intact_FS_End", "Nested Alu poly-T multiallelic mod-3 + Ridge CV R2=0.829 (90.8% exact dosage accuracy across 368 HPRC donors)", "Independent non-HPRC Mandage (n=1,542) P=0.997 NULL; independent Houldcroft qPCR (n=599) flips sign P=0.015", "FALSIFIED_RETIRED (discovery-set false positive)"),
    ]
    lead_rows = [
        {"tier": a, "locus_or_trait": b, "grch38_coord": c, "element_type": d, "molecular_mechanism": e, "genetic_and_coloc_evidence": f, "causal_verdict": g}
        for a, b, c, d, e, f, g in curated_leads
    ]
    write_tsv(os.path.join(args.outdir, "tables", "11_validated_mechanistic_leads_summary.tsv"), lead_rows)

    # Copy compressed raw genotype & marker matrices for completeness
    for src, dst_name in [
        (args.hap_genotypes, "haplotype_genotypes_754.tsv.gz"),
        (args.donor_dosage, "donor_dosage_377.tsv.gz"),
    ]:
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(args.outdir, "tables", dst_name))

    # Gzip best_marker_snps_per_trait.tsv into tables/
    with open_text(args.best_markers) as fin, gzip.open(os.path.join(args.outdir, "tables", "best_marker_snps_per_trait.tsv.gz"), "wt") as fout:
        shutil.copyfileobj(fin, fout)

    # Compute rich summary JSON for README & overview plots
    fst_vals = [float(r["global_Fst"]) for r in popgen_rows if r["global_Fst"] != "NA"]
    hwe_fail = sum(1 for r in popgen_rows if r["HWE_P_autosome"] != "NA" and float(r["HWE_P_autosome"]) < 1e-6)
    n_hwe_tested = sum(1 for r in popgen_rows if r["HWE_P_autosome"] != "NA")
    top_fst = sorted([r for r in popgen_rows if r["global_Fst"] != "NA"], key=lambda r: -float(r["global_Fst"]))[:15]
    summary = {
        "release_version": "v1.0",
        "ref_build": "GRCh38",
        "n_donors": len(cohort_rows),
        "n_haplotypes": len(cohort_rows) * 2,
        "superpop_counts": dict(Counter(r["superpopulation"] for r in cohort_rows)),
        "n_master_loci": len(master_rows),
        "n_master_by_class": dict(Counter(r["element_class"] for r in master_rows)),
        "n_clean_pfam_orf_features": len(orf_rows),
        "n_ref_disrupted_rescued_orfs": len(rescued_rows),
        "n_line1_pfam_loci": len(l1_rows),
        "n_line1_full_dual_intact_rc": n_rc_full,
        "n_polymorphic_traits": len(popgen_rows),
        "n_poly_by_category": dict(Counter(r["trait_category"] for r in popgen_rows)),
        "n_poly_by_tag_tier": dict(Counter(r["tag_tier"] for r in popgen_rows)),
        "n_poly_by_pop_specificity": dict(Counter(r["pop_specificity"] for r in popgen_rows)),
        "n_hml2_updated_loci": len(hml2_rows),
        "n_sololtr_audited": len(solo_rows),
        "n_sololtr_canonical": sum(1 for r in solo_rows if "CANONICAL_SOLO_LTR" in r["purity_class"]),
        "median_global_Fst": round(float(np.median(fst_vals)), 4) if fst_vals else None,
        "p95_global_Fst": round(float(np.percentile(fst_vals, 95)), 4) if fst_vals else None,
        "max_global_Fst": round(float(max(fst_vals)), 4) if fst_vals else None,
        "hwe_autosomes_tested": n_hwe_tested,
        "hwe_p_lt_1e6": hwe_fail,
        "top_15_fst_traits": [
            {
                "trait_id": r["trait_id"], "family": r["family"], "subfamily": r["subfamily"],
                "global_Fst": r["global_Fst"], "max_pairwise_Fst": r["max_pairwise_Fst"], "max_Fst_pair": r["max_Fst_pair"],
                "AF_AFR": r["AF_AFR"], "AF_EAS": r["AF_EAS"], "AF_EUR": r["AF_EUR"], "gencode": r["gencode_v41_gene"],
            }
            for r in top_fst
        ],
    }
    with open(os.path.join(args.outdir, "reference_build_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps({k: v for k, v in summary.items() if k != "top_15_fst_traits"}, indent=2), file=sys.stderr)
    return summary


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Build Pan-HERV & Retroelement Population Genetic Reference v1.0.")
    ap.add_argument("--donor-metadata", required=True)
    ap.add_argument("--donor-poly-burdens", required=True)
    ap.add_argument("--clean-donor-burden", required=True)
    ap.add_argument("--clean-locus-summary", required=True)
    ap.add_argument("--v1-locus-summary", required=True)
    ap.add_argument("--r3delta-locus-summary", required=True)
    ap.add_argument("--main-catalog", required=True)
    ap.add_argument("--r3delta-catalog", required=True)
    ap.add_argument("--hml2-clusters", required=True)
    ap.add_argument("--traits-catalog", required=True)
    ap.add_argument("--hap-genotypes", required=True)
    ap.add_argument("--donor-dosage", required=True)
    ap.add_argument("--best-markers", required=True)
    ap.add_argument("--gwas-hits", required=True)
    ap.add_argument("--mage-eqtl-hits", required=True)
    ap.add_argument("--mage-sqtl-hits", required=True)
    ap.add_argument("--direct-mage-hits", required=True)
    ap.add_argument("--fire-results", required=True)
    ap.add_argument("--mc5-summary", required=True)
    ap.add_argument("--hic-summary", required=True)
    ap.add_argument("--kinnex-summary", required=True)
    ap.add_argument("--sololtr-purity", required=True)
    ap.add_argument("--c1-127-atlas", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)
    build_reference_release(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
