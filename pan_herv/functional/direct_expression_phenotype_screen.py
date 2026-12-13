#!/usr/bin/env python3
"""Direct individual-level association testing using exact assembly-called retroelement genotypes:
  1. Direct MAGE 1KGP LCL cis-eQTL screen (full covariate + pop/sex sensitivity models, BH-FDR).
  2. Direct cellular phenotype screens (Mandage 2017 EBV copy number, Houldcroft 2014 EBV qPCR,
     Im 2012 intrinsic LCL proliferation) for both genome-wide retroelement burdens and individual loci.

Follows HML-2 manuscript methodological safeguards:
  - Excludes NA11919 from stale MAGE v1 processed matrices (MAGE 2026 identity correction).
  - Never treats technical errors as 0; drops NA observations per test.
  - Reports both full-covariate (sex + superpop + genotype/expression PCs) and pop+sex-only sensitivity models.
  - Rank inverse-normal transforms cellular phenotypes for primary regression to guard against outlier leverage,
    while also reporting Spearman rho.
  - Controls multiplicity with Benjamini-Hochberg FDR within each prespecified test family.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats


def open_text(path: str):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else open(path, "r", encoding="utf-8", errors="replace")


def rank_int(y: np.ndarray) -> np.ndarray:
    """Blom rank-based inverse-normal transformation."""
    n = len(y)
    ranks = stats.rankdata(y, method="average")
    p = (ranks - 0.375) / (n + 0.25)
    return stats.norm.ppf(p)


def bh_fdr(pvals: Sequence[float]) -> List[float]:
    n = len(pvals)
    if n == 0:
        return []
    arr = np.asarray(pvals, dtype=np.float64)
    order = np.argsort(arr)
    ranked = arr[order]
    q = np.empty(n, dtype=np.float64)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = ranked[i] * n / float(i + 1)
        if val < prev:
            prev = val
        q[i] = min(1.0, prev)
    out = np.empty(n, dtype=np.float64)
    out[order] = q
    return out.tolist()


def ols_first_predictor(x: np.ndarray, y: np.ndarray, covs: Optional[np.ndarray]) -> Tuple[float, float, float, float]:
    """Exact OLS regression of y on [intercept, x, covs] using QR/SVD-safe residualization.

    Returns (beta, se, t_stat, pval). Uses Frisch-Waugh-Lovell projection orthogonal to [1, covs]
    for numerical stability and speed.
    """
    n = len(y)
    if covs is not None and covs.shape[1] > 0:
        Z = np.column_stack([np.ones(n, dtype=np.float64), covs])
    else:
        Z = np.ones((n, 1), dtype=np.float64)

    # Orthonormal basis Q for column space of Z via SVD (drops rank-deficient/constant cols cleanly)
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    rank = int((s > 1e-10 * s[0]).sum()) if len(s) > 0 and s[0] > 0 else 0
    df = n - rank - 1
    if df <= 2:
        return (float("nan"), float("nan"), float("nan"), float("nan"))
    Q = U[:, :rank]

    x_res = x - Q @ (Q.T @ x)
    y_res = y - Q @ (Q.T @ y)
    xtx = float(np.dot(x_res, x_res))
    if xtx <= 1e-10:
        return (float("nan"), float("nan"), float("nan"), float("nan"))

    beta = float(np.dot(x_res, y_res)) / xtx
    resid = y_res - beta * x_res
    s2 = float(np.dot(resid, resid)) / float(df)
    se = math.sqrt(max(0.0, s2 / xtx))
    if se <= 0.0:
        return (beta, 0.0, float("nan"), float("nan"))
    t_stat = beta / se
    pval = float(2.0 * stats.t.sf(abs(t_stat), df))
    return (beta, se, t_stat, pval)


def build_pop_sex_matrix(sample_ids: Sequence[str], donor_meta: Dict[str, dict]) -> np.ndarray:
    """One-hot encode sex + superpopulation dummies (rank-safe via SVD in OLS)."""
    superpops = sorted({donor_meta[s]["superpopulation"] for s in sample_ids if donor_meta[s]["superpopulation"] != "NA"})
    cols = []
    # Sex indicator (M=1, F/NA=0)
    cols.append(np.array([1.0 if donor_meta[s]["sex"] == "M" else 0.0 for s in sample_ids], dtype=np.float64))
    # Superpopulation indicators (omit first level as reference)
    for sp in superpops[1:]:
        cols.append(np.array([1.0 if donor_meta[s]["superpopulation"] == sp else 0.0 for s in sample_ids], dtype=np.float64))
    return np.column_stack(cols) if cols else np.zeros((len(sample_ids), 0), dtype=np.float64)


def load_mage_covariates(cov_path: str, sample_ids: Sequence[str], max_expr_pcs: int = 10, max_geno_pcs: int = 5) -> np.ndarray:
    """Load MAGE eQTL covariates for sample_ids (sex + genotype PCs + top expression PCs)."""
    with open_text(cov_path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        s_to_col = {s: idx for idx, s in enumerate(hdr)}
        cols_idx = [s_to_col.get(s, -1) for s in sample_ids]
        cov_rows = []
        n_gpc = 0
        n_epc = 0
        for line in f:
            parts = line.rstrip("\n").split("\t")
            cid = parts[0]
            cl = cid.lower()
            keep = False
            if cl == "sex":
                keep = True
            elif "geno" in cl or cl.startswith("pc") or "ancestry" in cl:
                if n_gpc < max_geno_pcs:
                    keep = True
                    n_gpc += 1
            elif "peer" in cl or "expr" in cl or "pf" in cl or "factor" in cl or "sv" in cl:
                if n_epc < max_expr_pcs:
                    keep = True
                    n_epc += 1
            if not keep:
                continue
            vals = []
            ok = True
            for ci in cols_idx:
                if ci < 0 or ci >= len(parts):
                    ok = False
                    break
                v = parts[ci]
                if v in ("XY", "M"):
                    vals.append(1.0)
                elif v in ("XX", "F"):
                    vals.append(0.0)
                else:
                    try:
                        vals.append(float(v))
                    except ValueError:
                        ok = False
                        break
            if ok:
                cov_rows.append(np.array(vals, dtype=np.float64))
    if not cov_rows:
        return np.zeros((len(sample_ids), 0), dtype=np.float64)
    return np.column_stack(cov_rows)


def load_ensembl_symbol_map(mage_eqtl_path: str, mage_sqtl_path: str) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    for p in (mage_eqtl_path, mage_sqtl_path):
        if not p or not os.path.exists(p):
            continue
        with open_text(p) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                eid = row.get("ensemblID", "")
                sym = row.get("geneSymbol", "")
                if eid and sym and eid not in mapping:
                    mapping[eid] = sym
    return mapping


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Direct MAGE cis-eQTL and cellular phenotype association screen.")
    ap.add_argument("--traits-catalog", required=True)
    ap.add_argument("--donor-dosage", required=True)
    ap.add_argument("--donor-burdens", required=True)
    ap.add_argument("--donor-metadata", required=True)
    ap.add_argument("--mage-expr", required=True)
    ap.add_argument("--mage-cov", required=True)
    ap.add_argument("--mage-eqtl", default="")
    ap.add_argument("--mage-sqtl", default="")
    ap.add_argument("--cis-window-bp", type=int, default=500000)
    ap.add_argument("--priority-cis-window-bp", type=int, default=1000000)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)

    # 1. Load donor metadata, traits, diploid dosages, and donor burdens
    donor_meta: Dict[str, dict] = {}
    with open_text(args.donor_metadata) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            donor_meta[row["sample_id"]] = row

    traits: Dict[str, dict] = {}
    with open_text(args.traits_catalog) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            row["start"] = int(row["start"])
            row["end"] = int(row["end"])
            traits[row["trait_id"]] = row

    dosage_map: Dict[str, np.ndarray] = {}
    with open_text(args.donor_dosage) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        all_donors = hdr[1:]
        donor_to_idx = {d: i for i, d in enumerate(all_donors)}
        for line in f:
            parts = line.rstrip("\n").split("\t")
            tid = parts[0]
            if tid in traits:
                dosage_map[tid] = np.array([-1 if v == "NA" else int(v) for v in parts[1:]], dtype=np.int8)

    burdens: Dict[str, np.ndarray] = {}
    with open_text(args.donor_burdens) as f:
        r = csv.DictReader(f, delimiter="\t")
        bcols = [c for c in (r.fieldnames or []) if c != "sample_id"]
        tmp = {c: np.full(len(all_donors), np.nan, dtype=np.float64) for c in bcols}
        for row in r:
            idx = donor_to_idx.get(row["sample_id"])
            if idx is not None:
                for c in bcols:
                    tmp[c][idx] = float(row[c])
        burdens = tmp

    ens_to_sym = load_ensembl_symbol_map(args.mage_eqtl, args.mage_sqtl)

    # 2. DIRECT MAGE cis-eQTL SCREEN
    mage_results: List[dict] = []
    with open_text(args.mage_expr) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        mage_hdr_idx = {s: idx for idx, s in enumerate(hdr[4:], start=4)}
        # Exclude NA11919 per MAGE 2026 identity correction
        mage_donors = [d for d in all_donors if d in mage_hdr_idx and d != "NA11919"]
        mage_col_idx = [mage_hdr_idx[d] for d in mage_donors]
        mage_d_idx = [donor_to_idx[d] for d in mage_donors]
        print(f"[expr] Direct MAGE overlap (excl. NA11919): {len(mage_donors)} donors", file=sys.stderr)

        # Index expressed genes by chromosome
        genes_by_chrom: Dict[str, List[Tuple[int, str, np.ndarray]]] = defaultdict(list)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            ch = parts[0]
            tss = int(parts[1])
            gid = parts[3]
            vals = np.array([float(parts[ci]) for ci in mage_col_idx], dtype=np.float64)
            genes_by_chrom[ch].append((tss, gid, vals))

    pop_sex_mage = build_pop_sex_matrix(mage_donors, donor_meta)
    full_cov_mage_raw = load_mage_covariates(args.mage_cov, mage_donors, max_expr_pcs=8, max_geno_pcs=5)
    full_cov_mage = np.column_stack([pop_sex_mage, full_cov_mage_raw]) if full_cov_mage_raw.shape[1] > 0 else pop_sex_mage
    print(f"[expr] MAGE covariate matrix shape: pop_sex={pop_sex_mage.shape}, full={full_cov_mage.shape}", file=sys.stderr)

    for tid, tr in traits.items():
        if tid not in dosage_map:
            continue
        x_all = dosage_map[tid][mage_d_idx]
        valid = x_all >= 0
        n_val = int(valid.sum())
        if n_val < 30:
            continue
        xv = x_all[valid].astype(np.float64)
        allele_sum = int(xv.sum())
        mac = min(allele_sum, 2 * n_val - allele_sum)
        if mac < 4 or np.unique(xv).size < 2:
            continue

        ch = tr["chrom"]
        genes = genes_by_chrom.get(ch, [])
        if not genes:
            continue
        is_prio = tr["trait_category"] in ("HERV_ORF_RESTORED", "HERV_ORF_POLYMORPHIC_LOSS", "METAVIRIDAE_CODING_POLY", "HERV_PROVIRUS_STRUCTURAL")
        win = args.priority_cis_window_bp if is_prio else args.cis_window_bp
        mid = (tr["start"] + tr["end"]) // 2

        cov_full_v = full_cov_mage[valid]
        cov_ps_v = pop_sex_mage[valid]

        for tss, gid, y_all in genes:
            dist = tss - mid
            if abs(dist) > win:
                continue
            yv = y_all[valid]
            b_f, se_f, t_f, p_f = ols_first_predictor(xv, yv, cov_full_v)
            if math.isnan(p_f):
                continue
            b_ps, se_ps, t_ps, p_ps = ols_first_predictor(xv, yv, cov_ps_v)
            mage_results.append({
                "trait_id": tid,
                "locus_id": tr["locus_id"],
                "trait_category": tr["trait_category"],
                "element_class": tr["element_class"],
                "family": tr["family"],
                "subfamily": tr["subfamily"],
                "gene_symbol": tr["gene_symbol"],
                "gencode_v41_gene": tr["gencode_v41_gene"],
                "allele1_def": tr["allele1_def"],
                "chrom": ch,
                "elem_start": tr["start"],
                "elem_end": tr["end"],
                "target_ensembl_id": gid,
                "target_gene_symbol": ens_to_sym.get(gid, gid),
                "tss_dist_bp": dist,
                "n_mage": n_val,
                "mac_mage": mac,
                "beta_full": b_f,
                "se_full": se_f,
                "t_full": t_f,
                "pval_full": p_f,
                "beta_popsex": b_ps,
                "se_popsex": se_ps,
                "pval_popsex": p_ps,
            })

    if mage_results:
        q_all = bh_fdr([r["pval_full"] for r in mage_results])
        q_ps = bh_fdr([r["pval_popsex"] if not math.isnan(r["pval_popsex"]) else 1.0 for r in mage_results])
        # Category-level FDR
        by_cat_idx: Dict[str, List[int]] = defaultdict(list)
        for i, r in enumerate(mage_results):
            by_cat_idx[r["trait_category"]].append(i)
            r["q_bh_all"] = q_all[i]
            r["q_bh_popsex"] = q_ps[i]
        for cat, idxs in by_cat_idx.items():
            qc = bh_fdr([mage_results[i]["pval_full"] for i in idxs])
            for i, qv in zip(idxs, qc):
                mage_results[i]["q_bh_category"] = qv
        mage_results.sort(key=lambda r: r["pval_full"])

    # Write top MAGE hits (all p < 0.01 or q < 0.25) + summary of all tested
    mage_sig_out = os.path.join(args.outdir, "direct_mage_ciseqtl_hits.tsv")
    mage_keep = [r for r in mage_results if r["pval_full"] <= 0.01 or r["q_bh_all"] <= 0.25 or r["q_bh_category"] <= 0.25]
    if mage_keep:
        with open(mage_sig_out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(mage_keep[0].keys()), delimiter="\t")
            w.writeheader()
            for r in mage_keep:
                row_f = dict(r)
                for k in ("beta_full", "se_full", "t_full", "beta_popsex", "se_popsex"):
                    row_f[k] = f"{r[k]:.5f}" if not math.isnan(r[k]) else "NA"
                for k in ("pval_full", "pval_popsex", "q_bh_all", "q_bh_popsex", "q_bh_category"):
                    row_f[k] = f"{r[k]:.3e}" if not math.isnan(r[k]) else "NA"
                w.writerow(row_f)
    else:
        open(mage_sig_out, "w").close()

    # 3. DIRECT CELLULAR PHENOTYPE SCREEN (Mandage EBV, Houldcroft EBV qPCR, Im intrinsic growth)
    pheno_specs = [
        ("mandage_ebv", "Mandage2017_EBV_copy_number"),
        ("houldcroft_ebv", "Houldcroft2014_EBV_qPCR"),
        ("im_igrowth", "Im2012_LCL_intrinsic_growth"),
    ]
    burden_rows: List[dict] = []
    locus_pheno_rows: List[dict] = []

    for pcol, plabel in pheno_specs:
        p_donors = [d for d in all_donors if donor_meta[d].get(pcol, "NA") != "NA"]
        if len(p_donors) < 20:
            continue
        p_d_idx = [donor_to_idx[d] for d in p_donors]
        y_raw = np.array([float(donor_meta[d][pcol]) for d in p_donors], dtype=np.float64)
        y_int = rank_int(y_raw)
        cov_ps = build_pop_sex_matrix(p_donors, donor_meta)
        print(f"[pheno] {plabel}: n={len(p_donors)} direct HPRC donors", file=sys.stderr)

        # Family A: Aggregate retroelement burdens
        fam_a = []
        for bname, bvec in burdens.items():
            xv = bvec[p_d_idx]
            if np.nanstd(xv) <= 0:
                continue
            b, se, t, p = ols_first_predictor(xv, y_int, cov_ps)
            rho, p_sp = stats.spearmanr(xv, y_raw)
            fam_a.append({
                "phenotype": plabel,
                "burden_name": bname,
                "n_donors": len(p_donors),
                "beta_rank_int": b,
                "se_rank_int": se,
                "t_stat": t,
                "pval": p,
                "spearman_rho": float(rho),
                "spearman_pval": float(p_sp),
            })
        if fam_a:
            qs = bh_fdr([r["pval"] for r in fam_a])
            for r, q in zip(fam_a, qs):
                r["q_bh_family"] = q
            burden_rows.extend(fam_a)

        # Family B: Locus-specific common polymorphic retroelements (MAC >= 8 in phenotype cohort)
        fam_b = []
        for tid, tr in traits.items():
            if tid not in dosage_map:
                continue
            x_all = dosage_map[tid][p_d_idx]
            valid = x_all >= 0
            n_val = int(valid.sum())
            if n_val < 25:
                continue
            xv = x_all[valid].astype(np.float64)
            asum = int(xv.sum())
            mac = min(asum, 2 * n_val - asum)
            if mac < 8 or np.unique(xv).size < 2:
                continue
            b, se, t, p = ols_first_predictor(xv, y_int[valid], cov_ps[valid])
            if math.isnan(p):
                continue
            fam_b.append({
                "phenotype": plabel,
                "trait_id": tid,
                "locus_id": tr["locus_id"],
                "trait_category": tr["trait_category"],
                "element_class": tr["element_class"],
                "family": tr["family"],
                "subfamily": tr["subfamily"],
                "gencode_v41_gene": tr["gencode_v41_gene"],
                "allele1_def": tr["allele1_def"],
                "n_donors": n_val,
                "mac": mac,
                "beta_rank_int": b,
                "se_rank_int": se,
                "t_stat": t,
                "pval": p,
            })
        if fam_b:
            qs = bh_fdr([r["pval"] for r in fam_b])
            for r, q in zip(fam_b, qs):
                r["q_bh_pheno"] = q
            fam_b.sort(key=lambda r: r["pval"])
            locus_pheno_rows.extend(fam_b)

    # Cross-check Mandage vs Houldcroft EBV directional replication
    hould_map = {r["trait_id"]: r for r in locus_pheno_rows if r["phenotype"] == "Houldcroft2014_EBV_qPCR"}
    for r in locus_pheno_rows:
        if r["phenotype"] == "Mandage2017_EBV_copy_number":
            hm = hould_map.get(r["trait_id"])
            if hm:
                r["houldcroft_beta"] = f"{hm['beta_rank_int']:.4f}"
                r["houldcroft_pval"] = f"{hm['pval']:.3e}"
                r["ebv_direction_concordant"] = int((r["beta_rank_int"] > 0) == (hm["beta_rank_int"] > 0))
            else:
                r["houldcroft_beta"] = "NA"
                r["houldcroft_pval"] = "NA"
                r["ebv_direction_concordant"] = "NA"
        else:
            r["houldcroft_beta"] = "NA"
            r["houldcroft_pval"] = "NA"
            r["ebv_direction_concordant"] = "NA"

    # Write burden results & top locus phenotype results
    burden_out = os.path.join(args.outdir, "direct_phenotype_burden_results.tsv")
    if burden_rows:
        with open(burden_out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(burden_rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in burden_rows:
                rf = dict(r)
                for k in ("beta_rank_int", "se_rank_int", "t_stat", "spearman_rho"):
                    rf[k] = f"{r[k]:.5f}" if not math.isnan(r[k]) else "NA"
                for k in ("pval", "spearman_pval", "q_bh_family"):
                    rf[k] = f"{r[k]:.3e}" if not math.isnan(r[k]) else "NA"
                w.writerow(rf)

    pheno_out = os.path.join(args.outdir, "direct_phenotype_locus_hits.tsv")
    pheno_keep = [r for r in locus_pheno_rows if r["pval"] <= 0.01 or r["q_bh_pheno"] <= 0.25]
    if pheno_keep:
        with open(pheno_out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(pheno_keep[0].keys()), delimiter="\t")
            w.writeheader()
            for r in pheno_keep:
                rf = dict(r)
                for k in ("beta_rank_int", "se_rank_int", "t_stat"):
                    rf[k] = f"{r[k]:.5f}" if not math.isnan(r[k]) else "NA"
                for k in ("pval", "q_bh_pheno"):
                    rf[k] = f"{r[k]:.3e}" if not math.isnan(r[k]) else "NA"
                w.writerow(rf)
    else:
        open(pheno_out, "w").close()

    summary = {
        "n_mage_direct_donors": len(mage_donors),
        "n_mage_ciseqtl_tests": len(mage_results),
        "n_mage_q_bh_all_lt_005": sum(1 for r in mage_results if r["q_bh_all"] < 0.05),
        "n_mage_q_bh_all_lt_010": sum(1 for r in mage_results if r["q_bh_all"] < 0.10),
        "n_mage_q_bh_cat_lt_005": sum(1 for r in mage_results if r["q_bh_category"] < 0.05),
        "n_mage_nominal_p_lt_1e4": sum(1 for r in mage_results if r["pval_full"] < 1e-4),
        "n_pheno_burden_tests": len(burden_rows),
        "n_pheno_burden_q_lt_005": sum(1 for r in burden_rows if r["q_bh_family"] < 0.05),
        "n_pheno_locus_tests": len(locus_pheno_rows),
        "n_pheno_locus_q_lt_005": sum(1 for r in locus_pheno_rows if r["q_bh_pheno"] < 0.05),
        "n_pheno_locus_q_lt_010": sum(1 for r in locus_pheno_rows if r["q_bh_pheno"] < 0.10),
    }
    with open(os.path.join(args.outdir, "direct_expression_phenotype_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
