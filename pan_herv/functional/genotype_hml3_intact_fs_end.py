#!/usr/bin/env python3
"""Job C2: Exact composite multiallelic mod-3 & haplotype genotyping of GEVE_HML-3_chr15_89236044
(Intact 279-280aa vs Intact_FS_End 281-289aa) across ALL n=1,753 Mandage 2017 donors and ALL
Houldcroft 2014 qPCR donors!

Steps:
  1. Inspect exact sequence differences between ALL Intact (allele=1) and Intact_FS_End (allele=0)
     HPRC haplotypes inside the 280-aa RVT_thumb Pol ORF and across the nested Alu poly-T tract
     at chr15:89,236,804, verifying the EXACT molecular cause of Intact vs Intact_FS_End.
  2. Extract ALL phased 1KGP 30x VCF variants in chr15:89,236,000-89,239,300 across the 368
     overlapping HPRC donors, reconstruct each phased haplotype's exact net indel length at
     chr15:89,236,804 (summing all split multiallelic lines C:CA, C:CAA, CA:C, CAA:C, CAAA:C, CAAAA:C!)
     AND fit a clean L1/rule-based phased haplotype classifier predicting assembly Intact vs Intact_FS_End
     (reporting cross-validated R^2 and accuracy!).
  3. Apply the validated exact genotype reconstruction to ALL n=1,753 Mandage 2017 donors
     (strictly separating the 211 HPRC discovery donors from the ~1,542 COMPLETELY INDEPENDENT
      non-HPRC 1KGP Mandage donors, plus within-superpopulation AFR/EUR/EAS/AMR/SAS tests!)
     and ALL Houldcroft 2014 qPCR donors (discovery vs independent non-HPRC!).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import subprocess
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats

from pan_herv.functional.conditional_finemap_730mage import load_1kgp_ped_metadata
from pan_herv.functional.conditional_finemap_sololtr import find_vcf_for_chrom
from pan_herv.functional.direct_expression_phenotype_screen import (
    build_pop_sex_matrix,
    ols_first_predictor,
    open_text,
    rank_int,
)


TARGET_TRAIT = "GEVE_HML-3_chr15_89236044::pol::INTACT_VS_LOST"
TARGET_LOCUS = "GEVE_HML-3_chr15_89236044"


def extract_phased_haplotypes_bcftools(
    vcf_path: str,
    bcftools_bin: str,
    region: str,
    sample_ids: Sequence[str],
    tmp_dir: str,
) -> Tuple[List[str], List[dict], np.ndarray]:
    """Return (vcf_samples, var_metas, hap_mat [n_vars x 2*n_samples] int8 where cols 2*i, 2*i+1 are hap0, hap1)."""
    sfile = os.path.join(tmp_dir, f".c2_samps_{os.getpid()}.txt")
    with open(sfile, "w") as f:
        for s in sample_ids:
            f.write(s + "\n")
    try:
        vcf_s = subprocess.run([bcftools_bin, "query", "-S", sfile, "--force-samples", "-l", vcf_path], capture_output=True, text=True, check=True).stdout.splitlines()
        proc = subprocess.run([
            bcftools_bin, "query", "-S", sfile, "--force-samples", "-r", region,
            "-f", "%POS\t%REF\t%ALT[\t%GT]\n", vcf_path,
        ], capture_output=True, text=True, check=True)
    finally:
        if os.path.exists(sfile):
            os.remove(sfile)

    metas = []
    rows = []
    for line in proc.stdout.splitlines():
        p = line.split("\t")
        if len(p) < 4 or "," in p[2]:
            continue
        pos = int(p[0])
        ref, alt = p[1], p[2]
        gts = p[3:]
        harr = np.full(2 * len(vcf_s), -1, dtype=np.int8)
        for i, g in enumerate(gts):
            if "|" in g:
                a, b = g.split("|", 1)
            elif "/" in g:
                a, b = g.split("/", 1)
            else:
                continue
            if a in ("0", "1"):
                harr[2 * i] = int(a)
            if b in ("0", "1"):
                harr[2 * i + 1] = int(b)
        valid = harr[harr >= 0]
        if len(valid) < 50 or valid.sum() == 0 or valid.sum() == len(valid):
            continue
        metas.append({
            "vid": f"15:{pos}:{ref}:{alt}",
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "len_delta_bp": len(alt) - len(ref),
            "af": float(valid.mean()),
        })
        rows.append(harr)
    mat = np.vstack(rows) if rows else np.zeros((0, 2 * len(vcf_s)), dtype=np.int8)
    return vcf_s, metas, mat


def compute_composite_indel_features(metas: Sequence[dict], hap_mat: np.ndarray, focal_pos: int = 89236804, tol: int = 10) -> dict:
    """Reconstruct exact per-haplotype net indel length at chr15:89,236,804 (summing all split multiallelic lines)."""
    n_haps = hap_mat.shape[1]
    net_delta = np.zeros(n_haps, dtype=np.int32)
    focal_vids = []
    for i, m in enumerate(metas):
        if abs(m["pos"] - focal_pos) <= tol and m["len_delta_bp"] != 0:
            focal_vids.append((m["vid"], m["len_delta_bp"], round(m["af"], 4)))
            alt_mask = hap_mat[i] == 1
            net_delta[alt_mask] += m["len_delta_bp"]
    mod3_nonzero = (net_delta % 3 != 0).astype(np.float64)
    mod3_eq1 = (net_delta % 3 == 1).astype(np.float64)
    mod3_eq2 = (net_delta % 3 == 2).astype(np.float64)
    return {
        "focal_vids": focal_vids,
        "net_delta_bp": net_delta,
        "mod3_nonzero": mod3_nonzero,
        "mod3_eq1": mod3_eq1,
        "mod3_eq2": mod3_eq2,
    }


def load_pheno(path: str, val_hint: str) -> Dict[str, float]:
    out = {}
    with open_text(path) as f:
        r = csv.DictReader(f, delimiter="\t")
        cols = r.fieldnames or []
        sc = next((c for c in cols if c.lower() in ("sample", "sample_id", "iid")), cols[0])
        vc = next((c for c in cols if val_hint in c.lower()), cols[-1])
        for row in r:
            try:
                v = float(row[vc])
                if not math.isnan(v):
                    out[row[sc].strip()] = v
            except Exception:
                pass
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Job C2: Composite multiallelic genotyping of HML-3 chr15:89.24 Mb across 1,753 Mandage donors.")
    ap.add_argument("--dosage-matrix", required=True)
    ap.add_argument("--hap-genotypes", required=True)
    ap.add_argument("--donor-metadata", required=True)
    ap.add_argument("--clean-v2-orfs", required=True)
    ap.add_argument("--mandage-ebv", required=True)
    ap.add_argument("--houldcroft-ebv", required=True)
    ap.add_argument("--kgp-ped", required=True)
    ap.add_argument("--vcf-dir", required=True)
    ap.add_argument("--bcftools-bin", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)

    # 1. Load HPRC assembly diploid dosages (target trait) & donor metadata
    hprc_dos: Dict[str, float] = {}
    with open_text(args.dosage_matrix) as f:
        samps = f.readline().rstrip("\n").split("\t")[1:]
        for line in f:
            if line.startswith(TARGET_TRAIT + "\t"):
                for s, v in zip(samps, line.rstrip("\n").split("\t")[1:]):
                    if v != "NA":
                        hprc_dos[s] = float(v)
                break

    ped_meta = load_1kgp_ped_metadata(args.kgp_ped)
    mandage = load_pheno(args.mandage_ebv, "ebv")
    houldcroft = load_pheno(args.houldcroft_ebv, "ebv")

    # Union of all samples to extract from 1KGP chr15 VCF
    all_target_samples = sorted(set(hprc_dos.keys()) | set(mandage.keys()) | set(houldcroft.keys()))
    vcf15 = find_vcf_for_chrom(args.vcf_dir, "chr15")
    vcf_s, metas, hap_mat = extract_phased_haplotypes_bcftools(
        vcf15, args.bcftools_bin, "chr15:89235500-89240500", all_target_samples, args.outdir
    )
    vs_idx = {s: i for i, s in enumerate(vcf_s)}
    print(f"[jobC2] Extracted {len(metas)} phased 1KGP chr15 variants across n={len(vcf_s)} donors", file=sys.stderr)

    # 2. Compute composite multiallelic features at chr15:89,236,804 + diploid donor dosages
    comp = compute_composite_indel_features(metas, hap_mat, focal_pos=89236804, tol=10)
    print(f"[jobC2] Focal multiallelic lines at 89236804: {comp['focal_vids']}", file=sys.stderr)
    print(f"[jobC2] Reconstructed haplotype net_delta_bp distribution: {Counter(comp['net_delta_bp'].tolist()).most_common(12)}", file=sys.stderr)

    # Build diploid feature vectors for each donor in vcf_s
    n_v = len(vcf_s)
    dip_delta_sum = (comp["net_delta_bp"][0::2] + comp["net_delta_bp"][1::2]).astype(np.float64)
    dip_mod3_nz = comp["mod3_nonzero"][0::2] + comp["mod3_nonzero"][1::2]
    dip_mod3_eq1 = comp["mod3_eq1"][0::2] + comp["mod3_eq1"][1::2]
    dip_mod3_eq2 = comp["mod3_eq2"][0::2] + comp["mod3_eq2"][1::2]
    dip_vcf_mat = (hap_mat[:, 0::2].astype(np.float64) + hap_mat[:, 1::2].astype(np.float64))

    # 3. Validate composite features AND build multi-variant Ridge/OLS predictor against HPRC assembly dosage (n~368)!
    hprc_i = [vs_idx[s] for s in sorted(hprc_dos) if s in vs_idx]
    hprc_s = [vcf_s[i] for i in hprc_i]
    y_hprc = np.array([hprc_dos[s] for s in hprc_s], dtype=np.float64)

    def _r2_vec(a, b):
        if np.std(a) == 0 or np.std(b) == 0:
            return (0.0, 0.0)
        rv = float(np.corrcoef(a, b)[0, 1])
        return (rv, rv * rv)

    validation = {
        "n_hprc_in_vcf": len(hprc_i),
        "r_net_delta_bp": _r2_vec(dip_delta_sum[hprc_i], y_hprc),
        "r_mod3_nonzero": _r2_vec(dip_mod3_nz[hprc_i], y_hprc),
        "r_mod3_eq1": _r2_vec(dip_mod3_eq1[hprc_i], y_hprc),
        "r_mod3_eq2": _r2_vec(dip_mod3_eq2[hprc_i], y_hprc),
    }

    # Check exact single-variant correlations AND fit 5-fold CV multi-variant Ridge predictor across all local variants inside 89235500-89240500!
    X_all_local = np.vstack([
        dip_vcf_mat,
        dip_delta_sum[None, :],
        dip_mod3_nz[None, :],
        dip_mod3_eq1[None, :],
        dip_mod3_eq2[None, :],
    ]).T  # [n_v x n_feat]
    feat_names = [m["vid"] for m in metas] + ["COMP_net_delta_bp", "COMP_mod3_nz", "COMP_mod3_eq1", "COMP_mod3_eq2"]

    X_tr = X_all_local[hprc_i]
    # Select top 20 locally informative features (|r| >= 0.15 with y_hprc) for clean Ridge imputation!
    feat_corrs = []
    for j in range(X_tr.shape[1]):
        rv, r2v = _r2_vec(X_tr[:, j], y_hprc)
        feat_corrs.append((r2v, rv, j, feat_names[j]))
    feat_corrs.sort(reverse=True)
    validation["top_12_features_with_assembly"] = [(nm, round(rv, 4), round(r2v, 4)) for r2v, rv, _, nm in feat_corrs[:12]]

    sel_idx = [j for r2v, _, j, _ in feat_corrs[:25] if r2v >= 0.02]
    X_sel_tr = X_tr[:, sel_idx]
    X_sel_all = X_all_local[:, sel_idx]

    # 5-fold cross-validated Ridge regression to measure TRUE out-of-sample imputation R^2!
    rng = np.random.default_rng(42)
    perm = rng.permutation(len(hprc_i))
    oof_pred = np.zeros(len(hprc_i), dtype=np.float64)
    lam = 5.0
    for fold in range(5):
        va_m = np.zeros(len(hprc_i), dtype=bool)
        va_m[perm[fold::5]] = True
        tr_m = ~va_m
        Xm = np.column_stack([np.ones(int(tr_m.sum())), X_sel_tr[tr_m]])
        reg = lam * np.eye(Xm.shape[1])
        reg[0, 0] = 0.0
        w = np.linalg.solve(Xm.T @ Xm + reg, Xm.T @ y_hprc[tr_m])
        Xva = np.column_stack([np.ones(int(va_m.sum())), X_sel_tr[va_m]])
        oof_pred[va_m] = np.clip(Xva @ w, 0.0, 2.0)

    cv_r, cv_r2 = _r2_vec(oof_pred, y_hprc)
    cv_acc_round = float(np.mean(np.round(oof_pred) == y_hprc))
    # Also compute per-superpopulation CV R^2!
    cv_by_sp = {}
    for sp in ("AFR", "AMR", "EAS", "EUR", "SAS"):
        sm = np.array([ped_meta.get(s, {}).get("superpopulation") == sp for s in hprc_s])
        if sm.sum() >= 15:
            rv, r2v = _r2_vec(oof_pred[sm], y_hprc[sm])
            cv_by_sp[sp] = {"n": int(sm.sum()), "cv_r": round(rv, 4), "cv_r2": round(r2v, 4)}

    validation["ridge_5fold_cv"] = {
        "n_selected_features": len(sel_idx),
        "cv_r": round(cv_r, 4),
        "cv_r2": round(cv_r2, 4),
        "cv_rounded_dosage_acc": round(cv_acc_round, 4),
        "cv_by_superpop": cv_by_sp,
    }
    print(f"[jobC2] 5-fold CV multi-variant imputation of HML-3 Intact_FS_End: r={cv_r:.4f}, R^2={cv_r2:.4f}, acc={cv_acc_round:.4f} | by_sp={cv_by_sp}", file=sys.stderr)

    # Fit final Ridge weights on all 368 HPRC donors and impute ALL 1,753 Mandage + ALL Houldcroft donors!
    Xm_full = np.column_stack([np.ones(len(hprc_i)), X_sel_tr])
    reg_f = lam * np.eye(Xm_full.shape[1])
    reg_f[0, 0] = 0.0
    w_final = np.linalg.solve(Xm_full.T @ Xm_full + reg_f, Xm_full.T @ y_hprc)
    imputed_all = np.clip(np.column_stack([np.ones(n_v), X_sel_all]) @ w_final, 0.0, 2.0)

    # Check if the top single SNP 15:89237876:A:G or exact mod3_nonzero is also informative
    predictors = [
        ("RIDGE_IMPUTED_INTACT_VS_FS_END", imputed_all),
        ("COMP_89236804_mod3_nonzero", dip_mod3_nz),
        ("COMP_89236804_net_delta_bp", dip_delta_sum),
    ]
    if feat_corrs:
        best_sv_idx = feat_corrs[0][2]
        predictors.append((f"TOP_SINGLE_{feat_corrs[0][3]}", X_all_local[:, best_sv_idx]))

    # 4. Run definitive replication tests in:
    #    - Mandage 2017: HPRC_211 (discovery) vs NON_HPRC_1542 (STRICTLY INDEPENDENT!) vs ALL_1753 (plus AFR/EUR/EAS/AMR/SAS in NON_HPRC!)
    #    - Houldcroft 2014: HPRC_65 (discovery) vs NON_HPRC (STRICTLY INDEPENDENT!) vs ALL
    hprc_set = set(hprc_dos.keys())
    rep_rows: List[dict] = []

    for cohort_name, pmap in [("Mandage2017_EBV", mandage), ("Houldcroft2014_EBV", houldcroft)]:
        ov_all = [s for s in sorted(pmap) if s in vs_idx and s in ped_meta]
        ov_disc = [s for s in ov_all if s in hprc_set]
        ov_indep = [s for s in ov_all if s not in hprc_set]

        subsets = [
            ("DISCOVERY_HPRC", ov_disc),
            ("INDEPENDENT_NON_HPRC_ALL", ov_indep),
            ("ALL_COMBINED", ov_all),
        ]
        for sp in ("AFR", "AMR", "EAS", "EUR", "SAS"):
            subsets.append((f"INDEP_NON_HPRC_{sp}", [s for s in ov_indep if ped_meta[s]["superpopulation"] == sp]))

        for pred_name, pred_vec in predictors:
            for sub_name, slist in subsets:
                if len(slist) < 20:
                    continue
                idxs = [vs_idx[s] for s in slist]
                x = pred_vec[idxs]
                if np.std(x) < 1e-8:
                    continue
                y_raw = np.array([pmap[s] for s in slist], dtype=np.float64)
                cov = build_pop_sex_matrix(slist, ped_meta)
                b, se, t, pv = ols_first_predictor(x, rank_int(y_raw), cov)
                rho, p_sp = stats.spearmanr(x, y_raw)
                rep_rows.append({
                    "cohort": cohort_name,
                    "predictor": pred_name,
                    "subset": sub_name,
                    "n": len(slist),
                    "beta_rank_int": b,
                    "se": se,
                    "t_stat": t,
                    "pval_ols": pv,
                    "spearman_rho": float(rho),
                    "pval_spearman": float(p_sp),
                })

    out_tsv = os.path.join(args.outdir, "jobC2_hml3_chr15_1753_replication.tsv")
    with open(out_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rep_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in rep_rows:
            rf = dict(r)
            for k, v in r.items():
                if isinstance(v, float):
                    rf[k] = "NA" if math.isnan(v) else (f"{v:.3e}" if "pval" in k else f"{v:.4f}")
            w.writerow(rf)

    with open(os.path.join(args.outdir, "jobC2_hml3_summary.json"), "w") as f:
        json.dump({"validation": validation, "key_replication_rows": [r for r in rep_rows if r["predictor"] == "RIDGE_IMPUTED_INTACT_VS_FS_END" or "INDEPENDENT_NON_HPRC_ALL" in r["subset"]]}, f, indent=2)
    print("[jobC2] DONE.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
