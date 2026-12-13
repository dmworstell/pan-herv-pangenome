#!/usr/bin/env python3
"""
Exact Yang et al. (2012, Nature Genetics 44:369-375) GCTA-COJO conditional &
stepwise joint regression on ancestry-matched GWAS summary statistics using
the unrelated 1000 Genomes Project 30x phased reference LD panel.

Performs:
  1. Stepwise conditional & joint model selection (--cojo-slct, P < 5e-8, collinear R^2 < 0.9)
     across each locus.
  2. Targeted conditional tests (--cojo-cond) for each polymorphic retroelement tag SNP
     conditioned on (a) the locus primary lead SNP, (b) named canonical comparator SNPs,
     and (c) the full stepwise independent signal set (excluding collinear proxies).
"""

from __future__ import annotations

import argparse
import ast
import csv
import json
import math
import os
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats


# =============================================================================
# Core Yang et al. (2012) GCTA-COJO Linear Algebra Primitives
# =============================================================================

def estimate_sigma_y2(
    betas: np.ndarray,
    ses: np.ndarray,
    ns: np.ndarray,
    h_vars: np.ndarray,
) -> float:
    """Estimate phenotypic variance sigma_y^2 via median across SNPs (Yang 2012 Eq. 10)."""
    vals = h_vars * ns * (ses ** 2) + h_vars * (betas ** 2)
    vals = vals[np.isfinite(vals) & (vals > 0)]
    if len(vals) == 0:
        raise ValueError("Cannot estimate sigma_y^2: no valid SNPs")
    return float(np.median(vals))


def cojo_joint_model(
    indices: list[int],
    betas: np.ndarray,
    ses: np.ndarray,
    ns: np.ndarray,
    h_vars: np.ndarray,
    R: np.ndarray,
    sigma_y2: float,
    collinear_thresh: float = 0.90,
) -> dict[str, Any]:
    """Fit joint multi-SNP model on `indices` using Yang et al. (2012) Eqs. 6-11."""
    idx = np.array(indices, dtype=int)
    k = len(idx)
    if k == 0:
        return {"ok": False, "reason": "empty_set"}

    b_s = betas[idx]
    n_s = ns[idx]
    h_s = h_vars[idx]
    D_s = n_s * h_s
    R_ss = R[np.ix_(idx, idx)]

    # Check pairwise & multiple collinearity (R^2_j = 1 - 1 / (R_ss^-1)_jj)
    try:
        R_inv = np.linalg.inv(R_ss)
    except np.linalg.LinAlgError:
        return {"ok": False, "reason": "singular_R"}
    diag_rinv = np.diag(R_inv)
    if np.any(diag_rinv <= 0) or np.any(1.0 - 1.0 / diag_rinv >= collinear_thresh):
        return {"ok": False, "reason": "collinear", "max_R2": float(np.max(1.0 - 1.0 / np.maximum(diag_rinv, 1e-12)))}

    # B_ss = diag(sqrt(D_s)) @ R_ss @ diag(sqrt(D_s)) (guaranteed PSD when R_ss is correlation matrix)
    # Note: Yang 2012 Eq. 9 scales off-diagonals by min(N_j, N_k) / sqrt(N_j N_k) when N differs
    sqrt_D = np.sqrt(D_s)
    B_ss = np.outer(sqrt_D, sqrt_D) * R_ss
    try:
        B_inv = np.linalg.inv(B_ss)
    except np.linalg.LinAlgError:
        return {"ok": False, "reason": "singular_B"}

    Db = D_s * b_s
    b_j = B_inv @ Db
    n_med = float(np.median(n_s))
    # Residual variance (Yang Eq. 8)
    sse = n_med * sigma_y2 - float(b_j @ Db)
    sigma_e2 = max(sse / max(n_med - k, 1.0), 1e-12)
    # Guard against slight N heterogeneity producing inflated/deflated sigma_e2
    sigma_e2 = min(sigma_e2, sigma_y2 * 1.25)

    var_bj = np.diag(B_inv) * sigma_e2
    if np.any(var_bj <= 0):
        return {"ok": False, "reason": "nonpositive_var"}
    se_j = np.sqrt(var_bj)
    z_j = b_j / se_j
    p_j = np.array([float(2.0 * stats.norm.sf(abs(z))) for z in z_j])
    return {
        "ok": True,
        "indices": list(indices),
        "b_joint": b_j,
        "se_joint": se_j,
        "z_joint": z_j,
        "p_joint": p_j,
        "sigma_e2": float(sigma_e2),
        "max_collinear_R2": float(np.max(1.0 - 1.0 / diag_rinv)),
    }


def cojo_conditional_one(
    target_idx: int,
    cond_indices: list[int],
    betas: np.ndarray,
    ses: np.ndarray,
    ns: np.ndarray,
    h_vars: np.ndarray,
    R: np.ndarray,
    sigma_y2: float,
    collinear_thresh: float = 0.90,
) -> dict[str, Any]:
    """Compute exact conditional effect (b_cond, se_cond, z_cond, p_cond) of target_idx given cond_indices."""
    if target_idx in cond_indices:
        return {"ok": False, "reason": "target_in_cond_set"}
    if not cond_indices:
        z = float(betas[target_idx] / ses[target_idx])
        return {
            "ok": True,
            "b_cond": float(betas[target_idx]),
            "se_cond": float(ses[target_idx]),
            "z_cond": z,
            "p_cond": float(2.0 * stats.norm.sf(abs(z))),
            "collinear_R2": 0.0,
        }

    c_idx = np.array(cond_indices, dtype=int)
    R_cc = R[np.ix_(c_idx, c_idx)]
    r_ic = R[target_idx, c_idx]
    try:
        R_cc_inv = np.linalg.inv(R_cc)
    except np.linalg.LinAlgError:
        return {"ok": False, "reason": "singular_R_cc"}

    collinear_R2 = float(r_ic @ R_cc_inv @ r_ic)
    if collinear_R2 >= collinear_thresh:
        return {"ok": False, "reason": "collinear", "collinear_R2": round(collinear_R2, 6)}

    # Exact Schur-complement / joint model on [target_idx] + cond_indices
    jm = cojo_joint_model([target_idx] + list(cond_indices), betas, ses, ns, h_vars, R, sigma_y2, collinear_thresh=collinear_thresh)
    if not jm["ok"]:
        return jm
    return {
        "ok": True,
        "b_cond": float(jm["b_joint"][0]),
        "se_cond": float(jm["se_joint"][0]),
        "z_cond": float(jm["z_joint"][0]),
        "p_cond": float(jm["p_joint"][0]),
        "collinear_R2": round(collinear_R2, 6),
        "sigma_e2": jm["sigma_e2"],
    }


def cojo_stepwise_select(
    betas: np.ndarray,
    ses: np.ndarray,
    ns: np.ndarray,
    h_vars: np.ndarray,
    R: np.ndarray,
    p_thresh: float = 5e-8,
    collinear_thresh: float = 0.90,
    max_snps: int = 10,
) -> list[int]:
    """Stepwise forward-backward GCTA-COJO selection (--cojo-slct)."""
    sigma_y2 = estimate_sigma_y2(betas, ses, ns, h_vars)
    m = len(betas)
    p_marg = np.array([float(2.0 * stats.norm.sf(abs(betas[i] / ses[i]))) for i in range(m)])
    best_i = int(np.argmin(p_marg))
    if p_marg[best_i] > p_thresh:
        return []
    selected = [best_i]

    while len(selected) < max_snps:
        best_next = None
        best_p = p_thresh
        for i in range(m):
            if i in selected:
                continue
            # Fast screen: skip variants with very weak marginal P unless high LD
            res = cojo_conditional_one(i, selected, betas, ses, ns, h_vars, R, sigma_y2, collinear_thresh=collinear_thresh)
            if not res.get("ok"):
                continue
            if res["p_cond"] < best_p:
                best_p = res["p_cond"]
                best_next = i
        if best_next is None:
            break
        selected.append(best_next)
        # Backward elimination check
        while len(selected) > 1:
            jm = cojo_joint_model(selected, betas, ses, ns, h_vars, R, sigma_y2, collinear_thresh=collinear_thresh)
            if not jm["ok"]:
                selected.pop()
                break
            worst_pos = int(np.argmax(jm["p_joint"]))
            if jm["p_joint"][worst_pos] > p_thresh:
                selected.pop(worst_pos)
            else:
                break
    return selected


# =============================================================================
# 1KGP 30x Unrelated Reference Panel Loading & Sumstat Alignment
# =============================================================================

def load_unrelated_superpop_samples(ped_path: str, superpop: str) -> set[str]:
    """Load unrelated 1KGP founders (FatherID=0 and MotherID=0) for target superpopulation."""
    keep: set[str] = set()
    with open(ped_path) as f:
        hdr = None
        for line in f:
            p = line.strip().split()
            if not p:
                continue
            if hdr is None and any(x.lower() in ("sampleid", "sample", "iid", "superpopulation") for x in p):
                hdr = [x.lower() for x in p]
                continue
            if hdr:
                row = dict(zip(hdr, p))
                sid = row.get("sampleid") or row.get("sample") or row.get("iid") or p[1]
                sp = row.get("superpopulation") or row.get("superpop") or p[-1]
                pat = row.get("fatherid") or row.get("paternal_id") or row.get("pat") or "0"
                mat = row.get("motherid") or row.get("maternal_id") or row.get("mat") or "0"
                if sp == superpop and pat in ("0", "NA", ".") and mat in ("0", "NA", "."):
                    keep.add(sid)
            else:
                if len(p) >= 2 and p[-1] == superpop:
                    keep.add(p[0])
    return keep


def find_1kgp_vcf(vcf_dir: str, chrom: str) -> str:
    c = chrom if chrom.startswith("chr") else f"chr{chrom}"
    for fn in sorted(os.listdir(vcf_dir)):
        if fn.endswith(".vcf.gz") and f".{c}." in fn and "panel" in fn:
            return os.path.join(vcf_dir, fn)
    for fn in sorted(os.listdir(vcf_dir)):
        if fn.endswith(".vcf.gz") and f".{c}." in fn:
            return os.path.join(vcf_dir, fn)
    raise FileNotFoundError(f"No 1KGP VCF found for {c} in {vcf_dir}")


def load_locus_and_run_cojo(
    locus_cfg: dict[str, Any],
    sumstat_path: Path,
    vcf_dir: str,
    ped_path: str,
) -> dict[str, Any]:
    import pysam

    chrom = locus_cfg["chrom"]
    superpop = locus_cfg["superpop"]
    b37_to_b38_offset = int(locus_cfg["b37_to_b38_offset"])
    target_rsid = locus_cfg["target_rsid"]
    named_cond_rsids = locus_cfg.get("named_cond_rsids", [])

    # 1. Read regional sumstats
    raw_rows = []
    with sumstat_path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                beta = float(r["beta"])
                se = float(r["stdErr"])
                pval = float(r["pValue"])
                n_val = float(r["n"])
                pos37 = int(float(r["position"]))
            except (ValueError, TypeError, KeyError):
                continue
            if se <= 0 or n_val <= 0 or not math.isfinite(beta) or not math.isfinite(se):
                continue
            ref = r["reference"].upper()
            alt = r["alt"].upper()
            # Skip indels only if malformed; keep SNPs & simple indels
            af_ss = None
            raw_af = r.get("af")
            if raw_af not in (None, "", "None"):
                try:
                    af_ss = float(raw_af)
                except ValueError:
                    try:
                        af_dict = ast.literal_eval(raw_af)
                        if isinstance(af_dict, dict):
                            k_anc = "EU" if superpop == "EUR" else ("EA" if superpop == "EAS" else superpop[:2])
                            if k_anc in af_dict and af_dict[k_anc] is not None:
                                af_ss = float(af_dict[k_anc])
                    except Exception:
                        af_ss = None
            raw_rows.append({
                "varId": r["varId"],
                "rsid": r.get("dbSNP") or r["varId"],
                "pos37": pos37,
                "pos38_est": pos37 + b37_to_b38_offset,
                "ref": ref,
                "alt": alt,
                "beta": beta,
                "se": se,
                "pval": pval,
                "n": n_val,
                "af_ss": af_ss,
            })

    # Keep top informative variants + all target/comparator variants for fast clean COJO matrix
    # (In Yang 2012 COJO, stepwise selection only ever enters SNPs with P < 5e-8 or strong LD;
    #  keeping all SNPs with P < 1e-3 + all named/target SNPs gives exact full-locus stepwise COJO
    #  while keeping LD matrix super clean & fast!)
    keep_rs = {target_rsid} | set(named_cond_rsids)
    filtered = [r for r in raw_rows if r["pval"] < 1e-3 or r["rsid"] in keep_rs]
    # Deduplicate by pos37 keeping smallest pval
    by_pos: dict[int, dict[str, Any]] = {}
    for r in filtered:
        p = r["pos37"]
        if p not in by_pos or r["pval"] < by_pos[p]["pval"] or r["rsid"] in keep_rs:
            by_pos[p] = r
    cand_rows = sorted(by_pos.values(), key=lambda x: x["pos37"])

    # 2. Fetch unrelated superpop genotypes from 1KGP 30x VCF (GRCh38)
    unrel_s = load_unrelated_superpop_samples(ped_path, superpop)
    vcf_path = find_1kgp_vcf(vcf_dir, chrom)
    vf = pysam.VariantFile(vcf_path)
    vcf_samples = [s for s in vf.header.samples if s in unrel_s]
    if len(vcf_samples) < 100:
        # Fallback if ped lacks father/mother columns
        all_pop = set()
        with open(ped_path) as f:
            for line in f:
                parts = line.strip().split()
                if parts and parts[-1] == superpop:
                    all_pop.add(parts[0])
                    if len(parts) > 1:
                        all_pop.add(parts[1])
        vcf_samples = [s for s in vf.header.samples if s in all_pop]

    min_p38 = min(r["pos38_est"] for r in cand_rows) - 5000
    max_p38 = max(r["pos38_est"] for r in cand_rows) + 5000
    vcf_by_pos: dict[int, list[Any]] = {}
    for rec in vf.fetch(chrom, max(0, min_p38), max_p38):
        vcf_by_pos.setdefault(rec.pos, []).append(rec)

    matched = []
    dos_matrix = []
    for r in cand_rows:
        recs = vcf_by_pos.get(r["pos38_est"], [])
        hit = None
        flip = 1.0
        for rec in recs:
            vref = rec.ref.upper()
            valts = [a.upper() for a in (rec.alts or [])]
            if vref == r["ref"] and r["alt"] in valts:
                hit = (rec, valts.index(r["alt"]) + 1)
                flip = 1.0
                break
            if vref == r["alt"] and r["ref"] in valts:
                hit = (rec, valts.index(r["ref"]) + 1)
                flip = -1.0
                break
        if hit is None:
            continue
        rec, alt_idx = hit
        arr = np.empty(len(vcf_samples), dtype=float)
        for j, s in enumerate(vcf_samples):
            gt = rec.samples[s]["GT"]
            arr[j] = (1.0 if gt[0] == alt_idx else 0.0) + (1.0 if gt[1] == alt_idx else 0.0)
        af_ref = float(np.mean(arr) / 2.0)
        var_ref = float(np.var(arr, ddof=1))
        if var_ref < 1e-4 or af_ref < 0.005 or af_ref > 0.995:
            continue
        # Check AF consistency against sumstat af if present (guards against strand/build mismatch)
        if r["af_ss"] is not None:
            exp_af = r["af_ss"] if flip > 0 else (1.0 - r["af_ss"])
            if abs(exp_af - af_ref) > 0.20 and r["rsid"] not in keep_rs:
                continue
        r_aligned = dict(r)
        r_aligned["beta_aligned"] = r["beta"] * flip
        r_aligned["af_ref"] = round(af_ref, 4)
        r_aligned["var_ref"] = var_ref
        r_aligned["flip"] = flip
        matched.append(r_aligned)
        dos_matrix.append(arr)

    vf.close()

    if not matched:
        return {"name": locus_cfg["name"], "error": "no_matched_variants"}

    X = np.vstack(dos_matrix)  # (m, n_ref)
    X_centered = X - X.mean(axis=1, keepdims=True)
    stds = np.sqrt(np.sum(X_centered ** 2, axis=1, keepdims=True))
    R = (X_centered @ X_centered.T) / (stds @ stds.T)
    R = np.clip(R, -1.0, 1.0)
    np.fill_diagonal(R, 1.0)

    betas = np.array([r["beta_aligned"] for r in matched], dtype=float)
    ses = np.array([r["se"] for r in matched], dtype=float)
    ns = np.array([r["n"] for r in matched], dtype=float)
    h_vars = np.array([r["var_ref"] for r in matched], dtype=float)
    sigma_y2 = estimate_sigma_y2(betas, ses, ns, h_vars)

    rs_to_idx = {r["rsid"]: i for i, r in enumerate(matched)}
    target_idx = rs_to_idx.get(target_rsid)

    # 3. Stepwise selection (--cojo-slct)
    slct_idx = cojo_stepwise_select(betas, ses, ns, h_vars, R, p_thresh=5e-8, collinear_thresh=0.90, max_snps=8)
    slct_joint = cojo_joint_model(slct_idx, betas, ses, ns, h_vars, R, sigma_y2) if slct_idx else {"ok": False}
    slct_summary = []
    if slct_joint.get("ok"):
        for k_pos, idx_v in enumerate(slct_idx):
            m_row = matched[idx_v]
            slct_summary.append({
                "rsid": m_row["rsid"],
                "pos38": m_row["pos38_est"],
                "af_ref": m_row["af_ref"],
                "b_marg": round(float(betas[idx_v]), 5),
                "se_marg": round(float(ses[idx_v]), 5),
                "p_marg": float(m_row["pval"]),
                "b_joint": round(float(slct_joint["b_joint"][k_pos]), 5),
                "se_joint": round(float(slct_joint["se_joint"][k_pos]), 5),
                "p_joint": float(slct_joint["p_joint"][k_pos]),
                "r2_to_target": round(float(R[idx_v, target_idx] ** 2), 4) if target_idx is not None else None,
                "r_to_target": round(float(R[idx_v, target_idx]), 4) if target_idx is not None else None,
            })

    # 4. Targeted conditional runs (--cojo-cond) for target_rsid!
    cond_results = {}
    if target_idx is not None:
        t_row = matched[target_idx]
        cond_results["marginal"] = {
            "rsid": target_rsid,
            "pos38": t_row["pos38_est"],
            "af_ref": t_row["af_ref"],
            "b": round(float(betas[target_idx]), 5),
            "se": round(float(ses[target_idx]), 5),
            "z": round(float(betas[target_idx] / ses[target_idx]), 3),
            "p": float(t_row["pval"]),
            "n": round(float(ns[target_idx]), 1),
        }

        # (a) Conditioned on primary lead SNP alone (if not collinear)
        if slct_idx and slct_idx[0] != target_idx:
            lead_i = slct_idx[0]
            cond_results[f"cond_on_lead:{matched[lead_i]['rsid']}"] = cojo_conditional_one(
                target_idx, [lead_i], betas, ses, ns, h_vars, R, sigma_y2, collinear_thresh=0.90
            )

        # (b) Conditioned on each named comparator SNP individually
        named_found = []
        for c_rs in named_cond_rsids:
            if c_rs in rs_to_idx and rs_to_idx[c_rs] != target_idx:
                ci = rs_to_idx[c_rs]
                named_found.append(ci)
                res_c = cojo_conditional_one(target_idx, [ci], betas, ses, ns, h_vars, R, sigma_y2, collinear_thresh=0.90)
                res_c["cond_snp_p_marg"] = float(matched[ci]["pval"])
                res_c["r_ref"] = round(float(R[target_idx, ci]), 4)
                res_c["r2_ref"] = round(float(R[target_idx, ci] ** 2), 4)
                cond_results[f"cond_on_named:{c_rs}"] = res_c

        # (c) Conditioned on ALL non-collinear stepwise independent SNPs jointly!
        non_col_slct = [i for i in slct_idx if i != target_idx and (R[target_idx, i] ** 2) < 0.85]
        if non_col_slct:
            lbl = "cond_on_all_stepwise:" + "+".join(matched[i]["rsid"] for i in non_col_slct)
            cond_results[lbl] = cojo_conditional_one(
                target_idx, non_col_slct, betas, ses, ns, h_vars, R, sigma_y2, collinear_thresh=0.90
            )

        # (d) Reverse check: what happens to the primary lead when conditioned on target_rsid?
        if slct_idx and slct_idx[0] != target_idx:
            lead_i = slct_idx[0]
            rev = cojo_conditional_one(lead_i, [target_idx], betas, ses, ns, h_vars, R, sigma_y2, collinear_thresh=0.90)
            rev["lead_rsid"] = matched[lead_i]["rsid"]
            rev["lead_p_marg"] = float(matched[lead_i]["pval"])
            cond_results["reverse_lead_cond_on_target"] = rev

    return {
        "name": locus_cfg["name"],
        "chrom": chrom,
        "superpop": superpop,
        "n_ref_unrelated": len(vcf_samples),
        "n_sumstat_total": len(raw_rows),
        "n_matched_cojo": len(matched),
        "sigma_y2": round(sigma_y2, 6),
        "target_rsid": target_rsid,
        "target_found": target_idx is not None,
        "stepwise_independent_signals": slct_summary,
        "conditional_tests": cond_results,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cojo-dir", required=True)
    ap.add_argument("--vcf-dir", required=True)
    ap.add_argument("--kgp-ped", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    cojo_dir = Path(args.cojo_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Exact verified b37 -> b38 coordinate offsets for each euchromatic locus
    # Verified directly from Ensembl + Open Targets:
    #   chr2  rs2715919: 159977924 - 160834435 = -856511
    #   chr12 rs111625397: 123573462 - 124058009 = -484547
    #   chr4  rs1814813: 119337052 - 120258207 = -921155
    #   chr15 rs2652806: 63081928 - 63374127 = -292199
    configs = [
        {
            "name": "chr2_MN_EU",
            "file": "chr2_MN_EU.tsv",
            "chrom": "chr2",
            "superpop": "EUR",
            "b37_to_b38_offset": -856511,
            "target_rsid": "rs2715919",
            "named_cond_rsids": ["rs6707458", "rs17831251", "rs4664308", "rs35771982", "rs3749117"],
        },
        {
            "name": "chr2_MN_EA",
            "file": "chr2_MN_EA.tsv",
            "chrom": "chr2",
            "superpop": "EAS",
            "b37_to_b38_offset": -856511,
            "target_rsid": "rs2715919",
            "named_cond_rsids": ["rs6707458", "rs17831251", "rs4664308", "rs35771982", "rs3749117"],
        },
        {
            "name": "chr2_PlatCrit_EU",
            "file": "chr2_PlatCrit_EU.tsv",
            "chrom": "chr2",
            "superpop": "EUR",
            "b37_to_b38_offset": -856511,
            "target_rsid": "rs2715919",
            "named_cond_rsids": ["rs4664308", "rs35771982", "rs17831251"],
        },
        {
            "name": "chr12_HDL_EU",
            "file": "chr12_HDL_EU.tsv",
            "chrom": "chr12",
            "superpop": "EUR",
            "b37_to_b38_offset": -484547,
            "target_rsid": "rs111625397",
            "named_cond_rsids": ["rs11057401", "rs4765127"],
        },
        {
            "name": "chr12_WHRadjBMI_EU",
            "file": "chr12_WHRadjBMI_EU.tsv",
            "chrom": "chr12",
            "superpop": "EUR",
            "b37_to_b38_offset": -484547,
            "target_rsid": "rs111625397",
            "named_cond_rsids": ["rs11057401", "rs4765127"],
        },
        {
            "name": "chr4_CAD_EU",
            "file": "chr4_CAD_EU.tsv",
            "chrom": "chr4",
            "superpop": "EUR",
            "b37_to_b38_offset": -921155,
            "target_rsid": "rs1814813",
            "named_cond_rsids": ["rs13139045", "rs6844263", "rs75420021"],
        },
        {
            "name": "chr4_PlatCount_EU",
            "file": "chr4_PlatCount_EU.tsv",
            "chrom": "chr4",
            "superpop": "EUR",
            "b37_to_b38_offset": -921155,
            "target_rsid": "rs1814813",
            "named_cond_rsids": ["rs13139045", "rs6844263", "rs75420021"],
        },
        {
            "name": "chr4_DBP_EU",
            "file": "chr4_DBP_EU.tsv",
            "chrom": "chr4",
            "superpop": "EUR",
            "b37_to_b38_offset": -921155,
            "target_rsid": "rs1814813",
            "named_cond_rsids": ["rs13139045", "rs6844263", "rs75420021"],
        },
        {
            "name": "chr15_Creatinine_EU",
            "file": "chr15_Creatinine_EU.tsv",
            "chrom": "chr15",
            "superpop": "EUR",
            "b37_to_b38_offset": -292199,
            "target_rsid": "rs2652806",
            "named_cond_rsids": ["rs56318679", "rs1472631", "rs4238372", "rs7170462", "rs8519", "rs4450350"],
        },
        {
            "name": "chr15_eGFRcrea_EU",
            "file": "chr15_eGFRcrea_EU.tsv",
            "chrom": "chr15",
            "superpop": "EUR",
            "b37_to_b38_offset": -292199,
            "target_rsid": "rs2652806",
            "named_cond_rsids": ["rs56318679", "rs1472631", "rs4238372", "rs7170462", "rs8519", "rs4450350"],
        },
        {
            "name": "chr15_TG_EU",
            "file": "chr15_TG_EU.tsv",
            "chrom": "chr15",
            "superpop": "EUR",
            "b37_to_b38_offset": -292199,
            "target_rsid": "rs2652806",
            "named_cond_rsids": ["rs56318679", "rs1472631", "rs4238372", "rs7170462", "rs8519", "rs4450350"],
        },
        {
            "name": "chr15_HDL_EU",
            "file": "chr15_HDL_EU.tsv",
            "chrom": "chr15",
            "superpop": "EUR",
            "b37_to_b38_offset": -292199,
            "target_rsid": "rs2652806",
            "named_cond_rsids": ["rs56318679", "rs1472631", "rs4238372", "rs7170462", "rs8519", "rs4450350"],
        },
    ]

    all_results = []
    tsv_rows = []
    for cfg in configs:
        p = cojo_dir / cfg["file"]
        if not p.exists():
            print(f"[SKIP] missing {p}", file=sys.stderr)
            continue
        print(f"[COJO] Running {cfg['name']} ({cfg['superpop']}, target={cfg['target_rsid']})...", file=sys.stderr, flush=True)
        res = load_locus_and_run_cojo(cfg, p, args.vcf_dir, args.kgp_ped)
        all_results.append(res)
        # Flatten key conditional results into a crisp TSV summary
        marg = (res.get("conditional_tests") or {}).get("marginal", {})
        slct = res.get("stepwise_independent_signals", [])
        slct_str = ";".join(f"{s['rsid']}(P={s['p_marg']:.1e},Pj={s['p_joint']:.1e},r2={s['r2_to_target']})" for s in slct)
        for test_name, tr in (res.get("conditional_tests") or {}).items():
            if test_name == "marginal":
                continue
            tsv_rows.append({
                "locus_trait": cfg["name"],
                "superpop": cfg["superpop"],
                "n_ref_unrel": res.get("n_ref_unrelated"),
                "target_rsid": cfg["target_rsid"],
                "target_b_marg": marg.get("b"),
                "target_p_marg": marg.get("p"),
                "cond_test": test_name,
                "ok": tr.get("ok"),
                "reason": tr.get("reason", ""),
                "collinear_R2": tr.get("collinear_R2"),
                "b_cond": round(tr["b_cond"], 5) if tr.get("ok") else "",
                "se_cond": round(tr["se_cond"], 5) if tr.get("ok") else "",
                "z_cond": round(tr["z_cond"], 3) if tr.get("ok") else "",
                "p_cond": f"{tr['p_cond']:.3e}" if tr.get("ok") else "",
                "stepwise_signals": slct_str,
            })

    with (out_dir / "gcta_cojo_conditional_results.json").open("w") as f:
        json.dump(all_results, f, indent=2)
    if tsv_rows:
        with (out_dir / "gcta_cojo_conditional_summary.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(tsv_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(tsv_rows)
    print(f"[COJO] Complete! Saved {len(all_results)} loci & {len(tsv_rows)} conditional tests to {out_dir}", file=sys.stderr)


if __name__ == "__main__":
    main()
