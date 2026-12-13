#!/usr/bin/env python3
"""Job C3:
  Part A: Continuous VNTR length & exact CACCTG (ZEB1 E2-box) copy-number dose-response test
          for POLYLTR_LTR10A_chr19_2817464 on ZNF554 & THOP1 in MAGE (n=59) and GEUVADIS (n=51),
          conditioned on rs2537856 (19:2820107:G:A) and stratified WITHIN identical rs2537856 genotypes!
          Also exports donor-level table jobC3_vntr_donor_table.tsv for plotting.
  Part B: Multi-SNP phased haplotype tagging in AFR for HML2_SCAN_00010 (chr15:63.08 Mb LACTB/TPM1)
          + exact flanking DNA sequences, SpCas9 CRISPR sgRNA candidates, and breakpoint flanks
          for HML2_SCAN_00010 (968 bp), LTR5_Hs chr4:119.34 Mb (966 bp), and LTR2 chr3:119.70 Mb (411 bp).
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
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats

from pan_herv.functional.audit_all_sololtr_purity import _anchor_trim_pair
from pan_herv.functional.conditional_finemap_sololtr import (
    build_ensembl_symbol_map,
    find_vcf_for_chrom,
    joint_two_predictor_ols,
    load_mage_expression_for_genes,
    query_1kgp_window_bcftools,
    revcomp,
)
from pan_herv.functional.direct_expression_phenotype_screen import (
    build_pop_sex_matrix,
    load_mage_covariates,
    open_text,
    rank_int,
)
from pan_herv.functional.genotype_hml3_intact_fs_end import extract_phased_haplotypes_bcftools


CRISPR_LOCI = {
    "HML2_SCAN_00010_chr15_LACTB_TPM1": "POLYLTR_LTR5_Hs_chr15_63082393",
    "LTR5_Hs_chr4_platelet_PDE5A_C4orf3": "POLYLTR_LTR5_Hs_chr4_119342533",
    "LTR2_chr3_HERVE_CFAP91_NR1I2": "POLYLTR_LTR2_chr3_119700927",
}


def design_flanking_sgrnas(flank_seq: str, side: str, max_hits: int = 5) -> List[dict]:
    """Identify SpCas9 NGG sgRNA candidates (20-nt spacer + NGG PAM) within 20-260 bp of an insertion breakpoint."""
    s = flank_seq.upper()
    cands = []
    for m in re.finditer(r"(?=([ACGT]{20}[ACGT]GG))", s):
        g23 = m.group(1)
        spacer = g23[:20]
        pam = g23[20:]
        gc = (spacer.count("G") + spacer.count("C")) / 20.0
        if 0.35 <= gc <= 0.70 and "TTTT" not in spacer:
            dist = (len(s) - (m.start() + 17)) if side == "left" else (m.start() + 17)
            if 20 <= dist <= 260:
                cands.append({"side": side, "strand": "+", "dist_to_bp": dist, "spacer_20nt": spacer, "pam": pam, "gc": round(gc, 2)})
    for m in re.finditer(r"(?=(CC[ACGT][ACGT]{20}))", s):
        g23 = revcomp(m.group(1))
        spacer = g23[:20]
        pam = g23[20:]
        gc = (spacer.count("G") + spacer.count("C")) / 20.0
        if 0.35 <= gc <= 0.70 and "TTTT" not in spacer:
            dist = (len(s) - (m.start() + 6)) if side == "left" else (m.start() + 6)
            if 20 <= dist <= 260:
                cands.append({"side": side, "strand": "-", "dist_to_bp": dist, "spacer_20nt": spacer, "pam": pam, "gc": round(gc, 2)})
    cands.sort(key=lambda r: (abs(r["dist_to_bp"] - 80), abs(r["gc"] - 0.52)))
    return cands[:max_hits]


def _scan_one_fasta_targeted(args_tuple: Tuple[str, Dict[str, str]]) -> Dict[str, str]:
    """Read ONLY requested sequence headers from a FASTA file and exit early as soon as all are found."""
    fpath, wanted_keys = args_tuple  # seq_key -> tag
    out: Dict[str, str] = {}
    remaining = len(wanted_keys)
    cur_tag: Optional[str] = None
    chunks: List[str] = []
    try:
        with open(fpath) as fh:
            for line in fh:
                if line.startswith(">"):
                    if cur_tag is not None:
                        out[cur_tag] = "".join(chunks).upper()
                        remaining -= 1
                        cur_tag = None
                        chunks = []
                        if remaining <= 0:
                            break
                    key = line[1:].strip().split()[0]
                    if key in wanted_keys:
                        cur_tag = wanted_keys[key]
                        chunks = []
                elif cur_tag is not None:
                    chunks.append(line.strip())
            if cur_tag is not None:
                out[cur_tag] = "".join(chunks).upper()
    except Exception:
        pass
    return out


def single_pass_manifest_extract(
    manifest_path: str,
    vntr_locus: str,
    crispr_loci_set: set,
    priority_donors: set,
) -> Tuple[Dict[str, int], Dict[str, int], Dict[str, Dict[str, str]]]:
    """Single fast streaming pass over extraction manifest + targeted early-exit FASTA scan."""
    span_by_hap: Dict[str, int] = {}
    vntr_by_file: Dict[str, Dict[str, str]] = defaultdict(dict)
    crispr_picks: Dict[Tuple[str, str], Tuple[str, str]] = {}  # (lid, status) -> (fasta_path, seq_key)

    print(f"[jobC3] Streaming manifest {manifest_path}...", file=sys.stderr, flush=True)
    with open_text(manifest_path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        i_lid = idx["locus_id"]
        i_st = idx["extraction_status"]
        i_sd = idx["span_delta"]
        i_id = idx["id_full"]
        i_sid = idx["sample_id"]
        i_fa = idx["fasta_path"]
        i_sh = idx["seq_header"]

        for line in f:
            # Fast substring pre-filter before splitting all columns!
            if "POLYLTR_LTR" not in line:
                continue
            p = line.rstrip("\n").split("\t")
            lid = p[i_lid]
            if lid == vntr_locus:
                st = p[i_st]
                if st in ("OK", "Insertion_Absent"):
                    hf = p[i_id]
                    span_by_hap[hf] = int(p[i_sd])
                    sid = p[i_sid]
                    if sid == "hg002v1":
                        sid = "HG002"
                    # Count CACCTG motifs for ALL MAGE/GEUVADIS donors (and up to 60 additional donors for quantile check!)
                    if (sid in priority_donors or len(vntr_by_file) < 60) and p[i_fa] and os.path.exists(p[i_fa]):
                        vntr_by_file[p[i_fa]][p[i_sh].split()[0]] = hf
            elif lid in crispr_loci_set:
                st = p[i_st]
                if st in ("OK", "Insertion_Absent") and (lid, st) not in crispr_picks:
                    if p[i_fa] and os.path.exists(p[i_fa]):
                        crispr_picks[(lid, st)] = (p[i_fa], p[i_sh].split()[0])

    # Merge targeted FASTA requests by file path
    file_reqs: Dict[str, Dict[str, str]] = defaultdict(dict)
    for fp, kmap in vntr_by_file.items():
        for k, hf in kmap.items():
            file_reqs[fp][k] = f"VNTR::{hf}"
    for (lid, st), (fp, k) in crispr_picks.items():
        file_reqs[fp][k] = f"CRISPR::{lid}::{st}"

    print(f"[jobC3] Reading targeted slices from {len(file_reqs)} FASTA files (4 threads, early exit)...", file=sys.stderr, flush=True)
    cacctg_by_hap: Dict[str, int] = {}
    crispr_seqs: Dict[str, Dict[str, str]] = defaultdict(dict)
    with ThreadPoolExecutor(max_workers=4) as ex:
        for res_map in ex.map(_scan_one_fasta_targeted, list(file_reqs.items())):
            for tag, seq in res_map.items():
                if tag.startswith("VNTR::"):
                    hf = tag[6:]
                    mid = seq[2000 : max(2000, len(seq) - 2000)]
                    cacctg_by_hap[hf] = mid.count("CACCTG") + mid.count("CAGGTG")
                elif tag.startswith("CRISPR::"):
                    _, lid, st = tag.split("::", 2)
                    crispr_seqs[lid][st] = seq

    print(f"[jobC3] Extracted VNTR spans={len(span_by_hap)}, CACCTG counts={len(cacctg_by_hap)}, CRISPR loci={len(crispr_seqs)}", file=sys.stderr, flush=True)
    return span_by_hap, cacctg_by_hap, crispr_seqs


def audit_vntr_continuous_dose(
    span_by_hap: Dict[str, int],
    cacctg_by_hap: Dict[str, int],
    donor_meta: Dict[str, dict],
    mage_bed: str,
    mage_covs: str,
    mage_eqtl_fm: str,
    direct_hits: str,
    geuv_path: str,
    vcf_dir: str,
    bcftools_bin: str,
    outdir: str,
) -> dict:
    """Test continuous VNTR span_delta and CACCTG motif count on ZNF554 & THOP1 conditioned on rs2537856."""
    by_donor_sd = defaultdict(list)
    by_donor_cc = defaultdict(list)
    for h, sd in span_by_hap.items():
        sid = h.split("#")[0]
        if sid == "hg002v1":
            sid = "HG002"
        by_donor_sd[sid].append(sd)
        if h in cacctg_by_hap:
            by_donor_cc[sid].append(cacctg_by_hap[h])

    donor_sd = {s: float(sum(v)) for s, v in by_donor_sd.items() if len(v) == 2}
    donor_cc = {s: float(sum(v)) for s, v in by_donor_cc.items() if len(v) == 2}
    hap_sds = sorted(span_by_hap.values())
    hap_ccs = sorted(cacctg_by_hap.values())
    r_sd_cc = float(np.corrcoef([span_by_hap[h] for h in cacctg_by_hap], [cacctg_by_hap[h] for h in cacctg_by_hap])[0, 1]) if len(cacctg_by_hap) >= 5 else float("nan")

    res = {
        "n_haps_measured": len(span_by_hap),
        "n_haps_cacctg_counted": len(cacctg_by_hap),
        "hap_span_delta_quantiles_bp": np.quantile(hap_sds, [0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]).astype(int).tolist() if hap_sds else [],
        "hap_cacctg_motif_quantiles": np.quantile(hap_ccs, [0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]).astype(int).tolist() if hap_ccs else [],
        "r_span_delta_vs_cacctg_count": round(r_sd_cc, 4),
        "mage59_continuous_tests": {},
        "geuvadis51_continuous_tests": {},
    }

    vcf19 = find_vcf_for_chrom(vcf_dir, "chr19")

    # 1. MAGE (n=59)
    with open_text(mage_bed) as f:
        m_hdr = f.readline().rstrip("\n").split("\t")[4:]
    m_samps = [s for s in m_hdr if s in donor_sd and s in donor_meta and s != "NA11919"]
    gmap = build_ensembl_symbol_map(mage_eqtl_fm, direct_hits)
    m_expr = load_mage_expression_for_genes(mage_bed, {"ZNF554", "THOP1"}, m_samps, gmap)
    cov_ps = build_pop_sex_matrix(m_samps, donor_meta)
    cov_raw = load_mage_covariates(mage_covs, m_samps, max_expr_pcs=8, max_geno_pcs=5)
    cov_full = np.column_stack([cov_ps, cov_raw]) if cov_raw.shape[1] > 0 else cov_ps

    metas_m, dmat_m = query_1kgp_window_bcftools(vcf19, bcftools_bin, "chr19", 2820050, 2820150, m_samps, outdir)
    snp_i = next((i for i, m in enumerate(metas_m) if m["vid"] == "19:2820107:G:A"), -1)
    x_snp_m = dmat_m[snp_i].astype(np.float64) if snp_i >= 0 else np.full(len(m_samps), np.nan)
    x_sd_m = np.array([donor_sd[s] / 1000.0 for s in m_samps], dtype=np.float64)
    x_cc_m = np.array([donor_cc.get(s, np.nan) for s in m_samps], dtype=np.float64)

    for gsym in ("ZNF554", "THOP1"):
        if gsym not in m_expr:
            continue
        y = m_expr[gsym][1]
        for fname, xv in [("vntr_len_kb", x_sd_m), ("cacctg_motif_count", x_cc_m)]:
            mm = ~np.isnan(xv) & ~np.isnan(x_snp_m) & ~np.isnan(y)
            jr = joint_two_predictor_ols(xv[mm], x_snp_m[mm], y[mm], cov_full[mm])
            within_g = {}
            for gval in (0, 1, 2):
                gm = mm & (np.abs(x_snp_m - gval) < 0.1)
                if int(gm.sum()) >= 8 and np.std(xv[gm]) > 0:
                    rho_g, p_g = stats.spearmanr(xv[gm], y[gm])
                    within_g[f"rs2537856_alt_{gval}"] = {"n": int(gm.sum()), "spearman_rho": round(float(rho_g), 4), "pval": float(p_g)}
            res["mage59_continuous_tests"][f"{gsym}_{fname}"] = {
                "n": jr["n"],
                "r2_with_rs2537856": round(jr["r2_raw"], 4),
                "vntr_marg_beta": round(jr["m1"]["beta"], 4),
                "vntr_marg_p": jr["m1"]["p"],
                "rs2537856_marg_p": jr["m2"]["p"],
                "vntr_given_rs2537856_beta": round(jr["joint"]["beta1"], 4),
                "vntr_given_rs2537856_p": jr["joint"]["p1_given_2"],
                "rs2537856_given_vntr_p": jr["joint"]["p2_given_1"],
                "delta_aic_vntr_minus_snp": round(jr["delta_aic_m1_minus_m2"], 3),
                "within_rs2537856_strata": within_g,
            }

    # Export donor-level table for MAGE & GEUVADIS plotting
    donor_rows: Dict[str, dict] = {}
    for idx_s, s in enumerate(m_samps):
        donor_rows[s] = {
            "sample_id": s,
            "superpop": donor_meta[s].get("superpopulation", "NA"),
            "donor_span_delta_bp": int(donor_sd[s]),
            "donor_cacctg_count": int(donor_cc[s]) if s in donor_cc else "NA",
            "rs2537856_alt": int(x_snp_m[idx_s]) if not math.isnan(x_snp_m[idx_s]) else "NA",
            "mage_znf554": round(float(m_expr["ZNF554"][1][idx_s]), 4) if "ZNF554" in m_expr else "NA",
            "mage_thop1": round(float(m_expr["THOP1"][1][idx_s]), 4) if "THOP1" in m_expr else "NA",
            "geuv_znf554_rint": "NA",
            "geuv_thop1_rint": "NA",
        }

    # 2. GEUVADIS (n=51)
    if os.path.exists(geuv_path):
        geuv_y = {}
        with open_text(geuv_path) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            g_samps = [s for s in hdr[4:] if s in donor_sd and s in donor_meta]
            g_cols = [hdr.index(s) for s in g_samps]
            for line in f:
                p = line.rstrip("\n").split("\t")
                eb = p[0].split(".")[0]
                if eb == "ENSG00000172006":
                    geuv_y["ZNF554"] = np.array([float(p[c]) for c in g_cols], dtype=np.float64)
                elif eb == "ENSG00000172009":
                    geuv_y["THOP1"] = np.array([float(p[c]) for c in g_cols], dtype=np.float64)
        metas_g, dmat_g = query_1kgp_window_bcftools(vcf19, bcftools_bin, "chr19", 2820050, 2820150, g_samps, outdir)
        si_g = next((i for i, m in enumerate(metas_g) if m["vid"] == "19:2820107:G:A"), -1)
        x_snp_g = dmat_g[si_g].astype(np.float64) if si_g >= 0 else np.full(len(g_samps), np.nan)
        x_sd_g = np.array([donor_sd[s] / 1000.0 for s in g_samps], dtype=np.float64)
        x_cc_g = np.array([donor_cc.get(s, np.nan) for s in g_samps], dtype=np.float64)
        cov_g = build_pop_sex_matrix(g_samps, donor_meta)
        geuv_rint = {k: rank_int(v) for k, v in geuv_y.items()}
        for gsym, y in geuv_rint.items():
            for fname, xv in [("vntr_len_kb", x_sd_g), ("cacctg_motif_count", x_cc_g)]:
                mm = ~np.isnan(xv) & ~np.isnan(x_snp_g) & ~np.isnan(y)
                jr = joint_two_predictor_ols(xv[mm], x_snp_g[mm], y[mm], cov_g[mm])
                within_g = {}
                for gval in (0, 1, 2):
                    gm = mm & (np.abs(x_snp_g - gval) < 0.1)
                    if int(gm.sum()) >= 8 and np.std(xv[gm]) > 0:
                        rho_g, p_g = stats.spearmanr(xv[gm], y[gm])
                        within_g[f"rs2537856_alt_{gval}"] = {"n": int(gm.sum()), "spearman_rho": round(float(rho_g), 4), "pval": float(p_g)}
                res["geuvadis51_continuous_tests"][f"{gsym}_{fname}"] = {
                    "n": jr["n"],
                    "r2_with_rs2537856": round(jr["r2_raw"], 4),
                    "vntr_marg_beta": round(jr["m1"]["beta"], 4),
                    "vntr_marg_p": jr["m1"]["p"],
                    "rs2537856_marg_p": jr["m2"]["p"],
                    "vntr_given_rs2537856_beta": round(jr["joint"]["beta1"], 4),
                    "vntr_given_rs2537856_p": jr["joint"]["p1_given_2"],
                    "rs2537856_given_vntr_p": jr["joint"]["p2_given_1"],
                    "delta_aic_vntr_minus_snp": round(jr["delta_aic_m1_minus_m2"], 3),
                    "within_rs2537856_strata": within_g,
                }
        for idx_s, s in enumerate(g_samps):
            row = donor_rows.setdefault(s, {
                "sample_id": s,
                "superpop": donor_meta[s].get("superpopulation", "NA"),
                "donor_span_delta_bp": int(donor_sd[s]),
                "donor_cacctg_count": int(donor_cc[s]) if s in donor_cc else "NA",
                "rs2537856_alt": int(x_snp_g[idx_s]) if not math.isnan(x_snp_g[idx_s]) else "NA",
                "mage_znf554": "NA",
                "mage_thop1": "NA",
                "geuv_znf554_rint": "NA",
                "geuv_thop1_rint": "NA",
            })
            if "ZNF554" in geuv_rint:
                row["geuv_znf554_rint"] = round(float(geuv_rint["ZNF554"][idx_s]), 4)
            if "THOP1" in geuv_rint:
                row["geuv_thop1_rint"] = round(float(geuv_rint["THOP1"][idx_s]), 4)
        if "NA19099" in by_donor_sd:
            res["NA19099_exact_vntr"] = {
                "hap_span_deltas_bp": by_donor_sd["NA19099"],
                "hap_cacctg_counts": by_donor_cc.get("NA19099", []),
            }

    if donor_rows:
        with open(os.path.join(outdir, "jobC3_vntr_donor_table.tsv"), "w", newline="") as f:
            cols = ["sample_id", "superpop", "donor_span_delta_bp", "donor_cacctg_count", "rs2537856_alt", "mage_znf554", "mage_thop1", "geuv_znf554_rint", "geuv_thop1_rint"]
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
            w.writeheader()
            for s in sorted(donor_rows):
                w.writerow(donor_rows[s])

    return res


def audit_hml2_afr_haplotype_tag_and_crispr(
    dosage_path: str,
    donor_meta: Dict[str, dict],
    crispr_seqs: Dict[str, Dict[str, str]],
    vcf_dir: str,
    bcftools_bin: str,
    outdir: str,
) -> dict:
    """Multi-SNP AFR haplotype tagging for HML2_SCAN_00010 + exact SpCas9 sgRNAs for 3 flagship solo-LTRs."""
    tid = "HML2_SCAN_00010::HML2SCAN::HML2_SOLO_LTR"
    dos_map = {}
    with open_text(dosage_path) as f:
        samps = f.readline().rstrip("\n").split("\t")[1:]
        for line in f:
            if line.startswith(tid + "\t"):
                for s, v in zip(samps, line.rstrip("\n").split("\t")[1:]):
                    if v != "NA":
                        dos_map[s] = float(v)
                break

    afr_samps = sorted(s for s in dos_map if donor_meta.get(s, {}).get("superpopulation") == "AFR")
    vcf15 = find_vcf_for_chrom(vcf_dir, "chr15")
    vcf_s, metas, hap_mat = extract_phased_haplotypes_bcftools(
        vcf15, bcftools_bin, "chr15:63055000-63110000", afr_samps, outdir
    )
    y_afr = np.array([dos_map[s] for s in vcf_s], dtype=np.float64)
    dip_mat = (hap_mat[:, 0::2].astype(np.float64) + hap_mat[:, 1::2].astype(np.float64))

    single_r2 = []
    for i, m in enumerate(metas):
        x = dip_mat[i]
        if np.std(x) > 0:
            rv = float(np.corrcoef(x, y_afr)[0, 1])
            single_r2.append((rv * rv, rv, i, m["vid"], m["pos"] - 63082393))
    single_r2.sort(reverse=True)

    top_pool = [idx for _, _, idx, _, _ in single_r2[:40]]
    best_2 = (0.0, None, None)
    for a in range(min(15, len(top_pool))):
        ia = top_pool[a]
        for b in range(a + 1, len(top_pool)):
            ib = top_pool[b]
            X = np.column_stack([np.ones(len(y_afr)), dip_mat[ia], dip_mat[ib]])
            w, _, _, _ = np.linalg.lstsq(X, y_afr, rcond=None)
            pred = X @ w
            if np.std(pred) > 0:
                r2 = float(np.corrcoef(pred, y_afr)[0, 1]) ** 2
                if r2 > best_2[0]:
                    best_2 = (r2, metas[ia]["vid"], metas[ib]["vid"])

    rng = np.random.default_rng(7)
    perm = rng.permutation(len(y_afr))
    X10 = dip_mat[top_pool[:10]].T
    oof = np.zeros(len(y_afr))
    for fold in range(5):
        va = np.zeros(len(y_afr), dtype=bool)
        va[perm[fold::5]] = True
        tr = ~va
        Xm = np.column_stack([np.ones(int(tr.sum())), X10[tr]])
        reg = 2.0 * np.eye(Xm.shape[1])
        reg[0, 0] = 0.0
        w = np.linalg.solve(Xm.T @ Xm + reg, Xm.T @ y_afr[tr])
        oof[va] = np.clip(np.column_stack([np.ones(int(va.sum())), X10[va]]) @ w, 0.0, 2.0)
    afr_cv_r2 = float(np.corrcoef(oof, y_afr)[0, 1]) ** 2 if np.std(oof) > 0 else 0.0

    crispr_designs = {}
    for lbl, lid in CRISPR_LOCI.items():
        d = crispr_seqs.get(lid, {})
        if "OK" not in d or "Insertion_Absent" not in d:
            continue
        s1, s0 = d["OK"], d["Insertion_Absent"]
        m0, m1 = _anchor_trim_pair(s0, s1)
        sm = difflib.SequenceMatcher(None, m0, m1, autojunk=False)
        ins_ops = [op for op in sm.get_opcodes() if op[0] in ("insert", "replace")]
        if not ins_ops:
            continue
        ins_blk = max(ins_ops, key=lambda op: (op[4] - op[3]) - (op[2] - op[1]))
        _, _, _, j1, j2 = ins_blk
        l_anch = m1[max(0, j1 - 40) : j1]
        r_anch = m1[j2 : min(len(m1), j2 + 40)]
        p_l = s1.find(l_anch)
        p_r = s1.find(r_anch, max(0, p_l)) if p_l >= 0 else -1
        if p_l >= 0 and p_r >= 0:
            bp_left = p_l + len(l_anch)
            bp_right = p_r
            left_300 = s1[max(0, bp_left - 300) : bp_left]
            right_300 = s1[bp_right : min(len(s1), bp_right + 300)]
            crispr_designs[lbl] = {
                "locus_id": lid,
                "inserted_len_bp": bp_right - bp_left,
                "left_flank_60bp": left_300[-60:],
                "right_flank_60bp": right_300[:60],
                "left_sgrnas": design_flanking_sgrnas(left_300, "left"),
                "right_sgrnas": design_flanking_sgrnas(right_300, "right"),
            }

    return {
        "hml2_scan_00010_afr_tagging": {
            "n_afr_donors": len(vcf_s),
            "top_5_single_snps_afr": [(v, round(r2, 4), round(rv, 4), dist) for r2, rv, _, v, dist in single_r2[:5]],
            "best_2snp_pair_afr": {"r2_in_sample": round(best_2[0], 4), "snp1": best_2[1], "snp2": best_2[2]},
            "top10_ridge_5fold_cv_r2_afr": round(afr_cv_r2, 4),
        },
        "crispr_excision_sgrna_designs": crispr_designs,
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Job C3: VNTR continuous dose-response & HML2_SCAN_00010 AFR tagging + CRISPR design.")
    ap.add_argument("--dosage-matrix", required=True)
    ap.add_argument("--donor-metadata", required=True)
    ap.add_argument("--extraction-manifest", required=True)
    ap.add_argument("--mage-bed", required=True)
    ap.add_argument("--mage-covs", required=True)
    ap.add_argument("--mage-eqtl-fm", required=True)
    ap.add_argument("--direct-mage-hits", required=True)
    ap.add_argument("--geuvadis-expr", required=True)
    ap.add_argument("--vcf-dir", required=True)
    ap.add_argument("--bcftools-bin", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)
    donor_meta = {r["sample_id"]: r for r in csv.DictReader(open_text(args.donor_metadata), delimiter="\t")}

    # Determine MAGE + GEUVADIS priority donors first so we only read their FASTA slices!
    priority_donors = set()
    with open_text(args.mage_bed) as f:
        priority_donors.update(f.readline().rstrip("\n").split("\t")[4:])
    if os.path.exists(args.geuvadis_expr):
        with open_text(args.geuvadis_expr) as f:
            priority_donors.update(f.readline().rstrip("\n").split("\t")[4:])

    span_by_hap, cacctg_by_hap, crispr_seqs = single_pass_manifest_extract(
        args.extraction_manifest,
        "POLYLTR_LTR10A_chr19_2817464",
        set(CRISPR_LOCI.values()),
        priority_donors,
    )

    vntr_res = audit_vntr_continuous_dose(
        span_by_hap, cacctg_by_hap, donor_meta, args.mage_bed, args.mage_covs,
        args.mage_eqtl_fm, args.direct_mage_hits, args.geuvadis_expr,
        args.vcf_dir, args.bcftools_bin, args.outdir,
    )
    hml2_res = audit_hml2_afr_haplotype_tag_and_crispr(
        args.dosage_matrix, donor_meta, crispr_seqs,
        args.vcf_dir, args.bcftools_bin, args.outdir,
    )

    with open(os.path.join(args.outdir, "jobC3_vntr_and_hml2_crispr_summary.json"), "w") as f:
        json.dump({"vntr_continuous_dose_audit": vntr_res, "hml2_afr_and_crispr": hml2_res}, f, indent=2)
    print("[jobC3] DONE.", file=sys.stderr, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
