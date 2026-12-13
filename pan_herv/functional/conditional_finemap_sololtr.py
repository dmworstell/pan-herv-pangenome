#!/usr/bin/env python3
"""Lane A: Joint conditional fine-mapping, GEUVADIS independent replication, and
DNA sequence/motif/coding audit for top polymorphic solo-LTRs, HML-2 1p31.1b, and PNMA8B.

Components:
  1. Direct joint conditional eQTL regression in HPRC x MAGE (n=59, excl. NA11919) comparing
     exact assembly-called retroelement dosages against MAGE/GWAS tag SNPs and the empirical
     best local 1KGP 30x SNP (+/-100 kb), outputting nested F-tests, delta-AIC/BIC, and every
     discordant recombinant donor (where element dosage != aligned SNP dosage).
  2. Independent GEUVADIS LCL replication (GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz)
     tested separately (never concatenated with MAGE), reporting both all GEUVADIS x HPRC donors
     and strictly MAGE-independent donors, plus Stouffer meta-analysis Z and conditional ZNF554
     testing for POLYLTR_LTR10A_chr19_2817464 vs rs2537856.
  3. Direct DNA sequence extraction from HPRC assembly slices (present vs empty preintegration
     alleles) to isolate exact inserted sequence, TSD, GC/CpG content, canonical regulatory/LTR
     motifs (p53, CTCF, YY1, TATA, polyA, AP-1, NF-kB, LTR termini), and the exact 6-bp indel
     distinguishing PNMA8B 635 vs 637 aa isoforms.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats

from pan_herv.functional.direct_expression_phenotype_screen import (
    build_pop_sex_matrix,
    load_mage_covariates,
    ols_first_predictor,
    open_text,
    rank_int,
)


LANE_A_TARGETS = [
    {
        "trait_id": "POLYLTR_LTR10A_chr19_2817464::SOLOLTR::PRESENT",
        "locus_id": "POLYLTR_LTR10A_chr19_2817464",
        "label": "LTR10A_chr19_ZNF554",
        "chrom": "chr19",
        "start": 2817464,
        "end": 2817725,
        "focal_snps": ["19:2820107:G:A"],  # rs2537856 (MAGE PIP=0.9962)
        "focal_genes": ["ZNF554", "THOP1", "ZNF555", "ZNF556", "ZNF57"],
        "seq_audit_mode": "solo_ltr",
    },
    {
        "trait_id": "HML2_SCAN_00010::HML2SCAN::HML2_SOLO_LTR",
        "locus_id": "POLYLTR_LTR5_Hs_chr15_63082393",
        "label": "HML2_SCAN_00010_TPM1_LACTB",
        "chrom": "chr15",
        "start": 63082376,
        "end": 63082408,
        "focal_snps": ["15:63081928:C:T", "15:63082090:G:A"],  # rs2652806 / rs2729805 region
        "focal_genes": ["TPM1", "LACTB", "CA12", "AP3B2", "TLN2"],
        "seq_audit_mode": "solo_ltr",
    },
    {
        "trait_id": "POLYLTR_LTR5_Hs_chr4_119342533::SOLOLTR::PRESENT",
        "locus_id": "POLYLTR_LTR5_Hs_chr4_119342533",
        "label": "LTR5_Hs_chr4_platelet",
        "chrom": "chr4",
        "start": 119342533,
        "end": 119343499,
        "focal_snps": ["4:119336969:C:G"],  # rs1814813
        "focal_genes": ["SEPTIN7P14", "KLHL2P1", "USP53", "MYOZ2", "FABP2", "SYNPO2"],
        "seq_audit_mode": "solo_ltr",
    },
    {
        "trait_id": "POLYLTR_LTR2_chr3_119700927::SOLOLTR::PRESENT",
        "locus_id": "POLYLTR_LTR2_chr3_119700927",
        "label": "LTR2_chr3_HERVE_5mC",
        "chrom": "chr3",
        "start": 119700927,
        "end": 119701390,
        "focal_snps": [],
        "focal_genes": ["CD80", "CFAP91", "NR1I2", "ADPRH", "TIMMDC1", "GSK3B"],
        "seq_audit_mode": "solo_ltr",
    },
    {
        "trait_id": "POLYLTR_THE1B_chr9_101358787::SOLOLTR::PRESENT",
        "locus_id": "POLYLTR_THE1B_chr9_101358787",
        "label": "THE1B_chr9_BAAT",
        "chrom": "chr9",
        "start": 101358787,
        "end": 101358870,
        "focal_snps": [],
        "focal_genes": ["BAAT", "MRPL50", "ZNF189", "ALDOB", "SMC2"],
        "seq_audit_mode": "solo_ltr",
    },
    {
        "trait_id": "CURATED_PNMA8B::capsid::LONG_ISOFORM",
        "locus_id": "CURATED_PNMA8B",
        "label": "CURATED_PNMA8B_637aa",
        "chrom": "chr19",
        "start": 46486905,
        "end": 46495879,
        "focal_snps": ["19:46493671:C:A"],
        "focal_genes": ["PNMA8B", "PPP5D1P", "DMPK", "FBXO46", "SIX5", "SYMPK"],
        "seq_audit_mode": "pnma8b",
    },
    {
        "trait_id": "GEVE_HML-2_chr1_75377926::STRUCT::PRESENT",
        "locus_id": "GEVE_HML-2_chr1_75377926",
        "label": "HML2_1p31.1b_SLC44A5",
        "chrom": "chr1",
        "start": 75377926,
        "end": 75382533,
        "focal_snps": [],
        "focal_genes": ["SLC44A5", "ACADM", "RABGGTB", "MSH4", "CRYZ"],
        "seq_audit_mode": "none",
    },
]

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

REGULATORY_MOTIFS = {
    "p53_halfsite_RRRCWWGYYY": r"[AG]{3}C[AT]{2}G[CT]{3}",
    "p53_full_0_13bp": r"[AG]{3}C[AT]{2}G[CT]{3}.{0,13}[AG]{3}C[AT]{2}G[CT]{3}",
    "TATA_box": r"TATA[AT]A[AT]",
    "PolyA_signal": r"AATAAA",
    "CTCF_core": r"CC[AC]CCAG[AG]GG[GC]GC",
    "YY1_consensus": r"CCAT[ACGT]TT",
    "AP1_TRE": r"TGA[GC]TCA",
    "NFkB_core": r"GGG[AG][ACGT]{2}[CT]{2}CC",
    "E_box_CANNTG": r"CA[ACGT]{2}TG",
    "SP1_GCbox": r"GGGCGG",
    "OCT4_SOX2_like": r"ATGCAAAT",
    "ZNF_KRAB_KAP1_box": r"C[AT]GG[CG]A[CG]T",
}


def revcomp(seq: str) -> str:
    return seq.upper().translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def translate_longest_atg_orf(seq: str, min_aa: int = 100) -> Tuple[str, int, int, str]:
    """Find longest ATG-initiated ORF across all 6 reading frames.
    Returns (aa_seq, nt_start_0based, nt_end_0based, strand).
    """
    best = ("", -1, -1, "+")
    s_up = seq.upper()
    for strand, s in [("+", s_up), ("-", revcomp(s_up))]:
        n = len(s)
        for frame in range(3):
            pos = frame
            while pos + 3 <= n:
                cod = s[pos : pos + 3]
                if cod == "ATG":
                    aa_chars = []
                    j = pos
                    while j + 3 <= n:
                        aa = CODON_TABLE.get(s[j : j + 3], "X")
                        if aa == "*":
                            break
                        aa_chars.append(aa)
                        j += 3
                    if len(aa_chars) >= min_aa and len(aa_chars) > len(best[0]):
                        best = ("".join(aa_chars), pos, j, strand)
                    pos = j + 3
                else:
                    pos += 3
    return best


def joint_two_predictor_ols(
    x1: np.ndarray,
    x2: np.ndarray,
    y: np.ndarray,
    covs: Optional[np.ndarray],
) -> dict:
    """Fit marginal models (y~x1+covs, y~x2+covs) and joint model (y~x1+x2+covs) via exact FWL projection.

    Returns marginal stats, joint betas/SEs/pvals, nested F-test p-values (x1|x2 and x2|x1),
    partial R^2, AIC, BIC, and collinearity r(x1, x2) both raw and covariate-residualized.
    """
    n = len(y)
    if covs is not None and covs.shape[1] > 0:
        Z = np.column_stack([np.ones(n, dtype=np.float64), covs])
    else:
        Z = np.ones((n, 1), dtype=np.float64)

    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    rank_z = int((s > 1e-10 * s[0]).sum()) if len(s) > 0 and s[0] > 0 else 0
    Q = U[:, :rank_z]

    y_r = y - Q @ (Q.T @ y)
    x1_r = x1 - Q @ (Q.T @ x1)
    x2_r = x2 - Q @ (Q.T @ x2)

    rss_null = float(np.dot(y_r, y_r))
    df_null = n - rank_z

    def _fit_1(xr: np.ndarray):
        df1 = df_null - 1
        xtx = float(np.dot(xr, xr))
        if df1 <= 2 or xtx <= 1e-10:
            return dict(beta=float("nan"), se=float("nan"), t=float("nan"), p=float("nan"), rss=rss_null, r2=float("nan"), aic=float("nan"), bic=float("nan"))
        b = float(np.dot(xr, y_r)) / xtx
        res = y_r - b * xr
        rss = float(np.dot(res, res))
        s2 = rss / float(df1)
        se = math.sqrt(max(0.0, s2 / xtx))
        t = b / se if se > 0 else float("nan")
        p = float(2.0 * stats.t.sf(abs(t), df1)) if not math.isnan(t) else float("nan")
        r2 = 1.0 - rss / rss_null if rss_null > 0 else float("nan")
        k = rank_z + 1
        aic = n * math.log(max(rss / n, 1e-300)) + 2 * k
        bic = n * math.log(max(rss / n, 1e-300)) + k * math.log(n)
        return dict(beta=b, se=se, t=t, p=p, rss=rss, r2=r2, aic=aic, bic=bic)

    m1 = _fit_1(x1_r)
    m2 = _fit_1(x2_r)

    # Raw and residualized correlation between x1 and x2
    r_raw = float(np.corrcoef(x1, x2)[0, 1]) if (np.std(x1) > 0 and np.std(x2) > 0) else float("nan")
    r_res = float(np.corrcoef(x1_r, x2_r)[0, 1]) if (np.std(x1_r) > 0 and np.std(x2_r) > 0) else float("nan")

    # Joint model y_r ~ [x1_r, x2_r]
    df2 = df_null - 2
    X = np.column_stack([x1_r, x2_r])
    xtx_mat = X.T @ X
    cond_ok = df2 > 2 and np.linalg.cond(xtx_mat) < 1e10
    if cond_ok:
        inv_xtx = np.linalg.inv(xtx_mat)
        b_joint = inv_xtx @ (X.T @ y_r)
        res_j = y_r - X @ b_joint
        rss_j = float(np.dot(res_j, res_j))
        s2_j = rss_j / float(df2)
        se1_j = math.sqrt(max(0.0, s2_j * float(inv_xtx[0, 0])))
        se2_j = math.sqrt(max(0.0, s2_j * float(inv_xtx[1, 1])))
        t1_j = float(b_joint[0]) / se1_j if se1_j > 0 else float("nan")
        t2_j = float(b_joint[1]) / se2_j if se2_j > 0 else float("nan")
        p1_given_2 = float(2.0 * stats.t.sf(abs(t1_j), df2)) if not math.isnan(t1_j) else float("nan")
        p2_given_1 = float(2.0 * stats.t.sf(abs(t2_j), df2)) if not math.isnan(t2_j) else float("nan")
        r2_joint = 1.0 - rss_j / rss_null if rss_null > 0 else float("nan")
        k2 = rank_z + 2
        aic_j = n * math.log(max(rss_j / n, 1e-300)) + 2 * k2
        bic_j = n * math.log(max(rss_j / n, 1e-300)) + k2 * math.log(n)
    else:
        b_joint = np.array([float("nan"), float("nan")])
        se1_j = se2_j = t1_j = t2_j = p1_given_2 = p2_given_1 = rss_j = r2_joint = aic_j = bic_j = float("nan")

    return {
        "n": n,
        "df_joint": df2,
        "r_raw": r_raw,
        "r2_raw": r_raw * r_raw if not math.isnan(r_raw) else float("nan"),
        "r_res": r_res,
        "r2_res": r_res * r_res if not math.isnan(r_res) else float("nan"),
        "m1": m1,
        "m2": m2,
        "joint": {
            "beta1": float(b_joint[0]),
            "se1": se1_j,
            "t1": t1_j,
            "p1_given_2": p1_given_2,
            "beta2": float(b_joint[1]),
            "se2": se2_j,
            "t2": t2_j,
            "p2_given_1": p2_given_1,
            "rss": rss_j,
            "r2": r2_joint,
            "aic": aic_j,
            "bic": bic_j,
        },
        "delta_aic_m1_minus_m2": (m1["aic"] - m2["aic"]) if (not math.isnan(m1["aic"]) and not math.isnan(m2["aic"])) else float("nan"),
        "delta_bic_m1_minus_m2": (m1["bic"] - m2["bic"]) if (not math.isnan(m1["bic"]) and not math.isnan(m2["bic"])) else float("nan"),
        "y_resid_cov_only": y_r,
    }


def extract_inserted_and_tsd(seq_present: str, seq_empty: str) -> dict:
    """Compare a present-allele slice and an empty-preintegration-site slice to isolate
    the exact inserted retroelement sequence and flanking target site duplication (TSD).
    """
    sp = seq_present.upper()
    se = seq_empty.upper()
    # Find longest common prefix and suffix
    max_pre = min(len(sp), len(se))
    pre = 0
    while pre < max_pre and sp[pre] == se[pre]:
        pre += 1
    max_suf = min(len(sp) - pre, len(se) - pre)
    suf = 0
    while suf < max_suf and sp[len(sp) - 1 - suf] == se[len(se) - 1 - suf]:
        suf += 1

    ins_seq = sp[pre : len(sp) - suf]
    del_seq = se[pre : len(se) - suf]
    left_flank = sp[max(0, pre - 20) : pre]
    right_flank = sp[len(sp) - suf : min(len(sp), len(sp) - suf + 20)]

    # Look for TSD (4-10 bp exact direct repeat immediately flanking the insertion,
    # accounting for shift ambiguity when TSD equals start/end of insertion)
    best_tsd = ""
    best_tsd_shift = 0
    # Because common prefix consumes matching TSD bases into left_flank, check if the end of
    # ins_seq matches the end of left_flank (shifted right) OR start of ins_seq matches start of right_flank
    for k in range(12, 3, -1):
        if len(ins_seq) >= k and len(left_flank) >= k and ins_seq[-k:] == left_flank[-k:]:
            best_tsd = ins_seq[-k:]
            best_tsd_shift = -k
            break
        if len(ins_seq) >= k and len(right_flank) >= k and ins_seq[:k] == right_flank[:k]:
            best_tsd = ins_seq[:k]
            best_tsd_shift = k
            break

    # Trim TSD copy out of pure inserted element if found
    if best_tsd_shift < 0:
        pure_elem = ins_seq[:best_tsd_shift]
    elif best_tsd_shift > 0:
        pure_elem = ins_seq[best_tsd_shift:]
    else:
        pure_elem = ins_seq

    # Check canonical retroviral LTR termini (5'-TG ... CA-3' on either strand)
    ltr_termini_fwd = pure_elem.startswith("TG") and pure_elem.endswith("CA")
    ltr_termini_rev = pure_elem.startswith("TG") is False and revcomp(pure_elem).startswith("TG") and revcomp(pure_elem).endswith("CA")
    # Also check raw ins_seq or 1-2bp shifts for TG...CA
    tg_ca_note = "none"
    if ltr_termini_fwd:
        tg_ca_note = "TG..CA_fwd"
    elif ltr_termini_rev:
        tg_ca_note = "TG..CA_rev"
    else:
        for shift in range(-8, 9):
            a = pre + shift
            b = len(sp) - suf + shift
            if 0 <= a < b <= len(sp):
                cand = sp[a:b]
                if len(cand) >= 50:
                    if cand.startswith("TG") and cand.endswith("CA"):
                        # Check if flanked by TSD at (a, b)
                        tsd_len = 0
                        for tk in range(8, 3, -1):
                            if a >= tk and b + tk <= len(sp) and sp[a - tk : a] == sp[b : b + tk]:
                                tsd_len = tk
                                best_tsd = sp[a - tk : a]
                                pure_elem = cand
                                tg_ca_note = f"TG..CA_fwd_shift{shift}_TSD{tk}bp"
                                break
                        if tsd_len:
                            break
                    rc = revcomp(cand)
                    if rc.startswith("TG") and rc.endswith("CA"):
                        for tk in range(8, 3, -1):
                            if a >= tk and b + tk <= len(sp) and sp[a - tk : a] == sp[b : b + tk]:
                                best_tsd = sp[a - tk : a]
                                pure_elem = cand
                                tg_ca_note = f"TG..CA_rev_shift{shift}_TSD{tk}bp"
                                break
                        if tg_ca_note != "none":
                            break

    el_len = len(pure_elem)
    gc = (pure_elem.count("G") + pure_elem.count("C")) / el_len if el_len > 0 else 0.0
    cpg = pure_elem.count("CG")
    c_cnt = pure_elem.count("C")
    g_cnt = pure_elem.count("G")
    cpg_oe = (cpg * el_len) / float(c_cnt * g_cnt) if (c_cnt > 0 and g_cnt > 0 and el_len > 0) else 0.0

    # Scan motifs on both strands
    rc_elem = revcomp(pure_elem)
    motif_hits = {}
    for mname, pat in REGULATORY_MOTIFS.items():
        rx = re.compile(pat)
        fwd_m = [(m.start(), m.group(0)) for m in rx.finditer(pure_elem)]
        rev_m = [(el_len - m.end(), m.group(0)) for m in rx.finditer(rc_elem)]
        if fwd_m or rev_m:
            motif_hits[mname] = {
                "n_fwd": len(fwd_m),
                "n_rev": len(rev_m),
                "examples_fwd": fwd_m[:4],
                "examples_rev": rev_m[:4],
            }

    return {
        "len_present_slice": len(sp),
        "len_empty_slice": len(se),
        "common_prefix_bp": pre,
        "common_suffix_bp": suf,
        "raw_ins_len_bp": len(ins_seq),
        "raw_del_len_bp": len(del_seq),
        "pure_elem_len_bp": el_len,
        "tsd": best_tsd,
        "tg_ca_termini": tg_ca_note,
        "gc_frac": round(gc, 4),
        "cpg_count": cpg,
        "cpg_obs_exp": round(cpg_oe, 3),
        "left_flank_15bp": left_flank[-15:],
        "right_flank_15bp": right_flank[:15],
        "elem_5p_25bp": pure_elem[:25],
        "elem_3p_25bp": pure_elem[-25:],
        "motif_hits": motif_hits,
    }


def query_1kgp_window_bcftools(
    vcf_path: str,
    bcftools_bin: str,
    chrom: str,
    start: int,
    end: int,
    sample_ids: Sequence[str],
    tmp_dir: str,
) -> Tuple[List[dict], np.ndarray]:
    """Extract all biallelic variants in [start, end] for sample_ids using C-speed bcftools query.
    Returns (variant_meta_list, dosage_matrix [n_vars x n_samples] float32 with NaN for missing).
    """
    sfile = os.path.join(tmp_dir, f".samples_{chrom}_{start}_{os.getpid()}.txt")
    with open(sfile, "w") as f:
        for s in sample_ids:
            f.write(s + "\n")
    try:
        reg = f"{chrom}:{max(1, start)}-{end}"
        cmd = [
            bcftools_bin, "query",
            "-S", sfile,
            "--force-samples",
            "-r", reg,
            "-f", "%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n",
            vcf_path,
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"bcftools query failed ({reg}): {proc.stderr[:400]}")

        # Check actual ordered sample header from bcftools query -l
        cmd_l = [bcftools_bin, "query", "-S", sfile, "--force-samples", "-l", vcf_path]
        vcf_samples = subprocess.run(cmd_l, capture_output=True, text=True, check=True).stdout.splitlines()
    finally:
        if os.path.exists(sfile):
            os.remove(sfile)
    s_map = {s: i for i, s in enumerate(vcf_samples)}
    out_idx = [s_map.get(s, -1) for s in sample_ids]

    metas: List[dict] = []
    dos_rows: List[np.ndarray] = []
    for line in proc.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        c, pos_s, vid_raw, ref, alt = parts[0], parts[1], parts[2], parts[3], parts[4]
        if "," in alt:
            continue
        c_nochr = c[3:] if c.startswith("chr") else c
        vid = f"{c_nochr}:{pos_s}:{ref}:{alt}"
        gts = parts[5:]
        arr = np.full(len(sample_ids), np.nan, dtype=np.float32)
        for j, vi in enumerate(out_idx):
            if vi < 0 or vi >= len(gts):
                continue
            gt = gts[vi]
            if "." in gt:
                continue
            if gt in ("0|0", "0/0", "0"):
                arr[j] = 0.0
            elif gt in ("0|1", "1|0", "0/1", "1/0"):
                arr[j] = 1.0
            elif gt in ("1|1", "1/1", "1"):
                arr[j] = 2.0
        valid = arr[~np.isnan(arr)]
        if len(valid) < 10 or np.std(valid) == 0:
            continue
        metas.append({
            "vid": vid,
            "rsid": vid_raw,
            "chrom": c,
            "pos": int(pos_s),
            "ref": ref,
            "alt": alt,
            "af": float(np.mean(valid) / 2.0),
        })
        dos_rows.append(arr)

    if not dos_rows:
        return metas, np.zeros((0, len(sample_ids)), dtype=np.float32)
    return metas, np.vstack(dos_rows)


def find_vcf_for_chrom(vcf_dir: str, chrom: str) -> str:
    for fn in sorted(os.listdir(vcf_dir)):
        if fn.endswith(".vcf.gz") and f".{chrom}." in fn and "panel" in fn:
            return os.path.join(vcf_dir, fn)
    for fn in sorted(os.listdir(vcf_dir)):
        if fn.endswith(".vcf.gz") and f".{chrom}." in fn:
            return os.path.join(vcf_dir, fn)
    raise FileNotFoundError(f"No 1KGP VCF found for {chrom} in {vcf_dir}")


def load_donor_dosages(dosage_path: str, wanted_traits: set) -> Tuple[List[str], Dict[str, np.ndarray]]:
    out: Dict[str, np.ndarray] = {}
    with open_text(dosage_path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        samples = hdr[1:]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            tid = parts[0]
            if tid in wanted_traits:
                out[tid] = np.array([np.nan if v == "NA" else float(v) for v in parts[1:]], dtype=np.float64)
    return samples, out


def load_mage_expression_for_genes(
    bed_path: str,
    wanted_genes: set,
    sample_ids: Sequence[str],
    gene_name_map: Dict[str, str],
) -> Dict[str, Tuple[str, np.ndarray]]:
    """Load MAGE inverse-normal TMM expression rows matching gene symbols or Ensembl IDs."""
    out: Dict[str, Tuple[str, np.ndarray]] = {}
    with open_text(bed_path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        s_to_col = {s: idx for idx, s in enumerate(hdr)}
        cols_idx = [s_to_col.get(s, -1) for s in sample_ids]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            ens_id = parts[3]
            ens_base = ens_id.split(".")[0]
            sym = gene_name_map.get(ens_id, gene_name_map.get(ens_base, ens_id))
            if sym in wanted_genes or ens_id in wanted_genes or ens_base in wanted_genes:
                vals = np.array([np.nan if ci < 0 else float(parts[ci]) for ci in cols_idx], dtype=np.float64)
                out[sym] = (ens_id, vals)
    return out


FOCAL_ENSEMBL_BASE_TO_SYMBOL = {
    "ENSG00000172006": "ZNF554",
    "ENSG00000172009": "THOP1",
    "ENSG00000186300": "ZNF555",
    "ENSG00000172000": "ZNF556",
    "ENSG00000171992": "ZNF57",
    "ENSG00000140416": "TPM1",
    "ENSG00000103642": "LACTB",
    "ENSG00000074410": "CA12",
    "ENSG00000103723": "AP3B2",
    "ENSG00000171914": "TLN2",
    "ENSG00000249437": "SEPTIN7P14",
    "ENSG00000145390": "USP53",
    "ENSG00000172399": "MYOZ2",
    "ENSG00000145384": "FABP2",
    "ENSG00000172403": "SYNPO2",
    "ENSG00000121594": "CD80",
    "ENSG00000080572": "CFAP91",
    "ENSG00000144852": "NR1I2",
    "ENSG00000144843": "ADPRH",
    "ENSG00000113845": "TIMMDC1",
    "ENSG00000082701": "GSK3B",
    "ENSG00000136881": "BAAT",
    "ENSG00000106803": "MRPL50",
    "ENSG00000136870": "ZNF189",
    "ENSG00000136872": "ALDOB",
    "ENSG00000136824": "SMC2",
    "ENSG00000204850": "PNMA8B",
    "ENSG00000268568": "PPP5D1P",
    "ENSG00000104936": "DMPK",
    "ENSG00000177058": "FBXO46",
    "ENSG00000177045": "SIX5",
    "ENSG00000125755": "SYMPK",
    "ENSG00000137968": "SLC44A5",
    "ENSG00000117054": "ACADM",
    "ENSG00000137955": "RABGGTB",
    "ENSG00000057468": "MSH4",
    "ENSG00000116791": "CRYZ",
    "ENSG00000091129": "NRCAM",
    "ENSG00000135241": "PNPLA8",
    "ENSG00000128585": "THAP5",
    "ENSG00000128590": "DNAJB9",
    "ENSG00000184903": "IMMP2L",
    "ENSG00000105875": "WDR91",
    "ENSG00000146839": "AGBL3",
    "ENSG00000080802": "CNOT4",
    "ENSG00000155561": "NUP205",
    "ENSG00000128596": "STRA8",
    "ENSG00000115524": "SF3B1",
    "ENSG00000162944": "RFTN2",
    "ENSG00000247626": "MARS2",
    "ENSG00000115520": "COQ10B",
    "ENSG00000152430": "BOLL",
    "ENSG00000115896": "PLCL1",
    "ENSG00000284738": "RP11-422P24.13",
    "ENSG00000143552": "NUP210L",
    "ENSG00000143549": "TPM3",
    "ENSG00000143612": "C1orf43",
    "ENSG00000143569": "UBAP2L",
    "ENSG00000196967": "ZNF585A",
    "ENSG00000245680": "ZNF585B",
    "ENSG00000197050": "ZNF420",
    "ENSG00000198453": "ZNF568",
    "ENSG00000180828": "ZNF383",
    "ENSG00000110367": "DDX6",
    "ENSG00000160683": "CXCR5",
    "ENSG00000186174": "BCL9L",
    "ENSG00000118094": "TREH",
    "ENSG00000196510": "TRAPPC4",
    "ENSG00000160695": "VPS11",
    "ENSG00000153064": "BANK1",
    "ENSG00000138821": "SLC39A8",
    "ENSG00000109320": "NFKB1",
}


def build_ensembl_symbol_map(mage_eqtl_fm: str, direct_hits_path: str, mage_sqtl_fm: str = "") -> Dict[str, str]:
    """Map Ensembl IDs (versioned and base) -> HGNC gene symbol from MAGE fine-mapping + direct hits."""
    m: Dict[str, str] = dict(FOCAL_ENSEMBL_BASE_TO_SYMBOL)
    for p, c_ens, c_sym in [
        (direct_hits_path, "target_ensembl_id", "target_gene_symbol"),
        (mage_eqtl_fm, "ensemblID", "geneSymbol"),
        (mage_sqtl_fm, "ensemblID", "geneSymbol"),
    ]:
        if not p or not os.path.exists(p):
            continue
        with open_text(p) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            if c_ens not in hdr or c_sym not in hdr:
                continue
            i_e = hdr.index(c_ens)
            i_s = hdr.index(c_sym)
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= max(i_e, i_s):
                    continue
                eid, sym = parts[i_e], parts[i_s]
                if sym and sym != "NA":
                    m[eid] = sym
                    m[eid.split(".")[0]] = sym
    return m


def load_slice_fasta_records(manifest_path: str, target_loci: set, max_per_status: int = 8) -> Dict[str, Dict[str, List[Tuple[str, str, str, dict]]]]:
    """Fetch sample slice FASTA sequences grouped by locus_id -> bucket ('present'|'empty'|'all')."""
    by_locus_rows: Dict[str, List[dict]] = defaultdict(list)
    with open_text(manifest_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["locus_id"] in target_loci:
                by_locus_rows[row["locus_id"]].append(row)

    # Select representative rows per locus
    wanted_by_file: Dict[str, List[Tuple[str, str, str, dict]]] = defaultdict(list)
    for lid, rows in by_locus_rows.items():
        if lid == "CURATED_PNMA8B":
            # Take up to 40 slices (we will partition by haplotype genotype later!)
            for r in rows[:80]:
                if r["extraction_status"] == "OK" and os.path.exists(r["fasta_path"]):
                    wanted_by_file[r["fasta_path"]].append((lid, "all", r["seq_header"].split()[0], r))
        else:
            pres = [r for r in rows if r["extraction_status"] == "OK" and os.path.exists(r["fasta_path"])]
            empt = [r for r in rows if r["extraction_status"] == "Insertion_Absent" and os.path.exists(r["fasta_path"])]
            # Sort by span to get clean canonical representatives
            pres.sort(key=lambda r: int(r["extracted_span"]), reverse=True)
            empt.sort(key=lambda r: int(r["extracted_span"]))
            for r in pres[:max_per_status]:
                wanted_by_file[r["fasta_path"]].append((lid, "present", r["seq_header"].split()[0], r))
            for r in empt[:max_per_status]:
                wanted_by_file[r["fasta_path"]].append((lid, "empty", r["seq_header"].split()[0], r))

    out: Dict[str, Dict[str, List[Tuple[str, str, str, dict]]]] = defaultdict(lambda: defaultdict(list))
    for fpath, reqs in wanted_by_file.items():
        need_keys = {k for _, _, k, _ in reqs}
        seqs: Dict[str, str] = {}
        cur_k = None
        cur_chunks: List[str] = []
        with open(fpath, "r") as fh:
            for line in fh:
                if line.startswith(">"):
                    if cur_k in need_keys:
                        seqs[cur_k] = "".join(cur_chunks)
                    cur_k = line[1:].strip().split()[0]
                    cur_chunks = [] if cur_k in need_keys else []
                elif cur_k in need_keys:
                    cur_chunks.append(line.strip())
            if cur_k in need_keys:
                seqs[cur_k] = "".join(cur_chunks)
        for lid, bucket, k, meta in reqs:
            if k in seqs:
                out[lid][bucket].append((k, seqs[k], meta["id_full"], meta))
    return out


def fetch_specific_slices(manifest_path: str, locus_id: str, wanted_id_fulls: set) -> Dict[str, str]:
    """Fetch exact extracted FASTA sequences for a specific set of haplotype id_fulls."""
    by_file: Dict[str, List[Tuple[str, str]]] = defaultdict(list)
    with open_text(manifest_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["locus_id"] == locus_id and row["id_full"] in wanted_id_fulls and os.path.exists(row["fasta_path"]):
                by_file[row["fasta_path"]].append((row["id_full"], row["seq_header"].split()[0]))
    out: Dict[str, str] = {}
    for fpath, reqs in by_file.items():
        key_to_id = {k: idf for idf, k in reqs}
        cur_k = None
        chunks: List[str] = []
        with open(fpath, "r") as fh:
            for line in fh:
                if line.startswith(">"):
                    if cur_k in key_to_id:
                        out[key_to_id[cur_k]] = "".join(chunks)
                    cur_k = line[1:].strip().split()[0]
                    chunks = []
                elif cur_k in key_to_id:
                    chunks.append(line.strip())
            if cur_k in key_to_id:
                out[key_to_id[cur_k]] = "".join(chunks)
    return out


def audit_pnma8b_isoforms(
    hap_geno_path: str,
    manifest_path: str,
) -> dict:
    """Compare PNMA8B long (637 aa, allele=1) vs reference (635 aa, allele=0) haplotype sequences
    to pinpoint the exact 6-bp indel and 2-aa insertion coordinates and residues.
    """
    a1_haps: List[str] = []
    a0_haps: List[str] = []
    with open_text(hap_geno_path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        haps = hdr[1:]
        for line in f:
            if line.startswith("CURATED_PNMA8B::capsid::LONG_ISOFORM\t"):
                parts = line.rstrip("\n").split("\t")[1:]
                for h, v in zip(haps, parts):
                    if v == "1":
                        a1_haps.append(h)
                    elif v == "0":
                        a0_haps.append(h)
                break

    pick_a1 = a1_haps[:8]
    pick_a0 = a0_haps[:8]
    seqs = fetch_specific_slices(manifest_path, "CURATED_PNMA8B", set(pick_a1 + pick_a0))

    orfs_a1 = []
    orfs_a0 = []
    for h in pick_a1:
        if h in seqs:
            aa, s, e, st = translate_longest_atg_orf(seqs[h], min_aa=400)
            orfs_a1.append((h, aa, seqs[h][s:e] if st == "+" else revcomp(seqs[h])[s:e], st))
    for h in pick_a0:
        if h in seqs:
            aa, s, e, st = translate_longest_atg_orf(seqs[h], min_aa=400)
            orfs_a0.append((h, aa, seqs[h][s:e] if st == "+" else revcomp(seqs[h])[s:e], st))

    result = {
        "n_a1_total_haps": len(a1_haps),
        "n_a0_total_haps": len(a0_haps),
        "a1_orf_lengths_aa": Counter([len(x[1]) for x in orfs_a1]),
        "a0_orf_lengths_aa": Counter([len(x[1]) for x in orfs_a0]),
    }

    if orfs_a1 and orfs_a0:
        h1, aa1, nt1, st1 = orfs_a1[0]
        h0, aa0, nt0, st0 = orfs_a0[0]
        # Exact amino acid diff (common prefix / suffix)
        p_aa = 0
        while p_aa < min(len(aa1), len(aa0)) and aa1[p_aa] == aa0[p_aa]:
            p_aa += 1
        s_aa = 0
        while s_aa < min(len(aa1) - p_aa, len(aa0) - p_aa) and aa1[len(aa1) - 1 - s_aa] == aa0[len(aa0) - 1 - s_aa]:
            s_aa += 1
        # Exact nucleotide diff
        p_nt = 0
        while p_nt < min(len(nt1), len(nt0)) and nt1[p_nt] == nt0[p_nt]:
            p_nt += 1
        s_nt = 0
        while s_nt < min(len(nt1) - p_nt, len(nt0) - p_nt) and nt1[len(nt1) - 1 - s_nt] == nt0[len(nt0) - 1 - s_nt]:
            s_nt += 1

        # Count consistency across all sampled a1 and a0 ORFs
        ins_aa_counts = Counter()
        for _, aa_x, _, _ in orfs_a1:
            ins_aa_counts[aa_x[p_aa : len(aa_x) - s_aa]] += 1
        ref_aa_counts = Counter()
        for _, aa_x, _, _ in orfs_a0:
            ref_aa_counts[aa_x[p_aa : len(aa_x) - s_aa]] += 1

        result.update({
            "rep_a1_hap": h1,
            "rep_a0_hap": h0,
            "a1_len_aa": len(aa1),
            "a0_len_aa": len(aa0),
            "diff_aa_start_1based": p_aa + 1,
            "a1_diff_aa": aa1[p_aa : len(aa1) - s_aa],
            "a0_diff_aa": aa0[p_aa : len(aa0) - s_aa],
            "a1_aa_context": aa1[max(0, p_aa - 12) : min(len(aa1), len(aa1) - s_aa + 12)],
            "a0_aa_context": aa0[max(0, p_aa - 12) : min(len(aa0), len(aa0) - s_aa + 12)],
            "diff_nt_start_1based": p_nt + 1,
            "a1_diff_nt": nt1[p_nt : len(nt1) - s_nt],
            "a0_diff_nt": nt0[p_nt : len(nt0) - s_nt],
            "a1_nt_context": nt1[max(0, p_nt - 18) : min(len(nt1), len(nt1) - s_nt + 18)],
            "a0_nt_context": nt0[max(0, p_nt - 18) : min(len(nt0), len(nt0) - s_nt + 18)],
            "a1_variant_consistency": dict(ins_aa_counts),
            "a0_variant_consistency": dict(ref_aa_counts),
        })
    return result


def run_geuvadis_replication(
    geuv_path: str,
    direct_mage_hits_path: str,
    dosage_path: str,
    donor_meta: Dict[str, dict],
    vcf_dir: str,
    bcftools_bin: str,
    outdir: str,
) -> dict:
    """Replicate top MAGE direct cis-eQTL hits and Lane A target genes in independent GEUVADIS LCLs."""
    if not os.path.exists(geuv_path):
        return {"status": "missing_file"}
    # Verify gzip integrity
    chk = subprocess.run(["gzip", "-t", geuv_path], capture_output=True)
    if chk.returncode != 0:
        return {"status": "corrupt_gzip"}

    # Collect traits & target genes to test: all q_bh_all < 0.05 MAGE hits + Lane A targets
    pairs: List[dict] = []
    seen_pairs = set()
    with open_text(direct_mage_hits_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            q = float(row["q_bh_all"]) if row["q_bh_all"] != "NA" else 1.0
            if q < 0.05:
                key = (row["trait_id"], row["target_ensembl_id"].split(".")[0])
                if key not in seen_pairs:
                    seen_pairs.add(key)
                    pairs.append({
                        "trait_id": row["trait_id"],
                        "target_ens_base": row["target_ensembl_id"].split(".")[0],
                        "target_gene_symbol": row["target_gene_symbol"],
                        "mage_beta_full": float(row["beta_full"]),
                        "mage_pval_full": float(row["pval_full"]),
                        "mage_q_bh_all": q,
                    })

    # Add extra explicit Lane A target pairs (using Ensembl base IDs if known or matched later)
    wanted_traits = {p["trait_id"] for p in pairs} | {t["trait_id"] for t in LANE_A_TARGETS}
    dos_samples, dosages = load_donor_dosages(dosage_path, wanted_traits)
    dos_s_idx = {s: i for i, s in enumerate(dos_samples)}

    wanted_ens_bases = {p["target_ens_base"] for p in pairs}
    # Add ZNF554, THOP1, TPM1, LACTB, CD80, BAAT, PNMA8B, SLC44A5 Ensembl base IDs explicitly
    extra_ens = {
        "ENSG00000172006": ("POLYLTR_LTR10A_chr19_2817464::SOLOLTR::PRESENT", "ZNF554"),
        "ENSG00000172009": ("POLYLTR_LTR10A_chr19_2817464::SOLOLTR::PRESENT", "THOP1"),
        "ENSG00000140416": ("HML2_SCAN_00010::HML2SCAN::HML2_SOLO_LTR", "TPM1"),
        "ENSG00000103642": ("HML2_SCAN_00010::HML2SCAN::HML2_SOLO_LTR", "LACTB"),
        "ENSG00000121594": ("POLYLTR_LTR2_chr3_119700927::SOLOLTR::PRESENT", "CD80"),
        "ENSG00000136881": ("POLYLTR_THE1B_chr9_101358787::SOLOLTR::PRESENT", "BAAT"),
        "ENSG00000204850": ("CURATED_PNMA8B::capsid::LONG_ISOFORM", "PNMA8B"),
        "ENSG00000137968": ("GEVE_HML-2_chr1_75377926::STRUCT::PRESENT", "SLC44A5"),
    }
    for eb, (tid, gsym) in extra_ens.items():
        wanted_ens_bases.add(eb)
        if (tid, eb) not in seen_pairs:
            seen_pairs.add((tid, eb))
            pairs.append({
                "trait_id": tid,
                "target_ens_base": eb,
                "target_gene_symbol": gsym,
                "mage_beta_full": float("nan"),
                "mage_pval_full": float("nan"),
                "mage_q_bh_all": float("nan"),
            })

    # Stream GEUVADIS file
    geuv_expr: Dict[str, np.ndarray] = {}
    with open_text(geuv_path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        geuv_samples_all = hdr[4:]
        overlap_samples = [s for s in geuv_samples_all if s in dos_s_idx and s in donor_meta]
        overlap_geuv_cols = [hdr.index(s) for s in overlap_samples]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            eb = parts[0].split(".")[0]
            if eb in wanted_ens_bases:
                geuv_expr[eb] = np.array([float(parts[ci]) for ci in overlap_geuv_cols], dtype=np.float64)

    mage_set = {s for s, m in donor_meta.items() if m.get("in_mage") in ("1", "true", "True")}
    indep_mask_all = np.array([s not in mage_set for s in overlap_samples], dtype=bool)

    rep_rows: List[dict] = []
    for p in pairs:
        tid = p["trait_id"]
        eb = p["target_ens_base"]
        if tid not in dosages or eb not in geuv_expr:
            continue
        x_all = np.array([dosages[tid][dos_s_idx[s]] for s in overlap_samples], dtype=np.float64)
        y_all = geuv_expr[eb]

        def _fit_sub(sub_mask: np.ndarray):
            m = sub_mask & ~np.isnan(x_all) & ~np.isnan(y_all)
            s_sub = [overlap_samples[i] for i in range(len(overlap_samples)) if m[i]]
            x_s = x_all[m]
            y_s = y_all[m]
            if len(s_sub) < 12:
                return (len(s_sub), 0, float("nan"), float("nan"), float("nan"))
            mac = int(min(np.sum(x_s), 2 * len(x_s) - np.sum(x_s)))
            if mac < 2:
                return (len(s_sub), mac, float("nan"), float("nan"), float("nan"))
            cov = build_pop_sex_matrix(s_sub, donor_meta)
            b, se, t, pv = ols_first_predictor(x_s, rank_int(y_s), cov)
            return (len(s_sub), mac, b, se, pv)

        n_all, mac_all, b_all, se_all, pv_all = _fit_sub(np.ones(len(overlap_samples), dtype=bool))
        n_ind, mac_ind, b_ind, se_ind, pv_ind = _fit_sub(indep_mask_all)

        # Stouffer meta-analysis Z (MAGE + strictly independent GEUVADIS)
        meta_z = meta_p = float("nan")
        dir_match = "NA"
        if not math.isnan(p["mage_beta_full"]) and not math.isnan(b_all):
            dir_match = "YES" if (p["mage_beta_full"] * b_all > 0) else "NO"
        if not math.isnan(p["mage_pval_full"]) and not math.isnan(pv_ind) and n_ind >= 12:
            z1 = math.copysign(stats.norm.isf(max(p["mage_pval_full"], 1e-300) / 2.0), p["mage_beta_full"])
            z2 = math.copysign(stats.norm.isf(max(pv_ind, 1e-300) / 2.0), b_ind)
            w1, w2 = math.sqrt(59.0), math.sqrt(float(n_ind))
            meta_z = (w1 * z1 + w2 * z2) / math.sqrt(w1 * w1 + w2 * w2)
            meta_p = float(2.0 * stats.norm.sf(abs(meta_z)))

        rep_rows.append({
            "trait_id": tid,
            "target_ensembl": eb,
            "target_gene_symbol": p["target_gene_symbol"],
            "mage_beta": p["mage_beta_full"],
            "mage_pval": p["mage_pval_full"],
            "mage_q_bh": p["mage_q_bh_all"],
            "geuv_all_n": n_all,
            "geuv_all_mac": mac_all,
            "geuv_all_beta": b_all,
            "geuv_all_se": se_all,
            "geuv_all_pval": pv_all,
            "geuv_indep_n": n_ind,
            "geuv_indep_mac": mac_ind,
            "geuv_indep_beta": b_ind,
            "geuv_indep_se": se_ind,
            "geuv_indep_pval": pv_ind,
            "dir_concordant": dir_match,
            "stouffer_meta_z": meta_z,
            "stouffer_meta_p": meta_p,
        })

    # Write GEUVADIS replication table
    out_tsv = os.path.join(outdir, "geuvadis_replication_results.tsv")
    if rep_rows:
        with open(out_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rep_rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in rep_rows:
                rf = dict(r)
                for k, v in r.items():
                    if isinstance(v, float):
                        rf[k] = "NA" if math.isnan(v) else (f"{v:.3e}" if "pval" in k or "q_bh" in k or k == "stouffer_meta_p" else f"{v:.4f}")
                w.writerow(rf)

    # Conditional ZNF554 test in GEUVADIS overlapping donors (POLYLTR_LTR10A vs rs2537856!)
    geuv_cond = {}
    eb_znf554 = "ENSG00000172006"
    tid_ltr10a = "POLYLTR_LTR10A_chr19_2817464::SOLOLTR::PRESENT"
    if eb_znf554 in geuv_expr and tid_ltr10a in dosages:
        vcf19 = find_vcf_for_chrom(vcf_dir, "chr19")
        metas, dmat = query_1kgp_window_bcftools(vcf19, bcftools_bin, "chr19", 2820000, 2820200, overlap_samples, outdir)
        snp_idx = next((i for i, m in enumerate(metas) if m["vid"] == "19:2820107:G:A"), -1)
        if snp_idx >= 0:
            x1 = np.array([dosages[tid_ltr10a][dos_s_idx[s]] for s in overlap_samples], dtype=np.float64)
            x2 = dmat[snp_idx].astype(np.float64)
            y = geuv_expr[eb_znf554]
            m = ~np.isnan(x1) & ~np.isnan(x2) & ~np.isnan(y)
            s_ok = [overlap_samples[i] for i in range(len(overlap_samples)) if m[i]]
            x1_ok, x2_ok, y_ok = x1[m], x2[m], rank_int(y[m])
            cov_ok = build_pop_sex_matrix(s_ok, donor_meta)
            jres = joint_two_predictor_ols(x1_ok, x2_ok, y_ok, cov_ok)
            # Align SNP polarity to element so discordant haplotypes are easy to read
            flip = jres["r_raw"] < 0
            x2_al = (2.0 - x2_ok) if flip else x2_ok
            disc = []
            for i, sid in enumerate(s_ok):
                if abs(x1_ok[i] - x2_al[i]) > 0.5:
                    disc.append({
                        "sample_id": sid,
                        "superpop": donor_meta[sid]["superpopulation"],
                        "in_mage": donor_meta[sid]["in_mage"],
                        "ltr10a_dos": int(x1_ok[i]),
                        "rs2537856_aligned_dos": int(x2_al[i]),
                        "rs2537856_raw_alt_dos": int(x2_ok[i]),
                        "znf554_rank_int": round(float(y_ok[i]), 3),
                        "znf554_cov_resid": round(float(jres["y_resid_cov_only"][i]), 3),
                    })
            geuv_cond = {
                "n_geuv_overlap": len(s_ok),
                "n_geuv_non_mage": sum(1 for s in s_ok if s not in mage_set),
                "r2_raw": jres["r2_raw"],
                "ltr10a_marginal_beta": jres["m1"]["beta"],
                "ltr10a_marginal_p": jres["m1"]["p"],
                "rs2537856_marginal_beta": jres["m2"]["beta"],
                "rs2537856_marginal_p": jres["m2"]["p"],
                "ltr10a_given_snp_beta": jres["joint"]["beta1"],
                "ltr10a_given_snp_p": jres["joint"]["p1_given_2"],
                "snp_given_ltr10a_beta": jres["joint"]["beta2"],
                "snp_given_ltr10a_p": jres["joint"]["p2_given_1"],
                "delta_aic_elem_minus_snp": jres["delta_aic_m1_minus_m2"],
                "n_discordant_donors": len(disc),
                "discordant_donors": disc,
            }

    return {
        "status": "ok",
        "n_geuvadis_hprc_overlap": len(overlap_samples),
        "n_geuvadis_strictly_independent_of_mage": int(indep_mask_all.sum()),
        "n_pairs_tested": len(rep_rows),
        "geuvadis_znf554_conditional": geuv_cond,
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Lane A: Conditional fine-mapping, GEUVADIS replication, and DNA sequence audit.")
    ap.add_argument("--dosage-matrix", required=True)
    ap.add_argument("--hap-genotypes", required=True)
    ap.add_argument("--donor-metadata", required=True)
    ap.add_argument("--mage-bed", required=True)
    ap.add_argument("--mage-covs", required=True)
    ap.add_argument("--mage-eqtl-fm", required=True)
    ap.add_argument("--direct-mage-hits", required=True)
    ap.add_argument("--vcf-dir", required=True)
    ap.add_argument("--bcftools-bin", required=True)
    ap.add_argument("--extraction-manifest", required=True)
    ap.add_argument("--geuvadis-expr", required=True)
    ap.add_argument("--window-bp", type=int, default=100000)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)

    # 1. Load donor metadata
    donor_meta: Dict[str, dict] = {}
    with open_text(args.donor_metadata) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            donor_meta[row["sample_id"]] = row

    # 2. Load dosages for Lane A targets
    target_tids = {t["trait_id"] for t in LANE_A_TARGETS}
    dos_samples, dosages = load_donor_dosages(args.dosage_matrix, target_tids)
    dos_s_idx = {s: i for i, s in enumerate(dos_samples)}

    # Identify MAGE x HPRC donors (excl. NA11919 per MAGE 2026 identity correction)
    with open_text(args.mage_bed) as f:
        mage_hdr = f.readline().rstrip("\n").split("\t")[4:]
    mage_hprc_samples = [s for s in mage_hdr if s in dos_s_idx and s in donor_meta and s != "NA11919"]
    print(f"[laneA] Direct HPRC x MAGE donors (excl. NA11919): n={len(mage_hprc_samples)}", file=sys.stderr)

    cov_popsex = build_pop_sex_matrix(mage_hprc_samples, donor_meta)
    cov_mage_raw = load_mage_covariates(args.mage_covs, mage_hprc_samples, max_expr_pcs=8, max_geno_pcs=5)
    cov_full = np.column_stack([cov_popsex, cov_mage_raw]) if cov_mage_raw.shape[1] > 0 else cov_popsex

    gene_sym_map = build_ensembl_symbol_map(args.mage_eqtl_fm, args.direct_mage_hits)
    all_focal_genes = {g for t in LANE_A_TARGETS for g in t["focal_genes"]}
    mage_expr = load_mage_expression_for_genes(args.mage_bed, all_focal_genes, mage_hprc_samples, gene_sym_map)
    print(f"[laneA] Loaded {len(mage_expr)} focal MAGE genes: {sorted(mage_expr.keys())}", file=sys.stderr)

    # 3. Conditional fine-mapping in n=59 HPRC x MAGE donors
    cond_rows: List[dict] = []
    discordant_rows: List[dict] = []

    for tgt in LANE_A_TARGETS:
        tid = tgt["trait_id"]
        if tid not in dosages:
            print(f"[laneA] WARNING missing trait {tid} in dosage matrix", file=sys.stderr)
            continue
        x_elem = np.array([dosages[tid][dos_s_idx[s]] for s in mage_hprc_samples], dtype=np.float64)
        vcf_path = find_vcf_for_chrom(args.vcf_dir, tgt["chrom"])
        metas, dmat = query_1kgp_window_bcftools(
            vcf_path, args.bcftools_bin, tgt["chrom"],
            tgt["start"] - args.window_bp, tgt["end"] + args.window_bp,
            mage_hprc_samples, args.outdir,
        )
        vid_to_i = {m["vid"]: i for i, m in enumerate(metas)}

        for gsym in tgt["focal_genes"]:
            if gsym not in mage_expr:
                continue
            ens_id, y_vec = mage_expr[gsym]
            m_base = ~np.isnan(x_elem) & ~np.isnan(y_vec)
            if int(m_base.sum()) < 20:
                continue

            # Find empirical best local SNP in +/-100 kb for this gene in these 59 donors
            best_local_p = 1.0
            best_local_idx = -1
            for vi in range(len(metas)):
                xs = dmat[vi].astype(np.float64)
                mm = m_base & ~np.isnan(xs)
                if int(mm.sum()) < 20 or np.std(xs[mm]) == 0:
                    continue
                _, _, _, pv = ols_first_predictor(xs[mm], y_vec[mm], cov_full[mm])
                if not math.isnan(pv) and pv < best_local_p:
                    best_local_p = pv
                    best_local_idx = vi

            # Build candidate comparison SNPs: focal SNPs + empirical best local SNP
            comp_indices: List[Tuple[str, int]] = []
            seen_vi = set()
            for fvid in tgt["focal_snps"]:
                if fvid in vid_to_i:
                    comp_indices.append(("focal_tag_snp", vid_to_i[fvid]))
                    seen_vi.add(vid_to_i[fvid])
            if best_local_idx >= 0 and best_local_idx not in seen_vi:
                comp_indices.append(("best_local_100kb_snp", best_local_idx))

            for comp_role, vi in comp_indices:
                meta_v = metas[vi]
                x_snp = dmat[vi].astype(np.float64)
                mm = m_base & ~np.isnan(x_snp)
                s_ok = [mage_hprc_samples[i] for i in range(len(mage_hprc_samples)) if mm[i]]
                x1_ok = x_elem[mm]
                x2_ok = x_snp[mm]
                y_ok = y_vec[mm]

                for cov_name, cov_mat in [("full_cov", cov_full[mm]), ("pop_sex", cov_popsex[mm])]:
                    jr = joint_two_predictor_ols(x1_ok, x2_ok, y_ok, cov_mat)
                    flip = jr["r_raw"] < 0
                    x2_al = (2.0 - x2_ok) if flip else x2_ok
                    n_disc = int(np.sum(np.abs(x1_ok - x2_al) > 0.5))

                    cond_rows.append({
                        "label": tgt["label"],
                        "trait_id": tid,
                        "gene_symbol": gsym,
                        "ensembl_id": ens_id,
                        "comp_role": comp_role,
                        "snp_vid": meta_v["vid"],
                        "snp_rsid": meta_v["rsid"],
                        "snp_dist_bp": meta_v["pos"] - tgt["start"],
                        "cov_model": cov_name,
                        "n": jr["n"],
                        "r2_raw": jr["r2_raw"],
                        "r2_res": jr["r2_res"],
                        "n_discordant_donors": n_disc,
                        "elem_marg_beta": jr["m1"]["beta"],
                        "elem_marg_p": jr["m1"]["p"],
                        "snp_marg_beta": jr["m2"]["beta"],
                        "snp_marg_p": jr["m2"]["p"],
                        "elem_given_snp_beta": jr["joint"]["beta1"],
                        "elem_given_snp_p": jr["joint"]["p1_given_2"],
                        "snp_given_elem_beta": jr["joint"]["beta2"],
                        "snp_given_elem_p": jr["joint"]["p2_given_1"],
                        "delta_aic_elem_minus_snp": jr["delta_aic_m1_minus_m2"],
                        "delta_bic_elem_minus_snp": jr["delta_bic_m1_minus_m2"],
                    })

                    # Record every discordant donor for full_cov when marginal p < 0.05 or focal_tag_snp
                    if cov_name == "full_cov" and n_disc > 0 and (comp_role == "focal_tag_snp" or min(jr["m1"]["p"], jr["m2"]["p"]) < 0.01):
                        # Compute mean covariate-adjusted y for concordant genotype classes (0, 1, 2)
                        conc_means = {}
                        for g in (0, 1, 2):
                            cm = (np.abs(x1_ok - g) < 0.1) & (np.abs(x2_al - g) < 0.1)
                            conc_means[g] = float(np.mean(jr["y_resid_cov_only"][cm])) if cm.any() else float("nan")
                        for i, sid in enumerate(s_ok):
                            if abs(x1_ok[i] - x2_al[i]) > 0.5:
                                g_el = int(round(x1_ok[i]))
                                g_sn = int(round(x2_al[i]))
                                yr_i = float(jr["y_resid_cov_only"][i])
                                m_el = conc_means.get(g_el, float("nan"))
                                m_sn = conc_means.get(g_sn, float("nan"))
                                closer = "NA"
                                if not math.isnan(m_el) and not math.isnan(m_sn):
                                    closer = "ELEMENT" if abs(yr_i - m_el) < abs(yr_i - m_sn) else "SNP"
                                discordant_rows.append({
                                    "label": tgt["label"],
                                    "gene_symbol": gsym,
                                    "snp_vid": meta_v["vid"],
                                    "snp_rsid": meta_v["rsid"],
                                    "sample_id": sid,
                                    "superpop": donor_meta[sid]["superpopulation"],
                                    "elem_dos": g_el,
                                    "snp_aligned_dos": g_sn,
                                    "snp_raw_alt_dos": int(round(x2_ok[i])),
                                    "y_raw": round(float(y_ok[i]), 4),
                                    "y_cov_resid": round(yr_i, 4),
                                    "concordant_mean_at_elem_dos": round(m_el, 4) if not math.isnan(m_el) else "NA",
                                    "concordant_mean_at_snp_dos": round(m_sn, 4) if not math.isnan(m_sn) else "NA",
                                    "tracks_closer_to": closer,
                                })

    # Write conditional fine-mapping & discordant donor tables
    def _write_tsv(path: str, rows: List[dict], pcols: set) -> None:
        if not rows:
            open(path, "w").close()
            return
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in rows:
                rf = dict(r)
                for k, v in r.items():
                    if isinstance(v, float):
                        rf[k] = "NA" if math.isnan(v) else (f"{v:.3e}" if k in pcols else f"{v:.4f}")
                w.writerow(rf)

    _write_tsv(
        os.path.join(args.outdir, "laneA_conditional_finemap_mage59.tsv"),
        cond_rows,
        {"elem_marg_p", "snp_marg_p", "elem_given_snp_p", "snp_given_elem_p"},
    )
    _write_tsv(os.path.join(args.outdir, "laneA_discordant_donors_mage59.tsv"), discordant_rows, set())

    # 4. GEUVADIS replication
    print("[laneA] Running GEUVADIS independent replication...", file=sys.stderr)
    geuv_summary = run_geuvadis_replication(
        args.geuvadis_expr, args.direct_mage_hits, args.dosage_matrix,
        donor_meta, args.vcf_dir, args.bcftools_bin, args.outdir,
    )

    # 5. DNA sequence, TSD, motif & PNMA8B coding audit from assembly slices
    print("[laneA] Running DNA sequence/motif & PNMA8B coding audits from HPRC slices...", file=sys.stderr)
    solo_loci = {t["locus_id"] for t in LANE_A_TARGETS if t["seq_audit_mode"] == "solo_ltr"}
    slices_map = load_slice_fasta_records(args.extraction_manifest, solo_loci, max_per_status=4)
    seq_audits: Dict[str, dict] = {}
    for tgt in LANE_A_TARGETS:
        if tgt["seq_audit_mode"] != "solo_ltr":
            continue
        lid = tgt["locus_id"]
        pres = slices_map.get(lid, {}).get("present", [])
        empt = slices_map.get(lid, {}).get("empty", [])
        if pres and empt:
            info = extract_inserted_and_tsd(pres[0][1], empt[0][1])
            info["present_hap"] = pres[0][2]
            info["empty_hap"] = empt[0][2]
            info["n_present_checked"] = len(pres)
            info["n_empty_checked"] = len(empt)
            seq_audits[tgt["label"]] = info
        else:
            seq_audits[tgt["label"]] = {"status": "missing_present_or_empty_slice", "n_present": len(pres), "n_empty": len(empt)}

    pnma8b_audit = audit_pnma8b_isoforms(args.hap_genotypes, args.extraction_manifest)

    summary = {
        "n_mage_hprc_donors": len(mage_hprc_samples),
        "n_conditional_tests": len(cond_rows),
        "n_discordant_donor_obs": len(discordant_rows),
        "geuvadis_replication": geuv_summary,
        "solo_ltr_sequence_audits": seq_audits,
        "pnma8b_isoform_audit": pnma8b_audit,
    }
    with open(os.path.join(args.outdir, "laneA_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("[laneA] DONE.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
