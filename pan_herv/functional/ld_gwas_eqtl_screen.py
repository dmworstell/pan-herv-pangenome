#!/usr/bin/env python3
"""Compute ancestry-aware flanking marker-SNP LD in 1KGP 30x phased VCFs and intersect
with NHGRI-EBI GWAS Catalog and MAGE 1KGP fine-mapped eQTL/sQTL credible sets.

Key statistical safeguards:
  - Uses pysam.VariantFile.subset_samples() on the exact overlapping 368 HPRC+1KGP donors.
  - Computes BOTH pooled r^2 AND superpopulation-residualized r^2 (r2_anc_resid) plus
    within-superpopulation r^2 (AFR, AMR, EAS, EUR, SAS) to separate genuine physical LD
    from ancestry-frequency confounding.
  - Keeps VCF SV calls distinct from flanking biallelic SNP/INDEL marker variants.
  - Tracks exact allele polarity (whether retroelement allele1 or allele0 tracks VCF ALT,
    and whether allele1 or allele0 tracks the GWAS risk/effect allele).
  - Handles chrX hemizygous male genotypes matching VCF ploidy automatically.
"""

from __future__ import annotations

import argparse
import csv
import glob
import gzip
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pysam


SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
RS_RISK_RE = re.compile(r"^(rs\d+)-([ACGTacgt?]+)$")


def open_text(path: str):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else open(path, "r", encoding="utf-8", errors="replace")


def parse_float_or_nan(val: str) -> float:
    try:
        return float(val)
    except Exception:
        return float("nan")


def load_gwas_catalog(gwas_tsv: str, pval_max: float = 1e-6) -> Tuple[Dict[Tuple[str, int], List[dict]], Dict[str, List[dict]]]:
    """Index NHGRI-EBI GWAS Catalog associations by (chr, GRCh38_pos) and by rsID."""
    by_pos: Dict[Tuple[str, int], List[dict]] = defaultdict(list)
    by_rs: Dict[str, List[dict]] = defaultdict(list)
    n_kept = 0
    with open_text(gwas_tsv) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            p = parse_float_or_nan(row.get("P-VALUE", ""))
            if math.isnan(p) or p > pval_max:
                continue
            ch_raw = (row.get("CHR_ID") or "").strip()
            pos_raw = (row.get("CHR_POS") or "").strip()
            if not ch_raw or not pos_raw or ";" in ch_raw or "x" in ch_raw.lower():
                continue
            chrom = ch_raw if ch_raw.startswith("chr") else ("chr" + ch_raw)
            if chrom == "chr23":
                chrom = "chrX"
            try:
                pos = int(pos_raw)
            except ValueError:
                continue
            strong = (row.get("STRONGEST SNP-RISK ALLELE") or "").strip()
            rsid = ""
            risk_allele = "?"
            m = RS_RISK_RE.match(strong)
            if m:
                rsid, risk_allele = m.group(1), m.group(2).upper()
            else:
                snps_field = (row.get("SNPS") or "").strip()
                if snps_field.startswith("rs") and ";" not in snps_field and " " not in snps_field:
                    rsid = snps_field
                if "-" in strong:
                    risk_allele = strong.rsplit("-", 1)[-1].upper()
            rec = {
                "chrom": chrom,
                "pos": pos,
                "rsid": rsid,
                "risk_allele": risk_allele,
                "pval": p,
                "gw_sig": int(p <= 5e-8),
                "trait": (row.get("DISEASE/TRAIT") or "").strip(),
                "mapped_trait": (row.get("MAPPED_TRAIT") or "").strip(),
                "mapped_gene": (row.get("MAPPED_GENE") or "").strip(),
                "reported_genes": (row.get("REPORTED GENE(S)") or "").strip(),
                "or_or_beta": (row.get("OR or BETA") or "").strip(),
                "ci_text": (row.get("95% CI (TEXT)") or "").strip(),
                "context": (row.get("CONTEXT") or "").strip(),
                "first_author": (row.get("FIRST AUTHOR") or "").strip(),
                "pubmedid": (row.get("PUBMEDID") or "").strip(),
                "sample_size": (row.get("INITIAL SAMPLE SIZE") or "").strip(),
                "study_accession": (row.get("STUDY ACCESSION") or "").strip(),
            }
            by_pos[(chrom, pos)].append(rec)
            if rsid:
                by_rs[rsid].append(rec)
            n_kept += 1
    print(f"[ld] Loaded {n_kept} GWAS Catalog records (P <= {pval_max:g}) across {len(by_pos)} positions", file=sys.stderr)
    return by_pos, by_rs


def load_mage_finemapped(path: str, kind: str) -> Dict[Tuple[str, int, str, str], List[dict]]:
    """Index MAGE fine-mapped eQTL or sQTL credible-set variants by (chrom, pos, ref, alt)."""
    out: Dict[Tuple[str, int, str, str], List[dict]] = defaultdict(list)
    n_rows = 0
    with open_text(path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            ch = row["variantChrom"]
            pos = int(row["variantPosition"])
            ref = row["variantRef"].upper()
            alt = row["variantAlt"].upper()
            if kind == "eqtl":
                rec = {
                    "rsid": row.get("variant_rsID", ""),
                    "ensembl_id": row.get("ensemblID", ""),
                    "gene_symbol": row.get("geneSymbol", ""),
                    "pip": parse_float_or_nan(row.get("variantPIP", "")),
                    "credible_set": row.get("variantCredibleSet", ""),
                }
            else:
                rec = {
                    "rsid": row.get("variant_rsID", ""),
                    "ensembl_id": row.get("ensemblID", ""),
                    "gene_symbol": row.get("geneSymbol", ""),
                    "credible_set": row.get("mergedCredibleSet", ""),
                    "intron_ids": row.get("intronIDs", ""),
                }
            out[(ch, pos, ref, alt)].append(rec)
            n_rows += 1
    print(f"[ld] Loaded {n_rows} MAGE fine-mapped {kind} rows across {len(out)} variants", file=sys.stderr)
    return out


def residualize_by_group(vec: np.ndarray, group_ids: np.ndarray, valid_mask: np.ndarray) -> np.ndarray:
    """Subtract within-superpopulation mean (exact OLS projection orthogonal to superpop dummies)."""
    out = np.zeros_like(vec, dtype=np.float64)
    for g in np.unique(group_ids[valid_mask]):
        m = valid_mask & (group_ids == g)
        if m.any():
            out[m] = vec[m] - vec[m].mean()
    return out


def vectorized_corr(target: np.ndarray, mat: np.ndarray, valid_mask: np.ndarray) -> np.ndarray:
    """Compute signed Pearson r between target [N] and each row of mat [M, N] over valid_mask."""
    t = target[valid_mask].astype(np.float64)
    t_c = t - t.mean()
    t_norm = math.sqrt(float(np.dot(t_c, t_c)))
    if t_norm == 0.0:
        return np.zeros(mat.shape[0], dtype=np.float64)
    X = mat[:, valid_mask].astype(np.float64)
    # Handle any missing (-1) genotypes inside X row-wise cleanly
    has_na = (X < 0)
    if not has_na.any():
        Xc = X - X.mean(axis=1, keepdims=True)
        norms = np.sqrt(np.einsum("ij,ij->i", Xc, Xc))
        dots = Xc @ t_c
        r = np.divide(dots, norms * t_norm, out=np.zeros_like(dots), where=(norms > 0))
        return r
    # Row-wise masked correlation if any VCF genotype is missing
    r = np.zeros(mat.shape[0], dtype=np.float64)
    for i in range(mat.shape[0]):
        xi = X[i]
        m = xi >= 0
        if m.sum() < 20:
            continue
        a = t[m] - t[m].mean()
        b = xi[m] - xi[m].mean()
        na = math.sqrt(float(np.dot(a, a)))
        nb = math.sqrt(float(np.dot(b, b)))
        if na > 0 and nb > 0:
            r[i] = float(np.dot(a, b)) / (na * nb)
    return r


def vectorized_resid_corr(target: np.ndarray, mat: np.ndarray, group_ids: np.ndarray, valid_mask: np.ndarray) -> np.ndarray:
    """Compute signed Pearson r after subtracting within-superpopulation means (exact within-ancestry LD)."""
    t_res = residualize_by_group(target.astype(np.float64), group_ids, valid_mask)[valid_mask]
    t_norm = math.sqrt(float(np.dot(t_res, t_res)))
    if t_norm == 0.0:
        return np.zeros(mat.shape[0], dtype=np.float64)

    X = mat[:, valid_mask].astype(np.float64)
    g_sub = group_ids[valid_mask]
    if not (X < 0).any():
        X_res = np.empty_like(X)
        for g in np.unique(g_sub):
            gm = g_sub == g
            X_res[:, gm] = X[:, gm] - X[:, gm].mean(axis=1, keepdims=True)
        norms = np.sqrt(np.einsum("ij,ij->i", X_res, X_res))
        dots = X_res @ t_res
        return np.divide(dots, norms * t_norm, out=np.zeros_like(dots), where=(norms > 0))

    r = np.zeros(mat.shape[0], dtype=np.float64)
    for i in range(mat.shape[0]):
        xi = X[i]
        m = xi >= 0
        if m.sum() < 20:
            continue
        gm_arr = g_sub[m]
        a = np.zeros(m.sum(), dtype=np.float64)
        b = np.zeros(m.sum(), dtype=np.float64)
        t_m = target[valid_mask][m].astype(np.float64)
        x_m = xi[m]
        for g in np.unique(gm_arr):
            mg = gm_arr == g
            a[mg] = t_m[mg] - t_m[mg].mean()
            b[mg] = x_m[mg] - x_m[mg].mean()
        na = math.sqrt(float(np.dot(a, a)))
        nb = math.sqrt(float(np.dot(b, b)))
        if na > 0 and nb > 0:
            r[i] = float(np.dot(a, b)) / (na * nb)
    return r


def determine_risk_concordance(risk_allele: str, ref: str, alt: str, r_signed: float) -> str:
    ra = risk_allele.upper()
    if ra == "?" or not ra:
        return "unknown_risk_allele"
    if ra == alt.upper():
        return "allele1_tracks_risk" if r_signed > 0 else "allele0_tracks_risk"
    if ra == ref.upper():
        return "allele0_tracks_risk" if r_signed > 0 else "allele1_tracks_risk"
    return f"mismatch_risk({ra}_vs_{ref}/{alt})"


def classify_variant_type(ref: str, alt: str, vid: str) -> str:
    if alt.startswith("<") or len(ref) > 50 or len(alt) > 50 or "SV" in (vid or "").upper():
        return "SV"
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    return "INDEL"


def merge_intervals(intervals: Sequence[Tuple[int, int]]) -> List[Tuple[int, int]]:
    if not intervals:
        return []
    srt = sorted(intervals)
    out = [srt[0]]
    for st, en in srt[1:]:
        if st <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], en))
        else:
            out.append((st, en))
    return out


def load_chrom_variants_bcftools(
    bcftools_bin: str,
    vcf_path: str,
    chrom: str,
    merged_windows: Sequence[Tuple[int, int]],
    sample_list: Sequence[str],
    min_af: float = 0.003,
    min_mac: int = 3,
) -> Tuple[List[dict], np.ndarray, np.ndarray]:
    """Stream all biallelic variants across merged chromosome windows in ONE C-speed bcftools query pass.

    Returns (vmeta, positions_int64, geno_matrix_int8 [M, N]).
    """
    n_samps = len(sample_list)
    if not merged_windows:
        return [], np.empty(0, dtype=np.int64), np.empty((0, n_samps), dtype=np.int8)

    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".samples.txt") as sf:
        sf.write("\n".join(sample_list) + "\n")
        spath = sf.name
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".regions.bed") as rf:
        for st, en in merged_windows:
            rf.write(f"{chrom}\t{max(0, st - 1)}\t{en}\n")
        rpath = rf.name

    gt_map = {
        "0|0": 0, "0/0": 0, "0": 0,
        "0|1": 1, "1|0": 1, "0/1": 1, "1/0": 1, "1": 1,
        "1|1": 2, "1/1": 2,
    }
    is_chrx = chrom == "chrX"
    meta: List[dict] = []
    pos_list: List[int] = []
    rows: List[np.ndarray] = []

    cmd = [
        bcftools_bin, "query",
        "-S", spath,
        "-R", rpath,
        "-i", f"N_ALT==1 && INFO/AF>={min_af} && INFO/AF<={1.0 - min_af}",
        "-f", "%POS\t%ID\t%REF\t%ALT\t[%GT,]\n",
        vcf_path,
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1 << 20)
    try:
        assert proc.stdout is not None
        for line in proc.stdout:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            ref = parts[2]
            alt = parts[3]
            if alt == "*" or "," in alt:
                continue
            gt_tokens = parts[4].rstrip(",").split(",")
            if len(gt_tokens) != n_samps:
                continue
            arr = np.fromiter((gt_map.get(t, -1) for t in gt_tokens), dtype=np.int8, count=n_samps)
            valid = arr >= 0
            n_val = int(valid.sum())
            if n_val < int(0.8 * n_samps):
                continue
            alt_sum = int(arr[valid].sum())
            called_alleles = n_val if is_chrx else (2 * n_val)
            mac = min(alt_sum, max(0, called_alleles - alt_sum))
            if mac < min_mac:
                continue
            pos = int(parts[0])
            vid = parts[1] if parts[1] != "." else f"{chrom}:{pos}:{ref}:{alt}"
            vtype = classify_variant_type(ref, alt, vid)
            meta.append({
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "vid": vid,
                "vtype": vtype,
                "af_alt": alt_sum / float(max(1, called_alleles)),
            })
            pos_list.append(pos)
            rows.append(arr)
        proc.wait()
        if proc.returncode != 0:
            err = proc.stderr.read() if proc.stderr else ""
            raise RuntimeError(f"bcftools query failed on {chrom} (rc={proc.returncode}): {err[:400]}")
    finally:
        if os.path.exists(spath):
            os.unlink(spath)
        if os.path.exists(rpath):
            os.unlink(rpath)

    if not rows:
        return [], np.empty(0, dtype=np.int64), np.empty((0, n_samps), dtype=np.int8)
    return meta, np.asarray(pos_list, dtype=np.int64), np.vstack(rows)


def extract_vcf_window(
    vf: pysam.VariantFile,
    chrom: str,
    w_start: int,
    w_end: int,
    n_samples: int,
    min_mac: int = 3,
    is_chrx: bool = False,
) -> Tuple[List[dict], np.ndarray]:
    """Fallback pysam window extraction with INFO/AF prefiltering."""
    meta: List[dict] = []
    rows: List[np.ndarray] = []
    try:
        it = vf.fetch(chrom, max(0, w_start), w_end)
    except ValueError:
        return meta, np.empty((0, n_samples), dtype=np.int8)

    for rec in it:
        alts = rec.alts
        if not alts or len(alts) != 1:
            continue
        af = rec.info.get("AF")
        if af is not None and (af[0] < 0.003 or af[0] > 0.997):
            continue
        ref = rec.ref
        alt = alts[0]
        if alt == "*":
            continue
        arr = np.full(n_samples, -1, dtype=np.int8)
        alt_sum = 0
        called_alleles = 0
        for j, smp in enumerate(rec.samples.values()):
            gt = smp["GT"]
            if not gt or gt[0] is None:
                continue
            if len(gt) == 2:
                if gt[1] is None:
                    continue
                v = (1 if gt[0] == 1 else 0) + (1 if gt[1] == 1 else 0)
                arr[j] = v
                alt_sum += v
                called_alleles += 2
            elif len(gt) == 1:
                v = 1 if gt[0] == 1 else 0
                arr[j] = v
                alt_sum += v
                called_alleles += 1
        if called_alleles < int(0.8 * n_samples):
            continue
        mac = min(alt_sum, called_alleles - alt_sum)
        if mac < min_mac:
            continue
        vid = rec.id or f"{chrom}:{rec.pos}:{ref}:{alt}"
        vtype = classify_variant_type(ref, alt, vid)
        meta.append({
            "chrom": chrom,
            "pos": rec.pos,
            "ref": ref,
            "alt": alt,
            "vid": vid,
            "vtype": vtype,
            "af_alt": alt_sum / float(called_alleles),
        })
        rows.append(arr)

    if not rows:
        return meta, np.empty((0, n_samples), dtype=np.int8)
    return meta, np.vstack(rows)


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="1KGP flanking marker-SNP LD, GWAS Catalog, and MAGE fine-mapped QTL screen.")
    ap.add_argument("--traits-catalog", required=True)
    ap.add_argument("--donor-dosage", required=True)
    ap.add_argument("--donor-metadata", required=True)
    ap.add_argument("--vcf-dir", required=True)
    ap.add_argument("--gwas-tsv", required=True)
    ap.add_argument("--mage-eqtl", required=True)
    ap.add_argument("--mage-sqtl", required=True)
    ap.add_argument("--window-bp", type=int, default=250000)
    ap.add_argument("--flagship-window-bp", type=int, default=500000)
    ap.add_argument("--min-r2-report", type=float, default=0.60)
    ap.add_argument("--min-r2-anc-resid", type=float, default=0.50)
    ap.add_argument("--bcftools-bin", default="", help="Optional path to bcftools binary for fast single-pass extraction")
    ap.add_argument("--chroms", default="", help="Optional comma/colon-separated chrom subset")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)
    chrom_filter = set(c.strip() for c in re.split(r"[,:]", args.chroms) if c.strip()) if args.chroms else None

    # 1. Load donor metadata
    donor_superpop: Dict[str, str] = {}
    donor_sex: Dict[str, str] = {}
    with open_text(args.donor_metadata) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            donor_superpop[row["sample_id"]] = row["superpopulation"]
            donor_sex[row["sample_id"]] = row["sex"]

    # 2. Load polymorphic traits catalog
    traits: Dict[str, dict] = {}
    traits_by_chrom: Dict[str, List[dict]] = defaultdict(list)
    with open_text(args.traits_catalog) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ch = row["chrom"]
            if chrom_filter and ch not in chrom_filter:
                continue
            row["start"] = int(row["start"])
            row["end"] = int(row["end"])
            traits[row["trait_id"]] = row
            traits_by_chrom[ch].append(row)

    # 3. Load diploid dosage matrix
    dosage_map: Dict[str, np.ndarray] = {}
    with open_text(args.donor_dosage) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        all_donors = hdr[1:]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            tid = parts[0]
            if tid not in traits:
                continue
            arr = np.array([-1 if v == "NA" else int(v) for v in parts[1:]], dtype=np.int8)
            dosage_map[tid] = arr

    print(f"[ld] Loaded {len(dosage_map)} traits across {len(traits_by_chrom)} chroms for {len(all_donors)} donors", file=sys.stderr)

    # 4. Load GWAS Catalog & MAGE fine-mapped credible sets
    gwas_by_pos, gwas_by_rs = load_gwas_catalog(args.gwas_tsv, pval_max=1e-6)
    mage_eqtl = load_mage_finemapped(args.mage_eqtl, "eqtl")
    mage_sqtl = load_mage_finemapped(args.mage_sqtl, "sqtl")

    best_tags_rows: List[dict] = []
    gwas_hit_rows: List[dict] = []
    eqtl_hit_rows: List[dict] = []
    sqtl_hit_rows: List[dict] = []

    chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
    for chrom in chrom_order:
        if chrom not in traits_by_chrom:
            continue
        vcf_cands = sorted(glob.glob(os.path.join(args.vcf_dir, f"1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel*.vcf.gz")))
        if not vcf_cands:
            print(f"[ld] WARNING: missing VCF for {chrom} in {args.vcf_dir}", file=sys.stderr)
            continue
        vcf_path = vcf_cands[0]

        vf = pysam.VariantFile(vcf_path)
        vcf_samps = set(vf.header.samples)
        common_donors = [d for d in all_donors if d in vcf_samps]
        donor_idx = [all_donors.index(d) for d in common_donors]
        vf.subset_samples(common_donors)
        # Re-read exact sample order after subsetting
        sub_donors = list(vf.header.samples)
        donor_idx = [all_donors.index(d) for d in sub_donors]
        n_sub = len(sub_donors)

        sp_to_code = {sp: idx for idx, sp in enumerate(SUPERPOPS)}
        sp_codes = np.array([sp_to_code.get(donor_superpop.get(d, "NA"), -1) for d in sub_donors], dtype=np.int8)
        sp_masks = {sp: (sp_codes == sp_to_code[sp]) for sp in SUPERPOPS}

        ch_traits = sorted(traits_by_chrom[chrom], key=lambda x: x["start"])
        print(f"[ld] Processing {chrom}: {len(ch_traits)} traits across {n_sub} overlapping 1KGP donors", file=sys.stderr, flush=True)

        # If bcftools binary provided, load ALL merged windows for this chromosome in ONE fast C pass!
        use_bcf = bool(args.bcftools_bin and os.path.exists(args.bcftools_bin))
        chr_vmeta: List[dict] = []
        chr_pos = np.empty(0, dtype=np.int64)
        chr_gmat = np.empty((0, n_sub), dtype=np.int8)
        if use_bcf:
            wins = []
            for tr in ch_traits:
                if tr["trait_id"] not in dosage_map:
                    continue
                is_p = tr["trait_category"] in ("HERV_ORF_RESTORED", "HERV_ORF_POLYMORPHIC_LOSS", "METAVIRIDAE_CODING_POLY", "HERV_PROVIRUS_STRUCTURAL")
                w = args.flagship_window_bp if is_p else args.window_bp
                wins.append((max(1, tr["start"] - w), tr["end"] + w))
            merged_w = merge_intervals(wins)
            chr_vmeta, chr_pos, chr_gmat = load_chrom_variants_bcftools(
                args.bcftools_bin, vcf_path, chrom, merged_w, sub_donors, min_af=0.003, min_mac=3
            )
            print(f"[ld]   {chrom}: bcftools loaded {len(chr_vmeta)} variants across {len(merged_w)} merged windows", file=sys.stderr, flush=True)

        for tr in ch_traits:
            tid = tr["trait_id"]
            if tid not in dosage_map:
                continue
            t_vec = dosage_map[tid][donor_idx]
            valid = (t_vec >= 0) & (sp_codes >= 0)
            n_val = int(valid.sum())
            if n_val < 50:
                continue
            t_sum = int(t_vec[valid].sum())
            if t_sum < 3 or t_sum > (2 * n_val - 3):
                continue

            is_priority = tr["trait_category"] in (
                "HERV_ORF_RESTORED",
                "HERV_ORF_POLYMORPHIC_LOSS",
                "METAVIRIDAE_CODING_POLY",
                "HERV_PROVIRUS_STRUCTURAL",
            )
            win = args.flagship_window_bp if is_priority else args.window_bp
            mid = (tr["start"] + tr["end"]) // 2
            w_start = max(1, tr["start"] - win)
            w_end = tr["end"] + win

            if use_bcf:
                lo = int(np.searchsorted(chr_pos, w_start, side="left"))
                hi = int(np.searchsorted(chr_pos, w_end, side="right"))
                if hi <= lo:
                    continue
                vmeta = chr_vmeta[lo:hi]
                gmat = chr_gmat[lo:hi]
            else:
                vmeta, gmat = extract_vcf_window(vf, chrom, w_start, w_end, n_sub, min_mac=3, is_chrx=(chrom == "chrX"))
                if gmat.shape[0] == 0:
                    continue

            r_all = vectorized_corr(t_vec, gmat, valid)
            r2_all = r_all * r_all
            r_res = vectorized_resid_corr(t_vec, gmat, sp_codes, valid)
            r2_res = r_res * r_res

            # Fast prefilter before per-superpop computation
            cand_idx = np.where((r2_all >= 0.45) | (r2_res >= 0.45))[0]
            # Always keep top 3 overall non-SV markers for best_marker summary even if low LD
            non_sv_mask = np.array([m["vtype"] != "SV" for m in vmeta], dtype=bool)
            if non_sv_mask.any():
                non_sv_scores = np.where(non_sv_mask, r2_res, -1.0)
                best_non_sv = int(np.argmax(non_sv_scores))
                cand_set = set(cand_idx.tolist())
                cand_set.add(best_non_sv)
                best_all_non_sv = int(np.argmax(np.where(non_sv_mask, r2_all, -1.0)))
                cand_set.add(best_all_non_sv)
                cand_idx = np.array(sorted(cand_set), dtype=np.int64)
            else:
                continue

            # Compute per-superpopulation r^2 on candidates only (super fast!)
            sub_gmat = gmat[cand_idx]
            sp_r2: Dict[str, np.ndarray] = {}
            sp_testable: Dict[str, bool] = {}
            for sp in SUPERPOPS:
                m_sp = valid & sp_masks[sp]
                n_sp = int(m_sp.sum())
                s_sp = int(t_vec[m_sp].sum()) if n_sp >= 15 else 0
                if n_sp >= 15 and s_sp >= 3 and s_sp <= (2 * n_sp - 3):
                    rsp = vectorized_corr(t_vec, sub_gmat, m_sp)
                    sp_r2[sp] = rsp * rsp
                    sp_testable[sp] = True
                else:
                    sp_r2[sp] = np.full(len(cand_idx), np.nan, dtype=np.float64)
                    sp_testable[sp] = False

            # Pick best non-SV marker SNP/INDEL
            best_local = None
            best_key = (-1.0, -1.0)
            best_sv_r2 = 0.0
            best_sv_id = ""
            for loc_i, orig_i in enumerate(cand_idx):
                vm = vmeta[orig_i]
                if vm["vtype"] == "SV":
                    if r2_res[orig_i] > best_sv_r2:
                        best_sv_r2 = float(r2_res[orig_i])
                        best_sv_id = f"{vm['vid']}({vm['chrom']}:{vm['pos']})"
                    continue
                key = (float(r2_res[orig_i]), float(r2_all[orig_i]))
                if key > best_key:
                    best_key = key
                    best_local = (loc_i, orig_i)

            if best_local is not None:
                loc_i, orig_i = best_local
                vm = vmeta[orig_i]
                sp_vals = [float(sp_r2[sp][loc_i]) for sp in SUPERPOPS if sp_testable[sp] and not math.isnan(sp_r2[sp][loc_i])]
                max_sp = max(sp_vals) if sp_vals else float("nan")
                min_sp = min(sp_vals) if sp_vals else float("nan")
                med_sp = float(np.median(sp_vals)) if sp_vals else float("nan")
                n_sp_08 = sum(1 for v in sp_vals if v >= 0.80)
                if r2_all[orig_i] >= 0.80 and r2_res[orig_i] >= 0.75:
                    tag_tier = "GOLD_TAG"
                elif (not math.isnan(max_sp) and max_sp >= 0.80) and r2_res[orig_i] >= 0.60:
                    tag_tier = "ANCESTRY_SPECIFIC_TAG"
                elif r2_all[orig_i] >= 0.60 and r2_res[orig_i] >= 0.55:
                    tag_tier = "SUGGESTIVE_TAG"
                else:
                    tag_tier = "UNTAGGED"

                best_tags_rows.append({
                    "trait_id": tid,
                    "locus_id": tr["locus_id"],
                    "trait_category": tr["trait_category"],
                    "element_class": tr["element_class"],
                    "family": tr["family"],
                    "subfamily": tr["subfamily"],
                    "gene_symbol": tr["gene_symbol"],
                    "gencode_v41_gene": tr["gencode_v41_gene"],
                    "chrom": chrom,
                    "start": tr["start"],
                    "end": tr["end"],
                    "af_allele1": tr["af_allele1"],
                    "maf": tr["maf"],
                    "allele1_def": tr["allele1_def"],
                    "tag_tier": tag_tier,
                    "best_marker_vid": vm["vid"],
                    "best_marker_pos": vm["pos"],
                    "best_marker_ref": vm["ref"],
                    "best_marker_alt": vm["alt"],
                    "best_marker_vtype": vm["vtype"],
                    "dist_bp": vm["pos"] - mid,
                    "r_signed": f"{float(r_all[orig_i]):.4f}",
                    "r2_all": f"{float(r2_all[orig_i]):.4f}",
                    "r2_anc_resid": f"{float(r2_res[orig_i]):.4f}",
                    "r2_AFR": f"{sp_r2['AFR'][loc_i]:.4f}" if not math.isnan(sp_r2["AFR"][loc_i]) else "NA",
                    "r2_AMR": f"{sp_r2['AMR'][loc_i]:.4f}" if not math.isnan(sp_r2["AMR"][loc_i]) else "NA",
                    "r2_EAS": f"{sp_r2['EAS'][loc_i]:.4f}" if not math.isnan(sp_r2["EAS"][loc_i]) else "NA",
                    "r2_EUR": f"{sp_r2['EUR'][loc_i]:.4f}" if not math.isnan(sp_r2["EUR"][loc_i]) else "NA",
                    "r2_SAS": f"{sp_r2['SAS'][loc_i]:.4f}" if not math.isnan(sp_r2["SAS"][loc_i]) else "NA",
                    "r2_superpop_max": f"{max_sp:.4f}" if not math.isnan(max_sp) else "NA",
                    "r2_superpop_median": f"{med_sp:.4f}" if not math.isnan(med_sp) else "NA",
                    "n_superpops_r2_ge_08": n_sp_08,
                    "n_high_ld_markers_08": int(((r2_res >= 0.75) & (r2_all >= 0.80) & non_sv_mask).sum()),
                    "best_1kgp_sv_r2_resid": f"{best_sv_r2:.4f}",
                    "best_1kgp_sv_id": best_sv_id,
                })

            # Intersect ALL qualifying LD markers against GWAS Catalog and MAGE fine-mapped eQTL/sQTL!
            for loc_i, orig_i in enumerate(cand_idx):
                vm = vmeta[orig_i]
                if vm["vtype"] == "SV":
                    continue
                r2a = float(r2_all[orig_i])
                r2r = float(r2_res[orig_i])
                rsign = float(r_all[orig_i])
                sp_vals = [float(sp_r2[sp][loc_i]) for sp in SUPERPOPS if sp_testable[sp] and not math.isnan(sp_r2[sp][loc_i])]
                max_sp = max(sp_vals) if sp_vals else 0.0

                qualifies = (r2r >= args.min_r2_anc_resid) and (r2a >= args.min_r2_report or max_sp >= 0.80)
                if not qualifies:
                    continue

                if r2a >= 0.80 and r2r >= 0.75:
                    ld_tier = "GOLD_LD_08"
                elif max_sp >= 0.80 and r2r >= 0.60:
                    ld_tier = "SUPERPOP_LD_08"
                else:
                    ld_tier = "SUGGESTIVE_LD_06"

                pos = vm["pos"]
                ref = vm["ref"]
                alt = vm["alt"]
                vid = vm["vid"]

                # GWAS Catalog lookup by (chrom, pos) and rsID
                g_matches = list(gwas_by_pos.get((chrom, pos), []))
                if not g_matches and vid.startswith("rs"):
                    g_matches = list(gwas_by_rs.get(vid, []))
                for gm in g_matches:
                    conc = determine_risk_concordance(gm["risk_allele"], ref, alt, rsign)
                    gwas_hit_rows.append({
                        "trait_id": tid,
                        "locus_id": tr["locus_id"],
                        "trait_category": tr["trait_category"],
                        "element_class": tr["element_class"],
                        "family": tr["family"],
                        "subfamily": tr["subfamily"],
                        "gene_symbol": tr["gene_symbol"],
                        "gencode_v41_gene": tr["gencode_v41_gene"],
                        "allele1_def": tr["allele1_def"],
                        "af_allele1": tr["af_allele1"],
                        "chrom": chrom,
                        "elem_start": tr["start"],
                        "elem_end": tr["end"],
                        "ld_tier": ld_tier,
                        "marker_vid": vid,
                        "marker_rsid": gm["rsid"] or vid,
                        "marker_pos": pos,
                        "marker_ref": ref,
                        "marker_alt": alt,
                        "dist_bp": pos - mid,
                        "r_signed": f"{rsign:.4f}",
                        "r2_all": f"{r2a:.4f}",
                        "r2_anc_resid": f"{r2r:.4f}",
                        "r2_AFR": f"{sp_r2['AFR'][loc_i]:.4f}" if not math.isnan(sp_r2["AFR"][loc_i]) else "NA",
                        "r2_AMR": f"{sp_r2['AMR'][loc_i]:.4f}" if not math.isnan(sp_r2["AMR"][loc_i]) else "NA",
                        "r2_EAS": f"{sp_r2['EAS'][loc_i]:.4f}" if not math.isnan(sp_r2["EAS"][loc_i]) else "NA",
                        "r2_EUR": f"{sp_r2['EUR'][loc_i]:.4f}" if not math.isnan(sp_r2["EUR"][loc_i]) else "NA",
                        "r2_SAS": f"{sp_r2['SAS'][loc_i]:.4f}" if not math.isnan(sp_r2["SAS"][loc_i]) else "NA",
                        "gwas_risk_allele": gm["risk_allele"],
                        "risk_concordance": conc,
                        "gwas_pval": f"{gm['pval']:.3e}",
                        "gw_sig_5e8": gm["gw_sig"],
                        "gwas_trait": gm["trait"],
                        "gwas_mapped_trait": gm["mapped_trait"],
                        "gwas_mapped_gene": gm["mapped_gene"],
                        "gwas_or_or_beta": gm["or_or_beta"],
                        "gwas_ci": gm["ci_text"],
                        "gwas_context": gm["context"],
                        "gwas_first_author": gm["first_author"],
                        "gwas_pubmedid": gm["pubmedid"],
                        "gwas_sample_size": gm["sample_size"],
                    })

                # MAGE fine-mapped eQTL credible set lookup
                for em in mage_eqtl.get((chrom, pos, ref.upper(), alt.upper()), []):
                    eqtl_hit_rows.append({
                        "trait_id": tid,
                        "locus_id": tr["locus_id"],
                        "trait_category": tr["trait_category"],
                        "element_class": tr["element_class"],
                        "family": tr["family"],
                        "subfamily": tr["subfamily"],
                        "gene_symbol": tr["gene_symbol"],
                        "gencode_v41_gene": tr["gencode_v41_gene"],
                        "allele1_def": tr["allele1_def"],
                        "af_allele1": tr["af_allele1"],
                        "chrom": chrom,
                        "elem_start": tr["start"],
                        "elem_end": tr["end"],
                        "ld_tier": ld_tier,
                        "marker_vid": vid,
                        "marker_rsid": em["rsid"],
                        "marker_pos": pos,
                        "marker_ref": ref,
                        "marker_alt": alt,
                        "dist_bp": pos - mid,
                        "r_signed": f"{rsign:.4f}",
                        "r2_all": f"{r2a:.4f}",
                        "r2_anc_resid": f"{r2r:.4f}",
                        "r2_superpop_max": f"{max_sp:.4f}",
                        "mage_gene_symbol": em["gene_symbol"],
                        "mage_ensembl_id": em["ensembl_id"],
                        "mage_variant_pip": f"{em['pip']:.5f}" if not math.isnan(em["pip"]) else "NA",
                        "mage_credible_set": em["credible_set"],
                        "alt_tracks_allele1": int(rsign > 0),
                    })

                # MAGE fine-mapped sQTL credible set lookup
                for sm in mage_sqtl.get((chrom, pos, ref.upper(), alt.upper()), []):
                    sqtl_hit_rows.append({
                        "trait_id": tid,
                        "locus_id": tr["locus_id"],
                        "trait_category": tr["trait_category"],
                        "element_class": tr["element_class"],
                        "family": tr["family"],
                        "subfamily": tr["subfamily"],
                        "gene_symbol": tr["gene_symbol"],
                        "gencode_v41_gene": tr["gencode_v41_gene"],
                        "allele1_def": tr["allele1_def"],
                        "af_allele1": tr["af_allele1"],
                        "chrom": chrom,
                        "elem_start": tr["start"],
                        "elem_end": tr["end"],
                        "ld_tier": ld_tier,
                        "marker_vid": vid,
                        "marker_rsid": sm["rsid"],
                        "marker_pos": pos,
                        "marker_ref": ref,
                        "marker_alt": alt,
                        "dist_bp": pos - mid,
                        "r_signed": f"{rsign:.4f}",
                        "r2_all": f"{r2a:.4f}",
                        "r2_anc_resid": f"{r2r:.4f}",
                        "r2_superpop_max": f"{max_sp:.4f}",
                        "mage_gene_symbol": sm["gene_symbol"],
                        "mage_ensembl_id": sm["ensembl_id"],
                        "mage_credible_set": sm["credible_set"],
                        "mage_intron_ids": sm["intron_ids"],
                        "alt_tracks_allele1": int(rsign > 0),
                    })
        vf.close()

    def write_tsv(path: str, rows: List[dict]) -> None:
        if not rows:
            with open(path, "w") as f:
                f.write("")
            return
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write_tsv(os.path.join(args.outdir, "best_marker_snps_per_trait.tsv"), best_tags_rows)
    write_tsv(os.path.join(args.outdir, "gwas_catalog_hits_all.tsv"), gwas_hit_rows)
    write_tsv(os.path.join(args.outdir, "mage_finemapped_eqtl_hits.tsv"), eqtl_hit_rows)
    write_tsv(os.path.join(args.outdir, "mage_finemapped_sqtl_hits.tsv"), sqtl_hit_rows)

    # Compute rich summary JSON
    tier_by_cat: Dict[str, Counter] = defaultdict(Counter)
    for r in best_tags_rows:
        tier_by_cat[r["trait_category"]][r["tag_tier"]] += 1

    gwas_sig = [r for r in gwas_hit_rows if r["gw_sig_5e8"] == 1]
    gwas_gold = [r for r in gwas_sig if r["ld_tier"] == "GOLD_LD_08"]
    eqtl_gold = [r for r in eqtl_hit_rows if r["ld_tier"] == "GOLD_LD_08"]
    sqtl_gold = [r for r in sqtl_hit_rows if r["ld_tier"] == "GOLD_LD_08"]

    summary = {
        "n_traits_tested": len(best_tags_rows),
        "taggability_by_category": {k: dict(v) for k, v in tier_by_cat.items()},
        "gwas_hits_total_p1e6": len(gwas_hit_rows),
        "gwas_hits_gwsig_5e8": len(gwas_sig),
        "gwas_unique_traits_gwsig_5e8": len({r["trait_id"] for r in gwas_sig}),
        "gwas_gold_ld08_gwsig_5e8_rows": len(gwas_gold),
        "gwas_gold_ld08_unique_retro_traits": len({r["trait_id"] for r in gwas_gold}),
        "gwas_gold_by_category": dict(Counter(r["trait_category"] for r in {r["trait_id"]: r for r in gwas_gold}.values())),
        "mage_eqtl_credible_hits_total": len(eqtl_hit_rows),
        "mage_eqtl_gold_ld08_unique_retro_traits": len({r["trait_id"] for r in eqtl_gold}),
        "mage_eqtl_gold_unique_genes": len({r["mage_gene_symbol"] for r in eqtl_gold}),
        "mage_sqtl_credible_hits_total": len(sqtl_hit_rows),
        "mage_sqtl_gold_ld08_unique_retro_traits": len({r["trait_id"] for r in sqtl_gold}),
        "mage_sqtl_gold_unique_genes": len({r["mage_gene_symbol"] for r in sqtl_gold}),
    }
    with open(os.path.join(args.outdir, "ld_gwas_eqtl_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
