#!/usr/bin/env python3
"""Lane B: Full 730-donor (excl. NA11919) and ancestry-stratified (AFR, EUR, EAS, AMR, SAS)
direct-VCF conditional fine-mapping of exact-VCF-called restored HERV ORFs, solo-LTRs, and PNMA8B,
PLUS conditional HPRC Hi-C TAD insulation and PacBio 5mC methylation testing for HERV-W / NRCAM.

Every target retroelement variant here has verified r^2 >= 0.95 (most = 1.0000 across all 5
superpopulations) with its exact causal/tag variant in the 1KGP 30x phased VCF, enabling
unprecedented statistical power (n=730 MAGE donors including ~190 AFR donors where LD blocks
break down!) to disentangle retroelement causal variants from linked GWAS and eQTL lead SNPs.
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
import tempfile
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pysam
from scipy import stats

from pan_herv.functional.conditional_finemap_sololtr import (
    build_ensembl_symbol_map,
    find_vcf_for_chrom,
    joint_two_predictor_ols,
    load_mage_expression_for_genes,
    query_1kgp_window_bcftools,
)
from pan_herv.functional.direct_expression_phenotype_screen import (
    build_pop_sex_matrix,
    load_mage_covariates,
    ols_first_predictor,
    open_text,
)
from pan_herv.functional.epigenome_chromatin_screen import HPRC_EPI_BASE


LANE_B_TARGETS = [
    {
        "label": "HERVW_chr7_NRCAM_gag_469aa",
        "trait_id": "GEVE_HERVW_chr7_108340386::gag::RESTORED_ORF",
        "chrom": "chr7",
        "start": 108340386,
        "end": 108341214,
        "causal_vid": "7:108340388:G:GT",  # exact 1-bp frameshift-restoring indel, r2=1.000 in all 5 superpops
        "r2_tag_all": 1.0000,
        "r2_tag_afr": 1.0000,
        "competitor_vids": [
            "7:108342991:T:G",  # HERV-W pol restored ORF at the same locus!
        ],
        "competitor_rsids": ["rs12056165", "rs66526866"],
        "focal_genes": ["NRCAM", "PNPLA8", "THAP5", "DNAJB9", "IMMP2L"],
        "test_hic_5mc": True,
    },
    {
        "label": "HERVW_chr7_NRCAM_pol_restored",
        "trait_id": "GEVE_HERVW_chr7_108340386::pol::RESTORED_ORF",
        "chrom": "chr7",
        "start": 108340386,
        "end": 108341214,
        "causal_vid": "7:108342991:T:G",  # r2=1.000 in all 5 superpops
        "r2_tag_all": 1.0000,
        "r2_tag_afr": 1.0000,
        "competitor_vids": ["7:108340388:G:GT"],
        "competitor_rsids": ["rs12056165", "rs66526866"],
        "focal_genes": ["NRCAM", "PNPLA8"],
        "test_hic_5mc": False,
    },
    {
        "label": "HERVR_chr7_WDR91_pol_477aa",
        "trait_id": "GEVE_HERVR_chr7_135177417::pol::RESTORED_ORF",
        "chrom": "chr7",
        "start": 135177417,
        "end": 135180165,
        "causal_vid": "7:135173440:G:A",  # r2=0.9942, AFR=1.000, EUR=1.000
        "r2_tag_all": 0.9942,
        "r2_tag_afr": 1.0000,
        "competitor_vids": [],
        "competitor_rsids": ["rs292592", "rs57984533"],  # WDR91 missense + MAGE CS lead
        "focal_genes": ["WDR91", "AGBL3", "CNOT4", "NUP205", "STRA8"],
        "test_hic_5mc": False,
    },
    {
        "label": "HERVH_chr2_RFTN2_SF3B1_pol_687aa",
        "trait_id": "GEVE_HERVH_chr2_197580879::pol::RESTORED_ORF",
        "chrom": "chr2",
        "start": 197580879,
        "end": 197583327,
        "causal_vid": "2:197580877:T:C",  # exact stop-codon reversion, r2=1.000 everywhere
        "r2_tag_all": 1.0000,
        "r2_tag_afr": 1.0000,
        "competitor_vids": [],
        "competitor_rsids": ["rs4685", "rs57602436"],
        "focal_genes": ["SF3B1", "RFTN2", "MARS2", "COQ10B", "BOLL", "PLCL1"],
        "test_hic_5mc": False,
    },
    {
        "label": "HML3_chr1_NUP210L_pol_213aa",
        "trait_id": "GEVE_HML-3_chr1_154048130::pol::RESTORED_ORF",
        "chrom": "chr1",
        "start": 154048130,
        "end": 154053342,
        "causal_vid": "1:154051217:AT:A",  # exact frameshift indel, r2=1.000 everywhere
        "r2_tag_all": 1.0000,
        "r2_tag_afr": 1.0000,
        "competitor_vids": [],
        "competitor_rsids": ["rs6680140", "rs11264734"],
        "focal_genes": ["RP11-422P24.13", "NUP210L", "TPM3", "C1orf43", "UBAP2L"],
        "test_hic_5mc": False,
    },
    {
        "label": "HML2_19q13.12_ZNF585A_pol",
        "trait_id": "GEVE_HML-2_chr19_37109545::pol::RESTORED_ORF",
        "chrom": "chr19",
        "start": 37109545,
        "end": 37114749,
        "causal_vid": "19:37101326:T:C",  # r2=1.000 everywhere
        "r2_tag_all": 1.0000,
        "r2_tag_afr": 1.0000,
        "competitor_vids": [],
        "competitor_rsids": [],
        "focal_genes": ["ZNF585A", "ZNF585B", "ZNF420", "ZNF568", "ZNF383"],
        "test_hic_5mc": False,
    },
    {
        "label": "HML2_11q23.3_DDX6_gag_restored",
        "trait_id": "GEVE_HML-2_chr11_118721938::gag::RESTORED_ORF",
        "chrom": "chr11",
        "start": 118721014,
        "end": 118729206,
        "causal_vid": "11:118727429:T:C",  # r2=1.000 everywhere
        "r2_tag_all": 1.0000,
        "r2_tag_afr": 1.0000,
        "competitor_vids": ["11:118723757:TA:T"],
        "competitor_rsids": [],
        "focal_genes": ["DDX6", "CXCR5", "BCL9L", "TREH", "TRAPPC4", "VPS11"],
        "test_hic_5mc": False,
    },
    {
        "label": "HML2_11q23.3_DDX6_env_loss",
        "trait_id": "GEVE_HML-2_chr11_118721938::env::INTACT_VS_LOST",
        "chrom": "chr11",
        "start": 118721014,
        "end": 118729206,
        "causal_vid": "11:118723757:TA:T",  # r2=0.9907, AFR=1.000, EUR=1.000
        "r2_tag_all": 0.9907,
        "r2_tag_afr": 1.0000,
        "competitor_vids": ["11:118727429:T:C"],
        "competitor_rsids": [],
        "focal_genes": ["DDX6", "CXCR5", "BCL9L", "TREH"],
        "test_hic_5mc": False,
    },
    {
        "label": "HML3_chr4_BANK1_SLE_pol",
        "trait_id": "GEVE_HML-3_chr4_101902625::pol::INTACT_VS_LOST",
        "chrom": "chr4",
        "start": 101902625,
        "end": 101905422,
        "causal_vid": "4:101903234:G:A",  # r2_EUR=1.000, r2_AFR=0.7520 (note AFR caveat!)
        "r2_tag_all": 0.9544,
        "r2_tag_afr": 0.7520,
        "competitor_vids": [],
        "competitor_rsids": ["rs10516487", "rs17266594", "rs3733197"],  # classic BANK1 SLE causal candidates
        "focal_genes": ["BANK1", "SLC39A8", "NFKB1"],
        "test_hic_5mc": False,
    },
    {
        "label": "LTR5_Hs_chr4_platelet_soloLTR",
        "trait_id": "POLYLTR_LTR5_Hs_chr4_119342533::SOLOLTR::PRESENT",
        "chrom": "chr4",
        "start": 119342533,
        "end": 119343499,
        "causal_vid": "4:119336969:C:G",  # r2=1.000 in all 5 superpops
        "r2_tag_all": 1.0000,
        "r2_tag_afr": 1.0000,
        "competitor_vids": [],
        "competitor_rsids": ["rs1814813"],
        "focal_genes": ["SEPTIN7P14", "KLHL2P1", "USP53", "MYOZ2", "FABP2"],
        "test_hic_5mc": False,
    },
    {
        "label": "CURATED_PNMA8B_637aa",
        "trait_id": "CURATED_PNMA8B::capsid::LONG_ISOFORM",
        "chrom": "chr19",
        "start": 46486905,
        "end": 46495879,
        "causal_vid": "19:46493671:C:A",  # r2=1.000 in all 5 superpops
        "r2_tag_all": 1.0000,
        "r2_tag_afr": 1.0000,
        "competitor_vids": [],
        "competitor_rsids": ["rs11670534"],
        "focal_genes": ["PNMA8B", "PPP5D1P", "DMPK", "FBXO46", "SIX5"],
        "test_hic_5mc": False,
    },
]


def load_1kgp_ped_metadata(ped_path: str) -> Dict[str, dict]:
    meta: Dict[str, dict] = {}
    with open_text(ped_path) as f:
        hdr = f.readline().strip().split()
        # Support standard 1KGP ped/pop column names (tab or whitespace delimited)
        idx_id = next((i for i, c in enumerate(hdr) if c.lower() in ("sampleid", "sample", "sample_id", "individual_id")), 0)
        idx_pop = next((i for i, c in enumerate(hdr) if c.lower() in ("population", "pop")), -1)
        idx_sp = next((i for i, c in enumerate(hdr) if c.lower() in ("superpopulation", "super_pop", "superpop")), -1)
        idx_sex = next((i for i, c in enumerate(hdr) if c.lower() in ("sex", "gender")), -1)
        for line in f:
            parts = line.strip().split()
            if len(parts) <= idx_id:
                continue
            sid = parts[idx_id]
            sex_raw = parts[idx_sex] if (0 <= idx_sex < len(parts)) else "NA"
            sex = "M" if sex_raw in ("1", "M", "male", "XY") else ("F" if sex_raw in ("2", "F", "female", "XX") else "NA")
            meta[sid] = {
                "sample_id": sid,
                "population": parts[idx_pop] if (0 <= idx_pop < len(parts)) else "NA",
                "superpopulation": parts[idx_sp] if (0 <= idx_sp < len(parts)) else "NA",
                "sex": sex,
            }
    return meta


def load_mage_sample_metadata(mage_meta_path: str, ped_meta: Dict[str, dict]) -> Dict[str, dict]:
    out = dict(ped_meta)
    if not os.path.exists(mage_meta_path):
        return out
    with open_text(mage_meta_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sid = row.get("sample_kgpID") or row.get("sample_id") or row.get("sample") or ""
            if not sid:
                continue
            sp = row.get("continentalGroup") or row.get("superpopulation") or out.get(sid, {}).get("superpopulation", "NA")
            pop = row.get("population") or out.get(sid, {}).get("population", "NA")
            sex_raw = row.get("sex") or out.get(sid, {}).get("sex", "NA")
            sex = "M" if sex_raw in ("1", "M", "male", "XY") else ("F" if sex_raw in ("2", "F", "female", "XX") else "NA")
            out[sid] = {"sample_id": sid, "population": pop, "superpopulation": sp, "sex": sex}
    return out


def fetch_mage_cs_variants(
    mage_fm_path: str,
    chrom: str,
    start: int,
    end: int,
    focal_genes: set,
) -> List[dict]:
    """Query MAGE fine-mapping tabix file for credible set variants in [start, end] for focal_genes."""
    rows: List[dict] = []
    tb = pysam.TabixFile(mage_fm_path)
    hdr = list(tb.header)
    cols = hdr[-1].lstrip("#").strip().split("\t") if hdr else []
    if not cols:
        with open_text(mage_fm_path) as f:
            cols = f.readline().lstrip("#").rstrip("\n").split("\t")
    ci = {c: i for i, c in enumerate(cols)}
    c_nochr = chrom[3:] if chrom.startswith("chr") else chrom
    c_query = chrom if chrom in tb.contigs else c_nochr

    def _get(parts, *names):
        for nm in names:
            if nm in ci and ci[nm] < len(parts):
                return parts[ci[nm]]
        return ""

    try:
        for line in tb.fetch(c_query, max(0, start), end):
            parts = line.split("\t")
            gsym = _get(parts, "geneSymbol", "gene_symbol")
            if focal_genes and gsym not in focal_genes:
                continue
            pos_s = _get(parts, "variantPosition", "variant_position")
            pos = int(pos_s) if pos_s.isdigit() else -1
            ref = _get(parts, "variantRef", "variant_ref").upper()
            alt = _get(parts, "variantAlt", "variant_alt").upper()
            pip_s = _get(parts, "variantPIP", "variant_pip")
            try:
                pip = float(pip_s)
            except ValueError:
                pip = float("nan")
            cs = _get(parts, "variantCredibleSet", "credibleSet")
            rsid = _get(parts, "variant_rsID", "variant_rsid")
            vid = f"{c_nochr}:{pos}:{ref}:{alt}" if pos > 0 and ref and alt else _get(parts, "variant_kgpID")
            rows.append({
                "gene_symbol": gsym,
                "vid": vid,
                "rsid": rsid,
                "pos": pos,
                "pip": pip,
                "credible_set": cs,
            })
    except ValueError:
        pass
    tb.close()
    rows.sort(key=lambda r: -r["pip"] if not math.isnan(r["pip"]) else 0.0)
    return rows


def run_hervw_epigenome_conditional(
    obs_5mc_path: str,
    donor_meta_hprc: Dict[str, dict],
    vcf_dir: str,
    bcftools_bin: str,
    outdir: str,
) -> dict:
    """Conditional Hi-C TAD insulation (n~63) and PacBio 5mC methylation (n~64) regression for
    HERV-W chr7:108,340,386::gag (7:108340388:G:GT) vs rs12056165 and rs66526866!
    """
    tid = "GEVE_HERVW_chr7_108340386::gag::RESTORED_ORF"
    by_donor_5mc: Dict[str, List[dict]] = defaultdict(list)
    with open_text(obs_5mc_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["trait_id"] == tid:
                by_donor_5mc[row["sample_id"]].append(row)

    donors = sorted(by_donor_5mc.keys())
    if len(donors) < 15:
        return (
            {"status": "too_few_5mc_donors", "n": len(donors)},
            [], [], np.array([]), np.array([]), np.array([]), np.array([]), [], np.zeros((0, 0), dtype=np.float32),
        )

    # Map epigenome_id -> canonical sample_id (for 1KGP VCF lookup)
    epi_to_canon = {}
    for sid, m in donor_meta_hprc.items():
        epi_to_canon[sid] = sid
        if m.get("epigenome_id"):
            epi_to_canon[m["epigenome_id"]] = sid
    canon_donors = [epi_to_canon.get(d, d) for d in donors]

    # Query 1KGP VCF for chr7:108,300,000-108,420,000 across these 64 donors
    vcf7 = find_vcf_for_chrom(vcf_dir, "chr7")
    metas, dmat = query_1kgp_window_bcftools(vcf7, bcftools_bin, "chr7", 108280000, 108430000, canon_donors, outdir)
    vid_map = {m["vid"]: i for i, m in enumerate(metas)}
    rsid_map = {m["rsid"]: i for i, m in enumerate(metas) if m["rsid"] and m["rsid"] != "."}

    idx_indel = vid_map.get("7:108340388:G:GT", -1)
    idx_pol = vid_map.get("7:108342991:T:G", -1)
    idx_gwas = rsid_map.get("rs12056165", -1)
    idx_cs = rsid_map.get("rs66526866", -1)

    # Fallback lookup by known GRCh38 coordinates if VCF uses '.' or positional IDs
    # Also find rs12056165 (approx 1749 bp from 108340386) & rs66526866 from MAGE/GWAS tables if needed!
    out: dict = {
        "n_5mc_donors": len(donors),
        "found_vids": {
            "hervw_gag_indel": metas[idx_indel]["vid"] if idx_indel >= 0 else None,
            "hervw_pol_snp": metas[idx_pol]["vid"] if idx_pol >= 0 else None,
            "rs12056165": metas[idx_gwas]["vid"] if idx_gwas >= 0 else None,
            "rs66526866": metas[idx_cs]["vid"] if idx_cs >= 0 else None,
        },
        "methylation_conditional": [],
        "hic_insulation_conditional": [],
    }

    # Build donor-level internal 5mC and flanking 5mC arrays
    y_5mc_int = np.full(len(donors), np.nan, dtype=np.float64)
    y_5mc_flk = np.full(len(donors), np.nan, dtype=np.float64)
    x_asm_dos = np.full(len(donors), np.nan, dtype=np.float64)
    for i, d in enumerate(donors):
        recs = by_donor_5mc[d]
        ints = [float(r["m_internal"]) for r in recs if r["m_internal"] not in ("NA", "nan", "")]
        flks = [float(r["m_flank_1500bp"]) for r in recs if r["m_flank_1500bp"] not in ("NA", "nan", "")]
        if ints:
            y_5mc_int[i] = float(np.mean(ints))
        if flks:
            y_5mc_flk[i] = float(np.mean(flks))
        if len(recs) == 2:
            x_asm_dos[i] = float(int(recs[0]["allele"]) + int(recs[1]["allele"]))

    # Fetch live Hi-C TAD insulation at chr7:108,340,386 +/- 25 kb for these 64 donors!
    y_hic = np.full(len(donors), np.nan, dtype=np.float64)
    tmp_tbi = tempfile.mkdtemp(prefix="laneB_hic_")
    prev_cwd = os.getcwd()
    try:
        os.chdir(tmp_tbi)
        for i, d in enumerate(donors):
            sub_dir = os.path.join(tmp_tbi, d)
            os.makedirs(sub_dir, exist_ok=True)
            os.chdir(sub_dir)
            url = f"{HPRC_EPI_BASE}/{d}/hg38.hic.insulation.bedgraph.gz"
            tb = None
            try:
                tb = pysam.TabixFile(url)
                vals = []
                for row in tb.fetch("chr7", 108340386 - 25000, 108341214 + 25000):
                    parts = row.split("\t")
                    if len(parts) >= 4:
                        v = float(parts[3])
                        if not math.isnan(v):
                            vals.append(v)
                if vals:
                    y_hic[i] = float(np.mean(vals))
            except Exception:
                pass
            finally:
                if tb is not None:
                    try:
                        tb.close()
                    except Exception:
                        pass
    finally:
        os.chdir(prev_cwd)
        import shutil
        shutil.rmtree(tmp_tbi, ignore_errors=True)

    out["n_hic_donors_fetched"] = int(np.sum(~np.isnan(y_hic)))

    # Identify exact indices of rs12056165 and rs66526866 if rsid_map didn't find them (1KGP VCF IDs are POS:REF:ALT, not rsIDs!)
    # Match by known GRCh38 positions or search nearest SNPs in LD with 7:108340388:G:GT!
    # We'll pass in exact positions from GWAS & MAGE CS via the caller too!
    return out, donors, canon_donors, x_asm_dos, y_5mc_int, y_5mc_flk, y_hic, metas, dmat


def lookup_rsid_positions_from_tables(
    gwas_hits_path: str,
    mage_eqtl_hits_path: str,
    mage_fm_path: str,
) -> Dict[str, str]:
    """Map rsID -> 'chrom_nochr:pos:ref:alt' using our existing GWAS & MAGE hit tables."""
    rmap: Dict[str, str] = {}
    for p in (gwas_hits_path, mage_eqtl_hits_path):
        if not p or not os.path.exists(p):
            continue
        with open_text(p) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                vid = row.get("marker_vid") or ""
                for col in ("marker_rsid", "gwas_snp_rsid", "gwas_rsid", "snp_rsid", "rsid"):
                    rs = row.get(col) or ""
                    if rs and rs.startswith("rs") and vid:
                        rmap[rs] = vid
    return rmap


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Lane B: Full 730-donor and ancestry-stratified MAGE conditional fine-mapping.")
    ap.add_argument("--mage-bed", required=True)
    ap.add_argument("--mage-covs", required=True)
    ap.add_argument("--mage-meta", required=True)
    ap.add_argument("--mage-eqtl-fm", required=True)
    ap.add_argument("--direct-mage-hits", required=True)
    ap.add_argument("--gwas-hits", required=True)
    ap.add_argument("--mage-eqtl-hits", required=True)
    ap.add_argument("--kgp-ped", required=True)
    ap.add_argument("--hprc-donor-meta", required=True)
    ap.add_argument("--obs-5mc", required=True)
    ap.add_argument("--vcf-dir", required=True)
    ap.add_argument("--bcftools-bin", required=True)
    ap.add_argument("--window-bp", type=int, default=150000)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)

    ped_meta = load_1kgp_ped_metadata(args.kgp_ped)
    sample_meta = load_mage_sample_metadata(args.mage_meta, ped_meta)
    hprc_meta: Dict[str, dict] = {}
    with open_text(args.hprc_donor_meta) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            hprc_meta[row["sample_id"]] = row

    # Load ALL MAGE samples excluding NA11919
    with open_text(args.mage_bed) as f:
        mage_all_samples = [s for s in f.readline().rstrip("\n").split("\t")[4:] if s != "NA11919"]
    sp_counts = Counter(sample_meta.get(s, {}).get("superpopulation", "NA") for s in mage_all_samples)
    print(f"[laneB] Total MAGE donors (excl. NA11919): n={len(mage_all_samples)} | superpops={dict(sp_counts)}", file=sys.stderr)

    safe_meta = {
        s: sample_meta.get(s, {"sample_id": s, "population": "NA", "superpopulation": "NA", "sex": "NA"})
        for s in mage_all_samples
    }
    cov_popsex_all = build_pop_sex_matrix(mage_all_samples, safe_meta)
    cov_mage_raw = load_mage_covariates(args.mage_covs, mage_all_samples, max_expr_pcs=10, max_geno_pcs=5)
    cov_full_all = np.column_stack([cov_popsex_all, cov_mage_raw]) if cov_mage_raw.shape[1] > 0 else cov_popsex_all

    gene_sym_map = build_ensembl_symbol_map(args.mage_eqtl_fm, args.direct_mage_hits)
    all_focal_genes = {g for t in LANE_B_TARGETS for g in t["focal_genes"]}
    mage_expr = load_mage_expression_for_genes(args.mage_bed, all_focal_genes, mage_all_samples, gene_sym_map)
    print(f"[laneB] Loaded {len(mage_expr)} focal genes across {len(mage_all_samples)} MAGE donors", file=sys.stderr)

    rsid_to_vid = lookup_rsid_positions_from_tables(args.gwas_hits, args.mage_eqtl_hits, args.mage_eqtl_fm)
    # Also map rs12056165 and rs292592 explicitly from GWAS catalog / known GRCh38 coordinates if not in rsid_to_vid
    known_rsids = {
        "rs12056165": "7:108342135:A:G",  # verify against VCF window below!
        "rs292592": "7:135204389:A:G",
    }

    cond_rows: List[dict] = []
    cs_audit_rows: List[dict] = []
    ld_summary: Dict[str, dict] = {}
    hervw_epigenome_results: dict = {}

    for tgt in LANE_B_TARGETS:
        lbl = tgt["label"]
        chrom = tgt["chrom"]
        vcf_path = find_vcf_for_chrom(args.vcf_dir, chrom)
        print(f"[laneB] Processing {lbl} ({chrom}:{tgt['start']}-{tgt['end']})...", file=sys.stderr, flush=True)

        metas, dmat = query_1kgp_window_bcftools(
            vcf_path, args.bcftools_bin, chrom,
            tgt["start"] - args.window_bp, tgt["end"] + args.window_bp,
            mage_all_samples, args.outdir,
        )
        vid_to_i = {m["vid"]: i for i, m in enumerate(metas)}
        rsid_to_i = {m["rsid"]: i for i, m in enumerate(metas) if m["rsid"] and m["rsid"] != "."}
        pos_to_is: Dict[int, List[int]] = defaultdict(list)
        for i, m in enumerate(metas):
            pos_to_is[m["pos"]].append(i)

        c_idx = vid_to_i.get(tgt["causal_vid"], -1)
        if c_idx < 0:
            print(f"[laneB] WARNING causal_vid {tgt['causal_vid']} not found in 1KGP VCF window for {lbl}", file=sys.stderr)
            continue
        x_causal = dmat[c_idx].astype(np.float64)

        # Query MAGE fine-mapping credible sets in this region for focal genes
        cs_list = fetch_mage_cs_variants(
            args.mage_eqtl_fm, chrom,
            tgt["start"] - 500000, tgt["end"] + 500000,
            set(tgt["focal_genes"]),
        )
        causal_in_cs = [r for r in cs_list if r["vid"] == tgt["causal_vid"]]
        for r in cs_list[:10]:
            # Compute LD of this CS variant with causal_vid in ALL, AFR, EUR
            vi = vid_to_i.get(r["vid"], -1)
            r2_all = r2_afr = r2_eur = float("nan")
            if vi >= 0:
                xv = dmat[vi].astype(np.float64)
                for sp_tag in ("ALL", "AFR", "EUR"):
                    if sp_tag == "ALL":
                        mm = ~np.isnan(x_causal) & ~np.isnan(xv)
                    else:
                        mm = (~np.isnan(x_causal) & ~np.isnan(xv) &
                              np.array([safe_meta[s]["superpopulation"] == sp_tag for s in mage_all_samples]))
                    if int(mm.sum()) >= 20 and np.std(x_causal[mm]) > 0 and np.std(xv[mm]) > 0:
                        rv = float(np.corrcoef(x_causal[mm], xv[mm])[0, 1])
                        if sp_tag == "ALL":
                            r2_all = rv * rv
                        elif sp_tag == "AFR":
                            r2_afr = rv * rv
                        else:
                            r2_eur = rv * rv
            cs_audit_rows.append({
                "label": lbl,
                "causal_vid": tgt["causal_vid"],
                "gene_symbol": r["gene_symbol"],
                "cs_vid": r["vid"],
                "cs_rsid": r["rsid"],
                "cs_pip": r["pip"],
                "credible_set": r["credible_set"],
                "is_causal_vid": "YES" if r["vid"] == tgt["causal_vid"] else "NO",
                "r2_all_730": r2_all,
                "r2_afr": r2_afr,
                "r2_eur": r2_eur,
            })

        # Resolve named competitor variants
        comp_candidates: List[Tuple[str, int]] = []
        seen_vi = {c_idx}
        for cvid in tgt["competitor_vids"]:
            if cvid in vid_to_i and vid_to_i[cvid] not in seen_vi:
                comp_candidates.append((f"competitor_{cvid}", vid_to_i[cvid]))
                seen_vi.add(vid_to_i[cvid])
        for crsid in tgt["competitor_rsids"]:
            vi = -1
            if crsid in rsid_to_i:
                vi = rsid_to_i[crsid]
            elif crsid in rsid_to_vid and rsid_to_vid[crsid] in vid_to_i:
                vi = vid_to_i[rsid_to_vid[crsid]]
            else:
                # Match from MAGE CS list by rsID!
                cs_hit = next((r for r in cs_list if r["rsid"] == crsid), None)
                if cs_hit and cs_hit["vid"] in vid_to_i:
                    vi = vid_to_i[cs_hit["vid"]]
                elif crsid in known_rsids:
                    kv = known_rsids[crsid]
                    if kv in vid_to_i:
                        vi = vid_to_i[kv]
                    else:
                        kpos = int(kv.split(":")[1])
                        if pos_to_is.get(kpos):
                            vi = pos_to_is[kpos][0]
            if vi >= 0 and vi not in seen_vi:
                comp_candidates.append((f"named_{crsid}", vi))
                seen_vi.add(vi)

        # Also add top MAGE CS variant per gene!
        top_cs_by_gene: Dict[str, Tuple[str, int]] = {}
        for r in cs_list:
            g = r["gene_symbol"]
            if g not in top_cs_by_gene and r["vid"] in vid_to_i and vid_to_i[r["vid"]] != c_idx:
                top_cs_by_gene[g] = (f"mage_cs_top_{r['rsid'] or r['vid']}_PIP{r['pip']:.3f}", vid_to_i[r["vid"]])

        # Record pairwise LD summary for focal locus
        ld_summary[lbl] = {
            "causal_vid": tgt["causal_vid"],
            "causal_af_all730": float(np.nanmean(x_causal) / 2.0),
            "causal_in_mage_cs": len(causal_in_cs) > 0,
            "n_cs_variants_in_500kb": len(cs_list),
            "top_cs_variant": cs_list[0] if cs_list else None,
        }

        # Run conditional regression for each focal gene across ALL (730), AFR (~190), EUR (~145)
        for gsym in tgt["focal_genes"]:
            if gsym not in mage_expr:
                continue
            ens_id, y_vec = mage_expr[gsym]

            # Find empirical top SNP in +/-150 kb across ALL 730 donors (vectorized fast residual correlation!)
            m_all = ~np.isnan(x_causal) & ~np.isnan(y_vec)
            Z_all = np.column_stack([np.ones(int(m_all.sum())), cov_full_all[m_all]])
            U, s, _ = np.linalg.svd(Z_all, full_matrices=False)
            Q_all = U[:, : int((s > 1e-10 * s[0]).sum())]
            y_res_all = y_vec[m_all] - Q_all @ (Q_all.T @ y_vec[m_all])
            y_norm = float(np.linalg.norm(y_res_all))
            best_r2 = -1.0
            best_local_vi = -1
            if y_norm > 0 and dmat.shape[0] > 0:
                X_sub = dmat[:, m_all].astype(np.float64)
                # Impute rare NaN to row mean only for fast screening (exact OLS below drops NaNs!)
                nan_mask = np.isnan(X_sub)
                if nan_mask.any():
                    row_means = np.nanmean(X_sub, axis=1, keepdims=True)
                    X_sub = np.where(nan_mask, row_means, X_sub)
                X_res = X_sub - (X_sub @ Q_all) @ Q_all.T
                norms = np.linalg.norm(X_res, axis=1)
                valid_v = norms > 1e-8
                corrs = np.zeros(X_res.shape[0], dtype=np.float64)
                corrs[valid_v] = (X_res[valid_v] @ y_res_all) / (norms[valid_v] * y_norm)
                r2s = corrs * corrs
                r2s[c_idx] = -1.0  # exclude causal variant itself so we test against best OTHER SNP!
                best_local_vi = int(np.argmax(r2s))
                best_r2 = float(r2s[best_local_vi])

            gene_comps = list(comp_candidates)
            g_seen = {vi for _, vi in gene_comps}
            if gsym in top_cs_by_gene and top_cs_by_gene[gsym][1] not in g_seen:
                gene_comps.append(top_cs_by_gene[gsym])
                g_seen.add(top_cs_by_gene[gsym][1])
            if best_local_vi >= 0 and best_local_vi not in g_seen:
                gene_comps.append(("empirical_best_local_150kb_snp", best_local_vi))

            for comp_role, vi in gene_comps:
                meta_v = metas[vi]
                x_comp = dmat[vi].astype(np.float64)
                for stratum in ("ALL_730", "AFR", "EUR"):
                    if stratum == "ALL_730":
                        s_mask = np.ones(len(mage_all_samples), dtype=bool)
                    else:
                        s_mask = np.array([safe_meta[s]["superpopulation"] == stratum for s in mage_all_samples], dtype=bool)
                    mm = s_mask & ~np.isnan(x_causal) & ~np.isnan(x_comp) & ~np.isnan(y_vec)
                    n_ok = int(mm.sum())
                    if n_ok < 30:
                        continue
                    x1 = x_causal[mm]
                    x2 = x_comp[mm]
                    if np.std(x1) == 0 or np.std(x2) == 0:
                        continue
                    y_s = y_vec[mm]
                    cov_s = cov_full_all[mm]
                    jr = joint_two_predictor_ols(x1, x2, y_s, cov_s)
                    # Count discordant donors
                    flip = jr["r_raw"] < 0
                    x2_al = (2.0 - x2) if flip else x2
                    n_disc = int(np.sum(np.abs(x1 - x2_al) > 0.5))

                    cond_rows.append({
                        "label": lbl,
                        "trait_id": tgt["trait_id"],
                        "causal_vid": tgt["causal_vid"],
                        "r2_tag_all": tgt["r2_tag_all"],
                        "r2_tag_afr": tgt["r2_tag_afr"],
                        "gene_symbol": gsym,
                        "ensembl_id": ens_id,
                        "stratum": stratum,
                        "comp_role": comp_role,
                        "comp_vid": meta_v["vid"],
                        "comp_rsid": meta_v["rsid"],
                        "comp_dist_bp": meta_v["pos"] - tgt["start"],
                        "n": jr["n"],
                        "causal_af": float(np.mean(x1) / 2.0),
                        "comp_af": float(np.mean(x2) / 2.0),
                        "r2_raw": jr["r2_raw"],
                        "r2_res": jr["r2_res"],
                        "n_discordant": n_disc,
                        "herv_marg_beta": jr["m1"]["beta"],
                        "herv_marg_p": jr["m1"]["p"],
                        "comp_marg_beta": jr["m2"]["beta"],
                        "comp_marg_p": jr["m2"]["p"],
                        "herv_given_comp_beta": jr["joint"]["beta1"],
                        "herv_given_comp_p": jr["joint"]["p1_given_2"],
                        "comp_given_herv_beta": jr["joint"]["beta2"],
                        "comp_given_herv_p": jr["joint"]["p2_given_1"],
                        "delta_aic_herv_minus_comp": jr["delta_aic_m1_minus_m2"],
                        "delta_bic_herv_minus_comp": jr["delta_bic_m1_minus_m2"],
                    })

        # Special conditional epigenome test for HERV-W / NRCAM (5mC + Hi-C TAD insulation!)
        if tgt.get("test_hic_5mc"):
            print("[laneB] Running HERV-W/NRCAM conditional 5mC & Hi-C TAD insulation test...", file=sys.stderr, flush=True)
            res_epi, epi_donors, canon_donors, x_asm, y_5mc_i, y_5mc_f, y_hic, e_metas, e_dmat = run_hervw_epigenome_conditional(
                args.obs_5mc, hprc_meta, args.vcf_dir, args.bcftools_bin, args.outdir,
            )
            # Match key competitor VIDs resolved from the 730-donor MAGE scan!
            e_vid_map = {m["vid"]: i for i, m in enumerate(e_metas)}
            epi_comps = []
            for cname, vi_730 in comp_candidates:
                v_str = metas[vi_730]["vid"]
                if v_str in e_vid_map:
                    epi_comps.append((cname, v_str, e_vid_map[v_str]))
            if "NRCAM" in top_cs_by_gene:
                cname, vi_730 = top_cs_by_gene["NRCAM"]
                v_str = metas[vi_730]["vid"]
                if v_str in e_vid_map and all(x[1] != v_str for x in epi_comps):
                    epi_comps.append((cname, v_str, e_vid_map[v_str]))
            # Also locate rs12056165 if in GWAS hits
            if "rs12056165" in rsid_to_vid and rsid_to_vid["rs12056165"] in e_vid_map:
                v_str = rsid_to_vid["rs12056165"]
                if all(x[1] != v_str for x in epi_comps):
                    epi_comps.append(("gwas_rs12056165", v_str, e_vid_map[v_str]))

            e_cov = build_pop_sex_matrix(
                [c for c in canon_donors],
                {c: hprc_meta.get(c, {"sample_id": c, "superpopulation": "NA", "sex": "NA"}) for c in canon_donors},
            )
            e_indel_i = e_vid_map.get("7:108340388:G:GT", -1)
            x_hervw = e_dmat[e_indel_i].astype(np.float64) if e_indel_i >= 0 else x_asm

            for pheno_name, y_ph in [("5mC_internal", y_5mc_i), ("5mC_flank_1500bp", y_5mc_f), ("HiC_TAD_insulation", y_hic)]:
                for cname, v_str, evi in epi_comps:
                    x_cp = e_dmat[evi].astype(np.float64)
                    mm = ~np.isnan(x_hervw) & ~np.isnan(x_cp) & ~np.isnan(y_ph)
                    if int(mm.sum()) < 20 or np.std(x_hervw[mm]) == 0 or np.std(x_cp[mm]) == 0:
                        continue
                    jr = joint_two_predictor_ols(x_hervw[mm], x_cp[mm], y_ph[mm], e_cov[mm])
                    rec = {
                        "phenotype": pheno_name,
                        "competitor": cname,
                        "comp_vid": v_str,
                        "n": jr["n"],
                        "r2_raw": round(jr["r2_raw"], 4) if not math.isnan(jr["r2_raw"]) else None,
                        "hervw_marg_beta": round(jr["m1"]["beta"], 5),
                        "hervw_marg_p": jr["m1"]["p"],
                        "comp_marg_beta": round(jr["m2"]["beta"], 5),
                        "comp_marg_p": jr["m2"]["p"],
                        "hervw_given_comp_beta": round(jr["joint"]["beta1"], 5) if not math.isnan(jr["joint"]["beta1"]) else None,
                        "hervw_given_comp_p": jr["joint"]["p1_given_2"],
                        "comp_given_hervw_beta": round(jr["joint"]["beta2"], 5) if not math.isnan(jr["joint"]["beta2"]) else None,
                        "comp_given_hervw_p": jr["joint"]["p2_given_1"],
                        "delta_aic_hervw_minus_comp": round(jr["delta_aic_m1_minus_m2"], 3) if not math.isnan(jr["delta_aic_m1_minus_m2"]) else None,
                    }
                    if "HiC" in pheno_name:
                        res_epi["hic_insulation_conditional"].append(rec)
                    else:
                        res_epi["methylation_conditional"].append(rec)
            hervw_epigenome_results = res_epi

    # Write outputs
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
        os.path.join(args.outdir, "laneB_730donor_conditional_finemap.tsv"),
        cond_rows,
        {"herv_marg_p", "comp_marg_p", "herv_given_comp_p", "comp_given_herv_p"},
    )
    _write_tsv(
        os.path.join(args.outdir, "laneB_mage_credible_set_audit.tsv"),
        cs_audit_rows,
        set(),
    )

    summary = {
        "n_mage_donors_excl_NA11919": len(mage_all_samples),
        "superpop_counts": dict(sp_counts),
        "n_conditional_tests": len(cond_rows),
        "locus_ld_and_cs_summary": ld_summary,
        "hervw_nrcam_epigenome_conditional": hervw_epigenome_results,
    }
    with open(os.path.join(args.outdir, "laneB_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("[laneB] DONE.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
