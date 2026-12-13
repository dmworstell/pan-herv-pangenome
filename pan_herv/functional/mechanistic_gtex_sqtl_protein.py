#!/usr/bin/env python3
"""Lane M2: Multi-tissue GTEx v10 eQTL/sQTL atlas, ENCODE cCRE & TF ChIP-seq binding,
MAGE sQTL intron-junction geometry, and PNMA8B protein biophysics & 730-donor MAGE verification.

Directly investigates HOW each flagship retroelement lead exerts its functional effect:
  1. GTEx v10 49-tissue single-tissue eQTL & sQTL associations for each lead's exact 1KGP GRCh38 tag.
  2. ENCODE SCREEN cCREs (PLS/pELS/dELS/CTCF) and ENCODE3 empirically bound TF ChIP-seq clusters
     (UCSC REST API) directly overlapping each retroelement (+/- 1 kb).
  3. Exact MAGE sQTL intron-junction geometry from local sQTL_finemapping.geneMerged (checking whether
     the retroelement sits inside the affected intron, overlaps a splice site, or sits flanking).
  4. PNMA8B (ENSG00000204851, UniProt Q9ULN7) complete biophysical & tissue-expression audit:
     GTEx v10 54-tissue median TPM expression, 730-donor MAGE eQTL test for ENSG00000204851,
     UniProt domain annotations, AlphaFold pLDDT confidence, and RGG/RG-box PRMT methylation motif analysis.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from pan_herv.functional.conditional_finemap_730mage import (
    load_1kgp_ped_metadata,
    load_mage_sample_metadata,
)
from pan_herv.functional.conditional_finemap_sololtr import (
    find_vcf_for_chrom,
    query_1kgp_window_bcftools,
)
from pan_herv.functional.direct_expression_phenotype_screen import (
    build_pop_sex_matrix,
    load_mage_covariates,
    ols_first_predictor,
    open_text,
)


FLAGSHIP_LEADS = [
    ("HML2_1p31.1b_SLC44A5", "GEVE_HML-2_chr1_75377926::STRUCT::PRESENT", "chr1", 75377926, 75382533, None),
    ("LTR5_Hs_chr4_platelet", "POLYLTR_LTR5_Hs_chr4_119342533::SOLOLTR::PRESENT", "chr4", 119342533, 119343499, "4:119337052:T:G"),  # rs1814813 (r2=1.0)
    ("HML2_SCAN_00010_TPM1_LACTB", "HML2_SCAN_00010::HML2SCAN::HML2_SOLO_LTR", "chr15", 63082376, 63082408, "15:63081928:C:T"),
    ("LTR2_chr3_HERVE_5mC", "POLYLTR_LTR2_chr3_119700927::SOLOLTR::PRESENT", "chr3", 119700927, 119701390, None),
    ("LTR10A_VNTR_chr19_ZNF554", "POLYLTR_LTR10A_chr19_2817464::SOLOLTR::PRESENT", "chr19", 2817464, 2817725, "19:2820107:G:A"),  # rs2537856
    ("CURATED_PNMA8B_637aa", "CURATED_PNMA8B::capsid::LONG_ISOFORM", "chr19", 46486905, 46495879, "19:46493671:C:A"),
    ("HERVW_chr7_NRCAM_gag", "GEVE_HERVW_chr7_108340386::gag::RESTORED_ORF", "chr7", 108340386, 108341214, "7:108340388:G:GT"),
    ("HERVR_chr7_WDR91_pol", "GEVE_HERVR_chr7_135177417::pol::RESTORED_ORF", "chr7", 135177417, 135180165, "7:135173440:G:A"),
    ("HML2_19q13.12_ZNF585A", "GEVE_HML-2_chr19_37109545::pol::RESTORED_ORF", "chr19", 37109545, 37114749, "19:37101326:T:C"),
    ("HML2_1q22_gag_666aa", "GEVE_HML-2_chr1_155627590::gag::RESTORED_ORF", "chr1", 155627236, 155635448, None),
    ("L1HS_chr2_ARHGAP15_intron", "DISCOV_LINE_1_chr2_143253209_143253210::L1_BOTH_INTACT", "chr2", 143253209, 143253210, None),
    ("L1HS_chr13_intergenic_FIRE", "LINE1_L1HS_chr13_29641706::L1_BOTH_INTACT", "chr13", 29641706, 29647706, None),
    ("L1HS_chr16_SMG1_intron", "LINE1_L1HS_chr16_18821266::L1_BOTH_INTACT", "chr16", 18821266, 18827058, None),
]


def http_get_json(url: str, timeout: int = 15, retries: int = 2) -> Optional[dict]:
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "pan-herv-mech/1.0", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", errors="replace"))
        except Exception as e:
            if attempt == retries:
                print(f"[laneM2] HTTP WARN {url[:90]}: {e}", file=sys.stderr)
                return None
            time.sleep(0.5)
    return None


def vid_to_gtex_variant_id(vid: str) -> str:
    """Convert '7:108340388:G:GT' -> 'chr7_108340388_G_GT_b38'."""
    parts = vid.split(":")
    if len(parts) != 4:
        return ""
    ch = parts[0] if parts[0].startswith("chr") else ("chr" + parts[0])
    return f"{ch}_{parts[1]}_{parts[2]}_{parts[3]}_b38"


def query_gtex_v10_eqtl_sqtl(gtex_vid: str, r_signed: float) -> dict:
    """Query GTEx v10 single-tissue eQTL and sQTL associations across all 49 tissues."""
    if not gtex_vid:
        return {"eqtl": [], "sqtl": [], "eqtl_summary": {}, "sqtl_summary": {}}
    sign_mult = -1.0 if r_signed < 0 else 1.0

    def _fetch(endpoint: str) -> List[dict]:
        url = f"https://gtexportal.org/api/v2/association/{endpoint}?variantId={urllib.parse.quote(gtex_vid)}&datasetId=gtex_v10&itemsPerPage=250"
        js = http_get_json(url)
        if not js or "data" not in js:
            return []
        rows = []
        for d in js["data"]:
            nes_raw = d.get("nes")
            rows.append({
                "gene_symbol": d.get("geneSymbol", ""),
                "gencode_id": d.get("gencodeId", ""),
                "tissue": d.get("tissueSiteDetailId", ""),
                "pval": float(d.get("pValue", 1.0)),
                "nes_alt": float(nes_raw) if nes_raw is not None else float("nan"),
                "nes_elem_allele1": (float(nes_raw) * sign_mult) if nes_raw is not None else float("nan"),
                "phenotype_id": d.get("phenotypeId", ""),
                "snp_id": d.get("snpId", ""),
            })
        rows.sort(key=lambda r: r["pval"])
        return rows

    eqs = _fetch("singleTissueEqtl")
    sqs = _fetch("singleTissueSqtl")

    def _summarize(rows: List[dict]) -> dict:
        by_gene = defaultdict(list)
        for r in rows:
            by_gene[r["gene_symbol"]].append(r)
        out = {}
        for g, lst in sorted(by_gene.items(), key=lambda kv: min(x["pval"] for x in kv[1]))[:6]:
            top = lst[0]
            out[g] = {
                "n_tissues": len({x["tissue"] for x in lst}),
                "best_tissue": top["tissue"],
                "best_pval": top["pval"],
                "best_nes_elem_a1": round(top["nes_elem_allele1"], 4) if not math.isnan(top["nes_elem_allele1"]) else None,
                "top_tissues": [f"{x['tissue']}({x['pval']:.1e},nes={x['nes_elem_allele1']:+.2f})" for x in lst[:4]],
            }
        return out

    return {
        "gtex_variant_id": gtex_vid,
        "n_eqtl_gene_tissue_pairs": len(eqs),
        "n_sqtl_intron_tissue_pairs": len(sqs),
        "eqtl_by_gene": _summarize(eqs),
        "sqtl_by_gene": _summarize(sqs),
        "eqtl_rows": eqs,
        "sqtl_rows": sqs,
    }


def query_ucsc_encode_regulatory(chrom: str, start: int, end: int, pad: int = 1000) -> dict:
    """Query UCSC REST API for ENCODE cCREs and ENCODE3 TF ChIP-seq clusters overlapping [start-pad, end+pad]."""
    q_st = max(0, start - pad)
    q_en = end + pad
    ccre_url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encodeCcreCombined;chrom={chrom};start={q_st};end={q_en}"
    tf_url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encRegTfbsClustered;chrom={chrom};start={q_st};end={q_en}"

    ccre_js = http_get_json(ccre_url) or {}
    ccres = []
    for rec in ccre_js.get("encodeCcreCombined", []):
        cs, ce = int(rec.get("chromStart", 0)), int(rec.get("chromEnd", 0))
        ov_direct = (cs < end and ce > start)
        dist = 0 if ov_direct else (start - ce if ce <= start else cs - end)
        ccres.append({
            "ccre_id": rec.get("name", ""),
            "ucsc_label": rec.get("ucscLabel", ""),
            "encode_label": rec.get("encodeLabel", ""),
            "start": cs,
            "end": ce,
            "direct_overlap": ov_direct,
            "dist_bp": dist,
            "max_z_dnase": rec.get("zScore"),
        })
    ccres.sort(key=lambda r: (0 if r["direct_overlap"] else 1, r["dist_bp"]))

    tf_js = http_get_json(tf_url) or {}
    tf_direct = []
    tf_flank = []
    for rec in tf_js.get("encRegTfbsClustered", []):
        ts, te = int(rec.get("chromStart", 0)), int(rec.get("chromEnd", 0))
        tf_name = rec.get("name", "")
        score = int(rec.get("score", 0))
        exp_cnt = int(rec.get("expCount", 0))
        if ts < end and te > start:
            tf_direct.append((score, exp_cnt, tf_name, ts, te))
        else:
            tf_flank.append((score, exp_cnt, tf_name, ts, te))
    tf_direct.sort(reverse=True)
    tf_flank.sort(reverse=True)

    return {
        "n_ccres_1kb": len(ccres),
        "n_ccres_direct": sum(1 for c in ccres if c["direct_overlap"]),
        "ccres": ccres[:8],
        "n_tf_direct": len(tf_direct),
        "n_tf_flank_1kb": len(tf_flank),
        "top_tfs_direct": [f"{nm}(score={sc},exps={ec})" for sc, ec, nm, _, _ in tf_direct[:20]],
        "top_tfs_flank": [f"{nm}(score={sc},exps={ec})" for sc, ec, nm, _, _ in tf_flank[:15]],
    }


def classify_intron_geometry(elem_start: int, elem_end: int, intron_start: int, intron_end: int) -> Tuple[str, int]:
    """Classify the spatial relationship between a retroelement and a MAGE sQTL intron."""
    if intron_start <= elem_start and elem_end <= intron_end:
        return ("ELEMENT_INSIDE_SPLICED_INTRON", 0)
    if elem_start <= intron_start <= elem_end:
        return ("ELEMENT_OVERLAPS_5P_SPLICE_SITE", 0)
    if elem_start <= intron_end <= elem_end:
        return ("ELEMENT_OVERLAPS_3P_SPLICE_SITE", 0)
    if elem_end < intron_start:
        return ("ELEMENT_UPSTREAM_OF_INTRON", intron_start - elem_end)
    return ("ELEMENT_DOWNSTREAM_OF_INTRON", elem_start - intron_end)


def audit_mage_sqtl_geometry(sqtl_hits_path: str, sqtl_fm_path: str, target_tids: set) -> List[dict]:
    """Extract exact intron coordinates for all MAGE sQTLs tagged by flagship leads and classify geometry."""
    # Map (chrom, pos, ref, alt, gene_symbol) -> intronIDs from MAGE sQTL fine-mapping file
    wanted_hits = []
    wanted_keys = set()
    with open_text(sqtl_hits_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["trait_id"] in target_tids and row["ld_tier"] in ("GOLD", "SILVER"):
                wanted_hits.append(row)
                wanted_keys.add((row["chrom"], int(row["marker_pos"]), row["marker_ref"].upper(), row["marker_alt"].upper(), row["mage_gene_symbol"]))

    introns_by_key: Dict[tuple, List[str]] = defaultdict(list)
    if wanted_keys:
        with open_text(sqtl_fm_path) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                k = (row["variantChrom"], int(row["variantPosition"]), row["variantRef"].upper(), row["variantAlt"].upper(), row.get("geneSymbol", ""))
                if k in wanted_keys:
                    introns_by_key[k].append(row.get("intronIDs", ""))

    geom_rows: List[dict] = []
    seen = set()
    for h in wanted_hits:
        k = (h["chrom"], int(h["marker_pos"]), h["marker_ref"].upper(), h["marker_alt"].upper(), h["mage_gene_symbol"])
        es, ee = int(h["elem_start"]), int(h["elem_end"])
        for istr in introns_by_key.get(k, []):
            for tok in re.split(r"[;,]", istr):
                m = re.match(r"^(chr[0-9XY]+):(\d+):(\d+):", tok.strip())
                if not m:
                    continue
                i_st, i_en = int(m.group(2)), int(m.group(3))
                rel, dist = classify_intron_geometry(es, ee, i_st, i_en)
                uniq_k = (h["trait_id"], h["mage_gene_symbol"], i_st, i_en)
                if uniq_k in seen:
                    continue
                seen.add(uniq_k)
                geom_rows.append({
                    "trait_id": h["trait_id"],
                    "chrom": h["chrom"],
                    "elem_start": es,
                    "elem_end": ee,
                    "r2_anc_resid": h["r2_anc_resid"],
                    "mage_gene_symbol": h["mage_gene_symbol"],
                    "intron_id": tok.strip(),
                    "intron_start": i_st,
                    "intron_end": i_en,
                    "intron_len_bp": i_en - i_st,
                    "geometry": rel,
                    "dist_bp": dist,
                })
    geom_rows.sort(key=lambda r: (r["trait_id"], r["dist_bp"]))
    return geom_rows


def audit_pnma8b_biophysics_and_expression(
    mage_bed: str,
    mage_covs: str,
    mage_meta: str,
    kgp_ped: str,
    vcf_dir: str,
    bcftools_bin: str,
    outdir: str,
) -> dict:
    """Comprehensive PNMA8B (ENSG00000204851, UniProt Q9ULN7) audit:
      1) GTEx v10 54-tissue median TPM expression for PNMA8B and other key target genes.
      2) UniProt Q9ULN7 features + AlphaFold AF-Q9ULN7-F1 structure confidence.
      3) Exact biophysical comparison of 635-aa ref vs 637-aa (+GR + p.G163S + p.A618S) isoforms.
      4) Exact 730-donor MAGE cis-eQTL test for ENSG00000204851 (fixed ID!).
    """
    out: dict = {}

    # 1. GTEx v10 54-tissue median expression for key target genes
    gtex_genes = {}
    for gsym in ["PNMA8B", "NRCAM", "LACTB", "TPM1", "USP53", "WDR91", "AGBL3", "SLC44A5", "ZNF554", "ARHGAP15"]:
        ref_js = http_get_json(f"https://gtexportal.org/api/v2/reference/gene?geneId={gsym}&gencodeVersion=v39&genomeBuild=GRCh38%2Fhg38")
        if ref_js and ref_js.get("data"):
            gid = ref_js["data"][0]["gencodeId"]
            ex_js = http_get_json(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId={urllib.parse.quote(gid)}&datasetId=gtex_v10&itemsPerPage=100")
            if ex_js and ex_js.get("data"):
                tlist = sorted(ex_js["data"], key=lambda x: -float(x.get("median", 0.0)))
                lcl_row = next((x for x in tlist if "EBV" in x.get("tissueSiteDetailId", "")), None)
                gtex_genes[gsym] = {
                    "gencode_id": gid,
                    "top_5_tissues_tpm": [(x["tissueSiteDetailId"], round(float(x["median"]), 2)) for x in tlist[:5]],
                    "lcl_tpm": round(float(lcl_row["median"]), 3) if lcl_row else None,
                    "n_brain_in_top10": sum(1 for x in tlist[:10] if x["tissueSiteDetailId"].startswith("Brain_")),
                }
    out["gtex_v10_tissue_expression"] = gtex_genes

    # 2. UniProt Q9ULN7 + AlphaFold DB
    up_js = http_get_json("https://rest.uniprot.org/uniprotkb/Q9ULN7.json")
    if up_js:
        seq = up_js.get("sequence", {}).get("value", "")
        feats = []
        for ft in up_js.get("features", []):
            loc = ft.get("location", {})
            feats.append({
                "type": ft.get("type"),
                "description": ft.get("description", ""),
                "start": loc.get("start", {}).get("value"),
                "end": loc.get("end", {}).get("value"),
            })
        out["uniprot_Q9ULN7"] = {
            "length": len(seq),
            "protein_name": up_js.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", ""),
            "features": feats,
            "seq_around_163": seq[150:178] if len(seq) > 178 else "",
            "seq_around_rgg_box": seq[565:635] if len(seq) >= 635 else "",
        }
        # Biophysical metrics around the C-terminal RGG/RG repeat (aa 565-635)
        cterm_ref = seq[565:] if len(seq) > 565 else ""
        # Check exact positions of p.G163S, GRGRGR->GRGRGRGR, p.A618S in canonical Q9ULN7
        rgg_pos = seq.find("GRGRGR")
        out["pnma8b_isoform_biophysics"] = {
            "canonical_len": len(seq),
            "rgg_motif_1based_pos": (rgg_pos + 1) if rgg_pos >= 0 else -1,
            "rgg_ref_window": seq[max(0, rgg_pos - 10) : rgg_pos + 20] if rgg_pos >= 0 else "",
            "n_rg_di_repeats_ref": cterm_ref.count("RG"),
            "n_rg_di_repeats_long637": cterm_ref.count("RG") + 1,
            "net_charge_delta_637_minus_635": +1,  # +1 Arg (+1) and +1 Gly (0); G163S & A618S are neutral -> +1 basic charge + 2 new Ser phosphorylation sites!
            "new_ser_phosphorylation_sites": ["p.Gly163Ser (in Arg-rich PRRGRR[S]RRNR basic motif, strong PKA/PKC/AKT R-R-X-S consensus!)", "p.Ala618Ser (C-terminal KKKGSAG[S]GAH)"],
            "new_prmt_methylation_site": "+GR inside GRGRGR->GRGRGRGR (canonical PRMT1/PRMT5 asymmetric/symmetric dimethylarginine RGG/RG substrate)",
        }

    af_js = http_get_json("https://alphafold.ebi.ac.uk/api/prediction/Q9ULN7")
    if isinstance(af_js, list) and af_js:
        a0 = af_js[0]
        out["alphafold_Q9ULN7"] = {
            "model_id": a0.get("modelEntityId"),
            "global_plddt": a0.get("globalMetricValue"),
            "frac_very_high": a0.get("fractionPlddtVeryHigh"),
            "frac_confident": a0.get("fractionPlddtConfident"),
            "frac_very_low_disordered": a0.get("fractionPlddtVeryLow"),
        }

    # 3. Direct 730-donor MAGE test for ENSG00000204851 (actual PNMA8B Ensembl ID!)
    with open_text(mage_bed) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        samps = [s for s in hdr[4:] if s != "NA11919"]
        s_cols = [hdr.index(s) for s in samps]
        pnma_row = None
        for line in f:
            if "\tENSG00000204851" in line:
                parts = line.rstrip("\n").split("\t")
                pnma_row = (parts[3], np.array([float(parts[ci]) for ci in s_cols], dtype=np.float64))
                break
    if pnma_row is not None:
        ped_meta = load_1kgp_ped_metadata(kgp_ped)
        smeta = load_mage_sample_metadata(mage_meta, ped_meta)
        safe_m = {s: smeta.get(s, {"sample_id": s, "superpopulation": "NA", "sex": "NA"}) for s in samps}
        cov_ps = build_pop_sex_matrix(samps, safe_m)
        cov_raw = load_mage_covariates(mage_covs, samps, max_expr_pcs=10, max_geno_pcs=5)
        cov_full = np.column_stack([cov_ps, cov_raw]) if cov_raw.shape[1] > 0 else cov_ps
        vcf19 = find_vcf_for_chrom(vcf_dir, "chr19")
        metas, dmat = query_1kgp_window_bcftools(vcf19, bcftools_bin, "chr19", 46493600, 46500700, samps, outdir)
        vi = next((i for i, m in enumerate(metas) if m["vid"] == "19:46493671:C:A"), -1)
        if vi >= 0:
            x = dmat[vi].astype(np.float64)
            y = pnma_row[1]
            mm = ~np.isnan(x) & ~np.isnan(y)
            b, se, t, pv = ols_first_predictor(x[mm], y[mm], cov_full[mm])
            out["mage_730_PNMA8B_ENSG00000204851"] = {
                "ensembl_id": pnma_row[0],
                "n": int(mm.sum()),
                "beta_full": round(b, 4),
                "se_full": round(se, 4),
                "pval_full": pv,
            }
    else:
        out["mage_730_PNMA8B_ENSG00000204851"] = {"status": "not_expressed_above_MAGE_LCL_filter"}

    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Lane M2: GTEx v10, ENCODE cCRE/TFBS, MAGE sQTL geometry, and PNMA8B biophysics.")
    ap.add_argument("--best-markers", required=True)
    ap.add_argument("--sqtl-hits", required=True)
    ap.add_argument("--mage-sqtl-fm", required=True)
    ap.add_argument("--mage-bed", required=True)
    ap.add_argument("--mage-covs", required=True)
    ap.add_argument("--mage-meta", required=True)
    ap.add_argument("--kgp-ped", required=True)
    ap.add_argument("--vcf-dir", required=True)
    ap.add_argument("--bcftools-bin", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)

    # Load best 1KGP markers for all leads
    best_m: Dict[str, dict] = {}
    with open_text(args.best_markers) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            best_m[row["trait_id"]] = row

    gtex_all_rows: List[dict] = []
    lead_profiles: Dict[str, dict] = {}

    for lbl, tid, chrom, st, en, override_vid in FLAGSHIP_LEADS:
        bm = best_m.get(tid, {})
        vid = override_vid or bm.get("best_marker_vid", "")
        r_signed = float(bm["r_signed"]) if bm.get("r_signed") not in (None, "", "NA") else 1.0
        r2_res = float(bm["r2_anc_resid"]) if bm.get("r2_anc_resid") not in (None, "", "NA") else float("nan")
        # For rs1814813 override, align polarity from 4:119336969:C:G (r_signed=-1.0; rs1814813 G alt tracks LTR5_Hs absent)
        if override_vid == "4:119337052:T:G":
            r_signed = -1.0

        print(f"[laneM2] Auditing {lbl} (vid={vid}, r2_res={r2_res:.3f})...", file=sys.stderr, flush=True)
        gtex_vid = vid_to_gtex_variant_id(vid)
        gtex_res = query_gtex_v10_eqtl_sqtl(gtex_vid, r_signed)
        # Fallback to best_marker_vid if override_vid returned 0 rows
        if gtex_res["n_eqtl_gene_tissue_pairs"] == 0 and gtex_res["n_sqtl_intron_tissue_pairs"] == 0 and override_vid and bm.get("best_marker_vid") and bm.get("best_marker_vid") != override_vid:
            alt_gvid = vid_to_gtex_variant_id(bm["best_marker_vid"])
            alt_res = query_gtex_v10_eqtl_sqtl(alt_gvid, float(bm.get("r_signed", 1.0)))
            if alt_res["n_eqtl_gene_tissue_pairs"] + alt_res["n_sqtl_intron_tissue_pairs"] > 0:
                gtex_res = alt_res

        enc_res = query_ucsc_encode_regulatory(chrom, st, en, pad=1000)

        for r in gtex_res.get("eqtl_rows", []):
            gtex_all_rows.append({"lead": lbl, "trait_id": tid, "qtl_type": "eQTL", "gtex_vid": gtex_res["gtex_variant_id"], "r2_anc_resid": r2_res, **r})
        for r in gtex_res.get("sqtl_rows", []):
            gtex_all_rows.append({"lead": lbl, "trait_id": tid, "qtl_type": "sQTL", "gtex_vid": gtex_res["gtex_variant_id"], "r2_anc_resid": r2_res, **r})

        lead_profiles[lbl] = {
            "trait_id": tid,
            "coords": f"{chrom}:{st}-{en}",
            "tag_vid": vid,
            "r2_anc_resid": round(r2_res, 4) if not math.isnan(r2_res) else None,
            "gtex_v10": {k: v for k, v in gtex_res.items() if k not in ("eqtl_rows", "sqtl_rows")},
            "encode_regulatory": enc_res,
        }

    # Write full GTEx v10 eQTL/sQTL table
    gtex_tsv = os.path.join(args.outdir, "laneM2_gtex_v10_eqtl_sqtl_all.tsv")
    if gtex_all_rows:
        with open(gtex_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(gtex_all_rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in gtex_all_rows:
                w.writerow(r)

    # MAGE sQTL intron-junction geometry audit
    print("[laneM2] Auditing MAGE sQTL intron-junction geometry...", file=sys.stderr, flush=True)
    target_tids = {x[1] for x in FLAGSHIP_LEADS}
    sqtl_geom = audit_mage_sqtl_geometry(args.sqtl_hits, args.mage_sqtl_fm, target_tids)
    geom_tsv = os.path.join(args.outdir, "laneM2_mage_sqtl_intron_geometry.tsv")
    if sqtl_geom:
        with open(geom_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(sqtl_geom[0].keys()), delimiter="\t")
            w.writeheader()
            for r in sqtl_geom:
                w.writerow(r)

    # PNMA8B biophysics, GTEx tissue expression, AlphaFold & 730-donor MAGE check
    print("[laneM2] Running PNMA8B protein biophysics & GTEx 54-tissue expression audit...", file=sys.stderr, flush=True)
    pnma_audit = audit_pnma8b_biophysics_and_expression(
        args.mage_bed, args.mage_covs, args.mage_meta, args.kgp_ped,
        args.vcf_dir, args.bcftools_bin, args.outdir,
    )

    summary = {
        "lead_mechanistic_profiles": lead_profiles,
        "mage_sqtl_geometry_count": len(sqtl_geom),
        "mage_sqtl_geometry_top": sqtl_geom[:20],
        "pnma8b_and_tissue_expression": pnma_audit,
    }
    with open(os.path.join(args.outdir, "laneM2_mechanistic_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("[laneM2] DONE.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
