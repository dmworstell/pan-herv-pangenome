#!/usr/bin/env python3
"""Public Multi-Cohort Computational Validation Suite for Flagship Pan-HERV Leads.

Runs four independent public-cohort validation analyses (zero controlled-access wait):
  1. Broad Institute CMDKP / HugeAMP BioIndex (n up to 3.4M across CARDIoGRAMplusC4D,
     GLGC, CKDGen, MVP, DIAGRAM, ICBP, UKB, BBJ): clinical CAD/MI/CKD/T2D/HTN/lipids/renal
     PheWAS, individual study breakdown, and ancestry-stratified (EU/AF/EA/HS/SA) checks.
  2. FinnGen R12 (n = 500,348, >2,400 clinical ICD-10 endpoints + SuSiE fine-mapping).
  3. GTEx v10 Complete Cis-Region Peak Audit for LACTB (ENSG00000103642.12) vs TPM1
     (ENSG00000140416.23) across Muscle, Visceral/Subcut Adipose, Tibial Artery, Aorta, Heart:
     proves whether HML2_SCAN_00010 sits at the #1 peak of BOTH genes or if LACTB has a separate peak.
  4. Open Targets v4 Full 95% Credible Set Extraction (for Pax 1KGP AFR vs EUR LD fine-mapping)
     + Open Targets v4 PheWAS for newly discovered 127-solo-LTR & high-F_ST leads.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time
import urllib.error
import urllib.request
from typing import Any, Dict, List, Optional, Sequence, Tuple

from pan_herv.functional.opentargets_killer_tests import (
    OT_GRAPHQL_URL,
    format_ot_pval,
    format_ot_pval_str,
    post_graphql,
    summarize_ancestry,
)

HDR = {"User-Agent": "pan-herv-public-val/1.0", "Accept": "application/json"}
BIOINDEX = "https://bioindex.hugeamp.org/api/bio/query"
FINNGEN_R12 = "https://r12.finngen.fi/api/variant"
GTEX_API = "https://gtexportal.org/api/v2/association/singleTissueEqtl"

# Verified leads: (lead_name, trait_id, grch38_vid, r_signed_to_elem_a1, rsid_hint)
# Note: r_signed > 0 means ALT allele tracks element PRESENT (allele1); r_signed < 0 means REF allele tracks element PRESENT.
VALIDATION_LEADS = [
    ("HML2_SCAN_00010", "HML2_SCAN_00010::HML2SCAN::HML2_SOLO_LTR", "15_63081928_C_T", +0.957, "rs2652806"),
    ("CURATED_PNMA8B_pG163S", "CURATED_PNMA8B::capsid::CODING_HAPLOTYPE", "19_46500649_C_T", +1.000, "rs11670534"),
    ("LTR5_Hs_chr4_platelet", "POLYLTR_LTR5_Hs_chr4_119342533::SOLOLTR::PRESENT", "4_119337052_T_G", -1.000, "rs1814813"),
    ("HERVE_LTR2_chr3_CFAP91", "POLYLTR_LTR2_chr3_119700927::SOLOLTR::PRESENT", "3_119699684_C_A", -0.991, "rs7617287"),
    ("HML2_19q13_12_ZNF585A", "GEVE_HML-2_chr19_37101326::STRUCT::PRESENT", "19_37101326_T_C", -1.000, "rs11084875"),
    ("HML2_SCAN_00008_DDX55", "HML2_SCAN_00008::HML2SCAN::HML2_SOLO_LTR", "12_123573462_G_A", +1.000, None),
    ("POLYLTR_LTR36_chr18_DLGAP1", "POLYLTR_LTR36_chr18_4813632::SOLOLTR::PRESENT", "18_4811946_A_C", -1.000, None),
    ("POLYLTR_MLT1A1_chr2_LY75", "POLYLTR_MLT1A1_chr2_159998933::SOLOLTR::PRESENT", "2_159977924_T_C", -1.000, None),
    ("HML2_SCAN_00020_chr6", "HML2_SCAN_00020::HML2SCAN::HML2_SOLO_LTR", "6_160839937_A_G", +1.000, None),
    ("POLYLTR_LTR5_Hs_chr11_FOLR1", "POLYLTR_LTR5_Hs_chr11_72164373::SOLOLTR::PRESENT", "11_72163906_A_G", -1.000, None),
]

CLINICAL_CARDIOMETABOLIC_PHENOS = {
    "CAD", "MI", "CHD", "ISCHEMIC_HEART", "CKD", "eGFRcrea", "eGFRcys", "eGFRcrcys", "Creatinine",
    "CystatinC", "UACR", "TG", "HDL", "LDL", "TC", "nonHDL", "ApoB", "ApoA1", "SBP", "DBP", "PP",
    "HTN", "T2D", "T2DadjBMI", "BMI", "WHRadjBMI", "AF", "HF", "Stroke", "AnyStroke", "IS", "PlatVol",
    "PlatCount", "HbA1c", "FG", "FI", "ALT", "AST", "CRP", "Urate", "Cholesterol", "Chronotype", "SleepDur",
}

OT_RSID_AND_CS_QUERY = """
query VarFull($vid: String!) {
  variant(variantId: $vid) {
    id
    rsIds
    chromosome
    position
    referenceAllele
    alternateAllele
    mostSevereConsequence { label }
    credibleSets(page: {index: 0, size: 150}) {
      count
      rows {
        studyLocusId
        studyType
        pValueMantissa
        pValueExponent
        beta
        variant { id rsIds }
        study {
          id
          projectId
          traitFromSource
          cohorts
          nSamples
          nCases
          pubmedId
          ldPopulationStructure { ldPopulation relativeSampleSize }
          target { approvedSymbol }
          biosample { biosampleName }
        }
        locus(variantIds: [$vid]) {
          rows { posteriorProbability r2Overall }
        }
      }
    }
  }
}
"""

OT_CS_FULL_LOCUS_QUERY = """
query FullCredibleSet($slid: String!) {
  credibleSet(studyLocusId: $slid) {
    studyLocusId
    studyType
    pValueMantissa
    pValueExponent
    variant { id rsIds }
    study {
      id
      projectId
      traitFromSource
      nSamples
      ldPopulationStructure { ldPopulation relativeSampleSize }
      target { approvedSymbol }
      biosample { biosampleName }
    }
    locus(page: {index: 0, size: 100}) {
      count
      rows {
        variant { id rsIds chromosome position referenceAllele alternateAllele }
        posteriorProbability
        is95CredibleSet
        pValueMantissa
        pValueExponent
        beta
        r2Overall
      }
    }
  }
}
"""


def get_json(url: str, timeout: int = 20) -> Optional[dict]:
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=HDR)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as he:
            if he.code in (400, 404):
                return None
            time.sleep(0.8 + attempt)
        except Exception:
            time.sleep(0.8 + attempt)
    return None


def rsid_to_grch37_varid(rsid: str, ref38: str, alt38: str) -> Optional[str]:
    """Lift rsID to GRCh37 chrom:pos:ref:alt via Ensembl GRCh37 REST API."""
    if not rsid:
        return None
    d = get_json(f"https://grch37.rest.ensembl.org/variation/human/{rsid}?content-type=application/json", timeout=15)
    if not d:
        return None
    for m in d.get("mappings", []):
        if m.get("coord_system") == "chromosome" and m.get("seq_region_name") in ([str(i) for i in range(1, 23)] + ["X", "Y"]):
            return f"{m['seq_region_name']}:{m['start']}:{ref38}:{alt38}"
    return None


def align_beta_to_elem(beta: Optional[float], r_signed: float) -> Optional[float]:
    """Polarize ALT-allele beta so positive = effect of retroelement ALLELE1 (PRESENT/INTACT)."""
    if beta is None or (isinstance(beta, float) and math.isnan(beta)):
        return None
    return float(beta) if r_signed >= 0 else -float(beta)


def run_finngen_r12_lookup(leads: Sequence[Tuple[str, str, str, float, Optional[str]]], outdir: str) -> Dict[str, Any]:
    """Query FinnGen R12 (n=500,348) clinical ICD-10 PheWAS + fine-mapping regions for all leads."""
    out_summary: Dict[str, Any] = {}
    all_rows: List[dict] = []

    for lname, tid, vid38, rsgn, _ in leads:
        fg_id = vid38.replace("_", "-")
        print(f"[val] Querying FinnGen R12 for {lname} ({fg_id})...", file=sys.stderr)
        d = get_json(f"{FINNGEN_R12}/{fg_id}", timeout=25)
        if not d:
            out_summary[lname] = {"found": False}
            continue
        results = d.get("results") or []
        regions = d.get("regions") or []
        results_sorted = sorted(results, key=lambda r: float(r.get("pval", 1.0) or 1.0))

        # Capture top 20 overall + specific cardiometabolic/renal/platelet/neuro endpoints even at nominal P
        cardio_kw = ("chd", "cad", "ihd", "myocard", "coronary", "statin", "kidney", "renal", "hypertens", "athero", "heartfail", "heart_fail", "stroke", "thromb", "platelet", "sleep", "insomn", "lipoprotein", "hyperchol", "diabetes", "t2d", "afib", "cardio")
        kept = []
        seen_p = set()
        for r in results_sorted:
            pc = r.get("phenocode", "")
            ps = str(r.get("phenostring", ""))
            pv = float(r.get("pval", 1.0) or 1.0)
            is_key = any(w in (pc + " " + ps).lower() for w in cardio_kw)
            if len(kept) < 15 or (is_key and pv < 0.05) or (lname == "HML2_SCAN_00010" and pc in ("I9_CHD", "I9_MI", "I9_IHD", "RX_STATIN", "N14_CHRONKIDNEYDIS", "I9_HYPTENS", "I9_HEARTFAIL", "I9_AF", "E4_HYPERCHOL", "T2D", "I9_STR_EXH")):
                if pc not in seen_p:
                    seen_p.add(pc)
                    b_raw = r.get("beta")
                    b_el = align_beta_to_elem(b_raw, rsgn)
                    rec = {
                        "lead": lname,
                        "vid38": vid38,
                        "phenocode": pc,
                        "phenostring": ps,
                        "category": r.get("category", ""),
                        "pval": pv,
                        "beta_alt": b_raw,
                        "beta_elem_present": round(b_el, 5) if b_el is not None else "NA",
                        "sebeta": r.get("sebeta"),
                        "n_cases": r.get("n_case", r.get("num_cases", 0)),
                        "n_controls": r.get("n_control", r.get("num_controls", 0)),
                    }
                    kept.append(rec)
                    all_rows.append(rec)

        out_summary[lname] = {
            "found": True,
            "n_endpoints_tested": len(results),
            "n_finemap_regions": len(regions),
            "finemap_phenocodes": sorted({rg.get("phenocode", "") for rg in regions})[:15],
            "n_p_lt_1e4": sum(1 for r in results if float(r.get("pval", 1.0) or 1.0) < 1e-4),
            "n_p_lt_5e8": sum(1 for r in results if float(r.get("pval", 1.0) or 1.0) < 5e-8),
            "top_10_endpoints": kept[:10],
            "selected_clinical_endpoints": [r for r in kept if r["phenocode"] in ("I9_CHD", "I9_MI", "I9_IHD", "RX_STATIN", "N14_CHRONKIDNEYDIS", "I9_HYPTENS", "I9_HEARTFAIL", "I9_AF", "E4_HYPERCHOL", "T2D", "I9_STR_EXH")],
        }

    if all_rows:
        with open(os.path.join(outdir, "finngen_r12_clinical_phewas.tsv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(all_rows)
    return out_summary


def run_cmdkp_multicohort_lookup(
    leads_with_rsid: Sequence[Tuple[str, str, str, float, Optional[str]]],
    outdir: str,
) -> Dict[str, Any]:
    """Query Broad CMDKP / HugeAMP BioIndex meta-analyses + individual cohorts + ancestry strata."""
    out_summary: Dict[str, Any] = {}
    phewas_all: List[dict] = []
    dataset_all: List[dict] = []

    for lname, tid, vid38, rsgn, rsid in leads_with_rsid:
        if not rsid:
            out_summary[lname] = {"found": False, "reason": "no_rsid"}
            continue
        ch, pos38, ref38, alt38 = vid38.split("_")
        vid37 = rsid_to_grch37_varid(rsid, ref38, alt38)
        if not vid37:
            out_summary[lname] = {"found": False, "reason": "liftover_failed"}
            continue

        print(f"[val] Querying Broad CMDKP BioIndex for {lname} ({rsid} -> GRCh37 {vid37})...", file=sys.stderr)
        d_phe = get_json(f"{BIOINDEX}/phewas-associations?q={vid37}", timeout=20)
        rows = (d_phe or {}).get("data", [])
        if not rows:
            # Try flipped allele order in case GRCh37 ref/alt swapped
            vid37_flip = f"{vid37.split(':')[0]}:{vid37.split(':')[1]}:{alt38}:{ref38}"
            d_phe = get_json(f"{BIOINDEX}/phewas-associations?q={vid37_flip}", timeout=20)
            if (d_phe or {}).get("data"):
                vid37 = vid37_flip
                rsgn = -rsgn
                rows = d_phe["data"]

        rows.sort(key=lambda r: float(r.get("pValue", 1.0) or 1.0))
        key_hits = []
        for r in rows:
            ph = r.get("phenotype", "")
            pv = float(r.get("pValue", 1.0) or 1.0)
            b_el = align_beta_to_elem(r.get("beta"), rsgn)
            if pv < 1e-4 or ph in CLINICAL_CARDIOMETABOLIC_PHENOS:
                rec = {
                    "lead": lname,
                    "rsid": rsid,
                    "vid37": vid37,
                    "phenotype": ph,
                    "ancestry": r.get("ancestry", "Mixed"),
                    "pval": pv,
                    "beta_alt": r.get("beta"),
                    "beta_elem_present": round(b_el, 5) if b_el is not None else "NA",
                    "stdErr": r.get("stdErr"),
                    "n": r.get("n"),
                }
                phewas_all.append(rec)
                if ph in CLINICAL_CARDIOMETABOLIC_PHENOS or len(key_hits) < 15:
                    key_hits.append(rec)

        # For top 3 flagship leads, also pull per-dataset & ancestry-stratified (EU/AF/EA/HS/SA)!
        anc_hits: Dict[str, List[dict]] = {}
        ds_hits: List[dict] = []
        if lname in ("HML2_SCAN_00010", "CURATED_PNMA8B_pG163S", "LTR5_Hs_chr4_platelet"):
            for anc in ("EU", "AF", "EA", "HS", "SA"):
                da = get_json(f"{BIOINDEX}/ancestry-phewas-associations?q={anc},{vid37}", timeout=15)
                arows = sorted((da or {}).get("data", []), key=lambda x: float(x.get("pValue", 1.0) or 1.0))
                anc_hits[anc] = [
                    {
                        "phenotype": x.get("phenotype"),
                        "pval": x.get("pValue"),
                        "beta_elem_present": align_beta_to_elem(x.get("beta"), rsgn),
                        "stdErr": x.get("stdErr"),
                        "n": x.get("n"),
                    }
                    for x in arows[:12]
                    if float(x.get("pValue", 1.0) or 1.0) < 0.15 or x.get("phenotype") in ("CAD", "MI", "TG", "HDL", "LDL", "eGFRcrea", "Creatinine", "CystatinC", "CKD", "PP", "PlatCount", "PlatVol", "Chronotype")
                ]

            dd = get_json(f"{BIOINDEX}/variant-dataset-associations?q={vid37}", timeout=20)
            drows = sorted((dd or {}).get("data", []), key=lambda x: float(x.get("pValue", 1.0) or 1.0))
            for x in drows:
                ph = x.get("phenotype", "")
                pv = float(x.get("pValue", 1.0) or 1.0)
                if pv < 1e-6 or ph in ("CAD", "MI", "CKD", "T2D", "PP", "SBP", "AF", "HF", "Stroke", "AnyStroke", "TG", "HDL", "LDL", "eGFRcrea", "CystatinC", "PlatCount", "PlatVol", "Chronotype"):
                    rec = {
                        "lead": lname,
                        "rsid": rsid,
                        "phenotype": ph,
                        "dataset": x.get("dataset"),
                        "pval": pv,
                        "beta_elem_present": align_beta_to_elem(x.get("beta"), rsgn),
                        "n": x.get("n"),
                    }
                    dataset_all.append(rec)
                    if len(ds_hits) < 60:
                        ds_hits.append(rec)

        out_summary[lname] = {
            "found": bool(rows),
            "rsid": rsid,
            "vid37": vid37,
            "n_phenotypes_total": len(rows),
            "n_gwsig_5e8": sum(1 for r in rows if float(r.get("pValue", 1.0) or 1.0) < 5e-8),
            "top_and_clinical_phewas": key_hits[:35],
            "ancestry_stratified": anc_hits,
            "top_individual_datasets": ds_hits[:30],
        }

    if phewas_all:
        with open(os.path.join(outdir, "cmdkp_multicohort_phewas.tsv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(phewas_all[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(phewas_all)
    if dataset_all:
        with open(os.path.join(outdir, "cmdkp_individual_datasets.tsv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(dataset_all[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(dataset_all)
    return out_summary


def run_gtex_lactb_vs_tpm1_peak_audit(outdir: str) -> Dict[str, Any]:
    """Check across GTEx v10 whether HML2_SCAN_00010 (chr15:63.082 Mb) is the #1 cis-eQTL peak
    for BOTH LACTB (ENSG00000103642.12) and TPM1 (ENSG00000140416.23), or if LACTB peaks elsewhere!
    """
    checks = [
        ("LACTB", "ENSG00000103642.12", "Muscle_Skeletal"),
        ("LACTB", "ENSG00000103642.12", "Adipose_Visceral_Omentum"),
        ("LACTB", "ENSG00000103642.12", "Esophagus_Gastroesophageal_Junction"),
        ("LACTB", "ENSG00000103642.12", "Heart_Atrial_Appendage"),
        ("LACTB", "ENSG00000103642.12", "Adipose_Subcutaneous"),
        ("TPM1", "ENSG00000140416.23", "Artery_Tibial"),
        ("TPM1", "ENSG00000140416.23", "Adipose_Subcutaneous"),
        ("TPM1", "ENSG00000140416.23", "Adipose_Visceral_Omentum"),
        ("TPM1", "ENSG00000140416.23", "Artery_Aorta"),
        ("TPM1-AS", "ENSG00000259498.1", "Adipose_Visceral_Omentum"),
    ]
    out: Dict[str, Any] = {}
    all_rows: List[dict] = []
    for gsym, gid, tiss in checks:
        print(f"[val] GTEx v10 full cis-eQTL peak audit: {gsym} @ {tiss}...", file=sys.stderr)
        # Fetch up to 2,500 cis-significant variants for this gene-tissue
        rows: List[dict] = []
        for page in range(10):
            u = f"{GTEX_API}?gencodeId={gid}&tissueSiteDetailId={tiss}&datasetId=gtex_v10&itemsPerPage=250&page={page}"
            d = get_json(u, timeout=20)
            chunk = (d or {}).get("data", [])
            if not chunk:
                break
            rows.extend(chunk)
            if len(chunk) < 250:
                break
        if not rows:
            out[f"{gsym}@{tiss}"] = {"n_sig_variants": 0}
            continue
        rows.sort(key=lambda r: float(r.get("pValue", 1.0)))
        top1 = rows[0]
        rs265 = next((r for r in rows if r.get("variantId") == "chr15_63081928_C_T_b38"), None)
        rs63082057 = next((r for r in rows if r.get("variantId") == "chr15_63082057_T_C_b38"), None)
        rank_265 = next((i + 1 for i, r in enumerate(rows) if r.get("variantId") == "chr15_63081928_C_T_b38"), None)

        rec = {
            "gene": gsym,
            "tissue": tiss,
            "n_sig_cis_variants": len(rows),
            "lead_variantId": top1.get("variantId"),
            "lead_snpId": top1.get("snpId"),
            "lead_pos": top1.get("pos"),
            "lead_dist_to_HML2_bp": int(top1["pos"]) - 63082393 if top1.get("pos") else None,
            "lead_pval": top1.get("pValue"),
            "lead_nes": top1.get("nes"),
            "rs2652806_rank": rank_265,
            "rs2652806_pval": rs265.get("pValue") if rs265 else None,
            "rs2652806_nes": rs265.get("nes") if rs265 else None,
            "snp63082057_pval": rs63082057.get("pValue") if rs63082057 else None,
            "log10_p_gap_lead_vs_rs265": round(
                (-math.log10(max(float(top1["pValue"]), 1e-300))) - (-math.log10(max(float(rs265["pValue"]), 1e-300))), 2
            ) if rs265 else None,
            "top_5_variants": [
                {"vid": r.get("variantId"), "rsid": r.get("snpId"), "pos": r.get("pos"), "dist_hml2": int(r["pos"]) - 63082393, "pval": r.get("pValue"), "nes": round(float(r.get("nes", 0)), 4)}
                for r in rows[:5]
            ],
        }
        out[f"{gsym}@{tiss}"] = rec
        all_rows.append({k: v for k, v in rec.items() if k != "top_5_variants"})

    if all_rows:
        with open(os.path.join(outdir, "gtex_v10_lactb_vs_tpm1_peak_audit.tsv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(all_rows)
    return out


def run_opentargets_newleads_and_credsets(leads: Sequence[Tuple[str, str, str, float, Optional[str]]], outdir: str) -> Tuple[Dict[str, Any], Dict[str, str]]:
    """Query Open Targets v4 for rsIDs + PheWAS of new solo-LTR leads AND full 95% credible sets for flagship leads."""
    rsid_resolved: Dict[str, str] = {}
    new_leads_summary: Dict[str, Any] = {}
    key_credset_ids: List[Tuple[str, str, str]] = []  # (lead, label, studyLocusId)

    for lname, tid, vid38, rsgn, rsid_hint in leads:
        print(f"[val] Open Targets v4 query for {lname} ({vid38})...", file=sys.stderr)
        data = post_graphql(OT_RSID_AND_CS_QUERY, {"vid": vid38})
        vobj = (data or {}).get("variant") or {}
        rs_list = vobj.get("rsIds") or []
        rsid = rs_list[0] if rs_list else (rsid_hint or "")
        if rsid:
            rsid_resolved[lname] = rsid
        cs_rows = (vobj.get("credibleSets") or {}).get("rows") or []

        gwas_cs = [c for c in cs_rows if c.get("studyType") == "gwas"]
        qtl_cs = [c for c in cs_rows if c.get("studyType") != "gwas"]
        gwas_cs.sort(key=lambda c: format_ot_pval(c.get("pValueMantissa"), c.get("pValueExponent")))
        qtl_cs.sort(key=lambda c: format_ot_pval(c.get("pValueMantissa"), c.get("pValueExponent")))

        # Select flagship credible sets to expand to ALL 95%-CS variants for Pax AFR/EUR LD check!
        if lname == "HML2_SCAN_00010":
            for c in gwas_cs:
                tr = (c.get("study") or {}).get("traitFromSource") or ""
                pstr = format_ot_pval_str(c.get("pValueMantissa"), c.get("pValueExponent"))
                anc = summarize_ancestry(c.get("study") or {})
                if ("creatinine, cystatin c" in tr.lower() and "3.60e-36" == pstr) or \
                   (tr == "Cholesterol to Total Lipids in IDL percentage" and "6.46e-25" == pstr) or \
                   (tr == "Triglycerides to Total Lipids in IDL percentage" and "4.79e-21" == pstr) or \
                   ("egfr, mean" in tr.lower() and "afr" in anc.lower()) or \
                   ("creatinine (maximum" in tr.lower() and "afr" in anc.lower()):
                    key_credset_ids.append((lname, f"GWAS:{tr[:36]}({pstr})", c["studyLocusId"]))
            for c in qtl_cs[:3]:
                st = c.get("study") or {}
                tgt = (st.get("target") or {}).get("approvedSymbol") or ""
                bio = (st.get("biosample") or {}).get("biosampleName") or ""
                key_credset_ids.append((lname, f"QTL:{tgt}@{bio[:20]}", c["studyLocusId"]))
        elif lname == "CURATED_PNMA8B_pG163S":
            for c in gwas_cs[:2]:
                key_credset_ids.append((lname, f"GWAS:{(c.get('study') or {}).get('traitFromSource', '')[:30]}", c["studyLocusId"]))
            for c in qtl_cs:
                st = c.get("study") or {}
                if (st.get("target") or {}).get("approvedSymbol") == "PNMA8B" and "cortex" in ((st.get("biosample") or {}).get("biosampleName") or "").lower():
                    key_credset_ids.append((lname, f"QTL:PNMA8B@{(st.get('biosample') or {}).get('biosampleName', '')[:20]}", c["studyLocusId"]))
                    break
        elif lname == "LTR5_Hs_chr4_platelet":
            if gwas_cs:
                key_credset_ids.append((lname, "GWAS:Platelet_count_543k", gwas_cs[0]["studyLocusId"]))

        new_leads_summary[lname] = {
            "vid38": vid38,
            "rsid": rsid or "NA",
            "found_ot": bool(vobj),
            "n_gwas_cs": len(gwas_cs),
            "n_qtl_cs": len(qtl_cs),
            "top_5_gwas": [
                {
                    "trait": (c.get("study") or {}).get("traitFromSource"),
                    "pval": format_ot_pval_str(c.get("pValueMantissa"), c.get("pValueExponent")),
                    "n_samples": (c.get("study") or {}).get("nSamples"),
                    "ancestry": summarize_ancestry(c.get("study") or {}),
                    "pip": ((c.get("locus") or {}).get("rows") or [{}])[0].get("posteriorProbability"),
                }
                for c in gwas_cs[:5]
            ],
            "top_5_qtl": [
                {
                    "type": c.get("studyType"),
                    "project": (c.get("study") or {}).get("projectId"),
                    "gene": ((c.get("study") or {}).get("target") or {}).get("approvedSymbol"),
                    "biosample": ((c.get("study") or {}).get("biosample") or {}).get("biosampleName"),
                    "pval": format_ot_pval_str(c.get("pValueMantissa"), c.get("pValueExponent")),
                    "pip": ((c.get("locus") or {}).get("rows") or [{}])[0].get("posteriorProbability"),
                }
                for c in qtl_cs[:5]
            ],
        }

    # Expand selected flagship 95% credible sets into variant-level table for Pax AFR/EUR LD audit!
    cs_var_rows: List[dict] = []
    cs_summary_list: List[dict] = []
    for lname, cs_lbl, slid in key_credset_ids:
        print(f"[val] Expanding full 95% credible set: {lname} | {cs_lbl}...", file=sys.stderr)
        cd = post_graphql(OT_CS_FULL_LOCUS_QUERY, {"slid": slid})
        cobj = (cd or {}).get("credibleSet") or {}
        lrows = ((cobj.get("locus") or {}).get("rows") or [])
        cs95 = [r for r in lrows if r.get("is95CredibleSet") or (r.get("posteriorProbability") or 0) >= 0.005]
        cs95.sort(key=lambda r: -(r.get("posteriorProbability") or 0.0))
        cs_summary_list.append({
            "lead": lname,
            "cs_label": cs_lbl,
            "studyLocusId": slid,
            "n_variants_in_cs95": len(cs95),
            "sum_pip_top10": round(sum((r.get("posteriorProbability") or 0.0) for r in cs95[:10]), 4),
            "top_5_variants": [
                {
                    "vid": (r.get("variant") or {}).get("id"),
                    "rsid": ((r.get("variant") or {}).get("rsIds") or ["NA"])[0],
                    "pip": round(r.get("posteriorProbability") or 0.0, 4),
                    "pval": format_ot_pval_str(r.get("pValueMantissa"), r.get("pValueExponent")),
                }
                for r in cs95[:5]
            ],
        })
        for r in cs95:
            vo = r.get("variant") or {}
            cs_var_rows.append({
                "lead": lname,
                "cs_label": cs_lbl,
                "studyLocusId": slid,
                "variant_id_ot": vo.get("id", ""),
                "chrom": vo.get("chromosome", ""),
                "pos": vo.get("position", 0),
                "ref": vo.get("referenceAllele", ""),
                "alt": vo.get("alternateAllele", ""),
                "rsid": (vo.get("rsIds") or ["NA"])[0],
                "pip": round(r.get("posteriorProbability") or 0.0, 5),
                "is95": 1 if r.get("is95CredibleSet") else 0,
                "pval": format_ot_pval_str(r.get("pValueMantissa"), r.get("pValueExponent")),
            })

    if cs_var_rows:
        with open(os.path.join(outdir, "credible_set_variants_for_pax_ld.tsv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(cs_var_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(cs_var_rows)

    return {"ot_leads_summary": new_leads_summary, "expanded_95_credible_sets": cs_summary_list}, rsid_resolved


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Public multi-cohort computational validation suite.")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)

    # Step 1: Open Targets v4 (also resolves rsIDs for newly discovered canonical solo-LTRs!)
    ot_res, rsid_map = run_opentargets_newleads_and_credsets(VALIDATION_LEADS, args.outdir)

    # Enrich VALIDATION_LEADS with resolved rsIDs for CMDKP GRCh37 liftover
    leads_enriched = [
        (ln, tid, v38, rsgn, rsid_map.get(ln) or r_hint)
        for ln, tid, v38, rsgn, r_hint in VALIDATION_LEADS
    ]

    # Step 2: Broad CMDKP / HugeAMP multi-million-sample clinical & ancestry PheWAS
    cmdkp_res = run_cmdkp_multicohort_lookup(leads_enriched, args.outdir)

    # Step 3: FinnGen R12 (n=500,348) clinical ICD-10 PheWAS
    fg_res = run_finngen_r12_lookup(leads_enriched, args.outdir)

    # Step 4: GTEx v10 complete regional LACTB vs TPM1 lead-SNP peak audit
    gtex_peak_res = run_gtex_lactb_vs_tpm1_peak_audit(args.outdir)

    out_json = os.path.join(args.outdir, "public_cohort_validation_summary.json")
    with open(out_json, "w") as f:
        json.dump({
            "opentargets_and_credsets": ot_res,
            "cmdkp_multicohort": cmdkp_res,
            "finngen_r12": fg_res,
            "gtex_v10_lactb_vs_tpm1_peak_audit": gtex_peak_res,
        }, f, indent=2)
    print(f"[val] DONE. Wrote {out_json}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
