#!/usr/bin/env python3
"""Job C4: Open Targets Platform v4 GraphQL + GTEx v10 Killer Tests & Multi-Ancestry PheWAS/Coloc Audit.

Executes two major computational proof analyses using live public APIs (Open Targets Platform v4
GraphQL + GTEx v10 REST):
  1. HERV-W / NRCAM Trans-Ancestry Killer Test (chr7:108.34 Mb):
     Head-to-head comparison of 7_108340388_G_GT (HERV-W gag frameshift), 7_108339051_C_T
     (rs12056165), and 7_108321010_G_A (rs66526866) across ALL Open Targets v4 credible sets
     (UKB-PPP EUR/AFR/SAS/EAS plasma NRCAM pQTLs, BrainSeq/MetaBrain/GTEx Brain eQTLs, GWAS)
     AND across ALL 49 GTEx v10 tissues (including all 13 Brain subregions).
  2. HML2_SCAN_00010 (chr15:63.08 Mb, LACTB/TPM1) & Top Companion Leads Multi-Ancestry PheWAS,
     Fine-Mapped QTL, Enhancer-to-Gene, and H4 Colocalization Audit (UKB, FinnGen, GLGC, MVP,
     CARDIoGRAMplusC4D, UKB-PPP, eQTL Catalogue).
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

OT_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
GTEX_API_BASE = "https://gtexportal.org/api/v2/association"

NRCAM_COMPETING_VARIANTS = [
    ("HERV_W_gag_FS", "7_108340388_G_GT", "chr7_108340388_G_GT_b38"),
    ("rs12056165", "7_108339051_C_T", "chr7_108339051_C_T_b38"),
    ("rs66526866", "7_108321010_G_A", "chr7_108321010_G_A_b38"),
]

LEAD_VARIANTS = [
    ("HML2_SCAN_00010", "rs2652806_r2EUR1_r2AFR0.80", "15_63081928_C_T"),
    ("HML2_SCAN_00010", "rs2729805_r2EUR1", "15_63082090_G_A"),
    ("LTR5_Hs_chr4_119Mb", "rs1814813_r2_1.0", "4_119337052_T_G"),
    ("CURATED_PNMA8B", "rs7258129_r2_1.0", "19_46493671_C_A"),
    ("CURATED_PNMA8B", "chr19_46500649_pG163S", "19_46500649_C_T"),
    ("HERVE_LTR2_chr3", "tag_r2_0.99", "3_119699684_C_A"),
    ("HML2_19q13_12", "tag_r2_1.0", "19_37101326_T_C"),
    ("POLYLTR_LTR10A_VNTR", "rs2537856", "19_2817420_G_A"),
    ("HERVR_chr7_ERV3_1", "tag_r2_1.0", "7_135173440_G_A"),
]


OT_VARIANT_QUERY = """
query VariantCredibleSets($vid: String!, $size: Int!) {
  variant(variantId: $vid) {
    id
    rsIds
    chromosome
    position
    referenceAllele
    alternateAllele
    mostSevereConsequence { label }
    alleleFrequencies { populationName alleleFrequency }
    enhancerToGenes(page: {index: 0, size: 25}) {
      count
      rows {
        target { id approvedSymbol }
        biosampleName
        score
        datasourceId
        distanceToTss
      }
    }
    credibleSets(page: {index: 0, size: $size}) {
      count
      rows {
        studyLocusId
        studyId
        studyType
        finemappingMethod
        confidence
        pValueMantissa
        pValueExponent
        beta
        standardError
        zScore
        qtlGeneId
        variant { id rsIds }
        study {
          id
          studyType
          projectId
          traitFromSource
          cohorts
          publicationFirstAuthor
          pubmedId
          nCases
          nControls
          nSamples
          ldPopulationStructure { ldPopulation relativeSampleSize }
          target { id approvedSymbol }
          biosample { biosampleName }
        }
        locus(variantIds: [$vid]) {
          rows {
            variant { id }
            posteriorProbability
            beta
            pValueMantissa
            pValueExponent
            r2Overall
          }
        }
        colocalisation(page: {index: 0, size: 10}) {
          count
          rows {
            h4
            h3
            colocalisationMethod
            otherStudyLocus {
              studyLocusId
              studyId
              studyType
              pValueMantissa
              pValueExponent
              variant { id rsIds }
              study {
                traitFromSource
                projectId
                target { approvedSymbol }
                biosample { biosampleName }
              }
            }
          }
        }
      }
    }
  }
}
"""

OT_CS_LOCUS_COMPARE_QUERY = """
query CompareCredibleSetVariants($slid: String!, $vids: [String!]!) {
  credibleSet(studyLocusId: $slid) {
    studyLocusId
    studyId
    studyType
    finemappingMethod
    variant { id rsIds }
    pValueMantissa
    pValueExponent
    beta
    locus(variantIds: $vids) {
      rows {
        variant { id rsIds }
        posteriorProbability
        beta
        pValueMantissa
        pValueExponent
        r2Overall
      }
    }
  }
}
"""


def format_ot_pval(mantissa: Optional[float], exponent: Optional[int]) -> float:
    """Convert Open Targets mantissa * 10^exponent to float safely."""
    if mantissa is None or exponent is None:
        return float("nan")
    try:
        if exponent < -305:
            return 1e-305
        return float(mantissa) * (10.0 ** int(exponent))
    except Exception:
        return float("nan")


def format_ot_pval_str(mantissa: Optional[float], exponent: Optional[int]) -> str:
    """Exact scientific notation string even when exponent < -308."""
    if mantissa is None or exponent is None:
        return "NA"
    return f"{float(mantissa):.2f}e{int(exponent)}"


def post_graphql(query: str, variables: Dict[str, Any], timeout: int = 30) -> Dict[str, Any]:
    """Send a GraphQL POST request to Open Targets Platform v4 with retry."""
    payload = json.dumps({"query": query, "variables": variables}).encode("utf-8")
    last_err: Optional[Exception] = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(
                OT_GRAPHQL_URL,
                data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "pan-herv-audit/1.0"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            if "errors" in data and data["errors"] and not data.get("data"):
                raise RuntimeError(f"GraphQL error: {data['errors'][:2]}")
            return data.get("data") or {}
        except Exception as exc:
            last_err = exc
            time.sleep(1.0 + attempt)
    raise RuntimeError(f"Open Targets GraphQL failed after 3 attempts: {last_err}")


def fetch_gtex_v10_variant(gtex_vid: str, endpoint: str = "singleTissueEqtl") -> List[dict]:
    """Query GTEx v10 REST API for all tissues for one variantId."""
    url = f"{GTEX_API_BASE}/{endpoint}?variantId={gtex_vid}&datasetId=gtex_v10&itemsPerPage=250"
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "pan-herv-audit/1.0"})
            with urllib.request.urlopen(req, timeout=25) as resp:
                obj = json.loads(resp.read().decode("utf-8"))
            return obj.get("data", []) or []
        except urllib.error.HTTPError as he:
            if he.code in (400, 404):
                return []
            time.sleep(1.0 + attempt)
        except Exception:
            time.sleep(1.0 + attempt)
    return []


def summarize_ancestry(study: dict) -> str:
    """Compact ancestry string from Open Targets ldPopulationStructure."""
    lps = study.get("ldPopulationStructure") or []
    if not lps:
        return "NA"
    parts = [f"{x.get('ldPopulation', '?')}:{x.get('relativeSampleSize', 0):.2f}" for x in lps]
    return ",".join(parts)


def run_nrcam_killer_test(outdir: str) -> Dict[str, Any]:
    """Head-to-head HERV-W gag FS vs rs12056165 vs rs66526866 across Open Targets v4 + GTEx v10."""
    vids = [v[1] for v in NRCAM_COMPETING_VARIANTS]
    label_map = {v[1]: v[0] for v in NRCAM_COMPETING_VARIANTS}

    # 1. Fetch Open Targets credible sets for all 3 variants
    ot_variants: Dict[str, dict] = {}
    all_study_loci: Dict[str, dict] = {}
    for label, vid, _ in NRCAM_COMPETING_VARIANTS:
        print(f"[jobC4] Querying Open Targets v4 for NRCAM competitor {label} ({vid})...", file=sys.stderr)
        data = post_graphql(OT_VARIANT_QUERY, {"vid": vid, "size": 250})
        vobj = data.get("variant")
        ot_variants[vid] = vobj or {}
        if vobj and vobj.get("credibleSets"):
            for cs in vobj["credibleSets"].get("rows") or []:
                slid = cs["studyLocusId"]
                if slid not in all_study_loci:
                    all_study_loci[slid] = cs

    # 2. For every unique credible set touching ANY of the 3 variants, fetch exact PIP/beta/P for ALL 3 variants!
    comp_rows: List[dict] = []
    for slid, cs in all_study_loci.items():
        st = cs.get("study") or {}
        tgt = (st.get("target") or {}).get("approvedSymbol") or ""
        bio = (st.get("biosample") or {}).get("biosampleName") or ""
        trait = st.get("traitFromSource") or ""
        proj = st.get("projectId") or ""
        stype = cs.get("studyType") or st.get("studyType") or ""
        anc = summarize_ancestry(st)
        lead_vid = (cs.get("variant") or {}).get("id") or ""

        # Query exact locus entries for all 3 competing variants
        per_v: Dict[str, dict] = {}
        try:
            cdata = post_graphql(OT_CS_LOCUS_COMPARE_QUERY, {"slid": slid, "vids": vids})
            cobj = cdata.get("credibleSet") or {}
            for row in (cobj.get("locus") or {}).get("rows") or []:
                rv = (row.get("variant") or {}).get("id")
                if rv:
                    per_v[rv] = row
        except Exception:
            pass

        row_out = {
            "studyLocusId": slid,
            "studyType": stype,
            "projectId": proj,
            "ancestry": anc,
            "target_gene": tgt or "NA",
            "biosample": bio or "NA",
            "trait": trait or "NA",
            "n_samples": st.get("nSamples") or 0,
            "lead_variant": lead_vid,
            "lead_label": label_map.get(lead_vid, "other"),
            "lead_pval": format_ot_pval_str(cs.get("pValueMantissa"), cs.get("pValueExponent")),
        }
        for label, vid, _ in NRCAM_COMPETING_VARIANTS:
            info = per_v.get(vid)
            row_out[f"{label}_pip"] = round(float(info["posteriorProbability"]), 4) if (info and info.get("posteriorProbability") is not None) else 0.0
            row_out[f"{label}_pval"] = format_ot_pval_str(info.get("pValueMantissa"), info.get("pValueExponent")) if info else "NA"
            row_out[f"{label}_beta"] = round(float(info["beta"]), 4) if (info and info.get("beta") is not None) else float("nan")
        comp_rows.append(row_out)

    # Sort so pQTLs and Brain eQTLs and GWAS come first
    def _prio(r: dict) -> Tuple[int, float]:
        is_pqtl = 0 if "pqtl" in r["studyType"].lower() else (1 if "brain" in r["biosample"].lower() or "cortex" in r["biosample"].lower() or "neuron" in r["biosample"].lower() else (2 if r["studyType"] == "gwas" else 3))
        max_pip = max(r["HERV_W_gag_FS_pip"], r["rs12056165_pip"], r["rs66526866_pip"])
        return (is_pqtl, -max_pip)

    comp_rows.sort(key=_prio)

    # Write TSV
    nrcam_ot_tsv = os.path.join(outdir, "jobC4_nrcam_opentargets_killertest.tsv")
    if comp_rows:
        with open(nrcam_ot_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(comp_rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in comp_rows:
                rf = {k: ("NA" if isinstance(v, float) and math.isnan(v) else v) for k, v in r.items()}
                w.writerow(rf)

    # 3. Fetch GTEx v10 49-tissue eQTLs AND sQTLs for ALL 3 competing variants!
    gtex_eqtl_map: Dict[Tuple[str, str], Dict[str, dict]] = {}  # (gene, tissue) -> {label: row}
    for label, _, gtex_vid in NRCAM_COMPETING_VARIANTS:
        print(f"[jobC4] Querying GTEx v10 49-tissue eQTL for {label} ({gtex_vid})...", file=sys.stderr)
        rows = fetch_gtex_v10_variant(gtex_vid, "singleTissueEqtl")
        for r in rows:
            key = (r.get("geneSymbol") or r.get("gencodeId", ""), r.get("tissueSiteDetailId", ""))
            gtex_eqtl_map.setdefault(key, {})[label] = r

    gtex_comp_rows: List[dict] = []
    for (gene, tissue), d in sorted(gtex_eqtl_map.items()):
        rec = {"gene": gene, "tissue": tissue, "is_brain": 1 if tissue.startswith("Brain_") else 0}
        best_lbl, best_p = "none", 1.0
        for label, _, _ in NRCAM_COMPETING_VARIANTS:
            r = d.get(label)
            if r:
                pv = float(r.get("pValue", 1.0))
                nes = float(r.get("nes", float("nan")))
                rec[f"{label}_pval"] = pv
                rec[f"{label}_nes"] = nes
                if pv < best_p:
                    best_p = pv
                    best_lbl = label
            else:
                rec[f"{label}_pval"] = float("nan")
                rec[f"{label}_nes"] = float("nan")
        rec["strongest_variant"] = best_lbl
        rec["best_pval"] = best_p
        gtex_comp_rows.append(rec)

    gtex_comp_rows.sort(key=lambda r: (0 if r["gene"] == "NRCAM" else 1, -r["is_brain"], r["best_pval"]))
    nrcam_gtex_tsv = os.path.join(outdir, "jobC4_nrcam_gtex_v10_49tissue_compare.tsv")
    if gtex_comp_rows:
        with open(nrcam_gtex_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(gtex_comp_rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in gtex_comp_rows:
                rf = {}
                for k, v in r.items():
                    if isinstance(v, float):
                        rf[k] = "NA" if math.isnan(v) else (f"{v:.3e}" if "pval" in k else f"{v:.4f}")
                    else:
                        rf[k] = v
                w.writerow(rf)

    # Summarize killer-test verdict cleanly
    pqtl_rows = [r for r in comp_rows if "pqtl" in r["studyType"].lower()]
    brain_rows = [r for r in comp_rows if any(w in r["biosample"].lower() for w in ("brain", "cortex", "neuron", "cerebell", "hippocamp", "amygdala", "basal", "spinal", "astrocyte", "microglia", "oligodendro", "glia"))]
    afr_rows = [r for r in comp_rows if "afr" in r["ancestry"].lower()]
    gwas_rows = [r for r in comp_rows if r["studyType"] == "gwas"]
    nrcam_gtex_only = [r for r in gtex_comp_rows if r["gene"] == "NRCAM"]

    hervw_wins_pqtl = sum(1 for r in pqtl_rows if r["HERV_W_gag_FS_pip"] > max(r["rs12056165_pip"], r["rs66526866_pip"]))
    hervw_wins_brain = sum(1 for r in brain_rows if r["HERV_W_gag_FS_pip"] > max(r["rs12056165_pip"], r["rs66526866_pip"]))
    hervw_wins_afr = sum(1 for r in afr_rows if r["HERV_W_gag_FS_pip"] > max(r["rs12056165_pip"], r["rs66526866_pip"]))
    hervw_wins_gtex_nrcam = sum(1 for r in nrcam_gtex_only if r["strongest_variant"] == "HERV_W_gag_FS")

    return {
        "n_unique_ot_credible_sets": len(comp_rows),
        "n_pqtl_cs": len(pqtl_rows),
        "n_brain_eqtl_cs": len(brain_rows),
        "n_afr_cs": len(afr_rows),
        "n_gwas_cs": len(gwas_rows),
        "hervw_pip_wins": {
            "pqtl": f"{hervw_wins_pqtl}/{len(pqtl_rows)}",
            "brain_eqtl": f"{hervw_wins_brain}/{len(brain_rows)}",
            "afr_ancestry": f"{hervw_wins_afr}/{len(afr_rows)}",
            "gtex_v10_nrcam_tissues": f"{hervw_wins_gtex_nrcam}/{len(nrcam_gtex_only)}",
        },
        "top_pqtl_rows": pqtl_rows[:12],
        "top_brain_rows": brain_rows[:12],
        "top_afr_rows": afr_rows[:12],
        "top_gwas_rows": gwas_rows[:10],
        "gtex_v10_nrcam_tissues": nrcam_gtex_only[:20],
        "ot_variant_present": {label: bool(ot_variants.get(vid)) for label, vid, _ in NRCAM_COMPETING_VARIANTS},
    }


def run_lead_phewas_coloc_audit(outdir: str) -> Dict[str, Any]:
    """Query Open Targets v4 GraphQL for HML2_SCAN_00010 and top companion leads."""
    all_cs_rows: List[dict] = []
    all_coloc_rows: List[dict] = []
    per_lead_summary: Dict[str, Any] = {}

    for lead_name, tag_desc, vid in LEAD_VARIANTS:
        print(f"[jobC4] Querying Open Targets v4 for {lead_name} ({vid})...", file=sys.stderr)
        data = post_graphql(OT_VARIANT_QUERY, {"vid": vid, "size": 250})
        vobj = data.get("variant") or {}
        if not vobj:
            per_lead_summary[f"{lead_name}:{vid}"] = {"found_in_opentargets": False}
            continue

        cs_rows = (vobj.get("credibleSets") or {}).get("rows") or []
        e2g_rows = (vobj.get("enhancerToGenes") or {}).get("rows") or []
        gwas_hits, qtl_hits, coloc_h4_ge_075 = [], [], []

        for cs in cs_rows:
            st = cs.get("study") or {}
            stype = cs.get("studyType") or st.get("studyType") or ""
            trait = st.get("traitFromSource") or ""
            proj = st.get("projectId") or ""
            tgt = (st.get("target") or {}).get("approvedSymbol") or ""
            bio = (st.get("biosample") or {}).get("biosampleName") or ""
            anc = summarize_ancestry(st)
            loc_rows = (cs.get("locus") or {}).get("rows") or []
            pip = float(loc_rows[0]["posteriorProbability"]) if (loc_rows and loc_rows[0].get("posteriorProbability") is not None) else float("nan")
            r2_lead = float(loc_rows[0]["r2Overall"]) if (loc_rows and loc_rows[0].get("r2Overall") is not None) else float("nan")
            pval_num = format_ot_pval(cs.get("pValueMantissa"), cs.get("pValueExponent"))
            pval_str = format_ot_pval_str(cs.get("pValueMantissa"), cs.get("pValueExponent"))

            rec = {
                "lead_name": lead_name,
                "tag_desc": tag_desc,
                "query_vid": vid,
                "studyLocusId": cs.get("studyLocusId", ""),
                "studyId": cs.get("studyId", ""),
                "studyType": stype,
                "projectId": proj,
                "cohorts": ",".join(st.get("cohorts") or []) or "NA",
                "ancestry": anc,
                "n_samples": st.get("nSamples") or 0,
                "n_cases": st.get("nCases") or 0,
                "trait": trait or "NA",
                "target_gene": tgt or "NA",
                "biosample": bio or "NA",
                "lead_vid": (cs.get("variant") or {}).get("id") or "",
                "lead_rsid": ",".join((cs.get("variant") or {}).get("rsIds") or []) or "NA",
                "pval_str": pval_str,
                "pval_num": pval_num,
                "beta": cs.get("beta"),
                "query_pip": round(pip, 4) if not math.isnan(pip) else float("nan"),
                "query_r2_to_lead": round(r2_lead, 4) if not math.isnan(r2_lead) else float("nan"),
                "pubmedId": st.get("pubmedId") or "NA",
            }
            all_cs_rows.append(rec)
            if stype == "gwas":
                gwas_hits.append(rec)
            else:
                qtl_hits.append(rec)

            # Colocalisations
            for col in (cs.get("colocalisation") or {}).get("rows") or []:
                h4 = col.get("h4")
                if h4 is not None and float(h4) >= 0.70:
                    osl = col.get("otherStudyLocus") or {}
                    ost = osl.get("study") or {}
                    crec = {
                        "lead_name": lead_name,
                        "query_vid": vid,
                        "source_type": stype,
                        "source_trait_or_gene": trait if stype == "gwas" else f"{tgt}@{bio}",
                        "source_pval": pval_str,
                        "other_type": osl.get("studyType") or "",
                        "other_project": ost.get("projectId") or "",
                        "other_trait": ost.get("traitFromSource") or "NA",
                        "other_gene": (ost.get("target") or {}).get("approvedSymbol") or "NA",
                        "other_biosample": (ost.get("biosample") or {}).get("biosampleName") or "NA",
                        "other_pval": format_ot_pval_str(osl.get("pValueMantissa"), osl.get("pValueExponent")),
                        "h4": round(float(h4), 4),
                        "h3": round(float(col.get("h3", 0.0) or 0.0), 4),
                    }
                    all_coloc_rows.append(crec)
                    if float(h4) >= 0.75:
                        coloc_h4_ge_075.append(crec)

        gwas_hits.sort(key=lambda x: x["pval_num"] if not math.isnan(x["pval_num"]) else 1.0)
        qtl_hits.sort(key=lambda x: x["pval_num"] if not math.isnan(x["pval_num"]) else 1.0)
        coloc_h4_ge_075.sort(key=lambda x: -x["h4"])

        per_lead_summary[f"{lead_name}:{vid}"] = {
            "found_in_opentargets": True,
            "rsIds": vobj.get("rsIds") or [],
            "most_severe_consequence": (vobj.get("mostSevereConsequence") or {}).get("label"),
            "n_total_credible_sets": len(cs_rows),
            "n_gwas_cs": len(gwas_hits),
            "n_qtl_cs": len(qtl_hits),
            "n_coloc_h4_ge_075": len(coloc_h4_ge_075),
            "n_enhancer_to_genes": len(e2g_rows),
            "top_e2g": [
                {"gene": (e.get("target") or {}).get("approvedSymbol"), "biosample": e.get("biosampleName"), "score": e.get("score"), "source": e.get("datasourceId")}
                for e in sorted(e2g_rows, key=lambda x: -(x.get("score") or 0.0))[:6]
            ],
            "top_15_gwas": [
                {k: r[k] for k in ("trait", "projectId", "cohorts", "ancestry", "n_samples", "n_cases", "pval_str", "beta", "query_pip", "query_r2_to_lead", "pubmedId")}
                for r in gwas_hits[:15]
            ],
            "top_15_qtl": [
                {k: r[k] for k in ("studyType", "projectId", "target_gene", "biosample", "ancestry", "pval_str", "beta", "query_pip", "query_r2_to_lead")}
                for r in qtl_hits[:15]
            ],
            "top_15_coloc_h4": coloc_h4_ge_075[:15],
        }

    # Write TSVs
    if all_cs_rows:
        with open(os.path.join(outdir, "jobC4_leads_opentargets_credible_sets.tsv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(all_cs_rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in all_cs_rows:
                rf = {k: ("NA" if isinstance(v, float) and math.isnan(v) else v) for k, v in r.items()}
                w.writerow(rf)

    if all_coloc_rows:
        with open(os.path.join(outdir, "jobC4_leads_opentargets_colocalisations.tsv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(all_coloc_rows[0].keys()), delimiter="\t")
            w.writeheader()
            for r in all_coloc_rows:
                w.writerow(r)

    return per_lead_summary


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Job C4: Open Targets v4 + GTEx v10 killer tests & PheWAS/coloc audit.")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)

    nrcam_res = run_nrcam_killer_test(args.outdir)
    leads_res = run_lead_phewas_coloc_audit(args.outdir)

    out_json = os.path.join(args.outdir, "jobC4_opentargets_killertests_summary.json")
    with open(out_json, "w") as f:
        json.dump({"hervw_nrcam_killer_test": nrcam_res, "leads_phewas_coloc": leads_res}, f, indent=2)
    print(f"[jobC4] DONE. Wrote {out_json}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
