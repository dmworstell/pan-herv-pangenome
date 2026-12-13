#!/usr/bin/env python3
"""
Targeted causal-peak, SuSiE credible-set, and confounder audit across
Open Targets v4, Broad CMDKP/HugeAMP, FinnGen R12 fine-mapping, and GTEx v10.

Resolves:
  A. chr15:63.08 Mb (HML2_SCAN_00010): LACTB vs TPM1 vs TPM1-AS cis-eQTL & sQTL peaks,
     and compares GWAS strength of rs2652806 vs LACTB peaks (rs56318679, rs1472631)
     and TPM1 peaks (rs4450350, rs8519, rs7170462, rs4619348, rs4238372).
  B. chr4:119.34 Mb (LTR5_Hs / PDE5A / C4orf3): Open Targets v4 CAD/DBP/PlatCount
     credible sets, FinnGen R12 SuSiE fine-mapping PIPs, and GTEx v10 arterial/cardiac
     eQTL & sQTL peak ranks for PDE5A, C4orf3, MAD2L1, PRDM5, USP53, FABP2.
  C. Confounder & independence checks for:
     - POLYLTR_MLT1A1_chr2_159998933 (rs2715919) vs canonical PLA2R1 MN leads
       (rs4664308, rs35771982, rs3749117, rs17831251) + GTEx v10 PLA2R1/LY75 peaks
     - HML2_SCAN_00008 (rs111625397) vs GTEx v10 DDX55/RILPL1/CCDC92/EIF2B1 peaks
       and Open Targets HDL/WHRadjBMI credible sets
     - HML2_SCAN_00020 (rs2465863) vs canonical LPA leads (rs10455872, rs3798220)
       and Open Targets Lp(a) credible sets
     - POLYLTR_LTR36_chr18_4813632 (rs12373221) GTEx v10 DLGAP1 peak rank & OT CS
     - CURATED_PNMA8B (rs11670534) OT chronotype credible sets & FinnGen/CMDKP details

Writes structured JSON + TSVs into scratch/public_cohort_validation/ and exports
an augmented variant list for Pax 1KGP 30x trans-ancestry LD cross-check.
"""

from __future__ import annotations

import csv
import json
import math
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

OUT_DIR = Path(
    "/Users/Daniel/.gemini/antigravity/brain/b76dcc58-4c90-4338-b9df-dcaf3f32b265"
    "/scratch/public_cohort_validation"
)
OUT_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {
    "User-Agent": "pan-herv-validation/1.0 (academic research)",
    "Accept": "application/json",
}

OT_GRAPHQL = "https://api.platform.opentargets.org/api/v4/graphql"
CMDKP_BASE = "https://bioindex.hugeamp.org/api/bio/query"
FINNGEN_BASE = "https://r12.finngen.fi/api/variant"
GTEX_BASE = "https://gtexportal.org/api/v2"
ENSEMBL37 = "https://grch37.rest.ensembl.org/variation/human"
ENSEMBL38 = "https://rest.ensembl.org/variation/human"


def http_json(url: str, data: dict | None = None, retries: int = 3, timeout: int = 30) -> Any:
    last_err = None
    for attempt in range(retries):
        try:
            body = json.dumps(data).encode("utf-8") if data is not None else None
            hdrs = dict(HEADERS)
            if body is not None:
                hdrs["Content-Type"] = "application/json"
            req = urllib.request.Request(url, data=body, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    return {"_error": str(last_err), "_url": url}


def lookup_ensembl_alleles(rsid: str, build: int = 37) -> dict[str, Any]:
    base = ENSEMBL37 if build == 37 else ENSEMBL38
    res = http_json(f"{base}/{rsid}?content-type=application/json")
    if not isinstance(res, dict) or "_error" in res:
        return {"rsid": rsid, "error": res.get("_error", "failed")}
    for m in res.get("mappings", []):
        chrom = str(m.get("seq_region_name", ""))
        if chrom.isdigit() or chrom in ("X", "Y"):
            alleles = str(m.get("allele_string", "")).split("/")
            return {
                "rsid": rsid,
                "chrom": chrom,
                "start": m.get("start"),
                "end": m.get("end"),
                "ancestral": m.get("ancestral_allele"),
                "alleles": alleles,
                "allele_string": m.get("allele_string"),
            }
    return {"rsid": rsid, "error": "no primary mapping"}


def query_cmdkp_smart(rsid: str, vid37_hint: str | None = None, known_b38_ref_alt: tuple[str, str] | None = None) -> dict[str, Any]:
    """Query Broad CMDKP phewas-associations, resolving exact GRCh37 ref:alt alleles cleanly."""
    candidates: list[str] = []
    if vid37_hint:
        candidates.append(vid37_hint)
    ens = lookup_ensembl_alleles(rsid, build=37)
    if "chrom" in ens and ens.get("start"):
        c = ens["chrom"]
        pos = int(ens["start"])
        alleles = ens.get("alleles", [])
        if known_b38_ref_alt:
            candidates.append(f"{c}:{pos}:{known_b38_ref_alt[0]}:{known_b38_ref_alt[1]}")
            candidates.append(f"{c}:{pos}:{known_b38_ref_alt[1]}:{known_b38_ref_alt[0]}")
            # Indel shifted left by 1 bp in VCF vs Ensembl start
            if len(known_b38_ref_alt[0]) != len(known_b38_ref_alt[1]):
                candidates.append(f"{c}:{pos-1}:{known_b38_ref_alt[0]}:{known_b38_ref_alt[1]}")
                candidates.append(f"{c}:{pos+1}:{known_b38_ref_alt[0]}:{known_b38_ref_alt[1]}")
        if len(alleles) >= 2:
            for i in range(len(alleles)):
                for j in range(len(alleles)):
                    if i != j and "-" not in (alleles[i], alleles[j]):
                        candidates.append(f"{c}:{pos}:{alleles[i]}:{alleles[j]}")
    # Deduplicate preserving order
    seen = set()
    uniq = []
    for cand in candidates:
        if cand not in seen:
            seen.add(cand)
            uniq.append(cand)

    for vid in uniq:
        url = f"{CMDKP_BASE}/phewas-associations?q={urllib.parse.quote(vid)}"
        res = http_json(url)
        rows = res.get("data", []) if isinstance(res, dict) else []
        if rows:
            by_p = {r["phenotype"]: r for r in rows if "phenotype" in r}
            return {
                "rsid": rsid,
                "vid37": vid,
                "n_phenos": len(rows),
                "by_phenotype": by_p,
                "top_10": sorted(rows, key=lambda r: float(r.get("pValue", 1.0)))[:10],
            }
    return {"rsid": rsid, "vid37": uniq[0] if uniq else None, "tried": uniq, "n_phenos": 0, "by_phenotype": {}, "top_10": []}


def query_ot_variant(vid38: str) -> dict[str, Any]:
    """Query Open Targets v4 for variant credible sets (GWAS & QTL) with full CS metadata."""
    q = """
    query VariantAudit($vid: String!) {
      variant(variantId: $vid) {
        id
        rsIds
        chromosome
        position
        referenceAllele
        alternateAllele
        mostSevereConsequence { label }
        credibleSets(page: {index: 0, size: 100}) {
          count
          rows {
            studyLocusId
            studyType
            finemappingMethod
            confidence
            locusStart
            locusEnd
            variant { id rsIds position }
            pValueMantissa
            pValueExponent
            beta
            study {
              id
              studyType
              traitFromStudy
              projectId
              nSamples
              nCases
              gene { id approvedSymbol }
              biosample { biosampleId biosampleName }
            }
            locus(page: {index: 0, size: 100}) {
              count
              rows {
                variant { id rsIds position }
                posteriorProbability
                pValueMantissa
                pValueExponent
                beta
              }
            }
          }
        }
      }
    }
    """
    res = http_json(OT_GRAPHQL, data={"query": q, "variables": {"vid": vid38}})
    v = (res.get("data") or {}).get("variant") if isinstance(res, dict) else None
    if not v:
        return {"vid38": vid38, "found": False, "error": res.get("errors") if isinstance(res, dict) else res}
    cs_rows = (v.get("credibleSets") or {}).get("rows") or []
    out_cs = []
    for cs in cs_rows:
        st = cs.get("study") or {}
        lead_v = cs.get("variant") or {}
        loc_rows = (cs.get("locus") or {}).get("rows") or []
        my_pip = None
        my_p = None
        my_beta = None
        top_pip = 0.0
        top_var = None
        for lr in loc_rows:
            lv = lr.get("variant") or {}
            pip = lr.get("posteriorProbability") or 0.0
            if pip > top_pip:
                top_pip = pip
                top_var = lv.get("id")
            if lv.get("id") == vid38:
                my_pip = pip
                m = lr.get("pValueMantissa")
                e = lr.get("pValueExponent")
                my_p = (m * (10.0 ** e)) if (m is not None and e is not None) else None
                my_beta = lr.get("beta")
        lm = cs.get("pValueMantissa")
        le = cs.get("pValueExponent")
        lead_p = (lm * (10.0 ** le)) if (lm is not None and le is not None) else None
        out_cs.append({
            "studyLocusId": cs.get("studyLocusId"),
            "studyType": cs.get("studyType"),
            "studyId": st.get("id"),
            "projectId": st.get("projectId"),
            "trait": st.get("traitFromStudy"),
            "gene": (st.get("gene") or {}).get("approvedSymbol"),
            "biosample": (st.get("biosample") or {}).get("biosampleName"),
            "nSamples": st.get("nSamples"),
            "nCases": st.get("nCases"),
            "cs_size": (cs.get("locus") or {}).get("count"),
            "lead_var": lead_v.get("id"),
            "lead_rsid": (lead_v.get("rsIds") or [None])[0],
            "lead_pos": lead_v.get("position"),
            "lead_p": lead_p,
            "lead_beta": cs.get("beta"),
            "query_pip": my_pip,
            "query_p": my_p,
            "query_beta": my_beta,
            "top_pip": top_pip,
            "top_var": top_var,
            "locus_variants": [
                {
                    "vid38": (lr.get("variant") or {}).get("id"),
                    "rsid": ((lr.get("variant") or {}).get("rsIds") or [None])[0],
                    "pos": (lr.get("variant") or {}).get("position"),
                    "pip": lr.get("posteriorProbability"),
                    "p": (
                        lr["pValueMantissa"] * (10.0 ** lr["pValueExponent"])
                        if lr.get("pValueMantissa") is not None and lr.get("pValueExponent") is not None
                        else None
                    ),
                    "beta": lr.get("beta"),
                }
                for lr in loc_rows
            ],
        })
    return {
        "vid38": vid38,
        "rsIds": v.get("rsIds"),
        "found": True,
        "n_cs_total": (v.get("credibleSets") or {}).get("count", 0),
        "credible_sets": out_cs,
    }


def query_finngen_finemap(vid38_dash: str) -> dict[str, Any]:
    """Query FinnGen R12 API for fine-mapping credible-set PIPs & top associations."""
    url = f"{FINNGEN_BASE}/{vid38_dash}"
    res = http_json(url)
    if not isinstance(res, dict) or "_error" in res:
        return {"vid": vid38_dash, "found": False, "error": res.get("_error")}
    fm_hits = []
    for fm in res.get("finemapping", []):
        if fm.get("type") == "susie" or "pip" in fm or "cs" in fm:
            fm_hits.append(fm)
    # Extract summary of finemapping array structure
    top_res = sorted(
        [r for r in res.get("results", []) if r.get("pval") is not None],
        key=lambda r: float(r["pval"]),
    )[:15]
    return {
        "vid": vid38_dash,
        "found": True,
        "n_results": len(res.get("results", [])),
        "n_finemapping_raw": len(res.get("finemapping", [])),
        "finemapping_sample_keys": list(res["finemapping"][0].keys()) if res.get("finemapping") else [],
        "finemapping_all": res.get("finemapping", []),
        "top_15_results": top_res,
    }


def gtex_lookup_gencode_id(gene_symbol: str) -> str | None:
    url = f"{GTEX_BASE}/reference/gene?geneId={urllib.parse.quote(gene_symbol)}&gencodeVersion=v39&genomeBuild=GRCh38%2Fhg38"
    res = http_json(url)
    for row in res.get("data", []):
        if row.get("geneSymbol", "").upper() == gene_symbol.upper():
            return row.get("gencodeId")
    if res.get("data"):
        return res["data"][0].get("gencodeId")
    return None


def gtex_eqtl_peak_audit(
    gene_symbol: str,
    gencode_id: str,
    tissue: str,
    target_pos: int,
    query_variant_id: str,
    query_rsid: str,
    kind: str = "eQTL",
) -> dict[str, Any]:
    """Fetch all significant cis-eQTL or cis-sQTL variants for gene in tissue (GTEx v10) and rank query_variant_id."""
    endpoint = "singleTissueEqtl" if kind == "eQTL" else "singleTissueSqtl"
    url = (
        f"{GTEX_BASE}/association/{endpoint}"
        f"?gencodeId={urllib.parse.quote(gencode_id)}"
        f"&tissueSiteDetailId={urllib.parse.quote(tissue)}"
        f"&datasetId=gtex_v10&itemsPerPage=1000"
    )
    res = http_json(url)
    rows = res.get("data", []) if isinstance(res, dict) else []
    if not rows:
        return {
            "gene": gene_symbol,
            "gencodeId": gencode_id,
            "tissue": tissue,
            "kind": kind,
            "n_sig": 0,
            "query_rsid": query_rsid,
        }

    # For sQTL, multiple phenotypes (intron clusters) exist; group by phenotypeId and pick the one with best query P OR overall best
    if kind == "sQTL":
        by_ph: dict[str, list[dict]] = {}
        for r in rows:
            by_ph.setdefault(r.get("phenotypeId", "unk"), []).append(r)
        best_summaries = []
        for ph, ph_rows in by_ph.items():
            ph_rows.sort(key=lambda r: float(r.get("pValue", 1.0)))
            lead = ph_rows[0]
            q_rank = None
            q_row = None
            for idx, r in enumerate(ph_rows, 1):
                if r.get("variantId") == query_variant_id or r.get("snpId") == query_rsid:
                    q_rank = idx
                    q_row = r
                    break
            best_summaries.append({
                "phenotypeId": ph,
                "n_sig": len(ph_rows),
                "lead_variantId": lead.get("variantId"),
                "lead_snpId": lead.get("snpId"),
                "lead_pos": lead.get("pos"),
                "lead_dist_bp": (lead.get("pos") - target_pos) if lead.get("pos") else None,
                "lead_pval": lead.get("pValue"),
                "lead_nes": lead.get("nes"),
                "query_rank": q_rank,
                "query_pval": q_row.get("pValue") if q_row else None,
                "query_nes": q_row.get("nes") if q_row else None,
                "log10_gap": (
                    round(math.log10(q_row["pValue"]) - math.log10(lead["pValue"]), 2)
                    if q_row and lead.get("pValue") and q_row.get("pValue")
                    else None
                ),
            })
        # Sort by whether query is present & smallest query_pval, then lead_pval
        best_summaries.sort(
            key=lambda x: (0 if x["query_pval"] is not None else 1, x["query_pval"] or 1.0, x["lead_pval"] or 1.0)
        )
        top = best_summaries[0]
        return {
            "gene": gene_symbol,
            "gencodeId": gencode_id,
            "tissue": tissue,
            "kind": kind,
            "n_introns_with_sig": len(best_summaries),
            "best_intron": top,
            "all_introns_top3": best_summaries[:3],
            "query_rsid": query_rsid,
        }

    # eQTL
    rows.sort(key=lambda r: float(r.get("pValue", 1.0)))
    lead = rows[0]
    q_rank = None
    q_row = None
    for idx, r in enumerate(rows, 1):
        if r.get("variantId") == query_variant_id or r.get("snpId") == query_rsid:
            q_rank = idx
            q_row = r
            break
    return {
        "gene": gene_symbol,
        "gencodeId": gencode_id,
        "tissue": tissue,
        "kind": kind,
        "n_sig": len(rows),
        "lead_variantId": lead.get("variantId"),
        "lead_snpId": lead.get("snpId"),
        "lead_pos": lead.get("pos"),
        "lead_dist_bp": (lead.get("pos") - target_pos) if lead.get("pos") else None,
        "lead_pval": lead.get("pValue"),
        "lead_nes": lead.get("nes"),
        "query_rsid": query_rsid,
        "query_rank": q_rank,
        "query_pval": q_row.get("pValue") if q_row else None,
        "query_nes": q_row.get("nes") if q_row else None,
        "log10_gap": (
            round(math.log10(q_row["pValue"]) - math.log10(lead["pValue"]), 2)
            if q_row and lead.get("pValue") and q_row.get("pValue")
            else None
        ),
    }


def main() -> None:
    report: dict[str, Any] = {}

    # =========================================================================
    # CHECK A: chr15:63.08 Mb (HML2_SCAN_00010) — LACTB vs TPM1 vs TPM1-AS
    # =========================================================================
    print("=== CHECK A: chr15:63.08 Mb (LACTB vs TPM1 vs HML2_SCAN_00010) ===", flush=True)
    chr15_variants = [
        ("HML2_tag_rs2652806", "rs2652806", "15_63081928_C_T", ("C", "T")),
        ("LACTB_muscle_peak_rs56318679", "rs56318679", "15_63139852_CT_C", ("CT", "C")),
        ("LACTB_subcut_peak_rs1472631", "rs1472631", "15_63131540_A_G", ("A", "G")),
        ("TPM1_artery_peak_rs4450350", "rs4450350", "15_63057753_A_G", ("A", "G")),
        ("TPM1_visc_peak_rs8519", "rs8519", "15_63071455_A_G", ("A", "G")),
        ("TPM1_subcut_peak_rs7170462", "rs7170462", "15_63053423_G_A", ("G", "A")),
        ("TPM1_aorta_peak_rs4619348", "rs4619348", "15_63067365_A_C", ("A", "C")),
        ("TPM1AS_visc_peak_rs4238372", "rs4238372", "15_63059289_G_A", ("G", "A")),
    ]
    key_cm_phenos = ["Creatinine", "eGFRcrea", "CystatinC", "eGFRcrcys", "TG", "HDL", "PlatVol", "SBP", "CKD", "CAD", "MI"]
    chr15_cmp = {}
    for label, rsid, vid38, ref_alt in chr15_variants:
        cmdkp = query_cmdkp_smart(rsid, known_b38_ref_alt=ref_alt)
        ot = query_ot_variant(vid38)
        gwas_cs = [c for c in ot.get("credible_sets", []) if c["studyType"] == "gwas"]
        qtl_cs = [c for c in ot.get("credible_sets", []) if c["studyType"] != "gwas"]
        summary_p = {
            ph: (cmdkp["by_phenotype"][ph]["pValue"], cmdkp["by_phenotype"][ph]["beta"])
            for ph in key_cm_phenos
            if ph in cmdkp["by_phenotype"]
        }
        chr15_cmp[label] = {
            "rsid": rsid,
            "vid38": vid38,
            "vid37": cmdkp.get("vid37"),
            "cmdkp_n_phenos": cmdkp["n_phenos"],
            "cmdkp_key_phenos": summary_p,
            "ot_found": ot.get("found"),
            "ot_n_gwas_cs": len(gwas_cs),
            "ot_n_qtl_cs": len(qtl_cs),
            "ot_top_gwas_cs": [
                {
                    "trait": c["trait"],
                    "studyId": c["studyId"],
                    "query_pip": c["query_pip"],
                    "query_p": c["query_p"],
                    "lead_p": c["lead_p"],
                    "cs_size": c["cs_size"],
                }
                for c in sorted(gwas_cs, key=lambda x: x["query_p"] or 1.0)[:8]
            ],
            "ot_top_qtl_cs": [
                {
                    "gene": c["gene"],
                    "biosample": c["biosample"],
                    "studyType": c["studyType"],
                    "query_pip": c["query_pip"],
                    "query_p": c["query_p"],
                    "cs_size": c["cs_size"],
                }
                for c in sorted(qtl_cs, key=lambda x: x["query_p"] or 1.0)[:8]
            ],
        }
        print(
            f"  {label:30s} CMDKP={cmdkp['n_phenos']:4d} OT_GWAS={len(gwas_cs):2d} OT_QTL={len(qtl_cs):2d} "
            f"eGFR={summary_p.get('eGFRcrea', (None,))[0]} TG={summary_p.get('TG', (None,))[0]} HDL={summary_p.get('HDL', (None,))[0]}",
            flush=True,
        )

    # GTEx v10 sQTL audit for TPM1 & LACTB around HML2_SCAN_00010 (63082393)
    tpm1_id = "ENSG00000140416.23"
    lactb_id = "ENSG00000103642.12"
    sqtl_tissues = [
        "Heart_Atrial_Appendage",
        "Heart_Left_Ventricle",
        "Adipose_Visceral_Omentum",
        "Adipose_Subcutaneous",
        "Artery_Tibial",
        "Artery_Aorta",
        "Muscle_Skeletal",
        "Whole_Blood",
        "Kidney_Cortex",
    ]
    chr15_sqtl = []
    for gene, gid in [("TPM1", tpm1_id), ("LACTB", lactb_id)]:
        for tis in sqtl_tissues:
            r = gtex_eqtl_peak_audit(gene, gid, tis, 63082393, "chr15_63081928_C_T_b38", "rs2652806", kind="sQTL")
            if r.get("n_introns_with_sig", 0) > 0:
                chr15_sqtl.append(r)
                bi = r["best_intron"]
                print(
                    f"  GTEx sQTL {gene:5s} @ {tis:28s}: n_introns={r['n_introns_with_sig']:2d} "
                    f"lead={bi['lead_snpId']} ({bi['lead_dist_bp']}bp, P={bi['lead_pval']:.2e}) "
                    f"rs2652806 rank={bi['query_rank']} P={bi['query_pval']} gap={bi['log10_gap']}",
                    flush=True,
                )

    report["check_A_chr15_lactb_vs_tpm1"] = {
        "variant_comparison": chr15_cmp,
        "gtex_v10_sqtl_audit": chr15_sqtl,
    }

    # =========================================================================
    # CHECK B: chr4:119.34 Mb (LTR5_Hs / PDE5A / C4orf3) — CAD / MI / DBP / PlatCount
    # =========================================================================
    print("\n=== CHECK B: chr4:119.34 Mb (LTR5_Hs / PDE5A / C4orf3) ===", flush=True)
    ot_chr4 = query_ot_variant("4_119337051_T_G")  # verify exact b38 ID via Ensembl first!
    ens4 = lookup_ensembl_alleles("rs1814813", build=38)
    vid38_chr4 = f"{ens4['chrom']}_{ens4['start']}_{ens4['alleles'][0]}_{ens4['alleles'][1]}"
    ot_chr4 = query_ot_variant(vid38_chr4)
    if not ot_chr4.get("found"):
        vid38_chr4 = f"{ens4['chrom']}_{ens4['start']}_{ens4['alleles'][1]}_{ens4['alleles'][0]}"
        ot_chr4 = query_ot_variant(vid38_chr4)
    fg_chr4 = query_finngen_finemap(vid38_chr4.replace("_", "-"))
    print(
        f"  rs1814813 b38={vid38_chr4} OT_found={ot_chr4.get('found')} n_cs={ot_chr4.get('n_cs_total')} "
        f"FG_n_fm={fg_chr4.get('n_finemapping_raw')}",
        flush=True,
    )
    chr4_gwas_cs = [c for c in ot_chr4.get("credible_sets", []) if c["studyType"] == "gwas"]
    chr4_qtl_cs = [c for c in ot_chr4.get("credible_sets", []) if c["studyType"] != "gwas"]
    for c in sorted(chr4_gwas_cs, key=lambda x: x["query_p"] or 1.0)[:12]:
        print(
            f"    OT GWAS CS: {str(c['trait'])[:42]:42s} study={c['studyId']} P={c['query_p']} "
            f"PIP={c['query_pip']} cs_size={c['cs_size']} lead={c['lead_rsid']}({c['lead_p']})",
            flush=True,
        )
    for c in sorted(chr4_qtl_cs, key=lambda x: x["query_p"] or 1.0)[:10]:
        print(
            f"    OT QTL  CS: {str(c['gene']):10s} {str(c['studyType']):6s} {str(c['biosample'])[:28]:28s} "
            f"P={c['query_p']} PIP={c['query_pip']} cs_size={c['cs_size']}",
            flush=True,
        )

    # GTEx v10 eQTL & sQTL peak ranks for chr4 genes around LTR5_Hs (119337051? let's use exact ens4 start)
    chr4_pos = int(ens4["start"])
    chr4_gtex_var = f"chr{ens4['chrom']}_{ens4['start']}_{vid38_chr4.split('_')[2]}_{vid38_chr4.split('_')[3]}_b38"
    chr4_genes = ["PDE5A", "C4orf3", "MAD2L1", "PRDM5", "FABP2", "USP53", "SYNPO2"]
    chr4_tissues = ["Artery_Aorta", "Artery_Coronary", "Artery_Tibial", "Heart_Left_Ventricle", "Whole_Blood"]
    chr4_gtex = []
    for sym in chr4_genes:
        gid = gtex_lookup_gencode_id(sym)
        if not gid:
            continue
        for kind in ("eQTL", "sQTL"):
            for tis in chr4_tissues:
                r = gtex_eqtl_peak_audit(sym, gid, tis, chr4_pos, chr4_gtex_var, "rs1814813", kind=kind)
                has_hit = (r.get("n_sig", 0) > 0 and r.get("query_pval") is not None) or (
                    kind == "sQTL" and r.get("n_introns_with_sig", 0) > 0 and r["best_intron"].get("query_pval") is not None
                )
                if has_hit:
                    chr4_gtex.append(r)
                    if kind == "eQTL":
                        print(
                            f"    GTEx eQTL {sym:8s} @ {tis:22s}: lead={r['lead_snpId']}({r['lead_dist_bp']}bp, P={r['lead_pval']:.2e}) "
                            f"rs1814813 rank={r['query_rank']}/{r['n_sig']} P={r['query_pval']:.2e} gap={r['log10_gap']}",
                            flush=True,
                        )
                    else:
                        bi = r["best_intron"]
                        print(
                            f"    GTEx sQTL {sym:8s} @ {tis:22s}: lead={bi['lead_snpId']}({bi['lead_dist_bp']}bp, P={bi['lead_pval']:.2e}) "
                            f"rs1814813 rank={bi['query_rank']}/{bi['n_sig']} P={bi['query_pval']:.2e} gap={bi['log10_gap']}",
                            flush=True,
                        )

    report["check_B_chr4_ltr5hs_cad"] = {
        "rs1814813_b38": vid38_chr4,
        "ot_n_gwas_cs": len(chr4_gwas_cs),
        "ot_n_qtl_cs": len(chr4_qtl_cs),
        "ot_gwas_cs": [{k: v for k, v in c.items() if k != "locus_variants"} for c in chr4_gwas_cs],
        "ot_qtl_cs": [{k: v for k, v in c.items() if k != "locus_variants"} for c in chr4_qtl_cs],
        "finngen_finemapping_summary": [
            {
                "phenocode": fm.get("phenocode"),
                "cs": fm.get("cs"),
                "pip": fm.get("pip"),
                "cs_size": fm.get("cs_size"),
                "cs_specific_prob": fm.get("cs_specific_prob"),
                "type": fm.get("type"),
                "region": fm.get("region"),
            }
            for fm in fg_chr4.get("finemapping_all", [])
            if any(k in str(fm.get("phenocode", "")) for k in ("CORATHER", "IHD", "CHD", "REVASC", "ANGINA", "CABG", "STATIN", "CVD", "AF", "HYPTENS"))
        ],
        "gtex_v10_audit": chr4_gtex,
    }

    # =========================================================================
    # CHECK C1: POLYLTR_MLT1A1_chr2_159998933 (rs2715919) vs canonical PLA2R1 MN leads
    # =========================================================================
    print("\n=== CHECK C1: POLYLTR_MLT1A1_chr2 (rs2715919) vs PLA2R1 MN canonical leads ===", flush=True)
    pla2r1_snps = [
        ("POLYLTR_MLT1A1_tag", "rs2715919"),
        ("PLA2R1_MN_lead_rs4664308", "rs4664308"),
        ("PLA2R1_pH300D_rs35771982", "rs35771982"),
        ("PLA2R1_pM292V_rs3749117", "rs3749117"),
        ("PLA2R1_MN_lead_rs17831251", "rs17831251"),
    ]
    c1_out = {}
    extra_pax_variants = []  # (locus_name, tag_role, chrom, pos38, rsid, ref, alt)
    for label, rsid in pla2r1_snps:
        ens38 = lookup_ensembl_alleles(rsid, build=38)
        cmdkp = query_cmdkp_smart(rsid)
        mn = cmdkp["by_phenotype"].get("MN")
        bmi = cmdkp["by_phenotype"].get("BMI")
        pc = cmdkp["by_phenotype"].get("PlatCrit")
        egfr = cmdkp["by_phenotype"].get("eGFRcrea")
        vid38 = None
        if "chrom" in ens38 and len(ens38.get("alleles", [])) >= 2:
            vid38 = f"{ens38['chrom']}_{ens38['start']}_{ens38['alleles'][0]}_{ens38['alleles'][1]}"
            extra_pax_variants.append(("POLYLTR_MLT1A1_chr2_LY75", label, f"chr{ens38['chrom']}", ens38["start"], rsid, ens38["alleles"][0], ens38["alleles"][1]))
        ot = query_ot_variant(vid38) if vid38 else {"found": False}
        if not ot.get("found") and "chrom" in ens38 and len(ens38.get("alleles", [])) >= 2:
            vid38_alt = f"{ens38['chrom']}_{ens38['start']}_{ens38['alleles'][1]}_{ens38['alleles'][0]}"
            ot = query_ot_variant(vid38_alt)
            if ot.get("found"):
                vid38 = vid38_alt
        c1_out[label] = {
            "rsid": rsid,
            "b38": vid38,
            "pos38": ens38.get("start"),
            "cmdkp_vid37": cmdkp.get("vid37"),
            "MN": (mn["pValue"], mn["beta"], mn.get("n")) if mn else None,
            "BMI": (bmi["pValue"], bmi["beta"]) if bmi else None,
            "PlatCrit": (pc["pValue"], pc["beta"]) if pc else None,
            "eGFRcrea": (egfr["pValue"], egfr["beta"]) if egfr else None,
            "ot_n_gwas_cs": len([c for c in ot.get("credible_sets", []) if c["studyType"] == "gwas"]),
            "ot_n_qtl_cs": len([c for c in ot.get("credible_sets", []) if c["studyType"] != "gwas"]),
            "ot_top_gwas": [
                {"trait": c["trait"], "query_p": c["query_p"], "query_pip": c["query_pip"], "lead_rsid": c["lead_rsid"], "cs_size": c["cs_size"]}
                for c in sorted([c for c in ot.get("credible_sets", []) if c["studyType"] == "gwas"], key=lambda x: x["query_p"] or 1.0)[:5]
            ],
        }
        print(
            f"  {label:28s} pos38={ens38.get('start')} MN={c1_out[label]['MN']} BMI={c1_out[label]['BMI']} PlatCrit={c1_out[label]['PlatCrit']}",
            flush=True,
        )

    # GTEx v10 peak audit for PLA2R1 & LY75 around POLYLTR_MLT1A1_chr2 (159998933)
    ens_mlt = lookup_ensembl_alleles("rs2715919", build=38)
    mlt_gtex_var = f"chr2_{ens_mlt['start']}_T_C_b38"
    c1_gtex = []
    for sym in ["PLA2R1", "LY75"]:
        gid = gtex_lookup_gencode_id(sym)
        if not gid:
            continue
        for kind in ("eQTL", "sQTL"):
            for tis in ["Kidney_Cortex", "Whole_Blood", "Adipose_Subcutaneous", "Lung", "Thyroid"]:
                r = gtex_eqtl_peak_audit(sym, gid, tis, 159998933, mlt_gtex_var, "rs2715919", kind=kind)
                has_hit = (r.get("n_sig", 0) > 0 and r.get("query_pval") is not None) or (
                    kind == "sQTL" and r.get("n_introns_with_sig", 0) > 0 and r["best_intron"].get("query_pval") is not None
                )
                if has_hit:
                    c1_gtex.append(r)
                    if kind == "eQTL":
                        print(
                            f"    GTEx eQTL {sym:8s} @ {tis:22s}: lead={r['lead_snpId']}({r['lead_dist_bp']}bp, P={r['lead_pval']:.2e}) "
                            f"rs2715919 rank={r['query_rank']}/{r['n_sig']} P={r['query_pval']:.2e} gap={r['log10_gap']}",
                            flush=True,
                        )
                    else:
                        bi = r["best_intron"]
                        print(
                            f"    GTEx sQTL {sym:8s} @ {tis:22s}: lead={bi['lead_snpId']}({bi['lead_dist_bp']}bp, P={bi['lead_pval']:.2e}) "
                            f"rs2715919 rank={bi['query_rank']}/{bi['n_sig']} P={bi['query_pval']:.2e} gap={bi['log10_gap']}",
                            flush=True,
                        )

    report["check_C1_polyltr_mlt1a1_pla2r1"] = {"variants": c1_out, "gtex_v10_audit": c1_gtex}

    # =========================================================================
    # CHECK C2: HML2_SCAN_00008 (chr12:123.58 Mb, rs111625397) vs DDX55 / RILPL1 / CCDC92
    # =========================================================================
    print("\n=== CHECK C2: HML2_SCAN_00008 (rs111625397) vs DDX55 / RILPL1 / CCDC92 / ZNF664 ===", flush=True)
    ens12 = lookup_ensembl_alleles("rs111625397", build=38)
    chr12_pos = int(ens12["start"])
    chr12_gtex_var = f"chr12_{chr12_pos}_G_A_b38"
    c2_gtex = []
    for sym in ["DDX55", "RILPL1", "EIF2B1", "CCDC92", "ZNF664", "DNAH10"]:
        gid = gtex_lookup_gencode_id(sym)
        if not gid:
            continue
        for kind in ("eQTL", "sQTL"):
            for tis in ["Adipose_Subcutaneous", "Adipose_Visceral_Omentum", "Liver", "Whole_Blood"]:
                r = gtex_eqtl_peak_audit(sym, gid, tis, chr12_pos, chr12_gtex_var, "rs111625397", kind=kind)
                has_hit = (r.get("n_sig", 0) > 0 and r.get("query_pval") is not None) or (
                    kind == "sQTL" and r.get("n_introns_with_sig", 0) > 0 and r["best_intron"].get("query_pval") is not None
                )
                if has_hit:
                    c2_gtex.append(r)
                    if kind == "eQTL":
                        print(
                            f"    GTEx eQTL {sym:8s} @ {tis:24s}: lead={r['lead_snpId']}({r['lead_dist_bp']}bp, P={r['lead_pval']:.2e}) "
                            f"rs111625397 rank={r['query_rank']}/{r['n_sig']} P={r['query_pval']:.2e} gap={r['log10_gap']}",
                            flush=True,
                        )
                    else:
                        bi = r["best_intron"]
                        print(
                            f"    GTEx sQTL {sym:8s} @ {tis:24s}: lead={bi['lead_snpId']}({bi['lead_dist_bp']}bp, P={bi['lead_pval']:.2e}) "
                            f"rs111625397 rank={bi['query_rank']}/{bi['n_sig']} P={bi['query_pval']:.2e} gap={bi['log10_gap']}",
                            flush=True,
                        )
    # Also check canonical CCDC92/ZNF664 HDL/IR leads
    c2_cmp = {}
    for label, rsid in [("HML2_00008_tag", "rs111625397"), ("CCDC92_pS70C_rs11057401", "rs11057401"), ("ZNF664_HDL_rs4765127", "rs4765127")]:
        ens = lookup_ensembl_alleles(rsid, build=38)
        cmdkp = query_cmdkp_smart(rsid)
        if "chrom" in ens and len(ens.get("alleles", [])) >= 2:
            extra_pax_variants.append(("HML2_SCAN_00008_DDX55", label, f"chr{ens['chrom']}", ens["start"], rsid, ens["alleles"][0], ens["alleles"][1]))
        c2_cmp[label] = {
            "rsid": rsid,
            "pos38": ens.get("start"),
            "HDL": (cmdkp["by_phenotype"]["HDL"]["pValue"], cmdkp["by_phenotype"]["HDL"]["beta"]) if "HDL" in cmdkp["by_phenotype"] else None,
            "TG": (cmdkp["by_phenotype"]["TG"]["pValue"], cmdkp["by_phenotype"]["TG"]["beta"]) if "TG" in cmdkp["by_phenotype"] else None,
            "WHRadjBMI": (cmdkp["by_phenotype"]["WHRadjBMI"]["pValue"], cmdkp["by_phenotype"]["WHRadjBMI"]["beta"]) if "WHRadjBMI" in cmdkp["by_phenotype"] else None,
            "T2D": (cmdkp["by_phenotype"]["T2D"]["pValue"], cmdkp["by_phenotype"]["T2D"]["beta"]) if "T2D" in cmdkp["by_phenotype"] else None,
            "CAD": (cmdkp["by_phenotype"]["CAD"]["pValue"], cmdkp["by_phenotype"]["CAD"]["beta"]) if "CAD" in cmdkp["by_phenotype"] else None,
        }
        print(f"  {label:26s} pos38={ens.get('start')} HDL={c2_cmp[label]['HDL']} WHR={c2_cmp[label]['WHRadjBMI']} T2D={c2_cmp[label]['T2D']}", flush=True)
    report["check_C2_hml2_00008_ddx55"] = {"variants": c2_cmp, "gtex_v10_audit": c2_gtex}

    # =========================================================================
    # CHECK C3: HML2_SCAN_00020 (chr6:160.85 Mb, rs2465863) vs canonical LPA leads
    # =========================================================================
    print("\n=== CHECK C3: HML2_SCAN_00020 (rs2465863) vs canonical LPA leads ===", flush=True)
    c3_cmp = {}
    for label, rsid in [
        ("HML2_00020_tag", "rs2465863"),
        ("LPA_lead_rs10455872", "rs10455872"),
        ("LPA_pI4399M_rs3798220", "rs3798220"),
        ("SLC22A3_LPAL2_rs2048327", "rs2048327"),
    ]:
        ens = lookup_ensembl_alleles(rsid, build=38)
        cmdkp = query_cmdkp_smart(rsid)
        if "chrom" in ens and len(ens.get("alleles", [])) >= 2:
            extra_pax_variants.append(("HML2_SCAN_00020_chr6", label, f"chr{ens['chrom']}", ens["start"], rsid, ens["alleles"][0], ens["alleles"][1]))
        lpa = cmdkp["by_phenotype"].get("LipoproteinA")
        cad = cmdkp["by_phenotype"].get("CAD")
        chol = cmdkp["by_phenotype"].get("CHOL")
        c3_cmp[label] = {
            "rsid": rsid,
            "pos38": ens.get("start"),
            "LipoproteinA": (lpa["pValue"], lpa["beta"]) if lpa else None,
            "CAD": (cad["pValue"], cad["beta"]) if cad else None,
            "CHOL": (chol["pValue"], chol["beta"]) if chol else None,
        }
        print(f"  {label:26s} pos38={ens.get('start')} LpA={c3_cmp[label]['LipoproteinA']} CAD={c3_cmp[label]['CAD']}", flush=True)
    # Also check OT credible sets for rs2465863
    ens6 = lookup_ensembl_alleles("rs2465863", build=38)
    vid38_chr6 = f"6_{ens6['start']}_{ens6['alleles'][0]}_{ens6['alleles'][1]}"
    ot_chr6 = query_ot_variant(vid38_chr6)
    if not ot_chr6.get("found"):
        vid38_chr6 = f"6_{ens6['start']}_{ens6['alleles'][1]}_{ens6['alleles'][0]}"
        ot_chr6 = query_ot_variant(vid38_chr6)
    c3_ot = [
        {"trait": c["trait"], "studyId": c["studyId"], "query_p": c["query_p"], "query_pip": c["query_pip"], "lead_rsid": c["lead_rsid"], "lead_pos": c["lead_pos"], "cs_size": c["cs_size"]}
        for c in sorted([c for c in ot_chr6.get("credible_sets", []) if c["studyType"] == "gwas"], key=lambda x: x["query_p"] or 1.0)[:8]
    ]
    for c in c3_ot[:5]:
        print(f"    OT CS rs2465863: {str(c['trait'])[:35]:35s} P={c['query_p']} PIP={c['query_pip']} lead={c['lead_rsid']}@{c['lead_pos']} cs={c['cs_size']}", flush=True)
    report["check_C3_hml2_00020_lpa"] = {"variants": c3_cmp, "ot_gwas_cs_rs2465863": c3_ot}

    # =========================================================================
    # CHECK C4: POLYLTR_LTR36_chr18 (rs12373221) & CURATED_PNMA8B (rs11670534) OT + GTEx
    # =========================================================================
    print("\n=== CHECK C4: POLYLTR_LTR36_chr18 (DLGAP1) & CURATED_PNMA8B ===", flush=True)
    ens18 = lookup_ensembl_alleles("rs12373221", build=38)
    vid38_chr18 = f"18_{ens18['start']}_A_C"
    ot_chr18 = query_ot_variant(vid38_chr18)
    if not ot_chr18.get("found"):
        vid38_chr18 = f"18_{ens18['start']}_C_A"
        ot_chr18 = query_ot_variant(vid38_chr18)
    dlgap1_id = gtex_lookup_gencode_id("DLGAP1")
    c4_gtex = []
    if dlgap1_id:
        for tis in ["Whole_Blood", "Brain_Cerebellum", "Brain_Cortex", "Artery_Tibial", "Nerve_Tibial"]:
            r = gtex_eqtl_peak_audit("DLGAP1", dlgap1_id, tis, 4813632, f"chr18_{ens18['start']}_A_C_b38", "rs12373221", kind="eQTL")
            if r.get("n_sig", 0) > 0:
                c4_gtex.append(r)
                print(
                    f"    GTEx eQTL DLGAP1 @ {tis:20s}: lead={r['lead_snpId']}({r['lead_dist_bp']}bp, P={r['lead_pval']:.2e}) "
                    f"rs12373221 rank={r['query_rank']}/{r['n_sig']} P={r['query_pval']} gap={r['log10_gap']}",
                    flush=True,
                )
    ot_pnma = query_ot_variant("19_46500648_C_T")
    if not ot_pnma.get("found"):
        ens_p = lookup_ensembl_alleles("rs11670534", build=38)
        ot_pnma = query_ot_variant(f"19_{ens_p['start']}_C_T")
    print(f"    PNMA8B OT found={ot_pnma.get('found')} n_cs={ot_pnma.get('n_cs_total')}", flush=True)
    for c in [c for c in ot_pnma.get("credible_sets", []) if c["studyType"] == "gwas"][:5]:
        print(f"    PNMA8B OT GWAS: {c['trait']} P={c['query_p']} PIP={c['query_pip']} cs={c['cs_size']}", flush=True)
    report["check_C4_ltr36_and_pnma8b"] = {
        "ltr36_ot_gwas": [{k: v for k, v in c.items() if k != "locus_variants"} for c in ot_chr18.get("credible_sets", [])],
        "ltr36_gtex_dlgap1": c4_gtex,
        "pnma8b_ot_gwas": [{k: v for k, v in c.items() if k != "locus_variants"} for c in ot_pnma.get("credible_sets", []) if c["studyType"] == "gwas"],
    }

    # Add chr15 comparison peaks to extra_pax_variants too!
    for label, rsid, vid38, ref_alt in chr15_variants:
        parts = vid38.split("_")
        extra_pax_variants.append(("HML2_SCAN_00010", label, f"chr{parts[0]}", int(parts[1]), rsid, parts[2], parts[3]))
    # Add chr4 CAD/PlatCount/PDE5A CS variants from Open Targets!
    for c in chr4_gwas_cs + chr4_qtl_cs:
        trait_str = str(c.get("trait") or c.get("gene") or "")
        if any(k in trait_str.lower() for k in ("coronary", "ischemic", "diastolic", "platelet", "pde5a", "c4orf3", "mad2l1")):
            for lv in c.get("locus_variants", []):
                if lv.get("vid38"):
                    p = lv["vid38"].split("_")
                    extra_pax_variants.append(("LTR5_Hs_chr4_platelet", f"OT_CS:{trait_str[:30]}:pip={lv.get('pip')}", f"chr{p[0]}", int(p[1]), lv.get("rsid") or lv["vid38"], p[2], p[3]))

    # Write outputs
    out_json = OUT_DIR / "causal_peaks_and_confounders_audit.json"
    with out_json.open("w") as f:
        json.dump(report, f, indent=2)

    out_extra = OUT_DIR / "extra_comparator_variants_for_pax_ld.tsv"
    with out_extra.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["lead", "role", "chrom", "pos38", "rsid", "ref", "alt"])
        for row in extra_pax_variants:
            w.writerow(row)

    print(f"\nSaved {out_json} and {out_extra} ({len(extra_pax_variants)} comparator/CS variants).", flush=True)


if __name__ == "__main__":
    main()
