#!/usr/bin/env python3
"""Synthesize multi-omic functional evidence across all pan_herv Stage 1-4 outputs.

Produces:
  - multiomic_convergent_loci.tsv: Unified per-trait evidence table integrating
      (1) 1KGP ancestry-aware LD taggability & GWAS Catalog hits (P <= 5e-8)
      (2) MAGE fine-mapped eQTL & sQTL credible-set overlaps
      (3) Direct individual-level MAGE cis-eQTL & cellular phenotype hits
      (4) HPRC v2 Fiber-seq FIRE chromatin accessibility & within-het ASCA
      (5) HPRC Epigenome native-lifted PacBio 5mC methylation (internal & flanking)
      (6) HPRC Epigenome Hi-C TAD insulation & boundary shifts
      (7) HPRC Epigenome haplotype-specific Kinnex/Iso-Seq RNA expression
  - multiomic_headline_summary.json: Machine-readable headline counts & top hits per modality.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence


def open_text(path: str):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else open(path, "r", encoding="utf-8", errors="replace")


def load_tsv(path: str) -> List[dict]:
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    with open_text(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pf(v: str, default: float = float("nan")) -> float:
    if v is None or v == "" or v.upper() == "NA":
        return default
    try:
        return float(v)
    except ValueError:
        return default


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Synthesize multi-omic functional discoveries across pan_herv outputs.")
    ap.add_argument("--base-dir", required=True, help="Root of prod_754hap_functional_20261212")
    ap.add_argument("--outdir", default="")
    args = ap.parse_args(argv)

    base = args.base_dir
    outdir = args.outdir or os.path.join(base, "synthesis")
    os.makedirs(outdir, exist_ok=True)

    traits = {r["trait_id"]: r for r in load_tsv(os.path.join(base, "panel/polymorphic_traits_catalog.tsv"))}
    best_tags = {r["trait_id"]: r for r in load_tsv(os.path.join(base, "ld_gwas_eqtl/best_marker_snps_per_trait.tsv"))}
    gwas_rows = load_tsv(os.path.join(base, "ld_gwas_eqtl/gwas_catalog_hits_all.tsv"))
    eqtl_rows = load_tsv(os.path.join(base, "ld_gwas_eqtl/mage_finemapped_eqtl_hits.tsv"))
    sqtl_rows = load_tsv(os.path.join(base, "ld_gwas_eqtl/mage_finemapped_sqtl_hits.tsv"))
    direct_mage = load_tsv(os.path.join(base, "direct_expr_pheno/direct_mage_ciseqtl_hits.tsv"))
    direct_pheno = load_tsv(os.path.join(base, "direct_expr_pheno/direct_phenotype_locus_hits.tsv"))
    fire_rows = {r["trait_id"]: r for r in load_tsv(os.path.join(base, "epigenome/fiberseq_fire_accessibility_results.tsv"))}
    meth_rows = {r["trait_id"]: r for r in load_tsv(os.path.join(base, "epigenome/hprc_5mc_methylation_summary.tsv"))}
    hic_rows = {r["trait_id"]: r for r in load_tsv(os.path.join(base, "epigenome/hprc_hic_insulation_summary.tsv"))}
    kinnex_rows = {r["trait_id"]: r for r in load_tsv(os.path.join(base, "epigenome/hprc_kinnex_hap_expression_summary.tsv"))}

    # Index multi-row evidence per trait
    gwas_by_tid: Dict[str, List[dict]] = defaultdict(list)
    for r in gwas_rows:
        if r.get("gw_sig_5e8") == "1":
            gwas_by_tid[r["trait_id"]].append(r)

    eqtl_by_tid: Dict[str, List[dict]] = defaultdict(list)
    for r in eqtl_rows:
        eqtl_by_tid[r["trait_id"]].append(r)

    sqtl_by_tid: Dict[str, List[dict]] = defaultdict(list)
    for r in sqtl_rows:
        sqtl_by_tid[r["trait_id"]].append(r)

    dmage_by_tid: Dict[str, List[dict]] = defaultdict(list)
    for r in direct_mage:
        if pf(r.get("q_bh_all", "1"), 1.0) < 0.10 or pf(r.get("q_bh_category", "1"), 1.0) < 0.10 or pf(r.get("pval_full", "1"), 1.0) < 1e-4:
            dmage_by_tid[r["trait_id"]].append(r)

    dpheno_by_tid: Dict[str, List[dict]] = defaultdict(list)
    for r in direct_pheno:
        if pf(r.get("q_bh_pheno", "1"), 1.0) < 0.10 or pf(r.get("pval", "1"), 1.0) < 1e-3:
            dpheno_by_tid[r["trait_id"]].append(r)

    unified: List[dict] = []
    for tid, tr in traits.items():
        bt = best_tags.get(tid, {})
        gw = sorted(gwas_by_tid.get(tid, []), key=lambda x: (-pf(x.get("r2_anc_resid", "0"), 0.0), pf(x.get("gwas_pval", "1"), 1.0)))
        eq = sorted(eqtl_by_tid.get(tid, []), key=lambda x: (-pf(x.get("r2_anc_resid", "0"), 0.0), -pf(x.get("mage_variant_pip", "0"), 0.0)))
        sq = sorted(sqtl_by_tid.get(tid, []), key=lambda x: -pf(x.get("r2_anc_resid", "0"), 0.0))
        dm = sorted(dmage_by_tid.get(tid, []), key=lambda x: pf(x.get("pval_full", "1"), 1.0))
        dp = sorted(dpheno_by_tid.get(tid, []), key=lambda x: pf(x.get("pval", "1"), 1.0))
        fr = fire_rows.get(tid, {})
        mr = meth_rows.get(tid, {})
        hr = hic_rows.get(tid, {})
        kr = kinnex_rows.get(tid, {})

        modalities: List[str] = []
        if any(x.get("ld_tier") in ("GOLD_LD_08", "SUPERPOP_LD_08") for x in gw):
            modalities.append("GWAS_LD08")
        elif gw:
            modalities.append("GWAS_LD06")
        if any(x.get("ld_tier") in ("GOLD_LD_08", "SUPERPOP_LD_08") for x in eq):
            modalities.append("MAGE_eQTL_CS")
        if any(x.get("ld_tier") in ("GOLD_LD_08", "SUPERPOP_LD_08") for x in sq):
            modalities.append("MAGE_sQTL_CS")
        if any(pf(x.get("q_bh_all", "1"), 1.0) < 0.05 or pf(x.get("q_bh_category", "1"), 1.0) < 0.05 for x in dm):
            modalities.append("DIRECT_MAGE_eQTL")
        if any(pf(x.get("q_bh_pheno", "1"), 1.0) < 0.10 for x in dp):
            modalities.append("DIRECT_CELL_PHENO")
        if fr and (
            pf(fr.get("q_bh_diploid_exact", "1"), 1.0) < 0.05
            or pf(fr.get("q_bh_diploid_flank", "1"), 1.0) < 0.05
            or pf(fr.get("q_bh_het_asca", "1"), 1.0) < 0.05
            or int(fr.get("n_het_haplotype_distinct_fire", "0") or 0) >= 3
        ):
            modalities.append("FIRE_CHROMATIN")
        if mr and (
            pf(mr.get("q_bh_dip_flank", "1"), 1.0) < 0.05
            or pf(mr.get("q_bh_dip_internal", "1"), 1.0) < 0.05
            or pf(mr.get("q_bh_flank", "1"), 1.0) < 0.05
            or pf(mr.get("q_bh_internal", "1"), 1.0) < 0.05
            or pf(mr.get("q_bh_het_flank", "1"), 1.0) < 0.05
        ):
            modalities.append("5MC_METHYLATION")
        if hr and pf(hr.get("q_bh_insul", "1"), 1.0) < 0.10:
            modalities.append("HIC_INSULATION")
        if kr and (
            pf(kr.get("q_bh_dip_int", "1"), 1.0) < 0.05
            or pf(kr.get("q_bh_dip_flk", "1"), 1.0) < 0.05
            or pf(kr.get("q_bh_int_spec", "1"), 1.0) < 0.05
            or pf(kr.get("q_bh_flk_spec", "1"), 1.0) < 0.05
        ):
            modalities.append("KINNEX_HAP_RNA")

        if not modalities and tr.get("panel_tier") != "flagship_rare":
            continue

        top_gw_traits = "; ".join(list(dict.fromkeys(x["gwas_trait"] for x in gw))[:4])
        top_eq_genes = "; ".join(list(dict.fromkeys(f"{x['mage_gene_symbol']}(PIP={x['mage_variant_pip']},r2={x['r2_anc_resid']})" for x in eq))[:4])
        top_sq_genes = "; ".join(list(dict.fromkeys(f"{x['mage_gene_symbol']}(r2={x['r2_anc_resid']})" for x in sq))[:4])
        top_dm_genes = "; ".join(list(dict.fromkeys(f"{x['target_gene_symbol']}(b={x['beta_full']},q={x['q_bh_all']})" for x in dm))[:3])

        unified.append({
            "trait_id": tid,
            "locus_id": tr["locus_id"],
            "trait_category": tr["trait_category"],
            "element_class": tr["element_class"],
            "family": tr["family"],
            "subfamily": tr["subfamily"],
            "gencode_v41_gene": tr["gencode_v41_gene"],
            "chrom": tr["chrom"],
            "start": tr["start"],
            "end": tr["end"],
            "af_allele1": tr["af_allele1"],
            "allele1_def": tr["allele1_def"],
            "n_modalities": len(modalities),
            "modalities": ",".join(modalities),
            "best_tag_tier": bt.get("tag_tier", "NA"),
            "best_tag_r2_resid": bt.get("r2_anc_resid", "NA"),
            "gwas_n_gwsig": len(gw),
            "gwas_top_rsid": gw[0]["marker_rsid"] if gw else "NA",
            "gwas_top_r2_resid": gw[0]["r2_anc_resid"] if gw else "NA",
            "gwas_top_concordance": gw[0]["risk_concordance"] if gw else "NA",
            "gwas_top_pval": gw[0]["gwas_pval"] if gw else "NA",
            "gwas_top_traits": top_gw_traits or "NA",
            "mage_eqtl_cs_genes": top_eq_genes or "NA",
            "mage_sqtl_cs_genes": top_sq_genes or "NA",
            "direct_mage_top": top_dm_genes or "NA",
            "fire_rho_dip_exact": fr.get("rho_diploid_exact", "NA"),
            "fire_q_dip_exact": fr.get("q_bh_diploid_exact", "NA"),
            "fire_rho_dip_flank": fr.get("rho_diploid_flank", "NA"),
            "fire_q_dip_flank": fr.get("q_bh_diploid_flank", "NA"),
            "fire_het_distinct": fr.get("n_het_haplotype_distinct_fire", "NA"),
            "fire_q_het_asca": fr.get("q_bh_het_asca", "NA"),
            "meth_rho_dip_internal": mr.get("rho_dip_internal", "NA"),
            "meth_q_dip_internal": mr.get("q_bh_dip_internal", "NA"),
            "meth_delta_flank": mr.get("delta_5mc_flank", "NA"),
            "meth_rho_dip_flank": mr.get("rho_dip_flank", "NA"),
            "meth_q_dip_flank": mr.get("q_bh_dip_flank", "NA"),
            "meth_het_delta_flank": mr.get("het_delta_5mc_flank", "NA"),
            "hic_rho": hr.get("spearman_rho_insul", "NA"),
            "hic_q": hr.get("q_bh_insul", "NA"),
            "kinnex_int_a1": kr.get("mean_int_comb_a1", "NA"),
            "kinnex_q_int": kr.get("q_bh_int_spec", "NA"),
            "kinnex_q_flk": kr.get("q_bh_flk_spec", "NA"),
        })

    unified.sort(key=lambda r: (-r["n_modalities"], -r["gwas_n_gwsig"], r["trait_category"], r["trait_id"]))
    out_tsv = os.path.join(outdir, "multiomic_convergent_loci.tsv")
    if unified:
        with open(out_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(unified[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(unified)

    summary = {
        "n_total_functional_hits": len(unified),
        "n_convergent_2plus_modalities": sum(1 for r in unified if r["n_modalities"] >= 2),
        "n_convergent_3plus_modalities": sum(1 for r in unified if r["n_modalities"] >= 3),
        "by_modality": dict(Counter(m for r in unified for m in r["modalities"].split(",") if m)),
        "by_category_2plus": dict(Counter(r["trait_category"] for r in unified if r["n_modalities"] >= 2)),
    }
    with open(os.path.join(outdir, "multiomic_headline_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
