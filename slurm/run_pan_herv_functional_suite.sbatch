#!/bin/bash
#SBATCH --job-name=pan_herv_func
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:30:00
#SBATCH --exclude=pax073
#SBATCH --output=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_func_%j.out
#SBATCH --error=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_func_%j.err

set -euo pipefail

PROJ=/cluster/tufts/coffinlab/dworst01/pan_herv_project
CODE=$PROJ/code
FIN=$PROJ/functional_inputs
OUT=$PROJ/generations/prod_754hap_functional_20261212
mkdir -p "$OUT/panel" "$OUT/ld_gwas_eqtl" "$OUT/direct_expr_pheno" "$OUT/epigenome" "$PROJ/logs"

PY_STAT=/cluster/tufts/coffinlab/dworst01/condaenv/snv_association_and_correlation_env/bin/python
PY_PANG=/cluster/tufts/coffinlab/dworst01/condaenv/pangenome_analysis/bin/python
PY_DEEP=/cluster/tufts/coffinlab/dworst01/condaenv/deepTools_env/bin/python

export PYTHONPATH="$CODE:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=2
export OMP_NUM_THREADS=2

# Choose Python with both scipy AND HTTPS-enabled pysam (check at runtime!)
PY_HTTPS_STAT="$PY_STAT"
if ! "$PY_STAT" -c "import pysam, scipy; tb=pysam.TabixFile('https://hprc-epigenome.s3.us-east-2.amazonaws.com/samples/HG00097/hg38.hic.insulation.bedgraph.gz'); tb.close()" 2>/dev/null; then
  echo "[func] NOTE: snv_association env pysam lacks HTTPS; checking newest_python..."
  PY_NEW=/cluster/tufts/coffinlab/dworst01/condaenv/newest_python/bin/python
  if "$PY_NEW" -c "import pysam, scipy; tb=pysam.TabixFile('https://hprc-epigenome.s3.us-east-2.amazonaws.com/samples/HG00097/hg38.hic.insulation.bedgraph.gz'); tb.close()" 2>/dev/null; then
    PY_HTTPS_STAT="$PY_NEW"
  else
    echo "[func] WARNING: falling back to pangenome_analysis + scipy site-packages bridge"
    SCIPY_SITE=$("$PY_STAT" -c "import scipy, os; print(os.path.dirname(os.path.dirname(scipy.__file__)))")
    PY_HTTPS_STAT="$PY_PANG"
    export SCIPY_BRIDGE="$SCIPY_SITE"
  fi
fi
echo "[func] PY_STAT=$PY_STAT  PY_HTTPS_STAT=$PY_HTTPS_STAT  PY_DEEP=$PY_DEEP"

STAGE="${STAGE:-all}"

if [[ "$STAGE" == "all" || "$STAGE" == "1" ]]; then
  echo "=== STAGE 1: BUILD POLYMORPHIC GENOTYPE PANEL ($(date)) ==="
  "$PY_PANG" -m pan_herv.functional.build_genotype_panel \
    --clean-locus-summary "$PROJ/generations/prod_754hap_r2r3_20261211/published/GRCh38_clean_v2/pan_herv_clean_locus_summary_GRCh38.tsv" \
    --clean-pfam-orfs "$PROJ/generations/prod_754hap_r2r3_20261211/published/GRCh38_clean_v2/pan_herv_clean_pfam_orfs_GRCh38.tsv.gz" \
    --clean-donor-burden "$PROJ/generations/prod_754hap_r2r3_20261211/published/GRCh38_clean_v2/pan_herv_clean_donor_burden_GRCh38.tsv" \
    --v1-orf-records "$PROJ/generations/prod_754hap_r2r3_20261211/published/GRCh38/pan_herv_orf_records_GRCh38.tsv" \
    --v1-locus-summary "$PROJ/generations/prod_754hap_r2r3_20261211/published/GRCh38/pan_herv_locus_summary_GRCh38.tsv" \
    --r3delta-orf-records "$PROJ/generations/prod_754hap_r3delta_20261212/published/GRCh38/pan_herv_orf_records_GRCh38.tsv" \
    --r3delta-catalog "$PROJ/catalog/r3_netnew_delta_GRCh38.tsv" \
    --main-catalog "$PROJ/catalog/production_all_retro_and_polyltr_GRCh38.tsv" \
    --hml2-clusters "$PROJ/generations/prod_754hap_r2r3_20261211/published/GRCh38/hml2_scan_clustered_loci_GRCh38.tsv" \
    --hml2-hits "$PROJ/generations/prod_754hap_r2r3_20261211/published/GRCh38/hml2_scan_all_hits_GRCh38.tsv" \
    --kgp-ped "$FIN/kgp_meta/1kgp_3202_ped_pop.txt" \
    --kgp-vcf-chr22 "/cluster/tufts/coffinlab/dworst01/HML2_project/1kgp_comparison/vcf_downloads/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz" \
    --mage-meta "$FIN/mage/sample.metadata.MAGE.v1.0.txt" \
    --pheno-dir "$FIN/phenotypes" \
    --epigenome-samples-json "$FIN/epigenome_sample_sets.json" \
    --outdir "$OUT/panel"
fi

if [[ "$STAGE" == "all" || "$STAGE" == "2" ]]; then
  echo "=== STAGE 2: 1KGP MARKER-SNP LD + GWAS CATALOG + MAGE FINE-MAPPED eQTL/sQTL ($(date)) ==="
  CHROMS_ARG=()
  OUT_LD="$OUT/ld_gwas_eqtl"
  if [[ -n "${CHROMS:-}" ]]; then
    CHROMS_ARG=(--chroms "$CHROMS")
    OUT_LD="$OUT/ld_gwas_eqtl/shards/${SHARD_TAG:-shard}"
    mkdir -p "$OUT_LD"
  fi
  "$PY_PANG" -m pan_herv.functional.ld_gwas_eqtl_screen \
    --traits-catalog "$OUT/panel/polymorphic_traits_catalog.tsv" \
    --donor-dosage "$OUT/panel/donor_dosage_377.tsv.gz" \
    --donor-metadata "$OUT/panel/donor_metadata_377.tsv" \
    --vcf-dir "/cluster/tufts/coffinlab/dworst01/HML2_project/1kgp_comparison/vcf_downloads" \
    --gwas-tsv "$FIN/gwas/gwas-catalog-download-associations-alt-full.tsv" \
    --mage-eqtl "$FIN/mage/eQTL_finemapping.significantAssociations.MAGE.v1.0.txt.gz" \
    --mage-sqtl "$FIN/mage/sQTL_finemapping.geneMerged.significantAssociations.MAGE.v1.0.txt.gz" \
    --bcftools-bin "/cluster/tufts/coffinlab/dworst01/condaenv/bcftools_env/bin/bcftools" \
    "${CHROMS_ARG[@]}" \
    --outdir "$OUT_LD"
fi

if [[ "$STAGE" == "2merge" ]]; then
  echo "=== STAGE 2 MERGE SHARDS ($(date)) ==="
  "$PY_PANG" - << "PY"
import csv, glob, json, os
from collections import Counter, defaultdict

out_ld = "/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_functional_20261212/ld_gwas_eqtl"
shard_dirs = sorted(glob.glob(os.path.join(out_ld, "shards", "*")))
for fname in ["best_marker_snps_per_trait.tsv", "gwas_catalog_hits_all.tsv", "mage_finemapped_eqtl_hits.tsv", "mage_finemapped_sqtl_hits.tsv"]:
    hdr = None
    rows = []
    for sd in shard_dirs:
        p = os.path.join(sd, fname)
        if not os.path.exists(p) or os.path.getsize(p) == 0:
            continue
        with open(p) as f:
            r = csv.reader(f, delimiter="\t")
            h = next(r, None)
            if not h:
                continue
            if hdr is None:
                hdr = h
            for row in r:
                rows.append(row)
    with open(os.path.join(out_ld, fname), "w", newline="") as f:
        if hdr:
            w = csv.writer(f, delimiter="\t")
            w.writerow(hdr)
            w.writerows(rows)

def read_dicts(fname):
    p = os.path.join(out_ld, fname)
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        return []
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))

best_tags = read_dicts("best_marker_snps_per_trait.tsv")
gwas_rows = read_dicts("gwas_catalog_hits_all.tsv")
eqtl_rows = read_dicts("mage_finemapped_eqtl_hits.tsv")
sqtl_rows = read_dicts("mage_finemapped_sqtl_hits.tsv")
tier_by_cat = defaultdict(Counter)
for r in best_tags:
    tier_by_cat[r["trait_category"]][r["tag_tier"]] += 1
gwas_sig = [r for r in gwas_rows if r.get("gw_sig_5e8") == "1"]
gwas_gold = [r for r in gwas_sig if r.get("ld_tier") == "GOLD_LD_08"]
eqtl_gold = [r for r in eqtl_rows if r.get("ld_tier") == "GOLD_LD_08"]
sqtl_gold = [r for r in sqtl_rows if r.get("ld_tier") == "GOLD_LD_08"]
summary = {
    "n_traits_tested": len(best_tags),
    "taggability_by_category": {k: dict(v) for k, v in tier_by_cat.items()},
    "gwas_hits_total_p1e6": len(gwas_rows),
    "gwas_hits_gwsig_5e8": len(gwas_sig),
    "gwas_unique_traits_gwsig_5e8": len({r["trait_id"] for r in gwas_sig}),
    "gwas_gold_ld08_gwsig_5e8_rows": len(gwas_gold),
    "gwas_gold_ld08_unique_retro_traits": len({r["trait_id"] for r in gwas_gold}),
    "gwas_gold_by_category": dict(Counter(r["trait_category"] for r in {r["trait_id"]: r for r in gwas_gold}.values())),
    "mage_eqtl_credible_hits_total": len(eqtl_rows),
    "mage_eqtl_gold_ld08_unique_retro_traits": len({r["trait_id"] for r in eqtl_gold}),
    "mage_eqtl_gold_unique_genes": len({r["mage_gene_symbol"] for r in eqtl_gold}),
    "mage_sqtl_credible_hits_total": len(sqtl_rows),
    "mage_sqtl_gold_ld08_unique_retro_traits": len({r["trait_id"] for r in sqtl_gold}),
    "mage_sqtl_gold_unique_genes": len({r["mage_gene_symbol"] for r in sqtl_gold}),
}
with open(os.path.join(out_ld, "ld_gwas_eqtl_summary.json"), "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
PY
fi

if [[ "$STAGE" == "all" || "$STAGE" == "3" ]]; then
  echo "=== STAGE 3: DIRECT MAGE cis-eQTL + CELLULAR PHENOTYPES ($(date)) ==="
  "$PY_STAT" -m pan_herv.functional.direct_expression_phenotype_screen \
    --traits-catalog "$OUT/panel/polymorphic_traits_catalog.tsv" \
    --donor-dosage "$OUT/panel/donor_dosage_377.tsv.gz" \
    --donor-burdens "$OUT/panel/donor_poly_burdens_377.tsv" \
    --donor-metadata "$OUT/panel/donor_metadata_377.tsv" \
    --mage-expr "$FIN/mage/inverse_normal_TMM.filtered.TSS.MAGE.v1.0.bed.gz" \
    --mage-cov "$FIN/mage/eQTL_covariates.tab.gz" \
    --mage-eqtl "$FIN/mage/eQTL_finemapping.significantAssociations.MAGE.v1.0.txt.gz" \
    --mage-sqtl "$FIN/mage/sQTL_finemapping.geneMerged.significantAssociations.MAGE.v1.0.txt.gz" \
    --outdir "$OUT/direct_expr_pheno"
fi

if [[ "$STAGE" == "all" || "$STAGE" == "4a" ]]; then
  echo "=== STAGE 4A: FIBER-SEQ FIRE CHROMATIN ACCESSIBILITY & ASCA ($(date)) ==="
  PYTHONPATH="$CODE:${SCIPY_BRIDGE:-}:${PYTHONPATH:-}" "$PY_HTTPS_STAT" -m pan_herv.functional.epigenome_chromatin_screen \
    --mode fire \
    --traits-catalog "$OUT/panel/polymorphic_traits_catalog.tsv" \
    --hap-genotypes "$OUT/panel/haplotype_genotypes_754.tsv.gz" \
    --donor-metadata "$OUT/panel/donor_metadata_377.tsv" \
    --fire-flank-bp 1500 \
    --outdir "$OUT/epigenome"
fi

if [[ "$STAGE" == "all" || "$STAGE" == "4b" ]]; then
  echo "=== STAGE 4B: HPRC EPIGENOME 5mC METHYLATION + Hi-C TAD INSULATION ($(date)) ==="
  PYTHONPATH="$CODE:${SCIPY_BRIDGE:-}:${PYTHONPATH:-}" "$PY_HTTPS_STAT" -m pan_herv.functional.epigenome_chromatin_screen \
    --mode methyl_hic \
    --traits-catalog "$OUT/panel/polymorphic_traits_catalog.tsv" \
    --hap-genotypes "$OUT/panel/haplotype_genotypes_754.tsv.gz" \
    --donor-metadata "$OUT/panel/donor_metadata_377.tsv" \
    --gwas-hits "$OUT/ld_gwas_eqtl/gwas_catalog_hits_all.tsv" \
    --eqtl-hits "$OUT/ld_gwas_eqtl/mage_finemapped_eqtl_hits.tsv" \
    --sqtl-hits "$OUT/ld_gwas_eqtl/mage_finemapped_sqtl_hits.tsv" \
    --fire-results "$OUT/epigenome/fiberseq_fire_accessibility_results.tsv" \
    --max-loci 120 \
    --max-samples 64 \
    --outdir "$OUT/epigenome"
fi

if [[ "$STAGE" == "all" || "$STAGE" == "4c" ]]; then
  echo "=== STAGE 4C: HPRC EPIGENOME HAPLOTYPE-SPECIFIC KINNEX RNA ($(date)) ==="
  "$PY_DEEP" -m pan_herv.functional.epigenome_chromatin_screen \
    --mode kinnex \
    --traits-catalog "$OUT/panel/polymorphic_traits_catalog.tsv" \
    --lifted-obs "$OUT/epigenome/hprc_5mc_haplotype_observations.tsv.gz" \
    --max-samples 48 \
    --outdir "$OUT/epigenome"
  echo "=== STAGE 5: MULTI-OMIC CONVERGENCE SYNTHESIS ($(date)) ==="
  "$PY_PANG" -m pan_herv.functional.synthesize_discoveries --base-dir "$OUT"
fi

echo "=== ALL FUNCTIONAL STAGES COMPLETED ($(date)) ==="
