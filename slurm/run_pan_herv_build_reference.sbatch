#!/usr/bin/env bash
#SBATCH --job-name=pan_herv_ref_v1
#SBATCH --partition=preempt
#SBATCH --qos=preempt
#SBATCH --requeue
#SBATCH --exclude=pax073
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_ref_v1_%j.out
#SBATCH --error=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_ref_v1_%j.err

set -euo pipefail

PROJ="/cluster/tufts/coffinlab/dworst01/pan_herv_project"
CODE="$PROJ/code"
GEN="$PROJ/generations/prod_754hap_functional_20261212"
R23="$PROJ/generations/prod_754hap_r2r3_20261211/published"
R3D="$PROJ/generations/prod_754hap_r3delta_20261212/published/GRCh38"
OUT="$PROJ/releases/pan_herv_reference_v1.0"

PY_STAT="/cluster/tufts/coffinlab/dworst01/condaenv/snv_association_and_correlation_env/bin/python"
BCFTOOLS="/cluster/tufts/coffinlab/dworst01/condaenv/bcftools_env/bin/bcftools"
BGZIP="/cluster/tufts/coffinlab/dworst01/condaenv/bcftools_env/bin/bgzip"
TABIX="/cluster/tufts/coffinlab/dworst01/condaenv/bcftools_env/bin/tabix"

export PYTHONPATH="$CODE:${PYTHONPATH:-}"
mkdir -p "$OUT" "$PROJ/logs"

echo "[$(date -Is)] Building Pan-HERV Reference v1.0 into $OUT on $(hostname)..."

"$PY_STAT" -m pan_herv.release.build_popgen_reference \
  --donor-metadata "$GEN/panel/donor_metadata_377.tsv" \
  --donor-poly-burdens "$GEN/panel/donor_poly_burdens_377.tsv" \
  --clean-donor-burden "$R23/GRCh38_clean_v2/pan_herv_clean_donor_burden_GRCh38.tsv" \
  --clean-locus-summary "$R23/GRCh38_clean_v2/pan_herv_clean_locus_summary_GRCh38.tsv" \
  --v1-locus-summary "$R23/GRCh38/pan_herv_locus_summary_GRCh38.tsv" \
  --r3delta-locus-summary "$R3D/pan_herv_locus_summary_GRCh38.tsv" \
  --main-catalog "$PROJ/catalog/production_all_retro_and_polyltr_GRCh38.tsv" \
  --r3delta-catalog "$PROJ/catalog/r3_netnew_delta_GRCh38.tsv" \
  --hml2-clusters "$R23/GRCh38/hml2_scan_clustered_loci_GRCh38.tsv" \
  --traits-catalog "$GEN/panel/polymorphic_traits_catalog.tsv" \
  --hap-genotypes "$GEN/panel/haplotype_genotypes_754.tsv.gz" \
  --donor-dosage "$GEN/panel/donor_dosage_377.tsv.gz" \
  --best-markers "$GEN/ld_gwas_eqtl/best_marker_snps_per_trait.tsv" \
  --gwas-hits "$GEN/ld_gwas_eqtl/gwas_catalog_hits_all.tsv" \
  --mage-eqtl-hits "$GEN/ld_gwas_eqtl/mage_finemapped_eqtl_hits.tsv" \
  --mage-sqtl-hits "$GEN/ld_gwas_eqtl/mage_finemapped_sqtl_hits.tsv" \
  --direct-mage-hits "$GEN/direct_expr_pheno/direct_mage_ciseqtl_hits.tsv" \
  --fire-results "$GEN/epigenome/fiberseq_fire_accessibility_results.tsv" \
  --mc5-summary "$GEN/epigenome/hprc_5mc_methylation_summary.tsv" \
  --hic-summary "$GEN/epigenome/hprc_hic_insulation_summary.tsv" \
  --kinnex-summary "$GEN/epigenome/hprc_kinnex_hap_expression_summary.tsv" \
  --sololtr-purity "$GEN/mechanistic_20261212/laneM1_sololtr_purity/sololtr_purity_audit_217.tsv" \
  --c1-127-atlas "$GEN/computational_proofs_20261212/jobC1_127sololtr_epigenome/canonical_127_sololtr_epigenome_gtex_atlas.tsv" \
  --outdir "$OUT"

# Convert standard gzip VCF & BED9 to BGZF + tabix indexes and validate VCF with bcftools!
VCF="$OUT/genomic_tracks/pan_herv_v1.0_polymorphic_traits_GRCh38.vcf.gz"
BED="$OUT/genomic_tracks/pan_herv_v1.0_all_loci_GRCh38.bed.gz"

if [[ -x "$BGZIP" && -x "$TABIX" ]]; then
  zcat "$VCF" | "$BGZIP" -c > "${VCF}.bgz" && mv "${VCF}.bgz" "$VCF"
  "$TABIX" -f -p vcf "$VCF"
  zcat "$BED" | "$BGZIP" -c > "${BED}.bgz" && mv "${BED}.bgz" "$BED"
  "$TABIX" -f -S 1 -p bed "$BED"
  echo "[ref] BGZF + Tabix indexed VCF & BED9 successfully."
fi

if [[ -x "$BCFTOOLS" ]]; then
  "$BCFTOOLS" stats "$VCF" | grep -E "^SN" > "$OUT/genomic_tracks/vcf_bcftools_validation_stats.txt"
  cat "$OUT/genomic_tracks/vcf_bcftools_validation_stats.txt"
fi

echo "[$(date -Is)] Finished Pan-HERV Reference v1.0 build cleanly."
