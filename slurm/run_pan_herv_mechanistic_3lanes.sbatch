#!/usr/bin/env bash
#SBATCH --job-name=pan_herv_mech
#SBATCH --partition=preempt
#SBATCH --qos=preempt
#SBATCH --requeue
#SBATCH --exclude=pax073
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_mech_%x_%j.out
#SBATCH --error=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_mech_%x_%j.err

set -euo pipefail

PROJ="/cluster/tufts/coffinlab/dworst01/pan_herv_project"
CODE="$PROJ/code"
GEN="$PROJ/generations/prod_754hap_functional_20261212"
EXT="$PROJ/generations/prod_754hap_r2r3_20261211/extraction/GRCh38/combined_extraction_manifest_GRCh38.tsv"
VCF_DIR="/cluster/tufts/coffinlab/dworst01/HML2_project/1kgp_comparison/vcf_downloads"
FINP="$PROJ/functional_inputs"
OUTBASE="$GEN/mechanistic_20261212"

PY_STAT="/cluster/tufts/coffinlab/dworst01/condaenv/snv_association_and_correlation_env/bin/python"
BCFTOOLS="/cluster/tufts/coffinlab/dworst01/condaenv/bcftools_env/bin/bcftools"

export PYTHONPATH="$CODE:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

LANE="${LANE:?Must set LANE=M1|M2|M3}"
mkdir -p "$OUTBASE" "$PROJ/logs"

echo "[$(date -Is)] Starting Mechanistic LANE=${LANE} on $(hostname) (CPUs=${SLURM_CPUS_PER_TASK:-4})"

if [[ "$LANE" == "M1" ]]; then
  "$PY_STAT" -m pan_herv.functional.audit_all_sololtr_purity \
    --traits-catalog "$GEN/panel/polymorphic_traits_catalog.tsv" \
    --extraction-manifest "$EXT" \
    --gwas-hits "$GEN/ld_gwas_eqtl/gwas_catalog_hits_all.tsv" \
    --eqtl-hits "$GEN/ld_gwas_eqtl/mage_finemapped_eqtl_hits.tsv" \
    --sqtl-hits "$GEN/ld_gwas_eqtl/mage_finemapped_sqtl_hits.tsv" \
    --meth-summary "$GEN/epigenome/hprc_5mc_methylation_summary.tsv" \
    --outdir "$OUTBASE/laneM1_sololtr_purity"

elif [[ "$LANE" == "M2" ]]; then
  "$PY_STAT" -m pan_herv.functional.mechanistic_gtex_sqtl_protein \
    --best-markers "$GEN/ld_gwas_eqtl/best_marker_snps_per_trait.tsv" \
    --sqtl-hits "$GEN/ld_gwas_eqtl/mage_finemapped_sqtl_hits.tsv" \
    --mage-sqtl-fm "$FINP/mage/sQTL_finemapping.geneMerged.significantAssociations.MAGE.v1.0.txt.gz" \
    --mage-bed "$FINP/mage/inverse_normal_TMM.filtered.TSS.MAGE.v1.0.bed.gz" \
    --mage-covs "$FINP/mage/eQTL_covariates.tab.gz" \
    --mage-meta "$FINP/mage/sample.metadata.MAGE.v1.0.txt" \
    --kgp-ped "$FINP/kgp_meta/1kgp_3202_ped_pop.txt" \
    --vcf-dir "$VCF_DIR" \
    --bcftools-bin "$BCFTOOLS" \
    --outdir "$OUTBASE/laneM2_gtex_encode_protein"

elif [[ "$LANE" == "M3" ]]; then
  "$PY_STAT" -m pan_herv.functional.mechanistic_epigenome_footprint \
    --traits-catalog "$GEN/panel/polymorphic_traits_catalog.tsv" \
    --hap-genotypes "$GEN/panel/haplotype_genotypes_754.tsv.gz" \
    --donor-metadata "$GEN/panel/donor_metadata_377.tsv" \
    --lifted-obs "$GEN/epigenome/hprc_5mc_haplotype_observations.tsv.gz" \
    --outdir "$OUTBASE/laneM3_epigenome_footprints"

else
  echo "Unknown LANE=${LANE}" >&2
  exit 1
fi

echo "[$(date -Is)] Finished Mechanistic LANE=${LANE} cleanly."
