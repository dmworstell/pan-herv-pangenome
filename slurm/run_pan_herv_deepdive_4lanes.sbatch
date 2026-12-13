#!/usr/bin/env bash
#SBATCH --job-name=pan_herv_dd
#SBATCH --partition=preempt
#SBATCH --qos=preempt
#SBATCH --requeue
#SBATCH --exclude=pax073
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_dd_%x_%j.out
#SBATCH --error=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_dd_%x_%j.err

set -euo pipefail

PROJ="/cluster/tufts/coffinlab/dworst01/pan_herv_project"
CODE="$PROJ/code"
GEN="$PROJ/generations/prod_754hap_functional_20261212"
EXT="$PROJ/generations/prod_754hap_r2r3_20261211/extraction/GRCh38/combined_extraction_manifest_GRCh38.tsv"
VCF_DIR="/cluster/tufts/coffinlab/dworst01/HML2_project/1kgp_comparison/vcf_downloads"
FINP="$PROJ/functional_inputs"
OUTBASE="$GEN/deepdive_20261212"

PY_STAT="/cluster/tufts/coffinlab/dworst01/condaenv/snv_association_and_correlation_env/bin/python"
PY_BW="/cluster/tufts/coffinlab/dworst01/condaenv/deepTools_env/bin/python"
BCFTOOLS="/cluster/tufts/coffinlab/dworst01/condaenv/bcftools_env/bin/bcftools"

export PYTHONPATH="$CODE:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

LANE="${LANE:?Must set LANE=A|B|C|D}"
mkdir -p "$OUTBASE" "$PROJ/logs"

echo "[$(date -Is)] Starting Deep-Dive LANE=${LANE} on $(hostname) (CPUs=${SLURM_CPUS_PER_TASK:-4})"

if [[ "$LANE" == "A" ]]; then
  GEUV_DIR="$FINP/geuvadis"
  GEUV_FILE="$GEUV_DIR/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz"
  mkdir -p "$GEUV_DIR"
  if ! gzip -t "$GEUV_FILE" 2>/dev/null; then
    echo "[laneA] Downloading clean GEUVADIS RPKM matrix via HTTP..."
    rm -f "$GEUV_FILE" "${GEUV_FILE}.tmp"
    curl -fL --retry 3 --retry-delay 5 --max-time 300 \
      -o "${GEUV_FILE}.tmp" \
      "http://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/GEUV/E-GEUV-1/analysis_results/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz"
    gzip -t "${GEUV_FILE}.tmp"
    mv "${GEUV_FILE}.tmp" "$GEUV_FILE"
    ls -lh "$GEUV_FILE"
  fi
  "$PY_STAT" -m pan_herv.functional.conditional_finemap_sololtr \
    --dosage-matrix "$GEN/panel/donor_dosage_377.tsv.gz" \
    --hap-genotypes "$GEN/panel/haplotype_genotypes_754.tsv.gz" \
    --donor-metadata "$GEN/panel/donor_metadata_377.tsv" \
    --mage-bed "$FINP/mage/inverse_normal_TMM.filtered.TSS.MAGE.v1.0.bed.gz" \
    --mage-covs "$FINP/mage/eQTL_covariates.tab.gz" \
    --mage-eqtl-fm "$FINP/mage/eQTL_finemapping.significantAssociations.MAGE.v1.0.txt.gz" \
    --direct-mage-hits "$GEN/direct_expr_pheno/direct_mage_ciseqtl_hits.tsv" \
    --vcf-dir "$VCF_DIR" \
    --bcftools-bin "$BCFTOOLS" \
    --extraction-manifest "$EXT" \
    --geuvadis-expr "$GEUV_FILE" \
    --outdir "$OUTBASE/laneA_sololtr_finemap"

elif [[ "$LANE" == "B" ]]; then
  "$PY_STAT" -m pan_herv.functional.conditional_finemap_730mage \
    --mage-bed "$FINP/mage/inverse_normal_TMM.filtered.TSS.MAGE.v1.0.bed.gz" \
    --mage-covs "$FINP/mage/eQTL_covariates.tab.gz" \
    --mage-meta "$FINP/mage/sample.metadata.MAGE.v1.0.txt" \
    --mage-eqtl-fm "$FINP/mage/eQTL_finemapping.significantAssociations.MAGE.v1.0.txt.gz" \
    --direct-mage-hits "$GEN/direct_expr_pheno/direct_mage_ciseqtl_hits.tsv" \
    --gwas-hits "$GEN/ld_gwas_eqtl/gwas_catalog_hits_all.tsv" \
    --mage-eqtl-hits "$GEN/ld_gwas_eqtl/mage_finemapped_eqtl_hits.tsv" \
    --kgp-ped "$FINP/kgp_meta/1kgp_3202_ped_pop.txt" \
    --hprc-donor-meta "$GEN/panel/donor_metadata_377.tsv" \
    --obs-5mc "$GEN/epigenome/hprc_5mc_haplotype_observations.tsv.gz" \
    --vcf-dir "$VCF_DIR" \
    --bcftools-bin "$BCFTOOLS" \
    --outdir "$OUTBASE/laneB_730mage_finemap"

elif [[ "$LANE" == "C" ]]; then
  # Part C1: Raw Kopah HPRCv2 Kinnex BAM read-level CIGAR & splice-junction audit (snv_association env with HTTPS pysam)
  "$PY_STAT" -m pan_herv.functional.longread_junction_audit \
    --mode bam_junctions \
    --traits-catalog "$GEN/panel/polymorphic_traits_catalog.tsv" \
    --hap-genotypes "$GEN/panel/haplotype_genotypes_754.tsv.gz" \
    --donor-metadata "$GEN/panel/donor_metadata_377.tsv" \
    --lifted-obs "$GEN/epigenome/hprc_5mc_haplotype_observations.tsv.gz" \
    --outdir "$OUTBASE/laneC_longread_junctions"

  # Part C2: Strand-separated 5-zone WashU BigWig profiles across all 42 donors (deepTools_env with pyBigWig)
  "$PY_BW" -m pan_herv.functional.longread_junction_audit \
    --mode bw_profiles \
    --traits-catalog "$GEN/panel/polymorphic_traits_catalog.tsv" \
    --lifted-obs "$GEN/epigenome/hprc_5mc_haplotype_observations.tsv.gz" \
    --outdir "$OUTBASE/laneC_longread_junctions"

elif [[ "$LANE" == "D" ]]; then
  "$PY_STAT" -m pan_herv.functional.audit_hml3_ebv_locus \
    --dosage-matrix "$GEN/panel/donor_dosage_377.tsv.gz" \
    --hap-genotypes "$GEN/panel/haplotype_genotypes_754.tsv.gz" \
    --donor-metadata "$GEN/panel/donor_metadata_377.tsv" \
    --extraction-manifest "$EXT" \
    --mandage-ebv "$FINP/phenotypes/Mandage2017_EBV_copy_number_all.tsv" \
    --houldcroft-ebv "$FINP/phenotypes/Houldcroft2014_EBV_qPCR_unique_all.tsv" \
    --kgp-ped "$FINP/kgp_meta/1kgp_3202_ped_pop.txt" \
    --vcf-dir "$VCF_DIR" \
    --bcftools-bin "$BCFTOOLS" \
    --outdir "$OUTBASE/laneD_hml3_ebv_audit"

else
  echo "Unknown LANE=${LANE}" >&2
  exit 1
fi

echo "[$(date -Is)] Finished Deep-Dive LANE=${LANE} cleanly."
