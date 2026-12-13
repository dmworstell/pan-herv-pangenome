#!/usr/bin/env bash
#SBATCH --job-name=pan_herv_comp
#SBATCH --partition=preempt
#SBATCH --qos=preempt
#SBATCH --requeue
#SBATCH --exclude=pax073
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_comp_%x_%j.out
#SBATCH --error=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_comp_%x_%j.err

set -euo pipefail

PROJ="/cluster/tufts/coffinlab/dworst01/pan_herv_project"
CODE="$PROJ/code"
GEN="$PROJ/generations/prod_754hap_functional_20261212"
EXT="$PROJ/generations/prod_754hap_r2r3_20261211/extraction/GRCh38/combined_extraction_manifest_GRCh38.tsv"
CLEAN_ORFS="$PROJ/generations/prod_754hap_r2r3_20261211/published/GRCh38_clean_v2/pan_herv_clean_pfam_orfs_GRCh38.tsv.gz"
VCF_DIR="/cluster/tufts/coffinlab/dworst01/HML2_project/1kgp_comparison/vcf_downloads"
FINP="$PROJ/functional_inputs"
OUTBASE="$GEN/computational_proofs_20261212"

PY_STAT="/cluster/tufts/coffinlab/dworst01/condaenv/snv_association_and_correlation_env/bin/python"
PY_PANG="/cluster/tufts/coffinlab/dworst01/condaenv/pangenome_analysis/bin/python"
BCFTOOLS="/cluster/tufts/coffinlab/dworst01/condaenv/bcftools_env/bin/bcftools"

export PYTHONPATH="$CODE:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

JOB="${JOB:?Must set JOB=C1|C2|C3}"
mkdir -p "$OUTBASE" "$PROJ/logs"

echo "[$(date -Is)] Starting Computational Proof JOB=${JOB} on $(hostname) (CPUs=${SLURM_CPUS_PER_TASK:-4})"

if [[ "$JOB" == "C1" ]]; then
  PY_HTTPS_STAT="$PY_STAT"
  if ! "$PY_STAT" -c "import pysam, scipy; tb=pysam.TabixFile('https://hprc-epigenome.s3.us-east-2.amazonaws.com/samples/HG00097/hg38.hic.insulation.bedgraph.gz'); tb.close()" 2>/dev/null; then
    PY_NEW="/cluster/tufts/coffinlab/dworst01/condaenv/newest_python/bin/python"
    if "$PY_NEW" -c "import pysam, scipy; tb=pysam.TabixFile('https://hprc-epigenome.s3.us-east-2.amazonaws.com/samples/HG00097/hg38.hic.insulation.bedgraph.gz'); tb.close()" 2>/dev/null; then
      PY_HTTPS_STAT="$PY_NEW"
    else
      SCIPY_SITE=$("$PY_STAT" -c "import scipy, os; print(os.path.dirname(os.path.dirname(scipy.__file__)))")
      PY_HTTPS_STAT="$PY_PANG"
      export PYTHONPATH="$CODE:${SCIPY_SITE}:${PYTHONPATH:-}"
    fi
  fi
  echo "[jobC1] Using PY_HTTPS_STAT=$PY_HTTPS_STAT"
  "$PY_HTTPS_STAT" -m pan_herv.functional.audit_127_sololtr_epigenome \
    --purity-table "$GEN/mechanistic_20261212/laneM1_sololtr_purity/sololtr_purity_audit_217.tsv" \
    --traits-catalog "$GEN/panel/polymorphic_traits_catalog.tsv" \
    --hap-genotypes "$GEN/panel/haplotype_genotypes_754.tsv.gz" \
    --donor-metadata "$GEN/panel/donor_metadata_377.tsv" \
    --best-markers "$GEN/ld_gwas_eqtl/best_marker_snps_per_trait.tsv" \
    --epi-samples-json "$FINP/epigenome_sample_sets.json" \
    --max-samples 64 \
    --outdir "$OUTBASE/jobC1_127sololtr_epigenome"

elif [[ "$JOB" == "C2" ]]; then
  "$PY_STAT" -m pan_herv.functional.genotype_hml3_intact_fs_end \
    --dosage-matrix "$GEN/panel/donor_dosage_377.tsv.gz" \
    --hap-genotypes "$GEN/panel/haplotype_genotypes_754.tsv.gz" \
    --donor-metadata "$GEN/panel/donor_metadata_377.tsv" \
    --clean-v2-orfs "$CLEAN_ORFS" \
    --mandage-ebv "$FINP/phenotypes/Mandage2017_EBV_copy_number_all.tsv" \
    --houldcroft-ebv "$FINP/phenotypes/Houldcroft2014_EBV_qPCR_unique_all.tsv" \
    --kgp-ped "$FINP/kgp_meta/1kgp_3202_ped_pop.txt" \
    --vcf-dir "$VCF_DIR" \
    --bcftools-bin "$BCFTOOLS" \
    --outdir "$OUTBASE/jobC2_hml3_intact_fs_end"

elif [[ "$JOB" == "C3" ]]; then
  "$PY_STAT" -m pan_herv.functional.audit_vntr_dose_and_hml2_imputation \
    --dosage-matrix "$GEN/panel/donor_dosage_377.tsv.gz" \
    --donor-metadata "$GEN/panel/donor_metadata_377.tsv" \
    --extraction-manifest "$EXT" \
    --mage-bed "$FINP/mage/inverse_normal_TMM.filtered.TSS.MAGE.v1.0.bed.gz" \
    --mage-covs "$FINP/mage/eQTL_covariates.tab.gz" \
    --mage-eqtl-fm "$FINP/mage/eQTL_finemapping.significantAssociations.MAGE.v1.0.txt.gz" \
    --direct-mage-hits "$GEN/direct_expr_pheno/direct_mage_ciseqtl_hits.tsv" \
    --geuvadis-expr "$FINP/geuvadis/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz" \
    --vcf-dir "$VCF_DIR" \
    --bcftools-bin "$BCFTOOLS" \
    --outdir "$OUTBASE/jobC3_vntr_and_hml2_crispr"

else
  echo "Unknown JOB=${JOB}" >&2
  exit 1
fi

echo "[$(date -Is)] Finished Computational Proof JOB=${JOB} cleanly."
