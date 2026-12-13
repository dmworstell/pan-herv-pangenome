#!/usr/bin/env bash
#SBATCH --job-name=pan_herv_cs_ld
#SBATCH --partition=preempt
#SBATCH --qos=preempt
#SBATCH --requeue
#SBATCH --exclude=pax073
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_cs_ld_%j.out
#SBATCH --error=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_cs_ld_%j.err

set -euo pipefail

PROJ="/cluster/tufts/coffinlab/dworst01/pan_herv_project"
CODE="$PROJ/code"
VCF_DIR="/cluster/tufts/coffinlab/dworst01/HML2_project/1kgp_comparison/vcf_downloads"
FINP="$PROJ/functional_inputs"
PAN_VCF="$PROJ/releases/pan_herv_reference_v1.0/genomic_tracks/pan_herv_v1.0_polymorphic_traits_GRCh38.vcf.gz"
IN_DIR="$PROJ/generations/prod_754hap_functional_20261212/public_cohort_validation_20261212"
OUT_DIR="$IN_DIR/pax_ld_out"

PY_STAT="/cluster/tufts/coffinlab/dworst01/condaenv/snv_association_and_correlation_env/bin/python"
export PYTHONPATH="$CODE:${PYTHONPATH:-}"
mkdir -p "$OUT_DIR" "$PROJ/logs"

echo "[$(date -Is)] Starting Pan-HERV Trans-Ancestry Credible-Set LD Audit on $(hostname)"
"$PY_STAT" -m pan_herv.functional.audit_credset_pax_ld \
  --pan-herv-vcf "$PAN_VCF" \
  --vcf-dir "$VCF_DIR" \
  --kgp-ped "$FINP/kgp_meta/1kgp_3202_ped_pop.txt" \
  --credset-tsv "$IN_DIR/credible_set_variants_combined_for_pax_ld.tsv" \
  --extra-tsv "$IN_DIR/extra_comparator_variants_for_pax_ld.tsv" \
  --out-dir "$OUT_DIR"
echo "[$(date -Is)] Completed successfully."
