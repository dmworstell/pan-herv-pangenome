#!/usr/bin/env bash
#SBATCH --job-name=pan_herv_cojo
#SBATCH --partition=preempt
#SBATCH --qos=preempt
#SBATCH --requeue
#SBATCH --exclude=pax073
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_cojo_%j.out
#SBATCH --error=/cluster/tufts/coffinlab/dworst01/pan_herv_project/logs/pan_herv_cojo_%j.err

set -euo pipefail

PROJ="/cluster/tufts/coffinlab/dworst01/pan_herv_project"
CODE="$PROJ/code"
VCF_DIR="/cluster/tufts/coffinlab/dworst01/HML2_project/1kgp_comparison/vcf_downloads"
FINP="$PROJ/functional_inputs"
COJO_DIR="$PROJ/generations/prod_754hap_functional_20261212/public_cohort_validation_20261212/cojo_inputs"
OUT_DIR="$PROJ/generations/prod_754hap_functional_20261212/public_cohort_validation_20261212/cojo_out"

PY_STAT="/cluster/tufts/coffinlab/dworst01/condaenv/snv_association_and_correlation_env/bin/python"
export PYTHONPATH="$CODE:${PYTHONPATH:-}"
mkdir -p "$OUT_DIR" "$PROJ/logs"

echo "[$(date -Is)] Starting Yang 2012 GCTA-COJO Conditional Analysis on $(hostname)"
"$PY_STAT" -m pan_herv.functional.run_gcta_cojo_conditional \
  --cojo-dir "$COJO_DIR" \
  --vcf-dir "$VCF_DIR" \
  --kgp-ped "$FINP/kgp_meta/1kgp_3202_ped_pop.txt" \
  --out-dir "$OUT_DIR"
echo "[$(date -Is)] Completed successfully."
