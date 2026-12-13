#!/bin/bash
#SBATCH --job-name=pan_herv_stage_r3
#SBATCH --output=/cluster/scratch/dworst01/pan_herv_project/slurm_logs/stage_r3/stage_r3_%A_%a.out
#SBATCH --error=/cluster/scratch/dworst01/pan_herv_project/slurm_logs/stage_r3/stage_r3_%A_%a.err
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=06:00:00

#-------------------------------------------------------------------------------
# Stage HPRC Release 3 (Verkko v2.3.2 hybrid) haplotype FASTAs from open-access
# AWS S3 (s3://human-pangenomics) into /cluster/scratch/dworst01/pan_herv_project
# and build samtools .fai indexes.
#
# Expected manifest TSV (PAN_HERV_R3_MANIFEST):
#   sample_id  haplotype  cohort_tag  s3_key  expected_bytes  local_path
#-------------------------------------------------------------------------------

source /etc/profile >/dev/null 2>&1 || true
module load samtools
set -euo pipefail

MANIFEST="${PAN_HERV_R3_MANIFEST:?Export PAN_HERV_R3_MANIFEST pointing to r3_haplotype_manifest.tsv.}"
ITEMS_PER_TASK="${PAN_HERV_STAGE_BATCH_SIZE:-20}"
TASK_ID="${SLURM_ARRAY_TASK_ID:-1}"
S3_BASE="https://s3-us-west-2.amazonaws.com/human-pangenomics"

if [[ ! -f "${MANIFEST}" ]]; then
    echo "[FATAL] Manifest not found: ${MANIFEST}" >&2
    exit 1
fi

TOTAL_ROWS=$(( $(wc -l < "${MANIFEST}") - 1 ))
START_IDX=$(( (TASK_ID - 1) * ITEMS_PER_TASK + 2 ))
END_IDX=$(( START_IDX + ITEMS_PER_TASK - 1 ))
if [[ "${START_IDX}" -gt $(( TOTAL_ROWS + 1 )) ]]; then
    echo "[Info Task ${TASK_ID}] Start row ${START_IDX} > total rows $(( TOTAL_ROWS + 1 )); nothing to do."
    exit 0
fi

echo "[Info Task ${TASK_ID}] Staging rows ${START_IDX}..${END_IDX} of ${TOTAL_ROWS} from ${MANIFEST}"

sed -n "${START_IDX},${END_IDX}p" "${MANIFEST}" | while IFS=$'\t' read -r sample hap cohort s3_key exp_bytes local_path; do
    [[ -z "${local_path:-}" ]] && continue
    mkdir -p "$(dirname "${local_path}")"

    need_dl=1
    if [[ -s "${local_path}" ]]; then
        cur_bytes="$(stat -c %s "${local_path}" 2>/dev/null || stat -f %z "${local_path}")"
        if [[ "${exp_bytes}" =~ ^[0-9]+$ && "${exp_bytes}" -gt 0 && "${cur_bytes}" -eq "${exp_bytes}" ]]; then
            need_dl=0
        elif [[ "${cur_bytes}" -ge 2500000000 ]]; then
            need_dl=0
        fi
    fi

    if [[ "${need_dl}" -eq 1 ]]; then
        echo "[Info Task ${TASK_ID}] Downloading ${sample} ${hap} (${exp_bytes} bytes) -> ${local_path}"
        tmp_fa="${local_path}.tmp.$$"
        curl -4 -fSL --retry 4 --retry-delay 5 "${S3_BASE}/${s3_key}" -o "${tmp_fa}"
        got_bytes="$(stat -c %s "${tmp_fa}" 2>/dev/null || stat -f %z "${tmp_fa}")"
        if [[ "${exp_bytes}" =~ ^[0-9]+$ && "${exp_bytes}" -gt 0 && "${got_bytes}" -ne "${exp_bytes}" ]]; then
            rm -f "${tmp_fa}"
            echo "[FATAL Task ${TASK_ID}] Byte-size mismatch for ${sample} ${hap}: expected ${exp_bytes}, got ${got_bytes}" >&2
            exit 1
        fi
        mv -f "${tmp_fa}" "${local_path}"
    else
        echo "[Info Task ${TASK_ID}] Already staged: ${local_path}"
    fi

    if [[ ! -s "${local_path}.fai" ]]; then
        echo "[Info Task ${TASK_ID}] Indexing ${local_path}..."
        samtools faidx "${local_path}"
    fi
done

echo "[Info Task ${TASK_ID}] Staging batch COMPLETE."
