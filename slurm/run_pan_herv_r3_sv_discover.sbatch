#!/bin/bash
#SBATCH --job-name=pan_herv_r3_sv
#SBATCH --output=/cluster/tufts/coffinlab/dworst01/pan_herv_project/slurm_logs/r3_sv/r3_sv_%A_%a.out
#SBATCH --error=/cluster/tufts/coffinlab/dworst01/pan_herv_project/slurm_logs/r3_sv/r3_sv_%A_%a.err
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=32G
#SBATCH --time=0-08:00:00
#SBATCH --array=1-30%6

#-------------------------------------------------------------------------------
# Pipeline B: Unbiased genome-wide ALL-retroelement (HERV, Metaviridae, LINE-1,
# Other Retrotransposon) SV-ORF discovery across the 292 net-new HPRC Release 3
# haplotypes (146 individuals absent from the HPRC Release 2 wave VCF).
#
# Uses 5 Mb overlapping contig chunking (100 kb overlap) + primary-chromosome
# hg38_primary.asm5.mmi + minimap2 (-x asm5 -c --secondary=no -f 0.002
# -r 500,2000 -z 200,50 -K 500M) for ~9.5 min/haplotype with zero centromere
# stalls and zero NFS /cluster/scratch quota usage (ephemeral node-local $TMPDIR).
#-------------------------------------------------------------------------------

source /etc/profile >/dev/null 2>&1 || true
module load anaconda/2025.06.0 minimap2 samtools
module load hmmer/3.3.2 2>/dev/null || module load hmmer 2>/dev/null || true
source activate pangenome_analysis
set -euo pipefail

export PAN_HERV_THREADS="${PAN_HERV_THREADS:-${SLURM_CPUS_PER_TASK:-8}}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

PAN_HERV_OUT_ROOT="${PAN_HERV_OUT_ROOT:-/cluster/tufts/coffinlab/dworst01/pan_herv_project}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -z "${PAN_HERV_REPO_ROOT:-}" ]]; then
    if [[ -d "${SCRIPT_DIR}/../pan_herv" ]]; then
        PAN_HERV_REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
    elif [[ -d "${PAN_HERV_OUT_ROOT}/code/pan_herv" ]]; then
        PAN_HERV_REPO_ROOT="${PAN_HERV_OUT_ROOT}/code"
    else
        echo "[FATAL] Could not locate pan_herv package; export PAN_HERV_REPO_ROOT." >&2
        exit 1
    fi
fi
export PYTHONPATH="${PAN_HERV_REPO_ROOT}${PYTHONPATH:+:${PYTHONPATH}}"

GENERATION_ID="${PAN_HERV_GENERATION_ID:-prod_754hap_r2r3_20261211}"
BATCH_SIZE="${PAN_HERV_R3_SV_BATCH_SIZE:-10}"
STREAM_LIST="${PAN_HERV_R3_NETNEW_LIST:?Export PAN_HERV_R3_NETNEW_LIST with stem<TAB>s3://... lines.}"
PRIM_MMI="${PAN_HERV_PRIM_MMI:-${PAN_HERV_OUT_ROOT}/inputs/hg38_primary.asm5.mmi}"
LOCI_CATALOG="${PAN_HERV_CATALOG:-${PAN_HERV_OUT_ROOT}/catalog/production_all_retro_and_polyltr_GRCh38.tsv}"
HMM_DB="${PAN_HERV_HMM_DB:-${PAN_HERV_OUT_ROOT}/inputs/pfam_retroelement_coding.hmm}"
HG38_RMSK="${PAN_HERV_REF_RMSK:-/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/annotations/RepeatMasker/highest_sensitivity/hg38/hg38.p14.fa.out}"
RESUME_EXISTING="${PAN_HERV_RESUME:-1}"

: "${SLURM_ARRAY_TASK_ID:?Submit run_pan_herv_r3_sv_discover.sbatch as a SLURM array job.}"

OUT_DIR="${PAN_HERV_OUT_ROOT}/generations/${GENERATION_ID}/r3_sv_discovery/GRCh38"
RECEIPT_DIR="${PAN_HERV_OUT_ROOT}/generations/${GENERATION_ID}/manifests/r3_sv_GRCh38"
mkdir -p "${OUT_DIR}" "${RECEIPT_DIR}"

mapfile -t ALL_ENTRIES < <(grep -vE '^\s*#|^\s*$' "${STREAM_LIST}" | tr -d '\r')
TOTAL="${#ALL_ENTRIES[@]}"
START_IDX=$(( (SLURM_ARRAY_TASK_ID - 1) * BATCH_SIZE ))
END_IDX=$(( START_IDX + BATCH_SIZE - 1 ))
if (( START_IDX >= TOTAL )); then
    echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Start ${START_IDX} >= total ${TOTAL}; nothing to do."
    exit 0
fi
(( END_IDX >= TOTAL )) && END_IDX=$(( TOTAL - 1 ))

TMP_DIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/pan_herv_r3sv_${SLURM_JOB_ID:-$$}_${SLURM_ARRAY_TASK_ID}"
trap 'rm -rf "${TMP_DIR}" 2>/dev/null || true' EXIT

echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Processing net-new R3 haplotypes ${START_IDX}..${END_IDX} of ${TOTAL}"

PROCESSED=0
for (( idx=START_IDX; idx<=END_IDX; idx++ )); do
    IFS=$'\t' read -r stem stream_url <<< "${ALL_ENTRIES[idx]}"
    if [[ "${stream_url}" == s3://human-pangenomics/* ]]; then
        stream_url="https://s3-us-west-2.amazonaws.com/human-pangenomics/${stream_url#s3://human-pangenomics/}"
    fi

    if [[ "${stem}" =~ ^([^._-]+)[._-](hap[12]|pat|mat|paternal|maternal|[12])([._-].*)?$ ]]; then
        sample_id="${BASH_REMATCH[1]}"
        hap_id="${BASH_REMATCH[2]}"
    else
        sample_id="${stem%%_*}"
        hap_id="1"
    fi

    out_sv="${OUT_DIR}/${stem}.GRCh38.sv_orfs.tsv"
    out_audit="${OUT_DIR}/${stem}.GRCh38.audit.tsv"
    out_prom="${OUT_DIR}/${stem}.GRCh38.promoted.tsv"

    if [[ "${RESUME_EXISTING}" == "1" && -s "${out_audit}" && -f "${out_sv}" && -f "${out_prom}" ]]; then
        echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Resume: reusing completed R3 SV-ORF scan for ${stem}"
        PROCESSED=$(( PROCESSED + 1 ))
        continue
    fi

    mkdir -p "${TMP_DIR}"
    asm_fa="${TMP_DIR}/${stem}.fa"
    chunks_fa="${TMP_DIR}/${stem}.chunks.fa"
    chunks_paf="${TMP_DIR}/${stem}.chunks.paf"

    echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Streaming ${stem}..."
    if [[ "${stream_url}" == *.gz ]]; then
        curl -4 -fsSL --retry 4 --retry-delay 5 "${stream_url}" -o "${asm_fa}.gz.tmp"
        gzip -dc "${asm_fa}.gz.tmp" > "${asm_fa}.tmp"
        rm -f "${asm_fa}.gz.tmp"
        mv -f "${asm_fa}.tmp" "${asm_fa}"
    else
        curl -4 -fsSL --retry 4 --retry-delay 5 "${stream_url}" -o "${asm_fa}.tmp"
        mv -f "${asm_fa}.tmp" "${asm_fa}"
    fi

    # 5 Mb overlapping window chunking (100 kb overlap) to saturate all 8 CPUs and avoid T2T centromere stalls
    python3 - "${asm_fa}" "${chunks_fa}" <<'PYEOF'
import sys

in_fa, out_fa = sys.argv[1], sys.argv[2]
win = 5_000_000
ov = 100_000
step = win - ov

def flush(out, ctg, seq):
    clen = len(seq)
    if clen <= win:
        out.write(f">{ctg}::0:{clen}\n{seq}\n")
    else:
        pos = 0
        while pos < clen:
            end = min(clen, pos + win)
            out.write(f">{ctg}::{pos}:{end}\n{seq[pos:end]}\n")
            if end >= clen:
                break
            pos += step

with open(in_fa, "r", encoding="utf-8") as fh, open(out_fa, "w", encoding="utf-8") as out:
    cur_ctg = None
    buf = []
    for raw in fh:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_ctg is not None:
                flush(out, cur_ctg, "".join(buf))
            cur_ctg = line[1:].split()[0]
            buf = []
        else:
            buf.append(line)
    if cur_ctg is not None:
        flush(out, cur_ctg, "".join(buf))
PYEOF
    rm -f "${asm_fa}"
    samtools faidx "${chunks_fa}"

    minimap2 -x asm5 -c --secondary=no -f 0.002 -r 500,2000 -z 200,50 -K 500M -t "${PAN_HERV_THREADS}" \
        "${PRIM_MMI}" "${chunks_fa}" > "${chunks_paf}"

    python3 -m pan_herv.extraction.sv_orf_discovery \
        --paf "${chunks_paf}" \
        --assembly-fasta "${chunks_fa}" \
        --haplotype-id "${sample_id}#${hap_id}" \
        --ref-rmsk "${HG38_RMSK}" \
        --catalog "${LOCI_CATALOG}" \
        --ref-build GRCh38 \
        --hmm-db "${HMM_DB}" \
        --cpus "${PAN_HERV_THREADS}" \
        --min-ins-bp 1000 \
        --min-orf-aa 100 \
        --out-sv-orfs "${out_sv}" \
        --out-audit "${out_audit}" \
        --out-promoted "${out_prom}"

    rm -f "${chunks_fa}" "${chunks_fa}.fai" "${chunks_paf}"
    PROCESSED=$(( PROCESSED + 1 ))
done

RECEIPT_FINAL="${RECEIPT_DIR}/batch_${SLURM_ARRAY_TASK_ID}.manifest"
RECEIPT_TMP="${RECEIPT_DIR}/.batch_${SLURM_ARRAY_TASK_ID}.manifest.$$"
{
    printf 'generation_id\t%s\n'        "${GENERATION_ID}"
    printf 'stage\t%s\n'                "r3_sv_discover_terminal"
    printf 'status\t%s\n'               "COMPLETE"
    printf 'array_task_id\t%s\n'        "${SLURM_ARRAY_TASK_ID}"
    printf 'haplotypes_processed\t%s\n' "${PROCESSED}"
    printf 'completed_utc\t%s\n'        "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "${RECEIPT_TMP}"
mv -f "${RECEIPT_TMP}" "${RECEIPT_FINAL}"
echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Pipeline B batch COMPLETE (${PROCESSED} net-new R3 haps). Receipt: ${RECEIPT_FINAL}"
