#!/bin/bash
#SBATCH --job-name=pan_herv_extract_batch
#SBATCH --output=/cluster/tufts/coffinlab/dworst01/pan_herv_project/slurm_logs/extract/extract_%A_%a.out
#SBATCH --error=/cluster/tufts/coffinlab/dworst01/pan_herv_project/slurm_logs/extract/extract_%A_%a.err
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=36G
#SBATCH --time=0-08:00:00
#SBATCH --array=1-51%12

#-------------------------------------------------------------------------------
# Phase 2: Assembly-first SLURM array extraction across all catalog loci.
#
# Production scaling architecture:
#   - 1 array task processes PAN_HERV_ASSEMBLY_BATCH_SIZE assemblies.
#   - Streams remote HPRC R3 Verkko v2.3.2 FASTAs through node-local $TMPDIR
#     (zero NFS /cluster/scratch quota burn), decompresses once + faidx, runs
#     all requested passes, and removes the ephemeral FASTA immediately.
#   - Writes ONE atomic multi-FASTA per assembly (--slices-fasta) instead of
#     per-locus files (754 files total instead of 7.1M files!).
#   - Optionally extracts canonical CHM13 HML-2 loci (PAN_HERV_EXTRA_CHM13_CATALOG)
#     and runs unbiased in-stream HML-2 KCON + LTR5_Hs scanning
#     (PAN_HERV_HML2_SCAN_FASTA) while each FASTA is live in $TMPDIR.
#   - Writes generation-scoped atomic terminal receipt(s) per array task.
#-------------------------------------------------------------------------------

# Initialize system environment modules (Tufts Pax convention)
# Note: activate modules/conda before enabling `set -u` to avoid unbound Lmod/conda vars.
source /etc/profile >/dev/null 2>&1 || true
module load anaconda/2025.06.0 minimap2 parallel samtools
module load hmmer/3.3.2 2>/dev/null || module load hmmer 2>/dev/null || true
source activate pangenome_analysis
set -euo pipefail

# --- Bounded concurrency & thread discipline ---
export PAN_HERV_THREADS="${PAN_HERV_THREADS:-${SLURM_CPUS_PER_TASK:-8}}"
export PAN_HERV_ASSEMBLY_BATCH_SIZE="${PAN_HERV_ASSEMBLY_BATCH_SIZE:-15}"
export PAN_HERV_MAX_CONCURRENT_BATCHES="${PAN_HERV_MAX_CONCURRENT_BATCHES:-12}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

[[ "${PAN_HERV_ASSEMBLY_BATCH_SIZE}" =~ ^[1-9][0-9]*$ ]] || { echo "[FATAL] PAN_HERV_ASSEMBLY_BATCH_SIZE must be a positive integer" >&2; exit 1; }
[[ "${PAN_HERV_THREADS}" =~ ^[1-9][0-9]*$ ]] || { echo "[FATAL] PAN_HERV_THREADS must be a positive integer" >&2; exit 1; }

# --- Existing Tufts Pax authority paths ---
FULL_T2T_FASTA="${FULL_T2T_FASTA:-/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/genome/T2T-CHM13v2.0_genomic_ucscChrNms.fa}"
FULL_HG38_FASTA="${FULL_HG38_FASTA:-/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/genome/hg38.p14.fa}"
ASSEMBLY_DIR="${ASSEMBLY_DIR:-/cluster/tufts/coffinlab/dworst01/MOVED/unzipped_assemblies}"
GLOBAL_T2T_BAM_DIR="${GLOBAL_T2T_BAM_DIR:-/cluster/tufts/coffinlab/dworst01/HML2_project/global_alignments_bam}"
GLOBAL_HG38_BAM_DIR="${GLOBAL_HG38_BAM_DIR:-/cluster/tufts/coffinlab/dworst01/HML2_project/global_alignments_hg38_bam}"

# --- pan_herv repo & generation layout ---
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

GENERATION_ID="${PAN_HERV_GENERATION_ID:-${SLURM_ARRAY_JOB_ID:-}}"
: "${SLURM_ARRAY_TASK_ID:?Submit run_pan_herv_extract_batch.sbatch as a SLURM array job.}"
: "${GENERATION_ID:?Export PAN_HERV_GENERATION_ID or submit as an array job so SLURM_ARRAY_JOB_ID is shared across all batches.}"

REF_BUILD="${PAN_HERV_REF_BUILD:-GRCh38}"
LOCI_CATALOG="${PAN_HERV_CATALOG:?Export PAN_HERV_CATALOG pointing to loci_catalog.tsv.}"
ASSEMBLY_FILE_LIST="${PAN_HERV_ASSEMBLY_FILE_LIST:?Export PAN_HERV_ASSEMBLY_FILE_LIST naming the launch-bound assembly list.}"
DEFAULT_HG38_RMSK="/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/annotations/RepeatMasker/highest_sensitivity/hg38/hg38.p14.fa.out"
DEFAULT_CHM13_RMSK="/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/annotations/RepeatMasker/highest_sensitivity/T2T/T2T-CHM13v2.0_genomic.fa.out"
if [[ "${REF_BUILD}" == "CHM13" ]]; then
    REF_RMSK_FILE="${PAN_HERV_REF_RMSK:-${DEFAULT_CHM13_RMSK}}"
else
    REF_RMSK_FILE="${PAN_HERV_REF_RMSK:-${DEFAULT_HG38_RMSK}}"
fi
GLOBAL_PAF_DIR="${PAN_HERV_GLOBAL_PAF_DIR:-${PAN_HERV_OUT_ROOT}/global_paf/${REF_BUILD}}"
FLANK_TIERS="${PAN_HERV_FLANK_TIERS:-2500,10000}"
INNER_BUFFER_BP="${PAN_HERV_INNER_BUFFER_BP:-500}"
EXTRACT_PAD_BP="${PAN_HERV_EXTRACT_PAD_BP:-1500}"

# Optional companion passes executed on the same $TMPDIR FASTA before deletion
EXTRA_CHM13_CATALOG="${PAN_HERV_EXTRA_CHM13_CATALOG:-}"
EXTRA_CHM13_RMSK="${PAN_HERV_EXTRA_CHM13_RMSK:-${DEFAULT_CHM13_RMSK}}"
EXTRA_CHM13_FLANK_TIERS="${PAN_HERV_EXTRA_CHM13_FLANK_TIERS:-5000,12000,25000}"
HML2_SCAN_FASTA="${PAN_HERV_HML2_SCAN_FASTA:-}"
HML2_SCAN_REF="${PAN_HERV_HML2_SCAN_REF:-}"
HML2_SCAN_RMSK="${PAN_HERV_HML2_SCAN_RMSK:-${REF_RMSK_FILE}}"
R3_SV_DISCOVERY_SET="${PAN_HERV_R3_SV_DISCOVERY_SET:-}"
R3_SV_HMM_DB="${PAN_HERV_R3_SV_HMM_DB:-}"

if [[ "${REF_BUILD}" == "CHM13" ]]; then
    ACTIVE_REF_FASTA="${FULL_T2T_FASTA}"
    ACTIVE_BAM_DIR="${GLOBAL_T2T_BAM_DIR}"
elif [[ "${REF_BUILD}" == "GRCh38" ]]; then
    ACTIVE_REF_FASTA="${FULL_HG38_FASTA}"
    ACTIVE_BAM_DIR="${GLOBAL_HG38_BAM_DIR}"
else
    echo "[FATAL] PAN_HERV_REF_BUILD must be GRCh38 or CHM13 (got: ${REF_BUILD})" >&2
    exit 1
fi
HML2_SCAN_REF="${HML2_SCAN_REF:-${ACTIVE_REF_FASTA}}"

PYTHON_EXE="$(command -v python3)"
MINIMAP2_EXE="$(command -v minimap2)"
SAMTOOLS_EXE="$(command -v samtools)"

for f in "${LOCI_CATALOG}" "${ASSEMBLY_FILE_LIST}" "${ACTIVE_REF_FASTA}"; do
    if [[ ! -f "${f}" ]]; then
        echo "[FATAL Task ${SLURM_ARRAY_TASK_ID}] Required input missing: ${f}" >&2
        exit 1
    fi
done

GEN_DIR="${PAN_HERV_OUT_ROOT}/generations/${GENERATION_ID}"
ANCHOR_DIR="${GEN_DIR}/anchors/${REF_BUILD}"
EXTRACT_DIR="${GEN_DIR}/extraction/${REF_BUILD}"
PER_ASM_MANIFEST_DIR="${EXTRACT_DIR}/per_assembly_manifests"
SLICES_DIR="${EXTRACT_DIR}/slices"
RECEIPT_DIR="${GEN_DIR}/manifests/extract_${REF_BUILD}"
mkdir -p "${ANCHOR_DIR}" "${PER_ASM_MANIFEST_DIR}" "${SLICES_DIR}" "${RECEIPT_DIR}"

DO_EXTRA_CHM13=0
if [[ -n "${EXTRA_CHM13_CATALOG}" && -f "${EXTRA_CHM13_CATALOG}" && "${REF_BUILD}" == "GRCh38" ]]; then
    DO_EXTRA_CHM13=1
    CHM13_ANCHOR_DIR="${GEN_DIR}/anchors/CHM13"
    CHM13_EXTRACT_DIR="${GEN_DIR}/extraction/CHM13"
    CHM13_MANIFEST_DIR="${CHM13_EXTRACT_DIR}/per_assembly_manifests"
    CHM13_SLICES_DIR="${CHM13_EXTRACT_DIR}/slices"
    CHM13_RECEIPT_DIR="${GEN_DIR}/manifests/extract_CHM13"
    CHM13_GLOBAL_PAF_DIR="${PAN_HERV_OUT_ROOT}/global_paf/CHM13"
    mkdir -p "${CHM13_ANCHOR_DIR}" "${CHM13_MANIFEST_DIR}" "${CHM13_SLICES_DIR}" "${CHM13_RECEIPT_DIR}"
fi

DO_HML2_SCAN=0
if [[ -n "${HML2_SCAN_FASTA}" && -f "${HML2_SCAN_FASTA}" && -n "${HML2_SCAN_RMSK}" && -f "${HML2_SCAN_RMSK}" ]]; then
    DO_HML2_SCAN=1
    HML2_SCAN_DIR="${GEN_DIR}/hml2_scan/${REF_BUILD}"
    mkdir -p "${HML2_SCAN_DIR}"
fi

DO_R3_SV_SCAN=0
if [[ -n "${R3_SV_DISCOVERY_SET}" && -f "${R3_SV_DISCOVERY_SET}" && -n "${R3_SV_HMM_DB}" && -f "${R3_SV_HMM_DB}" && -n "${REF_RMSK_FILE}" && -f "${REF_RMSK_FILE}" ]]; then
    DO_R3_SV_SCAN=1
    R3_SV_DIR="${GEN_DIR}/r3_sv_discovery/${REF_BUILD}"
    mkdir -p "${R3_SV_DIR}"
fi

# --- Step 1: Ensure shared batched anchor FASTA + metadata exist (safe concurrent init) ---
ANCHOR_FASTA="${PAN_HERV_ANCHOR_FASTA:-${ANCHOR_DIR}/all_loci_anchors_${REF_BUILD}.fa}"
ANCHOR_META="${PAN_HERV_ANCHOR_META:-${ANCHOR_DIR}/all_loci_anchors_${REF_BUILD}.meta.tsv}"
if [[ ! -s "${ANCHOR_FASTA}" || ! -s "${ANCHOR_META}" ]]; then
    LOCK_FILE="${ANCHOR_DIR}/.anchors_${REF_BUILD}.lock"
    (
        flock -x 200
        if [[ ! -s "${ANCHOR_FASTA}" || ! -s "${ANCHOR_META}" ]]; then
            echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Building batched anchors for ${REF_BUILD} (tiers=${FLANK_TIERS})..."
            anchor_args=(
                --catalog "${LOCI_CATALOG}"
                --ref "${ACTIVE_REF_FASTA}"
                --ref-build "${REF_BUILD}"
                --flanks "${FLANK_TIERS}"
                --inner "${INNER_BUFFER_BP}"
                --out-fasta "${ANCHOR_FASTA}"
                --out-meta "${ANCHOR_META}"
            )
            if [[ -n "${REF_RMSK_FILE}" && -f "${REF_RMSK_FILE}" ]]; then
                anchor_args+=(--rmsk "${REF_RMSK_FILE}")
            fi
            "${PYTHON_EXE}" -m pan_herv.extraction.flank_anchors "${anchor_args[@]}"
        fi
    ) 200>"${LOCK_FILE}"
fi

if [[ "${DO_EXTRA_CHM13}" -eq 1 ]]; then
    CHM13_ANCHOR_FASTA="${CHM13_ANCHOR_DIR}/all_loci_anchors_CHM13.fa"
    CHM13_ANCHOR_META="${CHM13_ANCHOR_DIR}/all_loci_anchors_CHM13.meta.tsv"
    if [[ ! -s "${CHM13_ANCHOR_FASTA}" || ! -s "${CHM13_ANCHOR_META}" ]]; then
        CHM13_LOCK="${CHM13_ANCHOR_DIR}/.anchors_CHM13.lock"
        (
            flock -x 201
            if [[ ! -s "${CHM13_ANCHOR_FASTA}" || ! -s "${CHM13_ANCHOR_META}" ]]; then
                echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Building batched CHM13 canonical HML-2 anchors (tiers=${EXTRA_CHM13_FLANK_TIERS})..."
                chm13_anchor_args=(
                    --catalog "${EXTRA_CHM13_CATALOG}"
                    --ref "${FULL_T2T_FASTA}"
                    --ref-build "CHM13"
                    --flanks "${EXTRA_CHM13_FLANK_TIERS}"
                    --inner "${INNER_BUFFER_BP}"
                    --out-fasta "${CHM13_ANCHOR_FASTA}"
                    --out-meta "${CHM13_ANCHOR_META}"
                )
                if [[ -n "${EXTRA_CHM13_RMSK}" && -f "${EXTRA_CHM13_RMSK}" ]]; then
                    chm13_anchor_args+=(--rmsk "${EXTRA_CHM13_RMSK}")
                fi
                "${PYTHON_EXE}" -m pan_herv.extraction.flank_anchors "${chm13_anchor_args[@]}"
            fi
        ) 201>"${CHM13_LOCK}"
    fi
fi

# --- Step 2: Slice assembly authority list for this array task ---
mapfile -t ALL_ASSEMBLIES < <(grep -vE '^\s*#|^\s*$' "${ASSEMBLY_FILE_LIST}" | tr -d '\r')
TOTAL_ASSEMBLIES="${#ALL_ASSEMBLIES[@]}"
if [[ "${TOTAL_ASSEMBLIES}" -eq 0 ]]; then
    echo "[FATAL Task ${SLURM_ARRAY_TASK_ID}] Assembly list is empty: ${ASSEMBLY_FILE_LIST}" >&2
    exit 1
fi

BATCH_START_IDX=$(( (SLURM_ARRAY_TASK_ID - 1) * PAN_HERV_ASSEMBLY_BATCH_SIZE ))
BATCH_END_IDX=$(( BATCH_START_IDX + PAN_HERV_ASSEMBLY_BATCH_SIZE - 1 ))
if (( BATCH_START_IDX >= TOTAL_ASSEMBLIES )); then
    echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Batch start ${BATCH_START_IDX} >= total assemblies ${TOTAL_ASSEMBLIES}; nothing to do."
    exit 0
fi
if (( BATCH_END_IDX >= TOTAL_ASSEMBLIES )); then
    BATCH_END_IDX=$(( TOTAL_ASSEMBLIES - 1 ))
fi

echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Generation=${GENERATION_ID} Ref=${REF_BUILD} ExtraCHM13=${DO_EXTRA_CHM13} HML2Scan=${DO_HML2_SCAN} Processing assemblies ${BATCH_START_IDX}..${BATCH_END_IDX} of ${TOTAL_ASSEMBLIES}"

parse_sample_hap() {
    local stem="$1"
    if [[ "${stem}" == *"#"* ]]; then
        printf '%s\t%s\n' "${stem%%#*}" "${stem#*#}"
    elif [[ "${stem}" =~ ^([^._-]+)[._-](hap[12]|paternal|maternal|pat|mat)([._-].*)?$ ]]; then
        printf '%s\t%s\n' "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}"
    elif [[ "${stem}" =~ ^([^._-]+)[._-].*[._-](hap[12]|paternal|maternal|pat|mat)([._-].*)?$ ]]; then
        printf '%s\t%s\n' "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}"
    elif [[ "${stem}" =~ ^([^._-]+)[._-]([12])([._-].*)?$ ]]; then
        printf '%s\t%s\n' "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}"
    else
        printf '%s\t%s\n' "${stem}" "1"
    fi
}

PROCESSED_COUNT=0
STREAM_TMP_DIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/pan_herv_stream_${SLURM_JOB_ID:-$$}_${SLURM_ARRAY_TASK_ID:-0}"
cleanup_stream_tmp() {
    rm -rf "${STREAM_TMP_DIR}" 2>/dev/null || true
}
trap cleanup_stream_tmp EXIT

RESUME_EXISTING="${PAN_HERV_RESUME:-1}"

for (( idx=BATCH_START_IDX; idx<=BATCH_END_IDX; idx++ )); do
    asm_entry="${ALL_ASSEMBLIES[idx]}"
    is_streamed=0
    stream_url=""
    explicit_stem=""

    if [[ "${asm_entry}" == *$'\t'* ]]; then
        IFS=$'\t' read -r explicit_stem stream_url <<< "${asm_entry}"
        is_streamed=1
    elif [[ "${asm_entry}" =~ ^(https?|s3):// ]]; then
        stream_url="${asm_entry}"
        is_streamed=1
    elif [[ "${asm_entry}" = /* ]]; then
        asm_path="${asm_entry}"
        asm_base="$(basename "${asm_entry}")"
    else
        asm_path="${ASSEMBLY_DIR}/${asm_entry}"
        asm_base="${asm_entry}"
    fi

    if [[ "${is_streamed}" -eq 1 ]]; then
        if [[ "${stream_url}" == s3://human-pangenomics/* ]]; then
            stream_url="https://s3-us-west-2.amazonaws.com/human-pangenomics/${stream_url#s3://human-pangenomics/}"
        fi
        asm_base="$(basename "${stream_url}")"
        if [[ -n "${explicit_stem}" ]]; then
            stem="${explicit_stem}"
        else
            stem="${asm_base%.gz}"
            stem="${stem%.fasta}"
            stem="${stem%.fna}"
            stem="${stem%.fa}"
        fi
    else
        stem="${asm_base%.gz}"
        stem="${stem%.fasta}"
        stem="${stem%.fna}"
        stem="${stem%.fa}"
    fi

    IFS=$'\t' read -r sample_id hap_id <<< "$(parse_sample_hap "${stem}")"
    asm_manifest="${PER_ASM_MANIFEST_DIR}/${stem}.${REF_BUILD}.manifest.tsv"
    asm_slices_fa="${SLICES_DIR}/${stem}.${REF_BUILD}.slices.fa"
    chm13_manifest=""
    chm13_slices_fa=""
    if [[ "${DO_EXTRA_CHM13}" -eq 1 ]]; then
        chm13_manifest="${CHM13_MANIFEST_DIR}/${stem}.CHM13.manifest.tsv"
        chm13_slices_fa="${CHM13_SLICES_DIR}/${stem}.CHM13.slices.fa"
    fi
    hml2_out=""
    if [[ "${DO_HML2_SCAN}" -eq 1 ]]; then
        hml2_out="${HML2_SCAN_DIR}/${stem}.${REF_BUILD}.hml2_scan.tsv"
    fi
    do_this_r3_sv=0
    r3_sv_orfs=""
    r3_sv_audit=""
    r3_sv_prom=""
    if [[ "${DO_R3_SV_SCAN}" -eq 1 ]] && grep -Fxq "${stem}" "${R3_SV_DISCOVERY_SET}"; then
        do_this_r3_sv=1
        r3_sv_orfs="${R3_SV_DIR}/${stem}.${REF_BUILD}.sv_orfs.tsv"
        r3_sv_audit="${R3_SV_DIR}/${stem}.${REF_BUILD}.audit.tsv"
        r3_sv_prom="${R3_SV_DIR}/${stem}.${REF_BUILD}.promoted.tsv"
    fi

    # Smart resume: skip downloading only if every requested output for this haplotype is complete
    need_primary=1
    need_chm13="${DO_EXTRA_CHM13}"
    need_hml2="${DO_HML2_SCAN}"
    need_r3_sv="${do_this_r3_sv}"
    if [[ "${RESUME_EXISTING}" == "1" ]]; then
        [[ -s "${asm_manifest}" && -f "${asm_slices_fa}" ]] && need_primary=0
        [[ "${DO_EXTRA_CHM13}" -eq 1 && -s "${chm13_manifest}" && -f "${chm13_slices_fa}" ]] && need_chm13=0
        [[ "${DO_HML2_SCAN}" -eq 1 && -s "${hml2_out}" ]] && need_hml2=0
        [[ "${do_this_r3_sv}" -eq 1 && -s "${r3_sv_audit}" ]] && need_r3_sv=0
    fi
    if [[ "${need_primary}" -eq 0 && "${need_chm13}" -eq 0 && "${need_hml2}" -eq 0 && "${need_r3_sv}" -eq 0 ]]; then
        echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Resume: all outputs complete for ${stem}; skipping."
        PROCESSED_COUNT=$(( PROCESSED_COUNT + 1 ))
        continue
    fi

    ephemeral_to_rm=()
    if [[ "${is_streamed}" -eq 1 ]]; then
        mkdir -p "${STREAM_TMP_DIR}"
        asm_path="${STREAM_TMP_DIR}/${stem}.fa"
        if [[ "${stream_url}" == *.gz ]]; then
            gz_tmp="${STREAM_TMP_DIR}/${stem}.fa.gz.tmp"
            echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Streaming + decompressing remote assembly into node-local tmp: ${stem} <- ${stream_url}"
            curl -4 -fsSL --retry 4 --retry-delay 5 "${stream_url}" -o "${gz_tmp}"
            gzip -dc "${gz_tmp}" > "${asm_path}.tmp"
            rm -f "${gz_tmp}"
            mv -f "${asm_path}.tmp" "${asm_path}"
        else
            echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Streaming remote assembly into node-local tmp: ${stem} <- ${stream_url}"
            curl -4 -fsSL --retry 4 --retry-delay 5 "${stream_url}" -o "${asm_path}.tmp"
            mv -f "${asm_path}.tmp" "${asm_path}"
        fi
        "${SAMTOOLS_EXE}" faidx "${asm_path}"
        ephemeral_to_rm=("${asm_path}" "${asm_path}.fai")
    elif [[ ! -f "${asm_path}" ]]; then
        echo "[FATAL Task ${SLURM_ARRAY_TASK_ID}] Assembly FASTA not found: ${asm_path}" >&2
        exit 1
    fi

    # 1) Primary catalog extraction (1 atomic multi-FASTA per assembly!)
    if [[ "${need_primary}" -eq 1 ]]; then
        extract_args=(
            --anchor-meta "${ANCHOR_META}"
            --anchor-fasta "${ANCHOR_FASTA}"
            --asm "${asm_path}"
            --sample-id "${sample_id}"
            --haplotype "${hap_id}"
            --out-manifest "${asm_manifest}"
            --slices-fasta "${asm_slices_fa}"
            --minimap2 "${MINIMAP2_EXE}"
            --threads "${PAN_HERV_THREADS}"
            --pad "${EXTRACT_PAD_BP}"
        )
        paf_prior="${GLOBAL_PAF_DIR}/${stem}.${REF_BUILD}.paf"
        if [[ -s "${paf_prior}" ]]; then
            extract_args+=(--global-paf "${paf_prior}")
        fi
        echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Extracting all ${REF_BUILD} loci from ${stem} (sample=${sample_id}, hap=${hap_id})..."
        "${PYTHON_EXE}" -m pan_herv.extraction.assembly_extract "${extract_args[@]}"
    fi

    # 2) Optional CHM13 canonical HML-2 extraction in the same pass
    if [[ "${need_chm13}" -eq 1 ]]; then
        chm13_args=(
            --anchor-meta "${CHM13_ANCHOR_META}"
            --anchor-fasta "${CHM13_ANCHOR_FASTA}"
            --asm "${asm_path}"
            --sample-id "${sample_id}"
            --haplotype "${hap_id}"
            --out-manifest "${chm13_manifest}"
            --slices-fasta "${chm13_slices_fa}"
            --minimap2 "${MINIMAP2_EXE}"
            --threads "${PAN_HERV_THREADS}"
            --pad "${EXTRACT_PAD_BP}"
        )
        chm13_paf="${CHM13_GLOBAL_PAF_DIR}/${stem}.CHM13.paf"
        if [[ -s "${chm13_paf}" ]]; then
            chm13_args+=(--global-paf "${chm13_paf}")
        fi
        echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Extracting canonical CHM13 HML-2 loci from ${stem}..."
        "${PYTHON_EXE}" -m pan_herv.extraction.assembly_extract "${chm13_args[@]}"
    fi

    # 3) Optional in-stream unbiased HML-2 KCON + LTR5_Hs discovery scan before deleting $TMPDIR FASTA
    if [[ "${need_hml2}" -eq 1 ]]; then
        echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Running in-stream HML-2 KCON + LTR5_Hs scan on ${stem}..."
        "${PYTHON_EXE}" -m pan_herv.extraction.hml2_scanner \
            --haplotype-id "${sample_id}#${hap_id}" \
            --asm "${asm_path}" \
            --kcon-query "${HML2_SCAN_FASTA}" \
            --ref "${HML2_SCAN_REF}" \
            --ref-rmsk "${HML2_SCAN_RMSK}" \
            --catalog "${LOCI_CATALOG}" \
            --ref-build "${REF_BUILD}" \
            --minimap2 "${MINIMAP2_EXE}" \
            --threads "${PAN_HERV_THREADS}" \
            --out-tsv "${hml2_out}"
    fi

    # 4) Optional unbiased ALL-retroelement (HERV + Metaviridae + LINE-1 + Other) SV-ORF discovery
    #    for net-new HPRC Release 3 haplotypes not covered by the HPRC Release 2 wave VCF
    if [[ "${need_r3_sv}" -eq 1 ]]; then
        mkdir -p "${STREAM_TMP_DIR}"
        r3_paf="${STREAM_TMP_DIR}/${stem}.${REF_BUILD}.asm5.paf"
        echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Running unbiased ALL-retroelement R3 SV-ORF scan on ${stem}..."
        "${MINIMAP2_EXE}" -x asm5 -c -t "${PAN_HERV_THREADS}" "${HML2_SCAN_REF}" "${asm_path}" > "${r3_paf}"
        "${PYTHON_EXE}" -m pan_herv.extraction.sv_orf_discovery \
            --paf "${r3_paf}" \
            --assembly-fasta "${asm_path}" \
            --haplotype-id "${sample_id}#${hap_id}" \
            --ref-rmsk "${REF_RMSK_FILE}" \
            --catalog "${LOCI_CATALOG}" \
            --ref-build "${REF_BUILD}" \
            --hmm-db "${R3_SV_HMM_DB}" \
            --cpus "${PAN_HERV_THREADS}" \
            --min-ins-bp 1000 \
            --min-orf-aa 100 \
            --out-sv-orfs "${r3_sv_orfs}" \
            --out-audit "${r3_sv_audit}" \
            --out-promoted "${r3_sv_prom}"
        rm -f "${r3_paf}"
    fi

    if [[ "${#ephemeral_to_rm[@]}" -gt 0 ]]; then
        rm -f "${ephemeral_to_rm[@]}"
    fi

    if [[ ! -s "${asm_manifest}" ]]; then
        echo "[FATAL Task ${SLURM_ARRAY_TASK_ID}] Missing or empty manifest for ${stem}: ${asm_manifest}" >&2
        exit 1
    fi
    if [[ "${DO_EXTRA_CHM13}" -eq 1 && ! -s "${chm13_manifest}" ]]; then
        echo "[FATAL Task ${SLURM_ARRAY_TASK_ID}] Missing or empty CHM13 manifest for ${stem}: ${chm13_manifest}" >&2
        exit 1
    fi

    PROCESSED_COUNT=$(( PROCESSED_COUNT + 1 ))
done

# --- Step 3: Generation-scoped atomic terminal receipt(s) (fail-closed) ---
hash_file() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    else
        shasum -a 256 "$1" | awk '{print $1}'
    fi
}

write_receipt() {
    local rdir="$1"
    local rbuild="$2"
    local rcat="$3"
    local rmeta="$4"
    local rbam="$5"
    local rfinal="${rdir}/batch_${SLURM_ARRAY_TASK_ID}.manifest"
    local rtmp="${rdir}/.batch_${SLURM_ARRAY_TASK_ID}.manifest.$$"
    {
        printf 'generation_id\t%s\n'         "${GENERATION_ID}"
        printf 'stage\t%s\n'                 "extract_batch_terminal"
        printf 'status\t%s\n'                "COMPLETE"
        printf 'ref_build\t%s\n'             "${rbuild}"
        printf 'array_job_id\t%s\n'          "${SLURM_ARRAY_JOB_ID:-NA}"
        printf 'array_task_id\t%s\n'         "${SLURM_ARRAY_TASK_ID}"
        printf 'batch_start_idx\t%s\n'       "${BATCH_START_IDX}"
        printf 'batch_end_idx\t%s\n'         "${BATCH_END_IDX}"
        printf 'assemblies_processed\t%s\n'  "${PROCESSED_COUNT}"
        printf 'total_assemblies\t%s\n'      "${TOTAL_ASSEMBLIES}"
        printf 'catalog_sha256\t%s\n'        "$(hash_file "${rcat}")"
        printf 'assembly_list_sha256\t%s\n'  "$(hash_file "${ASSEMBLY_FILE_LIST}")"
        printf 'anchor_meta_sha256\t%s\n'    "$(hash_file "${rmeta}")"
        printf 'active_bam_dir\t%s\n'        "${rbam}"
        printf 'completed_utc\t%s\n'         "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    } > "${rtmp}"
    mv -f "${rtmp}" "${rfinal}"
    echo "[Info Task ${SLURM_ARRAY_TASK_ID}] Batch COMPLETE (${PROCESSED_COUNT} assemblies, ${rbuild}). Receipt: ${rfinal}"
}

write_receipt "${RECEIPT_DIR}" "${REF_BUILD}" "${LOCI_CATALOG}" "${ANCHOR_META}" "${ACTIVE_BAM_DIR}"
if [[ "${DO_EXTRA_CHM13}" -eq 1 ]]; then
    write_receipt "${CHM13_RECEIPT_DIR}" "CHM13" "${EXTRA_CHM13_CATALOG}" "${CHM13_ANCHOR_META}" "${GLOBAL_T2T_BAM_DIR}"
fi
