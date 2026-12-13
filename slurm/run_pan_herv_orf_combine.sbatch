#!/bin/bash
#SBATCH --job-name=pan_herv_orf_combine
#SBATCH --output=/cluster/tufts/coffinlab/dworst01/pan_herv_project/slurm_logs/orf_combine/orf_combine_%A_%a.out
#SBATCH --error=/cluster/tufts/coffinlab/dworst01/pan_herv_project/slurm_logs/orf_combine/orf_combine_%A_%a.err
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=0-08:00:00

#-------------------------------------------------------------------------------
# Phase 3: Scalable family-agnostic ORF calling, frameshift/spliced domain
# rescue, HMMER hmmsearch domain annotation (with protein dedup), and streaming
# publication into unified ORF/domain, per-locus summary, and stratified
# per-donor burden tables.
#
# Supports 4 modes via PAN_HERV_STAGE:
#   - all     (default; single job for small catalogs such as CHM13 97 HML-2s)
#   - collate (1-pass collation of 754 per-assembly slices -> N disjoint shards
#              + optional HML-2 scan aggregation)
#   - shard   (SLURM array 1..N running parallel ORF + HMMER on ~475 loci/shard)
#   - combine (fail-closed shard barrier + memory-bounded streaming combine)
#-------------------------------------------------------------------------------

source /etc/profile >/dev/null 2>&1 || true
module load anaconda/2025.06.0 minimap2 parallel samtools
module load hmmer/3.3.2 2>/dev/null || module load hmmer 2>/dev/null || true
source activate pangenome_analysis
set -euo pipefail

export PAN_HERV_THREADS="${PAN_HERV_THREADS:-${SLURM_CPUS_PER_TASK:-8}}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

FULL_T2T_FASTA="${FULL_T2T_FASTA:-/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/genome/T2T-CHM13v2.0_genomic_ucscChrNms.fa}"
FULL_HG38_FASTA="${FULL_HG38_FASTA:-/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/genome/hg38.p14.fa}"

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

GENERATION_ID="${PAN_HERV_GENERATION_ID:?Export PAN_HERV_GENERATION_ID matching the completed extraction array generation.}"
REF_BUILD="${PAN_HERV_REF_BUILD:-GRCh38}"
LOCI_CATALOG="${PAN_HERV_CATALOG:?Export PAN_HERV_CATALOG pointing to loci_catalog.tsv.}"
ASSEMBLY_FILE_LIST="${PAN_HERV_ASSEMBLY_FILE_LIST:?Export PAN_HERV_ASSEMBLY_FILE_LIST naming the assembly authority list.}"
PAN_HERV_ASSEMBLY_BATCH_SIZE="${PAN_HERV_ASSEMBLY_BATCH_SIZE:-15}"
PAN_HERV_SKIP_BATCH_GATE="${PAN_HERV_SKIP_BATCH_GATE:-0}"
STAGE="${PAN_HERV_STAGE:-all}"
NUM_SHARDS="${PAN_HERV_NUM_SHARDS:-1}"

# ORF & HMMER parameters
ORF_MODE="${PAN_HERV_ORF_MODE:-met_to_stop}"
ORF_MIN_AA_LEN="${PAN_HERV_ORF_MIN_AA_LEN:-100}"
HMM_DB="${PAN_HERV_HMM_DB:-}"
HMM_MAX_IEVALUE="${PAN_HERV_HMM_MAX_IEVALUE:-1e-5}"
HMM_PROGRAM="${PAN_HERV_HMM_PROGRAM:-hmmsearch}"

if [[ "${REF_BUILD}" == "CHM13" ]]; then
    ACTIVE_REF_FASTA="${FULL_T2T_FASTA}"
elif [[ "${REF_BUILD}" == "GRCh38" ]]; then
    ACTIVE_REF_FASTA="${FULL_HG38_FASTA}"
else
    echo "[FATAL] PAN_HERV_REF_BUILD must be GRCh38 or CHM13 (got: ${REF_BUILD})" >&2
    exit 1
fi

PYTHON_EXE="$(command -v python3)"
for f in "${LOCI_CATALOG}" "${ASSEMBLY_FILE_LIST}" "${ACTIVE_REF_FASTA}"; do
    if [[ ! -f "${f}" ]]; then
        echo "[FATAL] Required input missing: ${f}" >&2
        exit 1
    fi
done

GEN_DIR="${PAN_HERV_OUT_ROOT}/generations/${GENERATION_ID}"
EXTRACT_DIR="${GEN_DIR}/extraction/${REF_BUILD}"
PER_ASM_MANIFEST_DIR="${EXTRACT_DIR}/per_assembly_manifests"
EXTRACT_RECEIPT_DIR="${GEN_DIR}/manifests/extract_${REF_BUILD}"
SHARD_DIR="${GEN_DIR}/orf/${REF_BUILD}/shards"
ORF_TSV_DIR="${GEN_DIR}/orf/${REF_BUILD}/shard_orf_tsv"
HMM_OUT_DIR="${GEN_DIR}/orf/${REF_BUILD}/shard_hmmer_domains"
SHARD_RECEIPT_DIR="${GEN_DIR}/manifests/orf_shards_${REF_BUILD}"
PUB_DIR="${GEN_DIR}/published/${REF_BUILD}"
FINAL_MANIFEST_DIR="${GEN_DIR}/manifests/orf_combine"
COMBINED_MANIFEST_TSV="${EXTRACT_DIR}/combined_extraction_manifest_${REF_BUILD}.tsv"

mkdir -p \
    "${SHARD_DIR}" \
    "${ORF_TSV_DIR}" \
    "${HMM_OUT_DIR}" \
    "${SHARD_RECEIPT_DIR}" \
    "${PUB_DIR}" \
    "${FINAL_MANIFEST_DIR}"

hash_file() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    else
        shasum -a 256 "$1" | awk '{print $1}'
    fi
}

run_collate_stage() {
    # Fail-closed same-generation extraction barrier
    local total_asm expected_batches missing_batches b receipt
    total_asm="$(grep -cvE '^\s*#|^\s*$' "${ASSEMBLY_FILE_LIST}")"
    expected_batches=$(( (total_asm + PAN_HERV_ASSEMBLY_BATCH_SIZE - 1) / PAN_HERV_ASSEMBLY_BATCH_SIZE ))
    if [[ "${PAN_HERV_SKIP_BATCH_GATE}" != "1" ]]; then
        missing_batches=0
        for (( b=1; b<=expected_batches; b++ )); do
            receipt="${EXTRACT_RECEIPT_DIR}/batch_${b}.manifest"
            if [[ ! -s "${receipt}" ]] || ! grep -q $'^status\tCOMPLETE$' "${receipt}"; then
                echo "[ERROR] Missing or incomplete extraction receipt for generation ${GENERATION_ID} (${REF_BUILD}): ${receipt}" >&2
                missing_batches=$(( missing_batches + 1 ))
            fi
        done
        if (( missing_batches > 0 )); then
            echo "[FATAL] Refusing collate: ${missing_batches}/${expected_batches} extraction batch receipts incomplete." >&2
            exit 1
        fi
        echo "[Info] Generation ${GENERATION_ID} (${REF_BUILD}) extraction barrier passed (${expected_batches}/${expected_batches} COMPLETE)."
    fi

    # Combine per-assembly manifests atomically
    local combined_tmp="${COMBINED_MANIFEST_TSV}.$$.tmp"
    shopt -s nullglob
    local manifest_files=( "${PER_ASM_MANIFEST_DIR}"/*.manifest.tsv )
    shopt -u nullglob
    if [[ "${#manifest_files[@]}" -eq 0 ]]; then
        echo "[FATAL] No per-assembly manifest TSV files found in ${PER_ASM_MANIFEST_DIR}" >&2
        exit 1
    fi
    head -n 1 "${manifest_files[0]}" > "${combined_tmp}"
    for mf in "${manifest_files[@]}"; do
        tail -n +2 "${mf}" >> "${combined_tmp}"
    done
    mv -f "${combined_tmp}" "${COMBINED_MANIFEST_TSV}"
    echo "[Info] Merged ${#manifest_files[@]} per-assembly manifests -> ${COMBINED_MANIFEST_TSV}"

    # 1-pass streaming collation into NUM_SHARDS disjoint shard multi-FASTAs
    "${PYTHON_EXE}" -m pan_herv.orf.shard_runner collate \
        --catalog "${LOCI_CATALOG}" \
        --manifest "${COMBINED_MANIFEST_TSV}" \
        --ref-build "${REF_BUILD}" \
        --out-dir "${SHARD_DIR}" \
        --num-shards "${NUM_SHARDS}"

    # Aggregate in-stream HML-2 KCON + LTR5_Hs scans if present
    local hml2_scan_dir="${GEN_DIR}/hml2_scan/${REF_BUILD}"
    if [[ -d "${hml2_scan_dir}" ]] && compgen -G "${hml2_scan_dir}/*.hml2_scan.tsv" >/dev/null; then
        echo "[Info] Aggregating in-stream HML-2 KCON + LTR5_Hs scans from ${hml2_scan_dir}..."
        "${PYTHON_EXE}" -m pan_herv.extraction.hml2_scanner \
            --aggregate-dir "${hml2_scan_dir}" \
            --out-all-tsv "${PUB_DIR}/hml2_scan_all_hits_${REF_BUILD}.tsv" \
            --out-summary-tsv "${PUB_DIR}/hml2_scan_clustered_loci_${REF_BUILD}.tsv"
    fi

    # Aggregate unbiased R3 net-new ALL-retroelement SV-ORF discoveries if present
    local r3_sv_dir="${GEN_DIR}/r3_sv_discovery/${REF_BUILD}"
    if [[ -d "${r3_sv_dir}" ]] && compgen -G "${r3_sv_dir}/*.sv_orfs.tsv" >/dev/null; then
        echo "[Info] Aggregating R3 net-new all-retroelement SV-ORF discoveries from ${r3_sv_dir}..."
        local sv_out="${PUB_DIR}/r3_netnew_all_retroelements_sv_orfs_${REF_BUILD}.tsv"
        local sv_tmp="${sv_out}.$$.tmp"
        shopt -s nullglob
        local sv_files=( "${r3_sv_dir}"/*.sv_orfs.tsv )
        shopt -u nullglob
        head -n 1 "${sv_files[0]}" > "${sv_tmp}"
        for sf in "${sv_files[@]}"; do
            tail -n +2 "${sf}" >> "${sv_tmp}"
        done
        mv -f "${sv_tmp}" "${sv_out}"

        local prom_out="${PUB_DIR}/r3_netnew_all_retroelements_promoted_${REF_BUILD}.tsv"
        local prom_tmp="${prom_out}.$$.tmp"
        shopt -s nullglob
        local prom_files=( "${r3_sv_dir}"/*.promoted.tsv )
        shopt -u nullglob
        if [[ "${#prom_files[@]}" -gt 0 ]]; then
            head -n 1 "${prom_files[0]}" > "${prom_tmp}"
            for pf in "${prom_files[@]}"; do
                tail -n +2 "${pf}" >> "${prom_tmp}"
            done
            mv -f "${prom_tmp}" "${prom_out}"
        fi
    fi
}

run_shard_stage() {
    local shard_idx="${PAN_HERV_SHARD_IDX:-${SLURM_ARRAY_TASK_ID:-1}}"
    local shard_tag
    shard_tag="$(printf 'shard_%03d' "${shard_idx}")"
    local shard_fa="${SHARD_DIR}/${shard_tag}.slices.fa"
    local shard_wl="${SHARD_DIR}/${shard_tag}.worklist.tsv"
    local out_orf="${ORF_TSV_DIR}/${shard_tag}.orf.tsv"
    local out_dom="${HMM_OUT_DIR}/${shard_tag}.domains.tsv"

    if [[ ! -f "${shard_fa}" || ! -f "${shard_wl}" ]]; then
        echo "[FATAL] Shard inputs missing for ${shard_tag}: ${shard_fa} / ${shard_wl}" >&2
        exit 1
    fi

    echo "[Info] Running parallel strict-ATG ORF + ${HMM_PROGRAM} domain annotation on ${shard_tag} (${REF_BUILD}, threads=${PAN_HERV_THREADS})..."
    local shard_args=(
        --shard-fasta "${shard_fa}"
        --worklist "${shard_wl}"
        --ref-fasta "${ACTIVE_REF_FASTA}"
        --out-orf-tsv "${out_orf}"
        --out-domains-tsv "${out_dom}"
        --orf-mode "${ORF_MODE}"
        --min-aa-len "${ORF_MIN_AA_LEN}"
        --hmm-program "${HMM_PROGRAM}"
        --hmm-max-ievalue "${HMM_MAX_IEVALUE}"
        --threads "${PAN_HERV_THREADS}"
    )
    if [[ -n "${HMM_DB}" && -f "${HMM_DB}" ]]; then
        shard_args+=(--hmm-db "${HMM_DB}")
    fi
    "${PYTHON_EXE}" -m pan_herv.orf.shard_runner run-shard "${shard_args[@]}"

    local receipt_final="${SHARD_RECEIPT_DIR}/${shard_tag}.manifest"
    local receipt_tmp="${SHARD_RECEIPT_DIR}/.${shard_tag}.manifest.$$"
    {
        printf 'generation_id\t%s\n' "${GENERATION_ID}"
        printf 'stage\t%s\n'         "orf_shard_terminal"
        printf 'status\t%s\n'        "COMPLETE"
        printf 'ref_build\t%s\n'     "${REF_BUILD}"
        printf 'shard_idx\t%s\n'     "${shard_idx}"
        printf 'num_shards\t%s\n'    "${NUM_SHARDS}"
        printf 'orf_tsv\t%s\n'       "${out_orf}"
        printf 'domains_tsv\t%s\n'   "${out_dom}"
        printf 'completed_utc\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    } > "${receipt_tmp}"
    mv -f "${receipt_tmp}" "${receipt_final}"
    echo "[Info] Shard ${shard_tag} COMPLETE. Receipt: ${receipt_final}"
}

run_combine_stage() {
    # Fail-closed shard receipt barrier
    local missing_shards=0 s stag srec
    for (( s=1; s<=NUM_SHARDS; s++ )); do
        stag="$(printf 'shard_%03d' "${s}")"
        srec="${SHARD_RECEIPT_DIR}/${stag}.manifest"
        if [[ ! -s "${srec}" ]] || ! grep -q $'^status\tCOMPLETE$' "${srec}"; then
            echo "[ERROR] Missing or incomplete shard receipt: ${srec}" >&2
            missing_shards=$(( missing_shards + 1 ))
        fi
    done
    if (( missing_shards > 0 )); then
        echo "[FATAL] Refusing combine: ${missing_shards}/${NUM_SHARDS} ORF shards incomplete." >&2
        exit 1
    fi

    local out_unified="${PUB_DIR}/pan_herv_orf_records_${REF_BUILD}.tsv"
    local out_locus="${PUB_DIR}/pan_herv_locus_summary_${REF_BUILD}.tsv"
    local out_donor="${PUB_DIR}/pan_herv_donor_burden_${REF_BUILD}.tsv"

    echo "[Info] Running streaming pan_herv.orf.combine -> ${PUB_DIR}..."
    local combine_args=(
        --catalog-tsv "${LOCI_CATALOG}"
        --manifest-tsv "${COMBINED_MANIFEST_TSV}"
        --orf-input "${ORF_TSV_DIR}"
        --out-unified-tsv "${out_unified}"
        --out-locus-summary-tsv "${out_locus}"
        --out-donor-burden-tsv "${out_donor}"
        --streaming
    )
    if [[ -d "${HMM_OUT_DIR}" ]] && compgen -G "${HMM_OUT_DIR}/*.tsv" >/dev/null; then
        combine_args+=(--domain-input "${HMM_OUT_DIR}")
    fi
    "${PYTHON_EXE}" -m pan_herv.orf.combine "${combine_args[@]}"

    for pub_f in "${out_unified}" "${out_locus}" "${out_donor}"; do
        if [[ ! -s "${pub_f}" ]]; then
            echo "[FATAL] Expected published table missing or empty: ${pub_f}" >&2
            exit 1
        fi
    done

    local receipt_final="${FINAL_MANIFEST_DIR}/orf_combine_${REF_BUILD}.manifest"
    local receipt_tmp="${FINAL_MANIFEST_DIR}/.orf_combine_${REF_BUILD}.manifest.$$"
    {
        printf 'generation_id\t%s\n'            "${GENERATION_ID}"
        printf 'stage\t%s\n'                    "orf_combine_terminal"
        printf 'status\t%s\n'                   "COMPLETE"
        printf 'ref_build\t%s\n'                "${REF_BUILD}"
        printf 'slurm_job_id\t%s\n'             "${SLURM_JOB_ID:-NA}"
        printf 'num_shards\t%s\n'               "${NUM_SHARDS}"
        printf 'unified_tsv\t%s\n'              "${out_unified}"
        printf 'unified_sha256\t%s\n'           "$(hash_file "${out_unified}")"
        printf 'locus_summary_tsv\t%s\n'        "${out_locus}"
        printf 'locus_summary_sha256\t%s\n'     "$(hash_file "${out_locus}")"
        printf 'donor_burden_tsv\t%s\n'         "${out_donor}"
        printf 'donor_burden_sha256\t%s\n'      "$(hash_file "${out_donor}")"
        printf 'catalog_sha256\t%s\n'           "$(hash_file "${LOCI_CATALOG}")"
        printf 'assembly_list_sha256\t%s\n'     "$(hash_file "${ASSEMBLY_FILE_LIST}")"
        printf 'completed_utc\t%s\n'            "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    } > "${receipt_tmp}"
    mv -f "${receipt_tmp}" "${receipt_final}"
    echo "[Info] ORF & combine stage (${REF_BUILD}) COMPLETE. Terminal receipt: ${receipt_final}"
}

case "${STAGE}" in
    all)
        NUM_SHARDS=1
        run_collate_stage
        PAN_HERV_SHARD_IDX=1 run_shard_stage
        run_combine_stage
        ;;
    collate)
        run_collate_stage
        ;;
    shard)
        run_shard_stage
        ;;
    combine)
        run_combine_stage
        ;;
    *)
        echo "[FATAL] PAN_HERV_STAGE must be all|collate|shard|combine (got: ${STAGE})" >&2
        exit 1
        ;;
esac
