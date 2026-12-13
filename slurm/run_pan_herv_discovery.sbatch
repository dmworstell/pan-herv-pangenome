#!/bin/bash
#SBATCH --job-name=pan_herv_discovery
#SBATCH --output=/cluster/scratch/dworst01/pan_herv_project/slurm_logs/discovery/discovery_%A.out
#SBATCH --error=/cluster/scratch/dworst01/pan_herv_project/slurm_logs/discovery/discovery_%A.err
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00

#-------------------------------------------------------------------------------
# Phase 1: RepeatMasker cross-check + pangenome SV/CIGAR discovery across
# haplotype assemblies, followed by catalog promotion merge into loci_catalog.tsv.
#
# Catches:
#   - SOLO_LTR_HIDING_PROVIRUS  (reference solo-LTR expanding to full provirus)
#   - NONREF_INSERTION_DISCOVERY (non-reference ERV insertion absent from ref)
#   - REF_PROVIRUS_UNLISTED      (reference provirus missing from seed catalog)
#-------------------------------------------------------------------------------

# Initialize system environment modules (Tufts Pax convention)
# Note: activate modules/conda before enabling `set -u` to avoid unbound Lmod/conda vars.
source /etc/profile >/dev/null 2>&1 || true
module load anaconda/2025.06.0 minimap2 parallel samtools hmmer 2>/dev/null || module load anaconda/2025.06.0 minimap2 parallel samtools
source activate pangenome_analysis
set -euo pipefail

# --- Bounded concurrency ---
export PAN_HERV_THREADS="${PAN_HERV_THREADS:-${SLURM_CPUS_PER_TASK:-8}}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# --- Existing Tufts Pax authority paths ---
FULL_T2T_FASTA="${FULL_T2T_FASTA:-/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/genome/T2T-CHM13v2.0_genomic_ucscChrNms.fa}"
FULL_HG38_FASTA="${FULL_HG38_FASTA:-/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/genome/hg38.p14.fa}"
ASSEMBLY_DIR="${ASSEMBLY_DIR:-/cluster/tufts/coffinlab/dworst01/MOVED/unzipped_assemblies}"
GLOBAL_T2T_BAM_DIR="${GLOBAL_T2T_BAM_DIR:-/cluster/tufts/coffinlab/dworst01/HML2_project/global_alignments_bam}"
GLOBAL_HG38_BAM_DIR="${GLOBAL_HG38_BAM_DIR:-/cluster/tufts/coffinlab/dworst01/HML2_project/global_alignments_hg38_bam}"

# --- pan_herv repo & output layout ---
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PAN_HERV_REPO_ROOT="${PAN_HERV_REPO_ROOT:-$(cd "${SCRIPT_DIR}/.." && pwd)}"
export PYTHONPATH="${PAN_HERV_REPO_ROOT}${PYTHONPATH:+:${PYTHONPATH}}"

PAN_HERV_OUT_ROOT="${PAN_HERV_OUT_ROOT:-/cluster/scratch/dworst01/pan_herv_project}"
GENERATION_ID="${PAN_HERV_GENERATION_ID:-${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-}}}"
: "${GENERATION_ID:?Export PAN_HERV_GENERATION_ID or submit via sbatch so SLURM_JOB_ID is set.}"

REF_BUILD="${PAN_HERV_REF_BUILD:-GRCh38}"
DISCOVERY_MODE="${PAN_HERV_DISCOVERY_MODE:-both}"
MIN_SUPPORT_HAPS="${PAN_HERV_MIN_SUPPORT_HAPS:-1}"
MIN_INS_BP="${PAN_HERV_MIN_INS_BP:-1000}"
MAX_NESTED_GAP="${PAN_HERV_MAX_NESTED_GAP:-10000}"
EXCLUDE_PROCESSED_PSEUDOGENES="${PAN_HERV_EXCLUDE_PROCESSED_PSEUDOGENES:-1}"

# Default Pax authority inputs (verified live on Tufts Pax)
DEFAULT_HG38_RMSK="/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/annotations/RepeatMasker/highest_sensitivity/hg38/hg38.p14.fa.out"
DEFAULT_CHM13_RMSK="/cluster/tufts/coffinlab/dworst01/lncrna_project/rnaseq/ref/annotations/RepeatMasker/highest_sensitivity/T2T/T2T-CHM13v2.0_genomic.fa.out"
DEFAULT_ASM_RMSK_DIR="/cluster/tufts/coffinlab/dworst01/HML2_project/rm_discovery"
DEFAULT_RM_MANIFEST="/cluster/tufts/coffinlab/dworst01/HML2_project/assembly_solo_discovery_20260721_v2/work/retained_rm_inputs.v2.tsv"

ASSEMBLY_FILE_LIST="${PAN_HERV_ASSEMBLY_FILE_LIST:?Export PAN_HERV_ASSEMBLY_FILE_LIST naming the assembly authority list.}"
if [[ "${REF_BUILD}" == "CHM13" ]]; then
    REF_RMSK_FILE="${PAN_HERV_REF_RMSK:-${DEFAULT_CHM13_RMSK}}"
else
    REF_RMSK_FILE="${PAN_HERV_REF_RMSK:-${DEFAULT_HG38_RMSK}}"
fi
SEED_CATALOG="${PAN_HERV_SEED_CATALOG:-${PAN_HERV_OUT_ROOT}/catalog/seed_loci_catalog_${REF_BUILD}.tsv}"
ASM_RMSK_DIR="${PAN_HERV_ASM_RMSK_DIR:-${DEFAULT_ASM_RMSK_DIR}}"
RM_MANIFEST="${PAN_HERV_RM_MANIFEST:-${DEFAULT_RM_MANIFEST}}"
GLOBAL_PAF_DIR="${PAN_HERV_GLOBAL_PAF_DIR:-${PAN_HERV_OUT_ROOT}/global_paf/${REF_BUILD}}"
SV_VCF_PATH="${PAN_HERV_SV_VCF:-}"
HPRC_MEI_BED="${PAN_HERV_HPRC_MEI_BED:-}"
HMM_DB_PATH="${PAN_HERV_HMM_DB:-}"
MIN_LINE1_INS_BP="${PAN_HERV_MIN_LINE1_INS_BP:-4000}"
HAPLOTYPES_TSV_IN="${PAN_HERV_HAPLOTYPES_TSV:-}"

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

PYTHON_EXE="$(command -v python3)"
MINIMAP2_EXE="$(command -v minimap2)"
SAMTOOLS_EXE="$(command -v samtools)"

for f in "${ASSEMBLY_FILE_LIST}" "${REF_RMSK_FILE}" "${ACTIVE_REF_FASTA}"; do
    if [[ ! -f "${f}" ]]; then
        echo "[FATAL] Required input not found: ${f}" >&2
        exit 1
    fi
done

GEN_DIR="${PAN_HERV_OUT_ROOT}/generations/${GENERATION_ID}"
DISC_OUT_DIR="${GEN_DIR}/discovery/${REF_BUILD}"
CAT_OUT_DIR="${GEN_DIR}/catalog"
MANIFEST_DIR="${GEN_DIR}/manifests/discovery"
mkdir -p "${DISC_OUT_DIR}" "${CAT_OUT_DIR}" "${MANIFEST_DIR}" "${GLOBAL_PAF_DIR}"

HAPLOTYPES_TSV="${HAPLOTYPES_TSV_IN}"
if [[ -z "${HAPLOTYPES_TSV}" ]]; then
    HAPLOTYPES_TSV="${DISC_OUT_DIR}/haplotypes_${REF_BUILD}.tsv"
    tmp_hap="${HAPLOTYPES_TSV}.$$.tmp"
    printf 'haplotype_id\tasm_rmsk\trmsk_format\tpaf\tliftover_tsv\tvcf\n' > "${tmp_hap}"

    while IFS= read -r raw_line; do
        asm_entry="$(echo "${raw_line}" | tr -d '\r' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')"
        [[ -z "${asm_entry}" || "${asm_entry}" =~ ^# ]] && continue

        if [[ "${asm_entry}" = /* ]]; then
            asm_path="${asm_entry}"
            asm_base="$(basename "${asm_entry}")"
        else
            asm_path="${ASSEMBLY_DIR}/${asm_entry}"
            asm_base="${asm_entry}"
        fi
        hap_id="${asm_base%.gz}"
        hap_id="${hap_id%.fasta}"
        hap_id="${hap_id%.fna}"
        hap_id="${hap_id%.fa}"

        asm_rmsk=""
        if [[ -n "${RM_MANIFEST}" && -f "${RM_MANIFEST}" ]]; then
            asm_rmsk="$(awk -F '\t' -v u="${hap_id}" 'NR>1 && $2==u {print $5; exit}' "${RM_MANIFEST}")"
            [[ -n "${asm_rmsk}" && ! -f "${asm_rmsk}" ]] && asm_rmsk=""
        fi
        if [[ -z "${asm_rmsk}" && -n "${ASM_RMSK_DIR}" ]]; then
            for cand in \
                "${ASM_RMSK_DIR}/${hap_id}/repeatmasker_out/${hap_id}.assembly.fasta.out" \
                "${ASM_RMSK_DIR}/${hap_id}/repeatmasker_out/${hap_id}.assembly.fasta.out.gz" \
                "${ASM_RMSK_DIR}/${hap_id}.out.gz" \
                "${ASM_RMSK_DIR}/${hap_id}.out" \
                "${ASM_RMSK_DIR}/${asm_base}.out.gz" \
                "${ASM_RMSK_DIR}/${asm_base}.out" \
                "${ASM_RMSK_DIR}/${hap_id}.bed.gz" \
                "${ASM_RMSK_DIR}/${hap_id}.bed"; do
                if [[ -f "${cand}" ]]; then
                    asm_rmsk="${cand}"
                    break
                fi
            done
        fi

        paf_path="${GLOBAL_PAF_DIR}/${hap_id}.${REF_BUILD}.paf"
        if [[ ! -s "${paf_path}" ]]; then
            bam_cand=""
            for cand in \
                "${ACTIVE_BAM_DIR}/${hap_id}.bam" \
                "${ACTIVE_BAM_DIR}/${asm_base}.bam"; do
                if [[ -f "${cand}" ]]; then
                    bam_cand="${cand}"
                    break
                fi
            done
            if [[ -n "${bam_cand}" ]] && command -v paftools.js >/dev/null 2>&1; then
                echo "[Info] Converting existing alignment BAM -> PAF for ${hap_id}: ${bam_cand}"
                "${SAMTOOLS_EXE}" view -h "${bam_cand}" | paftools.js sam2paf - > "${paf_path}.$$.tmp"
                mv -f "${paf_path}.$$.tmp" "${paf_path}"
            elif [[ -f "${asm_path}" ]]; then
                echo "[Info] Computing assembly-to-ref PAF (${REF_BUILD}) via minimap2 for ${hap_id}"
                "${MINIMAP2_EXE}" -x asm5 --cs -c -t "${PAN_HERV_THREADS}" \
                    "${ACTIVE_REF_FASTA}" "${asm_path}" > "${paf_path}.$$.tmp"
                mv -f "${paf_path}.$$.tmp" "${paf_path}"
            else
                echo "[WARN] Neither PAF, BAM, nor assembly FASTA found for ${hap_id}; skipping." >&2
                continue
            fi
        fi

        printf '%s\t%s\tauto\t%s\t\t%s\n' \
            "${hap_id}" "${asm_rmsk}" "${paf_path}" "${SV_VCF_PATH}" >> "${tmp_hap}"
    done < "${ASSEMBLY_FILE_LIST}"
    mv -f "${tmp_hap}" "${HAPLOTYPES_TSV}"
fi

DISCOVERY_AUDIT_TSV="${DISC_OUT_DIR}/discovery_audit_${REF_BUILD}.tsv"
DISCOVERY_PROMOTED_TSV="${DISC_OUT_DIR}/discovery_promoted_${REF_BUILD}.tsv"

disc_args=(
    --ref-rmsk "${REF_RMSK_FILE}"
    --ref-build "${REF_BUILD}"
    --haplotypes-tsv "${HAPLOTYPES_TSV}"
    --mode "${DISCOVERY_MODE}"
    --max-nested-gap "${MAX_NESTED_GAP}"
    --min-ins-bp "${MIN_INS_BP}"
    --min-support-haps "${MIN_SUPPORT_HAPS}"
    --out-audit "${DISCOVERY_AUDIT_TSV}"
    --out-promoted "${DISCOVERY_PROMOTED_TSV}"
)
if [[ -f "${SEED_CATALOG}" ]]; then
    disc_args+=(--catalog "${SEED_CATALOG}")
fi
if [[ "${EXCLUDE_PROCESSED_PSEUDOGENES}" == "1" ]]; then
    disc_args+=(--exclude-processed-pseudogenes)
fi

echo "[Info] Running pan_herv.extraction.discovery (${REF_BUILD}, mode=${DISCOVERY_MODE})..."
"${PYTHON_EXE}" -m pan_herv.extraction.discovery "${disc_args[@]}"

# Optional Phase 1b: Unbiased SV-ORF HMM + HPRC MEI BED discovery (all HERV families + LINE-1 ORF1p/ORF2p)
SV_ORF_PROMOTED_TSV=""
if [[ -n "${HPRC_MEI_BED}" || ( -n "${SV_VCF_PATH}" && -n "${HMM_DB_PATH}" ) ]]; then
    SV_ORF_AUDIT_TSV="${DISC_OUT_DIR}/sv_orf_discovery_audit_${REF_BUILD}.tsv"
    SV_ORF_PROMOTED_TSV="${DISC_OUT_DIR}/sv_orf_discovery_promoted_${REF_BUILD}.tsv"
    SV_ORF_REPORT_TSV="${DISC_OUT_DIR}/sv_orf_hits_${REF_BUILD}.tsv"
    sv_args=(
        --ref-rmsk "${REF_RMSK_FILE}"
        --ref-build "${REF_BUILD}"
        --min-ins-bp "${MIN_INS_BP}"
        --min-line1-ins-bp "${MIN_LINE1_INS_BP}"
        --min-support-haps "${MIN_SUPPORT_HAPS}"
        --cpus "${PAN_HERV_THREADS}"
        --out-sv-orfs "${SV_ORF_REPORT_TSV}"
        --out-audit "${SV_ORF_AUDIT_TSV}"
        --out-promoted "${SV_ORF_PROMOTED_TSV}"
    )
    [[ -f "${SEED_CATALOG}" ]] && sv_args+=(--catalog "${SEED_CATALOG}")
    [[ -n "${HPRC_MEI_BED}" && -f "${HPRC_MEI_BED}" ]] && sv_args+=(--hprc-mei-bed "${HPRC_MEI_BED}")
    [[ -n "${SV_VCF_PATH}" && -f "${SV_VCF_PATH}" ]] && sv_args+=(--sv-vcf "${SV_VCF_PATH}")
    [[ -n "${HMM_DB_PATH}" && -f "${HMM_DB_PATH}" ]] && sv_args+=(--hmm-db "${HMM_DB_PATH}")
    echo "[Info] Running pan_herv.extraction.sv_orf_discovery (${REF_BUILD})..."
    "${PYTHON_EXE}" -m pan_herv.extraction.sv_orf_discovery "${sv_args[@]}"
fi

# Merge promoted discoveries into generation loci_catalog.tsv
MERGED_CATALOG_TSV="${CAT_OUT_DIR}/loci_catalog_${REF_BUILD}.tsv"
MERGED_SUMMARY_JSON="${CAT_OUT_DIR}/loci_catalog_${REF_BUILD}_summary.json"

cat_args=(
    --discovery-tsv "${DISCOVERY_PROMOTED_TSV}"
    --ref-build "${REF_BUILD}"
    --out-catalog "${MERGED_CATALOG_TSV}"
    --out-summary "${MERGED_SUMMARY_JSON}"
)
if [[ -n "${SV_ORF_PROMOTED_TSV}" && -s "${SV_ORF_PROMOTED_TSV}" ]]; then
    cat_args=(--discovery-tsv "${SV_ORF_PROMOTED_TSV}" "${cat_args[@]}")
fi
if [[ -f "${SEED_CATALOG}" ]]; then
    cat_args=(--existing-catalog "${SEED_CATALOG}" "${cat_args[@]}")
fi

echo "[Info] Merging promoted discoveries into ${MERGED_CATALOG_TSV}..."
"${PYTHON_EXE}" -m pan_herv.catalog.build_catalog "${cat_args[@]}"

# Verify outputs exist and are non-empty before writing terminal receipt
for out_f in "${DISCOVERY_AUDIT_TSV}" "${DISCOVERY_PROMOTED_TSV}" "${MERGED_CATALOG_TSV}"; do
    if [[ ! -s "${out_f}" ]]; then
        echo "[FATAL] Expected output missing or empty: ${out_f}" >&2
        exit 1
    fi
done

hash_file() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    else
        shasum -a 256 "$1" | awk '{print $1}'
    fi
}

MANIFEST_FINAL="${MANIFEST_DIR}/discovery_${REF_BUILD}.manifest"
MANIFEST_TMP="${MANIFEST_DIR}/.discovery_${REF_BUILD}.manifest.$$"
{
    printf 'generation_id\t%s\n'          "${GENERATION_ID}"
    printf 'stage\t%s\n'                  "discovery_terminal"
    printf 'status\t%s\n'                 "COMPLETE"
    printf 'ref_build\t%s\n'              "${REF_BUILD}"
    printf 'slurm_job_id\t%s\n'           "${SLURM_JOB_ID:-NA}"
    printf 'audit_tsv\t%s\n'              "${DISCOVERY_AUDIT_TSV}"
    printf 'audit_sha256\t%s\n'           "$(hash_file "${DISCOVERY_AUDIT_TSV}")"
    printf 'promoted_tsv\t%s\n'           "${DISCOVERY_PROMOTED_TSV}"
    printf 'promoted_sha256\t%s\n'        "$(hash_file "${DISCOVERY_PROMOTED_TSV}")"
    printf 'merged_catalog_tsv\t%s\n'     "${MERGED_CATALOG_TSV}"
    printf 'merged_catalog_sha256\t%s\n'  "$(hash_file "${MERGED_CATALOG_TSV}")"
    printf 'assembly_list_sha256\t%s\n'   "$(hash_file "${ASSEMBLY_FILE_LIST}")"
    printf 'completed_utc\t%s\n'          "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "${MANIFEST_TMP}"
mv -f "${MANIFEST_TMP}" "${MANIFEST_FINAL}"

echo "[Info] Discovery stage COMPLETE. Terminal receipt: ${MANIFEST_FINAL}"
