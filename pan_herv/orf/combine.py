"""Generalized combiner, QC validator, and stratified summary generator for pan_herv.

Ingests:
  1. Locus catalog TSV (``LOCUS_CATALOG_COLUMNS``),
  2. Extraction manifest TSV (``EXTRACTION_MANIFEST_COLUMNS``), and
  3. Per-locus ORF/domain output TSV(s) (``ORF_RECORD_COLUMNS`` or compatible dicts).

Enforces HML-2 pangenome integrity guarantees across all HERV and *Metaviridae* families:
  * Fail-closed separation via ``canonicalize_presence_and_error``: ``Technical_Error``
    rows are ALWAYS retained with an explicit cause and ``qc_pass="false"``, and NEVER
    enter biological-absence or allele-frequency denominators.
  * Automated QC flagging: ``N_RUN``, ``SEGDUP_MULTI_COPY``, ``SPAN_OUTLIER``,
    ``NESTED_TE_PRESENT``, ``LOW_IDENTITY_COVERAGE``, and ``TECHNICAL_ERROR``.
  * Atomic TSV writes for:
      1. Unified per-haplotype ORF/domain record table (``ORF_RECORD_COLUMNS``),
      2. Per-locus summary TSV,
      3. Per-donor ORF burden TSV stratified by ``(sample_id, element_class, family)``
         so ``HERV_Retroviridae`` and ``LTR_Retrotransposon_Metaviridae`` remain strictly
         separated.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
import tempfile
import zlib
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple, Union

from pan_herv.orf.orf_caller import (
    COVERAGE_FLOOR_FOR_IDENTITY,
    ORF_STATUS_ABSENT,
    ORF_STATUS_NOT_EVALUABLE,
    TRANSLATION_COMPETENT_STATUSES,
    max_n_run,
)
from pan_herv.schema import (
    BIOLOGICAL_ABSENCE,
    EXTRACTION_MANIFEST_COLUMNS,
    LOCUS_CATALOG_COLUMNS,
    ORF_NOT_EVALUABLE,
    ORF_NOVEL_IN_NONREF_INSERTION,
    ORF_RECORD_COLUMNS,
    ORF_REF_DISRUPTED_HAP_DISRUPTED,
    ORF_REF_DISRUPTED_HAP_RESTORED,
    ORF_REF_INTACT_HAP_DISRUPTED,
    ORF_REF_INTACT_HAP_INTACT,
    PRESENT_HOST_GENE,
    PRESENT_MULTI_COPY,
    PRESENT_PROVIRUS,
    PRESENT_SOLO_LTR,
    PRESENT_TRUNCATED,
    TECHNICAL_ERROR,
    LocusRecord,
    atomic_write_tsv,
    canonicalize_presence_and_error,
    load_locus_catalog,
    read_tsv,
)

# --- Automated QC flag constants ---
QC_FLAG_N_RUN = "N_RUN"
QC_FLAG_SEGDUP_MULTI_COPY = "SEGDUP_MULTI_COPY"
QC_FLAG_SPAN_OUTLIER = "SPAN_OUTLIER"
QC_FLAG_NESTED_TE_PRESENT = "NESTED_TE_PRESENT"
QC_FLAG_LOW_IDENTITY_COVERAGE = "LOW_IDENTITY_COVERAGE"
QC_FLAG_TECHNICAL_ERROR = "TECHNICAL_ERROR"

# Flags that fail qc_pass; NESTED_TE_PRESENT is an explicit biological mosaic warning.
HARD_FAIL_QC_FLAGS = frozenset({
    QC_FLAG_TECHNICAL_ERROR,
    QC_FLAG_N_RUN,
    QC_FLAG_SEGDUP_MULTI_COPY,
    QC_FLAG_SPAN_OUTLIER,
    QC_FLAG_LOW_IDENTITY_COVERAGE,
})

DEFAULT_N_RUN_THRESHOLD_BP: int = 20
_MULTI_COPY_ID_RE = re.compile(r"(?:_alt\d+|_part\d+|_asmdup|_multicopy)", re.IGNORECASE)


LOCUS_SUMMARY_COLUMNS: Tuple[str, ...] = (
    "locus_id",
    "element_class",
    "family",
    "subfamily",
    "gene_symbol",
    "ref_build",
    "ref_state",
    "n_total_haplotypes",
    "n_interrogated_haplotypes",
    "n_technical_error",
    "n_biological_absent",
    "n_present_haplotypes",
    "presence_frequency",
    "biological_absence_frequency",
    "n_provirus",
    "n_solo_ltr",
    "n_truncated_element",
    "n_host_gene",
    "n_multi_copy",
    "n_ref_intact_hap_intact",
    "n_ref_intact_hap_disrupted",
    "n_ref_disrupted_hap_restored",
    "n_ref_disrupted_hap_disrupted",
    "n_novel_orf_expanded",
    "n_qc_pass_rows",
    "n_qc_fail_rows",
    "n_nested_te_haps",
)

DONOR_BURDEN_COLUMNS: Tuple[str, ...] = (
    "sample_id",
    "element_class",
    "family",
    "n_haplotypes_interrogated",
    "n_haplotypes_technical_error",
    "n_haplotypes_biological_absent",
    "n_haplotypes_present",
    "n_intact_orfs",
    "n_intact_orfs_qc_pass",
    "n_disrupted_orfs",
    "n_ref_disrupted_hap_restored",
    "n_ref_intact_hap_disrupted",
    "n_novel_orf_expanded",
    "n_intact_gag",
    "n_intact_capsid",
    "n_intact_pro",
    "n_intact_pol",
    "n_intact_env",
    "n_intact_accessory",
    "n_intact_orf1p",
    "n_intact_orf2p",
)


# --- Parsing and coercion helpers ---

def _to_int_or_none(value: object) -> Optional[int]:
    if value is None:
        return None
    s = str(value).strip()
    if not s or s.upper() in {"NA", "NONE", "NAN"}:
        return None
    try:
        return int(float(s))
    except ValueError:
        return None


def _to_float_or_none(value: object) -> Optional[float]:
    if value is None:
        return None
    s = str(value).strip()
    if not s or s.upper() in {"NA", "NONE", "NAN"}:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _to_bool(value: object) -> bool:
    if isinstance(value, bool):
        return value
    s = str(value or "").strip().lower()
    return s in {"true", "1", "yes", "y"}


def _fmt_rate(num: int, denom: int) -> str:
    if denom <= 0:
        return "NA"
    return f"{num / float(denom):.4f}"


def _parse_existing_flags(raw_flags: object) -> List[str]:
    flags: List[str] = []
    for token in str(raw_flags or "").split(";"):
        tok = token.strip()
        if tok and tok.upper() not in {"NONE", "NA"} and tok not in flags:
            flags.append(tok)
    return flags


# --- Automated QC evaluation ---

def evaluate_qc_flags(
    *,
    presence_call: str,
    structural_state: str,
    ref_state: str = "provirus",
    segdup_flag: str = "unknown",
    extracted_span: Optional[int] = None,
    ref_gap: Optional[int] = None,
    span_delta: Optional[int] = None,
    id_full: str = "",
    nested_te_detected: bool = False,
    max_n_run_bp: Optional[int] = None,
    sequence: Optional[str] = None,
    ref_coverage: Optional[float] = None,
    nt_identity_vs_ref: str = "",
    aa_identity_vs_ref: str = "",
    ref_aa_len: Optional[int] = None,
    ref_comparison: str = "",
    existing_flags: Iterable[str] = (),
    min_n_run_bp: int = DEFAULT_N_RUN_THRESHOLD_BP,
    fail_on_nested_te: bool = False,
) -> Tuple[List[str], bool]:
    """Compute automated QC flags and ``qc_pass`` boolean for one ORF/haplotype record.

    Flags supported:
      * ``TECHNICAL_ERROR``: interrogation failure.
      * ``N_RUN``: internal N stretch >= ``min_n_run_bp`` (default 20 bp).
      * ``SEGDUP_MULTI_COPY``: segmental-duplication locus with abnormal span or
        multi-copy signal.
      * ``SPAN_OUTLIER``: extracted span far outside expected window without
        proviral expansion support.
      * ``NESTED_TE_PRESENT``: nested TE mosaicism detected inside locus span.
      * ``LOW_IDENTITY_COVERAGE``: present coding feature compared against a coding
        reference with coverage < ``COVERAGE_FLOOR_FOR_IDENTITY`` (0.30) or ``"NA"``
        identity.
    """
    flags: List[str] = list(_parse_existing_flags(";".join(existing_flags)))

    def _add(flag: str) -> None:
        if flag not in flags:
            flags.append(flag)

    # 1. TECHNICAL_ERROR
    if presence_call == "technical_error" or structural_state == TECHNICAL_ERROR:
        _add(QC_FLAG_TECHNICAL_ERROR)
        return flags, False

    # 2. N_RUN (internal N stretch >= 20 bp)
    n_run = max_n_run_bp
    if n_run is None and sequence:
        n_run = max_n_run(sequence)
    if n_run is not None and n_run >= min_n_run_bp:
        _add(QC_FLAG_N_RUN)

    # 3. NESTED_TE_PRESENT
    if nested_te_detected:
        _add(QC_FLAG_NESTED_TE_PRESENT)

    # Remaining checks apply only to present loci.
    if presence_call != "present":
        hard_fail = set(HARD_FAIL_QC_FLAGS)
        if fail_on_nested_te:
            hard_fail.add(QC_FLAG_NESTED_TE_PRESENT)
        return flags, not any(f in hard_fail for f in flags)

    # Determine whether large positive span_delta is legitimate solo-LTR/empty -> provirus expansion.
    has_proviral_expansion = (
        ref_state in {"solo_ltr", "empty_site"}
        and span_delta is not None
        and 1500 <= span_delta <= 15000
        and (
            structural_state == PRESENT_PROVIRUS
            or ref_comparison == ORF_NOVEL_IN_NONREF_INSERTION
        )
    )

    # 4. SEGDUP_MULTI_COPY
    is_segdup = str(segdup_flag or "").strip().lower() == "true"
    has_multi_copy_signal = (
        structural_state == PRESENT_MULTI_COPY
        or bool(_MULTI_COPY_ID_RE.search(id_full or ""))
    )
    has_segdup_span_anomaly = (
        is_segdup
        and not has_proviral_expansion
        and span_delta is not None
        and ref_gap is not None
        and ref_gap > 0
        and abs(span_delta) > max(2000, int(ref_gap * 0.50))
    )
    if (is_segdup and (has_multi_copy_signal or has_segdup_span_anomaly)) or (
        structural_state == PRESENT_MULTI_COPY and is_segdup
    ):
        _add(QC_FLAG_SEGDUP_MULTI_COPY)

    # 5. SPAN_OUTLIER (span far outside expected window without proviral expansion support)
    if extracted_span is not None:
        if extracted_span <= 0:
            _add(QC_FLAG_SPAN_OUTLIER)
        elif ref_gap is not None and ref_gap > 0:
            if not has_proviral_expansion:
                # Allow nested TE insertions of moderate size (<= 8 kb) without double-flagging
                # as an unexplained span outlier, unless truly extreme.
                upper_delta_limit = max(5000, int(ref_gap * 1.50))
                if nested_te_detected:
                    upper_delta_limit = max(upper_delta_limit, 8500)
                if span_delta is not None and span_delta > upper_delta_limit:
                    _add(QC_FLAG_SPAN_OUTLIER)
                elif (
                    structural_state not in {PRESENT_SOLO_LTR, PRESENT_TRUNCATED}
                    and extracted_span < max(50, int(ref_gap * 0.20))
                ):
                    _add(QC_FLAG_SPAN_OUTLIER)
        else:
            if not has_proviral_expansion and extracted_span > 30000:
                _add(QC_FLAG_SPAN_OUTLIER)

    # 6. LOW_IDENTITY_COVERAGE
    is_ref_compared_coding = (
        structural_state != PRESENT_SOLO_LTR
        and ref_comparison not in {ORF_NOVEL_IN_NONREF_INSERTION, ORF_NOT_EVALUABLE}
        and (ref_aa_len is None or ref_aa_len > 0)
    )
    if is_ref_compared_coding:
        nt_na = str(nt_identity_vs_ref or "").strip().upper() == "NA"
        aa_na = str(aa_identity_vs_ref or "").strip().upper() == "NA"
        low_cov = ref_coverage is not None and ref_coverage < COVERAGE_FLOOR_FOR_IDENTITY
        if low_cov or nt_na or aa_na:
            _add(QC_FLAG_LOW_IDENTITY_COVERAGE)

    hard_fail = set(HARD_FAIL_QC_FLAGS)
    if fail_on_nested_te:
        hard_fail.add(QC_FLAG_NESTED_TE_PRESENT)
    qc_pass = not any(f in hard_fail for f in flags)
    return flags, qc_pass


# --- Combining and summarizing ---

def _default_structural_state(raw_canonical: str, ref_state: str, status_detail: str) -> str:
    """Refine generic ``Provirus_Present`` when catalog/detail indicates host gene or solo-LTR."""
    if raw_canonical != PRESENT_PROVIRUS:
        return raw_canonical
    detail_low = (status_detail or "").lower()
    if "solo_ltr" in detail_low or "solo-ltr" in detail_low:
        return PRESENT_SOLO_LTR
    if "multi_copy" in detail_low or "multicopy" in detail_low:
        return PRESENT_MULTI_COPY
    if ref_state == "host_gene":
        return PRESENT_HOST_GENE
    return PRESENT_PROVIRUS


def _technical_cause(primary_detail: object, fallback_status: object) -> str:
    for val in (primary_detail, fallback_status):
        s = str(val or "").strip()
        if s and s.upper() not in {"NA", "NONE", "NAN"} and s != TECHNICAL_ERROR:
            return s
    return "UNSPECIFIED_TECHNICAL_ERROR"


def _infer_locus_from_filename(path: Path) -> str:
    name = path.name
    for suffix in (".orf.tsv", ".tsv"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def _load_orf_records_from_paths(paths: Sequence[Path | str]) -> List[Dict[str, str]]:
    records: List[Dict[str, str]] = []

    def _ingest_file(file_path: Path) -> None:
        inferred_locus = _infer_locus_from_filename(file_path)
        for row in read_tsv(file_path):
            if not (row.get("locus_id") or "").strip():
                seq_id = (row.get("seq_id") or "").strip()
                if "|" in seq_id:
                    loc, ident = seq_id.split("|", 1)
                    row["locus_id"] = loc.strip()
                    if not (row.get("id_full") or "").strip():
                        row["id_full"] = ident.strip()
                else:
                    row["locus_id"] = inferred_locus
            if not (row.get("id_full") or "").strip():
                seq_id = (row.get("seq_id") or "").strip()
                if "|" in seq_id:
                    row["id_full"] = seq_id.split("|", 1)[1].strip()
                elif seq_id:
                    row["id_full"] = seq_id
            records.append(row)

    for raw_p in paths:
        p = Path(raw_p)
        if p.is_dir():
            for child in sorted(p.glob("*.tsv")):
                _ingest_file(child)
        else:
            _ingest_file(p)
    return records


def _classify_feature_bucket(feature_name: str, element_class: str = "") -> Optional[str]:
    f = (feature_name or "").strip().lower()
    if f in {"orf1", "orf1p"} or f.startswith("orf1p_"):
        return "orf1p"
    if f in {"orf2", "orf2p", "orf2p_en", "orf2p_rt"} or f.startswith("orf2p_"):
        return "orf2p"
    if element_class == "NonLTR_Retrotransposon_LINE1" and (f in {"pol", "rt"} or f.startswith("pol_")):
        return "orf2p"
    if f in {"gag"} or f.startswith("gag_"):
        return "gag"
    if f in {"capsid", "rf1"} or "capsid" in f:
        return "capsid"
    if f in {"pro", "protease", "dutpase", "rf2"} or f.startswith("pro_"):
        return "pro"
    if f in {"pol", "rt", "integrase"} or f.startswith("pol_"):
        return "pol"
    if f in {"env", "syncytin", "suppressyn"} or f.startswith("env_"):
        return "env"
    if f in {"rec", "np9", "accessory"} or f.startswith("rec_") or f.startswith("np9_"):
        return "accessory"
    return None


def combine_records(
    catalog: Sequence[LocusRecord],
    manifest_rows: Sequence[Mapping[str, object]],
    orf_rows: Sequence[Mapping[str, object]],
    *,
    min_n_run_bp: int = DEFAULT_N_RUN_THRESHOLD_BP,
    fail_on_nested_te: bool = False,
) -> Tuple[List[Dict[str, object]], List[Dict[str, object]], List[Dict[str, object]]]:
    """Combine catalog, extraction manifest, and per-locus ORF rows into three summary tables.

    Returns ``(unified_orf_rows, locus_summary_rows, donor_burden_rows)``.
    """
    catalog_by_id: Dict[str, LocusRecord] = {rec.locus_id: rec for rec in catalog}

    # Index ORF rows by (locus_id, id_full)
    orf_by_key: Dict[Tuple[str, str], List[Mapping[str, object]]] = defaultdict(list)
    for row in orf_rows:
        loc_id = str(row.get("locus_id", "")).strip()
        id_full = str(row.get("id_full", "")).strip()
        seq_id = str(row.get("seq_id", "")).strip()
        if "|" in seq_id:
            s_loc, s_ident = seq_id.split("|", 1)
            if not loc_id:
                loc_id = s_loc.strip()
            if not id_full:
                id_full = s_ident.strip()
        if not id_full:
            s_id = str(row.get("sample_id", "")).strip()
            hap = str(row.get("haplotype", "")).strip()
            id_full = f"{s_id}#{hap}" if s_id and hap else (seq_id or s_id)
        orf_by_key[(loc_id, id_full)].append(row)

    unified_rows: List[Dict[str, object]] = []
    seen_keys: Set[Tuple[str, str]] = set()

    def _build_record(
        loc: Optional[LocusRecord],
        locus_id: str,
        sample_id: str,
        haplotype: str,
        id_full: str,
        ref_build: str,
        presence_call: str,
        structural_state: str,
        structural_detail: str,
        extracted_span: Optional[int],
        ref_gap: Optional[int],
        span_delta: Optional[int],
        orf_row: Optional[Mapping[str, object]],
    ) -> Dict[str, object]:
        element_class = (
            loc.element_class if loc is not None
            else str((orf_row or {}).get("element_class", "") or "Other_LTR_Retroelement")
        )
        family = loc.family if loc is not None else str((orf_row or {}).get("family", ""))
        subfamily = loc.subfamily if loc is not None else str((orf_row or {}).get("subfamily", ""))
        gene_symbol = loc.gene_symbol if loc is not None else str((orf_row or {}).get("gene_symbol", ""))
        ref_state = loc.ref_state if loc is not None else "provirus"
        segdup_flag = loc.segdup_flag if loc is not None else "unknown"

        nested_detected = _to_bool((orf_row or {}).get("nested_te_detected", False))
        nested_summary = str((orf_row or {}).get("nested_te_summary", "") or "")
        if not nested_detected and loc is not None and loc.nested_te_flag.lower() == "true" and presence_call == "present":
            nested_detected = True
            if not nested_summary:
                nested_summary = "catalog_nested_te_flagged"

        if presence_call == "technical_error":
            feature_name = str((orf_row or {}).get("feature_name", "") or "locus")
            annotation_source = str((orf_row or {}).get("annotation_source", "") or "none")
            orf_status = ORF_STATUS_NOT_EVALUABLE
            ref_comparison = ORF_NOT_EVALUABLE
            orf_aa_len: object = "NA"
            ref_aa_len: object = "NA"
            aa_len_ratio = "NA"
            nt_id = "NA"
            aa_id = "NA"
            nonsyn: object = "NA"
            premature_stops: object = "NA"
            frameshifts: object = "NA"
            hmmer_hit = ""
            hmmer_eval = "NA"
            ref_cov = None
            n_run_bp = None
        elif presence_call == "absent":
            feature_name = str((orf_row or {}).get("feature_name", "") or "locus")
            annotation_source = str((orf_row or {}).get("annotation_source", "") or "none")
            orf_status = ORF_STATUS_ABSENT
            ref_comparison = ORF_NOT_EVALUABLE
            orf_aa_len = 0
            ref_aa_len = _to_int_or_none((orf_row or {}).get("ref_aa_len"))
            if ref_aa_len is None:
                ref_aa_len = "NA"
            aa_len_ratio = "NA"
            nt_id = "NA"
            aa_id = "NA"
            nonsyn = 0
            premature_stops = 0
            frameshifts = 0
            hmmer_hit = ""
            hmmer_eval = "NA"
            ref_cov = None
            n_run_bp = _to_int_or_none((orf_row or {}).get("max_n_run_bp") or (orf_row or {}).get("max_n_run"))
        else:
            r = orf_row or {}
            feature_name = str(r.get("feature_name", "") or ("solo_ltr" if structural_state == PRESENT_SOLO_LTR else "orf_1"))
            annotation_source = str(r.get("annotation_source", "") or "six_frame_orf")
            orf_status = str(r.get("orf_status", "") or (ORF_STATUS_ABSENT if structural_state == PRESENT_SOLO_LTR else ORF_STATUS_NOT_EVALUABLE))
            ref_comparison = str(r.get("ref_comparison", "") or ORF_NOT_EVALUABLE)
            orf_aa_len_int = _to_int_or_none(r.get("orf_aa_len"))
            ref_aa_len_int = _to_int_or_none(r.get("ref_aa_len"))
            orf_aa_len = orf_aa_len_int if orf_aa_len_int is not None else 0
            ref_aa_len = ref_aa_len_int if ref_aa_len_int is not None else 0
            aa_len_ratio = str(r.get("aa_len_ratio", "") or "NA")
            nt_id = str(r.get("nt_identity_vs_ref", "") or "NA")
            aa_id = str(r.get("aa_identity_vs_ref", "") or "NA")
            nonsyn = _to_int_or_none(r.get("nonsyn_count"))
            nonsyn = nonsyn if nonsyn is not None else 0
            premature_stops = _to_int_or_none(r.get("premature_stop_count"))
            premature_stops = premature_stops if premature_stops is not None else 0
            frameshifts = _to_int_or_none(r.get("frameshift_count"))
            frameshifts = frameshifts if frameshifts is not None else 0
            hmmer_hit = str(r.get("hmmer_domain_hit", "") or "")
            hmmer_eval = str(r.get("hmmer_evalue", "") or "NA")
            ref_cov = _to_float_or_none(r.get("ref_coverage"))
            n_run_bp = _to_int_or_none(r.get("max_n_run_bp") or r.get("max_n_run"))

        existing_flags = _parse_existing_flags((orf_row or {}).get("qc_flags", ""))
        qc_flags, qc_pass = evaluate_qc_flags(
            presence_call=presence_call,
            structural_state=structural_state,
            ref_state=ref_state,
            segdup_flag=segdup_flag,
            extracted_span=extracted_span,
            ref_gap=ref_gap,
            span_delta=span_delta,
            id_full=id_full,
            nested_te_detected=nested_detected,
            max_n_run_bp=n_run_bp,
            sequence=str((orf_row or {}).get("sequence", "") or "") or None,
            ref_coverage=ref_cov,
            nt_identity_vs_ref=nt_id,
            aa_identity_vs_ref=aa_id,
            ref_aa_len=_to_int_or_none(ref_aa_len),
            ref_comparison=ref_comparison,
            existing_flags=existing_flags,
            min_n_run_bp=min_n_run_bp,
            fail_on_nested_te=fail_on_nested_te,
        )

        return {
            "locus_id": locus_id,
            "id_full": id_full,
            "sample_id": sample_id,
            "haplotype": haplotype,
            "element_class": element_class,
            "family": family,
            "subfamily": subfamily,
            "gene_symbol": gene_symbol,
            "ref_build": ref_build,
            "presence_call": presence_call,
            "structural_state": structural_state,
            "structural_detail": structural_detail,
            "extracted_span": extracted_span if extracted_span is not None else "NA",
            "span_delta": span_delta if span_delta is not None else "NA",
            "nested_te_detected": str(nested_detected).lower(),
            "nested_te_summary": nested_summary,
            "feature_name": feature_name,
            "annotation_source": annotation_source,
            "orf_status": orf_status,
            "ref_comparison": ref_comparison,
            "orf_aa_len": orf_aa_len,
            "ref_aa_len": ref_aa_len,
            "aa_len_ratio": aa_len_ratio,
            "nt_identity_vs_ref": nt_id,
            "aa_identity_vs_ref": aa_id,
            "nonsyn_count": nonsyn,
            "premature_stop_count": premature_stops,
            "frameshift_count": frameshifts,
            "hmmer_domain_hit": hmmer_hit,
            "hmmer_evalue": hmmer_eval,
            "qc_flags": ";".join(qc_flags),
            "qc_pass": str(qc_pass).lower(),
        }

    # Step 1: Process every row in the extraction manifest (fail-closed authority).
    for m_row in manifest_rows:
        locus_id = str(m_row.get("locus_id", "")).strip()
        sample_id = str(m_row.get("sample_id", "")).strip()
        haplotype = str(m_row.get("haplotype", "")).strip()
        id_full = str(m_row.get("id_full", "")).strip() or f"{sample_id}#{haplotype}"
        loc = catalog_by_id.get(locus_id)
        ref_build = str(m_row.get("ref_build", "")).strip() or (loc.ref_build if loc else "GRCh38")
        raw_status = str(m_row.get("extraction_status", "")).strip()
        status_detail = str(m_row.get("status_detail", "")).strip()
        extracted_span = _to_int_or_none(m_row.get("extracted_span"))
        ref_gap = _to_int_or_none(m_row.get("ref_gap"))
        span_delta = _to_int_or_none(m_row.get("span_delta"))
        if span_delta is None and extracted_span is not None and ref_gap is not None:
            span_delta = extracted_span - ref_gap

        key = (locus_id, id_full)
        seen_keys.add(key)
        matched_orfs = orf_by_key.get(key, [])

        m_presence, m_canonical = canonicalize_presence_and_error(raw_status)

        # Fail-closed: if manifest declares Technical_Error, preserve explicit cause and never
        # let it silently become biological absence or present.
        if m_presence == "technical_error":
            cause = _technical_cause(status_detail, raw_status)
            unified_rows.append(
                _build_record(
                    loc, locus_id, sample_id, haplotype, id_full, ref_build,
                    presence_call="technical_error",
                    structural_state=TECHNICAL_ERROR,
                    structural_detail=cause,
                    extracted_span=extracted_span,
                    ref_gap=ref_gap,
                    span_delta=span_delta,
                    orf_row=None,
                )
            )
            continue

        # Interrogated biological absence
        if m_presence == "absent":
            detail = status_detail or raw_status or BIOLOGICAL_ABSENCE
            unified_rows.append(
                _build_record(
                    loc, locus_id, sample_id, haplotype, id_full, ref_build,
                    presence_call="absent",
                    structural_state=BIOLOGICAL_ABSENCE,
                    structural_detail=detail,
                    extracted_span=extracted_span,
                    ref_gap=ref_gap,
                    span_delta=span_delta,
                    orf_row=None,
                )
            )
            continue

        # Manifest says present (OK): merge with ORF rows.
        ref_state = loc.ref_state if loc else "provirus"
        default_state = _default_structural_state(m_canonical, ref_state, status_detail)

        if not matched_orfs:
            if default_state == PRESENT_SOLO_LTR:
                unified_rows.append(
                    _build_record(
                        loc, locus_id, sample_id, haplotype, id_full, ref_build,
                        presence_call="present",
                        structural_state=PRESENT_SOLO_LTR,
                        structural_detail=status_detail or "solo_ltr_no_orf",
                        extracted_span=extracted_span,
                        ref_gap=ref_gap,
                        span_delta=span_delta,
                        orf_row=None,
                    )
                )
            else:
                # Fail-closed: extraction succeeded but ORF stage produced zero rows -> Technical_Error!
                unified_rows.append(
                    _build_record(
                        loc, locus_id, sample_id, haplotype, id_full, ref_build,
                        presence_call="technical_error",
                        structural_state=TECHNICAL_ERROR,
                        structural_detail="ORF_Analysis_Error:MISSING_ORF_OUTPUT",
                        extracted_span=extracted_span,
                        ref_gap=ref_gap,
                        span_delta=span_delta,
                        orf_row=None,
                    )
                )
            continue

        for orf_row in matched_orfs:
            raw_orf_state = str(orf_row.get("structural_state", "") or "").strip()
            raw_orf_pres = str(orf_row.get("presence_call", "") or "").strip().lower()

            # Check if ORF-stage itself reported a technical error or absence.
            if raw_orf_pres == "technical_error" or (
                raw_orf_state and canonicalize_presence_and_error(raw_orf_state)[0] == "technical_error"
            ):
                cause = _technical_cause(orf_row.get("structural_detail"), raw_orf_state or "ORF_Analysis_Error")
                unified_rows.append(
                    _build_record(
                        loc, locus_id, sample_id, haplotype, id_full, ref_build,
                        presence_call="technical_error",
                        structural_state=TECHNICAL_ERROR,
                        structural_detail=cause,
                        extracted_span=extracted_span,
                        ref_gap=ref_gap,
                        span_delta=span_delta,
                        orf_row=orf_row,
                    )
                )
                continue

            if raw_orf_state:
                o_pres, o_canon = canonicalize_presence_and_error(raw_orf_state)
            else:
                o_pres, o_canon = ("present", default_state)

            if o_pres == "absent":
                unified_rows.append(
                    _build_record(
                        loc, locus_id, sample_id, haplotype, id_full, ref_build,
                        presence_call="absent",
                        structural_state=BIOLOGICAL_ABSENCE,
                        structural_detail=str(orf_row.get("structural_detail") or status_detail or BIOLOGICAL_ABSENCE),
                        extracted_span=extracted_span,
                        ref_gap=ref_gap,
                        span_delta=span_delta,
                        orf_row=orf_row,
                    )
                )
                continue

            final_state = _default_structural_state(o_canon, ref_state, status_detail)
            detail = str(orf_row.get("structural_detail") or status_detail or "ok")
            row_span = _to_int_or_none(orf_row.get("extracted_span"))
            row_delta = _to_int_or_none(orf_row.get("span_delta"))
            unified_rows.append(
                _build_record(
                    loc, locus_id, sample_id, haplotype, id_full, ref_build,
                    presence_call="present",
                    structural_state=final_state,
                    structural_detail=detail,
                    extracted_span=row_span if row_span is not None else extracted_span,
                    ref_gap=ref_gap,
                    span_delta=row_delta if row_delta is not None else span_delta,
                    orf_row=orf_row,
                )
            )

    # Step 2: Retain any standalone ORF rows not listed in manifest (still canonicalized fail-closed).
    for (locus_id, id_full), extra_orfs in sorted(orf_by_key.items()):
        if (locus_id, id_full) in seen_keys:
            continue
        loc = catalog_by_id.get(locus_id)
        for orf_row in extra_orfs:
            sample_id = str(orf_row.get("sample_id", "")).strip() or id_full.split("#")[0]
            haplotype = str(orf_row.get("haplotype", "")).strip() or (
                id_full.split("#")[1] if "#" in id_full else "1"
            )
            ref_build = str(orf_row.get("ref_build", "")).strip() or (loc.ref_build if loc else "GRCh38")
            raw_state = str(orf_row.get("structural_state", "") or "").strip()
            raw_pres = str(orf_row.get("presence_call", "") or "").strip().lower()
            if raw_pres == "technical_error":
                pres_call, canon_state = "technical_error", TECHNICAL_ERROR
            elif raw_state:
                pres_call, canon_state = canonicalize_presence_and_error(raw_state)
            elif raw_pres == "absent":
                pres_call, canon_state = "absent", BIOLOGICAL_ABSENCE
            elif raw_pres == "present":
                pres_call, canon_state = "present", PRESENT_PROVIRUS
            else:
                pres_call, canon_state = "technical_error", TECHNICAL_ERROR

            ref_state = loc.ref_state if loc else "provirus"
            if pres_call == "present":
                canon_state = _default_structural_state(canon_state, ref_state, str(orf_row.get("structural_detail", "")))
            detail = (
                _technical_cause(orf_row.get("structural_detail"), raw_state)
                if pres_call == "technical_error"
                else str(orf_row.get("structural_detail", "") or "")
            )
            unified_rows.append(
                _build_record(
                    loc, locus_id, sample_id, haplotype, id_full, ref_build,
                    presence_call=pres_call,
                    structural_state=canon_state,
                    structural_detail=detail,
                    extracted_span=_to_int_or_none(orf_row.get("extracted_span")),
                    ref_gap=None,
                    span_delta=_to_int_or_none(orf_row.get("span_delta")),
                    orf_row=orf_row,
                )
            )

    # Deterministic sort of unified table
    unified_rows.sort(
        key=lambda r: (
            str(r["locus_id"]),
            str(r["sample_id"]),
            str(r["haplotype"]),
            str(r["id_full"]),
            str(r["feature_name"]),
        )
    )

    # --- Build Per-Locus Summary Table ---
    rows_by_locus: Dict[str, List[Dict[str, object]]] = defaultdict(list)
    for row in unified_rows:
        rows_by_locus[str(row["locus_id"])].append(row)

    all_locus_ids = sorted(set(catalog_by_id.keys()) | set(rows_by_locus.keys()))
    locus_summary_rows: List[Dict[str, object]] = []

    for locus_id in all_locus_ids:
        loc = catalog_by_id.get(locus_id)
        l_rows = rows_by_locus.get(locus_id, [])
        if not l_rows and loc is None:
            continue

        # Collapse to haplotype-level presence/structure (keyed by (sample_id, haplotype, id_full)).
        hap_presence: Dict[Tuple[str, str, str], str] = {}
        hap_structure: Dict[Tuple[str, str, str], str] = {}
        nested_haps: Set[Tuple[str, str, str]] = set()

        n_ref_intact_hap_intact = 0
        n_ref_intact_hap_disrupted = 0
        n_ref_disrupted_hap_restored = 0
        n_ref_disrupted_hap_disrupted = 0
        n_novel_orf_expanded = 0
        n_qc_pass_rows = 0
        n_qc_fail_rows = 0

        for r in l_rows:
            hkey = (str(r["sample_id"]), str(r["haplotype"]), str(r["id_full"]))
            pcall = str(r["presence_call"])
            sstate = str(r["structural_state"])

            # Fail-closed priority per haplotype: technical_error > present > absent
            prev_p = hap_presence.get(hkey)
            if prev_p is None:
                hap_presence[hkey] = pcall
                hap_structure[hkey] = sstate
            elif prev_p != "technical_error" and pcall == "technical_error":
                hap_presence[hkey] = "technical_error"
                hap_structure[hkey] = TECHNICAL_ERROR
            elif prev_p == "absent" and pcall == "present":
                hap_presence[hkey] = "present"
                hap_structure[hkey] = sstate

            if str(r["nested_te_detected"]).lower() == "true":
                nested_haps.add(hkey)

            if str(r["qc_pass"]).lower() == "true":
                n_qc_pass_rows += 1
            else:
                n_qc_fail_rows += 1

            # Count ORF comparison outcomes strictly on present rows
            if pcall == "present":
                comp = str(r["ref_comparison"])
                if comp == ORF_REF_INTACT_HAP_INTACT:
                    n_ref_intact_hap_intact += 1
                elif comp == ORF_REF_INTACT_HAP_DISRUPTED:
                    n_ref_intact_hap_disrupted += 1
                elif comp == ORF_REF_DISRUPTED_HAP_RESTORED:
                    n_ref_disrupted_hap_restored += 1
                elif comp == ORF_REF_DISRUPTED_HAP_DISRUPTED:
                    n_ref_disrupted_hap_disrupted += 1
                elif comp == ORF_NOVEL_IN_NONREF_INSERTION:
                    n_novel_orf_expanded += 1

        n_total = len(hap_presence)
        n_tech = sum(1 for v in hap_presence.values() if v == "technical_error")
        n_absent = sum(1 for v in hap_presence.values() if v == "absent")
        n_present = sum(1 for v in hap_presence.values() if v == "present")
        # STRICT DENOMINATOR: interrogated haplotypes = present + biological absent (NEVER technical_error!)
        n_interrogated = n_present + n_absent

        n_provirus = sum(1 for k, p in hap_presence.items() if p == "present" and hap_structure[k] == PRESENT_PROVIRUS)
        n_solo_ltr = sum(1 for k, p in hap_presence.items() if p == "present" and hap_structure[k] == PRESENT_SOLO_LTR)
        n_trunc = sum(1 for k, p in hap_presence.items() if p == "present" and hap_structure[k] == PRESENT_TRUNCATED)
        n_host_gene = sum(1 for k, p in hap_presence.items() if p == "present" and hap_structure[k] == PRESENT_HOST_GENE)
        n_multi = sum(1 for k, p in hap_presence.items() if p == "present" and hap_structure[k] == PRESENT_MULTI_COPY)

        sample_r = l_rows[0] if l_rows else None
        locus_summary_rows.append({
            "locus_id": locus_id,
            "element_class": loc.element_class if loc else str(sample_r["element_class"]),
            "family": loc.family if loc else str(sample_r["family"]),
            "subfamily": loc.subfamily if loc else str(sample_r["subfamily"]),
            "gene_symbol": loc.gene_symbol if loc else str(sample_r["gene_symbol"]),
            "ref_build": loc.ref_build if loc else str(sample_r["ref_build"]),
            "ref_state": loc.ref_state if loc else "unknown",
            "n_total_haplotypes": n_total,
            "n_interrogated_haplotypes": n_interrogated,
            "n_technical_error": n_tech,
            "n_biological_absent": n_absent,
            "n_present_haplotypes": n_present,
            "presence_frequency": _fmt_rate(n_present, n_interrogated),
            "biological_absence_frequency": _fmt_rate(n_absent, n_interrogated),
            "n_provirus": n_provirus,
            "n_solo_ltr": n_solo_ltr,
            "n_truncated_element": n_trunc,
            "n_host_gene": n_host_gene,
            "n_multi_copy": n_multi,
            "n_ref_intact_hap_intact": n_ref_intact_hap_intact,
            "n_ref_intact_hap_disrupted": n_ref_intact_hap_disrupted,
            "n_ref_disrupted_hap_restored": n_ref_disrupted_hap_restored,
            "n_ref_disrupted_hap_disrupted": n_ref_disrupted_hap_disrupted,
            "n_novel_orf_expanded": n_novel_orf_expanded,
            "n_qc_pass_rows": n_qc_pass_rows,
            "n_qc_fail_rows": n_qc_fail_rows,
            "n_nested_te_haps": len(nested_haps),
        })

    locus_summary_rows.sort(key=lambda r: (str(r["element_class"]), str(r["family"]), str(r["locus_id"])))

    # --- Build Per-Donor ORF Burden Table stratified by (sample_id, element_class, family) ---
    donor_groups: Dict[Tuple[str, str, str], List[Dict[str, object]]] = defaultdict(list)
    for row in unified_rows:
        gkey = (str(row["sample_id"]), str(row["element_class"]), str(row["family"]))
        donor_groups[gkey].append(row)

    donor_burden_rows: List[Dict[str, object]] = []
    for (sample_id, element_class, family), g_rows in sorted(donor_groups.items()):
        locus_hap_presence: Dict[Tuple[str, str, str], str] = {}
        n_intact = 0
        n_intact_qc_pass = 0
        n_disrupted = 0
        n_restored = 0
        n_lost = 0
        n_novel = 0
        bucket_counts = {
            "gag": 0, "capsid": 0, "pro": 0, "pol": 0,
            "env": 0, "accessory": 0, "orf1p": 0, "orf2p": 0,
        }

        for r in g_rows:
            lh_key = (str(r["locus_id"]), str(r["haplotype"]), str(r["id_full"]))
            pcall = str(r["presence_call"])
            prev_p = locus_hap_presence.get(lh_key)
            if prev_p is None or (prev_p != "technical_error" and pcall == "technical_error") or (prev_p == "absent" and pcall == "present"):
                locus_hap_presence[lh_key] = pcall

            if pcall != "present":
                continue

            status = str(r["orf_status"])
            comp = str(r["ref_comparison"])
            qc_ok = str(r["qc_pass"]).lower() == "true"

            if status in TRANSLATION_COMPETENT_STATUSES:
                n_intact += 1
                if qc_ok:
                    n_intact_qc_pass += 1
                bucket = _classify_feature_bucket(str(r["feature_name"]), element_class=element_class)
                if bucket is not None:
                    bucket_counts[bucket] += 1
            elif status not in {ORF_STATUS_ABSENT, ORF_STATUS_NOT_EVALUABLE}:
                n_disrupted += 1

            if comp == ORF_REF_DISRUPTED_HAP_RESTORED:
                n_restored += 1
            elif comp == ORF_REF_INTACT_HAP_DISRUPTED:
                n_lost += 1
            elif comp == ORF_NOVEL_IN_NONREF_INSERTION:
                n_novel += 1

        n_tech = sum(1 for v in locus_hap_presence.values() if v == "technical_error")
        n_abs = sum(1 for v in locus_hap_presence.values() if v == "absent")
        n_pres = sum(1 for v in locus_hap_presence.values() if v == "present")
        n_interrog = n_pres + n_abs

        donor_burden_rows.append({
            "sample_id": sample_id,
            "element_class": element_class,
            "family": family,
            "n_haplotypes_interrogated": n_interrog,
            "n_haplotypes_technical_error": n_tech,
            "n_haplotypes_biological_absent": n_abs,
            "n_haplotypes_present": n_pres,
            "n_intact_orfs": n_intact,
            "n_intact_orfs_qc_pass": n_intact_qc_pass,
            "n_disrupted_orfs": n_disrupted,
            "n_ref_disrupted_hap_restored": n_restored,
            "n_ref_intact_hap_disrupted": n_lost,
            "n_novel_orf_expanded": n_novel,
            "n_intact_gag": bucket_counts["gag"],
            "n_intact_capsid": bucket_counts["capsid"],
            "n_intact_pro": bucket_counts["pro"],
            "n_intact_pol": bucket_counts["pol"],
            "n_intact_env": bucket_counts["env"],
            "n_intact_accessory": bucket_counts["accessory"],
            "n_intact_orf1p": bucket_counts["orf1p"],
            "n_intact_orf2p": bucket_counts["orf2p"],
        })

    return unified_rows, locus_summary_rows, donor_burden_rows


def _load_domain_summaries_from_paths(paths: Sequence[Path | str]) -> Dict[str, Dict[str, str]]:
    """Load optional HMMER domain summary TSVs keyed by ``orf_id``."""
    by_orf_id: Dict[str, Dict[str, str]] = {}
    for raw_path in paths:
        p = Path(raw_path)
        files = sorted(p.glob("*.tsv")) if p.is_dir() else [p]
        for fp in files:
            if not fp.is_file() or fp.stat().st_size == 0:
                continue
            for row in read_tsv(fp):
                oid = (row.get("orf_id") or "").strip()
                if oid:
                    by_orf_id[oid] = dict(row)
    return by_orf_id


def _apply_domain_annotations(
    orf_rows: List[Dict[str, object]],
    domain_by_orf_id: Mapping[str, Mapping[str, str]],
) -> List[Dict[str, object]]:
    """Enrich ORF rows in-place with HMMER domain hits when ``--domain-input`` is supplied."""
    if not domain_by_orf_id:
        return orf_rows
    enriched: List[Dict[str, object]] = []
    for row in orf_rows:
        out = dict(row)
        locus_id = str(out.get("locus_id", "") or "").strip()
        id_full = str(out.get("id_full", "") or "").strip()
        seq_id = str(out.get("seq_id", "") or "").strip()
        feat = str(out.get("feature_name", "") or "").strip()
        orf_id = str(out.get("orf_id", "") or "").strip()
        candidates = [
            f"{locus_id}|{id_full}__{feat}" if locus_id and id_full and feat else "",
            f"{seq_id}__{feat}" if seq_id and feat else "",
            orf_id,
        ]
        hit = None
        for key in candidates:
            if key and key in domain_by_orf_id:
                hit = domain_by_orf_id[key]
                break
        if hit is not None:
            domain_hits = str(hit.get("domain_hits", "") or hit.get("best_profile", "") or "").strip()
            best_eval = str(hit.get("best_ievalue", "") or "NA").strip()
            primary_feat = str(hit.get("primary_feature", "") or "").strip()
            if domain_hits and not str(out.get("hmmer_domain_hit", "") or "").strip():
                out["hmmer_domain_hit"] = domain_hits
            if best_eval and best_eval != "NA" and str(out.get("hmmer_evalue", "") or "NA") in {"", "NA"}:
                out["hmmer_evalue"] = best_eval
            if primary_feat and primary_feat not in {"unknown", "unclassified"}:
                if feat.startswith("orf_") or feat.startswith("fs_orf_") or feat in {"", "feature_1"}:
                    out["feature_name"] = primary_feat
                if str(out.get("annotation_source", "") or "") in {"", "six_frame_orf", "stop_to_stop_frameshift_rescue"}:
                    out["annotation_source"] = "hmmer_domain"
        enriched.append(out)
    return enriched


_DONOR_ADDITIVE_FIELDS: Tuple[str, ...] = (
    "n_haplotypes_interrogated",
    "n_haplotypes_technical_error",
    "n_haplotypes_biological_absent",
    "n_haplotypes_present",
    "n_intact_orfs",
    "n_intact_orfs_qc_pass",
    "n_disrupted_orfs",
    "n_ref_disrupted_hap_restored",
    "n_ref_intact_hap_disrupted",
    "n_novel_orf_expanded",
    "n_intact_gag",
    "n_intact_capsid",
    "n_intact_pro",
    "n_intact_pol",
    "n_intact_env",
    "n_intact_accessory",
    "n_intact_orf1p",
    "n_intact_orf2p",
)


def _bucket_for_locus(locus_id: str, n_buckets: int) -> int:
    return zlib.crc32(locus_id.encode("utf-8")) % n_buckets


def run_combine_pipeline_streaming(
    *,
    catalog_tsv: Path | str,
    manifest_tsv: Path | str,
    orf_inputs: Sequence[Path | str],
    out_unified_tsv: Path | str,
    out_locus_summary_tsv: Path | str,
    out_donor_burden_tsv: Path | str,
    domain_inputs: Sequence[Path | str] = (),
    min_n_run_bp: int = DEFAULT_N_RUN_THRESHOLD_BP,
    fail_on_nested_te: bool = False,
    n_buckets: int = 32,
) -> Dict[str, int]:
    """Memory-bounded streaming combine pipeline partitioning inputs into disjoint locus buckets.

    Produces identical locus summaries, donor burdens, and unified ORF record sets to
    ``run_combine_pipeline`` while keeping peak RAM under ~1 GB even at 754 haplotypes
    x 10,000+ loci (~7.5M manifest rows).
    """
    catalog = load_locus_catalog(catalog_tsv)
    eff_buckets = max(1, min(n_buckets, max(1, len(catalog))))
    catalog_by_bucket: Dict[int, List[LocusRecord]] = defaultdict(list)
    for rec in catalog:
        catalog_by_bucket[_bucket_for_locus(rec.locus_id, eff_buckets)].append(rec)

    out_unified_path = Path(out_unified_tsv)
    out_unified_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_root_parent = os.environ.get("SLURM_TMPDIR") or os.environ.get("TMPDIR") or None

    with tempfile.TemporaryDirectory(prefix="pan_herv_combine_", dir=tmp_root_parent) as tmp_dir:
        tmp_path = Path(tmp_dir)

        # 1. Partition manifest_tsv by locus_id
        manifest_bucket_paths = [tmp_path / f"manifest_b{b:02d}.tsv" for b in range(eff_buckets)]
        manifest_fieldnames: List[str] = []
        with Path(manifest_tsv).open("r", encoding="utf-8", newline="") as mf_in:
            reader = csv.DictReader(mf_in, delimiter="\t")
            manifest_fieldnames = list(reader.fieldnames or EXTRACTION_MANIFEST_COLUMNS)
            mf_handles = [p.open("w", encoding="utf-8", newline="") for p in manifest_bucket_paths]
            try:
                mf_writers = [
                    csv.DictWriter(h, fieldnames=manifest_fieldnames, delimiter="\t", lineterminator="\n", extrasaction="ignore")
                    for h in mf_handles
                ]
                for w in mf_writers:
                    w.writeheader()
                for row in reader:
                    lid = (row.get("locus_id") or "").strip()
                    mf_writers[_bucket_for_locus(lid, eff_buckets)].writerow(row)
            finally:
                for h in mf_handles:
                    h.close()

        # 2. Partition ORF inputs by locus_id
        orf_files: List[Path] = []
        for raw_p in orf_inputs:
            p = Path(raw_p)
            if p.is_dir():
                orf_files.extend(sorted(p.glob("*.tsv")))
            elif p.is_file():
                orf_files.append(p)

        orf_bucket_paths = [tmp_path / f"orf_b{b:02d}.tsv" for b in range(eff_buckets)]
        orf_fieldnames: List[str] = []
        for fp in orf_files:
            if fp.stat().st_size == 0:
                continue
            with fp.open("r", encoding="utf-8", newline="") as fh:
                rdr = csv.DictReader(fh, delimiter="\t")
                for col in (rdr.fieldnames or []):
                    if col not in orf_fieldnames:
                        orf_fieldnames.append(col)
        for req_col in ("locus_id", "id_full"):
            if req_col not in orf_fieldnames:
                orf_fieldnames.append(req_col)

        orf_handles = [p.open("w", encoding="utf-8", newline="") for p in orf_bucket_paths]
        try:
            orf_writers = [
                csv.DictWriter(h, fieldnames=orf_fieldnames, delimiter="\t", lineterminator="\n", extrasaction="ignore")
                for h in orf_handles
            ]
            for w in orf_writers:
                w.writeheader()
            for fp in orf_files:
                if fp.stat().st_size == 0:
                    continue
                inferred_locus = _infer_locus_from_filename(fp)
                with fp.open("r", encoding="utf-8", newline="") as fh:
                    for row in csv.DictReader(fh, delimiter="\t"):
                        if not (row.get("locus_id") or "").strip():
                            seq_id = (row.get("seq_id") or "").strip()
                            if "|" in seq_id:
                                loc, ident = seq_id.split("|", 1)
                                row["locus_id"] = loc.strip()
                                if not (row.get("id_full") or "").strip():
                                    row["id_full"] = ident.strip()
                            else:
                                row["locus_id"] = inferred_locus
                        if not (row.get("id_full") or "").strip():
                            seq_id = (row.get("seq_id") or "").strip()
                            if "|" in seq_id:
                                row["id_full"] = seq_id.split("|", 1)[1].strip()
                            elif seq_id:
                                row["id_full"] = seq_id
                        lid = (row.get("locus_id") or "").strip()
                        orf_writers[_bucket_for_locus(lid, eff_buckets)].writerow(row)
        finally:
            for h in orf_handles:
                h.close()

        # 3. Partition domain inputs by locus_id (with global fallback for unprefixed orf_ids)
        dom_files: List[Path] = []
        for raw_p in domain_inputs:
            p = Path(raw_p)
            if p.is_dir():
                dom_files.extend(sorted(p.glob("*.tsv")))
            elif p.is_file():
                dom_files.append(p)

        dom_bucket_paths = [tmp_path / f"dom_b{b:02d}.tsv" for b in range(eff_buckets)]
        global_domains: Dict[str, Dict[str, str]] = {}
        dom_fieldnames: List[str] = []
        for fp in dom_files:
            if fp.stat().st_size == 0:
                continue
            with fp.open("r", encoding="utf-8", newline="") as fh:
                rdr = csv.DictReader(fh, delimiter="\t")
                for col in (rdr.fieldnames or []):
                    if col not in dom_fieldnames:
                        dom_fieldnames.append(col)

        if dom_files and dom_fieldnames:
            dom_handles = [p.open("w", encoding="utf-8", newline="") for p in dom_bucket_paths]
            try:
                dom_writers = [
                    csv.DictWriter(h, fieldnames=dom_fieldnames, delimiter="\t", lineterminator="\n", extrasaction="ignore")
                    for h in dom_handles
                ]
                for w in dom_writers:
                    w.writeheader()
                for fp in dom_files:
                    if fp.stat().st_size == 0:
                        continue
                    with fp.open("r", encoding="utf-8", newline="") as fh:
                        for row in csv.DictReader(fh, delimiter="\t"):
                            oid = (row.get("orf_id") or "").strip()
                            if not oid:
                                continue
                            if "|" in oid:
                                lid = oid.split("|", 1)[0].strip()
                                dom_writers[_bucket_for_locus(lid, eff_buckets)].writerow(row)
                            else:
                                global_domains[oid] = dict(row)
            finally:
                for h in dom_handles:
                    h.close()

        # 4. Process one disjoint locus bucket at a time, streaming unified TSV directly to disk
        all_locus_summaries: List[Dict[str, object]] = []
        donor_acc: Dict[Tuple[str, str, str], Dict[str, int]] = {}
        n_unified = 0

        tmp_unified = out_unified_path.parent / f".{out_unified_path.name}.{os.getpid()}.tmp"
        try:
            with tmp_unified.open("w", encoding="utf-8", newline="") as u_fh:
                u_writer = csv.DictWriter(
                    u_fh,
                    fieldnames=ORF_RECORD_COLUMNS,
                    delimiter="\t",
                    lineterminator="\n",
                    extrasaction="ignore",
                )
                u_writer.writeheader()

                for b in range(eff_buckets):
                    b_cat = catalog_by_bucket.get(b, [])
                    b_manifest = read_tsv(manifest_bucket_paths[b])
                    b_orfs = read_tsv(orf_bucket_paths[b])
                    if not b_cat and not b_manifest and not b_orfs:
                        continue

                    if dom_files and dom_fieldnames:
                        b_dom: Dict[str, Dict[str, str]] = dict(global_domains)
                        if dom_bucket_paths[b].is_file():
                            for drow in read_tsv(dom_bucket_paths[b]):
                                oid = (drow.get("orf_id") or "").strip()
                                if oid:
                                    b_dom[oid] = drow
                        if b_dom:
                            b_orfs = _apply_domain_annotations(b_orfs, b_dom)

                    b_unified, b_loci, b_donors = combine_records(
                        b_cat,
                        b_manifest,
                        b_orfs,
                        min_n_run_bp=min_n_run_bp,
                        fail_on_nested_te=fail_on_nested_te,
                    )
                    for urow in b_unified:
                        u_writer.writerow(urow)
                        n_unified += 1
                    all_locus_summaries.extend(b_loci)
                    for drow in b_donors:
                        dkey = (str(drow["sample_id"]), str(drow["element_class"]), str(drow["family"]))
                        acc = donor_acc.get(dkey)
                        if acc is None:
                            donor_acc[dkey] = {k: int(drow[k]) for k in _DONOR_ADDITIVE_FIELDS}
                        else:
                            for k in _DONOR_ADDITIVE_FIELDS:
                                acc[k] += int(drow[k])
            os.replace(tmp_unified, out_unified_path)
        except Exception:
            if tmp_unified.exists():
                tmp_unified.unlink()
            raise

    all_locus_summaries.sort(key=lambda r: (str(r["element_class"]), str(r["family"]), str(r["locus_id"])))
    donor_burden_rows: List[Dict[str, object]] = [
        {
            "sample_id": s_id,
            "element_class": e_cls,
            "family": fam,
            **counts,
        }
        for (s_id, e_cls, fam), counts in sorted(donor_acc.items())
    ]

    n_loci = atomic_write_tsv(out_locus_summary_tsv, all_locus_summaries, LOCUS_SUMMARY_COLUMNS)
    n_donor = atomic_write_tsv(out_donor_burden_tsv, donor_burden_rows, DONOR_BURDEN_COLUMNS)
    return {
        "unified_rows": n_unified,
        "locus_summary_rows": n_loci,
        "donor_burden_rows": n_donor,
    }


def run_combine_pipeline(
    *,
    catalog_tsv: Path | str,
    manifest_tsv: Path | str,
    orf_inputs: Sequence[Path | str],
    out_unified_tsv: Path | str,
    out_locus_summary_tsv: Path | str,
    out_donor_burden_tsv: Path | str,
    domain_inputs: Sequence[Path | str] = (),
    min_n_run_bp: int = DEFAULT_N_RUN_THRESHOLD_BP,
    fail_on_nested_te: bool = False,
    streaming: bool = False,
) -> Dict[str, int]:
    """Load inputs, combine/validate records, and atomically write all three output TSVs."""
    manifest_path = Path(manifest_tsv)
    if streaming or (manifest_path.is_file() and manifest_path.stat().st_size > 50_000_000):
        return run_combine_pipeline_streaming(
            catalog_tsv=catalog_tsv,
            manifest_tsv=manifest_tsv,
            orf_inputs=orf_inputs,
            out_unified_tsv=out_unified_tsv,
            out_locus_summary_tsv=out_locus_summary_tsv,
            out_donor_burden_tsv=out_donor_burden_tsv,
            domain_inputs=domain_inputs,
            min_n_run_bp=min_n_run_bp,
            fail_on_nested_te=fail_on_nested_te,
        )

    catalog = load_locus_catalog(catalog_tsv)
    manifest_rows = read_tsv(manifest_tsv)
    orf_rows = _load_orf_records_from_paths(orf_inputs)
    if domain_inputs:
        domain_by_orf_id = _load_domain_summaries_from_paths(domain_inputs)
        orf_rows = _apply_domain_annotations(orf_rows, domain_by_orf_id)

    unified_rows, locus_summary_rows, donor_burden_rows = combine_records(
        catalog,
        manifest_rows,
        orf_rows,
        min_n_run_bp=min_n_run_bp,
        fail_on_nested_te=fail_on_nested_te,
    )

    n_unified = atomic_write_tsv(out_unified_tsv, unified_rows, ORF_RECORD_COLUMNS)
    n_loci = atomic_write_tsv(out_locus_summary_tsv, locus_summary_rows, LOCUS_SUMMARY_COLUMNS)
    n_donor = atomic_write_tsv(out_donor_burden_tsv, donor_burden_rows, DONOR_BURDEN_COLUMNS)
    return {
        "unified_rows": n_unified,
        "locus_summary_rows": n_loci,
        "donor_burden_rows": n_donor,
    }


# --- CLI entrypoint ---

def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Combine and validate pan_herv extraction manifests, per-locus ORF/domain outputs, "
            "and locus catalog into atomic unified, per-locus, and stratified per-donor TSVs."
        ),
    )
    parser.add_argument("--catalog-tsv", required=True, help="Locus catalog TSV (LOCUS_CATALOG_COLUMNS).")
    parser.add_argument("--manifest-tsv", required=True, help="Extraction manifest TSV (EXTRACTION_MANIFEST_COLUMNS).")
    parser.add_argument(
        "--orf-input",
        action="append",
        required=True,
        help="Per-locus ORF/domain TSV file or directory of *.tsv files (repeatable).",
    )
    parser.add_argument(
        "--domain-input",
        action="append",
        default=[],
        help="Optional HMMER domain summary TSV file or directory of *.tsv files (repeatable).",
    )
    parser.add_argument("--out-dir", help="Output directory for default filenames.")
    parser.add_argument("--out-unified-tsv", help="Path for unified ORF/domain TSV.")
    parser.add_argument("--out-locus-summary-tsv", help="Path for per-locus summary TSV.")
    parser.add_argument("--out-donor-burden-tsv", help="Path for stratified per-donor ORF burden TSV.")
    parser.add_argument("--min-n-run-bp", type=int, default=DEFAULT_N_RUN_THRESHOLD_BP)
    parser.add_argument("--fail-on-nested-te", action="store_true")
    parser.add_argument("--streaming", action="store_true", help="Force bucketed streaming mode for low RAM usage.")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(argv)

    out_dir = Path(args.out_dir) if args.out_dir else None
    out_unified = args.out_unified_tsv or (str(out_dir / "pan_herv_orf_records.tsv") if out_dir else None)
    out_locus = args.out_locus_summary_tsv or (str(out_dir / "pan_herv_locus_summary.tsv") if out_dir else None)
    out_donor = args.out_donor_burden_tsv or (str(out_dir / "pan_herv_donor_burden.tsv") if out_dir else None)
    if not (out_unified and out_locus and out_donor):
        parser.error("Provide --out-dir or all three --out-unified-tsv, --out-locus-summary-tsv, --out-donor-burden-tsv.")

    run_combine_pipeline(
        catalog_tsv=args.catalog_tsv,
        manifest_tsv=args.manifest_tsv,
        orf_inputs=args.orf_input,
        domain_inputs=args.domain_input,
        out_unified_tsv=out_unified,
        out_locus_summary_tsv=out_locus,
        out_donor_burden_tsv=out_donor,
        min_n_run_bp=args.min_n_run_bp,
        fail_on_nested_te=args.fail_on_nested_te,
        streaming=args.streaming,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
