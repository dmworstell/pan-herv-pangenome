"""Shared data contracts, taxonomy constants, and atomic TSV I/O for pan_herv.

Preserves core HML-2 pangenome integrity guarantees:
  * Strict separation between Insertion_Absent (interrogated, biologically absent)
    and Technical_Error (not interrogated; never enters biological-absence denominators).
  * Explicit 0-based half-open reference coordinates paired with ref_build (GRCh38 / CHM13).
  * Explicit taxonomic separation between HERVs (Retroviridae) and domesticated
    LTR retrotransposons (Metaviridae / Ty3-gypsy such as PNMA, SIRH/RTL, ARC).
  * Atomic temp-file + fsync + os.replace writes for all tabular outputs.
"""
from __future__ import annotations

import csv
import os
import tempfile
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

# --- Canonical presence / interrogation states (carried over from HML-2) ---
BIOLOGICAL_ABSENCE = "Insertion_Absent"
TECHNICAL_ERROR = "Technical_Error"
PRESENT_PROVIRUS = "Provirus_Present"
PRESENT_SOLO_LTR = "Solo_LTR_Present"
PRESENT_TRUNCATED = "Truncated_Element"
PRESENT_HOST_GENE = "Domesticated_Gene_Present"
PRESENT_MULTI_COPY = "Multi_Copy_Array"

BIOLOGICAL_ABSENCE_FLAGS = frozenset({
    "Absent", "Absent_or_Unaligned", "Insertion_Absent", "Empty_Preintegration_Site",
})
TECHNICAL_ERROR_FLAGS = frozenset({
    "BAM_or_Index_Error", "Graph_Extraction_Error", "ORF_Analysis_Error",
    "Python_Mapping_Error", "Processing_Error", "Empty_File",
    "No_FASTA_Records", "Technical_Error", "Technical_Missing",
    "FAIL_both_anchors", "FAIL_one_anchor", "FAIL_split_contigs",
    "FAIL_strand_mismatch", "FAIL_span_too_big", "FAIL_no_pair",
    "FAIL_chrom_not_in_ref",
})

# --- Taxonomic classes ---
ELEMENT_CLASS_HERV = "HERV_Retroviridae"
ELEMENT_CLASS_METAVIRIDAE = "LTR_Retrotransposon_Metaviridae"
ELEMENT_CLASS_OTHER_LTR = "Other_LTR_Retroelement"
ELEMENT_CLASS_LINE1 = "NonLTR_Retrotransposon_LINE1"
ELEMENT_CLASS_OTHER_RETRO = "Other_Retrotransposon"
VALID_ELEMENT_CLASSES = frozenset({
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_METAVIRIDAE,
    ELEMENT_CLASS_OTHER_LTR,
    ELEMENT_CLASS_LINE1,
    ELEMENT_CLASS_OTHER_RETRO,
})

# --- Locus discovery/origin tags ---
ORIGIN_CURATED_FUNCTIONAL = "curated_functional"
ORIGIN_RETROTECTOR = "retrotector_provirus"
ORIGIN_GEVE_ORF = "geve_orf"
ORIGIN_NEAR_INTACT_REF = "near_intact_ref"
ORIGIN_SOLO_LTR_EXPANDED = "rmsk_solo_ltr_expanded"
ORIGIN_NONREF_INSERTION = "pangenome_nonref_insertion"
ORIGIN_DOMESTICATED_GENE = "domesticated_host_gene"
ORIGIN_RMSK_PROVIRUS_UNLISTED = "rmsk_provirus_unlisted"
ORIGIN_LINE1_FULL_LENGTH = "rmsk_line1_full_length"
ORIGIN_GEVE_LINE1_ORF = "geve_line1_orf"
ORIGIN_POLYMORPHIC_SOLO_LTR = "pangenome_polymorphic_solo_ltr"

# --- Discovery classification bins (RepeatMasker & pangenome SV cross-check) ---
DISCOVERY_ALREADY_IN_CATALOG = "ALREADY_IN_CATALOG"
DISCOVERY_SOLO_LTR_HIDING_PROVIRUS = "SOLO_LTR_HIDING_PROVIRUS"
DISCOVERY_NONREF_INSERTION = "NONREF_INSERTION_DISCOVERY"
DISCOVERY_REF_PROVIRUS_UNLISTED = "REF_PROVIRUS_UNLISTED"

# --- ORF comparison status vs reference ---
ORF_REF_INTACT_HAP_INTACT = "Ref_Intact_Hap_Intact"
ORF_REF_INTACT_HAP_DISRUPTED = "Ref_Intact_Hap_Disrupted"      # population loss-of-ORF
ORF_REF_DISRUPTED_HAP_RESTORED = "Ref_Disrupted_Hap_Restored"  # key target: reference-masked ORF
ORF_REF_DISRUPTED_HAP_DISRUPTED = "Ref_Disrupted_Hap_Disrupted"
ORF_NOVEL_IN_NONREF_INSERTION = "Novel_ORF_NonRef_Or_Expanded"  # e.g. solo-LTR -> full provirus
ORF_NOT_EVALUABLE = "Not_Evaluable"

# --- Catalog TSV column order ---
LOCUS_CATALOG_COLUMNS: Tuple[str, ...] = (
    "locus_id",
    "chrom",
    "start",               # 0-based half-open
    "end",                 # 0-based half-open
    "strand",              # "+", "-", or "."
    "ref_build",           # "GRCh38" or "CHM13"
    "element_class",       # HERV_Retroviridae | LTR_Retrotransposon_Metaviridae | Other_LTR_Retroelement
    "retroviral_class",    # Class_I | Class_II | Class_III | Ty3_Gypsy_Metaviridae | Unknown
    "family",              # e.g. HERV-K, HERV-W, HERV-H, HERV-E, PNMA, SIRH_RTL, ARC
    "subfamily",           # e.g. HML-2, HML-6, HERVW, HERVH, HERVE, PNMA2, PEG10
    "gene_symbol",         # HGNC or viral gene symbol if applicable (e.g. ERVW-1, PNMA2, "")
    "ltr_rmsk_names",      # semicolon-separated RepeatMasker LTR names (empty for domesticated host genes)
    "int_rmsk_names",      # semicolon-separated RepeatMasker internal names
    "ref_state",           # provirus | solo_ltr | empty_site | host_gene | processed_pseudogene | fragment
    "locus_origin",        # semicolon-separated origin tags
    "expected_domains",    # semicolon-separated viral domains (gag;pro;pol;env;rec;np9;capsid)
    "segdup_flag",         # true | false | unknown
    "nested_te_flag",      # true | false | unknown
    "discovery_support_haps",  # int: number of haplotypes supporting expansion/nonref discovery (0 if ref-seeded)
    "notes",
)

# --- Extracted allele manifest columns ---
EXTRACTION_MANIFEST_COLUMNS: Tuple[str, ...] = (
    "locus_id",
    "sample_id",
    "haplotype",
    "id_full",             # e.g. HG002#1
    "ref_build",
    "extraction_status",   # OK | Insertion_Absent | Technical_Error
    "status_detail",       # e.g. ok_batch_pair, FAIL_no_pair, empty_preintegration_site
    "contig",
    "qstart",              # 0-based on contig (padded extraction span)
    "qend",
    "inner_lo",            # 0-based on contig (between inner anchor edges)
    "inner_hi",
    "strand",              # "+", "-", or "."
    "ref_gap",             # reference distance between inner anchor edges
    "extracted_span",      # inner_hi - inner_lo
    "span_delta",          # extracted_span - ref_gap (positive => insertion / solo-LTR->provirus!)
    "anchor_flank_bp",     # flank length tier that resolved
    "used_bam_prior",      # true | false
    "fasta_path",
    "seq_header",
)

# --- Per-haplotype ORF/domain record columns ---
ORF_RECORD_COLUMNS: Tuple[str, ...] = (
    "locus_id",
    "id_full",
    "sample_id",
    "haplotype",
    "element_class",
    "family",
    "subfamily",
    "gene_symbol",
    "ref_build",
    "presence_call",       # present | absent | technical_error
    "structural_state",    # Provirus_Present | Solo_LTR_Present | Insertion_Absent | Technical_Error | ...
    "structural_detail",
    "extracted_span",
    "span_delta",
    "nested_te_detected",  # true | false
    "nested_te_summary",
    "feature_name",        # gag | pro | pol | env | rec | np9 | capsid | orf_1 ...
    "annotation_source",   # curated_gene_model | hmmer_domain | six_frame_orf
    "orf_status",          # Intact | Intact_FS_End | Truncated | Disrupted_Stop | Disrupted_Frameshift | Absent | Not_Evaluable
    "ref_comparison",      # Ref_Intact_Hap_Intact | Ref_Disrupted_Hap_Restored | Ref_Intact_Hap_Disrupted | ...
    "orf_aa_len",
    "ref_aa_len",
    "aa_len_ratio",
    "nt_identity_vs_ref",
    "aa_identity_vs_ref",
    "nonsyn_count",
    "premature_stop_count",
    "frameshift_count",
    "hmmer_domain_hit",
    "hmmer_evalue",
    "qc_flags",            # semicolon-separated automated QC flags (e.g. LOW_SPAN, N_RUN, SEGDUP_MULTI_COPY, ...)
    "qc_pass",             # true | false
)


@dataclass
class LocusRecord:
    """One candidate or discovered HERV / LTR-retrotransposon locus."""
    locus_id: str
    chrom: str
    start: int
    end: int
    strand: str = "+"
    ref_build: str = "GRCh38"
    element_class: str = ELEMENT_CLASS_HERV
    retroviral_class: str = "Unknown"
    family: str = ""
    subfamily: str = ""
    gene_symbol: str = ""
    ltr_rmsk_names: str = ""
    int_rmsk_names: str = ""
    ref_state: str = "provirus"
    locus_origin: str = ""
    expected_domains: str = ""
    segdup_flag: str = "unknown"
    nested_te_flag: str = "unknown"
    discovery_support_haps: int = 0
    notes: str = ""

    def validate(self) -> None:
        if not self.locus_id:
            raise ValueError("locus_id must be non-empty")
        if self.start < 0 or self.end < self.start:
            raise ValueError(f"Invalid interval for {self.locus_id}: [{self.start}, {self.end})")
        if self.strand not in {"+", "-", "."}:
            raise ValueError(f"Invalid strand for {self.locus_id}: {self.strand}")
        if self.ref_build not in {"GRCh38", "CHM13"}:
            raise ValueError(f"Invalid ref_build for {self.locus_id}: {self.ref_build}")
        if self.element_class not in VALID_ELEMENT_CLASSES:
            raise ValueError(f"Invalid element_class for {self.locus_id}: {self.element_class}")

    def to_row(self) -> Dict[str, object]:
        self.validate()
        return asdict(self)


def atomic_write_tsv(
    path: Path | str,
    rows: Iterable[Dict[str, object]],
    fieldnames: Sequence[str],
) -> int:
    """Write a TSV atomically via same-directory tempfile + fsync + os.replace."""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{out_path.name}.",
        suffix=".tmp",
        dir=str(out_path.parent),
    )
    count = 0
    try:
        with os.fdopen(fd, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=list(fieldnames),
                delimiter="\t",
                extrasaction="ignore",
            )
            writer.writeheader()
            for row in rows:
                writer.writerow(row)
                count += 1
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_name, out_path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise
    return count


def read_tsv(path: Path | str) -> List[Dict[str, str]]:
    """Read a TSV file into a list of dicts."""
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_locus_catalog(path: Path | str) -> List[LocusRecord]:
    """Load and validate a locus catalog TSV."""
    records: List[LocusRecord] = []
    for raw in read_tsv(path):
        rec = LocusRecord(
            locus_id=raw["locus_id"],
            chrom=raw["chrom"],
            start=int(raw["start"]),
            end=int(raw["end"]),
            strand=raw.get("strand", "+") or "+",
            ref_build=raw.get("ref_build", "GRCh38") or "GRCh38",
            element_class=raw.get("element_class", ELEMENT_CLASS_HERV) or ELEMENT_CLASS_HERV,
            retroviral_class=raw.get("retroviral_class", "Unknown") or "Unknown",
            family=raw.get("family", ""),
            subfamily=raw.get("subfamily", ""),
            gene_symbol=raw.get("gene_symbol", ""),
            ltr_rmsk_names=raw.get("ltr_rmsk_names", ""),
            int_rmsk_names=raw.get("int_rmsk_names", ""),
            ref_state=raw.get("ref_state", "provirus") or "provirus",
            locus_origin=raw.get("locus_origin", ""),
            expected_domains=raw.get("expected_domains", ""),
            segdup_flag=raw.get("segdup_flag", "unknown") or "unknown",
            nested_te_flag=raw.get("nested_te_flag", "unknown") or "unknown",
            discovery_support_haps=int(raw.get("discovery_support_haps") or 0),
            notes=raw.get("notes", ""),
        )
        rec.validate()
        records.append(rec)
    return records


def canonicalize_presence_and_error(raw_status: str) -> Tuple[str, str]:
    """Map an upstream status string into (presence_call, canonical_state).

    Enforces fail-closed separation: biological absence is NEVER confused with
    technical interrogation failure.
    """
    status = (raw_status or "").strip()
    if not status or status in TECHNICAL_ERROR_FLAGS or status.startswith("FAIL_"):
        return ("technical_error", TECHNICAL_ERROR)
    if status in BIOLOGICAL_ABSENCE_FLAGS:
        return ("absent", BIOLOGICAL_ABSENCE)
    if status in {
        "OK", "Present", PRESENT_PROVIRUS, PRESENT_SOLO_LTR,
        PRESENT_TRUNCATED, PRESENT_HOST_GENE, PRESENT_MULTI_COPY,
    }:
        return ("present", status if status != "OK" else PRESENT_PROVIRUS)
    return ("technical_error", TECHNICAL_ERROR)
