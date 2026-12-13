"""Phase 0 pan-HERV and domesticated-Metaviridae locus catalog builder.

Programmatically ingests verified coordinates from any combination of:
  * Local HML-2 locus table (``hml2_loci.tsv``; 1-based inclusive -> 0-based half-open)
  * GENCODE / Ensembl GTF (extracting exact spans for ``CURATED_CODING_GENES``)
  * RetroTector / Vargiu provirus tables
  * gEVE viral ORF BED/TSV tables (with minimum aa length filter and provirus collapsing)
  * UCSC RepeatMasker ``rmsk.txt.gz`` or BED (family provirus stitching + LTR/int/nested-TE annotation)
  * Promoted pangenome discoveries from ``pan_herv.extraction.discovery``
  * UCSC ``genomicSuperDups`` BED/TSV (segmental duplication annotation)

Performs deterministic interval-overlap deduplication, preserves curated gene
symbols and discovery haplotype support, and writes atomic TSV + JSON summary outputs.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import json
import os
import re
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import (
    Any,
    Dict,
    Iterable,
    List,
    Optional,
    Sequence,
    Set,
    TextIO,
    Tuple,
)

from pan_herv.catalog.curated_seeds import (
    CURATED_CODING_GENES,
    HERV_FAMILY_REGISTRY,
    RETROVIRAL_CLASS_I,
    RETROVIRAL_CLASS_II,
    RETROVIRAL_CLASS_III,
    RETROVIRAL_CLASS_TY3_GYPSY,
    CuratedGeneSpec,
    FamilySpec,
    classify_rmsk_fallback,
    is_nested_te_repeat,
    lookup_curated_gene,
    lookup_rmsk_family,
    resolve_family_specs,
)
from pan_herv.schema import (
    DISCOVERY_ALREADY_IN_CATALOG,
    DISCOVERY_NONREF_INSERTION,
    DISCOVERY_REF_PROVIRUS_UNLISTED,
    DISCOVERY_SOLO_LTR_HIDING_PROVIRUS,
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_LINE1,
    ELEMENT_CLASS_METAVIRIDAE,
    ELEMENT_CLASS_OTHER_LTR,
    ELEMENT_CLASS_OTHER_RETRO,
    LOCUS_CATALOG_COLUMNS,
    ORIGIN_CURATED_FUNCTIONAL,
    ORIGIN_DOMESTICATED_GENE,
    ORIGIN_GEVE_LINE1_ORF,
    ORIGIN_GEVE_ORF,
    ORIGIN_LINE1_FULL_LENGTH,
    ORIGIN_NEAR_INTACT_REF,
    ORIGIN_NONREF_INSERTION,
    ORIGIN_RETROTECTOR,
    ORIGIN_RMSK_PROVIRUS_UNLISTED,
    ORIGIN_SOLO_LTR_EXPANDED,
    LocusRecord,
    atomic_write_tsv,
    load_locus_catalog,
)

# Real HML-2 locus whose canonical ID lacks _hg38 suffix but whose coordinates are GRCh38
_HML2_HG38_EXCEPTIONS = frozenset({"HML-2_8q24.3c"})
_PRIMARY_ALT_MARKERS = ("_alt", "_fix", "_random", "chrUn_", "_hap")
_GTF_ATTR_RE = re.compile(r'([A-Za-z0-9_]+)\s+"([^"]*)"')
_STANDARD_CHROMS_NO_PREFIX = frozenset(
    [str(i) for i in range(1, 23)] + ["X", "Y", "M", "MT"]
)


@dataclass(frozen=True)
class RmskInterval:
    """One parsed RepeatMasker interval in 0-based half-open coordinates."""

    chrom: str
    start: int
    end: int
    strand: str
    rep_name: str
    rep_class: str
    rep_family: str
    ref_build: str


def open_text_maybe_gzip(path: Path | str) -> TextIO:
    """Open a plain-text or gzipped file transparently as UTF-8 text."""
    p = Path(path)
    with p.open("rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b" or p.suffix.lower() == ".gz":
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return p.open("r", encoding="utf-8", errors="replace")


def normalize_chrom(chrom: str) -> str:
    """Normalize standard bare chromosome labels (e.g. '1', 'X', 'MT') to UCSC 'chr*' names."""
    c = (chrom or "").strip()
    if not c:
        return c
    if c == "MT":
        return "chrM"
    if c in _STANDARD_CHROMS_NO_PREFIX:
        return f"chr{c}"
    return c


def is_primary_chrom(chrom: str) -> bool:
    """Return True if ``chrom`` is not an alt/fix/patch/unplaced scaffold."""
    return not any(marker in chrom for marker in _PRIMARY_ALT_MARKERS)


def chrom_sort_key(chrom: str) -> Tuple[int, int, str]:
    """Deterministic genomic chromosome sort key (chr1..22, chrX, chrY, chrM, others)."""
    c = normalize_chrom(chrom)
    if c.startswith("chr"):
        suffix = c[3:]
        if suffix.isdigit():
            return (0, int(suffix), c)
        if suffix == "X":
            return (0, 23, c)
        if suffix == "Y":
            return (0, 24, c)
        if suffix in {"M", "MT"}:
            return (0, 25, c)
    return (1, 0, c)


def _merge_semicolon_tokens(*values: str) -> str:
    seen: Set[str] = set()
    ordered: List[str] = []
    for val in values:
        if not val:
            continue
        for tok in val.split(";"):
            cleaned = tok.strip()
            if cleaned and cleaned not in seen:
                seen.add(cleaned)
                ordered.append(cleaned)
    return ";".join(ordered)


def _merge_tristate_flag(a: str, b: str) -> str:
    """Combine 'true' | 'false' | 'unknown' flags with priority true > false > unknown."""
    vals = {(a or "unknown").strip().lower(), (b or "unknown").strip().lower()}
    if "true" in vals:
        return "true"
    if "false" in vals:
        return "false"
    return "unknown"


def _clean_strand(raw: str) -> str:
    s = (raw or "").strip()
    if s in {"+", "-"}:
        return s
    if s.lower() in {"f", "fwd", "forward", "sense", "1"}:
        return "+"
    if s.lower() in {"r", "rev", "reverse", "antisense", "-1"}:
        return "-"
    return "."


def _sanitize_id_token(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text.strip()).strip("_") or "UNK"


def _classify_clade_or_family(
    raw_label: str,
) -> Tuple[str, str, str, str, Tuple[str, ...]]:
    """Map a free-form clade/family/RepeatMasker label to taxonomy and expected domains."""
    label = (raw_label or "").strip()
    if not label:
        return (ELEMENT_CLASS_HERV, "Unknown", "Unknown", "", ())

    # 1. Exact/fuzzy RepeatMasker name lookup
    rmsk_hit = lookup_rmsk_family(label)
    if rmsk_hit is not None:
        eclass, rclass, fam, subfam, _ = rmsk_hit
        specs = resolve_family_specs([subfam, fam])
        domains = specs[0].expected_domains if specs else ("gag", "pro", "pol", "env")
        return (eclass, rclass, fam, subfam, domains)

    # 2. Direct FamilySpec lookup (handles HML2, HERV-W, HERVW, HERV-K, etc.)
    specs = resolve_family_specs([label])
    if specs:
        spec = specs[0]
        # If query was a broad family like "HERV-K" matching multiple HML subfamilies
        subfam = spec.subfamily if len(specs) == 1 else label
        return (
            spec.element_class,
            spec.retroviral_class,
            spec.family,
            subfam,
            spec.expected_domains,
        )

    # 3. RetroTector / genus heuristics
    upper = label.upper()
    if "GYPSY" in upper or "METAVIR" in upper:
        return (ELEMENT_CLASS_METAVIRIDAE, RETROVIRAL_CLASS_TY3_GYPSY, label, label, ("gag", "capsid"))
    if any(tok in upper for tok in ("BETA", "HML", "ERVK", "MMTV")):
        return (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_II, "HERV-K", label, ("gag", "pro", "pol", "env"))
    if any(tok in upper for tok in ("SPUMA", "ERVL", "HERVL", "MLT2", "CLASS_III", "CLASSIII")):
        return (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_III, "HERV-L", label, ("gag", "pro", "pol"))
    if any(tok in upper for tok in ("GAMMA", "EPSILON", "ERV1", "HERV", "CLASS_I", "CLASSI")):
        return (ELEMENT_CLASS_HERV, RETROVIRAL_CLASS_I, label, label, ("gag", "pro", "pol", "env"))
    return (ELEMENT_CLASS_HERV, "Unknown", label, label, ("gag", "pro", "pol", "env"))


def _family_filter_matches(
    family: str,
    subfamily: str,
    allowed_specs: Sequence[FamilySpec],
) -> bool:
    if not allowed_specs:
        return True
    fam_u = (family or "").upper()
    sub_u = (subfamily or "").upper()
    for spec in allowed_specs:
        if sub_u and sub_u == spec.subfamily.upper():
            return True
        if fam_u and fam_u == spec.family.upper() and (
            not sub_u or sub_u == spec.family.upper() or sub_u == spec.subfamily.upper()
        ):
            return True
    return False


# ---------------------------------------------------------------------------
# (a) Local HML-2 locus table parser
# ---------------------------------------------------------------------------
def parse_hml2_loci(
    path: Path | str,
    default_ref_build: str = "CHM13",
) -> List[LocusRecord]:
    """Ingest existing HML-2 ``hml2_loci.tsv`` (1-based inclusive) as HML-2 positive controls.

    Matches the Tufts Pax pipeline convention: coordinates are ``CHM13`` by
    default, except ``*_hg38`` rows and ``HML-2_8q24.3c`` which are ``GRCh38``.
    """
    records: List[LocusRecord] = []
    with open_text_maybe_gzip(path) as handle:
        for line_num, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = [p.strip() for p in line.split("\t")]
            if len(parts) < 5:
                continue
            locus_id, chrom_raw, start_raw, end_raw, hml2_type = parts[:5]
            # Skip optional header line
            if not start_raw.isdigit() or not end_raw.isdigit():
                if line_num == 1:
                    continue
                raise ValueError(
                    f"Non-integer coordinates in {path}:{line_num}: {raw_line!r}"
                )

            chrom = normalize_chrom(chrom_raw)
            start_1 = int(start_raw)
            end_1 = int(end_raw)
            start_0 = max(0, start_1 - 1)
            end_0 = end_1
            if end_0 < start_0:
                raise ValueError(f"Inverted interval for {locus_id} in {path}:{line_num}")

            if locus_id.endswith("_hg38") or locus_id in _HML2_HG38_EXCEPTIONS:
                ref_build = "GRCh38"
            else:
                ref_build = default_ref_build

            span_bp = end_0 - start_0
            ref_state = "solo_ltr" if span_bp <= 1300 else "provirus"
            int_rmsk = "" if ref_state == "solo_ltr" else "HERVK-int"

            if hml2_type == "TypeI":
                domains = "gag;pro;pol;env;np9"
            elif hml2_type == "TypeII":
                domains = "gag;pro;pol;env;rec"
            else:
                domains = "gag;pro;pol;env"

            note_parts = [f"hml2_type={hml2_type}"]
            if len(parts) >= 6 and parts[5].isdigit():
                note_parts.append(f"custom_padding_bp={parts[5]}")

            rec = LocusRecord(
                locus_id=locus_id,
                chrom=chrom,
                start=start_0,
                end=end_0,
                strand=".",
                ref_build=ref_build,
                element_class=ELEMENT_CLASS_HERV,
                retroviral_class=RETROVIRAL_CLASS_II,
                family="HERV-K",
                subfamily="HML-2",
                gene_symbol="",
                ltr_rmsk_names="LTR5_Hs;LTR5A;LTR5B",
                int_rmsk_names=int_rmsk,
                ref_state=ref_state,
                locus_origin=ORIGIN_CURATED_FUNCTIONAL,
                expected_domains=domains,
                segdup_flag="unknown",
                nested_te_flag="unknown",
                discovery_support_haps=0,
                notes=";".join(note_parts),
            )
            rec.validate()
            records.append(rec)
    return records


# ---------------------------------------------------------------------------
# (b) GENCODE / Ensembl GTF parser for CURATED_CODING_GENES
# ---------------------------------------------------------------------------
def _parse_gtf_attributes(attr_field: str) -> Dict[str, str]:
    attrs: Dict[str, str] = {}
    for match in _GTF_ATTR_RE.finditer(attr_field):
        attrs[match.group(1)] = match.group(2)
    if not attrs and "=" in attr_field:
        for chunk in attr_field.split(";"):
            chunk = chunk.strip()
            if "=" in chunk:
                k, v = chunk.split("=", 1)
                attrs[k.strip()] = v.strip().strip('"')
    return attrs


def parse_gencode_gtf(
    path: Path | str,
    ref_build: str = "GRCh38",
    curated_genes: Optional[Dict[str, CuratedGeneSpec]] = None,
    primary_chroms_only: bool = True,
) -> List[LocusRecord]:
    """Extract exact 0-based half-open spans from a GENCODE/Ensembl GTF for curated genes.

    Matches both official HGNC symbols and registered aliases (e.g., ``PNMA4`` -> ``MOAP1``).
    """
    allowed_symbols: Optional[Set[str]] = None
    if curated_genes is not None:
        allowed_symbols = {spec.gene_symbol.upper() for spec in curated_genes.values()}

    # Primary gene-feature records keyed by canonical symbol
    gene_hits: Dict[str, List[Tuple[CuratedGeneSpec, str, int, int, str, str, str]]] = defaultdict(list)
    # Track coding CDS bounds per (symbol, chrom, strand) so host genes with giant non-coding UTR introns
    # (e.g., RTL4 at 376 kb, RTL9 at 102 kb) anchor tightly around their actual coding CDS envelope.
    cds_bounds: Dict[Tuple[str, str, str], List[Tuple[int, int]]] = defaultdict(list)
    # Fallback exon/transcript spans in case a minimal GTF omits explicit 'gene' rows
    fallback_spans: Dict[Tuple[str, str, str], List[Tuple[CuratedGeneSpec, int, int, str, str]]] = defaultdict(list)

    with open_text_maybe_gzip(path) as handle:
        for raw_line in handle:
            if not raw_line or raw_line.startswith("#"):
                continue
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) < 9:
                continue
            chrom_raw, _source, feature, start_raw, end_raw, _score, strand_raw, _frame, attr_raw = parts[:9]
            if feature not in {"gene", "transcript", "exon", "CDS"}:
                continue
            chrom = normalize_chrom(chrom_raw)
            if primary_chroms_only and not is_primary_chrom(chrom):
                continue

            attrs = _parse_gtf_attributes(attr_raw)
            raw_symbol = (
                attrs.get("gene_name")
                or attrs.get("gene_symbol")
                or attrs.get("Name")
                or ""
            ).strip()
            if not raw_symbol:
                continue
            spec = lookup_curated_gene(raw_symbol)
            if spec is None:
                continue
            if allowed_symbols is not None and spec.gene_symbol.upper() not in allowed_symbols:
                continue

            start_0 = max(0, int(start_raw) - 1)
            end_0 = int(end_raw)
            strand = _clean_strand(strand_raw)
            gene_id = attrs.get("gene_id", "")

            if feature == "CDS":
                cds_bounds[(spec.gene_symbol, chrom, strand)].append((start_0, end_0))
            if feature == "gene":
                gene_hits[spec.gene_symbol].append(
                    (spec, chrom, start_0, end_0, strand, gene_id, raw_symbol)
                )
            else:
                fallback_spans[(spec.gene_symbol, chrom, strand)].append(
                    (spec, start_0, end_0, gene_id, raw_symbol)
                )

    # Populate fallback for symbols that only appeared as transcript/exon/CDS rows
    for (sym, chrom, strand), entries in fallback_spans.items():
        if sym in gene_hits:
            continue
        spec = entries[0][0]
        min_start = min(e[1] for e in entries)
        max_end = max(e[2] for e in entries)
        gene_id = next((e[3] for e in entries if e[3]), "")
        raw_symbol = entries[0][4]
        gene_hits[sym].append((spec, chrom, min_start, max_end, strand, gene_id, raw_symbol))

    records: List[LocusRecord] = []
    for sym in sorted(gene_hits):
        # Deduplicate identical intervals for the same symbol (e.g. duplicate GTF entries)
        dedup_entries = sorted(
            set(gene_hits[sym]),
            key=lambda x: (chrom_sort_key(x[1]), x[2], x[3], x[4], x[5]),
        )
        multiple = len(dedup_entries) > 1
        for spec, chrom, start_0, end_0, strand, gene_id, raw_symbol in dedup_entries:
            locus_start, locus_end = start_0, end_0
            note_bits: List[str] = []
            # Compact host_gene loci with giant non-coding UTR introns (>25 kb) to their CDS envelope + 500 bp
            if spec.ref_state == "host_gene" and (end_0 - start_0) > 25_000:
                c_list = cds_bounds.get((spec.gene_symbol, chrom, strand), [])
                if c_list:
                    cds_s = max(0, min(s for s, _ in c_list) - 500)
                    cds_e = max(e for _, e in c_list) + 500
                    if cds_e - cds_s < end_0 - start_0:
                        note_bits.append(f"full_gene_span={start_0}-{end_0}")
                        note_bits.append("anchored_on_cds_envelope")
                        locus_start, locus_end = cds_s, cds_e

            locus_id = (
                f"CURATED_{spec.gene_symbol}_{chrom}_{locus_start}"
                if multiple
                else f"CURATED_{spec.gene_symbol}"
            )
            origin = (
                ORIGIN_DOMESTICATED_GENE
                if spec.ref_state == "host_gene"
                else ORIGIN_CURATED_FUNCTIONAL
            )
            if gene_id:
                note_bits.append(f"gtf_gene_id={gene_id}")
            if raw_symbol.upper() != spec.gene_symbol.upper():
                note_bits.append(f"gtf_alias={raw_symbol}")
            if spec.known_segdup_risk:
                note_bits.append("known_segdup_risk")
            if spec.notes:
                note_bits.append(spec.notes)

            rec = LocusRecord(
                locus_id=locus_id,
                chrom=chrom,
                start=locus_start,
                end=locus_end,
                strand=strand,
                ref_build=ref_build,
                element_class=spec.element_class,
                retroviral_class=spec.retroviral_class,
                family=spec.family,
                subfamily=spec.subfamily,
                gene_symbol=spec.gene_symbol,
                ltr_rmsk_names=";".join(spec.ltr_rmsk_names),
                int_rmsk_names=";".join(spec.int_rmsk_names),
                ref_state=spec.ref_state,
                locus_origin=origin,
                expected_domains=";".join(spec.expected_domains),
                segdup_flag="unknown",
                nested_te_flag="unknown",
                discovery_support_haps=0,
                notes=";".join(note_bits),
            )
            rec.validate()
            records.append(rec)
    return records


# ---------------------------------------------------------------------------
# (c) RetroTector / Vargiu provirus table parser
# ---------------------------------------------------------------------------
def _first_col(row: Dict[str, str], candidates: Sequence[str], default: str = "") -> str:
    lower_map = {k.strip().lower(): v for k, v in row.items() if k is not None}
    for cand in candidates:
        val = lower_map.get(cand.lower())
        if val is not None and val.strip() != "":
            return val.strip()
    return default


def parse_retrotector_tsv(
    path: Path | str,
    ref_build: str = "GRCh38",
    min_score: float = 300.0,
    families: Optional[Sequence[str]] = None,
    one_based: bool = False,
) -> List[LocusRecord]:
    """Parse a RetroTector / Vargiu-style provirus TSV table."""
    allowed_specs = resolve_family_specs(families)
    records: List[LocusRecord] = []
    with open_text_maybe_gzip(path) as handle:
        # Skip leading comment lines
        lines = [ln for ln in handle if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        return records

    reader = csv.DictReader(lines, delimiter="\t")
    field_lower = {f.strip().lower() for f in (reader.fieldnames or [])}
    coord_is_1based = one_based or ("start_1based" in field_lower)

    for idx, row in enumerate(reader, start=1):
        chrom_raw = _first_col(row, ("chrom", "chr", "chromosome", "seqname"))
        start_raw = _first_col(row, ("start", "start_1based", "begin", "provirus_start", "chromstart"))
        end_raw = _first_col(row, ("end", "end_1based", "stop", "provirus_end", "chromend"))
        if not chrom_raw or not start_raw or not end_raw:
            continue

        score_raw = _first_col(row, ("score", "chain_score", "rt_score"))
        score_val: Optional[float] = None
        if score_raw:
            try:
                score_val = float(score_raw)
            except ValueError:
                score_val = None
        if score_val is not None and score_val < min_score:
            continue

        chrom = normalize_chrom(chrom_raw)
        start_0 = max(0, int(start_raw) - (1 if coord_is_1based else 0))
        end_0 = int(end_raw)
        if end_0 < start_0:
            start_0, end_0 = end_0, start_0

        strand = _clean_strand(_first_col(row, ("strand", "dir", "orientation"), "."))
        row_build = _first_col(row, ("ref_build", "build", "assembly"), ref_build)
        clade_raw = _first_col(row, ("subfamily", "clade", "family", "genus", "rep_name"), "")
        fam_raw = _first_col(row, ("family", "clade", "genus"), "")

        eclass, rclass, fam, subfam, default_domains = _classify_clade_or_family(
            clade_raw or fam_raw
        )
        if fam_raw and fam == "Unknown":
            eclass, rclass, fam, subfam, default_domains = _classify_clade_or_family(fam_raw)

        if not _family_filter_matches(fam, subfam, allowed_specs):
            continue

        domains_raw = _first_col(row, ("expected_domains", "domains", "genes", "motifs"), "")
        if domains_raw:
            domains = _merge_semicolon_tokens(
                re.sub(r"[,|/+\s]+", ";", domains_raw.lower())
            )
        else:
            domains = ";".join(default_domains)

        raw_id = _first_col(row, ("locus_id", "id", "name", "provirus_id"), "")
        locus_id = (
            _sanitize_id_token(raw_id)
            if raw_id
            else f"RT_{_sanitize_id_token(subfam or fam)}_{chrom}_{start_0}"
        )

        note_bits: List[str] = []
        if score_val is not None:
            note_bits.append(f"retrotector_score={score_val:g}")
        extra_note = _first_col(row, ("notes", "comment"), "")
        if extra_note:
            note_bits.append(extra_note)

        rec = LocusRecord(
            locus_id=locus_id,
            chrom=chrom,
            start=start_0,
            end=end_0,
            strand=strand,
            ref_build=row_build,
            element_class=eclass,
            retroviral_class=rclass,
            family=fam,
            subfamily=subfam,
            gene_symbol="",
            ltr_rmsk_names=_first_col(row, ("ltr_rmsk_names", "ltr_name"), ""),
            int_rmsk_names=_first_col(row, ("int_rmsk_names", "int_name"), ""),
            ref_state="provirus",
            locus_origin=ORIGIN_RETROTECTOR,
            expected_domains=domains,
            segdup_flag="unknown",
            nested_te_flag="unknown",
            discovery_support_haps=0,
            notes=";".join(note_bits),
        )
        rec.validate()
        records.append(rec)
    return records


# ---------------------------------------------------------------------------
# (d) gEVE viral ORF BED/TSV parser (filter by aa len + collapse to proviruses)
# ---------------------------------------------------------------------------
@dataclass
class _GeveOrfHit:
    chrom: str
    start: int
    end: int
    strand: str
    ref_build: str
    aa_len: int
    orf_id: str
    domain: str
    element_class: str
    retroviral_class: str
    family: str
    subfamily: str


def parse_geve_tsv(
    path: Path | str,
    ref_build: str = "GRCh38",
    min_aa: int = 150,
    merge_gap_bp: int = 1500,
    families: Optional[Sequence[str]] = None,
    include_line1: bool = False,
    min_line1_aa: int = 500,
    include_other_retro: bool = False,
    min_other_retro_aa: int = 300,
) -> List[LocusRecord]:
    """Parse a gEVE viral ORF BED/TSV table, filtering by ``min_aa`` and collapsing to proviruses.

    When ``include_line1=True``, official gEVE ``LINE/L1`` RT/ORF2 hits with ``aa_len >= min_line1_aa``
    are retained cleanly under ``NonLTR_Retrotransposon_LINE1`` rather than discarded.
    When ``include_other_retro=True``, non-L1 LINE/retrotransposon hits (e.g., L2/CR1/RTE) with
    ``aa_len >= min_other_retro_aa`` are retained under ``Other_Retrotransposon``.
    """
    allowed_specs = resolve_family_specs(families)
    with open_text_maybe_gzip(path) as handle:
        raw_lines = [ln.rstrip("\r\n") for ln in handle if ln.strip() and not ln.lstrip().startswith("#")]
    if not raw_lines:
        return []

    first_cols = raw_lines[0].split("\t")
    has_header = len(first_cols) >= 3 and not first_cols[1].strip().isdigit()

    hits: List[_GeveOrfHit] = []
    if has_header:
        reader = csv.DictReader(raw_lines, delimiter="\t")
        hdr_lower = {h.strip().lower() for h in (reader.fieldnames or []) if h}
        is_official_geve_table = "repbase" in hdr_lower and "hmm_profile" in hdr_lower
        for row in reader:
            chrom_raw = _first_col(row, ("chrom", "chr", "chromosome"))
            start_raw = _first_col(row, ("start", "orf_start", "chromstart"))
            end_raw = _first_col(row, ("end", "orf_end", "chromend"))
            if not chrom_raw or not start_raw or not end_raw:
                continue
            start_0 = int(start_raw)
            end_0 = int(end_raw)
            if end_0 < start_0:
                start_0, end_0 = end_0, start_0
            if is_official_geve_table and start_0 > 0:
                start_0 -= 1  # official gEVE table/*.txt uses 1-based inclusive start

            aa_raw = _first_col(row, ("aa_len", "length_aa", "orf_aa_len", "protein_length", "aa_length"))
            aa_len = int(float(aa_raw)) if aa_raw else (end_0 - start_0) // 3

            repbase_raw = _first_col(row, ("repbase",), "")
            rt_raw = _first_col(row, ("retrotector",), "")
            hmm_raw_pre = _first_col(row, ("hmm_profile",), "")
            cls_raw = _first_col(row, ("class", "rep_class"), "")
            is_line1_hit = False
            is_other_retro_hit = False
            line_subfam = ""
            if is_official_geve_table:
                rb_tokens = [
                    tok.strip()
                    for tok in repbase_raw.split()
                    if tok.strip() and tok.strip().upper() not in {".", "-", "NA"}
                ]
                has_ltr_or_meta = any(
                    ("LTR/" in tok.upper())
                    or ("GYPSY" in tok.upper())
                    or ("ERV" in tok.upper())
                    or ("METAVIR" in tok.upper())
                    for tok in rb_tokens
                )
                has_ltr_internal_body = any(
                    (
                        ("LTR/" in tok.upper() or "ERV" in tok.upper() or "GYPSY" in tok.upper())
                        and "-LTR|" not in tok.upper()
                        and not tok.upper().endswith("-LTR")
                        and not tok.split("|", 1)[0].upper().startswith(("LTR", "MLT", "MER", "MST", "THE1"))
                    )
                    for tok in rb_tokens
                )
                has_line1 = any(
                    ("LINE/L1" in tok.upper())
                    or (cls_raw.upper() == "LINE" and tok.split("|", 1)[0].upper().startswith("L1"))
                    for tok in rb_tokens
                )
                has_other_line = any(
                    (
                        ("LINE/" in tok.upper() and "LINE/L1" not in tok.upper())
                        or (cls_raw.upper() == "LINE" and not tok.split("|", 1)[0].upper().startswith("L1"))
                    )
                    for tok in rb_tokens
                )
                # Pure LINE-1 / non-LTR Repbase annotation MUST NOT be reclassified as HERV
                # even when RetroTector reports a remote viral BLAST hit (e.g. BLV_Gag/GaLV)
                # or when an L1 RVT_1 ORF touches an unrelated flanking solo-LTR (e.g. MamGypsy2-LTR).
                hmm_lower = hmm_raw_pre.lower()
                rt_only_hmm = bool(hmm_lower) and all(
                    tok in {"pol", "rvt_1", "rvt_2", "rvt_3", "rt", "exo_endo_phos", "transposase_22"}
                    for tok in re.split(r"[|,;\s]+", hmm_lower)
                    if tok
                )
                only_non_ltr = bool(rb_tokens) and (
                    not has_ltr_or_meta
                    or (has_line1 and not has_ltr_internal_body and rt_only_hmm)
                )
                if only_non_ltr:
                    if include_line1 and has_line1 and aa_len >= min_line1_aa:
                        is_line1_hit = True
                        for tok in rb_tokens:
                            t_up = tok.upper()
                            if "LINE/L1" in t_up or tok.split("|", 1)[0].upper().startswith("L1"):
                                line_subfam = tok.split("|", 1)[0].strip()
                                break
                    elif include_other_retro and has_other_line and aa_len >= min_other_retro_aa:
                        is_other_retro_hit = True
                        for tok in rb_tokens:
                            t_up = tok.upper()
                            if ("LINE/" in t_up and "LINE/L1" not in t_up) or (
                                cls_raw.upper() == "LINE" and not tok.split("|", 1)[0].upper().startswith("L1")
                            ):
                                line_subfam = tok.split("|", 1)[0].strip()
                                break
                    else:
                        continue

            if not is_line1_hit and not is_other_retro_hit and aa_len < min_aa:
                continue
            strand = _clean_strand(_first_col(row, ("strand", "dir"), "."))
            row_build = _first_col(row, ("ref_build", "build"), ref_build)
            orf_id = _first_col(row, ("orf_id", "id", "name", "locus_id"), "")

            domain_raw = _first_col(row, ("domain", "gene", "viral_gene", "motif", "feature"), "").lower()
            if not domain_raw and is_official_geve_table:
                hmm_raw = _first_col(row, ("hmm_profile",), "")
                dom_tokens: List[str] = []
                for chunk in re.split(r"[|,;\s]+", hmm_raw.lower()):
                    if chunk in {"gag", "pro", "pol", "env", "capsid", "rec", "np9", "orf1p", "orf2p"}:
                        dom_tokens.append(chunk)
                    elif chunk.startswith(("rt", "rvt", "rnaseh", "int", "rve")):
                        dom_tokens.append("orf2p_rt" if is_line1_hit else "pol")
                    elif chunk.startswith(("exo_endo",)):
                        dom_tokens.append("orf2p_en")
                    elif chunk.startswith(("transposase_22",)):
                        dom_tokens.append("orf1p")
                    elif chunk.startswith(("ap", "rvp", "dut", "peptidase")):
                        dom_tokens.append("pro")
                    elif chunk.startswith(("ca", "ma", "nc", "gag", "retrotrans_gag")):
                        dom_tokens.append("gag")
                    elif chunk.startswith(("su", "tm", "env", "tlv_coat")):
                        dom_tokens.append("env")
                domain_raw = _merge_semicolon_tokens(*dom_tokens)
            domain = domain_raw

            if is_line1_hit:
                eclass = ELEMENT_CLASS_LINE1
                rclass = "NonLTR_LINE1"
                fam = "LINE-1"
                subfam = line_subfam or "L1"
            elif is_other_retro_hit:
                eclass = ELEMENT_CLASS_OTHER_RETRO
                rclass = "NonLTR_Other"
                fam = "LINE_Other"
                subfam = line_subfam or "LINE"
            else:
                fam_label = _first_col(row, ("rep_name", "subfamily", "family", "clade", "herv_family"), "")
                if not fam_label and is_official_geve_table:
                    for tok in repbase_raw.split():
                        if "|" in tok:
                            rname, rcls = tok.split("|", 1)
                            if "LTR" in rcls.upper() or "ERV" in rname.upper() or "GYPSY" in rcls.upper():
                                fam_label = rname.strip()
                                break
                    if not fam_label and rt_raw not in {"", ".", "-"}:
                        rt_parts = rt_raw.split()[0].split("|")
                        fam_label = rt_parts[-1] if rt_parts else ""
                eclass, rclass, fam, subfam, _ = _classify_clade_or_family(fam_label)
                if not _family_filter_matches(fam, subfam, allowed_specs):
                    continue
            hits.append(
                _GeveOrfHit(
                    chrom=normalize_chrom(chrom_raw),
                    start=start_0,
                    end=end_0,
                    strand=strand,
                    ref_build=row_build,
                    aa_len=aa_len,
                    orf_id=orf_id,
                    domain=domain,
                    element_class=eclass,
                    retroviral_class=rclass,
                    family=fam,
                    subfamily=subfam,
                )
            )
    else:
        # Headerless BED6+: chrom, start, end, name, score, strand, [domain], [family]
        for line in raw_lines:
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            chrom = normalize_chrom(parts[0])
            start_0 = int(parts[1])
            end_0 = int(parts[2])
            if end_0 < start_0:
                start_0, end_0 = end_0, start_0
            aa_len = (end_0 - start_0) // 3
            if aa_len < min_aa:
                continue
            orf_id = parts[3].strip() if len(parts) >= 4 else ""
            strand = _clean_strand(parts[5] if len(parts) >= 6 else ".")
            domain = parts[6].strip().lower() if len(parts) >= 7 else ""
            fam_label = parts[7].strip() if len(parts) >= 8 else ""
            eclass, rclass, fam, subfam, _ = _classify_clade_or_family(fam_label)
            if not _family_filter_matches(fam, subfam, allowed_specs):
                continue
            hits.append(
                _GeveOrfHit(
                    chrom=chrom,
                    start=start_0,
                    end=end_0,
                    strand=strand,
                    ref_build=ref_build,
                    aa_len=aa_len,
                    orf_id=orf_id,
                    domain=domain,
                    element_class=eclass,
                    retroviral_class=rclass,
                    family=fam,
                    subfamily=subfam,
                )
            )

    # Collapse overlapping / nearby ORFs into proviral locus spans
    hits.sort(
        key=lambda h: (h.ref_build, chrom_sort_key(h.chrom), h.strand, h.start, h.end, h.orf_id)
    )
    clusters: List[List[_GeveOrfHit]] = []
    for hit in hits:
        merged = False
        for cluster in reversed(clusters):
            last = cluster[-1]
            if last.ref_build != hit.ref_build or last.chrom != hit.chrom:
                break
            c_end = max(x.end for x in cluster)
            if hit.start - c_end > merge_gap_bp:
                continue
            strand_ok = (
                last.strand == hit.strand or last.strand == "." or hit.strand == "."
            )
            fam_ok = (
                last.family == hit.family
                or last.family == "Unknown"
                or hit.family == "Unknown"
            )
            if strand_ok and fam_ok:
                cluster.append(hit)
                merged = True
                break
        if not merged:
            clusters.append([hit])

    records: List[LocusRecord] = []
    for cluster in clusters:
        start_0 = min(h.start for h in cluster)
        end_0 = max(h.end for h in cluster)
        chrom = cluster[0].chrom
        rbuild = cluster[0].ref_build
        strand = next((h.strand for h in cluster if h.strand in {"+", "-"}), ".")
        # Pick most specific taxonomy present in cluster
        primary = next(
            (h for h in cluster if h.family and h.family != "Unknown"),
            cluster[0],
        )
        domains = _merge_semicolon_tokens(*(h.domain for h in cluster if h.domain))
        max_aa = max(h.aa_len for h in cluster)
        orf_ids = [h.orf_id for h in cluster if h.orf_id]
        locus_id = (
            f"GEVE_{_sanitize_id_token(primary.subfamily or primary.family)}_{chrom}_{start_0}"
        )
        note_bits = [f"geve_orfs={len(cluster)}", f"max_aa={max_aa}"]
        if orf_ids:
            note_bits.append(f"orf_ids={','.join(orf_ids[:5])}")

        rec_ref_state = (
            "line1_orf" if primary.element_class == ELEMENT_CLASS_LINE1
            else ("retro_orf" if primary.element_class == ELEMENT_CLASS_OTHER_RETRO else "provirus")
        )
        rec_origin = (
            ORIGIN_GEVE_LINE1_ORF if primary.element_class == ELEMENT_CLASS_LINE1
            else ORIGIN_GEVE_ORF
        )
        rec = LocusRecord(
            locus_id=locus_id,
            chrom=chrom,
            start=start_0,
            end=end_0,
            strand=strand,
            ref_build=rbuild,
            element_class=primary.element_class,
            retroviral_class=primary.retroviral_class,
            family=primary.family,
            subfamily=primary.subfamily,
            gene_symbol="",
            ltr_rmsk_names="",
            int_rmsk_names="",
            ref_state=rec_ref_state,
            locus_origin=rec_origin,
            expected_domains=domains,
            segdup_flag="unknown",
            nested_te_flag="unknown",
            discovery_support_haps=0,
            notes=";".join(note_bits),
        )
        rec.validate()
        records.append(rec)
    return records


# ---------------------------------------------------------------------------
# (e) UCSC RepeatMasker rmsk.txt.gz / BED parser + provirus stitcher + annotator
# ---------------------------------------------------------------------------
def parse_rmsk(
    path: Path | str,
    ref_build: str = "GRCh38",
    families: Optional[Sequence[str]] = None,
    stitch_all: bool = False,
    stitch_gap_bp: int = 12000,
    ltr_flank_bp: int = 2500,
    min_internal_bp: int = 300,
) -> Tuple[List[LocusRecord], List[RmskInterval]]:
    """Parse UCSC ``rmsk.txt.gz`` or BED6+, stitch requested ERV families, and return intervals."""
    requested_specs = (
        list(HERV_FAMILY_REGISTRY.values())
        if stitch_all
        else resolve_family_specs(families)
    )
    allowed_int_to_specs: Dict[str, List[FamilySpec]] = defaultdict(list)
    allowed_ltr_by_spec: Dict[str, Set[str]] = {}
    for spec in requested_specs:
        allowed_ltr_by_spec[spec.key] = {n.upper() for n in spec.ltr_names}
        for int_name in spec.int_names:
            allowed_int_to_specs[int_name.upper()].append(spec)

    intervals: List[RmskInterval] = []
    with open_text_maybe_gzip(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            chrom = ""
            start_0 = -1
            end_0 = -1
            strand = "."
            rep_name = ""
            rep_class = ""
            rep_family = ""

            # UCSC rmsk.txt.gz format: >= 13 columns, col 0=bin (int), col 5=genoName, col 6=genoStart, col 7=genoEnd
            if len(parts) >= 13 and parts[6].isdigit() and parts[7].isdigit():
                chrom = normalize_chrom(parts[5])
                start_0 = int(parts[6])
                end_0 = int(parts[7])
                strand = _clean_strand(parts[9])
                rep_name = parts[10].strip()
                rep_class = parts[11].strip()
                rep_family = parts[12].strip()
            # BED6+ format: chrom, start, end, repName, [score], [strand], [repClass], [repFamily]
            elif len(parts) >= 4 and parts[1].isdigit() and parts[2].isdigit():
                chrom = normalize_chrom(parts[0])
                start_0 = int(parts[1])
                end_0 = int(parts[2])
                rep_name = parts[3].strip()
                strand = _clean_strand(parts[5]) if len(parts) >= 6 else "."
                rep_class = parts[6].strip() if len(parts) >= 7 else ""
                rep_family = parts[7].strip() if len(parts) >= 8 else ""
            else:
                continue

            if end_0 <= start_0 or not rep_name:
                continue

            # Retain only ERV/LTR intervals and potential nested-TE intervals to keep memory bounded
            is_erv = (
                lookup_rmsk_family(rep_name) is not None
                or rep_class.upper() == "LTR"
                or "ERV" in rep_family.upper()
            )
            is_nested = is_nested_te_repeat(rep_name, rep_class, rep_family)
            if not (is_erv or is_nested):
                continue

            intervals.append(
                RmskInterval(
                    chrom=chrom,
                    start=start_0,
                    end=end_0,
                    strand=strand,
                    rep_name=rep_name,
                    rep_class=rep_class,
                    rep_family=rep_family,
                    ref_build=ref_build,
                )
            )

    stitched_records: List[LocusRecord] = []
    if not requested_specs:
        return (stitched_records, intervals)

    # Index LTR intervals per (chrom, strand) for fast flanking LTR attachment
    ltrs_by_cs: Dict[Tuple[str, str], List[RmskInterval]] = defaultdict(list)
    int_groups: Dict[Tuple[str, str, str], List[Tuple[RmskInterval, FamilySpec]]] = defaultdict(list)

    for iv in intervals:
        name_u = iv.rep_name.upper()
        specs_for_int = allowed_int_to_specs.get(name_u)
        if specs_for_int:
            # Prefer unambiguous spec (first in requested_specs / lookup)
            chosen_spec = specs_for_int[0]
            if len(specs_for_int) > 1:
                hit = lookup_rmsk_family(iv.rep_name)
                if hit is not None:
                    for cand in specs_for_int:
                        if cand.subfamily == hit[3]:
                            chosen_spec = cand
                            break
            int_groups[(iv.chrom, iv.strand, chosen_spec.key)].append((iv, chosen_spec))
        else:
            hit = lookup_rmsk_family(iv.rep_name)
            if hit is not None and hit[4]:
                ltrs_by_cs[(iv.chrom, iv.strand)].append(iv)

    for key in ltrs_by_cs:
        ltrs_by_cs[key].sort(key=lambda x: (x.start, x.end))

    for (chrom, strand, spec_key), items in sorted(
        int_groups.items(), key=lambda kv: (chrom_sort_key(kv[0][0]), kv[0][1], kv[0][2])
    ):
        items.sort(key=lambda pair: (pair[0].start, pair[0].end))
        spec = items[0][1]
        cognate_ltrs = allowed_ltr_by_spec.get(spec.key, set())
        cand_ltrs = [
            iv
            for iv in ltrs_by_cs.get((chrom, strand), [])
            if iv.rep_name.upper() in cognate_ltrs
        ]

        # Stitch fragmented internal segments separated by <= stitch_gap_bp
        clusters: List[List[RmskInterval]] = []
        for iv, _ in items:
            if not clusters:
                clusters.append([iv])
                continue
            prev_end = max(x.end for x in clusters[-1])
            if iv.start - prev_end <= stitch_gap_bp:
                clusters[-1].append(iv)
            else:
                clusters.append([iv])

        for cluster in clusters:
            int_bp = sum(x.end - x.start for x in cluster)
            if int_bp < min_internal_bp:
                continue
            c_start = min(x.start for x in cluster)
            c_end = max(x.end for x in cluster)
            int_names = _merge_semicolon_tokens(*(x.rep_name for x in cluster))

            # Attach adjacent 5' and 3' cognate LTRs within ltr_flank_bp
            flank_ltrs: List[RmskInterval] = []
            for liv in cand_ltrs:
                if liv.end < c_start - ltr_flank_bp:
                    continue
                if liv.start > c_end + ltr_flank_bp:
                    break
                # Flanking or overlapping the stitched internal span
                if (c_start - ltr_flank_bp <= liv.end <= c_start + 500) or (
                    c_end - 500 <= liv.start <= c_end + ltr_flank_bp
                ) or (liv.start >= c_start and liv.end <= c_end):
                    flank_ltrs.append(liv)

            full_start = min([c_start] + [x.start for x in flank_ltrs])
            full_end = max([c_end] + [x.end for x in flank_ltrs])
            ltr_names = _merge_semicolon_tokens(*(x.rep_name for x in flank_ltrs))
            has_left_ltr = any(x.start < c_start for x in flank_ltrs)
            has_right_ltr = any(x.end > c_end for x in flank_ltrs)
            origin = (
                ORIGIN_NEAR_INTACT_REF
                if (has_left_ltr and has_right_ltr and (full_end - full_start) >= 4000)
                else ORIGIN_RMSK_PROVIRUS_UNLISTED
            )

            locus_id = f"RMSK_{_sanitize_id_token(spec.subfamily)}_{chrom}_{full_start}"
            rec = LocusRecord(
                locus_id=locus_id,
                chrom=chrom,
                start=full_start,
                end=full_end,
                strand=strand,
                ref_build=ref_build,
                element_class=spec.element_class,
                retroviral_class=spec.retroviral_class,
                family=spec.family,
                subfamily=spec.subfamily,
                gene_symbol="",
                ltr_rmsk_names=ltr_names,
                int_rmsk_names=int_names,
                ref_state="provirus",
                locus_origin=origin,
                expected_domains=";".join(spec.expected_domains),
                segdup_flag="unknown",
                nested_te_flag="unknown",
                discovery_support_haps=0,
                notes=f"rmsk_int_bp={int_bp};rmsk_segments={len(cluster)}",
            )
            rec.validate()
            stitched_records.append(rec)

    return (stitched_records, intervals)


def annotate_with_rmsk(
    records: Sequence[LocusRecord],
    rmsk_intervals: Sequence[RmskInterval],
) -> None:
    """Annotate catalog loci in-place with ``ltr_rmsk_names``, ``int_rmsk_names``, and ``nested_te_flag``."""
    if not rmsk_intervals:
        return

    covered_builds: Set[str] = {iv.ref_build for iv in rmsk_intervals}
    by_bc: Dict[Tuple[str, str], List[RmskInterval]] = defaultdict(list)
    for iv in rmsk_intervals:
        by_bc[(iv.ref_build, iv.chrom)].append(iv)

    starts_by_bc: Dict[Tuple[str, str], List[int]] = {}
    max_len_by_bc: Dict[Tuple[str, str], int] = {}
    for key, ivs in by_bc.items():
        ivs.sort(key=lambda x: (x.start, x.end))
        starts_by_bc[key] = [x.start for x in ivs]
        max_len_by_bc[key] = max((x.end - x.start) for x in ivs)

    for rec in records:
        if rec.ref_build not in covered_builds:
            continue
        key = (rec.ref_build, rec.chrom)
        ivs = by_bc.get(key)
        if not ivs:
            if rec.nested_te_flag == "unknown":
                rec.nested_te_flag = "false"
            continue

        starts = starts_by_bc[key]
        max_len = max_len_by_bc[key]
        lo = bisect.bisect_left(starts, max(0, rec.start - max_len))
        hi = bisect.bisect_right(starts, rec.end)

        ltr_hits: List[str] = []
        int_hits: List[str] = []
        nested_hits: List[str] = []

        for iv in ivs[lo:hi]:
            ov_start = max(rec.start, iv.start)
            ov_end = min(rec.end, iv.end)
            ov = ov_end - ov_start
            if ov <= 0:
                continue

            if is_nested_te_repeat(iv.rep_name, iv.rep_class, iv.rep_family):
                iv_len = max(1, iv.end - iv.start)
                # Nested inside the element (strictly contained or >=80% of TE inside locus and >=50bp)
                contained = iv.start >= rec.start and iv.end <= rec.end
                substantial_interior = ov >= 50 and (ov / iv_len) >= 0.80
                if contained or substantial_interior:
                    nested_hits.append(iv.rep_name)
                continue

            hit = classify_rmsk_fallback(iv.rep_name, iv.rep_class, iv.rep_family)
            if hit is not None:
                is_ltr = hit[4]
                if is_ltr:
                    ltr_hits.append(iv.rep_name)
                else:
                    int_hits.append(iv.rep_name)

        if rec.element_class != ELEMENT_CLASS_METAVIRIDAE:
            if ltr_hits:
                rec.ltr_rmsk_names = _merge_semicolon_tokens(rec.ltr_rmsk_names, *ltr_hits)
            if int_hits:
                rec.int_rmsk_names = _merge_semicolon_tokens(rec.int_rmsk_names, *int_hits)

        if nested_hits:
            rec.nested_te_flag = "true"
            unique_nested = sorted(set(nested_hits))
            rec.notes = _merge_semicolon_tokens(
                rec.notes, f"nested_te={','.join(unique_nested[:5])}"
            )
        elif rec.nested_te_flag == "unknown":
            rec.nested_te_flag = "false"


# ---------------------------------------------------------------------------
# (f) Promoted pangenome discovery TSV parser
# ---------------------------------------------------------------------------
def _parse_support_haps(raw: str) -> int:
    val = (raw or "").strip()
    if not val:
        return 0
    try:
        return int(float(val))
    except ValueError:
        tokens = [t for t in re.split(r"[;,\s]+", val) if t]
        return len(tokens)


def parse_discovery_tsv(
    path: Path | str,
    default_ref_build: str = "GRCh38",
) -> List[LocusRecord]:
    """Ingest promoted discoveries from ``pan_herv.extraction.discovery``.

    Handles ``SOLO_LTR_HIDING_PROVIRUS``, ``NONREF_INSERTION_DISCOVERY``,
    ``REF_PROVIRUS_UNLISTED``, and ``ALREADY_IN_CATALOG``.
    """
    records: List[LocusRecord] = []
    with open_text_maybe_gzip(path) as handle:
        lines = [ln for ln in handle if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        return records

    reader = csv.DictReader(lines, delimiter="\t")
    for idx, row in enumerate(reader, start=1):
        chrom_raw = _first_col(row, ("chrom", "chr", "chromosome"))
        start_raw = _first_col(row, ("start", "ref_start", "chromstart"))
        end_raw = _first_col(row, ("end", "ref_end", "chromend"))
        if not chrom_raw or not start_raw or not end_raw:
            continue

        chrom = normalize_chrom(chrom_raw)
        start_0 = max(0, int(start_raw))
        end_0 = int(end_raw)
        if end_0 < start_0:
            start_0, end_0 = end_0, start_0

        strand = _clean_strand(_first_col(row, ("strand", "dir"), "."))
        ref_build = _first_col(row, ("ref_build", "build"), default_ref_build)
        disc_class = _first_col(
            row, ("classification", "discovery_class", "discovery_bin", "status"), ""
        ).upper()

        support_haps = _parse_support_haps(
            _first_col(
                row,
                (
                    "discovery_support_haps",
                    "support_haps",
                    "n_support_haps",
                    "supporting_haplotypes",
                    "support_count",
                ),
                "0",
            )
        )

        rep_name = _first_col(row, ("rep_name", "rmsk_name", "ltr_rmsk_names", "int_rmsk_names"), "")
        fam_raw = _first_col(row, ("family",), "")
        subfam_raw = _first_col(row, ("subfamily",), "")
        eclass_raw = _first_col(row, ("element_class",), "")
        rclass_raw = _first_col(row, ("retroviral_class",), "")
        ltr_names = _first_col(row, ("ltr_rmsk_names", "ltr_name"), "")
        int_names = _first_col(row, ("int_rmsk_names", "int_name"), "")

        eclass = eclass_raw or ELEMENT_CLASS_HERV
        rclass = rclass_raw or "Unknown"
        fam = fam_raw
        subfam = subfam_raw
        domains_default: Tuple[str, ...] = ()

        if rep_name:
            first_rep = rep_name.split(";")[0].strip()
            rmsk_hit = lookup_rmsk_family(first_rep)
            if rmsk_hit is not None:
                if not eclass_raw:
                    eclass = rmsk_hit[0]
                if not rclass_raw:
                    rclass = rmsk_hit[1]
                if not fam:
                    fam = rmsk_hit[2]
                if not subfam:
                    subfam = rmsk_hit[3]
                if rmsk_hit[4] and not ltr_names:
                    ltr_names = first_rep
                elif not rmsk_hit[4] and not int_names:
                    int_names = first_rep
                specs = resolve_family_specs([subfam, fam])
                if specs:
                    domains_default = specs[0].expected_domains

        if not fam and subfam:
            c_ec, c_rc, c_fam, c_sub, c_dom = _classify_clade_or_family(subfam)
            if not eclass_raw:
                eclass = c_ec
            if not rclass_raw:
                rclass = c_rc
            fam = c_fam
            subfam = c_sub
            domains_default = domains_default or c_dom
        elif fam and (rclass == "Unknown" or not domains_default):
            c_ec, c_rc, c_fam, c_sub, c_dom = _classify_clade_or_family(subfam or fam)
            if not eclass_raw:
                eclass = c_ec
            if rclass == "Unknown":
                rclass = c_rc
            if not subfam:
                subfam = c_sub
            domains_default = domains_default or c_dom

        explicit_origin = _first_col(row, ("locus_origin", "origin"), "")
        explicit_ref_state = _first_col(row, ("ref_state",), "")

        if disc_class == DISCOVERY_SOLO_LTR_HIDING_PROVIRUS:
            origin = _merge_semicolon_tokens(explicit_origin, ORIGIN_SOLO_LTR_EXPANDED)
            ref_state = explicit_ref_state or "solo_ltr"
            id_prefix = "DISC_SOLOLTR"
        elif disc_class == DISCOVERY_NONREF_INSERTION:
            origin = _merge_semicolon_tokens(explicit_origin, ORIGIN_NONREF_INSERTION)
            ref_state = explicit_ref_state or "empty_site"
            id_prefix = "DISC_NONREF"
        elif disc_class == DISCOVERY_REF_PROVIRUS_UNLISTED:
            origin = _merge_semicolon_tokens(explicit_origin, ORIGIN_RMSK_PROVIRUS_UNLISTED)
            ref_state = explicit_ref_state or "provirus"
            id_prefix = "DISC_REFPROV"
        elif disc_class == DISCOVERY_ALREADY_IN_CATALOG:
            origin = explicit_origin or "pangenome_discovery_confirmed"
            ref_state = explicit_ref_state or "provirus"
            id_prefix = "DISC_CONFIRMED"
        else:
            origin = explicit_origin or ORIGIN_RMSK_PROVIRUS_UNLISTED
            ref_state = explicit_ref_state or "provirus"
            id_prefix = "DISC"

        matched_cat_id = _first_col(row, ("matched_catalog_id",), "")
        raw_id = _first_col(
            row, ("locus_id", "cluster_id", "candidate_id", "discovery_id", "id"), ""
        )
        if disc_class == DISCOVERY_ALREADY_IN_CATALOG and matched_cat_id:
            locus_id = matched_cat_id
        elif raw_id:
            locus_id = _sanitize_id_token(raw_id)
        else:
            locus_id = f"{id_prefix}_{_sanitize_id_token(subfam or fam or 'ERV')}_{chrom}_{start_0}"

        expected_domains = _first_col(row, ("expected_domains", "domains"), "") or ";".join(
            domains_default
        )
        note_bits: List[str] = []
        if disc_class:
            note_bits.append(f"discovery_class={disc_class}")
        extra_note = _first_col(row, ("notes", "detail", "evidence"), "")
        if extra_note:
            note_bits.append(extra_note)

        segdup_val = _first_col(row, ("segdup_flag",), "unknown").lower()
        if segdup_val not in {"true", "false", "unknown"}:
            segdup_val = "unknown"
        nested_val = _first_col(row, ("nested_te_flag",), "unknown").lower()
        if nested_val not in {"true", "false", "unknown"}:
            nested_val = "unknown"

        rec = LocusRecord(
            locus_id=locus_id,
            chrom=chrom,
            start=start_0,
            end=end_0,
            strand=strand,
            ref_build=ref_build,
            element_class=eclass,
            retroviral_class=rclass,
            family=fam or "Unknown",
            subfamily=subfam,
            gene_symbol=_first_col(row, ("gene_symbol",), ""),
            ltr_rmsk_names=ltr_names,
            int_rmsk_names=int_names,
            ref_state=ref_state,
            locus_origin=origin,
            expected_domains=expected_domains,
            segdup_flag=segdup_val,
            nested_te_flag=nested_val,
            discovery_support_haps=support_haps,
            notes=";".join(note_bits),
        )
        rec.validate()
        records.append(rec)
    return records


# ---------------------------------------------------------------------------
# (g) UCSC genomicSuperDups BED/TSV parser + annotator
# ---------------------------------------------------------------------------
def parse_segdup_bed(path: Path | str) -> Dict[str, List[Tuple[int, int]]]:
    """Parse a UCSC ``genomicSuperDups`` TSV or standard BED3+ into intervals per chromosome."""
    intervals: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    with open_text_maybe_gzip(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            chrom = ""
            start_0 = -1
            end_0 = -1
            # UCSC binned genomicSuperDups: col0=bin (int), col1=chrom, col2=chromStart, col3=chromEnd
            if len(parts) >= 4 and parts[0].isdigit() and parts[2].isdigit() and parts[3].isdigit():
                chrom = normalize_chrom(parts[1])
                start_0 = int(parts[2])
                end_0 = int(parts[3])
            # Standard BED3+: col0=chrom, col1=start, col2=end
            elif len(parts) >= 3 and parts[1].isdigit() and parts[2].isdigit():
                chrom = normalize_chrom(parts[0])
                start_0 = int(parts[1])
                end_0 = int(parts[2])
            else:
                continue
            if end_0 > start_0:
                intervals[chrom].append((start_0, end_0))

    # Merge overlapping intervals per chrom for O(log M) binary search
    merged: Dict[str, List[Tuple[int, int]]] = {}
    for chrom, spans in intervals.items():
        spans.sort()
        out: List[Tuple[int, int]] = []
        for s, e in spans:
            if not out or s > out[-1][1]:
                out.append((s, e))
            elif e > out[-1][1]:
                out[-1] = (out[-1][0], e)
        merged[chrom] = out
    return merged


def annotate_segdup(
    records: Sequence[LocusRecord],
    segdup_by_chrom: Dict[str, List[Tuple[int, int]]],
    ref_build: Optional[str] = None,
) -> None:
    """Set ``segdup_flag`` to ``true`` or ``false`` in-place using parsed segdup intervals."""
    if not segdup_by_chrom:
        return
    starts_by_chrom = {
        c: [s for s, _ in spans] for c, spans in segdup_by_chrom.items()
    }
    max_len_by_chrom = {
        c: max((e - s) for s, e in spans) for c, spans in segdup_by_chrom.items()
    }

    for rec in records:
        if ref_build is not None and rec.ref_build != ref_build:
            continue
        spans = segdup_by_chrom.get(rec.chrom)
        if not spans:
            if rec.segdup_flag == "unknown":
                rec.segdup_flag = "false"
            continue
        starts = starts_by_chrom[rec.chrom]
        max_len = max_len_by_chrom[rec.chrom]
        lo = bisect.bisect_left(starts, max(0, rec.start - max_len))
        hi = bisect.bisect_right(starts, rec.end)
        hit = False
        for s, e in spans[lo:hi]:
            # Point insertion (empty_site with start == end) overlaps if inside [s, e]
            if rec.start == rec.end:
                if s <= rec.start <= e:
                    hit = True
                    break
            elif min(rec.end, e) > max(rec.start, s):
                hit = True
                break
        if hit:
            rec.segdup_flag = "true"
        elif rec.segdup_flag == "unknown":
            rec.segdup_flag = "false"


# ---------------------------------------------------------------------------
# Deterministic interval-overlap deduplication & merging
# ---------------------------------------------------------------------------
def _is_already_in_catalog_record(rec: LocusRecord) -> bool:
    return f"discovery_class={DISCOVERY_ALREADY_IN_CATALOG}" in (rec.notes or "")


def _record_priority(rec: LocusRecord) -> Tuple[int, int, str]:
    """Lower tuple sorts first (higher canonical authority)."""
    if _is_already_in_catalog_record(rec):
        rank = 90
    elif rec.locus_id.startswith("HML-2_"):
        rank = 0
    elif rec.gene_symbol:
        rank = 1
    elif ORIGIN_CURATED_FUNCTIONAL in rec.locus_origin or ORIGIN_DOMESTICATED_GENE in rec.locus_origin:
        rank = 2
    elif ORIGIN_RETROTECTOR in rec.locus_origin:
        rank = 3
    elif ORIGIN_GEVE_ORF in rec.locus_origin:
        rank = 4
    elif ORIGIN_SOLO_LTR_EXPANDED in rec.locus_origin or ORIGIN_NONREF_INSERTION in rec.locus_origin:
        rank = 5
    elif ORIGIN_NEAR_INTACT_REF in rec.locus_origin:
        rank = 6
    else:
        rank = 7
    span = rec.end - rec.start
    return (rank, -span, rec.locus_id)


def _records_should_merge(
    a: LocusRecord,
    b: LocusRecord,
    min_reciprocal_overlap: float = 0.50,
    min_containment_overlap: float = 0.80,
    breakpoint_window_bp: int = 50,
) -> bool:
    if a.ref_build != b.ref_build or a.chrom != b.chrom:
        return False

    # Never collapse two distinct curated HGNC symbols (e.g. tandem ERVV-1 / ERVV-2)
    if a.gene_symbol and b.gene_symbol and a.gene_symbol.upper() != b.gene_symbol.upper():
        return False

    # Explicit opposite strands do not represent the same provirus
    if a.strand in {"+", "-"} and b.strand in {"+", "-"} and a.strand != b.strand:
        return False

    a_already = _is_already_in_catalog_record(a)
    b_already = _is_already_in_catalog_record(b)

    # Exact locus_id match (e.g. ALREADY_IN_CATALOG referencing an existing catalog locus_id)
    if a.locus_id == b.locus_id:
        return True

    # Handle zero-length or tiny empty_site breakpoints (non-ref insertions)
    a_empty = a.ref_state == "empty_site"
    b_empty = b.ref_state == "empty_site"
    if a_empty or b_empty:
        if a_empty and b_empty:
            return max(a.start, b.start) - min(a.end, b.end) <= breakpoint_window_bp
        if a_already or b_already:
            return max(a.start, b.start) - min(a.end, b.end) <= breakpoint_window_bp
        return False

    ov = min(a.end, b.end) - max(a.start, b.start)
    if ov <= 0:
        return False

    # ALREADY_IN_CATALOG discovery rows merge on any meaningful overlap with an existing locus
    if a_already or b_already:
        return True

    len_a = max(1, a.end - a.start)
    len_b = max(1, b.end - b.start)
    recip_a = ov / len_a
    recip_b = ov / len_b
    containment = ov / min(len_a, len_b)

    if recip_a >= min_reciprocal_overlap and recip_b >= min_reciprocal_overlap:
        return True
    if containment >= min_containment_overlap:
        # Compatible taxonomy (don't merge unrelated Metaviridae host gene into an intronic HERV)
        if a.element_class == b.element_class or (
            ELEMENT_CLASS_OTHER_LTR in {a.element_class, b.element_class}
        ):
            return True
    return False


def _merge_cluster(cluster: List[LocusRecord]) -> LocusRecord:
    ordered = sorted(cluster, key=_record_priority)
    primary = ordered[0]
    if len(ordered) == 1:
        return primary

    # Keep curated coordinates intact; expand non-curated provirus merges to union span
    is_curated_primary = (
        primary.locus_id.startswith("HML-2_")
        or bool(primary.gene_symbol)
        or ORIGIN_CURATED_FUNCTIONAL in primary.locus_origin
        or ORIGIN_DOMESTICATED_GENE in primary.locus_origin
    )
    non_already = [r for r in ordered if not _is_already_in_catalog_record(r)]
    if is_curated_primary or not non_already:
        start_0 = primary.start
        end_0 = primary.end
    else:
        start_0 = min(r.start for r in non_already)
        end_0 = max(r.end for r in non_already)

    strand = next((r.strand for r in ordered if r.strand in {"+", "-"}), ".")
    element_class = next(
        (r.element_class for r in ordered if r.element_class != ELEMENT_CLASS_OTHER_LTR),
        primary.element_class,
    )
    retroviral_class = next(
        (r.retroviral_class for r in ordered if r.retroviral_class not in {"", "Unknown"}),
        primary.retroviral_class,
    )
    family = next(
        (r.family for r in ordered if r.family not in {"", "Unknown"}),
        primary.family,
    )
    subfamily = next(
        (r.subfamily for r in ordered if r.subfamily not in {"", "Unknown"}),
        primary.subfamily,
    )
    gene_symbol = next((r.gene_symbol for r in ordered if r.gene_symbol), "")

    ltr_names = _merge_semicolon_tokens(*(r.ltr_rmsk_names for r in ordered))
    int_names = _merge_semicolon_tokens(*(r.int_rmsk_names for r in ordered))
    origins = _merge_semicolon_tokens(*(r.locus_origin for r in ordered))
    domains = _merge_semicolon_tokens(*(r.expected_domains for r in ordered))
    notes = _merge_semicolon_tokens(*(r.notes for r in ordered))

    segdup_flag = "unknown"
    nested_te_flag = "unknown"
    for r in ordered:
        segdup_flag = _merge_tristate_flag(segdup_flag, r.segdup_flag)
        nested_te_flag = _merge_tristate_flag(nested_te_flag, r.nested_te_flag)

    max_support = max(r.discovery_support_haps for r in ordered)

    merged = LocusRecord(
        locus_id=primary.locus_id,
        chrom=primary.chrom,
        start=start_0,
        end=end_0,
        strand=strand,
        ref_build=primary.ref_build,
        element_class=element_class,
        retroviral_class=retroviral_class,
        family=family,
        subfamily=subfamily,
        gene_symbol=gene_symbol,
        ltr_rmsk_names=ltr_names,
        int_rmsk_names=int_names,
        ref_state=primary.ref_state,
        locus_origin=origins,
        expected_domains=domains,
        segdup_flag=segdup_flag,
        nested_te_flag=nested_te_flag,
        discovery_support_haps=max_support,
        notes=notes,
    )
    merged.validate()
    return merged


def deduplicate_loci(
    records: Sequence[LocusRecord],
    min_reciprocal_overlap: float = 0.50,
    min_containment_overlap: float = 0.80,
    breakpoint_window_bp: int = 50,
) -> List[LocusRecord]:
    """Deterministically deduplicate overlapping intervals on ``(ref_build, chrom)``."""
    by_bc: Dict[Tuple[str, str], List[LocusRecord]] = defaultdict(list)
    for rec in records:
        rec.validate()
        by_bc[(rec.ref_build, rec.chrom)].append(rec)

    deduped: List[LocusRecord] = []
    for (rbuild, chrom) in sorted(
        by_bc.keys(), key=lambda x: (x[0], chrom_sort_key(x[1]))
    ):
        group = sorted(
            by_bc[(rbuild, chrom)],
            key=lambda r: (r.start, r.end, _record_priority(r)),
        )
        # Connected-component / sweep clustering on sorted intervals
        clusters: List[List[LocusRecord]] = []
        cluster_max_end: List[int] = []
        for rec in group:
            matched_indices: List[int] = []
            for idx in range(len(clusters) - 1, -1, -1):
                if rec.start - cluster_max_end[idx] > breakpoint_window_bp:
                    # Earlier clusters may still have large max_end, so check if any could overlap
                    continue
                if any(
                    _records_should_merge(
                        existing,
                        rec,
                        min_reciprocal_overlap=min_reciprocal_overlap,
                        min_containment_overlap=min_containment_overlap,
                        breakpoint_window_bp=breakpoint_window_bp,
                    )
                    for existing in clusters[idx]
                ):
                    matched_indices.append(idx)

            if not matched_indices:
                clusters.append([rec])
                cluster_max_end.append(rec.end)
            else:
                # Merge rec and all matched clusters into the earliest matched cluster
                matched_indices.sort()
                target = matched_indices[0]
                clusters[target].append(rec)
                cluster_max_end[target] = max(cluster_max_end[target], rec.end)
                for extra_idx in reversed(matched_indices[1:]):
                    clusters[target].extend(clusters[extra_idx])
                    cluster_max_end[target] = max(
                        cluster_max_end[target], cluster_max_end[extra_idx]
                    )
                    del clusters[extra_idx]
                    del cluster_max_end[extra_idx]

        for cluster in clusters:
            deduped.append(_merge_cluster(cluster))

    deduped.sort(
        key=lambda r: (r.ref_build, chrom_sort_key(r.chrom), r.start, r.end, r.locus_id)
    )
    return deduped


# ---------------------------------------------------------------------------
# Summary JSON & atomic output writers
# ---------------------------------------------------------------------------
def summarize_catalog(records: Sequence[LocusRecord]) -> Dict[str, Any]:
    """Compute a structured summary breakdown by (element_class, family, locus_origin)."""
    by_ref_build = Counter(r.ref_build for r in records)
    by_element_class = Counter(r.element_class for r in records)
    by_family = Counter(r.family for r in records)
    by_subfamily = Counter(r.subfamily for r in records if r.subfamily)
    by_ref_state = Counter(r.ref_state for r in records)
    by_segdup = Counter(r.segdup_flag for r in records)
    by_nested_te = Counter(r.nested_te_flag for r in records)
    by_origin_tag: Counter[str] = Counter()
    by_triplet: Counter[Tuple[str, str, str]] = Counter()

    curated_genes: List[str] = []
    discovery_promoted = 0

    for rec in records:
        origins = [o.strip() for o in rec.locus_origin.split(";") if o.strip()] or ["unspecified"]
        for orig in origins:
            by_origin_tag[orig] += 1
            by_triplet[(rec.element_class, rec.family or "Unknown", orig)] += 1
        if rec.gene_symbol:
            curated_genes.append(rec.gene_symbol)
        if any(
            tag in origins
            for tag in (ORIGIN_SOLO_LTR_EXPANDED, ORIGIN_NONREF_INSERTION)
        ):
            discovery_promoted += 1

    triplet_rows = [
        {
            "element_class": ec,
            "family": fam,
            "locus_origin": orig,
            "count": cnt,
        }
        for (ec, fam, orig), cnt in sorted(by_triplet.items())
    ]

    return {
        "total_loci": len(records),
        "by_ref_build": dict(sorted(by_ref_build.items())),
        "by_element_class": dict(sorted(by_element_class.items())),
        "by_family": dict(sorted(by_family.items())),
        "by_subfamily": dict(sorted(by_subfamily.items())),
        "by_locus_origin": dict(sorted(by_origin_tag.items())),
        "by_element_class_family_origin": triplet_rows,
        "by_ref_state": dict(sorted(by_ref_state.items())),
        "segdup_counts": dict(sorted(by_segdup.items())),
        "nested_te_counts": dict(sorted(by_nested_te.items())),
        "curated_genes_present": sorted(set(curated_genes)),
        "discovery_promoted_count": discovery_promoted,
    }


def atomic_write_json(path: Path | str, payload: Dict[str, Any]) -> None:
    """Write a JSON document atomically via tempfile + fsync + os.replace."""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{out_path.name}.",
        suffix=".tmp",
        dir=str(out_path.parent),
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=False)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_name, out_path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def extract_full_length_line1_from_rmsk(
    rmsk_intervals: Sequence[RmskInterval],
    *,
    ref_build: str = "GRCh38",
    subfamilies: Sequence[str] = ("L1HS", "L1PA2"),
    min_len_bp: int = 4500,
    primary_chroms_only: bool = True,
) -> List[LocusRecord]:
    """Extract full-length young LINE-1 loci (ORF1p + ORF2p candidates) from parsed rmsk intervals."""
    target = {s.upper() for s in subfamilies}
    records: List[LocusRecord] = []
    for iv in rmsk_intervals:
        if iv.rep_class.upper() != "LINE" or iv.rep_family.upper() != "L1":
            continue
        if iv.rep_name.upper() not in target:
            continue
        if primary_chroms_only and not is_primary_chrom(iv.chrom):
            continue
        if (iv.end - iv.start) < min_len_bp:
            continue
        locus_id = f"LINE1_{_sanitize_id_token(iv.rep_name)}_{iv.chrom}_{iv.start}"
        records.append(
            LocusRecord(
                locus_id=locus_id,
                chrom=iv.chrom,
                start=iv.start,
                end=iv.end,
                strand=iv.strand,
                ref_build=ref_build,
                element_class=ELEMENT_CLASS_LINE1,
                retroviral_class="NonLTR_LINE1",
                family="LINE-1",
                subfamily=iv.rep_name,
                gene_symbol="",
                ltr_rmsk_names="",
                int_rmsk_names=iv.rep_name,
                ref_state="full_length_line1",
                locus_origin=ORIGIN_LINE1_FULL_LENGTH,
                expected_domains="orf1p;orf2p_en;orf2p_rt",
                segdup_flag="unknown",
                nested_te_flag="unknown",
                discovery_support_haps=0,
                notes=f"rmsk_span_bp={iv.end - iv.start}",
            )
        )
    return records


def build_catalog(
    *,
    existing_catalog_paths: Optional[Sequence[Path | str]] = None,
    hml2_loci_paths: Optional[Sequence[Path | str]] = None,
    gencode_gtf_path: Optional[Path | str] = None,
    retrotector_tsv_path: Optional[Path | str] = None,
    geve_tsv_path: Optional[Path | str] = None,
    min_geve_aa: int = 150,
    rmsk_path: Optional[Path | str] = None,
    families: Optional[Sequence[str]] = None,
    rmsk_stitch_all: bool = False,
    include_line1: bool = False,
    line1_subfamilies: Sequence[str] = ("L1HS", "L1PA2"),
    line1_min_len: int = 4500,
    min_geve_line1_aa: int = 500,
    include_other_retro: bool = False,
    min_other_retro_aa: int = 300,
    discovery_tsv_paths: Optional[Sequence[Path | str]] = None,
    segdup_bed_path: Optional[Path | str] = None,
    segdup_ref_build: Optional[str] = None,
    ref_build: str = "GRCh38",
    hml2_default_ref_build: str = "CHM13",
    min_retrotector_score: float = 300.0,
) -> Tuple[List[LocusRecord], Dict[str, Any]]:
    """Run the full Phase 0 catalog assembly, annotation, and deduplication workflow."""
    raw_records: List[LocusRecord] = []

    for cat_path in existing_catalog_paths or ():
        raw_records.extend(load_locus_catalog(cat_path))

    for p in hml2_loci_paths or ():
        raw_records.extend(parse_hml2_loci(p, default_ref_build=hml2_default_ref_build))

    if gencode_gtf_path:
        raw_records.extend(parse_gencode_gtf(gencode_gtf_path, ref_build=ref_build))

    if retrotector_tsv_path:
        raw_records.extend(
            parse_retrotector_tsv(
                retrotector_tsv_path,
                ref_build=ref_build,
                min_score=min_retrotector_score,
                families=families,
            )
        )

    if geve_tsv_path:
        raw_records.extend(
            parse_geve_tsv(
                geve_tsv_path,
                ref_build=ref_build,
                min_aa=min_geve_aa,
                families=families,
                include_line1=include_line1,
                min_line1_aa=min_geve_line1_aa,
                include_other_retro=include_other_retro,
                min_other_retro_aa=min_other_retro_aa,
            )
        )

    rmsk_intervals: List[RmskInterval] = []
    if rmsk_path:
        stitched, rmsk_intervals = parse_rmsk(
            rmsk_path,
            ref_build=ref_build,
            families=families,
            stitch_all=rmsk_stitch_all,
        )
        raw_records.extend(stitched)
        if include_line1:
            raw_records.extend(
                extract_full_length_line1_from_rmsk(
                    rmsk_intervals,
                    ref_build=ref_build,
                    subfamilies=line1_subfamilies,
                    min_len_bp=line1_min_len,
                )
            )

    for disc_path in discovery_tsv_paths or ():
        raw_records.extend(parse_discovery_tsv(disc_path, default_ref_build=ref_build))

    deduped = deduplicate_loci(raw_records)

    if rmsk_intervals:
        annotate_with_rmsk(deduped, rmsk_intervals)

    if segdup_bed_path:
        segdups = parse_segdup_bed(segdup_bed_path)
        annotate_segdup(deduped, segdups, ref_build=segdup_ref_build)

    summary = summarize_catalog(deduped)
    return (deduped, summary)


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Build the Phase 0 pan-HERV & domesticated-Metaviridae locus catalog "
            "from curated GTF, HML-2, RetroTector, gEVE, RepeatMasker, discovery, and segdup inputs."
        )
    )
    parser.add_argument(
        "--existing-catalog",
        action="append",
        default=[],
        help="Path to an existing loci_catalog.tsv to merge with new sources/discoveries (repeatable).",
    )
    parser.add_argument(
        "--hml2-loci",
        action="append",
        default=[],
        help="Path to local hml2_loci.tsv (repeatable).",
    )
    parser.add_argument(
        "--gencode-gtf",
        default=None,
        help="Path to GENCODE/Ensembl GTF (.gtf or .gtf.gz) for curated coding HERV/Metaviridae genes.",
    )
    parser.add_argument(
        "--retrotector-tsv",
        default=None,
        help="Path to RetroTector/Vargiu provirus TSV (.tsv or .tsv.gz).",
    )
    parser.add_argument(
        "--min-retrotector-score",
        type=float,
        default=300.0,
        help="Minimum RetroTector chain score (default: 300.0).",
    )
    parser.add_argument(
        "--geve-tsv",
        default=None,
        help="Path to gEVE viral ORF BED/TSV (.tsv/.bed or .gz).",
    )
    parser.add_argument(
        "--min-geve-aa",
        type=int,
        default=150,
        help="Minimum gEVE viral ORF amino-acid length (default: 150).",
    )
    parser.add_argument(
        "--rmsk",
        default=None,
        help="Path to UCSC rmsk.txt.gz or RepeatMasker BED for stitching & LTR/nested-TE annotation.",
    )
    parser.add_argument(
        "--families",
        default=None,
        help="Comma-separated HERV families/subfamilies to stitch/filter (e.g. HERV-W,HERV-H,HML-2).",
    )
    parser.add_argument(
        "--rmsk-stitch-all",
        action="store_true",
        help="Stitch proviruses for all families in HERV_FAMILY_REGISTRY when --rmsk is given.",
    )
    parser.add_argument(
        "--include-line1",
        action="store_true",
        help="Include full-length LINE-1 (ORF1p/ORF2p) from --rmsk and LINE-1 RT ORFs from --geve-tsv.",
    )
    parser.add_argument(
        "--line1-subfamilies",
        default="L1HS,L1PA2",
        help="Comma-separated LINE-1 subfamilies for full-length rmsk extraction (default: L1HS,L1PA2).",
    )
    parser.add_argument(
        "--line1-min-len",
        type=int,
        default=4500,
        help="Minimum bp length for full-length LINE-1 rmsk extraction (default: 4500).",
    )
    parser.add_argument(
        "--min-geve-line1-aa",
        type=int,
        default=500,
        help="Minimum AA length for gEVE LINE-1 RT/ORF2 hits when --include-line1 is set (default: 500).",
    )
    parser.add_argument(
        "--include-other-retro",
        action="store_true",
        help="Include non-L1 LINE/retrotransposon ORFs (L2/CR1/RTE) from --geve-tsv under Other_Retrotransposon.",
    )
    parser.add_argument(
        "--min-other-retro-aa",
        type=int,
        default=300,
        help="Minimum AA length for non-L1 retrotransposon gEVE hits (default: 300).",
    )
    parser.add_argument(
        "--discovery-tsv",
        action="append",
        default=[],
        help="Path to promoted discovery TSV from pan_herv.extraction.discovery (repeatable).",
    )
    parser.add_argument(
        "--segdup-bed",
        default=None,
        help="Path to UCSC genomicSuperDups TSV/BED (.gz supported) for segdup_flag annotation.",
    )
    parser.add_argument(
        "--segdup-ref-build",
        default=None,
        choices=["GRCh38", "CHM13"],
        help="Restrict segdup annotation to a single ref_build (default: apply to all matching chroms).",
    )
    parser.add_argument(
        "--ref-build",
        default="GRCh38",
        choices=["GRCh38", "CHM13"],
        help="Reference build for GTF/RetroTector/gEVE/RMSK/discovery inputs (default: GRCh38).",
    )
    parser.add_argument(
        "--hml2-default-ref-build",
        default="CHM13",
        choices=["GRCh38", "CHM13"],
        help="Default reference build for non-_hg38 rows of hml2_loci.tsv (default: CHM13).",
    )
    parser.add_argument(
        "--out-catalog",
        required=True,
        help="Output path for atomic loci_catalog.tsv.",
    )
    parser.add_argument(
        "--out-summary",
        default=None,
        help="Output path for catalog summary JSON (default: <out-catalog>.summary.json).",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(argv)

    families_list: Optional[List[str]] = None
    if args.families:
        families_list = [f.strip() for f in args.families.split(",") if f.strip()]

    line1_subfams = [s.strip() for s in args.line1_subfamilies.split(",") if s.strip()]

    records, summary = build_catalog(
        existing_catalog_paths=args.existing_catalog,
        hml2_loci_paths=args.hml2_loci,
        gencode_gtf_path=args.gencode_gtf,
        retrotector_tsv_path=args.retrotector_tsv,
        geve_tsv_path=args.geve_tsv,
        min_geve_aa=args.min_geve_aa,
        rmsk_path=args.rmsk,
        families=families_list,
        rmsk_stitch_all=args.rmsk_stitch_all,
        include_line1=args.include_line1,
        line1_subfamilies=line1_subfams,
        line1_min_len=args.line1_min_len,
        min_geve_line1_aa=args.min_geve_line1_aa,
        include_other_retro=args.include_other_retro,
        min_other_retro_aa=args.min_other_retro_aa,
        discovery_tsv_paths=args.discovery_tsv,
        segdup_bed_path=args.segdup_bed,
        segdup_ref_build=args.segdup_ref_build,
        ref_build=args.ref_build,
        hml2_default_ref_build=args.hml2_default_ref_build,
        min_retrotector_score=args.min_retrotector_score,
    )

    out_catalog = Path(args.out_catalog)
    written = atomic_write_tsv(
        out_catalog,
        (r.to_row() for r in records),
        LOCUS_CATALOG_COLUMNS,
    )
    out_summary = (
        Path(args.out_summary)
        if args.out_summary
        else out_catalog.with_name(f"{out_catalog.stem}_summary.json")
    )
    atomic_write_json(out_summary, summary)
    print(
        f"[pan_herv.catalog.build_catalog] Wrote {written} loci to {out_catalog} "
        f"and summary to {out_summary}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
