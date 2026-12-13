"""Pan-HERV and LTR-retrotransposon assembly RepeatMasker cross-check and SV discovery.

Eliminates catalog blind spots for:
  1. Reference solo-LTRs hiding full-length proviruses in pangenome assemblies
     (``SOLO_LTR_HIDING_PROVIRUS``).
  2. Non-reference ERV / LTR-retrotransposon insertions absent from the reference
     (``NONREF_INSERTION_DISCOVERY``).
  3. Reference ERV / LTR-retrotransposon internal bodies missing from the seed
     catalog (``REF_PROVIRUS_UNLISTED``).

Implements two complementary discovery modes feeding a unified multi-haplotype
clustering, classification, audit, and ``LocusRecord`` promotion pipeline:
  * **Mode (a) Assembly RepeatMasker Cross-Checker**: stitches adjacent LTR +
    internal + LTR hits (tolerating nested Alu / LINE-1 / SVA insertions up to
    ``max_nested_gap``), flags likely LINE-1-processed HERV-W pseudogenes,
    projects elements onto reference coordinates via PAF (CIGAR + split-alignment
    bridging) or liftover intervals, and cross-checks against both the reference
    RepeatMasker index and ``loci_catalog.tsv``.
  * **Mode (b) Pangenome SV / CIGAR Insertion Scanner**: scans assembly-to-reference
    PAF ``cg:Z:`` CIGAR strings (and/or SV VCF insertion records) for insertions
    >= ``min_ins_bp``, annotates inserted spans against assembly RepeatMasker
    intervals, and classifies them on reference coordinates.
"""
from __future__ import annotations

import argparse
import logging
import re
import statistics
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

from pan_herv.extraction.assembly_extract import PafHit, parse_paf_lines
from pan_herv.extraction.repeat_mask import (
    RepeatIndex,
    RepeatRecord,
    classify_element_class,
    classify_nested_te,
    infer_class_family_from_name,
    infer_family_subfamily,
    is_erv_internal,
    is_erv_or_ltr_retroelement,
    is_hervw_internal,
    is_ltr_component,
    is_nested_mobile_element,
    normalize_strand,
    open_text_maybe_gzip,
)
from pan_herv.schema import (
    DISCOVERY_ALREADY_IN_CATALOG,
    DISCOVERY_NONREF_INSERTION,
    DISCOVERY_REF_PROVIRUS_UNLISTED,
    DISCOVERY_SOLO_LTR_HIDING_PROVIRUS,
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_LINE1,
    ELEMENT_CLASS_METAVIRIDAE,
    ELEMENT_CLASS_OTHER_RETRO,
    LOCUS_CATALOG_COLUMNS,
    ORIGIN_NONREF_INSERTION,
    ORIGIN_RMSK_PROVIRUS_UNLISTED,
    ORIGIN_SOLO_LTR_EXPANDED,
    LocusRecord,
    atomic_write_tsv,
    load_locus_catalog,
    read_tsv,
)

LOG = logging.getLogger(__name__)

_CIGAR_TOKEN_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_SAFE_ID_RE = re.compile(r"[^A-Za-z0-9_]+")
_POLYA_RE = re.compile(r"^\([AT]+\)n$|^poly[AT]$", re.IGNORECASE)

DISCOVERY_AUDIT_COLUMNS: Tuple[str, ...] = (
    "cluster_id",
    "classification",
    "matched_catalog_id",
    "ref_build",
    "chrom",
    "start",
    "end",
    "strand",
    "element_class",
    "retroviral_class",
    "family",
    "subfamily",
    "ltr_rmsk_names",
    "int_rmsk_names",
    "ref_state",
    "locus_origin",
    "discovery_support_haps",
    "supporting_haplotypes",
    "discovery_modes",
    "median_asm_span",
    "max_asm_span",
    "median_span_delta",
    "max_span_delta",
    "ref_rmsk_summary",
    "nested_te_flag",
    "nested_te_summary",
    "processed_pseudogene",
    "notes",
)


@dataclass(frozen=True)
class StitchedElement:
    """One stitched HERV / LTR-retrotransposon element on an assembly contig."""

    contig: str
    start: int
    end: int
    strand: str
    element_class: str
    retroviral_class: str
    family: str
    subfamily: str
    ltr_names: Tuple[str, ...]
    int_names: Tuple[str, ...]
    has_internal: bool
    has_5p_ltr: bool
    has_3p_ltr: bool
    ltr_bp: int
    internal_bp: int
    nested_tes: Tuple[str, ...]
    nested_te_bp: int
    is_processed_pseudogene: bool
    processed_pseudogene_reason: str
    components: Tuple[RepeatRecord, ...] = field(default_factory=tuple)

    @property
    def length(self) -> int:
        return max(0, self.end - self.start)


@dataclass(frozen=True)
class LiftoverInterval:
    """Precomputed mapping from an assembly contig interval to reference coordinates."""

    contig: str
    asm_start: int
    asm_end: int
    ref_chrom: str
    ref_start: int
    ref_end: int
    strand: str = "+"


@dataclass(frozen=True)
class CandidateDiscovery:
    """Single per-haplotype discovery candidate projected onto reference coordinates."""

    haplotype_id: str
    discovery_mode: str
    ref_chrom: str
    ref_start: int
    ref_end: int
    ref_strand: str
    asm_contig: str
    asm_start: int
    asm_end: int
    asm_span: int
    span_delta: int
    element_class: str
    retroviral_class: str
    family: str
    subfamily: str
    ltr_names: Tuple[str, ...]
    int_names: Tuple[str, ...]
    has_internal: bool
    nested_tes: Tuple[str, ...] = field(default_factory=tuple)
    is_processed_pseudogene: bool = False
    notes: str = ""


@dataclass(frozen=True)
class ClusteredDiscovery:
    """Multi-haplotype clustered and classified discovery ready for audit and promotion."""

    cluster_id: str
    classification: str
    matched_catalog_id: str
    ref_build: str
    chrom: str
    start: int
    end: int
    strand: str
    element_class: str
    retroviral_class: str
    family: str
    subfamily: str
    ltr_rmsk_names: str
    int_rmsk_names: str
    ref_state: str
    locus_origin: str
    discovery_support_haps: int
    supporting_haplotypes: str
    discovery_modes: str
    median_asm_span: int
    max_asm_span: int
    median_span_delta: int
    max_span_delta: int
    ref_rmsk_summary: str
    nested_te_flag: str
    nested_te_summary: str
    processed_pseudogene: str
    notes: str

    def to_audit_row(self) -> Dict[str, object]:
        return {
            "cluster_id": self.cluster_id,
            "classification": self.classification,
            "matched_catalog_id": self.matched_catalog_id,
            "ref_build": self.ref_build,
            "chrom": self.chrom,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "element_class": self.element_class,
            "retroviral_class": self.retroviral_class,
            "family": self.family,
            "subfamily": self.subfamily,
            "ltr_rmsk_names": self.ltr_rmsk_names,
            "int_rmsk_names": self.int_rmsk_names,
            "ref_state": self.ref_state,
            "locus_origin": self.locus_origin,
            "discovery_support_haps": self.discovery_support_haps,
            "supporting_haplotypes": self.supporting_haplotypes,
            "discovery_modes": self.discovery_modes,
            "median_asm_span": self.median_asm_span,
            "max_asm_span": self.max_asm_span,
            "median_span_delta": self.median_span_delta,
            "max_span_delta": self.max_span_delta,
            "ref_rmsk_summary": self.ref_rmsk_summary,
            "nested_te_flag": self.nested_te_flag,
            "nested_te_summary": self.nested_te_summary,
            "processed_pseudogene": self.processed_pseudogene,
            "notes": self.notes,
        }

    def to_locus_record(self) -> LocusRecord:
        note_parts = [f"discovery_class={self.classification}"]
        if self.median_asm_span:
            note_parts.append(f"median_asm_span={self.median_asm_span}")
        if self.median_span_delta:
            note_parts.append(f"median_span_delta={self.median_span_delta:+d}")
        if self.processed_pseudogene == "true":
            note_parts.append("likely_L1_processed_pseudogene")
        if self.nested_te_summary:
            note_parts.append(f"nested_te={self.nested_te_summary}")
        if self.notes:
            note_parts.append(self.notes)
        rec = LocusRecord(
            locus_id=self.cluster_id,
            chrom=self.chrom,
            start=self.start,
            end=self.end,
            strand=self.strand,
            ref_build=self.ref_build,
            element_class=self.element_class,
            retroviral_class=self.retroviral_class,
            family=self.family,
            subfamily=self.subfamily,
            gene_symbol="",
            ltr_rmsk_names=self.ltr_rmsk_names,
            int_rmsk_names=self.int_rmsk_names,
            ref_state=self.ref_state,
            locus_origin=self.locus_origin,
            expected_domains="",
            segdup_flag="unknown",
            nested_te_flag=self.nested_te_flag,
            discovery_support_haps=self.discovery_support_haps,
            notes=";".join(note_parts),
        )
        rec.validate()
        return rec


def _merged_bp(intervals: Sequence[Tuple[int, int]], clamp_lo: Optional[int] = None, clamp_hi: Optional[int] = None) -> int:
    clipped: List[Tuple[int, int]] = []
    for s, e in intervals:
        if clamp_lo is not None:
            s = max(clamp_lo, s)
        if clamp_hi is not None:
            e = min(clamp_hi, e)
        if e > s:
            clipped.append((s, e))
    if not clipped:
        return 0
    clipped.sort()
    total = 0
    cur_s, cur_e = clipped[0]
    for s, e in clipped[1:]:
        if s <= cur_e:
            if e > cur_e:
                cur_e = e
        else:
            total += cur_e - cur_s
            cur_s, cur_e = s, e
    total += cur_e - cur_s
    return total


def _flip_strand(strand: str, paf_strand: str) -> str:
    if strand not in {"+", "-"}:
        return "."
    if paf_strand == "-":
        return "-" if strand == "+" else "+"
    return strand


_GENERIC_FAMILIES = frozenset({
    "ERV1",
    "ERVK",
    "ERVL",
    "ERVL-MALR",
    "HERV-CLASSI",
    "LTR_RETROELEMENT",
    "LTR",
    "UNKNOWN",
})


def _compatible_for_stitch(a: RepeatRecord, b: RepeatRecord) -> bool:
    if a.strand != "." and b.strand != "." and a.strand != b.strand:
        return False
    cls_a = classify_element_class(a)
    cls_b = classify_element_class(b)
    if not cls_a or cls_a != cls_b:
        return False
    if a.rmsk_id and b.rmsk_id and a.rmsk_id == b.rmsk_id:
        return True
    fam_a, _sub_a, _ = infer_family_subfamily(a.rep_name, a.rep_family)
    fam_b, _sub_b, _ = infer_family_subfamily(b.rep_name, b.rep_family)
    if fam_a.upper() == fam_b.upper():
        return True
    rfam_a = a.rep_family.rstrip("?").upper()
    rfam_b = b.rep_family.rstrip("?").upper()
    if rfam_a and rfam_a == rfam_b and (
        fam_a.upper() in _GENERIC_FAMILIES or fam_b.upper() in _GENERIC_FAMILIES
    ):
        return True
    return False


def _cluster_is_closed_provirus(recs: Sequence[RepeatRecord], min_flanking_ltr_bp: int = 150) -> bool:
    ltrs = [r for r in recs if is_ltr_component(r) and r.length >= min_flanking_ltr_bp]
    ints = [r for r in recs if is_erv_internal(r)]
    if not ints or len(ltrs) < 2:
        return False
    int_lo = min(r.start for r in ints)
    int_hi = max(r.end for r in ints)
    has_left = any(r.start < int_lo for r in ltrs)
    has_right = any(r.end > int_hi for r in ltrs)
    return has_left and has_right


def _finalize_stitched_cluster(
    contig: str,
    recs: List[RepeatRecord],
    asm_repeat_index: RepeatIndex,
    min_flanking_ltr_bp: int = 150,
) -> StitchedElement:
    c_start = min(r.start for r in recs)
    c_end = max(r.end for r in recs)

    strand_votes = Counter(r.strand for r in recs if r.strand in {"+", "-"})
    strand = strand_votes.most_common(1)[0][0] if strand_votes else "."

    ltr_recs = [r for r in recs if is_ltr_component(r)]
    int_recs = [r for r in recs if is_erv_internal(r)]
    has_internal = bool(int_recs)

    ltr_names = tuple(sorted({r.rep_name for r in ltr_recs}))
    int_names = tuple(sorted({r.rep_name for r in int_recs}))
    ltr_bp = _merged_bp([(r.start, r.end) for r in ltr_recs])
    internal_bp = _merged_bp([(r.start, r.end) for r in int_recs])

    # Representative taxonomy from internal records (preferred) or longest record.
    rep_pool = int_recs if int_recs else recs
    primary_rec = max(rep_pool, key=lambda r: r.length)
    element_class = classify_element_class(primary_rec) or ELEMENT_CLASS_HERV
    family, subfamily, retroviral_class = infer_family_subfamily(
        primary_rec.rep_name, primary_rec.rep_family
    )

    has_5p_ltr = False
    has_3p_ltr = False
    if int_recs:
        int_min = min(r.start for r in int_recs)
        int_max = max(r.end for r in int_recs)
        left_ltr = any(r.start < int_min and r.length >= min_flanking_ltr_bp for r in ltr_recs)
        right_ltr = any(r.end > int_max and r.length >= min_flanking_ltr_bp for r in ltr_recs)
        if strand == "-":
            has_5p_ltr, has_3p_ltr = right_ltr, left_ltr
        else:
            has_5p_ltr, has_3p_ltr = left_ltr, right_ltr

    # Nested mobile elements strictly inside the stitched span.
    nested_recs = asm_repeat_index.overlaps(
        contig, c_start, c_end, predicate=is_nested_mobile_element
    )
    nested_summary: List[str] = []
    seen_nested: Set[str] = set()
    for nr in nested_recs:
        te_cls = classify_nested_te(nr) or "TE"
        tag = f"{te_cls}:{nr.rep_name}({nr.length}bp)"
        if tag not in seen_nested:
            seen_nested.add(tag)
            nested_summary.append(tag)
    nested_te_bp = _merged_bp([(r.start, r.end) for r in nested_recs], c_start, c_end)

    # Flag likely LINE-1-processed HERV-W pseudogenes (HERV17-int without flanking LTR17s).
    is_pseudogene = False
    pseudogene_reason = ""
    if any(is_hervw_internal(r) for r in int_recs):
        if not has_5p_ltr and not has_3p_ltr and ltr_bp < min_flanking_ltr_bp:
            is_pseudogene = True
            pseudogene_reason = "HERVW_internal_without_flanking_LTRs"
            flank_recs = asm_repeat_index.overlaps(contig, max(0, c_start - 150), c_end + 150)
            if any(_POLYA_RE.match(fr.rep_name.strip()) for fr in flank_recs):
                pseudogene_reason += ";polyA_tail_detected"

    return StitchedElement(
        contig=contig,
        start=c_start,
        end=c_end,
        strand=strand,
        element_class=element_class,
        retroviral_class=retroviral_class,
        family=family,
        subfamily=subfamily,
        ltr_names=ltr_names,
        int_names=int_names,
        has_internal=has_internal,
        has_5p_ltr=has_5p_ltr,
        has_3p_ltr=has_3p_ltr,
        ltr_bp=ltr_bp,
        internal_bp=internal_bp,
        nested_tes=tuple(nested_summary),
        nested_te_bp=nested_te_bp,
        is_processed_pseudogene=is_pseudogene,
        processed_pseudogene_reason=pseudogene_reason,
        components=tuple(recs),
    )


def stitch_assembly_elements(
    asm_repeat_index: RepeatIndex,
    *,
    direct_merge_gap: int = 1000,
    max_nested_gap: int = 10000,
    min_nested_gap_frac: float = 0.5,
    min_component_bp: int = 100,
    min_flanking_ltr_bp: int = 150,
) -> Dict[str, List[StitchedElement]]:
    """Stitch adjacent LTR + internal + LTR hits per contig, tolerating nested TE gaps."""
    stitched_by_contig: Dict[str, List[StitchedElement]] = {}

    for contig in asm_repeat_index.chroms:
        erv_recs = [
            r
            for r in asm_repeat_index.chrom_records(contig)
            if is_erv_or_ltr_retroelement(r) and r.length >= min_component_bp
        ]
        if not erv_recs:
            continue

        # Maintain active open clusters (usually 1-2 per contig region) so an
        # inverted nested fragment doesn't break an enclosing provirus.
        active: List[List[RepeatRecord]] = []
        finished: List[List[RepeatRecord]] = []

        for rec in erv_recs:
            # Flush clusters that are too far behind rec.start to ever merge.
            still_active: List[List[RepeatRecord]] = []
            for cluster in active:
                c_end = max(r.end for r in cluster)
                if rec.start - c_end > max_nested_gap:
                    finished.append(cluster)
                else:
                    still_active.append(cluster)
            active = still_active

            merged_into: Optional[List[RepeatRecord]] = None
            best_gap: Optional[int] = None

            for cluster in active:
                last = cluster[-1]
                if not _compatible_for_stitch(last, rec):
                    continue
                c_end = max(r.end for r in cluster)
                gap = rec.start - c_end
                if gap > max_nested_gap:
                    continue
                if (
                    gap > direct_merge_gap
                    and is_ltr_component(rec)
                    and _cluster_is_closed_provirus(cluster, min_flanking_ltr_bp=min_flanking_ltr_bp)
                ):
                    continue

                can_merge = False
                if gap <= direct_merge_gap:
                    can_merge = True
                else:
                    nested_hits = asm_repeat_index.overlaps(
                        contig, c_end, rec.start, predicate=is_nested_mobile_element
                    )
                    nested_bp = _merged_bp([(h.start, h.end) for h in nested_hits], c_end, rec.start)
                    residual = gap - nested_bp
                    if nested_bp > 0 and (
                        residual <= direct_merge_gap
                        or (nested_bp / float(gap)) >= min_nested_gap_frac
                    ):
                        can_merge = True

                if can_merge and (best_gap is None or gap < best_gap):
                    best_gap = gap
                    merged_into = cluster

            if merged_into is not None:
                merged_into.append(rec)
            else:
                active.append([rec])

        finished.extend(active)
        elems = [
            _finalize_stitched_cluster(
                contig, cluster, asm_repeat_index, min_flanking_ltr_bp=min_flanking_ltr_bp
            )
            for cluster in finished
        ]
        elems.sort(key=lambda e: (e.start, e.end))
        stitched_by_contig[contig] = elems

    return stitched_by_contig


def load_liftover_intervals(path: Path | str) -> Dict[str, List[LiftoverInterval]]:
    """Load precomputed assembly-to-reference liftover intervals from TSV."""
    by_contig: Dict[str, List[LiftoverInterval]] = defaultdict(list)
    for row in read_tsv(path):
        iv = LiftoverInterval(
            contig=row["contig"],
            asm_start=int(row["asm_start"]),
            asm_end=int(row["asm_end"]),
            ref_chrom=row.get("ref_chrom") or row["chrom"],
            ref_start=int(row.get("ref_start") or row["start"]),
            ref_end=int(row.get("ref_end") or row["end"]),
            strand=normalize_strand(row.get("strand", "+")),
        )
        by_contig[iv.contig].append(iv)
    for contig in by_contig:
        by_contig[contig].sort(key=lambda iv: (iv.asm_start, iv.asm_end))
    return dict(by_contig)


def _project_query_coord_with_cigar(hit: PafHit, q_target: int) -> int:
    """Project an assembly query coordinate onto the reference target coordinate."""
    q_clamped = max(hit.qs, min(hit.qe, q_target))
    if hit.cigar:
        t = hit.ts
        if hit.strand == "+":
            q = hit.qs
            for length_s, op in _CIGAR_TOKEN_RE.findall(hit.cigar):
                length = int(length_s)
                if op in {"M", "=", "X"}:
                    if q <= q_clamped <= q + length:
                        return t + (q_clamped - q)
                    q += length
                    t += length
                elif op == "I":
                    if q <= q_clamped <= q + length:
                        return t
                    q += length
                elif op in {"D", "N"}:
                    t += length
            return t
        else:
            # On '-' strand, PAF CIGAR walks target forward (ts -> te) and query backward (qe -> qs).
            q = hit.qe
            for length_s, op in _CIGAR_TOKEN_RE.findall(hit.cigar):
                length = int(length_s)
                if op in {"M", "=", "X"}:
                    if q - length <= q_clamped <= q:
                        return t + (q - q_clamped)
                    q -= length
                    t += length
                elif op == "I":
                    if q - length <= q_clamped <= q:
                        return t
                    q -= length
                elif op in {"D", "N"}:
                    t += length
            return t

    q_span = max(1, hit.qe - hit.qs)
    frac = (q_clamped - hit.qs) / float(q_span)
    t_span = hit.te - hit.ts
    if hit.strand == "+":
        return int(round(hit.ts + frac * t_span))
    return int(round(hit.te - frac * t_span))


def project_asm_interval_to_ref(
    contig: str,
    asm_start: int,
    asm_end: int,
    *,
    paf_by_contig: Optional[Dict[str, List[PafHit]]] = None,
    liftover_by_contig: Optional[Dict[str, List[LiftoverInterval]]] = None,
    min_mapq: int = 10,
    max_ref_bridge_gap: int = 20000,
) -> Optional[Tuple[str, int, int, str]]:
    """Project an assembly interval ``[asm_start, asm_end)`` to ``(ref_chrom, ref_start, ref_end, align_strand)``."""
    if liftover_by_contig:
        ivs = liftover_by_contig.get(contig, [])
        overlapping = [
            iv for iv in ivs if min(iv.asm_end, asm_end) > max(iv.asm_start, asm_start)
        ]
        if overlapping:
            best_iv = max(
                overlapping,
                key=lambda iv: min(iv.asm_end, asm_end) - max(iv.asm_start, asm_start),
            )
            return (best_iv.ref_chrom, best_iv.ref_start, best_iv.ref_end, best_iv.strand)

    if not paf_by_contig:
        return None
    hits = [h for h in paf_by_contig.get(contig, []) if h.mapq >= min_mapq]
    if not hits:
        return None

    # 1. Single alignment spanning the entire element (including any internal CIGAR 'I').
    enclosing = [h for h in hits if h.qs <= asm_start and asm_end <= h.qe]
    if enclosing:
        enclosing.sort(key=lambda h: (not h.is_secondary, h.mapq, h.blen), reverse=True)
        best = enclosing[0]
        t1 = _project_query_coord_with_cigar(best, asm_start)
        t2 = _project_query_coord_with_cigar(best, asm_end)
        return (best.ctg, min(t1, t2), max(t1, t2), best.strand)

    # 2. Split-alignment flanking pair bridging a large insertion.
    left_hits = [h for h in hits if h.qe <= asm_start + 500 and h.qs < asm_start]
    right_hits = [h for h in hits if h.qs >= asm_end - 500 and h.qe > asm_end]
    best_bridge: Optional[Tuple[int, str, int, int, str]] = None
    for hl in left_hits:
        for hr in right_hits:
            if hl.ctg != hr.ctg or hl.strand != hr.strand:
                continue
            if hl.strand == "+":
                t_lo, t_hi = min(hl.te, hr.ts), max(hl.te, hr.ts)
            else:
                t_lo, t_hi = min(hr.te, hl.ts), max(hr.te, hl.ts)
            bridge_gap = t_hi - t_lo
            if bridge_gap > max_ref_bridge_gap:
                continue
            q_dist = max(0, asm_start - hl.qe) + max(0, hr.qs - asm_end)
            score = q_dist + bridge_gap
            if best_bridge is None or score < best_bridge[0]:
                best_bridge = (score, hl.ctg, t_lo, t_hi, hl.strand)
    if best_bridge is not None:
        return (best_bridge[1], best_bridge[2], best_bridge[3], best_bridge[4])

    # 3. Partial single-alignment overlap fallback (>= 30% overlap).
    partial = [
        h for h in hits if min(h.qe, asm_end) - max(h.qs, asm_start) >= 0.3 * max(1, asm_end - asm_start)
    ]
    if partial:
        partial.sort(
            key=lambda h: (
                not h.is_secondary,
                min(h.qe, asm_end) - max(h.qs, asm_start),
                h.mapq,
            ),
            reverse=True,
        )
        best = partial[0]
        t1 = _project_query_coord_with_cigar(best, max(best.qs, asm_start))
        t2 = _project_query_coord_with_cigar(best, min(best.qe, asm_end))
        return (best.ctg, min(t1, t2), max(t1, t2), best.strand)

    return None


def discover_via_rmsk_crosscheck(
    haplotype_id: str,
    asm_repeat_index: RepeatIndex,
    *,
    paf_by_contig: Optional[Dict[str, List[PafHit]]] = None,
    liftover_by_contig: Optional[Dict[str, List[LiftoverInterval]]] = None,
    direct_merge_gap: int = 1000,
    max_nested_gap: int = 10000,
    solo_ltr_max_bp: int = 1500,
    min_mapq: int = 10,
    include_nonref_solo_ltrs: bool = True,
    stitched_by_contig: Optional[Dict[str, List[StitchedElement]]] = None,
) -> List[CandidateDiscovery]:
    """Mode (a): stitch assembly RepeatMasker elements and project candidates onto reference."""
    if stitched_by_contig is None:
        stitched_by_contig = stitch_assembly_elements(
            asm_repeat_index,
            direct_merge_gap=direct_merge_gap,
            max_nested_gap=max_nested_gap,
        )

    candidates: List[CandidateDiscovery] = []
    for contig, elems in stitched_by_contig.items():
        for elem in elems:
            is_substantial = elem.has_internal or elem.length >= solo_ltr_max_bp
            if not is_substantial and not include_nonref_solo_ltrs:
                continue

            proj = project_asm_interval_to_ref(
                contig,
                elem.start,
                elem.end,
                paf_by_contig=paf_by_contig,
                liftover_by_contig=liftover_by_contig,
                min_mapq=min_mapq,
            )
            if proj is None:
                continue
            ref_chrom, ref_start, ref_end, align_strand = proj
            ref_span = max(0, ref_end - ref_start)
            span_delta = elem.length - ref_span

            # Skip unexpanded reference solo-LTRs unless they show a non-reference insertion signature.
            if not is_substantial and ref_span >= int(0.5 * elem.length):
                continue

            ref_strand = _flip_strand(elem.strand, align_strand)
            notes = elem.processed_pseudogene_reason if elem.is_processed_pseudogene else ""
            candidates.append(
                CandidateDiscovery(
                    haplotype_id=haplotype_id,
                    discovery_mode="rmsk_crosscheck",
                    ref_chrom=ref_chrom,
                    ref_start=ref_start,
                    ref_end=ref_end,
                    ref_strand=ref_strand,
                    asm_contig=contig,
                    asm_start=elem.start,
                    asm_end=elem.end,
                    asm_span=elem.length,
                    span_delta=span_delta,
                    element_class=elem.element_class,
                    retroviral_class=elem.retroviral_class,
                    family=elem.family,
                    subfamily=elem.subfamily,
                    ltr_names=elem.ltr_names,
                    int_names=elem.int_names,
                    has_internal=elem.has_internal,
                    nested_tes=elem.nested_tes,
                    is_processed_pseudogene=elem.is_processed_pseudogene,
                    notes=notes,
                )
            )
    return candidates


def scan_paf_cigar_insertions(
    haplotype_id: str,
    paf_hits: Iterable[PafHit],
    asm_repeat_index: RepeatIndex,
    *,
    min_ins_bp: int = 1000,
    min_mapq: int = 20,
    min_erv_bp: int = 300,
    include_secondary: bool = False,
    stitched_by_contig: Optional[Dict[str, List[StitchedElement]]] = None,
    direct_merge_gap: int = 1000,
    max_nested_gap: int = 10000,
) -> List[CandidateDiscovery]:
    """Mode (b.1): scan assembly-to-reference PAF ``cg:Z:`` CIGAR strings for ERV/LTR insertions."""
    if stitched_by_contig is None:
        stitched_by_contig = stitch_assembly_elements(
            asm_repeat_index,
            direct_merge_gap=direct_merge_gap,
            max_nested_gap=max_nested_gap,
        )

    candidates: List[CandidateDiscovery] = []
    for hit in paf_hits:
        if hit.mapq < min_mapq:
            continue
        if hit.is_secondary and not include_secondary:
            continue
        if not hit.cigar:
            continue

        contig = hit.qname
        ref_chrom = hit.ctg
        t = hit.ts
        q = hit.qs if hit.strand == "+" else hit.qe

        for length_s, op in _CIGAR_TOKEN_RE.findall(hit.cigar):
            length = int(length_s)
            if op in {"M", "=", "X"}:
                t += length
                q = (q + length) if hit.strand == "+" else (q - length)
            elif op in {"D", "N"}:
                t += length
            elif op == "I":
                ins_asm_s = q if hit.strand == "+" else (q - length)
                ins_asm_e = (q + length) if hit.strand == "+" else q
                q = (q + length) if hit.strand == "+" else (q - length)

                if length < min_ins_bp:
                    continue

                # Match overlapping stitched assembly element (expanding +-250bp to catch flanking LTRs).
                stitched_hits = [
                    e
                    for e in stitched_by_contig.get(contig, [])
                    if min(e.end, ins_asm_e + 250) > max(e.start, ins_asm_s - 250)
                ]
                if stitched_hits:
                    best_elem = max(
                        stitched_hits,
                        key=lambda e: (
                            e.has_internal,
                            min(e.end, ins_asm_e) - max(e.start, ins_asm_s),
                            e.length,
                        ),
                    )
                    ov_erv_bp = _merged_bp(
                        [(c.start, c.end) for c in best_elem.components],
                        ins_asm_s,
                        ins_asm_e,
                    )
                    if ov_erv_bp < min_erv_bp:
                        continue
                    candidates.append(
                        CandidateDiscovery(
                            haplotype_id=haplotype_id,
                            discovery_mode="paf_cigar_ins",
                            ref_chrom=ref_chrom,
                            ref_start=t,
                            ref_end=t,
                            ref_strand=_flip_strand(best_elem.strand, hit.strand),
                            asm_contig=contig,
                            asm_start=ins_asm_s,
                            asm_end=ins_asm_e,
                            asm_span=max(length, best_elem.length),
                            span_delta=length,
                            element_class=best_elem.element_class,
                            retroviral_class=best_elem.retroviral_class,
                            family=best_elem.family,
                            subfamily=best_elem.subfamily,
                            ltr_names=best_elem.ltr_names,
                            int_names=best_elem.int_names,
                            has_internal=best_elem.has_internal,
                            nested_tes=best_elem.nested_tes,
                            is_processed_pseudogene=best_elem.is_processed_pseudogene,
                            notes=f"cigar_ins={length}bp"
                            + (
                                f";{best_elem.processed_pseudogene_reason}"
                                if best_elem.processed_pseudogene_reason
                                else ""
                            ),
                        )
                    )
                else:
                    raw_erv = asm_repeat_index.overlaps(
                        contig, ins_asm_s, ins_asm_e, predicate=is_erv_or_ltr_retroelement
                    )
                    erv_bp = _merged_bp([(r.start, r.end) for r in raw_erv], ins_asm_s, ins_asm_e)
                    if erv_bp < min_erv_bp:
                        continue
                    primary = max(raw_erv, key=lambda r: r.length)
                    eclass = classify_element_class(primary) or ELEMENT_CLASS_HERV
                    fam, subfam, rclass = infer_family_subfamily(primary.rep_name, primary.rep_family)
                    ltrs = tuple(sorted({r.rep_name for r in raw_erv if is_ltr_component(r)}))
                    ints = tuple(sorted({r.rep_name for r in raw_erv if is_erv_internal(r)}))
                    nested = asm_repeat_index.overlaps(
                        contig, ins_asm_s, ins_asm_e, predicate=is_nested_mobile_element
                    )
                    nested_tags = tuple(
                        sorted({f"{classify_nested_te(r)}:{r.rep_name}({r.length}bp)" for r in nested})
                    )
                    candidates.append(
                        CandidateDiscovery(
                            haplotype_id=haplotype_id,
                            discovery_mode="paf_cigar_ins",
                            ref_chrom=ref_chrom,
                            ref_start=t,
                            ref_end=t,
                            ref_strand=_flip_strand(primary.strand, hit.strand),
                            asm_contig=contig,
                            asm_start=ins_asm_s,
                            asm_end=ins_asm_e,
                            asm_span=length,
                            span_delta=length,
                            element_class=eclass,
                            retroviral_class=rclass,
                            family=fam,
                            subfamily=subfam,
                            ltr_names=ltrs,
                            int_names=ints,
                            has_internal=bool(ints),
                            nested_tes=nested_tags,
                            is_processed_pseudogene=False,
                            notes=f"cigar_ins={length}bp",
                        )
                    )

    return candidates


def _parse_vcf_info(info_str: str) -> Dict[str, str]:
    info: Dict[str, str] = {}
    if not info_str or info_str == ".":
        return info
    for tok in info_str.split(";"):
        if "=" in tok:
            k, v = tok.split("=", 1)
            info[k] = v
        elif tok:
            info[tok] = "true"
    return info


def scan_vcf_insertions(
    vcf_path: Path | str,
    *,
    default_haplotype_id: str = "vcf_cohort",
    asm_repeat_index: Optional[RepeatIndex] = None,
    min_ins_bp: int = 1000,
    min_erv_bp: int = 300,
) -> List[CandidateDiscovery]:
    """Mode (b.2): scan SV VCF insertion records (>= ``min_ins_bp``) for ERV/LTR insertions."""
    candidates: List[CandidateDiscovery] = []
    sample_names: List[str] = []

    with open_text_maybe_gzip(vcf_path) as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                hdr = line.split("\t")
                if len(hdr) > 9:
                    sample_names = hdr[9:]
                continue

            cols = line.split("\t")
            if len(cols) < 8:
                continue
            chrom = cols[0]
            pos_0 = max(0, int(cols[1]) - 1)
            ref_allele = cols[3]
            alt_field = cols[4]
            info = _parse_vcf_info(cols[7])

            alts = alt_field.split(",")
            ins_len = 0
            alt_tag_hint = ""
            for alt in alts:
                if alt.startswith("<") and alt.endswith(">"):
                    if "INS" in alt.upper():
                        svlen_raw = info.get("SVLEN", "0").split(",")[0]
                        try:
                            ins_len = max(ins_len, abs(int(svlen_raw)))
                        except ValueError:
                            pass
                        alt_tag_hint = alt.strip("<>")
                else:
                    delta = len(alt) - len(ref_allele)
                    if delta > ins_len:
                        ins_len = delta

            if ins_len < min_ins_bp and info.get("SVTYPE", "").upper().startswith("INS"):
                try:
                    ins_len = max(ins_len, abs(int(info.get("SVLEN", "0").split(",")[0])))
                except ValueError:
                    pass
            if ins_len < min_ins_bp:
                continue

            # Resolve ERV/LTR repeat annotation from assembly RepeatIndex or VCF INFO tags.
            asm_contig = info.get("ASM_CONTIG", "")
            asm_start = int(info["ASM_START"]) if info.get("ASM_START", "").isdigit() else 0
            asm_end = int(info["ASM_END"]) if info.get("ASM_END", "").isdigit() else 0

            matched_recs: List[RepeatRecord] = []
            if asm_repeat_index is not None and asm_contig and asm_end > asm_start:
                matched_recs = asm_repeat_index.overlaps(
                    asm_contig, asm_start, asm_end, predicate=is_erv_or_ltr_retroelement
                )
                if _merged_bp([(r.start, r.end) for r in matched_recs], asm_start, asm_end) < min_erv_bp:
                    matched_recs = []

            if matched_recs:
                primary = max(matched_recs, key=lambda r: r.length)
                eclass = classify_element_class(primary) or ELEMENT_CLASS_HERV
                fam, subfam, rclass = infer_family_subfamily(primary.rep_name, primary.rep_family)
                ltrs = tuple(sorted({r.rep_name for r in matched_recs if is_ltr_component(r)}))
                ints = tuple(sorted({r.rep_name for r in matched_recs if is_erv_internal(r)}))
                has_internal = bool(ints)
                strand = primary.strand
            else:
                # Inspect VCF INFO tags (MEINFO, REPEAT_NAME, RMSK, REPEAT).
                raw_names: List[str] = []
                for key in ("REPEAT_NAME", "RMSK", "REPEAT", "MEINFO"):
                    if key in info:
                        raw_names.extend(
                            tok.strip()
                            for tok in re.split(r"[,;:|]", info[key])
                            if tok.strip()
                        )
                if not raw_names and alt_tag_hint.startswith("INS:ME:"):
                    raw_names.append(alt_tag_hint.split("INS:ME:", 1)[1])
                if not raw_names:
                    continue

                rep_class_hint = info.get("REPEAT_CLASS", "")
                rep_fam_hint = info.get("REPEAT_FAMILY", "")
                synth_recs: List[RepeatRecord] = []
                for rname in raw_names:
                    rc = rep_class_hint
                    rf = rep_fam_hint
                    if not rc:
                        rc, rf = infer_class_family_from_name(rname)
                    rec = RepeatRecord(
                        chrom=chrom,
                        start=pos_0,
                        end=pos_0 + ins_len,
                        strand=normalize_strand(info.get("STRAND", ".")),
                        rep_name=rname,
                        rep_class=rc,
                        rep_family=rf,
                    )
                    if is_erv_or_ltr_retroelement(rec):
                        synth_recs.append(rec)
                if not synth_recs:
                    continue
                primary = synth_recs[0]
                eclass = classify_element_class(primary) or ELEMENT_CLASS_HERV
                fam, subfam, rclass = infer_family_subfamily(primary.rep_name, primary.rep_family)
                ltrs = tuple(sorted({r.rep_name for r in synth_recs if is_ltr_component(r)}))
                ints = tuple(sorted({r.rep_name for r in synth_recs if is_erv_internal(r)}))
                has_internal = bool(ints)
                strand = primary.strand

            # Determine carrying haplotypes from sample GT columns if present.
            carrying_haps: List[str] = []
            if len(cols) > 9 and sample_names:
                fmt_keys = cols[8].split(":")
                gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else 0
                for s_name, s_val in zip(sample_names, cols[9:]):
                    parts = s_val.split(":")
                    gt = parts[gt_idx] if gt_idx < len(parts) else "."
                    alleles = re.split(r"[|/]", gt)
                    for hap_i, al in enumerate(alleles, 1):
                        if al.isdigit() and int(al) > 0:
                            carrying_haps.append(f"{s_name}#{hap_i}")
            if not carrying_haps:
                carrying_haps = [default_haplotype_id]

            for hap_id in carrying_haps:
                candidates.append(
                    CandidateDiscovery(
                        haplotype_id=hap_id,
                        discovery_mode="vcf_ins",
                        ref_chrom=chrom,
                        ref_start=pos_0,
                        ref_end=pos_0,
                        ref_strand=strand,
                        asm_contig=asm_contig,
                        asm_start=asm_start,
                        asm_end=asm_end,
                        asm_span=ins_len,
                        span_delta=ins_len,
                        element_class=eclass,
                        retroviral_class=rclass,
                        family=fam,
                        subfamily=subfam,
                        ltr_names=ltrs,
                        int_names=ints,
                        has_internal=has_internal,
                        nested_tes=(),
                        is_processed_pseudogene=False,
                        notes=f"vcf_ins={ins_len}bp",
                    )
                )

    return candidates


def _find_catalog_match(
    chrom: str,
    start: int,
    end: int,
    catalog_by_chrom: Dict[str, List[LocusRecord]],
    *,
    element_class: Optional[str] = None,
    slop: int = 500,
) -> Optional[LocusRecord]:
    q_s = max(0, start - slop)
    q_e = end + slop
    best: Optional[LocusRecord] = None
    best_ov = -1
    for rec in catalog_by_chrom.get(chrom, []):
        if element_class is not None and rec.element_class != element_class:
            continue
        if rec.end >= q_s and rec.start <= q_e:
            ov = min(rec.end, q_e) - max(rec.start, q_s)
            if ov > best_ov:
                best_ov = ov
                best = rec
    return best


def _sanitize_cluster_id(family: str, chrom: str, start: int, end: int) -> str:
    fam_clean = _SAFE_ID_RE.sub("_", family or "LTR").strip("_") or "LTR"
    chrom_clean = _SAFE_ID_RE.sub("_", chrom).strip("_")
    return f"DISCOV_{fam_clean}_{chrom_clean}_{start}_{end}"


def cluster_and_classify_discoveries(
    candidates: Sequence[CandidateDiscovery],
    ref_repeat_index: RepeatIndex,
    *,
    catalog: Sequence[LocusRecord] = (),
    ref_build: str = "GRCh38",
    cluster_slop: int = 500,
    catalog_slop: int = 500,
    ref_slop: int = 500,
    solo_ltr_max_bp: int = 2000,
) -> List[ClusteredDiscovery]:
    """Cluster per-haplotype candidates on reference coordinates and classify each locus."""
    catalog_by_chrom: Dict[str, List[LocusRecord]] = defaultdict(list)
    for rec in catalog:
        catalog_by_chrom[rec.chrom].append(rec)

    # Group candidates by (ref_chrom, element_class) and single-linkage cluster within cluster_slop.
    grouped: Dict[Tuple[str, str], List[CandidateDiscovery]] = defaultdict(list)
    for cand in candidates:
        grouped[(cand.ref_chrom, cand.element_class)].append(cand)

    clusters_raw: List[List[CandidateDiscovery]] = []
    for (_chrom, _eclass), items in sorted(grouped.items()):
        items.sort(key=lambda c: (c.ref_start, c.ref_end))
        cur: List[CandidateDiscovery] = []
        cur_end = -1
        for item in items:
            if not cur:
                cur = [item]
                cur_end = item.ref_end
            elif item.ref_start <= cur_end + cluster_slop:
                cur.append(item)
                if item.ref_end > cur_end:
                    cur_end = item.ref_end
            else:
                clusters_raw.append(cur)
                cur = [item]
                cur_end = item.ref_end
        if cur:
            clusters_raw.append(cur)

    results: List[ClusteredDiscovery] = []
    used_ids: Set[str] = set()

    for cluster in clusters_raw:
        chrom = cluster[0].ref_chrom
        eclass = cluster[0].element_class
        raw_start = int(statistics.median([c.ref_start for c in cluster]))
        raw_end = int(statistics.median([c.ref_end for c in cluster]))
        if raw_end < raw_start:
            raw_end = raw_start

        support_haps = sorted({c.haplotype_id for c in cluster})
        modes = sorted({c.discovery_mode for c in cluster})

        strand_votes = Counter(c.ref_strand for c in cluster if c.ref_strand in {"+", "-"})
        strand = strand_votes.most_common(1)[0][0] if strand_votes else "."

        fam_votes = Counter((c.family, c.subfamily, c.retroviral_class) for c in cluster)
        family, subfamily, retroviral_class = fam_votes.most_common(1)[0][0]

        ltr_names = sorted({n for c in cluster for n in c.ltr_names if n})
        int_names = sorted({n for c in cluster for n in c.int_names if n})
        nested_tes = sorted({t for c in cluster for t in c.nested_tes if t})
        has_internal = any(c.has_internal for c in cluster)

        asm_spans = [c.asm_span for c in cluster]
        span_deltas = [c.span_delta for c in cluster]
        median_asm_span = int(statistics.median(asm_spans))
        max_asm_span = max(asm_spans)
        median_span_delta = int(statistics.median(span_deltas))
        max_span_delta = max(span_deltas)

        # Processed pseudogene if flagged in majority of candidates and none has canonical LTRs.
        pseudo_votes = sum(1 for c in cluster if c.is_processed_pseudogene)
        is_pseudogene = pseudo_votes > 0 and pseudo_votes >= (len(cluster) / 2.0) and not ltr_names

        # Step 1: Check seed catalog overlap (restricted to same taxonomic element_class so
        # a polymorphic HERV insertion next to a reference LINE-1 is never shadowed by it).
        cat_match = _find_catalog_match(
            chrom, raw_start, raw_end, catalog_by_chrom, element_class=eclass, slop=catalog_slop
        )

        # Step 2: Check reference RepeatMasker track.
        is_ltr_retro = eclass in {ELEMENT_CLASS_HERV, ELEMENT_CLASS_METAVIRIDAE}
        if is_ltr_retro:
            ref_hits = ref_repeat_index.overlaps(
                chrom,
                max(0, raw_start - ref_slop),
                raw_end + ref_slop,
                predicate=is_erv_or_ltr_retroelement,
            )
            same_class_ref = [h for h in ref_hits if classify_element_class(h) == eclass]
            eff_ref_hits = same_class_ref if same_class_ref else ref_hits
        else:
            # For NonLTR_Retrotransposon_LINE1 / Other_Retrotransposon, only consider
            # overlapping reference hits of the same class (never conflate a non-ref L1
            # landing next to an ancient LTR with a solo-LTR expansion).
            all_ref_hits = ref_repeat_index.overlaps(
                chrom,
                max(0, raw_start - ref_slop),
                raw_end + ref_slop,
            )
            eff_ref_hits = [
                h for h in all_ref_hits
                if (eclass == ELEMENT_CLASS_LINE1 and (h.rep_class.upper().startswith("LINE") or h.rep_name.upper().startswith("L1")))
                or (eclass == ELEMENT_CLASS_OTHER_RETRO and h.rep_class.upper().startswith("LINE"))
            ]
        ref_has_internal = any(is_erv_internal(h) for h in eff_ref_hits) if is_ltr_retro else False
        ref_erv_bp = _merged_bp([(h.start, h.end) for h in eff_ref_hits])
        ref_rmsk_summary = ";".join(
            sorted({f"{h.rep_name}({h.length}bp)" for h in eff_ref_hits})
        )

        # Snap reference coordinates when anchored on an existing reference element.
        out_start, out_end = raw_start, raw_end
        notes_list: List[str] = []

        if cat_match is not None:
            classification = DISCOVERY_ALREADY_IN_CATALOG
            matched_catalog_id = cat_match.locus_id
            ref_state = cat_match.ref_state
            locus_origin = cat_match.locus_origin
            out_start, out_end = cat_match.start, cat_match.end
        elif not is_ltr_retro:
            # Large (>=1 kb) non-LTR insertion absent from seed catalog is a polymorphic
            # non-reference retrotransposon insertion (even if inserted into an older L1).
            classification = DISCOVERY_NONREF_INSERTION
            matched_catalog_id = ""
            ref_state = "empty_site"
            locus_origin = ORIGIN_NONREF_INSERTION
        elif not eff_ref_hits:
            classification = DISCOVERY_NONREF_INSERTION
            matched_catalog_id = ""
            ref_state = "empty_site"
            locus_origin = ORIGIN_NONREF_INSERTION
            if is_pseudogene:
                notes_list.append("nonref_processed_pseudogene_candidate")
        elif (
            not ref_has_internal
            and ref_erv_bp < solo_ltr_max_bp
            and (has_internal or max_span_delta >= solo_ltr_max_bp or max_asm_span >= solo_ltr_max_bp)
        ):
            classification = DISCOVERY_SOLO_LTR_HIDING_PROVIRUS
            matched_catalog_id = ""
            ref_state = "solo_ltr"
            locus_origin = ORIGIN_SOLO_LTR_EXPANDED
            out_start = min(h.start for h in eff_ref_hits)
            out_end = max(h.end for h in eff_ref_hits)
            notes_list.append(f"ref_solo_ltr_bp={ref_erv_bp}")
        else:
            classification = DISCOVERY_REF_PROVIRUS_UNLISTED
            matched_catalog_id = ""
            ref_state = "processed_pseudogene" if is_pseudogene else ("provirus" if (ref_has_internal or has_internal) else "fragment")
            locus_origin = ORIGIN_RMSK_PROVIRUS_UNLISTED
            out_start = min(h.start for h in eff_ref_hits)
            out_end = max(h.end for h in eff_ref_hits)

        cand_notes = sorted({c.notes for c in cluster if c.notes})
        notes_list.extend(cand_notes)

        base_id = (
            matched_catalog_id
            if matched_catalog_id
            else _sanitize_cluster_id(family, chrom, out_start, out_end)
        )
        cluster_id = base_id
        suffix = 2
        while cluster_id in used_ids:
            cluster_id = f"{base_id}_{suffix}"
            suffix += 1
        used_ids.add(cluster_id)

        results.append(
            ClusteredDiscovery(
                cluster_id=cluster_id,
                classification=classification,
                matched_catalog_id=matched_catalog_id,
                ref_build=ref_build,
                chrom=chrom,
                start=out_start,
                end=out_end,
                strand=strand,
                element_class=eclass,
                retroviral_class=retroviral_class,
                family=family,
                subfamily=subfamily,
                ltr_rmsk_names=";".join(ltr_names),
                int_rmsk_names=";".join(int_names),
                ref_state=ref_state,
                locus_origin=locus_origin,
                discovery_support_haps=len(support_haps),
                supporting_haplotypes=";".join(support_haps),
                discovery_modes=";".join(modes),
                median_asm_span=median_asm_span,
                max_asm_span=max_asm_span,
                median_span_delta=median_span_delta,
                max_span_delta=max_span_delta,
                ref_rmsk_summary=ref_rmsk_summary,
                nested_te_flag="true" if nested_tes else "false",
                nested_te_summary=";".join(nested_tes),
                processed_pseudogene="true" if is_pseudogene else "false",
                notes=";".join(notes_list),
            )
        )

    results.sort(key=lambda r: (r.chrom, r.start, r.end, r.cluster_id))
    return results


def write_discovery_outputs(
    clusters: Sequence[ClusteredDiscovery],
    out_audit: Path | str,
    out_promoted: Path | str,
    *,
    min_support_haps: int = 1,
    exclude_processed_pseudogenes: bool = False,
) -> Tuple[int, int]:
    """Write atomic discovery audit TSV and promotion-ready ``LocusRecord`` catalog TSV."""
    audit_rows = [c.to_audit_row() for c in clusters]
    n_audit = atomic_write_tsv(out_audit, audit_rows, DISCOVERY_AUDIT_COLUMNS)

    promoted_rows: List[Dict[str, object]] = []
    for c in clusters:
        if c.classification == DISCOVERY_ALREADY_IN_CATALOG:
            continue
        if c.discovery_support_haps < min_support_haps:
            continue
        if exclude_processed_pseudogenes and c.processed_pseudogene == "true":
            continue
        promoted_rows.append(c.to_locus_record().to_row())

    n_promoted = atomic_write_tsv(out_promoted, promoted_rows, LOCUS_CATALOG_COLUMNS)
    return (n_audit, n_promoted)


def run_haplotype_discovery(
    haplotype_id: str,
    *,
    asm_rmsk: Optional[Union[Path, str, RepeatIndex]] = None,
    rmsk_format: str = "auto",
    paf_path: Optional[Path | str] = None,
    liftover_path: Optional[Path | str] = None,
    vcf_path: Optional[Path | str] = None,
    mode: str = "both",
    direct_merge_gap: int = 1000,
    max_nested_gap: int = 10000,
    min_ins_bp: int = 1000,
    solo_ltr_max_bp: int = 1500,
    min_mapq: int = 10,
) -> List[CandidateDiscovery]:
    """Run Mode (a) RepeatMasker cross-check and/or Mode (b) SV/CIGAR scanning for one haplotype."""
    asm_index: Optional[RepeatIndex] = None
    if isinstance(asm_rmsk, RepeatIndex):
        asm_index = asm_rmsk
    elif asm_rmsk:
        asm_index = RepeatIndex.from_file(asm_rmsk, fmt=rmsk_format)

    paf_hits_list: List[PafHit] = []
    paf_by_contig: Dict[str, List[PafHit]] = defaultdict(list)
    if paf_path:
        with open_text_maybe_gzip(paf_path) as handle:
            paf_hits_list = parse_paf_lines(handle)
        for h in paf_hits_list:
            paf_by_contig[h.qname].append(h)

    liftover_by_contig = load_liftover_intervals(liftover_path) if liftover_path else None
    stitched = (
        stitch_assembly_elements(
            asm_index,
            direct_merge_gap=direct_merge_gap,
            max_nested_gap=max_nested_gap,
        )
        if asm_index is not None
        else None
    )

    candidates: List[CandidateDiscovery] = []
    if mode in {"both", "rmsk"} and asm_index is not None and (paf_by_contig or liftover_by_contig):
        candidates.extend(
            discover_via_rmsk_crosscheck(
                haplotype_id,
                asm_index,
                paf_by_contig=dict(paf_by_contig) if paf_by_contig else None,
                liftover_by_contig=liftover_by_contig,
                direct_merge_gap=direct_merge_gap,
                max_nested_gap=max_nested_gap,
                solo_ltr_max_bp=solo_ltr_max_bp,
                min_mapq=min_mapq,
                stitched_by_contig=stitched,
            )
        )

    if mode in {"both", "sv"}:
        if paf_hits_list and asm_index is not None:
            candidates.extend(
                scan_paf_cigar_insertions(
                    haplotype_id,
                    paf_hits_list,
                    asm_index,
                    min_ins_bp=min_ins_bp,
                    min_mapq=min_mapq,
                    stitched_by_contig=stitched,
                    direct_merge_gap=direct_merge_gap,
                    max_nested_gap=max_nested_gap,
                )
            )
        if vcf_path:
            candidates.extend(
                scan_vcf_insertions(
                    vcf_path,
                    default_haplotype_id=haplotype_id,
                    asm_repeat_index=asm_index,
                    min_ins_bp=min_ins_bp,
                )
            )

    return candidates


def main(argv: Optional[Sequence[str]] = None) -> int:
    """CLI entry point for assembly RepeatMasker cross-check and pangenome SV discovery."""
    ap = argparse.ArgumentParser(
        description="Discover solo-LTR-hiding proviruses, non-reference ERV/LTR insertions, and unlisted reference proviruses."
    )
    ap.add_argument("--ref-rmsk", required=True, help="Reference RepeatMasker .out/.out.gz, UCSC rmsk.txt.gz, or BED")
    ap.add_argument(
        "--ref-rmsk-format",
        default="auto",
        choices=("auto", "rmsk_out", "ucsc_rmsk", "bed"),
        help="Reference RepeatMasker format (default: auto)",
    )
    ap.add_argument("--catalog", default="", help="Optional existing seed loci_catalog.tsv")
    ap.add_argument("--ref-build", default="GRCh38", choices=("GRCh38", "CHM13"), help="Reference build")
    ap.add_argument(
        "--haplotypes-tsv",
        default="",
        help="Multi-haplotype manifest TSV (columns: haplotype_id, asm_rmsk, [paf, liftover_tsv, vcf, rmsk_format])",
    )
    ap.add_argument("--haplotype-id", default="hap1", help="Single-haplotype ID (when not using --haplotypes-tsv)")
    ap.add_argument("--asm-rmsk", default="", help="Single-haplotype assembly RepeatMasker .out/.out.gz/BED")
    ap.add_argument(
        "--asm-rmsk-format",
        default="auto",
        choices=("auto", "rmsk_out", "ucsc_rmsk", "bed"),
        help="Assembly RepeatMasker format",
    )
    ap.add_argument("--paf", default="", help="Assembly-to-reference PAF (query=contig, target=ref chrom)")
    ap.add_argument("--liftover-tsv", default="", help="Optional assembly-to-reference liftover interval TSV")
    ap.add_argument("--vcf", default="", help="Optional SV VCF/VCF.gz with insertion records")
    ap.add_argument("--mode", default="both", choices=("both", "rmsk", "sv"), help="Discovery mode (default: both)")
    ap.add_argument("--max-nested-gap", type=int, default=10000, help="Max nested Alu/L1 gap to stitch across (bp)")
    ap.add_argument("--min-ins-bp", type=int, default=1000, help="Minimum CIGAR/VCF insertion length (bp)")
    ap.add_argument("--solo-ltr-max-bp", type=int, default=1500, help="Max ref solo-LTR span for solo-LTR expansion call")
    ap.add_argument("--cluster-slop", type=int, default=500, help="Reference clustering distance (bp)")
    ap.add_argument("--min-support-haps", type=int, default=1, help="Minimum supporting haplotypes for catalog promotion")
    ap.add_argument(
        "--exclude-processed-pseudogenes",
        action="store_true",
        help="Exclude flagged LINE-1-processed HERV-W pseudogenes from promoted catalog",
    )
    ap.add_argument("--out-audit", required=True, help="Output atomic discovery audit TSV")
    ap.add_argument("--out-promoted", required=True, help="Output promotion-ready LocusRecord catalog TSV")
    args = ap.parse_args(argv)

    ref_idx = RepeatIndex.from_file(args.ref_rmsk, fmt=args.ref_rmsk_format)
    catalog = load_locus_catalog(args.catalog) if args.catalog else []

    all_candidates: List[CandidateDiscovery] = []
    if args.haplotypes_tsv:
        for row in read_tsv(args.haplotypes_tsv):
            all_candidates.extend(
                run_haplotype_discovery(
                    haplotype_id=row["haplotype_id"],
                    asm_rmsk=row.get("asm_rmsk") or None,
                    rmsk_format=row.get("rmsk_format") or "auto",
                    paf_path=row.get("paf") or None,
                    liftover_path=row.get("liftover_tsv") or None,
                    vcf_path=row.get("vcf") or None,
                    mode=args.mode,
                    max_nested_gap=args.max_nested_gap,
                    min_ins_bp=args.min_ins_bp,
                    solo_ltr_max_bp=args.solo_ltr_max_bp,
                )
            )
    else:
        all_candidates.extend(
            run_haplotype_discovery(
                haplotype_id=args.haplotype_id,
                asm_rmsk=args.asm_rmsk or None,
                rmsk_format=args.asm_rmsk_format,
                paf_path=args.paf or None,
                liftover_path=args.liftover_tsv or None,
                vcf_path=args.vcf or None,
                mode=args.mode,
                max_nested_gap=args.max_nested_gap,
                min_ins_bp=args.min_ins_bp,
                solo_ltr_max_bp=args.solo_ltr_max_bp,
            )
        )

    clusters = cluster_and_classify_discoveries(
        all_candidates,
        ref_idx,
        catalog=catalog,
        ref_build=args.ref_build,
        cluster_slop=args.cluster_slop,
        solo_ltr_max_bp=args.solo_ltr_max_bp,
    )
    n_audit, n_promoted = write_discovery_outputs(
        clusters,
        args.out_audit,
        args.out_promoted,
        min_support_haps=args.min_support_haps,
        exclude_processed_pseudogenes=args.exclude_processed_pseudogenes,
    )
    counts = Counter(c.classification for c in clusters)
    print(
        f"Discovery complete: {n_audit} clustered loci -> {args.out_audit}, "
        f"{n_promoted} promoted -> {args.out_promoted} | "
        f"SOLO_LTR_HIDING_PROVIRUS={counts[DISCOVERY_SOLO_LTR_HIDING_PROVIRUS]}, "
        f"NONREF_INSERTION={counts[DISCOVERY_NONREF_INSERTION]}, "
        f"REF_PROVIRUS_UNLISTED={counts[DISCOVERY_REF_PROVIRUS_UNLISTED]}, "
        f"ALREADY_IN_CATALOG={counts[DISCOVERY_ALREADY_IN_CATALOG]}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
