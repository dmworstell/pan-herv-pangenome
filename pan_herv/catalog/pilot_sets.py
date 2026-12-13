"""Deterministic Phase 0 stress-test pilot locus selector.

Selects a balanced 30–50 locus stress-test panel (default 40) from a built
``loci_catalog.tsv`` spanning:
  * HML-2 positive controls (Type I / Type II, CHM13 / GRCh38, solo-LTR-in-ref)
  * Named coding HERVs (Syncytins, ERV3-1, Suppressyn, ERVV, ERVFC1, etc.)
  * Domesticated Metaviridae host genes (PNMA, SIRH/RTL, ARC)
  * Major non-K HERV families (HERV-W, HERV-H, HERV-E, plus other families)
  * Segmental-duplication loci (``segdup_flag == "true"``)
  * Solo-LTR-expanded and non-reference pangenome discoveries
  * Nested-TE provirus backfill for structural stress-testing
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from pan_herv.catalog.build_catalog import atomic_write_json, chrom_sort_key
from pan_herv.schema import (
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_LINE1,
    ELEMENT_CLASS_METAVIRIDAE,
    ELEMENT_CLASS_OTHER_RETRO,
    LOCUS_CATALOG_COLUMNS,
    ORIGIN_NONREF_INSERTION,
    ORIGIN_SOLO_LTR_EXPANDED,
    LocusRecord,
    atomic_write_tsv,
    load_locus_catalog,
)

# Priority ordering within key pilot categories (purely deterministic, no randomness)
_PREFERRED_HML2_IDS: Tuple[str, ...] = (
    "HML-2_1q22",
    "HML-2_7p22.1",
    "HML-2_19p12b",
    "HML-2_1p31.1b",      # solo-LTR in CHM13, polymorphic provirus
    "HML-2_11q22.1",      # solo-LTR in CHM13, polymorphic provirus
    "HML-2_8q24.3c",      # GRCh38-only canonical exception + 50kb pad
    "HML-2_17p13.1_hg38", # GRCh38-anchored locus
    "HML-2_22q11.21",
    "HML-2_6q14.1",
    "HML-2_12q14.1",
)

_PREFERRED_CODING_HERV_SYMBOLS: Tuple[str, ...] = (
    "ERVW-1",
    "ERVFRD-1",
    "ERV3-1",
    "ERVH48-1",
    "ERVV-1",
    "ERVV-2",
    "ERVFC1-1",
    "ERVPABLB",
    "ERVT",
    "ERVMER34-1",
)

_PREFERRED_METAVIRIDAE_BY_FAMILY: Dict[str, Tuple[str, ...]] = {
    "PNMA": ("PNMA2", "MOAP1", "PNMA6A", "PNMA1", "PNMA3", "CCDC8", "LDOC1"),
    "SIRH_RTL": ("PEG10", "RTL1", "RTL4", "RTL9", "RTL8A", "RTL6", "RTL10"),
    "ARC": ("ARC",),
}


def _origin_set(rec: LocusRecord) -> Set[str]:
    return {tok.strip() for tok in rec.locus_origin.split(";") if tok.strip()}


def _is_discovery_expanded_or_nonref(rec: LocusRecord) -> bool:
    origins = _origin_set(rec)
    return bool(origins & {ORIGIN_SOLO_LTR_EXPANDED, ORIGIN_NONREF_INSERTION})


def _is_hml2(rec: LocusRecord) -> bool:
    return rec.subfamily.upper() == "HML-2" or rec.locus_id.startswith("HML-2_")


def _is_coding_herv(rec: LocusRecord) -> bool:
    return rec.element_class == ELEMENT_CLASS_HERV and bool(rec.gene_symbol)


def _is_segdup(rec: LocusRecord) -> bool:
    return rec.segdup_flag.lower() == "true"


def _is_segdup_or_high_risk(rec: LocusRecord) -> bool:
    return (
        _is_segdup(rec)
        or "known_segdup_risk" in rec.notes
        or "custom_padding_bp=50000" in rec.notes
    )


def _rank_hml2(rec: LocusRecord) -> Tuple[int, int, str]:
    try:
        pref_idx = _PREFERRED_HML2_IDS.index(rec.locus_id)
    except ValueError:
        pref_idx = len(_PREFERRED_HML2_IDS)
    # Prefer GRCh38 + solo_ltr diversity after explicit preferred list
    bonus = 0 if rec.ref_state == "solo_ltr" or rec.ref_build == "GRCh38" else 1
    return (pref_idx, bonus, rec.locus_id)


def _rank_coding_herv(rec: LocusRecord) -> Tuple[int, str]:
    sym = rec.gene_symbol.upper()
    try:
        pref_idx = _PREFERRED_CODING_HERV_SYMBOLS.index(sym)
    except ValueError:
        pref_idx = len(_PREFERRED_CODING_HERV_SYMBOLS)
    return (pref_idx, rec.locus_id)


def _rank_metaviridae_within_family(rec: LocusRecord) -> Tuple[int, str]:
    prefs = _PREFERRED_METAVIRIDAE_BY_FAMILY.get(rec.family, ())
    sym = rec.gene_symbol.upper()
    try:
        pref_idx = prefs.index(sym)
    except ValueError:
        pref_idx = len(prefs)
    return (pref_idx, rec.locus_id)


def _rank_provirus_general(rec: LocusRecord) -> Tuple[int, int, int, str]:
    # Prefer longer proviruses, nested-TE stress examples, and higher discovery support
    nested_rank = 0 if rec.nested_te_flag == "true" else 1
    span = rec.end - rec.start
    return (-rec.discovery_support_haps, nested_rank, -span, rec.locus_id)


def _round_robin_pick(
    grouped: Dict[str, List[LocusRecord]],
    group_order: Sequence[str],
    limit: int,
    selected_ids: Set[str],
) -> List[LocusRecord]:
    picked: List[LocusRecord] = []
    cursors: Dict[str, int] = {g: 0 for g in group_order}
    while len(picked) < limit:
        progressed = False
        for g in group_order:
            if len(picked) >= limit:
                break
            items = grouped.get(g, [])
            idx = cursors[g]
            while idx < len(items) and items[idx].locus_id in selected_ids:
                idx += 1
            if idx < len(items):
                picked.append(items[idx])
                selected_ids.add(items[idx].locus_id)
                cursors[g] = idx + 1
                progressed = True
            else:
                cursors[g] = idx
        if not progressed:
            break
    return picked


def select_pilot_loci(
    records: Sequence[LocusRecord],
    target_size: int = 40,
) -> Tuple[List[LocusRecord], Dict[str, Any]]:
    """Deterministically select a balanced stress-test pilot set from a locus catalog."""
    if target_size <= 0:
        raise ValueError("target_size must be positive")
    if not records:
        return ([], {"target_size": target_size, "selected_count": 0, "bucket_counts": {}})

    # Canonical deduplicated input order
    ordered_input = sorted(
        records,
        key=lambda r: (r.ref_build, chrom_sort_key(r.chrom), r.start, r.end, r.locus_id),
    )

    selected: List[LocusRecord] = []
    selected_ids: Set[str] = set()
    bucket_assignments: Dict[str, List[str]] = defaultdict(list)

    def _take(bucket: str, candidates: Sequence[LocusRecord], quota: int) -> None:
        if quota <= 0 or len(selected) >= target_size:
            return
        added = 0
        for rec in candidates:
            if added >= quota or len(selected) >= target_size:
                break
            if rec.locus_id in selected_ids:
                continue
            selected.append(rec)
            selected_ids.add(rec.locus_id)
            bucket_assignments[bucket].append(rec.locus_id)
            added += 1

    # Scale quotas proportionally for target_size (tuned for 30–50, default 40)
    scale = target_size / 40.0
    has_line1_class = any(
        r.element_class in {ELEMENT_CLASS_LINE1, ELEMENT_CLASS_OTHER_RETRO}
        for r in ordered_input
    )

    def _q(base: int, minimum: int = 1) -> int:
        return max(minimum, int(round(base * scale)))

    # 1. Solo-LTR-expanded & non-reference discoveries (round-robin so BOTH discovery types appear)
    disc_solo = sorted(
        [r for r in ordered_input if ORIGIN_SOLO_LTR_EXPANDED in _origin_set(r)],
        key=lambda r: (-r.discovery_support_haps, r.locus_id),
    )
    disc_nonref = sorted(
        [r for r in ordered_input if ORIGIN_NONREF_INSERTION in _origin_set(r)],
        key=lambda r: (-r.discovery_support_haps, r.locus_id),
    )
    disc_picks = _round_robin_pick(
        {"solo": disc_solo, "nonref": disc_nonref},
        ["solo", "nonref"],
        min(_q(5 if has_line1_class else 6, 2), target_size - len(selected)),
        selected_ids,
    )
    for rec in disc_picks:
        selected.append(rec)
        bucket_assignments["discovery_expanded_nonref"].append(rec.locus_id)

    # 2. Named coding HERVs (Syncytins, ERV3-1, Suppressyn, ERVV-1/2, ERVFC1-1, etc.)
    coding_hervs = sorted(
        [r for r in ordered_input if _is_coding_herv(r)],
        key=_rank_coding_herv,
    )
    _take("coding_hervs", coding_hervs, _q(6 if has_line1_class else 7, 2))

    # 3. Domesticated Metaviridae host genes (balanced round-robin across PNMA, SIRH_RTL, ARC)
    meta_by_fam: Dict[str, List[LocusRecord]] = defaultdict(list)
    for rec in ordered_input:
        if rec.element_class == ELEMENT_CLASS_METAVIRIDAE:
            meta_by_fam[rec.family or "Other_Metaviridae"].append(rec)
    for fam_key in meta_by_fam:
        meta_by_fam[fam_key].sort(key=_rank_metaviridae_within_family)
    meta_order = [f for f in ("PNMA", "SIRH_RTL", "ARC") if f in meta_by_fam] + sorted(
        f for f in meta_by_fam if f not in {"PNMA", "SIRH_RTL", "ARC"}
    )
    meta_picks = _round_robin_pick(
        meta_by_fam,
        meta_order,
        min(_q(6, 2), target_size - len(selected)),
        selected_ids,
    )
    for rec in meta_picks:
        selected.append(rec)
        bucket_assignments["domesticated_metaviridae"].append(rec.locus_id)

    # 3b. Non-LTR LINE-1 (domesticated L1TD1 + full-length L1HS/L1PA2) & other retrotransposons
    if has_line1_class:
        l1_cands = sorted(
            [
                r for r in ordered_input
                if r.element_class in {ELEMENT_CLASS_LINE1, ELEMENT_CLASS_OTHER_RETRO}
            ],
            key=lambda r: (
                0 if r.gene_symbol.upper() == "L1TD1" else (
                    1 if (r.subfamily.upper() == "L1HS" and r.ref_state != "empty_site") else (
                        2 if (r.subfamily.upper() == "L1PA2" and r.ref_state != "empty_site") else (
                            3 if r.element_class == ELEMENT_CLASS_LINE1 else 4
                        )
                    )
                ),
                -(r.end - r.start),
                r.locus_id,
            ),
        )
        _take("line1_and_retrotransposon", l1_cands, _q(5, 2))

    # 4. HML-2 positive controls
    hml2_cands = sorted(
        [r for r in ordered_input if _is_hml2(r)],
        key=_rank_hml2,
    )
    _take("hml2_controls", hml2_cands, _q(5 if has_line1_class else 6, 2))

    # 5. Segmental duplication stress-test loci (strictly segdup_flag==true first, fallback to high-risk notes)
    segdup_strict = sorted(
        [r for r in ordered_input if _is_segdup(r)],
        key=_rank_provirus_general,
    )
    segdup_fallback = sorted(
        [r for r in ordered_input if not _is_segdup(r) and _is_segdup_or_high_risk(r)],
        key=_rank_provirus_general,
    )
    _take("segdup_loci", segdup_strict + segdup_fallback, _q(4 if has_line1_class else 5, 1))

    # 6. Core non-K HERV families: HERV-W, HERV-H, HERV-E
    for fam_name, bucket_name in (
        ("HERV-W", "herv_w"),
        ("HERV-H", "herv_h"),
        ("HERV-E", "herv_e"),
    ):
        fam_cands = sorted(
            [r for r in ordered_input if r.family.upper() == fam_name.upper()],
            key=_rank_provirus_general,
        )
        _take(bucket_name, fam_cands, _q(3, 1))

    # 7. Diverse backfill across all remaining HERV families (prioritizing nested-TE loci)
    if len(selected) < target_size:
        rem_by_fam: Dict[str, List[LocusRecord]] = defaultdict(list)
        for rec in ordered_input:
            if rec.locus_id in selected_ids:
                continue
            key = f"{rec.family}:{rec.subfamily}" if rec.subfamily else (rec.family or "Other")
            rem_by_fam[key].append(rec)
        for key in rem_by_fam:
            rem_by_fam[key].sort(key=_rank_provirus_general)
        fam_order = sorted(rem_by_fam.keys())
        backfill = _round_robin_pick(
            rem_by_fam,
            fam_order,
            target_size - len(selected),
            selected_ids,
        )
        for rec in backfill:
            selected.append(rec)
            bucket_assignments["diverse_backfill"].append(rec.locus_id)

    selected.sort(
        key=lambda r: (r.ref_build, chrom_sort_key(r.chrom), r.start, r.end, r.locus_id)
    )

    # Compute comprehensive coverage summary (counting both primary bucket and true locus attributes)
    summary: Dict[str, Any] = {
        "target_size": target_size,
        "selected_count": len(selected),
        "bucket_counts": {k: len(v) for k, v in sorted(bucket_assignments.items())},
        "bucket_locus_ids": {k: sorted(v) for k, v in sorted(bucket_assignments.items())},
        "attribute_coverage": {
            "hml2_controls": sum(1 for r in selected if _is_hml2(r)),
            "coding_hervs": sum(1 for r in selected if _is_coding_herv(r)),
            "domesticated_metaviridae": sum(
                1 for r in selected if r.element_class == ELEMENT_CLASS_METAVIRIDAE
            ),
            "line1_retrotransposon": sum(
                1 for r in selected if r.element_class == ELEMENT_CLASS_LINE1
            ),
            "other_retrotransposon": sum(
                1 for r in selected if r.element_class == ELEMENT_CLASS_OTHER_RETRO
            ),
            "herv_w": sum(1 for r in selected if r.family == "HERV-W"),
            "herv_h": sum(1 for r in selected if r.family == "HERV-H"),
            "herv_e": sum(1 for r in selected if r.family == "HERV-E"),
            "segdup_true": sum(1 for r in selected if _is_segdup(r)),
            "nested_te_true": sum(1 for r in selected if r.nested_te_flag == "true"),
            "discovery_solo_ltr_expanded": sum(
                1 for r in selected if ORIGIN_SOLO_LTR_EXPANDED in _origin_set(r)
            ),
            "discovery_nonref_insertion": sum(
                1 for r in selected if ORIGIN_NONREF_INSERTION in _origin_set(r)
            ),
        },
        "by_element_class": dict(sorted(Counter(r.element_class for r in selected).items())),
        "by_family": dict(sorted(Counter(r.family for r in selected).items())),
        "by_ref_build": dict(sorted(Counter(r.ref_build for r in selected).items())),
    }
    return (selected, summary)


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Select a deterministic 30–50 locus stress-test pilot set from loci_catalog.tsv."
    )
    parser.add_argument(
        "--catalog",
        required=True,
        help="Input loci_catalog.tsv path.",
    )
    parser.add_argument(
        "--out-pilot",
        required=True,
        help="Output pilot_loci.tsv path.",
    )
    parser.add_argument(
        "--out-summary",
        default=None,
        help="Output pilot selection summary JSON (default: <out-pilot>_summary.json).",
    )
    parser.add_argument(
        "--target-size",
        type=int,
        default=40,
        help="Target number of pilot loci (default: 40; recommended 30–50).",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(argv)
    records = load_locus_catalog(args.catalog)
    selected, summary = select_pilot_loci(records, target_size=args.target_size)
    out_pilot = Path(args.out_pilot)
    written = atomic_write_tsv(
        out_pilot,
        (r.to_row() for r in selected),
        LOCUS_CATALOG_COLUMNS,
    )
    out_summary = (
        Path(args.out_summary)
        if args.out_summary
        else out_pilot.with_name(f"{out_pilot.stem}_summary.json")
    )
    atomic_write_json(out_summary, summary)
    print(
        f"[pan_herv.catalog.pilot_sets] Selected {written} pilot loci into {out_pilot} "
        f"(summary: {out_summary})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
