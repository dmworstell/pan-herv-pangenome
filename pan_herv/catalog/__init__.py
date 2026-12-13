"""Phase 0 locus catalog, curated seed metadata, and pilot selection for pan_herv."""
from __future__ import annotations

from pan_herv.catalog.build_catalog import (
    annotate_segdup,
    annotate_with_rmsk,
    build_catalog,
    deduplicate_loci,
    parse_discovery_tsv,
    parse_gencode_gtf,
    parse_geve_tsv,
    parse_hml2_loci,
    parse_retrotector_tsv,
    parse_rmsk,
    parse_segdup_bed,
    summarize_catalog,
)
from pan_herv.catalog.curated_seeds import (
    CURATED_CODING_GENES,
    HERV_FAMILY_REGISTRY,
    CuratedGeneSpec,
    FamilySpec,
    classify_rmsk_fallback,
    is_nested_te_repeat,
    lookup_curated_gene,
    lookup_rmsk_family,
    resolve_family_specs,
)
from pan_herv.catalog.pilot_sets import select_pilot_loci

__all__ = [
    "CURATED_CODING_GENES",
    "CuratedGeneSpec",
    "FamilySpec",
    "HERV_FAMILY_REGISTRY",
    "annotate_segdup",
    "annotate_with_rmsk",
    "build_catalog",
    "classify_rmsk_fallback",
    "deduplicate_loci",
    "is_nested_te_repeat",
    "lookup_curated_gene",
    "lookup_rmsk_family",
    "parse_discovery_tsv",
    "parse_gencode_gtf",
    "parse_geve_tsv",
    "parse_hml2_loci",
    "parse_retrotector_tsv",
    "parse_rmsk",
    "parse_segdup_bed",
    "resolve_family_specs",
    "select_pilot_loci",
    "summarize_catalog",
]
