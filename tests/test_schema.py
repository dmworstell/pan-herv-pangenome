"""Unit tests for shared pan_herv.schema contracts."""
from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from pan_herv.schema import (
    BIOLOGICAL_ABSENCE,
    ELEMENT_CLASS_HERV,
    ELEMENT_CLASS_METAVIRIDAE,
    LOCUS_CATALOG_COLUMNS,
    PRESENT_PROVIRUS,
    TECHNICAL_ERROR,
    LocusRecord,
    atomic_write_tsv,
    canonicalize_presence_and_error,
    load_locus_catalog,
)


class TestSchemaContracts(unittest.TestCase):
    def test_presence_and_technical_error_fail_closed(self) -> None:
        self.assertEqual(canonicalize_presence_and_error("Insertion_Absent"), ("absent", BIOLOGICAL_ABSENCE))
        self.assertEqual(canonicalize_presence_and_error("Absent_or_Unaligned"), ("absent", BIOLOGICAL_ABSENCE))
        self.assertEqual(canonicalize_presence_and_error("BAM_or_Index_Error"), ("technical_error", TECHNICAL_ERROR))
        self.assertEqual(canonicalize_presence_and_error("FAIL_no_pair"), ("technical_error", TECHNICAL_ERROR))
        self.assertEqual(canonicalize_presence_and_error(""), ("technical_error", TECHNICAL_ERROR))
        self.assertEqual(canonicalize_presence_and_error("UNKNOWN_STATE"), ("technical_error", TECHNICAL_ERROR))
        self.assertEqual(canonicalize_presence_and_error("OK"), ("present", PRESENT_PROVIRUS))

    def test_locus_record_roundtrip_and_validation(self) -> None:
        records = [
            LocusRecord(
                locus_id="HERVW_7q21.2_ERVW1",
                chrom="chr7",
                start=92468379,
                end=92477946,
                strand="-",
                ref_build="GRCh38",
                element_class=ELEMENT_CLASS_HERV,
                retroviral_class="Class_I",
                family="HERV-W",
                subfamily="HERVW",
                gene_symbol="ERVW-1",
                ref_state="provirus",
                locus_origin="curated_functional",
                expected_domains="env",
            ),
            LocusRecord(
                locus_id="PNMA2_chr8",
                chrom="chr8",
                start=26500000,
                end=26503000,
                strand="-",
                ref_build="GRCh38",
                element_class=ELEMENT_CLASS_METAVIRIDAE,
                retroviral_class="Ty3_Gypsy_Metaviridae",
                family="PNMA",
                subfamily="PNMA2",
                gene_symbol="PNMA2",
                ref_state="host_gene",
                locus_origin="domesticated_host_gene",
                expected_domains="capsid",
            ),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "catalog.tsv"
            written = atomic_write_tsv(tsv, (r.to_row() for r in records), LOCUS_CATALOG_COLUMNS)
            self.assertEqual(written, 2)
            loaded = load_locus_catalog(tsv)
            self.assertEqual(len(loaded), 2)
            self.assertEqual(loaded[0].element_class, ELEMENT_CLASS_HERV)
            self.assertEqual(loaded[1].element_class, ELEMENT_CLASS_METAVIRIDAE)

        bad = LocusRecord(locus_id="bad", chrom="chr1", start=100, end=50)
        with self.assertRaises(ValueError):
            bad.validate()


if __name__ == "__main__":
    unittest.main()
