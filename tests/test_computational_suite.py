"""Unit tests for Computational Proof Suite (Jobs C1, C2, C3, C4)."""

import unittest
import numpy as np

from pan_herv.functional.audit_vntr_dose_and_hml2_imputation import design_flanking_sgrnas
from pan_herv.functional.genotype_hml3_intact_fs_end import compute_composite_indel_features
from pan_herv.functional.opentargets_killer_tests import (
    format_ot_pval,
    format_ot_pval_str,
    summarize_ancestry,
)


class TestComputationalProofSuite(unittest.TestCase):
    def test_compute_composite_indel_features_multiallelic_mod3(self):
        """Verify split multiallelic 1KGP lines at chr15:89236804 sum cleanly per haplotype."""
        metas = [
            {"vid": "15:89236804:C:CA", "pos": 89236804, "ref": "C", "alt": "CA", "len_delta_bp": 1, "af": 0.25},
            {"vid": "15:89236804:C:CAA", "pos": 89236804, "ref": "C", "alt": "CAA", "len_delta_bp": 2, "af": 0.25},
            {"vid": "15:89236804:CAAA:C", "pos": 89236804, "ref": "CAAA", "alt": "C", "len_delta_bp": -3, "af": 0.25},
            {"vid": "15:89237500:A:G", "pos": 89237500, "ref": "A", "alt": "G", "len_delta_bp": 0, "af": 0.50},
        ]
        hap_mat = np.array([
            [0, 1, 0, 0],
            [0, 0, 1, 0],
            [0, 0, 0, 1],
            [1, 0, 1, 0],
        ], dtype=np.int8)
        out = compute_composite_indel_features(metas, hap_mat, focal_pos=89236804, tol=10)
        self.assertEqual(len(out["focal_vids"]), 3)
        self.assertEqual(out["net_delta_bp"].tolist(), [0, 1, 2, -3])
        self.assertEqual(out["mod3_nonzero"].tolist(), [0.0, 1.0, 1.0, 0.0])
        self.assertEqual(out["mod3_eq1"].tolist(), [0.0, 1.0, 0.0, 0.0])
        self.assertEqual(out["mod3_eq2"].tolist(), [0.0, 0.0, 1.0, 0.0])

    def test_design_flanking_sgrnas_respects_gc_polyT_and_distance(self):
        """Verify SpCas9 NGG sgRNA finder avoids TTTT pol-III terminators and measures distance correctly."""
        left = (
            ("ACGT" * 45)
            + "GCTAGCTAGCTAGCTAGCTA" + "AGG"
            + ("AT" * 10)
            + "TTTTACGTACGTACGTACGT" + "TGG"
            + ("CG" * 27)
        )
        self.assertGreaterEqual(len(left), 280)
        hits = design_flanking_sgrnas(left, "left", max_hits=5)
        self.assertGreaterEqual(len(hits), 1)
        for h in hits:
            self.assertNotIn("TTTT", h["spacer_20nt"])
            self.assertTrue(0.35 <= h["gc"] <= 0.70)
            self.assertTrue(20 <= h["dist_to_bp"] <= 260)
        self.assertTrue(
            any(h["spacer_20nt"] == "GCTAGCTAGCTAGCTAGCTA" and h["pam"] == "AGG" for h in hits)
        )

    def test_opentargets_helpers(self):
        """Verify Open Targets p-value formatting and ancestry summarization."""
        self.assertAlmostEqual(format_ot_pval(2.5, -12), 2.5e-12, places=20)
        self.assertEqual(format_ot_pval(1.0, -400), 1e-305)
        self.assertEqual(format_ot_pval_str(3.14159, -350), "3.14e-350")
        self.assertEqual(format_ot_pval_str(None, -10), "NA")
        st = {
            "ldPopulationStructure": [
                {"ldPopulation": "afr", "relativeSampleSize": 0.99},
                {"ldPopulation": "eur", "relativeSampleSize": 0.01},
            ]
        }
        self.assertEqual(summarize_ancestry(st), "afr:0.99,eur:0.01")
        self.assertEqual(summarize_ancestry({}), "NA")


if __name__ == "__main__":
    unittest.main()
