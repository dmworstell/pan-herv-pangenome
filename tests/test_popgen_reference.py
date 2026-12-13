"""Unit tests for the Pan-HERV & Retroelement Population Genetic Reference v1.0 builder."""

import math
import unittest

from pan_herv.release.build_popgen_reference import (
    bed9_color_for_locus,
    classify_pop_specificity,
    compute_superpop_fst,
    hudson_fst_pair,
    sanitize_vcf_info,
    wigginton_hwe_exact,
)


class TestPopGenReferenceBuilder(unittest.TestCase):
    def test_hudson_fst_pair_extremes_and_symmetry(self):
        # Fixed opposite alleles -> F_ST = 1.0
        self.assertAlmostEqual(hudson_fst_pair(1.0, 100, 0.0, 100), 1.0, places=6)
        # Identical frequencies -> floored at 0.0
        self.assertEqual(hudson_fst_pair(0.4, 100, 0.4, 100), 0.0)
        # Intermediate differentiation (0.8 vs 0.2) -> symmetric and ~0.52
        f12 = hudson_fst_pair(0.8, 200, 0.2, 200)
        f21 = hudson_fst_pair(0.2, 200, 0.8, 200)
        self.assertAlmostEqual(f12, f21, places=10)
        self.assertTrue(0.50 < f12 < 0.56)

    def test_compute_superpop_fst_multigroup(self):
        counts = {
            "AFR": (90, 100),
            "AMR": (10, 100),
            "EAS": (5, 100),
            "EUR": (10, 100),
            "SAS": (10, 100),
        }
        glob_f, max_f, pair = compute_superpop_fst(counts)
        self.assertEqual(pair, "AFR-EAS")
        self.assertGreater(max_f, 0.80)
        self.assertGreater(glob_f, 0.40)

    def test_wigginton_hwe_exact(self):
        # Exact HWE proportions (p=0.5, n=100 -> 25/50/25) -> P = 1.0
        self.assertAlmostEqual(wigginton_hwe_exact(50, 25, 25), 1.0, places=4)
        # Severe heterozygote deficit (50/0/50) -> tiny P < 1e-20
        self.assertLess(wigginton_hwe_exact(0, 50, 50), 1e-20)
        # Monomorphic -> P = 1.0
        self.assertEqual(wigginton_hwe_exact(0, 100, 0), 1.0)

    def test_classify_pop_specificity_and_bed_vcf_helpers(self):
        diff, tag = classify_pop_specificity({"AFR": 0.18, "AMR": 0.0, "EAS": 0.0, "EUR": 0.0, "SAS": 0.0})
        self.assertAlmostEqual(diff, 0.18)
        self.assertEqual(tag, "AFR-private")

        diff2, tag2 = classify_pop_specificity({"AFR": 0.45, "AMR": 0.42, "EAS": 0.48, "EUR": 0.44, "SAS": 0.46})
        self.assertEqual(tag2, "shared_cosmopolitan")

        self.assertEqual(bed9_color_for_locus("HERV_Retroviridae", "HML-2", "HML-2", True, False), "192,57,43")
        self.assertEqual(bed9_color_for_locus("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1HS", True, False), "31,138,112")
        self.assertEqual(bed9_color_for_locus("HERV_Retroviridae", "HERV-W", "HERVW", False, False), "148,163,184")
        self.assertEqual(sanitize_vcf_info("foo;bar=1 baz"), "foo_bar_1_baz")


if __name__ == "__main__":
    unittest.main()
