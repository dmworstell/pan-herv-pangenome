#!/usr/bin/env python3
"""Unit tests for pan_herv functional, LD/GWAS, expression, and epigenome modules."""

from __future__ import annotations

import math
import unittest

import numpy as np

from pan_herv.functional.build_genotype_panel import compute_diploid_dosage, deduplicate_traits
from pan_herv.functional.direct_expression_phenotype_screen import bh_fdr, ols_first_predictor, rank_int
from pan_herv.functional.ld_gwas_eqtl_screen import (
    determine_risk_concordance,
    merge_intervals,
    vectorized_corr,
    vectorized_resid_corr,
)


class TestFunctionalPipeline(unittest.TestCase):
    def test_chrx_hemizygous_and_technical_error_na(self):
        donors = ["D_F1", "D_M1", "D_M2", "D_ERR"]
        haps = ["D_F1#hap1", "D_F1#hap2", "D_M1#hap1", "D_M1#hap2", "D_M2#hap1", "D_M2#hap2", "D_ERR#hap1", "D_ERR#hap2"]
        hap_to_idx = {h: i for i, h in enumerate(haps)}
        donor_pair = {d: (f"{d}#hap1", f"{d}#hap2") for d in donors}
        donor_sex = {"D_F1": "F", "D_M1": "M", "D_M2": "M", "D_ERR": "F"}
        # Female: 1+0=1; Male 1: X=1, Y=-1 -> 1; Male 2: X=0, Y=-1 -> 0; Female tech err: 1, -1 -> -1 (NA)
        hap_vec = np.array([1, 0, 1, -1, 0, -1, 1, -1], dtype=np.int8)

        dos_x = compute_diploid_dosage(hap_vec, donors, donor_pair, hap_to_idx, chrom="chrX", donor_sex=donor_sex)
        self.assertEqual(dos_x.tolist(), [1, 1, 0, -1])

        dos_auto = compute_diploid_dosage(hap_vec, donors, donor_pair, hap_to_idx, chrom="chr1", donor_sex=donor_sex)
        self.assertEqual(dos_auto.tolist(), [1, -1, -1, -1])

    def test_ancestry_confounded_vs_physical_ld(self):
        # 100 donors: 50 AFR (group 0), 50 EUR (group 1)
        rng = np.random.default_rng(42)
        groups = np.array([0] * 50 + [1] * 50, dtype=np.int8)
        # Retroelement: common in AFR (p=0.8), rare in EUR (p=0.05)
        retro = np.concatenate([rng.binomial(2, 0.8, 50), rng.binomial(2, 0.05, 50)]).astype(np.int8)
        # SNP 0: true physical tag (identical to retro except 1 flip)
        snp_true = retro.copy()
        snp_true[0] = 2 - snp_true[0]
        # SNP 1: purely ancestry-confounded (independent draw with same pop frequencies!)
        snp_conf = np.concatenate([rng.binomial(2, 0.8, 50), rng.binomial(2, 0.05, 50)]).astype(np.int8)
        # SNP 2: negatively correlated tag (REF tracks allele1)
        snp_neg = (2 - retro).astype(np.int8)

        mat = np.vstack([snp_true, snp_conf, snp_neg])
        valid = np.ones(100, dtype=bool)
        r_all = vectorized_corr(retro, mat, valid)
        r_res = vectorized_resid_corr(retro, mat, groups, valid)

        # True tag stays > 0.90 in BOTH pooled and ancestry-residualized r^2
        self.assertGreater(r_all[0] ** 2, 0.90)
        self.assertGreater(r_res[0] ** 2, 0.85)
        # Confounded SNP looks correlated pooled (> 0.35), but collapses near 0 after ancestry residualization!
        self.assertGreater(r_all[1] ** 2, 0.35)
        self.assertLess(r_res[1] ** 2, 0.10)
        # Negative tag has r < -0.99
        self.assertLess(r_all[2], -0.99)
        self.assertLess(r_res[2], -0.99)

    def test_gwas_risk_concordance(self):
        self.assertEqual(determine_risk_concordance("G", "A", "G", 0.95), "allele1_tracks_risk")
        self.assertEqual(determine_risk_concordance("G", "A", "G", -0.95), "allele0_tracks_risk")
        self.assertEqual(determine_risk_concordance("A", "A", "G", -0.95), "allele1_tracks_risk")
        self.assertEqual(determine_risk_concordance("A", "A", "G", 0.95), "allele0_tracks_risk")
        self.assertEqual(determine_risk_concordance("?", "A", "G", 0.95), "unknown_risk_allele")

    def test_ols_and_bh_fdr(self):
        rng = np.random.default_rng(7)
        n = 120
        x = rng.binomial(2, 0.35, n).astype(np.float64)
        c1 = rng.normal(0, 1, n)
        c2 = np.ones(n)  # collinear constant column should be handled cleanly via SVD!
        y = 1.5 * x - 0.8 * c1 + rng.normal(0, 0.5, n)
        beta, se, t, p = ols_first_predictor(x, y, np.column_stack([c1, c2]))
        self.assertAlmostEqual(beta, 1.5, delta=0.20)
        self.assertLess(p, 1e-15)

        q = bh_fdr([0.001, 0.01, 0.04, 0.50])
        self.assertAlmostEqual(q[0], 0.004, places=6)
        self.assertAlmostEqual(q[1], 0.020, places=6)
        self.assertAlmostEqual(q[2], 0.053333, places=5)
        self.assertAlmostEqual(q[3], 0.50, places=6)

        y_int = rank_int(np.array([1.0, 2.0, 3.0, 100.0, 5.0]))
        self.assertAlmostEqual(float(np.mean(y_int)), 0.0, places=5)

    def test_deduplicate_traits_preserves_distinct_layers(self):
        v = np.array([1, 0] * 60, dtype=np.int8)
        t_coding = {
            "trait_id": "L1::Gag::RESTORED",
            "trait_category": "HERV_ORF_RESTORED",
            "contrast_mode": "coding_conditional",
            "element_class": "HERV_Retroviridae",
            "chrom": "chr3",
            "start": 1000,
            "end": 5000,
            "n_called_haps": 120,
        }
        t_dup_coding = dict(t_coding, trait_id="L1::Pol::RESTORED")
        t_struct = dict(
            t_coding,
            trait_id="L1::STRUCT::PROVIRUS",
            trait_category="HERV_PROVIRUS_STRUCTURAL",
            contrast_mode="structural_provirus",
        )
        kept, _ = deduplicate_traits([t_coding, t_dup_coding, t_struct], [v, v.copy(), v.copy()])
        ids = [k["trait_id"] for k in kept]
        self.assertIn("L1::Gag::RESTORED", ids)
        self.assertIn("L1::STRUCT::PROVIRUS", ids)
        self.assertNotIn("L1::Pol::RESTORED", ids)


    def test_merge_intervals(self):
        self.assertEqual(merge_intervals([(10, 50), (30, 80), (100, 120), (80, 95)]), [(10, 95), (100, 120)])
        self.assertEqual(merge_intervals([]), [])


if __name__ == "__main__":
    unittest.main()
