#!/usr/bin/env python3
"""
Unit tests verifying exact mathematical equivalence between
pan_herv.functional.run_gcta_cojo_conditional (Yang et al. 2012 GCTA-COJO)
and individual-level multiple linear regression (OLS) on simulated LD blocks.
"""

from __future__ import annotations

import unittest

import numpy as np
from scipy import stats

from pan_herv.functional.run_gcta_cojo_conditional import (
    cojo_conditional_one,
    cojo_joint_model,
    cojo_stepwise_select,
    estimate_sigma_y2,
)


def _simulate_gwas_block(seed: int = 42, n: int = 4000):
    """Simulate a 4-SNP correlated genotype block and quantitative phenotype y."""
    rng = np.random.default_rng(seed)
    # Build correlated Gaussian latents -> thresholded dosages (0/1/2)
    cov = np.array([
        [1.00, 0.72, 0.25, 0.02],
        [0.72, 1.00, 0.35, 0.03],
        [0.25, 0.35, 1.00, 0.05],
        [0.02, 0.03, 0.05, 1.00],
    ])
    L = np.linalg.cholesky(cov)
    z1 = rng.standard_normal((n, 4)) @ L.T
    z2 = rng.standard_normal((n, 4)) @ L.T
    X = ((z1 > 0.1).astype(float) + (z2 > 0.1).astype(float))

    # True causal SNPs: SNP 0 (b=0.35) and SNP 3 (b=-0.28); SNP 1 & 2 are pure LD proxies!
    true_b = np.array([0.35, 0.0, 0.0, -0.28])
    y = X @ true_b + rng.normal(0.0, 1.0, size=n)
    y = y - y.mean()

    # Compute exact marginal GWAS summary stats for each SNP
    Xc = X - X.mean(axis=0, keepdims=True)
    h_vars = np.var(X, axis=0, ddof=1)
    betas = np.zeros(4)
    ses = np.zeros(4)
    for j in range(4):
        xj = Xc[:, j]
        bj = float((xj @ y) / (xj @ xj))
        resid = y - bj * xj
        sej = float(np.sqrt(np.sum(resid ** 2) / (n - 2) / (xj @ xj)))
        betas[j] = bj
        ses[j] = sej

    # Exact empirical correlation matrix R
    stds = np.sqrt(np.sum(Xc ** 2, axis=0, keepdims=True))
    R = (Xc.T @ Xc) / (stds.T @ stds)
    ns = np.full(4, float(n))
    return Xc, y, betas, ses, ns, h_vars, R


class TestGctaCojoConditional(unittest.TestCase):
    def test_cojo_joint_matches_exact_individual_ols(self):
        Xc, y, betas, ses, ns, h_vars, R = _simulate_gwas_block(seed=101, n=5000)
        sigma_y2 = estimate_sigma_y2(betas, ses, ns, h_vars)
        self.assertLess(abs(sigma_y2 - float(np.var(y, ddof=1))), 0.03)

        idx = [0, 1, 3]
        jm = cojo_joint_model(idx, betas, ses, ns, h_vars, R, sigma_y2)
        self.assertTrue(jm["ok"])

        X_sub = Xc[:, idx]
        b_ols = np.linalg.lstsq(X_sub, y, rcond=None)[0]
        resid = y - X_sub @ b_ols
        s2_ols = float(np.sum(resid ** 2) / (len(y) - len(idx)))
        se_ols = np.sqrt(np.diag(np.linalg.inv(X_sub.T @ X_sub)) * s2_ols)

        np.testing.assert_allclose(jm["b_joint"], b_ols, atol=1e-3, rtol=1e-2)
        np.testing.assert_allclose(jm["se_joint"], se_ols, atol=2e-3, rtol=2e-2)

    def test_cojo_conditional_eliminates_ld_proxy_and_preserves_independent_signal(self):
        _, _, betas, ses, ns, h_vars, R = _simulate_gwas_block(seed=202, n=5000)
        sigma_y2 = estimate_sigma_y2(betas, ses, ns, h_vars)

        p1_marg = float(2.0 * stats.norm.sf(abs(betas[1] / ses[1])))
        self.assertLess(p1_marg, 1e-12)

        c1 = cojo_conditional_one(1, [0], betas, ses, ns, h_vars, R, sigma_y2)
        self.assertTrue(c1["ok"])
        self.assertLess(abs(c1["b_cond"]), 0.08)
        self.assertGreater(c1["p_cond"], 0.01)

        c3 = cojo_conditional_one(3, [0], betas, ses, ns, h_vars, R, sigma_y2)
        self.assertTrue(c3["ok"])
        self.assertLess(abs(c3["b_cond"] - (-0.28)), 0.08)
        self.assertLess(c3["p_cond"], 1e-15)

    def test_cojo_stepwise_recovers_exact_two_causal_snps(self):
        _, _, betas, ses, ns, h_vars, R = _simulate_gwas_block(seed=303, n=5000)
        selected = cojo_stepwise_select(betas, ses, ns, h_vars, R, p_thresh=5e-8)
        self.assertEqual(set(selected), {0, 3})

    def test_cojo_rejects_collinear_variant(self):
        _, _, betas, ses, ns, h_vars, R = _simulate_gwas_block(seed=404, n=3000)
        sigma_y2 = estimate_sigma_y2(betas, ses, ns, h_vars)
        R_col = R.copy()
        R_col[0, 1] = R_col[1, 0] = 0.97
        res = cojo_conditional_one(1, [0], betas, ses, ns, h_vars, R_col, sigma_y2, collinear_thresh=0.90)
        self.assertFalse(res["ok"])
        self.assertEqual(res["reason"], "collinear")


if __name__ == "__main__":
    unittest.main()
