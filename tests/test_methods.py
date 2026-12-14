import unittest

import numpy as np
from sklearn.metrics import roc_auc_score

from src.modeling import methods


class MethodsTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(0)
        self.y = rng.integers(0, 2, 400)
        self.s1 = self.y + rng.normal(0, 1, 400)
        self.s2 = self.y + rng.normal(0, 2, 400)

    def test_holm_and_bh_known_values(self):
        p = [0.01, 0.04, 0.03, 0.20]
        np.testing.assert_allclose(methods.holm(p), [0.04, 0.09, 0.09, 0.20])
        np.testing.assert_allclose(methods.bh(p), [0.04, 0.0533333, 0.0533333, 0.20], rtol=1e-5)

    def test_delong_difference_matches_auc(self):
        d, p = methods.delong(self.y, self.s1, self.s2)
        self.assertAlmostEqual(d, roc_auc_score(self.y, self.s1) - roc_auc_score(self.y, self.s2), places=10)
        self.assertLess(p, 0.05)
        d0, p0 = methods.delong(self.y, self.s1, self.s1)
        self.assertEqual(d0, 0)
        self.assertEqual(p0, 1.0)

    def test_paired_bootstrap_identical_scores(self):
        r = methods.paired_bootstrap(self.y, self.s1, 0.5, self.s1, 0.5, n=200)
        self.assertEqual(r['d_pr_auc'], 0)
        self.assertEqual(r['d_pr_auc_lo'], 0)
        self.assertEqual(r['d_pr_auc_hi'], 0)

    def test_posterior_levels_match_pejaver_table1(self):
        expected = {'Destekleyici': 0.0999, 'Orta': 0.2108, 'Güçlü': 0.6073, 'Çok güçlü': 0.9811}
        for level, lr in methods.LR_LEVELS.items():
            self.assertAlmostEqual(methods.post_from_lr(lr), expected[level], places=3)
        self.assertAlmostEqual(1 - methods.post_from_lr(1 / 2.406), 0.9812, places=3)

    def test_uninformative_score_gives_prior_and_no_thresholds(self):
        rng = np.random.default_rng(1)
        y = rng.integers(0, 2, 2000)
        s = rng.random(2000)
        grid, est, lo, hi, w = methods.local_posterior(s, y, n_boot=200)
        self.assertAlmostEqual(float(np.median(est)), methods.PRIOR, delta=0.02)
        thr = methods.acmg_thresholds(grid, lo, hi, w)
        self.assertTrue(thr[thr.level == 'Güçlü'].threshold.isna().all())

    def test_unresolvable_levels_are_not_reported(self):
        rng = np.random.default_rng(2)
        y = np.r_[np.zeros(3000), np.ones(800)].astype(int)
        s = np.r_[rng.random(3000) * .5, .5 + rng.random(800) * .5]
        grid, est, lo, hi, w = methods.local_posterior(s, y, n_boot=200)
        thr = methods.acmg_thresholds(grid, lo, hi, w).set_index(['criterion', 'level'])
        self.assertFalse(thr.loc[('BP4', 'Çok güçlü'), 'resolvable'])
        self.assertTrue(np.isnan(thr.loc[('BP4', 'Çok güçlü'), 'threshold']))
        self.assertTrue(thr.loc[('PP3', 'Destekleyici'), 'resolvable'])


if __name__ == '__main__':
    unittest.main()
