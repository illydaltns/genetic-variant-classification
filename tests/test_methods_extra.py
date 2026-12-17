"""Unit tests for the methodological-improvement helpers (synthetic data):
gene-prior reference model, nested CV, prevalence-adjusted PR-AUC, paired multi-metric bootstrap, ECE."""
import unittest

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from src.modeling import core, deep_checks, final_eval, leakage_check, methods, nested_cv


def synthetic(n=480, seed=0):
    rng = np.random.default_rng(seed)
    y = (rng.random(n) < .25).astype(int)
    x = pd.DataFrame({'a': rng.normal(y * 1.5, 1), 'b': rng.normal(0, 1, n),
                      'aaref': rng.choice(core.AA, n), 'aaalt': rng.choice(core.AA, n)})
    return x, y, rng.integers(0, 80, n)


class GenePriorTests(unittest.TestCase):
    def test_seen_gene_uses_smoothed_rate_and_unseen_gene_uses_overall_rate(self):
        genes, y = np.array(['A', 'A', 'A', 'B', 'B']), np.array([1, 1, 0, 0, 0])
        glob = .4
        s = methods.gene_prior_scores(genes, y, ['A', 'B', 'C'])
        np.testing.assert_allclose(s, [(2 + glob) / 4, (0 + glob) / 3, glob])

    def test_prior_ignores_variant_features_and_is_constant_within_gene(self):
        genes, y = np.array(['A'] * 4 + ['B'] * 4), np.array([1, 1, 1, 0, 0, 0, 0, 1])
        s = methods.gene_prior_scores(genes, y, ['A', 'A', 'B', 'B', 'Z', 'Z'])
        self.assertEqual(len(set(s[:2])), 1)
        self.assertEqual(len(set(s[2:4])), 1)
        self.assertGreater(s[0], s[2])


class NestedCVTests(unittest.TestCase):
    def test_outer_folds_are_gene_disjoint_and_cover_every_variant_once(self):
        x, y, g = synthetic()
        folds = nested_cv.outer_splits(x, y, g, n=5, seed=1)
        test_idx = np.concatenate([te for _, te in folds])
        self.assertEqual(sorted(test_idx), list(range(len(y))))
        for tr, te in folds:
            self.assertFalse(set(g[tr]) & set(g[te]))

    def test_threshold_does_not_depend_on_outer_test_labels(self):
        x, y, g = synthetic()
        (tr, te), = nested_cv.outer_splits(x, y, g, n=5, seed=1)[:1]
        xtr, ytr, gtr = x.iloc[tr].reset_index(drop=True), y[tr], g[tr]
        params = nested_cv.tuning.default_params('logistic_regression')
        _, inner_oof, _ = nested_cv.inner_fit('logistic_regression', params, ['a', 'b'], xtr, ytr, gtr, 3)
        self.assertTrue((inner_oof > 0).all())  # every training variant got an inner out-of-fold prediction
        t1, p1, _ = nested_cv.evaluate_outer('logistic_regression', params, ['a', 'b'], xtr, ytr, inner_oof, x.iloc[te], y[te])
        t2, p2, _ = nested_cv.evaluate_outer('logistic_regression', params, ['a', 'b'], xtr, ytr, inner_oof, x.iloc[te], 1 - y[te])
        self.assertEqual(t1, t2)
        np.testing.assert_allclose(p1, p2)
        self.assertEqual(t1, core.mcc_threshold(ytr, inner_oof)[0])


class LeakageFollowupTests(unittest.TestCase):
    def test_adjusted_ap_equals_plain_ap_at_own_prevalence(self):
        rng = np.random.default_rng(2)
        y = (rng.random(400) < .2).astype(int)
        s = rng.normal(y, 1)
        self.assertAlmostEqual(leakage_check.adjusted_ap(y, s, y.mean()), average_precision_score(y, s), places=10)

    def test_adjusted_ap_removes_prevalence_effect(self):
        # same score distribution per class, two different prevalences -> adjusted PR-AUC close, raw PR-AUC not
        rng = np.random.default_rng(3)
        pos, neg = rng.normal(1.5, 1, 4000), rng.normal(0, 1, 16000)
        y_hi = np.r_[np.ones(4000), np.zeros(16000)]
        y_lo = np.r_[np.ones(1000), np.zeros(16000)]
        s_hi, s_lo = np.r_[pos, neg], np.r_[pos[:1000], neg]
        raw = average_precision_score(y_hi, s_hi) - average_precision_score(y_lo, s_lo)
        adj = leakage_check.adjusted_ap(y_hi, s_hi, .2) - leakage_check.adjusted_ap(y_lo, s_lo, .2)
        self.assertGreater(raw, .1)
        self.assertLess(abs(adj), .02)

    def test_paired_metrics_identical_scores_give_zero_difference(self):
        rng = np.random.default_rng(4)
        y = (rng.random(300) < .3).astype(int)
        s = rng.normal(y, 1)
        rows = deep_checks.paired_metrics(y, s, .5, s, .5, n=200)
        self.assertEqual({r['metric'] for r in rows}, {'pr_auc', 'roc_auc', 'mcc', 'sensitivity', 'specificity'})
        for r in rows:
            self.assertEqual(r['diff'], 0)
            self.assertEqual((r['lo'], r['hi']), (0, 0))

    def test_paired_metrics_detects_better_model(self):
        rng = np.random.default_rng(5)
        y = (rng.random(500) < .3).astype(int)
        good, bad = rng.normal(2 * y, 1), rng.normal(.3 * y, 1)
        rows = {r['metric']: r for r in deep_checks.paired_metrics(y, good, 1, bad, .15, n=300)}
        self.assertGreater(rows['roc_auc']['lo'], 0)
        self.assertLess(rows['roc_auc']['p'], .05)


class CalibrationTests(unittest.TestCase):
    def test_ece_zero_for_perfect_calibration_and_large_for_overconfidence(self):
        p = np.repeat(np.linspace(.05, .95, 10), 100)
        y = np.concatenate([np.r_[np.ones(int(round(q * 100))), np.zeros(100 - int(round(q * 100)))]
                            for q in np.linspace(.05, .95, 10)])
        self.assertAlmostEqual(final_eval.ece(y, p), 0, places=6)
        self.assertGreater(final_eval.ece(y, np.where(p > .5, .99, .01)), .1)


if __name__ == '__main__':
    unittest.main()
