"""Tests for the hyperparameter tuning stage (synthetic data)."""
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from src.modeling import core, tuning

ROOT = Path(__file__).resolve().parents[1]


def synthetic(n=600, seed=0):
    rng = np.random.default_rng(seed)
    y = (rng.random(n) < .25).astype(int)
    df = pd.DataFrame({'a': rng.normal(y * 1.5, 1), 'b': rng.normal(0, 1, n), 'label': y,
                       'aaref': rng.choice(core.AA, n), 'aaalt': rng.choice(core.AA, n),
                       'split_group': rng.integers(0, 120, n)})
    df.loc[rng.random(n) < .3, 'b'] = np.nan
    return df


class TuningTests(unittest.TestCase):
    def test_random_grouped_split_is_disjoint_and_balanced(self):
        df = synthetic()
        s = tuning.random_grouped_split(df, 7)
        parts = [set(df.split_group[s == p]) for p in ('train', 'validation', 'test')]
        self.assertFalse(parts[0] & parts[1] or parts[0] & parts[2] or parts[1] & parts[2])
        self.assertAlmostEqual((s == 'train').mean(), .70, delta=.05)
        self.assertFalse(np.array_equal(s, tuning.random_grouped_split(df, 8)))
        self.assertTrue(np.array_equal(s, tuning.random_grouped_split(df, 7)))

    def test_preprocessing_fitted_on_training_rows_only(self):
        df = synthetic()
        tr, ev = df.iloc[:400], df.iloc[400:].copy()
        ev['b'] = 1e6
        pipe, _, _ = tuning.fit_predict('logistic_regression', tuning.default_params('logistic_regression'), ['a', 'b'],
                                        True, tr[['a', 'b', 'aaref', 'aaalt']], tr.label.to_numpy(),
                                        [ev[['a', 'b', 'aaref', 'aaalt']]])
        imp = pipe.named_steps['prep'].named_transformers_['num'].named_steps['impute']
        self.assertAlmostEqual(imp.statistics_[1], tr.b.median())

    def test_early_stopping_sets_tree_count_and_fixed_refit(self):
        df = synthetic()
        cols = ['a', 'b', 'aaref', 'aaalt']
        x, y = df[cols], df.label.to_numpy()
        p = dict(tuning.default_params('xgboost'), n_estimators=500)
        _, _, trees = tuning.fit_predict('xgboost', p, ['a', 'b'], True, x.iloc[:400], y[:400], [x.iloc[400:]],
                                         x.iloc[400:500], y[400:500])
        self.assertTrue(1 <= trees <= 500)
        self.assertEqual(tuning.fixed_params('xgboost', p, trees)['n_estimators'], trees)

    def test_tuning_is_reproducible(self):
        df = synthetic()
        split = tuning.random_grouped_split(df, 3)
        a = tuning.tune('lightgbm', ['a', 'b'], df, split, 3)
        b = tuning.tune('lightgbm', ['a', 'b'], df, split, 3)
        self.assertEqual(a[0], b[0])
        self.assertAlmostEqual(a[1].value, b[1].value)

    def test_main_set_uses_only_low_and_medium_risk_tools(self):
        config = json.loads((ROOT / 'configs/feature_groups_v2.json').read_text(encoding='utf-8'))
        main = set(tuning.feature_sets(config)['temel+G4+G5'][0])
        risk = config['groups']['G4']['columns_by_risk']
        self.assertFalse(main & set(risk['Yüksek'] + risk['Belirsiz']))
        self.assertTrue(set(risk['Düşük'] + risk['Orta']) <= main)


if __name__ == '__main__':
    unittest.main()
