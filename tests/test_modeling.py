"""Tests for the chr22 modelling pilot (synthetic data; no network, no real files)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import unittest
from sklearn.metrics import average_precision_score, matthews_corrcoef

from src.modeling import core

ROOT = Path(__file__).resolve().parents[1]


def synthetic(n=400, seed=0):
    rng = np.random.default_rng(seed)
    y = (rng.random(n) < .25).astype(int)
    df = pd.DataFrame({'a': rng.normal(y * 1.5, 1), 'b': rng.normal(0, 1, n), 'label': y,
                       'aaref': rng.choice(core.AA, n), 'aaalt': rng.choice(core.AA, n),
                       'split_group': rng.integers(0, 40, n)})
    df.loc[rng.random(n) < .3, 'b'] = np.nan
    return df



class ModelingTests(unittest.TestCase):
    def test_imputer_fitted_on_training_only(self):
        df = synthetic()
        train = df.iloc[:300].copy()
        test = df.iloc[300:].copy()
        test['b'] = 1000.0  # extreme values in test must not influence the fitted median
        pipe = core.make_pipeline('logistic_regression', ['a', 'b'], True, train.label.to_numpy())
        pipe.fit(train[['a', 'b', 'aaref', 'aaalt']], train.label)
        imp = pipe.named_steps['prep'].named_transformers_['num'].named_steps['impute']
        assert abs(imp.statistics_[1] - train.b.median()) < 1e-12
        assert imp.indicator_ is not None and 1 in imp.indicator_.features_


    def test_missing_indicator_and_onehot_names(self):
        df = synthetic()
        pipe = core.make_pipeline('xgboost', ['a', 'b'], True, df.label.to_numpy())
        pipe.fit(df[['a', 'b', 'aaref', 'aaalt']], df.label)
        names = core.transformed_names(pipe)
        assert any('missingindicator_b' in n for n in names)
        assert sum(n.startswith('cat__aaref_') for n in names) == 20


    def test_metrics_match_sklearn(self):
        rng = np.random.default_rng(1)
        y = rng.integers(0, 2, 200)
        s = np.clip(y * .4 + rng.random(200) * .6, 0, 1)
        m = core.metrics(y, s, .5)
        assert abs(m['pr_auc'] - average_precision_score(y, s)) < 1e-12
        assert abs(m['mcc'] - matthews_corrcoef(y, s >= .5)) < 1e-12
        assert m['tp'] + m['fn'] == y.sum() and m['tn'] + m['fp'] == (y == 0).sum()


    def test_bootstrap_ci_contains_point_and_reproducible(self):
        rng = np.random.default_rng(2)
        y = rng.integers(0, 2, 300)
        s = np.clip(y * .3 + rng.random(300) * .7, 0, 1)
        a, b = core.bootstrap_ci(y, s, .5, n=200), core.bootstrap_ci(y, s, .5, n=200)
        assert a == b
        assert a['pr_auc_lo'] <= average_precision_score(y, s) <= a['pr_auc_hi']


    def test_mcc_threshold_maximises_mcc(self):
        y = np.array([0] * 50 + [1] * 50)
        s = np.r_[np.linspace(0, .3, 50), np.linspace(.2, 1, 50)]
        t, m = core.mcc_threshold(y, s)
        assert m >= matthews_corrcoef(y, s >= .5) - 1e-12


    def test_cv_folds_are_group_disjoint(self):
        from sklearn.model_selection import StratifiedGroupKFold
        df = synthetic()
        for tr, va in StratifiedGroupKFold(5, shuffle=True, random_state=core.SEED).split(df, df.label, df.split_group):
            assert not set(df.split_group.iloc[tr]) & set(df.split_group.iloc[va])


    def test_reproducible_with_fixed_seed(self):
        df = synthetic()
        x, y = df[['a', 'b', 'aaref', 'aaalt']], df.label.to_numpy()
        out = []
        for _ in range(2):
            pipe = core.make_pipeline('lightgbm', ['a', 'b'], True, y)
            pipe.fit(x, y)
            out.append(pipe.predict_proba(x)[:, 1])
        assert np.array_equal(out[0], out[1])


    def test_feature_sets_from_config(self):
        config = json.loads((ROOT / 'configs/feature_groups.json').read_text(encoding='utf-8'))
        sets = core.feature_sets(config)
        high = set(core.high_risk_columns(config))
        assert not high & set(sets['temel+G4+G5'][0])
        assert high <= set(sets['tam+yüksek riskli'][0])
        g = core.group_features(config)
        assert set(sets['temel'][0]) == set(g['G1'] + g['G2'] + g['G3'])
        assert not set(g['G5']) & set(sets['tam−G5'][0])
        assert sets['tam−G2'][1] is False


    @unittest.skipUnless((ROOT / 'data/splits/chr22_final_gene_80_20.parquet').is_file(), 'nihai veri yok')
    def test_real_gene_split_has_no_shared_gene(self):
        from src.modeling.experiments import load_data, check_gene_disjoint
        config = json.loads((ROOT / 'configs/feature_groups.json').read_text(encoding='utf-8'))
        df, splits = load_data(config)
        assert check_gene_disjoint(df, splits['gene']) == (0, 0)


if __name__ == '__main__':
    unittest.main()
