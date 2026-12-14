"""Tests for the G4 leakage audit (risk table, feature sets, temporal split)."""
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from src.modeling import leakage

ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / 'configs/feature_groups.json').read_text(encoding='utf-8'))


class LeakageTests(unittest.TestCase):
    def test_every_g4_column_has_a_risk_and_source(self):
        risk = leakage.risk_table(CONFIG)
        self.assertTrue(risk.source.str.len().gt(10).all())
        self.assertTrue(set(risk.new_risk) <= {'Düşük', 'Orta', 'Yüksek', 'Belirsiz'})

    def test_new_low_and_medium_sets_exclude_high_and_unverified(self):
        sets = leakage.feature_sets(CONFIG)
        r = leakage.columns_by_new_risk()
        for name in ('b: a + Düşük', 'c: a + Düşük + Orta'):
            self.assertFalse(set(sets[name]) & set(r['Yüksek'] + r['Belirsiz']))
        self.assertFalse(set(sets['a: temel+G5 (G4 yok)']) & {c for cols in r.values() for c in cols})
        self.assertNotIn('BayesDel_noAF_score', sets['e1: d − BayesDel_noAF'])
        self.assertNotIn('DEOGEN2_score', sets['e2: d − DEOGEN2'])

    def test_temporal_split_is_gene_disjoint(self):
        df = pd.DataFrame({'split_group': [1, 1, 2, 3, 3, 4], 'gene': list('aabccd')})
        new = np.array([True, False, False, False, True, False])
        s = leakage.temporal_split(df, new)
        self.assertEqual(list(s), ['test', 'drop', 'train', 'drop', 'test', 'train'])
        self.assertFalse(set(df.split_group[s == 'train']) & set(df.split_group[s == 'test']))


if __name__ == '__main__':
    unittest.main()
