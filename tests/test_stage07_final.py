"""Stage 07 final dataset: gene-disjoint splits, class balance, unique keys, no imputation, parameters."""
import unittest

import numpy as np
import pandas as pd

from src.data_processing import final_dataset as fd

AA = 'ACDEFGHIKLMNPQRSTVWY'


def synthetic(n_genes=40, per_gene=10, seed=0):
    rng = np.random.default_rng(seed)
    config = fd.load_config()
    cols = fd.group_columns(config, include_high_risk=True)
    rows = []
    for g in range(n_genes):
        # a third of the genes are single-class, as in the real data
        p = 0.0 if g % 3 == 0 else 0.35
        for i in range(per_gene):
            ref, alt = rng.choice(list(AA), 2, replace=False)
            in_g = bool(rng.random() < .8)
            passed = in_g and bool(rng.random() < .9)
            row = dict(variant_key=f'22:{g * 1000 + i}:A:G', chrom='22', pos=g * 1000 + i, ref='A', alt='G',
                       label=int(rng.random() < p), stars=int(rng.integers(0, 3)), ClinicalSignificance='x',
                       LastEvaluated='2020', gene=f'GENE{g}', clinvar_gene=f'GENE{g}',
                       missense_genes=[f'GENE{g}'] + ([f'GENE{g + 1}'] if g == 5 and i == 0 else []),
                       transcript=f'ENST{g:05d}.1', protein=f'ENSP{g:05d}.2', aapos=i + 1, aaref=ref, aaalt=alt,
                       canonical='YES', multi_gene=False, missense_transcripts=1,
                       in_gnomad=in_g, gnomad_pass=passed, gnomad_filter='PASS' if passed else ('AC0' if in_g else None),
                       gnomad_af=float(rng.random() * 1e-3) if in_g else np.nan,
                       gnomad_lcr=False if in_g else pd.NA, gnomad_segdup=False if in_g else pd.NA,
                       gnomad_an=1000 if in_g else pd.NA, gnomad_nhomalt=0 if in_g else pd.NA)
            for c in cols:
                if c not in row and not c.startswith('aa_') and c not in ('is_canonical', 'gnomad_log10_af'):
                    row[c] = np.nan if rng.random() < .1 else float(rng.random())
            rows.append(row)
    df = pd.DataFrame(rows)
    for c in ('gnomad_an', 'gnomad_nhomalt'):
        df[c] = df[c].astype('Int64')
    for c in ('gnomad_lcr', 'gnomad_segdup'):
        df[c] = df[c].astype('boolean')
    return df, config


class FinalDatasetTests(unittest.TestCase):
    def setUp(self):
        self.df, self.config = synthetic()

    def test_gene_split_has_no_shared_gene_transcript_or_protein(self):
        out, _, _, ents, groups, _ = fd.build(self.df, self.config)
        for scheme in fd.SCHEMES:
            res = fd.make_splits(out, ents, groups, scheme)['gene']
            self.assertEqual(res['overlap'], dict(gene=0, transcript=0, protein=0, representative_gene=0,
                                                  connected_group=0))
            parts = pd.Series(res['assign'])
            by_gene = out.assign(split=out.variant_key.map(parts)).groupby('gene').split.nunique()
            self.assertTrue((by_gene == 1).all())
        # GENE5 and GENE6 are linked through a multi-gene variant and must share a part
        res = fd.make_splits(out, ents, groups, '80_20')['gene']['assign']
        self.assertEqual(res['22:5000:A:G'], res['22:6000:A:G'])

    def test_class_ratio_is_kept_within_tolerance(self):
        out, _, _, ents, groups, _ = fd.build(self.df, self.config)
        overall = out.label.mean()
        for scheme in fd.SCHEMES:
            splits = fd.make_splits(out, ents, groups, scheme)
            for r in splits['random']['rows']:
                self.assertAlmostEqual(r['pathogenic_share'], overall, delta=.02)
            for r in splits['gene']['rows']:
                self.assertAlmostEqual(r['pathogenic_share'], overall, delta=.10)
            sizes = {r['part']: r['n'] / len(out) for r in splits['gene']['rows']}
            for part, ratio in fd.SCHEMES[scheme]:
                self.assertAlmostEqual(sizes[part], ratio, delta=.08)

    def test_unique_keys_and_every_variant_assigned_once(self):
        out, _, _, ents, groups, _ = fd.build(self.df, self.config)
        self.assertTrue(out.variant_key.is_unique)
        for kind, res in fd.make_splits(out, ents, groups, '70_15_15').items():
            self.assertEqual(set(res['assign']), set(out.variant_key))
            self.assertEqual(sum(r['n'] for r in res['rows']), len(out))
        dup = pd.concat([self.df, self.df.iloc[:1]])
        with self.assertRaises(ValueError):
            fd.build(dup, self.config)

    def test_missing_values_are_not_imputed_and_flagged(self):
        out, features, flags, *_ = fd.build(self.df, self.config)
        self.assertEqual(int(out.gnomad_af.isna().sum()), int(self.df.gnomad_af.isna().sum()))
        self.assertTrue(out.loc[~self.df.in_gnomad.values, 'gnomad_log10_af'].isna().all())
        for flag in flags:
            col = flag[len('missing__'):]
            self.assertTrue((out[flag] == out[col].isna().astype('int8')).all())
        self.assertIn('missing__gnomad_af', flags)

    def test_parameters_change_output(self):
        base, f_base, *_ = fd.build(self.df, self.config)
        high, f_high, *_ = fd.build(self.df, self.config, include_high_risk=True)
        self.assertNotIn('ClinPred_score', f_base)
        self.assertIn('ClinPred_score', f_high)
        self.assertGreater(len(high.columns), len(base.columns))
        passonly, *_ = fd.build(self.df, self.config, af_pass_only=True)
        filtered = (self.df.in_gnomad & ~self.df.gnomad_pass).values
        self.assertTrue(filtered.any())
        self.assertTrue(base.loc[filtered, 'gnomad_af'].notna().all())
        self.assertTrue(passonly.loc[filtered, 'gnomad_af'].isna().all())
        self.assertTrue((passonly.loc[filtered, 'gnomad_pass'] == 0).all())
        a = fd.make_splits(base, *fd.build(self.df, self.config)[3:5], '80_20')['random']['assign']
        b = fd.make_splits(base, *fd.build(self.df, self.config)[3:5], '80_20', seed=7)['random']['assign']
        self.assertNotEqual(a, b)

    def test_derived_amino_acid_features(self):
        df = self.df.iloc[:2].copy()
        df['aaref'], df['aaalt'] = ['G', 'K'], ['P', 'E']
        out = fd.add_derived(df)
        self.assertAlmostEqual(out.aa_volume_diff.iloc[0], 112.7 - 60.1)
        self.assertEqual(out.aa_to_proline.tolist(), [1, 0])
        self.assertEqual(out.aa_from_glycine.tolist(), [1, 0])
        self.assertEqual(out.aa_charge_change.tolist(), [0, -2])
        self.assertEqual(out.aa_polarity_change.tolist(), [0, 0])


if __name__ == '__main__':
    unittest.main()
