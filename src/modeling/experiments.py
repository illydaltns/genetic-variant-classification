"""Run the chr22 pilot experiments: models x feature sets x split protocols, ablation,
high-risk reference, rare-variant subset, a configuration comparable with the team pilot,
SHAP (XGBoost TreeSHAP via pred_contribs) and figures/tables/report/manifest.
"""
import argparse
from importlib.metadata import version
import json
import logging
import platform
import time

import numpy as np
import pandas as pd

from ..data_processing.clinvar_io import ROOT, sha
from ..utils.resource_monitor import ResourceMonitor, atomic_json
from . import core

FINAL = ROOT/'data/final/chr22_final_dataset.parquet'
INTEGRATED = ROOT/'data/processed/pilot_chr22_integrated.parquet'
SPLITS = {'gene': ROOT/'data/splits/chr22_final_gene_80_20.parquet',
          'random': ROOT/'data/splits/chr22_final_random_80_20.parquet'}
CONFIG = ROOT/'configs/feature_groups.json'
TABLES = ROOT/'reports/tables/modeling'
FIGURES = ROOT/'reports/figures/modeling'
REPORT = ROOT/'reports/eda/modeling/MODELLEME_PILOT_RAPORU.md'
MANIFEST = ROOT/'reports/manifests/modeling_pilot_manifest.json'
LOGS = ROOT/'logs'
PROTOCOL_NAMES = {'gene': 'Gen bazlı 80/20', 'random': 'Rastgele katmanlı 80/20'}
ALL_MODELS = ['dummy_most_frequent', 'dummy_stratified', 'logistic_regression', 'random_forest', 'lightgbm', 'xgboost']
LEARNED = ['logistic_regression', 'random_forest', 'lightgbm', 'xgboost']
RARE_AF = 1e-3
TEAM_SET = ['GERP++_RS', 'phyloP100way_vertebrate', 'phastCons100way_vertebrate', 'SiPhy_29way_logOdds',
            'gnomad_log10_af']


def load_data(config):
    df = pd.read_parquet(FINAL)
    high = core.high_risk_columns(config)
    integ = pd.read_parquet(INTEGRATED, columns=['variant_key'] + high)
    if set(integ.variant_key) != set(df.variant_key):
        raise ValueError('Yüksek riskli skorların alındığı entegre tablo ile nihai veri seti aynı kohort değil.')
    df = df.merge(integ, on='variant_key', how='left', validate='one_to_one')
    splits = {}
    for name, path in SPLITS.items():
        s = pd.read_parquet(path).set_index('variant_key')
        splits[name] = df.variant_key.map(s.split).to_numpy()
        if pd.isna(splits[name]).any():
            raise ValueError(f'{name} bölmesinde atanmamış varyant var')
    return df, splits


def check_gene_disjoint(df, split):
    tr, te = set(df.loc[split == 'train', 'split_group']), set(df.loc[split == 'test', 'split_group'])
    gtr, gte = set(df.loc[split == 'train', 'gene']), set(df.loc[split == 'test', 'gene'])
    return len(tr & te), len(gtr & gte)


def run_one(model, numeric, use_cat, df, split, grouped, with_cv=True):
    tr, te = split == 'train', split == 'test'
    cols = list(numeric) + (core.CATEGORICAL if use_cat else [])
    x_tr, x_te = df.loc[tr, cols].reset_index(drop=True), df.loc[te, cols].reset_index(drop=True)
    y_tr, y_te = df.label.to_numpy()[tr], df.label.to_numpy()[te]
    groups = df.split_group.to_numpy()[tr]
    if with_cv and model in LEARNED:
        t_cv, mcc_cv, _ = core.cv_threshold(model, numeric, use_cat, x_tr, y_tr, groups, grouped)
    else:
        t_cv, mcc_cv = 0.5, np.nan
    pipe = core.make_pipeline(model, numeric, use_cat, y_tr)
    pipe.fit(x_tr, y_tr)
    scores = pipe.predict_proba(x_te)[:, 1]
    return pipe, scores, y_te, t_cv, mcc_cv


def row_for(protocol, set_name, kind, model, numeric, scores, y, t_cv, mcc_cv, n_boot, pipe):
    m05 = core.metrics(y, scores, 0.5)
    mcv = core.metrics(y, scores, t_cv)
    ci = core.bootstrap_ci(y, scores, t_cv, n=n_boot)
    row = dict(protocol=protocol, feature_set=set_name, kind=kind, model=model, model_name=core.MODEL_NAMES[model],
               n_input_columns=len(numeric), n_model_features=len(core.transformed_names(pipe)),
               n_test=len(y), test_pathogenic=int(y.sum()), prevalence=float(y.mean()), cv_threshold=t_cv,
               cv_mcc_train=mcc_cv, **{f'{k}': v for k, v in mcv.items()},
               **{f'{k}_at_0.5': v for k, v in m05.items() if k not in ('threshold',)}, **ci)
    return row


def shap_values(pipe, df, split, numeric, use_cat, group_of):
    import xgboost as xgb
    cols = list(numeric) + (core.CATEGORICAL if use_cat else [])
    x_te = df.loc[split == 'test', cols].reset_index(drop=True)
    xt = pipe.named_steps['prep'].transform(x_te)
    names = core.transformed_names(pipe)
    contrib = pipe.named_steps['model'].get_booster().predict(xgb.DMatrix(np.asarray(xt, dtype=float)),
                                                               pred_contribs=True)[:, :-1]
    frame = pd.DataFrame({'feature': names, 'mean_abs_shap': np.abs(contrib).mean(axis=0)})

    def base(n):
        n = n.split('__', 1)[1]
        if n.startswith('missingindicator_'):
            return n[len('missingindicator_'):], True
        if n.startswith(('aaref_', 'aaalt_')):
            return n.split('_', 1)[0], False
        return n, False
    frame['base'] = [base(n)[0] for n in names]
    frame['is_missing_indicator'] = [base(n)[1] for n in names]
    frame['group'] = [group_of.get(b, 'G2' if b in core.CATEGORICAL else '?') for b in frame.base]
    return frame.sort_values('mean_abs_shap', ascending=False), contrib, xt, names


def team_comparable(config, n_boot):
    """Team pilot configuration: no star threshold, PASS-only AF, gene-grouped 70/15/15 (train vs test),
    team feature set (4 conservation scores + amino acids + log10 AF + missingness)."""
    from ..data_processing import final_dataset as fd
    integrated, _ = fd.cohort(0)
    out, _, _, ents, groups, _ = fd.build(integrated, fd.load_config(), af_pass_only=True)
    res = fd.make_splits(out, ents, groups, '70_15_15')['gene']
    split = out.variant_key.map(res['assign']).to_numpy()
    rows = []
    sets = {'ekip seti (korunmuşluk + aa + log AF)': TEAM_SET, 'temel+G4+G5': core.feature_sets(config)['temel+G4+G5'][0]}
    for set_name, numeric in sets.items():
        for model in LEARNED:
            pipe, scores, y, t_cv, mcc_cv = run_one(model, numeric, True, out, split, True)
            rows.append(row_for('Ekip uyumlu (0 yıldız, PASS AF, gen 70/15/15)', set_name, 'karşılaştırma', model,
                                numeric, scores, y, t_cv, mcc_cv, n_boot, pipe))
    info = dict(n=len(out), train=int((split == 'train').sum()), test=int((split == 'test').sum()),
                test_pathogenic=int(out.label[split == 'test'].sum()), groups=int(out.split_group.nunique()))
    return pd.DataFrame(rows), info


def main(n_boot=1000, skip_team=False, quick=False):
    LOGS.mkdir(exist_ok=True)
    logging.basicConfig(filename=LOGS/'modeling.log', encoding='utf-8', level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    config = json.loads(CONFIG.read_text(encoding='utf-8'))
    df, splits = load_data(config)
    sets = core.feature_sets(config)
    group_of = {c: g for g, cols in core.group_features(config, include_high_risk=True).items() for c in cols}
    disjoint = {p: check_gene_disjoint(df, s) for p, s in splits.items()}
    if disjoint['gene'] != (0, 0):
        raise ValueError(f'Gen bazlı bölmede kesişim: {disjoint["gene"]}')
    rows, curves, timings = [], {}, {}
    shap_frame = None
    t0 = time.time()
    with ResourceMonitor(LOGS/'modeling_checkpoint.json') as monitor:
        for protocol, split in splits.items():
            for set_name, (numeric, use_cat, kind) in sets.items():
                models = ALL_MODELS if kind == 'AS3' else LEARNED
                if quick:
                    models = [m for m in models if m in ('dummy_stratified', 'logistic_regression', 'xgboost')]
                for model in models:
                    start = time.time()
                    pipe, scores, y, t_cv, mcc_cv = run_one(model, numeric, use_cat, df, split, protocol == 'gene')
                    rows.append(row_for(protocol, set_name, kind, model, numeric, scores, y, t_cv, mcc_cv, n_boot, pipe))
                    timings[f'{protocol}|{set_name}|{model}'] = round(time.time() - start, 2)
                    if set_name == 'temel+G4+G5':
                        curves[(protocol, model)] = (y, scores)
                        if model == 'xgboost' and protocol == 'gene':
                            shap_frame, contrib, xt, names = shap_values(pipe, df, split, numeric, use_cat, group_of)
                        if protocol == 'gene':
                            te = split == 'test'
                            af = df.gnomad_af.to_numpy()[te]
                            rare = ~np.isnan(af) & (af < RARE_AF)
                            m = core.metrics(y[rare], scores[rare], rows[-1]['cv_threshold'])
                            rows.append(dict(protocol='gene_rare', feature_set=set_name, kind='nadir alt küme',
                                             model=model, model_name=core.MODEL_NAMES[model], n_test=int(rare.sum()),
                                             test_pathogenic=int(y[rare].sum()), prevalence=float(y[rare].mean()),
                                             cv_threshold=rows[-1]['cv_threshold'], **m))
                    logging.info('%s %s %s done', protocol, set_name, model)
                    print(f'{protocol:6s} {set_name:22s} {model:20s} PR-AUC {rows[-1 if rows[-1]["protocol"] != "gene_rare" else -2]["pr_auc"]:.3f}', flush=True)
        team, team_info = (pd.DataFrame(), {}) if skip_team else team_comparable(config, n_boot)
    results = pd.DataFrame(rows)
    results.to_csv(TABLES/'results_all.csv', index=False)
    if len(team):
        team.to_csv(TABLES/'team_comparable.csv', index=False)
    if shap_frame is not None:
        shap_frame.to_csv(TABLES/'shap_xgboost_gene_full.csv', index=False)
    from . import reporting
    figs = reporting.figures(results, curves, shap_frame, FIGURES)
    summary = reporting.write_report(results, team, team_info, shap_frame, disjoint, df, splits, n_boot, figs, REPORT,
                                     TABLES)
    manifest = dict(stage='modelleme pilotu', seed=core.SEED, bootstrap=n_boot, rare_af_upper_exclusive=RARE_AF,
                    inputs={p.relative_to(ROOT).as_posix(): sha(p) for p in [FINAL, INTEGRATED, CONFIG, *SPLITS.values()]},
                    feature_sets={k: dict(columns=v[0], categorical=core.CATEGORICAL if v[1] else [], kind=v[2])
                                  for k, v in sets.items()},
                    models=ALL_MODELS, gene_split_overlap=dict(groups=disjoint['gene'][0], genes=disjoint['gene'][1]),
                    random_split_shared_genes=disjoint['random'][1],
                    threshold_rule='Eğitim bölümünde 5 katlı (gen bazlı protokolde gen gruplu) çapraz doğrulama ile MCC en yüksek eşik; ayrıca 0,5',
                    preprocessing='Pipeline: medyan doldurma + eksiklik göstergesi (yalnız eğitime fit), LR için standartlaştırma, amino asitler one-hot',
                    class_weighting='LR balanced, RF balanced_subsample, LightGBM/XGBoost scale_pos_weight = benign/patojenik (eğitim)',
                    hyperparameter_search=False, team_comparable=team_info, summary=summary,
                    software=dict(python=platform.python_version(), **{p: version(p) for p in
                                  ('scikit-learn', 'lightgbm', 'xgboost', 'numpy', 'pandas')}),
                    runtime_seconds=round(time.time() - t0, 1), timings=timings, resources=monitor.results(ROOT))
    atomic_json(MANIFEST, manifest)
    return manifest


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bootstrap', type=int, default=1000)
    p.add_argument('--skip-team', action='store_true')
    p.add_argument('--quick', action='store_true')
    a = p.parse_args()
    main(a.bootstrap, a.skip_team, a.quick)
