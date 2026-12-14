"""Hyperparameter tuning on the gene-disjoint 70/15/15 split (chr22 pilot).

Tuning uses only train (fit) and validation (score); the test part is used once at the end.
Feature set: the main set recommended by the leakage audit (configs/feature_groups_v2.json:
G1-G3 + G5 + G4 low/medium risk). Optuna TPE, seed 2026; objective = validation PR-AUC,
ties broken by validation MCC. Early stopping for LightGBM/XGBoost uses the validation part only.

    python -X utf8 -m src.modeling.tuning [--trials 60] [--bootstrap 1000] [--repeats 5]
"""
import argparse
from collections import Counter, defaultdict
from importlib.metadata import version
import json
import logging
import time

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, matthews_corrcoef
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline

from ..data_processing.clinvar_io import ROOT, sha
from ..data_processing.stage_common import dec, fmt
from ..utils.resource_monitor import atomic_json
from . import core
from .experiments import load_data, check_gene_disjoint

CONFIG2 = ROOT/'configs/feature_groups_v2.json'
SPLIT_FILES = {'gene': ROOT/'data/splits/chr22_final_gene_70_15_15.parquet',
               'random': ROOT/'data/splits/chr22_final_random_70_15_15.parquet'}
CLINVAR2020 = ROOT/'data/interim/dbnsfp/dbnsfp41a_clinvar20200609_chr22.parquet'
TABLES = ROOT/'reports/tables/modeling'
FIGURES = ROOT/'reports/figures/modeling'
REPORT = ROOT/'reports/eda/modeling/HIPERPARAMETRE_AYARI_RAPORU.md'
PARAMS = ROOT/'reports/manifests/tuned_best_params.json'
MANIFEST = ROOT/'reports/manifests/tuning_manifest.json'
MODELS = ['logistic_regression', 'random_forest', 'lightgbm', 'xgboost']
BOOSTED = ('lightgbm', 'xgboost')
PARTS = (('train', .70), ('validation', .15), ('test', .15))
MAX_TREES = 3000
ES_ROUNDS = 100


# ---------------------------------------------------------------- feature sets
def groups_v2(config):
    g = {gid: list(config['groups'][gid].get('columns', [])) for gid in core.GROUP_ORDER if gid != 'G4'}
    risk = config['groups']['G4']['columns_by_risk']
    g['G4'] = risk['Düşük'] + risk['Orta']
    return g


def feature_sets(config):
    g = groups_v2(config)
    base = g['G1'] + g['G2'] + g['G3']
    main_set = base + g['G4'] + g['G5']
    sets = {'temel': (base, True, 'AS1'), 'temel+G4': (base + g['G4'], True, 'AS1'),
            'temel+G5': (base + g['G5'], True, 'AS1'), 'temel+G4+G5': (main_set, True, 'ana')}
    for gid in core.GROUP_ORDER:
        sets[f'ana−{gid}'] = ([c for c in main_set if c not in g[gid]], gid != 'G2', 'ablation')
    return sets


# ---------------------------------------------------------------- models
def default_params(model):
    """Untuned settings = those of the earlier modelling pilot (core.estimator)."""
    return {'logistic_regression': dict(C=1.0, class_weight='balanced'),
            'random_forest': dict(n_estimators=500, min_samples_leaf=2, max_features='sqrt', max_depth=None,
                                  class_weight='balanced_subsample'),
            'lightgbm': dict(n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=20, subsample=0.8,
                             colsample_bytree=0.8, reg_lambda=0.0, reg_alpha=0.0, balance=True),
            'xgboost': dict(n_estimators=300, learning_rate=0.05, max_depth=5, min_child_weight=1.0, subsample=0.8,
                            colsample_bytree=0.8, reg_lambda=1.0, reg_alpha=0.0, gamma=0.0, balance=True)}[model]


def suggest(trial, model):
    if model == 'logistic_regression':
        return dict(C=trial.suggest_float('C', 1e-3, 10, log=True),
                    class_weight=trial.suggest_categorical('class_weight', ['balanced', None]))
    if model == 'random_forest':
        depth = trial.suggest_categorical('max_depth', [None, 4, 6, 8, 12, 16, 24])
        return dict(n_estimators=trial.suggest_int('n_estimators', 200, 800, step=100), max_depth=depth,
                    min_samples_leaf=trial.suggest_int('min_samples_leaf', 1, 20, log=True),
                    max_features=trial.suggest_categorical('max_features', ['sqrt', 'log2', 0.2, 0.35, 0.5]),
                    class_weight=trial.suggest_categorical('class_weight', ['balanced_subsample', None]))
    common = dict(learning_rate=trial.suggest_float('learning_rate', 0.01, 0.2, log=True),
                  subsample=trial.suggest_float('subsample', 0.5, 1.0),
                  colsample_bytree=trial.suggest_float('colsample_bytree', 0.3, 1.0),
                  reg_lambda=trial.suggest_float('reg_lambda', 1e-3, 10, log=True),
                  reg_alpha=trial.suggest_float('reg_alpha', 1e-3, 10, log=True),
                  balance=trial.suggest_categorical('balance', [True, False]), n_estimators=MAX_TREES)
    if model == 'lightgbm':
        return dict(common, num_leaves=trial.suggest_int('num_leaves', 4, 128, log=True),
                    min_child_samples=trial.suggest_int('min_child_samples', 5, 100, log=True))
    return dict(common, max_depth=trial.suggest_int('max_depth', 2, 10),
                min_child_weight=trial.suggest_float('min_child_weight', 0.5, 20, log=True),
                gamma=trial.suggest_float('gamma', 1e-3, 5, log=True))


def make_estimator(model, params, y_train, early_stopping=False):
    p = dict(params)
    ratio = float((y_train == 0).sum()) / max(int((y_train == 1).sum()), 1)
    if model == 'logistic_regression':
        from sklearn.linear_model import LogisticRegression
        return LogisticRegression(C=p['C'], class_weight=p['class_weight'], max_iter=5000, random_state=core.SEED)
    if model == 'random_forest':
        from sklearn.ensemble import RandomForestClassifier
        return RandomForestClassifier(**p, random_state=core.SEED, n_jobs=core.JOBS)
    spw = ratio if p.pop('balance') else 1.0
    if model == 'lightgbm':
        from lightgbm import LGBMClassifier
        return LGBMClassifier(**p, subsample_freq=1, scale_pos_weight=spw, random_state=core.SEED, n_jobs=core.JOBS,
                              deterministic=True, force_col_wise=True, verbosity=-1)
    from xgboost import XGBClassifier
    return XGBClassifier(**p, scale_pos_weight=spw, tree_method='hist', eval_metric='aucpr', random_state=core.SEED,
                         n_jobs=core.JOBS, verbosity=0, early_stopping_rounds=ES_ROUNDS if early_stopping else None)


def fit_predict(model, params, numeric, use_cat, x_tr, y_tr, x_eval_list, x_val=None, y_val=None):
    """Fit preprocessing on training rows only, fit the model (early stopping on the validation part
    when x_val is given), return (fitted pipeline, list of predictions, used number of trees)."""
    cat = core.CATEGORICAL if use_cat else []
    prep = core.preprocessor(numeric, cat, scale=model == 'logistic_regression')
    xt = prep.fit_transform(x_tr, y_tr)
    es = x_val is not None and model in BOOSTED
    est = make_estimator(model, params, y_tr, early_stopping=es)
    trees = None
    if es and model == 'lightgbm':
        import lightgbm as lgb
        est.fit(xt, y_tr, eval_set=[(prep.transform(x_val), y_val)], eval_metric='average_precision',
                callbacks=[lgb.early_stopping(ES_ROUNDS, verbose=False)])
        trees = int(est.best_iteration_)
    elif es:
        est.fit(xt, y_tr, eval_set=[(prep.transform(x_val), y_val)], verbose=False)
        trees = int(est.best_iteration) + 1
    else:
        est.fit(xt, y_tr)
    pipe = Pipeline([('prep', prep), ('model', est)])
    preds = []
    for x in x_eval_list:
        if es and model == 'lightgbm':
            preds.append(est.predict_proba(prep.transform(x), num_iteration=trees)[:, 1])
        elif es:
            preds.append(est.predict_proba(prep.transform(x), iteration_range=(0, trees))[:, 1])
        else:
            preds.append(pipe.predict_proba(x)[:, 1])
    return pipe, preds, trees


def fixed_params(model, params, trees):
    """Parameters for refits without early stopping: tree count fixed to the validation best."""
    p = dict(params)
    if model in BOOSTED and trees:
        p['n_estimators'] = trees
    return p


# ---------------------------------------------------------------- splits
def random_grouped_split(df, seed, parts=PARTS):
    """Gene-disjoint split with a random component order (for repeated splits): components are
    visited in random order and each goes to the part whose class targets it fills best."""
    rng = np.random.default_rng(seed)
    members = defaultdict(list)
    for i, (g, l) in enumerate(zip(df.split_group, df.label)):
        members[g].append((i, l))
    totals = Counter(df.label)
    targets = {p: {l: frac * totals[l] for l in (0, 1)} for p, frac in parts}
    counts = {p: Counter() for p, _ in parts}
    order = list(members)
    rng.shuffle(order)
    out = np.empty(len(df), dtype=object)
    for g in order:
        add = Counter(l for _, l in members[g])
        best = min(targets, key=lambda p: sum((add[l] ** 2 + 2 * add[l] * (counts[p][l] - targets[p][l]))
                                                / max(targets[p][l], 1) for l in (0, 1)))
        counts[best].update(add)
        for i, _ in members[g]:
            out[i] = best
    return out


def frames(df, split, cols):
    sel = {p: split == p for p in ('train', 'validation', 'test')}
    x = {p: df.loc[m, cols].reset_index(drop=True) for p, m in sel.items()}
    y = {p: df.label.to_numpy()[m] for p, m in sel.items()}
    return x, y, sel


# ---------------------------------------------------------------- tuning
def tune(model, numeric, df, split, n_trials, seed=core.SEED):
    import optuna
    optuna.logging.set_verbosity(optuna.logging.WARNING)
    cols = list(numeric) + core.CATEGORICAL
    x, y, _ = frames(df, split, cols)

    def objective(trial):
        params = suggest(trial, model)
        _, (pv,), trees = fit_predict(model, params, numeric, True, x['train'], y['train'], [x['validation']],
                                      x['validation'], y['validation'])
        t, m = core.mcc_threshold(y['validation'], pv)
        trial.set_user_attr('mcc', m)
        trial.set_user_attr('trees', trees)
        return float(average_precision_score(y['validation'], pv))

    sampler = optuna.samplers.TPESampler(seed=seed)
    study = optuna.create_study(direction='maximize', sampler=sampler)
    start = {k: v for k, v in default_params(model).items() if k != 'n_estimators' or model == 'random_forest'}
    start.update({k: max(v, 1e-3) for k, v in start.items() if k in ('reg_lambda', 'reg_alpha', 'gamma')})
    study.enqueue_trial(start)
    study.optimize(objective, n_trials=n_trials)
    trials = [t for t in study.trials if t.value is not None]
    best = max(trials, key=lambda t: (round(t.value, 4), t.user_attrs['mcc']))
    params = suggest(optuna.trial.FixedTrial(best.params), model)
    history = pd.DataFrame([dict(model=model, trial=t.number, val_pr_auc=t.value, val_mcc=t.user_attrs['mcc'],
                                 trees=t.user_attrs.get('trees'), **{f'p_{k}': v for k, v in t.params.items()})
                            for t in trials])
    return params, best, history


def grouped_cv(model, params, numeric, df, split, seed=core.SEED, folds=5):
    """Gene-grouped 5-fold CV inside the training part (consistency check, no early stopping)."""
    cols = list(numeric) + core.CATEGORICAL
    tr = split == 'train'
    x, y, g = df.loc[tr, cols].reset_index(drop=True), df.label.to_numpy()[tr], df.split_group.to_numpy()[tr]
    out = []
    for a, b in StratifiedGroupKFold(folds, shuffle=True, random_state=seed).split(x, y, g):
        _, (p,), _ = fit_predict(model, params, numeric, True, x.iloc[a], y[a], [x.iloc[b]])
        out.append(average_precision_score(y[b], p))
    return float(np.mean(out)), float(np.std(out))


def evaluate(model, params, numeric, use_cat, df, split, n_boot, extra_mask=None):
    """Fit on train, choose the MCC-optimal threshold on validation, score the test part once."""
    cols = list(numeric) + (core.CATEGORICAL if use_cat else [])
    x, y, sel = frames(df, split, cols)
    _, (pv, pt), _ = fit_predict(model, params, numeric, use_cat, x['train'], y['train'], [x['validation'], x['test']])
    t, val_mcc = core.mcc_threshold(y['validation'], pv)
    row = dict(val_pr_auc=float(average_precision_score(y['validation'], pv)), val_mcc=val_mcc,
               n_test=len(pt), test_pathogenic=int(y['test'].sum()), **core.metrics(y['test'], pt, t))
    if n_boot:
        row.update(core.bootstrap_ci(y['test'], pt, t, n=n_boot))
    sub = None
    if extra_mask is not None:
        m = extra_mask[sel['test']]
        sub = dict(n_test=int(m.sum()), test_pathogenic=int(y['test'][m].sum()), **core.metrics(y['test'][m], pt[m], t))
        if n_boot:
            sub.update(core.bootstrap_ci(y['test'][m], pt[m], t, n=n_boot))
    return row, sub, (y['test'], pt)


# ---------------------------------------------------------------- main
def main(n_trials=60, n_boot=1000, repeats=5):
    t0 = time.time()
    logging.basicConfig(filename=ROOT/'logs/tuning.log', encoding='utf-8', level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')
    config = json.loads(CONFIG2.read_text(encoding='utf-8'))
    df, _ = load_data(config)
    splits = {}
    for kind, path in SPLIT_FILES.items():
        s = pd.read_parquet(path).set_index('variant_key')
        splits[kind] = df.variant_key.map(s.split).to_numpy()
    for a, b in (('train', 'validation'), ('validation', 'test'), ('train', 'test')):
        ga = set(df.split_group[splits['gene'] == a]); gb = set(df.split_group[splits['gene'] == b])
        if ga & gb:
            raise ValueError(f'Gen bazlı 70/15/15 bölmesinde {a}/{b} kesişimi var')
    new = ~df.variant_key.isin(set(pd.read_parquet(CLINVAR2020).variant_key)).to_numpy()
    sets = feature_sets(config)
    main_cols = sets['temel+G4+G5'][0]
    best, histories, cv_rows = {}, [], []
    for model in MODELS:
        start = time.time()
        params, trial, hist = tune(model, main_cols, df, splits['gene'], n_trials)
        trees = trial.user_attrs.get('trees')
        best[model] = dict(params=fixed_params(model, params, trees), val_pr_auc=trial.value,
                           val_mcc=trial.user_attrs['mcc'], trial=trial.number, trees_early_stopping=trees,
                           seconds=round(time.time() - start, 1))
        histories.append(hist)
        dflt = default_params(model)
        for name, p in (('ayarlı', best[model]['params']), ('ayarsız', dflt)):
            m, s = grouped_cv(model, p, main_cols, df, splits['gene'])
            cv_rows.append(dict(model=model, setting=name, cv_pr_auc_mean=m, cv_pr_auc_std=s))
        print(f'{model:20s} en iyi doğrulama PR-AUC {trial.value:.3f} (deneme {trial.number}, {best[model]["seconds"]} sn)', flush=True)
    atomic_json(PARAMS, best)
    pd.concat(histories).to_csv(TABLES/'tuned_optuna_history.csv', index=False)
    pd.DataFrame(cv_rows).to_csv(TABLES/'tuned_cv_consistency.csv', index=False)

    rows, sub_rows, curves = [], [], {}
    for set_name, (numeric, use_cat, kind) in sets.items():
        for model in MODELS:
            for setting, p in (('ayarlı', best[model]['params']), ('ayarsız', default_params(model))):
                for protocol in ('gene', 'random'):
                    if protocol == 'random' and set_name != 'temel+G4+G5':
                        continue
                    mask = new if protocol == 'gene' and set_name == 'temel+G4+G5' else None
                    row, sub, (y, s) = evaluate(model, p, numeric, use_cat, df, splits[protocol], n_boot, mask)
                    base = dict(feature_set=set_name, kind=kind, model=model, model_name=core.MODEL_NAMES[model],
                                setting=setting, protocol=protocol)
                    rows.append({**base, **row})
                    if sub:
                        sub_rows.append({**base, **sub})
                    if set_name == 'temel+G4+G5' and protocol == 'gene':
                        curves[(model, setting)] = (y, s)
            print(f'{set_name:14s} {model:20s} tamam', flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(TABLES/'tuned_results.csv', index=False)
    pd.DataFrame(sub_rows).to_csv(TABLES/'tuned_post2020_subset.csv', index=False)

    rep_rows = []
    for r in range(repeats):
        seed = core.SEED + 1 + r
        split = random_grouped_split(df, seed)
        for model in MODELS:
            for setting, p in (('ayarlı', best[model]['params']), ('ayarsız', default_params(model))):
                row, _, _ = evaluate(model, p, main_cols, True, df, split, 0)
                rep_rows.append(dict(repeat=r + 1, seed=seed, model=model, model_name=core.MODEL_NAMES[model],
                                     setting=setting, n_test=row['n_test'], test_pathogenic=row['test_pathogenic'],
                                     pr_auc=row['pr_auc'], mcc=row['mcc'], roc_auc=row['roc_auc'], f1=row['f1']))
        print(f'tekrar {r + 1}/{repeats} tamam', flush=True)
    rep = pd.DataFrame(rep_rows)
    rep.to_csv(TABLES/'tuned_repeated_splits.csv', index=False)
    from . import tuning_report
    tuning_report.build(res, pd.DataFrame(sub_rows), rep, pd.DataFrame(cv_rows), pd.concat(histories), best, curves,
                        dict(n_trials=n_trials, n_boot=n_boot, repeats=repeats,
                             sizes={p: int((splits['gene'] == p).sum()) for p in ('train', 'validation', 'test')},
                             pathogenic={p: int(df.label[splits['gene'] == p].sum()) for p in ('train', 'validation', 'test')},
                             new_test=int(new[splits['gene'] == 'test'].sum())), sets)
    atomic_json(MANIFEST, dict(stage='hiperparametre ayarı', seed=core.SEED, trials_per_model=n_trials, bootstrap=n_boot,
                               repeats=repeats, objective='doğrulama PR-AUC (eşitlikte doğrulama MCC)',
                               sampler='Optuna TPESampler(seed=2026); ilk deneme ayarsız (varsayılan) parametreler',
                               early_stopping=f'LightGBM/XGBoost: en çok {MAX_TREES} ağaç, doğrulamada {ES_ROUNDS} tur',
                               threshold='doğrulama bölümünde MCC en yüksek eşik', test_used='bir kez (en son)',
                               inputs={p.relative_to(ROOT).as_posix(): sha(p) for p in [CONFIG2, *SPLIT_FILES.values()]},
                               feature_sets={k: dict(columns=v[0], categorical=core.CATEGORICAL if v[1] else [], kind=v[2])
                                             for k, v in sets.items()},
                               software={p: version(p) for p in ('optuna', 'scikit-learn', 'lightgbm', 'xgboost')},
                               runtime_seconds=round(time.time() - t0, 1)))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trials', type=int, default=60)
    p.add_argument('--bootstrap', type=int, default=1000)
    p.add_argument('--repeats', type=int, default=5)
    a = p.parse_args()
    main(a.trials, a.bootstrap, a.repeats)
