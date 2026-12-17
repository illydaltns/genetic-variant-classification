"""Nested gene-grouped cross-validation (chr22 pilot).

Outer: 5-fold StratifiedGroupKFold over the whole cohort (groups = split_group, i.e. gene components).
Inner: Optuna TPE on the outer-training part with 3-fold StratifiedGroupKFold; objective = mean inner
PR-AUC. Boosted models use early stopping on the inner held-out fold; the outer refit uses the median
inner tree count. The decision threshold is the MCC-optimal threshold on the inner out-of-fold
predictions of the chosen parameters. The outer test fold is used once.

    python -X utf8 -m src.modeling.nested_cv [--trials 25]
"""
import argparse
import json
import logging
import time

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from sklearn.model_selection import StratifiedGroupKFold

from ..data_processing.clinvar_io import ROOT
from ..utils.resource_monitor import atomic_json
from . import core, tuning
from .experiments import load_data

TABLES = ROOT/'reports/tables/modeling'
OOF = TABLES/'nested_oof_predictions.csv'
FOLDS = TABLES/'nested_cv_folds.csv'
MANIFEST = ROOT/'reports/manifests/nested_cv_manifest.json'
OUTER, INNER = 5, 3


def inner_fit(model, params, numeric, x, y, g, seed):
    """Inner 3-fold CV for one parameter set: mean PR-AUC, out-of-fold predictions, median tree count."""
    oof, trees, scores = np.zeros(len(y)), [], []
    for a, b in StratifiedGroupKFold(INNER, shuffle=True, random_state=seed).split(x, y, g):
        es = model in tuning.BOOSTED
        _, (p,), t = tuning.fit_predict(model, params, numeric, True, x.iloc[a], y[a], [x.iloc[b]],
                                        x.iloc[b] if es else None, y[b] if es else None)
        oof[b] = p
        trees.append(t)
        scores.append(average_precision_score(y[b], p))
    return float(np.mean(scores)), oof, (int(np.median(trees)) if trees[0] else None)


def tune_inner(model, numeric, x, y, g, n_trials, seed):
    import optuna
    optuna.logging.set_verbosity(optuna.logging.WARNING)
    store = {}

    def objective(trial):
        params = tuning.suggest(trial, model)
        score, oof, trees = inner_fit(model, params, numeric, x, y, g, seed)
        store[trial.number] = (params, oof, trees)
        return score

    study = optuna.create_study(direction='maximize', sampler=optuna.samplers.TPESampler(seed=seed))
    start = {k: v for k, v in tuning.default_params(model).items() if k != 'n_estimators' or model == 'random_forest'}
    start.update({k: max(v, 1e-3) for k, v in start.items() if k in ('reg_lambda', 'reg_alpha', 'gamma')})
    study.enqueue_trial(start)
    study.optimize(objective, n_trials=n_trials)
    params, oof, trees = store[study.best_trial.number]
    return tuning.fixed_params(model, params, trees), oof, study.best_value


def outer_splits(x, y, g, n=OUTER, seed=core.SEED):
    """Outer gene-grouped stratified folds; fails if any group is shared between training and test."""
    folds = list(StratifiedGroupKFold(n, shuffle=True, random_state=seed).split(x, y, g))
    for tr, te in folds:
        assert not set(g[tr]) & set(g[te])
    return folds


def evaluate_outer(model, params, numeric, x, y, inner_oof, x_te, y_te):
    """Threshold from inner-CV predictions of the outer training part only; outer test is used once, for metrics."""
    thr, _ = core.mcc_threshold(y, inner_oof)
    _, (p,), _ = tuning.fit_predict(model, params, numeric, True, x, y, [x_te])
    return thr, p, core.metrics(y_te, p, thr)


def main(n_trials=25, models=('xgboost', 'logistic_regression')):
    t0 = time.time()
    logging.basicConfig(filename=ROOT/'logs/nested_cv.log', encoding='utf-8', level=logging.INFO,
                        format='%(asctime)s %(message)s')
    config = json.loads(tuning.CONFIG2.read_text(encoding='utf-8'))
    df, _ = load_data(config)
    numeric = tuning.feature_sets(config)['temel+G4+G5'][0]
    cols = numeric + core.CATEGORICAL
    x_all, y_all, g_all = df[cols], df.label.to_numpy(), df.split_group.to_numpy()
    oof = pd.DataFrame({'variant_key': df.variant_key, 'gene': df.gene, 'label': y_all, 'outer_fold': -1})
    rows = []
    outer = outer_splits(x_all, y_all, g_all)
    for k, (tr, te) in enumerate(outer):
        oof.loc[te, 'outer_fold'] = k
        x, y, g = x_all.iloc[tr].reset_index(drop=True), y_all[tr], g_all[tr]
        for model in models:
            for setting in ('ayarlı', 'ayarsız'):
                s = time.time()
                if setting == 'ayarlı':
                    params, inner_oof, inner_score = tune_inner(model, numeric, x, y, g, n_trials, core.SEED + k)
                else:
                    params = tuning.default_params(model)
                    inner_score, inner_oof, _ = inner_fit(model, params, numeric, x, y, g, core.SEED + k)
                thr, p, m = evaluate_outer(model, params, numeric, x, y, inner_oof, x_all.iloc[te], y_all[te])
                oof.loc[te, f'{model}_{setting}'] = p
                rows.append(dict(fold=k, model=model, setting=setting, n_test=len(te), test_pathogenic=int(y_all[te].sum()),
                                 n_test_groups=len(set(g_all[te])), inner_pr_auc=inner_score, seconds=round(time.time() - s, 1),
                                 params=json.dumps(params, default=str), **m))
                logging.info('fold %d %s %s PR-AUC %.3f MCC %.3f', k, model, setting, m['pr_auc'], m['mcc'])
                print(f'kat {k + 1}/{OUTER} {model} {setting}: PR-AUC {m["pr_auc"]:.3f} MCC {m["mcc"]:.3f}', flush=True)
        pd.DataFrame(rows).to_csv(FOLDS, index=False)
        oof.to_csv(OOF, index=False)
    atomic_json(MANIFEST, dict(outer=OUTER, inner=INNER, trials=n_trials, models=list(models), seed=core.SEED,
                               runtime_seconds=round(time.time() - t0, 1), n=len(df)))
    print('BİTTİ', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--trials', type=int, default=25)
    a = ap.parse_args()
    main(a.trials)
