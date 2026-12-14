"""Feature sets, leakage-safe preprocessing pipelines, models and metrics for the chr22 pilot.

All data-dependent preprocessing (median imputation, missingness indicators, scaling, one-hot
encoding) lives inside a scikit-learn Pipeline, so it is fitted on the training part only.
"""
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, brier_score_loss, confusion_matrix, f1_score,
                             matthews_corrcoef, precision_score, recall_score, roc_auc_score)
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

SEED = 2026
JOBS = 2
AA = list('ACDEFGHIKLMNPQRSTVWY')
CATEGORICAL = ['aaref', 'aaalt']
GROUP_ORDER = ['G1', 'G2', 'G3', 'G4', 'G5']
MODEL_NAMES = {'dummy_most_frequent': 'Dummy (çoğunluk)', 'dummy_stratified': 'Dummy (katmanlı)',
               'logistic_regression': 'Lojistik regresyon', 'random_forest': 'Random Forest',
               'lightgbm': 'LightGBM', 'xgboost': 'XGBoost'}


def group_features(config, include_high_risk=False):
    """{group: [numeric columns]} for G1-G5; G4 low+medium risk unless include_high_risk."""
    out = {}
    for gid in GROUP_ORDER:
        g = config['groups'][gid]
        if 'columns_by_risk' in g:
            cols = [c for risk, cs in g['columns_by_risk'].items() for c in cs
                    if include_high_risk or risk != 'Yüksek']
        else:
            cols = list(g['columns'])
        out[gid] = cols
    return out


def high_risk_columns(config):
    return list(config['groups']['G4']['columns_by_risk']['Yüksek'])


def feature_sets(config):
    """Named feature sets: research question 3 sets, ablations and a high-risk reference set.
    Value: (numeric columns, uses categorical amino acids, kind)."""
    g = group_features(config)
    base = g['G1'] + g['G2'] + g['G3']
    full = base + g['G4'] + g['G5']
    sets = {
        'temel': (base, True, 'AS3'),
        'temel+G5': (base + g['G5'], True, 'AS3'),
        'temel+G4': (base + g['G4'], True, 'AS3'),
        'temel+G4+G5': (full, True, 'AS3'),
    }
    for gid in GROUP_ORDER:
        cols = [c for c in full if c not in g[gid]]
        sets[f'tam−{gid}'] = (cols, gid != 'G2', 'ablation')
    sets['tam+yüksek riskli'] = (full + high_risk_columns(config), True, 'referans')
    return sets


def preprocessor(numeric, categorical, scale):
    num_steps = [('impute', SimpleImputer(strategy='median', add_indicator=True, keep_empty_features=True))]
    if scale:
        num_steps.append(('scale', StandardScaler()))
    parts = [('num', Pipeline(num_steps), list(numeric))]
    if categorical:
        parts.append(('cat', OneHotEncoder(categories=[AA] * len(categorical), handle_unknown='ignore',
                                           sparse_output=False), list(categorical)))
    return ColumnTransformer(parts, remainder='drop', verbose_feature_names_out=True)


def estimator(name, y_train):
    pos = max(int((y_train == 1).sum()), 1)
    ratio = float((y_train == 0).sum()) / pos
    if name == 'dummy_most_frequent':
        return DummyClassifier(strategy='most_frequent')
    if name == 'dummy_stratified':
        return DummyClassifier(strategy='stratified', random_state=SEED)
    if name == 'logistic_regression':
        return LogisticRegression(class_weight='balanced', max_iter=5000, C=1.0, random_state=SEED)
    if name == 'random_forest':
        return RandomForestClassifier(n_estimators=500, min_samples_leaf=2, max_features='sqrt',
                                      class_weight='balanced_subsample', random_state=SEED, n_jobs=JOBS)
    if name == 'lightgbm':
        from lightgbm import LGBMClassifier
        return LGBMClassifier(n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=20,
                              subsample=0.8, subsample_freq=1, colsample_bytree=0.8, scale_pos_weight=ratio,
                              random_state=SEED, n_jobs=JOBS, deterministic=True, force_col_wise=True,
                              verbosity=-1)
    if name == 'xgboost':
        from xgboost import XGBClassifier
        return XGBClassifier(n_estimators=300, learning_rate=0.05, max_depth=5, subsample=0.8,
                             colsample_bytree=0.8, scale_pos_weight=ratio, tree_method='hist',
                             eval_metric='logloss', random_state=SEED, n_jobs=JOBS, verbosity=0)
    raise KeyError(name)


def make_pipeline(model, numeric, use_categorical, y_train):
    cat = CATEGORICAL if use_categorical else []
    return Pipeline([('prep', preprocessor(numeric, cat, scale=model == 'logistic_regression')),
                     ('model', estimator(model, y_train))])


def mcc_threshold(y, scores):
    """Threshold maximising MCC on (out-of-fold) training predictions."""
    y = np.asarray(y)
    scores = np.asarray(scores, dtype=float)
    candidates = np.unique(np.quantile(scores, np.linspace(0.01, 0.99, 197)))
    best_t, best_m = 0.5, -np.inf
    for t in candidates:
        m = matthews_corrcoef(y, scores >= t)
        if m > best_m + 1e-12:
            best_t, best_m = float(t), float(m)
    return best_t, best_m


def cv_threshold(model, numeric, use_categorical, x, y, groups, grouped, seed=SEED, folds=5):
    """Out-of-fold probabilities inside the training part (gene-grouped folds for the gene protocol)."""
    oof = np.zeros(len(y))
    splitter = (StratifiedGroupKFold(n_splits=folds, shuffle=True, random_state=seed) if grouped
                else StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed))
    split = splitter.split(x, y, groups) if grouped else splitter.split(x, y)
    for tr, va in split:
        pipe = make_pipeline(model, numeric, use_categorical, y[tr])
        pipe.fit(x.iloc[tr], y[tr])
        oof[va] = pipe.predict_proba(x.iloc[va])[:, 1]
    t, m = mcc_threshold(y, oof)
    return t, m, oof


def metrics(y, scores, threshold):
    y = np.asarray(y)
    scores = np.asarray(scores, dtype=float)
    pred = scores >= threshold
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    both = np.unique(y).size == 2
    return dict(pr_auc=float(average_precision_score(y, scores)) if both else np.nan,
                roc_auc=float(roc_auc_score(y, scores)) if both else np.nan,
                mcc=float(matthews_corrcoef(y, pred)), f1=float(f1_score(y, pred, zero_division=0)),
                precision=float(precision_score(y, pred, zero_division=0)),
                recall=float(recall_score(y, pred, zero_division=0)),
                specificity=float(tn / (tn + fp)) if tn + fp else np.nan,
                brier=float(brier_score_loss(y, scores)), threshold=float(threshold),
                tn=int(tn), fp=int(fp), fn=int(fn), tp=int(tp))


def bootstrap_ci(y, scores, threshold, n=1000, seed=SEED, alpha=0.05):
    """Percentile 95% CI for PR-AUC and MCC over n stratified-free bootstrap resamples of the test set."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y)
    scores = np.asarray(scores, dtype=float)
    pred = scores >= threshold
    ap, mcc = [], []
    idx_all = np.arange(len(y))
    for _ in range(n):
        idx = rng.choice(idx_all, len(y), replace=True)
        if np.unique(y[idx]).size < 2:
            continue
        ap.append(average_precision_score(y[idx], scores[idx]))
        mcc.append(matthews_corrcoef(y[idx], pred[idx]))
    q = [100 * alpha / 2, 100 * (1 - alpha / 2)]
    return dict(pr_auc_lo=float(np.percentile(ap, q[0])), pr_auc_hi=float(np.percentile(ap, q[1])),
                mcc_lo=float(np.percentile(mcc, q[0])), mcc_hi=float(np.percentile(mcc, q[1])),
                n_boot=len(ap))


def transformed_names(pipe):
    return list(pipe.named_steps['prep'].get_feature_names_out())
