"""Methodological extensions of the chr22 modelling pilot.

1. Circularity (Grimm et al. 2015): gene-prior reference model, single-class genes.
2. Single-tool comparison on the same gene-disjoint test set.
3. Paired bootstrap (PR-AUC, MCC differences), DeLong test for ROC-AUC, Holm and Benjamini-Hochberg.
4. ACMG/ClinGen PP3/BP4 calibration of the model score (local posterior method of Pejaver et al. 2022)
   on the nested-CV out-of-fold predictions (src.modeling.nested_cv must have run).

    python -X utf8 -m src.modeling.methods [--boot 2000] [--acmg-boot 10000]
"""
import argparse
import json
import time

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata
from sklearn.metrics import average_precision_score, matthews_corrcoef, precision_recall_curve, roc_auc_score

from ..data_processing.clinvar_io import ROOT
from ..utils.resource_monitor import atomic_json
from . import core, leakage, tuning
from .experiments import INTEGRATED, load_data

TABLES = ROOT/'reports/tables/modeling'
FIG = ROOT/'reports/figures/modeling'
MANIFEST = ROOT/'reports/manifests/methods_manifest.json'

# Pejaver et al. 2022, Table 1 (prior 0.0441) and Table 2 (PP3 supporting lower bound of each tool).
PRIOR = 0.0441
LR_LEVELS = {'Destekleyici': 2.406, 'Orta': 5.790, 'Güçlü': 33.53, 'Çok güçlü': 1124.0}
# column, direction (+1: higher = more pathogenic), published PP3-supporting threshold or None
TOOLS = [('CADD_phred', 1, 25.3), ('REVEL_score', 1, 0.644), ('BayesDel_noAF_score', 1, 0.13),
         ('PrimateAI_score', 1, 0.790), ('Polyphen2_HVAR_score', 1, 0.978), ('SIFT_score', -1, 0.001),
         ('VEST4_score', 1, 0.764), ('MPC_score', 1, 1.360), ('FATHMM_score', -1, -4.14),
         ('phyloP100way_vertebrate', 1, 7.367), ('PROVEAN_score', -1, None), ('MutationAssessor_score', 1, None),
         ('LIST-S2_score', 1, None), ('SIFT4G_score', -1, None), ('DANN_score', 1, None), ('ClinPred_score', 1, None),
         ('MetaLR_score', 1, None), ('M-CAP_score', 1, None)]


def post_from_lr(lr, prior=PRIOR):
    o = lr * prior / (1 - prior)
    return o / (1 + o)


# ---------------------------------------------------------------- statistics
def _midrank(x):
    return rankdata(x, method='average')


def delong(y, s1, s2):
    """DeLong test for two correlated ROC-AUCs (fast midrank form of Sun and Xu 2014)."""
    y = np.asarray(y).astype(bool)
    pos, neg = np.vstack([s1[y], s2[y]]), np.vstack([s1[~y], s2[~y]])
    m, n = pos.shape[1], neg.shape[1]
    v10, v01, auc = [], [], []
    for k in range(2):
        tz = _midrank(np.r_[pos[k], neg[k]])
        tx, ty = _midrank(pos[k]), _midrank(neg[k])
        auc.append((tz[:m].sum() - m * (m + 1) / 2) / (m * n))
        v10.append((tz[:m] - tx) / n)
        v01.append(1 - (tz[m:] - ty) / m)
    s = np.cov(np.array(v10)) / m + np.cov(np.array(v01)) / n
    var = s[0, 0] + s[1, 1] - 2 * s[0, 1]
    z = (auc[0] - auc[1]) / np.sqrt(var) if var > 0 else 0.0
    return auc[0] - auc[1], float(2 * norm.sf(abs(z)))


def paired_bootstrap(y, s1, t1, s2, t2, n=2000, seed=core.SEED):
    """Paired percentile bootstrap of PR-AUC and MCC differences (model 1 - model 2), two-sided p."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y)
    p1, p2 = s1 >= t1, s2 >= t2
    d_ap, d_mcc = [], []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() == y[i].max():
            continue
        d_ap.append(average_precision_score(y[i], s1[i]) - average_precision_score(y[i], s2[i]))
        d_mcc.append(matthews_corrcoef(y[i], p1[i]) - matthews_corrcoef(y[i], p2[i]))
    out = {}
    for name, d, obs in (('pr_auc', np.array(d_ap), average_precision_score(y, s1) - average_precision_score(y, s2)),
                         ('mcc', np.array(d_mcc), matthews_corrcoef(y, p1) - matthews_corrcoef(y, p2))):
        p = min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))
        out.update({f'd_{name}': obs, f'd_{name}_lo': np.percentile(d, 2.5), f'd_{name}_hi': np.percentile(d, 97.5),
                    f'p_{name}': max(p, 1 / len(d))})
    return out


def holm(p):
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for r, i in enumerate(order):
        run = max(run, (len(p) - r) * p[i])
        adj[i] = min(1.0, run)
    return adj


def bh(p):
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)[::-1]
    adj = np.empty_like(p)
    run = 1.0
    for r, i in enumerate(order):
        run = min(run, p[i] * len(p) / (len(p) - r))
        adj[i] = run
    return adj


# ---------------------------------------------------------------- ACMG calibration
def local_posterior(scores, y, n_boot=10000, min_n=100, grid_n=400, prior=PRIOR, seed=core.SEED):
    """Local posterior probability of pathogenicity (Pejaver et al. 2022): for each grid score the
    smallest symmetric window holding >= min_n variants; benign counts weighted so that the
    effective prevalence equals the prior. Bootstrap re-weights variants inside the fixed windows."""
    order = np.argsort(scores)
    s, y = np.asarray(scores, float)[order], np.asarray(y)[order]
    grid = np.unique(np.quantile(s, np.linspace(0, 1, grid_n)))
    lo, hi = np.empty(len(grid), int), np.empty(len(grid), int)
    for j, g in enumerate(grid):
        eps = np.partition(np.abs(s - g), min_n - 1)[min_n - 1]
        lo[j], hi[j] = np.searchsorted(s, g - eps, 'left'), np.searchsorted(s, g + eps, 'right')
    odds = prior / (1 - prior)

    def post(wp, wb):
        cp, cb = np.r_[0, np.cumsum(wp)], np.r_[0, np.cumsum(wb)]
        p, b = cp[hi] - cp[lo], cb[hi] - cb[lo]
        w = (wp.sum() / wb.sum()) / odds
        return p / (p + w * b)

    est = post(y == 1, y == 0)
    rng = np.random.default_rng(seed)
    boots = np.empty((n_boot, len(grid)))
    for b in range(n_boot):
        c = np.bincount(rng.integers(0, len(s), len(s)), minlength=len(s))
        boots[b] = post(c * (y == 1), c * (y == 0))
    w = ((y == 1).sum() / (y == 0).sum()) / odds
    return grid, est, np.percentile(boots, 5, axis=0), np.percentile(boots, 95, axis=0), w


def acmg_thresholds(grid, lower, upper, w=None, min_n=100):
    """Score thresholds per evidence level. With w (benign weight) a level is reported only when a
    window of min_n variants can resolve its posterior: one variant of the other class in the window
    already limits the posterior to (min_n-1)/(min_n-1+w) for PP3 and 1/(1+w(min_n-1)) for BP4."""
    rows = []
    hi_res = (min_n - 1) / (min_n - 1 + w) if w else 1.0
    lo_res = 1 / (1 + w * (min_n - 1)) if w else 0.0
    for level, lr in LR_LEVELS.items():
        pp3, bp4 = post_from_lr(lr), post_from_lr(1 / lr)
        if pp3 > hi_res or bp4 < lo_res:
            rows.append(dict(criterion='PP3', level=level, posterior=pp3, threshold=np.nan if pp3 > hi_res else None, resolvable=pp3 <= hi_res))
            rows.append(dict(criterion='BP4', level=level, posterior=1 - bp4, threshold=np.nan if bp4 < lo_res else None, resolvable=bp4 >= lo_res))
            if pp3 <= hi_res:
                ok = lower >= pp3
                tail = np.flatnonzero(~ok)
                i = 0 if not len(tail) else tail.max() + 1
                rows[-2]['threshold'] = grid[i] if i < len(grid) else np.nan
            if bp4 >= lo_res:
                okb = upper <= bp4
                head = np.flatnonzero(~okb)
                j = len(grid) - 1 if not len(head) else head.min() - 1
                rows[-1]['threshold'] = grid[j] if j >= 0 else np.nan
            continue
        ok = lower >= pp3
        tail = np.flatnonzero(~ok)
        i = 0 if not len(tail) else tail.max() + 1
        rows.append(dict(criterion='PP3', level=level, posterior=pp3, threshold=grid[i] if i < len(grid) else np.nan, resolvable=True))
        okb = upper <= bp4
        head = np.flatnonzero(~okb)
        j = len(grid) - 1 if not len(head) else head.min() - 1
        rows.append(dict(criterion='BP4', level=level, posterior=1 - bp4, threshold=grid[j] if j >= 0 else np.nan, resolvable=True))
    return pd.DataFrame(rows)


def gene_stats(train_genes, train_y):
    """Per-gene pathogenic count and variant count in the training part."""
    return pd.DataFrame({'g': np.asarray(train_genes), 'y': np.asarray(train_y)}).groupby('g').y.agg(['sum', 'count'])


def gene_prior_scores(train_genes, train_y, genes):
    """Gene-prior reference score (circularity check): smoothed training pathogenic rate of the variant's gene,
    (k + p) / (n + 1) with p the overall training rate; genes absent from training get p. Uses no variant feature."""
    glob = float(np.mean(train_y))
    stat = gene_stats(train_genes, train_y)
    return np.array([(stat.loc[g, 'sum'] + glob) / (stat.loc[g, 'count'] + 1) if g in stat.index else glob for g in genes])


def interval_counts(scores, y, thr):
    """Variants per evidence interval (published-style: PP3 >= threshold, BP4 <= threshold)."""
    rows = []
    for crit in ('PP3', 'BP4'):
        t = thr[thr.criterion == crit].set_index('level').threshold
        levels = list(LR_LEVELS)
        for k, level in enumerate(levels):
            a = t.get(level)
            if pd.isna(a):
                continue
            nxt = next((t[l] for l in levels[k + 1:] if not pd.isna(t.get(l))), None)
            if crit == 'PP3':
                m = (scores >= a) & ((scores < nxt) if nxt is not None else True)
            else:
                m = (scores <= a) & ((scores > nxt) if nxt is not None else True)
            rows.append(dict(criterion=crit, level=level, n=int(m.sum()), share_all=float(m.mean()),
                             share_pathogenic=float(m[y == 1].mean()), share_benign=float(m[y == 0].mean()),
                             pathogenic_in_interval=int(y[m].sum()), benign_in_interval=int((1 - y[m]).sum())))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- main
def main(n_boot=2000, acmg_boot=10000):
    t0 = time.time()
    config = json.loads(tuning.CONFIG2.read_text(encoding='utf-8'))
    df, _ = load_data(config)
    tool_cols = [c for c, *_ in TOOLS if c not in df.columns]
    df = df.merge(pd.read_parquet(INTEGRATED, columns=['variant_key'] + tool_cols), on='variant_key', how='left')
    split = {k: df.variant_key.map(pd.read_parquet(p).set_index('variant_key').split).to_numpy() for k, p in tuning.SPLIT_FILES.items()}
    best = json.loads(tuning.PARAMS.read_text(encoding='utf-8'))
    sets = tuning.feature_sets(config)
    numeric = sets['temel+G4+G5'][0]
    gs, y_all = split['gene'], df.label.to_numpy()
    te = gs == 'test'
    yt = y_all[te]
    risk = {c: r.new_risk for r in leakage.risk_table(config).itertuples() for c in r.columns.split(', ')}

    def fitted(model, feats, sp):
        cols = feats + core.CATEGORICAL
        x, y, _ = tuning.frames(df, sp, cols)
        _, (pv, pt), _ = tuning.fit_predict(model, best[model]['params'], feats, True, x['train'], y['train'], [x['validation'], x['test']])
        return pt, core.mcc_threshold(y['validation'], pv)[0], pv

    preds = {}
    for m in tuning.MODELS:
        preds[m] = fitted(m, numeric, gs)
    for s in ('temel', 'temel+G4', 'temel+G5'):
        preds[f'xgboost:{s}'] = fitted('xgboost', sets[s][0], gs)
    final_s, final_t, _ = preds['xgboost']

    # 1. circularity ----------------------------------------------------------
    circ, sub_rows = [], []
    genes = df.gene.to_numpy()
    for proto in ('random', 'gene'):
        sp = split[proto]
        tr, va, tt = sp == 'train', sp == 'validation', sp == 'test'
        stat = gene_stats(genes[tr], y_all[tr])
        pv_g, pt_g = gene_prior_scores(genes[tr], y_all[tr], genes[va]), gene_prior_scores(genes[tr], y_all[tr], genes[tt])
        tg = core.mcc_threshold(y_all[va], pv_g)[0]
        xs, xt, _ = preds['xgboost'] if proto == 'gene' else fitted('xgboost', numeric, sp)
        circ.append(dict(protocol=proto, model='Gen önsel (yalnız genin eğitimdeki patojenik oranı)', **core.metrics(y_all[tt], pt_g, tg)))
        circ.append(dict(protocol=proto, model='XGBoost (ana set)', **core.metrics(y_all[tt], xs, xt)))
        seen = pd.Series(genes[tt]).map(lambda g: 'görülmemiş' if g not in stat.index else
                                        ('iki sınıflı' if 0 < stat.loc[g, 'sum'] < stat.loc[g, 'count'] else 'tek sınıflı')).to_numpy()
        for grp in ('iki sınıflı', 'tek sınıflı', 'görülmemiş'):
            m = seen == grp
            if m.sum() and y_all[tt][m].min() != y_all[tt][m].max():
                sub_rows.append(dict(protocol=proto, train_gene_status=grp, n=int(m.sum()), pathogenic=int(y_all[tt][m].sum()),
                                     xgb_pr_auc=average_precision_score(y_all[tt][m], xs[m]), xgb_roc_auc=roc_auc_score(y_all[tt][m], xs[m]),
                                     prior_pr_auc=average_precision_score(y_all[tt][m], pt_g[m]), prior_roc_auc=roc_auc_score(y_all[tt][m], pt_g[m])))
            elif m.sum():
                sub_rows.append(dict(protocol=proto, train_gene_status=grp, n=int(m.sum()), pathogenic=int(y_all[tt][m].sum())))
    # within-gene discrimination on the gene-disjoint test: genes with both classes in test
    gt = pd.DataFrame({'g': genes[te], 'y': yt, 's': final_s})
    two = gt.groupby('g').y.transform(lambda v: v.nunique() == 2).to_numpy()
    sub_rows.append(dict(protocol='gene', train_gene_status='testte iki sınıflı genler (gen içi ayrım)', n=int(two.sum()),
                         pathogenic=int(yt[two].sum()), xgb_pr_auc=average_precision_score(yt[two], final_s[two]),
                         xgb_roc_auc=roc_auc_score(yt[two], final_s[two])))
    gstat = df.groupby('gene').label.agg(['sum', 'count'])
    single = (gstat['sum'] == 0) | (gstat['sum'] == gstat['count'])
    cohort = dict(genes=len(gstat), single_class_genes=int(single.sum()),
                  variants_in_single_class_genes=int(gstat.loc[single, 'count'].sum()), variants=len(df),
                  genes_both=int((~single).sum()), variants_in_both=int(gstat.loc[~single, 'count'].sum()))
    pd.DataFrame(circ).to_csv(TABLES/'methods_circularity.csv', index=False)
    pd.DataFrame(sub_rows).to_csv(TABLES/'methods_circularity_subsets.csv', index=False)

    # 2. single tools ---------------------------------------------------------
    tr_mask = gs == 'train'
    tool_rows, tool_scores = [], {}
    for col, sign, pub in TOOLS:
        if col not in df.columns:
            continue
        v = pd.to_numeric(df[col], errors='coerce').to_numpy()
        ok_tr, ok_te = tr_mask & ~np.isnan(v), te & ~np.isnan(v)
        d = sign if roc_auc_score(y_all[ok_tr], sign * v[ok_tr]) >= .5 else -sign
        s_tr, s_te = d * v[ok_tr], d * v[ok_te]
        t_train = core.mcc_threshold(y_all[ok_tr], s_tr)[0]
        sub = ok_te[te]
        row = dict(tool=col, risk=risk.get(col, 'Düşük (korunmuşluk, G1)' if col.startswith('phyloP') else '?'),
                   direction='yüksek = patojenik' if d > 0 else 'düşük = patojenik', coverage=float(sub.mean()),
                   n=int(sub.sum()), pathogenic=int(yt[sub].sum()),
                   pr_auc=average_precision_score(yt[sub], s_te), roc_auc=roc_auc_score(yt[sub], s_te),
                   mcc_train_threshold=matthews_corrcoef(yt[sub], s_te >= t_train), train_threshold=d * t_train,
                   published_threshold=pub,
                   mcc_published=matthews_corrcoef(yt[sub], s_te >= d * pub) if pub is not None else np.nan,
                   model_pr_auc_same_subset=average_precision_score(yt[sub], final_s[sub]),
                   model_mcc_same_subset=matthews_corrcoef(yt[sub], final_s[sub] >= final_t))
        tool_rows.append(row)
        tool_scores[col] = (sub, s_te, t_train if pub is None else d * pub)
    tools = pd.DataFrame(tool_rows).sort_values('pr_auc', ascending=False)
    tools.to_csv(TABLES/'methods_single_tools.csv', index=False)
    fig, ax = plt.subplots(figsize=(6.4, 5))
    r, p, _ = precision_recall_curve(yt, final_s)[1], precision_recall_curve(yt, final_s)[0], None
    ax.plot(r, p, color='black', lw=2, label=f'XGBoost ana set ({average_precision_score(yt, final_s):.3f})')
    shown = ['REVEL_score', 'BayesDel_noAF_score', 'CADD_phred', 'PrimateAI_score', 'Polyphen2_HVAR_score', 'SIFT_score']
    for col in [c for c in shown if c in tool_scores]:
        sub, s_te, _ = tool_scores[col]
        pp, rr, _ = precision_recall_curve(yt[sub], s_te)
        hi = risk.get(col) in ('Yüksek', 'Belirsiz')
        ax.plot(rr, pp, lw=1.2, ls='--' if hi else '-', label=f"{col.replace('_score', '')} ({average_precision_score(yt[sub], s_te):.3f}){' *' if hi else ''}")
    ax.set(xlabel='Duyarlılık', ylabel='Kesinlik', ylim=(0, 1.02))
    ax.legend(frameon=False, fontsize=7.5, loc='lower left')
    fig.suptitle('Tek araçlar ve model · gen bazlı test (* yüksek/belirsiz sızıntı riski)', fontweight='bold', x=.02, ha='left', fontsize=10)
    fig.tight_layout(); fig.savefig(FIG/'12_single_tools_pr.png', dpi=200, facecolor='white'); plt.close(fig)

    # 3. paired comparisons ------------------------------------------------------
    comp = []
    names = {'lightgbm': 'LightGBM', 'random_forest': 'Random Forest', 'logistic_regression': 'Lojistik regresyon'}
    for k, lab in names.items():
        s2, t2, _ = preds[k]
        comp.append(dict(family='model', comparison=f'XGBoost − {lab}', n=len(yt), **paired_bootstrap(yt, final_s, final_t, s2, t2, n_boot),
                         **dict(zip(('d_roc_auc', 'p_delong'), delong(yt, final_s, s2)))))
    for s in ('temel', 'temel+G4', 'temel+G5'):
        s2, t2, _ = preds[f'xgboost:{s}']
        comp.append(dict(family='özellik seti', comparison=f'ana set − {s}', n=len(yt), **paired_bootstrap(yt, final_s, final_t, s2, t2, n_boot),
                         **dict(zip(('d_roc_auc', 'p_delong'), delong(yt, final_s, s2)))))
    for col in ('CADD_phred', 'REVEL_score', 'BayesDel_noAF_score', 'PrimateAI_score', 'Polyphen2_HVAR_score', 'SIFT_score', 'PROVEAN_score'):
        if col not in tool_scores:
            continue
        sub, s_te, t2 = tool_scores[col]
        comp.append(dict(family='tek araç', comparison=f'XGBoost − {col}', n=int(sub.sum()),
                         **paired_bootstrap(yt[sub], final_s[sub], final_t, s_te, t2, n_boot),
                         **dict(zip(('d_roc_auc', 'p_delong'), delong(yt[sub], final_s[sub], s_te)))))
    comp = pd.DataFrame(comp)
    for metric in ('pr_auc', 'mcc'):
        comp[f'p_{metric}_holm'] = holm(comp[f'p_{metric}'])
        comp[f'p_{metric}_bh'] = bh(comp[f'p_{metric}'])
    comp['p_delong_holm'], comp['p_delong_bh'] = holm(comp.p_delong), bh(comp.p_delong)
    comp.to_csv(TABLES/'methods_paired_tests.csv', index=False)

    # 4. ACMG calibration ---------------------------------------------------------
    acmg = None
    from .nested_cv import OOF
    if OOF.is_file():
        oof = pd.read_csv(OOF)
        if 'xgboost_ayarlı' in oof and oof.xgboost_ayarlı.notna().all():
            acmg_rows, cal_counts, curves = [], [], {}
            sources = {'XGBoost (iç içe CV dış kat tahminleri)': (oof.xgboost_ayarlı.to_numpy(), oof.label.to_numpy())}
            rv = df.set_index('variant_key').REVEL_score.reindex(oof.variant_key).to_numpy()
            ok = ~np.isnan(rv)
            sources['REVEL (yöntem denetimi; yüksek sızıntı riski)'] = (rv[ok], oof.label.to_numpy()[ok])
            for name, (sc, yy) in sources.items():
                grid, est, lo, hi, w = local_posterior(sc, yy, n_boot=acmg_boot)
                thr = acmg_thresholds(grid, lo, hi, w)
                thr.insert(0, 'score', name)
                acmg_rows.append(thr)
                cnt = interval_counts(sc, yy, thr)
                cnt.insert(0, 'score', name)
                cal_counts.append(cnt)
                curves[name] = (grid, est, lo, hi)
            acmg = pd.concat(acmg_rows)
            acmg.to_csv(TABLES/'methods_acmg_thresholds.csv', index=False)
            pd.concat(cal_counts).to_csv(TABLES/'methods_acmg_intervals.csv', index=False)
            fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
            for ax, (name, (grid, est, lo, hi)) in zip(axes, curves.items()):
                ax.plot(grid, est, color='black', lw=1.5, label='Yerel sonsal')
                ax.fill_between(grid, lo, hi, color='grey', alpha=.3, label='Tek yönlü %95 sınırlar')
                for level, lr in LR_LEVELS.items():
                    ax.axhline(post_from_lr(lr), color='#ab451a', lw=.6, ls=':')
                    ax.axhline(post_from_lr(1 / lr), color='#225c85', lw=.6, ls=':')
                ax.set_yscale('log'); ax.set_ylim(1e-4, 1.05)
                ax.set(xlabel='Skor', ylabel='P(patojenik | skor), önsel 0,0441', title=name)
                ax.legend(frameon=False, fontsize=8)
            fig.suptitle('Yerel sonsal olasılık ve PP3 (turuncu) / BP4 (mavi) eşik düzeyleri', fontweight='bold', x=.02, ha='left')
            fig.tight_layout(); fig.savefig(FIG/'13_acmg_local_posterior.png', dpi=200, facecolor='white'); plt.close(fig)

    atomic_json(MANIFEST, dict(n_boot=n_boot, acmg_boot=acmg_boot, prior=PRIOR, final_threshold=final_t,
                               cohort=cohort, runtime_seconds=round(time.time() - t0, 1), acmg_done=acmg is not None))
    print('BİTTİ', round(time.time() - t0), 'sn', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--boot', type=int, default=2000)
    ap.add_argument('--acmg-boot', type=int, default=10000)
    a = ap.parse_args()
    main(a.boot, a.acmg_boot)
