"""Additional checks requested for the design report (chr22 pilot).

A. ClinVar label quality and de-duplication (no new download).
B. c vs c− (without CADD/DANN/Eigen): PR-AUC, ROC-AUC, MCC, sensitivity, specificity with paired
   bootstrap CIs, full test and post-2020 subset; overlap of CADD with G1-G3; SHAP shift.
C. Biology of the final model's errors (all FP/FN), SHANK3 cluster.
D. SHAP / feature-importance stability across gene-disjoint splits and nested-CV outer folds.

    python -X utf8 -m src.modeling.deep_checks
"""
import gzip
import json
import time
from itertools import combinations

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import kendalltau, spearmanr
from sklearn.linear_model import LinearRegression
from sklearn.metrics import average_precision_score, matthews_corrcoef, r2_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

from ..data_processing.clinvar_io import ROOT
from ..utils.resource_monitor import atomic_json
from . import core, leakage, tuning
from .experiments import CONFIG, INTEGRATED, load_data, run_one
from .final_eval import base_name, contributions
from .leakage_check import INDIRECT

TABLES = ROOT/'reports/tables/modeling'
FIG = ROOT/'reports/figures/modeling'
INTERPRO = ROOT/'data/interim/dbnsfp/dbnsfp41a_interpro_cohort_chr22.parquet'
DBNSFP = ROOT/'data/raw/dbnsfp/dbNSFP4.1a_variant.chr22.gz'
MANIFEST = ROOT/'reports/manifests/deep_checks_manifest.json'
AA_CLASS = {**dict.fromkeys('AVLIMFW', 'hidrofobik'), **dict.fromkeys('STNQYC', 'polar'), **dict.fromkeys('KRH', 'pozitif'),
            **dict.fromkeys('DE', 'negatif'), 'G': 'özel (G)', 'P': 'özel (P)'}
PALETTE = {'G1': '#3f7d4e', 'G2': '#8a5a9e', 'G3': '#b08a2e', 'G4': '#ab451a', 'G5': '#225c85'}


def binary_metrics(y, s, t):
    p = s >= t
    return dict(pr_auc=average_precision_score(y, s), roc_auc=roc_auc_score(y, s), mcc=matthews_corrcoef(y, p),
                sensitivity=float(p[y == 1].mean()), specificity=float((~p)[y == 0].mean()))


def paired_metrics(y, s1, t1, s2, t2, n=2000, seed=core.SEED):
    rng = np.random.default_rng(seed)
    a, b = binary_metrics(y, s1, t1), binary_metrics(y, s2, t2)
    d = {k: [] for k in a}
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() == y[i].max():
            continue
        m1, m2 = binary_metrics(y[i], s1[i], t1), binary_metrics(y[i], s2[i], t2)
        for k in d:
            d[k].append(m1[k] - m2[k])
    rows = []
    for k in a:
        v = np.array(d[k])
        rows.append(dict(metric=k, first=a[k], second=b[k], diff=a[k] - b[k], lo=np.percentile(v, 2.5), hi=np.percentile(v, 97.5),
                         p=max(min(1.0, 2 * min((v <= 0).mean(), (v >= 0).mean())), 1 / len(v))))
    return rows


def interpro(keys):
    if not INTERPRO.is_file():
        want, out = set(keys), []
        with gzip.open(DBNSFP, 'rt', encoding='utf-8') as fh:
            for chunk in pd.read_csv(fh, sep='\t', usecols=[0, 1, 2, 3, 363], dtype=str, chunksize=500_000):
                chunk.columns = ['chrom', 'pos', 'ref', 'alt', 'Interpro_domain']
                chunk['variant_key'] = chunk.chrom + ':' + chunk.pos + ':' + chunk.ref + ':' + chunk.alt
                out.append(chunk.loc[chunk.variant_key.isin(want), ['variant_key', 'Interpro_domain']])
        d = pd.concat(out).drop_duplicates('variant_key')
        d['Interpro_domain'] = d.Interpro_domain.map(lambda s: '; '.join(sorted({x for x in str(s).split(';') if x not in ('.', '', 'nan')})))
        d.to_parquet(INTERPRO, index=False)
    return pd.read_parquet(INTERPRO).set_index('variant_key').Interpro_domain


def shap_by_base(model, pipe, x, group_of):
    c, names, _ = contributions(model, pipe, x)
    imp = pd.DataFrame({'base': [base_name(n) for n in names], 'v': np.abs(c).mean(0)}).groupby('base').v.sum()
    return imp, imp.groupby(lambda b: group_of.get(b, '?')).sum()


def main(n_boot=2000):
    t0 = time.time()
    config1 = json.loads(CONFIG.read_text(encoding='utf-8'))
    config = json.loads(tuning.CONFIG2.read_text(encoding='utf-8'))
    df, splits = load_data(config1)
    extra = pd.read_parquet(INTEGRATED, columns=['variant_key', 'ReviewStatus', 'NumberSubmitters', 'hgvsp_vep'])
    df = df.merge(extra, on='variant_key', how='left')
    df['NumberSubmitters'] = pd.to_numeric(df.NumberSubmitters, errors='coerce')
    y_all = df.label.to_numpy()
    gs = df.variant_key.map(pd.read_parquet(tuning.SPLIT_FILES['gene']).set_index('variant_key').split).to_numpy()
    rs = df.variant_key.map(pd.read_parquet(tuning.SPLIT_FILES['random']).set_index('variant_key').split).to_numpy()
    group_of = {c: g for g, cs in tuning.groups_v2(config).items() for c in cs}
    group_of.update(aaref='G2', aaalt='G2')
    out = {}

    # A. label quality ---------------------------------------------------------------
    out['duplicate_keys'] = int(df.variant_key.duplicated().sum())
    pos = df.groupby('pos').agg(n=('label', 'size'), labels=('label', 'nunique'))
    out['positions_multi_alt'] = int((pos.n > 1).sum())
    out['variants_at_multi_alt_positions'] = int(pos.loc[pos.n > 1, 'n'].sum())
    out['positions_multi_alt_discordant'] = int(((pos.n > 1) & (pos.labels > 1)).sum())
    df['protein_change'] = df.gene.astype(str) + ':' + df.aaref.astype(str) + df.aapos.astype(str) + df.aaalt.astype(str)
    df['gs'], df['rs'] = gs, rs
    pc = df.groupby('protein_change').agg(n=('label', 'size'), labels=('label', 'nunique'), gene_parts=('gs', 'nunique'), random_parts=('rs', 'nunique'))
    multi = pc[pc.n > 1]
    out.update(protein_changes_multi=int(len(multi)), variants_in_multi=int(multi.n.sum()), protein_changes_discordant=int((multi.labels > 1).sum()),
               protein_changes_split_gene=int((multi.gene_parts > 1).sum()), protein_changes_split_random=int((multi.random_parts > 1).sum()))
    multi.reset_index().to_csv(TABLES/'deep_label_protein_change_groups.csv', index=False)
    cert = df.ClinicalSignificance.map(lambda s: 'kesin' if s in ('Benign', 'Pathogenic') else ('olası' if s.startswith('Likely') else 'karma (B/LB, P/LP)'))
    df['certainty'] = cert
    df['submitters'] = np.where(df.NumberSubmitters.fillna(1) >= 2, '≥2 gönderici', '1 gönderici')
    df['star_grp'] = np.where(df.stars >= 2, '≥2 yıldız', '1 yıldız')
    from .nested_cv import FOLDS, OOF
    oof = pd.read_csv(OOF).set_index('variant_key').reindex(df.variant_key)
    fthr = pd.read_csv(FOLDS).query("model == 'xgboost' and setting == 'ayarlı'").set_index('fold').threshold
    s_oof = oof.xgboost_ayarlı.to_numpy()
    pred_oof = s_oof >= oof.outer_fold.map(fthr).to_numpy()
    lq = []
    for col in ('certainty', 'star_grp', 'submitters'):
        for v, part in df.groupby(col):
            m = (df[col] == v).to_numpy()
            yy = y_all[m]
            lq.append(dict(variable=col, value=v, n=int(m.sum()), pathogenic=int(yy.sum()), prevalence=float(yy.mean()),
                           pr_auc=average_precision_score(yy, s_oof[m]) if 0 < yy.sum() < len(yy) else np.nan,
                           roc_auc=roc_auc_score(yy, s_oof[m]) if 0 < yy.sum() < len(yy) else np.nan,
                           mcc=matthews_corrcoef(yy, pred_oof[m]), accuracy=float((pred_oof[m] == yy).mean()),
                           sensitivity=float(pred_oof[m][yy == 1].mean()) if yy.sum() else np.nan,
                           specificity=float((~pred_oof[m])[yy == 0].mean()) if (yy == 0).sum() else np.nan))
    pd.DataFrame(lq).to_csv(TABLES/'deep_label_quality.csv', index=False)
    pd.crosstab(df.ClinicalSignificance, df.stars).to_csv(TABLES/'deep_label_by_stars.csv')

    # B. c vs c− ----------------------------------------------------------------------
    sets = leakage.feature_sets(config1)
    c = sets['c: a + Düşük + Orta']
    cm = [f for f in c if f not in INDIRECT]
    in2020 = leakage.temporal_flags(df.variant_key)
    sp = splits['gene']
    te = sp == 'test'
    cc_rows, shift = [], {}
    for model in ('logistic_regression', 'lightgbm', 'xgboost'):
        p1, s1, y, t1, _ = run_one(model, c, True, df, sp, True)
        p2, s2, _, t2, _ = run_one(model, cm, True, df, sp, True)
        for sub, m in (('tüm test', np.ones(len(y), bool)), ('2020 sonrası', ~in2020[te])):
            for r in paired_metrics(y[m], s1[m], t1, s2[m], t2, n=n_boot):
                cc_rows.append(dict(model=model, subset=sub, n=int(m.sum()), **r))
        if model == 'xgboost':
            x_te = df.loc[te, c + core.CATEGORICAL].reset_index(drop=True)
            shift['c'] = shap_by_base('xgboost', p1, x_te, group_of)
            shift['c−'] = shap_by_base('xgboost', p2, df.loc[te, cm + core.CATEGORICAL].reset_index(drop=True), group_of)
    cc = pd.DataFrame(cc_rows)
    cc.to_csv(TABLES/'deep_c_vs_cminus.csv', index=False)
    f1, f2 = shift['c'][0], shift['c−'][0]
    sh = pd.DataFrame({'c': f1, 'c−': f2}).fillna(0)
    sh['c_share'], sh['cminus_share'] = sh.c / sh.c.sum(), sh['c−'] / sh['c−'].sum()
    sh['share_change'] = sh.cminus_share - sh.c_share
    sh['group'] = sh.index.map(lambda b: group_of.get(b, '?'))
    sh.sort_values('share_change', ascending=False).to_csv(TABLES/'deep_c_vs_cminus_shap.csv')
    # overlap of CADD with G1-G3 (fit on train, R² on test)
    tr = sp == 'train'
    g = tuning.groups_v2(config)
    base_cols = g['G1'] + g['G2'] + g['G3']
    xb = df[base_cols].apply(pd.to_numeric, errors='coerce')
    xb = xb.fillna(xb[tr].median())
    ov = []
    for target in ('CADD_phred', 'DANN_score', 'Eigen-raw_coding_rankscore'):
        yv = pd.to_numeric(df[target], errors='coerce').to_numpy()
        ok = ~np.isnan(yv)
        lr = LinearRegression().fit(xb[tr & ok], yv[tr & ok])
        from lightgbm import LGBMRegressor
        gb = LGBMRegressor(n_estimators=300, learning_rate=.05, num_leaves=15, random_state=core.SEED, verbosity=-1, n_jobs=core.JOBS).fit(xb[tr & ok], yv[tr & ok])
        cor = {c2: spearmanr(yv[ok], xb.loc[ok, c2]).statistic for c2 in g['G1']}
        best = max(cor, key=lambda k: abs(cor[k]))
        ov.append(dict(target=target, r2_linear_G1_G3=r2_score(yv[te & ok], lr.predict(xb[te & ok])),
                       r2_gbm_G1_G3=r2_score(yv[te & ok], gb.predict(xb[te & ok])), strongest_G1=best, spearman_strongest_G1=cor[best],
                       auc_alone=roc_auc_score(y_all[te & ok], yv[te & ok])))
    pd.DataFrame(ov).to_csv(TABLES/'deep_cadd_overlap.csv', index=False)

    # C. errors of the final model ---------------------------------------------------------
    best = json.loads(tuning.PARAMS.read_text(encoding='utf-8'))
    params = best['xgboost']['params']
    numeric = tuning.feature_sets(config)['temel+G4+G5'][0]
    x, y, sel = tuning.frames(df, gs, numeric + core.CATEGORICAL)
    pipe, (pv, pt), _ = tuning.fit_predict('xgboost', params, numeric, True, x['train'], y['train'], [x['validation'], x['test']])
    thr = core.mcc_threshold(y['validation'], pv)[0]
    test = df[sel['test']].reset_index(drop=True).copy()
    test['score'] = pt
    test['outcome'] = np.select([(test.label == 1) & (pt >= thr), (test.label == 0) & (pt < thr), (test.label == 0) & (pt >= thr)], ['TP', 'TN', 'FP'], 'FN')
    test['domain'] = test.variant_key.map(interpro(df.variant_key))
    test['aa_change_class'] = test.aaref.map(AA_CLASS).fillna('?') + ' → ' + test.aaalt.map(AA_CLASS).fillna('?')
    test['in_2020'] = in2020[sel['test']]
    contrib, names, _ = contributions('xgboost', pipe, x['test'])
    errs = test[test.outcome.isin(['FP', 'FN'])].copy()
    rows = []
    for i, r in errs.iterrows():
        top = np.argsort(-np.abs(contrib[i]))[:4]
        af = r.gnomad_af
        ev, why = [], []
        if r.outcome == 'FP':
            if pd.isna(af) or af == 0:
                ev.append('gnomAD\'de alternatif alel gözlenmedi' if af == 0 else 'gnomAD\'de kayıt yok'); why.append('frekans eksikliği patojenite sinyali gibi yorumlandı')
            if r.stars <= 1 and (r.NumberSubmitters or 1) <= 1:
                ev.append('1 yıldız, tek gönderici'); why.append('etiket belirsizliği olası')
            if r.phyloP100way_vertebrate >= 5 and r.CADD_phred >= 25:
                ev.append('yüksek korunmuşluk ve CADD'); why.append('korunmuş bölgede tolere edilen değişim ya da etiket hatası (spekülatif)')
        else:
            if not pd.isna(af) and af > 0:
                ev.append(f'gnomAD AF {af:.1e}'); why.append('popülasyonda gözlenen patojenik: düşük penetrans ya da resesif taşıyıcılık (spekülatif)')
            if r.phyloP100way_vertebrate < 2:
                ev.append('düşük korunmuşluk'); why.append('korunmuşluğa dayanmayan, gen özgü mekanizma (spekülatif)')
            if str(r.ClinicalSignificance).startswith('Likely'):
                ev.append('olası (Likely) etiket'); why.append('etiket belirsizliği olası')
        rows.append(dict(outcome=r.outcome, variant=r.variant_key, gene=r.gene, protein=r.hgvsp_vep if isinstance(r.hgvsp_vep, str) else f'{r.aaref}{r.aapos}{r.aaalt}',
                         aa_class=r.aa_change_class, domain=r.domain or '–', phyloP=r.phyloP100way_vertebrate, cadd=r.CADD_phred,
                         gnomad_af=af, stars=r.stars, submitters=r.NumberSubmitters, clinsig=r.ClinicalSignificance, review=r.ReviewStatus,
                         in_clinvar_2020=bool(r.in_2020), score=r.score,
                         top_contributions='; '.join(f"{names[j].split('__', 1)[1].replace('missingindicator_', 'eksik: ')} {contrib[i, j]:+.2f}" for j in top),
                         evidence='; '.join(ev) or '–', possible_explanation='; '.join(why) or 'belirgin bir kanıt yok'))
    err_tab = pd.DataFrame(rows).sort_values(['outcome', 'gene', 'score'])
    err_tab.to_csv(TABLES/'deep_error_biology.csv', index=False)
    sh3 = test[test.gene == 'SHANK3'].copy()
    sh3_rows = sh3[['variant_key', 'aapos', 'aaref', 'aaalt', 'domain', 'outcome', 'label', 'score', 'gnomad_af', 'stars',
                    'NumberSubmitters', 'ClinicalSignificance', 'ReviewStatus', 'phyloP100way_vertebrate', 'CADD_phred', 'in_2020']].sort_values('aapos')
    sh3_rows.to_csv(TABLES/'deep_shank3.csv', index=False)
    cls = test.groupby(['outcome', 'aa_change_class']).size().unstack(0, fill_value=0)
    cls.to_csv(TABLES/'deep_error_aa_class.csv')
    out['af_absent_by_outcome'] = test.gnomad_af.fillna(0).eq(0).groupby(test.outcome).mean().to_dict()
    out['af_zero_by_outcome'] = test.gnomad_af.eq(0).groupby(test.outcome).mean().to_dict()
    dom = test.assign(has_domain=test.domain.fillna('') != '').groupby('outcome').has_domain.mean()
    out['domain_share_by_outcome'] = dom.to_dict()
    out['shank3'] = dict(n=len(sh3), fp=int((sh3.outcome == 'FP').sum()), fn=int((sh3.outcome == 'FN').sum()),
                         fp_af_absent=float(sh3[sh3.outcome == 'FP'].gnomad_af.fillna(0).eq(0).mean()) if (sh3.outcome == 'FP').any() else None,
                         fp_aapos=sh3[sh3.outcome == 'FP'].aapos.tolist())

    # D. SHAP stability ------------------------------------------------------------------
    imp_rows, grp_rows = [], []
    variants = [('gen bazlı 70/15/15', gs)] + [(f'tekrar {r + 1}', tuning.random_grouped_split(df, core.SEED + 1 + r)) for r in range(5)]
    for name, spl in variants:
        xx, yy, _ = tuning.frames(df, spl, numeric + core.CATEGORICAL)
        p, _, _ = tuning.fit_predict('xgboost', params, numeric, True, xx['train'], yy['train'], [xx['test']])
        i_, g_ = shap_by_base('xgboost', p, xx['test'], group_of)
        imp_rows.append(i_.rename(name)); grp_rows.append((g_ / g_.sum()).rename(name))
    allx, ally, allg = df[numeric + core.CATEGORICAL], y_all, df.split_group.to_numpy()
    for k, (a, b) in enumerate(StratifiedGroupKFold(5, shuffle=True, random_state=core.SEED).split(allx, ally, allg)):
        p, _, _ = tuning.fit_predict('xgboost', params, numeric, True, allx.iloc[a], ally[a], [allx.iloc[b]])
        i_, g_ = shap_by_base('xgboost', p, allx.iloc[b], group_of)
        imp_rows.append(i_.rename(f'dış kat {k + 1}')); grp_rows.append((g_ / g_.sum()).rename(f'dış kat {k + 1}'))
    imp = pd.concat(imp_rows, axis=1).fillna(0)
    imp.to_csv(TABLES/'deep_shap_stability_importance.csv')
    grp = pd.concat(grp_rows, axis=1).fillna(0).reindex(core.GROUP_ORDER)
    grp.to_csv(TABLES/'deep_shap_stability_groups.csv')
    tops = {c2: set(imp[c2].nlargest(10).index) for c2 in imp}
    inter = set.intersection(*tops.values())
    taus = [kendalltau(imp[a], imp[b]).statistic for a, b in combinations(imp.columns, 2)]
    rhos = [spearmanr(imp[a], imp[b]).statistic for a, b in combinations(imp.columns, 2)]
    freq = pd.Series([f for s in tops.values() for f in s]).value_counts()
    out['shap_stability'] = dict(n_runs=imp.shape[1], top10_intersection=sorted(inter), top10_frequency=freq.to_dict(),
                                 kendall_mean=float(np.mean(taus)), kendall_min=float(np.min(taus)),
                                 spearman_mean=float(np.mean(rhos)), spearman_min=float(np.min(rhos)),
                                 group_mean=grp.mean(1).to_dict(), group_std=grp.std(1).to_dict())
    norm = imp / imp.sum()
    top15 = norm.mean(1).nlargest(15).index[::-1]
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), gridspec_kw=dict(width_ratios=[2, 1]))
    axes[0].boxplot([norm.loc[f].values for f in top15], vert=False, tick_labels=list(top15))
    for k, f in enumerate(top15):
        axes[0].scatter(norm.loc[f].values, np.full(norm.shape[1], k + 1), s=8, color=PALETTE.get(group_of.get(f), 'grey'), zorder=3)
    axes[0].set_xlabel('SHAP payı (çalıştırma içinde normalize)')
    axes[0].tick_params(axis='y', labelsize=8)
    axes[1].bar(grp.index, grp.mean(1), yerr=grp.std(1), color=[PALETTE[gg] for gg in grp.index], capsize=3)
    axes[1].set_title('Grup payı (ort. ± std)')
    fig.suptitle(f'SHAP kararlılığı · {imp.shape[1]} farklı gen bazlı bölme/kat', fontweight='bold', x=.02, ha='left')
    fig.tight_layout(); fig.savefig(FIG/'14_shap_stability.png', dpi=200, facecolor='white'); plt.close(fig)

    out['runtime_seconds'] = round(time.time() - t0, 1)
    atomic_json(MANIFEST, out)
    print(json.dumps({k: v for k, v in out.items() if k != 'shap_stability'}, ensure_ascii=False, indent=1, default=str))
    print('BİTTİ', flush=True)


if __name__ == '__main__':
    main()
