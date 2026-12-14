"""Evaluation and interpretation of the tuned final model (chr22, gene-disjoint 70/15/15).

The final model is chosen by validation PR-AUC (never by test). Calibration maps (isotonic,
Platt) are fitted on the validation predictions of the model trained on the training part.

    python -X utf8 -m src.modeling.final_eval
"""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.calibration import calibration_curve
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, brier_score_loss, f1_score, matthews_corrcoef,
                             precision_score, recall_score, roc_auc_score)

from ..data_processing.clinvar_io import ROOT
from ..data_processing.stage_common import dec, fmt, pct
from ..utils.resource_monitor import atomic_json
from . import core, tuning
from .experiments import load_data

TABLES = ROOT/'reports/tables/modeling'
FIG = ROOT/'reports/figures/modeling'
REPORT = ROOT/'reports/eda/modeling/NIHAI_MODEL_DEGERLENDIRME_RAPORU.md'
MANIFEST = ROOT/'reports/manifests/final_model_evaluation.json'
PALETTE = {'G1': '#3f7d4e', 'G2': '#8a5a9e', 'G3': '#b08a2e', 'G4': '#ab451a', 'G5': '#225c85'}


def ece(y, p, bins=10):
    edges = np.quantile(p, np.linspace(0, 1, bins + 1))
    idx = np.clip(np.searchsorted(edges, p, side='right') - 1, 0, bins - 1)
    return float(sum(abs(y[idx == b].mean() - p[idx == b].mean()) * (idx == b).mean() for b in range(bins) if (idx == b).any()))


def contributions(model, pipe, x):
    """Per-feature contributions on the log-odds scale (TreeSHAP for boosted trees, coef*x for LR)."""
    prep, est = pipe.named_steps['prep'], pipe.named_steps['model']
    xt = np.asarray(prep.transform(x), dtype=float)
    names = list(prep.get_feature_names_out())
    if model == 'xgboost':
        import xgboost as xgb
        c = est.get_booster().predict(xgb.DMatrix(xt), pred_contribs=True)
    elif model == 'lightgbm':
        c = est.predict(xt, pred_contrib=True)
    elif model == 'logistic_regression':
        c = np.c_[xt * est.coef_[0], np.full(len(xt), est.intercept_[0])]
    else:
        return None, names, xt
    return c[:, :-1], names, xt


def base_name(n):
    n = n.split('__', 1)[1]
    if n.startswith('missingindicator_'):
        return n[len('missingindicator_'):]
    if n.startswith(('aaref_', 'aaalt_')):
        return n.split('_', 1)[0]
    return n


def main():
    config = json.loads(tuning.CONFIG2.read_text(encoding='utf-8'))
    df, _ = load_data(config)
    split = df.variant_key.map(pd.read_parquet(tuning.SPLIT_FILES['gene']).set_index('variant_key').split).to_numpy()
    best = json.loads(tuning.PARAMS.read_text(encoding='utf-8'))
    cv = pd.read_csv(TABLES/'tuned_cv_consistency.csv').query("setting == 'ayarlı'").set_index('model').cv_pr_auc_mean
    model = cv.idxmax()  # selection by gene-grouped 5-fold CV inside train (validation part too small)
    params = best[model]['params']
    sets = tuning.feature_sets(config)
    numeric = sets['temel+G4+G5'][0]
    cols = numeric + core.CATEGORICAL
    x, y, sel = tuning.frames(df, split, cols)
    pipe, (pv, pt), _ = tuning.fit_predict(model, params, numeric, True, x['train'], y['train'], [x['validation'], x['test']])
    thr, val_mcc = core.mcc_threshold(y['validation'], pv)
    yt = y['test']
    test = df[sel['test']].reset_index(drop=True).copy()
    test['score'], test['pred'] = pt, (pt >= thr).astype(int)
    test['outcome'] = np.select([(test.label == 1) & (test.pred == 1), (test.label == 0) & (test.pred == 0),
                                 (test.label == 0) & (test.pred == 1)], ['TP', 'TN', 'FP'], 'FN')

    # 1. calibration
    iso = IsotonicRegression(out_of_bounds='clip').fit(pv, y['validation'])
    platt = LogisticRegression(C=1e6).fit(np.log(np.clip(pv, 1e-6, 1 - 1e-6) / np.clip(1 - pv, 1e-6, 1)).reshape(-1, 1), y['validation'])
    logit = lambda p: np.log(np.clip(p, 1e-6, 1 - 1e-6) / np.clip(1 - p, 1e-6, 1)).reshape(-1, 1)
    cal = {'ham': pt, 'izotonik': iso.predict(pt), 'Platt': platt.predict_proba(logit(pt))[:, 1]}
    cal_rows = [dict(method=k, brier=brier_score_loss(yt, p), ece=ece(yt, p), pr_auc=average_precision_score(yt, p),
                     roc_auc=roc_auc_score(yt, p), mean_pred=float(p.mean()), prevalence=float(yt.mean()))
                for k, p in cal.items()]
    pd.DataFrame(cal_rows).to_csv(TABLES/'final_calibration.csv', index=False)
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    for k, p in cal.items():
        fy, fx = calibration_curve(yt, p, n_bins=10, strategy='quantile')
        ax.plot(fx, fy, marker='o', ms=3, label=f"{k} (Brier {dec(brier_score_loss(yt, p))})")
    ax.plot([0, 1], [0, 1], ls='--', color='grey', lw=.8)
    ax.set(xlabel='Tahmin edilen olasılık', ylabel='Gözlenen patojenik oranı')
    ax.legend(frameon=False, fontsize=8)
    fig.suptitle(f'Güvenilirlik eğrisi · {core.MODEL_NAMES[model]} · gen bazlı test', fontweight='bold', x=.02, ha='left')
    fig.tight_layout(); fig.savefig(FIG/'08_calibration.png', dpi=200, facecolor='white'); plt.close(fig)

    # 2. thresholds
    def rule(name, t):
        p = pt >= t
        return dict(rule=name, threshold=float(t), precision=precision_score(yt, p, zero_division=0),
                    recall=recall_score(yt, p), mcc=matthews_corrcoef(yt, p), f1=f1_score(yt, p),
                    fp=int(((yt == 0) & p).sum()), fn=int(((yt == 1) & ~p).sum()))
    grid = np.unique(pv)
    rec = np.array([recall_score(y['validation'], pv >= t) for t in grid])
    prec = np.array([precision_score(y['validation'], pv >= t, zero_division=0) for t in grid])
    t_sens = grid[np.flatnonzero(rec >= .95).max()] if (rec >= .95).any() else grid.min()
    t_prec = grid[np.flatnonzero(prec >= .95).min()] if (prec >= .95).any() else grid.max()
    thr_rows = [rule('Doğrulamada MCC en yüksek', thr), rule('0,5', .5),
                rule('Doğrulamada duyarlılık ≥ 0,95', t_sens), rule('Doğrulamada kesinlik ≥ 0,95', t_prec)]
    pd.DataFrame(thr_rows).to_csv(TABLES/'final_thresholds.csv', index=False)
    ts = np.linspace(.02, .98, 49)
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    for name, fn in (('Kesinlik', lambda t: precision_score(yt, pt >= t, zero_division=0)), ('Duyarlılık', lambda t: recall_score(yt, pt >= t)),
                     ('MCC', lambda t: matthews_corrcoef(yt, pt >= t)), ('F1', lambda t: f1_score(yt, pt >= t))):
        ax.plot(ts, [fn(t) for t in ts], label=name)
    ax.axvline(thr, ls='--', color='black', lw=.8)
    ax.set(xlabel='Eşik', ylabel='Değer', ylim=(0, 1.02))
    ax.legend(frameon=False, ncol=4, fontsize=8)
    fig.suptitle('Eşiğe göre test ölçütleri (kesikli çizgi: doğrulamada seçilen eşik)', fontweight='bold', x=.02, ha='left')
    fig.tight_layout(); fig.savefig(FIG/'09_threshold_curves.png', dpi=200, facecolor='white'); plt.close(fig)

    # 3. errors
    test['af_missing'] = test.gnomad_af.isna()
    err = test.groupby('outcome').agg(n=('label', 'size'), af_missing=('af_missing', 'mean'),
                                      af_median=('gnomad_af', 'median'), stars_mean=('stars', 'mean'),
                                      phylop_median=('phyloP100way_vertebrate', 'median'),
                                      cadd_median=('CADD_phred', 'median'), score_median=('score', 'median')).reindex(['TP', 'TN', 'FP', 'FN'])
    err.to_csv(TABLES/'final_error_profile.csv')
    genes = test.groupby('gene').agg(n=('label', 'size'), pathogenic=('label', 'sum'),
                                     errors=('outcome', lambda o: int(o.isin(['FP', 'FN']).sum())),
                                     fp=('outcome', lambda o: int((o == 'FP').sum())), fn=('outcome', lambda o: int((o == 'FN').sum())))
    genes['error_rate'] = genes.errors / genes.n
    gene_perf = []
    for g, part in test.groupby('gene'):
        if len(part) >= 5 and part.label.nunique() == 2:
            gene_perf.append(dict(gene=g, n=len(part), pathogenic=int(part.label.sum()),
                                  pr_auc=average_precision_score(part.label, part.score), roc_auc=roc_auc_score(part.label, part.score),
                                  mcc=matthews_corrcoef(part.label, part.pred)))
    gp = pd.DataFrame(gene_perf).sort_values('n', ascending=False)
    genes.sort_values(['errors', 'n'], ascending=False).to_csv(TABLES/'final_gene_errors.csv')
    gp.to_csv(TABLES/'final_gene_performance.csv', index=False)
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
    axes[0].hist(gp.roc_auc, bins=12, color='#225c85')
    axes[0].set(xlabel='Gen içi ROC-AUC', ylabel='Gen sayısı', title=f'İki sınıfı da içeren ve n ≥ 5 olan {len(gp)} gen')
    top = genes.sort_values(['errors', 'n'], ascending=False).head(12).iloc[::-1]
    axes[1].barh(top.index, top.fp, color='#ab451a', label='Yanlış pozitif')
    axes[1].barh(top.index, top.fn, left=top.fp, color='#65758a', label='Yanlış negatif')
    axes[1].set(xlabel='Hata sayısı', title='En çok hata yapılan genler')
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle('Gen bazlı başarı ve hatalar · test', fontweight='bold', x=.02, ha='left')
    fig.tight_layout(); fig.savefig(FIG/'10_gene_performance.png', dpi=200, facecolor='white'); plt.close(fig)

    # 4. SHAP / contributions
    shap_model, shap_pipe = model, pipe
    if model == 'random_forest':
        alt = max((m for m in best if m in tuning.BOOSTED), key=lambda m: best[m]['val_pr_auc'])
        shap_model = alt
        shap_pipe, _, _ = tuning.fit_predict(alt, best[alt]['params'], numeric, True, x['train'], y['train'], [x['test']])
    contrib, names, xt = contributions(shap_model, shap_pipe, x['test'])
    group_of = {c: gid for gid, cs in tuning.groups_v2(config).items() for c in cs}
    group_of.update({'aaref': 'G2', 'aaalt': 'G2'})
    imp = pd.DataFrame({'feature': names, 'mean_abs': np.abs(contrib).mean(0)})
    imp['base'] = imp.feature.map(base_name)
    imp['group'] = imp.base.map(group_of).fillna('?')
    imp['missing_indicator'] = imp.feature.str.contains('missingindicator_')
    imp = imp.sort_values('mean_abs', ascending=False)
    imp.to_csv(TABLES/'final_shap_global.csv', index=False)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw=dict(width_ratios=[2, 1]))
    t20 = imp.head(20).iloc[::-1]
    axes[0].barh(range(20), t20.mean_abs, color=[PALETTE.get(g, 'grey') for g in t20.group])
    axes[0].set_yticks(range(20), [n.split('__', 1)[1].replace('missingindicator_', 'eksik: ') for n in t20.feature], fontsize=8)
    axes[0].set_xlabel('Ortalama |katkı| (log-odds)')
    grp = imp.groupby('group').mean_abs.sum().reindex(core.GROUP_ORDER)
    axes[1].bar(grp.index, grp.values, color=[PALETTE[g] for g in grp.index])
    axes[1].set_title('Grup toplamı')
    fig.suptitle(f'Özellik katkıları · {core.MODEL_NAMES[shap_model]} · gen bazlı test', fontweight='bold', x=.02, ha='left')
    fig.tight_layout(); fig.savefig(FIG/'11_final_shap.png', dpi=200, facecolor='white'); plt.close(fig)
    examples = []
    for outcome, pick in (('TP', 'max'), ('TN', 'min'), ('FP', 'max'), ('FN', 'min')):
        part = test[test.outcome == outcome]
        if part.empty:
            continue
        i = part.score.idxmax() if pick == 'max' else part.score.idxmin()
        order = np.argsort(-np.abs(contrib[i]))[:6]
        examples.append(dict(outcome=outcome, variant=test.variant_key[i], gene=test.gene[i], label=int(test.label[i]),
                             score=float(test.score[i]),
                             top=[(names[j].split('__', 1)[1].replace('missingindicator_', 'eksik: '), float(contrib[i, j])) for j in order]))

    # 5. tuned results for the research-question table
    res = pd.read_csv(TABLES/'tuned_results.csv')
    sub = pd.read_csv(TABLES/'tuned_post2020_subset.csv')
    rep = pd.read_csv(TABLES/'tuned_repeated_splits.csv')
    leak = pd.read_csv(TABLES/'leakage_experiments_gene.csv')
    m = core.metrics(yt, pt, thr)
    ci = core.bootstrap_ci(yt, pt, thr, n=1000)
    write_report(model, shap_model, params, best, m, ci, thr, cal_rows, thr_rows, err, genes, gp, imp, examples, res, sub, rep, leak, test)
    atomic_json(MANIFEST, dict(model=model, explained_model=shap_model, threshold=thr, val_mcc=val_mcc, test=m, ci=ci,
                               calibration=cal_rows, thresholds=thr_rows, n_gene_performance=len(gp)))
    return model


def write_report(model, shap_model, params, best, m, ci, thr, cal, thr_rows, err, genes, gp, imp, examples, res, sub, rep, leak, test):
    name = core.MODEL_NAMES[model]
    R = lambda s, mo, setting='ayarlı', protocol='gene': res[(res.feature_set == s) & (res.model == mo) & (res.setting == setting) & (res.protocol == protocol)].iloc[0]
    grp = imp.groupby('group').mean_abs.sum().reindex(core.GROUP_ORDER)
    share = grp / grp.sum() * 100
    miss = imp[imp.missing_indicator].mean_abs.sum() / imp.mean_abs.sum() * 100
    c0, ci_iso = cal[0], cal[1]
    rp = rep[(rep.model == model) & (rep.setting == 'ayarlı')]
    abl = {g: R(f'ana−{g}', model).pr_auc - R('temel+G4+G5', model).pr_auc for g in core.GROUP_ORDER}
    s20 = sub[(sub.model == model) & (sub.setting == 'ayarlı')].iloc[0]
    L = ['# Nihai model değerlendirme raporu · Kromozom 22', '', '## Yöntem özeti', '',
         f"- **Ne yapıldı:** Hiperparametre ayarı sonunda eğitim bölümündeki gen gruplu 5 katlı çapraz doğrulamada PR-AUC değeri en yüksek olan ayarlı model ({name}) nihai model olarak seçildi ve gen bazlı 70/15/15 bölmenin test bölümünde ayrıntılı olarak incelendi: kalibrasyon, eşik analizi, karışıklık matrisi, hata analizi, gen bazlı başarı ve özellik katkıları (SHAP). Son bölümde araştırma sorularına kısa yanıtlar verildi. Bu sonuçlar kromozom 22 pilotuna aittir; tasarım aşaması için yön gösterici bir simülasyon niteliğindedir ve kesin başarı iddiası taşımaz.",
         '- **Neden yapıldı:** Tek bir başarı ölçütünün ötesinde modelin olasılıklarının güvenilirliğinin, hangi varyantlarda yanıldığının ve kararlarını hangi özelliklere dayandırdığının görülmesi için.',
         f"- **Ne bulundu:** Test PR-AUC {dec(m['pr_auc'])} [{dec(ci['pr_auc_lo'])}–{dec(ci['pr_auc_hi'])}], MCC {dec(m['mcc'])} [{dec(ci['mcc_lo'])}–{dec(ci['mcc_hi'])}]. Ham olasılıkların Brier skoru {dec(c0['brier'])}, izotonik kalibrasyondan sonra {dec(ci_iso['brier'])}. Katkıların %{dec(share['G4'], 1)}'i hazır skorlardan, %{dec(share['G5'], 1)}'i gnomAD özelliklerinden geldi.",
         '- **Alınan kararlar:** Ham olasılıklar kullanılacak; kalibrasyon eşlemesi uygulanmayacak (ek iyileşme sağlamadı). Nihai model test sonucuna göre değil, eğitim içi gen gruplu çapraz doğrulama sonucuna göre seçildi; 627 varyantlık doğrulama bölümü model sıralaması için kararsız bulunduğundan (hiperparametre ayarı raporu, Bölüm 4.5) daha büyük olan eğitim bölümündeki çapraz doğrulama tercih edildi. Kalibrasyon eşlemeleri yalnız doğrulama tahminleriyle uyarlandı. Eşik doğrulamada MCC en yüksek olacak biçimde seçildi.', '',
         '## 1. Nihai model', '',
         f"- Model: {name}; parametreler: " + ', '.join(f"{k}={dec(v, 4) if isinstance(v, float) else v}" for k, v in params.items()) + '.',
         '- Doğrulama PR-AUC (tüm modeller): ' + '; '.join(f"{core.MODEL_NAMES[k]} {dec(v['val_pr_auc'])}" for k, v in best.items()) + '.',
         '- Gen gruplu 5 katlı CV PR-AUC (ayarlı, eğitim bölümü): ' + '; '.join(f"{core.MODEL_NAMES[k]} {dec(v)}" for k, v in pd.read_csv(TABLES/'tuned_cv_consistency.csv').query("setting == 'ayarlı'").set_index('model').cv_pr_auc_mean.items()) + '.',
         f"- Özellik seti: G1–G3 + G5 + düşük/orta riskli hazır skorlar (`configs/feature_groups_v2.json`).",
         f"- Test: {fmt(len(test))} varyant ({fmt(int(test.label.sum()))} patojenik). Eşik {dec(thr, 3)}.", '',
         '| Ölçüt | Değer |', '|---|---:|']
    for k, lab in (('pr_auc', 'PR-AUC'), ('roc_auc', 'ROC-AUC'), ('mcc', 'MCC'), ('f1', 'F1'), ('precision', 'Kesinlik'),
                   ('recall', 'Duyarlılık'), ('specificity', 'Özgüllük'), ('brier', 'Brier (ham)')):
        L.append(f"| {lab} | {dec(m[k])} |")
    L += ['', '**Karışıklık matrisi** (satır: gerçek, sütun: tahmin)', '', '| | Tahmin benign | Tahmin patojenik |', '|---|---:|---:|',
          f"| Gerçek benign | {m['tn']} | {m['fp']} |", f"| Gerçek patojenik | {m['fn']} | {m['tp']} |", '',
          f"Beş farklı gen bazlı bölmede aynı parametrelerle PR-AUC {dec(rp.pr_auc.mean())} ± {dec(rp.pr_auc.std())}, MCC {dec(rp.mcc.mean())} ± {dec(rp.mcc.std())}.", '',
          '## 2. Kalibrasyon', '',
          'Kalibrasyon, tahmin edilen olasılıkların gözlenen patojenik oranlarıyla uyumunu gösterir. Eşlemeler doğrulama tahminleriyle uyarlanıp teste uygulandı. ECE: beklenen kalibrasyon hatası (10 eşit sayılı aralık).', '',
          '| Yöntem | Brier | ECE | Ortalama tahmin | Patojenik payı | PR-AUC |', '|---|---:|---:|---:|---:|---:|']
    for r in cal:
        L.append(f"| {r['method']} | {dec(r['brier'])} | {dec(r['ece'])} | {dec(r['mean_pred'])} | {dec(r['prevalence'])} | {dec(r['pr_auc'])} |")
    L += ['', '![Kalibrasyon](../../figures/modeling/08_calibration.png)', '', '*Ham ve kalibre edilmiş olasılıkların güvenilirlik eğrileri.*', '',
          '## 3. Eşik analizi', '', 'Eşikler doğrulama bölümünde belirlendi ve teste uygulandı.', '',
          '| Kural | Eşik | Kesinlik | Duyarlılık | MCC | F1 | YP | YN |', '|---|---:|---:|---:|---:|---:|---:|---:|']
    for r in thr_rows:
        L.append(f"| {r['rule']} | {dec(r['threshold'], 3)} | {dec(r['precision'])} | {dec(r['recall'])} | {dec(r['mcc'])} | {dec(r['f1'])} | {r['fp']} | {r['fn']} |")
    L += ['', 'YP: yanlış pozitif, YN: yanlış negatif. Klinik ön değerlendirmede patojenik varyantı kaçırmamak öncelikliyse yüksek duyarlılık eşiği, gereksiz incelemeyi azaltmak öncelikliyse yüksek kesinlik eşiği seçilebilir.', '',
          '![Eşik eğrileri](../../figures/modeling/09_threshold_curves.png)', '', '*Eşiğe göre kesinlik, duyarlılık, MCC ve F1.*', '',
          '## 4. Hata analizi', '', '| Sonuç | n | gnomAD AF eksik | AF medyanı | Ortalama yıldız | phyloP medyanı | CADD medyanı | Skor medyanı |',
          '|---|---:|---:|---:|---:|---:|---:|---:|']
    for o, r in err.iterrows():
        L.append(f"| {o} | {int(r.n) if not pd.isna(r.n) else 0} | %{dec(100 * r.af_missing, 1)} | {'' if pd.isna(r.af_median) else f'{r.af_median:.2e}'} | {dec(r.stars_mean, 2)} | {dec(r.phylop_median, 2)} | {dec(r.cadd_median, 1)} | {dec(r.score_median)} |")
    fp_absent = err.loc['FP', 'af_missing'] if 'FP' in err.index else np.nan
    fn_present = 1 - err.loc['FN', 'af_missing'] if 'FN' in err.index else np.nan
    e = lambda o, k: err.loc[o, k] if o in err.index else np.nan
    L += ['', f"gnomAD'de bulunmama (frekansın eksik olması) oranı yanlış pozitiflerde %{dec(100 * e('FP', 'af_missing'), 1)}, doğru negatiflerde %{dec(100 * e('TN', 'af_missing'), 1)}; yanlış negatiflerde %{dec(100 * e('FN', 'af_missing'), 1)}, doğru pozitiflerde %{dec(100 * e('TP', 'af_missing'), 1)}. Yani yanlış pozitifler gnomAD'de görülmeyen benign varyantlarda, yanlış negatifler ise gnomAD'de görülen patojenik varyantlarda yoğunlaşır: model frekans eksikliğini patojenite sinyali olarak kullanır ve bu sinyalin tersine döndüğü varyantlarda yanılır. Yanlış pozitiflerin korunmuşluk (phyloP medyanı {dec(e('FP', 'phylop_median'), 2)}) ve CADD (medyan {dec(e('FP', 'cadd_median'), 1)}) değerleri doğru pozitiflere yakındır; yanlış negatiflerde ise phyloP medyanı {dec(e('FN', 'phylop_median'), 2)} ile doğru pozitiflerden ({dec(e('TP', 'phylop_median'), 2)}) belirgin düşüktür. Hataların önemli bir kısmı birkaç gende toplanmıştır (aşağıdaki tablo); örneğin {int(genes.fp.sum())} yanlış pozitifin {int(genes.fp.max())} tanesi tek bir gende ({genes.fp.idxmax()}) görülür.", '',
          '| Gen | n | Patojenik | Hata | YP | YN |', '|---|---:|---:|---:|---:|---:|']
    for g, r in genes.sort_values(['errors', 'n'], ascending=False).head(10).iterrows():
        L.append(f"| {g} | {int(r.n)} | {int(r.pathogenic)} | {int(r.errors)} | {int(r.fp)} | {int(r.fn)} |")
    L += ['', '## 5. Gen bazlı başarı', '',
          f"Test bölümünde iki sınıfı da içeren ve en az 5 varyantı olan {len(gp)} gen için gen içi başarı hesaplandı. Gen içi ROC-AUC medyanı {dec(gp.roc_auc.median())} (en düşük {dec(gp.roc_auc.min())}, {gp.loc[gp.roc_auc.idxmin(), 'gene']}); gen içi MCC {dec(gp.mcc.min())}–{dec(gp.mcc.max())} aralığındadır. Sıralama gen içinde de büyük ölçüde doğrudur, ancak tek eşik her gende aynı derecede iyi çalışmaz (MCC farkları). Çoğu gende patojenik varyant sayısı 1–2 olduğundan gen içi değerler çok belirsizdir ve genelleme için güçlü kanıt sayılmaz; tüm genom ölçeklemesinde yeniden değerlendirilmelidir.", '',
          '| Gen | n | Patojenik | ROC-AUC | PR-AUC | MCC |', '|---|---:|---:|---:|---:|---:|']
    for r in gp.head(12).itertuples():
        L.append(f"| {r.gene} | {r.n} | {r.pathogenic} | {dec(r.roc_auc)} | {dec(r.pr_auc)} | {dec(r.mcc)} |")
    L += ['', '![Gen bazlı başarı](../../figures/modeling/10_gene_performance.png)', '', '*Gen içi ROC-AUC dağılımı ve en çok hata yapılan genler.*', '',
          '## 6. Özellik katkıları (SHAP)', '',
          (f"Nihai model Random Forest olduğundan katkılar, doğrulamada en iyi artırmalı ağaç modeli olan {core.MODEL_NAMES[shap_model]} için TreeSHAP ile hesaplandı. " if shap_model != model else
           ('Katkılar lojistik regresyonda katsayı × standartlaştırılmış değer olarak hesaplandı. ' if model == 'logistic_regression' else 'Katkılar TreeSHAP ile hesaplandı. ')) + 'Değerler log-odds ölçeğindedir.', '',
          '- En etkili 8 özellik: ' + ', '.join(f"`{n.split('__', 1)[1]}` ({dec(v)})" for n, v in zip(imp.feature.head(8), imp.mean_abs.head(8))) + '.',
          '- Grup payları: ' + ', '.join(f"{g} %{dec(v, 1)}" for g, v in share.items()) + f"; eksiklik göstergeleri %{dec(miss, 1)}.", '',
          '![SHAP](../../figures/modeling/11_final_shap.png)', '', '*Ortalama mutlak katkılar ve grup toplamları.*', '',
          '### 6.1. Örnek varyant açıklamaları', '']
    lab = {'TP': 'Doğru pozitif (en yüksek skor)', 'TN': 'Doğru negatif (en düşük skor)', 'FP': 'Yanlış pozitif (en yüksek skor)', 'FN': 'Yanlış negatif (en düşük skor)'}
    for e in examples:
        L.append(f"- **{lab[e['outcome']]}:** `{e['variant']}` ({e['gene']}), skor {dec(e['score'], 3)}. En büyük katkılar: " +
                 ', '.join(f"{n} ({'+' if v >= 0 else ''}{dec(v, 2)})" for n, v in e['top']) + '.')
    L += ['', 'Pozitif katkı patojenik yönüne, negatif katkı benign yönüne iter.', '',
          '## 7. Araştırma sorularına kısa yanıtlar', '',
          'Genel ön analiz raporunda üç araştırma sorusu (AS1–AS3) tanımlıdır; dördüncü bir soru tanımlı olmadığından son satır nihai modelin kullanılabilirliğine ilişkin ek bir değerlendirmedir.', '',
          '| Soru | Kısa yanıt | Dayanak |', '|---|---|---|',
          f"| AS1 · Özellik gruplarının katkısı | Hazır skorlar (düşük/orta risk) ve gnomAD en büyük katkıyı sağlar; korunmuşluk, amino asit ve bağlam tek başına daha düşük başarı verir ve tam setten çıkarıldığında etkisi küçüktür. Klinik etiketle eğitilmiş araçlar olmadan da yüksek başarı korunur. | Ayarlı {name}: temel {dec(R('temel', model).pr_auc)}, temel+G5 {dec(R('temel+G5', model).pr_auc)}, temel+G4 {dec(R('temel+G4', model).pr_auc)}, ana set {dec(R('temel+G4+G5', model).pr_auc)}; çıkarma farkları G4 {dec(abl['G4'])}, G5 {dec(abl['G5'])}, G1 {dec(abl['G1'])}. |",
          f"| AS2 · Genellenebilirlik | Rastgele bölme gen bazlı bölmeden iyimserdir; artırmalı ağaç modellerinde fark küçüktür; modeller görülmemiş genlere büyük ölçüde genellenir, ancak tek eşiğin başarısı genden gene değişir. | PR-AUC rastgele {dec(R('temel+G4+G5', model, protocol='random').pr_auc)} / gen bazlı {dec(R('temel+G4+G5', model).pr_auc)}; 5 tekrarlı gen bazlı bölme PR-AUC {dec(rp.pr_auc.mean())} ± {dec(rp.pr_auc.std())}; gen içi MCC {dec(gp.mcc.min())}–{dec(gp.mcc.max())}. |",
          f"| AS3 · Nadir varyantlar ve açıklanabilirlik | ClinVar'a 2020 sonrası eklenen (araçların görmediği) varyantlarda başarı korunur. SHAP katkıları hazır skorlar ve gnomAD üzerinde yoğunlaşır; gnomAD çıkarıldığında frekans bilgisi kaybolur ve başarı düşer. | 2020 sonrası alt küme PR-AUC {dec(s20.pr_auc)} (n={int(s20.n_test)}); SHAP grup payları G4 %{dec(share['G4'], 1)}, G5 %{dec(share['G5'], 1)}. |",
          f"| Ek · Nihai model kullanılabilir mi? | Sıralama başarısı yüksek ve kararlıdır; ham olasılıklar zaten iyi kalibredir ve küçük doğrulama kümesiyle yapılan ek kalibrasyon iyileşme sağlamamıştır. Model yalnız araştırma amaçlı bir ön sıralama aracıdır; klinik karar için kullanılamaz. | 5 tekrar PR-AUC {dec(rp.pr_auc.mean())} ± {dec(rp.pr_auc.std())}; Brier {dec(c0['brier'])} → {dec(ci_iso['brier'])} (izotonik). |", '',
          '## 8. Sınırlılıklar', '',
          f"- Test kümesi küçüktür ({fmt(len(test))} varyant); gen içi ve hata analizleri az sayıda varyanta dayanır.",
          '- Kalibrasyon eşlemeleri küçük doğrulama kümesiyle uyarlandı; izotonik eşleme bu boyutta basamaklı ve aşırı uyuma açıktır.',
          '- SHAP katkıları ilişkisel değil, modelin kullandığı sinyali gösterir; birbiriyle ilişkili özelliklerde katkı paylaşılır.',
          '- Yalnız kromozom 22 pilotudur.', '',
          '## 9. Yeniden çalıştırma', '', '```text', 'python -X utf8 -m src.modeling.final_eval', '```', '']
    REPORT.write_text('\n'.join(L), encoding='utf-8')


if __name__ == '__main__':
    main()
