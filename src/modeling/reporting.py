"""Figures and the Turkish report for the chr22 modelling pilot.

`python -m src.modeling.reporting` rebuilds figures and the report from the saved tables
without retraining.
"""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import precision_recall_curve, roc_curve

from ..data_processing.clinvar_io import ROOT
from ..data_processing.stage_common import dec, fmt, pct
from . import core

COLORS = {'dummy_most_frequent': '#b9c0c9', 'dummy_stratified': '#8a96a3', 'logistic_regression': '#65758a',
          'random_forest': '#3f7d4e', 'lightgbm': '#ab451a', 'xgboost': '#225c85'}
SET_ORDER = ['temel', 'temel+G5', 'temel+G4', 'temel+G4+G5']
ABLATION = ['tam−G1', 'tam−G2', 'tam−G3', 'tam−G4', 'tam−G5']
GROUP_NAMES = {'G1': 'Korunmuşluk', 'G2': 'Amino asit', 'G3': 'Genomik bağlam', 'G4': 'Hazır tahminciler (düşük/orta risk)',
               'G5': 'Popülasyon (gnomAD)'}
PRED = ROOT/'reports/tables/modeling/predictions_full_set.csv'


def _finish(fig, path, title):
    fig.suptitle(title, fontweight='bold', x=.02, ha='left')
    fig.tight_layout()
    fig.savefig(path, dpi=200, facecolor='white', bbox_inches='tight')
    plt.close(fig)


def figures(results, curves, shap_frame, folder):
    folder.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False, 'font.size': 9})
    if curves:
        rows = [dict(protocol=p, model=m, label=int(l), score=float(s)) for (p, m), (y, sc) in curves.items()
                for l, s in zip(y, sc)]
        pd.DataFrame(rows).to_csv(PRED, index=False)
    else:
        pred = pd.read_csv(PRED)
        curves = {(p, m): (g.label.to_numpy(), g.score.to_numpy()) for (p, m), g in pred.groupby(['protocol', 'model'])}
    made = {}
    # 1. PR and ROC curves, gene protocol, full feature set
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    for model in core.MODEL_NAMES:
        if ('gene', model) not in curves or model == 'dummy_most_frequent':
            continue
        y, s = curves[('gene', model)]
        p, r, _ = precision_recall_curve(y, s)
        r_ = results.query("protocol=='gene' and feature_set=='temel+G4+G5' and model==@model").iloc[0]
        axes[0].plot(r, p, color=COLORS[model], label=f"{core.MODEL_NAMES[model]} ({dec(r_.pr_auc)})")
        fpr, tpr, _ = roc_curve(y, s)
        axes[1].plot(fpr, tpr, color=COLORS[model], label=f"{core.MODEL_NAMES[model]} ({dec(r_.roc_auc)})")
    prev = y.mean()
    axes[0].axhline(prev, ls='--', color='grey', lw=.8)
    axes[0].set(xlabel='Duyarlılık (recall)', ylabel='Kesinlik (precision)', title='PR eğrisi (PR-AUC)', ylim=(0, 1.02))
    axes[1].plot([0, 1], [0, 1], ls='--', color='grey', lw=.8)
    axes[1].set(xlabel='Yanlış pozitif oranı', ylabel='Doğru pozitif oranı', title='ROC eğrisi (ROC-AUC)')
    for ax in axes:
        ax.legend(frameon=False, fontsize=8, loc='lower left' if ax is axes[0] else 'lower right')
    _finish(fig, folder/'01_pr_roc_gene.png', 'Gen bazlı test · tam özellik seti (temel+G4+G5)')
    made['01_pr_roc_gene'] = 'Gen bazlı testte tam özellik setiyle PR ve ROC eğrileri.'
    # 2. Heatmap model x feature set, PR-AUC, both protocols
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    models = [m for m in core.MODEL_NAMES if m in set(results.model)]
    for ax, protocol in zip(axes, ['gene', 'random']):
        sub = results[(results.protocol == protocol) & results.feature_set.isin(SET_ORDER)]
        mat = sub.pivot_table(index='model', columns='feature_set', values='pr_auc').reindex(index=models, columns=SET_ORDER)
        im = ax.imshow(mat.values, cmap='Blues', vmin=0, vmax=1, aspect='auto')
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                v = mat.values[i, j]
                if not np.isnan(v):
                    ax.text(j, i, dec(v, 2), ha='center', va='center', fontsize=8, color='white' if v > .6 else 'black')
        ax.set_xticks(range(len(SET_ORDER)), SET_ORDER, rotation=20)
        ax.set_yticks(range(len(models)), [core.MODEL_NAMES[m] for m in models])
        ax.set_title('Gen bazlı test' if protocol == 'gene' else 'Rastgele test')
        ax.grid(False)
    fig.colorbar(im, ax=axes, shrink=.8, label='PR-AUC')
    fig.suptitle('Model × özellik seti · PR-AUC', fontweight='bold', x=.02, ha='left')
    fig.savefig(folder/'02_heatmap_pr_auc.png', dpi=200, facecolor='white', bbox_inches='tight')
    plt.close(fig)
    made['02_heatmap_pr_auc'] = 'Model ve özellik setine göre test PR-AUC değerleri.'
    # 3. Ablation: drop in PR-AUC vs full set with CI, gene protocol, tree models + LR
    sub = results[(results.protocol == 'gene') & results.feature_set.isin(ABLATION + ['temel+G4+G5'])
                  & results.model.isin(['logistic_regression', 'random_forest', 'lightgbm', 'xgboost'])]
    full = sub[sub.feature_set == 'temel+G4+G5'].set_index('model').pr_auc
    fig, ax = plt.subplots(figsize=(9, 3.8))
    width = .2
    present = [m for m in ['logistic_regression', 'random_forest', 'lightgbm', 'xgboost'] if m in set(sub.model)]
    for k, model in enumerate(present):
        vals = [sub[(sub.model == model) & (sub.feature_set == a)].pr_auc.iloc[0] - full[model] for a in ABLATION]
        ax.bar(np.arange(len(ABLATION)) + (k - 1.5) * width, vals, width, color=COLORS[model], label=core.MODEL_NAMES[model])
    ax.axhline(0, color='black', lw=.8)
    ax.set_xticks(range(len(ABLATION)), [f"{a.split('−')[1]} çıkarıldı\n({GROUP_NAMES[a.split('−')[1]].split(' (')[0]})" for a in ABLATION])
    ax.set_ylabel('PR-AUC farkı (tam sete göre)')
    ax.legend(frameon=False, ncol=4, fontsize=8)
    _finish(fig, folder/'03_ablation_gene.png', 'Grup çıkarma (ablation) · gen bazlı test')
    made['03_ablation_gene'] = 'Her özellik grubu çıkarıldığında PR-AUC değişimi. Negatif değer, grubun katkısını gösterir.'
    # 4. Gene vs random, PR-AUC with CI (full set)
    sub = results[results.feature_set.eq('temel+G4+G5') & results.protocol.isin(['gene', 'random'])]
    fig, ax = plt.subplots(figsize=(9, 3.6))
    for k, protocol in enumerate(['random', 'gene']):
        s = sub[sub.protocol == protocol].set_index('model').reindex(models)
        x = np.arange(len(models)) + (k - .5) * .38
        ax.bar(x, s.pr_auc, .38, color='#8fb3cf' if protocol == 'random' else '#225c85',
               label='Rastgele 80/20' if protocol == 'random' else 'Gen bazlı 80/20')
        ax.errorbar(x, s.pr_auc, yerr=[s.pr_auc - s.pr_auc_lo, s.pr_auc_hi - s.pr_auc], fmt='none', ecolor='black', lw=.8, capsize=2)
    ax.set_xticks(range(len(models)), [core.MODEL_NAMES[m] for m in models], rotation=15)
    ax.set_ylabel('Test PR-AUC (%95 GA)')
    ax.set_ylim(0, 1)
    ax.legend(frameon=False)
    _finish(fig, folder/'04_gene_vs_random.png', 'Rastgele ve gen bazlı bölme · tam özellik seti')
    made['04_gene_vs_random'] = 'Rastgele ve gen bazlı testte PR-AUC ve bootstrap %95 güven aralıkları.'
    # 5. SHAP
    if shap_frame is None and (ROOT/'reports/tables/modeling/shap_xgboost_gene_full.csv').is_file():
        shap_frame = pd.read_csv(ROOT/'reports/tables/modeling/shap_xgboost_gene_full.csv')
    if shap_frame is not None:
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw=dict(width_ratios=[2, 1]))
        top = shap_frame.head(20).iloc[::-1]
        palette = {'G1': '#3f7d4e', 'G2': '#8a5a9e', 'G3': '#b08a2e', 'G4': '#ab451a', 'G5': '#225c85'}
        axes[0].barh(range(len(top)), top.mean_abs_shap, color=[palette.get(g, 'grey') for g in top.group])
        axes[0].set_yticks(range(len(top)), [n.split('__', 1)[1].replace('missingindicator_', 'eksik: ') for n in top.feature], fontsize=8)
        axes[0].set_xlabel('Ortalama |SHAP| (log-odds)')
        axes[0].set_title('En etkili 20 özellik')
        grp = shap_frame.groupby('group').mean_abs_shap.sum().reindex(core.GROUP_ORDER)
        axes[1].bar(grp.index, grp.values, color=[palette[g] for g in grp.index])
        axes[1].set_title('Grup toplamı')
        axes[1].set_ylabel('Toplam ortalama |SHAP|')
        _finish(fig, folder/'05_shap_xgboost.png', 'XGBoost · gen bazlı test · TreeSHAP katkıları')
        made['05_shap_xgboost'] = 'XGBoost (tam set) için gen bazlı test örneklerinde ortalama mutlak SHAP katkıları.'
    return made


def _ci(r, metric):
    return f"{dec(r[metric])} [{dec(r[metric + '_lo'])}–{dec(r[metric + '_hi'])}]"


def write_report(results, team, team_info, shap_frame, disjoint, df, splits, n_boot, figs, path, tables):
    R = results
    main_set = R[(R.protocol == 'gene') & (R.feature_set.isin(SET_ORDER))]
    full_g = R[(R.protocol == 'gene') & (R.feature_set == 'temel+G4+G5')].set_index('model')
    full_r = R[(R.protocol == 'random') & (R.feature_set == 'temel+G4+G5')].set_index('model')
    learned = full_g.loc[[m for m in core.MODEL_NAMES if m in full_g.index and not m.startswith('dummy')]]
    best = learned.pr_auc.idxmax()
    bg, br = full_g.loc[best], full_r.loc[best]
    base_best = R[(R.protocol == 'gene') & (R.feature_set == 'temel') & ~R.model.str.startswith('dummy')].sort_values('pr_auc').iloc[-1]
    g5_best = R[(R.protocol == 'gene') & (R.feature_set == 'temel+G5') & ~R.model.str.startswith('dummy')].sort_values('pr_auc').iloc[-1]
    g4_best = R[(R.protocol == 'gene') & (R.feature_set == 'temel+G4') & ~R.model.str.startswith('dummy')].sort_values('pr_auc').iloc[-1]
    hi = R[(R.protocol == 'gene') & (R.feature_set == 'tam+yüksek riskli')].set_index('model')
    abl = R[(R.protocol == 'gene') & R.feature_set.isin(ABLATION)]
    drops = {a.split('−')[1]: float((abl[abl.feature_set == a].set_index('model').pr_auc - full_g.pr_auc).loc[learned.index].mean())
             for a in ABLATION}
    biggest = min(drops, key=drops.get)
    rare = R[(R.protocol == 'gene_rare') & (R.feature_set == 'temel+G4+G5')].set_index('model')
    dummy = full_g.loc['dummy_stratified']
    gene_tr = int((splits['gene'] == 'train').sum())
    gene_te = int((splits['gene'] == 'test').sum())
    pos_te = int(df.label[splits['gene'] == 'test'].sum())
    random_drop = {m: float(full_r.loc[m, 'pr_auc'] - full_g.loc[m, 'pr_auc']) for m in learned.index}

    L = ['# Modelleme pilotu raporu · Kromozom 22', '', '## Yöntem özeti', '',
         f"- **Ne yapıldı:** Aşama 07 nihai veri seti (4.179 missense varyant; 3.326 benign, 853 patojenik) üzerinde altı model eğitildi: iki Dummy taban çizgisi, lojistik regresyon, Random Forest, LightGBM ve XGBoost. Dört özellik seti (AS1), beş grup çıkarma (ablation) deneyi ve yüksek riskli tahmincilerin eklendiği bir referans deneyi, gen bazlı ve rastgele katmanlı 80/20 bölmelerde (AS2) karşılaştırıldı; nadir varyant alt kümesi ve SHAP katkıları (AS3) ayrıca incelendi.",
         f"- **Neden yapıldı:** Özellik gruplarının katkısının, rastgele ve gen bazlı bölme arasındaki genelleme farkının ve sızıntı riskli araçların etkisinin ilk kez model düzeyinde ölçülmesi için.",
         f"- **Ne bulundu:** Gen bazlı testte en yüksek PR-AUC {core.MODEL_NAMES[best]} ile tam özellik setinde elde edildi: PR-AUC {_ci(bg, 'pr_auc')}, MCC {_ci(bg, 'mcc')} (köşeli parantez içinde %95 güven aralığı). Katmanlı Dummy modelinin PR-AUC değeri {dec(dummy.pr_auc)} idi. Rastgele bölmede aynı modelin PR-AUC değeri {dec(br.pr_auc)} oldu. Çıkarıldığında başarıyı en çok düşüren grup {biggest} ({GROUP_NAMES[biggest]}) oldu.",
         '- **Alınan kararlar:** Hiperparametre araması yapılmadı; makul varsayılanlar ve sabit tohum (2026) kullanıldı. Doldurma, eksiklik göstergeleri, ölçekleme ve one-hot kodlama yalnız eğitim bölümüne uyarlanan bir Pipeline içinde yapıldı. Sınıf eşiği, test verisine bakılmadan eğitim bölümündeki 5 katlı (gen bazlı protokolde gen gruplu) çapraz doğrulamayla MCC en yüksek olacak biçimde seçildi; 0,5 eşiğindeki sonuçlar da tablolarda verildi. Güven aralıkları test kümesinde 1.000 bootstrap ile hesaplandı.', '',
         '## 1. Veri, bölme ve deney düzeni', '',
         f"- Gen bazlı 80/20 bölme: eğitim {fmt(gene_tr)}, test {fmt(gene_te)} varyant ({fmt(pos_te)} patojenik). Eğitim ve test arasında ortak gen grubu {disjoint['gene'][0]}, ortak gen {disjoint['gene'][1]}; bu durum çalıştırma sırasında denetlendi.",
         f"- Rastgele katmanlı 80/20 bölme: aynı sınıf sayıları; temsilci gen sütununa göre {disjoint['random'][1]} gen hem eğitimde hem testte yer alır (Aşama 07'de tüm gen eşlemeleri sayıldığında bu değer 224'tür).",
         '- Özellik setleri (`configs/feature_groups.json`): **temel** = G1 korunmuşluk + G2 amino asit + G3 genomik bağlam; **temel+G5** = temel + gnomAD; **temel+G4** = temel + düşük/orta riskli hazır tahminciler; **temel+G4+G5** = tam set. Grup çıkarma deneylerinde tam setten her grup tek tek çıkarıldı. Yüksek riskli 12 araç yalnız referans deneyinde eklendi.',
         '- Sınıf dengesizliği için LR\'de `class_weight=balanced`, RF\'de `balanced_subsample`, LightGBM ve XGBoost\'ta eğitimdeki benign/patojenik oranı kadar `scale_pos_weight` kullanıldı. Bu ağırlıklandırma olasılıkları yükseltir; Brier skoru buna göre yorumlanmalıdır.',
         '- Ölçütler: ana ölçütler PR-AUC (ortalama kesinlik) ve MCC; destekleyici ölçütler F1, ROC-AUC, kesinlik, duyarlılık ve Brier. PR-AUC için rastgele düzey test kümesindeki patojenik payıdır (%{}).'.format(dec(100 * pos_te / gene_te, 1)), '',
         '## 2. Ana sonuçlar · gen bazlı test', '',
         'MCC, F1, kesinlik ve duyarlılık çapraz doğrulamayla seçilen eşikte verilmiştir.', '',
         '| Özellik seti | Model | PR-AUC [%95 GA] | MCC [%95 GA] | F1 | ROC-AUC | Kesinlik | Duyarlılık | Eşik |',
         '|---|---|---|---|---:|---:|---:|---:|---:|']
    for s in SET_ORDER:
        for m in core.MODEL_NAMES:
            r = main_set[(main_set.feature_set == s) & (main_set.model == m)]
            if r.empty:
                continue
            r = r.iloc[0]
            L.append(f"| {s} | {r.model_name} | {_ci(r, 'pr_auc')} | {_ci(r, 'mcc')} | {dec(r.f1)} | {dec(r.roc_auc)} | {dec(r.precision)} | {dec(r.recall)} | {dec(r.cv_threshold, 2)} |")
    L += ['', f"[results_all.csv](../../tables/modeling/results_all.csv) dosyası 0,5 eşiğindeki değerleri, karışıklık matrislerini ve Brier skorlarını da içerir.", '']
    for name in ('01_pr_roc_gene', '02_heatmap_pr_auc'):
        if name in figs:
            L += [f'![{figs[name]}](../../figures/modeling/{name}.png)', '', f'*{figs[name]}*', '']
    L += ['## 3. Rastgele ve gen bazlı bölme farkı (AS2)', '',
          '| Model | Rastgele PR-AUC | Gen bazlı PR-AUC | Fark | Rastgele MCC | Gen bazlı MCC |', '|---|---|---|---:|---|---|']
    for m in learned.index:
        L.append(f"| {core.MODEL_NAMES[m]} | {_ci(full_r.loc[m], 'pr_auc')} | {_ci(full_g.loc[m], 'pr_auc')} | {dec(random_drop[m])} | {_ci(full_r.loc[m], 'mcc')} | {_ci(full_g.loc[m], 'mcc')} |")
    mean_gap = np.mean(list(random_drop.values()))
    L += ['', f"Tam özellik setinde rastgele bölmenin PR-AUC değeri gen bazlı bölmeden ortalama {dec(mean_gap)} {'yüksektir' if mean_gap > 0 else 'düşüktür'}. "
          + ('Bu fark, aynı genlerin eğitim ve testte birlikte bulunmasının başarıyı olduğundan yüksek gösterebileceğini destekler. ' if mean_gap > 0.01 else 'Fark küçüktür; bu kohortta gen paylaşımının etkisi sınırlı görünmektedir. ')
          + 'İki protokolün test kümeleri farklı olduğundan fark eşleştirilmiş bir test değildir; güven aralıkları örtüştüğünde fark istatistiksel olarak kesin kabul edilmemelidir.', '']
    if '04_gene_vs_random' in figs:
        L += ['![Rastgele ve gen bazlı](../../figures/modeling/04_gene_vs_random.png)', '', f"*{figs['04_gene_vs_random']}*", '']
    L += ['## 4. Özellik gruplarının katkısı (AS1)', '',
          f"- Temel özelliklerle (korunmuşluk, amino asit, bağlam) en iyi gen bazlı PR-AUC {dec(base_best.pr_auc)} ({base_best.model_name}).",
          f"- gnomAD eklendiğinde (temel+G5) en iyi değer {dec(g5_best.pr_auc)} ({g5_best.model_name}).",
          f"- Düşük/orta riskli hazır tahminciler eklendiğinde (temel+G4) en iyi değer {dec(g4_best.pr_auc)} ({g4_best.model_name}).",
          f"- Üç grup birlikte (temel+G4+G5) en iyi değer {dec(bg.pr_auc)} ({core.MODEL_NAMES[best]}).", '',
          '### 4.1. Grup çıkarma (ablation)', '',
          'Tam setten her grup tek tek çıkarıldı. Değerler dört öğrenen modelin ortalama PR-AUC değişimidir (negatif = grup çıkarılınca başarı düştü).', '',
          '| Çıkarılan grup | Ortalama PR-AUC değişimi | LR | RF | LightGBM | XGBoost |', '|---|---:|---:|---:|---:|---:|']
    for a in ABLATION:
        g = a.split('−')[1]
        per = abl[abl.feature_set == a].set_index('model').pr_auc - full_g.pr_auc
        L.append(f"| {g} · {GROUP_NAMES[g]} | {dec(drops[g])} | " + ' | '.join(dec(per.get(m, np.nan)) for m in ['logistic_regression', 'random_forest', 'lightgbm', 'xgboost']) + ' |')
    L += ['', 'Gruplar birbiriyle ilişkilidir (örneğin hazır tahminciler korunmuşluk bilgisini de içerir). Bu nedenle bir grubun çıkarılmasıyla oluşan küçük düşüş, grubun bilgisinin diğer gruplarca karşılandığı anlamına gelebilir.', '']
    if '03_ablation_gene' in figs:
        L += ['![Ablation](../../figures/modeling/03_ablation_gene.png)', '', f"*{figs['03_ablation_gene']}*", '']
    L += ['### 4.2. Yüksek riskli tahmincilerle referans deneyi', '',
          'ClinVar/HGMD ile eğitilmiş 12 araç (ClinPred, REVEL, BayesDel_addAF vb.) eklendiğinde gen bazlı test sonuçları aşağıdadır. Bu sonuçlar sızıntı riski taşıdığı için ana sonuç olarak yorumlanmamalıdır.', '',
          '| Model | Tam set PR-AUC | + yüksek riskli PR-AUC | Fark |', '|---|---|---|---:|']
    for m in learned.index:
        L.append(f"| {core.MODEL_NAMES[m]} | {_ci(full_g.loc[m], 'pr_auc')} | {_ci(hi.loc[m], 'pr_auc')} | {dec(hi.loc[m, 'pr_auc'] - full_g.loc[m, 'pr_auc'])} |")
    L += ['', '## 5. Nadir varyant alt kümesi (AS3)', '',
          f"Gen bazlı testte gnomAD frekansı gözlenen ve AF < 10⁻³ olan varyantlar ayrıca değerlendirildi (aynı eşik). Bu alt kümede gnomAD'de bulunmayan varyantlar yer almadığı için frekans eksikliği sinyali kullanılamaz.", '',
          '| Model | Varyant | Patojenik | Patojenik payı | PR-AUC | MCC | ROC-AUC |', '|---|---:|---:|---:|---:|---:|---:|']
    for m in learned.index:
        if m in rare.index:
            r = rare.loc[m]
            L.append(f"| {core.MODEL_NAMES[m]} | {fmt(int(r.n_test))} | {fmt(int(r.test_pathogenic))} | {pct(int(r.test_pathogenic), int(r.n_test))} | {dec(r.pr_auc)} | {dec(r.mcc)} | {dec(r.roc_auc)} |")
    if shap_frame is not None:
        grp = shap_frame.groupby('group').mean_abs_shap.sum()
        share = (grp / grp.sum() * 100).reindex(core.GROUP_ORDER)
        top = shap_frame.head(5)
        miss = shap_frame[shap_frame.is_missing_indicator].mean_abs_shap.sum() / shap_frame.mean_abs_shap.sum() * 100
        L += ['', '## 6. Açıklanabilirlik (AS3 · XGBoost, TreeSHAP)', '',
              'XGBoost tam set modeli için gen bazlı test örneklerinde SHAP katkıları XGBoost\'un yerleşik TreeSHAP hesabıyla (`pred_contribs`) elde edildi. Katkılar log-odds ölçeğindedir.', '',
              '- En etkili beş özellik: ' + ', '.join(f"`{n.split('__', 1)[1]}` ({dec(v)})" for n, v in zip(top.feature, top.mean_abs_shap)) + '.',
              '- Grup payları (toplam ortalama |SHAP| içinde): ' + ', '.join(f"{g} %{dec(v, 1)}" for g, v in share.items()) + '.',
              f"- Eksiklik göstergelerinin toplam payı %{dec(miss, 1)}.", '']
        if '05_shap_xgboost' in figs:
            L += ['![SHAP](../../figures/modeling/05_shap_xgboost.png)', '', f"*{figs['05_shap_xgboost']}*", '']
    if len(team):
        L += ['## 7. Ekip pilotuyla karşılaştırma', '',
              f"Ekip pilotunun ilk model raporunda (uzak branch `burak/gnomad-chr22-pilot`) eşiksiz kohort (4.463 varyant), yalnız PASS gnomAD frekansı ve gen bazlı 70/15/15 bölme kullanıldı. Ayarlar doğrulama kümesinde seçildi ve gen bazlı testte XGBoost ile ortalama kesinlik 0,845, ROC-AUC 0,941 raporlandı. Karşılaştırılabilirlik için aynı kohort ve bölme yöntemi bu çalışmanın kodu ile yeniden üretildi ({fmt(team_info['n'])} varyant; eğitim {fmt(team_info['train'])}, test {fmt(team_info['test'])}, testte {fmt(team_info['test_pathogenic'])} patojenik). Modeller yalnız eğitim bölümüyle eğitildi; doğrulama bölümü kullanılmadı.", '',
              '| Özellik seti | Model | PR-AUC [%95 GA] | ROC-AUC | MCC |', '|---|---|---|---:|---:|']
        for r in team.itertuples():
            L.append(f"| {r.feature_set} | {r.model_name} | {dec(r.pr_auc)} [{dec(r.pr_auc_lo)}–{dec(r.pr_auc_hi)}] | {dec(r.roc_auc)} | {dec(r.mcc)} |")
        L += ['', 'Test kümelerinin üyeliği ve hiperparametre seçimi iki çalışmada farklı olabileceğinden değerler yaklaşık olarak karşılaştırılmalıdır.', '']
    L += ['## 8. Sınırlılıklar', '',
          f"- Test kümesi küçüktür ({fmt(gene_te)} varyant, {fmt(pos_te)} patojenik). Güven aralıkları geniştir; birçok model ve özellik seti arasındaki farklar aralıklar içinde kalır.",
          '- Hiperparametre araması yapılmadı. Sonuçlar varsayılan ayarları yansıtır ve modellerin üst sınırı değildir.',
          '- Tek bir gen bazlı bölme kullanıldı; farklı tohumlarla tekrarlı bölme yapılmadı.',
          '- Popülasyon özelliklerinde ACMG BA1 döngüselliği ve frekans eksikliğinin sınıfa bağlı olması başarıyı yükseltebilir.',
          '- Düşük/orta riskli hazır tahmincilerin bir kısmı (ör. PolyPhen-2, BayesDel_noAF) klinik kaynaklarla dolaylı ilişki taşır.',
          '- Sınıf ağırlıklandırması olasılık kalibrasyonunu bozar; Brier skorları mutlak olasılık kalitesi olarak yorumlanmamalıdır.',
          '- Yalnız kromozom 22 pilotudur.', '',
          '## 9. Yeniden çalıştırma', '', '```text', 'python scripts/build_final_dataset.py', 'python scripts/run_modeling.py', '```', '']
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('\n'.join(L), encoding='utf-8')
    return dict(best_model=best, best_gene=dict(pr_auc=bg.pr_auc, mcc=bg.mcc, ci=[bg.pr_auc_lo, bg.pr_auc_hi, bg.mcc_lo, bg.mcc_hi]),
                best_random=dict(pr_auc=br.pr_auc, mcc=br.mcc), ablation_mean_drop=drops,
                dummy_stratified_pr_auc=float(dummy.pr_auc), mean_random_minus_gene=float(mean_gap))


def main():
    from .experiments import TABLES, FIGURES, REPORT, MANIFEST, load_data, check_gene_disjoint, CONFIG
    results = pd.read_csv(TABLES/'results_all.csv')
    team = pd.read_csv(TABLES/'team_comparable.csv') if (TABLES/'team_comparable.csv').is_file() else pd.DataFrame()
    manifest = json.loads(MANIFEST.read_text(encoding='utf-8'))
    config = json.loads(CONFIG.read_text(encoding='utf-8'))
    df, splits = load_data(config)
    disjoint = {p: check_gene_disjoint(df, s) for p, s in splits.items()}
    figs = figures(results, {}, None, FIGURES)
    summary = write_report(results, team, manifest.get('team_comparable', {}),
                           pd.read_csv(TABLES/'shap_xgboost_gene_full.csv') if (TABLES/'shap_xgboost_gene_full.csv').is_file() else None,
                           disjoint, df, splits, manifest['bootstrap'], figs, REPORT, TABLES)
    manifest['summary'] = summary
    from ..utils.resource_monitor import atomic_json
    atomic_json(MANIFEST, manifest)


if __name__ == '__main__':
    main()
