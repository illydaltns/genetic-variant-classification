"""Figures and Turkish report for the hyperparameter tuning stage."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import precision_recall_curve

from ..data_processing.stage_common import dec, fmt
from . import core

FIG = 'reports/figures/modeling'
COLORS = {'logistic_regression': '#65758a', 'random_forest': '#3f7d4e', 'lightgbm': '#ab451a', 'xgboost': '#225c85'}
INTERPRETATION = "## 4.5. Yorum\n\n- **Ayar belirgin bir kazanç sağlamadı.** Tek test bölümünde ayarlı ve ayarsız modeller arasındaki PR-AUC farkları −0,004 ile +0,007 arasındadır; beş tekrarlı bölmede ortalama farklar −0,004 ile +0,009 arasındadır. Tüm farklar güven aralıkları ve tekrarlar arası standart sapma (0,006–0,023) içinde kalır. Önceki pilotta kullanılan varsayılan ayarlar bu veri boyutunda zaten yeterlidir.\n- **Doğrulama kümesi küçüktür ve model sıralaması kararsızdır.** Doğrulamada en yüksek PR-AUC lojistik regresyonda (0,921) görülürken, testte ve tekrarlı bölmelerde en düşük başarı yine lojistik regresyondadır. 627 varyantlık (128 patojenik) doğrulama kümesi model seçimi için gürültülüdür. Bu nedenle nihai model seçiminde eğitim bölümündeki gen gruplu 5 katlı çapraz doğrulama ölçütü kullanıldı (nihai değerlendirme raporu).\n- **Ağaç tabanlı artırmalı modeller en kararlı sonucu verdi.** LightGBM ve XGBoost tekrarlı bölmelerde 0,952–0,957 PR-AUC ve en düşük standart sapmayı (0,006–0,009) gösterdi.\n- **Araştırma sorularının yanıtları ayardan etkilenmedi.** AS1 sıralaması (temel < temel+G4 ≈ temel+G5 < ana set), grup çıkarma bulguları (G4 ve G5 çıkarıldığında belirgin düşüş, G1–G3 çıkarıldığında küçük değişim) ve 2020 sonrası alt kümedeki başarı, ayarlı ve ayarsız modellerde aynı yöndedir.\n- **Rastgele bölme farkı modele bağlıdır.** Lojistik regresyonda rastgele ve gen bazlı bölme arasındaki fark 0,07'ye çıkarken artırmalı ağaçlarda 0,003–0,020 düzeyindedir.\n- **Pilot niteliği.** Bu sonuçlar kromozom 22 pilotuna aittir ve tasarım aşaması için yön gösterici niteliktedir; kesin başarı iddiası taşımaz.\n\n"  # written after the 2026-12-13 run; update if results change

BURAK = dict(model='XGBoost', ap=0.845, roc=0.941, test_n=669, test_pos=153)


def _ci(r, m):
    lo, hi = r.get(f'{m}_lo'), r.get(f'{m}_hi')
    if lo is None or pd.isna(lo):
        return dec(r[m])
    return f"{dec(r[m])} [{dec(lo)}–{dec(hi)}]"


def figures(history, curves, root):
    folder = root/FIG
    plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False, 'font.size': 9})
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.4), sharey=True)
    for ax, (model, h) in zip(axes, history.groupby('model', sort=False)):
        h = h.sort_values('trial')
        ax.scatter(h.trial, h.val_pr_auc, s=10, color=COLORS[model], alpha=.6)
        ax.plot(h.trial, h.val_pr_auc.cummax(), color='black', lw=1)
        ax.set_title(core.MODEL_NAMES[model])
        ax.set_xlabel('Deneme')
    axes[0].set_ylabel('Doğrulama PR-AUC')
    fig.suptitle('Optuna optimizasyon geçmişi (siyah çizgi: o ana kadarki en iyi)', fontweight='bold', x=.02, ha='left')
    fig.tight_layout()
    fig.savefig(folder/'06_tuning_history.png', dpi=200, facecolor='white', bbox_inches='tight')
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(6.5, 4.6))
    for (model, setting), (y, s) in curves.items():
        p, r, _ = precision_recall_curve(y, s)
        ax.plot(r, p, color=COLORS[model], ls='-' if setting == 'ayarlı' else ':', lw=1.4 if setting == 'ayarlı' else 1,
                label=f'{core.MODEL_NAMES[model]} ({setting})')
    ax.axhline(y.mean(), ls='--', color='grey', lw=.8)
    ax.set(xlabel='Duyarlılık (recall)', ylabel='Kesinlik (precision)', ylim=(0, 1.02))
    ax.legend(frameon=False, fontsize=7.5, loc='lower left', ncol=2)
    fig.suptitle('Gen bazlı 70/15/15 test · ana set · PR eğrileri', fontweight='bold', x=.02, ha='left')
    fig.tight_layout()
    fig.savefig(folder/'07_tuned_pr_curves.png', dpi=200, facecolor='white', bbox_inches='tight')
    plt.close(fig)


def build(res, sub, rep, cv, history, best, curves, info, sets):
    from .tuning import REPORT, groups_v2, MODELS
    from ..data_processing.clinvar_io import ROOT
    figures(history, curves, ROOT)
    R = res
    main = R[(R.feature_set == 'temel+G4+G5') & (R.protocol == 'gene')]
    tuned = main[main.setting == 'ayarlı'].set_index('model')
    untuned = main[main.setting == 'ayarsız'].set_index('model')
    top = tuned.pr_auc.idxmax()
    rs = rep.groupby(['model', 'setting']).agg(pr=('pr_auc', 'mean'), pr_sd=('pr_auc', 'std'), mcc=('mcc', 'mean'),
                                                mcc_sd=('mcc', 'std'), n=('n_test', 'mean'), pos=('test_pathogenic', 'mean'))
    rnd = R[(R.protocol == 'random')]
    sz, pos = info['sizes'], info['pathogenic']
    gain = {m: tuned.loc[m, 'pr_auc'] - untuned.loc[m, 'pr_auc'] for m in MODELS}
    rep_gain = {m: rs.loc[(m, 'ayarlı'), 'pr'] - rs.loc[(m, 'ayarsız'), 'pr'] for m in MODELS}
    L = ['# Hiperparametre ayarı raporu · Kromozom 22', '', '## Yöntem özeti', '',
         f"- **Ne yapıldı:** Lojistik regresyon, Random Forest, LightGBM ve XGBoost için Optuna (TPE, tohum 2026) ile model başına {info['n_trials']} deneme yapıldı. Ayar gen bazlı 70/15/15 bölmenin yalnız eğitim ve doğrulama bölümleriyle yürütüldü; test bölümü yalnız en sonda bir kez kullanıldı. Ayarlı parametrelerle araştırma sorusu deneyleri (AS1 özellik setleri, grup çıkarma, rastgele bölme, 2020 sonrası alt küme) yinelendi ve {info['repeats']} farklı gen bazlı bölmede kararlılık ölçüldü.",
         '- **Neden yapıldı:** Önceki pilot varsayılan ayarlarla yürütülmüştü; sonuçların modellerin gerçek kapasitesini yansıtıp yansıtmadığının ve sıralamanın ayardan etkilenip etkilenmediğinin görülmesi için.',
         f"- **Ne bulundu:** Gen bazlı testte en iyi ayarlı model {core.MODEL_NAMES[top]} oldu: PR-AUC {_ci(tuned.loc[top], 'pr_auc')}, MCC {_ci(tuned.loc[top], 'mcc')}. Ayarsız hâline göre fark {dec(gain[top])}. Beş tekrarlı bölmede ortalama PR-AUC {dec(rs.loc[(top, 'ayarlı'), 'pr'])} ± {dec(rs.loc[(top, 'ayarlı'), 'pr_sd'])} (ayarsız {dec(rs.loc[(top, 'ayarsız'), 'pr'])} ± {dec(rs.loc[(top, 'ayarsız'), 'pr_sd'])}).",
         '- **Alınan kararlar:** Özellik seti sızıntı denetiminde önerilen ana settir (G1–G3 + G5 + düşük/orta riskli hazır skorlar; `configs/feature_groups_v2.json`). Amaç doğrulama PR-AUC değeridir; eşitlikte doğrulama MCC değeri kullanıldı. LightGBM ve XGBoost için ağaç sayısı doğrulama bölümünde erken durdurmayla belirlendi. Ön işleme yalnız eğitim bölümüne uyarlandı. Sınıf eşiği doğrulama bölümünde MCC en yüksek olacak biçimde seçildi. İlk deneme olarak ayarsız (önceki pilot) parametreleri verildi; böylece doğrulama bölümünde varsayılandan kötü bir sonuç seçilemez (test sonucunda bu güvence yoktur).', '',
         '## 1. Bölme ve düzen', '',
         f"- Gen bazlı 70/15/15 bölme (Aşama 07): eğitim {fmt(sz['train'])} ({fmt(pos['train'])} patojenik), doğrulama {fmt(sz['validation'])} ({fmt(pos['validation'])}), test {fmt(sz['test'])} ({fmt(pos['test'])}). Bölümler arasında ortak gen grubu yoktur; bu çalıştırma sırasında denetlendi.",
         '- Bölme yöntemi, ekip pilotunun (uzak branch `burak/gnomad-chr22-pilot`) 70/15/15 gen bazlı bölmesiyle aynıdır: en büyük bağlı bileşenden başlanarak her bileşen sınıf hedeflerine en iyi uyan bölüme atanır. Fark yalnız kohorttadır (bu çalışmada en az 1 yıldız, 4.179 varyant; ekip pilotunda eşiksiz, 4.463 varyant).',
         '- Ayarsız sonuçlar, önceki pilotun model ayarlarıyla aynı bölme ve aynı eşik kuralıyla üretildi; böylece fark yalnız hiperparametrelerden gelir.',
         f"- Kararlılık için tohumları {core.SEED + 1}–{core.SEED + info['repeats']} olan {info['repeats']} ek gen bazlı 70/15/15 bölme üretildi (bileşenler rastgele sırayla aynı hedef kuralına göre atandı). Bu bölmelerde parametreler yeniden ayarlanmadı.", '',
         '## 2. En iyi parametreler', '', '| Model | Doğrulama PR-AUC | Doğrulama MCC | Seçilen deneme | Parametreler |', '|---|---:|---:|---:|---|']
    for m in MODELS:
        b = best[m]
        par = ', '.join(f"{k}={dec(v, 4) if isinstance(v, float) else v}" for k, v in b['params'].items())
        L.append(f"| {core.MODEL_NAMES[m]} | {dec(b['val_pr_auc'])} | {dec(b['val_mcc'])} | {b['trial']} | {par} |")
    L += ['', 'Tam liste: `reports/manifests/tuned_best_params.json`; tüm denemeler: `reports/tables/modeling/tuned_optuna_history.csv`.', '',
          '![Optimizasyon geçmişi](../../figures/modeling/06_tuning_history.png)', '', '*Doğrulama PR-AUC değerinin denemelere göre değişimi.*', '',
          '### 2.1. Aşırı uyum denetimi', '',
          'Seçilen parametreler eğitim bölümünde gen gruplu 5 katlı çapraz doğrulamayla da sınandı. Ayarlı ve ayarsız değerler arasındaki fark doğrulama kazancıyla aynı yöndeyse seçimin doğrulama kümesine aşırı uyum göstermediği kabul edilir.', '',
          '| Model | CV PR-AUC ayarlı | CV PR-AUC ayarsız | Fark |', '|---|---|---|---:|']
    cvp = cv.set_index(['model', 'setting'])
    for m in MODELS:
        a, u = cvp.loc[(m, 'ayarlı')], cvp.loc[(m, 'ayarsız')]
        L.append(f"| {core.MODEL_NAMES[m]} | {dec(a.cv_pr_auc_mean)} ± {dec(a.cv_pr_auc_std)} | {dec(u.cv_pr_auc_mean)} ± {dec(u.cv_pr_auc_std)} | {dec(a.cv_pr_auc_mean - u.cv_pr_auc_mean)} |")
    L += ['', '## 3. Ana sonuçlar · gen bazlı test (bir kez)', '',
          f"Test {fmt(sz['test'])} varyant ({fmt(pos['test'])} patojenik). Köşeli parantez içinde %95 bootstrap güven aralığı ({fmt(info['n_boot'])} örnekleme). Son iki sütun {info['repeats']} tekrarlı bölmenin ortalaması ± standart sapmasıdır.", '',
          '| Model | Ayar | PR-AUC [%95 GA] | MCC [%95 GA] | ROC-AUC | F1 | 5 tekrar PR-AUC | 5 tekrar MCC |', '|---|---|---|---|---:|---:|---|---|']
    for m in MODELS:
        for s, frame in (('ayarlı', tuned), ('ayarsız', untuned)):
            r = frame.loc[m].to_dict()
            q = rs.loc[(m, s)]
            L.append(f"| {core.MODEL_NAMES[m]} | {s} | {_ci(r, 'pr_auc')} | {_ci(r, 'mcc')} | {dec(r['roc_auc'])} | {dec(r['f1'])} | {dec(q.pr)} ± {dec(q.pr_sd)} | {dec(q.mcc)} ± {dec(q.mcc_sd)} |")
    L += ['', 'Ayarın PR-AUC kazancı (tek test / 5 tekrar ortalaması): ' + '; '.join(f"{core.MODEL_NAMES[m]} {dec(gain[m])} / {dec(rep_gain[m])}" for m in MODELS) + '.', '',
          '![PR eğrileri](../../figures/modeling/07_tuned_pr_curves.png)', '', '*Ayarlı (düz) ve ayarsız (noktalı) modellerin test PR eğrileri.*', '',
          '## 4. Araştırma soruları ayarlı modellerle', '', '### 4.1. Özellik setleri (AS1)', '',
          '| Özellik seti | Model | Ayarlı PR-AUC [%95 GA] | Ayarsız PR-AUC | Ayarlı MCC |', '|---|---|---|---:|---:|']
    for s in ('temel', 'temel+G5', 'temel+G4', 'temel+G4+G5'):
        for m in MODELS:
            a = R[(R.feature_set == s) & (R.model == m) & (R.setting == 'ayarlı') & (R.protocol == 'gene')].iloc[0].to_dict()
            u = R[(R.feature_set == s) & (R.model == m) & (R.setting == 'ayarsız') & (R.protocol == 'gene')].iloc[0]
            L.append(f"| {s} | {core.MODEL_NAMES[m]} | {_ci(a, 'pr_auc')} | {dec(u.pr_auc)} | {dec(a['mcc'])} |")
    L += ['', 'Bu bölümdeki parametreler ana sette ayarlanmış değerlerdir; özellik setleri için ayrı ayar yapılmadı.', '',
          '### 4.2. Grup çıkarma (ablation)', '', '| Çıkarılan grup | Model | Ayarlı PR-AUC | Ana sete göre fark | Ayarsız fark |', '|---|---|---:|---:|---:|']
    full_t = R[(R.feature_set == 'temel+G4+G5') & (R.protocol == 'gene') & (R.setting == 'ayarlı')].set_index('model').pr_auc
    full_u = R[(R.feature_set == 'temel+G4+G5') & (R.protocol == 'gene') & (R.setting == 'ayarsız')].set_index('model').pr_auc
    for gid in core.GROUP_ORDER:
        for m in MODELS:
            a = R[(R.feature_set == f'ana−{gid}') & (R.model == m) & (R.setting == 'ayarlı')].pr_auc.iloc[0]
            u = R[(R.feature_set == f'ana−{gid}') & (R.model == m) & (R.setting == 'ayarsız')].pr_auc.iloc[0]
            L.append(f"| {gid} | {core.MODEL_NAMES[m]} | {dec(a)} | {dec(a - full_t[m])} | {dec(u - full_u[m])} |")
    L += ['', '### 4.3. Rastgele ve gen bazlı bölme (AS2)', '', '| Model | Ayar | Rastgele PR-AUC [%95 GA] | Gen bazlı PR-AUC [%95 GA] | Fark |', '|---|---|---|---|---:|']
    for m in MODELS:
        for s in ('ayarlı', 'ayarsız'):
            a = rnd[(rnd.model == m) & (rnd.setting == s)].iloc[0].to_dict()
            g = main[(main.model == m) & (main.setting == s)].iloc[0].to_dict()
            L.append(f"| {core.MODEL_NAMES[m]} | {s} | {_ci(a, 'pr_auc')} | {_ci(g, 'pr_auc')} | {dec(a['pr_auc'] - g['pr_auc'])} |")
    L += ['', '### 4.4. ClinVar 2020 sonrası eklenen test varyantları', '',
          f"Gen bazlı test bölümünde ClinVar 2020-06-09 sürümünde bulunmayan {fmt(info['new_test'])} varyant ayrıca değerlendirildi (eşik aynı).", '',
          '| Model | Ayar | n | Patojenik | PR-AUC [%95 GA] | MCC [%95 GA] |', '|---|---|---:|---:|---|---|']
    for r in sub.to_dict('records'):
        L.append(f"| {r['model_name']} | {r['setting']} | {r['n_test']} | {r['test_pathogenic']} | {_ci(r, 'pr_auc')} | {_ci(r, 'mcc')} |")
    L += [''] + INTERPRETATION.splitlines()
    L += ['', '## 5. Ekip pilotunun ayarlı sonucuyla karşılaştırma', '',
          f"Ekip pilotunda ayar, iki aday parametre kümesi ve sınıf ağırlığı seçeneği arasından doğrulama ortalama kesinliğiyle yapıldı; gen bazlı testte en iyi model {BURAK['model']} ile ortalama kesinlik {dec(BURAK['ap'])}, ROC-AUC {dec(BURAK['roc'])} raporlandı (test {fmt(BURAK['test_n'])} varyant, {fmt(BURAK['test_pos'])} patojenik). Ekip pilotunun özellik seti dört korunmuşluk skoru, amino asitler ve gnomAD frekansından oluşur; bu çalışmanın ana seti buna ek olarak genomik bağlam, düşük/orta riskli hazır skorlar ve ayrıntılı gnomAD özelliklerini içerir. Kohort ve özellik seti farklı olduğundan değerler doğrudan karşılaştırılmamalıdır; aynı bölme ve kohortta ekip özellik setiyle yapılan önceki yeniden üretim (modelleme pilotu raporu, Bölüm 7) PR-AUC 0,82–0,84 aralığında sonuç vermişti.", '',
          '## 6. Sınırlılıklar', '',
          f"- Test kümesi küçüktür ({fmt(sz['test'])} varyant, {fmt(pos['test'])} patojenik); tek test sonucundaki farklar güven aralıkları içinde kalabilir. Bu nedenle beş tekrarlı bölme sonuçları da verildi.",
          '- Tekrarlı bölmelerde parametreler yeniden ayarlanmadı; ayar ilk bölmenin doğrulama kümesinde yapıldı. Tekrarlı bölmelerin bir kısmı ilk bölmenin doğrulama varyantlarını test bölümünde içerebilir; bu nedenle tekrarlı sonuçlar ayarlı modeller için hafif iyimser olabilir.',
          '- Özellik setleri ve grup çıkarma deneyleri için ayrı ayar yapılmadı.',
          '- Doğrulama bölümü küçüktür; ayar sonucu bu bölümün varyant bileşimine duyarlıdır. Çapraz doğrulama denetimi bu riski kısmen azaltır.',
          '- Yalnız kromozom 22 pilotudur.', '',
          '## 7. Yeniden çalıştırma', '', '```text', 'python scripts/run_tuning.py', '```', '']
    REPORT.write_text('\n'.join(L), encoding='utf-8')
