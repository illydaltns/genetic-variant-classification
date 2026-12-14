"""Report for the methodological extensions (reads the tables written by methods.py and nested_cv.py).

    python -X utf8 -m src.modeling.methods_report
"""
import json

import numpy as np
import pandas as pd

from ..data_processing.clinvar_io import ROOT
from ..data_processing.stage_common import dec, fmt
from . import core, methods

T = ROOT/'reports/tables/modeling'
REPORT = ROOT/'reports/eda/modeling/YONTEMSEL_IYILESTIRMELER_RAPORU.md'

REFS = [
    'D. G. Grimm, C.-A. Azencott, F. Aicheler, et al., "The evaluation of tools used to predict the impact of missense variants is hindered by two types of circularity," *Hum. Mutat.*, vol. 36, no. 5, pp. 513–523, 2015, doi: 10.1002/humu.22768.',
    'V. Pejaver, A. B. Byrne, B.-J. Feng, et al., "Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria," *Am. J. Hum. Genet.*, vol. 109, no. 12, pp. 2163–2177, 2022, doi: 10.1016/j.ajhg.2022.10.013.',
    'S. V. Tavtigian, M. S. Greenblatt, S. M. Harrison, et al., "Modeling the ACMG/AMP variant classification guidelines as a Bayesian classification framework," *Genet. Med.*, vol. 20, no. 9, pp. 1054–1060, 2018, doi: 10.1038/gim.2017.210.',
    'S. Richards, N. Aziz, S. Bale, et al., "Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology," *Genet. Med.*, vol. 17, no. 5, pp. 405–424, 2015, doi: 10.1038/gim.2015.30.',
    'E. R. DeLong, D. M. DeLong, and D. L. Clarke-Pearson, "Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach," *Biometrics*, vol. 44, no. 3, pp. 837–845, 1988, doi: 10.2307/2531595.',
    'X. Sun and W. Xu, "Fast implementation of DeLong\'s algorithm for comparing the areas under correlated receiver operating characteristic curves," *IEEE Signal Process. Lett.*, vol. 21, no. 11, pp. 1389–1393, 2014, doi: 10.1109/LSP.2014.2337313.',
    'S. Holm, "A simple sequentially rejective multiple test procedure," *Scand. J. Stat.*, vol. 6, no. 2, pp. 65–70, 1979.',
    'Y. Benjamini and Y. Hochberg, "Controlling the false discovery rate: a practical and powerful approach to multiple testing," *J. R. Stat. Soc. Ser. B*, vol. 57, no. 1, pp. 289–300, 1995, doi: 10.1111/j.2517-6161.1995.tb02031.x.',
    'S. Varma and R. Simon, "Bias in error estimation when using cross-validation for model selection," *BMC Bioinformatics*, vol. 7, art. 91, 2006, doi: 10.1186/1471-2105-7-91.',
    'N. M. Ioannidis, J. H. Rothstein, V. Pejaver, et al., "REVEL: an ensemble method for predicting the pathogenicity of rare missense variants," *Am. J. Hum. Genet.*, vol. 99, no. 4, pp. 877–885, 2016, doi: 10.1016/j.ajhg.2016.08.016.',
    'M. Mitchell, S. Wu, A. Zaldivar, et al., "Model cards for model reporting," in *Proc. Conf. Fairness, Accountability, and Transparency (FAT\\* \'19)*, 2019, pp. 220–229, doi: 10.1145/3287560.3287596.',
    'P. Rentzsch, D. Witten, G. M. Cooper, J. Shendure, and M. Kircher, "CADD: predicting the deleteriousness of variants throughout the human genome," *Nucleic Acids Res.*, vol. 47, no. D1, pp. D886–D894, 2019, doi: 10.1093/nar/gky1016.',
    'T. Gebru, J. Morgenstern, B. Vecchione, et al., "Datasheets for datasets," *Commun. ACM*, vol. 64, no. 12, pp. 86–92, 2021, doi: 10.1145/3458723.',
]


def p_fmt(p):
    return '<0,001' if p < 0.001 else dec(p, 3)


def ci(r, k, d=3):
    return f"{dec(r[k], d)} [{dec(r[k + '_lo'], d)}–{dec(r[k + '_hi'], d)}]"


def _deep():
    return json.loads((ROOT/'reports/manifests/deep_checks_manifest.json').read_text(encoding='utf-8'))


def leakage_followup():
    chk = json.loads((ROOT/'reports/manifests/leakage_check_manifest.json').read_text(encoding='utf-8'))
    c = chk['checks']
    res = pd.read_csv(T/'leakage_check_results.csv')
    cc = pd.read_csv(T/'deep_c_vs_cminus.csv')
    ov = pd.read_csv(T/'deep_cadd_overlap.csv')
    sh = pd.read_csv(T/'deep_c_vs_cminus_shap.csv', index_col=0)
    fin = pd.read_csv(T/'leakage_check_final_model.csv')
    names = {'pr_auc': 'PR-AUC', 'roc_auc': 'ROC-AUC', 'mcc': 'MCC', 'sensitivity': 'Duyarlılık', 'specificity': 'Özgüllük'}
    L = ['### 1.3. Sızıntı denetiminin ek kontrolleri: c ve d setleri', '',
         'Sızıntı denetiminde önerilen **c seti** (temel + G5 + düşük ve orta riskli hazır skorlar) ile **d seti** (önceki tam set) kod düzeyinde yeniden denetlendi. Sütun listeleri ve risk eşlemesi `reports/tables/modeling/leakage_check_columns.csv` dosyasındadır.', '',
         f"- c seti {c['c_n_columns']} sütundan, model hattındaki dönüşümlerden (eksiklik göstergeleri ve tek-sıcak kodlama) sonra {c['c_n_transformed']} sütundan oluşur. Hem ham sütunlarda hem dönüştürülmüş sütunlarda PolyPhen-2, FATHMM, DEOGEN2, BayesDel, MutationTaster, REVEL, ClinPred, Meta*, M-CAP, MPC, VEST, MVP, MutPred adlarını ya da `_pred`, `rankscore`/`converted` türevlerini içeren **hiçbir sütun bulunmadı**; denetim bir sütun bulursa betik hata verecek biçimde yazıldı.",
         f"- Hiperparametre ayarında ve nihai modelde kullanılan ana set c seti ile birebir aynıdır ({'doğrulandı' if c['main_tuned_set_equals_c'] else 'FARKLI'}).",
         f"- **d seti temiz değildir:** yüksek riskli {', '.join(x for x in c['d_high_or_uncertain'] if not x.startswith(('BayesDel', 'MutationTaster')))} ile belirsiz riskli {', '.join(x for x in c['d_high_or_uncertain'] if x.startswith(('BayesDel', 'MutationTaster')))} sütunlarını içerir. d setinin sonuçları yalnız karşılaştırma amaçlıdır ve ana sonuç olarak kullanılmamalıdır.", '',
         '**Zamansal alt kümede prevalans etkisi.** 2020 sonrası eklenen test varyantlarında patojenik oranı tüm testten düşüktür; PR-AUC prevalansa bağlı olduğundan alt kümeler arasındaki PR-AUC farkı yanıltıcı olabilir. Bu nedenle ROC-AUC, MCC, PR-AUC / prevalans oranı ve benign varyantları tüm testin prevalansına göre yeniden ağırlıklandırarak hesaplanan **prevalansa göre düzeltilmiş PR-AUC** birlikte verildi (sızıntı denetimi protokolü: gen bazlı 80/20, XGBoost).', '',
         '| Set | Alt küme | n | Patojenik oranı | PR-AUC | PR-AUC / prevalans | Düzeltilmiş PR-AUC | ROC-AUC | MCC |', '|---|---|---:|---:|---:|---:|---:|---:|---:|']
    for r in res[res.model == 'xgboost'].itertuples():
        L.append(f"| {r.feature_set} | {r.subset} | {r.n} | {dec(r.prevalence)} | {dec(r.pr_auc)} | {dec(r.pr_auc_over_prevalence, 2)} | {dec(r.pr_auc_adjusted)} | {dec(r.roc_auc)} | {dec(r.mcc)} |")
    R = lambda s, sub: res[(res.model == 'xgboost') & (res.feature_set.str.startswith(s)) & (res.subset == sub)].iloc[0]
    L += ['', f"Prevalans düzeltmesinden sonra c setinin 2020 sonrası alt kümedeki PR-AUC değeri ({dec(R('c:', '2020 sonrası').pr_auc_adjusted)}) tüm testteki değerden ({dec(R('c:', 'tüm test').pr_auc)}) düşük değil, biraz yüksektir; ROC-AUC da benzerdir. Bu nedenle ham PR-AUC'deki küçük düşüş büyük ölçüde prevalans farkıyla açıklanır; yeni varyantlarda belirgin bir başarı kaybı görülmez. 2020 öncesi alt kümede (n={R('c:', '2020 öncesi (ClinVar 2020-06-09' + chr(39) + 'da var)').n}) ROC-AUC ve düzeltilmiş PR-AUC daha yüksektir; bu, araçların eski ClinVar varyantlarını görmüş olabileceği yönündeki beklentiyle uyumludur ancak bu alt küme küçüktür ve patojenik oranı farklıdır.", '',
          f"**Zamansal testin sınırlılığı.** ClinVar'a 2020 sonrasında eklenmiş olmak, varyantın daha önce HGMD ya da UniProt humsavar gibi başka kaynaklarda bulunmadığı anlamına gelmez; bu kaynaklarla eğitilmiş araçlar için zamansal test tam örtüşmesiz değildir. Kaba bir denetim olarak ClinVar kayıtlarındaki dış bağlantılar incelendi: kohortta {chk['cohort_uniprot']} varyantın UniProtKB (humsavar VAR_ kimliği), {chk['cohort_omim']} varyantın OMIM alel kaydı bağlantısı vardır; 2020 sonrası {chk['post2020_test']} test varyantından yalnız {chk['post2020_test_uniprot']}'ında UniProt ve {chk['post2020_test_omim']}'inde OMIM bağlantısı bulundu. Bu bağlantılara sahip varyantlar çıkarıldığında sonuçlar değişmedi (tablodaki son satırlar). HGMD lisanslı olduğundan doğrudan denetlenemedi; bu bir sınırlılık olarak kalır.", '',
          "**c ve c− karşılaştırması.** CADD, DANN ve Eigen; birleşik skorlardır: CADD'in girdi özellikleri arasında SIFT ve PolyPhen-2 skorları da bulunur [12]; DANN, CADD'in eğitim verisi ve özellikleriyle eğitilmiştir; Eigen'in girdileri bu raporda ayrıca doğrulanmadı. PolyPhen-2 yüksek riskli kabul edildiğinden bu araçlar dolaylı bir sızıntı yolu olabilir. Bu nedenle c setinden CADD_raw, CADD_phred, DANN ve iki Eigen skoru çıkarılarak **c−** seti oluşturuldu. Tüm ölçütler aynı eşik kuralıyla (eğitim içi gen gruplu CV ile seçilen MCC-optimal eşik) hesaplandı; farklar (c − c−) için 2.000 örneklemeli eşli bootstrap %95 güven aralığı verildi.", '',
          '| Model | Alt küme | Ölçüt | c | c− | Fark (c − c−) [%95 GA] |', '|---|---|---|---:|---:|---|']
    for r in cc.itertuples():
        L.append(f"| {core.MODEL_NAMES[r.model]} | {r.subset} | {names[r.metric]} | {dec(r.first)} | {dec(r.second)} | {dec(getattr(r, 'diff'))} [{dec(r.lo)}–{dec(r.hi)}] |")
    F = lambda s, sub: fin[(fin.feature_set == s) & (fin.subset == sub)].iloc[0]
    L += ['', f"Ayarlı nihai XGBoost (gen bazlı 70/15/15) ile: ana set PR-AUC {dec(F('ana set (= c)', 'tüm test').pr_auc)}, MCC {dec(F('ana set (= c)', 'tüm test').mcc)}; CADD/DANN/Eigen çıkarılınca PR-AUC {dec(F('ana set − CADD/DANN/Eigen', 'tüm test').pr_auc)}, MCC {dec(F('ana set − CADD/DANN/Eigen', 'tüm test').mcc)}. 2020 sonrası alt kümede sırasıyla {dec(F('ana set (= c)', '2020 sonrası').pr_auc)} ve {dec(F('ana set − CADD/DANN/Eigen', '2020 sonrası').pr_auc)}.", '',
          '| Hedef skor | G1–G3 ile açıklanan varyans (doğrusal, R²) | G1–G3 ile açıklanan varyans (ağaç, R²) | En ilişkili G1 özelliği (Spearman) | Tek başına ROC-AUC |', '|---|---:|---:|---|---:|']
    for r in ov.itertuples():
        L.append(f"| {r.target} | {dec(r.r2_linear_G1_G3)} | {dec(r.r2_gbm_G1_G3)} | {r.strongest_G1} ({dec(r.spearman_strongest_G1)}) | {dec(r.auc_alone)} |")
    gain = sh.sort_values('share_change', ascending=False).head(5)
    gs = sh.groupby('group')[['c_share', 'cminus_share']].sum()
    t = lambda m, sub, k: cc[(cc.model == m) & (cc.subset == sub) & (cc.metric == k)].iloc[0]
    L += ['', f"SHAP paylarında CADD/DANN/Eigen çıkarıldığında en çok pay kazanan özellikler: {', '.join(f'`{i}` (+{dec(100 * v, 1)} puan)' for i, v in gain.share_change.items())}. Korunmuşluk grubunun (G1) payı %{dec(100 * gs.loc['G1', 'c_share'], 1)}'den %{dec(100 * gs.loc['G1', 'cminus_share'], 1)}'e çıktı.", '',
          '**Yorum (temkinli):** Performans düşüşü kendiliğinden sızıntı kanıtı sayılmamalıdır; bu araçlar gerçek biyolojik bilgi taşıyor olabilir. Ayırt etmek için üç yardımcı kanıt incelendi:', '',
          f"1. **Alt kümeler arası tutarlılık:** Sızıntı olsaydı, araçların eğitim verisinde bulunamayacak 2020 sonrası varyantlarda düşüşün daha küçük olması beklenirdi. XGBoost'ta PR-AUC farkı tüm testte {dec(t('xgboost', 'tüm test', 'pr_auc')['diff'])}, 2020 sonrası alt kümede {dec(t('xgboost', '2020 sonrası', 'pr_auc')['diff'])}'dir; yani düşüş yeni varyantlarda küçülmemiştir.",
          f"2. **Örtüşme:** CADD'in test bölümündeki varyansının %{dec(100 * ov.iloc[0].r2_gbm_G1_G3, 0)} kadarı yalnız G1–G3 (korunmuşluk, amino asit, bağlam) özellikleriyle açıklanabilmektedir; CADD büyük ölçüde korunmuşluk bilgisini özetler. CADD çıkarıldığında modelin korunmuşluk özelliklerine ve SIFT/PROVEAN gibi düşük riskli araçlara yönelmesi bununla tutarlıdır.",
          f"3. **Ölçüt deseni:** Ağaç modellerinde fark esas olarak ROC-AUC, PR-AUC ve özgüllükte görülür, duyarlılık değişmez; lojistik regresyonda ise c− PR-AUC açısından daha iyi, MCC ve özgüllük açısından daha kötüdür. Bu karışık desen tek yönlü bir sızıntı etkisinden çok, birbiriyle ilişkili özelliklerin farklı modellerce farklı kullanılmasına işaret eder.", '',
          '**Sonuç: ayırt edilemedi; mevcut kanıtlar sızıntıdan çok biyolojik bilgi yönündedir.** Farklar küçüktür (PR-AUC 0,01–0,02) ve 2020 sonrası alt kümede güven aralıkları sıfırı kapsar. Ana sette CADD/DANN/Eigen tutulmaya devam edilmiş, c− seti duyarlılık analizi olarak raporlanmıştır. HGMD ile doğrudan örtüşme denetimi yapılamadığı için kesin hüküm verilmemiştir.', '']
    return L


def label_quality():
    d = _deep()
    lq = pd.read_csv(T/'deep_label_quality.csv')
    st = pd.read_csv(T/'deep_label_by_stars.csv', index_col=0)
    excl = pd.read_csv(ROOT/'reports/tables/clinvar/exclusion_reasons.csv').set_index('reason').n
    thr = pd.read_csv(ROOT/'reports/tables/clinvar/asama_01_1_chr22_thresholds.csv').set_index('threshold')
    lab = {'certainty': 'Etiket kesinliği', 'star_grp': 'İnceleme yıldızı', 'submitters': 'Gönderici sayısı'}
    L = ['## 2. ClinVar etiket kalitesi ve tekilleştirme denetimi', '',
         'Yeni veri indirilmeden nihai kohort üzerinde etiket kalitesi ve tekrar eden kayıtlar denetlendi. Model başarısı, iç içe CV\'nin dış kat tahminleriyle (her varyant, kendi geni eğitimde bulunmayan bir modelle tahmin edilmiş) alt gruplara göre hesaplandı.', '',
         '### 2.1. Tekilleştirme', '',
         f"- Varyant anahtarı (kromozom:konum:referans:alternatif) tekildir; yinelenen anahtar sayısı {d['duplicate_keys']}.",
         f"- Aynı konumda birden fazla alternatif alel: {d['positions_multi_alt']} konum ({d['variants_at_multi_alt_positions']} varyant); bunların {d['positions_multi_alt_discordant']}'ünde aleller farklı etiket taşır. Farklı aleller farklı amino asit değişimi oluşturduğundan bu kayıtlar ayrı örnek olarak tutuldu.",
         f"- Aynı protein değişimine (gen + konum + referans/alternatif amino asit) giden farklı nükleotit varyantları: {d['protein_changes_multi']} protein değişimi ({d['variants_in_multi']} varyant). Bunların hiçbirinde etiket çelişkisi yoktur ({d['protein_changes_discordant']}). Gen bazlı bölmede bu grupların hiçbiri farklı bölümlere düşmez ({d['protein_changes_split_gene']}), çünkü aynı gendeki tüm varyantlar aynı bölümdedir. **Rastgele bölmede ise {d['protein_changes_split_random']} grup eğitim ve test arasında bölünmüştür**; aynı protein değişiminin eğitimde görülmesi rastgele bölme sonuçlarını iyimserleştiren ek bir sızıntı yoludur ve gen bazlı bölmenin tercih edilmesini destekler.", '',
         '### 2.2. Etiket güveni', '',
         '| ClinVar sınıflaması | 1 yıldız | 2 yıldız | 3 yıldız |', '|---|---:|---:|---:|']
    for k, r in st.iterrows():
        L.append(f"| {k} | " + ' | '.join(fmt(int(r.get(c, 0))) for c in ('1', '2', '3')) + ' |')
    L += ['', '| Değişken | Grup | n | Patojenik oranı | PR-AUC | ROC-AUC | MCC | Duyarlılık | Özgüllük |', '|---|---|---:|---:|---:|---:|---:|---:|---:|']
    for r in lq.itertuples():
        L.append(f"| {lab[r.variable]} | {r.value} | {fmt(r.n)} | {dec(r.prevalence)} | {dec(r.pr_auc)} | {dec(r.roc_auc)} | {dec(r.mcc)} | {dec(r.sensitivity)} | {dec(r.specificity)} |")
    q = lq.set_index(['variable', 'value'])
    L += ['', f"\"Olası\" (likely) etiketli varyantlar kohortun çoğunluğunu oluşturur. Bu gruplar arasında ROC-AUC değerleri birbirine yakındır ({dec(q.loc[('certainty', 'olası'), 'roc_auc'])}–{dec(q.loc[('certainty', 'karma (B/LB, P/LP)'), 'roc_auc'])}); PR-AUC farkı büyük ölçüde patojenik oranı farkından kaynaklanır. Tek yıldızlı ve tek göndericili kayıtlarda MCC daha düşüktür ({dec(q.loc[('star_grp', '1 yıldız'), 'mcc'])} ve {dec(q.loc[('submitters', '1 gönderici'), 'mcc'])}; ≥2 yıldızda {dec(q.loc[('star_grp', '≥2 yıldız'), 'mcc'])}). Bu, etiket gürültüsünün düşük güvenli kayıtlarda daha fazla olabileceğiyle uyumludur (bkz. Bölüm 7: yanlış pozitiflerin çoğu tek göndericili \"Likely benign\" kayıtlardır).", '',
          '### 2.3. VUS ve çelişkili kayıtların dışlanması (betimsel)', '',
          f"Tüm ClinVar arşivinde {fmt(int(excl.get('Belirsiz anlam', 0)))} kayıt belirsiz önemli (VUS), {fmt(int(excl.get('Çelişkili sınıflandırma', 0)))} kayıt çelişkili sınıflandırma nedeniyle; {fmt(int(excl.get('Etiket yok / belirtilmemiş', 0)))} kayıt etiketsiz olduğu için dışarıda bırakıldı; uygun kayıt sayısı {fmt(int(excl.get('Uygun', 0)))}'dir. Kromozom 22'de yıldız eşiğine göre aday sayısı: 0 yıldız {fmt(int(thr.loc[0, 'total']))} (%{dec(thr.loc[0, 'pathogenic_pct'], 1)} patojenik), ≥1 yıldız {fmt(int(thr.loc[1, 'total']))} (%{dec(thr.loc[1, 'pathogenic_pct'], 1)}), ≥2 yıldız {fmt(int(thr.loc[2, 'total']))} (%{dec(thr.loc[2, 'pathogenic_pct'], 1)}). VUS ve çelişkili kayıtların dışlanması etiketleri güvenilir kılar, ancak modelin en çok ihtiyaç duyulan zor varyantlar üzerinde sınanmamasına yol açar; model başarısı \"kolay\" (uzlaşılmış) varyantlar için geçerlidir. Bu bir seçim yanlılığıdır ve sınırlılık olarak raporlanır.", '']
    return L


def error_biology():
    d = _deep()
    e = pd.read_csv(T/'deep_error_biology.csv')
    s3 = pd.read_csv(T/'deep_shank3.csv')
    ab, dom = d['af_absent_by_outcome'], d['domain_share_by_outcome']
    fp, fn = e[e.outcome == 'FP'], e[e.outcome == 'FN']
    L = ['## 7. Yanlış tahminlerin biyolojik analizi', '',
         f"Nihai modelin gen bazlı testteki tüm hataları ({len(fp)} yanlış pozitif, {len(fn)} yanlış negatif) gen, protein değişimi, amino asit sınıfı değişimi, InterPro protein alanı (dbNSFP 4.1a), korunmuşluk, gnomAD frekansı, ClinVar inceleme durumu ve en büyük SHAP katkılarıyla incelendi (`deep_error_biology.csv`). Tabloda **kanıt** (veriden okunan) ve **olası açıklama** (yorum; spekülatif olanlar işaretli) ayrı sütunlardadır.", '',
         '| Sonuç | Gen | Protein | Amino asit sınıfı | Alan | phyloP | CADD | gnomAD AF | Yıldız / gönderici | ClinVar | Skor | Kanıt | Olası açıklama |',
         '|---|---|---|---|---|---:|---:|---:|---|---|---:|---|---|']
    for r in e.itertuples():
        af = '–' if pd.isna(r.gnomad_af) else f'{r.gnomad_af:.1e}'
        dm = (r.domain.split('|')[0].split(';')[0] if isinstance(r.domain, str) and r.domain != '–' else '–')
        L.append(f"| {r.outcome} | {r.gene} | {r.protein} | {r.aa_class} | {dm} | {dec(r.phyloP, 2)} | {dec(r.cadd, 1)} | {af} | {int(r.stars)} / {'' if pd.isna(r.submitters) else int(r.submitters)} | {r.clinsig} | {dec(r.score, 2)} | {r.evidence} | {r.possible_explanation} |")
    fp_lb = (fp.clinsig == 'Likely benign').mean()
    fp_single = ((fp.stars <= 1) & (fp.submitters <= 1)).mean()
    sfp = s3[s3.outcome == 'FP']
    L += ['', '**Gözlenen örüntüler (kanıt):**', '',
          f"- Yanlış pozitiflerin %{dec(100 * fp_lb, 0)}'i \"Likely benign\" etiketlidir ve %{dec(100 * fp_single, 0)}'i tek yıldızlı, tek göndericili kayıttır; {int((~fp.in_clinvar_2020).sum())}/{len(fp)}'i ClinVar'a 2020 sonrasında eklenmiştir.",
          f"- gnomAD'de alternatif alelin gözlenmediği (kayıt yok ya da AF = 0) varyantların oranı: yanlış pozitiflerde %{dec(100 * ab['FP'], 0)}, doğru negatiflerde %{dec(100 * ab['TN'], 0)}; yanlış negatiflerde %{dec(100 * ab['FN'], 0)}, doğru pozitiflerde %{dec(100 * ab['TP'], 0)}.",
          f"- InterPro alanı içindeki varyant oranı: doğru pozitif %{dec(100 * dom['TP'], 0)}, yanlış negatif %{dec(100 * dom['FN'], 0)}, yanlış pozitif %{dec(100 * dom['FP'], 0)}, doğru negatif %{dec(100 * dom['TN'], 0)}. Yanlış pozitifler benign varyantların genelinden daha sık alan içindedir.",
          f"- Yanlış negatiflerin {int((fn.gene == 'PLA2G6').sum())}'i PLA2G6 genindedir; çoğu gnomAD'de düşük frekansla gözlenir ve korunmuşluğu doğru pozitiflere göre düşüktür.", '',
          f"**SHANK3 kümelenmesi.** Testte SHANK3 geninde {len(s3)} varyant vardır; {len(sfp)} yanlış pozitifin tamamı \"Likely benign\" ya da benign etiketlidir, {int(((sfp.stars <= 1) & (sfp.NumberSubmitters <= 1)).sum())}'i tek yıldızlı ve tek göndericilidir, %{dec(100 * d['shank3']['fp_af_absent'], 0)}'inde gnomAD'de alternatif alel gözlenmemiştir. Yanlış pozitifler proteinin tek bir bölgesinde toplanmaz (amino asit konumları {', '.join(str(int(x)) for x in sorted(sfp.aapos))}); ikisi ankirin tekrarı, ikisi PDZ alanı içindedir. Literatürde SHANK3'ün haplo-yetersizlik mekanizmasıyla ilişkili olduğu ve patojenik varyantların önemli kısmının kesme/çerçeve kayması türünde olduğu bildirilmektedir (bu raporda ayrıca doğrulanmadı); bu durum missense varyantların yorumunu zorlaştırabilir.", '',
          '**Olası açıklamalar (yorum):**', '',
          '| Açıklama | Destekleyen kanıt | Niteliği |', '|---|---|---|',
          '| Etiket belirsizliği (benign etiketin yanlış ya da zayıf olması) | Yanlış pozitiflerin çoğu tek göndericili, 1 yıldızlı "Likely benign" kayıtlar; yüksek korunmuşluk ve CADD | Olası; doğrulanmadı |',
          '| Frekans eksikliğinin patojenite sinyali gibi kullanılması | gnomAD\'de gözlenmeyen benign varyantlar yanlış pozitiflerde belirgin biçimde fazla | Model davranışı; SHAP ile tutarlı |',
          '| Gen özgü mekanizma (ör. SHANK3\'te missense toleransı, haplo-yetersizlikte kesme varyantlarının baskın olması) | Yanlış pozitiflerin tek gende yoğunlaşması | Spekülatif |',
          '| Düşük penetrans / resesif taşıyıcılık | Yanlış negatiflerin çoğu gnomAD\'de düşük frekansla gözlenen patojenik varyantlar (ör. PLA2G6, otozomal resesif hastalık geni) | Spekülatif |',
          '| Korunmuşluğa dayanmayan patojenite | Bazı yanlış negatiflerde phyloP < 2 | Spekülatif |', '']
    return L


def shap_stability():
    d = _deep()['shap_stability']
    grp = pd.read_csv(T/'deep_shap_stability_groups.csv', index_col=0)
    freq = pd.Series(d['top10_frequency']).sort_values(ascending=False)
    L = ['## 8. SHAP ve özellik kararlılığı', '',
         f"Ayarlı XGBoost aynı parametrelerle {d['n_runs']} farklı gen bazlı bölümlemede eğitildi (özgün 70/15/15 bölme, 5 tekrarlı rastgele gen bazlı bölme ve iç içe CV'nin 5 dış katı) ve her birinin test bölümünde TreeSHAP ile ortalama mutlak katkılar hesaplandı. Eksiklik göstergeleri ve tek-sıcak sütunlar ait oldukları özelliğe toplandı.", '',
         f"- Her {d['n_runs']} çalıştırmada da ilk 10'da yer alan özellikler: {', '.join(f'`{x}`' for x in d['top10_intersection'])}.",
         '- İlk 10\'a girme sıklığı: ' + ', '.join(f"`{k}` {v}/{d['n_runs']}" for k, v in freq.head(12).items()) + '.',
         f"- Çalıştırma çiftleri arasında özellik önem sıralamalarının uyumu: Kendall τ ortalaması {dec(d['kendall_mean'])} (en düşük {dec(d['kendall_min'])}), Spearman ρ ortalaması {dec(d['spearman_mean'])} (en düşük {dec(d['spearman_min'])}).",
         '- Grup payları (ortalama ± std): ' + ', '.join(f"{g} %{dec(100 * d['group_mean'][g], 1)} ± {dec(100 * d['group_std'][g], 1)}" for g in core.GROUP_ORDER) + '.', '',
         '![SHAP kararlılığı](../../figures/modeling/14_shap_stability.png)', '', '*En önemli 15 özelliğin çalıştırmalar arası SHAP payı dağılımı ve grup payları.*', '',
         '**Yorum:** Özellik önem sıralaması bölmeden bölmeye yüksek ölçüde korunur; en önemli özellikler (CADD, gnomAD grup en yüksek frekansı ve filtreleme frekansı, LIST-S2) tüm bölmelerde ilk 10\'dadır ve grup paylarının standart sapması 3 puanın altındadır. Açıklamalar tek bir şanslı bölmeye bağlı değildir. Sıralamanın alt kısmındaki özellikler (ör. tekil gnomAD alt popülasyon frekansları) bölmeye göre yer değiştirir; bu özelliklerin tek tek yorumlanmasından kaçınılmalıdır.', '']
    return L


def build():
    circ = pd.read_csv(T/'methods_circularity.csv')
    subs = pd.read_csv(T/'methods_circularity_subsets.csv')
    tools = pd.read_csv(T/'methods_single_tools.csv')
    comp = pd.read_csv(T/'methods_paired_tests.csv')
    folds = pd.read_csv(T/'nested_cv_folds.csv')
    acmg = pd.read_csv(T/'methods_acmg_thresholds.csv')
    inter = pd.read_csv(T/'methods_acmg_intervals.csv')
    man = json.loads((ROOT/'reports/manifests/methods_manifest.json').read_text(encoding='utf-8'))
    nman = json.loads((ROOT/'reports/manifests/nested_cv_manifest.json').read_text(encoding='utf-8'))
    tuned = pd.read_csv(T/'tuned_results.csv')
    rep = pd.read_csv(T/'tuned_repeated_splits.csv')
    sub20 = pd.read_csv(T/'tuned_post2020_subset.csv')
    co = man['cohort']
    C = lambda proto, kind: circ[(circ.protocol == proto) & circ.model.str.startswith(kind)].iloc[0]
    S = lambda proto, st: subs[(subs.protocol == proto) & (subs.train_gene_status == st)].iloc[0]
    rg, rx, gx = C('random', 'Gen'), C('random', 'XGB'), C('gene', 'XGB')
    two, one = S('random', 'iki sınıflı'), S('random', 'tek sınıflı')
    within = subs[subs.train_gene_status.str.startswith('testte')].iloc[0]
    nest = folds.groupby(['model', 'setting']).agg(pr=('pr_auc', 'mean'), pr_sd=('pr_auc', 'std'), mcc=('mcc', 'mean'),
                                                   mcc_sd=('mcc', 'std'), roc=('roc_auc', 'mean'), sec=('seconds', 'sum')).reset_index()
    N = lambda m, s: nest[(nest.model == m) & (nest.setting == s)].iloc[0]
    xn, xu = N('xgboost', 'ayarlı'), N('xgboost', 'ayarsız')
    single = tuned[(tuned.feature_set == 'temel+G4+G5') & (tuned.model == 'xgboost') & (tuned.setting == 'ayarlı') & (tuned.protocol == 'gene')].iloc[0]
    rp = rep[(rep.model == 'xgboost') & (rep.setting == 'ayarlı')]
    s20 = sub20[(sub20.model == 'xgboost') & (sub20.setting == 'ayarlı')].iloc[0]
    mod = 'XGBoost (iç içe CV dış kat tahminleri)'
    am, ar = acmg[acmg.score == mod], acmg[acmg.score.str.startswith('REVEL')]
    im = inter[inter.score == mod]
    th = lambda a, c, l: a[(a.criterion == c) & (a.level == l)].threshold.iloc[0]
    sig = comp[comp.p_pr_auc_holm < .05]
    best_tool = tools[~tools.risk.isin(['Yüksek', 'Belirsiz'])].iloc[0]
    low_tools = tools[~tools.risk.isin(['Yüksek', 'Belirsiz'])]

    L = ['# Yöntemsel iyileştirmeler raporu · Kromozom 22 pilotu', '', '## Yöntem özeti', '',
         '- **Ne yapıldı:** Pilot modelleme çalışması yayın düzeyinde değerlendirme ölçütleriyle genişletildi: (1) iki tür döngüsellik (dairesellik) için ayrı denetimler, (2) aynı gen bazlı test kümesinde tek tek patojenite araçlarıyla kıyas, (3) eşli bootstrap, DeLong testi ve çoklu karşılaştırma düzeltmesiyle istatistiksel karşılaştırma, (4) model skorunun ACMG/ClinGen PP3/BP4 kanıt düzeylerine kalibrasyonu, (5) iç içe gen gruplu çapraz doğrulama, (6) model kartı ve veri seti belgesi. Ek olarak sızıntı denetimindeki c ve d setleri kod düzeyinde yeniden denetlendi, CADD, DANN ve Eigen skorlarının dolaylı sızıntı olasılığı sınandı, ClinVar etiket kalitesi ve tekilleştirme incelendi, yanlış tahminler biyolojik açıdan analiz edildi ve SHAP açıklamalarının farklı bölmelerdeki kararlılığı ölçüldü.',
         '- **Neden yapıldı:** Tek bir bölmeye ve tek bir ölçüte dayanan sonuçların iyimser olabilmesi, varyant sınıflandırma literatüründeki bilinen yanlılık kaynaklarının (döngüsellik) açıkça sınanması ve model çıktısının klinik varyant yorumlama çerçevesine (ACMG/AMP) nasıl bağlanabileceğinin gösterilmesi için.',
         f"- **Ne bulundu:** Yalnız genin eğitimdeki patojenik oranını kullanan bir referans model rastgele bölmede PR-AUC {dec(rg.pr_auc)} elde etti; gen bazlı bölmede bu bilgi kullanılamadığından başarısı sınıf oranına ({dec(C('gene', 'Gen').pr_auc)}) düştü. Model ise gen bazlı bölmede PR-AUC {dec(gx.pr_auc)} korudu. Düşük/orta riskli en iyi tek araç ({best_tool.tool}) PR-AUC {dec(best_tool.pr_auc)} verdi. İç içe gen gruplu CV'de XGBoost PR-AUC {dec(xn.pr)} ± {dec(xn.pr_sd)} bulundu. Model skorunun PP3 Destekleyici eşiği {dec(th(am, 'PP3', 'Destekleyici'), 3)}, BP4 Destekleyici eşiği {dec(th(am, 'BP4', 'Destekleyici'), 3)} olarak hesaplandı.",
         '- **Alınan kararlar:** Tüm kıyaslar aynı gen bazlı test kümesinde ve eşli olarak yapıldı. Çoklu karşılaştırmada aile bazında Holm (aile içi hata oranı) ve Benjamini–Hochberg (yanlış keşif oranı) düzeltmeleri birlikte raporlandı. ACMG kalibrasyonu, test bölümünün küçüklüğü nedeniyle iç içe CV\'nin tüm kohortu kapsayan dış kat tahminleri üzerinde yapıldı. Sonuçlar kromozom 22 pilotuna aittir ve tasarım aşaması için yön gösterici niteliktedir.', '',
         '## 1. Döngüsellik (dairesellik) denetimi', '',
         'Grimm ve ark. [1], patojenite araçlarının değerlendirilmesinde iki tür döngüsellik tanımlar. **Tip 1:** değerlendirme varyantlarının aracın eğitim verisinde de bulunması. **Tip 2:** aynı gendeki varyantların çoğunlukla aynı sınıfta olması nedeniyle, modelin varyant düzeyinde değil gen düzeyinde bilgi öğrenip yüksek başarı göstermesi.', '',
         '### 1.1. Tip 1', '',
         f"Tip 1 döngüsellik önceki sızıntı denetiminde ele alındı: hazır skorlar eğitim verisine göre risk sınıflarına ayrıldı, ana sette yalnız düşük/orta riskli araçlar tutuldu ve ClinVar'a 2020-06-09 sonrasında eklenen (araçların eğitim verisinde bulunamayacak) test varyantları ayrıca değerlendirildi. Ayarlı XGBoost bu alt kümede PR-AUC {dec(s20.pr_auc)} [{dec(s20.pr_auc_lo)}–{dec(s20.pr_auc_hi)}] (n={int(s20.n_test)}) verdi; tüm testteki değere ({dec(single.pr_auc)}) yakındır.", '',
         '### 1.2. Tip 2: gen önsel referans modeli', '',
         f"Kohortta {fmt(co['genes'])} genin {fmt(co['single_class_genes'])}'i (%{dec(100 * co['single_class_genes'] / co['genes'], 1)}) yalnız tek sınıf içerir; bu genlerde {fmt(co['variants_in_single_class_genes'])} varyant (%{dec(100 * co['variants_in_single_class_genes'] / co['variants'], 1)}) bulunur. Tip 2 döngüselliğin büyüklüğünü ölçmek için hiçbir varyant özelliği kullanmayan bir **gen önsel** referans modeli kuruldu: bir test varyantının skoru, geninin eğitim bölümündeki (düzgünleştirilmiş) patojenik oranıdır; gen eğitimde yoksa genel oran kullanılır.", '',
         '| Bölme | Model | PR-AUC | ROC-AUC | MCC |', '|---|---|---:|---:|---:|']
    for r in circ.itertuples():
        L.append(f"| {'Rastgele' if r.protocol == 'random' else 'Gen bazlı'} | {r.model} | {dec(r.pr_auc)} | {dec(r.roc_auc)} | {dec(r.mcc)} |")
    L += ['', 'Test varyantları, genlerinin eğitimdeki durumuna göre ayrıldı:', '',
          '| Bölme | Genin eğitimdeki durumu | n | Patojenik | XGBoost PR-AUC | XGBoost ROC-AUC | Gen önsel PR-AUC | Gen önsel ROC-AUC |', '|---|---|---:|---:|---:|---:|---:|---:|']
    for r in subs.itertuples():
        f = lambda v: '' if pd.isna(v) else dec(v)
        L.append(f"| {'Rastgele' if r.protocol == 'random' else 'Gen bazlı'} | {r.train_gene_status} | {r.n} | {r.pathogenic} | {f(getattr(r, 'xgb_pr_auc', np.nan))} | {f(getattr(r, 'xgb_roc_auc', np.nan))} | {f(getattr(r, 'prior_pr_auc', np.nan))} | {f(getattr(r, 'prior_roc_auc', np.nan))} |")
    L += ['', '**Yorum:**', '',
          f"- Rastgele bölmede yalnız gen kimliğinden türetilen bilgi PR-AUC {dec(rg.pr_auc)}, ROC-AUC {dec(rg.roc_auc)} sağlar. Bu, rastgele bölme sonuçlarının önemli bir kısmının gen düzeyindeki etiket dengesizliğinden gelebileceğini, yani tip 2 döngüselliğin bu veri setinde gerçek ve büyük olduğunu gösterir.",
          f"- Gen bazlı bölmede gen önsel modeli bilgi taşımaz (PR-AUC = sınıf oranı), buna karşın XGBoost PR-AUC {dec(gx.pr_auc)} korur. Modelin başarısı gen kimliğinin ezberlenmesine dayanmaz; gen bazlı bölmenin ana değerlendirme protokolü olarak seçilmesi bu sonuçla desteklenir.",
          f"- Rastgele bölmede eğitimde tek sınıflı gene ait test varyantlarında model PR-AUC {dec(one.xgb_pr_auc)}, iki sınıflı genlerde {dec(two.xgb_pr_auc)} verir. Gen bazlı testte iki sınıfı da içeren genlerle sınırlı alt kümede (gen içi ayrım; n={int(within.n)}) PR-AUC {dec(within.xgb_pr_auc)}, ROC-AUC {dec(within.xgb_roc_auc)} bulundu; model aynı gen içinde patojenik ve benign varyantları da ayırabilmektedir.", '',
          ] + leakage_followup() + label_quality() + [
          '## 3. Tek araçlarla kıyas', '',
          'Tüm araçlar ve model aynı gen bazlı test bölümünde değerlendirildi. Aracın skoru eksik olan varyantlar o aracın satırından çıkarıldı; adil kıyas için modelin aynı alt kümedeki başarısı da verildi. Skor yönü yalnız eğitim bölümünde belirlendi. MCC iki eşikle hesaplandı: eğitim bölümünde MCC en yüksek olacak biçimde seçilen eşik ve varsa Pejaver ve ark. [2] tarafından yayımlanan PP3 Destekleyici alt sınırı. Yüksek veya belirsiz sızıntı riskli araçlar (ClinVar/HGMD benzeri klinik etiketlerle eğitilmiş) **yalnız referans** olarak gösterildi; bu araçların başarısı test varyantlarını eğitimde görmüş olabilecekleri için iyimser olabilir.', '',
          '| Araç | Sızıntı riski | Kapsam | PR-AUC | ROC-AUC | MCC (eğitim eşiği) | Yayımlanmış PP3 eşiği | MCC (yayımlanmış eşik) | Model PR-AUC (aynı alt küme) |',
          '|---|---|---:|---:|---:|---:|---:|---:|---:|']
    for r in tools.itertuples():
        mark = ' (referans)' if r.risk in ('Yüksek', 'Belirsiz') else ''
        L.append(f"| {r.tool}{mark} | {r.risk} | %{dec(100 * r.coverage, 1)} | {dec(r.pr_auc)} | {dec(r.roc_auc)} | {dec(r.mcc_train_threshold)} | {'' if pd.isna(r.published_threshold) else dec(r.published_threshold, 3)} | {'' if pd.isna(r.mcc_published) else dec(r.mcc_published)} | {dec(r.model_pr_auc_same_subset)} |")
    L += ['', '![Tek araçlar](../../figures/modeling/12_single_tools_pr.png)', '', '*Model ve seçilmiş araçların PR eğrileri; kesikli çizgi yüksek/belirsiz sızıntı riskli araçlardır.*', '',
          f"**Yorum:** Model, düşük/orta riskli tüm tek araçları açık farkla geçer (en iyisi {best_tool.tool}: PR-AUC {dec(best_tool.pr_auc)}). Klinik etiketle eğitilmiş referans araçlardan ClinPred, sızıntı riskine rağmen modele yakın başarı verir; bu araçların ClinVar varyantlarını eğitimde görmüş olabileceği hatırlanmalıdır. Yayımlanmış PP3 eşikleri MCC için değil kanıt gücü için seçildiğinden MCC değerleri eğitimde seçilen eşiklere göre düşüktür; FATHMM için yayımlanmış eşiğin dbNSFP 4.1a'daki FATHMM skoruyla uyumsuz olduğu (MCC ≈ 0) görülmüştür, bu nedenle o satır yorumlanmamalıdır. phyloP satırında Pejaver ve ark. tarafından kullanılan phyloP sürümünün 100 omurgalı hizalaması olduğu varsayılmıştır.", '',
          '## 4. İstatistiksel karşılaştırmalar', '',
          f"Karşılaştırmalar aynı test varyantları üzerinde eşli yapıldı. PR-AUC ve MCC farkları için {fmt(man['n_boot'])} örneklemeli eşli yüzdelik bootstrap (her örneklemede iki skor aynı varyantlarla hesaplanır; MCC eşikleri sabit), ROC-AUC farkı için DeLong testi [5] (Sun ve Xu [6] hızlı algoritması) kullanıldı. Bootstrap p değeri, farkın 0'ın karşı tarafında kalan örnekleme oranının iki katıdır. Tüm karşılaştırmalar tek aile kabul edilip Holm [7] ve Benjamini–Hochberg [8] düzeltmeleri uygulandı. Tek araç karşılaştırmaları, aracın skoru bulunan alt kümede yapıldı.", '',
          '| Karşılaştırma | n | ΔPR-AUC [%95 GA] | p (Holm) | ΔMCC [%95 GA] | p (Holm) | ΔROC-AUC | DeLong p (Holm) |', '|---|---:|---|---:|---|---:|---:|---:|']
    for r in comp.itertuples():
        L.append(f"| {r.comparison} | {r.n} | {dec(r.d_pr_auc)} [{dec(r.d_pr_auc_lo)}–{dec(r.d_pr_auc_hi)}] | {p_fmt(r.p_pr_auc_holm)} | {dec(r.d_mcc)} [{dec(r.d_mcc_lo)}–{dec(r.d_mcc_hi)}] | {p_fmt(r.p_mcc_holm)} | {dec(r.d_roc_auc)} | {p_fmt(r.p_delong_holm)} |")
    mods = comp[comp.family == 'model']
    L += ['', 'Benjamini–Hochberg düzeltmeli p değerleri `reports/tables/modeling/methods_paired_tests.csv` dosyasındadır.', '', '**Yorum:**', '',
          f"- XGBoost ile LightGBM ve Random Forest arasındaki farklar Holm düzeltmesinden sonra anlamlı değildir (ΔPR-AUC sırasıyla {dec(mods.iloc[0].d_pr_auc)} ve {dec(mods.iloc[1].d_pr_auc)}; Random Forest için Benjamini–Hochberg p {p_fmt(mods.iloc[1].p_pr_auc_bh)}); ağaç tabanlı modeller bu veri boyutunda pratikte eşdeğer kabul edilmelidir. Lojistik regresyona göre fark tüm ölçütlerde anlamlıdır.",
          '- Ana özellik seti; temel set, temel+G4 ve temel+G5 setlerinden anlamlı olarak daha iyidir. Bu, hem hazır skorların (G4) hem gnomAD özelliklerinin (G5) birbirini tamamlayan bilgi taşıdığını gösterir (AS1).',
          f"- Model, karşılaştırılan tüm tek araçlardan MCC ve ROC-AUC açısından anlamlı olarak daha iyidir. PR-AUC'de BayesDel noAF ile fark (Δ {dec(comp.set_index('comparison').loc['XGBoost − BayesDel_noAF_score', 'd_pr_auc'])}) Holm düzeltmesinden sonra anlamlı değildir (p {p_fmt(comp.set_index('comparison').loc['XGBoost − BayesDel_noAF_score', 'p_pr_auc_holm'])}; Benjamini–Hochberg ile {p_fmt(comp.set_index('comparison').loc['XGBoost − BayesDel_noAF_score', 'p_pr_auc_bh'])}). BayesDel noAF belirsiz riskli bir meta-skordur ve ana sette yer almaz.",
          f"- Bootstrap ile elde edilebilecek en küçük p değeri 1/{fmt(man['n_boot'])} olduğundan, Holm düzeltmesi sonrası en küçük değerler {p_fmt(comp.p_pr_auc_holm.min())} düzeyinde kalır; anlamlılık yorumunda güven aralıkları esas alınmalıdır.", '',
          '## 5. ACMG/ClinGen PP3/BP4 kalibrasyonu', '',
          'ACMG/AMP yönergelerinde [4] hesaplamalı kanıt PP3 (patojenite lehine) ve BP4 (benign lehine) ölçütleriyle kullanılır. Tavtigian ve ark. [3] bu ölçütleri Bayesçi bir çerçeveye oturtmuş; Pejaver ve ark. [2] da araç skorlarını bu çerçevedeki kanıt düzeylerine dönüştüren **yerel sonsal olasılık** yöntemini önermiştir. Aynı yöntem model skoruna uygulandı:', '',
          f"- Önsel patojenite olasılığı {methods.PRIOR} alındı [2]. Kanıt düzeyleri için olabilirlik oranları Destekleyici 2,406, Orta 5,790, Güçlü 33,53, Çok güçlü 1.124; karşılık gelen sonsal olasılıklar PP3 için 0,0999 / 0,2108 / 0,6073 / 0,9811'dir [2, Tablo 1].",
          '- Her skor değeri çevresinde en az 100 varyant içeren en dar simetrik pencere seçildi ve pencere içindeki patojenik/benign sayılarından sonsal olasılık hesaplandı. Benign sayıları, etkin patojenik oranı önsel olasılığa eşit olacak biçimde ağırlıklandırıldı [2].',
          f"- Belirsizlik {fmt(man['acmg_boot'])} bootstrap örneklemesiyle tahmin edildi; PP3 için tek yönlü %95 alt sınır, BP4 için üst sınır kullanıldı. Eşik, bu sınırın ilgili düzeyi o değerden itibaren tüm skorlarda sağladığı ilk skor değeridir. Pencere sınırları ana veriden belirlenip bootstrap örneklemelerinde sabit tutuldu (Pejaver ve ark.'ndan farklı olarak; hesaplama kolaylığı için).",
          f"- Skorlar iç içe CV'nin dış kat tahminleridir ({fmt(nman['n'])} varyant; her varyant, kendi geni eğitimde hiç görülmemiş bir modelle tahmin edilmiştir).",
          "- Yöntemin uygulanışını denetlemek için aynı işlem REVEL skoruna uygulanıp yayımlanmış REVEL eşikleriyle karşılaştırıldı.", '',
          '| Kanıt | Düzey | Sonsal eşik | Model eşiği | REVEL (bu veri) | REVEL (yayımlanmış [2]) |', '|---|---|---:|---:|---:|---:|']
    pub_revel = {('PP3', 'Destekleyici'): '≥ 0,644', ('PP3', 'Orta'): '≥ 0,773', ('PP3', 'Güçlü'): '≥ 0,932', ('PP3', 'Çok güçlü'): '–',
                 ('BP4', 'Destekleyici'): '≤ 0,290', ('BP4', 'Orta'): '≤ 0,183', ('BP4', 'Güçlü'): '≤ 0,016', ('BP4', 'Çok güçlü'): '≤ 0,003'}
    for r in am.itertuples():
        rv = th(ar, r.criterion, r.level)
        sign = '≥' if r.criterion == 'PP3' else '≤'
        L.append(f"| {r.criterion} | {r.level} | {dec(r.posterior, 4)} | {'–' if pd.isna(r.threshold) else sign + ' ' + dec(r.threshold, 3)} | {'–' if pd.isna(rv) else sign + ' ' + dec(rv, 3)} | {pub_revel[(r.criterion, r.level)]} |")
    L += ['', 'BP4 satırındaki sonsal eşik benign olma olasılığıdır. "–": ilgili düzeye ulaşılamadı ya da veri boyutu bu düzeyi çözmeye yetmez. 100 varyantlık bir pencerede karşı sınıftan tek bir varyant bile sonsal olasılığı sınırlar; bu veri boyutunda PP3 Çok güçlü (0,9811) ve BP4 Güçlü/Çok güçlü düzeyleri ilke olarak çözülemez ve raporlanmadı. BP4 Orta eşiği, penceresinde hiç patojenik varyant bulunmayan skorlara karşılık gelir; bu nedenle temkinle yorumlanmalıdır.', '',
          '| Kanıt | Düzey | Varyant sayısı | Tüm varyantlar içinde | Patojeniklerin payı | Benignlerin payı |', '|---|---|---:|---:|---:|---:|']
    for r in im.itertuples():
        L.append(f"| {r.criterion} | {r.level} | {fmt(r.n)} | %{dec(100 * r.share_all, 1)} | %{dec(100 * r.share_pathogenic, 1)} | %{dec(100 * r.share_benign, 1)} |")
    pp3_any = im[im.criterion == 'PP3']
    bp4_any = im[im.criterion == 'BP4']
    L += ['', '![Yerel sonsal](../../figures/modeling/13_acmg_local_posterior.png)', '', '*Yerel sonsal olasılık eğrileri, tek yönlü %95 sınırlar ve kanıt düzeylerine karşılık gelen sonsal olasılıklar.*', '',
          f"**Yorum:** Patojenik varyantların %{dec(100 * pp3_any.share_pathogenic.sum(), 1)}'i en az PP3 Destekleyici, benign varyantların %{dec(100 * bp4_any.share_benign.sum(), 1)}'i en az BP4 Destekleyici düzeyinde kanıt alır; patojeniklerin PP3 aralıklarında, benignlerin BP4 aralıklarında toplanması beklenen davranıştır. Bu veri kümesi küçük olduğundan (yaklaşık {fmt(nman['n'])} varyant; Pejaver ve ark. daha büyük bir ClinVar kümesi ve gnomAD nadir varyantlarıyla çalışmıştır) bootstrap sınırları geniştir ve özellikle Güçlü / Çok güçlü düzeyleri belirsizdir. REVEL için bu veriden elde edilen eşiklerin yayımlanmış eşiklerle karşılaştırılması, uygulamanın kabaca doğru çalıştığını ve farkların veri kümesi farkından kaynaklandığını değerlendirmeye yarar. Bu eşikler klinik kullanım için değil, yöntemin tasarım raporunda nasıl uygulanacağının gösterimi içindir; tüm genom verisinde ve bağımsız bir kalibrasyon kümesinde yeniden hesaplanmalıdır.", '',
          '## 6. İç içe gen gruplu çapraz doğrulama', '',
          f"Tek bir eğitim/doğrulama/test bölmesine dayalı hiperparametre seçimi, seçim ve değerlendirmenin aynı küçük veriye dayanması nedeniyle iyimser ya da değişken olabilir [9]. Bu nedenle iç içe çapraz doğrulama uygulandı: dış döngüde tüm kohort gen gruplarına göre sınıf oranı korunarak {nman['outer']} kata ayrıldı; her dış eğitim bölümünde Optuna (TPE) ile {nman['trials']} deneme, {nman['inner']} katlı gen gruplu iç CV'nin ortalama PR-AUC değerine göre yapıldı. Sınıf eşiği iç CV tahminlerinde MCC en yüksek olacak biçimde seçildi; dış test katı yalnız bir kez kullanıldı. Ayarsız satırlar aynı dış katlarda önceki pilotun varsayılan parametreleriyle elde edildi.", '',
          '| Model | Ayar | Dış kat PR-AUC (ort. ± std) | Dış kat MCC (ort. ± std) | Dış kat ROC-AUC (ort.) | Süre (sn) |', '|---|---|---|---|---:|---:|']
    for r in nest.itertuples():
        L.append(f"| {core.MODEL_NAMES[r.model]} | {r.setting} | {dec(r.pr)} ± {dec(r.pr_sd)} | {dec(r.mcc)} ± {dec(r.mcc_sd)} | {dec(r.roc)} | {fmt(round(r.sec))} |")
    L += ['', '| Değerlendirme | XGBoost PR-AUC | XGBoost MCC |', '|---|---|---|',
          f"| Tek gen bazlı bölme (test, bir kez) | {dec(single.pr_auc)} [{dec(single.pr_auc_lo)}–{dec(single.pr_auc_hi)}] | {dec(single.mcc)} [{dec(single.mcc_lo)}–{dec(single.mcc_hi)}] |",
          f"| 5 tekrarlı gen bazlı bölme (ayar sabit) | {dec(rp.pr_auc.mean())} ± {dec(rp.pr_auc.std())} | {dec(rp.mcc.mean())} ± {dec(rp.mcc.std())} |",
          f"| İç içe gen gruplu CV (ayar her katta yeniden) | {dec(xn.pr)} ± {dec(xn.pr_sd)} | {dec(xn.mcc)} ± {dec(xn.mcc_sd)} |", '',
          f"**Yorum:** İç içe CV'de ayarlı XGBoost PR-AUC {dec(xn.pr)} ± {dec(xn.pr_sd)}, ayarsız {dec(xu.pr)} ± {dec(xu.pr_sd)} verdi. Tek bölme sonucu ile iç içe CV sonucu birbirine yakındır; bu, tek bölmede bildirilen başarının şans eseri iyimser bir bölmeden kaynaklanmadığını gösterir. İç içe CV'de de ayarın kazancı küçüktür; bu bulgu hiperparametre ayarı raporundaki sonucu destekler.", '',
          ] + error_biology() + shap_stability() + [
          '## 9. Model kartı ve veri seti belgesi', '',
          'Modelin amacı, kapsamı, eğitim verisi, değerlendirme sonuçları, sınırlılıkları ve uygun olmayan kullanımları Mitchell ve ark. [11] şablonuna göre `docs/MODEL_KARTI.md` dosyasında; veri setinin oluşturulma amacı, bileşimi, toplama ve ön işleme süreci, kullanım kısıtları ve bakım bilgileri Gebru ve ark. [13] şablonuna göre `docs/VERI_SETI_BELGESI.md` dosyasında belgelendi.', '',
          '## 10. Yapılmayanlar ve gelecek çalışma', '',
          '- **Ek kromozomlarda bağımsız doğrulama** bu dönemde yapılmadı; Bitirme döneminde ölçekleme planındaki (`OLCEKLEME_PLANI.md`) tüm genom ya da genişletilmiş pilot çalışmasıyla birlikte yürütülecektir. Kromozom 22 dışındaki genlerde başarının, kalibrasyonun ve PP3/BP4 eşiklerinin yeniden ölçülmesi gerekir.',
          '- HGMD lisanslı olduğundan HGMD ile örtüşme doğrudan denetlenemedi.',
          '- PP3/BP4 eşikleri için bağımsız bir kalibrasyon kümesi (ör. tüm genom ClinVar varyantları ve gnomAD nadir varyantları) Bitirme dönemine bırakıldı.', '',
          '## 11. Sınırlılıklar', '',
          '- Tüm analizler kromozom 22 pilotuna (4.179 varyant) dayanır; test bölümü 627 varyanttır ve güven aralıkları geniştir.',
          '- Gen önsel modeli basit bir referanstır; gen içi pozisyon ya da protein alanı gibi daha ince yapısal bilgiler kullanılmadı.',
          '- Tek araç kıyasında yüksek riskli araçların başarısı sızıntı nedeniyle iyimser olabilir; yayımlanmış eşikler farklı veri ve sürümlerle belirlenmiştir.',
          '- ACMG kalibrasyonu küçük bir veriyle ve iç içe CV\'nin farklı katlardaki modellerinin birleştirilmiş skorlarıyla yapıldı; bootstrap pencereleri sabit tutuldu ve gnomAD nadir varyant koşulu uygulanmadı.',
          f"- İç içe CV'de iç döngü dış katta {nman['trials']} denemeyle sınırlandı; yalnız XGBoost ve lojistik regresyon için yürütüldü.", '',
          '## 12. Kaynaklar', '']
    L += [f'[{i}] {r}' for i, r in enumerate(REFS, 1)]
    L += ['', '## 13. Yeniden çalıştırma', '', '```text', 'python -X utf8 -m src.modeling.nested_cv --trials 25',
          'python -X utf8 -m src.modeling.methods --boot 2000 --acmg-boot 10000', 'python -X utf8 -m src.modeling.leakage_check', 'python -X utf8 -m src.modeling.deep_checks', 'python -X utf8 -m src.modeling.methods_report',
          'python -X utf8 -m unittest tests.test_methods', '```', '']
    REPORT.write_text('\n'.join(L), encoding='utf-8')


if __name__ == '__main__':
    build()
