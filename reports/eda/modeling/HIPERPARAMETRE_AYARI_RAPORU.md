# Hiperparametre ayarı raporu · Kromozom 22

## Yöntem özeti

- **Ne yapıldı:** Lojistik regresyon, Random Forest, LightGBM ve XGBoost için Optuna (TPE, tohum 2026) ile model başına 60 deneme yapıldı. Ayar gen bazlı 70/15/15 bölmenin yalnız eğitim ve doğrulama bölümleriyle yürütüldü; test bölümü yalnız en sonda bir kez kullanıldı. Ayarlı parametrelerle araştırma sorusu deneyleri (AS1 özellik setleri, grup çıkarma, rastgele bölme, 2020 sonrası alt küme) yinelendi ve 5 farklı gen bazlı bölmede kararlılık ölçüldü.
- **Neden yapıldı:** Önceki pilot varsayılan ayarlarla yürütülmüştü; sonuçların modellerin gerçek kapasitesini yansıtıp yansıtmadığının ve sıralamanın ayardan etkilenip etkilenmediğinin görülmesi için.
- **Ne bulundu:** Gen bazlı testte en iyi ayarlı model LightGBM oldu: PR-AUC 0,964 [0,939–0,985], MCC 0,888 [0,843–0,930]. Ayarsız hâline göre fark 0,007. Beş tekrarlı bölmede ortalama PR-AUC 0,952 ± 0,009 (ayarsız 0,956 ± 0,007).
- **Alınan kararlar:** Özellik seti sızıntı denetiminde önerilen ana settir (G1–G3 + G5 + düşük/orta riskli hazır skorlar; `configs/feature_groups_v2.json`). Amaç doğrulama PR-AUC değeridir; eşitlikte doğrulama MCC değeri kullanıldı. LightGBM ve XGBoost için ağaç sayısı doğrulama bölümünde erken durdurmayla belirlendi. Ön işleme yalnız eğitim bölümüne uyarlandı. Sınıf eşiği doğrulama bölümünde MCC en yüksek olacak biçimde seçildi. İlk deneme olarak ayarsız (önceki pilot) parametreleri verildi; böylece doğrulama bölümünde varsayılandan kötü bir sonuç seçilemez (test sonucunda bu güvence yoktur).

## 1. Bölme ve düzen

- Gen bazlı 70/15/15 bölme (Aşama 07): eğitim 2.925 (597 patojenik), doğrulama 627 (128), test 627 (128). Bölümler arasında ortak gen grubu yoktur; bu çalıştırma sırasında denetlendi.
- Bölme yöntemi, ekip pilotunun (uzak branch `burak/gnomad-chr22-pilot`) 70/15/15 gen bazlı bölmesiyle aynıdır: en büyük bağlı bileşenden başlanarak her bileşen sınıf hedeflerine en iyi uyan bölüme atanır. Fark yalnız kohorttadır (bu çalışmada en az 1 yıldız, 4.179 varyant; ekip pilotunda eşiksiz, 4.463 varyant).
- Ayarsız sonuçlar, önceki pilotun model ayarlarıyla aynı bölme ve aynı eşik kuralıyla üretildi; böylece fark yalnız hiperparametrelerden gelir.
- Kararlılık için tohumları 2027–2031 olan 5 ek gen bazlı 70/15/15 bölme üretildi (bileşenler rastgele sırayla aynı hedef kuralına göre atandı). Bu bölmelerde parametreler yeniden ayarlanmadı.

## 2. En iyi parametreler

| Model | Doğrulama PR-AUC | Doğrulama MCC | Seçilen deneme | Parametreler |
|---|---:|---:|---:|---|
| Lojistik regresyon | 0,921 | 0,786 | 16 | C=0,2707, class_weight=None |
| Random Forest | 0,907 | 0,812 | 24 | n_estimators=200, max_depth=16, min_samples_leaf=1, max_features=sqrt, class_weight=None |
| LightGBM | 0,898 | 0,796 | 52 | learning_rate=0,0641, subsample=0,6552, colsample_bytree=0,8122, reg_lambda=0,0050, reg_alpha=0,0043, balance=False, n_estimators=78, num_leaves=4, min_child_samples=6 |
| XGBoost | 0,910 | 0,817 | 20 | learning_rate=0,0960, subsample=0,5893, colsample_bytree=0,4285, reg_lambda=2,4777, reg_alpha=0,2612, balance=True, n_estimators=123, max_depth=2, min_child_weight=3,6832, gamma=0,0780 |

Tam liste: `reports/manifests/tuned_best_params.json`; tüm denemeler: `reports/tables/modeling/tuned_optuna_history.csv`.

![Optimizasyon geçmişi](../../figures/modeling/06_tuning_history.png)

*Doğrulama PR-AUC değerinin denemelere göre değişimi.*

### 2.1. Aşırı uyum denetimi

Seçilen parametreler eğitim bölümünde gen gruplu 5 katlı çapraz doğrulamayla da sınandı. Ayarlı ve ayarsız değerler arasındaki fark doğrulama kazancıyla aynı yöndeyse seçimin doğrulama kümesine aşırı uyum göstermediği kabul edilir.

| Model | CV PR-AUC ayarlı | CV PR-AUC ayarsız | Fark |
|---|---|---|---:|
| Lojistik regresyon | 0,932 ± 0,024 | 0,908 ± 0,042 | 0,024 |
| Random Forest | 0,944 ± 0,021 | 0,945 ± 0,019 | -0,001 |
| LightGBM | 0,939 ± 0,016 | 0,952 ± 0,012 | -0,013 |
| XGBoost | 0,947 ± 0,014 | 0,943 ± 0,013 | 0,004 |

## 3. Ana sonuçlar · gen bazlı test (bir kez)

Test 627 varyant (128 patojenik). Köşeli parantez içinde %95 bootstrap güven aralığı (1.000 örnekleme). Son iki sütun 5 tekrarlı bölmenin ortalaması ± standart sapmasıdır.

| Model | Ayar | PR-AUC [%95 GA] | MCC [%95 GA] | ROC-AUC | F1 | 5 tekrar PR-AUC | 5 tekrar MCC |
|---|---|---|---|---:|---:|---|---|
| Lojistik regresyon | ayarlı | 0,894 [0,841–0,937] | 0,814 [0,763–0,865] | 0,975 | 0,850 | 0,942 ± 0,020 | 0,831 ± 0,022 |
| Lojistik regresyon | ayarsız | 0,891 [0,837–0,938] | 0,794 [0,737–0,848] | 0,975 | 0,835 | 0,934 ± 0,023 | 0,831 ± 0,025 |
| Random Forest | ayarlı | 0,938 [0,891–0,978] | 0,893 [0,846–0,934] | 0,988 | 0,915 | 0,949 ± 0,013 | 0,860 ± 0,025 |
| Random Forest | ayarsız | 0,941 [0,898–0,977] | 0,870 [0,821–0,915] | 0,987 | 0,897 | 0,950 ± 0,012 | 0,873 ± 0,017 |
| LightGBM | ayarlı | 0,964 [0,939–0,985] | 0,888 [0,843–0,930] | 0,988 | 0,911 | 0,952 ± 0,009 | 0,873 ± 0,019 |
| LightGBM | ayarsız | 0,957 [0,930–0,980] | 0,865 [0,815–0,910] | 0,988 | 0,893 | 0,956 ± 0,007 | 0,861 ± 0,009 |
| XGBoost | ayarlı | 0,961 [0,936–0,983] | 0,872 [0,823–0,917] | 0,989 | 0,898 | 0,953 ± 0,006 | 0,872 ± 0,007 |
| XGBoost | ayarsız | 0,965 [0,943–0,984] | 0,885 [0,837–0,927] | 0,990 | 0,908 | 0,957 ± 0,009 | 0,870 ± 0,010 |

Ayarın PR-AUC kazancı (tek test / 5 tekrar ortalaması): Lojistik regresyon 0,003 / 0,009; Random Forest -0,003 / -0,001; LightGBM 0,007 / -0,004; XGBoost -0,004 / -0,004.

![PR eğrileri](../../figures/modeling/07_tuned_pr_curves.png)

*Ayarlı (düz) ve ayarsız (noktalı) modellerin test PR eğrileri.*

## 4. Araştırma soruları ayarlı modellerle

### 4.1. Özellik setleri (AS1)

| Özellik seti | Model | Ayarlı PR-AUC [%95 GA] | Ayarsız PR-AUC | Ayarlı MCC |
|---|---|---|---:|---:|
| temel | Lojistik regresyon | 0,758 [0,677–0,835] | 0,750 | 0,629 |
| temel | Random Forest | 0,763 [0,683–0,838] | 0,766 | 0,635 |
| temel | LightGBM | 0,789 [0,715–0,854] | 0,767 | 0,679 |
| temel | XGBoost | 0,780 [0,706–0,848] | 0,779 | 0,605 |
| temel+G5 | Lojistik regresyon | 0,866 [0,806–0,918] | 0,869 | 0,738 |
| temel+G5 | Random Forest | 0,869 [0,802–0,929] | 0,868 | 0,787 |
| temel+G5 | LightGBM | 0,896 [0,840–0,943] | 0,905 | 0,776 |
| temel+G5 | XGBoost | 0,901 [0,852–0,945] | 0,903 | 0,794 |
| temel+G4 | Lojistik regresyon | 0,878 [0,825–0,920] | 0,883 | 0,749 |
| temel+G4 | Random Forest | 0,873 [0,817–0,918] | 0,873 | 0,753 |
| temel+G4 | LightGBM | 0,892 [0,838–0,932] | 0,880 | 0,781 |
| temel+G4 | XGBoost | 0,867 [0,812–0,913] | 0,881 | 0,749 |
| temel+G4+G5 | Lojistik regresyon | 0,894 [0,841–0,937] | 0,891 | 0,814 |
| temel+G4+G5 | Random Forest | 0,938 [0,891–0,978] | 0,941 | 0,893 |
| temel+G4+G5 | LightGBM | 0,964 [0,939–0,985] | 0,957 | 0,888 |
| temel+G4+G5 | XGBoost | 0,961 [0,936–0,983] | 0,965 | 0,872 |

Bu bölümdeki parametreler ana sette ayarlanmış değerlerdir; özellik setleri için ayrı ayar yapılmadı.

### 4.2. Grup çıkarma (ablation)

| Çıkarılan grup | Model | Ayarlı PR-AUC | Ana sete göre fark | Ayarsız fark |
|---|---|---:|---:|---:|
| G1 | Lojistik regresyon | 0,882 | -0,012 | -0,013 |
| G1 | Random Forest | 0,942 | 0,004 | 0,002 |
| G1 | LightGBM | 0,962 | -0,003 | -0,007 |
| G1 | XGBoost | 0,950 | -0,011 | -0,006 |
| G2 | Lojistik regresyon | 0,895 | 0,001 | 0,005 |
| G2 | Random Forest | 0,947 | 0,009 | 0,002 |
| G2 | LightGBM | 0,963 | -0,001 | -0,004 |
| G2 | XGBoost | 0,959 | -0,002 | -0,004 |
| G3 | Lojistik regresyon | 0,847 | -0,047 | -0,051 |
| G3 | Random Forest | 0,941 | 0,003 | 0,004 |
| G3 | LightGBM | 0,952 | -0,012 | -0,009 |
| G3 | XGBoost | 0,946 | -0,015 | -0,012 |
| G4 | Lojistik regresyon | 0,866 | -0,028 | -0,023 |
| G4 | Random Forest | 0,869 | -0,069 | -0,073 |
| G4 | LightGBM | 0,896 | -0,069 | -0,052 |
| G4 | XGBoost | 0,901 | -0,060 | -0,062 |
| G5 | Lojistik regresyon | 0,878 | -0,016 | -0,009 |
| G5 | Random Forest | 0,873 | -0,065 | -0,068 |
| G5 | LightGBM | 0,892 | -0,073 | -0,077 |
| G5 | XGBoost | 0,867 | -0,094 | -0,085 |

### 4.3. Rastgele ve gen bazlı bölme (AS2)

| Model | Ayar | Rastgele PR-AUC [%95 GA] | Gen bazlı PR-AUC [%95 GA] | Fark |
|---|---|---|---|---:|
| Lojistik regresyon | ayarlı | 0,963 [0,936–0,987] | 0,894 [0,841–0,937] | 0,069 |
| Lojistik regresyon | ayarsız | 0,966 [0,941–0,988] | 0,891 [0,837–0,938] | 0,074 |
| Random Forest | ayarlı | 0,973 [0,955–0,988] | 0,938 [0,891–0,978] | 0,035 |
| Random Forest | ayarsız | 0,969 [0,948–0,986] | 0,941 [0,898–0,977] | 0,028 |
| LightGBM | ayarlı | 0,968 [0,945–0,985] | 0,964 [0,939–0,985] | 0,003 |
| LightGBM | ayarsız | 0,977 [0,957–0,992] | 0,957 [0,930–0,980] | 0,020 |
| XGBoost | ayarlı | 0,973 [0,952–0,990] | 0,961 [0,936–0,983] | 0,012 |
| XGBoost | ayarsız | 0,976 [0,954–0,992] | 0,965 [0,943–0,984] | 0,010 |

### 4.4. ClinVar 2020 sonrası eklenen test varyantları

Gen bazlı test bölümünde ClinVar 2020-06-09 sürümünde bulunmayan 440 varyant ayrıca değerlendirildi (eşik aynı).

| Model | Ayar | n | Patojenik | PR-AUC [%95 GA] | MCC [%95 GA] |
|---|---|---:|---:|---|---|
| Lojistik regresyon | ayarlı | 440 | 66 | 0,866 [0,785–0,934] | 0,775 [0,703–0,842] |
| Lojistik regresyon | ayarsız | 440 | 66 | 0,858 [0,764–0,933] | 0,744 [0,664–0,816] |
| Random Forest | ayarlı | 440 | 66 | 0,917 [0,827–0,982] | 0,886 [0,828–0,942] |
| Random Forest | ayarsız | 440 | 66 | 0,920 [0,843–0,975] | 0,838 [0,762–0,901] |
| LightGBM | ayarlı | 440 | 66 | 0,960 [0,919–0,989] | 0,869 [0,806–0,929] |
| LightGBM | ayarsız | 440 | 66 | 0,945 [0,891–0,981] | 0,848 [0,773–0,910] |
| XGBoost | ayarlı | 440 | 66 | 0,956 [0,910–0,987] | 0,861 [0,800–0,916] |
| XGBoost | ayarsız | 440 | 66 | 0,958 [0,920–0,986] | 0,872 [0,807–0,925] |

## 4.5. Yorum

- **Ayar belirgin bir kazanç sağlamadı.** Tek test bölümünde ayarlı ve ayarsız modeller arasındaki PR-AUC farkları −0,004 ile +0,007 arasındadır; beş tekrarlı bölmede ortalama farklar −0,004 ile +0,009 arasındadır. Tüm farklar güven aralıkları ve tekrarlar arası standart sapma (0,006–0,023) içinde kalır. Önceki pilotta kullanılan varsayılan ayarlar bu veri boyutunda zaten yeterlidir.
- **Doğrulama kümesi küçüktür ve model sıralaması kararsızdır.** Doğrulamada en yüksek PR-AUC lojistik regresyonda (0,921) görülürken, testte ve tekrarlı bölmelerde en düşük başarı yine lojistik regresyondadır. 627 varyantlık (128 patojenik) doğrulama kümesi model seçimi için gürültülüdür. Bu nedenle nihai model seçiminde eğitim bölümündeki gen gruplu 5 katlı çapraz doğrulama ölçütü kullanıldı (nihai değerlendirme raporu).
- **Ağaç tabanlı artırmalı modeller en kararlı sonucu verdi.** LightGBM ve XGBoost tekrarlı bölmelerde 0,952–0,957 PR-AUC ve en düşük standart sapmayı (0,006–0,009) gösterdi.
- **Araştırma sorularının yanıtları ayardan etkilenmedi.** AS1 sıralaması (temel < temel+G4 ≈ temel+G5 < ana set), grup çıkarma bulguları (G4 ve G5 çıkarıldığında belirgin düşüş, G1–G3 çıkarıldığında küçük değişim) ve 2020 sonrası alt kümedeki başarı, ayarlı ve ayarsız modellerde aynı yöndedir.
- **Rastgele bölme farkı modele bağlıdır.** Lojistik regresyonda rastgele ve gen bazlı bölme arasındaki fark 0,07'ye çıkarken artırmalı ağaçlarda 0,003–0,020 düzeyindedir.
- **Pilot niteliği.** Bu sonuçlar kromozom 22 pilotuna aittir ve tasarım aşaması için yön gösterici niteliktedir; kesin başarı iddiası taşımaz.

## 5. Ekip pilotunun ayarlı sonucuyla karşılaştırma

Ekip pilotunda ayar, iki aday parametre kümesi ve sınıf ağırlığı seçeneği arasından doğrulama ortalama kesinliğiyle yapıldı; gen bazlı testte en iyi model XGBoost ile ortalama kesinlik 0,845, ROC-AUC 0,941 raporlandı (test 669 varyant, 153 patojenik). Ekip pilotunun özellik seti dört korunmuşluk skoru, amino asitler ve gnomAD frekansından oluşur; bu çalışmanın ana seti buna ek olarak genomik bağlam, düşük/orta riskli hazır skorlar ve ayrıntılı gnomAD özelliklerini içerir. Kohort ve özellik seti farklı olduğundan değerler doğrudan karşılaştırılmamalıdır; aynı bölme ve kohortta ekip özellik setiyle yapılan önceki yeniden üretim (modelleme pilotu raporu, Bölüm 7) PR-AUC 0,82–0,84 aralığında sonuç vermişti.

## 6. Sınırlılıklar

- Test kümesi küçüktür (627 varyant, 128 patojenik); tek test sonucundaki farklar güven aralıkları içinde kalabilir. Bu nedenle beş tekrarlı bölme sonuçları da verildi.
- Tekrarlı bölmelerde parametreler yeniden ayarlanmadı; ayar ilk bölmenin doğrulama kümesinde yapıldı. Tekrarlı bölmelerin bir kısmı ilk bölmenin doğrulama varyantlarını test bölümünde içerebilir; bu nedenle tekrarlı sonuçlar ayarlı modeller için hafif iyimser olabilir.
- Özellik setleri ve grup çıkarma deneyleri için ayrı ayar yapılmadı.
- Doğrulama bölümü küçüktür; ayar sonucu bu bölümün varyant bileşimine duyarlıdır. Çapraz doğrulama denetimi bu riski kısmen azaltır.
- Yalnız kromozom 22 pilotudur.

## 7. Yeniden çalıştırma

```text
python scripts/run_tuning.py
```
