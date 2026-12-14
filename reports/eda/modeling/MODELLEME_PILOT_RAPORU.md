# Modelleme pilotu raporu · Kromozom 22

## Yöntem özeti

- **Ne yapıldı:** Aşama 07 nihai veri seti (4.179 missense varyant; 3.326 benign, 853 patojenik) üzerinde altı model eğitildi: iki Dummy taban çizgisi, lojistik regresyon, Random Forest, LightGBM ve XGBoost. Dört özellik seti (AS1), beş grup çıkarma (ablation) deneyi ve yüksek riskli tahmincilerin eklendiği bir referans deneyi, gen bazlı ve rastgele katmanlı 80/20 bölmelerde (AS2) karşılaştırıldı; nadir varyant alt kümesi ve SHAP katkıları (AS3) ayrıca incelendi.
- **Neden yapıldı:** Özellik gruplarının katkısının, rastgele ve gen bazlı bölme arasındaki genelleme farkının ve sızıntı riskli araçların etkisinin ilk kez model düzeyinde ölçülmesi için.
- **Ne bulundu:** Gen bazlı testte en yüksek PR-AUC LightGBM ile tam özellik setinde elde edildi: PR-AUC 0,969 [0,945–0,986], MCC 0,889 [0,849–0,926] (köşeli parantez içinde %95 güven aralığı). Katmanlı Dummy modelinin PR-AUC değeri 0,211 idi. Rastgele bölmede aynı modelin PR-AUC değeri 0,984 oldu. Çıkarıldığında başarıyı en çok düşüren grup G4 (Hazır tahminciler (düşük/orta risk)) oldu.
- **Alınan kararlar:** Hiperparametre araması yapılmadı; makul varsayılanlar ve sabit tohum (2026) kullanıldı. Doldurma, eksiklik göstergeleri, ölçekleme ve one-hot kodlama yalnız eğitim bölümüne uyarlanan bir Pipeline içinde yapıldı. Sınıf eşiği, test verisine bakılmadan eğitim bölümündeki 5 katlı (gen bazlı protokolde gen gruplu) çapraz doğrulamayla MCC en yüksek olacak biçimde seçildi; 0,5 eşiğindeki sonuçlar da tablolarda verildi. Güven aralıkları test kümesinde 1.000 bootstrap ile hesaplandı.

## 1. Veri, bölme ve deney düzeni

- Gen bazlı 80/20 bölme: eğitim 3.343, test 836 varyant (171 patojenik). Eğitim ve test arasında ortak gen grubu 0, ortak gen 0; bu durum çalıştırma sırasında denetlendi.
- Rastgele katmanlı 80/20 bölme: aynı sınıf sayıları; temsilci gen sütununa göre 217 gen hem eğitimde hem testte yer alır (Aşama 07'de tüm gen eşlemeleri sayıldığında bu değer 224'tür).
- Özellik setleri (`configs/feature_groups.json`): **temel** = G1 korunmuşluk + G2 amino asit + G3 genomik bağlam; **temel+G5** = temel + gnomAD; **temel+G4** = temel + düşük/orta riskli hazır tahminciler; **temel+G4+G5** = tam set. Grup çıkarma deneylerinde tam setten her grup tek tek çıkarıldı. Yüksek riskli 12 araç yalnız referans deneyinde eklendi.
- Sınıf dengesizliği için LR'de `class_weight=balanced`, RF'de `balanced_subsample`, LightGBM ve XGBoost'ta eğitimdeki benign/patojenik oranı kadar `scale_pos_weight` kullanıldı. Bu ağırlıklandırma olasılıkları yükseltir; Brier skoru buna göre yorumlanmalıdır.
- Ölçütler: ana ölçütler PR-AUC (ortalama kesinlik) ve MCC; destekleyici ölçütler F1, ROC-AUC, kesinlik, duyarlılık ve Brier. PR-AUC için rastgele düzey test kümesindeki patojenik payıdır (%20,5).

## 2. Ana sonuçlar · gen bazlı test

MCC, F1, kesinlik ve duyarlılık çapraz doğrulamayla seçilen eşikte verilmiştir.

| Özellik seti | Model | PR-AUC [%95 GA] | MCC [%95 GA] | F1 | ROC-AUC | Kesinlik | Duyarlılık | Eşik |
|---|---|---|---|---:|---:|---:|---:|---:|
| temel | Dummy (çoğunluk) | 0,205 [0,177–0,232] | 0,000 [0,000–0,000] | 0,000 | 0,500 | 0,000 | 0,000 | 0,50 |
| temel | Dummy (katmanlı) | 0,211 [0,182–0,243] | 0,036 [-0,029–0,111] | 0,236 | 0,518 | 0,233 | 0,240 | 0,50 |
| temel | Lojistik regresyon | 0,751 [0,683–0,816] | 0,587 [0,533–0,639] | 0,667 | 0,917 | 0,531 | 0,895 | 0,55 |
| temel | Random Forest | 0,834 [0,782–0,882] | 0,675 [0,622–0,728] | 0,738 | 0,944 | 0,622 | 0,906 | 0,32 |
| temel | LightGBM | 0,783 [0,722–0,835] | 0,633 [0,576–0,692] | 0,711 | 0,926 | 0,628 | 0,819 | 0,10 |
| temel | XGBoost | 0,779 [0,717–0,834] | 0,648 [0,585–0,709] | 0,723 | 0,923 | 0,663 | 0,795 | 0,30 |
| temel+G5 | Dummy (çoğunluk) | 0,205 [0,177–0,232] | 0,000 [0,000–0,000] | 0,000 | 0,500 | 0,000 | 0,000 | 0,50 |
| temel+G5 | Dummy (katmanlı) | 0,211 [0,182–0,243] | 0,036 [-0,029–0,111] | 0,236 | 0,518 | 0,233 | 0,240 | 0,50 |
| temel+G5 | Lojistik regresyon | 0,838 [0,773–0,895] | 0,692 [0,636–0,748] | 0,754 | 0,954 | 0,651 | 0,895 | 0,68 |
| temel+G5 | Random Forest | 0,853 [0,807–0,897] | 0,732 [0,677–0,783] | 0,787 | 0,956 | 0,714 | 0,877 | 0,45 |
| temel+G5 | LightGBM | 0,899 [0,858–0,932] | 0,741 [0,687–0,793] | 0,794 | 0,969 | 0,710 | 0,901 | 0,17 |
| temel+G5 | XGBoost | 0,904 [0,867–0,935] | 0,763 [0,710–0,816] | 0,812 | 0,969 | 0,743 | 0,895 | 0,37 |
| temel+G4 | Dummy (çoğunluk) | 0,205 [0,177–0,232] | 0,000 [0,000–0,000] | 0,000 | 0,500 | 0,000 | 0,000 | 0,50 |
| temel+G4 | Dummy (katmanlı) | 0,211 [0,182–0,243] | 0,036 [-0,029–0,111] | 0,236 | 0,518 | 0,233 | 0,240 | 0,50 |
| temel+G4 | Lojistik regresyon | 0,922 [0,886–0,949] | 0,793 [0,736–0,844] | 0,827 | 0,972 | 0,915 | 0,754 | 0,64 |
| temel+G4 | Random Forest | 0,943 [0,916–0,964] | 0,849 [0,800–0,893] | 0,877 | 0,980 | 0,928 | 0,830 | 0,42 |
| temel+G4 | LightGBM | 0,932 [0,899–0,958] | 0,801 [0,749–0,849] | 0,829 | 0,975 | 0,947 | 0,737 | 0,36 |
| temel+G4 | XGBoost | 0,928 [0,896–0,954] | 0,797 [0,744–0,846] | 0,827 | 0,973 | 0,934 | 0,743 | 0,43 |
| temel+G4+G5 | Dummy (çoğunluk) | 0,205 [0,177–0,232] | 0,000 [0,000–0,000] | 0,000 | 0,500 | 0,000 | 0,000 | 0,50 |
| temel+G4+G5 | Dummy (katmanlı) | 0,211 [0,182–0,243] | 0,036 [-0,029–0,111] | 0,236 | 0,518 | 0,233 | 0,240 | 0,50 |
| temel+G4+G5 | Lojistik regresyon | 0,942 [0,908–0,967] | 0,841 [0,795–0,884] | 0,873 | 0,985 | 0,881 | 0,865 | 0,65 |
| temel+G4+G5 | Random Forest | 0,950 [0,920–0,975] | 0,881 [0,841–0,919] | 0,905 | 0,987 | 0,888 | 0,924 | 0,45 |
| temel+G4+G5 | LightGBM | 0,969 [0,945–0,986] | 0,889 [0,849–0,926] | 0,911 | 0,992 | 0,922 | 0,901 | 0,15 |
| temel+G4+G5 | XGBoost | 0,961 [0,933–0,982] | 0,882 [0,840–0,921] | 0,906 | 0,990 | 0,906 | 0,906 | 0,34 |

[results_all.csv](../../tables/modeling/results_all.csv) dosyası 0,5 eşiğindeki değerleri, karışıklık matrislerini ve Brier skorlarını da içerir.

![Gen bazlı testte tam özellik setiyle PR ve ROC eğrileri.](../../figures/modeling/01_pr_roc_gene.png)

*Gen bazlı testte tam özellik setiyle PR ve ROC eğrileri.*

![Model ve özellik setine göre test PR-AUC değerleri.](../../figures/modeling/02_heatmap_pr_auc.png)

*Model ve özellik setine göre test PR-AUC değerleri.*

## 3. Rastgele ve gen bazlı bölme farkı (AS2)

| Model | Rastgele PR-AUC | Gen bazlı PR-AUC | Fark | Rastgele MCC | Gen bazlı MCC |
|---|---|---|---:|---|---|
| Lojistik regresyon | 0,974 [0,951–0,990] | 0,942 [0,908–0,967] | 0,032 | 0,895 [0,858–0,928] | 0,841 [0,795–0,884] |
| Random Forest | 0,981 [0,967–0,991] | 0,950 [0,920–0,975] | 0,031 | 0,909 [0,871–0,943] | 0,881 [0,841–0,919] |
| LightGBM | 0,984 [0,966–0,996] | 0,969 [0,945–0,986] | 0,015 | 0,937 [0,905–0,964] | 0,889 [0,849–0,926] |
| XGBoost | 0,983 [0,965–0,996] | 0,961 [0,933–0,982] | 0,022 | 0,926 [0,894–0,956] | 0,882 [0,840–0,921] |

Tam özellik setinde rastgele bölmenin PR-AUC değeri gen bazlı bölmeden ortalama 0,025 yüksektir. Bu fark, aynı genlerin eğitim ve testte birlikte bulunmasının başarıyı olduğundan yüksek gösterebileceğini destekler. İki protokolün test kümeleri farklı olduğundan fark eşleştirilmiş bir test değildir; güven aralıkları örtüştüğünde fark istatistiksel olarak kesin kabul edilmemelidir.

![Rastgele ve gen bazlı](../../figures/modeling/04_gene_vs_random.png)

*Rastgele ve gen bazlı testte PR-AUC ve bootstrap %95 güven aralıkları.*

## 4. Özellik gruplarının katkısı (AS1)

- Temel özelliklerle (korunmuşluk, amino asit, bağlam) en iyi gen bazlı PR-AUC 0,834 (Random Forest).
- gnomAD eklendiğinde (temel+G5) en iyi değer 0,904 (XGBoost).
- Düşük/orta riskli hazır tahminciler eklendiğinde (temel+G4) en iyi değer 0,943 (Random Forest).
- Üç grup birlikte (temel+G4+G5) en iyi değer 0,969 (LightGBM).

### 4.1. Grup çıkarma (ablation)

Tam setten her grup tek tek çıkarıldı. Değerler dört öğrenen modelin ortalama PR-AUC değişimidir (negatif = grup çıkarılınca başarı düştü).

| Çıkarılan grup | Ortalama PR-AUC değişimi | LR | RF | LightGBM | XGBoost |
|---|---:|---:|---:|---:|---:|
| G1 · Korunmuşluk | -0,002 | 0,001 | -0,001 | -0,009 | 0,001 |
| G2 · Amino asit | 0,002 | 0,009 | 0,004 | -0,004 | -0,000 |
| G3 · Genomik bağlam | 0,003 | 0,003 | 0,001 | 0,001 | 0,008 |
| G4 · Hazır tahminciler (düşük/orta risk) | -0,082 | -0,105 | -0,097 | -0,070 | -0,057 |
| G5 · Popülasyon (gnomAD) | -0,025 | -0,020 | -0,007 | -0,037 | -0,034 |

Gruplar birbiriyle ilişkilidir (örneğin hazır tahminciler korunmuşluk bilgisini de içerir). Bu nedenle bir grubun çıkarılmasıyla oluşan küçük düşüş, grubun bilgisinin diğer gruplarca karşılandığı anlamına gelebilir.

![Ablation](../../figures/modeling/03_ablation_gene.png)

*Her özellik grubu çıkarıldığında PR-AUC değişimi. Negatif değer, grubun katkısını gösterir.*

### 4.2. Yüksek riskli tahmincilerle referans deneyi

ClinVar/HGMD ile eğitilmiş 12 araç (ClinPred, REVEL, BayesDel_addAF vb.) eklendiğinde gen bazlı test sonuçları aşağıdadır. Bu sonuçlar sızıntı riski taşıdığı için ana sonuç olarak yorumlanmamalıdır.

| Model | Tam set PR-AUC | + yüksek riskli PR-AUC | Fark |
|---|---|---|---:|
| Lojistik regresyon | 0,942 [0,908–0,967] | 0,931 [0,894–0,957] | -0,012 |
| Random Forest | 0,950 [0,920–0,975] | 0,969 [0,951–0,983] | 0,019 |
| LightGBM | 0,969 [0,945–0,986] | 0,970 [0,953–0,983] | 0,001 |
| XGBoost | 0,961 [0,933–0,982] | 0,963 [0,943–0,977] | 0,002 |

## 5. Nadir varyant alt kümesi (AS3)

Gen bazlı testte gnomAD frekansı gözlenen ve AF < 10⁻³ olan varyantlar ayrıca değerlendirildi (aynı eşik). Bu alt kümede gnomAD'de bulunmayan varyantlar yer almadığı için frekans eksikliği sinyali kullanılamaz.

| Model | Varyant | Patojenik | Patojenik payı | PR-AUC | MCC | ROC-AUC |
|---|---:|---:|---:|---:|---:|---:|
| Lojistik regresyon | 590 | 88 | %14,92 | 0,948 | 0,820 | 0,989 |
| Random Forest | 590 | 88 | %14,92 | 0,962 | 0,904 | 0,989 |
| LightGBM | 590 | 88 | %14,92 | 0,971 | 0,883 | 0,994 |
| XGBoost | 590 | 88 | %14,92 | 0,965 | 0,883 | 0,992 |

## 6. Açıklanabilirlik (AS3 · XGBoost, TreeSHAP)

XGBoost tam set modeli için gen bazlı test örneklerinde SHAP katkıları XGBoost'un yerleşik TreeSHAP hesabıyla (`pred_contribs`) elde edildi. Katkılar log-odds ölçeğindedir.

- En etkili beş özellik: `BayesDel_noAF_score` (2,221), `DEOGEN2_score` (0,611), `CADD_raw` (0,555), `CADD_phred` (0,379), `gnomad_log10_af` (0,369).
- Grup payları (toplam ortalama |SHAP| içinde): G1 %7,8, G2 %4,7, G3 %9,2, G4 %53,5, G5 %24,8.
- Eksiklik göstergelerinin toplam payı %3,6.

![SHAP](../../figures/modeling/05_shap_xgboost.png)

*XGBoost (tam set) için gen bazlı test örneklerinde ortalama mutlak SHAP katkıları.*

## 7. Ekip pilotuyla karşılaştırma

Ekip pilotunun ilk model raporunda (uzak branch `burak/gnomad-chr22-pilot`) eşiksiz kohort (4.463 varyant), yalnız PASS gnomAD frekansı ve gen bazlı 70/15/15 bölme kullanıldı. Ayarlar doğrulama kümesinde seçildi ve gen bazlı testte XGBoost ile ortalama kesinlik 0,845, ROC-AUC 0,941 raporlandı. Karşılaştırılabilirlik için aynı kohort ve bölme yöntemi bu çalışmanın kodu ile yeniden üretildi (4.463 varyant; eğitim 3.124, test 669, testte 153 patojenik). Modeller yalnız eğitim bölümüyle eğitildi; doğrulama bölümü kullanılmadı.

| Özellik seti | Model | PR-AUC [%95 GA] | ROC-AUC | MCC |
|---|---|---|---:|---:|
| ekip seti (korunmuşluk + aa + log AF) | Lojistik regresyon | 0,844 [0,782–0,894] | 0,946 | 0,695 |
| ekip seti (korunmuşluk + aa + log AF) | Random Forest | 0,831 [0,768–0,883] | 0,934 | 0,673 |
| ekip seti (korunmuşluk + aa + log AF) | LightGBM | 0,823 [0,758–0,875] | 0,928 | 0,674 |
| ekip seti (korunmuşluk + aa + log AF) | XGBoost | 0,827 [0,761–0,881] | 0,931 | 0,680 |
| temel+G4+G5 | Lojistik regresyon | 0,953 [0,922–0,977] | 0,987 | 0,865 |
| temel+G4+G5 | Random Forest | 0,956 [0,920–0,984] | 0,989 | 0,915 |
| temel+G4+G5 | LightGBM | 0,968 [0,939–0,990] | 0,990 | 0,901 |
| temel+G4+G5 | XGBoost | 0,968 [0,935–0,991] | 0,992 | 0,910 |

Test kümelerinin üyeliği ve hiperparametre seçimi iki çalışmada farklı olabileceğinden değerler yaklaşık olarak karşılaştırılmalıdır.

## 8. Sınırlılıklar

- Test kümesi küçüktür (836 varyant, 171 patojenik). Güven aralıkları geniştir; birçok model ve özellik seti arasındaki farklar aralıklar içinde kalır.
- Hiperparametre araması yapılmadı. Sonuçlar varsayılan ayarları yansıtır ve modellerin üst sınırı değildir.
- Tek bir gen bazlı bölme kullanıldı; farklı tohumlarla tekrarlı bölme yapılmadı.
- Popülasyon özelliklerinde ACMG BA1 döngüselliği ve frekans eksikliğinin sınıfa bağlı olması başarıyı yükseltebilir.
- Düşük/orta riskli hazır tahmincilerin bir kısmı (ör. PolyPhen-2, BayesDel_noAF) klinik kaynaklarla dolaylı ilişki taşır.
- Sınıf ağırlıklandırması olasılık kalibrasyonunu bozar; Brier skorları mutlak olasılık kalitesi olarak yorumlanmamalıdır.
- Yalnız kromozom 22 pilotudur.

## 9. Yeniden çalıştırma

```text
python scripts/build_final_dataset.py
python scripts/run_modeling.py
```
