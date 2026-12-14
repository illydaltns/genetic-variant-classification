# Nihai model değerlendirme raporu · Kromozom 22

## Yöntem özeti

- **Ne yapıldı:** Hiperparametre ayarı sonunda eğitim bölümündeki gen gruplu 5 katlı çapraz doğrulamada PR-AUC değeri en yüksek olan ayarlı model (XGBoost) nihai model olarak seçildi ve gen bazlı 70/15/15 bölmenin test bölümünde ayrıntılı olarak incelendi: kalibrasyon, eşik analizi, karışıklık matrisi, hata analizi, gen bazlı başarı ve özellik katkıları (SHAP). Son bölümde araştırma sorularına kısa yanıtlar verildi. Bu sonuçlar kromozom 22 pilotuna aittir; tasarım aşaması için yön gösterici bir simülasyon niteliğindedir ve kesin başarı iddiası taşımaz.
- **Neden yapıldı:** Tek bir başarı ölçütünün ötesinde modelin olasılıklarının güvenilirliğinin, hangi varyantlarda yanıldığının ve kararlarını hangi özelliklere dayandırdığının görülmesi için.
- **Ne bulundu:** Test PR-AUC 0,961 [0,936–0,983], MCC 0,872 [0,823–0,917]. Ham olasılıkların Brier skoru 0,033, izotonik kalibrasyondan sonra 0,037. Katkıların %51,8'i hazır skorlardan, %28,7'i gnomAD özelliklerinden geldi.
- **Alınan kararlar:** Ham olasılıklar kullanılacak; kalibrasyon eşlemesi uygulanmayacak (ek iyileşme sağlamadı). Nihai model test sonucuna göre değil, eğitim içi gen gruplu çapraz doğrulama sonucuna göre seçildi; 627 varyantlık doğrulama bölümü model sıralaması için kararsız bulunduğundan (hiperparametre ayarı raporu, Bölüm 4.5) daha büyük olan eğitim bölümündeki çapraz doğrulama tercih edildi. Kalibrasyon eşlemeleri yalnız doğrulama tahminleriyle uyarlandı. Eşik doğrulamada MCC en yüksek olacak biçimde seçildi.

## 1. Nihai model

- Model: XGBoost; parametreler: learning_rate=0,0960, subsample=0,5893, colsample_bytree=0,4285, reg_lambda=2,4777, reg_alpha=0,2612, balance=True, n_estimators=123, max_depth=2, min_child_weight=3,6832, gamma=0,0780.
- Doğrulama PR-AUC (tüm modeller): Lojistik regresyon 0,921; Random Forest 0,907; LightGBM 0,898; XGBoost 0,910.
- Gen gruplu 5 katlı CV PR-AUC (ayarlı, eğitim bölümü): Lojistik regresyon 0,932; Random Forest 0,944; LightGBM 0,939; XGBoost 0,947.
- Özellik seti: G1–G3 + G5 + düşük/orta riskli hazır skorlar (`configs/feature_groups_v2.json`).
- Test: 627 varyant (128 patojenik). Eşik 0,608.

| Ölçüt | Değer |
|---|---:|
| PR-AUC | 0,961 |
| ROC-AUC | 0,989 |
| MCC | 0,872 |
| F1 | 0,898 |
| Kesinlik | 0,869 |
| Duyarlılık | 0,930 |
| Özgüllük | 0,964 |
| Brier (ham) | 0,033 |

**Karışıklık matrisi** (satır: gerçek, sütun: tahmin)

| | Tahmin benign | Tahmin patojenik |
|---|---:|---:|
| Gerçek benign | 481 | 18 |
| Gerçek patojenik | 9 | 119 |

Beş farklı gen bazlı bölmede aynı parametrelerle PR-AUC 0,953 ± 0,006, MCC 0,872 ± 0,007.

## 2. Kalibrasyon

Kalibrasyon, tahmin edilen olasılıkların gözlenen patojenik oranlarıyla uyumunu gösterir. Eşlemeler doğrulama tahminleriyle uyarlanıp teste uygulandı. ECE: beklenen kalibrasyon hatası (10 eşit sayılı aralık).

| Yöntem | Brier | ECE | Ortalama tahmin | Patojenik payı | PR-AUC |
|---|---:|---:|---:|---:|---:|
| ham | 0,033 | 0,027 | 0,231 | 0,204 | 0,961 |
| izotonik | 0,037 | 0,037 | 0,170 | 0,204 | 0,942 |
| Platt | 0,033 | 0,034 | 0,174 | 0,204 | 0,961 |

![Kalibrasyon](../../figures/modeling/08_calibration.png)

*Ham ve kalibre edilmiş olasılıkların güvenilirlik eğrileri.*

## 3. Eşik analizi

Eşikler doğrulama bölümünde belirlendi ve teste uygulandı.

| Kural | Eşik | Kesinlik | Duyarlılık | MCC | F1 | YP | YN |
|---|---:|---:|---:|---:|---:|---:|---:|
| Doğrulamada MCC en yüksek | 0,608 | 0,869 | 0,930 | 0,872 | 0,898 | 18 | 9 |
| 0,5 | 0,500 | 0,852 | 0,945 | 0,870 | 0,896 | 21 | 7 |
| Doğrulamada duyarlılık ≥ 0,95 | 0,682 | 0,895 | 0,930 | 0,889 | 0,912 | 14 | 9 |
| Doğrulamada kesinlik ≥ 0,95 | 0,982 | 0,982 | 0,422 | 0,598 | 0,590 | 1 | 74 |

YP: yanlış pozitif, YN: yanlış negatif. Klinik ön değerlendirmede patojenik varyantı kaçırmamak öncelikliyse yüksek duyarlılık eşiği, gereksiz incelemeyi azaltmak öncelikliyse yüksek kesinlik eşiği seçilebilir.

![Eşik eğrileri](../../figures/modeling/09_threshold_curves.png)

*Eşiğe göre kesinlik, duyarlılık, MCC ve F1.*

## 4. Hata analizi

| Sonuç | n | gnomAD AF eksik | AF medyanı | Ortalama yıldız | phyloP medyanı | CADD medyanı | Skor medyanı |
|---|---:|---:|---:|---:|---:|---:|---:|
| TP | 119 | %37,8 | 3.42e-06 | 1,39 | 7,39 | 28,2 | 0,979 |
| TN | 481 | %5,6 | 6.70e-05 | 1,35 | 0,34 | 7,6 | 0,006 |
| FP | 18 | %33,3 | 2.02e-05 | 1,22 | 5,75 | 25,9 | 0,828 |
| FN | 9 | %11,1 | 2.09e-06 | 1,67 | 2,17 | 23,0 | 0,263 |

gnomAD'de bulunmama (frekansın eksik olması) oranı yanlış pozitiflerde %33,3, doğru negatiflerde %5,6; yanlış negatiflerde %11,1, doğru pozitiflerde %37,8. Yani yanlış pozitifler gnomAD'de görülmeyen benign varyantlarda, yanlış negatifler ise gnomAD'de görülen patojenik varyantlarda yoğunlaşır: model frekans eksikliğini patojenite sinyali olarak kullanır ve bu sinyalin tersine döndüğü varyantlarda yanılır. Yanlış pozitiflerin korunmuşluk (phyloP medyanı 5,75) ve CADD (medyan 25,9) değerleri doğru pozitiflere yakındır; yanlış negatiflerde ise phyloP medyanı 2,17 ile doğru pozitiflerden (7,39) belirgin düşüktür. Hataların önemli bir kısmı birkaç gende toplanmıştır (aşağıdaki tablo); örneğin 18 yanlış pozitifin 12 tanesi tek bir gende (SHANK3) görülür.

| Gen | n | Patojenik | Hata | YP | YN |
|---|---:|---:|---:|---:|---:|
| SHANK3 | 74 | 15 | 12 | 12 | 0 |
| PLA2G6 | 71 | 63 | 5 | 0 | 5 |
| CACNA1I | 28 | 2 | 3 | 3 | 0 |
| TIMP3 | 16 | 12 | 2 | 0 | 2 |
| TUBGCP6 | 106 | 5 | 1 | 0 | 1 |
| SUN2 | 34 | 0 | 1 | 1 | 0 |
| CYB5R3 | 18 | 12 | 1 | 0 | 1 |
| TOM1 | 5 | 1 | 1 | 1 | 0 |
| CACNG2 | 1 | 0 | 1 | 1 | 0 |
| HPS4 | 24 | 2 | 0 | 0 | 0 |

## 5. Gen bazlı başarı

Test bölümünde iki sınıfı da içeren ve en az 5 varyantı olan 11 gen için gen içi başarı hesaplandı. Gen içi ROC-AUC medyanı 1,000 (en düşük 0,949, TUBGCP6); gen içi MCC 0,595–1,000 aralığındadır. Sıralama gen içinde de büyük ölçüde doğrudur, ancak tek eşik her gende aynı derecede iyi çalışmaz (MCC farkları). Çoğu gende patojenik varyant sayısı 1–2 olduğundan gen içi değerler çok belirsizdir ve genelleme için güçlü kanıt sayılmaz; tüm genom ölçeklemesinde yeniden değerlendirilmelidir.

| Gen | n | Patojenik | ROC-AUC | PR-AUC | MCC |
|---|---:|---:|---:|---:|---:|
| TUBGCP6 | 106 | 5 | 0,949 | 0,832 | 0,890 |
| SHANK3 | 74 | 15 | 0,971 | 0,901 | 0,665 |
| PLA2G6 | 71 | 63 | 1,000 | 1,000 | 0,753 |
| CACNA1I | 28 | 2 | 1,000 | 1,000 | 0,595 |
| HPS4 | 24 | 2 | 1,000 | 1,000 | 1,000 |
| MOV10L1 | 19 | 1 | 1,000 | 1,000 | 1,000 |
| CYB5R3 | 18 | 12 | 1,000 | 1,000 | 0,886 |
| FBXO7 | 17 | 1 | 1,000 | 1,000 | 1,000 |
| TIMP3 | 16 | 12 | 1,000 | 1,000 | 0,745 |
| RBFOX2 | 14 | 2 | 1,000 | 1,000 | 1,000 |
| TOM1 | 5 | 1 | 1,000 | 1,000 | 0,612 |

![Gen bazlı başarı](../../figures/modeling/10_gene_performance.png)

*Gen içi ROC-AUC dağılımı ve en çok hata yapılan genler.*

## 6. Özellik katkıları (SHAP)

Katkılar TreeSHAP ile hesaplandı. Değerler log-odds ölçeğindedir.

- En etkili 8 özellik: `CADD_phred` (0,835), `CADD_raw` (0,765), `PROVEAN_score` (0,457), `Eigen-raw_coding_rankscore` (0,404), `HUVEC_fitCons_score` (0,394), `LIST-S2_score` (0,387), `SIFT4G_score` (0,331), `gnomad_fafmax_faf95_max` (0,310).
- Grup payları: G1 %5,6, G2 %2,6, G3 %11,4, G4 %51,8, G5 %28,7; eksiklik göstergeleri %7,2.

![SHAP](../../figures/modeling/11_final_shap.png)

*Ortalama mutlak katkılar ve grup toplamları.*

### 6.1. Örnek varyant açıklamaları

- **Doğru pozitif (en yüksek skor):** `22:38116176:G:T` (PLA2G6), skor 0,999. En büyük katkılar: MutationAssessor_score (+0,76), PROVEAN_score (+0,71), CADD_phred (+0,55), CADD_raw (+0,52), HUVEC_fitCons_score (+0,44), SIFT4G_score (+0,38).
- **Doğru negatif (en düşük skor):** `22:38607409:C:T` (FAM227A), skor 0,000. En büyük katkılar: CADD_raw (-1,07), CADD_phred (-1,04), gnomad_fafmax_faf95_max (-0,60), Eigen-raw_coding_rankscore (-0,55), gnomad_af_grpmax (-0,46), LIST-S2_score (-0,43).
- **Yanlış pozitif (en yüksek skor):** `22:39659073:G:A` (CACNA1I), skor 0,989. En büyük katkılar: HUVEC_fitCons_score (+0,62), CADD_phred (+0,56), CADD_raw (+0,51), PROVEAN_score (+0,47), LIST-S2_score (+0,40), Eigen-raw_coding_rankscore (+0,33).
- **Yanlış negatif (en düşük skor):** `22:50221391:C:T` (TUBGCP6), skor 0,012. En büyük katkılar: CADD_phred (-1,17), CADD_raw (-1,08), PROVEAN_score (-0,64), Eigen-raw_coding_rankscore (-0,60), LIST-S2_score (-0,54), SIFT4G_score (-0,48).

Pozitif katkı patojenik yönüne, negatif katkı benign yönüne iter.

## 7. Araştırma sorularına kısa yanıtlar

Genel ön analiz raporunda üç araştırma sorusu (AS1–AS3) tanımlıdır; dördüncü bir soru tanımlı olmadığından son satır nihai modelin kullanılabilirliğine ilişkin ek bir değerlendirmedir.

| Soru | Kısa yanıt | Dayanak |
|---|---|---|
| AS1 · Özellik gruplarının katkısı | Hazır skorlar (düşük/orta risk) ve gnomAD en büyük katkıyı sağlar; korunmuşluk, amino asit ve bağlam tek başına daha düşük başarı verir ve tam setten çıkarıldığında etkisi küçüktür. Klinik etiketle eğitilmiş araçlar olmadan da yüksek başarı korunur. | Ayarlı XGBoost: temel 0,780, temel+G5 0,901, temel+G4 0,867, ana set 0,961; çıkarma farkları G4 -0,060, G5 -0,094, G1 -0,011. |
| AS2 · Genellenebilirlik | Rastgele bölme gen bazlı bölmeden iyimserdir; artırmalı ağaç modellerinde fark küçüktür; modeller görülmemiş genlere büyük ölçüde genellenir, ancak tek eşiğin başarısı genden gene değişir. | PR-AUC rastgele 0,973 / gen bazlı 0,961; 5 tekrarlı gen bazlı bölme PR-AUC 0,953 ± 0,006; gen içi MCC 0,595–1,000. |
| AS3 · Nadir varyantlar ve açıklanabilirlik | ClinVar'a 2020 sonrası eklenen (araçların görmediği) varyantlarda başarı korunur. SHAP katkıları hazır skorlar ve gnomAD üzerinde yoğunlaşır; gnomAD çıkarıldığında frekans bilgisi kaybolur ve başarı düşer. | 2020 sonrası alt küme PR-AUC 0,956 (n=440); SHAP grup payları G4 %51,8, G5 %28,7. |
| Ek · Nihai model kullanılabilir mi? | Sıralama başarısı yüksek ve kararlıdır; ham olasılıklar zaten iyi kalibredir ve küçük doğrulama kümesiyle yapılan ek kalibrasyon iyileşme sağlamamıştır. Model yalnız araştırma amaçlı bir ön sıralama aracıdır; klinik karar için kullanılamaz. | 5 tekrar PR-AUC 0,953 ± 0,006; Brier 0,033 → 0,037 (izotonik). |

## 8. Sınırlılıklar

- Test kümesi küçüktür (627 varyant); gen içi ve hata analizleri az sayıda varyanta dayanır.
- Kalibrasyon eşlemeleri küçük doğrulama kümesiyle uyarlandı; izotonik eşleme bu boyutta basamaklı ve aşırı uyuma açıktır.
- SHAP katkıları ilişkisel değil, modelin kullandığı sinyali gösterir; birbiriyle ilişkili özelliklerde katkı paylaşılır.
- Yalnız kromozom 22 pilotudur.

## 9. Yeniden çalıştırma

```text
python -X utf8 -m src.modeling.final_eval
```
