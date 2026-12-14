# Model kartı · Missense varyant patojenite sınıflandırıcısı (kromozom 22 pilotu)

Bu belge Mitchell ve ark. "Model Cards for Model Reporting" şablonunu [1] izler. Sonuçlar kromozom 22 pilotuna aittir; tasarım aşaması için yön gösterici niteliktedir.

## 1. Model ayrıntıları

| Alan | Bilgi |
|---|---|
| Geliştiren | Bitirme projesi ekibi |
| Sürüm ve tarih | Pilot v1, Aralık 2026 (`zeynep/modelleme-pilot` dalı) |
| Model türü | XGBoost ikili sınıflandırıcı (gradyan artırmalı karar ağaçları) |
| Parametreler | Optuna ile ayarlandı (`reports/manifests/tuned_best_params.json`): learning_rate 0,096, max_depth 2, 123 ağaç, subsample 0,59, colsample_bytree 0,43, reg_lambda 2,48, reg_alpha 0,26, gamma 0,078, min_child_weight 3,68, sınıf ağırlığı dengeli |
| Ön işleme | Eğitim bölümüne uyarlanan medyan doldurma + eksiklik göstergeleri; amino asitler için tek-sıcak kodlama |
| Karar eşiği | 0,608 (doğrulama bölümünde MCC en yüksek) |
| Kod | `src/modeling/` (tuning.py, final_eval.py, methods.py, nested_cv.py) |
| Lisans | Proje deposunun lisansı |

## 2. Amaçlanan kullanım

- **Birincil kullanım:** Araştırma amaçlı, missense varyantların patojenite olasılığına göre önceliklendirilmesi; yöntem karşılaştırmaları ve eğitim amaçlı çalışma.
- **Kullanıcılar:** Proje ekibi, danışman ve hesaplamalı genomik alanında çalışan araştırmacılar.
- **Kapsam dışı kullanım:** Klinik tanı, hasta yönetimi ya da genetik danışmanlık kararları; ACMG/AMP sınıflamasında tek başına kanıt olarak kullanılması; missense olmayan varyantlar (stop-gain, splice, indel); kromozom 22 dışındaki genlere doğrulanmadan uygulanması.

## 3. Etkileyen etkenler

- **Gen:** Başarı genden gene değişir; hatalar birkaç gende toplanır (testte 18 yanlış pozitifin 12'si SHANK3 geninde).
- **Popülasyon frekansı:** gnomAD'de bulunmayan benign varyantlar yanlış pozitife, gnomAD'de görülen patojenik varyantlar yanlış negatife daha yatkındır.
- **Etiket güveni:** Kohort en az 1 inceleme yıldızlı ClinVar kayıtlarından oluşur; 2+ yıldız alt kümesinde ayrıca değerlendirme planlanmıştır.
- **Popülasyon temsili:** ClinVar ve gnomAD'de Avrupa kökenli bireyler fazla temsil edilir; diğer popülasyonlarda frekans özellikleri daha az bilgi taşıyabilir.

## 4. Ölçütler

- **Ana ölçütler:** PR-AUC (sınıf dengesizliğine duyarlı) ve MCC (eşikli karar kalitesi).
- **Destekleyici ölçütler:** ROC-AUC, F1, kesinlik, duyarlılık, özgüllük, Brier skoru, beklenen kalibrasyon hatası.
- **Belirsizlik:** 1.000 örneklemeli bootstrap %95 güven aralıkları; eşli bootstrap ve DeLong testleri; 5 tekrarlı bölme ve iç içe çapraz doğrulama.

## 5. Değerlendirme verisi

- Gen bazlı 70/15/15 bölmenin test bölümü: 627 varyant (128 patojenik). Test genleri eğitimde hiç bulunmaz.
- ClinVar'a 2020-06-09 sonrasında eklenen test varyantları (440 varyant) ayrıca değerlendirildi (hazır skorların eğitim verisiyle örtüşme denetimi).
- İç içe gen gruplu 5 katlı çapraz doğrulama (tüm 4.179 varyant).

## 6. Eğitim verisi

Kromozom 22 missense kohortunun gen bazlı eğitim bölümü: 2.925 varyant (597 patojenik). Ayrıntılar `docs/VERI_SETI_BELGESI.md` dosyasındadır. Özellik seti: G1–G3 + G5 + sızıntı riski düşük/orta hazır skorlar (`configs/feature_groups_v2.json`); ClinVar/HGMD ile eğitilmiş yüksek riskli araçlar (REVEL, ClinPred, MetaLR vb.) ve belirsiz riskli BayesDel noAF ile MutationTaster dışarıda bırakıldı.

## 7. Nicel sonuçlar

| Değerlendirme | PR-AUC | MCC | ROC-AUC |
|---|---|---|---:|
| Gen bazlı test (bir kez) | 0,961 [0,936–0,983] | 0,872 [0,823–0,917] | 0,989 |
| 5 tekrarlı gen bazlı bölme | 0,953 ± 0,006 | 0,872 ± 0,007 | – |
| 2020 sonrası eklenen test varyantları | 0,956 [0,910–0,987] | 0,861 [0,800–0,916] | – |
| İç içe gen gruplu CV | 0,944 ± 0,030 | 0,844 ± 0,048 | 0,985 |

- Karışıklık matrisi (test, eşik 0,608): 119 doğru pozitif, 481 doğru negatif, 18 yanlış pozitif, 9 yanlış negatif.
- Kalibrasyon: Brier 0,033, beklenen kalibrasyon hatası 0,027; ek kalibrasyon gerekmedi.
- ACMG/ClinGen PP3/BP4 eşikleri (Pejaver ve ark. [2] yerel sonsal yöntemi): `reports/eda/modeling/YONTEMSEL_IYILESTIRMELER_RAPORU.md`, Bölüm 4. Bu eşikler gösterim amaçlıdır, klinik kullanım için doğrulanmamıştır.
- Karşılaştırma: Model, sızıntı riski düşük/orta tüm tek araçlardan (CADD, PROVEAN, SIFT, PrimateAI vb.) eşli testlerde anlamlı olarak daha iyidir; LightGBM ve Random Forest ile arasındaki fark Holm düzeltmesinden sonra anlamlı değildir.
- Duyarlılık analizi: CADD/DANN/Eigen çıkarıldığında PR-AUC 0,943, MCC 0,823 (bkz. yöntemsel iyileştirmeler raporu, Bölüm 1.3).

## 8. Etik değerlendirmeler

- Model insan sağlığıyla ilgili bir alanda çalışır; yanlış negatifler patojenik bir varyantın gözden kaçmasına, yanlış pozitifler gereksiz kaygı ve incelemeye yol açabilir. Bu nedenle model yalnız araştırma amaçlıdır.
- Eğitim verisi popülasyon yanlılığı taşır; temsil edilmeyen popülasyonlarda başarı düşük olabilir.
- Veri seti kişisel veri içermez.

## 9. Uyarılar ve öneriler

- Sonuçlar tek kromozoma (350 gen) dayanır; tüm genomda yeniden değerlendirme gereklidir.
- Hazır skorların bir kısmı farklı sürüm ve verilerle eğitilmiştir; dbNSFP 4.1a (2020) güncel araçları (örneğin AlphaMissense) içermez.
- Model kararlarının çoğu CADD, PROVEAN ve gnomAD frekanslarına dayanır (SHAP); bu araçlardaki yanlılıklar modele de taşınır.
- Klinik kullanım öncesinde bağımsız ve zamansal olarak ayrık bir veride doğrulama, kalibrasyon ve uzman değerlendirmesi gerekir.

## Kaynaklar

[1] M. Mitchell, S. Wu, A. Zaldivar, et al., "Model cards for model reporting," in *Proc. Conf. Fairness, Accountability, and Transparency (FAT\* '19)*, 2019, pp. 220–229, doi: 10.1145/3287560.3287596.

[2] V. Pejaver, A. B. Byrne, B.-J. Feng, et al., "Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria," *Am. J. Hum. Genet.*, vol. 109, no. 12, pp. 2163–2177, 2022, doi: 10.1016/j.ajhg.2022.10.013.
