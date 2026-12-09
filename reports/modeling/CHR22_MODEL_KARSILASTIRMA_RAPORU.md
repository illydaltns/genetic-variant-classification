# Aşama 07 · Kromozom 22 model karşılaştırması

Random Forest, XGBoost ve LightGBM, 4.463 insan missense adayının sabit rastgele ve gen bazlı ayrımları üzerinde karşılaştırıldı. Her protokolde 3.124 aday eğitimde, 670 aday doğrulamada ve 669 aday testte kullanıldı. gnomAD AF, bağımsız indirilen **gnomAD v4.1.1 Exomes GRCh38 kromozom 22 VCF** dosyasının PASS kayıtlarından gelir. dbNSFP 4.1a bu deneylerin korunmuşluk ve amino asit anotasyonlarını sağlar. [Model verisi hazırlığı](CHR22_VERI_HAZIRLAMA_RAPORU.md) · [Sabit kaynaklar](../../configs/data_sources.json)

## Deney düzeni

Her algoritmada basit ve daha esnek iki ağaç ayarı, eğitimde ağırlıksız ve dengelenmiş sınıf ağırlığıyla denendi. Dengelenmiş seçenekte patojenik örnek ağırlığı eğitimdeki benign/patojenik sayı oranıdır. İki protokol, dört özellik kümesi ve üç algoritma için toplam 96 aday eğitimi yapıldı. Her kombinasyonda doğrulama ortalama kesinliği (AP), ayar ve ağırlık seçimini belirledi. Patojenik sınıf F1 değerini en yüksek yapan doğrulama eşiği kilitlendi. Eşit F1’de daha yüksek eşik seçildi. Testte eğitimden çıkan seçili model ve doğrulamada sabitlenen eşik kullanıldı.

AP, kesinlik–duyarlılık eğrisi boyunca duyarlılık artışlarıyla ağırlıklandırılmış ortalama kesinliktir. Tüm test kümelerinde rastgele sıralama için referans patojenik payı 153 / 669 yani 0,229’dur. Alt kümelerde kendi patojenik payları kullanılır. [Parametreler, eşikler ve karışıklık matrisleri](../manifests/chr22_model_results.json)

## Doğrulamada seçilen deneyler

| Protokol | Model | Özellikler | Doğrulama AP | Test AP | Test ROC-AUC | Test F1 |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| Rastgele tabakalı | XGBoost | Biyoloji + AF + eksiklik | 0,872 | 0,864 | 0,953 | 0,784 |
| Gen bazlı | XGBoost | Biyoloji + AF + eksiklik | 0,869 | 0,845 | 0,941 | 0,650 |

![Rastgele ve gen bazlı testlerde model ve özellik kümesi karşılaştırması](../figures/modeling/chr22_model_ap.png)

## Gözlenen frekans ve nadir adaylar

Alttaki satırlar doğrulamada seçilen deneylerin farklı test paydalarındaki sonuçlarını verir. Nadir alt küme, PASS ve gözlenen AF < 0,001 kuralına göre tanımlandı. Her satırda ilgili deneyin sabit doğrulama eşiği kullanıldı.

| Protokol | Test kapsamı | Aday | Patojenik | Patojenik payı | AP | ROC-AUC | F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rastgele tabakalı | Tüm test | 669 | 153 | 0,229 | 0,864 | 0,953 | 0,784 |
| Rastgele tabakalı | AF gözlenen | 521 | 60 | 0,115 | 0,676 | 0,942 | 0,643 |
| Rastgele tabakalı | Gözlenen AF < 0,001 | 429 | 60 | 0,140 | 0,676 | 0,928 | 0,643 |
| Gen bazlı | Tüm test | 669 | 153 | 0,229 | 0,845 | 0,941 | 0,650 |
| Gen bazlı | AF gözlenen | 536 | 81 | 0,151 | 0,791 | 0,946 | 0,449 |
| Gen bazlı | Gözlenen AF < 0,001 | 450 | 81 | 0,180 | 0,791 | 0,934 | 0,449 |

## Yorum

Gen bazlı protokolde doğrulamada seçilen algoritma XGBoost idi. Bu algoritmanın test AP değeri biyolojik özelliklerle 0,678, biyoloji + AF + eksiklikle 0,845, tek başına AF eksikliğiyle 0,376 oldu. AF kapsamının sınıfa göre değiştiği daha önce gösterilmişti. Eksiklik göstergesinin kendi başına taşıdığı sinyal, tam özellik grubunun performansı yorumlanırken dikkate alınmalıdır. [Birleşik ön analiz](../eda/integration/CHR22_BIRLESIK_ON_ANALIZ_RAPORU.md)

Gen bazlı testte seçilen modelin sabit eşikteki kesinliği 0,917, duyarlılığı 0,503’tür. AP sıralama başarısını özetler. Sabit eşikte kaç patojenik adayın yakalandığını duyarlılık gösterir. Bu kohortta biyolojik özellikler ve AF gruplarının etkisi kendi deney sonuçları üzerinden değerlendirilir.

İki protokol farklı test örneklerine sahiptir. Gen bazlı protokolde gen, transkript ve protein örtüşmesi sıfırdır. Bu sonuçlar kromozom 22 ve sabit veri sürümleri kapsamındaki pilot deneyleri tanımlar. Sonraki aşama, gen bazlı modelin özellik katkılarını eğitim arka planı ve sabit test örnekleriyle SHAP kullanarak incelemektir.

## Tüm karşılaştırmalar

### Rastgele tabakalı

| Özellikler | Model | Doğrulama AP | Test AP | Test ROC-AUC | Test F1 | Kesinlik | Duyarlılık |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Biyoloji | Random Forest | 0,763 | 0,741 | 0,916 | 0,709 | 0,599 | 0,869 |
| Biyoloji | XGBoost | 0,747 | 0,743 | 0,908 | 0,709 | 0,634 | 0,804 |
| Biyoloji | LightGBM | 0,773 | 0,765 | 0,919 | 0,695 | 0,585 | 0,856 |
| Biyoloji + AF | Random Forest | 0,858 | 0,857 | 0,950 | 0,797 | 0,797 | 0,797 |
| Biyoloji + AF | XGBoost | 0,868 | 0,861 | 0,952 | 0,801 | 0,786 | 0,817 |
| Biyoloji + AF | LightGBM | 0,871 | 0,861 | 0,957 | 0,794 | 0,772 | 0,817 |
| Biyoloji + AF + eksiklik | Random Forest | 0,867 | 0,877 | 0,955 | 0,779 | 0,800 | 0,758 |
| Biyoloji + AF + eksiklik | XGBoost | 0,872 | 0,864 | 0,953 | 0,784 | 0,811 | 0,758 |
| Biyoloji + AF + eksiklik | LightGBM | 0,870 | 0,865 | 0,958 | 0,777 | 0,883 | 0,693 |
| AF eksikliği | Random Forest | 0,469 | 0,472 | 0,751 | 0,618 | 0,628 | 0,608 |
| AF eksikliği | XGBoost | 0,469 | 0,472 | 0,751 | 0,618 | 0,628 | 0,608 |
| AF eksikliği | LightGBM | 0,469 | 0,472 | 0,751 | 0,618 | 0,628 | 0,608 |
### Gen bazlı

| Özellikler | Model | Doğrulama AP | Test AP | Test ROC-AUC | Test F1 | Kesinlik | Duyarlılık |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Biyoloji | Random Forest | 0,710 | 0,703 | 0,882 | 0,604 | 0,714 | 0,523 |
| Biyoloji | XGBoost | 0,717 | 0,678 | 0,881 | 0,584 | 0,753 | 0,477 |
| Biyoloji | LightGBM | 0,726 | 0,669 | 0,881 | 0,586 | 0,728 | 0,490 |
| Biyoloji + AF | Random Forest | 0,824 | 0,844 | 0,932 | 0,630 | 0,882 | 0,490 |
| Biyoloji + AF | XGBoost | 0,866 | 0,839 | 0,937 | 0,650 | 0,917 | 0,503 |
| Biyoloji + AF | LightGBM | 0,858 | 0,836 | 0,935 | 0,685 | 0,895 | 0,556 |
| Biyoloji + AF + eksiklik | Random Forest | 0,867 | 0,817 | 0,924 | 0,574 | 0,914 | 0,418 |
| Biyoloji + AF + eksiklik | XGBoost | 0,869 | 0,845 | 0,941 | 0,650 | 0,917 | 0,503 |
| Biyoloji + AF + eksiklik | LightGBM | 0,868 | 0,840 | 0,937 | 0,645 | 0,876 | 0,510 |
| AF eksikliği | Random Forest | 0,591 | 0,376 | 0,676 | 0,503 | 0,541 | 0,471 |
| AF eksikliği | XGBoost | 0,591 | 0,376 | 0,676 | 0,503 | 0,541 | 0,471 |
| AF eksikliği | LightGBM | 0,591 | 0,376 | 0,676 | 0,503 | 0,541 | 0,471 |

## Yeniden çalıştırma

Modelleme ortamı scikit-learn 1.9.1, XGBoost 3.4.1 ve LightGBM 4.7.0 kullandı. Proje sanal ortamı etkin durumdayken aşağıdaki komutları çalıştırın. Yerel eğitim betiği her seçili modeli `models/chr22/` dizinine kaydeder.

```text
python -m pip install -r requirements-modeling.txt
python scripts/prepare_chr22_model_data.py
python scripts/train_chr22_models.py
```
