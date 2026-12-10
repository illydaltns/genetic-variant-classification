# Aşama 06 · Kromozom 22 model verisi hazırlığı

GRCh38 kromozom 22 kohortundaki 4.463 missense adayının tamamı kullanıldı. 3.443 benign ve 1.020 patojenik aday, rastgele tabakalı ve gen bazlı iki deney protokolüne ayrıldı. Hedef oranlar eğitim, doğrulama ve test için sırasıyla %70, %15 ve %15, rastgelelik tohumu 2026’dır. [Birleşik ön analiz](../eda/integration/CHR22_BIRLESIK_ON_ANALIZ_RAPORU.md) · [Hazırlık manifesti](../manifests/chr22_model_prep.json)

## Eğitim, doğrulama ve test ayrımı

Her iki protokolde aynı sınıf sayıları elde edildi. Varyant anahtarı her protokol içinde tek satır ve tek bölüme sahiptir.

| Bölüm | Toplam | Benign | Patojenik |
| --- | ---: | ---: | ---: |
| Eğitim | 3.124 | 2.410 | 714 |
| Doğrulama | 670 | 517 | 153 |
| Test | 669 | 516 | 153 |

Gen bazlı protokolde iki kaynaktan gelen gen sembolleri ile seçilen Ensembl transkript ve protein kimlikleri kullanıldı. Kimliklerin sürüm ekleri gruplama öncesinde kaldırıldı. Birden çok anotasyona bağlanan varyantlar üzerinden oluşan geçişli bağlantılar, 343 bağlı bileşende toplandı. En büyük bileşen 271 aday içerdi. Her bileşen bütünüyle tek bölüme atandı. Atama, sınıf hedeflerine olan hatayı en az artıran bölümü seçerek ilerledi.

| Bölümler arasında ortak kimlik | Rastgele tabakalı | Gen bazlı |
| --- | ---: | ---: |
| Gen | 256 | 0 |
| Transkript | 277 | 0 |
| Protein | 277 | 0 |
| Bağlı bileşen | 244 | 0 |

Gen bazlı protokol, kohortta eğitim sırasında karşılaşılmayan anotasyonlara genelleme ölçümü için kullanılacak. Rastgele tabakalı protokol, aynı genlerin bölümler arasında paylaşılabildiği karşılaştırma deneyidir.

## Özellikler ve eksik alel frekansı

İlk biyolojik özellik kümesi dört korunmuşluk skorunu ve amino asit değişimini içerir. Referans ve alternatif amino asit, her biri 20 standart amino asit için birer gösterge ile kodlandı. Kimlikler, gen ve transkript adları, klinik inceleme yıldızı ve hedef sınıf denetim veya değerlendirme alanlarıdır. Model girdileri için manifestteki özellik listeleri kullanılır.

| Deney | Girdi | Özellik |
| --- | --- | ---: |
| `biology` | Korunmuşluk skorları ve iki amino asit | 44 |
| `biology_plus_af` | Biyolojik özellikler ve log₁₀(AF) | 45 |
| `biology_plus_af_and_missingness` | Biyolojik özellikler, log₁₀(AF) ve AF eksiklik göstergesi | 46 |
| `af_missingness_only` | AF eksiklik göstergesiyle tanısal karşılaştırma | 1 |

Gözlenen PASS frekansı `log10(max(AF, 10⁻⁸))` ile dönüştürülür. Eksik log-frekans ve korunmuşluk skorları her protokolün eğitim bölümündeki gözlenen değerlerin medyanıyla doldurulur. Aynı medyanlar doğrulama ve test bölümüne uygulanır. Ölçülen AF ve bulunma bilgisi, gözlenen frekans alt kümesindeki değerlendirme için ayrım dosyasında saklanır. Doldurulan değerlerin aynı noktada toplanması, göstergeye ek olarak eksiklik hakkında dolaylı bilgi taşıyabilir. Bu nedenle eksiklik göstergeli deney, yalnız gösterge deneyi ve gözlenen AF alt kümesi birlikte yorumlanmalıdır.

| Gen bazlı bölüm | Benign AF gözlenen | Patojenik AF gözlenen |
| --- | ---: | ---: |
| Eğitim | 2.162 / 2.410 | 316 / 714 |
| Doğrulama | 456 / 517 | 28 / 153 |
| Test | 455 / 516 | 81 / 153 |

Ayrımlar sınıf sayıları ve gen bileşenleriyle kuruldu. Gen bazlı doğrulama ve testte patojenik adayların AF kapsamı farklıdır. Model sonuçları raporlanırken her alt kümenin sınıf paydaları ve frekans kapsamı ayrıca verilmelidir.

## Yeniden çalıştırma

```text
python scripts/build_chr22_integration.py
python scripts/prepare_chr22_model_data.py
```

Betik yerel `data/splits/chr22_random.parquet` ve `data/splits/chr22_gene_grouped.parquet` ayrımlarını, model özellikleri için de `data/processed/chr22_model_random.parquet` ve `data/processed/chr22_model_gene_grouped.parquet` dosyalarını üretir. [Hazırlık manifesti](../manifests/chr22_model_prep.json) giriş ve çıktı dosyalarının SHA-256 değerlerini, eğitim medyanlarını ve bölüm sayımlarını verir.

Sıradaki aşama aday modelleri eğitmek ve ayarları doğrulama bölümünde belirlemektir. Test bölümleri son karşılaştırma için ayrılmıştır.
