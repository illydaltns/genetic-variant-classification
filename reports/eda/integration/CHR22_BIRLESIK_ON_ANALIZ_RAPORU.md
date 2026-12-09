# Aşama 05 · Birleşik kromozom 22 ön analizi

Analiz, GRCh38 kromozom 22 entegrasyonundaki 4.463 benzersiz missense adayını kapsıyor. Benign ve likely benign grubu 3.443 aday (%77,15), pathogenic ve likely pathogenic grubu 1.020 aday (%22,85) içeriyor. Betik varyant anahtarlarının benzersizliğini, ikili etiketleri ve gnomAD durumuyla kullanılabilir AF alanının uyumunu denetledi. [Entegrasyon raporu](CHR22_ENTEGRASYON_RAPORU.md) · [Ölçüm özeti](../../manifests/chr22_combined_eda.json)

## gnomAD kapsaması ve frekanslar

| gnomAD durumu | Benign | Patojenik |
| --- | ---: | ---: |
| PASS ve kullanılabilir AF | 3.073 (%89,25) | 425 (%41,67) |
| Anahtar bulundu, kaynak kaydı filtreli | 131 (%3,80) | 54 (%5,29) |
| Anahtar bulunamadı | 239 (%6,94) | 541 (%53,04) |
| PASS, kullanılabilir AF eksik | 0 | 0 |
| Sınıf toplamı | 3.443 | 1.020 |

Frekans kapsamı benign grupta 47,58 yüzde puan daha yüksektir. AF’nin bulunma koşuluna göre örnek seçimi, sınıf bileşimini değiştirir. Tüm kohortta patojenik adayların payı %22,85 iken kullanılabilir AF bulunan 3.498 adayda bu pay %12,15’tir. Her iki kapsam ileride ayrı deneylerde karşılaştırılabilir.

| Gözlenen AF aralığı | Benign | Patojenik |
| --- | ---: | ---: |
| AF = 0 | 0 | 0 |
| 0 < AF < 10⁻⁴ | 1.833 | 411 |
| 10⁻⁴ ≤ AF < 10⁻³ | 615 | 14 |
| 10⁻³ ≤ AF < 10⁻² | 397 | 0 |
| AF ≥ 10⁻² | 228 | 0 |
| Kullanılabilir AF toplamı | 3.073 | 425 |

Gözlenen AF medyanı benign adaylarda 4,38 × 10⁻⁵, patojenik adaylarda 2,78 × 10⁻⁶’dır. Bu özetler yalnızca PASS ve kullanılabilir AF bulunan satırları kapsar. Genotip kapsaması, çağrı filtreleri ve popülasyon örneklemi AF’nin gözlenmesini etkileyebilir.

![Sınıf bazında gnomAD kapsamı, gözlenen AF dağılımı ve varyant–gen çiftleri](../../figures/integration/chr22_combined_overview.png)

## Klinik inceleme düzeyine göre duyarlılık

| En düşük inceleme düzeyi | Benign aday | Benign AF kapsamı | Patojenik aday | Patojenik AF kapsamı |
| --- | ---: | ---: | ---: | ---: |
| Yıldız eşiği yok | 3.443 | %89,25 | 1.020 | %41,67 |
| En az 1 yıldız | 3.326 | %89,36 | 853 | %43,38 |
| En az 2 yıldız | 1.041 | %97,60 | 340 | %65,59 |

İki yıldız eşiğinde kohort 1.381 adaya düşüyor ve frekans kapsamı her iki sınıfta yükseliyor. Yıldız eşikleri, etiket güveni ve örnek büyüklüğü açısından uygulanabilir deney senaryolarıdır.

## Gen ve transkript temsili

Varyant–gen sayımları için gen sembolleri büyük harfe çevrildi, boş işaretler çıkarıldı ve aynı varyant–gen çifti kaynak içinde bir kez sayıldı. Çok genli adaylar birden fazla genin sayımına katılabilir.

| Kaynak | Benign grupta gen | Patojenik grupta gen | İki etiketi de içeren gen | Yalnız benign | Yalnız patojenik |
| --- | ---: | ---: | ---: | ---: | ---: |
| ClinVar | 346 | 103 | 93 | 253 | 10 |
| dbNSFP | 351 | 100 | 91 | 260 | 9 |

dbNSFP gen listesinde 46, ClinVar listesinde 14 aday birden fazla gene bağlıdır. 25 adayda iki kaynağın gen sembolü listeleri arasında ortak sembol bulunmadı. dbNSFP’de ARSA için 186 varyant–gen çiftinin 177’si patojenik, EP300 için 271 çiftin 224’ü benign etiket taşıyor. Sınıf yoğunlaşması ve çok genli adaylar, gen bazlı ayrımın tasarımında dikkate alınmalıdır.

Benign grupta 2.219, patojenik grupta 830 aday birden fazla missense transkriptine sahipti. Seçilen transkript sırasıyla 3.148 ve 992 adayda VEP Canonical işareti taşıyordu.

## Eksik özellikler ve korelasyon

| Alan | Eksik benign | Eksik patojenik | Toplam eksik |
| --- | ---: | ---: | ---: |
| PASS gnomAD AF | 370 | 595 | 965 (%21,62) |
| GERP++ RS | 5 | 0 | 5 |
| phyloP 100 yönlü omurgalı | 0 | 0 | 0 |
| phastCons 100 yönlü omurgalı | 0 | 0 | 0 |
| SiPhy 29 yönlü log-odds | 9 | 0 | 9 |

| Korunmuşluk skoru | Benign medyan (Q1–Q3) | Patojenik medyan (Q1–Q3) |
| --- | ---: | ---: |
| GERP++ RS | 1,29 (−2,49–4,14) | 4,85 (4,09–5,40) |
| phyloP 100 yönlü omurgalı | 0,67 (−0,19–2,93) | 7,01 (4,31–8,00) |
| phastCons 100 yönlü omurgalı | 0,47 (0,00–1,00) | 1,00 (1,00–1,00) |
| SiPhy 29 yönlü log-odds | 8,46 (5,26–12,46) | 15,07 (12,47–17,11) |

Çeyreklikler her sınıfta geçerli sayısal değerler üzerinden hesaplandı ve iki ondalığa yuvarlandı.

Dört korunmuşluk skoru ve gözlenen gnomAD AF için Pearson ve Spearman korelasyonları hesaplandı. Her çift kendi ortak gözlemlerini kullandı. Spearman sıralamasında eşit değerlere ortalama sıra verildi. Ölçüm özeti çift başına örnek sayısını, tüm kohort ve iki sınıf için ayrı matrisi içerir.

En yüksek Spearman korelasyonu phyloP ve phastCons arasında görüldü (ρ = 0,88, n = 4.463). Bu çiftin korelasyonu benign grupta 0,87, patojenik grupta 0,56 idi. GERP++ RS ile phyloP arasında ρ = 0,85 gözlendi (n = 4.458). Bu ilişkiler korunmuşluk alanlarının katkısını birlikte ve ayrı ayrı sınamak için gerekçe sağlar. Özellik seçimi, eksik değer yönetimi ve eğitim/test ayrımı bir sonraki aşamada tasarlanacaktır.

![Dört korunmuşluk skoru ve gözlenen AF için Spearman korelasyon matrisi](../../figures/integration/chr22_combined_spearman.png)

## Yeniden çalıştırma

Entegrasyon Parquet dosyasını ürettikten sonra proje kökünden `python scripts/chr22_combined_eda.py` çalıştırın. Ölçüm kaydı giriş Parquet dosyasının SHA-256 değerini içerir. [Girdi ve eşleştirme kuralları](../../../docs/CHR22_INTEGRATION.md)
