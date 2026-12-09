# Aşama 01.1 · ClinVar doğrulama raporu

9.356.507 ham ClinVar satırından 1.544.531 benzersiz GRCh38 aday SNV elde edildiği doğrulandı. 22. kromozom pilotu 33.080 aday içeriyor. Kontroller, mevcut DuckDB önbelleği ve Parquet dosyaları salt okunur açılarak yapıldı. Tam keşifsel analiz yeniden çalıştırılmadı.

## Python ve Jupyter

Önceki .venv, erişilemeyen Microsoft Store Python 3.12.10 tabanına bağlıydı. Mevcut ortam, Python 3.12.14 ile yerinde yükseltildi. Eski yapılandırma, iki Python başlatıcısı ve çekirdek tanımı logs/asama_01_1_venv_backup altında yedeklendi. Kurulu paketler korundu. Ortamın kendi python.exe dosyasıyla izole kipte paket içe aktarmaları ve pip check başarılı oldu. Çekirdek yolu proje Python’una çevrildi. Üç birim testi ve Notebook’un 10 kod hücresi geçti. Yeniden çalıştırılan Notebook denetim kopyası logs altında kaydedildi.

Ortam onarıldı ve taban olarak yerel Codex Python 3.12.14 kurulumuna bağlı. Sürümler pandas 3.1.2, numpy 2.5.5, matplotlib 3.11.2, seaborn 0.13.2, pyarrow 26.0.1, duckdb 2.0.1, psutil 7.2.2, jupyter 1.1.1 ve ipykernel 7.4.0.

## Klinik etiket nedeniyle elenen kayıtlar

| Aşama 01 kuralı | Kayıt |
|---|---:|
| Tam Uncertain significance eşleşmesi | 2.325.189 |
| Çelişkili sınıflandırma ve birleşik biçimleri | 176.720 |
| Etiket yok / belirtilmemiş | 240.198 |
| Diğer klinik etiket | 5.313 |
| **Toplam** | **2.747.420** |

4.291.951 geçerli GRCh38 SNV satırı eksi 1.544.531 ikili etikete uygun satır, 2.747.420 eder. Çelişki grubunda 176.674 satır yalın Conflicting classifications of pathogenicity, diğer 46 satır bu sınıflandırmanın birleşik biçimleridir.

Tam Uncertain significance ve çelişki kategorileri ayrıldığında 245.511 satır kalır. Bunun 235.269’u tire, 4.929’u not provided gösterimidir. Kalan 5.313 satırın özgün etiketleri 84 farklı biçime ayrılır.

- 1.689 drug response, 1.472 other, 289 association ve 280 risk factor.
- 447 no classification for the single variant ve 108 no classifications from unflagged records.
- 369 VUS alt türü veya VUS içeren birleşik etiket. Bu satırlar, Aşama 01’de VUS sayımının yalnızca tam Uncertain significance eşleşmesini kapsaması nedeniyle “Diğer klinik etiket” grubundaydı. Birleşik etiketler ve alt türler dahil VUS bağlantılı kayıt sayısı 2.325.558, bu geniş yorum altında VUS bağlantılı veya çelişkili olmayan kalan sayı 245.142’dir.
- Diğer 659 satırda düşük penetranslı patojenite, risk alelleri, Affects, protective ve bunların birleşimleri gibi biçimler bulunur.

Bu ayrıştırma önceki ikili etiket kuralını veya aday sayısını değiştirmez. 96 özgün etiket biçiminin eksiksiz dökümü [etiket CSV dosyasında](../../tables/clinvar/asama_01_1_label_exclusions.csv). [NCBI ClinVar sınıflandırma tanımları](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/)

## Alel alanlarının eksikliği

NCBI, ReferenceAllele ve AlternateAllele sütunlarını Start ve Stop alanlarıyla birlikte sağa kaydırılmış temsil, PositionVCF ve ilgili iki alel sütununu sola kaydırılmış VCF temsili olarak tanımlar. Bu arşivde ham ReferenceAllele sütununun 9.356.385 satırı na ve 70 satırı tire. Böylece 9.356.455 satır (%99,99944) eksik, 52 satır dolu. Yüksek oran, sağa kaydırılmış alel alanının bu arşivde neredeyse tümüyle yer tutucu içermesinden kaynaklanıyor. NCBI TSV tanımı, alanın neden doldurulmadığını veya kaldırılma durumunu açıklamıyor. VCF alanları aday anahtarının kullanılan kaynağıdır. [NCBI resmi TSV sütun tanımları](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/README)

| Kapsam | Payda | ReferenceAlleleVCF eksik | AlternateAlleleVCF eksik | Alan başına oran |
|---|---:|---:|---:|---:|
| Ham ClinVar | 9.356.507 | 108.737 | 108.737 | %1,16215 |
| GRCh38 | 4.644.575 | 20.694 | 20.694 | %0,44555 |
| GRCh38 SNV | 4.292.597 | 7 | 7 | %0,000163 |

[Üç kapsamda dört alel alanı ve yer tutucular](../../tables/clinvar/asama_01_1_allele_missing.csv)

## 22. kromozomda inceleme eşiği

| İnceleme koşulu | Benign | Patojenik | Toplam | Patojenik payı |
|---|---:|---:|---:|---:|
| Eşiksiz | 29.452 | 3.628 | 33.080 | %10,97 |
| En az 1 yıldız | 28.774 | 3.327 | 32.101 | %10,36 |
| En az 2 yıldız | 8.026 | 1.230 | 9.256 | %13,29 |
| En az 3 yıldız | 8 | 27 | 35 | %77,14 |
| En az 4 yıldız | 0 | 0 | 0 | — |

En az iki yıldızda eşiksiz adayların %27,98’i kalır. Üç yıldız koşulunda payda 35’e düştüğü için sınıf oranı küçük bir alt kümeyi özetler. Nihai eşik seçimi açık bırakıldı. [Pilot eşik CSV dosyası](../../tables/clinvar/asama_01_1_chr22_thresholds.csv) · [NCBI inceleme durumları](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/)

## Gen bazında sınıf temsili

Adayların 18.644 gen sembolü arasında 12.901 yalnız benign, 197 yalnız patojenik, 5.546 iki sınıfta temsil ediliyor. Tek sınıfta görülen 13.098 sembol toplamın %70,25’i. Bunların 2.650’si tek adayla temsil ediliyor. Yalnız benign grupta 3.048 genin en az 10 adayı var. Yalnız patojenik grupta bu düzeye ulaşan gen yok.

Sayımlar benzersiz varyant–gen çiftine dayanır. Çok genli bir aday birden fazla sembole katkı verebilir. Tek sınıflı genler olası gen bazlı sınıf yanlılığını gösterir. Veri sızıntısının gerçekleştiğine dair doğrudan kanıt yoktur. Böyle bir değerlendirme için ileride kullanılan ayrımların ve özelliklerin denetlenmesi gerekir. Bu çalışmada eğitim-test ayrımı yapılmadı. [Gen temsil CSV dosyası](../../tables/clinvar/asama_01_1_gene_representation.csv)

## Çıktıların bütünlüğü ve tutarlılığı

- İndirilenler’deki ClinVar arşivi ile projedeki ham ClinVar kopyasının SHA-256 değerleri önceki kaynak bildirimiyle ve doğrulama öncesi ile sonrası arasında eşleşti. Her ikisinin özeti 7d914c8f4bb038110e3a3f79ae6771459a0c4df5b457f72a484fd16cc0cbf647. Ham kopya salt okunur durumda.
- Önceki 34 CSV tablosu ve 28 grafik dosyası teslim kopyalarıyla SHA-256 düzeyinde eşleşti. 14 PNG’nin açılabilirliği ve 300 DPI bilgisi, 14 SVG’nin dosya yapısı denetlendi. Grafiklerin başlıkları, eksenleri ve açıklamaları görsel olarak incelendi. Yoğun kromozom grafikleri tam boyutta okunabilir. Akış grafiğindeki kısa çubukların kesin sayıları CSV’de görülebilir. Grafikler yeniden üretilmedi.
- Filtre akışı ve kategori tablolarının kapsam toplamları uzlaştırıldı. Sınıf dengesi, kromozom bazlı aday sayıları, genel inceleme eşikleri ve gen sayımları Parquet üzerinden bağımsız olarak hesaplanıp mevcut CSV değerleriyle karşılaştırıldı.
- İki Parquet’in SHA-256 değerleri doğrulama boyunca korundu. Satır sayısı, benzersiz VCF anahtarı, germline etiket, inceleme düzeyi ve GRCh38 SNV kapsamı geçti. Pilot Parquet, genel Parquet’in kromozom 22 alt kümesiyle tüm sütunlarda ve her iki yönde eşleşti.

[Makinece okunabilir denetim kaydı ve Parquet hash değerleri](../../manifests/asama_01_1_checks.json)

## Analiz kapsamı

Aday dosyaları keşifsel analiz ürünüdür. Eğitim veri seti statüsü için referans alel doğrulaması ve transkript düzeyinde missense doğrulaması hâlâ bekliyor. Çalışma Aşama 01.1’de sonlandırıldı.

