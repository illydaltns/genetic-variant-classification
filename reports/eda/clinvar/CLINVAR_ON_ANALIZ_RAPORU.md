# ClinVar ön analiz raporu

## 1. Çalışmanın amacı ve kapsamı

ClinVar özet dosyasının 9.356.507 satırının tamamı işlendi. GRCh38 üzerindeki SNV adaylarının germline sınıfı, veri kalitesi, inceleme düzeyi ve dağılımı ölçüldü.

## 2. ClinVar veri kaynağının tanıtılması

ClinVar, varyant–durum (RCV) ve varyant (VCV) düzeyinde gönderilen sınıflandırmaları toplulaştırır. Varyant özeti genomik yer bilgisi olan kayıtların seçili alanlarını verir. [NCBI dosya kılavuzu](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/)

## 3. Kullanılan veri sürümü ve dosya bilgileri

Kaynak `variant_summary_2026-12.txt.gz`, kullanılan bayt-eş kopya `variant_summary.txt.gz`. Sıkıştırılmış boyut 458.604.222 bayt. Yerel kaynak değişim zamanı `2026-12-09T16:24:14.456466+03:00`. Arşiv 2026-12, NCBI yayın günü 2026-12-03. NCBI arşiv adı ve sıkıştırılmış bayt boyutu eşleşiyor. Yerel dosyanın MD5 değeri NCBI yayındaki varyant özeti MD5 değeriyle eşleşti. SHA-256 `7d914c8f4bb038110e3a3f79ae6771459a0c4df5b457f72a484fd16cc0cbf647`. Gzip sonuna kadar CRC ve uzunluk kontrolü geçti. [NCBI arşiv dizini](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/) · [Kaynak bildirimi](../../../configs/data_sources.json)

## 4. Donanım ve yazılım ortamı

Intel Core i5-1235U, 12 mantıksal işlemci, 23.69 GiB RAM. Windows-11-10.0.26200-SP0. Python 3.12.14. Önceden kurulu proje paketleri çalışan Codex Python 3.12 ile yüklendi. Paketler pandas 3.1.2, numpy 2.5.5, matplotlib 3.11.2, seaborn 0.13.2, pyarrow 26.0.1, duckdb 2.0.1, psutil 7.2.2, jupyter 1.1.1, ipykernel 7.4.0.

Aşama 01.1’de proje sanal ortamı Python 3.12.14 ile yerinde onarıldı ve önceki paket sürümleri korundu. pip check, üç birim testi ve Jupyter’ın 10 kod hücresi proje Python'uyla geçti. [Doğrulama raporu](ASAMA_01_1_DOGRULAMA_RAPORU.md)

## 5. Veri işleme yöntemi

Gzip dosyası 8 MiB bloklarla bütünlük kontrolünden geçirildi, DuckDB TSV içeriğini doğrudan okuyarak disk tablosuna yazdı. Bellek sınırı 4 GB ve iş parçacığı sayısı 2. Geçici sonuçlar gerektiğinde diske taşındı. Ham değerler VARCHAR olarak korundu ve sayısal alanlar amaç odaklı dönüştürüldü.

## 6. Genel veri seti özellikleri

9.356.507 satır, 43 sütun, 4.712.639 benzersiz pozitif AlleleID ve 4.712.639 benzersiz pozitif VariationID. AlleleID tekil aleli, VariationID ClinVar kümesini temsil eder. Kimlik sayıları satır sayısından farklı ölçülerdir. `sample.csv` (yerelde üretilir) · [missing.csv](../../tables/clinvar/missing.csv) · [NCBI kimlikleri](https://www.ncbi.nlm.nih.gov/clinvar/docs/identifiers/)

## 7. Genom referans sürümü analizi

- GRCh37 · 4.697.582 kayıt (%50,21)
- GRCh38 · 4.644.575 kayıt (%49,64)
- Eksik · 9.579 kayıt (%0,10)
- Diğer sürüm · 4.771 kayıt (%0,05)

GRCh38, ortak referans üzerinde koordinat eşleştirmesi planlandığı için seçildi. NCBI36 ve eksik Assembly kayıtları ham dağılımda görünür. [Assembly.csv](../../tables/clinvar/Assembly.csv)

![Grafik 1](../../figures/clinvar/01_assembly.png)

**Grafik 1.** Veri kapsamı · Ham ClinVar. GRCh37 ve GRCh38 satırları benzer büyüklüktedir. Satır sayıları referans sürümleri arasındaki aynı varyant temsillerini içerebilir.

## 8. Varyant türü analizi

**Ham**

- single nucleotide variant · 8.591.438 (91,82%)
- Deletion · 375.466 (4,01%)
- Duplication · 162.710 (1,74%)
- Microsatellite · 83.009 (0,89%)
- Indel · 42.600 (0,46%)

**GRCh38**

- single nucleotide variant · 4.292.597 (92,42%)
- Deletion · 179.289 (3,86%)
- Duplication · 76.813 (1,65%)
- Microsatellite · 41.486 (0,89%)
- Indel · 21.269 (0,46%)

Eksiksiz kategoriler [Type.csv](../../tables/clinvar/Type.csv). ![Grafik 2](../../figures/clinvar/02_type.png)

**Grafik 2.** Veri kapsamı · Ham ClinVar ve GRCh38, hamda en sık 15 tür. Her iki kapsamda SNV baskındır. Nadir türleri görünür kılmak için eksen logaritmiktir. Sıfırların çubuğu yoktur.

## 9. Klinik sınıflandırma analizi

GRCh38 SNV kapsamındaki en sık dört özgün etiket Uncertain significance (2.325.211), Likely benign (1.100.287), - (235.271), Conflicting classifications of pathogenicity (176.683). Üç kapsamdaki tüm kategoriler [ClinicalSignificance.csv](../../tables/clinvar/ClinicalSignificance.csv). Birleşik biçimler [clinical_label_forms.csv](../../tables/clinvar/clinical_label_forms.csv). Somatik klinik etki ve onkojenisite kendi alanlarından özetlendi ve ikili etikete katılmadı. [SomaticClinicalImpact.csv](../../tables/clinvar/SomaticClinicalImpact.csv) · [Oncogenicity.csv](../../tables/clinvar/Oncogenicity.csv) · [NCBI sınıflandırma gösterimi](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/)

![Grafik 3](../../figures/clinvar/03_clinical_raw.png)

**Grafik 3.** Veri kapsamı · Ham ClinVar, en sık 15 özgün etiket. Belirsiz anlam en kalabalık gruptur. Tire klinik etiketin bulunmadığını gösterir. Sayımlar kayıt düzeyindedir.

![Grafik 4](../../figures/clinvar/04_clinical_snv.png)

**Grafik 4.** Veri kapsamı · GRCh38 SNV, en sık 15 özgün etiket. Belirsiz anlamın ağırlığı bu alt kümede de sürer. Grafik koordinat ve klinik etiket filtreleri öncesini gösterir.

## 10. Klinik etiket güvenilirliği

Yıldızlar inceleme sürecinde kriter sunulmasını, uzlaşıyı veya uzman düzeyini gösterir. Bir yıldız hem tek gönderici hem belirli çelişkili durumları kapsayabilir. Eşleşmeyen durumlar ayrı tutuldu. Tüm adaylar ve 1–4 yıldız alt sınırları kayıt ve sınıf bazında ölçüldü. Aday seçimine yıldız eşiği uygulanmadı.

| Asgari yıldız | Benign | Patojenik | Toplam | Patojenik payı |
|---:|---:|---:|---:|---:|
| Eşiksiz | 1.345.767 | 198.764 | 1.544.531 | %12,87 |
| 1 | 1.315.763 | 180.971 | 1.496.734 | %12,09 |
| 2 | 342.097 | 67.556 | 409.653 | %16,49 |
| 3 | 5.444 | 6.859 | 12.303 | %55,75 |
| 4 | 0 | 19 | 19 | %100,00 |

[ReviewStatus.csv](../../tables/clinvar/ReviewStatus.csv) · [review_by_class.csv](../../tables/clinvar/review_by_class.csv) · [review_thresholds.csv](../../tables/clinvar/review_thresholds.csv) · [NCBI inceleme durumları](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/)

![Grafik 5](../../figures/clinvar/05_review.png)

**Grafik 5.** Veri kapsamı · Tüm GRCh38 SNV kayıtları. Bir yıldız en sık görülen inceleme düzeyidir. Yıldız inceleme statüsünü gösterir. Eşleşmeyen durumlar bilinmiyor olarak sayılır.

![Grafik 6](../../figures/clinvar/06_clinical_review.png)

**Grafik 6.** Veri kapsamı · İkili germline etikete eşleşen GRCh38 SNV kayıtları. Sınıf dengesi inceleme düzeyine göre değişir. Buradaki sayımlar belirli yıldız düzeylerine aittir. Grafik 16 kümülatif eşikleri gösterir.

![Grafik 16 · review thresholds](../../figures/clinvar/16_review_thresholds.png)

**Grafik 16.** Veri kapsamı · Tüm benzersiz GRCh38 adayları ve 22. kromozom alt kümesi. En az iki yıldızda sırasıyla 409.653 ve 9.256 aday kalır. Panellerin doğrusal sayı ölçekleri farklıdır. Nihai eşik seçimi açıktır.

## 11. Kromozom bazlı analiz

GRCh38 SNV sayıları kromozom 21 için 48.179, kromozom 22 için 92.950. Ham, GRCh38 ve SNV dağılımlarında eksik ve birincil kromozom dışındaki değerler izlendi. [Chromosome.csv](../../tables/clinvar/Chromosome.csv) · [chromosome_quality.csv](../../tables/clinvar/chromosome_quality.csv) · [candidate_chromosome.csv](../../tables/clinvar/candidate_chromosome.csv)

![Grafik 7](../../figures/clinvar/07_chromosome.png)

**Grafik 7.** Veri kapsamı · Ham ClinVar ve GRCh38 SNV. Kayıt sayıları kromozoma göre farklılaşır. Şekil kromozom uzunluğuna veya kapsanabilir bölgeye göre normalleştirilmiş yoğunluk göstermez.

![Grafik 8](../../figures/clinvar/08_candidate_chromosome.png)

**Grafik 8.** Veri kapsamı · Benzersiz aday SNV’ler, birincil kromozomlar. Kromozomlara göre iki sınıfın temsil miktarı değişir. Gönderim kapsamı ve gen dağılımı sayıları etkileyebilir.

![Grafik 14](../../figures/clinvar/14_chr21_22.png)

**Grafik 14.** Veri kapsamı · 21. ve 22. kromozomun GRCh38 SNV kayıtları ve benzersiz adayları. 22. kromozom her iki sınıfta daha fazla aday içerir. Ham SNV ile aday sayıları iç içe kapsamlardır.

## 12. Gen bazlı analiz

Geçerli koordinatlı GRCh38 SNV anahtarlarında 21.806 gen sembolü. Adaylarda 18.644 sembolün 13.098 tanesi tek sınıfta. En çok aday TTN (19.763). Çoklu gen ilişkisinde varyant her ilgili gen içinde bir kez sayıldı. GeneID için eksik veya standart dışı değerler ayrıca sayıldı. [genes.csv](../../tables/clinvar/genes.csv) · [gene_snv_counts.csv](../../tables/clinvar/gene_snv_counts.csv) · [gene_quality.csv](../../tables/clinvar/gene_quality.csv)

![Grafik 9](../../figures/clinvar/09_gene_histogram.png)

**Grafik 9.** Veri kapsamı · Geçerli anahtarı ve gen sembolü bulunan GRCh38 SNV’ler. En çok gen 21–100 SNV aralığındadır. Çok genli bir SNV her ilgili gen içinde bir kez sayılır.

![Grafik 10](../../figures/clinvar/10_top_genes.png)

**Grafik 10.** Veri kapsamı · Geçerli benzersiz GRCh38 SNV sayısı en yüksek 20 gen. TTN ilk sıradadır. Gen uzunluğu ve ClinVar gönderim kapsamı için düzeltme uygulanmamıştır.

![Grafik 15 · gene classes](../../figures/clinvar/15_gene_classes.png)

**Grafik 15.** Veri kapsamı · En az bir adayla ilişkili 18.644 gen sembolü. 13.098 sembol tek sınıfta temsil edilir. Bu, olası gen bazlı sınıf yanlılığı göstergesidir. Veri sızıntısının gerçekleştiğine dair doğrudan kanıt sayılmaz.

## 13. Eksik değer analizi

En yüksek eksiklik ReferenceAllele alanında (9.356.455 satır, %100,00). Boş ve tire yer tutucuları ile belirli koordinat/kimlik alanlarında -1 ve alel alanlarında na ayrı sayıldı. `not provided` gibi semantik kategoriler ham tabloda korundu. Doldurma uygulanmadı. [missing.csv](../../tables/clinvar/missing.csv)

![Grafik 11](../../figures/clinvar/11_missing.png)

**Grafik 11.** Veri kapsamı · Ham ClinVar, önceden seçilmiş 10 alan. Bu alanlar içinde ReviewStatus ve ClinicalSignificance en yüksek eksikliği gösterir. Alanlara özgü yer tutucu kuralları CSV’de belgelenmiştir.

Aşama 01.1’de ReferenceAllele için 9.356.385 na ve 70 tire, toplam 9.356.455 eksik ham satır (%99,99944) doğrulandı. NCBI, bu sütunu Start/Stop ile sağa kaydırılmış alel temsili olarak tanımlar. NCBI’nin sütun tanımı bu arşivdeki doldurma politikasını açıklamıyor. Aday anahtarında kullanılan sola kaydırılmış ReferenceAlleleVCF ve AlternateAlleleVCF sütunlarının her birinde ham kapsamda 108.737 (%1,16215), GRCh38’de 20.694 (%0,44555), GRCh38 SNV’de 7 (%0,000163) eksik kayıt var. [Alel eksikliği CSV](../../tables/clinvar/asama_01_1_allele_missing.csv) · [NCBI TSV sütun tanımları](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/README)

## 14. Tekrarlanan ve çelişkili kayıtlar

0 tam eş satır grubu ve 0 ek kopya. 4.639.029 AlleleID ve 4.639.029 VariationID birden fazla satırda yer aldı. 4.638.952 VariationID hem GRCh37 hem GRCh38'de göründü. Geçerli GRCh38 SNV anahtarlarının 0 tanesi tekrarlı, 0 tanesi karşıt ikili sınıflı ve 0 tanesi farklı normalize etiketli. 374.566 kromozom–konum çifti birden fazla ALT içerdi. [exact_duplicates.csv](../../tables/clinvar/exact_duplicates.csv) · [AlleleID_repeats.csv](../../tables/clinvar/AlleleID_repeats.csv) · [VariationID_repeats.csv](../../tables/clinvar/VariationID_repeats.csv) · [key_audit.csv](../../tables/clinvar/key_audit.csv)

## 15. Genomik koordinat ve alel kalitesi

646 SNV satırı en az bir VCF kontrolünü geçemedi. Kromozom 2, pozisyon 7, REF 7, ALT 42, REF=ALT 609. Nedenler örtüşebilir. Birincil kromozomlar 1–22, X, Y ve MT. Pozisyon pozitif tamsayı, aleller tek A/C/G/T ve birbirinden farklı olmalıdır. Anahtar CHROM:POS:REF:ALT. Bu aşamada referans dizisine karşı doğrulama yapılmadı. [quality.csv](../../tables/clinvar/quality.csv)

## 16. Klinik etiket dönüşümü

Benign ve likely benign 0, pathogenic ve likely pathogenic 1. Aynı sınıfın iki bileşenli slash biçimleri tam eşleşmeyle kabul edildi. 1.544.531 geçerli VCF satırı ikili etikete eşleşti. Özgün etiketler korundu. VUS, çelişkili sınıflandırma ve öteki etiketler kapsam dışı. [exclusion_reasons.csv](../../tables/clinvar/exclusion_reasons.csv)

Geçerli GRCh38 SNV kapsamından etiket nedeniyle çıkan 2.747.420 satır, 2.325.189 tam Uncertain significance eşleşmesi, 176.720 çelişkili sınıflandırma, 240.198 eksik/belirtilmemiş etiket ve 5.313 diğer etiketten oluşur. Son iki grubun toplamı 245.511’dir. Diğer etiket grubundaki 369 satır VUS alt türü veya VUS içeren birleşik biçimdir. [96 özgün etiketin tam sayımı](../../tables/clinvar/asama_01_1_label_exclusions.csv)

![Grafik 18 · label exclusions](../../figures/clinvar/18_label_exclusions.png)

**Grafik 18.** Veri kapsamı · VCF biçim kontrollerini geçen ve klinik etiket nedeniyle ayrılan 2.747.420 GRCh38 SNV satırı. Tam Uncertain significance eşleşmesi baskındır. Diğer etiket grubunda 369 VUS alt türü veya VUS içeren birleşik etiket vardır. Yuvarlama nedeniyle gösterilen yüzdeler %99,99 eder.

## 17. Sınıf dengesizliği

Son adaylarda benign 1.345.767 (%87,13), patojenik 198.764 (%12,87). Çoğunluk/azınlık oranı 6.77. Herhangi bir dengeleme uygulanmadı. [class_balance.csv](../../tables/clinvar/class_balance.csv)

![Grafik 12](../../figures/clinvar/12_class.png)

**Grafik 12.** Veri kapsamı · Tüm benzersiz GRCh38 aday SNV’ler. Benign adayların payı %87,13. Sınıf oranı ClinVar gönderimlerini ve uygulanan seçim kurallarını yansıtır.

![Grafik 17 · class composition](../../figures/clinvar/17_class_composition.png)

**Grafik 17.** Veri kapsamı · Tüm 1.544.531 aday ve 22. kromozomdaki 33.080 aday. Patojenik payı sırasıyla %12,87 ve %10,97. Çubuklar kendi kapsamına göre %100’e ölçeklenir. Pilot, tüm adayların alt kümesidir.

## 18. Veri filtreleme sonuçları

- Ham ClinVar · 9.356.507 kalan, 0 ayrılan
- GRCh38 · 4.644.575 kalan, 4.711.932 ayrılan
- GRCh38 SNV · 4.292.597 kalan, 351.978 ayrılan
- Geçerli VCF alanları · 4.291.951 kalan, 646 ayrılan
- Uygun klinik etiket · 1.544.531 kalan, 2.747.420 ayrılan
- Benzersiz aday · 1.544.531 kalan, 0 ayrılan
- Kromozom 22 · 33.080 kalan, 1.511.451 ayrılan

Uygun etiket sonrasında karşıt sınıflar nedeniyle 0, farklı yorum içeren aynı anahtarlar nedeniyle 0, eş sınıflı tekrarların tekilleştirilmesiyle 0 satır ayrıldı. Kromozom 22 satırı pilot alt küme seçimini gösterir. [flow.csv](../../tables/clinvar/flow.csv) · [candidate_losses.csv](../../tables/clinvar/candidate_losses.csv)

![Grafik 13](../../figures/clinvar/13_flow.png)

**Grafik 13.** Veri kapsamı · Ham ClinVar’dan benzersiz GRCh38 adaya filtreleme, ardından pilot alt küme. Etiket adımı 2.747.420 satırı ayırır. 22. kromozom seçimi pilot kapsamını belirler.

## 19. 22. kromozomun pilot çalışmaya uygunluğu

Kromozom 22’de 33.080 aday, 29.452 benign ve 3.628 patojenik; kromozom 21’de toplam 19.203 aday var. İki sınıfın varlığı anahtar eşlemesini sınamak için yeterli örnek sağlar. Missense anotasyonu sonrası korunacak örnek miktarı bu aşamada ölçülmedi. [chr21_22.csv](../../tables/clinvar/chr21_22.csv)

Pilot eşiklerinde benign/patojenik sayıları eşiksiz 29.452/3.628, en az 1 yıldızda 28.774/3.327, en az 2 yıldızda 8.026/1.230, en az 3 yıldızda 8/27 ve en az 4 yıldızda 0/0. Nihai eşik seçimi açık bırakıldı. [22. kromozom eşik CSV](../../tables/clinvar/asama_01_1_chr22_thresholds.csv)

## 20. Performans ve kaynak tüketimi

İzlenen analiz adımları 285.4 saniye. Bir saniyelik örneklemeyle en yüksek süreç RSS 4.25 GiB. Başlangıçta kullanılabilir RAM 12.30 GiB ve gözlenen en düşük 7.74 GiB. Serbest disk 189.20 GiB. DuckDB çalışma dosyası 829.5 MiB, rapor varlıkları ve Parquet toplamı 93.4 MiB. Dosya boyutları ve doğrulamalar [ölçüm kaydında](../../manifests/clinvar_metrics.json).

## 21. Veri sızıntısı ve veri yanlılığı açısından ön değerlendirme

Genlerin bir kısmı yalnızca bir sınıfa katkı veriyor. Rastgele ayrımda aynı gen ve benzer varyantlar iki tarafa geçebilir. Gen bazlı değerlendirmede çoklu gen ilişkileri ve ilişkili transkriptler birlikte ele alınmalıdır. ClinVar sınıfları ve türevleri model girdisi olarak kullanılmayacaktır. Hazır skorlarda ClinVar kökenli eğitim verisi örnek çakışması ayrıca incelenmelidir.

18.644 aday gen sembolünün 12.901’i yalnız benign, 197’si yalnız patojenik, 5.546’sı iki sınıfta temsil ediliyor. Tek sınıflı 13.098 sembolün (%70,25) 2.650’sinde tek aday var. Bu dağılım olası gen bazlı sınıf yanlılığına işaret eder. Veri sızıntısının gerçekleştiğine dair doğrudan kanıt sayılmaz. [Gen temsili CSV](../../tables/clinvar/asama_01_1_gene_representation.csv)

## 22. Elde edilen bulgular

GRCh38 ham satırların %49,64 oranını kapsıyor. GRCh38 SNV satırlarının %99,98 oranında VCF biçim koşulları sağlandı ve %35,98 oranı benzersiz aday oldu. Bu sayıların paydası kayıt kapsamına göre değişir.

## 23. Çalışmanın sınırlılıkları

ClinVar gönderim ve gen kapsaması seçilim yanlılığı içerebilir. VCF alanları sözdizimsel olarak sınandı. Transkript bazında missense doğrulaması, FASTA karşılaştırması, kromozom uzunluğu sınaması ve bağımsız anotasyonlar sonraki aşamadadır. Gen sembolleri ayırıcıyla ayrıldı ve HGNC yeniden eşlemesi yapılmadı. Arşiv sürümü NCBI adı ve boyutuyla eşleştirildi.

Aday Parquet dosyaları ön analiz kapsamındadır. Eğitim veri seti oluşturulmadan önce transkript düzeyinde missense doğrulaması ve referans alel kontrolü bekliyor.

## 24. Alınan yöntemsel kararlar

Orijinal etiket ve inceleme durumu korundu. Karşıt sınıflı veya başka anlamlı germline yorumla karışan aday anahtarları çıkarıldı. Aynı sınıflı tekrar varsa önce inceleme düzeyi, sonra sayısal VariationID ve AlleleID kullanıldı. Ham tabloda bütün satırlar korundu. [Teknik kararlar](../../../docs/TECHNICAL_DECISIONS.md)

## 25. Sonraki aşamada yapılacak işlemler

Ön analiz onayı sonrasında referans alel ve transkript sonuçlarının doğrulanması, 22. kromozomda missense aday kapsamının ölçülmesi ve bağımsız veri kaynaklarıyla anahtar eşleşmesinin değerlendirilmesi planlanır.

Aşama 01.1’de ham ClinVar SHA-256, 34 önceki CSV, 14 PNG, 14 SVG ve iki Parquet doğrulandı. Grafikleri yeniden üretmeye gerek görülmedi. [Ayrı doğrulama raporu](ASAMA_01_1_DOGRULAMA_RAPORU.md)

Aşama 01.2’de yalnızca doğrulanmış CSV’ler kullanılarak 18 grafik sunuma hazırlandı. Önceki 14 şeklin ilk sürümleri proje günlüğü altındaki asama_01_2_onceki_surmler/grafikler klasöründe saklandı. Grafik 13’te pilot seçimi ayrı panelde gösterildi. Grafikler ve açıklamaları Notebook’a eklendi.

## 26. Kaynakça

- [NCBI ClinVar erişim ve yayın döngüsü](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/)
- [NCBI dosya ve varyant tanımları](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/)
- [NCBI TSV sütun tanımları](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/README)
- [NCBI kimlikler](https://www.ncbi.nlm.nih.gov/clinvar/docs/identifiers/)
- [NCBI germline ve somatik sınıflandırma](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/)
- [NCBI inceleme düzeyi](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/)
- [NCBI ClinVar arşivi](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/)
