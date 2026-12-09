# gnomAD ön analiz raporu · Aşama 03

## Yöntem özeti

- **Ne yapıldı:** gnomAD v4.1.1 exome site VCF dosyasının kromozom 22 bölümü (5.079.291.100 bayt) resmi Google Cloud deposundan indirildi, SHA-256 ve MD5 ile doğrulandı ve diske açılmadan akış hâlinde okundu. Her alternatif alel ayrı bir kayıt olarak `data/interim/gnomad/gnomad_exomes_chr22.parquet` dosyasına yazıldı. Ardından FILTER, alel frekansı (AF), AN kapsamı, eksik alanlar, popülasyon AF değerleri ve nhomalt incelendi. Son olarak dbNSFP 4.1a içindeki eski gnomAD v2.1.1 frekanslarıyla karşılaştırma yapıldı.
- **Neden yapıldı:** Popülasyon frekansı, patojenite sınıflandırmasında ayrı bir özellik grubudur (popülasyon grubu). dbNSFP 4.1a yalnızca 2018–2020 tarihli gnomAD v2.1.1 ve v3.0 frekanslarını taşır. Bağımsız ve güncel bir kaynak, hem daha büyük örneklem (yaklaşık 730 bin exome) sağlar hem de ClinVar’ın AF tabanlı benign etiketleme (ACMG BA1) döngüselliğinin ölçülmesine izin verir.
- **Ne bulundu:** 4.845.199 VCF satırından 4.845.199 alel kaydı elde edildi; 4.442.419 kayıt SNV’dir. Yalnız 1.621.586 kayıt (%33,47) PASS filtresindedir. PASS SNV’lerin %94,96 kadarı ultra nadirdir (AF<1e-4), yalnız %1,08 kadarı yaygındır (AF≥%1).
- **Alınan kararlar:** (1) Genomes yerine exomes kullanıldı. (2) Burak Kaya’nın pilot betiğiyle aynı sürüm (v4.1.1) seçildi. (3) Çok alelli satırlar alellere ayrıldı. (4) Eksik AF sıfır yapılmadı. (5) FILTER bilgisi silinmeden saklandı; PASS kısıtı entegrasyon aşamasında bayrak olarak kullanılacaktır. Alternatifler ve gerekçeler 13. bölümde ve `docs/ASAMA_03_05_KARARLAR.md` dosyasında verilmiştir.

## 1. Amaç ve kapsam

Bu aşamada gnomAD, ClinVar ve dbNSFP’den bağımsız bir popülasyon frekansı kaynağı olarak tek başına incelendi. Model eğitimi yapılmadı. Kapsam GRCh38 kromozom 22 ile sınırlıdır ve önceki aşamaların pilot kapsamıyla aynıdır.

## 2. Kaynak, sürüm ve bütünlük

- Dosya: `data/raw/gnomad/gnomad.exomes.v4.1.1.sites.chr22.vcf.bgz`, sürüm 4.1.1, GRCh38. [Resmi adres](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1.1/vcf/exomes/gnomad.exomes.v4.1.1.sites.chr22.vcf.bgz)
- Boyut 5.079.291.100 bayt. SHA-256 `936d6e288f2af1450289ec9fa7cceefc5d5d16cef53b35d6058969154d22a7d0`. Google Cloud MD5 `4543f706701bc746bf291884fd277934` eşleşti.
- gnomAD genomes v4.1 kromozom 22 dosyası 8.731.339.280 bayttır. Missense varyantlar kodlayan bölgede yer aldığı ve exome örneklemi daha büyük olduğu için genomes bu pilotta kullanılmadı.
- Lisans: gnomAD verileri kısıtlamasız kullanım için yayımlanır (CC0 1.0). Ham dosya depoya eklenmedi; `configs/gnomad_source.json` ile yeniden indirilir.

## 3. Veri işleme yöntemi

BGZF blok başlıkları okunarak 752.291 sıkıştırılmış blok belirlendi ve bloklar 241 gruba bölündü. Gruplar 10 işlemde paralel çözüldü. Bir satır iki grubun sınırına denk geldiğinde satırı önceki grup tamamladı, sonraki grup atladı; böylece her VCF satırı tam bir kez okundu. Bu durum, alel kayıtlarının VCF satırlarındaki ALT sayısıyla uzlaştırılmasıyla doğrulandı. INFO alanından yalnız gerekli anahtarlar (AC, AN, AF, nhomalt, grpmax, AF_grpmax, faf95, faf99, fafmax_faf95_max, dokuz popülasyon AF’si, allele_type, lcr/segdup) okundu. Anahtar `kromozom:pozisyon:REF:ALT` biçimindedir; `chr` öneki kaldırıldı ve ClinVar ile dbNSFP anahtarlarıyla aynı biçim kullanıldı.

## 4. Genel sayılar

- VCF satırı 4.845.199, alel kaydı 4.845.199, benzersiz anahtar 4.845.199, benzersiz pozisyon 3.107.195.
- SNV 4.442.419 (%91,69), SNV dışı (indel ve karmaşık) 402.780.
- Dosyada çok alelli satırdan ayrılan kayıt sayısı 0. gnomAD v4 site VCF’i alelleri önceden ayrı satırlara yazmıştır. Aynı pozisyonda birden fazla alternatif alel bulunan sitelere ait alel kaydı (`n_alt_alleles>1`) 4.189.527.
- Tekrar eden anahtar 0. [overview.csv](../../tables/gnomad/overview.csv) · [allele_types.csv](../../tables/gnomad/allele_types.csv)

## 5. FILTER dağılımı

PASS 1.621.586, AC0 3.001.654 (yüksek kaliteli genotipte alel gözlenmedi), AS_VQSR 899.956 (alel bazlı kalite modeli başarısız). AC0, alelin yüksek kaliteli genotiplerde hiç gözlenmediğini gösterir; bu kayıtlardaki AF=0, düşük kaliteli çağrılardan gelen bir kaydın işaretidir ve gerçek popülasyon frekansıyla aynı anlamı taşımaz. Bu nedenle FILTER bilgisi entegrasyonda saklanır. [filter_values.csv](../../tables/gnomad/filter_values.csv) · [filter_components.csv](../../tables/gnomad/filter_components.csv)

![gnomAD FILTER bileşenleri](../../figures/gnomad/01_filter.png)

PASS dışındaki kayıtlarda AC0 ve AS_VQSR baskındır.

## 6. Alel frekansı dağılımı

PASS SNV’lerde: AF yok 0, AC=0 0, ultra nadir (<1e-4) 1.403.874, nadir (1e-4–1e-2) 58.488, yaygın (≥%1) 15.987. Dağılım, büyük örneklemli exome verisinde beklendiği gibi ultra nadir alellerde yoğunlaşmaktadır. [af_bins.csv](../../tables/gnomad/af_bins.csv) · [af_log_hist.csv](../../tables/gnomad/af_log_hist.csv)

![Alel frekansı sınıfları](../../figures/gnomad/02_af_bins.png)

Ultra nadir eşik 1e-4, nadir eşik 1e-2. AF yok: AN=0.

![AF dağılımı (log ölçek)](../../figures/gnomad/03_af_log_hist.png)

Kesikli çizgiler 1e-4 ve 1e-2 eşikleridir.

## 7. AN kapsamı

En yüksek AN 1.461.894 (yaklaşık 730.947 birey). AN medyanı 483.984, %5 yüzdeliği 24. Düşük AN, o konumda az sayıda bireyin yeterli kalitede genotiplendiğini gösterir; bu kayıtlarda AF belirsizliği yüksektir. [an_coverage.csv](../../tables/gnomad/an_coverage.csv) · [an_quantiles.csv](../../tables/gnomad/an_quantiles.csv)

![AN kapsamı](../../figures/gnomad/04_an_coverage.png)

AN, genotiplenmiş alel sayısıdır; düşük AN düşük kapsamı gösterir.

## 8. Eksik alanlar

VCF içinde `.` değerleri eksik olarak saklandı ve sıfırla doldurulmadı. AN=0 olan konumlarda AF tanımsızdır. Popülasyon AF eksikliği, o popülasyonda AN=0 olmasından kaynaklanır. [missing.csv](../../tables/gnomad/missing.csv)

![Alan eksiklikleri](../../figures/gnomad/07_missing.png)

VCF "." değerleri eksik sayıldı, 0 ile doldurulmadı.

## 9. Popülasyon frekansları

PASS SNV’lerde popülasyon başına AF ≥ %1 olan alel sayısı: afr 18.216, amr 11.002, asj 11.364, eas 10.195, fin 13.045, mid 11.345, nfe 14.979, remaining 13.584, sas 11.814. grpmax, frekansın en yüksek olduğu popülasyonu gösterir. [populations.csv](../../tables/gnomad/populations.csv) · [grpmax.csv](../../tables/gnomad/grpmax.csv)

![Popülasyonlara göre yaygın alel sayısı](../../figures/gnomad/05_population_af.png)

Her popülasyon kendi AF değeriyle değerlendirildi.

## 10. Homozigotluk ve filtreleme frekansı

nhomalt, alternatif alel için homozigot birey sayısıdır; ağır erken başlangıçlı hastalıklarda yüksek nhomalt, benign yönde kanıt olarak yorumlanır. PASS SNV’lerde fafmax_faf95_max ≥ %5 (ACMG BA1 eşiği) olan alel 13.752, ≥ %0,1 olan 51.295. Bu alanlar 05. aşamada döngüsellik riski bakımından değerlendirilir. [nhomalt.csv](../../tables/gnomad/nhomalt.csv) · [faf_thresholds.csv](../../tables/gnomad/faf_thresholds.csv)

![nhomalt dağılımı](../../figures/gnomad/06_nhomalt.png)

PASS SNV kayıtları.

## 11. Bölgesel bayraklar

Düşük karmaşıklık (lcr) 138.037, segmental duplikasyon (segdup) 677.899. Bu bölgelerde hizalama ve genotipleme hatası olasılığı yüksektir. [region_flags.csv](../../tables/gnomad/region_flags.csv)

## 12. dbNSFP 4.1a (gnomAD v2.1.1) ile v4.1.1 AF tutarlılığı

dbNSFP 4.1a missense anahtarları, dbNSFP’nin taşıdığı `gnomAD_exomes_AF` (v2.1.1, GRCh38’e taşınmış) ve bağımsız v4.1.1 AF değerleri karşılaştırıldı.

- İkisinde de yok: 1.186.888
- Yalnız v4.1: 273.067
- v2.1 ve v4.1 kaydı: 111.556
- Yalnız v2.1 (dbNSFP): 7.200

İki sürümde AF>0 olan 110.519 çiftte log10 AF Pearson katsayısı 0,869, Spearman 0,758. Mutlak log10 oran medyanı 0,463; çiftlerin %36,07 kadarı iki kat fark içindedir. v2.1’de yaygın (≥%1) olup v4.1’de yaygın olmayan alel 92, tersi 44. Ultra nadir alellerde uyum daha düşüktür; bu durum örnek boyutundaki büyük farkın (v2.1 yaklaşık 125 bin, v4.1 yaklaşık 730 bin exome) beklenen sonucudur. [dbnsfp_v2_v4_presence.csv](../../tables/gnomad/dbnsfp_v2_v4_presence.csv) · [dbnsfp_v2_v4_concordance.csv](../../tables/gnomad/dbnsfp_v2_v4_concordance.csv)

![v2.1 ve v4.1 AF tutarlılığı](../../figures/gnomad/08_v2_v4_concordance.png)

dbNSFP missense anahtarları; iki sürümde AF>0 olan çiftlerden sabit tohumlu örnek.

## 13. Yöntemsel kararlar ve alternatifler

- **Exomes / genomes:** Exomes seçildi. Alternatif genomes (8,7 GB, yaklaşık 76 bin genom) kodlayan bölgede daha az bireyle daha düşük çözünürlük verir ve indirme maliyeti yüksektir. İleride iki kaynağın birleşik frekansı ayrı bir duyarlılık analizi olarak eklenebilir.
- **Sürüm v4.1.1:** v4.1 ile aynı veri kümesinin düzeltilmiş yayınıdır ve takımdaki gnomAD pilotuyla tutarlıdır.
- **FILTER:** Kayıtlar silinmedi. Alternatif olarak yalnız PASS kayıtlarının tutulması, AC0/AS_VQSR bilgisini kaybettirir. Model aşamasında yalnız PASS kayıtların AF değerini kullanma seçeneği bayrakla korunur.
- **Eksik AF:** Sıfır yapılmadı. gnomAD’de bulunmayan bir varyantın AF değeri “bilinmiyor”dur. Bu değer, kapsam dışı ya da gerçekten gözlenmemiş anlamına gelebilir. Bu ayrım `in_gnomad` bayrağıyla korunur.
- **Paralel okuma:** Tek işlemle okuma, bu bilgisayarda birkaç kat daha uzun sürerdi; sonuç aynıdır (birim testle denetlendi).

## 14. Sınırlılıklar

- Yalnız kromozom 22 incelendi. gnomAD v4 exome verisinin önemli bir bölümü UK Biobank kaynaklıdır; bu nedenle örneklem Avrupa kökenli (nfe) bireylere doğru kaymıştır ve diğer popülasyonlarda frekans tahminleri daha belirsizdir.
- AF değeri popülasyon yapısına duyarlıdır. Tek bir genel AF, popülasyona özgü yaygın alelleri gizleyebilir; bu nedenle grpmax ve faf95 da saklandı.

## 15. Performans

Akış okuması 616,6 sn (10 işlem), tablo/grafik/rapor üretimi 9,1 sn, örneklenen en yüksek bellek 543 MiB. Parquet boyutu 125.415.586 bayt.

## 16. Kaynakça

- Chen S. ve ark. A genomic mutational constraint map using variation in 76,156 human genomes. Nature 2024. https://doi.org/10.1038/s41586-023-06045-0
- gnomAD v4.1 yayın notu: https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/
- Richards S. ve ark. ACMG/AMP varyant yorumlama standartları. Genet Med 2015. https://doi.org/10.1038/gim.2015.30
