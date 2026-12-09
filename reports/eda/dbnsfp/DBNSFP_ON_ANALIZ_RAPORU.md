# dbNSFP ön analiz raporu · Aşama 02

## 1. Çalışmanın amacı ve kapsamı

Kromozom 22 için 1.731.139 dbNSFP satırının tamamı, 367 alan ile incelendi. dbNSFP ve ClinVar pilotu ayrı ayrı insan GRCh38 dizisiyle sınandı.

## 2. dbNSFP veri tabanının tanıtılması

4.1a, potansiyel nonsynonymous ve splice-site SNV’lerde çeşitli araçların içeriklerini toplar. Veri tabanı kapsamı ClinVar klinik yorumlarının kapsamından ayrıdır. [Özgün dbNSFP v4 yayını](https://doi.org/10.1186/s13073-020-00803-9)

## 3. Kullanılan sürüm ve veri kaynağı

dbNSFP4.1a_variant.chr22.gz, sürüm 4.1a, yayın 2020-06-16. GRCh38, GENCODE 29 ve Ensembl 94 (Ekim 2018). Akademik dal CC BY-NC 4.0 olarak yayımlanmıştır. Bileşen sağlayıcılarının ayrı koşulları geçerlidir. [Zenodo sürümü](https://zenodo.org/records/4323592)

## 4. Dosya bütünlüğü

Sıkıştırılmış boyut 634.563.455 bayt. SHA-256 906cbbdcabe8e94ae36b0adc94f59c97eb2256f2b17d70ab2e4cebad8393ca05. Zenodo MD5 3a92fa6bdf3058cccaa09ad781602fbd ve README MD5 77112c5c31749301b4abbce2a04931ff eşleşti. Sekme ayırıcı, 367 başlık ve gzip sonuna kadar okunarak denetlenen satır sayısı. [Kaynak manifesti](../../../configs/data_sources.json)

## 5. Donanım ve yazılım ortamı

Intel Core i5-1235U, 12 mantıksal işlemci, 23.69 GiB RAM ve Windows-11-10.0.26200-SP0. Python 3.12.14. pandas 3.1.2, numpy 2.5.5, matplotlib 3.11.2, seaborn 0.13.2, pyarrow 26.0.1, duckdb 2.0.1, psutil 7.2.2, jupyter 1.1.1, ipykernel 7.4.0.

## 6. Veri işleme yöntemi

Gzip açılımı 8 MiB Arrow CSV blokları ve ZSTD Parquet ile diske aktarıldı. DuckDB iki iş parçacığı ve 2.300 MB bellek ayarıyla sütun seçerek okudu. Bütün dosya tek bir Pandas nesnesine yüklenmedi. Skor incelemelerinin örneklem kapsamı ilgili bölümde belirtilmiştir.

## 7. Genel veri seti özellikleri

1.731.139 satır, 367 sütun, 619.645 benzersiz konum, 1.713.387 benzersiz geçerli anahtar ve 4.879.963 transkript çıktı satırı var. Bir genomik anahtarın birden fazla kaynak satırı veya transkript anotasyonu olabilir. `sample.csv` (yerelde üretilir)

## 8. Veri sözlüğü ve sütun yapısı

Özellik grubu sütun sayıları A=29, B=180, C=114, D=44. 366 sütun için README alan adı tam eşleşti. GenoCanyon_rankscore başlığına karşılık README sıra 136’da GenoCanyon_score_rankscore yazıyor. Bu ad farkı denetim notu olarak korundu. Ham alanlar VARCHAR, yorumlanmış tür bileşenlerden çıkarıldı. [dbnsfp_data_dictionary.csv](../../tables/dbnsfp/dbnsfp_data_dictionary.csv) · [column_profile.csv](../../tables/dbnsfp/column_profile.csv) · [Türkçe sözlük](../../../docs/DATA_DICTIONARY_DBNSFP.md)

![dbNSFP sütun yapısı](../../figures/dbnsfp/01_schema.png)

367 sütunun keşifsel grupları ve gözlenen türleri. Ham TSV tüm alanları metin olarak taşır.

## 9. Genomik koordinat ve alel analizi

README’deki #chr, pos(1-based), ref ve alt alanları kullanıldı. REF ve ALT artı iplikte farklı tek A/C/G/T olmalı. GRCh38 için hg19 ve hg18 alanları girdiye katılmadı. Birden fazla ALT içeren konum 611.191. [variant_quality.csv](../../tables/dbnsfp/variant_quality.csv) · [positions_multiple_alt.csv](../../tables/dbnsfp/positions_multiple_alt.csv)

## 10. GRCh38 referans DNA doğrulaması

NC_000022.11 GRCh38.p14 birincil kromozom dizisi, 50.818.468 baz. 11.658.686 N ve 5 diğer IUPAC belirteci. FASTA SHA-256 1dfb5139168d45db857ea244176abf6b4f95b3a5cfb7ff14edf0cd7be9fbc204. Konum p için dizinin p−1 indeksi kullanıldı. dbNSFP’de 1.713.387 eşleşme, 0 uyuşmazlık ve 0 geçerli anahtarda değerlendirilemeyen sonuç. [reference_dbnsfp.csv](../../tables/dbnsfp/reference_dbnsfp.csv) · `reference_exceptions_dbnsfp.csv` (yerelde üretilir) · [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/nuccore/NC_000022.11)

![Anahtar tekrarları ve bağımsız FASTA denetimleri](../../figures/dbnsfp/04_key_reference.png)

1,713,387 dbNSFP anahtarı ve 33,080 ClinVar pilot adayı ayrı ayrı NC_000022.11 ile karşılaştırıldı. Sol panel doğrusal ölçekte anahtar çokluğunu gösterir.

## 11. ClinVar pilot referans alel doğrulaması

33.080 pilot adayın bütünlüğü kaynak ve sonuç arasında kontrol edildi.

- Eşleşti · benign 29.451, patojenik 3.628.
- Referans belirsiz · benign 1, patojenik 0.

Denetim ayrı Parquet dosyasında saklanır. [reference_clinvar.csv](../../tables/dbnsfp/reference_clinvar.csv) · `reference_exceptions_clinvar.csv` (yerelde üretilir)

## 12. Moleküler sonuç analizi

Transkript ve protein listeleri README’deki indeks ilişkilerine göre çözüldü. Aynı indeks için aapos ve HGVS bilgisi kullanıldı. aaref/aaalt nokta ve aapos -1 splice-site göstergesidir. X, yalnız aynı transkriptteki HGVS Ter veya * kanıtıyla stop kodonu sayıldı. Bilinen birden fazla sonuç taşıyan varyant 3.328.

- **Missense** · 1.578.711
- **Stop-gain** · 81.794
- **Splice-site** · 46.692
- **Başlangıç kodonu belirsiz** · 6.092
- **Stop-loss** · 4.848
- **Belirsiz** · 29

[molecular_transcripts.csv](../../tables/dbnsfp/molecular_transcripts.csv) · [molecular_variants.csv](../../tables/dbnsfp/molecular_variants.csv) · [alignment.csv](../../tables/dbnsfp/alignment.csv)

## 13. Missense varyant kapsamı

En az bir hizalanmış missense sonucu olan anahtar 1.578.711. Başka belirli sonuç ve missense kanıtı olmayan 129.995, sonucu bu kurallarla belirlenemeyen 4.681. Dizide REF eşleşmesi ile birlikte sıkı aday sayısı 1.578.711. Başlangıç kodonu belirsizliği ve HGVS yetersizliği ayrı tutuldu. ClinVar adaylarının missense sayısı bilinmiyor.

![Moleküler sonuç ve missense kapsamı](../../figures/dbnsfp/05_consequences.png)

1,713,387 benzersiz anahtar. Solda aynı anahtar birden fazla kategoriye katkı verebilir. Sağda missense önceliklidir. ClinVar ile eşleştirme yapılmadı.

## 14. Gen dağılımı

438 benzersiz gen sembolü, 439 Ensembl gen kimliği. 30.500 anahtar birden çok sembole bağlı (%1,78). Sembolü eksik 0, Ensembl gen kimliği eksik 0.

- **CELSR1** · 20.871
- **MYO18B** · 18.231
- **TTC28** · 17.651
- **EP300** · 17.251
- **TRIOBP** · 17.028
- **MICAL3** · 16.335
- **CABIN1** · 15.746

[genes.csv](../../tables/dbnsfp/genes.csv)

![Öne çıkan genler ve amino asit konumu](../../figures/dbnsfp/07_genes_positions.png)

438 gen sembolünden ilk 15 ve 4,479,420 doğrulanmış missense anotasyonunun konum dağılımı. Gen uzunluğuna göre normalizasyon uygulanmadı.

## 15. Transkript ve protein anotasyonları

1.685 benzersiz Ensembl transkripti, 1.685 Ensembl proteini. 1.187.353 anahtar birden çok transkripte bağlı (%69,30). Transkript kimliği eksik 0, protein kimliği eksik 0. Canonical işareti en az bir transkriptte 1.639.041 anahtarda, canonical missense 1.510.754 anahtarda görülür. APPRIS principal missense 1.484.829 anahtarda. Başlıkta MANE Select tanımlı değil. Transkript düzeyini koruma ve biyolojik toplulaştırma seçenekleri açık bırakıldı. [identifier_counts.csv](../../tables/dbnsfp/identifier_counts.csv) · [canonical_coverage.csv](../../tables/dbnsfp/canonical_coverage.csv) · [alignment.csv](../../tables/dbnsfp/alignment.csv)

![Gen, protein ve transkript dağılımları](../../figures/dbnsfp/06_identifier_distributions.png)

1,713,387 benzersiz anahtar. Çok düşük frekanslı kimlik sayıları için log eksen kullanıldı. Gen histogramında bir anahtar birden fazla gene katkı verebilir.

## 16. Amino asit değişimleri

Referans/alternatif sayımları yalnızca hizalanmış missense anotasyonlarının bileşenlerinden üretildi. Aynı varyant, farklı transkriptlerde birden fazla kez sayılabilir. [amino_pairs.csv](../../tables/dbnsfp/amino_pairs.csv) · [amino_positions.csv](../../tables/dbnsfp/amino_positions.csv)

![Missense amino asit değişimleri](../../figures/dbnsfp/08_amino_changes.png)

4,479,420 hizalanmış missense anotasyonu. Aynı genomik anahtara ait farklı transkriptler ayrı gözlemlerdir.

## 17. Temel biyolojik özellikler

Grup A amino asit, kodon ve gözlenen korunmuşluk göstergelerini içerir. Sonradan türetilebilecek yük, polarite veya biyokimyasal fark özellikleri hazır alanlardan ayrıdır. Bu aşamada türetme ve seçim yapılmadı. [dbnsfp_data_dictionary.csv](../../tables/dbnsfp/dbnsfp_data_dictionary.csv)

## 18. Evrimsel korunmuşluk skorları

Sürümde GERP++, phyloP, phastCons, SiPhy ve bStatistic aileleri mevcuttur. Sayısal örnekler ve tam sütun ölçüleri aşağıdadır.

- **GERP++_RS** · n=1.723.485, medyan 3,970, min–maks -12,300–6,170.
- **phyloP100way_vertebrate** · n=1.731.065, medyan 3,114, min–maks -12,275–10,003.
- **phastCons100way_vertebrate** · n=1.731.065, medyan 1,000, min–maks 0,000–1,000.

[numeric_statistics.csv](../../tables/dbnsfp/numeric_statistics.csv)

![Korunmuşluk skorlarının dağılımı](../../figures/dbnsfp/09_conservation.png)

En çok 10,000 tek satırlı anahtardan sabit tohumlu grafik örneklemi. Eksik değerler özellik başına çıkarıldı. Her panel kendi skor eksenindedir.

## 19. Hazır patojenite tahmin skorları

Ham değerler, sıra skorları ve kategorik tahminler ayrı türlerdir. Aynı aracın bu temsilleri ortak kökenlidir.

- **REVEL_score** · n=1.563.671, medyan 0,206, min–maks 0,000–0,998.
- **PrimateAI_score** · n=1.437.987, medyan 0,592, min–maks 0,155–0,986.
- **BayesDel_addAF_score** · n=1.699.942, medyan -0,015, min–maks -1,104–0,673.
- **ClinPred_score** · n=1.564.614, medyan 0,852, min–maks 0,000–1,000.
- **CADD_raw** · n=1.731.139, medyan 2,915, min–maks -3,762–25,029.

[score_provenance.csv](../../tables/dbnsfp/score_provenance.csv)

![Hazır tahmin skorlarının dağılımı](../../figures/dbnsfp/10_prediction.png)

En çok 10,000 tek satırlı anahtardan sabit tohumlu grafik örneklemi. Eksik değerler özellik başına çıkarıldı. Her panel kendi skor eksenindedir.

## 20. Popülasyon veri alanları

180 sütun kaynak tanıma grubunda. README’de 1000 Genomes, ESP, ExAC 0.3, gnomAD exome 2.1, gnomAD genome 3.0 ve UK10K yer alır. Alt-popülasyon, AF/AC/AN ve diğer alanlar sözlükte. En eksik altı sütun aşağıda.

- gnomAD_genomes_flag · %99,97 eksik.
- UK10K_AC · %99,63 eksik.
- UK10K_AF · %99,63 eksik.
- 1000Gp3_AC · %99,15 eksik.
- 1000Gp3_AF · %99,15 eksik.
- 1000Gp3_AFR_AC · %99,15 eksik.

Bağımsız Grup B için kaynak seçimi sonraki aşamadadır.

## 21. Eksik değer analizi

Nokta ve boş bileşenler eksiklik kuralıdır. Sıfır geçerlidir. SIFT4G için README virgül bildiriyor. Yerel dosyada 1.188.889 satır noktalı virgül ve sıfır satır virgül içeriyor. Bileşen ölçümünde gözlenen biçim kapsandı. SiPhy_29way_pi dört adet iki noktayla ayrılmış frekans içerir. MutPred_score alanındaki 18.148 tire sayısal dönüşümden ayrı tutuldu. TSL NA, aapos -1 ve benzer kaynak kodları ayrı saklanır. Tam/kısmi eksiklik sütun başına sayıldı.

- GERP++_RS · 7.654 eksik (%0,44).
- phyloP100way_vertebrate · 74 eksik (%0,00).
- phastCons100way_vertebrate · 74 eksik (%0,00).
- CADD_raw · 0 eksik (%0,00).
- REVEL_score · 167.468 eksik (%9,67).
- ClinPred_score · 166.525 eksik (%9,62).
- PrimateAI_score · 293.152 eksik (%16,93).
- BayesDel_addAF_score · 31.197 eksik (%1,80).

[column_profile.csv](../../tables/dbnsfp/column_profile.csv)

![Alan ve özellik grubuna göre eksiklik](../../figures/dbnsfp/02_missing.png)

1,731,139 satır üzerinden sütun eksiklikleri. Sol panel Grup A ve C’nin en eksik 14 alanını, sağ panel her grubun sütun bazlı dağılımını gösterir.

![Eksiklik düzeyleri ve kısmi anotasyon](../../figures/dbnsfp/03_missing_components.png)

367 sütun ve 1,731,139 satır. Kısmi eksiklikte aynı hücrede dolu ve nokta/boş bileşen vardır. Sağ panel kısmi eksikliği en fazla olan 10 çoklu alanı gösterir.

## 22. Sayısal özelliklerin betimsel istatistikleri

283 sayısal alan için geçerli değer, eksiklik, ortalama, varyans, standart sapma, çarpıklık, basıklık ve yüzde 1/5/25/50/75/95/99 değerleri hesaplandı. Yüzdelikler tüm geçerli bileşenlerden doğrusal enterpolasyonla kesin hesaplandı. Çoklu özellikler ayrı bileşenler olarak özetlendi. [numeric_statistics.csv](../../tables/dbnsfp/numeric_statistics.csv)

![Aynı ölçekli skorların örneklem dağılımları](../../figures/dbnsfp/11_violin_box_density.png)

10,000 anahtarlık grafik örnekleminden [0,1] ölçeğindeki üç skor. Violin ve yoğunluk eğrileri düzleştirilmiş gösterimlerdir.

## 23. Aykırı değer analizi

IQR, yüzde 1 ve 99 uçları, ayrıca açıkça belgelenen aralıklar incelendi. Belgeli aralığı aşan alan sayısı 0. Skor alt kuyruğu ile diğer biyolojik uçları ayırmak için kaynak ve anotasyon düzeyi gerekir. Veri satırları korundu. [numeric_statistics.csv](../../tables/dbnsfp/numeric_statistics.csv)

![Seçilmiş skorlarda IQR uçları](../../figures/dbnsfp/12_outliers.png)

Tam sütun istatistiklerinden geçerli sayısal değerlerin alt ve üst IQR sınırına göre payı. Uç değerler aday veri hatası veya biyolojik uç olabilir. Silme uygulanmadı.

## 24. Pearson korelasyon analizi

1.695.954 tek satırlı geçerli genomik anahtarda seçilmiş 27 skaler A/C alanı. Eksikler çift bazında çıkarıldı.

- BayesDel_addAF_score ve BayesDel_noAF_score · r=0,991, ortak n=1.664.851.
- CADD_raw ve CADD_phred · r=0,967, ortak n=1.695.954.
- MetaSVM_score ve MetaLR_score · r=0,965, ortak n=1.533.622.
- CADD_raw ve CADD_raw_rankscore · r=0,947, ortak n=1.695.954.
- REVEL_score ve REVEL_rankscore · r=0,939, ortak n=1.533.622.
- CADD_raw_rankscore ve CADD_phred · r=0,938, ortak n=1.695.954.

[pearson.csv](../../tables/dbnsfp/pearson.csv) · [pearson_pair_counts.csv](../../tables/dbnsfp/pearson_pair_counts.csv) · [strong_correlations.csv](../../tables/dbnsfp/strong_correlations.csv)

![Pearson korelasyonu](../../figures/dbnsfp/13_pearson.png)

1,695,954 tek satırlı anahtar. Çift bazında eksikler çıkarıldı. Spearman sabit tohumlu örnekleme dayanır. Ortak paydalar ayrı CSV’dedir. Korelasyon nedensellik ya da model başarısı ölçüsü değildir.

![Özellik gruplarında Pearson ilişkileri](../../figures/dbnsfp/15_group_relationship.png)

1,695,954 tek satırlı anahtar. Paneller aynı renk ölçeğinde. Ham ve rankscore birlikte yüksek ilişki gösterebilir.

![Seçilmiş skor çiftlerinin ortak dağılımı](../../figures/dbnsfp/16_hexbin.png)

10,000 gözlemden örneklem. CADD raw ve PHRED ortak kökenlidir. Korunmuşluk ölçüleri aynı bilgiye farklı tepki verebilir.

![Skor çiftlerinin ortak veri kapsamı](../../figures/dbnsfp/17_shared_coverage.png)

1,695,954 tek satırlı anahtar üzerinden iki alanın birden geçerli olduğu pay. Yüksek ortak kapsam biyolojik ilişkiyi göstermez.

## 25. Spearman korelasyon analizi

50.000 tek satırlı anahtar, geri koymadan ve 2026 sabit tohumu ile seçildi. Eşit değerler ortalama sıra, eksikler çift bazında çıkarma ile ele alındı.

- REVEL_score ve REVEL_rankscore · r=1,000, ortak n=45.174.
- MetaSVM_score ve MetaSVM_rankscore · r=1,000, ortak n=45.174.
- CADD_raw ve CADD_raw_rankscore · r=1,000, ortak n=50.000.
- CADD_raw ve CADD_phred · r=1,000, ortak n=50.000.
- CADD_raw_rankscore ve CADD_phred · r=1,000, ortak n=50.000.
- BayesDel_addAF_score ve BayesDel_noAF_score · r=0,992, ortak n=49.076.

Mutlak 0,80 ve 0,90 üzeri eşikler [strong_correlations.csv](../../tables/dbnsfp/strong_correlations.csv) içinde işaretlendi. Korelasyon nedensellik, hedef ilişkisi veya özellik seçimi kanıtı değildir. [spearman.csv](../../tables/dbnsfp/spearman.csv) · [spearman_pair_counts.csv](../../tables/dbnsfp/spearman_pair_counts.csv)

![Spearman korelasyonu](../../figures/dbnsfp/14_spearman.png)

50,000 tek satırlı anahtar. Çift bazında eksikler çıkarıldı. Spearman sabit tohumlu örnekleme dayanır. Ortak paydalar ayrı CSV’dedir. Korelasyon nedensellik ya da model başarısı ölçüsü değildir.

## 26. Tekrarlar ve veri kalitesi

0 tam eş satır grubu, 0 ek birebir kopya. 17.433 anahtar çok satırlı ve 17.752 ek anahtar satırı var. Meşru farklı protein veya transkript sonuçları korunur. Yüksek çokluk ileride olası satır çoğalmasının denetim noktasıdır. [exact_duplicates.csv](../../tables/dbnsfp/exact_duplicates.csv) · [multiplicity.csv](../../tables/dbnsfp/multiplicity.csv) · `multiple_annotations.csv` (yerelde üretilir) · [variant_quality.csv](../../tables/dbnsfp/variant_quality.csv) · [alignment.csv](../../tables/dbnsfp/alignment.csv)

## 27. Veri sızıntısı ve veri döngüselliği riskleri

ClinPred’in ClinVar/gnomAD kullanımı ve BayesDel’in klinik eşik kalibrasyonu örnek doğrulanmış bağlantılardır. REVEL gibi bileşimler önceki patojenite tahminlerine dayanabilir. Kaynak üyeliği bilinmeyen araçlar ayrı işaretlendi. Birebir eğitim örneği çakışması ölçülmedi. [Skor kökeni](../../../docs/DBNSFP_SCORE_PROVENANCE.md)

## 28. Özellik gruplarının değerlendirilmesi

Sütun sayıları A=29, B=180, C=114, D=44. Kimlik ve ClinVar kökenli etikete yakın alanlar denetim içindir. Hazır tahminler temel biyolojik göstergelerden ayrı deney grubunda değerlendirilir. Frekans kullanan bileşik skorlar bağımsızlık varsayımını etkileyebilir.

## 29. Veri sürümleri arasındaki tarih farkı

dbNSFP 4.1a 2020, ClinVar arşivi 2026 tarihlidir. ClinVar 2026 eski başvuruları da içerebilir. Anotasyon ve eğitim verisi örtüşmesi eşleştirme aşamasında araştırılmalıdır.

## 30. Performans ve kaynak tüketimi

Başarılı ilk aktarım 143.7 sn, analiz 1033.2 sn. Ölçülebilen aşamalarda tepe süreç RSS 2.12 GiB. İlk aktarım başlangıcında 8.42 GiB kullanılabilir RAM. Son boş disk 187.47 GiB. Ham önbellek 644.3 MiB. Gözlenen DuckDB taşması 0.0 MiB ve yazım ara dosyası 0.0 MiB. Analiz tablo/Parquet boyutu 520.4 MiB. Ana analiz süresi ilk Parquet yazımı ile hata günlüğü arasından yaklaşık yeniden kuruldu. Ana analiz tepe RSS kaydı kurtarılamadı. Ölçülen tepe, yalnız aktarım ve son doğrulama aşamalarını kapsar. [Ölçüm kaydı](../../manifests/dbnsfp_metrics.json)

## 31. Elde edilen bilimsel bulgular

Geçerli anahtarların %92,14 oranı en az bir hizalanmış missense kanıtı içeriyor. 1.187.353 çok transkriptli anahtar transkript seçim kararının kapsama etkisini gösterir. FASTA incelemesinde ClinVar pilotu için 33.079 eşleşme elde edildi.

## 32. Yöntemsel kararlar

Koordinat dönüşümü, REF/ALT takası, kör transkript skor toplamı, doldurma ve otomatik tekilleştirme uygulanmadı. Sıkı missense sınıfı aynı transkriptte konum, protein kimliği ve tutarlı HGVS ister. Canonical, APPRIS ve tüm transkript seçenekleri adaydır.

## 33. Çalışmanın sınırlılıkları

Pilot yalnız kromozom 22 ve 2020 akademik dbNSFP sürümünü kapsar. SIFT/PolyPhen gibi çoklu skorlar bileşen düzeyinde özetlendi; uyumsuz transkript skorları korelasyona katılmadı. Spearman ve dağılım grafikleri yöntem bölümündeki örneklemlerle sınırlıdır. İlk FASTA kontrolü R/W/Y kodları yüzünden durdu. IUPAC kabul edilip bu konumlar değerlendirilemez olarak işlendi. Bir JSON tür hatasından sonra manifest CSV ve Parquet çıktılarından yeniden oluşturuldu. Kapsamlı VEP yeniden anotasyonu yapılmadı. 8 birim testi ve 8 Notebook hücresi geçti.

## 34. Sonraki aşamanın hazırlıkları

Onay ile bağımsız gnomAD kaynağı ve GRCh38 sürümü doğrulanabilir. Sonraki aşamada transkript seçimi ve kapsamlı missense anotasyonu ayrı değerlendirilmeli. Eşleşme oranı henüz ölçülmedi.

## 35. Kaynakça

- [dbNSFP 4.1a arşivi](https://zenodo.org/records/4323592)
- [Liu ve ark. özgün dbNSFP v4 yayını](https://doi.org/10.1186/s13073-020-00803-9)
- [NCBI GRCh38 kromozom 22 RefSeq](https://www.ncbi.nlm.nih.gov/nuccore/NC_000022.11)
- [Skorların birincil kaynakları](../../../docs/DBNSFP_SCORE_PROVENANCE.md)
