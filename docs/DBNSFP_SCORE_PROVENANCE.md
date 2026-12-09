# dbNSFP hazır skor kökeni ve sızıntı riski

Doğrulanmış klinik kaynak kullanımı, olası örtüşme ve eğitim üyeliği bilinmeyen durumlar aşağıda ayrılmıştır. ClinVar ve dbNSFP arasında bu aşamada eşleştirme yapılmadı. Eğitim varyantıyla birebir çakışma ölçülmedi.
2020 sürümünün daha eski olması 2026 ClinVar’da eski varyantların yer alması nedeniyle riski ortadan kaldırmaz. Popülasyon girdisi kullanan birleşik skorlar A, B ve C gruplarının bağımsızlığı varsayımını etkileyebilir.
Hazır skorlar ayrı deney grubunda değerlendirilir. dbNSFP içindeki ClinVar alanları hedef yakınlığı nedeniyle denetim alanı olarak tutulur. Aynı araçtan üretilen raw, rankscore ve pred ortak kökenlidir.

## SIFT (2003)

Homolog dizi hizalaması. Eğitim kapsamı Homolog proteinler. Klinik kaynak durumu Belirtilen sınıflandırıcı klinik etiket eğitimi kullanmaz. Popülasyon kullanımı Hayır. Bileşenler Hayır. Ölçek 0–1; düşük skor daha zararlı. Anotasyon düzeyi Ensembl protein. Risk durumu Olası örtüşme veya bağımlılık. Olası gen ve dizi kapsamı örtüşmesi. [Birincil kaynak](https://doi.org/10.1093/nar/gkg509)

## SIFT4G (2016)

Genom ölçeğinde SIFT ve dizi hizalaması. Eğitim kapsamı Homolog proteinler. Klinik kaynak durumu Doğrudan klinik eğitim gösterilmedi. Popülasyon kullanımı Hayır. Bileşenler Hayır. Ölçek 0–1; düşük skor daha zararlı. Anotasyon düzeyi Ensembl transkript; ayırıcı sürüm README’sinde. Risk durumu Olası örtüşme veya bağımlılık. Olası gen ve dizi kapsamı örtüşmesi. [Birincil kaynak](https://doi.org/10.1186/s13073-020-00803-9)

## Polyphen2 (2010)

Naif Bayes; dizi ve yapı özellikleri. Eğitim kapsamı HumDiv ve HumVar; hastalık mutasyonları ve karşılaştırma varyantları. Klinik kaynak durumu Klinik hastalık kaynakları doğrulandı; ClinVar eğitimi gösterilmedi. Popülasyon kullanımı Bu sürüm için ayrı AF girdisi doğrulanmadı. Bileşenler Biyolojik dizi ve yapı göstergeleri. Ölçek 0–1; yüksek skor daha zararlı. Anotasyon düzeyi UniProt erişimi. Risk durumu Olası örtüşme veya bağımlılık. Olası klinik varyant örtüşmesi. [Birincil kaynak](https://doi.org/10.1038/nmeth0410-248)

## CADD (2019)

Simüle ve insan soyunda türemiş varyantların ayrımı; v1.6 aynı eğitim etiketleri. Eğitim kapsamı Simüle ve insan-türemiş varyantlar. Klinik kaynak durumu ClinVar değerlendirme verisinde; eğitim etiketi soy-kökenli. Popülasyon kullanımı İnsan türemiş varyantları eğitim tasarımında. Bileşenler Bileşik anotasyon; v1.6 splice göstergeleri. Ölçek Ham ölçek model tabanlı; PHRED göreli sıralama. Anotasyon düzeyi Varyant düzeyi. Risk durumu Olası örtüşme veya bağımlılık. Dolaylı örtüşme; yerel oran bilinmiyor. [Birincil kaynak](https://cadd.bihealth.org/training)

## REVEL (2016)

Random forest bileşik skor. Eğitim kapsamı HGMD ve nadir popülasyon varyantları. Klinik kaynak durumu HGMD doğrulandı; ClinVar bağımsız değerlendirmede. Popülasyon kullanımı Popülasyon varyantları negatif örnek tasarımında. Bileşenler 13 önceki tahmin/korunmuşluk göstergesi. Ölçek 0–1; yüksek skor daha zararlı. Anotasyon düzeyi README: dosyada çoklu olup olmadığı sütun profilinde. Risk durumu Olası örtüşme veya bağımlılık. Olası eğitim örtüşmesi ve skor döngüselliği. [Birincil kaynak](https://pmc.ncbi.nlm.nih.gov/articles/PMC5065685/)

## MutationAssessor (2011)

Protein aileleri ve alt aileleri; korunmuşluk. Eğitim kapsamı Protein dizisi hizalamaları. Klinik kaynak durumu Bu dosya sürümü için ClinVar eğitim üyeliği bilinmiyor. Popülasyon kullanımı Doğrulanmadı. Bileşenler Doğrulanmadı. Ölçek Yüksek skor daha yüksek işlevsel etki. Anotasyon düzeyi Sütun README eşlemesini kullan. Risk durumu Bilinmeyen eğitim üyeliği. Eğitim üyeliği bilinmiyor. [Birincil kaynak](https://doi.org/10.1093/nar/gkr407)

## MutationTaster (2014)

Bayes sınıflandırıcı ve biyolojik anotasyon. Eğitim kapsamı Hastalık ve popülasyon varyantları. Klinik kaynak durumu Klinik/patojenik kaynak kullanımı raporlanır; yerel ClinVar kesişimi ölçülmedi. Popülasyon kullanımı Popülasyon verisi bağlamı mevcut. Bileşenler Anotasyonlar ve karar kuralları. Ölçek Olasılık tahmin sınıfına göre okunur. Anotasyon düzeyi Transkriptle ilişkili olabilir. Risk durumu Olası örtüşme veya bağımlılık. Olası hedef yakınlığı. [Birincil kaynak](https://doi.org/10.1038/nmeth.2890)

## FATHMM (2013)

Ağırlıklı gizli Markov modeli. Eğitim kapsamı Protein aileleri ve hastalık ilişkili varyantlar. Klinik kaynak durumu Hastalık kaynakları doğrulandı; ClinVar üyeliği bilinmiyor. Popülasyon kullanımı Doğrulanmadı. Bileşenler Dizi ailesi ve ağırlıklar. Ölçek Ham skor düşük oldukça daha zararlı. Anotasyon düzeyi Protein eşlemesi README üzerinden. Risk durumu Olası örtüşme veya bağımlılık. Olası klinik veri örtüşmesi. [Birincil kaynak](https://pmc.ncbi.nlm.nih.gov/articles/PMC3649672/)

## MetaSVM (2015)

Destek vektör makinesi bileşimi. Eğitim kapsamı Hastalık ve nötr missense derlemleri. Klinik kaynak durumu Yerel ClinVar eğitim üyeliği bilinmiyor. Popülasyon kullanımı Frekans bileşeni. Bileşenler Birden çok hazır tahmin. Ölçek Yüksek skor daha zararlı. Anotasyon düzeyi Varyant skoru. Risk durumu Olası örtüşme veya bağımlılık. Klinik örtüşme ve bileşen tekrar kullanımı olası. [Birincil kaynak](https://doi.org/10.1093/hmg/ddu733)

## MetaLR (2015)

Lojistik regresyon bileşimi. Eğitim kapsamı Hastalık ve nötr missense derlemleri. Klinik kaynak durumu Yerel ClinVar eğitim üyeliği bilinmiyor. Popülasyon kullanımı Frekans bileşeni. Bileşenler Birden çok hazır tahmin. Ölçek 0–1; yüksek skor daha zararlı. Anotasyon düzeyi Varyant skoru. Risk durumu Olası örtüşme veya bağımlılık. Klinik örtüşme ve bileşen tekrar kullanımı olası. [Birincil kaynak](https://doi.org/10.1093/hmg/ddu733)

## M-CAP (2016)

Gradyan artırma ile bileşik skor. Eğitim kapsamı Hastalık veri kümeleri ve popülasyon karşılaştırmaları. Klinik kaynak durumu Klinik kaynak kullanımı doğrulandı; yerel kesişim ölçülmedi. Popülasyon kullanımı Nadir varyant kapsamı. Bileşenler Hazır tahminler ve korunmuşluk. Ölçek 0–1; yüksek skor daha zararlı. Anotasyon düzeyi Varyant skoru. Risk durumu Olası örtüşme veya bağımlılık. Olası eğitim örtüşmesi. [Birincil kaynak](https://pubmed.ncbi.nlm.nih.gov/27776117/)

## PrimateAI (2018)

Yarı denetimli derin sinir ağı. Eğitim kapsamı İnsan ve altı insan dışı primatın sık missense varyantları. Klinik kaynak durumu ClinVar eğitim etiketi olarak gösterilmedi. Popülasyon kullanımı Sık varyantlar eğitim tasarımında. Bileşenler Dizi ve ortolog hizalaması; hazır tahmin girdisi gösterilmedi. Ölçek 0–1; yüksek skor daha zararlı. Anotasyon düzeyi Protein dizisi bağlamı. Risk durumu Olası örtüşme veya bağımlılık. Popülasyon ve protein kapsamı örtüşebilir. [Birincil kaynak](https://www.nature.com/articles/s41588-018-0167-z)

## DEOGEN2 (2017)

Protein, gen ve yolak özelliklerinden bileşik tahmin. Eğitim kapsamı Özgün yayında belgelenen insan protein varyantları. Klinik kaynak durumu Bu incelemede ClinVar sürüm üyeliği teyit edilmedi. Popülasyon kullanımı Doğrulanmadı. Bileşenler Çok düzeyli biyolojik özellikler. Ölçek Yüksek skor daha zararlı. Anotasyon düzeyi Protein bağlamı. Risk durumu Bilinmeyen eğitim üyeliği. Eğitim üyeliği bilinmiyor. [Birincil kaynak](https://doi.org/10.1186/s13073-020-00803-9)

## LRT (2009)

Evrimsel olabilirlik oranı testi. Eğitim kapsamı Çok tür dizisi ve kodon değişim modeli. Klinik kaynak durumu Doğrudan ClinVar eğitimi gösterilmedi. Popülasyon kullanımı Doğrulanmadı. Bileşenler Evrimsel dizi hizalaması. Ölçek Ham olasılık küçükse kısıt daha güçlü. Anotasyon düzeyi Varyant anotasyonu. Risk durumu Olası örtüşme veya bağımlılık. Korunmuşluk göstergeleriyle bağımlılık olası. [Birincil kaynak](https://doi.org/10.1186/s13073-020-00803-9)

## ClinPred (2018)

Ağaç temelli bileşik tahmin. Eğitim kapsamı ClinVar klinik sınıfları ve gnomAD frekansları. Klinik kaynak durumu Doğrulanmış ClinVar kullanımı. Popülasyon kullanımı gnomAD AF girdisi. Bileşenler Hazır tahmin ve korunmuşluk skorları. Ölçek 0–1; yüksek skor daha zararlı. Anotasyon düzeyi Varyant skoru. Risk durumu Doğrulanmış kaynak bağlantısı. Yüksek olası döngüsellik; tam örtüşme ölçülmedi. [Birincil kaynak](https://pmc.ncbi.nlm.nih.gov/articles/pmid/30220433/)

## BayesDel (2017)

Bayes bileşimi; addAF ve noAF. Eğitim kapsamı Klinik ayırım için geliştirilen birleştirilmiş tahmin. Klinik kaynak durumu ClinVar ile eşik kalibrasyonu doğrulandı. Popülasyon kullanımı addAF: MaxAF; noAF: doğrudan MaxAF yok. Bileşenler Önceki skorların bileşimi. Ölçek −1,29334–0,75731; yüksek skor daha zararlı. Anotasyon düzeyi Varyant skoru. Risk durumu Doğrulanmış kaynak bağlantısı. Klinik kalibrasyon ve addAF bağımlılığı doğrulandı. [Birincil kaynak](https://fenglab.chpc.utah.edu/BayesDel/BayesDel.html)
