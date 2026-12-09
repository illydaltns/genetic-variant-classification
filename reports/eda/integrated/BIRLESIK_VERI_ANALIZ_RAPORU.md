# Birleşik veri analizi raporu · Aşama 05

## Yöntem özeti

- **Ne yapıldı:** Aşama 04’te oluşturulan birleşik kromozom 22 pilot tablosu (4.179 missense varyant, 104 sayısal özellik) model eğitimi yapılmadan incelendi. Sınıf dengesi, gen dağılımı, yıldız düzeyi, sınıf bazında eksiklik, sınıfa göre özellik dağılımları, özellikler arası korelasyon, tek değişkenli ayırt edicilik (ROC-AUC/PR-AUC), amino asit değişimleri ve veri sızıntısı riski değerlendirildi.
- **Neden yapıldı:** Modelleme öncesinde hangi özelliklerin bilgi taşıdığı, hangilerinin birbirini tekrar ettiği, eksikliğin sınıfa bağlı olup olmadığı ve hangi hazır skorların ClinVar etiketlerini dolaylı olarak “bildiği” belirlenmelidir. Aksi hâlde model başarısı olduğundan yüksek görünür (sızıntı/döngüsellik).
- **Ne bulundu:** Veri seti dengesizdir (benign 3.326, patojenik 853; patojenik payı %20,41). Genlerin çoğu tek sınıflıdır, ancak varyantların çoğu iki sınıflı genlerdedir (Yalnız benign: 270 gen / 1.714 varyant, Yalnız patojenik: 8 gen / 34 varyant, İki sınıf: 72 gen / 2.431 varyant). En yüksek tek değişkenli AUC’ler hazır tahmincilerdedir; ilk sıradaki ClinPred_score (0,985). Biyolojik özelliklerden en güçlüsü phyloP100way_vertebrate (0,879), popülasyon özelliklerinden gnomad_af_grpmax (0,813; kapsam %81,2, yalnız gnomAD’de bulunan varyantlarda). |ρ|≥0,8 olan 70 özellik çifti vardır.
- **Alınan kararlar:** AUC’ler yalnız betimseldir; model değerlendirmesi değildir. Klinik veriyle eğitilmiş 12 araç “yüksek sızıntı riski” olarak işaretlendi ve ana modelden çıkarılması önerildi. gnomAD AF için BA1 döngüselliği nedeniyle duyarlılık analizi önerildi. Rankscore ile ham skor çiftlerinden korelasyon analizinde yalnız ham skor tutuldu.

## 1. Veri seti

`data/processed/pilot_chr22_integrated.parquet`, SHA-256 `4c26b966f9caa646…`. 4.179 satır, 350 gen. Özellik grupları: A biyolojik (korunmuşluk, amino asit hacmi), B popülasyon (gnomAD v4.1.1), C hazır tahminciler (dbNSFP 4.1a).

## 2. Sınıf dengesi

Benign 3.326 (%79,59), patojenik 853 (%20,41). Dengesizlik nedeniyle model aşamasında PR-AUC ve sınıf ağırlıklandırma önerilir. [class_balance.csv](../../tables/integrated/class_balance.csv)

![Sınıf dengesi](../../figures/integrated/01_class_balance.png)

Birleşik pilot veri seti.

## 3. Genlere göre dağılım ve gene göre bölmeye etkisi

Gen kategorileri: Yalnız benign: 270 gen / 1.714 varyant, Yalnız patojenik: 8 gen / 34 varyant, İki sınıf: 72 gen / 2.431 varyant. Tek sınıflı genler, gene göre bölmede bazı katların patojenik varyant bakımından fakir kalmasına yol açar. Basit bir beş katlı gen gruplu benzetimde katların patojenik oranı %6,5–%40,0 arasında, rastgele bölmede %18,4–%22,2 arasında değişti. Bu nedenle gene göre bölmede sınıf oranını koruyan gruplu katlama (StratifiedGroupKFold benzeri) önerilir. Ayrıca bir genin tüm varyantlarının aynı sınıfta olması, gen kimliğini dolaylı olarak öğrenen özellikleri (gen düzeyi skorlar) rastgele bölmede avantajlı kılar; araştırma sorusundaki rastgele ve gen bazlı karşılaştırmanın gerekçesi budur. [genes.csv](../../tables/integrated/genes.csv) · [gene_categories.csv](../../tables/integrated/gene_categories.csv) · [gene_split_simulation.csv](../../tables/integrated/gene_split_simulation.csv)

![Gen başına dağılım](../../figures/integrated/02_genes.png)

Tek sınıflı genler gene göre bölmede katlar arası dengesizlik yaratır.

![Beş katlı bölmede patojenik oranı](../../figures/integrated/03_split_balance.png)

Betimsel benzetim; model eğitimi yapılmadı.

## 4. İnceleme yıldızı

Yıldız dağılımı sınıfa göre verilmiştir. [stars_by_class.csv](../../tables/integrated/stars_by_class.csv)

![İnceleme yıldızı](../../figures/integrated/04_stars.png)

Logaritmik ölçek.

## 5. Sınıf bazında eksiklik

Eksiklik sınıfa göre farklıysa, eksik olma durumu kendisi bir sinyal hâline gelir ve dikkatsiz doldurma sızıntıya yol açar. gnomAD’de bulunmama oranı benign sınıfta %6,98, patojenik sınıfta %50,88. Bu beklenen biyolojik bir durumdur (patojenik varyantlar çok nadirdir); ancak modelde “eksik” bilgisinin açık bir bayrakla verilmesi gerekir. Hazır tahmincilerin çoğunda eksiklik %20’nin altındadır. İstisnalar LINSIGHT (neredeyse tamamen eksik), MutPred (benign sınıfta belirgin biçimde daha fazla eksik, sınıfa bağlı eksiklik), MPC ve MutationAssessor’dür (%20–30). [missing_by_class.csv](../../tables/integrated/missing_by_class.csv)

![Sınıfa göre eksiklik](../../figures/integrated/05_missing_by_class.png)

En çok eksik 30 özellik.

## 6. Sınıfa göre özellik dağılımları

Korunmuşluk skorları, gnomAD AF ve hazır tahmincilerin sınıf dağılımları aşağıdadır.

![Sınıfa göre özellik dağılımları](../../figures/integrated/06_distributions.png)

Yoğunluk histogramları; eksik değerler çıkarıldı.

## 7. gnomAD frekansı ve sınıf

BA1 ölçütünü (AF veya faf95max ≥ %5) sağlayan benign 257, patojenik 0 varyant vardır. Yalnız gnomAD’de bulunma bilgisi (0/1) tek başına 0,720 AUC verir. AF değerinin AUC’si (0,805) yalnız gnomAD’de bulunan varyantlarda hesaplandığı için bu iki değer birlikte okunmalıdır. [gnomad_by_class.csv](../../tables/integrated/gnomad_by_class.csv) · [ba1_by_class.csv](../../tables/integrated/ba1_by_class.csv)

![gnomAD frekans sınıfları](../../figures/integrated/07_gnomad_by_class.png)

Her sınıf kendi toplamına bölündü.

## 8. Özellikler arası korelasyon

En az %50 kapsamlı özelliklerde Spearman korelasyonu hesaplandı. |ρ|≥0,8 olan 70 çift bulundu. En yüksek çiftler: gnomad_af–gnomad_faf95 (1,00); Eigen-raw_coding_rankscore–Eigen-PC-raw_coding_rankscore (0,99); gnomad_af_grpmax–gnomad_fafmax_faf95_max (0,98); Polyphen2_HDIV_score–Polyphen2_HVAR_score (0,97); CADD_phred–Eigen-PC-raw_coding_rankscore (0,93); CADD_phred–Eigen-raw_coding_rankscore (0,93). Yüksek korelasyonlu çiftlerden biri model aşamasında elenebilir veya gruplu önem analizi yapılabilir. [high_correlations.csv](../../tables/integrated/high_correlations.csv)

![Özellikler arası Spearman korelasyonu](../../figures/integrated/08_correlation.png)

En az %50 kapsamlı sayısal özellikler.

## 9. Tek değişkenli ayırt edicilik

Her özellik için, eksik değerler çıkarılarak ROC-AUC ve PR-AUC hesaplandı. AUC < 0,5 olan özelliklerde yön ters çevrildi (ör. SIFT’te düşük skor zararlıdır). Bu değerler model başarısı değildir; yalnız tek bir özelliğin sınıfları sıralama gücünü betimler. Tabloda kapsamı en az %50 olan özellikler gösterildi; ham skoru bulunan rankscore sütunları (aynı sıralama) tekrar etmemek için gösterilmedi. Tam liste CSV dosyasındadır. PR-AUC için rastgele tahmin düzeyi, patojenik payına eşittir.

| Özellik | Grup | Kapsam % | ROC-AUC | PR-AUC | Sızıntı riski |
|---|---|---:|---:|---:|---|
| ClinPred_score | C · Hazır tahminci | 97,2 | 0,985 | 0,938 | Yüksek |
| BayesDel_addAF_score | C · Hazır tahminci | 97,7 | 0,984 | 0,945 | Yüksek |
| BayesDel_noAF_score | C · Hazır tahminci | 97,7 | 0,970 | 0,914 | Orta |
| VEST4_score | C · Hazır tahminci | 98,3 | 0,962 | 0,883 | Yüksek |
| REVEL_score | C · Hazır tahminci | 99,0 | 0,961 | 0,900 | Yüksek |
| CADD_raw | C · Hazır tahminci | 100,0 | 0,944 | 0,797 | Düşük |
| CADD_phred | C · Hazır tahminci | 100,0 | 0,944 | 0,791 | Düşük |
| M-CAP_score | C · Hazır tahminci | 81,3 | 0,937 | 0,786 | Yüksek |
| Eigen-raw_coding_rankscore | C · Hazır tahminci | 99,2 | 0,936 | 0,778 | Düşük |
| Polyphen2_HVAR_score | C · Hazır tahminci | 80,9 | 0,932 | 0,738 | Orta |
| fathmm-XF_coding_score | C · Hazır tahminci | 96,6 | 0,929 | 0,760 | Yüksek |
| MetaLR_score | C · Hazır tahminci | 99,0 | 0,926 | 0,806 | Yüksek |
| PROVEAN_score | C · Hazır tahminci | 95,1 | 0,925 | 0,762 | Düşük |
| MVP_score | C · Hazır tahminci | 92,0 | 0,923 | 0,801 | Yüksek |
| Polyphen2_HDIV_score | C · Hazır tahminci | 80,9 | 0,922 | 0,659 | Orta |

[univariate_auc.csv](../../tables/integrated/univariate_auc.csv)

![Tek değişkenli ayırt edicilik](../../figures/integrated/09_univariate_auc.png)

İlk 35 özellik; model değil, tek özelliğin sıralama gücü.

## 10. Amino asit değişimleri

Referans ve alternatif amino asit matrisi ile hacim farkı (Zamyatnin 1972) incelendi. Mutlak hacim farkının ortalaması benign 36,5 Å³, patojenik 51,0 Å³. Hacim tablosu kaynağıyla birlikte kodda ve [aa_volume_table.csv](../../tables/integrated/aa_volume_table.csv) dosyasındadır. [aa_substitutions.csv](../../tables/integrated/aa_substitutions.csv) · [aa_volume_by_class.csv](../../tables/integrated/aa_volume_by_class.csv)

![Amino asit değişim matrisi](../../figures/integrated/10_aa_matrix.png)

Sol: varyant sayısı; sağ: patojenik oranı. Tek nükleotit değişimiyle oluşamayan hücreler boştur.

![Amino asit hacim farkı](../../figures/integrated/11_aa_volume.png)

Hacimler: Zamyatnin 1972.

## 11. Veri sızıntısı ve döngüsellik

Bazı hazır tahminciler ClinVar ya da HGMD gibi klinik veritabanlarındaki etiketlerle eğitilmiştir. Aynı varyantlar bu çalışmanın ClinVar etiketlerinde de yer aldığından, bu skorlar etiketi kısmen “ezberlemiş” olabilir. Ayrıca ClinVar’daki bazı benign etiketler, ACMG BA1 ölçütü gereği yüksek popülasyon frekansına (AF ≥ %5) dayanarak verilmiştir; bu da AF özelliği ile etiket arasında döngüsellik yaratır.

| Araç | Klinik eğitim verisi | AF girdisi | Risk | Pilotta en yüksek AUC (kapsam ≥ %50) | Öneri |
|---|---|---|---|---:|---|
| ClinPred | ClinVar | Evet (gnomAD AF) | Yüksek | 0,985 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| BayesDel (addAF) | ClinVar ile kalibrasyon | Evet (MaxAF) | Yüksek | 0,984 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| MetaSVM | HGMD/UniProt + nötr derlem | Evet (MAF) | Yüksek | 0,916 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| MetaLR | HGMD/UniProt + nötr derlem | Evet (MAF) | Yüksek | 0,926 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| M-CAP | HGMD, ClinVar | Nadir varyant kapsamı | Yüksek | 0,937 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| REVEL | HGMD (pozitif), ESP/ExAC (negatif) | Negatif örnek seçimi | Yüksek | 0,961 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| MVP | HGMD, ClinVar, UniProt | Hayır | Yüksek | 0,923 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| MPC | ClinVar | ExAC kısıt modeli | Yüksek | 0,892 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| VEST4 | HGMD | Hayır | Yüksek | 0,962 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| MutPred | HGMD, SwissVar | Hayır | Yüksek | — | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| fathmm-MKL | HGMD | Hayır | Yüksek | 0,889 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| fathmm-XF | HGMD/ClinVar | Hayır | Yüksek | 0,929 | Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan |
| FATHMM | HGMD | Hayır | Orta | 0,826 | Ayrı grup; sızıntı duyarlılık analizi ile kullan |
| MutationTaster | HGMD, ClinVar | Evet (1000G/ExAC) | Orta | 0,872 | Ayrı grup; sızıntı duyarlılık analizi ile kullan |
| PolyPhen-2 HDIV/HVAR | UniProt hastalık mutasyonları | Hayır | Orta | 0,932 | Ayrı grup; sızıntı duyarlılık analizi ile kullan |
| DEOGEN2 | Humsavar (UniProt) | Hayır | Orta | 0,910 | Ayrı grup; sızıntı duyarlılık analizi ile kullan |
| BayesDel (noAF) | ClinVar ile kalibrasyon | Hayır | Orta | 0,970 | Ayrı grup; sızıntı duyarlılık analizi ile kullan |
| CADD / DANN | Simüle ve gözlenen varyantlar | Dolaylı | Düşük | 0,944 | Ana modelde kullanılabilir |
| PrimateAI | Primat yaygın varyantları (benign) | Yaygın varyant tasarımı | Düşük | 0,866 | Ana modelde kullanılabilir |
| SIFT / SIFT4G / PROVEAN / LRT / MutationAssessor / LIST-S2 | Yok (dizi korunmuşluğu) | Hayır | Düşük | 0,925 | Ana modelde kullanılabilir |
| Eigen / GenoCanyon / fitCons / LINSIGHT | Yok | Hayır | Düşük | 0,936 | Ana modelde kullanılabilir |
| Korunmuşluk (phyloP, phastCons, GERP++, SiPhy) | Yok | Hayır | Düşük | 0,879 | Ana modelde kullanılabilir |
| gnomAD v4.1.1 AF | Yok | Kendisi | Orta (BA1) | 0,813 | Kullan, ancak BA1 varyantları çıkarılmış duyarlılık analizi yap |

Zamansal bir yaklaşık denetim olarak, ClinVar son değerlendirme tarihi 2021 öncesi ve sonrası olan varyantlarda AUC karşılaştırıldı. Hazır skorların eğitim verileri 2020 ve öncesine aittir; tarih sonrası varyantlarda AUC düşüşü sızıntı belirtisi olarak yorumlanabilir. Son değerlendirme tarihi ilk gönderim tarihi olmadığından bu yalnız bir yaklaşık göstergedir. Hazır skorlarda belirgin bir düşüş görülmedi. gnomAD AF’nin AUC’sinin yeni değerlendirmelerde düşmesi, eski benign sınıflandırmaların frekansa (BA1/BS1) daha fazla dayanmış olabileceğini düşündürür. Ancak 2021 öncesi grup küçüktür; bu bulgu kesin bir sonuç olarak yorumlanmamalıdır.

| Özellik | AUC (<2021) | AUC (≥2021) |
|---|---:|---:|
| ClinPred_score | 0,993 | 0,984 |
| REVEL_score | 0,969 | 0,962 |
| MetaSVM_score | 0,910 | 0,921 |
| BayesDel_addAF_score | 0,987 | 0,984 |
| CADD_phred | 0,955 | 0,943 |
| SIFT_score | 0,848 | 0,880 |
| phyloP100way_vertebrate | 0,880 | 0,879 |
| gnomad_log10_af | 0,967 | 0,763 |

n(<2021) = 430, n(≥2021) = 3.749. [temporal_auc.csv](../../tables/integrated/temporal_auc.csv) · [leakage.csv](../../tables/integrated/leakage.csv)

## 12. Sonraki aşama için öneriler

- Ana model özellikleri: A grubu (korunmuşluk, amino asit) + B grubu (gnomAD v4.1.1) + düşük riskli C araçları. Yüksek riskli araçlar yalnız karşılaştırma deneyinde kullanılmalı.
- Gene göre bölmede sınıf oranını koruyan gruplu katlama; rastgele bölme ile yan yana raporlama.
- gnomAD AF eksikliği için açık “gnomAD’de yok” bayrağı; BA1 varyantları çıkarılmış duyarlılık analizi.
- Dengesiz sınıflar nedeniyle birincil ölçüt PR-AUC, ek olarak ROC-AUC ve MCC.

## 13. Sınırlılıklar

- Yalnız kromozom 22 pilotu; gen sayısı sınırlıdır ve sonuçlar tüm genoma genellenemez.
- Sızıntı tablosu yayınlanmış eğitim verisi tanımlarına dayanır; araçların eğitim kümeleriyle varyant düzeyinde kesişim ölçülmedi.
- Tek değişkenli AUC’ler etkileşimleri ve eksik değer örüntüsünü yansıtmaz.

## 14. Performans

Süre 6,5 sn, en yüksek örneklenen bellek 260 MiB.

## 15. Kaynakça

- Zamyatnin AA. Protein volume in solution. Prog Biophys Mol Biol 1972;24:107–123. https://doi.org/10.1016/0079-6107(72)90005-3
- Grimm DG ve ark. The evaluation of tools used to predict the impact of missense variants is hindered by two types of circularity. Hum Mutat 2015;36:513–523. https://doi.org/10.1002/humu.22768
- Richards S. ve ark. ACMG/AMP standartları. Genet Med 2015. https://doi.org/10.1038/gim.2015.30
- Liu X. ve ark. dbNSFP v4. Genome Med 2020. https://doi.org/10.1186/s13073-020-00803-9
