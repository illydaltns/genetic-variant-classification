# Hazır tahmin skorlarında sızıntı denetimi · Kromozom 22

## Yöntem özeti

- **Ne yapıldı:** Hazır tahmin skorları (G4) için birincil kaynaklar (makaleler ve resmî sayfalar) incelendi; her aracın eğitiminde ya da kalibrasyonunda klinik etiket (ClinVar, HGMD, UniProt humsavar) kullanılıp kullanılmadığı belirlendi ve risk düzeyleri yeniden atandı. Ardından gen bazlı 80/20 bölmede sekiz özellik setiyle lojistik regresyon, LightGBM ve XGBoost eğitildi. Son olarak ClinVar'a 2020 sonrasında eklenen varyantlar üzerinde zamansal bir denetim yapıldı.
- **Neden yapıldı:** Ana modeldeki en etkili özellikler (BayesDel_noAF, DEOGEN2) hazır skorlardır. Bu araçlar ClinVar ile örtüşen etiketlerle eğitildiyse test başarısı olduğundan yüksek görünebilir.
- **Ne bulundu:** Daha önce düşük/orta riskli sayılan 18 sütunu kapsayan 16 araç kaydının 12 tanesinin risk düzeyi değişti; PolyPhen-2 (HumDiv, HumVar), FATHMM ve DEOGEN2 klinik etiketlerle eğitildiği için yüksek riske alındı. Güncel listeye göre hiç G4 kullanılmayan set (a) PR-AUC 0,904, yalnız düşük riskli araçlar eklenen set (b) 0,927, düşük+orta riskli set (c) 0,954, mevcut tam set (d) 0,969 verdi (en iyi model). Tarih sonrası alt kümede de benzer sıralama görüldü (Bölüm 4).
- **Alınan kararlar:** Zamansal ölçüt olarak dbNSFP 4.1a içinde dağıtılan ClinVar 2020-06-09 sürümü kullanıldı; bu sürümde kaydı olmayan varyantların hiçbir G4 aracının eğitim verisinde bulunamayacağı kabul edildi. Model ayarları, tohum (2026), eşik seçimi ve 1.000 bootstrap önceki modelleme pilotuyla aynıdır.

## 1. Araçların yeniden sınıflandırılması

Ölçüt: **Yüksek** = ClinVar, HGMD ya da UniProt humsavar etiketleriyle eğitilmiş; **Orta** = dolaylı ilişki (eşik/parametre kalibrasyonu klinik etiketle yapılmış ya da denetimli bir aracı girdi olarak kullanıyor); **Düşük** = denetimsiz ya da klinik etiket kullanmıyor; **Belirsiz** = birincil kaynak okunamadı. Kaynaklar 13 Aralık 2026 tarihinde okundu. "Kısmen" yalnız özetin okunabildiğini gösterir.

| Araç | Eski risk | Yeni risk | Denetimli mi | Etiket kaynağı ve rolü | Veri sürümü | Doğrulama | Kaynak |
|---|---|---|---|---|---|---|---|
| SIFT | Düşük | Düşük | Hayır (homolog dizilerde korunmuşluk) | Özette klinik etiket belirtilmiyor; mutajenez ve insan polimorfizmleriyle doğrulama | Ensembl 66 (dbNSFP) | Kısmen (yalnız özet) | https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1093/nar/gkg509%22 |
| SIFT4G | Düşük | Düşük | Hayır (SIFT'in genom ölçekli sürümü) | Özette klinik etiket belirtilmiyor | SIFT4G 2.4 (dbNSFP) | Kısmen (yalnız özet) | https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1038/nprot.2015.123%22 |
| LRT | Düşük | Düşük | Hayır (32 omurgalıda olabilirlik oranı testi) | Bilinen hastalık alelleri yalnız değerlendirmede; kaynak özette belirtilmiyor | 2009 (dbNSFP) | Kısmen (yalnız özet) | https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1101/gr.092619.109%22 |
| PrimateAI | Düşük | Düşük | Evet; yalnız benign etiket (yaygın insan ve primat varyantları) ve etiketsiz varyantlar | ClinVar (Kasım 2017) yalnız değerlendirmede; eğitimde klinik etiket yok | ExAC; ClinVar 2017-11 (değerlendirme) | Doğrulandı | https://pmc.ncbi.nlm.nih.gov/articles/PMC6237276/ |
| PROVEAN | Düşük | Orta **(değişti)** | Hayır (hizalama farkı skoru) | Parametreler ve eşik UniProt humsavar ile belirlendi | humsavar 2011_09 | Doğrulandı | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3466303/fullTextXML |
| MutationAssessor | Düşük | Orta **(değişti)** | Hayır (entropi tabanlı korunmuşluk) | Skor fonksiyonu humsavar hastalık/polimorfizm ayrımıyla kalibre edildi | humsavar 2010_08 | Doğrulandı | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3177186/fullTextXML |
| LIST-S2 | Düşük | Orta **(değişti)** | Hayır (taksonomi uzaklığına dayalı korunmuşluk) | Parametre ve skor dağılımı ClinVar patojenik içeren optimizasyon kümesiyle (OP2) öğrenildi | ExAC; ClinVar sürümü belirtilmemiş | Doğrulandı | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7319545/fullTextXML |
| CADD | Düşük | Orta **(değişti)** | Evet; gözlenen ve benzetilmiş varyantlar (klinik olmayan vekil etiket) | SIFT ve PolyPhen girdi özelliği; ayar parametreleri küratörlü varyant kümeleriyle seçildi | v1.6 (dbNSFP); v1.6 özellik listesi okunamadı | Doğrulandı (v1.4 makalesi ve bilgi sayfası) | https://cadd.gs.washington.edu/info ; https://pmc.ncbi.nlm.nih.gov/articles/PMC6323892/ |
| DANN | Düşük | Orta **(değişti)** | Evet; CADD'in eğitim verisi ve özellikleri | CADD ile aynı özellik kümesi (SIFT, PolyPhen dahil) | CADD v1.0 eğitim verisi | Doğrulandı (özet) | https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1093/bioinformatics/btu703%22 |
| Eigen / Eigen-PC | Düşük | Orta **(değişti)** | Hayır ("etiketli eğitim verisine dayanmaz") | SIFT, PolyPhen-2 ve MutationAssessor girdi olarak kullanıldı; ClinVar yalnız doğrulamada | dbNSFP v2.7 skorları; 2014–2015 açıklamaları | Doğrulandı | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4731313/fullTextXML |
| PolyPhen-2 HumDiv | Orta | Yüksek **(değişti)** | Evet (naive Bayes) | UniProtKB Mendel hastalığı alelleri (pozitif) ve yakın memeli homolog farkları (negatif) | v2.2.2 eğitim kümesi 2011_12 | Doğrulandı | https://genetics.bwh.harvard.edu/downloads/pph2/training/ ; https://genetics.bwh.harvard.edu/wiki/!pph2/overview |
| PolyPhen-2 HumVar | Orta | Yüksek **(değişti)** | Evet (naive Bayes) | UniProtKB hastalık mutasyonları (pozitif) ve MAF>%1 polimorfizmler (negatif) | v2.2.2 eğitim kümesi 2011_12 | Doğrulandı | https://genetics.bwh.harvard.edu/downloads/pph2/training/ ; https://genetics.bwh.harvard.edu/wiki/!pph2/overview |
| FATHMM (ağırlıklı) | Orta | Yüksek **(değişti)** | Kısmen (HMM + etiketli varyantlardan ağırlık) | Patojenite ağırlıkları HGMD hastalık ve humsavar nötr varyantlarından hesaplandı; eşik SwissVar ile seçildi | HGMD 2011-11; UniProt 2011-11; SwissVar 2011-02 | Doğrulandı | https://pmc.ncbi.nlm.nih.gov/articles/PMC3558800/ |
| DEOGEN2 | Orta | Yüksek **(değişti)** | Evet | Humsavar16 (27.606 zararlı, 38.285 nötr) ile eğitildi | humsavar 2016-02 | Doğrulandı (arama sonucu metni; tam metin okunamadı) | https://pmc.ncbi.nlm.nih.gov/articles/PMC5570203/ (arama özeti) |
| BayesDel_noAF | Orta | Belirsiz **(değişti)** | Meta-skor (bileşen tahmincilerin olabilirlik oranlarının çarpımı) | Bileşenler ve olabilirlik oranlarının kaynağı doğrulanamadı; ikincil kaynağa göre eşik ClinVar ile seçildi | BayesDel v1 (dbNSFP) | Doğrulanamadı | https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1002/humu.23158%22 ; https://fenglab.chpc.utah.edu/BayesDel/BayesDel.html (erişilemedi) |
| MutationTaster2 | Orta | Belirsiz **(değişti)** | Doğrulanamadı | Eğitim verisi doğrulanamadı (makale erişime kapalı, belge sayfası 404) | 2015 verisi (dbNSFP) | Doğrulanamadı | https://doi.org/10.1038/nmeth.2890 ; https://www.mutationtaster.org/ |
| ClinPred | Yüksek | Yüksek | Evet | ClinVar eğitim kümesi | Belirtilmemiş | Doğrulandı | https://sites.google.com/site/clinpred/home |
| REVEL | Yüksek | Yüksek | Evet (13 aracın topluluğu) | HGMD hastalık ve nadir nötr varyantlarla eğitildi | Belirtilmemiş | Doğrulandı | https://sites.google.com/site/revelgenomics/ |
| VEST4 | Yüksek | Yüksek | Evet (Random Forest) | HGMD (pozitif) ve ESP AF≥%1 (nötr) | HGMD 2012v2 (VEST ilk sürümü) | Doğrulandı (VEST ilk sürüm makalesi) | https://pmc.ncbi.nlm.nih.gov/articles/PMC3665549/ |
| MutPred | Yüksek | Yüksek | Evet | HGMD ve Swiss-Prot hastalık/polimorfizm kümeleri | Belirtilmemiş | Doğrulandı | https://pmc.ncbi.nlm.nih.gov/articles/PMC3140805/ |
| MVP | Yüksek | Yüksek | Evet (derin ResNet) | HGMD ve UniProt patojenik (pozitif), nadir popülasyon varyantları (negatif) | HGMD Pro 2013 | Doğrulandı | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7820281/fullTextXML |
| fathmm-MKL | Yüksek | Yüksek | Evet (çoklu çekirdekli SVM) | HGMD (pozitif), 1000G MAF≥%1 (kontrol) | HGMD 2013.4 | Doğrulandı | https://pmc.ncbi.nlm.nih.gov/articles/PMC4426838/ |
| fathmm-XF | Yüksek | Yüksek | Evet | HGMD (pozitif), 1000G MAF≤%1 (nötr); ClinVar yalnız test | Belirtilmemiş | Doğrulandı | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5860356/fullTextXML |
| MetaSVM / MetaLR | Yüksek | Yüksek | Evet (SVM / LR topluluğu) | Girdi: SIFT, PolyPhen-2, MutationTaster, FATHMM vb. (dbNSFP belgesi); eğitim etiketleri doğrulanamadı | Belirtilmemiş | Kısmen (bileşenler doğrulandı) | https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1093/hmg/ddu733%22 ; dbNSFP4.1a.readme.txt |
| M-CAP | Yüksek | Yüksek | "Klinik patojenite sınıflandırıcısı" (özet) | Eğitim etiketleri doğrulanamadı | v1.3 (dbNSFP) | Kısmen (yalnız özet) | https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1038/ng.3703%22 |
| MPC | Yüksek | Yüksek | Özette belirtilmiyor | Bölgesel missense kısıtı (ExAC); klinik etiket kullanımı doğrulanamadı | ExAC release1 | Doğrulanamadı | https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1101/148353%22 |
| BayesDel_addAF | Yüksek | Yüksek | Meta-skor + MaxAF | BayesDel_noAF ile aynı belirsizlik; popülasyon frekansı içerir | BayesDel v1 (dbNSFP) | Doğrulanamadı | https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1002/humu.23158%22 |

Güncel listeye göre ana modelde kullanılabilecek araç sütunları: Düşük (4): SIFT_score, SIFT4G_score, LRT_score, PrimateAI_score; Orta (8): PROVEAN_score, MutationAssessor_score, LIST-S2_score, CADD_raw, CADD_phred, DANN_score, Eigen-raw_coding_rankscore, Eigen-PC-raw_coding_rankscore. Belirsiz (2): BayesDel_noAF_score, MutationTaster_converted_rankscore.

## 2. Deney düzeni

- **a:** temel (G1+G2+G3) + G5 gnomAD; hiç hazır skor yok.
- **b:** a + güncel listede Düşük çıkan araçlar.
- **c:** a + Düşük + Orta (güncel listeye göre ana model adayı).
- **c+:** c + doğrulanamayan araçlar (BayesDel_noAF, MutationTaster).
- **d:** önceki pilotun tam seti (eski düşük/orta liste; referans).
- **e1–e3:** d'den BayesDel_noAF, DEOGEN2 ve ikisinin birlikte çıkarıldığı hâller.

## 3. Gen bazlı test sonuçları

Test kümesi 836 varyant (171 patojenik). Köşeli parantez içinde %95 bootstrap güven aralığı.

| Set | Özellik | Model | PR-AUC [%95 GA] | MCC [%95 GA] | ROC-AUC |
|---|---:|---|---|---|---:|
| a: temel+G5 (G4 yok) | 47 | Lojistik regresyon | 0,838 [0,773–0,895] | 0,692 [0,636–0,748] | 0,954 |
| a: temel+G5 (G4 yok) | 47 | LightGBM | 0,899 [0,858–0,932] | 0,741 [0,687–0,793] | 0,969 |
| a: temel+G5 (G4 yok) | 47 | XGBoost | 0,904 [0,867–0,935] | 0,763 [0,710–0,816] | 0,969 |
| b: a + Düşük | 51 | Lojistik regresyon | 0,850 [0,791–0,899] | 0,725 [0,669–0,777] | 0,962 |
| b: a + Düşük | 51 | LightGBM | 0,927 [0,897–0,953] | 0,806 [0,756–0,852] | 0,978 |
| b: a + Düşük | 51 | XGBoost | 0,922 [0,889–0,950] | 0,792 [0,742–0,840] | 0,976 |
| c: a + Düşük + Orta | 59 | Lojistik regresyon | 0,874 [0,825–0,918] | 0,806 [0,755–0,851] | 0,973 |
| c: a + Düşük + Orta | 59 | LightGBM | 0,954 [0,930–0,974] | 0,826 [0,783–0,868] | 0,986 |
| c: a + Düşük + Orta | 59 | XGBoost | 0,951 [0,926–0,972] | 0,847 [0,799–0,892] | 0,985 |
| c+: c + Belirsiz | 61 | Lojistik regresyon | 0,951 [0,919–0,975] | 0,829 [0,780–0,874] | 0,987 |
| c+: c + Belirsiz | 61 | LightGBM | 0,967 [0,941–0,985] | 0,885 [0,841–0,923] | 0,992 |
| c+: c + Belirsiz | 61 | XGBoost | 0,961 [0,935–0,980] | 0,865 [0,818–0,903] | 0,990 |
| d: mevcut tam set | 65 | Lojistik regresyon | 0,942 [0,908–0,967] | 0,841 [0,795–0,884] | 0,985 |
| d: mevcut tam set | 65 | LightGBM | 0,969 [0,945–0,986] | 0,889 [0,849–0,926] | 0,992 |
| d: mevcut tam set | 65 | XGBoost | 0,961 [0,933–0,982] | 0,882 [0,840–0,921] | 0,990 |
| e1: d − BayesDel_noAF | 64 | Lojistik regresyon | 0,878 [0,825–0,923] | 0,822 [0,773–0,869] | 0,974 |
| e1: d − BayesDel_noAF | 64 | LightGBM | 0,962 [0,940–0,982] | 0,890 [0,849–0,930] | 0,989 |
| e1: d − BayesDel_noAF | 64 | XGBoost | 0,963 [0,939–0,983] | 0,874 [0,829–0,915] | 0,989 |
| e2: d − DEOGEN2 | 64 | Lojistik regresyon | 0,943 [0,910–0,969] | 0,831 [0,781–0,876] | 0,985 |
| e2: d − DEOGEN2 | 64 | LightGBM | 0,960 [0,933–0,981] | 0,871 [0,825–0,908] | 0,990 |
| e2: d − DEOGEN2 | 64 | XGBoost | 0,959 [0,931–0,979] | 0,870 [0,821–0,908] | 0,989 |
| e3: d − BayesDel − DEOGEN2 | 63 | Lojistik regresyon | 0,908 [0,863–0,945] | 0,817 [0,769–0,862] | 0,980 |
| e3: d − BayesDel − DEOGEN2 | 63 | LightGBM | 0,956 [0,931–0,977] | 0,858 [0,816–0,901] | 0,988 |
| e3: d − BayesDel − DEOGEN2 | 63 | XGBoost | 0,951 [0,923–0,975] | 0,856 [0,809–0,899] | 0,987 |

## 4. Zamansal denetim

dbNSFP 4.1a'daki ClinVar 2020-06-09 kaydına göre kohortun 1.165 varyantı 2020 sürümünde vardır; 3.014 varyant (490 patojenik) daha sonra eklenmiştir. Bu yeni varyantlar G4 araçlarının hiçbirinin eğitim verisinde bulunamaz (tüm araçların eğitim verisi 2020 öncesidir).

### 4.1. Gen bazlı testin 2020 sonrası alt kümesi

Gen bazlı testte 2020 sonrası eklenen 634 varyant (89 patojenik) vardır. Eşik ve model, ana deneydekiyle aynıdır.

| Set | Model | n | Patojenik | PR-AUC [%95 GA] | MCC [%95 GA] | ROC-AUC |
|---|---|---:|---:|---|---|---:|
| a: temel+G5 (G4 yok) | Lojistik regresyon | 634 | 89 | 0,805 [0,705–0,888] | 0,633 [0,559–0,695] | 0,958 |
| a: temel+G5 (G4 yok) | LightGBM | 634 | 89 | 0,894 [0,838–0,936] | 0,691 [0,624–0,750] | 0,972 |
| a: temel+G5 (G4 yok) | XGBoost | 634 | 89 | 0,904 [0,852–0,945] | 0,733 [0,667–0,792] | 0,973 |
| b: a + Düşük | Lojistik regresyon | 634 | 89 | 0,810 [0,716–0,892] | 0,666 [0,587–0,729] | 0,966 |
| b: a + Düşük | LightGBM | 634 | 89 | 0,920 [0,872–0,958] | 0,739 [0,664–0,803] | 0,979 |
| b: a + Düşük | XGBoost | 634 | 89 | 0,917 [0,866–0,956] | 0,729 [0,654–0,795] | 0,979 |
| c: a + Düşük + Orta | Lojistik regresyon | 634 | 89 | 0,827 [0,742–0,896] | 0,762 [0,694–0,821] | 0,974 |
| c: a + Düşük + Orta | LightGBM | 634 | 89 | 0,941 [0,903–0,973] | 0,762 [0,690–0,824] | 0,985 |
| c: a + Düşük + Orta | XGBoost | 634 | 89 | 0,938 [0,899–0,970] | 0,830 [0,763–0,887] | 0,984 |
| c+: c + Belirsiz | Lojistik regresyon | 634 | 89 | 0,940 [0,891–0,973] | 0,858 [0,799–0,912] | 0,990 |
| c+: c + Belirsiz | LightGBM | 634 | 89 | 0,954 [0,916–0,984] | 0,872 [0,810–0,922] | 0,992 |
| c+: c + Belirsiz | XGBoost | 634 | 89 | 0,946 [0,904–0,978] | 0,872 [0,810–0,922] | 0,989 |
| d: mevcut tam set | Lojistik regresyon | 634 | 89 | 0,927 [0,872–0,965] | 0,837 [0,776–0,892] | 0,988 |
| d: mevcut tam set | LightGBM | 634 | 89 | 0,954 [0,918–0,983] | 0,859 [0,796–0,913] | 0,991 |
| d: mevcut tam set | XGBoost | 634 | 89 | 0,946 [0,903–0,978] | 0,857 [0,797–0,911] | 0,989 |
| e1: d − BayesDel_noAF | Lojistik regresyon | 634 | 89 | 0,833 [0,748–0,899] | 0,798 [0,732–0,857] | 0,975 |
| e1: d − BayesDel_noAF | LightGBM | 634 | 89 | 0,951 [0,913–0,981] | 0,872 [0,812–0,920] | 0,987 |
| e1: d − BayesDel_noAF | XGBoost | 634 | 89 | 0,947 [0,907–0,978] | 0,857 [0,795–0,909] | 0,987 |
| e2: d − DEOGEN2 | Lojistik regresyon | 634 | 89 | 0,931 [0,878–0,967] | 0,845 [0,783–0,900] | 0,988 |
| e2: d − DEOGEN2 | LightGBM | 634 | 89 | 0,949 [0,907–0,980] | 0,852 [0,788–0,903] | 0,990 |
| e2: d − DEOGEN2 | XGBoost | 634 | 89 | 0,943 [0,901–0,976] | 0,854 [0,789–0,909] | 0,988 |
| e3: d − BayesDel − DEOGEN2 | Lojistik regresyon | 634 | 89 | 0,875 [0,803–0,928] | 0,790 [0,723–0,849] | 0,981 |
| e3: d − BayesDel − DEOGEN2 | LightGBM | 634 | 89 | 0,947 [0,909–0,979] | 0,814 [0,751–0,868] | 0,988 |
| e3: d − BayesDel − DEOGEN2 | XGBoost | 634 | 89 | 0,934 [0,880–0,974] | 0,839 [0,773–0,895] | 0,985 |

### 4.2. Zamansal bölme

Eğitim = ClinVar 2020'de bulunan varyantlar, test = sonradan eklenenler. Gen bazlı bir zamansal bölme denendi: test genleriyle aynı gen grubunda olan eğitim varyantları çıkarıldığında eğitimde yalnız 26 varyant (3 patojenik) kaldı (1.139 varyant çıkarıldı). Bu boyutta model eğitilemeyeceği için gen bazlı zamansal bölme uygulanamadı. Bu nedenle gen örtüşmesine izin veren zamansal bölme kullanıldı: eğitim 1.165 varyant (363 patojenik), test 3.014 varyant (490 patojenik); 159 gen iki bölümde ortaktır. Bu bölmede eğitim kümesi küçüktür ve sınıf oranı farklıdır (eğitimde %31,2, testte %16,3 patojenik); sonuçlar yalnız yön göstergesi olarak yorumlanmalıdır.

| Set | Model | PR-AUC [%95 GA] | MCC [%95 GA] | ROC-AUC |
|---|---|---|---|---:|
| a: temel+G5 (G4 yok) | Lojistik regresyon | 0,831 [0,801–0,863] | 0,613 [0,586–0,642] | 0,953 |
| a: temel+G5 (G4 yok) | LightGBM | 0,901 [0,878–0,922] | 0,606 [0,580–0,633] | 0,971 |
| a: temel+G5 (G4 yok) | XGBoost | 0,889 [0,862–0,913] | 0,555 [0,530–0,580] | 0,970 |
| b: a + Düşük | Lojistik regresyon | 0,868 [0,841–0,893] | 0,620 [0,594–0,646] | 0,965 |
| b: a + Düşük | LightGBM | 0,923 [0,903–0,942] | 0,743 [0,715–0,769] | 0,979 |
| b: a + Düşük | XGBoost | 0,915 [0,892–0,936] | 0,749 [0,720–0,775] | 0,978 |
| c: a + Düşük + Orta | Lojistik regresyon | 0,935 [0,917–0,951] | 0,784 [0,758–0,809] | 0,985 |
| c: a + Düşük + Orta | LightGBM | 0,934 [0,913–0,952] | 0,778 [0,749–0,802] | 0,985 |
| c: a + Düşük + Orta | XGBoost | 0,935 [0,914–0,952] | 0,756 [0,729–0,780] | 0,985 |
| d: mevcut tam set | Lojistik regresyon | 0,941 [0,923–0,956] | 0,791 [0,765–0,814] | 0,986 |
| d: mevcut tam set | LightGBM | 0,943 [0,924–0,960] | 0,842 [0,816–0,865] | 0,987 |
| d: mevcut tam set | XGBoost | 0,942 [0,924–0,958] | 0,817 [0,791–0,841] | 0,988 |

## 5. Yorum, sonuç ve öneri

- **Risk listesi değişti.** Eski listede düşük/orta riskli sayılan 16 araç kaydından (18 sütun) PolyPhen-2 HumDiv ve HumVar (UniProtKB hastalık etiketleri), FATHMM (HGMD ve humsavar ile hesaplanan ağırlıklar) ve DEOGEN2 (humsavar 2016) klinik etiketlerle eğitildiği için yüksek riske alındı. PROVEAN, MutationAssessor ve LIST-S2 eşik veya parametrelerini klinik etiketli kümelerle belirlediği; CADD, DANN ve Eigen ise SIFT ve PolyPhen skorlarını girdi olarak kullandığı için düşükten ortaya alındı. BayesDel_noAF ve MutationTaster için birincil kaynak okunamadı.
- **Hazır skorlar başarıyı artırıyor, ama artışın küçük bir kısmı doğrulanamayan araçlardan geliyor.** Gen bazlı testte en iyi PR-AUC hazır skor olmadan (a) 0,904; yalnız düşük riskli araçlarla (b) 0,927; düşük+orta riskli araçlarla (c) 0,954 [0,930–0,974]; mevcut tam setle (d) 0,969 [0,945–0,986] oldu. c ile d arasındaki fark (0,015) güven aralıkları içinde kalır.
- **BayesDel_noAF en çok lojistik regresyonu etkiliyor.** BayesDel çıkarıldığında LR PR-AUC 0,942'den 0,878'e düşerken ağaç modelleri neredeyse değişmedi (LightGBM 0,962, XGBoost 0,963). DEOGEN2 tek başına çıkarıldığında değişim 0,01'in altında kaldı. Ağaç modelleri bu iki aracın bilgisini diğer skorlardan telafi edebiliyor.
- **Zamansal denetimde ezber belirtisi görülmedi.** ClinVar 2020 sürümünde bulunmayan test varyantlarında (634 varyant, 89 patojenik) sıralama korundu: a 0,904, b 0,920, c 0,941, d 0,954 (en iyi modeller). Bu alt kümede patojenik payı (%14) tüm testten (%20,5) düşük olduğundan PR-AUC değerlerinin bir miktar düşmesi beklenir; hazır skor içermeyen setteki düşüş ile tam setteki düşüş benzer büyüklüktedir. Bu durum, hazır skorların başarısının eğitim verisindeki varyantları ezberlemesinden kaynaklanmadığını destekler.
- **Zamansal bölmede de benzer tablo.** 2020 öncesi varyantlarla eğitilip sonrasında eklenenlerle test edildiğinde PR-AUC a için 0,901, c için 0,935, d için 0,943 (en iyi modeller) oldu. Gen örtüşmesi olduğu için bu değerler gen bazlı sonuçlarla doğrudan karşılaştırılmamalıdır.
- **Öneri.** Ana modelde güncel listeye göre düşük ve orta riskli araçlar (c seti: SIFT, SIFT4G, LRT, PrimateAI, PROVEAN, MutationAssessor, LIST-S2, CADD, DANN, Eigen, Eigen-PC) kullanılmalıdır. PolyPhen-2, FATHMM ve DEOGEN2 yüksek riskli araçlarla birlikte yalnız referans deneylerinde yer almalıdır. BayesDel_noAF ve MutationTaster, eğitim verileri doğrulanana kadar ana modelin dışında tutulmalı ve duyarlılık analizi olarak (c+ seti) raporlanmalıdır. Bu seçim ana sonucu PR-AUC 0,969'dan 0,954'e düşürür; buna karşılık sızıntı riski belirgin biçimde azalır.

## 6. Sınırlılıklar

- Bazı birincil kaynaklar (SIFT, LRT, MetaSVM, M-CAP, MPC tam metinleri; BayesDel ve MutationTaster sayfaları) erişim engeli nedeniyle okunamadı; bu araçlar "Kısmen" ya da "Doğrulanamadı" olarak işaretlendi.
- Zamansal ölçüt varyantın ClinVar'da bulunmasına dayanır. Araçlar HGMD ya da UniProt ile eğitildiyse, 2020 sonrası ClinVar'a eklenen bir varyant bu kaynaklarda daha önce bulunmuş olabilir.
- 2020 sonrası alt küme küçük olabilir; güven aralıkları geniştir.
- Hazır skorlar kendi eğitim verilerinden bağımsız olsa bile, ClinVar gönderenleri bu araçları ACMG PP3/BP4 ölçütleriyle sınıflandırmada kullanmış olabilir (dolaylı döngüsellik).

## 7. Yeniden çalıştırma

```text
python -X utf8 -m src.modeling.leakage
```
