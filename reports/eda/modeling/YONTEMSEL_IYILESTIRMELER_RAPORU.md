# Yöntemsel iyileştirmeler raporu · Kromozom 22 pilotu

## Yöntem özeti

- **Ne yapıldı:** Pilot modelleme çalışması yayın düzeyinde değerlendirme ölçütleriyle genişletildi: (1) iki tür döngüsellik (dairesellik) için ayrı denetimler, (2) aynı gen bazlı test kümesinde tek tek patojenite araçlarıyla kıyas, (3) eşli bootstrap, DeLong testi ve çoklu karşılaştırma düzeltmesiyle istatistiksel karşılaştırma, (4) model skorunun ACMG/ClinGen PP3/BP4 kanıt düzeylerine kalibrasyonu, (5) iç içe gen gruplu çapraz doğrulama, (6) model kartı ve veri seti belgesi. Ek olarak sızıntı denetimindeki c ve d setleri kod düzeyinde yeniden denetlendi, CADD, DANN ve Eigen skorlarının dolaylı sızıntı olasılığı sınandı, ClinVar etiket kalitesi ve tekilleştirme incelendi, yanlış tahminler biyolojik açıdan analiz edildi ve SHAP açıklamalarının farklı bölmelerdeki kararlılığı ölçüldü.
- **Neden yapıldı:** Tek bir bölmeye ve tek bir ölçüte dayanan sonuçların iyimser olabilmesi, varyant sınıflandırma literatüründeki bilinen yanlılık kaynaklarının (döngüsellik) açıkça sınanması ve model çıktısının klinik varyant yorumlama çerçevesine (ACMG/AMP) nasıl bağlanabileceğinin gösterilmesi için.
- **Ne bulundu:** Yalnız genin eğitimdeki patojenik oranını kullanan bir referans model rastgele bölmede PR-AUC 0,780 elde etti; gen bazlı bölmede bu bilgi kullanılamadığından başarısı sınıf oranına (0,204) düştü. Model ise gen bazlı bölmede PR-AUC 0,961 korudu. Düşük/orta riskli en iyi tek araç (CADD_phred) PR-AUC 0,847 verdi. İç içe gen gruplu CV'de XGBoost PR-AUC 0,944 ± 0,030 bulundu. Model skorunun PP3 Destekleyici eşiği 0,472, BP4 Destekleyici eşiği 0,011 olarak hesaplandı.
- **Alınan kararlar:** Tüm kıyaslar aynı gen bazlı test kümesinde ve eşli olarak yapıldı. Çoklu karşılaştırmada aile bazında Holm (aile içi hata oranı) ve Benjamini–Hochberg (yanlış keşif oranı) düzeltmeleri birlikte raporlandı. ACMG kalibrasyonu, test bölümünün küçüklüğü nedeniyle iç içe CV'nin tüm kohortu kapsayan dış kat tahminleri üzerinde yapıldı. Sonuçlar kromozom 22 pilotuna aittir ve tasarım aşaması için yön gösterici niteliktedir.

## 1. Döngüsellik (dairesellik) denetimi

Grimm ve ark. [1], patojenite araçlarının değerlendirilmesinde iki tür döngüsellik tanımlar. **Tip 1:** değerlendirme varyantlarının aracın eğitim verisinde de bulunması. **Tip 2:** aynı gendeki varyantların çoğunlukla aynı sınıfta olması nedeniyle, modelin varyant düzeyinde değil gen düzeyinde bilgi öğrenip yüksek başarı göstermesi.

### 1.1. Tip 1

Tip 1 döngüsellik önceki sızıntı denetiminde ele alındı: hazır skorlar eğitim verisine göre risk sınıflarına ayrıldı, ana sette yalnız düşük/orta riskli araçlar tutuldu ve ClinVar'a 2020-06-09 sonrasında eklenen (araçların eğitim verisinde bulunamayacak) test varyantları ayrıca değerlendirildi. Ayarlı XGBoost bu alt kümede PR-AUC 0,956 [0,910–0,987] (n=440) verdi; tüm testteki değere (0,961) yakındır.

### 1.2. Tip 2: gen önsel referans modeli

Kohortta 350 genin 278'i (%79,4) yalnız tek sınıf içerir; bu genlerde 1.748 varyant (%41,8) bulunur. Tip 2 döngüselliğin büyüklüğünü ölçmek için hiçbir varyant özelliği kullanmayan bir **gen önsel** referans modeli kuruldu: bir test varyantının skoru, geninin eğitim bölümündeki (düzgünleştirilmiş) patojenik oranıdır; gen eğitimde yoksa genel oran kullanılır.

| Bölme | Model | PR-AUC | ROC-AUC | MCC |
|---|---|---:|---:|---:|
| Rastgele | Gen önsel (yalnız genin eğitimdeki patojenik oranı) | 0,780 | 0,918 | 0,648 |
| Rastgele | XGBoost (ana set) | 0,973 | 0,991 | 0,885 |
| Gen bazlı | Gen önsel (yalnız genin eğitimdeki patojenik oranı) | 0,204 | 0,500 | 0,000 |
| Gen bazlı | XGBoost (ana set) | 0,961 | 0,989 | 0,872 |

Test varyantları, genlerinin eğitimdeki durumuna göre ayrıldı:

| Bölme | Genin eğitimdeki durumu | n | Patojenik | XGBoost PR-AUC | XGBoost ROC-AUC | Gen önsel PR-AUC | Gen önsel ROC-AUC |
|---|---|---:|---:|---:|---:|---:|---:|
| Rastgele | iki sınıflı | 317 | 118 | 0,978 | 0,988 | 0,799 | 0,861 |
| Rastgele | tek sınıflı | 295 | 9 | 0,896 | 0,948 | 0,609 | 0,841 |
| Rastgele | görülmemiş | 15 | 1 | 1,000 | 1,000 | 0,067 | 0,500 |
| Gen bazlı | görülmemiş | 627 | 128 | 0,961 | 0,989 | 0,204 | 0,500 |
| Gen bazlı | testte iki sınıflı genler (gen içi ayrım) | 396 | 118 | 0,965 | 0,985 |  |  |

**Yorum:**

- Rastgele bölmede yalnız gen kimliğinden türetilen bilgi PR-AUC 0,780, ROC-AUC 0,918 sağlar. Bu, rastgele bölme sonuçlarının önemli bir kısmının gen düzeyindeki etiket dengesizliğinden gelebileceğini, yani tip 2 döngüselliğin bu veri setinde gerçek ve büyük olduğunu gösterir.
- Gen bazlı bölmede gen önsel modeli bilgi taşımaz (PR-AUC = sınıf oranı), buna karşın XGBoost PR-AUC 0,961 korur. Modelin başarısı gen kimliğinin ezberlenmesine dayanmaz; gen bazlı bölmenin ana değerlendirme protokolü olarak seçilmesi bu sonuçla desteklenir.
- Rastgele bölmede eğitimde tek sınıflı gene ait test varyantlarında model PR-AUC 0,896, iki sınıflı genlerde 0,978 verir. Gen bazlı testte iki sınıfı da içeren genlerle sınırlı alt kümede (gen içi ayrım; n=396) PR-AUC 0,965, ROC-AUC 0,985 bulundu; model aynı gen içinde patojenik ve benign varyantları da ayırabilmektedir.

### 1.3. Sızıntı denetiminin ek kontrolleri: c ve d setleri

Sızıntı denetiminde önerilen **c seti** (temel + G5 + düşük ve orta riskli hazır skorlar) ile **d seti** (önceki tam set) kod düzeyinde yeniden denetlendi. Sütun listeleri ve risk eşlemesi `reports/tables/modeling/leakage_check_columns.csv` dosyasındadır.

- c seti 59 sütundan, model hattındaki dönüşümlerden (eksiklik göstergeleri ve tek-sıcak kodlama) sonra 136 sütundan oluşur. Hem ham sütunlarda hem dönüştürülmüş sütunlarda PolyPhen-2, FATHMM, DEOGEN2, BayesDel, MutationTaster, REVEL, ClinPred, Meta*, M-CAP, MPC, VEST, MVP, MutPred adlarını ya da `_pred`, `rankscore`/`converted` türevlerini içeren **hiçbir sütun bulunmadı**; denetim bir sütun bulursa betik hata verecek biçimde yazıldı.
- Hiperparametre ayarında ve nihai modelde kullanılan ana set c seti ile birebir aynıdır (doğrulandı).
- **d seti temiz değildir:** yüksek riskli Polyphen2_HDIV_score, Polyphen2_HVAR_score, FATHMM_score, DEOGEN2_score ile belirsiz riskli MutationTaster_converted_rankscore, BayesDel_noAF_score sütunlarını içerir. d setinin sonuçları yalnız karşılaştırma amaçlıdır ve ana sonuç olarak kullanılmamalıdır.

**Zamansal alt kümede prevalans etkisi.** 2020 sonrası eklenen test varyantlarında patojenik oranı tüm testten düşüktür; PR-AUC prevalansa bağlı olduğundan alt kümeler arasındaki PR-AUC farkı yanıltıcı olabilir. Bu nedenle ROC-AUC, MCC, PR-AUC / prevalans oranı ve benign varyantları tüm testin prevalansına göre yeniden ağırlıklandırarak hesaplanan **prevalansa göre düzeltilmiş PR-AUC** birlikte verildi (sızıntı denetimi protokolü: gen bazlı 80/20, XGBoost).

| Set | Alt küme | n | Patojenik oranı | PR-AUC | PR-AUC / prevalans | Düzeltilmiş PR-AUC | ROC-AUC | MCC |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| a: temel+G5 (G4 yok) | tüm test | 836 | 0,205 | 0,904 | 4,42 | 0,904 | 0,969 | 0,763 |
| a: temel+G5 (G4 yok) | 2020 öncesi (ClinVar 2020-06-09'da var) | 202 | 0,406 | 0,980 | 2,41 | 0,951 | 0,988 | 0,827 |
| a: temel+G5 (G4 yok) | 2020 sonrası | 634 | 0,140 | 0,904 | 6,44 | 0,929 | 0,973 | 0,733 |
| a: temel+G5 (G4 yok) | 2020 sonrası ve UniProt/OMIM bağlantısı yok | 633 | 0,139 | 0,909 | 6,54 | 0,934 | 0,975 | 0,738 |
| b: a + Düşük | tüm test | 836 | 0,205 | 0,922 | 4,51 | 0,922 | 0,976 | 0,792 |
| b: a + Düşük | 2020 öncesi (ClinVar 2020-06-09'da var) | 202 | 0,406 | 0,993 | 2,45 | 0,983 | 0,995 | 0,909 |
| b: a + Düşük | 2020 sonrası | 634 | 0,140 | 0,917 | 6,53 | 0,940 | 0,979 | 0,729 |
| b: a + Düşük | 2020 sonrası ve UniProt/OMIM bağlantısı yok | 633 | 0,139 | 0,921 | 6,62 | 0,943 | 0,980 | 0,734 |
| c−: c − CADD/DANN/Eigen | tüm test | 836 | 0,205 | 0,930 | 4,55 | 0,930 | 0,979 | 0,817 |
| c−: c − CADD/DANN/Eigen | 2020 öncesi (ClinVar 2020-06-09'da var) | 202 | 0,406 | 0,994 | 2,45 | 0,985 | 0,996 | 0,860 |
| c−: c − CADD/DANN/Eigen | 2020 sonrası | 634 | 0,140 | 0,919 | 6,54 | 0,941 | 0,980 | 0,782 |
| c−: c − CADD/DANN/Eigen | 2020 sonrası ve UniProt/OMIM bağlantısı yok | 633 | 0,139 | 0,921 | 6,63 | 0,944 | 0,981 | 0,788 |
| c: a + Düşük + Orta | tüm test | 836 | 0,205 | 0,951 | 4,65 | 0,951 | 0,985 | 0,847 |
| c: a + Düşük + Orta | 2020 öncesi (ClinVar 2020-06-09'da var) | 202 | 0,406 | 0,997 | 2,46 | 0,993 | 0,998 | 0,862 |
| c: a + Düşük + Orta | 2020 sonrası | 634 | 0,140 | 0,938 | 6,68 | 0,956 | 0,984 | 0,830 |
| c: a + Düşük + Orta | 2020 sonrası ve UniProt/OMIM bağlantısı yok | 633 | 0,139 | 0,942 | 6,77 | 0,959 | 0,985 | 0,836 |
| c+: c + Belirsiz | tüm test | 836 | 0,205 | 0,961 | 4,70 | 0,961 | 0,990 | 0,865 |
| c+: c + Belirsiz | 2020 öncesi (ClinVar 2020-06-09'da var) | 202 | 0,406 | 1,000 | 2,46 | 1,000 | 1,000 | 0,843 |
| c+: c + Belirsiz | 2020 sonrası | 634 | 0,140 | 0,946 | 6,74 | 0,962 | 0,989 | 0,872 |
| c+: c + Belirsiz | 2020 sonrası ve UniProt/OMIM bağlantısı yok | 633 | 0,139 | 0,950 | 6,84 | 0,966 | 0,990 | 0,878 |
| d: mevcut tam set | tüm test | 836 | 0,205 | 0,961 | 4,70 | 0,961 | 0,990 | 0,882 |
| d: mevcut tam set | 2020 öncesi (ClinVar 2020-06-09'da var) | 202 | 0,406 | 0,999 | 2,46 | 0,998 | 0,999 | 0,910 |
| d: mevcut tam set | 2020 sonrası | 634 | 0,140 | 0,946 | 6,74 | 0,962 | 0,989 | 0,857 |
| d: mevcut tam set | 2020 sonrası ve UniProt/OMIM bağlantısı yok | 633 | 0,139 | 0,947 | 6,81 | 0,964 | 0,990 | 0,863 |

Prevalans düzeltmesinden sonra c setinin 2020 sonrası alt kümedeki PR-AUC değeri (0,956) tüm testteki değerden (0,951) düşük değil, biraz yüksektir; ROC-AUC da benzerdir. Bu nedenle ham PR-AUC'deki küçük düşüş büyük ölçüde prevalans farkıyla açıklanır; yeni varyantlarda belirgin bir başarı kaybı görülmez. 2020 öncesi alt kümede (n=202) ROC-AUC ve düzeltilmiş PR-AUC daha yüksektir; bu, araçların eski ClinVar varyantlarını görmüş olabileceği yönündeki beklentiyle uyumludur ancak bu alt küme küçüktür ve patojenik oranı farklıdır.

**Zamansal testin sınırlılığı.** ClinVar'a 2020 sonrasında eklenmiş olmak, varyantın daha önce HGMD ya da UniProt humsavar gibi başka kaynaklarda bulunmadığı anlamına gelmez; bu kaynaklarla eğitilmiş araçlar için zamansal test tam örtüşmesiz değildir. Kaba bir denetim olarak ClinVar kayıtlarındaki dış bağlantılar incelendi: kohortta 188 varyantın UniProtKB (humsavar VAR_ kimliği), 155 varyantın OMIM alel kaydı bağlantısı vardır; 2020 sonrası 634 test varyantından yalnız 0'ında UniProt ve 1'inde OMIM bağlantısı bulundu. Bu bağlantılara sahip varyantlar çıkarıldığında sonuçlar değişmedi (tablodaki son satırlar). HGMD lisanslı olduğundan doğrudan denetlenemedi; bu bir sınırlılık olarak kalır.

**c ve c− karşılaştırması.** CADD, DANN ve Eigen; birleşik skorlardır: CADD'in girdi özellikleri arasında SIFT ve PolyPhen-2 skorları da bulunur [12]; DANN, CADD'in eğitim verisi ve özellikleriyle eğitilmiştir; Eigen'in girdileri bu raporda ayrıca doğrulanmadı. PolyPhen-2 yüksek riskli kabul edildiğinden bu araçlar dolaylı bir sızıntı yolu olabilir. Bu nedenle c setinden CADD_raw, CADD_phred, DANN ve iki Eigen skoru çıkarılarak **c−** seti oluşturuldu. Tüm ölçütler aynı eşik kuralıyla (eğitim içi gen gruplu CV ile seçilen MCC-optimal eşik) hesaplandı; farklar (c − c−) için 2.000 örneklemeli eşli bootstrap %95 güven aralığı verildi.

| Model | Alt küme | Ölçüt | c | c− | Fark (c − c−) [%95 GA] |
|---|---|---|---:|---:|---|
| Lojistik regresyon | tüm test | PR-AUC | 0,874 | 0,901 | -0,027 [-0,056–-0,001] |
| Lojistik regresyon | tüm test | ROC-AUC | 0,973 | 0,973 | -0,000 [-0,005–0,005] |
| Lojistik regresyon | tüm test | MCC | 0,806 | 0,748 | 0,058 [0,019–0,098] |
| Lojistik regresyon | tüm test | Duyarlılık | 0,924 | 0,936 | -0,012 [-0,048–0,025] |
| Lojistik regresyon | tüm test | Özgüllük | 0,932 | 0,893 | 0,039 [0,022–0,058] |
| Lojistik regresyon | 2020 sonrası | PR-AUC | 0,827 | 0,878 | -0,052 [-0,103–-0,003] |
| Lojistik regresyon | 2020 sonrası | ROC-AUC | 0,974 | 0,974 | 0,000 [-0,008–0,009] |
| Lojistik regresyon | 2020 sonrası | MCC | 0,762 | 0,674 | 0,088 [0,040–0,139] |
| Lojistik regresyon | 2020 sonrası | Duyarlılık | 0,944 | 0,933 | 0,011 [-0,042–0,061] |
| Lojistik regresyon | 2020 sonrası | Özgüllük | 0,927 | 0,884 | 0,042 [0,024–0,063] |
| LightGBM | tüm test | PR-AUC | 0,954 | 0,939 | 0,015 [0,003–0,029] |
| LightGBM | tüm test | ROC-AUC | 0,986 | 0,980 | 0,006 [0,002–0,010] |
| LightGBM | tüm test | MCC | 0,826 | 0,835 | -0,009 [-0,038–0,022] |
| LightGBM | tüm test | Duyarlılık | 0,953 | 0,942 | 0,012 [-0,011–0,036] |
| LightGBM | tüm test | Özgüllük | 0,932 | 0,941 | -0,009 [-0,023–0,004] |
| LightGBM | 2020 sonrası | PR-AUC | 0,941 | 0,928 | 0,013 [-0,007–0,036] |
| LightGBM | 2020 sonrası | ROC-AUC | 0,985 | 0,979 | 0,006 [-0,000–0,013] |
| LightGBM | 2020 sonrası | MCC | 0,762 | 0,778 | -0,016 [-0,055–0,023] |
| LightGBM | 2020 sonrası | Duyarlılık | 0,955 | 0,955 | 0,000 [-0,033–0,032] |
| LightGBM | 2020 sonrası | Özgüllük | 0,923 | 0,930 | -0,007 [-0,022–0,009] |
| XGBoost | tüm test | PR-AUC | 0,951 | 0,930 | 0,020 [0,004–0,040] |
| XGBoost | tüm test | ROC-AUC | 0,985 | 0,979 | 0,006 [0,001–0,012] |
| XGBoost | tüm test | MCC | 0,847 | 0,817 | 0,030 [-0,003–0,064] |
| XGBoost | tüm test | Duyarlılık | 0,860 | 0,860 | 0,000 [-0,037–0,036] |
| XGBoost | tüm test | Özgüllük | 0,974 | 0,961 | 0,014 [0,003–0,025] |
| XGBoost | 2020 sonrası | PR-AUC | 0,938 | 0,919 | 0,020 [-0,005–0,049] |
| XGBoost | 2020 sonrası | ROC-AUC | 0,984 | 0,980 | 0,004 [-0,003–0,013] |
| XGBoost | 2020 sonrası | MCC | 0,830 | 0,782 | 0,048 [-0,006–0,099] |
| XGBoost | 2020 sonrası | Duyarlılık | 0,888 | 0,876 | 0,011 [-0,048–0,067] |
| XGBoost | 2020 sonrası | Özgüllük | 0,969 | 0,954 | 0,015 [0,002–0,028] |

Ayarlı nihai XGBoost (gen bazlı 70/15/15) ile: ana set PR-AUC 0,961, MCC 0,872; CADD/DANN/Eigen çıkarılınca PR-AUC 0,943, MCC 0,823. 2020 sonrası alt kümede sırasıyla 0,956 ve 0,925.

| Hedef skor | G1–G3 ile açıklanan varyans (doğrusal, R²) | G1–G3 ile açıklanan varyans (ağaç, R²) | En ilişkili G1 özelliği (Spearman) | Tek başına ROC-AUC |
|---|---:|---:|---|---:|
| CADD_phred | 0,825 | 0,862 | phyloP100way_vertebrate (0,872) | 0,951 |
| DANN_score | 0,419 | 0,493 | phyloP100way_vertebrate (0,699) | 0,863 |
| Eigen-raw_coding_rankscore | 0,805 | 0,861 | phyloP100way_vertebrate (0,857) | 0,937 |

SHAP paylarında CADD/DANN/Eigen çıkarıldığında en çok pay kazanan özellikler: `PROVEAN_score` (+5,6 puan), `phyloP100way_vertebrate` (+3,1 puan), `SIFT_score` (+2,7 puan), `SIFT4G_score` (+2,6 puan), `GERP++_RS` (+2,2 puan). Korunmuşluk grubunun (G1) payı %8,4'den %16,4'e çıktı.

**Yorum (temkinli):** Performans düşüşü kendiliğinden sızıntı kanıtı sayılmamalıdır; bu araçlar gerçek biyolojik bilgi taşıyor olabilir. Ayırt etmek için üç yardımcı kanıt incelendi:

1. **Alt kümeler arası tutarlılık:** Sızıntı olsaydı, araçların eğitim verisinde bulunamayacak 2020 sonrası varyantlarda düşüşün daha küçük olması beklenirdi. XGBoost'ta PR-AUC farkı tüm testte 0,020, 2020 sonrası alt kümede 0,020'dir; yani düşüş yeni varyantlarda küçülmemiştir.
2. **Örtüşme:** CADD'in test bölümündeki varyansının %86 kadarı yalnız G1–G3 (korunmuşluk, amino asit, bağlam) özellikleriyle açıklanabilmektedir; CADD büyük ölçüde korunmuşluk bilgisini özetler. CADD çıkarıldığında modelin korunmuşluk özelliklerine ve SIFT/PROVEAN gibi düşük riskli araçlara yönelmesi bununla tutarlıdır.
3. **Ölçüt deseni:** Ağaç modellerinde fark esas olarak ROC-AUC, PR-AUC ve özgüllükte görülür, duyarlılık değişmez; lojistik regresyonda ise c− PR-AUC açısından daha iyi, MCC ve özgüllük açısından daha kötüdür. Bu karışık desen tek yönlü bir sızıntı etkisinden çok, birbiriyle ilişkili özelliklerin farklı modellerce farklı kullanılmasına işaret eder.

**Sonuç: ayırt edilemedi; mevcut kanıtlar sızıntıdan çok biyolojik bilgi yönündedir.** Farklar küçüktür (PR-AUC 0,01–0,02) ve 2020 sonrası alt kümede güven aralıkları sıfırı kapsar. Ana sette CADD/DANN/Eigen tutulmaya devam edilmiş, c− seti duyarlılık analizi olarak raporlanmıştır. HGMD ile doğrudan örtüşme denetimi yapılamadığı için kesin hüküm verilmemiştir.

## 2. ClinVar etiket kalitesi ve tekilleştirme denetimi

Yeni veri indirilmeden nihai kohort üzerinde etiket kalitesi ve tekrar eden kayıtlar denetlendi. Model başarısı, iç içe CV'nin dış kat tahminleriyle (her varyant, kendi geni eğitimde bulunmayan bir modelle tahmin edilmiş) alt gruplara göre hesaplandı.

### 2.1. Tekilleştirme

- Varyant anahtarı (kromozom:konum:referans:alternatif) tekildir; yinelenen anahtar sayısı 0.
- Aynı konumda birden fazla alternatif alel: 118 konum (244 varyant); bunların 3'ünde aleller farklı etiket taşır. Farklı aleller farklı amino asit değişimi oluşturduğundan bu kayıtlar ayrı örnek olarak tutuldu.
- Aynı protein değişimine (gen + konum + referans/alternatif amino asit) giden farklı nükleotit varyantları: 15 protein değişimi (30 varyant). Bunların hiçbirinde etiket çelişkisi yoktur (0). Gen bazlı bölmede bu grupların hiçbiri farklı bölümlere düşmez (0), çünkü aynı gendeki tüm varyantlar aynı bölümdedir. **Rastgele bölmede ise 10 grup eğitim ve test arasında bölünmüştür**; aynı protein değişiminin eğitimde görülmesi rastgele bölme sonuçlarını iyimserleştiren ek bir sızıntı yoludur ve gen bazlı bölmenin tercih edilmesini destekler.

### 2.2. Etiket güveni

| ClinVar sınıflaması | 1 yıldız | 2 yıldız | 3 yıldız |
|---|---:|---:|---:|
| Benign | 173 | 355 | 3 |
| Benign/Likely benign | 0 | 397 | 0 |
| Likely benign | 2.112 | 284 | 2 |
| Likely pathogenic | 401 | 68 | 11 |
| Pathogenic | 112 | 68 | 2 |
| Pathogenic/Likely pathogenic | 0 | 191 | 0 |

| Değişken | Grup | n | Patojenik oranı | PR-AUC | ROC-AUC | MCC | Duyarlılık | Özgüllük |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Etiket kesinliği | karma (B/LB, P/LP) | 588 | 0,325 | 0,979 | 0,989 | 0,857 | 0,827 | 0,990 |
| Etiket kesinliği | kesin | 713 | 0,255 | 0,955 | 0,987 | 0,867 | 0,929 | 0,955 |
| Etiket kesinliği | olası | 2.878 | 0,167 | 0,914 | 0,981 | 0,824 | 0,904 | 0,957 |
| İnceleme yıldızı | 1 yıldız | 2.798 | 0,183 | 0,919 | 0,981 | 0,825 | 0,926 | 0,947 |
| İnceleme yıldızı | ≥2 yıldız | 1.381 | 0,246 | 0,972 | 0,990 | 0,873 | 0,841 | 0,990 |
| Gönderici sayısı | 1 gönderici | 2.601 | 0,171 | 0,914 | 0,981 | 0,817 | 0,926 | 0,946 |
| Gönderici sayısı | ≥2 gönderici | 1.578 | 0,258 | 0,969 | 0,989 | 0,876 | 0,855 | 0,987 |

"Olası" (likely) etiketli varyantlar kohortun çoğunluğunu oluşturur. Bu gruplar arasında ROC-AUC değerleri birbirine yakındır (0,981–0,989); PR-AUC farkı büyük ölçüde patojenik oranı farkından kaynaklanır. Tek yıldızlı ve tek göndericili kayıtlarda MCC daha düşüktür (0,825 ve 0,817; ≥2 yıldızda 0,873). Bu, etiket gürültüsünün düşük güvenli kayıtlarda daha fazla olabileceğiyle uyumludur (bkz. Bölüm 7: yanlış pozitiflerin çoğu tek göndericili "Likely benign" kayıtlardır).

### 2.3. VUS ve çelişkili kayıtların dışlanması (betimsel)

Tüm ClinVar arşivinde 2.325.189 kayıt belirsiz önemli (VUS), 176.720 kayıt çelişkili sınıflandırma nedeniyle; 240.198 kayıt etiketsiz olduğu için dışarıda bırakıldı; uygun kayıt sayısı 1.544.531'dir. Kromozom 22'de yıldız eşiğine göre aday sayısı: 0 yıldız 33.080 (%11,0 patojenik), ≥1 yıldız 32.101 (%10,4), ≥2 yıldız 9.256 (%13,3). VUS ve çelişkili kayıtların dışlanması etiketleri güvenilir kılar, ancak modelin en çok ihtiyaç duyulan zor varyantlar üzerinde sınanmamasına yol açar; model başarısı "kolay" (uzlaşılmış) varyantlar için geçerlidir. Bu bir seçim yanlılığıdır ve sınırlılık olarak raporlanır.

## 3. Tek araçlarla kıyas

Tüm araçlar ve model aynı gen bazlı test bölümünde değerlendirildi. Aracın skoru eksik olan varyantlar o aracın satırından çıkarıldı; adil kıyas için modelin aynı alt kümedeki başarısı da verildi. Skor yönü yalnız eğitim bölümünde belirlendi. MCC iki eşikle hesaplandı: eğitim bölümünde MCC en yüksek olacak biçimde seçilen eşik ve varsa Pejaver ve ark. [2] tarafından yayımlanan PP3 Destekleyici alt sınırı. Yüksek veya belirsiz sızıntı riskli araçlar (ClinVar/HGMD benzeri klinik etiketlerle eğitilmiş) **yalnız referans** olarak gösterildi; bu araçların başarısı test varyantlarını eğitimde görmüş olabilecekleri için iyimser olabilir.

| Araç | Sızıntı riski | Kapsam | PR-AUC | ROC-AUC | MCC (eğitim eşiği) | Yayımlanmış PP3 eşiği | MCC (yayımlanmış eşik) | Model PR-AUC (aynı alt küme) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| ClinPred_score (referans) | Yüksek | %87,4 | 0,973 | 0,994 | 0,888 |  |  | 0,975 |
| BayesDel_noAF_score (referans) | Belirsiz | %87,7 | 0,941 | 0,980 | 0,815 | 0,130 | 0,766 | 0,975 |
| VEST4_score (referans) | Yüksek | %95,9 | 0,901 | 0,961 | 0,770 | 0,764 | 0,781 | 0,961 |
| REVEL_score (referans) | Yüksek | %99,2 | 0,883 | 0,951 | 0,723 | 0,644 | 0,706 | 0,961 |
| CADD_phred | Orta | %100,0 | 0,847 | 0,961 | 0,750 | 25,300 | 0,726 | 0,961 |
| M-CAP_score (referans) | Yüksek | %76,9 | 0,840 | 0,941 | 0,723 |  |  | 0,961 |
| Polyphen2_HVAR_score (referans) | Yüksek | %71,9 | 0,804 | 0,941 | 0,695 | 0,978 | 0,586 | 0,976 |
| LIST-S2_score | Orta | %98,7 | 0,772 | 0,917 | 0,667 |  |  | 0,961 |
| PROVEAN_score | Orta | %86,8 | 0,756 | 0,897 | 0,618 |  |  | 0,976 |
| MutationAssessor_score | Orta | %67,9 | 0,753 | 0,882 | 0,552 |  |  | 0,976 |
| phyloP100way_vertebrate | Düşük (korunmuşluk, G1) | %100,0 | 0,733 | 0,917 | 0,633 | 7,367 | 0,569 | 0,961 |
| MetaLR_score (referans) | Yüksek | %99,2 | 0,673 | 0,905 | 0,470 |  |  | 0,961 |
| MPC_score (referans) | Yüksek | %69,1 | 0,630 | 0,863 | 0,446 | 1,360 | 0,268 | 0,976 |
| SIFT4G_score | Düşük | %94,3 | 0,609 | 0,868 | 0,548 |  |  | 0,961 |
| DANN_score | Orta | %99,8 | 0,549 | 0,870 | 0,514 |  |  | 0,961 |
| SIFT_score | Düşük | %86,8 | 0,512 | 0,848 | 0,529 | 0,001 | 0,438 | 0,976 |
| PrimateAI_score | Düşük | %85,2 | 0,483 | 0,835 | 0,502 | 0,790 | 0,221 | 0,961 |
| FATHMM_score (referans) | Yüksek | %83,7 | 0,390 | 0,785 | 0,158 | -4,140 | -0,005 | 0,976 |

![Tek araçlar](../../figures/modeling/12_single_tools_pr.png)

*Model ve seçilmiş araçların PR eğrileri; kesikli çizgi yüksek/belirsiz sızıntı riskli araçlardır.*

**Yorum:** Model, düşük/orta riskli tüm tek araçları açık farkla geçer (en iyisi CADD_phred: PR-AUC 0,847). Klinik etiketle eğitilmiş referans araçlardan ClinPred, sızıntı riskine rağmen modele yakın başarı verir; bu araçların ClinVar varyantlarını eğitimde görmüş olabileceği hatırlanmalıdır. Yayımlanmış PP3 eşikleri MCC için değil kanıt gücü için seçildiğinden MCC değerleri eğitimde seçilen eşiklere göre düşüktür; FATHMM için yayımlanmış eşiğin dbNSFP 4.1a'daki FATHMM skoruyla uyumsuz olduğu (MCC ≈ 0) görülmüştür, bu nedenle o satır yorumlanmamalıdır. phyloP satırında Pejaver ve ark. tarafından kullanılan phyloP sürümünün 100 omurgalı hizalaması olduğu varsayılmıştır.

## 4. İstatistiksel karşılaştırmalar

Karşılaştırmalar aynı test varyantları üzerinde eşli yapıldı. PR-AUC ve MCC farkları için 2.000 örneklemeli eşli yüzdelik bootstrap (her örneklemede iki skor aynı varyantlarla hesaplanır; MCC eşikleri sabit), ROC-AUC farkı için DeLong testi [5] (Sun ve Xu [6] hızlı algoritması) kullanıldı. Bootstrap p değeri, farkın 0'ın karşı tarafında kalan örnekleme oranının iki katıdır. Tüm karşılaştırmalar tek aile kabul edilip Holm [7] ve Benjamini–Hochberg [8] düzeltmeleri uygulandı. Tek araç karşılaştırmaları, aracın skoru bulunan alt kümede yapıldı.

| Karşılaştırma | n | ΔPR-AUC [%95 GA] | p (Holm) | ΔMCC [%95 GA] | p (Holm) | ΔROC-AUC | DeLong p (Holm) |
|---|---:|---|---:|---|---:|---:|---:|
| XGBoost − LightGBM | 627 | -0,003 [-0,011–0,006] | 0,512 | -0,017 [-0,046–0,012] | 0,251 | 0,001 | 0,693 |
| XGBoost − Random Forest | 627 | 0,024 [0,001–0,051] | 0,078 | -0,021 [-0,045–0,002] | 0,170 | 0,002 | 0,693 |
| XGBoost − Lojistik regresyon | 627 | 0,067 [0,038–0,104] | 0,006 | 0,057 [0,021–0,095] | 0,006 | 0,014 | 0,001 |
| ana set − temel | 627 | 0,181 [0,123–0,245] | 0,006 | 0,267 [0,209–0,325] | 0,006 | 0,061 | <0,001 |
| ana set − temel+G4 | 627 | 0,094 [0,055–0,141] | 0,006 | 0,122 [0,063–0,185] | 0,006 | 0,032 | <0,001 |
| ana set − temel+G5 | 627 | 0,060 [0,034–0,092] | 0,006 | 0,078 [0,029–0,131] | 0,006 | 0,017 | 0,002 |
| XGBoost − CADD_phred | 627 | 0,114 [0,063–0,171] | 0,006 | 0,145 [0,084–0,209] | 0,006 | 0,028 | <0,001 |
| XGBoost − REVEL_score | 622 | 0,078 [0,042–0,119] | 0,006 | 0,165 [0,088–0,242] | 0,006 | 0,038 | 0,001 |
| XGBoost − BayesDel_noAF_score | 550 | 0,035 [0,005–0,071] | 0,078 | 0,149 [0,082–0,220] | 0,006 | 0,013 | 0,037 |
| XGBoost − PrimateAI_score | 534 | 0,479 [0,398–0,546] | 0,006 | 0,640 [0,543–0,737] | 0,006 | 0,152 | <0,001 |
| XGBoost − Polyphen2_HVAR_score | 451 | 0,172 [0,105–0,246] | 0,006 | 0,322 [0,242–0,410] | 0,006 | 0,051 | <0,001 |
| XGBoost − SIFT_score | 544 | 0,463 [0,376–0,539] | 0,006 | 0,477 [0,388–0,570] | 0,006 | 0,145 | <0,001 |
| XGBoost − PROVEAN_score | 544 | 0,220 [0,147–0,294] | 0,006 | 0,298 [0,219–0,374] | 0,006 | 0,096 | <0,001 |

Benjamini–Hochberg düzeltmeli p değerleri `reports/tables/modeling/methods_paired_tests.csv` dosyasındadır.

**Yorum:**

- XGBoost ile LightGBM ve Random Forest arasındaki farklar Holm düzeltmesinden sonra anlamlı değildir (ΔPR-AUC sırasıyla -0,003 ve 0,024; Random Forest için Benjamini–Hochberg p 0,038); ağaç tabanlı modeller bu veri boyutunda pratikte eşdeğer kabul edilmelidir. Lojistik regresyona göre fark tüm ölçütlerde anlamlıdır.
- Ana özellik seti; temel set, temel+G4 ve temel+G5 setlerinden anlamlı olarak daha iyidir. Bu, hem hazır skorların (G4) hem gnomAD özelliklerinin (G5) birbirini tamamlayan bilgi taşıdığını gösterir (AS1).
- Model, karşılaştırılan tüm tek araçlardan MCC ve ROC-AUC açısından anlamlı olarak daha iyidir. PR-AUC'de BayesDel noAF ile fark (Δ 0,035) Holm düzeltmesinden sonra anlamlı değildir (p 0,078; Benjamini–Hochberg ile 0,031). BayesDel noAF belirsiz riskli bir meta-skordur ve ana sette yer almaz.
- Bootstrap ile elde edilebilecek en küçük p değeri 1/2.000 olduğundan, Holm düzeltmesi sonrası en küçük değerler 0,006 düzeyinde kalır; anlamlılık yorumunda güven aralıkları esas alınmalıdır.

## 5. ACMG/ClinGen PP3/BP4 kalibrasyonu

ACMG/AMP yönergelerinde [4] hesaplamalı kanıt PP3 (patojenite lehine) ve BP4 (benign lehine) ölçütleriyle kullanılır. Tavtigian ve ark. [3] bu ölçütleri Bayesçi bir çerçeveye oturtmuş; Pejaver ve ark. [2] da araç skorlarını bu çerçevedeki kanıt düzeylerine dönüştüren **yerel sonsal olasılık** yöntemini önermiştir. Aynı yöntem model skoruna uygulandı:

- Önsel patojenite olasılığı 0.0441 alındı [2]. Kanıt düzeyleri için olabilirlik oranları Destekleyici 2,406, Orta 5,790, Güçlü 33,53, Çok güçlü 1.124; karşılık gelen sonsal olasılıklar PP3 için 0,0999 / 0,2108 / 0,6073 / 0,9811'dir [2, Tablo 1].
- Her skor değeri çevresinde en az 100 varyant içeren en dar simetrik pencere seçildi ve pencere içindeki patojenik/benign sayılarından sonsal olasılık hesaplandı. Benign sayıları, etkin patojenik oranı önsel olasılığa eşit olacak biçimde ağırlıklandırıldı [2].
- Belirsizlik 10.000 bootstrap örneklemesiyle tahmin edildi; PP3 için tek yönlü %95 alt sınır, BP4 için üst sınır kullanıldı. Eşik, bu sınırın ilgili düzeyi o değerden itibaren tüm skorlarda sağladığı ilk skor değeridir. Pencere sınırları ana veriden belirlenip bootstrap örneklemelerinde sabit tutuldu (Pejaver ve ark.'ndan farklı olarak; hesaplama kolaylığı için).
- Skorlar iç içe CV'nin dış kat tahminleridir (4.179 varyant; her varyant, kendi geni eğitimde hiç görülmemiş bir modelle tahmin edilmiştir).
- Yöntemin uygulanışını denetlemek için aynı işlem REVEL skoruna uygulanıp yayımlanmış REVEL eşikleriyle karşılaştırıldı.

| Kanıt | Düzey | Sonsal eşik | Model eşiği | REVEL (bu veri) | REVEL (yayımlanmış [2]) |
|---|---|---:|---:|---:|---:|
| PP3 | Destekleyici | 0,0999 | ≥ 0,472 | ≥ 0,596 | ≥ 0,644 |
| BP4 | Destekleyici | 0,9812 | ≤ 0,011 | ≤ 0,199 | ≤ 0,290 |
| PP3 | Orta | 0,2108 | ≥ 0,717 | ≥ 0,676 | ≥ 0,773 |
| BP4 | Orta | 0,9921 | ≤ 0,001 | ≤ 0,026 | ≤ 0,183 |
| PP3 | Güçlü | 0,6074 | ≥ 0,973 | ≥ 0,856 | ≥ 0,932 |
| BP4 | Güçlü | 0,9986 | – | – | ≤ 0,016 |
| PP3 | Çok güçlü | 0,9811 | – | – | – |
| BP4 | Çok güçlü | 1,0000 | – | – | ≤ 0,003 |

BP4 satırındaki sonsal eşik benign olma olasılığıdır. "–": ilgili düzeye ulaşılamadı ya da veri boyutu bu düzeyi çözmeye yetmez. 100 varyantlık bir pencerede karşı sınıftan tek bir varyant bile sonsal olasılığı sınırlar; bu veri boyutunda PP3 Çok güçlü (0,9811) ve BP4 Güçlü/Çok güçlü düzeyleri ilke olarak çözülemez ve raporlanmadı. BP4 Orta eşiği, penceresinde hiç patojenik varyant bulunmayan skorlara karşılık gelir; bu nedenle temkinle yorumlanmalıdır.

| Kanıt | Düzey | Varyant sayısı | Tüm varyantlar içinde | Patojeniklerin payı | Benignlerin payı |
|---|---|---:|---:|---:|---:|
| PP3 | Destekleyici | 94 | %2,2 | %6,2 | %1,2 |
| PP3 | Orta | 429 | %10,3 | %44,2 | %1,6 |
| PP3 | Güçlü | 336 | %8,0 | %38,0 | %0,4 |
| BP4 | Destekleyici | 1.382 | %33,1 | %1,1 | %41,3 |
| BP4 | Orta | 1.268 | %30,3 | %0,0 | %38,1 |

![Yerel sonsal](../../figures/modeling/13_acmg_local_posterior.png)

*Yerel sonsal olasılık eğrileri, tek yönlü %95 sınırlar ve kanıt düzeylerine karşılık gelen sonsal olasılıklar.*

**Yorum:** Patojenik varyantların %88,4'i en az PP3 Destekleyici, benign varyantların %79,4'i en az BP4 Destekleyici düzeyinde kanıt alır; patojeniklerin PP3 aralıklarında, benignlerin BP4 aralıklarında toplanması beklenen davranıştır. Bu veri kümesi küçük olduğundan (yaklaşık 4.179 varyant; Pejaver ve ark. daha büyük bir ClinVar kümesi ve gnomAD nadir varyantlarıyla çalışmıştır) bootstrap sınırları geniştir ve özellikle Güçlü / Çok güçlü düzeyleri belirsizdir. REVEL için bu veriden elde edilen eşiklerin yayımlanmış eşiklerle karşılaştırılması, uygulamanın kabaca doğru çalıştığını ve farkların veri kümesi farkından kaynaklandığını değerlendirmeye yarar. Bu eşikler klinik kullanım için değil, yöntemin tasarım raporunda nasıl uygulanacağının gösterimi içindir; tüm genom verisinde ve bağımsız bir kalibrasyon kümesinde yeniden hesaplanmalıdır.

## 6. İç içe gen gruplu çapraz doğrulama

Tek bir eğitim/doğrulama/test bölmesine dayalı hiperparametre seçimi, seçim ve değerlendirmenin aynı küçük veriye dayanması nedeniyle iyimser ya da değişken olabilir [9]. Bu nedenle iç içe çapraz doğrulama uygulandı: dış döngüde tüm kohort gen gruplarına göre sınıf oranı korunarak 5 kata ayrıldı; her dış eğitim bölümünde Optuna (TPE) ile 25 deneme, 3 katlı gen gruplu iç CV'nin ortalama PR-AUC değerine göre yapıldı. Sınıf eşiği iç CV tahminlerinde MCC en yüksek olacak biçimde seçildi; dış test katı yalnız bir kez kullanıldı. Ayarsız satırlar aynı dış katlarda önceki pilotun varsayılan parametreleriyle elde edildi.

| Model | Ayar | Dış kat PR-AUC (ort. ± std) | Dış kat MCC (ort. ± std) | Dış kat ROC-AUC (ort.) | Süre (sn) |
|---|---|---|---|---:|---:|
| Lojistik regresyon | ayarlı | 0,922 ± 0,047 | 0,821 ± 0,048 | 0,980 | 30 |
| Lojistik regresyon | ayarsız | 0,928 ± 0,034 | 0,814 ± 0,050 | 0,981 | 4 |
| XGBoost | ayarlı | 0,944 ± 0,030 | 0,844 ± 0,048 | 0,985 | 610 |
| XGBoost | ayarsız | 0,951 ± 0,024 | 0,860 ± 0,038 | 0,986 | 27 |

| Değerlendirme | XGBoost PR-AUC | XGBoost MCC |
|---|---|---|
| Tek gen bazlı bölme (test, bir kez) | 0,961 [0,936–0,983] | 0,872 [0,823–0,917] |
| 5 tekrarlı gen bazlı bölme (ayar sabit) | 0,953 ± 0,006 | 0,872 ± 0,007 |
| İç içe gen gruplu CV (ayar her katta yeniden) | 0,944 ± 0,030 | 0,844 ± 0,048 |

**Yorum:** İç içe CV'de ayarlı XGBoost PR-AUC 0,944 ± 0,030, ayarsız 0,951 ± 0,024 verdi. Tek bölme sonucu ile iç içe CV sonucu birbirine yakındır; bu, tek bölmede bildirilen başarının şans eseri iyimser bir bölmeden kaynaklanmadığını gösterir. İç içe CV'de de ayarın kazancı küçüktür; bu bulgu hiperparametre ayarı raporundaki sonucu destekler.

## 7. Yanlış tahminlerin biyolojik analizi

Nihai modelin gen bazlı testteki tüm hataları (18 yanlış pozitif, 9 yanlış negatif) gen, protein değişimi, amino asit sınıfı değişimi, InterPro protein alanı (dbNSFP 4.1a), korunmuşluk, gnomAD frekansı, ClinVar inceleme durumu ve en büyük SHAP katkılarıyla incelendi (`deep_error_biology.csv`). Tabloda **kanıt** (veriden okunan) ve **olası açıklama** (yorum; spekülatif olanlar işaretli) ayrı sütunlardadır.

| Sonuç | Gen | Protein | Amino asit sınıfı | Alan | phyloP | CADD | gnomAD AF | Yıldız / gönderici | ClinVar | Skor | Kanıt | Olası açıklama |
|---|---|---|---|---|---:|---:|---:|---|---|---:|---|---|
| FN | CYB5R3 | p.Val286Met | hidrofobik → hidrofobik | Oxidoreductase FAD/NAD(P)-binding | 4,50 | 25,7 | 6.3e-05 | 2 / 11 | Pathogenic/Likely pathogenic | 0,49 | gnomAD AF 6.3e-05 | popülasyonda gözlenen patojenik: düşük penetrans ya da resesif taşıyıcılık (spekülatif) |
| FN | PLA2G6 | p.Met274Arg | hidrofobik → pozitif | Ankyrin repeat-containing domain | 1,56 | 21,9 | 6.9e-07 | 1 / 1 | Pathogenic | 0,10 | gnomAD AF 6.9e-07; düşük korunmuşluk | popülasyonda gözlenen patojenik: düşük penetrans ya da resesif taşıyıcılık (spekülatif); korunmuşluğa dayanmayan, gen özgü mekanizma (spekülatif) |
| FN | PLA2G6 | p.Val506Met | hidrofobik → hidrofobik | Patatin-like phospholipase domain | 0,79 | 18,8 | 0.0e+00 | 1 / 1 | Likely pathogenic | 0,24 | düşük korunmuşluk; olası (Likely) etiket | korunmuşluğa dayanmayan, gen özgü mekanizma (spekülatif); etiket belirsizliği olası |
| FN | PLA2G6 | p.Ser504Leu | polar → hidrofobik | Patatin-like phospholipase domain | 6,45 | 23,0 | 2.9e-06 | 2 / 4 | Pathogenic/Likely pathogenic | 0,26 | gnomAD AF 2.9e-06 | popülasyonda gözlenen patojenik: düşük penetrans ya da resesif taşıyıcılık (spekülatif) |
| FN | PLA2G6 | p.Arg741Gln | pozitif → polar | – | 2,83 | 25,7 | 4.2e-05 | 2 / 16 | Pathogenic/Likely pathogenic | 0,33 | gnomAD AF 4.2e-05 | popülasyonda gözlenen patojenik: düşük penetrans ya da resesif taşıyıcılık (spekülatif) |
| FN | PLA2G6 | p.His479Asp | pozitif → negatif | – | 2,17 | 20,4 | 2.1e-06 | 2 / 4 | Pathogenic/Likely pathogenic | 0,50 | gnomAD AF 2.1e-06 | popülasyonda gözlenen patojenik: düşük penetrans ya da resesif taşıyıcılık (spekülatif) |
| FN | TIMP3 | p.Gly12Arg | özel (G) → pozitif | – | 2,14 | 23,0 | – | 2 / 2 | Pathogenic/Likely pathogenic | 0,26 | – | belirgin bir kanıt yok |
| FN | TIMP3 | p.Ser204Cys | polar → polar | – | 7,36 | 24,5 | 2.1e-06 | 2 / 6 | Pathogenic | 0,59 | gnomAD AF 2.1e-06 | popülasyonda gözlenen patojenik: düşük penetrans ya da resesif taşıyıcılık (spekülatif) |
| FN | TUBGCP6 | p.Gly990Arg | özel (G) → pozitif | – | -0,42 | 7,8 | 1.4e-06 | 1 / 1 | Likely pathogenic | 0,01 | gnomAD AF 1.4e-06; düşük korunmuşluk; olası (Likely) etiket | popülasyonda gözlenen patojenik: düşük penetrans ya da resesif taşıyıcılık (spekülatif); korunmuşluğa dayanmayan, gen özgü mekanizma (spekülatif); etiket belirsizliği olası |
| FP | CACNA1I | p.Asp800Asn | negatif → polar | Ion transport domain | 9,75 | 26,7 | 3.7e-05 | 1 / 1 | Likely benign | 0,85 | 1 yıldız, tek gönderici; yüksek korunmuşluk ve CADD | etiket belirsizliği olası; korunmuş bölgede tolere edilen değişim ya da etiket hatası (spekülatif) |
| FP | CACNA1I | p.Gly1231Ser | özel (G) → polar | Ion transport domain | 9,82 | 31,0 | 2.0e-04 | 1 / 1 | Likely benign | 0,94 | 1 yıldız, tek gönderici; yüksek korunmuşluk ve CADD | etiket belirsizliği olası; korunmuş bölgede tolere edilen değişim ya da etiket hatası (spekülatif) |
| FP | CACNA1I | p.Ala763Thr | hidrofobik → polar | Ion transport domain | 9,86 | 29,5 | – | 1 / 1 | Likely benign | 0,99 | gnomAD'de kayıt yok; 1 yıldız, tek gönderici; yüksek korunmuşluk ve CADD | frekans eksikliği patojenite sinyali gibi yorumlandı; etiket belirsizliği olası; korunmuş bölgede tolere edilen değişim ya da etiket hatası (spekülatif) |
| FP | CACNG2 | p.Asp309Asn | negatif → polar | – | 7,53 | 27,4 | – | 1 / 1 | Likely benign | 0,96 | gnomAD'de kayıt yok; 1 yıldız, tek gönderici; yüksek korunmuşluk ve CADD | frekans eksikliği patojenite sinyali gibi yorumlandı; etiket belirsizliği olası; korunmuş bölgede tolere edilen değişim ya da etiket hatası (spekülatif) |
| FP | SHANK3 | p.Ile812Met | hidrofobik → hidrofobik | – | 1,32 | 22,0 | 0.0e+00 | 2 / 2 | Likely benign | 0,65 | gnomAD'de alternatif alel gözlenmedi | frekans eksikliği patojenite sinyali gibi yorumlandı |
| FP | SHANK3 | p.Gly1597Arg | özel (G) → pozitif | – | 2,75 | 23,9 | 0.0e+00 | 1 / 1 | Likely benign | 0,66 | gnomAD'de alternatif alel gözlenmedi; 1 yıldız, tek gönderici | frekans eksikliği patojenite sinyali gibi yorumlandı; etiket belirsizliği olası |
| FP | SHANK3 | p.Ala1287Val | hidrofobik → hidrofobik | – | 5,75 | 25,4 | 4.0e-05 | 2 / 2 | Likely benign | 0,68 | yüksek korunmuşluk ve CADD | korunmuş bölgede tolere edilen değişim ya da etiket hatası (spekülatif) |
| FP | SHANK3 | p.Arg194Trp | pozitif → hidrofobik | Ankyrin repeat-containing domain | 2,80 | 25,2 | 3.4e-05 | 1 / 1 | Likely benign | 0,74 | 1 yıldız, tek gönderici | etiket belirsizliği olası |
| FP | SHANK3 | p.Pro1636Leu | özel (P) → hidrofobik | – | 5,02 | 24,3 | 0.0e+00 | 1 / 1 | Likely benign | 0,80 | gnomAD'de alternatif alel gözlenmedi; 1 yıldız, tek gönderici | frekans eksikliği patojenite sinyali gibi yorumlandı; etiket belirsizliği olası |
| FP | SHANK3 | p.Leu1318Arg | hidrofobik → pozitif | – | 3,71 | 26,5 | – | 1 / 1 | Likely benign | 0,81 | gnomAD'de kayıt yok; 1 yıldız, tek gönderici | frekans eksikliği patojenite sinyali gibi yorumlandı; etiket belirsizliği olası |
| FP | SHANK3 | p.Arg624Cys | pozitif → polar | PDZ domain | 1,55 | 25,9 | 2.8e-05 | 2 / 2 | Likely benign | 0,82 | – | belirgin bir kanıt yok |
| FP | SHANK3 | p.Thr1507Met | polar → hidrofobik | – | 5,75 | 26,2 | 1.0e-05 | 1 / 1 | Likely benign | 0,83 | 1 yıldız, tek gönderici; yüksek korunmuşluk ve CADD | etiket belirsizliği olası; korunmuş bölgede tolere edilen değişim ya da etiket hatası (spekülatif) |
| FP | SHANK3 | p.Gly1058Glu | özel (G) → negatif | – | 4,54 | 25,6 | – | 1 / 1 | Likely benign | 0,93 | gnomAD'de kayıt yok; 1 yıldız, tek gönderici | frekans eksikliği patojenite sinyali gibi yorumlandı; etiket belirsizliği olası |
| FP | SHANK3 | p.Pro677Ser | özel (P) → polar | – | 7,71 | 25,9 | 0.0e+00 | 1 / 1 | Likely benign | 0,94 | gnomAD'de alternatif alel gözlenmedi; 1 yıldız, tek gönderici; yüksek korunmuşluk ve CADD | frekans eksikliği patojenite sinyali gibi yorumlandı; etiket belirsizliği olası; korunmuş bölgede tolere edilen değişim ya da etiket hatası (spekülatif) |
| FP | SHANK3 | p.Gly634Glu | özel (G) → negatif | PDZ domain | 4,90 | 26,0 | – | 1 / 1 | Likely benign | 0,94 | gnomAD'de kayıt yok; 1 yıldız, tek gönderici | frekans eksikliği patojenite sinyali gibi yorumlandı; etiket belirsizliği olası |
| FP | SHANK3 | p.Ala299Thr | hidrofobik → polar | Ankyrin repeat-containing domain | 9,19 | 27,6 | – | 1 / 1 | Likely benign | 0,96 | gnomAD'de kayıt yok; 1 yıldız, tek gönderici; yüksek korunmuşluk ve CADD | frekans eksikliği patojenite sinyali gibi yorumlandı; etiket belirsizliği olası; korunmuş bölgede tolere edilen değişim ya da etiket hatası (spekülatif) |
| FP | SUN2 | p.Ile552Val | hidrofobik → hidrofobik | – | 6,19 | 23,5 | 1.7e-04 | 2 / 2 | Benign | 0,66 | – | belirgin bir kanıt yok |
| FP | TOM1 | p.Gln166Arg | polar → pozitif | – | 7,17 | 23,5 | 1.2e-05 | 1 / 1 | Likely benign | 0,71 | 1 yıldız, tek gönderici | etiket belirsizliği olası |

**Gözlenen örüntüler (kanıt):**

- Yanlış pozitiflerin %94'i "Likely benign" etiketlidir ve %78'i tek yıldızlı, tek göndericili kayıttır; 17/18'i ClinVar'a 2020 sonrasında eklenmiştir.
- gnomAD'de alternatif alelin gözlenmediği (kayıt yok ya da AF = 0) varyantların oranı: yanlış pozitiflerde %56, doğru negatiflerde %7; yanlış negatiflerde %22, doğru pozitiflerde %46.
- InterPro alanı içindeki varyant oranı: doğru pozitif %66, yanlış negatif %44, yanlış pozitif %39, doğru negatif %14. Yanlış pozitifler benign varyantların genelinden daha sık alan içindedir.
- Yanlış negatiflerin 5'i PLA2G6 genindedir; çoğu gnomAD'de düşük frekansla gözlenir ve korunmuşluğu doğru pozitiflere göre düşüktür.

**SHANK3 kümelenmesi.** Testte SHANK3 geninde 74 varyant vardır; 12 yanlış pozitifin tamamı "Likely benign" ya da benign etiketlidir, 9'i tek yıldızlı ve tek göndericilidir, %67'inde gnomAD'de alternatif alel gözlenmemiştir. Yanlış pozitifler proteinin tek bir bölgesinde toplanmaz (amino asit konumları 194, 299, 624, 634, 677, 812, 1058, 1287, 1318, 1507, 1597, 1636); ikisi ankirin tekrarı, ikisi PDZ alanı içindedir. Literatürde SHANK3'ün haplo-yetersizlik mekanizmasıyla ilişkili olduğu ve patojenik varyantların önemli kısmının kesme/çerçeve kayması türünde olduğu bildirilmektedir (bu raporda ayrıca doğrulanmadı); bu durum missense varyantların yorumunu zorlaştırabilir.

**Olası açıklamalar (yorum):**

| Açıklama | Destekleyen kanıt | Niteliği |
|---|---|---|
| Etiket belirsizliği (benign etiketin yanlış ya da zayıf olması) | Yanlış pozitiflerin çoğu tek göndericili, 1 yıldızlı "Likely benign" kayıtlar; yüksek korunmuşluk ve CADD | Olası; doğrulanmadı |
| Frekans eksikliğinin patojenite sinyali gibi kullanılması | gnomAD'de gözlenmeyen benign varyantlar yanlış pozitiflerde belirgin biçimde fazla | Model davranışı; SHAP ile tutarlı |
| Gen özgü mekanizma (ör. SHANK3'te missense toleransı, haplo-yetersizlikte kesme varyantlarının baskın olması) | Yanlış pozitiflerin tek gende yoğunlaşması | Spekülatif |
| Düşük penetrans / resesif taşıyıcılık | Yanlış negatiflerin çoğu gnomAD'de düşük frekansla gözlenen patojenik varyantlar (ör. PLA2G6, otozomal resesif hastalık geni) | Spekülatif |
| Korunmuşluğa dayanmayan patojenite | Bazı yanlış negatiflerde phyloP < 2 | Spekülatif |

## 8. SHAP ve özellik kararlılığı

Ayarlı XGBoost aynı parametrelerle 11 farklı gen bazlı bölümlemede eğitildi (özgün 70/15/15 bölme, 5 tekrarlı rastgele gen bazlı bölme ve iç içe CV'nin 5 dış katı) ve her birinin test bölümünde TreeSHAP ile ortalama mutlak katkılar hesaplandı. Eksiklik göstergeleri ve tek-sıcak sütunlar ait oldukları özelliğe toplandı.

- Her 11 çalıştırmada da ilk 10'da yer alan özellikler: `CADD_phred`, `CADD_raw`, `LIST-S2_score`, `gnomad_af_grpmax`, `gnomad_fafmax_faf95_max`.
- İlk 10'a girme sıklığı: `gnomad_fafmax_faf95_max` 11/11, `CADD_raw` 11/11, `CADD_phred` 11/11, `gnomad_af_grpmax` 11/11, `LIST-S2_score` 11/11, `HUVEC_fitCons_score` 10/11, `Eigen-raw_coding_rankscore` 9/11, `PROVEAN_score` 9/11, `SIFT4G_score` 6/11, `missense_transcripts` 5/11, `gnomad_an` 5/11, `MutationAssessor_score` 4/11.
- Çalıştırma çiftleri arasında özellik önem sıralamalarının uyumu: Kendall τ ortalaması 0,735 (en düşük 0,649), Spearman ρ ortalaması 0,883 (en düşük 0,810).
- Grup payları (ortalama ± std): G1 %6,2 ± 0,8, G2 %3,2 ± 0,6, G3 %14,2 ± 2,4, G4 %47,9 ± 2,8, G5 %28,5 ± 1,3.

![SHAP kararlılığı](../../figures/modeling/14_shap_stability.png)

*En önemli 15 özelliğin çalıştırmalar arası SHAP payı dağılımı ve grup payları.*

**Yorum:** Özellik önem sıralaması bölmeden bölmeye yüksek ölçüde korunur; en önemli özellikler (CADD, gnomAD grup en yüksek frekansı ve filtreleme frekansı, LIST-S2) tüm bölmelerde ilk 10'dadır ve grup paylarının standart sapması 3 puanın altındadır. Açıklamalar tek bir şanslı bölmeye bağlı değildir. Sıralamanın alt kısmındaki özellikler (ör. tekil gnomAD alt popülasyon frekansları) bölmeye göre yer değiştirir; bu özelliklerin tek tek yorumlanmasından kaçınılmalıdır.

## 9. Model kartı ve veri seti belgesi

Modelin amacı, kapsamı, eğitim verisi, değerlendirme sonuçları, sınırlılıkları ve uygun olmayan kullanımları Mitchell ve ark. [11] şablonuna göre `docs/MODEL_KARTI.md` dosyasında; veri setinin oluşturulma amacı, bileşimi, toplama ve ön işleme süreci, kullanım kısıtları ve bakım bilgileri Gebru ve ark. [13] şablonuna göre `docs/VERI_SETI_BELGESI.md` dosyasında belgelendi.

## 10. Yapılmayanlar ve gelecek çalışma

- **Ek kromozomlarda bağımsız doğrulama** bu dönemde yapılmadı; Bitirme döneminde ölçekleme planındaki (`OLCEKLEME_PLANI.md`) tüm genom ya da genişletilmiş pilot çalışmasıyla birlikte yürütülecektir. Kromozom 22 dışındaki genlerde başarının, kalibrasyonun ve PP3/BP4 eşiklerinin yeniden ölçülmesi gerekir.
- HGMD lisanslı olduğundan HGMD ile örtüşme doğrudan denetlenemedi.
- PP3/BP4 eşikleri için bağımsız bir kalibrasyon kümesi (ör. tüm genom ClinVar varyantları ve gnomAD nadir varyantları) Bitirme dönemine bırakıldı.

## 11. Sınırlılıklar

- Tüm analizler kromozom 22 pilotuna (4.179 varyant) dayanır; test bölümü 627 varyanttır ve güven aralıkları geniştir.
- Gen önsel modeli basit bir referanstır; gen içi pozisyon ya da protein alanı gibi daha ince yapısal bilgiler kullanılmadı.
- Tek araç kıyasında yüksek riskli araçların başarısı sızıntı nedeniyle iyimser olabilir; yayımlanmış eşikler farklı veri ve sürümlerle belirlenmiştir.
- ACMG kalibrasyonu küçük bir veriyle ve iç içe CV'nin farklı katlardaki modellerinin birleştirilmiş skorlarıyla yapıldı; bootstrap pencereleri sabit tutuldu ve gnomAD nadir varyant koşulu uygulanmadı.
- İç içe CV'de iç döngü dış katta 25 denemeyle sınırlandı; yalnız XGBoost ve lojistik regresyon için yürütüldü.

## 12. Kaynaklar

[1] D. G. Grimm, C.-A. Azencott, F. Aicheler, et al., "The evaluation of tools used to predict the impact of missense variants is hindered by two types of circularity," *Hum. Mutat.*, vol. 36, no. 5, pp. 513–523, 2015, doi: 10.1002/humu.22768.
[2] V. Pejaver, A. B. Byrne, B.-J. Feng, et al., "Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria," *Am. J. Hum. Genet.*, vol. 109, no. 12, pp. 2163–2177, 2022, doi: 10.1016/j.ajhg.2022.10.013.
[3] S. V. Tavtigian, M. S. Greenblatt, S. M. Harrison, et al., "Modeling the ACMG/AMP variant classification guidelines as a Bayesian classification framework," *Genet. Med.*, vol. 20, no. 9, pp. 1054–1060, 2018, doi: 10.1038/gim.2017.210.
[4] S. Richards, N. Aziz, S. Bale, et al., "Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology," *Genet. Med.*, vol. 17, no. 5, pp. 405–424, 2015, doi: 10.1038/gim.2015.30.
[5] E. R. DeLong, D. M. DeLong, and D. L. Clarke-Pearson, "Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach," *Biometrics*, vol. 44, no. 3, pp. 837–845, 1988, doi: 10.2307/2531595.
[6] X. Sun and W. Xu, "Fast implementation of DeLong's algorithm for comparing the areas under correlated receiver operating characteristic curves," *IEEE Signal Process. Lett.*, vol. 21, no. 11, pp. 1389–1393, 2014, doi: 10.1109/LSP.2014.2337313.
[7] S. Holm, "A simple sequentially rejective multiple test procedure," *Scand. J. Stat.*, vol. 6, no. 2, pp. 65–70, 1979.
[8] Y. Benjamini and Y. Hochberg, "Controlling the false discovery rate: a practical and powerful approach to multiple testing," *J. R. Stat. Soc. Ser. B*, vol. 57, no. 1, pp. 289–300, 1995, doi: 10.1111/j.2517-6161.1995.tb02031.x.
[9] S. Varma and R. Simon, "Bias in error estimation when using cross-validation for model selection," *BMC Bioinformatics*, vol. 7, art. 91, 2006, doi: 10.1186/1471-2105-7-91.
[10] N. M. Ioannidis, J. H. Rothstein, V. Pejaver, et al., "REVEL: an ensemble method for predicting the pathogenicity of rare missense variants," *Am. J. Hum. Genet.*, vol. 99, no. 4, pp. 877–885, 2016, doi: 10.1016/j.ajhg.2016.08.016.
[11] M. Mitchell, S. Wu, A. Zaldivar, et al., "Model cards for model reporting," in *Proc. Conf. Fairness, Accountability, and Transparency (FAT\* '19)*, 2019, pp. 220–229, doi: 10.1145/3287560.3287596.
[12] P. Rentzsch, D. Witten, G. M. Cooper, J. Shendure, and M. Kircher, "CADD: predicting the deleteriousness of variants throughout the human genome," *Nucleic Acids Res.*, vol. 47, no. D1, pp. D886–D894, 2019, doi: 10.1093/nar/gky1016.
[13] T. Gebru, J. Morgenstern, B. Vecchione, et al., "Datasheets for datasets," *Commun. ACM*, vol. 64, no. 12, pp. 86–92, 2021, doi: 10.1145/3458723.

## 13. Yeniden çalıştırma

```text
python -X utf8 -m src.modeling.nested_cv --trials 25
python -X utf8 -m src.modeling.methods --boot 2000 --acmg-boot 10000
python -X utf8 -m src.modeling.leakage_check
python -X utf8 -m src.modeling.deep_checks
python -X utf8 -m src.modeling.methods_report
python -X utf8 -m unittest tests.test_methods
```
