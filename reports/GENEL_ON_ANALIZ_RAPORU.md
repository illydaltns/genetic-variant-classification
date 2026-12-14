# Genel Ön Analiz Raporu: Missense Varyantların Patojenite Sınıflandırması için Veri Hazırlığı (Kromozom 22 Pilotu)

## Yönetici özeti

**Amaç.** Bu rapor, insan missense tek nükleotit varyantlarının (SNV) benign ya da patojenik olarak sınıflandırılması için yürütülen veri hazırlık sürecini tek bir belgede özetler. Süreç ClinVar [1], dbNSFP 4.1a [2] ve gnomAD v4.1.1 [3] kaynaklarının ayrı ayrı incelenmesini, kromozom 22 üzerinde birleştirilmesini, birleşik verinin analizini ve modele hazır nihai veri setinin üretilmesini kapsar. Model eğitimi bu raporun kapsamı dışındadır.

**Kapsam.** Pilot çalışma GRCh38 kromozom 22 ile sınırlandırıldı. ClinVar arşivinin 9.356.507 satırı, dbNSFP kromozom 22 dosyasının 1.731.139 satırı ve gnomAD v4.1.1 exome kromozom 22 dosyasının 4.845.199 alel kaydı işlendi.

**Temel bulgular.**

- Kromozom 22'deki 33.080 ClinVar adayından (29.452 benign, 3.628 patojenik), en az bir inceleme yıldızı ve missense ölçütlerinden sonra 4.179 varyant kaldı (3.326 benign, 853 patojenik; patojenik payı %20,41).
- Patojenik varyantların %50,9'u gnomAD'de hiç gözlenmedi; benign varyantlarda bu oran %7,0'dır. Frekansın eksik olması kendi başına güçlü bir sınıf sinyalidir.
- Tek değişkenli ayırt edicilikte en yüksek değerler ClinVar veya HGMD verisiyle eğitilmiş hazır tahmincilerde görüldü (ClinPred ROC-AUC 0,985). Bu değerler etiket sızıntısı riski taşır. Sızıntı riski düşük biyolojik özelliklerden en güçlüsü phyloP100way (0,879) oldu.
- Frekansı %5'in üzerinde olan 257 varyantın tamamı benigndir. Bu durum ACMG BA1 ölçütünden [4] kaynaklanan bir döngüsellik riskidir.
- 350 genin 278'i tek sınıflı varyant içerir. Bu yapı, gen bazlı bölmenin gerekliliğini ve sınıf oranını koruyan gruplu bölme ihtiyacını gösterir.

**Nihai veri seti.** 4.179 varyant, beş özellik grubunda (G1–G5) 65 sayısal ve 2 kategorik özellik içerir. Eksik değerler doldurulmadı. Gen bazlı 80/20 bölmede eğitim 3.343 (682 patojenik), test 836 (171 patojenik) varyanttır. Bölümler arasında ortak gen, transkript ve protein sayısı sıfırdır.

**Ekip kararı bekleyen konular.** (1) Model kohortunda asgari yıldız eşiği (0 veya 1), (2) hazır tahmincilerin ana modele alınıp alınmayacağı, (3) filtreli gnomAD kayıtlarının frekans değerinin korunup korunmayacağı. Üç seçenek de nihai veri seti betiğinde parametre olarak sunulmuştur.

## 1. Amaç ve araştırma soruları

Çalışmanın amacı, klinik anlamı belirlenmiş missense varyantlardan güvenilir bir veri seti oluşturmak ve makine öğrenmesi modellerinin benign/patojenik ayrımındaki başarısını, sızıntıyı ve genellenebilirliği gözeten bir deney protokolüyle değerlendirmektir. Tasarım raporunda tanımlanan özgün katkı hedeflerine göre araştırma soruları şöyle ifade edildi:

- **AS1 (özellik gruplarının katkısı):** Biyolojik özellikler, popülasyon frekansı ve hazır tahmin skorları sınıflandırma başarısına ne ölçüde katkı sağlar? Hazır skorlar kullanılmadığında başarı nasıl değişir?
- **AS2 (genellenebilirlik):** Rastgele ve gen bazlı veri ayrımı arasında performans farkı ne kadardır? Modeller eğitimde görmedikleri genlere ne ölçüde genellenir?
- **AS3 (nadir varyantlar ve açıklanabilirlik):** Nadir benign ve nadir patojenik varyantlar ne başarıyla ayrılabilir? Özellik grupları çıkarıldığında SHAP katkıları nasıl değişir?

Bu rapor, söz konusu soruların sınanmasına temel oluşturan veri hazırlığını ve ön bulguları sunar.

## 2. Veri kaynakları ve sürümleri

| Kaynak | Sürüm | Kapsam | Boyut | Doğrulama | Lisans |
|---|---|---|---:|---|---|
| ClinVar variant_summary [1] | Aralık 2026 arşivi (yayın 2026-12-03) | Tüm kayıtlar, GRCh38 seçildi | 458.604.222 bayt | NCBI MD5, SHA-256, gzip CRC | Kamu malı |
| dbNSFP [2] | 4.1a (2020-06-16), GENCODE 29 / Ensembl 94 | Kromozom 22 | 634.563.455 bayt | Zenodo MD5, SHA-256 | Akademik, CC BY-NC 4.0 |
| gnomAD exomes [3] | v4.1.1, GRCh38 | Kromozom 22 sites VCF | 5.079.291.100 bayt | Sağlayıcı MD5, SHA-256 | CC0 |
| Referans dizi | NC_000022.11 (GRCh38.p14) | Kromozom 22 | 50.818.468 baz | SHA-256 | Kamu malı |

Tüm dosyaların SHA-256 değerleri, satır sayıları ve işleme parametreleri JSON manifestlerinde saklanmaktadır (`reports/manifests/`).

## 3. Yöntem

İşlem akışı yedi aşamada yürütüldü. Her aşamanın kodu, birim testleri, tabloları, grafikleri ve Türkçe raporu depoda bulunmaktadır. Büyük dosyalar belleğe tümüyle alınmadan DuckDB ve Parquet ile akış hâlinde işlendi.

| Aşama | Ne yapıldı | Neden |
|---|---|---|
| 01 · ClinVar | GRCh38 SNV kayıtları seçildi. Benign/likely benign 0, pathogenic/likely pathogenic 1 olarak kodlandı. Belirsiz ve çelişkili kayıtlar dışarıda bırakıldı. İnceleme yıldızı kaydedildi. | Hedef değişkenin güvenilir ve tutarlı tanımı için. |
| 02 · dbNSFP | Kromozom 22 dosyasının tamamı incelendi. Anahtarlar referans diziyle doğrulandı. Transkript düzeyinde missense sonucu belirlendi. Skor kökenleri belgelendi. | Biyolojik ve hesaplamalı özelliklerin kalitesini ve kapsamını ölçmek için. |
| 03 · gnomAD | v4.1.1 exome dosyası paralel akışla okundu, çok alelli satırlar alel düzeyine ayrıldı. Filtre, frekans, kapsama ve alt popülasyon dağılımları incelendi. dbNSFP içindeki eski v2.1 frekanslarıyla karşılaştırıldı. | dbNSFP 4.1a yalnız yaklaşık 125 bin kişilik gnomAD v2.1 frekanslarını taşır. Güncel ve bağımsız bir frekans kaynağı gereklidir. |
| 04 · Entegrasyon | Üç kaynak `kromozom:pozisyon:REF:ALT` anahtarıyla birleştirildi. Her filtre adımı sınıf bazında sayıldı. Temsilci transkript seçildi. gnomAD sol birleştirmeyle eklendi. | Etiket, özellik ve frekansın tek tabloda toplanması ve filtrelerin sınıf dengesine etkisinin görülmesi için. |
| 05 · Birleşik analiz | Sınıf dengesi, gen yapısı, eksiklik, dağılımlar, korelasyonlar, tek değişkenli ROC-AUC/PR-AUC, amino asit değişimleri ve sızıntı riski incelendi. | Modelleme öncesinde bilgi taşıyan, tekrar eden ve sızıntılı özelliklerin belirlenmesi için. |
| 07 · Nihai veri seti | Özellikler G1–G5 gruplarına ayrıldı. Eksiklik bayrakları eklendi. Gen bazlı ve rastgele katmanlı bölmeler üretildi. | Modelleme deneylerinin sabit, yeniden üretilebilir ve sızıntısız bir girdiyle başlaması için. |

Temsilci transkript sırası VEP canonical > APPRIS principal > GENCODE basic > en düşük TSL > transkript kimliği olarak uygulandı. Transkript başına birden çok değer içeren skorlarda en zararlı değer alındı (SIFT, SIFT4G, FATHMM ve PROVEAN için en küçük, diğerleri için en büyük). gnomAD'de bulunmayan varyantların frekansı sıfırla doldurulmadı; `in_gnomad` bayrağı ile ayrıldı.

## 4. Bulgular

### 4.1. ClinVar

GRCh38 üzerindeki 4.292.597 SNV kaydından ikili germline etikete uyan 1.544.531 benzersiz aday elde edildi (benign 1.345.767, patojenik 198.764; patojenik payı %12,87). Kromozom 22'de 33.080 aday bulunmaktadır: 29.452 benign, 3.628 patojenik. İnceleme yıldızı eşiği yükseldikçe örnek sayısı hızla azalır: kromozom 22'de en az iki yıldızlı aday sayısı 9.256'dır (8.026 benign, 1.230 patojenik). En az üç yıldızda yalnız 35 aday kalır.

![İnceleme yıldızı eşikleri](figures/clinvar/16_review_thresholds.png)

*Şekil 1. Tüm GRCh38 adayları ve kromozom 22 alt kümesinde asgari yıldız eşiğine göre kalan aday sayısı.*

### 4.2. dbNSFP

Kromozom 22 dosyası 1.731.139 satır ve 367 sütun içerir. 1.713.387 benzersiz anahtarın tamamı referans diziyle eşleşti (0 uyuşmazlık). En az bir transkriptte missense sonucu olan anahtar sayısı 1.578.711'dir. dbNSFP yalnız protein dizisini değiştiren ve splice-site SNV'leri kapsar; bu nedenle ClinVar'daki sinonim, intronik ve UTR varyantları dbNSFP'de yer almaz.

![dbNSFP moleküler sonuçlar](figures/dbnsfp/05_consequences.png)

*Şekil 2. dbNSFP kromozom 22 anahtarlarında moleküler sonuç dağılımı.*

### 4.3. gnomAD v4.1.1

4.845.199 alel kaydının 4.442.419'u SNV'dir. Kayıtların yalnız 1.621.586'sı (%33,47) kalite filtresinden geçer (PASS); 3.001.654 kayıtta düşük güvenli genotipler çıkarıldıktan sonra alel sayısı sıfırdır (AC0). PASS SNV'lerin %95'i ultra nadirdir (AF < 10⁻⁴). En yüksek alt popülasyon filtre frekansı (fafmax) %5'i geçen, yani BA1 ölçütünü sağlayan 13.752 kayıt vardır. dbNSFP'deki gnomAD v2.1 frekanslarıyla log10 AF Pearson korelasyonu 0,869'dur. Uyum yaygın alellerde yüksek (iki kat fark içinde %87), ultra nadir alellerde düşüktür; bu fark v4'ün yaklaşık altı kat büyük örneklemiyle açıklanır.

![gnomAD v2.1 ve v4.1.1 frekans tutarlılığı](figures/gnomad/08_v2_v4_concordance.png)

*Şekil 3. dbNSFP içindeki gnomAD v2.1.1 ile bağımsız gnomAD v4.1.1 frekanslarının karşılaştırması.*

### 4.4. Entegrasyon akışı

| Adım | Benign | Patojenik | Toplam | Patojenik payı |
|---|---:|---:|---:|---:|
| 1 · ClinVar kromozom 22 adayı | 29.452 | 3.628 | 33.080 | %10,97 |
| 2 · En az 1 yıldız | 28.774 | 3.327 | 32.101 | %10,36 |
| 3 · dbNSFP'de anahtar var | 3.371 | 3.257 | 6.628 | %49,14 |
| 4 · Missense | 3.326 | 853 | 4.179 | %20,41 |
| 5a · gnomAD'de bulunan | 3.094 | 419 | 3.513 | %11,93 |
| 5b · gnomAD'de bulunmayan | 232 | 434 | 666 | %65,17 |

Üçüncü adımda benign adayların %88,3'ü düşer, çünkü dbNSFP yalnız protein değiştiren varyantları içerir. Dördüncü adımda patojenik adayların %73,8'i düşer, çünkü bunların çoğu stop-gain veya splice-site varyantıdır. Temsilci transkript 3.866 varyantta VEP canonical kuralıyla seçildi. Temsilci gen ile ClinVar gen sembolü %98,7 oranında uyumludur. Yıldız eşiği olmadan kohort 4.463, en az iki yıldızla 1.381 varyanttır.

### 4.5. Birleşik veri analizi

**Sınıf ve gen yapısı.** 350 genin 270'i yalnız benign (1.714 varyant), 8'i yalnız patojenik (34 varyant) varyant içerir. Varyantların çoğu (2.431) iki sınıflı 72 gende yer alır. Tek sınıflı genler, gen kimliğini dolaylı yoldan öğrenen modellerin rastgele bölmede avantaj kazanmasına yol açar.

![Sınıfa göre eksiklik](figures/integrated/05_missing_by_class.png)

*Şekil 4. Sınıfa göre eksiklik oranları. gnomAD frekansı patojenik sınıfta belirgin biçimde daha sık eksiktir.*

**Tek değişkenli ayırt edicilik.** Her özelliğin tek başına benign ile patojeniği ayırma gücü ROC-AUC ve PR-AUC ile ölçüldü. Bu değerler model başarısı değildir; yalnız betimseldir. PR-AUC için rastgele düzey 0,20'dir.

| Özellik | Grup | ROC-AUC | PR-AUC | Sızıntı riski |
|---|---|---:|---:|---|
| ClinPred | Hazır tahminci | 0,985 | 0,938 | Yüksek |
| BayesDel_addAF | Hazır tahminci | 0,984 | 0,945 | Yüksek |
| REVEL | Hazır tahminci | 0,961 | 0,900 | Yüksek |
| CADD (phred) | Hazır tahminci | 0,944 | 0,791 | Düşük |
| PROVEAN | Hazır tahminci | 0,925 | 0,762 | Düşük |
| phyloP100way | Korunmuşluk | 0,879 | 0,629 | Düşük |
| GERP++ RS | Korunmuşluk | 0,809 | 0,401 | Düşük |
| gnomAD AF (bulunanlarda) | Popülasyon | 0,805 | 0,345 | Orta (BA1) |
| gnomAD'de var/yok | Popülasyon | 0,720 | 0,432 | Orta (BA1) |
| Amino asit hacim farkı | Amino asit | 0,640 | 0,331 | Düşük |

![Tek değişkenli ayırt edicilik](figures/integrated/09_univariate_auc.png)

*Şekil 5. Kapsamı en az %50 olan özelliklerin tek değişkenli ROC-AUC değerleri.*

**Korelasyon.** Kapsamı en az %50 olan özelliklerde |ρ| ≥ 0,8 olan 70 özellik çifti bulundu (örneğin PolyPhen-2 HDIV ile HVAR 0,97; Eigen ile CADD 0,93). Bu yapı, özellik grubu çıkarma deneylerinde grupların birbirinin bilgisini taşıyabileceğini gösterir.

**Amino asit değişimleri.** Mutlak hacim farkının [9] ortalaması benign varyantlarda 36,5 Å³, patojeniklerde 51,0 Å³'tür. Patojenik oranı glisinden kaynaklanan değişimlerde %32,7, sistein içeren değişimlerde %40,8 ve prolin oluşturan değişimlerde %44,1 olup genel oranın (%20,4) belirgin biçimde üzerindedir.

![Amino asit değişim matrisi](figures/integrated/10_aa_matrix.png)

*Şekil 6. Referans ve alternatif amino asit matrisi: varyant sayısı (sol) ve patojenik oranı (sağ).*

![gnomAD frekans sınıfları](figures/integrated/07_gnomad_by_class.png)

*Şekil 7. gnomAD frekans aralıklarının sınıflara göre dağılımı.*

### 4.6. Nihai veri seti (Aşama 07)

Nihai veri seti `data/final/chr22_final_dataset.parquet` dosyasıdır: 4.179 satır (3.326 benign, 853 patojenik), 350 gen ve 339 bağlı gen grubu. Gen bazlı bölmede, gen sembolü (ClinVar ve dbNSFP), transkript veya protein kimliğini paylaşan varyantlar bağlı bileşenlerde birleştirildi; her bileşen tümüyle tek bir bölüme atandı. Bileşenler büyükten küçüğe sıralanıp sınıf hedefine en çok yaklaştıran bölüme yerleştirildi. Rastgelelik tohumu 2026'dır.

| Özellik grubu | İçerik | Özellik | Sızıntı riski |
|---|---|---:|---|
| G1 · Biyolojik korunmuşluk | phyloP [11] (3), phastCons (3), GERP++ [12] RS/NR, SiPhy | 9 | Düşük |
| G2 · Amino asit | Hacim [9] ve hidropati [10] farkı, yük ve polarite değişimi, prolin/glisin/sistein göstergeleri; ayrıca referans ve alternatif amino asit (kategorik) | 9 + 2 | Düşük |
| G3 · Genomik bağlam | Missense transkript sayısı, çok genlilik, canonical, fitCons, GenoCanyon, B istatistiği | 9 | Düşük |
| G4 · Hazır tahminciler | SIFT [15], PolyPhen-2 [16], CADD [6], PROVEAN, DANN, PrimateAI vb. | 18 | Düşük / Orta |
| G5 · Popülasyon | gnomAD AF, grpmax, faf, AN, homozigot sayısı, 9 alt popülasyon, bulunma ve PASS bayrakları | 20 | Orta (BA1) |

ClinPred [7], REVEL [5], BayesDel_addAF, MetaSVM, MetaLR, M-CAP, MVP, MPC, VEST4, MutPred, fathmm-MKL ve fathmm-XF olmak üzere 12 yüksek riskli araç varsayılan olarak dışarıda bırakıldı. Eksik değeri olan 43 özellik için `missing__<sütun>` bayrağı eklendi.

| Bölme | Bölüm | Varyant | Benign | Patojenik | Patojenik payı | Gen |
|---|---|---:|---:|---:|---:|---:|
| Gen bazlı 80/20 | Eğitim | 3.343 | 2.661 | 682 | %20,40 | 280 |
| Gen bazlı 80/20 | Test | 836 | 665 | 171 | %20,45 | 70 |
| Rastgele katmanlı 80/20 | Eğitim | 3.343 | 2.661 | 682 | %20,40 | 341 |
| Rastgele katmanlı 80/20 | Test | 836 | 665 | 171 | %20,45 | 226 |
| Gen bazlı 70/15/15 | Eğitim / doğrulama / test | 2.925 / 627 / 627 | 2.328 / 499 / 499 | 597 / 128 / 128 | %20,4 | 246 / 51 / 53 |

Gen bazlı bölmelerde bölümler arasında ortak gen, transkript, protein ve bağlı bileşen sayısı sıfırdır. Rastgele bölmede 224 gen hem eğitimde hem testte bulunur.

![Nihai veri seti bölmeleri](figures/final/01_split_balance.png)

*Şekil 8. Gen bazlı ve rastgele katmanlı 80/20 bölmelerde sınıf dağılımı.*

**Ekip pilotuyla tutarlılık.** Ekip üyelerinden birinin bağımsız olarak yürüttüğü kromozom 22 pilotunda (eşiksiz kohort, yalnız PASS frekansı) 4.463 varyant, 343 bağlı bileşen ve en büyük bileşende 271 varyant raporlandı. Nihai veri seti betiği aynı ayarlarla (`--min-stars 0 --af-pass-only`) çalıştırıldığında aynı sayılar elde edildi. gnomAD'in tüm kalite ölçüleri de iki bağımsız uygulamada birebir aynı çıktı (4.845.199 alel, 1.621.586 PASS).

**Ön model sonuçları (ekip pilotu).** Aynı pilotta yalnız korunmuşluk, amino asit ve frekans özellikleriyle eğitilen XGBoost modeli gen bazlı testte 0,845 ortalama kesinlik (AP) ve 0,941 ROC-AUC verdi. Yalnız biyolojik özelliklerle AP 0,678, yalnız frekans eksiklik bayrağıyla 0,376 oldu. Bu sonuçlar, frekans bilgisinin ve eksikliğinin performansa büyük katkı sağladığını, ancak bu katkının kısmen frekans kapsamının sınıfa bağlı olmasından kaynaklandığını gösterir.

## 5. Alınan kararlar ve alternatifleri

| Karar | Seçim | Alternatif | Gerekçe |
|---|---|---|---|
| Referans genom | GRCh38 | GRCh37 | Üç kaynağın ortak güncel koordinat sistemi. |
| Etiket | B/LB = 0, P/LP = 1; belirsiz ve çelişkili kayıtlar dışarıda | Yalnız kesin B ve P | Örnek sayısını korur; ACMG kategorileriyle [4] uyumludur. |
| Asgari yıldız | 1 | 0 (4.463), 2 (1.381) | Gerekçe sunmayan gönderimleri dışlar, örnek sayısını büyük ölçüde korur. |
| Missense tanımı | En az bir transkriptte missense | Yalnız canonical transkriptte | Kapsayıcıdır; temsilci transkript bilgisi daha katı tanıma geçişi kolaylaştırır. |
| gnomAD sürümü | v4.1.1 exomes | genomes (8,7 GB, daha az kişi); dbNSFP içi v2.1 | En büyük exome örneklemi ve bağımsız kaynak. |
| Eksik frekans | Sıfırla doldurulmaz; bulunma bayrağı tutulur | AF = 0 kabulü | "Gözlenmedi" ile "kapsanmadı" ayrımı korunur. |
| Filtreli gnomAD kaydı | Frekans korunur, PASS bayrağı eklenir | Yalnız PASS frekansı | Filtre durumu ayrı özellik olarak sınanabilir. |
| Hazır tahminciler | Yüksek riskliler varsayılan dışarıda | Tümü dahil | Klinik etiketlerle eğitilmiş araçlar sızıntı taşır [8]. |
| Eksik değer doldurma | Nihai veri setinde yapılmaz | Medyan doldurma | Doldurma yalnız eğitim bölümüne göre, model hattında yapılmalıdır. |
| Bölme | Gen bazlı 80/20 (ana) ve rastgele katmanlı 80/20 | 70/15/15 (ayrıca üretildi) | Hiperparametre araması başlayana kadar 80/20; araştırma sorusu AS2 için iki protokol gerekir. |

## 6. Sızıntı ve döngüsellik riskleri

- **Etiket sızıntısı (tip 1 döngüsellik).** ClinPred, REVEL, MetaSVM, MetaLR, M-CAP, MVP, MPC, VEST4, fathmm ve MutPred gibi araçlar ClinVar veya HGMD varyantlarıyla eğitilmiştir. Aynı varyantların bu çalışmanın test kümesinde yer alması başarıyı yapay olarak yükseltir [8]. Bu araçlar ana modelden çıkarıldı ve yalnız karşılaştırma deneyinde kullanılması önerildi.
- **Gen düzeyi döngüsellik (tip 2).** Tek sınıflı genler, rastgele bölmede gen kimliğinin dolaylı öğrenilmesine yol açar [8]. Gen bazlı bölme bu riski giderir.
- **BA1 döngüselliği.** ClinVar'daki bazı benign etiketler yüksek frekansa (AF ≥ %5) dayanılarak verilmiştir [4]. Frekans özelliği bu etiketleri kolayca tahmin eder. BA1 varyantları çıkarılmış bir duyarlılık analizi önerildi.
- **Frekans kapsamının sınıfa bağlılığı.** Patojenik varyantların yarısı gnomAD'de yoktur. Eksiklik bayrağı güçlü fakat kısmen yapay bir sinyal olabilir; frekansı gözlenen alt kümede ayrı değerlendirme önerildi.
- **Zamansal yaklaşık denetim.** Son değerlendirme tarihi 2021 öncesi ve sonrası olan varyantlarda hazır skorların AUC'si belirgin biçimde değişmedi. gnomAD frekansının AUC'si yeni değerlendirmelerde düştü (0,967'den 0,763'e). 2021 öncesi grup küçük olduğundan (430 varyant) bu bulgu kesin değildir.

## 7. Sınırlılıklar

- Çalışma yalnız kromozom 22 pilotudur. 4.179 varyant ve 350 gen ile sonuçlar tüm genoma genellenemez.
- ClinVar etiketleri gönderim yanlılığı taşır. İyi çalışılmış genler fazla temsil edilir. Patojenik varyantların çoğu az sayıda gende toplanmıştır.
- Sızıntı tablosu yayımlanmış eğitim verisi tanımlarına dayanır. Araçların eğitim kümeleriyle varyant düzeyinde kesişim ölçülmedi.
- dbNSFP 4.1a 2020 tarihlidir ve Ensembl 94 anotasyonlarını yansıtır. Daha yeni araçlar (örneğin AlphaMissense) bu sürümde yoktur.
- Çalışma ortamında Windows uygulama denetimi pandas 3.1.2 kütüphanesini engellediği için Aşama 03–07, Python 3.12.16 ve pandas 2.3.3 ile çalıştırıldı. Önceki aşamaların sayıları bu ortamda birebir yeniden üretildi.
- Tek değişkenli AUC'ler etkileşimleri yansıtmaz ve model başarısı yerine kullanılamaz.

## 8. Ekip kararı bekleyen konular

| Konu | Seçenek A | Seçenek B | Nihai veri seti parametresi |
|---|---|---|---|
| Model kohortu | En az 1 yıldız (4.179 varyant; varsayılan) | Eşiksiz (4.463; ekip pilotu) | `--min-stars 1` / `--min-stars 0` |
| Hazır tahminciler | Düşük ve orta riskliler ana modelde, yüksek riskliler yalnız karşılaştırmada (varsayılan) | Hiç kullanılmaz (ekip pilotu) veya tümü kullanılır | `--include-high-risk` ve G4'ün deney tanımından çıkarılması |
| Filtreli gnomAD kaydı | Frekans korunur + PASS bayrağı (varsayılan) | Yalnız PASS frekansı (ekip pilotu) | `--af-pass-only` |

## 9. Sonraki adımlar

- **Modeller.** Taban çizgisi olarak Dummy (çoğunluk sınıfı ve katmanlı rastgele) ve lojistik regresyon; ana modeller olarak tasarım raporundaki Random Forest [19], XGBoost [17] ve LightGBM [18].
- **Ölçütler.** Sınıf dengesizliği nedeniyle birincil ölçütler PR-AUC [13] ve MCC [14]; destekleyici ölçütler F1, ROC-AUC, kesinlik, duyarlılık ve karışıklık matrisi. Her test kümesinin patojenik payı raporlanacaktır.
- **Deneyler.** G1+G2+G3 (temel), temel + G5, temel + G4 ve tüm gruplar; her biri gen bazlı ve rastgele bölmede. Ek olarak yüksek riskli araçlarla karşılaştırma, BA1 çıkarılmış duyarlılık analizi ve frekansı gözlenen nadir varyant alt kümesi (AF < 10⁻³).
- **Etiket güveni.** En az 1 ve en az 2 yıldızlı kohortların karşılaştırılması.
- **Açıklanabilirlik.** Seçilen ağaç modellerinde TreeSHAP ile küresel ve yerel katkılar; grup çıkarıldığında katkıların değişimi.
- **Ölçekleme.** Kromozom 22'de doğrulanan akışın tüm kromozomlara uygulanması. gnomAD exome dosyalarının toplam boyutu ve işleme süresi kromozom bazında planlanacaktır.

## Kaynaklar

[1] M. J. Landrum *et al.*, "ClinVar: improving access to variant interpretations and supporting evidence," *Nucleic Acids Res.*, vol. 46, no. D1, pp. D1062–D1067, 2018, doi: 10.1093/nar/gkx1153.

[2] X. Liu, C. Li, C. Mou, Y. Dong, and Y. Tu, "dbNSFP v4: a comprehensive database of transcript-specific functional predictions and annotations for human nonsynonymous and splice-site SNVs," *Genome Med.*, vol. 12, art. 103, 2020, doi: 10.1186/s13073-020-00803-9.

[3] gnomAD v4.1 sürüm notları ve veri indirmeleri, Broad Institute, https://gnomad.broadinstitute.org/downloads [künye doğrulanacak]. Yöntemsel temel için: K. J. Karczewski *et al.*, "The mutational constraint spectrum quantified from variation in 141,456 humans," *Nature*, vol. 581, pp. 434–443, 2020, doi: 10.1038/s41586-020-2308-7.

[4] S. Richards *et al.*, "Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology," *Genet. Med.*, vol. 17, no. 5, pp. 405–424, 2015, doi: 10.1038/gim.2015.30.

[5] N. M. Ioannidis *et al.*, "REVEL: an ensemble method for predicting the pathogenicity of rare missense variants," *Am. J. Hum. Genet.*, vol. 99, no. 4, pp. 877–885, 2016, doi: 10.1016/j.ajhg.2016.08.016.

[6] P. Rentzsch, D. Witten, G. M. Cooper, J. Shendure, and M. Kircher, "CADD: predicting the deleteriousness of variants throughout the human genome," *Nucleic Acids Res.*, vol. 47, no. D1, pp. D886–D894, 2019, doi: 10.1093/nar/gky1016.

[7] N. Alirezaie, K. D. Kernohan, T. Hartley, J. Majewski, and T. D. Hocking, "ClinPred: prediction tool to identify disease-relevant nonsynonymous single-nucleotide variants," *Am. J. Hum. Genet.*, vol. 103, no. 4, pp. 474–483, 2018, doi: 10.1016/j.ajhg.2018.08.005.

[8] D. G. Grimm *et al.*, "The evaluation of tools used to predict the impact of missense variants is hindered by two types of circularity," *Hum. Mutat.*, vol. 36, no. 5, pp. 513–523, 2015, doi: 10.1002/humu.22768.

[9] A. A. Zamyatnin, "Protein volume in solution," *Prog. Biophys. Mol. Biol.*, vol. 24, pp. 107–123, 1972, doi: 10.1016/0079-6107(72)90005-3.

[10] J. Kyte and R. F. Doolittle, "A simple method for displaying the hydropathic character of a protein," *J. Mol. Biol.*, vol. 157, no. 1, pp. 105–132, 1982, doi: 10.1016/0022-2836(82)90515-0.

[11] K. S. Pollard, M. J. Hubisz, K. R. Rosenbloom, and A. Siepel, "Detection of nonneutral substitution rates on mammalian phylogenies," *Genome Res.*, vol. 20, no. 1, pp. 110–121, 2010, doi: 10.1101/gr.097857.109.

[12] E. V. Davydov *et al.*, "Identifying a high fraction of the human genome to be under selective constraint using GERP++," *PLoS Comput. Biol.*, vol. 6, no. 12, e1001025, 2010, doi: 10.1371/journal.pcbi.1001025.

[13] T. Saito and M. Rehmsmeier, "The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets," *PLoS ONE*, vol. 10, no. 3, e0118432, 2015, doi: 10.1371/journal.pone.0118432.

[14] D. Chicco and G. Jurman, "The advantages of the Matthews correlation coefficient (MCC) over F1 score and accuracy in binary classification evaluation," *BMC Genomics*, vol. 21, art. 6, 2020, doi: 10.1186/s12864-019-6413-7.

[15] P. C. Ng and S. Henikoff, "SIFT: predicting amino acid changes that affect protein function," *Nucleic Acids Res.*, vol. 31, no. 13, pp. 3812–3814, 2003, doi: 10.1093/nar/gkg509.

[16] I. A. Adzhubei *et al.*, "A method and server for predicting damaging missense mutations," *Nat. Methods*, vol. 7, no. 4, pp. 248–249, 2010, doi: 10.1038/nmeth0410-248.

[17] T. Chen and C. Guestrin, "XGBoost: a scalable tree boosting system," in *Proc. 22nd ACM SIGKDD Int. Conf. Knowl. Discov. Data Min.*, 2016, pp. 785–794, doi: 10.1145/2939672.2939785.

[18] G. Ke *et al.*, "LightGBM: a highly efficient gradient boosting decision tree," in *Adv. Neural Inf. Process. Syst.*, vol. 30, 2017, pp. 3146–3154.

[19] L. Breiman, "Random forests," *Mach. Learn.*, vol. 45, no. 1, pp. 5–32, 2001, doi: 10.1023/A:1010933404324.
