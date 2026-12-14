# Aşama 06 ve 07 Özeti

## Yöntem özeti

- **Aşama 06:** Önceki tüm aşamalar (01–05) ve Aşama 07, danışmana sunulacak tek bir genel ön analiz raporunda birleştirildi. Rapor Markdown ve Word biçiminde hazırlandı. Rapordaki sayılar, çalışma çıktılarıyla otomatik olarak karşılaştırıldı.
- **Aşama 07:** Kromozom 22 missense varyantlarından modele hazır nihai veri seti üretildi. Özellikler beş gruba (G1–G5) ayrıldı. Gen bazlı ve rastgele eğitim/test bölmeleri oluşturuldu. Eksik değerler bilerek doldurulmadı.
- **Kapsam dışı:** Model eğitimi yapılmadı.
- **Yazılım:** Tüm çıktılar betiklerle yeniden üretilebilir. 26 birim testinin tamamı geçti.

## 1. Aşama 07 · Nihai veri seti

### 1.1. Ne yapıldı?

Aşama 04'te birleştirilen ClinVar, dbNSFP ve gnomAD verisinden, model eğitiminde doğrudan kullanılacak tek bir tablo oluşturuldu. Tablo varyant başına bir satır içerir. Her satırda varyantın etiketi (benign = 0, patojenik = 1), özellikleri, gen bilgisi ve hangi bölüme (eğitim/test) ait olduğu bulunur.

### 1.2. Neden yapıldı?

- Model deneylerinin hepsinin aynı, sabit ve belgelenmiş bir veri setiyle başlaması gerekir. Böylece farklı modellerin ve özellik gruplarının sonuçları adil biçimde karşılaştırılabilir.
- Eğitim ve test bölmeleri önceden ve sabit tohumla (2026) üretildiğinde, deneyler yeniden çalıştırıldığında aynı sonuç elde edilir.
- Sızıntıya yol açabilecek kararlar (eksik değer doldurma, gen paylaşımı, klinik veriyle eğitilmiş araçlar) model aşamasından önce açıkça çözülmelidir.

### 1.3. Veri setinin içeriği

| Bilgi | Değer |
|---|---|
| Varyant sayısı | 4.179 |
| Benign / patojenik | 3.326 / 853 (patojenik payı %20,4) |
| Gen sayısı | 350 |
| Sayısal özellik | 65 (beş grupta) |
| Kategorik özellik | 2 (referans ve alternatif amino asit) |
| Eksiklik bayrağı | 43 |
| Dosya | `data/final/chr22_final_dataset.parquet` |

### 1.4. Özellik grupları

Proje tasarım raporunda özelliklerin gruplar hâlinde değerlendirilmesi ve grupların modelden çıkarılarak katkılarının ölçülmesi planlanmıştı. Bu nedenle özellikler beş gruba ayrıldı:

| Grup | Ne içerir? | Neden önemli? | Sayı |
|---|---|---|---:|
| G1 · Korunmuşluk | phyloP, phastCons, GERP++, SiPhy skorları | Evrim boyunca değişmeyen bölgelerdeki değişimler daha çok hastalık yapar. | 9 |
| G2 · Amino asit | Hacim ve hidropati farkı, yük ve polarite değişimi, prolin/glisin/sistein göstergeleri | Proteinin yapısını bozan değişimler daha zararlıdır. | 9 + 2 |
| G3 · Genomik bağlam | Transkript sayısı, canonical transkript, fitCons, GenoCanyon | Varyantın bulunduğu bölgenin işlevsel önemini gösterir. | 9 |
| G4 · Hazır tahminciler | SIFT, PolyPhen-2, CADD, PROVEAN, DANN, PrimateAI vb. | Başka araçların zararlılık tahminleridir. | 18 |
| G5 · Popülasyon | gnomAD frekansı, alt popülasyon frekansları, gnomAD'de bulunma bilgisi | Toplumda sık görülen varyantlar genellikle zararsızdır. | 20 |

**Dışarıda bırakılan araçlar:** ClinPred, REVEL, MetaSVM gibi 12 araç ClinVar veya HGMD'deki etiketlerle eğitilmiştir. Bu araçlar, bu çalışmanın test etiketlerini kısmen "ezberlemiş" olabilir (veri sızıntısı). Bu nedenle varsayılan olarak veri setine alınmadılar. Gerekirse karşılaştırma deneyi için tek bir seçenekle eklenebilirler.

### 1.5. Eksik değerler

- Eksik değerler doldurulmadı. Örneğin gnomAD'de bulunmayan bir varyantın frekansı sıfır yapılmadı; boş bırakıldı.
- **Neden:** Doldurma (ör. ortanca değerle) tüm veriye bakılarak yapılırsa test verisinin bilgisi eğitime sızar. Doğru yol, doldurmanın model eğitimi sırasında yalnız eğitim bölümüne göre yapılmasıdır.
- Bunun yerine, eksik değeri olan her özellik için bir "eksik" bayrağı eklendi (1 = eksik). Bu bayrak önemlidir, çünkü patojenik varyantların %51'i gnomAD'de hiç yoktur; benignlerde bu oran %7'dir.

### 1.6. Eğitim ve test bölmeleri

İki tür bölme üretildi:

- **Gen bazlı bölme (ana bölme):** Aynı gene ait bütün varyantlar ya tamamen eğitimde ya da tamamen testte yer alır. Böylece model, testte eğitimde hiç görmediği genlerle sınanır. Bu, modelin gerçekten genelleyip genellemediğini gösterir.
- **Rastgele katmanlı bölme (karşılaştırma için):** Varyantlar sınıf oranı korunarak rastgele dağıtılır. Aynı gen hem eğitimde hem testte bulunabilir. Araştırma sorularından biri bu iki bölme arasındaki farkı ölçmektir.

Gen bazlı bölmede, birden fazla gene bağlanan varyantlar genleri birbirine bağlar. Bu nedenle gen sembolü, transkript veya protein kimliğini paylaşan varyantlar tek grupta toplandı (339 grup). Her grup tümüyle tek bir bölüme atandı ve her bölümde sınıf oranı korundu.

| Bölme | Bölüm | Varyant | Benign | Patojenik | Patojenik payı | Gen |
|---|---|---:|---:|---:|---:|---:|
| Gen bazlı 80/20 | Eğitim | 3.343 | 2.661 | 682 | %20,4 | 280 |
| Gen bazlı 80/20 | Test | 836 | 665 | 171 | %20,5 | 70 |
| Rastgele 80/20 | Eğitim | 3.343 | 2.661 | 682 | %20,4 | 341 |
| Rastgele 80/20 | Test | 836 | 665 | 171 | %20,5 | 226 |

- Gen bazlı bölmede eğitim ve test arasında ortak gen, transkript ve protein sayısı **sıfırdır**. Bu, kod içinde otomatik olarak doğrulandı.
- Rastgele bölmede 224 gen hem eğitimde hem testte yer alır.
- Proje planına göre hiperparametre araması başlayana kadar 80/20 kullanılır. Doğrulama kümesi gerektiğinde kullanılmak üzere 70/15/15 bölmesi de üretildi.

### 1.7. Ekip çalışmasıyla tutarlılık

Ekip üyelerinden birinin (Burak) bağımsız olarak hazırladığı model verisi, onun ayarlarıyla (yıldız eşiği yok, yalnız PASS gnomAD frekansı) yeniden üretildi. İki çalışmada aynı sonuçlar elde edildi: 4.463 varyant, 343 gen grubu, en büyük grupta 271 varyant ve %21,62 frekans eksikliği. Bu sonuç, iki bağımsız uygulamanın birbirini doğruladığını gösterir.

### 1.8. Alınan kararlar ve alternatifleri

| Konu | Seçilen | Alternatif | Gerekçe |
|---|---|---|---|
| Asgari inceleme yıldızı | En az 1 yıldız (4.179 varyant) | Eşiksiz (4.463) veya en az 2 yıldız (1.381) | Gerekçe sunulmayan ClinVar gönderimleri dışarıda kalır; örnek sayısı büyük ölçüde korunur. |
| Filtreli gnomAD kaydı | Frekans korunur, kalite bayrağı ayrıca tutulur | Yalnız kaliteden geçen (PASS) kayıtların frekansı | Kalite bilgisi modelde ayrı bir özellik olarak denenebilir. |
| Klinik veriyle eğitilmiş araçlar | Varsayılan dışarıda | Hepsi dahil | Veri sızıntısını önlemek için. |
| Eksik değer | Doldurulmaz, bayrak eklenir | Ortanca ile doldurma | Doldurma eğitimde yapılmalıdır. |
| Bölme oranı | 80/20 | 70/15/15 (ayrıca üretildi) | Proje planı. |

Bu üç konu ekipte henüz kesinleşmedi: yıldız eşiği, hazır araçların kullanımı ve filtreli gnomAD kaydı. Bu yüzden betik her birini bir seçenekle değiştirmeye izin verir. Örneğin `--min-stars 0`, `--af-pass-only`, `--include-high-risk`.

## 2. Aşama 06 · Genel ön analiz raporu

### 2.1. Ne yapıldı?

Aşama 01'den 07'ye kadar yapılan bütün veri çalışmaları, danışmana sunulacak tek bir raporda toplandı:

- `reports/GENEL_ON_ANALIZ_RAPORU.docx` (Word)
- `reports/GENEL_ON_ANALIZ_RAPORU.md` (Markdown)

### 2.2. Neden yapıldı?

Her aşamanın ayrıntılı ve uzun bir raporu vardı. Danışmanın çalışmanın bütününü, temel sayıları ve alınan kararları tek bir belgeden takip edebilmesi için kısa ve akıcı bir genel rapor hazırlandı.

### 2.3. Raporun yapısı

1. Yönetici özeti (tek sayfa)
2. Amaç ve araştırma soruları
3. Veri kaynakları ve sürümleri
4. Yöntem (her aşama için ne yapıldı ve neden)
5. Bulgular (ClinVar, dbNSFP, gnomAD, entegrasyon, birleşik analiz, nihai veri seti)
6. Alınan kararlar ve alternatifleri
7. Sızıntı ve döngüsellik riskleri
8. Sınırlılıklar
9. Ekip kararı bekleyen konular
10. Sonraki adımlar (modelleme planı)
11. Kaynaklar (19 bilimsel kaynak, IEEE biçiminde)

Rapor sekiz grafik ve sekiz tablo içerir. Word biçimi için şu ayarlar kullanıldı: Times New Roman 12 punto, 1,5 satır aralığı, kenar boşlukları üst 3 cm, sol 4 cm, alt ve sağ 2,5 cm.

### 2.4. Araştırma soruları

Araştırma soruları, proje tasarım raporundaki özgün katkı hedeflerinden çıkarıldı:

- **AS1:** Biyolojik özellikler, popülasyon frekansı ve hazır tahmin skorları başarıya ne kadar katkı sağlar? Hazır skorlar olmadan başarı nasıl değişir?
- **AS2:** Rastgele bölme ile gen bazlı bölme arasında başarı farkı ne kadardır? Model görmediği genlere genellenebilir mi?
- **AS3:** Nadir benign ve nadir patojenik varyantlar ayrılabilir mi? Özellik grupları çıkarıldığında model kararları nasıl değişir?

### 2.5. Tutarlılık denetimi

Rapordaki sayılar elle yazıldığı için hata riski vardır. Bu riski azaltmak için rapordaki 29 temel sayıyı çalışma çıktılarındaki (JSON manifestleri) değerlerle otomatik karşılaştıran bir denetim yazıldı. Denetimden geçildi. Rapordaki amino asit bulguları da veriden yeniden hesaplanarak doğrulandı.

### 2.6. Raporun öne çıkan bulguları

- Kromozom 22'deki 33.080 ClinVar adayından 4.179 missense varyant kaldı. Benignlerin çoğu, dbNSFP yalnız protein değiştiren varyantları içerdiği için düştü. Patojeniklerin çoğu ise stop-gain veya splice varyantı olduğu için düştü.
- Tek başına en ayırt edici özellikler, klinik veriyle eğitilmiş hazır araçlardır (ClinPred ROC-AUC 0,985). Ancak bu değerler sızıntı nedeniyle olduğundan yüksek görünüyor olabilir. Sızıntısız biyolojik özelliklerin en iyisi phyloP'dir (0,879).
- Frekansı %5'in üzerinde olan 257 varyantın tamamı benigndir. Bunun nedeni, ClinVar'ın bu varyantları zaten frekansa bakarak benign saymasıdır (ACMG BA1 kuralı). Bu durum frekans özelliğinin başarısını yapay olarak artırabilir.
- Ekip pilotundaki ilk model (XGBoost, gen bazlı test) 0,941 ROC-AUC ve 0,845 ortalama kesinlik verdi.

## 3. Sonraki adımlar

- Ekipte açık olan üç kararın verilmesi
- Modelleme: taban çizgisi (Dummy, lojistik regresyon) ile Random Forest, XGBoost ve LightGBM
- Ölçütler: birincil olarak PR-AUC ve MCC; destekleyici olarak F1 ve ROC-AUC
- Özellik grubu çıkarma deneyleri ve SHAP ile açıklanabilirlik
- Akışın tüm genoma ölçeklenmesi

## 4. Dosyalar

| Dosya | İçerik |
|---|---|
| `reports/GENEL_ON_ANALIZ_RAPORU.docx` | Aşama 06 · Danışmana sunulacak genel rapor |
| `docs/VERI_SOZLUGU_NIHAI.md` | Aşama 07 · Her sütunun açıklaması |
| `docs/ASAMA_06_07_KARARLAR.md` | Kararlar, alternatifler, ekip pilotuyla farklar |
| `configs/feature_groups.json` | G1–G5 özellik grubu tanımları |
| `scripts/build_final_dataset.py` | Nihai veri setini üreten betik |
| `scripts/build_report_06.py` | Genel raporun grafik, denetim ve Word üretimi |
| `tests/test_stage07_final.py` | Aşama 07 testleri (6 test) |
| `reports/manifests/final_dataset_manifest.json` | Girdi SHA-256 değerleri, parametreler, sayılar |
