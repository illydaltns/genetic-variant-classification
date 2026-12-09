# Aşama 03–05 özeti (danışman görüşmesi için)

## Yöntem özeti

Kromozom 22 pilotunda üç adım tamamlandı. Model eğitimi yapılmadı.

1. **Aşama 03:** gnomAD v4.1.1 popülasyon frekansları bağımsız bir kaynak olarak indirildi ve incelendi.
2. **Aşama 04:** ClinVar etiketleri, dbNSFP özellikleri ve gnomAD frekansları tek bir tabloda birleştirildi.
3. **Aşama 05:** Bu birleşik tablo, modellemeden önce ayrıntılı olarak analiz edildi.

Her adımın kodu, tabloları, grafikleri, JSON manifesti (girdi SHA-256 değerleri, satır sayıları, parametreler) ve Türkçe raporu vardır. Kararlar ve alternatifleri `docs/ASAMA_03_05_KARARLAR.md` dosyasındadır.

## Aşama 03 · gnomAD ön analizi

- **Ne yapıldı:** gnomAD v4.1.1 exome kromozom 22 dosyası (5,08 GB, yaklaşık 730 bin kişi) resmi kaynaktan indirildi. MD5 ve SHA-256 ile doğrulandı. Dosya belleğe alınmadan paralel akışla okundu ve 4.845.199 alel kaydı Parquet dosyasına yazıldı.
- **Neden:** Popülasyon frekansı, patojeniteyi ayırt etmede güçlü bir özellik grubudur. dbNSFP 4.1a yalnız eski gnomAD v2.1 (yaklaşık 125 bin exome) frekanslarını taşır.
- **Ne bulundu:**
  - Kayıtların yalnız %33,5’i kalite filtresinden geçer (PASS). AC0 kaydı 3,0 milyon, AS_VQSR kaydı 0,9 milyondur.
  - PASS SNV’lerin %95’i ultra nadirdir (AF < 1e-4).
  - dbNSFP’deki v2.1 frekanslarıyla log10 AF Pearson korelasyonu 0,87’dir. Yaygın alellerde uyum %87, ultra nadir alellerde %35 düzeyindedir (iki kat fark içinde kalma oranı). Bu fark, örneklem büyüklüğündeki farkla açıklanır.
- **Kararlar:** Exomes seçildi (genomes 8,7 GB ve daha az kişiden oluşuyor). Takımdaki gnomAD pilotuyla aynı sürüm kullanıldı. Eksik AF sıfırla doldurulmadı. FILTER bilgisi saklandı.

## Aşama 04 · Pilot entegrasyon

- **Ne yapıldı:** Varyantlar `kromozom:pozisyon:REF:ALT` anahtarıyla birleştirildi. Her filtre adımı sınıf bazında sayıldı.
- **Akış (benign / patojenik):**

| Adım | Benign | Patojenik |
|---|---:|---:|
| ClinVar adayı | 29.452 | 3.628 |
| Yıldız ≥ 1 | 28.774 | 3.327 |
| dbNSFP’de var | 3.371 | 3.257 |
| Missense | 3.326 | 853 |
| gnomAD’de var | 3.094 | 419 |

- **Sonuç:** 4.179 missense varyant kaldı (patojenik payı %20,4).
- **Yorum:**
  - Benignlerin %88’i dbNSFP adımında düşer, çünkü dbNSFP yalnız protein değiştiren ve splice SNV’lerini içerir; benign SNV’lerin çoğu sinonim veya intronik varyantlardır.
  - Patojeniklerin çoğu ise stop-gain veya splice-site olduğu için missense adımında düşer.
  - gnomAD’de bulunmama oranı patojeniklerde %51, benignlerde %7’dir.
- **Kararlar:**
  - Asgari yıldız 1 seçildi. Eşik 0, 2, 3 ve 4 için duyarlılık tablosu da verildi; yıldız 2’de 1.381 varyant kalır.
  - Missense, en az bir transkriptte missense olmak olarak tanımlandı.
  - Temsilci transkript sırası: VEP canonical > APPRIS > GENCODE basic > TSL.
  - Transkript başına skorlarda en zararlı değer alındı.
  - Gene göre bölme için gen adı saklandı. Temsilci gen ClinVar geniyle %98,7 oranında uyumludur.

## Aşama 05 · Birleşik veri analizi

- **Gen yapısı:** 350 gen var.
  - 270 gen yalnız benign (1.714 varyant), 8 gen yalnız patojenik (34 varyant) varyant içerir.
  - Varyantların çoğu (2.431) iki sınıflı 72 gendedir.
  - Basit bir gen gruplu 5 katlı bölmede katların patojenik oranı %6,5–40 arasında değişir; rastgele bölmede bu aralık %18–22’dir.
  - Bu nedenle sınıf oranını koruyan gen gruplu katlama önerilir.
- **Tek değişkenli ayırt edicilik (betimsel ROC-AUC):**
  - En yüksek değerler hazır tahmincilerdedir: ClinPred 0,985, BayesDel_addAF 0,984, REVEL 0,961, CADD 0,944.
  - Biyolojik özelliklerde phyloP100way 0,879, GERP++ 0,809 ve amino asit hacim farkı 0,640’tır.
  - gnomAD AF, gnomAD’de bulunan varyantlarda 0,805 verir. Yalnız “gnomAD’de var/yok” bilgisi 0,720 verir.
- **Korelasyon:** |ρ| ≥ 0,8 olan 70 özellik çifti vardır (ör. PolyPhen-2 HDIV ile HVAR, Eigen ile CADD, gnomAD AF ile faf95).
- **Sızıntı ve döngüsellik:**
  - ClinVar veya HGMD ile eğitilmiş 12 araç “yüksek risk” olarak işaretlendi ve ana modelden çıkarılması önerildi: ClinPred, BayesDel_addAF, MetaSVM, MetaLR, M-CAP, REVEL, MVP, MPC, VEST4, MutPred, fathmm-MKL ve fathmm-XF.
  - AF ≥ %5 (ACMG BA1) olan 257 varyantın tamamı benigndir. Bu durum, AF ile etiket arasında döngüsellik riski taşır; bu nedenle BA1 varyantları çıkarılmış bir duyarlılık analizi önerildi.
  - Zamansal yaklaşık denetimde hazır skorların AUC değeri 2021 sonrası değerlendirmelerde düşmedi. gnomAD AF’nin AUC değeri ise düştü (0,97 → 0,76). Ancak 2021 öncesi grup küçüktür (430 varyant), bu yüzden bu bulgu kesin değildir.
- **Modelleme için öneri:**
  - Ana modelde biyolojik özellikler, gnomAD özellikleri ve düşük riskli araçlar kullanılmalıdır. Yüksek riskli araçlar ayrı bir karşılaştırma deneyinde değerlendirilmelidir.
  - Birincil ölçüt PR-AUC olmalıdır.
  - Gene göre ve rastgele bölme yan yana raporlanmalıdır.

## Dosyalar

- Raporlar:
  - `reports/eda/gnomad/GNOMAD_ON_ANALIZ_RAPORU.md`
  - `reports/eda/integration/PILOT_ENTEGRASYON_RAPORU.md`
  - `reports/eda/integrated/BIRLESIK_VERI_ANALIZ_RAPORU.md`
- Kararlar: `docs/ASAMA_03_05_KARARLAR.md`
- Çalıştırma: `python scripts/run_stage03_05.py all`
- Testler: `python -m unittest discover -s tests` (20 test geçti)
