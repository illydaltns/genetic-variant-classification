# Veri seti belgesi · Kromozom 22 missense kohortu

Bu belge Gebru ve ark. "Datasheets for Datasets" şablonunu [1] izler. Veri seti dosyası: `data/final/chr22_final_dataset.parquet` (git deposunda tutulmaz; `scripts/build_final_dataset.py` ile yeniden üretilir). Sütunların tek tek açıklaması `docs/VERI_SOZLUGU_NIHAI.md` dosyasındadır.

## 1. Oluşturulma amacı

- **Amaç:** İnsan missense tek nükleotit varyantlarının (SNV) benign ya da patojenik olarak sınıflandırılması için makine öğrenmesi modellerinin geliştirilmesi ve sızıntıya karşı denetimli biçimde değerlendirilmesi.
- **Kapsam:** Bilgisayar mühendisliği bitirme projesi kapsamında, tüm genom çalışmasından önce yöntemlerin sınanması için GRCh38 kromozom 22 ile sınırlı bir pilot.
- **Oluşturanlar:** Proje ekibi (bitirme projesi). Dış finansman yoktur.

## 2. Bileşim

| Özellik | Değer |
|---|---|
| Örnek birimi | Bir missense SNV (GRCh38 konum, referans ve alternatif alel) |
| Örnek sayısı | 4.179 (3.326 benign, 853 patojenik; patojenik payı %20,41) |
| Gen sayısı | 350 gen, 339 bağlı gen grubu |
| Etiket | ClinVar sınıflaması: Benign / Likely benign → 0; Pathogenic / Likely pathogenic → 1 |
| Dışarıda bırakılanlar | Belirsiz önemli (VUS), çelişkili ve diğer sınıflamalar; 0 inceleme yıldızlı kayıtlar; missense olmayan varyantlar |
| Özellikler | G1 korunmuşluk, G2 amino asit özellikleri, G3 genomik bağlam, G4 hazır patojenite skorları, G5 gnomAD frekansları; eksiklik bayrakları |
| Eksik değerler | Doldurulmadı; `missing__<sütun>` bayrakları eklendi. gnomAD'de bulunmayan varyantlarda frekans sütunları eksiktir. |
| Bölmeler | Gen bazlı ve rastgele katmanlı, 80/20 ve 70/15/15 (`data/splits/`) |
| Kişisel veri | Yoktur. Kayıtlar varyant düzeyinde özet bilgilerdir; birey düzeyinde genotip içermez. |

**Alt gruplar ve dengesizlik.** Patojenik varyantlar az sayıda gende toplanmıştır; genlerin önemli bir kısmı yalnız tek sınıf içerir (bkz. `reports/eda/modeling/YONTEMSEL_IYILESTIRMELER_RAPORU.md`, Bölüm 1.2). Bu durum gen düzeyinde döngüselliğe (Grimm ve ark. [2] tip 2) yol açabilir; değerlendirmede gen bazlı bölme kullanılmalıdır.

## 3. Toplama süreci

| Kaynak | Sürüm | Kullanım |
|---|---|---|
| ClinVar variant_summary | Aralık 2026 arşivi (yayın 2026-12-03) | Etiket, inceleme yıldızı, gen |
| dbNSFP | 4.1a (Zenodo 4323592) | Transkript/amino asit anotasyonu, korunmuşluk, hazır skorlar |
| gnomAD | v4.1.1 exomes, kromozom 22 | Popülasyon frekansları |
| GRCh38 referans dizisi | NCBI kromozom 22 | Referans alel doğrulaması |

Dosyalar resmî kaynaklardan indirildi; MD5/SHA-256 değerleri `reports/manifests/` altındaki manifestlerde kayıtlıdır. Verinin toplanmasında insan katılımcı yer almadı; kaynakların lisans koşulları `reports/GENEL_ON_ANALIZ_RAPORU.md` Bölüm 2'de verilmiştir.

## 4. Ön işleme ve etiketleme

1. ClinVar GRCh38 SNV kayıtları seçildi; etiketler ikili kodlandı; inceleme yıldızı türetildi.
2. dbNSFP ile konum ve alel üzerinden birleştirildi; referans alel GRCh38 diziyle doğrulandı; en az bir transkriptte missense olanlar tutuldu; temsilci transkript VEP canonical kuralıyla seçildi.
3. gnomAD exome frekansları eklendi; filtreli kayıtlarda frekans korunup `gnomad_pass` bayrağı eklendi.
4. Özellik grupları `configs/feature_groups.json` (v1) ve `configs/feature_groups_v2.json` (v2: sızıntı riskine göre yeniden sınıflanmış G4) dosyalarında tanımlıdır.
5. Gen bazlı bölmede gen sembolü, transkript veya protein kimliğini paylaşan varyantlar bağlı bileşenlerde birleştirilip tümüyle tek bölüme atandı (tohum 2026).

Ham veriler değiştirilmeden `data/raw/` altında tutulur. Tüm adımlar betiklerle yeniden üretilebilir.

## 5. Kullanım

- **Uygun kullanım:** Missense patojenite sınıflandırıcılarının geliştirilmesi ve gen bazlı, sızıntı denetimli değerlendirilmesi; yöntem karşılaştırmaları.
- **Dikkat edilmesi gerekenler:**
  - Hazır skorların bir kısmı ClinVar/HGMD etiketleriyle eğitilmiştir (tip 1 döngüsellik). Risk sınıfları `reports/eda/modeling/SIZINTI_DENETIMI_RAPORU.md` dosyasındadır.
  - ClinVar etiketleri gönderim ve çalışılma yanlılığı taşır; iyi çalışılmış genler ve Avrupa kökenli popülasyonlar fazla temsil edilir.
  - Benign etiketlerin bir kısmı yüksek frekansa (ACMG BA1) dayanır; frekans özelliği bu etiketleri kolayca tahmin eder.
  - Rastgele bölme, gen düzeyindeki etiket dengesizliği nedeniyle iyimser sonuç verir.
- **Uygun olmayan kullanım:** Klinik tanı ya da bireysel hasta kararları; kromozom 22 dışına doğrudan genelleme; sınıflandırması VUS olan varyantların etiketlenmesi için doğrulanmış bir kaynak olarak kullanılması.

## 6. Dağıtım ve bakım

- Veri dosyaları depo dışında tutulur; yeniden üretim için betikler ve manifestler depodadır.
- ClinVar her ay güncellenir; yeni arşivle üretilen veri seti farklı olabilir. Sürüm bilgisi manifestlerde kayıtlıdır.
- Kaynakların lisansları: ClinVar kamu malı; dbNSFP akademik kullanım; gnomAD açık erişim. Ayrıntılar genel ön analiz raporundadır.
- Bakım: proje ekibi; tüm genom sürümü bitirme döneminde planlanmıştır (`reports/eda/modeling/OLCEKLEME_PLANI.md`).

## Kaynaklar

[1] T. Gebru, J. Morgenstern, B. Vecchione, et al., "Datasheets for datasets," *Commun. ACM*, vol. 64, no. 12, pp. 86–92, 2021, doi: 10.1145/3458723.

[2] D. G. Grimm, C.-A. Azencott, F. Aicheler, et al., "The evaluation of tools used to predict the impact of missense variants is hindered by two types of circularity," *Hum. Mutat.*, vol. 36, no. 5, pp. 513–523, 2015, doi: 10.1002/humu.22768.
