# Tüm genoma ölçekleme · fizibilite ve plan

## Yöntem özeti

- **Ne yapıldı:** Kromozom 22 pilotunda ölçülen dosya boyutları, işlem süreleri ve bellek kullanımı temel alınarak tüm genoma ölçeklemenin veri, disk, bellek ve süre gereksinimleri tahmin edildi. Kaynak dosya boyutları resmî depolardan (Zenodo ve gnomAD Google Cloud deposu) 13 Aralık 2026 tarihinde okundu. Ölçekleme bu dönemde yürütülmedi; bu belge Tasarım raporundaki iş-zaman planı ve kısıtlar bölümüne girdi olarak hazırlandı.
- **Neden yapıldı:** Bitirme döneminde tüm genom çalışmasının hangi kaynaklarla ve ne kadar sürede yapılabileceğinin, `--min-stars 1` ve `--min-stars 2` karşılaştırmasının nasıl tasarlanacağının ve risklerin önceden belirlenmesi için.
- **Ne bulundu:** Tam indirme yaklaşık 224 GB yeni veri gerektirir (dbNSFP 4.1a 29,9 GB, gnomAD v4.1.1 exome 194,1 GB; kromozom 22 hariç). Bu, çalışma bilgisayarındaki boş alanı (yaklaşık 91 GB) aşar. Kromozom kromozom indir–işle–sil yaklaşımıyla en yüksek geçici disk gereksinimi yaklaşık 27 GB'a iner. Tahmini kohort en az 1 yıldızda yaklaşık 195 bin, en az 2 yıldızda yaklaşık 61 bin missense varyanttır.
- **Alınan kararlar:** Ana yol olarak kromozom bazlı akış işleme önerildi. gnomAD için B planı, yalnız ClinVar aday konumlarının dizin dosyası (.tbi) üzerinden uzaktan sorgulanmasıdır. Tahminler kromozom 22 oranlarından türetildiği için yaklaşık değerlerdir.

## 1. Gerekli veri

| Kaynak | Kapsam | Boyut | Kaynak adresi | Durum |
|---|---|---:|---|---|
| ClinVar variant_summary (2026-12) | Tüm genom | 0,46 GB | NCBI FTP arşivi | İndirildi (tüm kromozomları içerir) |
| dbNSFP 4.1a | 1–22, X, Y, M | 30,5 GB (22 hariç 29,9 GB) | https://zenodo.org/records/4323592 | Yalnız kromozom 22 indirildi |
| gnomAD v4.1.1 exome site VCF | 1–22, X, Y | 199,2 GB (22 hariç 194,1 GB) | https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1.1/vcf/exomes/ | Yalnız kromozom 22 indirildi |
| GRCh38 referans dizisi | Kromozom başına | ≈3,1 GB (toplam) | NCBI E-utilities | Yalnız kromozom 22 indirildi |

En büyük tek dosyalar: gnomAD kromozom 1 (18,9 GB), kromozom 2 (14,3 GB), kromozom 19 (12,7 GB); dbNSFP kromozom 1 (3,1 GB). Kromozom bazlı boyutlar `reports/tables/modeling/scaling_clinvar_candidates_by_chrom.csv` ve bu belgedeki tabloda verilmiştir. Referans dizisinin toplam boyutu yaklaşık değerdir; doğrulanmadı.

## 2. Tahmini kohort

| Ölçüt | Kromozom 22 (ölçülen) | Tüm genom (tahmin) |
|---|---:|---:|
| ClinVar SNV adayı, en az 1 yıldız | 32.101 | 1.496.734 (ölçülen) |
| ClinVar SNV adayı, en az 2 yıldız | 9.256 | 409.653 (ölçülen) |
| Missense nihai kohort, en az 1 yıldız | 4.179 (%13,0) | ≈195.000 |
| Missense nihai kohort, en az 2 yıldız | 1.381 (%14,9) | ≈61.000 |

Tüm genom aday sayıları ClinVar dosyasından ölçüldü; missense kohort tahminleri kromozom 22'deki missense oranlarıyla çarpılarak elde edildi. Kromozomlar arasında gen yoğunluğu ve missense oranı farklı olduğundan gerçek sayılar ±%30 sapabilir.

## 3. Disk, bellek ve süre

| Kalem | Kromozom 22 ölçümü | Tüm genom tahmini | Not |
|---|---|---|---|
| gnomAD akış okuma | 617 sn / 5,08 GB (≈8,2 MB/sn) | ≈6,7 saat | Tek çekirdek; kromozomlar paralel işlenirse kısalır |
| gnomAD ara Parquet | 125 MB | ≈5 GB | Kalıcı tutulur |
| dbNSFP normalleştirilmiş Parquet | 457 MB | ≈22 GB | Yalnız missense adaylar tutulursa ≈0,3 GB |
| İndirme | Ölçülmedi | 10 MB/sn ile ≈6,2 saat; 50 MB/sn ile ≈1,3 saat | Bağlantı hızına bağlı |
| En yüksek bellek (RSS) | 0,95 GB (entegrasyon) | Kromozom bazlı işlemede ≈2–3 GB | Modelleme ≈200 bin × 130 özellikte <4 GB |
| Model eğitimi ve ayar | Ayar ≈45 dk (2.925 eğitim varyantı) | Ayarsız eğitim dakikalar; yeniden ayar yapılırsa birkaç saat | Pilot parametreleriyle yeniden ayar gerekmez |

**Disk:** Tüm dosyaların aynı anda tutulması yaklaşık 230 GB gerektirir; mevcut boş alan (≈91 GB) yetmez. Kromozom bazlı indir–işle–sil yaklaşımında en yüksek geçici gereksinim, en büyük gnomAD dosyası ile kalıcı ara dosyaların toplamı kadardır (≈27 GB: gnomAD kromozom 1 + dbNSFP kromozom 1 + kalıcı ara dosyalar).

**Güç ve süreklilik:** Tüm işlem yaklaşık 8–14 saat sürer. Bilgisayarın şarja takılı ve uyku ayarlarının kapalı olması gerekir. İşlem, her kromozomdan sonra kontrol noktası yazacak biçimde kurgulanmalıdır (mevcut kodda `ResourceMonitor` ve atomik manifestler bu amaçla vardır).

## 4. `--min-stars 1` ve `--min-stars 2` karşılaştırma tasarımı

1. Aynı akış iki eşikle çalıştırılır; gen bazlı 70/15/15 bölmeler her kohort için ayrı üretilir.
2. Hiperparametreler kromozom 22 pilotunda ayarlanan değerlerle sabit tutulur (`reports/manifests/tuned_best_params.json`); özellik seti `configs/feature_groups_v2.json` ana setidir.
3. Adil karşılaştırma için ortak bir test kümesi tanımlanır: en az 2 yıldızlı kohortun gen bazlı test bölümü. En az 1 yıldızlı kohortta bu test genlerine ait tüm varyantlar eğitimden çıkarılır. Böylece iki model aynı varyantlarda değerlendirilir ve fark yalnız eğitim verisinin niceliği ile etiket kalitesinden gelir.
4. Ölçütler: PR-AUC ve MCC (ana), ROC-AUC, F1, Brier (destekleyici); test üzerinde 1.000 bootstrap ile %95 güven aralıkları; eşleştirilmiş bootstrap ile iki model arasındaki PR-AUC farkının güven aralığı.
5. Ek çözümlemeler: en az 1 yıldızlı modelin 1 yıldızlı ve 2+ yıldızlı test alt kümelerindeki başarısı; ClinVar 2020 sonrası alt küme (sızıntı denetiminin tekrarı); kromozom bazlı başarı dağılımı.

## 5. İş paketleri ve takvim önerisi (Bitirme dönemi)

| Hafta | İş paketi | Çıktı |
|---|---|---|
| 1 | Kodun kromozom parametresiyle genelleştirilmesi (sabit `chr22` yollarının kaldırılması), birim testleri | Yeni giriş betiği, testler |
| 2 | dbNSFP ve gnomAD için kromozom bazlı indir–işle–sil akışı; kontrol noktaları; iki küçük kromozomla (21, 22) deneme | Ara Parquet dosyaları, manifestler |
| 3 | Tüm kromozomların işlenmesi (gece çalışmaları), veri kalitesi denetimleri | Tüm genom entegre tablo |
| 4 | Nihai veri seti, gen bazlı bölmeler, `--min-stars 1/2` kohortları | Veri sözlüğü, bölme denetimleri |
| 5 | Sabit parametrelerle modelleme, ortak test kümesi karşılaştırması, sızıntı denetiminin tekrarı | Sonuç tabloları |
| 6 | Kalibrasyon, hata analizi, SHAP, isteğe bağlı sınırlı yeniden ayar | Değerlendirme raporu |
| 7–8 | Bitirme raporu yazımı, sunum, tekrar üretilebilirlik paketi | Rapor ve sunum |

## 6. Riskler ve B planı

| Risk | Etki | Önlem / B planı |
|---|---|---|
| Disk yetersizliği (≈230 GB) | Tam indirme yapılamaz | Kromozom bazlı indir–işle–sil; harici disk; yalnız missense adayların tutulması |
| Uzun indirme ve işlem süresi | Takvim kayması | Gece çalışmaları; kromozomların paralel işlenmesi; kontrol noktalarıyla kaldığı yerden devam |
| gnomAD dosyalarının büyüklüğü | En büyük maliyet kalemi | **B planı 1:** gnomAD `.tbi` dizinleri kullanılarak yalnız ClinVar aday konumlarını içeren BGZF bloklarının HTTP Range istekleriyle indirilmesi (tahmini veri miktarı toplamın küçük bir kısmı; Windows'ta pysam bulunmadığından dizin okuyucunun Python ile yazılması ya da WSL kullanılması gerekir). **B planı 2:** dbNSFP içindeki gnomAD v2.1.1 frekans sütunlarının kullanılması (sürüm farkı raporlanır). |
| Kaynak erişim sorunları (Zenodo, Google Cloud) | İndirme kesintisi | Sürdürülebilir indirme (`scripts/download_data.py` kısmi indirmeyi destekler); MD5/SHA-256 doğrulaması |
| Windows Uygulama Denetimi | Bazı paket sürümleri engellenebilir | Pilotta çalışan sabit sürümler (`requirements-modeling-zeynep.txt`) |
| Pil ve uyku | İşin yarıda kalması | Şarja bağlı çalışma, uyku ayarlarının geçici olarak kapatılması, kontrol noktaları |
| Zamanın yetmemesi | Tüm genom tamamlanamaz | **B planı 3:** gen bazlı genişletilmiş pilot: küçük ve orta boy 3–5 kromozom (ör. 13, 18, 20, 21, 22; dbNSFP ≈2,7 GB, gnomAD ≈19 GB) |

## 7. Sınırlılıklar

- Kohort ve süre tahminleri kromozom 22 ölçümlerinden doğrusal ölçeklemeyle elde edildi; kromozomlar arası farklar hesaba katılmadı.
- İndirme hızı ölçülmedi; süre tahmini iki varsayımsal hız için verildi.
- Referans dizisinin toplam boyutu doğrulanmadı.
