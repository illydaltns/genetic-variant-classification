# Aşama 04 · Kromozom 22 veri entegrasyonu

ClinVar Aralık 2026, dbNSFP 4.1a ve gnomAD v4.1.1 Exomes kaynakları, GRCh38 kromozom 22’de birleştirildi. Sonuç tablosu 33.080 benzersiz ClinVar anahtarı içeriyor. 4.463 adayda referans aleli doğrulandı ve kurallara uygun bir missense transkripti seçilebildi. [Entegrasyon kuralları](../../../docs/CHR22_INTEGRATION.md) · [Makine tarafından okunabilir özet](../../manifests/chr22_integration.json)

## Sınıfa göre eşleşme

Benign grubu benign ve likely benign etiketlerini, patojenik grubu pathogenic ve likely pathogenic etiketlerini kapsar. Kaynak anahtarı eşleşmeleri, ClinVar REF kontrolünden geçen tüm adaylar üzerinden ayrı satırlarda raporlanır. Missense kohortu dbNSFP transkript kanıtına dayanır.

| Aşama | Benign | Patojenik | Toplam |
| --- | ---: | ---: | ---: |
| ClinVar adayları | 29.452 | 3.628 | 33.080 |
| GRCh38 referans aleli eşleşen | 29.451 | 3.628 | 33.079 |
| Referans uyumlu ve dbNSFP anahtarı bulunan | 3.491 | 3.540 | 7.031 |
| Referans uyumlu ve gnomAD anahtarı bulunan | 23.146 | 1.617 | 24.763 |
| Missense kohortu | 3.443 | 1.020 | 4.463 |
| Missense kohortu, en az 1 inceleme yıldızı | 3.326 | 853 | 4.179 |
| Missense kohortu, en az 2 inceleme yıldızı | 1.041 | 340 | 1.381 |

## Missense kohortunda gnomAD kapsaması

| gnomAD kapsamı | Benign | Patojenik | Toplam |
| --- | ---: | ---: | ---: |
| PASS ve kullanılabilir AF | 3.073 | 425 | 3.498 |
| PASS, kullanılabilir AF eksik | 0 | 0 | 0 |
| gnomAD anahtarı var, kaynak kaydı filtreli | 131 | 54 | 185 |
| gnomAD anahtarı bulunamadı | 239 | 541 | 780 |

PASS ve kullanılabilir AF payı benign adaylarda %89,25, patojenik adaylarda %41,67 ve tüm missense kohortunda %78,38 oldu. Paydalar her sınıfın tüm missense adaylarıdır. Frekans kapsamındaki sınıf farkı, daha sonraki eksik değer ve model değerlendirme deneylerinde izlenecektir.

## Transkript ve temel özellikler

Missense kohortunda 3.049 varyant birden fazla missense transkriptine sahipti. Seçilen transkript 4.140 varyantta VEP Canonical işareti taşıyordu. Tüm ClinVar anahtarları arasında 0 anahtarda transkript düzeyinde protein kanıtı çatışması ve 0 anahtarda en az bir korunmuşluk alanı çatışması görüldü. Çıktı benzersiz varyant anahtarı düzeyindedir.

| Missense kohortunda eksik özellik | Benign | Patojenik | Toplam |
| --- | ---: | ---: | ---: |
| GERP++ RS | 5 | 0 | 5 |
| phyloP 100 yönlü omurgalı | 0 | 0 | 0 |
| phastCons 100 yönlü omurgalı | 0 | 0 | 0 |
| SiPhy 29 yönlü log-odds | 9 | 0 | 9 |

gnomAD kapsaması bu ekzom dosyası ve sürümüne bağlıdır. Missense anotasyonları dbNSFP 4.1a ile kullanılan Ensembl sürümünü yansıtır. Sonraki aşama, birleşik veri üzerinde frekans dağılımları, sınıf ve gen temsili, eksiklikler ve ilişkili özelliklerin incelenmesidir.
