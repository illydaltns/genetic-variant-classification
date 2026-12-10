# Aşama 03 · gnomAD kromozom 22 ön analizi

Bağımsız gnomAD v4.1.1 Exomes kaynağının GRCh38 kromozom 22 VCF dosyasındaki tüm kayıtlar incelendi. Analiz 4.845.199 VCF satırını, 4.845.199 alternatif alel gözlemini ve 4.845.199 benzersiz varyant anahtarını kapsadı. `PASS` durumundaki satır sayısı 1.621.586 (%33,47) olarak ölçüldü. [Kaynak manifesti](../../../configs/data_sources.json) · [Ölçüm özeti](../../manifests/gnomad_chr22_eda.json)

## Kapsam ve yöntem

- Sıkıştırılmış resmî VCF, diske açılmadan sıralı olarak okundu. Okuma `chr22`, konum sırası ve sınırları, GRCh38 başlığı ile AC/AN/AF alan bildirimlerini denetledi. Gözlenen ilk ve son konumlar 10.736.024 ve 50.801.335 idi.
- Satırlar filtre durumuna göre, aleller ise her ALT ayrı sayılarak özetlendi. Tekrar anahtarı `CHROM–POS–REF–ALT` olarak tanımlandı. Dosyada 0 çok alelli satır, 0 tekrarlı anahtar ve 0 ek anahtar gözlemi bulundu. Çok bazlı ve uzunluk değiştiren aleller kaynak gösterimi üzerinden sayıldı. Varyant normalizasyonu entegrasyon tasarımında değerlendirilecek.
- AC alternatif alel sayısını, AN değerlendirilen toplam alel sayısını, AF alternatif alel frekansını gösterir. VCF başlığına göre AN satır başına, AC ve AF ALT başına değerlendirildi. `AF=0`, eksik AF’den ayrı tutuldu. Dağılım kutuları gnomAD’ın ham AF alanı üzerinden hesaplandı.
- SNV referans alelleri aynı GRCh38 kromozomundaki bir bazla karşılaştırıldı. Referansın A, C, G veya T olmadığı konumlar belirsiz sayıldı. Bu ölçüme SNV dışındaki aleller dâhil edilmedi. [NCBI RefSeq NC_000022.11](https://www.ncbi.nlm.nih.gov/nuccore/NC_000022.11)

## Filtre ve alel dağılımı

Aynı VCF satırında görülen filtrelerin birleşimi tek kategori olarak sayıldı. Dosya başlığında `AC0`, düşük güvenli genotipler filtrelendikten sonra alternatif alel sayısının sıfır olduğunu belirtir. `AS_VQSR` varyant kalite filtresini, `InbreedingCoeff` ilgili katsayı filtresini gösterir.

| VCF FILTER değeri | Satır | Pay |
| --- | ---: | ---: |
| `AC0` | 2.323.443 | %47,95 |
| `PASS` | 1.621.586 | %33,47 |
| `AC0;AS_VQSR` | 678.117 | %14,00 |
| `AS_VQSR` | 221.708 | %4,58 |
| `InbreedingCoeff` | 133 | %0,00 |
| `AS_VQSR;InbreedingCoeff` | 118 | %0,00 |
| `AC0;InbreedingCoeff` | 81 | %0,00 |
| `AC0;AS_VQSR;InbreedingCoeff` | 13 | %0,00 |

| Alel türü | Tüm gözlemler | PASS |
| --- | ---: | ---: |
| SNV | 4.442.419 | 1.478.349 |
| Uzunluk değiştiren alel | 402.780 | 143.237 |

![Kromozom üzerindeki satır yoğunluğu ve AF dağılımı](../../figures/gnomad/chr22_quality.png)

## AC, AN ve AF kalitesi

| Alan | Beklenen | Geçerli | Sıfır | Eksik | Geçersiz | Uzunluk uyuşmazlığı nedeniyle kullanılamayan | Uzunluğu uyuşmayan satır |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AC | 4.845.199 | 4.845.199 | 3.001.654 | 0 | 0 | 0 | 0 |
| AN | 4.845.199 | 4.845.199 | 27.382 | 0 | 0 | 0 | 0 |
| AF | 4.845.199 | 4.817.817 | 2.974.272 | 27.382 | 0 | 0 | 0 |

AF değeri 27.382 alel gözleminde (%0,57) eksik, 2.974.272 gözlemde sıfırdı. PASS alt kümesindeki 1.621.586 alel gözleminin 0 tanesinde AF eksik, 0 tanesinde sıfırdı.

Karşılaştırmaya elverişli 4.845.199 gözlemde `AC > AN` olan 0 kayıt görüldü. `AN=0` olan 27.382 gözlemin 0 tanesinde AF mevcuttu. Pozitif AN ve geçerli AC/AF içeren 4.817.817 gözlemde `AF ≈ AC/AN` karşılaştırması yapıldı. Göreli tolerans 5×10⁻⁵ ve mutlak tolerans 10⁻¹² iken 0 uyuşmazlık bulundu.

## GRCh38 referans uyumu

| REF kontrolü | Tüm SNV gözlemleri | PASS SNV gözlemleri |
| --- | ---: | ---: |
| Toplam SNV | 4.442.419 | 1.478.349 |
| Eşleşti | 4.442.419 | 1.478.349 |
| Uyuşmadı | 0 | 0 |
| Referans bazı belirsiz | 0 | 0 |

## Sınırlar ve sonraki aşama

Sonuçlar gnomAD **Exomes** kaynağının kromozom 22 dosyasını tanımlar. Ekzom hedef bölgeleri ve filtre durumu kapsama etki eder. Entegrasyonda gnomAD’da eşleşmeyen bir varyant için AF eksik tutulacaktır. Eşleşen ve AF’si sıfır olan bir kayıt ayrı kodlanacaktır. Sonraki aşamada ortak anahtar, transkript seçimi ve birleştirme çokluğu belgelenecek. Kaynak başına eşleşme ve AF kapsama oranları, birleşik veri setinde sınıf bazında ölçülecek.

## Yeniden çalıştırma

```text
python scripts/download_data.py gnomad
python scripts/download_data.py reference
python scripts/verify_data.py gnomad
python scripts/verify_data.py reference
python scripts/gnomad_chr22_eda.py --figure reports/figures/gnomad/chr22_quality.png
```

[gnomAD veri indirmeleri](https://gnomad.broadinstitute.org/downloads) · [gnomAD v4.1.1 sürüm notu](https://gnomad.broadinstitute.org/news/2026-03-gnomad-v4-1-1/)
