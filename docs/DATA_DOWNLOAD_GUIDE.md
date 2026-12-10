# Sabitlenmiş veri kaynaklarını edinme

Sanal ortam etkinken proje kökünden `python scripts/download_data.py all` çalıştırın. Tek kaynak için `clinvar`, `dbnsfp`, `gnomad` veya `reference` seçin. Ardından `python scripts/verify_data.py` komutunu aynı seçimle çalıştırın.

| Kaynak | Yerel hedef | Sürüm |
|---|---|---|
| ClinVar | `data/raw/clinvar/variant_summary.txt.gz` | NCBI Aralık 2026 aylık arşivi |
| dbNSFP | `data/raw/dbnsfp/dbNSFP4.1a_variant.chr22.gz` ve `dbNSFP4.1a.readme.txt` | v4.1a, kromozom 22 |
| gnomAD | `data/raw/gnomad/gnomad.exomes.v4.1.1.sites.chr22.vcf.bgz` | v4.1.1 Exomes, GRCh38, kromozom 22, yaklaşık 5,08 GB |
| NCBI RefSeq | `data/raw/reference/GRCh38/NC_000022.11.fasta` | GRCh38.p14 kromozom 22 |

Betik, var olan dosyanın boyutunu ve SHA-256 değerini kontrol eder. Manifestte MD5 varsa onu da doğrular. FASTA erişim numarası ve uzunluğu ayrıca sınanır. İndirmeler geçici `.part` dosyasına yazılır. Sunucu byte range destekliyorsa kaldığı yerden devam eder. Tam doğrulama sonrası hedef ad yayımlanır.

Bir kaynak geçici olarak erişilemiyorsa, [sürüm manifestindeki](../configs/data_sources.json) URL’yi kullanarak dosyayı elle edinin. ClinVar’ın tarihli resmi arşivini yerel hedef adıyla proje klasörüne yerleştirin. Bir hash uyuşmazlığında mevcut dosyayı ayrı konumda koruyup doğru sürümü yerleştirin. Sürüm veya beklenen hash değerini değiştirmeden doğrulamayı yeniden çalıştırın.

dbNSFP 4.1a akademik dalı için Zenodo CC BY-NC 4.0 bildirir. REVEL, CADD, PolyPhen-2 ve diğer bileşenler sağlayıcıya özel ek koşullara tabi olabilir. Ham kaynaklar, satır düzeyi skor örnekleri ve türetilmiş aday dosyaları yerelde üretilir. Bu depo için toplulaştırılmış bilimsel bulgular ve grafikler hazırlanmıştır.

[NCBI ClinVar](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/) · [dbNSFP arşivi ve lisans](https://zenodo.org/records/4323592) · [gnomAD indirmeleri](https://gnomad.broadinstitute.org/downloads) · [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/nuccore/NC_000022.11)

