# Kromozom 22 entegrasyon kuralları

Bu ilk birleştirme GRCh38 kromozom 22 ile sınırlıdır. ClinVar Aralık 2026 klinik etiketi, dbNSFP 4.1a biyolojik anotasyonu ve gnomAD v4.1.1 Exomes popülasyon gözlemini sağlar. Çıktı birleşik keşifsel analiz için aday tablodur.

## Anahtar ve örnek kapsamı

1. ClinVar ön analizinin ikili etiket ve çelişki kurallarını uygula. Benign ve likely benign sınıfı `0`, pathogenic ve likely pathogenic sınıfı `1` olur. İnceleme yıldızları denetim alanıdır. İlk eşleştirmede ek bir yıldız eşiği uygulanmaz. Missense adaylarında en az bir ve en az iki yıldız eşiklerinin sayıları ayrı raporlanır.
2. Bir-bazlı `CHROM–POS–REF–ALT` anahtarıyla eşleştir. `chr22` ve `22` aynı kromozomu gösterir. gnomAD’da AC ve AF değerleri karşılık gelen ALT konumundan alınır, AN satır düzeyinde kullanılır. Koordinat dönüşümü ve REF/ALT takası uygulanmaz.
3. ClinVar adaylarını tablonun sol tarafında koru. RefSeq `NC_000022.11` ile uyuşan adaylar dbNSFP ve gnomAD anahtarlarıyla karşılaştırılır. Referans kontrolünü geçemeyen kayıt, sayımda korunur ve `not_checked` ile işaretlenir. Çıktıda her ClinVar varyant anahtarı için bir satır bulunur.

## Missense ve transkript seçimi

dbNSFP kaynak satırları aynı anahtar altında toplanır. Ön analizdeki aynı transkript, protein kimliği, amino asit konumu ve tutarlı HGVS kuralı ile missense kanıtı aranır. Aynı transkriptin missense kanıtlarında birden çok protein veya amino asit sonucu varsa o transkript aday seçiminden çıkarılır ve çatışma sayılır.

Temsilci seçim sırası VEP Canonical, APPRIS principal derecesi, TSL desteği ve son eşitlikte Ensembl transkript kimliğidir. APPRIS principal1–5 ve TSL 1–5 için küçük değer yüksek öncelik taşır. `missense_cohort` değeri, ClinVar REF kontrolü geçen ve bu kurallarla bir missense transkripti seçilebilen kayıtlarda doğrudur. Kaynak gen sembolleri ve aday transkript sayıları denetim için tutulur. Gen bazlı değerlendirme bölümleri ayrıca tasarlanacaktır.

İlk biyolojik alanlar amino asit değişimi ve dört skaler korunmuşluk ölçüsüdür. Bir anahtarda bir skora ait farklı geçerli değerler bulunursa ilgili skor eksik bırakılır ve çatışmalı alan kaydedilir. Hazır patojenite skorları bu ilk entegrasyon tablosunun dışında tutulur. Özellik seçimi ve eksik değer yönetimi sonraki aşamada yapılacaktır.

## gnomAD alanları

| Durum | Anlamı |
| --- | --- |
| `pass_af` | Anahtar bulundu, filtre `PASS`, AF geçerli ve AN pozitif. |
| `pass_no_af` | Anahtar bulundu ve filtre `PASS`, kullanılabilir AF yok. |
| `filtered` | Anahtar bulundu ve kaynak satırı filtreli. |
| `not_observed` | Anahtar bu gnomAD Exomes VCF dosyasında bulunmadı. |
| `not_checked` | ClinVar REF kontrolü geçilmediği için kaynak eşleştirmesi yapılmadı. |

Ham gnomAD filtre ve AC/AN/AF değerleri denetim için korunur. `gnomad_pass_af` yalnızca `pass_af` durumunda değer alır. AF doldurma uygulanmaz. gnomAD durumları aday kohortun üyeliğini belirlemez.

## Yeniden çalıştırma

```text
python scripts/download_data.py all
python scripts/build_chr22_integration.py
```

Betik sabit veri sürümlerini doğrular ve satır düzeyindeki sonucu yerelde `data/processed/chr22_integration.parquet` olarak yazar. GitHub’da kod, yöntem ve toplulaştırılmış ölçümler paylaşılır. [Sabit kaynaklar](../configs/data_sources.json) · [Birleşik kohort ölçümleri](../reports/manifests/chr22_integration.json)
