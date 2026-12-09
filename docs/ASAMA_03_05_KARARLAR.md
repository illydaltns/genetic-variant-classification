# Aşama 03–05 teknik kararları

Bu dosya, ortak dosyaları (README, run_pipeline.py, data_sources.json, TECHNICAL_DECISIONS.md, PROJECT_PROGRESS.md) değiştirmemek için ayrı tutulmuştur. Branch birleştirilirken ekip gerekli özetleri ortak dosyalara ekleyebilir.

## Çalıştırma

```text
python scripts/run_pipeline.py clinvar --replace      # Aşama 01 ara Parquet'leri (yerel)
python scripts/run_pipeline.py dbnsfp --replace       # Aşama 02 ara Parquet'leri (yerel)
python scripts/run_stage03_05.py download             # gnomAD v4.1.1 exomes chr22 (5,08 GB, kaldığı yerden devam)
python scripts/run_stage03_05.py verify
python scripts/run_stage03_05.py gnomad               # Aşama 03
python scripts/run_stage03_05.py integration --min-stars 1   # Aşama 04
python scripts/run_stage03_05.py integrated_eda       # Aşama 05
python -m unittest discover -s tests -v
```

Yeni dosyalar: `configs/gnomad_source.json`, `scripts/run_stage03_05.py`, `src/data_processing/{gnomad_io,gnomad_eda,integration_pilot,integrated_eda,stage_common}.py`, `tests/test_stage03_05.py`, `requirements-stage03.txt`, raporlar `reports/eda/{gnomad,integration,integrated}/`, tablolar ve grafikler `reports/{tables,figures}/{gnomad,integration,integrated}/`, manifestler `reports/manifests/{gnomad_chr22_metrics,pilot_chr22_integration,integrated_eda_metrics}.json`.

## Aşama 03 · gnomAD

| Karar | Seçim | Alternatif | Gerekçe |
|---|---|---|---|
| Veri kümesi | v4.1.1 **exomes** chr22 | genomes v4.1 chr22 | Missense varyantlar kodlayan bölgededir. Exome kümesi yaklaşık 730 bin, genome kümesi yaklaşık 76 bin kişiden oluşur. Genomes dosyası 8,7 GB, exomes 5,1 GB'tır. Genomes ileride duyarlılık analizi olarak eklenebilir. |
| Sürüm | 4.1.1 | 4.1 | 4.1.1, 4.1'in düzeltilmiş yayınıdır. Burak Kaya'nın `burak/gnomad-chr22-pilot` betiğiyle aynı sürümdür. |
| Okuma | BGZF bloklarına göre paralel akış | Tek işlemle `gzip` okuma; `cyvcf2`/`bcftools` | Dosya diske açılmaz ve belleğe alınmaz. Windows'ta derlenmiş VCF kütüphanelerine gerek kalmaz. Paralel okuma yaklaşık 4–5 kat hızlıdır. Sınır satırları önceki grup tamamlar (birim testli). |
| Çok alelli kayıt | Her ALT ayrı kayıt; Number=A alanları indeksle bölünür | Satırı atlamak | ClinVar anahtarıyla birebir eşleşme gerekir. gnomAD v4 VCF'i zaten alel başına satır içerir; `n_alt_alleles` özgün çok alelliliği gösterir. |
| Anahtar | `22:pos:REF:ALT` (chr öneki yok) | `chr22:...` | ClinVar ve dbNSFP aşamalarıyla aynı biçimdir. |
| FILTER | Tüm kayıtlar FILTER ile saklandı | Yalnız PASS | AC0/AS_VQSR bilgisi korunur; PASS kısıtı modelde bayrakla uygulanır. |
| Eksik AF | `null` olarak korundu | 0 ile doldurmak | AN=0 ya da gnomAD'de bulunmama "frekans 0" demek değildir. |
| Saklanan alanlar | AC, AN, AF, nhomalt, grpmax ve AC/AN/AF/nhomalt_grpmax, faf95, faf99, fafmax_faf95_max ve popülasyonu, 9 popülasyon AF'si (afr, amr, asj, eas, fin, mid, nfe, remaining, sas), allele_type, variant_type, lcr, segdup, non_par, was_mixed, rsid | Tüm INFO (415 alan) | Proje kapsamı için gerekenlerle sınırlandı. VEP anotasyonu dbNSFP'den alındığı için alınmadı. |
| v2.1–v4.1 karşılaştırması | dbNSFP missense anahtarlarında `gnomAD_exomes_AF` (v2.1.1) ile v4.1.1 AF | — | dbNSFP'nin taşıdığı eski frekansın güncel kaynakla tutarlılığı gösterildi. |

## Aşama 04 · Pilot entegrasyon

| Karar | Seçim | Alternatif | Gerekçe |
|---|---|---|---|
| Yıldız eşiği | `--min-stars 1` (varsayılan) | 0 veya 2 | 0 yıldız, gerekçesiz gönderimlerdir. 2 yıldızda chr22 yaklaşık 9 bin adaya düşer. Parametreyle değiştirilebilir. |
| Sınıf bazlı akış | Her adımda benign/patojenik sayısı, önceki adıma ve başlangıca göre kalan oran | Yalnız toplam | Proje kararı: eşleşme oranı sınıf bazında raporlanır. |
| Missense | En az bir transkriptte `Missense` (Aşama 02 kuralı) ve REF FASTA ile eşleşmiş | Yalnız canonical transkriptte missense | Aşama 02 ile tutarlıdır. Temsilci transkript sütunlarıyla katı tanıma geçmek kolaydır. |
| Temsilci transkript | VEP_canonical = YES > APPRIS principal > GENCODE basic > en düşük TSL > transkript kimliği | Rastgele, en uzun protein | Belgelenmiş ve deterministik bir sıradır. Hangi kuralın karar verdiği `representative_rule` sütununda saklanır. |
| Gen | Temsilci transkriptin dbNSFP geni (`gene`); tüm missense genleri `missense_genes`; `multi_gene` bayrağı | ClinVar GeneSymbol | Gene göre bölme için transkript düzeyinde tutarlı gen gerekir. ClinVar geni `clinvar_gene` olarak ayrıca saklanır ve uyum oranı raporlanır. |
| Skor listeleri | Transkript başına skorlarda en zararlı değer (SIFT, SIFT4G, FATHMM, PROVEAN için en küçük, diğerlerinde en büyük) | Temsilci transkriptin değeri | PolyPhen-2 ve MutationAssessor değerleri UniProt'a göre hizalıdır, Ensembl transkriptine göre değil. Bu kural dbNSFP rankscore tanımıyla uyumludur. MutationTaster ham skoru tek yönlü olmadığı için çıkarıldı, rankscore'u korundu. SiPhy_29way_pi bir vektör olduğu için çıkarıldı. |
| gnomAD birleştirme | Sol birleştirme; `in_gnomad`, `gnomad_filter`, `gnomad_pass`; eksik AF `null` | İç birleştirme | gnomAD'de bulunmayan (çoğu patojenik) varyantlar kaybolmamalıdır. |
| Tekrar | Varyant anahtarı benzersiz olmalı (assert) | — | Aynı varyant iki kez sayılmamalıdır. |

## Aşama 05 · Birleşik veri analizi

| Karar | Seçim | Gerekçe |
|---|---|---|
| Model | Eğitim yok | Kapsam yalnız keşifsel analizdir. |
| Tek değişkenli ayırt edicilik | ROC-AUC (Mann–Whitney, bağlar ortalama sırayla) ve PR-AUC (average precision); AUC<0,5 ise yön ters çevrilir | Betimseldir. scikit-learn gerekmez. |
| Korelasyon | Spearman, en az %50 kapsamlı ve >5 farklı değerli özellikler; ham skoru olan araçlarda rankscore çıkarıldı | Rankscore, ham skorun sıra dönüşümüdür ve Spearman'da 1'e yakın yapay çiftler üretir. |
| Amino asit hacmi | Zamyatnin 1972 hacimleri (Å³), kodda kaynağıyla birlikte | Yaygın kullanılan çözelti hacimleridir. |
| Sızıntı risk sınıfı | Yüksek: klinik etiketle (ClinVar/HGMD) eğitilmiş ya da AF girdili birleşik skorlar. Orta: klinik kaynaklı dolaylı etiket veya kalibrasyon. Düşük: denetimsiz, korunmuşluk. gnomAD AF: BA1 döngüselliği | Grimm ve ark. (2015) tip 1 ve tip 2 döngüsellik tanımları. |
| Zamansal denetim | ClinVar `LastEvaluated` 2021 öncesi ve sonrası AUC karşılaştırması | Eğitim kümelerinin ham listesi olmadan yapılabilen yaklaşık bir denetimdir. |
| Gen gruplu benzetim | Açgözlü dengeli 5 kat (gen grupları) ve rastgele 5 kat; katların patojenik oranı | Gene göre bölmenin sınıf dengesine etkisini model eğitmeden gösterir. |

## Ortam sapması

Analiz bilgisayarında Windows Uygulama Denetimi (Device Guard), pandas 3.1.2'nin derlenmiş bir modülünü ve uv'nin venv başlatıcısını engelledi. uv ile kurulan Python 3.12.16 standart `venv` ile kullanıldı ve pandas 2.3.3 kuruldu. Diğer sürümler `requirements.txt` ile aynıdır. Aşama 01 akış sayıları bu ortamda aynen üretildi. Ayrıntı: `requirements-stage03.txt`.
