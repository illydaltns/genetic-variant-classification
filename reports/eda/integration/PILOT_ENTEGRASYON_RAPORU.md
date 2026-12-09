# Pilot veri entegrasyonu raporu · Aşama 04

## Yöntem özeti

- **Ne yapıldı:** ClinVar kromozom 22 adayları (Aşama 01), dbNSFP 4.1a missense adayları ve transkript anotasyonları (Aşama 02) ile gnomAD v4.1.1 exome frekansları (Aşama 03) aynı genomik anahtar (`kromozom:pozisyon:REF:ALT`, GRCh38) üzerinden birleştirildi. Sonuç, varyant başına bir satır içeren `data/processed/pilot_chr22_integrated.parquet` dosyasıdır (4.179 varyant).
- **Neden yapıldı:** Model eğitimi için etiket (ClinVar), biyolojik ve hazır tahmin özellikleri (dbNSFP) ile popülasyon frekansı (gnomAD) tek tabloda olmalıdır. Her filtre adımında benign ve patojenik sınıfların ayrı sayılması, filtrelerin sınıf dengesini nasıl değiştirdiğini gösterir. Bu, proje kararı olarak raporlanmalıdır.
- **Ne bulundu:** 33.080 ClinVar adayından (benign 29.452, patojenik 3.628) yıldız ≥1 ve missense filtrelerinden sonra 4.179 varyant kaldı (benign 3.326, patojenik 853; patojenik payı %20,41). Kalan oranı benign sınıfta %11,29, patojenik sınıfta %23,51 oldu. gnomAD’de bulunan varyant 3.513, bulunmayan 666.
- **Alınan kararlar:** Asgari yıldız 1 (en az bir gönderenin kriter sunması). Missense, en az bir transkriptte missense olmak olarak tanımlandı. Temsilci transkript sırası: VEP canonical > APPRIS principal > GENCODE basic > en düşük TSL > transkript kimliği. Liste hâlindeki skorlarda en zararlı değer alındı. gnomAD sol birleştirmeyle eklendi; eksik AF sıfırla doldurulmadı. Alternatifler aşağıdadır.

## 1. Girdiler

- `data/interim/clinvar/clinvar_grch38_chr22_candidates.parquet` · SHA-256 `ca8fabcd94f981b8…`, 33.080 satır
- `data/interim/dbnsfp/dbnsfp_chr22_reference_validation.parquet` · SHA-256 `c0fff737574007ba…`, 1.713.387 satır
- `data/interim/dbnsfp/dbnsfp_chr22_missense_candidates.parquet` · SHA-256 `c68d8d24e606de23…`, 1.578.711 satır
- `data/interim/dbnsfp/dbnsfp_chr22_transcript_annotations.parquet` · SHA-256 `57c6e572a50204a4…`, 4.879.963 satır
- `data/interim/dbnsfp/dbnsfp_chr22_normalized.parquet` · SHA-256 `c0864b69ac208326…`, 1.731.139 satır
- `data/interim/gnomad/gnomad_exomes_chr22.parquet` · SHA-256 `1a1a7f8f47580ea7…`, 4.845.199 satır

## 2. Sınıf bazında akış

| Adım | Benign | Patojenik | Toplam | Benign kalan % (önceki) | Patojenik kalan % (önceki) | Patojenik payı |
|---|---:|---:|---:|---:|---:|---:|
| 1 · ClinVar chr22 adayı | 29.452 | 3.628 | 33.080 | 100,00 | 100,00 | 10,97 |
| 2 · Yıldız filtresi | 28.774 | 3.327 | 32.101 | 97,70 | 91,70 | 10,36 |
| 3 · dbNSFP anahtarı | 3.371 | 3.257 | 6.628 | 11,72 | 97,90 | 49,14 |
| 4 · Missense | 3.326 | 853 | 4.179 | 98,67 | 26,19 | 20,41 |
| 5a · gnomAD’de bulunan | 3.094 | 419 | 3.513 | 93,02 | 49,12 | 11,93 |
| 5b · gnomAD’de bulunmayan | 232 | 434 | 666 | 6,98 | 50,88 | 65,17 |

5a ve 5b satırlarındaki yüzdeler 4. adıma göredir. [flow_by_class.csv](../../tables/integration/flow_by_class.csv)

3. adımda benign adayların büyük bölümü (%88,28) düştü, patojeniklerin ise çoğu kaldı. Bunun nedeni, dbNSFP’nin yalnız protein dizisini değiştiren (nonsynonymous) ve splice-site SNV’lerini içermesidir. ClinVar’daki benign SNV’lerin çoğu sinonim, intronik veya UTR varyantıdır ve dbNSFP’de yer almaz. 4. adımda ise patojenik varyantların büyük bölümü stop-gain veya splice-site olduğu için missense kapsamı dışında kaldı (3. bölüm). Sonuçta patojenik payı %10,97 düzeyinden %20,41 düzeyine çıktı.

## 3. Missense olmayan dbNSFP eşleşmeleri

dbNSFP’de bulunup hiçbir transkriptte missense olmayan anahtarların sonuç kategorileri (sütunlar: 0 benign, 1 patojenik):

- Başlangıç kodonu belirsiz: benign 4, patojenik 33
- Splice-site: benign 9, patojenik 889
- Stop-gain: benign 31, patojenik 1.474
- Stop-loss: benign 1, patojenik 8

Patojenik sınıfta stop-gain ve splice-site gibi kayıpların oranı yüksektir; bu varyantlar missense kapsamı dışında bırakıldı.

## 3b. Yıldız eşiğine duyarlılık

Missense adımından sonra kalan varyant sayısı, farklı asgari yıldız eşikleri için:

| Asgari yıldız | Benign | Patojenik | Toplam | Patojenik payı | gnomAD’de bulunan |
|---:|---:|---:|---:|---:|---:|
| 0 | 3.443 | 1.020 | 4.463 | %22,85 | 3.683 |
| 1 | 3.326 | 853 | 4.179 | %20,41 | 3.513 |
| 2 | 1.041 | 340 | 1.381 | %24,62 | 1.276 |
| 3 | 5 | 13 | 18 | %72,22 | 16 |
| 4 | 0 | 0 | 0 | — | 0 |

[star_threshold_sensitivity.csv](../../tables/integration/star_threshold_sensitivity.csv)

## 4. Temsilci transkript

- VEP_canonical: 3.866
- GENCODE basic: 261
- En düşük TSL: 39
- APPRIS principal: 13
- Birden fazla missense transkripti olan varyant: 2.834
- Missense transkriptleri birden fazla gene ait olan varyant: 43. Bu varyantlarda gen, temsilci transkriptin genidir; tüm genler `missense_genes` sütununda saklanır.
- Temsilci gen ile ClinVar GeneSymbol uyumu: %98,71.

## 5. gnomAD birleştirmesi

- gnomAD’de bulunan 3.513, bunlardan PASS 3.342. AF tanımsız (AN=0) 1.
- gnomAD’de bulunmayan varyantlarda `gnomad_af` boştur. Bu durum “gözlenmedi” ya da “kapsanmadı” anlamına gelebilir; ayrım `in_gnomad` bayrağıyla korunur. Model aşamasında bu değer için açık bir eksik değer stratejisi seçilmelidir.

## 6. Kararlar ve alternatifler

- **Yıldız eşiği 1:** 0 yıldız, gerekçe sunmayan gönderimlerdir. 2 yıldızda kalan varyant sayısı belirgin biçimde azalır (3b bölümü) ve gen çeşitliliği düşer. `--min-stars` ile 0–4 arası yeniden çalıştırılabilir.
- **Missense tanımı:** “En az bir transkriptte missense” seçildi. Alternatif “yalnız canonical transkriptte missense” daha katıdır; temsilci transkript bilgisi bu alternatife geçişi kolaylaştırır.
- **Skor listeleri:** En zararlı değer alındı (SIFT, SIFT4G, FATHMM, PROVEAN için en küçük; diğerleri için en büyük). Bu kural dbNSFP rankscore tanımıyla uyumludur. MutationTaster ham skoru tek yönlü olmadığı için çıkarıldı; rankscore korundu.
- **Gen:** Gene göre bölme için temsilci transkriptin dbNSFP geni kullanıldı. ClinVar GeneSymbol ayrıca saklandı.
