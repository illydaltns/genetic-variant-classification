# Nihai veri seti sözlüğü · Aşama 07

## Yöntem özeti

- **Ne:** `data/final/chr22_final_dataset.parquet` dosyasındaki her sütunun adı, rolü, özellik grubu, kaynağı, tipi, birimi, eksiklik oranı ve sızıntı riski. 4.179 satır (benign 3.326, patojenik 853).
- **Parametreler:** asgari yıldız 1; gnomAD AF politikası: tüm kayıtlar + gnomad_pass bayrağı; yüksek riskli tahminciler hariç.
- **Eksik değerler doldurulmadı.** Doldurma, sızıntıyı önlemek için model eğitiminde yalnız eğitim bölümüne göre yapılmalıdır. Eksik değeri olan her özellik için `missing__<sütun>` bayrağı eklendi.
- Gen kimliği (`gene`, `split_group`) model özelliği değildir; yalnız gen bazlı bölmede kullanılır.

## Özellik grupları

| Grup | Ad | Kaynak | Sızıntı riski | Özellik sayısı |
|---|---|---|---|---:|
| G1 | Biyolojik korunmuşluk | dbNSFP 4.1a | Düşük | 9 |
| G2 | Amino asit özellikleri | Türetilmiş (dbNSFP aaref/aaalt) | Düşük | 9 |
| G3 | Genomik bağlam ve transkript | dbNSFP 4.1a | Düşük | 9 |
| G4 | Hazır patojenite tahmincileri | dbNSFP 4.1a | Düşük, Orta | 18 |
| G5 | Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | Orta (BA1) | 20 |

Varsayılan olarak dışarıda bırakılan yüksek sızıntı riskli G4 araçları (12): `ClinPred_score`, `BayesDel_addAF_score`, `MetaSVM_score`, `MetaLR_score`, `M-CAP_score`, `REVEL_score`, `MVP_score`, `MPC_score`, `VEST4_score`, `MutPred_rankscore`, `fathmm-MKL_coding_score`, `fathmm-XF_coding_score`. `--include-high-risk` ile eklenebilir.

## Sütunlar

| Sütun | Rol | Grup | Kaynak | Tip | Birim | Eksik % | Sızıntı | Açıklama |
|---|---|---|---|---|---|---:|---|---|
| `variant_key` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | Varyant anahtarı chrom:pos:ref:alt (GRCh38) |
| `chrom` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | Kromozom |
| `pos` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | int64 | bp (GRCh38, 1 tabanlı) | 0,0 | — | Konum |
| `ref` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | Referans alel |
| `alt` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | Alternatif alel |
| `label` | Hedef | — | ClinVar / dbNSFP / türetilmiş | int32 | — | 0,0 | — | Hedef: 0 benign/likely benign, 1 pathogenic/likely pathogenic |
| `stars` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | int32 | ClinVar yıldızı (0–4) | 0,0 | — | ClinVar inceleme yıldızı |
| `ClinicalSignificance` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | ClinVar klinik anlam metni |
| `LastEvaluated` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | ClinVar son değerlendirme tarihi |
| `gene` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | Temsilci transkriptin geni (dbNSFP) |
| `clinvar_gene` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | ClinVar GeneSymbol |
| `missense_genes` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | Missense olduğu tüm genler |
| `transcript` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | Temsilci Ensembl transkripti |
| `protein` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | Temsilci Ensembl proteini |
| `aapos` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | int64 | amino asit konumu | 0,0 | — | Amino asit konumu |
| `aaref` | Özellik (kategorik) | G2 · Amino asit özellikleri | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | Düşük | Referans amino asit (kategorik özellik, G2) |
| `aaalt` | Özellik (kategorik) | G2 · Amino asit özellikleri | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | Düşük | Alternatif amino asit (kategorik özellik, G2) |
| `gnomad_filter` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 15,9 | — | gnomAD FILTER değeri |
| `split_group` | Üst veri / hedef | — | ClinVar / dbNSFP / türetilmiş | object | — | 0,0 | — | Gen bazlı bölme için bağlı bileşen kimliği |
| `phyloP100way_vertebrate` | Özellik | G1 · Biyolojik korunmuşluk | dbNSFP 4.1a | float64 | oran/skor | 0,0 | Düşük |  |
| `phyloP30way_mammalian` | Özellik | G1 · Biyolojik korunmuşluk | dbNSFP 4.1a | float64 | oran/skor | 0,0 | Düşük |  |
| `phyloP17way_primate` | Özellik | G1 · Biyolojik korunmuşluk | dbNSFP 4.1a | float64 | oran/skor | 0,0 | Düşük |  |
| `phastCons100way_vertebrate` | Özellik | G1 · Biyolojik korunmuşluk | dbNSFP 4.1a | float64 | oran/skor | 0,0 | Düşük |  |
| `phastCons30way_mammalian` | Özellik | G1 · Biyolojik korunmuşluk | dbNSFP 4.1a | float64 | oran/skor | 0,0 | Düşük |  |
| `phastCons17way_primate` | Özellik | G1 · Biyolojik korunmuşluk | dbNSFP 4.1a | float64 | oran/skor | 0,0 | Düşük |  |
| `GERP++_RS` | Özellik | G1 · Biyolojik korunmuşluk | dbNSFP 4.1a | float64 | oran/skor | 0,1 | Düşük |  |
| `GERP++_NR` | Özellik | G1 · Biyolojik korunmuşluk | dbNSFP 4.1a | float64 | oran/skor | 0,1 | Düşük |  |
| `SiPhy_29way_logOdds` | Özellik | G1 · Biyolojik korunmuşluk | dbNSFP 4.1a | float64 | oran/skor | 0,2 | Düşük |  |
| `aa_volume_diff` | Özellik | G2 · Amino asit özellikleri | Türetilmiş (dbNSFP aaref/aaalt) | float64 | Å³ | 0,0 | Düşük |  |
| `aa_volume_absdiff` | Özellik | G2 · Amino asit özellikleri | Türetilmiş (dbNSFP aaref/aaalt) | float64 | Å³ | 0,0 | Düşük |  |
| `aa_hydropathy_diff` | Özellik | G2 · Amino asit özellikleri | Türetilmiş (dbNSFP aaref/aaalt) | float64 | Kyte–Doolittle birimi | 0,0 | Düşük |  |
| `aa_hydropathy_absdiff` | Özellik | G2 · Amino asit özellikleri | Türetilmiş (dbNSFP aaref/aaalt) | float64 | Kyte–Doolittle birimi | 0,0 | Düşük |  |
| `aa_charge_change` | Özellik | G2 · Amino asit özellikleri | Türetilmiş (dbNSFP aaref/aaalt) | int8 | oran/skor | 0,0 | Düşük |  |
| `aa_polarity_change` | Özellik | G2 · Amino asit özellikleri | Türetilmiş (dbNSFP aaref/aaalt) | int8 | oran/skor | 0,0 | Düşük |  |
| `aa_to_proline` | Özellik | G2 · Amino asit özellikleri | Türetilmiş (dbNSFP aaref/aaalt) | int8 | oran/skor | 0,0 | Düşük |  |
| `aa_from_glycine` | Özellik | G2 · Amino asit özellikleri | Türetilmiş (dbNSFP aaref/aaalt) | int8 | oran/skor | 0,0 | Düşük |  |
| `aa_cysteine_change` | Özellik | G2 · Amino asit özellikleri | Türetilmiş (dbNSFP aaref/aaalt) | int8 | oran/skor | 0,0 | Düşük |  |
| `missense_transcripts` | Özellik | G3 · Genomik bağlam ve transkript | dbNSFP 4.1a | int64 | transkript sayısı | 0,0 | Düşük |  |
| `multi_gene` | Özellik | G3 · Genomik bağlam ve transkript | dbNSFP 4.1a | int8 | oran/skor | 0,0 | Düşük |  |
| `is_canonical` | Özellik | G3 · Genomik bağlam ve transkript | dbNSFP 4.1a | int8 | oran/skor | 0,0 | Düşük |  |
| `bStatistic_converted_rankscore` | Özellik | G3 · Genomik bağlam ve transkript | dbNSFP 4.1a | float64 | oran/skor | 0,4 | Düşük |  |
| `integrated_fitCons_score` | Özellik | G3 · Genomik bağlam ve transkript | dbNSFP 4.1a | float64 | oran/skor | 0,1 | Düşük |  |
| `GM12878_fitCons_score` | Özellik | G3 · Genomik bağlam ve transkript | dbNSFP 4.1a | float64 | oran/skor | 0,1 | Düşük |  |
| `H1-hESC_fitCons_score` | Özellik | G3 · Genomik bağlam ve transkript | dbNSFP 4.1a | float64 | oran/skor | 0,1 | Düşük |  |
| `HUVEC_fitCons_score` | Özellik | G3 · Genomik bağlam ve transkript | dbNSFP 4.1a | float64 | oran/skor | 0,1 | Düşük |  |
| `GenoCanyon_score` | Özellik | G3 · Genomik bağlam ve transkript | dbNSFP 4.1a | float64 | oran/skor | 0,1 | Düşük |  |
| `SIFT_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 5,2 | Düşük |  |
| `SIFT4G_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 2,1 | Düşük |  |
| `PROVEAN_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 4,9 | Düşük |  |
| `LRT_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 14,4 | Düşük |  |
| `MutationAssessor_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 23,3 | Düşük |  |
| `LIST-S2_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 6,9 | Düşük |  |
| `CADD_raw` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 0,0 | Düşük |  |
| `CADD_phred` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 0,0 | Düşük |  |
| `DANN_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 0,1 | Düşük |  |
| `PrimateAI_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 8,9 | Düşük |  |
| `Eigen-raw_coding_rankscore` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 0,8 | Düşük |  |
| `Eigen-PC-raw_coding_rankscore` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 0,8 | Düşük |  |
| `Polyphen2_HDIV_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 19,1 | Orta |  |
| `Polyphen2_HVAR_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 19,1 | Orta |  |
| `FATHMM_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 8,3 | Orta |  |
| `MutationTaster_converted_rankscore` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 0,3 | Orta |  |
| `DEOGEN2_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 11,7 | Orta |  |
| `BayesDel_noAF_score` | Özellik | G4 · Hazır patojenite tahmincileri | dbNSFP 4.1a | float64 | oran/skor | 2,3 | Orta |  |
| `gnomad_log10_af` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | log10(AF) | 16,0 | Orta (BA1) |  |
| `gnomad_af` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 16,0 | Orta (BA1) |  |
| `gnomad_af_grpmax` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 18,8 | Orta (BA1) |  |
| `gnomad_faf95` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 15,9 | Orta (BA1) |  |
| `gnomad_fafmax_faf95_max` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 26,5 | Orta (BA1) |  |
| `gnomad_nhomalt` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | birey sayısı | 15,9 | Orta (BA1) |  |
| `gnomad_an` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | alel sayısı | 15,9 | Orta (BA1) |  |
| `gnomad_af_afr` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 16,0 | Orta (BA1) |  |
| `gnomad_af_amr` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 16,1 | Orta (BA1) |  |
| `gnomad_af_asj` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 16,1 | Orta (BA1) |  |
| `gnomad_af_eas` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 16,0 | Orta (BA1) |  |
| `gnomad_af_fin` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 16,1 | Orta (BA1) |  |
| `gnomad_af_mid` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 16,1 | Orta (BA1) |  |
| `gnomad_af_nfe` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 16,0 | Orta (BA1) |  |
| `gnomad_af_sas` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 16,1 | Orta (BA1) |  |
| `gnomad_af_remaining` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 16,0 | Orta (BA1) |  |
| `in_gnomad` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | int8 | oran/skor | 0,0 | Orta (BA1) |  |
| `gnomad_pass` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | int8 | oran/skor | 0,0 | Orta (BA1) |  |
| `gnomad_lcr` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 15,9 | Orta (BA1) |  |
| `gnomad_segdup` | Özellik | G5 · Popülasyon frekansı (gnomAD v4.1.1 exomes) | gnomAD v4.1.1 exomes | float64 | oran/skor | 15,9 | Orta (BA1) |  |

Ayrıca 43 eksiklik bayrağı (`missing__<sütun>`, int8, 1 = eksik) vardır.
