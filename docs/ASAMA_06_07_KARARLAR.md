# Aşama 06–07 kararları

## Yöntem özeti

- **Aşama 07 (nihai veri seti):** Aşama 04 entegrasyon kuralları yeniden çalıştırılarak kromozom 22 missense kohortu oluşturuldu. Özellikler G1–G5 gruplarına ayrıldı. Eksik değerler doldurulmadı; eksiklik bayrakları eklendi. Gen bazlı ve rastgele katmanlı bölmeler (80/20 ve 70/15/15) üretildi. Çıktılar: `data/final/chr22_final_dataset.parquet`, `data/splits/chr22_final_*.parquet`, `reports/manifests/final_dataset_manifest.json`, `docs/VERI_SOZLUGU_NIHAI.md`.
- **Aşama 06 (genel ön analiz raporu):** Aşama 01–05 ve 07 tek raporda birleştirildi: `reports/GENEL_ON_ANALIZ_RAPORU.md` ve `.docx`.
- Model eğitimi yapılmadı.

## Çalıştırma

```text
python scripts/build_final_dataset.py                      # varsayılan: ≥1 yıldız, 80/20, yüksek riskli araçlar hariç
python scripts/build_final_dataset.py --min-stars 0 --af-pass-only   # ekip pilotunun kohort ve AF kuralı
python scripts/build_final_dataset.py --include-high-risk
python scripts/build_report_06.py                          # Aşama 06 raporu (md + docx)
python -m unittest discover -s tests
```

## Özellik grupları (G1–G5)

Tanım dosyası: `configs/feature_groups.json`. Rankscore sütunları, ham skorun sıralı kopyası oldukları için çıkarıldı. Yalnız rankscore'u olan araçlarda (Eigen, MutationTaster, MutPred) rankscore kullanıldı.

| Grup | Ad | Sütunlar | Kaynak | Sızıntı riski |
|---|---|---|---|---|
| G1 | Biyolojik korunmuşluk | phyloP100way_vertebrate, phyloP30way_mammalian, phyloP17way_primate, phastCons100way_vertebrate, phastCons30way_mammalian, phastCons17way_primate, GERP++_RS, GERP++_NR, SiPhy_29way_logOdds | dbNSFP 4.1a | Düşük |
| G2 | Amino asit özellikleri | aaref, aaalt (kategorik), aa_volume_diff/absdiff (Zamyatnin 1972), aa_hydropathy_diff/absdiff (Kyte–Doolittle 1982), aa_charge_change, aa_polarity_change, aa_to_proline, aa_from_glycine, aa_cysteine_change | Türetilmiş | Düşük |
| G3 | Genomik bağlam ve transkript | missense_transcripts, multi_gene, is_canonical, bStatistic, integrated/GM12878/H1-hESC/HUVEC fitCons, GenoCanyon | dbNSFP 4.1a | Düşük |
| G4 | Hazır tahminciler, düşük risk | SIFT, SIFT4G, PROVEAN, LRT, MutationAssessor, LIST-S2, CADD raw/phred, DANN, PrimateAI, Eigen, Eigen-PC | dbNSFP 4.1a | Düşük |
| G4 | Hazır tahminciler, orta risk | PolyPhen-2 HDIV/HVAR, FATHMM, MutationTaster, DEOGEN2, BayesDel_noAF | dbNSFP 4.1a | Orta |
| G4 | Hazır tahminciler, yüksek risk (varsayılan hariç) | ClinPred, BayesDel_addAF, MetaSVM, MetaLR, M-CAP, REVEL, MVP, MPC, VEST4, MutPred, fathmm-MKL, fathmm-XF | dbNSFP 4.1a | Yüksek |
| G5 | Popülasyon frekansı | gnomad_af, log10 AF, grpmax AF, faf95, fafmax, nhomalt, AN, 9 alt popülasyon AF, in_gnomad, gnomad_pass, lcr, segdup | gnomAD v4.1.1 | Orta (BA1) |

## Kararlar ve alternatifler

| Konu | Seçim | Alternatif | Gerekçe |
|---|---|---|---|
| Asgari yıldız | 1 (`--min-stars`) | 0 (ekip pilotu, 4.463 varyant), 2 (1.381) | 0 yıldız, gerekçe sunmayan gönderimlerdir; 1 yıldız proje planındaki etiket güveni ölçütüdür. 0 ve 2 ile de üretilebilir. |
| Filtreli gnomAD kayıtları | AF korunur, `gnomad_pass` bayrağı eklenir | `--af-pass-only`: PASS dışı kayıtta tüm gnomAD değerleri eksik (ekip pilotu) | Filtreli kaydın AF'si bilgi taşır; filtre durumu ayrı özellik olarak modelde denenebilir. Ekip yaklaşımı tek bayrakla elde edilir. |
| Yüksek riskli tahminciler | Varsayılan hariç | `--include-high-risk` | ClinVar/HGMD ile eğitilmiş araçlar etiket sızıntısı taşır (Grimm 2015). Karşılaştırma deneyinde ayrıca kullanılabilir. |
| Eksik değer | Doldurulmadı; `missing__<sütun>` bayrağı | Medyan doldurma (ekip pilotunda eğitim medyanı) | Doldurma, eğitim bölümüne göre model hattının içinde yapılmalı; nihai veri seti modelden bağımsız kalır. |
| Gen bazlı bölme | Gen sembolü (ClinVar + dbNSFP), transkript ve protein kimliği üzerinden bağlı bileşenler; büyükten küçüğe, sınıf hedefine en çok yaklaştıran bölüme atama | Yalnız temsilci gene göre gruplama; StratifiedGroupKFold | Ekip pilotunun yöntemiyle aynıdır (çok genli varyantlar genleri birbirine bağlar). Aynı ayarlarla (0 yıldız, PASS AF) ekip sonucuyla birebir aynı bileşen sayısı (343) ve en büyük bileşen (271) elde edildi. |
| Bölme oranı | 80/20 ana | 70/15/15 (ikisi de üretilir) | Proje planı: hiperparametre araması başlayana kadar 80/20. Ekip pilotu 70/15/15 kullanır. |
| Rastgele bölme | Sınıf katmanlı, aynı tohum (2026) | — | Gen bazlı bölmeyle karşılaştırma için; genlerin bölümler arasında paylaşıldığı raporlanır. |
| Amino asit özellikleri | Hacim, hidropati, yük, polarite, prolin/glisin/sistein göstergeleri | BLOSUM62, Grantham uzaklığı | Kaynağı açık, kısa tablolar; BLOSUM/Grantham sonraki sürümde eklenebilir. |
| Gen kimliği | Özellik değil | Gen düzeyi istatistikler | Gen bazlı değerlendirmede ezberlemeye ve sızıntıya yol açar. |

## Ekip pilotu (Burak) ile farklar

Ekip pilotunun Aşama 06'sı (`scripts/prepare_chr22_model_data.py`, uzak branch `burak/gnomad-chr22-pilot`) yalnız okunarak incelendi; o branch değiştirilmedi.

| Konu | Ekip pilotu | Bu çalışma |
|---|---|---|
| Kohort | Yıldız eşiği yok (4.463) | Varsayılan ≥1 yıldız (4.179); `--min-stars 0` ile 4.463 |
| Özellikler | 4 korunmuşluk skoru + 40 amino asit göstergesi + log10 AF + AF eksiklik bayrağı | G1–G5, 65 sayısal özellik + 2 kategorik + 43 eksiklik bayrağı |
| Eksik değer | Eğitim medyanıyla doldurma | Doldurma yok |
| Bölme | 70/15/15, bağlı bileşen | 80/20 ana + 70/15/15, aynı bağlı bileşen yöntemi |
| AF | Yalnız PASS | Varsayılan tüm kayıtlar + bayrak; `--af-pass-only` ile aynı |
