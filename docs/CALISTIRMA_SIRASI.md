# Çalıştırma sırası · baştan sona (kromozom 22 pilotu)

Bu belge, projedeki tüm aşamaların hangi komutla ve hangi sırayla çalıştırıldığını tek yerde toplar. Her aşama bir önceki aşamanın yerel çıktılarını (`data/interim`, `data/processed`) kullanır; bu klasörler depoya eklenmez ve yeniden üretilir. Ayrıntılar ve kararlar ilgili aşama belgesindedir.

## 0. Kurulum

```text
scripts/setup.ps1                      # Windows (Linux/macOS: bash scripts/setup.sh) — Python 3.12 sanal ortamı
pip install -r requirements-modeling-zeynep.txt   # requirements.txt → stage03 → stage06 → modelleme zinciri
```

Windows'ta komutlar `.venv\Scripts\python.exe` ile çalıştırılabilir; Türkçe çıktılar için `-X utf8` önerilir.

## 1. Veri indirme ve doğrulama (Aşama 01–02 girdileri)

```text
python scripts/download_data.py all     # ClinVar, dbNSFP 4.1a, referans genom
python scripts/verify_data.py all
```

## 2. Aşama 01–02 · ClinVar ve dbNSFP ön işleme

```text
python scripts/run_pipeline.py clinvar --replace
python scripts/run_pipeline.py dbnsfp --replace
```

Belgeler: `README.md`, `docs/DATA_DICTIONARY_CLINVAR.md`, `docs/DATA_DICTIONARY_DBNSFP.md`.

## 3. Aşama 03–05 · gnomAD, pilot entegrasyon, birleşik analiz

```text
python scripts/run_stage03_05.py download             # gnomAD v4.1.1 exomes chr22 (~5 GB)
python scripts/run_stage03_05.py verify
python scripts/run_stage03_05.py gnomad               # Aşama 03
python scripts/run_stage03_05.py integration --min-stars 1   # Aşama 04
python scripts/run_stage03_05.py integrated_eda       # Aşama 05
```

Belge: `docs/ASAMA_03_05_KARARLAR.md`.

## 4. Aşama 06–07 · nihai veri seti, özellik grupları, gen bazlı bölmeler

```text
python scripts/build_final_dataset.py                 # ≥1 yıldız, gen bazlı 70/15/15 ve rastgele bölme, yüksek riskli araçlar hariç
python scripts/build_report_06.py                     # Aşama 06 raporu (md + docx)
```

Belge: `docs/ASAMA_06_07_KARARLAR.md`, `docs/VERI_SOZLUGU_NIHAI.md`.

## 5. Modelleme pilotu, sızıntı denetimi, ayar, nihai değerlendirme

Sıra önemlidir: sızıntı denetimi ana özellik setini (c seti, `configs/feature_groups_v2.json`) belirler; hiperparametre ayarı bu seti kullanır; nihai değerlendirme ve yöntemsel iyileştirmeler ayarlı parametreleri (`reports/manifests/tuned_best_params.json`) kullanır.

```text
python scripts/run_modeling.py                        # pilot modeller ve özellik seti karşılaştırması
python -X utf8 -m src.modeling.leakage                # sızıntı denetimi (a–d setleri)
python scripts/run_tuning.py                          # Optuna ayarı (60 deneme/model) + rapor
python -X utf8 -m src.modeling.final_eval             # nihai model, eşik, kalibrasyon, SHAP, hata analizi
```

Raporlar: `reports/eda/modeling/MODELLEME_PILOT_RAPORU.md`, `SIZINTI_DENETIMI_RAPORU.md`, `HIPERPARAMETRE_AYARI_RAPORU.md`, `NIHAI_MODEL_DEGERLENDIRME_RAPORU.md`, `OLCEKLEME_PLANI.md`.

## 6. Yöntemsel iyileştirmeler

```text
python -X utf8 -m src.modeling.nested_cv --trials 25  # iç içe gen gruplu CV (uzun sürer)
python -X utf8 -m src.modeling.methods --boot 2000 --acmg-boot 10000   # dairesellik, tek araçlar, eşli testler, PP3/BP4 (nested_cv çıktısını kullanır)
python -X utf8 -m src.modeling.leakage_check          # c/d sütun denetimi, zamansal alt küme, c− seti
python -X utf8 -m src.modeling.deep_checks            # etiket kalitesi, c ve c− çoklu ölçüt, hata biyolojisi, SHAP kararlılığı
python -X utf8 -m src.modeling.methods_report         # YONTEMSEL_IYILESTIRMELER_RAPORU.md
python scripts/build_report_06.py --convert reports/eda/modeling/YONTEMSEL_IYILESTIRMELER_RAPORU.md reports/eda/modeling/YONTEMSEL_IYILESTIRMELER_RAPORU.docx
```

Belgeler: `docs/MODEL_KARTI.md`, `docs/VERI_SETI_BELGESI.md`.

## 7. Testler

```text
python -m unittest discover -s tests -v
```

Testler sentetik veriyle çalışır; `test_modeling.py` içindeki gerçek bölme testi, yerel `data/splits` çıktıları yoksa atlanır.
