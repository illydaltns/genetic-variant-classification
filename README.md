# Genetic Variant Classification

Bilgisayar mühendisliği bitirme projesi, insan missense SNV’lerinin klinik patojenitesini sınıflandırmayı amaçlar. Araştırma sorusu, biyolojik, popülasyon ve hazır tahmin özelliklerinin rastgele ve gen bazlı ayrımlardaki katkısıdır.

## Veri kaynakları ve kapsam

- ClinVar Aralık 2026 arşivi, germline klinik etiket kaynağı. Aşama 01–01.2 tamamlandı. 9.356.507 ham satır, 1.544.531 benzersiz GRCh38 aday SNV ve 18 grafik.
- dbNSFP 4.1a, 16 Haziran 2020, akademik kromozom 22 pilotu. Aşama 02 tamamlandı. 1.731.139 satır, 367 sütun, 1.713.387 benzersiz anahtar, 1.578.711 hizalanmış missense adayı ve 17 grafik.
- NCBI RefSeq NC_000022.11, GRCh38.p14 kromozom 22, 50.818.468 baz. Referans doğrulaması dbNSFP ve ClinVar için ayrı yapıldı.
- Bağımsız gnomAD, veri entegrasyonu ve model eğitimi planlanan aşamalardır.

[Veri indirme ve lisans kılavuzu](docs/DATA_DOWNLOAD_GUIDE.md) · [Kaynak manifesti](configs/data_sources.json) · [Proje ilerlemesi](docs/PROJECT_PROGRESS.md)

## Kurulum

Git ve 64 bit Python 3.12 kullanın. Analiz ortamında Python 3.12.14 kullanıldı. Gereksinimler analiz, görselleştirme ve Jupyter için doğrulanmış paket sürümlerini sabitler. Birim testleri Python’un `unittest` modülünü kullanır. Tam iki aşama için birkaç GB boş disk ve eşzamanlı iş yüklerine ek olarak en az 8 GiB kullanılabilir bellek önerilir.

GitHub’da depo açıldıktan sonra depo sayfasındaki **Code** menüsünden klon adresini kopyalayın ve `git clone` ile klonlayın. [Sıfırdan ekip rehberi](docs/GETTING_STARTED.md)

Windows PowerShell, proje kökünde:

```powershell
powershell -ExecutionPolicy Bypass -File scripts/setup.ps1
.\.venv\Scripts\Activate.ps1
```

Linux ve macOS, proje kökünde:

```bash
bash scripts/setup.sh
source .venv/bin/activate
```

## Veri indirme, doğrulama ve analiz

Komutlar etkin proje sanal ortamında çalıştırılır.

```text
python scripts/download_data.py clinvar
python scripts/download_data.py dbnsfp
python scripts/download_data.py reference
python scripts/verify_data.py all
python -m unittest discover -s tests -v
```

Üç kaynağı birlikte almak için `python scripts/download_data.py all` kullanın. Doğrulanmış yerel dosyalar yeniden indirilmez.

Yayımlanmış sonuçları güncellemek istediğinizde:

```text
python scripts/run_pipeline.py clinvar --replace
python scripts/run_pipeline.py dbnsfp --replace
```

Her iki aşama için `python scripts/run_pipeline.py all --replace` kullanın. `figures --replace` ve `notebooks --replace` yalnızca mevcut yerel ara çıktıların sunumunu yeniler. Windows’ta etkinleştirme engellenirse aynı komutları `.venv\Scripts\python.exe` ile çalıştırabilirsiniz. Kurulumun seçtiği Python yanlışsa `scripts/setup.ps1 -Python` parametresiyle Python 3.12 yürütülebilir dosyasını belirtin. Linux/macOS için `PYTHON=python3.12 bash scripts/setup.sh` kullanılabilir.

## Klasörler ve sonuçlar

- `configs/` sabit sürüm ve hash bildirimi. `scripts/` kurulum, indirme, doğrulama ve çalışma komutları.
- `src/` analiz modülleri, `tests/` kontrollü küçük örnekler.
- `data/raw/` yerel ham kaynaklar, `data/interim/` yerel aday ve kalite Parquet’leri. `logs/` yerel ölçümler ve çalışma önbelleği.
- `reports/` bilimsel raporlar, grafikler ve toplulaştırılmış istatistikler. `notebooks/` görüntülenebilir, çalıştırılmış çıktı dosyaları.

`python -m jupyterlab` ile **Python 3.12 (Genetic Variant Classification)** çekirdeğini seçin. Kayıtlı sonuçları GitHub üzerinde de görüntüleyebilirsiniz. Hücreleri yeniden yürütmek için önce yerel analiz CSV, Parquet ve ölçümlerini üretin.

[ClinVar raporu](reports/eda/clinvar/CLINVAR_ON_ANALIZ_RAPORU.md) · [ClinVar doğrulama raporu](reports/eda/clinvar/ASAMA_01_1_DOGRULAMA_RAPORU.md) · [dbNSFP raporu](reports/eda/dbnsfp/DBNSFP_ON_ANALIZ_RAPORU.md) · [GitHub hazırlık raporu](reports/GITHUB_HAZIRLIK_RAPORU.md)

## Bilimsel sınırlılıklar ve atıf

ClinVar adayları eğitim veri seti statüsünden önce transkript düzeyinde missense doğrulaması gerektirir. dbNSFP sonuçları kromozom 22 ve 4.1a anotasyon sürümüyle sınırlıdır. Hazır skorların eğitim kümeleri, ClinVar veya benzer klinik kaynaklarla örtüşebilir. Kaynak paketlerinin yeniden dağıtımı yerine izinli resmi indirme tercih edilir.

- [NCBI ClinVar erişim ve yayın bilgileri](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/)
- [Liu ve ark. dbNSFP v4](https://doi.org/10.1186/s13073-020-00803-9) · [Zenodo veri sürümü ve koşulları](https://zenodo.org/records/4323592)
- [NCBI RefSeq kromozom 22](https://www.ncbi.nlm.nih.gov/nuccore/NC_000022.11)

