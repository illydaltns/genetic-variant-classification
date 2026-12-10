# Ekip başlangıç rehberi

1. Git ve 64 bit Python 3.12 kurun. GitHub hesabınızla yetkili depo sayfasını açın. **Code** menüsünden klon adresini kopyalayın.
2. Terminalde `git clone` komutunun ardından kopyaladığınız adresi verin. `cd genetic-variant-classification` ile proje köküne geçin.
3. Windows’ta `powershell -ExecutionPolicy Bypass -File scripts/setup.ps1`, Unix’te `bash scripts/setup.sh` çalıştırın. Windows’ta `.\.venv\Scripts\Activate.ps1`, Unix’te `source .venv/bin/activate` ile ortamı etkinleştirin.
4. `python scripts/download_data.py all`, ardından `python scripts/verify_data.py all` çalıştırın. Bu seçim yaklaşık 5,08 GB’lık gnomAD girdisini de indirir. Yalnız bir aşama gerekiyorsa [veri kılavuzundaki](DATA_DOWNLOAD_GUIDE.md) seçimleri kullanın.
5. `python -m unittest discover -s tests -v` ile birim testlerini çalıştırın.
6. Raporları GitHub’dan inceleyin veya `python -m jupyterlab` ile Notebook’ları açın. Proje çekirdeğini seçin. Notebook hücrelerini yeniden çalıştırmak için önce yerel analiz çıktıları gerekir.
7. ClinVar ve dbNSFP analizleri için `python scripts/run_pipeline.py all --replace` kullanın. Bu açık seçim, mevcut türetilmiş çıktıların güncellenmesine izin verir. gnomAD için [bağımsız analiz komutunu](../reports/eda/gnomad/GNOMAD_ON_ANALIZ_RAPORU.md#yeniden-çalıştırma) kullanın.
8. Geliştirme için `git switch -c konu/kisa-ad` ile branch açın. `git status --short` ve `git diff` ile değişiklikleri denetleyin. Yalnızca seçtiğiniz dosyaları `git add -- dosya` ile hazırlayın ve `git diff --cached` ile inceleyin.
9. Kısa, anlamlı mesajla commit oluşturun. Ekip yöneticisinin onayıyla kendi branch’inizi mevcut özel GitHub deposuna gönderin ve ana branch’e pull request açın. Kullanıcı veya token bilgilerini proje dosyalarına yazmayın.

Depo erişimi için ekip yöneticisinin GitHub üzerinden verdiği yetkiyi kullanın. Ana branch için pull request incelemesi ve geçmişi koruyan bir birleştirme akışı uygundur.

