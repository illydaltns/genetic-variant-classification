# GitHub hazırlık ve güvenlik raporu · Aşama 02.1

## Git durumu

İnceleme başlangıcında proje Git deposu değildi. Önceki commit, izlenen dosya, uzak depo veya büyük dosya geçmişi bulunamadı. Yerel depo main dalıyla başlatıldı. GitHub hesabı veya uzak adres tanımlı değildir. Paylaşım için önerilen isim genetic-variant-classification ve görünürlük private. İlk yerel commit ffa3bf9, kişisel hesap içermeyen proje yazarı kimliğiyle oluşturuldu.

## Taşınabilirlik ve kurulum

Proje köküne göre yollar, Python 3.12 proje ortamı ve yerel Jupyter çekirdeği kullanılır. Önceki sabit İndirilenler yolu, kişisel çalışma dizinleri ve Codex kurulum bağımlılığı kaldırıldı. Kurulum araçları scripts/setup.ps1 ve scripts/setup.sh. Python sürümü .python-version ile belirtilir. Analiz, görselleştirme ve Jupyter bağımlılıkları requirements.txt dosyasında sabittir. Windows’a özgü paketler platform işaretleyicileriyle sınırlandırıldı.

## Veri ve yeniden üretim

Sabitlenen resmi kaynaklar, hash değerleri, boyutlar ve referans erişim numarası configs/data_sources.json içinde. scripts/download_data.py seçilen kaynakları indirir ve varsa eşleşen dosyayı kullanır. Desteklenen HTTP byte-range ile kısmi indirmeyi sürdürebilir. Bütünlük denetiminden sonra hedefe yayımlar. scripts/verify_data.py SHA-256, varsa MD5, boyut ve FASTA erişim numarası ile uzunluğunu denetler. Yanlış sürüm sessizce değiştirilmez. scripts/run_pipeline.py tamamlanan bağımsız analizleri yeniden üretir. Mevcut yayımlanmış çıktıları yenilemek için açık --replace seçimi gerekir. Tam bilimsel analizler Aşama 02.1’de yeniden çalıştırılmadı.

Ölçüm kaydı, ana süreç ve alt süreçlerin eşzamanlı RSS değerini örnekler. Kayıtlar yaklaşık 10 saniyede bir ve kapanışta atomik JSON ile diske yazılır. NumPy değerleri güvenli JSON türlerine dönüştürülür. Başarısız yazma veya süreç hatasında mevcut geçerli checkpoint korunur. Aşama 02’nin ölçülemeyen ana analiz RAM değeri doldurulmadı.

## Gizlilik, dosya boyutu ve lisans

- Paylaşım adayları kişisel aygıt yolları, yüksek güvenli token ve anahtar kalıpları, telefon ve kişisel e-posta göstergeleri, Notebook çıktıları ve görsel metin metadatası açısından tarandı. Son taramada eşleşme bulunmadı. Yapılandırma ve raporlardaki mutlak kişisel yollar temizlendi. Notebook çekirdek metadatası taşınabilir hale getirildi ve ham ClinVar kayıtlarını gösteren örnek çıktı çıkarıldı. Toplulaştırılmış sayımlar ve bilimsel atıflar korundu.
- İzlenecek kategoriler Python kodu, kurulum ve doğrulama araçları, testler, sabit bağımlılıklar, kaynak manifesti, dokümantasyon, küçük toplulaştırılmış CSV’ler, güvenli ölçüm özetleri, iki Notebook ve 35 grafiğin PNG/SVG dosyalarıdır.
- Ham veriler, yerel sanal ortam, Parquet ve DuckDB dosyaları, satır düzeyindeki skor örnekleri ve doğrulama istisna listeleri, kişisel loglar ve IDE/kimlik doğrulama dosyaları Git dışında tutulur. Ham veri yollarının yapısı .gitkeep ile korunur.
- dbNSFP 4.1a akademik dalı için Zenodo CC BY-NC 4.0 bildirir. Bileşenlerin ayrı kullanım koşulları olabilir. Paylaşım kapsamında ham veya satır düzeyindeki yeniden dağıtılabilirliği belirsiz dosyalar yerine resmi kaynaklardan edinme betikleri ve toplulaştırılmış bulgular kullanılır. [Zenodo kaydı](https://zenodo.org/records/4323592)
- Paylaşım adaylarının hiçbiri GitHub’ın normal Git için 100 MiB dosya engeline ulaşmıyor. Git LFS kurulumu gerekmedi. [GitHub boyut sınırları](https://docs.github.com/en/repositories/working-with-files/managing-large-files/about-large-files-on-github)

## Temiz ortam doğrulaması

Farklı konumdaki yalıtılmış Windows proje kopyasında yeni Python 3.12 sanal ortamına sabit paketler kuruldu. PowerShell kurulumu, pip check, 11 birim testi ve proje Jupyter çekirdeği geçti. Taşınmış dizindeki test Notebook’u başarıyla yürütüldü. Dört gerçek kaynak yeniden indirilmeden SHA-256 ve ilgili MD5 ile doğrulandı. Resmi dbNSFP README dosyası ayrıca temiz konuma indirildi, doğrulandı ve ikinci çağrıda yeniden kullanıldı. Rapor bağlantıları ve Notebook yapıları denetlendi.

Git Bash sözdizimi ve kabuk tabanlı yerel Git aktarımı, Windows ortamında MSYS başlatma hatasıyla durdu. Yerel Git bundle üzerinden main dalı ayrı konuma klonlandı ve 11 test başarılı oldu. Linux ve macOS kurulumları doğrulanmadı. Büyük kaynakların tam ağdan indirilmesi ve tam bilimsel iş akışları temiz ortam testinde yeniden çalıştırılmadı. Yerel veri kopyalama denemesinde sabit bağlantı oluşturma yetkisi yoktu; doğrulama, mevcut dosyaları salt okunur açarak tamamlandı.

## Paylaşım kararı

Paylaşım adaylarının toplamı yaklaşık 17,2 MiB. Ana dalın ilk commit’inde 188 dosya ve 18.039.799 bayt vardı. En büyük dosya 5.325.575 bayt.

Yerel hazırlık ve temiz Windows doğrulaması tamamlandı. Uzak depo bağlanması, davetler ve push için depo sahibi bilgisi ve ayrı kullanıcı onayı bekleniyor.

