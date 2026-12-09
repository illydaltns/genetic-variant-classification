# Proje ilerleme kaydı

## Aşama 01 · ClinVar

- Tam ClinVar arşivinin ham, GRCh38 ve GRCh38 SNV kayıtları analiz edildi.
- Koordinat ve klinik etiket kuralları, inceleme eşiği karşılaştırması, eksiklik ve aynı anahtar denetimi uygulandı.
- Tüm kromozomlar ve kromozom 22 pilotu için aday çıktılar [ön analiz raporunda](../reports/eda/clinvar/CLINVAR_ON_ANALIZ_RAPORU.md) belgelenmiştir.
- Ölçümler, başarısız ilk denemeler ve başarılı doğrulamalar logs altında saklanır.

## Aşama 01.1 · Doğrulama

Mevcut Python ortamı onarıldı. Ham ClinVar dosyaları, aday Parquet çıktıları, önceki tablo ve grafikler doğrulandı. Etiket, alel eksikliği, pilot eşik ve gen temsili ayrıntıları [doğrulama raporunda](../reports/eda/clinvar/ASAMA_01_1_DOGRULAMA_RAPORU.md) yer alıyor.

## Onay sonrasında

- Referans alel doğrulaması ve transkript bazlı missense anotasyonu.
- Bağımsız veri kaynaklarının analizi ve 22. kromozom ölçeğinde veri entegrasyonu.
- Nihai örnek kapsamı, gen bazlı ve rastgele ayrım, eğitim ve açıklanabilirlik.


## Aşama 02 · dbNSFP ve GRCh38 referansı

dbNSFP v4.1a kromozom 22 verisinin tamamı bağımsız analiz edildi. dbNSFP ile ClinVar pilotu, NC_000022.11 dizisine ayrı ayrı doğrulandı. Sürüm sözlüğü, skor kökeni, kalite raporu, korelasyon ve çalıştırılmış Notebook kaydedildi. Sonraki ayrı aşama için kullanıcı değerlendirmesi bekleniyor.

[Aşama 02 raporu](../reports/eda/dbnsfp/DBNSFP_ON_ANALIZ_RAPORU.md)

## Aşama 03 · Bağımsız gnomAD ön analizi

gnomAD v4.1.1 Exomes GRCh38 kromozom 22 VCF’sinin tamamı incelendi. Filtre durumları, alel türleri, anahtar tekrarları, AC/AN/AF kalitesi ve SNV referans uyumu belgelendi. Bir sonraki aşama ClinVar, dbNSFP ve gnomAD için eşleştirme ve transkript kurallarının belirlenmesidir.

[Aşama 03 raporu](../reports/eda/gnomad/GNOMAD_ON_ANALIZ_RAPORU.md)

## Aşama 04 · Kromozom 22 pilot entegrasyonu

ClinVar, dbNSFP ve bağımsız gnomAD GRCh38 kromozom 22’de birleştirildi. Çıktı ClinVar anahtarı başına bir satır içerir. Missense kohortu, transkript seçimi ve gnomAD frekans kapsamı sınıf bazında belgelenmiştir. Sonraki aşama birleşik veri setinin keşifsel analizidir.

[Entegrasyon kuralları](CHR22_INTEGRATION.md) · [Aşama 04 raporu](../reports/eda/integration/CHR22_ENTEGRASYON_RAPORU.md)

## Aşama 05 · Birleşik keşifsel analiz

4.463 missense adayında sınıf ve gen dağılımı, gnomAD kapsaması, klinik inceleme eşiği duyarlılığı, eksik değerler ve özellik korelasyonları ölçüldü. Sonraki aşama gen bazlı ayrımın, eksik değer yönetiminin ve özellik deneylerinin tasarlanmasıdır.

[Aşama 05 raporu](../reports/eda/integration/CHR22_BIRLESIK_ON_ANALIZ_RAPORU.md)

## Aşama 06 · Model verisi ve deney ayrımları

4.463 aday için rastgele tabakalı ve gen bazlı eğitim, doğrulama ve test ayrımları üretildi. Gen bazlı bölümlerde gen, transkript, protein ve bağlı bileşen örtüşmesi sıfırdır. Eksik sayısal değerlerin doldurulması her protokolün eğitim bölümüne göre hesaplandı. Biyolojik özellikler, frekans ve frekans eksikliği için dört deney tanımlandı.

[Aşama 06 raporu](../reports/modeling/CHR22_VERI_HAZIRLAMA_RAPORU.md)

## Aşama 07 · Model karşılaştırması

Random Forest, XGBoost ve LightGBM modelleri dört özellik kümesiyle iki sabit ayrımda karşılaştırıldı. Her iki protokolde doğrulama AP’si en yüksek deney XGBoost ve biyoloji + AF + AF eksikliği bileşimiydi. Bu deney gen bazlı testte AP 0,845, ROC-AUC 0,941 ve F1 0,650 elde etti. Nadir AF alt kümeleri ve yalnız eksiklik göstergesi sonuçları ayrıca raporlandı.

[Aşama 07 raporu](../reports/modeling/CHR22_MODEL_KARSILASTIRMA_RAPORU.md)
