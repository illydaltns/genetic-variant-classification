# ClinVar teknik kararları

- Veri kaynağı NCBI ClinVar varyant özeti. Tarihli İndirilenler arşivi ile daha önce projeye konan dosyanın SHA-256 değerleri eşleştiği için mevcut kopya kullanıldı. Ham dosya ve İndirilenler arşivi korundu.
- GRCh38 ve tam SNV tür eşleşmesi aday kapsamını oluşturur. Kesin missense tanımı sonraki transkript anotasyonunda belirlenecek.
- CHROM:POS:REF:ALT anahtarı, pozitif tamsayı VCF pozisyonu ve farklı tek A/C/G/T alelleri gerektirir. Birincil kromozomlar 1–22, X, Y, MT. Sınama sözdizimi düzeyindedir.
- Germline ClinicalSignificance küçük harfe çevrilir, kenar boşlukları ve slash çevresindeki boşluklar temizlenir. Yalnızca B/LB ile P/LP ve her birinin aynı gruptaki birleşimleri kabul edilir. Somatik etki ve onkojenisite ayrı kategorilerdir.
- Aynı anahtarda karşıt ikili etiket veya başka anlamlı germline sınıflandırma varsa anahtar aday dışıdır. Açık boş değerler karşıt kanıt kabul edilmez. Aynı grup tekrarlarında yüksek yıldız, düşük VariationID ve AlleleID ile kararlı seçim yapılır. Son bağ çözümü satır hash'idir.
- Yıldız eşiği alternatifleri karşılaştırılır. Aday dosyalarında asgari eşik yoktur. Yıldızlar inceleme sürecini özetler.
- Ham TSV alanları metin olarak saklanır. Eksiklik belirteçleri ayrı sayılır, N gibi alel gösterimleri geçersiz alel olarak değerlendirilir. Eksik değer doldurulmaz.
- Gen sayımında ayırıcıları bulunan GeneSymbol hücreleri ayrılır. Aynı varyant-gen çifti bir kez sayılır. Model değerlendirmesinde gen ile ilişkili örnek sızıntısı ve hazır tahmin skorlarının ClinVar eğitim örtüşmesi incelenmelidir.
- DuckDB geçici çalışma veritabanı ve taşma dizini logs altında yer alır. Parquet çıktıları doğrulanmış geçici dosya üzerinden yayımlanır.


## Aşama 02 kararları

- Pilot dbNSFP v4.1a kromozom 22 ve NCBI NC_000022.11 GRCh38.p14 ile sınırlı. REF dizide bir tabanlı konum ile doğrulandı. Belirsiz IUPAC bazları değerlendirilemeyen kategoridir.
- Transkript, protein, amino asit konumu ve HGVS bileşenleri dokümantasyondaki sıralarıyla bağlandı. X yalnız eş transkriptte açık stop HGVS kanıtı varsa stop olarak kabul edildi. Belirsiz başlangıç kodonu ayrı tutuldu.
- Skor listelerinde gözlemlenen biçim ve README birlikte incelendi. Transkript skoru bileşenleri ayrı gözlem olarak özetlendi ve yalnız uyumlu skaler kolonlar korelasyonda karşılaştırıldı.
- Pearson tek satırlı benzersiz anahtarların tamamı, Spearman sabit tohumlu 50.000 anahtar örneği. Eksiklikler çift bazında ele alındı.
- Hazır skorlar ayrı deney grubu, popülasyon alanları kaynak tanıma ve kimlik/ClinVar alanları denetim kapsamındadır. Nihai transkript seçimi ve özellik seçimi açıktır.
