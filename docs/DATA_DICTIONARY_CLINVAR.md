# ClinVar varyant özeti veri sözlüğü

Ham TSV UTF-8 ve sekmeyle ayrılmıştır. 43 alan metin olarak okunur. Sütun başlığındaki #AlleleID işareti iç şemada AlleleID olarak gösterilir. Ham ve normalize değerler aday dosyasında ayrı tutulur.

## Kimlik, yer ve tür

- **AlleleID** ClinVar'ın tek bir alel için kimliği. **VariationID** tekil alel, haplotip, genotip veya bir varyant kümesinin ClinVar kimliği. Kesin benzersiz biyolojik lokus sayımı için normalize genomik anahtar kullanılır.
- **Type** varyant türü. **Name** ClinVar varyant gösterim adı, çoğu küçük varyant için HGVS bilgisi barındırabilir.
- **GeneID**, **GeneSymbol**, **HGNC_ID** NCBI Gene kimliği, gen sembolü ve HGNC kimliği. Bir varyant birden fazla gene bağlanabilir.
- **RS# (dbSNP)** dbSNP rs numarası, **nsv/esv (dbVar)** dbVar varyant kimliği. **OtherIDs** diğer kaynaklardaki tanımlayıcılar.
- **Assembly**, **ChromosomeAccession**, **Chromosome** genom referansı, referans kromozom/contig erişim numarası ve kromozom adı.
- **Start**, **Stop**, **ReferenceAllele**, **AlternateAllele** ClinVar genomik konum ve alel özet alanları. **PositionVCF**, **ReferenceAlleleVCF**, **AlternateAlleleVCF** VCF gösterimiyle uyumlu konum, referans ve alternatif alel. **Cytogenetic** sitogenetik konum.

## Klinik sınıflandırma ve kanıt

- **ClinicalSignificance** toplulaştırılmış germline sınıflandırma, **ClinSigSimple** basitleştirilmiş klinik önem işareti. Bu çalışmanın ikili etiketi ClinicalSignificance tam eşleşmesinden türetilir.
- **ReviewStatus**, **LastEvaluated**, **NumberSubmitters** germline inceleme durumu, değerlendirme tarihi ve gönderici sayısı. **SubmitterCategories** gönderici kategorisi kodu.
- **RCVaccession** varyant–durum kayıtları. **PhenotypeIDS** fenotip tanımlayıcıları, **PhenotypeList** ilişkili durum adları. **Origin**, **OriginSimple** alel kökeni ve sadeleştirilmiş köken. **Guidelines** kılavuz bilgisi. **TestedInGTR** GTR test kaydı işareti.
- **SomaticClinicalImpact**, **SomaticClinicalImpactLastEvaluated**, **ReviewStatusClinicalImpact** somatik klinik etki sınıflandırması, değerlendirme zamanı ve inceleme durumu.
- **Oncogenicity**, **OncogenicityLastEvaluated**, **ReviewStatusOncogenicity** onkojenisite değerlendirmesi, tarihi ve inceleme durumu.
- **SCVsForAggregateGermlineClassification**, **SCVsForAggregateSomaticClinicalImpact**, **SCVsForAggregateOncogenicityClassification** ilgili toplulaştırmaya katkı veren gönderim erişimleri.
- **chrom**, **pos**, **ref**, **alt**, **variant_key** bu çalışmanın VCF alanlarından oluşturduğu anahtar bileşenleri ve birleşik anahtar. **label** ikili sınıf, **stars** inceleme düzeyi. Sınıf ve inceleme alanları hedef veya denetim metadatasıdır.

## Eksiklik sayımı

Boş hücre ve tire ayrı belirteçler olarak izlenir. `na` yalnızca ilgili alanların kuralı gerektiriyorsa, `-1` ise belirli kimlik ve konum alanlarında eksik sayılır. N alel kategorisi geçersiz nükleotit gösterimi olarak ayrı ölçülür. Ham kategori listelerinde her değer görünür.

[NCBI ClinVar dosya kılavuzu](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/) · [ClinVar kimlikleri](https://www.ncbi.nlm.nih.gov/clinvar/docs/identifiers/) · [Sınıflandırma gösterimi](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/) · [İnceleme durumları](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/)


[NCBI resmi TSV sütun tanımları](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/README)
