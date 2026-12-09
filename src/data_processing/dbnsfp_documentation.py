"""Build the column dictionary and provenance register from the local release README."""
import re
import pandas as pd

from .dbnsfp_io import TABLES
from .clinvar_io import ROOT
from .dbnsfp_statistics import bounds

V4='https://doi.org/10.1186/s13073-020-00803-9'
README='https://zenodo.org/records/4323592/files/dbNSFP4.1a.readme.txt'
PROVENANCE=[
 ('SIFT',2003,'Homolog dizi hizalaması','Homolog proteinler','Belirtilen sınıflandırıcı klinik etiket eğitimi kullanmaz','Hayır','Hayır','0–1; düşük skor daha zararlı','Ensembl protein','Olası gen ve dizi kapsamı örtüşmesi','https://doi.org/10.1093/nar/gkg509'),
 ('SIFT4G',2016,'Genom ölçeğinde SIFT ve dizi hizalaması','Homolog proteinler','Doğrudan klinik eğitim gösterilmedi','Hayır','Hayır','0–1; düşük skor daha zararlı','Ensembl transkript; ayırıcı sürüm README’sinde','Olası gen ve dizi kapsamı örtüşmesi',V4),
 ('Polyphen2',2010,'Naif Bayes; dizi ve yapı özellikleri','HumDiv ve HumVar; hastalık mutasyonları ve karşılaştırma varyantları','Klinik hastalık kaynakları doğrulandı; ClinVar eğitimi gösterilmedi','Bu sürüm için ayrı AF girdisi doğrulanmadı','Biyolojik dizi ve yapı göstergeleri','0–1; yüksek skor daha zararlı','UniProt erişimi','Olası klinik varyant örtüşmesi','https://doi.org/10.1038/nmeth0410-248'),
 ('CADD',2019,'Simüle ve insan soyunda türemiş varyantların ayrımı; v1.6 aynı eğitim etiketleri','Simüle ve insan-türemiş varyantlar','ClinVar değerlendirme verisinde; eğitim etiketi soy-kökenli','İnsan türemiş varyantları eğitim tasarımında','Bileşik anotasyon; v1.6 splice göstergeleri','Ham ölçek model tabanlı; PHRED göreli sıralama','Varyant düzeyi','Dolaylı örtüşme; yerel oran bilinmiyor','https://cadd.bihealth.org/training'),
 ('REVEL',2016,'Random forest bileşik skor','HGMD ve nadir popülasyon varyantları','HGMD doğrulandı; ClinVar bağımsız değerlendirmede','Popülasyon varyantları negatif örnek tasarımında','13 önceki tahmin/korunmuşluk göstergesi','0–1; yüksek skor daha zararlı','README: dosyada çoklu olup olmadığı sütun profilinde','Olası eğitim örtüşmesi ve skor döngüselliği','https://pmc.ncbi.nlm.nih.gov/articles/PMC5065685/'),
 ('MutationAssessor',2011,'Protein aileleri ve alt aileleri; korunmuşluk','Protein dizisi hizalamaları','Bu dosya sürümü için ClinVar eğitim üyeliği bilinmiyor','Doğrulanmadı','Doğrulanmadı','Yüksek skor daha yüksek işlevsel etki','Sütun README eşlemesini kullan','Eğitim üyeliği bilinmiyor','https://doi.org/10.1093/nar/gkr407'),
 ('MutationTaster',2014,'Bayes sınıflandırıcı ve biyolojik anotasyon','Hastalık ve popülasyon varyantları','Klinik/patojenik kaynak kullanımı raporlanır; yerel ClinVar kesişimi ölçülmedi','Popülasyon verisi bağlamı mevcut','Anotasyonlar ve karar kuralları','Olasılık tahmin sınıfına göre okunur','Transkriptle ilişkili olabilir','Olası hedef yakınlığı','https://doi.org/10.1038/nmeth.2890'),
 ('FATHMM',2013,'Ağırlıklı gizli Markov modeli','Protein aileleri ve hastalık ilişkili varyantlar','Hastalık kaynakları doğrulandı; ClinVar üyeliği bilinmiyor','Doğrulanmadı','Dizi ailesi ve ağırlıklar','Ham skor düşük oldukça daha zararlı','Protein eşlemesi README üzerinden','Olası klinik veri örtüşmesi','https://pmc.ncbi.nlm.nih.gov/articles/PMC3649672/'),
 ('MetaSVM',2015,'Destek vektör makinesi bileşimi','Hastalık ve nötr missense derlemleri','Yerel ClinVar eğitim üyeliği bilinmiyor','Frekans bileşeni','Birden çok hazır tahmin','Yüksek skor daha zararlı','Varyant skoru','Klinik örtüşme ve bileşen tekrar kullanımı olası','https://doi.org/10.1093/hmg/ddu733'),
 ('MetaLR',2015,'Lojistik regresyon bileşimi','Hastalık ve nötr missense derlemleri','Yerel ClinVar eğitim üyeliği bilinmiyor','Frekans bileşeni','Birden çok hazır tahmin','0–1; yüksek skor daha zararlı','Varyant skoru','Klinik örtüşme ve bileşen tekrar kullanımı olası','https://doi.org/10.1093/hmg/ddu733'),
 ('M-CAP',2016,'Gradyan artırma ile bileşik skor','Hastalık veri kümeleri ve popülasyon karşılaştırmaları','Klinik kaynak kullanımı doğrulandı; yerel kesişim ölçülmedi','Nadir varyant kapsamı','Hazır tahminler ve korunmuşluk','0–1; yüksek skor daha zararlı','Varyant skoru','Olası eğitim örtüşmesi','https://pubmed.ncbi.nlm.nih.gov/27776117/'),
 ('PrimateAI',2018,'Yarı denetimli derin sinir ağı','İnsan ve altı insan dışı primatın sık missense varyantları','ClinVar eğitim etiketi olarak gösterilmedi','Sık varyantlar eğitim tasarımında','Dizi ve ortolog hizalaması; hazır tahmin girdisi gösterilmedi','0–1; yüksek skor daha zararlı','Protein dizisi bağlamı','Popülasyon ve protein kapsamı örtüşebilir','https://www.nature.com/articles/s41588-018-0167-z'),
 ('DEOGEN2',2017,'Protein, gen ve yolak özelliklerinden bileşik tahmin','Özgün yayında belgelenen insan protein varyantları','Bu incelemede ClinVar sürüm üyeliği teyit edilmedi','Doğrulanmadı','Çok düzeyli biyolojik özellikler','Yüksek skor daha zararlı','Protein bağlamı','Eğitim üyeliği bilinmiyor',V4),
 ('LRT',2009,'Evrimsel olabilirlik oranı testi','Çok tür dizisi ve kodon değişim modeli','Doğrudan ClinVar eğitimi gösterilmedi','Doğrulanmadı','Evrimsel dizi hizalaması','Ham olasılık küçükse kısıt daha güçlü','Varyant anotasyonu','Korunmuşluk göstergeleriyle bağımlılık olası',V4),
 ('ClinPred',2018,'Ağaç temelli bileşik tahmin','ClinVar klinik sınıfları ve gnomAD frekansları','Doğrulanmış ClinVar kullanımı','gnomAD AF girdisi','Hazır tahmin ve korunmuşluk skorları','0–1; yüksek skor daha zararlı','Varyant skoru','Yüksek olası döngüsellik; tam örtüşme ölçülmedi','https://pmc.ncbi.nlm.nih.gov/articles/pmid/30220433/'),
 ('BayesDel',2017,'Bayes bileşimi; addAF ve noAF','Klinik ayırım için geliştirilen birleştirilmiş tahmin','ClinVar ile eşik kalibrasyonu doğrulandı','addAF: MaxAF; noAF: doğrudan MaxAF yok','Önceki skorların bileşimi','−1,29334–0,75731; yüksek skor daha zararlı','Varyant skoru','Klinik kalibrasyon ve addAF bağımlılığı doğrulandı','https://fenglab.chpc.utah.edu/BayesDel/BayesDel.html'),
]


def turkish(name,group):
    n=name.lower()
    exact={'#chr':'GRCh38 kromozom adı','pos(1-based)':'GRCh38 bir tabanlı genomik konum',
       'ref':'Artı iplik referans nükleotidi','alt':'Artı iplik alternatif nükleotidi',
       'aaref':'Referans amino asit','aaalt':'Alternatif amino asit',
       'aapos':'Proteindeki amino asit konumu. -1 splice-site belirteci.',
       'genename':'İlişkili gen sembolleri','vep_canonical':'Ensembl VEP canonical transkript işareti',
       'appris':'APPRIS transkript öncelik işareti','tsl':'Transkript kanıt desteği. NA özgün düzey kodu.'}
    if n in exact:
        return exact[n]
    if group=='B':
        metric=('alel frekansı' if re.search(r'_af($|_)',n) else
                'alternatif alel sayısı' if re.search(r'_ac($|_)',n) else
                'toplam genotiplenmiş alel sayısı' if re.search(r'_an($|_)',n) else
                'popülasyon kaynaklı anotasyon')
        return f'{name} · {metric}. Popülasyon ve alt grup sütun adında belirtilir.'
    if group in ('A','C'):
        kind=('rank/yüzdelik sıra temsili' if 'rankscore' in n else
              'kategorik tahmin' if 'pred' in n else
              'evrimsel veya biyolojik anotasyon' if group=='A' else 'araçtan alınan ham skor')
        return f'{name} · {kind}. Aynı araçtan türeyen alanlar birlikte değerlendirilir.'
    if n.startswith(('hgvsc','hgvsp')):
        return f'{name} · aracın kodlayıcı DNA veya protein HGVS gösterimi.'
    if 'clinvar' in n:
        return f'{name} · dbNSFP içindeki ClinVar 20200609 denetim alanı.'
    if n.startswith(('hg19','hg18')):
        return f'{name} · alternatif genom montajına ait koordinat veya kromozom.'
    return f'{name} · kimlik veya yardımcı anotasyon. Sürüme özgü ayrıntı README alan numarasıyla izlenir.'


def dictionary(fields):
    rows=[]
    for row in fields.itertuples():
        lo,hi=bounds(row.column) if row.group in ('A','B','C') else (None,None)
        n=row.column.lower()
        source=('ClinVar 20200609' if 'clinvar' in n else 'gnomAD exome 2.1' if 'gnomad_exom' in n else
                'gnomAD genome 3.0' if 'gnomad_genom' in n else 'ExAC 0.3' if 'exac' in n else
                '1000 Genomes / Phase 3' if '1000g' in n else 'ESP' if n.startswith('esp') else
                'UK10K' if n.startswith('uk10k') else 'dbNSFP v4.1a README')
        rows.append(dict(column=row.column,turkish_definition=turkish(row.column,row.group),
             group=row.group,data_source=source,raw_type='VARCHAR',interpreted_type=row.inferred_dtype,
             expected_min=lo,expected_max=hi,missing_code="Nokta veya boş bileşen; özel kodlar özgün alanda korunur",
             observed_delimiter=row.separator,transcript_specific=row.transcript_specific,
             missing_pct=row.missing_pct,readme_field=row.readme_field,
             readme_source=README,documented=row.documented,
             use={'A':'Keşifsel biyolojik aday','B':'Yalnız kaynak tanıma ve bağımsız karşılaştırma',
                  'C':'Ayrı hazır skor deney grubu','D':'Kimlik ve denetim'}[row.group],
             leakage_risk=('Doğrudan hedef yakınlığı' if 'clinvar' in n else
               'Eğitim üyeliği ve bileşen bağımlılığı incelenmeli' if row.group=='C' else
               'Kimlikler model girdisi kapsamında dışarıda' if row.group=='D' else 'Dolaylı bağımlılık olası')))
    data=pd.DataFrame(rows)
    data.to_csv(TABLES/'dbnsfp_data_dictionary.csv',index=False)
    md=['# dbNSFP 4.1a veri sözlüğü','',
        'Kromozom 22 dosyasındaki tüm sütunlar. Sütun numarası sürüm README’sine başvuru sağlar.',
        'Ham alanlar metin olarak saklanır. Skor ayırıcıları ve ANNOVAR, snpEff ve VEP hizalaması ayrı değerlendirilir.',
        'A temel biyolojik özellikler, B popülasyon, C hazır tahmin, D kimlik ve denetim alanlarıdır.',
        f'[Resmi 4.1a README]({README})','']
    for key,sub in data.groupby('group'):
        md.extend([f'## Grup {key}',''])
        md.extend(f"- **{r.column}** — {r.turkish_definition} {r.interpreted_type}. Eksik %{r.missing_pct:.3f}. README alanı {r.readme_field or 'eşleştirilemedi'}."
                  for r in sub.itertuples())
        md.append('')
    (ROOT/'docs/DATA_DICTIONARY_DBNSFP.md').write_text('\n'.join(md),encoding='utf8')
    provenance(fields)


def provenance(fields):
    columns=['tool','year','method','training_data','clinical_clinvar','population_AF','other_scores','range_direction',
             'annotation_level','overlap_risk','source']
    result=pd.DataFrame(PROVENANCE,columns=columns)
    result['available_columns']=[
       ';'.join(c for c in fields.column if c.lower().startswith(tool.lower()+'_')) for tool in result.tool]
    assert all(result.available_columns.str.len()>0)
    result['risk_category']=[
        'Doğrulanmış kaynak bağlantısı' if tool in {'ClinPred','BayesDel'}
        else 'Bilinmeyen eğitim üyeliği' if tool in {'DEOGEN2','MutationAssessor'}
        else 'Olası örtüşme veya bağımlılık' for tool in result.tool]
    result.to_csv(TABLES/'score_provenance.csv',index=False)
    body=['# dbNSFP hazır skor kökeni ve sızıntı riski','',
      'Doğrulanmış klinik kaynak kullanımı, olası örtüşme ve eğitim üyeliği bilinmeyen durumlar aşağıda ayrılmıştır. ClinVar ve dbNSFP arasında bu aşamada eşleştirme yapılmadı. Eğitim varyantıyla birebir çakışma ölçülmedi.',
      '2020 sürümünün daha eski olması 2026 ClinVar’da eski varyantların yer alması nedeniyle riski ortadan kaldırmaz. Popülasyon girdisi kullanan birleşik skorlar A, B ve C gruplarının bağımsızlığı varsayımını etkileyebilir.',
      'Hazır skorlar ayrı deney grubunda değerlendirilir. dbNSFP içindeki ClinVar alanları hedef yakınlığı nedeniyle denetim alanı olarak tutulur. Aynı araçtan üretilen raw, rankscore ve pred ortak kökenlidir.','']
    for row in result.itertuples():
        body.extend([f'## {row.tool} ({row.year})','',
          f'{row.method}. Eğitim kapsamı {row.training_data}. Klinik kaynak durumu {row.clinical_clinvar}. '
          f'Popülasyon kullanımı {row.population_AF}. Bileşenler {row.other_scores}. '
          f'Ölçek {row.range_direction}. Anotasyon düzeyi {row.annotation_level}. Risk durumu {row.risk_category}. {row.overlap_risk}. [Birincil kaynak]({row.source})',''])
    (ROOT/'docs/DBNSFP_SCORE_PROVENANCE.md').write_text('\n'.join(body),encoding='utf8')

