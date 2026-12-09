"""Publish the run's Turkish report and execute a cached-results notebook."""
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from tempfile import TemporaryDirectory

import nbformat as nbf
import pandas as pd
import pyarrow.parquet as pq

from .clinvar_io import ROOT, sha
from ..utils.resource_monitor import atomic_json
from .dbnsfp_io import INTERIM, LOGS, TABLES
from .dbnsfp_preprocessing import PILOT_AUDIT, NORMALIZED, MISSENSE, REFERENCE, TRANSCRIPTS
from .dbnsfp_visualization import FIGURES, figures, table

REPORT=ROOT/'reports/eda/dbnsfp/DBNSFP_ON_ANALIZ_RAPORU.md'
NOTEBOOK=ROOT/'notebooks/02_dbnsfp_eda.ipynb'
V4='https://doi.org/10.1186/s13073-020-00803-9'


def fmt(n):
    return f'{int(n):,}'.replace(',','.')


def pct(n,d):
    return f'%{100*n/d:.2f}'.replace('.',',') if d else 'tanımsız'


def textnum(n,digits=3):
    return f'{float(n):.{digits}f}'.replace('.',',')


def csv(name):
    return f'[{name}.csv](../../tables/dbnsfp/{name}.csv)'


def value_bullets(frame, name, value):
    return '\n'.join(f'- **{r[name]}** · {fmt(r[value])}' for _,r in frame.iterrows())


def report(metrics,graphics):
    s=metrics['summary']
    m=metrics['source']
    rows=m['rows']
    v=s['unique_variants']
    profile=table('column_profile')
    numeric=table('numeric_statistics')
    db_reference=table('reference_dbnsfp').set_index('reference_status').n.to_dict()
    db_quality=table('variant_quality')
    clinvar=table('reference_clinvar').pivot(index='reference_status',columns='label',values='n').fillna(0)
    molecular=table('molecular_variants')
    canonical=table('canonical_coverage').iloc[0]
    genes=table('genes')
    correlations=table('strong_correlations')
    exact=table('exact_duplicates').iloc[0]
    disk=metrics.get('disk_observed',{}).get('peak',{})
    memory=metrics['analysis_resources']
    groups=profile.groupby('group').size()
    files=metrics['output_bytes']
    observed_refs=metrics['reference']
    tested=metrics['validation']
    resource_note=('Ana analiz süresi ilk Parquet yazımı ile hata günlüğü arasından yaklaşık yeniden kuruldu. Ana analiz tepe RSS kaydı kurtarılamadı. Ölçülen tepe, yalnız aktarım ve son doğrulama aşamalarını kapsar.' if memory.get('main_rss_record_lost') else '')
    def site(name):
        g=graphics[name]
        return f"![{g['title']}](../../figures/dbnsfp/{name}.png)\n\n{g['note']}"
    def chart(*names):
        return '\n\n'+'\n\n'.join(map(site,names))
    def refs(*names):
        return ' · '.join(map(csv,names))
    def score_stats(names):
        selected=numeric[numeric.column.isin(names)]
        return '\n'.join(f'- **{r.column}** · n={fmt(r.valid)}, medyan {textnum(r.median)}, min–maks {textnum(r.minimum)}–{textnum(r.maximum)}.'
                         for r in selected.itertuples())
    def top_corr(method):
        subset=correlations[correlations.method==method].copy()
        subset['abs']=subset.coefficient.abs()
        return '\n'.join(f'- {r.x} ve {r.y} · r={textnum(r.coefficient)}, ortak n={fmt(r.n)}.'
                        for r in subset.nlargest(6,'abs').itertuples())
    grouped='; '.join(f'{key}={fmt(value)}' for key,value in groups.items()).replace(';',',')
    score_fields=['GERP++_RS','phyloP100way_vertebrate','phastCons100way_vertebrate','CADD_raw','REVEL_score',
                  'ClinPred_score','PrimateAI_score','BayesDel_addAF_score']
    missing=profile.set_index('column').loc[[x for x in score_fields if x in set(profile.column)]]
    missing_str='\n'.join(f'- {name} · {fmt(r.fully_missing)} eksik ({pct(r.fully_missing,rows)}).'
                          for name,r in missing.iterrows())
    clin_lines='\n'.join(f'- {status} · benign {fmt(r[0])}, patojenik {fmt(r[1])}.'
                         for status,r in clinvar.iterrows())
    pop_profile=profile[profile.group=='B']
    population_high=pop_profile.nlargest(6,'missing_pct')
    section=[
      ('Çalışmanın amacı ve kapsamı',f'Kromozom 22 için {fmt(rows)} dbNSFP satırının tamamı, {len(profile)} alan ile incelendi. dbNSFP ve ClinVar pilotu ayrı ayrı insan GRCh38 dizisiyle sınandı.'),
      ('dbNSFP veri tabanının tanıtılması',f'4.1a, potansiyel nonsynonymous ve splice-site SNV’lerde çeşitli araçların içeriklerini toplar. Veri tabanı kapsamı ClinVar klinik yorumlarının kapsamından ayrıdır. [Özgün dbNSFP v4 yayını]({V4})'),
      ('Kullanılan sürüm ve veri kaynağı',f"{Path(m['path']).name}, sürüm {m['version']}, yayın {m['release_date']}. GRCh38, GENCODE 29 ve Ensembl 94 (Ekim 2018). Akademik dal CC BY-NC 4.0 olarak yayımlanmıştır. Bileşen sağlayıcılarının ayrı koşulları geçerlidir. [Zenodo sürümü]({m['source']})"),
      ('Dosya bütünlüğü',f"Sıkıştırılmış boyut {fmt(m['compressed_bytes'])} bayt. SHA-256 {m['sha256']}. Zenodo MD5 {m['source_md5']} ve README MD5 {m['readme_md5']} eşleşti. Sekme ayırıcı, {s['columns']} başlık ve gzip sonuna kadar okunarak denetlenen satır sayısı. [Kaynak manifesti](../../../configs/data_sources.json)"),
      ('Donanım ve yazılım ortamı',f"{memory['cpu']}, {memory['logical_cpu_count']} mantıksal işlemci, {memory['physical_ram_bytes']/2**30:.2f} GiB RAM ve {memory['os']}. Python {memory['python'].split()[0]}. "+', '.join(f'{k} {x}' for k,x in memory['packages'].items())+'.'),
      ('Veri işleme yöntemi','Gzip açılımı 8 MiB Arrow CSV blokları ve ZSTD Parquet ile diske aktarıldı. DuckDB iki iş parçacığı ve 2.300 MB bellek ayarıyla sütun seçerek okudu. Bütün dosya tek bir Pandas nesnesine yüklenmedi. Skor incelemelerinin örneklem kapsamı ilgili bölümde belirtilmiştir.'),
      ('Genel veri seti özellikleri',f"{fmt(rows)} satır, {s['columns']} sütun, {fmt(s['positions'])} benzersiz konum, {fmt(v)} benzersiz geçerli anahtar ve {fmt(s['transcript_annotations'])} transkript çıktı satırı var. Bir genomik anahtarın birden fazla kaynak satırı veya transkript anotasyonu olabilir. {csv('sample')}"),
      ('Veri sözlüğü ve sütun yapısı',f"Özellik grubu sütun sayıları {grouped}. {int(profile.documented.sum())} sütun için README alan adı tam eşleşti. GenoCanyon_rankscore başlığına karşılık README sıra 136’da GenoCanyon_score_rankscore yazıyor. Bu ad farkı denetim notu olarak korundu. Ham alanlar VARCHAR, yorumlanmış tür bileşenlerden çıkarıldı. {refs('dbnsfp_data_dictionary','column_profile')} · [Türkçe sözlük](../../../docs/DATA_DICTIONARY_DBNSFP.md)"+chart('01_schema')),
      ('Genomik koordinat ve alel analizi',f"README’deki #chr, pos(1-based), ref ve alt alanları kullanıldı. REF ve ALT artı iplikte farklı tek A/C/G/T olmalı. GRCh38 için hg19 ve hg18 alanları girdiye katılmadı. Birden fazla ALT içeren konum {fmt(table('positions_multiple_alt').iloc[0].loci)}. {refs('variant_quality','positions_multiple_alt')}"),
      ('GRCh38 referans DNA doğrulaması',f"{observed_refs['accession']} GRCh38.p14 birincil kromozom dizisi, {fmt(observed_refs['length'])} baz. {fmt(observed_refs['unknown_bases'])} N ve {sum(observed_refs.get('ambiguity_codes',{}).values())} diğer IUPAC belirteci. FASTA SHA-256 {observed_refs['sha256']}. Konum p için dizinin p−1 indeksi kullanıldı. dbNSFP’de {fmt(db_reference.get('Eşleşti',0))} eşleşme, {fmt(db_reference.get('Uyuşmadı',0))} uyuşmazlık ve {fmt(rows-int(db_quality.n.sum())+v-sum(db_reference.get(k,0) for k in ['Eşleşti','Uyuşmadı']))} geçerli anahtarda değerlendirilemeyen sonuç. {refs('reference_dbnsfp','reference_exceptions_dbnsfp')} · [NCBI RefSeq]({observed_refs['source']})"+chart('04_key_reference')),
      ('ClinVar pilot referans alel doğrulaması','33.080 pilot adayın bütünlüğü kaynak ve sonuç arasında kontrol edildi.\\n\\n'+clin_lines+f"\\n\\nDenetim ayrı Parquet dosyasında saklanır. {refs('reference_clinvar','reference_exceptions_clinvar')}"),
      ('Moleküler sonuç analizi',f"Transkript ve protein listeleri README’deki indeks ilişkilerine göre çözüldü. Aynı indeks için aapos ve HGVS bilgisi kullanıldı. aaref/aaalt nokta ve aapos -1 splice-site göstergesidir. X, yalnız aynı transkriptteki HGVS Ter veya * kanıtıyla stop kodonu sayıldı. Bilinen birden fazla sonuç taşıyan varyant {fmt(s['multiple_known_consequences'])}.\\n\\n"+value_bullets(molecular,'consequence','n')+f"\\n\\n{refs('molecular_transcripts','molecular_variants','alignment')}"),
      ('Missense varyant kapsamı',f"En az bir hizalanmış missense sonucu olan anahtar {fmt(s['missense'])}. Başka belirli sonuç ve missense kanıtı olmayan {fmt(s['other_known'])}, sonucu bu kurallarla belirlenemeyen {fmt(s['unknown'])}. Dizide REF eşleşmesi ile birlikte sıkı aday sayısı {fmt(s['strict_missense_candidates'])}. Başlangıç kodonu belirsizliği ve HGVS yetersizliği ayrı tutuldu. ClinVar adaylarının missense sayısı bilinmiyor."+chart('05_consequences')),
      ('Gen dağılımı',f"{fmt(s['unique_genes'])} benzersiz gen sembolü, {fmt(s['unique_gene_ids'])} Ensembl gen kimliği. {fmt(s['multiple_genes'])} anahtar birden çok sembole bağlı ({pct(s['multiple_genes'],v)}). Sembolü eksik {fmt(s['missing_gene_symbol'])}, Ensembl gen kimliği eksik {fmt(s['missing_gene_id'])}.\\n\\n"+value_bullets(genes.head(7),'gene','n')+f"\\n\\n{csv('genes')}"+chart('07_genes_positions')),
      ('Transkript ve protein anotasyonları',f"{fmt(s['unique_transcripts'])} benzersiz Ensembl transkripti, {fmt(s['unique_proteins'])} Ensembl proteini. {fmt(s['multiple_transcripts'])} anahtar birden çok transkripte bağlı ({pct(s['multiple_transcripts'],v)}). Transkript kimliği eksik {fmt(s['missing_transcript'])}, protein kimliği eksik {fmt(s['missing_protein'])}. Canonical işareti en az bir transkriptte {fmt(canonical.canonical_any)} anahtarda, canonical missense {fmt(canonical.canonical_missense)} anahtarda görülür. APPRIS principal missense {fmt(canonical.appris_missense)} anahtarda. Başlıkta MANE Select tanımlı değil. Transkript düzeyini koruma ve biyolojik toplulaştırma seçenekleri açık bırakıldı. {refs('identifier_counts','canonical_coverage','alignment')}"+chart('06_identifier_distributions')),
      ('Amino asit değişimleri',f"Referans/alternatif sayımları yalnızca hizalanmış missense anotasyonlarının bileşenlerinden üretildi. Aynı varyant, farklı transkriptlerde birden fazla kez sayılabilir. {refs('amino_pairs','amino_positions')}"+chart('08_amino_changes')),
      ('Temel biyolojik özellikler','Grup A amino asit, kodon ve gözlenen korunmuşluk göstergelerini içerir. Sonradan türetilebilecek yük, polarite veya biyokimyasal fark özellikleri hazır alanlardan ayrıdır. Bu aşamada türetme ve seçim yapılmadı. '+csv('dbnsfp_data_dictionary')),
      ('Evrimsel korunmuşluk skorları','Sürümde GERP++, phyloP, phastCons, SiPhy ve bStatistic aileleri mevcuttur. Sayısal örnekler ve tam sütun ölçüleri aşağıdadır.\\n\\n'+score_stats(score_fields[:3])+f"\\n\\n{csv('numeric_statistics')}"+chart('09_conservation')),
      ('Hazır patojenite tahmin skorları','Ham değerler, sıra skorları ve kategorik tahminler ayrı türlerdir. Aynı aracın bu temsilleri ortak kökenlidir.\\n\\n'+score_stats(score_fields[3:])+f"\\n\\n{csv('score_provenance')}"+chart('10_prediction')),
      ('Popülasyon veri alanları',f"{len(pop_profile)} sütun kaynak tanıma grubunda. README’de 1000 Genomes, ESP, ExAC 0.3, gnomAD exome 2.1, gnomAD genome 3.0 ve UK10K yer alır. Alt-popülasyon, AF/AC/AN ve diğer alanlar sözlükte. En eksik altı sütun aşağıda.\\n\\n"+'\n'.join(f'- {r.column} · {pct(r.fully_missing,rows)} eksik.' for r in population_high.itertuples())+'\\n\\nBağımsız Grup B için kaynak seçimi sonraki aşamadadır.'),
      ('Eksik değer analizi','Nokta ve boş bileşenler eksiklik kuralıdır. Sıfır geçerlidir. SIFT4G için README virgül bildiriyor. Yerel dosyada 1.188.889 satır noktalı virgül ve sıfır satır virgül içeriyor. Bileşen ölçümünde gözlenen biçim kapsandı. SiPhy_29way_pi dört adet iki noktayla ayrılmış frekans içerir. MutPred_score alanındaki 18.148 tire sayısal dönüşümden ayrı tutuldu. TSL NA, aapos -1 ve benzer kaynak kodları ayrı saklanır. Tam/kısmi eksiklik sütun başına sayıldı.\\n\\n'+missing_str+f"\\n\\n{csv('column_profile')}"+chart('02_missing','03_missing_components')),
      ('Sayısal özelliklerin betimsel istatistikleri',f"{metrics['numeric']['profiled_fields']} sayısal alan için geçerli değer, eksiklik, ortalama, varyans, standart sapma, çarpıklık, basıklık ve yüzde 1/5/25/50/75/95/99 değerleri hesaplandı. Yüzdelikler tüm geçerli bileşenlerden doğrusal enterpolasyonla kesin hesaplandı. Çoklu özellikler ayrı bileşenler olarak özetlendi. {csv('numeric_statistics')}"+chart('11_violin_box_density')),
      ('Aykırı değer analizi',f"IQR, yüzde 1 ve 99 uçları, ayrıca açıkça belgelenen aralıklar incelendi. Belgeli aralığı aşan alan sayısı {int((numeric.outside_expected.fillna(0)>0).sum())}. Skor alt kuyruğu ile diğer biyolojik uçları ayırmak için kaynak ve anotasyon düzeyi gerekir. Veri satırları korundu. {csv('numeric_statistics')}"+chart('12_outliers')),
      ('Pearson korelasyon analizi',f"{fmt(metrics['numeric']['pearson_rows'])} tek satırlı geçerli genomik anahtarda seçilmiş {len(metrics['numeric']['correlated_fields'])} skaler A/C alanı. Eksikler çift bazında çıkarıldı.\\n\\n"+top_corr('pearson')+f"\\n\\n{refs('pearson','pearson_pair_counts','strong_correlations')}"+chart('13_pearson','15_group_relationship','16_hexbin','17_shared_coverage')),
      ('Spearman korelasyon analizi',f"{fmt(metrics['numeric']['spearman_rows'])} tek satırlı anahtar, geri koymadan ve 2026 sabit tohumu ile seçildi. Eşit değerler ortalama sıra, eksikler çift bazında çıkarma ile ele alındı.\\n\\n"+top_corr('spearman')+f"\\n\\nMutlak 0,80 ve 0,90 üzeri eşikler {csv('strong_correlations')} içinde işaretlendi. Korelasyon nedensellik, hedef ilişkisi veya özellik seçimi kanıtı değildir. {refs('spearman','spearman_pair_counts')}"+chart('14_spearman')),
      ('Tekrarlar ve veri kalitesi',f"{fmt(exact.groups)} tam eş satır grubu, {fmt(exact.extra_rows)} ek birebir kopya. {fmt(s['repeated_variant_keys'])} anahtar çok satırlı ve {fmt(s['extra_key_rows'])} ek anahtar satırı var. Meşru farklı protein veya transkript sonuçları korunur. Yüksek çokluk ileride olası satır çoğalmasının denetim noktasıdır. {refs('exact_duplicates','multiplicity','multiple_annotations','variant_quality','alignment')}"),
      ('Veri sızıntısı ve veri döngüselliği riskleri','ClinPred’in ClinVar/gnomAD kullanımı ve BayesDel’in klinik eşik kalibrasyonu örnek doğrulanmış bağlantılardır. REVEL gibi bileşimler önceki patojenite tahminlerine dayanabilir. Kaynak üyeliği bilinmeyen araçlar ayrı işaretlendi. Birebir eğitim örneği çakışması ölçülmedi. [Skor kökeni](../../../docs/DBNSFP_SCORE_PROVENANCE.md)'),
      ('Özellik gruplarının değerlendirilmesi',f"Sütun sayıları {grouped}. Kimlik ve ClinVar kökenli etikete yakın alanlar denetim içindir. Hazır tahminler temel biyolojik göstergelerden ayrı deney grubunda değerlendirilir. Frekans kullanan bileşik skorlar bağımsızlık varsayımını etkileyebilir."),
      ('Veri sürümleri arasındaki tarih farkı','dbNSFP 4.1a 2020, ClinVar arşivi 2026 tarihlidir. ClinVar 2026 eski başvuruları da içerebilir. Anotasyon ve eğitim verisi örtüşmesi eşleştirme aşamasında araştırılmalıdır.'),
      ('Performans ve kaynak tüketimi',f"Başarılı ilk aktarım {m['resources']['runtime_seconds']:.1f} sn, analiz {memory['runtime_seconds']:.1f} sn. Ölçülebilen aşamalarda tepe süreç RSS {max(m['resources']['peak_sampled_rss_bytes'],memory['peak_sampled_rss_bytes'])/2**30:.2f} GiB. İlk aktarım başlangıcında {m['resources']['initial_available_ram_bytes']/2**30:.2f} GiB kullanılabilir RAM. Son boş disk {memory['free_disk_bytes']/2**30:.2f} GiB. Ham önbellek {m['cache_bytes']/2**20:.1f} MiB. Gözlenen DuckDB taşması {disk.get('duckdb_spill',0)/2**20:.1f} MiB ve yazım ara dosyası {disk.get('interim_writing',0)/2**20:.1f} MiB. Analiz tablo/Parquet boyutu {sum(files.values())/2**20:.1f} MiB. {resource_note} [Ölçüm kaydı](../../../logs/dbnsfp_metrics.json)"),
      ('Elde edilen bilimsel bulgular',f"Geçerli anahtarların {pct(s['missense'],v)} oranı en az bir hizalanmış missense kanıtı içeriyor. {fmt(s['multiple_transcripts'])} çok transkriptli anahtar transkript seçim kararının kapsama etkisini gösterir. FASTA incelemesinde ClinVar pilotu için {fmt(clinvar.loc['Eşleşti'].sum())} eşleşme elde edildi."),
      ('Yöntemsel kararlar','Koordinat dönüşümü, REF/ALT takası, kör transkript skor toplamı, doldurma ve otomatik tekilleştirme uygulanmadı. Sıkı missense sınıfı aynı transkriptte konum, protein kimliği ve tutarlı HGVS ister. Canonical, APPRIS ve tüm transkript seçenekleri adaydır.'),
      ('Çalışmanın sınırlılıkları',f"Pilot yalnız kromozom 22 ve 2020 akademik dbNSFP sürümünü kapsar. SIFT/PolyPhen gibi çoklu skorlar bileşen düzeyinde özetlendi; uyumsuz transkript skorları korelasyona katılmadı. Spearman ve dağılım grafikleri yöntem bölümündeki örneklemlerle sınırlıdır. İlk FASTA kontrolü R/W/Y kodları yüzünden durdu. IUPAC kabul edilip bu konumlar değerlendirilemez olarak işlendi. Bir JSON tür hatasından sonra manifest CSV ve Parquet çıktılarından yeniden oluşturuldu. Kapsamlı VEP yeniden anotasyonu yapılmadı. {tested['unittest_passed']} birim testi ve {tested['notebook_cells']} Notebook hücresi geçti."),
      ('Sonraki aşamanın hazırlıkları','Onay ile bağımsız gnomAD kaynağı ve GRCh38 sürümü doğrulanabilir. Sonraki aşamada transkript seçimi ve kapsamlı missense anotasyonu ayrı değerlendirilmeli. Eşleşme oranı henüz ölçülmedi.'),
      ('Kaynakça',f"- [dbNSFP 4.1a arşivi]({m['source']})\\n- [Liu ve ark. özgün dbNSFP v4 yayını]({V4})\\n- [NCBI GRCh38 kromozom 22 RefSeq]({observed_refs['source']})\\n- [Skorların birincil kaynakları](../../../docs/DBNSFP_SCORE_PROVENANCE.md)"),
    ]
    text='# dbNSFP ön analiz raporu · Aşama 02\\n\\n'+'\\n\\n'.join(f'## {i}. {title}\\n\\n{body}' for i,(title,body) in enumerate(section,1))+'\\n'
    REPORT.write_text(text.replace('\\n','\n'),encoding='utf8')


def notebook(graphics):
    from .clinvar_notebook import register_kernel,KERNEL
    register_kernel()
    cells=[nbf.v4.new_markdown_cell('# dbNSFP kromozom 22 keşifsel analiz\\n\\nDoğrulanmış CSV ve Parquet meta verileri üzerinden çalışır. İnsan referans dizisi karşılaştırmaları bağımsızdır.'.replace('\\n','\n')),
       nbf.v4.new_code_cell("""from pathlib import Path
import json
import pandas as pd
from IPython.display import Image, Markdown, display
ROOT = next(p for p in [Path.cwd(),*Path.cwd().parents] if (p/'configs/data_sources.json').exists())
TABLES = ROOT/'reports/tables/dbnsfp'
metrics=json.loads((ROOT/'logs/dbnsfp_metrics.json').read_text(encoding='utf8'))
figures=json.loads((ROOT/'logs/dbnsfp_figures.json').read_text(encoding='utf8'))
def read(n):
    return pd.read_csv(TABLES/f'{n}.csv')
def plot(*names):
    for name in names:
        display(Image(filename=str(ROOT/'reports/figures/dbnsfp'/f'{name}.png'),width=920))
        display(Markdown(figures[name]['note']))
print(metrics['summary'])""")]
    sections=[
      ('Veri yapısı','Ham satır, sütun ve grup kapsamını kontrol et.',"""profile=read('column_profile')
assert len(profile)==metrics['summary']['columns']
assert profile.total.nunique()==1 and profile.total.iloc[0]==metrics['summary']['rows']
display(profile.head(),profile.groupby('group').size())
plot('01_schema')"""),
      ('Eksiklik','Sıfırlar korunur. Nokta ve boş bileşenler tam ve kısmi eksikliğe ayrılır.',"""display(profile.nlargest(10,'missing_pct')[['column','missing_pct','partly_missing']])
plot('02_missing','03_missing_components')"""),
      ('FASTA ve anahtar kalitesi','GRCh38 için bir tabanlı REF karşılaştırmasını ve tekrar kapsamını incele.',"""import pyarrow.parquet as pq
a=read('reference_dbnsfp')
b=read('reference_clinvar')
assert a.n.sum()==metrics['summary']['unique_variants'] and b.n.sum()==33080
display(a,b,read('exact_duplicates'))
plot('04_key_reference')"""),
      ('Transkript ve moleküler sonuç','İndeks hizalaması, protein kimliği ve HGVS kanıtı kullanılır. Kategoriler bazı anahtarlarda kesişebilir.',"""display(read('alignment'),read('molecular_variants'),read('canonical_coverage'))
plot('05_consequences','06_identifier_distributions','07_genes_positions','08_amino_changes')"""),
      ('Tam sütun istatistikleri','Yüzdelikler tam geçerli sütun bileşenlerinden gelir. Grafikler işaretli örnekleme dayanır.',"""stats=read('numeric_statistics')
display(stats[stats.column.isin(['REVEL_score','CADD_raw','GERP++_RS','ClinPred_score'])])
plot('09_conservation','10_prediction','11_violin_box_density','12_outliers')"""),
      ('Pearson ve Spearman','Yalnız karşılaştırılabilir skaler alanlar seçildi. Ortak valid gözlem sayıları ayrı tutulur.',"""c=read('strong_correlations')
display(c.groupby('method').head(5))
plot('13_pearson','14_spearman','15_group_relationship','16_hexbin','17_shared_coverage')"""),
      ('Skor kökeni ve yeniden üretim','Sürüm farkı eski klinik örneklerin örtüşme olasılığını ortadan kaldırmaz.',"""display(read('score_provenance')[['tool','clinical_clinvar','overlap_risk']])
assert len(figures)==17
print('Tam analiz komutu: python -m src.data_processing.dbnsfp_eda')"""),
    ]
    for title,note,code in sections:
        cells.extend([nbf.v4.new_markdown_cell(f'## {title}\n\n{note}'),nbf.v4.new_code_cell(code)])
    nb=nbf.v4.new_notebook(cells=cells,metadata={'kernelspec':{'display_name':'Python 3.12 (Genetic Variant Classification)','name':KERNEL,'language':'python'}})
    env=dict(os.environ,JUPYTER_PATH=str(Path(sys.prefix)/'share/jupyter'),
             JUPYTER_RUNTIME_DIR=str(LOGS/'jupyter-runtime'),IPYTHONDIR=str(LOGS/'ipython'))
    with TemporaryDirectory(dir=LOGS) as temp:
        path=Path(temp)/NOTEBOOK.name
        nbf.write(nb,path)
        subprocess.run([sys.executable,'-m','nbconvert','--to','notebook','--execute','--inplace',
                         f'--ExecutePreprocessor.kernel_name={KERNEL}','--ExecutePreprocessor.timeout=180',str(path)],
                       cwd=ROOT/'notebooks',env=env,check=True)
        nb=nbf.read(path,as_version=4)
    nbf.validate(nb)
    code=[c for c in nb.cells if c.cell_type=='code']
    assert all(c.execution_count and all(o.output_type!='error' for o in c.outputs) for c in code)
    assert sum('image/png' in o.get('data',{}) for c in code for o in c.outputs)==len(graphics)
    nbf.write(nb,NOTEBOOK)
    return len(code)


def main():
    started=time.perf_counter()
    path=LOGS/'dbnsfp_metrics.json'
    metrics=json.loads(path.read_text(encoding='utf8'))
    assert all(sha(Path(k))==v for k,v in metrics['protected_sha256'].items())
    assert sha(Path(metrics['reference']['path']))==metrics['reference']['sha256']
    s=metrics['summary']
    for p,n in [(NORMALIZED,s['rows']),(REFERENCE,s['unique_variants']),
                (TRANSCRIPTS,s['transcript_annotations']),(MISSENSE,s['strict_missense_candidates']),(PILOT_AUDIT,33080)]:
        parquet=pq.ParquetFile(p)
        assert parquet.metadata.num_rows==n
        assert n==0 or next(parquet.iter_batches(batch_size=4)).num_rows>0
    assert table('column_profile').total.eq(s['rows']).all()
    assert len(table('dbnsfp_data_dictionary'))==s['columns']
    assert table('multiplicity').variants.sum()==s['unique_variants']
    assert table('amino_pairs').n.sum()==table('molecular_transcripts').set_index('consequence').loc['Missense','n']
    for name in ('pearson','spearman'):
        corr=table(name,index_col=0)
        counts=table(f'{name}_pair_counts',index_col=0)
        pd.testing.assert_frame_equal(corr,corr.T)
        pd.testing.assert_frame_equal(counts,counts.T)
    graphics=figures(metrics)
    tests=subprocess.run([sys.executable,'-m','unittest','discover','-s','tests','-v'],
                         cwd=ROOT,capture_output=True,text=True,check=True)
    import re
    matched=re.search(r'Ran (\d+) tests?',tests.stderr)
    test_count=int(matched[1])
    notebook_count=notebook(graphics)
    disk=LOGS/'dbnsfp_disk_observed.json'
    metrics.update(validation=dict(unittest_passed=test_count,notebook_cells=notebook_count,graphics=len(graphics),
                                   csv=len(list(TABLES.glob('*.csv'))),fingerprints_preserved=True),
                   disk_observed=json.loads(disk.read_text()) if disk.is_file() else {},
                   graphics_notebook_seconds=round(time.perf_counter()-started,2),
                   graphical_output_bytes=sum(p.stat().st_size for p in FIGURES.glob('*.*'))+NOTEBOOK.stat().st_size)
    atomic_json(path,metrics)
    report(metrics,graphics)
    with (LOGS/'dbnsfp_eda.log').open('a',encoding='utf8') as stream:
        stream.write('\n'+tests.stderr+f'\nNotebook {notebook_count} kod hücresi; {len(graphics)} PNG/SVG çifti doğrulandı.\n')


if __name__=='__main__':
    main()

