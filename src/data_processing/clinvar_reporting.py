"""Create figures and the Turkish report from validated aggregate tables."""
import json
import textwrap

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import pandas as pd

from .clinvar_io import ROOT

FIGURES = ROOT/'reports/figures/clinvar'
REPORT = ROOT/'reports/eda/clinvar/CLINVAR_ON_ANALIZ_RAPORU.md'
TEAL = '#16697a'
AMBER = '#ba6428'
NCBI = 'https://www.ncbi.nlm.nih.gov/clinvar/docs/'


def read(tables, file):
    return pd.read_csv(tables/f'{file}.csv', keep_default_na=False)


def figures(tables):
    def save(name, title, data, unit='Kayıt sayısı', log=False):
        if data.empty:
            raise ValueError(f'Boş grafik verisi: {name}')
        data = data.copy()
        data.index = [textwrap.fill(str(x) or 'Boş', 43) for x in data.index]
        fig, ax = plt.subplots(figsize=(10, max(3.5, min(14, 1.7+len(data)*.36))), layout='constrained')
        data.iloc[::-1].plot.barh(ax=ax, color=[TEAL, AMBER, '#6e77a7'][:len(data.columns)],
                                 logx=log, legend=len(data.columns)>1, width=.76)
        ax.set_title(title, loc='left', fontweight='bold', fontsize=14)
        ax.set_xlabel(unit + (' (log ölçek)' if log else ''))
        ax.set_ylabel('Kategori')
        if not log:
            ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
        ax.grid(axis='x', alpha=.2)
        ax.set_axisbelow(True)
        ax.spines[['top','right']].set_visible(False)
        for fmt in ('png','svg'):
            fig.savefig(FIGURES/f'{name}.{fmt}',dpi=300,facecolor='white')
        plt.close(fig)

    def scoped(file, scope, top=None):
        frame=read(tables,file)
        selected=frame[frame.scope==scope].set_index('category')[['n']]
        return selected.head(top) if top else selected

    def classes(frame, index):
        return frame.pivot_table(index=index, columns='label', values='n', aggfunc='sum',
                                 fill_value=0).rename(columns={0:'Benign',1:'Patojenik'})

    save('01_assembly','Genom referans sürümleri — ham ClinVar',scoped('Assembly','Ham'),log=True)
    types=read(tables,'Type').pivot(index='category',columns='scope',values='n').fillna(0)
    save('02_type','Varyant türleri — ham ClinVar ve GRCh38',
         types[['Ham','GRCh38']].sort_values('Ham',ascending=False).head(15),log=True)
    for name,scope in [('03_clinical_raw','Ham'),('04_clinical_snv','GRCh38 SNV')]:
        save(name,f'En sık 15 klinik etiket — {scope}',scoped('ClinicalSignificance',scope,15),log=True)
    stars=read(tables,'review_stars')
    stars['stars']=stars.stars.replace('', 'Bilinmiyor')
    save('05_review','Germline inceleme düzeyleri — GRCh38 SNV',
         stars[stars.scope=='GRCh38 SNV'].set_index('stars')[['n']],log=True)
    review=read(tables,'review_by_class')
    review=review[review['class'].isin(['Benign','Patojenik'])].copy()
    review['stars']=review.stars.replace('', 'Bilinmiyor')
    save('06_clinical_review','Germline inceleme düzeyleri — ikili etikete eşleşen SNV kayıtları',
         review.pivot_table(index='stars',columns='class',values='n',aggfunc='sum',fill_value=0),log=True)
    chrom=read(tables,'Chromosome').pivot(index='category',columns='scope',values='n').fillna(0)
    order=[str(i) for i in range(1,23)]+['X','Y','MT']
    chrom_order=[*order,*[x for x in chrom.index if x not in order]]
    save('07_chromosome','Kromozom dağılımı — ham ClinVar ve GRCh38 SNV',
         chrom[['Ham','GRCh38 SNV']].reindex(chrom_order),log=True)
    save('08_candidate_chromosome','Kromozom ve klinik sınıf — benzersiz aday SNV',
         classes(read(tables,'candidate_chromosome'),'chrom').reindex(order).fillna(0),log=True)
    genes=read(tables,'gene_snv_counts')
    counts=pd.cut(genes.n, [0,1,5,20,100,500,2000,float('inf')],
                  labels=['1','2–5','6–20','21–100','101–500','501–2.000','2.001 ve üzeri'])
    hist=counts.value_counts(sort=False).to_frame('n')
    hist.rename_axis('variant_count_bin').to_csv(tables/'gene_histogram.csv')
    save('09_gene_histogram','Gen başına geçerli benzersiz GRCh38 SNV dağılımı',hist,'Gen sayısı',log=True)
    save('10_top_genes','En çok benzersiz GRCh38 SNV içeren 20 gen',
         genes.head(20).set_index('gene')[['n']],'Benzersiz SNV sayısı')
    from .clinvar_eda import CRITICAL
    miss=read(tables,'missing').set_index('column_name').loc[CRITICAL,['pct']].sort_values('pct',ascending=False)
    save('11_missing','Önemli alanlarda eksik değer — ham ClinVar',miss,'Eksik kayıt (%)')
    balance=read(tables,'class_balance').replace({'label':{0:'Benign',1:'Patojenik'}})
    save('12_class','İkili sınıf dağılımı — benzersiz aday SNV',balance.set_index('label')[['n']])
    flow=read(tables,'flow').rename(columns={'n':'Kalan','lost':'Bu adımda elenen'})
    save('13_flow','Filtreleme ve kromozom 22 pilot seçimi',flow.set_index('stage')[['Kalan','Bu adımda elenen']])
    comparison=read(tables,'chr21_22').rename(columns={'snv':'GRCh38 SNV','benign':'Benign aday','pathogenic':'Patojenik aday'})
    save('14_chr21_22','Kromozom 21 ve 22 — tüm GRCh38 SNV ve benzersiz adaylar',comparison.set_index('chrom'))
    expected=[p for p in FIGURES.glob('*.png') if int(p.name[:2])<=14]
    if len(expected)!=14 or sum(int(p.name[:2])<=14 for p in FIGURES.glob('*.svg'))!=14:
        raise ValueError('Grafik sayısı beklenenden farklı')
    from PIL import Image
    for file in expected:
        with Image.open(file) as im:
            if min(im.info.get('dpi',(0,0))) < 299:
                raise ValueError(f'DPI doğrulanamadı: {file}')
            im.verify()


def report(tables, meta, metrics):
    flow=read(tables,'flow')
    raw, grch38, snv, valid, eligible, candidates, chr22=metrics['counts']
    balance=read(tables,'class_balance').set_index('label')
    benign, pathogenic=[int(balance.at[label,'n']) for label in (0,1)]
    genes=read(tables,'genes')
    genome_genes=read(tables,'gene_snv_counts')
    key=read(tables,'key_audit').iloc[0]
    exact=read(tables,'exact_duplicates').iloc[0]
    allele=read(tables,'AlleleID_repeats').iloc[0]
    variation=read(tables,'VariationID_repeats').iloc[0]
    quality=read(tables,'quality').iloc[0]
    losses=read(tables,'candidate_losses').iloc[0]
    pilot=read(tables,'chr21_22').set_index('chrom')
    threshold=read(tables,'review_thresholds').pivot(index='threshold',columns='label',values='n').fillna(0).astype(int)
    nfmt=lambda n:f'{int(n):,}'.replace(',','.')
    def pct(n,d): return f'%{100*n/d:.2f}'.replace('.',',') if d else 'tanımsız'
    comparison='\n'.join(['| Asgari yıldız | Benign | Patojenik | Toplam | Patojenik payı |',
        '|---:|---:|---:|---:|---:|']+[
        f"| {i if i else 'Eşiksiz'} | {nfmt(r[0])} | {nfmt(r[1])} | {nfmt(r.sum())} | {pct(r[1],r.sum())} |"
        for i,r in threshold.iterrows()])
    missing=read(tables,'missing').sort_values('pct',ascending=False)
    clinical=read(tables,'ClinicalSignificance')
    series=clinical[clinical.scope=='GRCh38 SNV'].head(4)
    assets=metrics['output_bytes']
    def csv(name): return f'[{name}.csv](../../tables/clinvar/{name}.csv)'
    def images(*ids):
        return '\n\n'.join(f'![{x.stem}](../../figures/clinvar/{x.name})'
           for i in ids for x in sorted(FIGURES.glob(f'{i:02}_*.png')))
    def bullets(items): return '\n'.join(f'- {item}' for item in items)
    def counts_text(frame, col='category'):
        return bullets(f'{row[col] or "(boş)"} · {nfmt(row.n)} kayıt ({pct(row.n,frame.n.sum())})'
                       for _,row in frame.iterrows())
    assemblies=read(tables,'assembly_quality')
    types=read(tables,'Type')
    sections=[
        ('Çalışmanın amacı ve kapsamı',
         f'ClinVar özet dosyasının {nfmt(raw)} satırının tamamı işlendi. GRCh38 üzerindeki SNV adaylarının germline sınıfı, veri kalitesi, inceleme düzeyi ve dağılımı ölçüldü.'),
        ('ClinVar veri kaynağının tanıtılması',
         f'ClinVar, varyant–durum (RCV) ve varyant (VCV) düzeyinde gönderilen sınıflandırmaları toplulaştırır. Varyant özeti genomik yer bilgisi olan kayıtların seçili alanlarını verir. [NCBI dosya kılavuzu]({NCBI}ftp_primer/)'),
        ('Kullanılan veri sürümü ve dosya bilgileri',
         f"Kaynak `{meta['original_name']}`, kullanılan bayt-eş kopya `{meta['path']}`. Sıkıştırılmış boyut {nfmt(meta['compressed_bytes'])} bayt. Yerel kaynak değişim zamanı `{meta.get('local_modified', 'belgelenmedi')}`. Arşiv {meta.get('archive_version')}, NCBI yayın günü {meta.get('archive_release_date')}. {meta.get('provenance','Arşiv sürümü belirsiz.')} SHA-256 `{meta['sha256']}`. Gzip sonuna kadar CRC ve uzunluk kontrolü geçti. [NCBI arşiv dizini](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/) · [Kaynak bildirimi](../../../configs/data_sources.json)"),
        ('Donanım ve yazılım ortamı',
         f"{metrics['cpu']}, {metrics['logical_cpu_count']} mantıksal işlemci, {metrics['physical_ram_bytes']/2**30:.2f} GiB RAM. {metrics['os']}. Python {metrics['python'].split()[0]}. Proje Python ortamının kütüphaneleri kullanıldı. Paketler {', '.join(f'{k} {v}' for k,v in metrics['packages'].items())}."),
        ('Veri işleme yöntemi',
         'Gzip dosyası 8 MiB bloklarla bütünlük kontrolünden geçirildi, DuckDB TSV içeriğini doğrudan okuyarak disk tablosuna yazdı. Bellek sınırı 4 GB ve iş parçacığı sayısı 2. Geçici sonuçlar gerektiğinde diske taşındı. Ham değerler VARCHAR olarak korundu ve sayısal alanlar amaç odaklı dönüştürüldü.'),
        ('Genel veri seti özellikleri',
         f"{nfmt(raw)} satır, {metrics['columns']} sütun, {nfmt(allele.unique_ids)} benzersiz pozitif AlleleID ve {nfmt(variation.unique_ids)} benzersiz pozitif VariationID. AlleleID tekil aleli, VariationID ClinVar kümesini temsil eder. Kimlik sayıları satır sayısından farklı ölçülerdir. {csv('sample')} · {csv('missing')} · [NCBI kimlikleri]({NCBI}identifiers/)"),
        ('Genom referans sürümü analizi',
         counts_text(assemblies)+'\n\nGRCh38, ortak referans üzerinde koordinat eşleştirmesi planlandığı için seçildi. NCBI36 ve eksik Assembly kayıtları ham dağılımda görünür. '+csv('Assembly')+'\n\n'+images(1)),
        ('Varyant türü analizi',
         '\n\n'.join(f"**{scope}**\n\n"+bullets(
           f"{row.category} · {nfmt(row.n)} ({str(round(row.pct,2)).replace('.',',')}%)"
           for row in types[types.scope==scope].head(5).itertuples())
           for scope in ['Ham','GRCh38'])+f'\n\nEksiksiz kategoriler {csv("Type")}. '+images(2)),
        ('Klinik sınıflandırma analizi',
         f"GRCh38 SNV kapsamındaki en sık dört özgün etiket {', '.join(f'{r.category or chr(45)} ({nfmt(r.n)})' for r in series.itertuples())}. Üç kapsamdaki tüm kategoriler {csv('ClinicalSignificance')}. Birleşik biçimler {csv('clinical_label_forms')}. Somatik klinik etki ve onkojenisite kendi alanlarından özetlendi ve ikili etikete katılmadı. {csv('SomaticClinicalImpact')} · {csv('Oncogenicity')} · [NCBI sınıflandırma gösterimi]({NCBI}clinsig/)\n\n"+images(3,4)),
        ('Klinik etiket güvenilirliği',
         'Yıldızlar inceleme sürecinde kriter sunulmasını, uzlaşıyı veya uzman düzeyini gösterir. Bir yıldız hem tek gönderici hem belirli çelişkili durumları kapsayabilir. Eşleşmeyen durumlar ayrı tutuldu. Tüm adaylar ve 1–4 yıldız alt sınırları kayıt ve sınıf bazında ölçüldü. Aday seçimine yıldız eşiği uygulanmadı.\n\n'+comparison+'\n\n'+csv('ReviewStatus')+' · '+csv('review_by_class')+' · '+csv('review_thresholds')+f' · [NCBI inceleme durumları]({NCBI}review_status/)\n\n'+images(5,6)),
        ('Kromozom bazlı analiz',
         f"GRCh38 SNV sayıları kromozom 21 için {nfmt(pilot.at[21,'snv'])}, kromozom 22 için {nfmt(pilot.at[22,'snv'])}. Ham, GRCh38 ve SNV dağılımlarında eksik ve birincil kromozom dışındaki değerler izlendi. {csv('Chromosome')} · {csv('chromosome_quality')} · {csv('candidate_chromosome')}\n\n"+images(7,8,14)),
        ('Gen bazlı analiz',
         f"Geçerli koordinatlı GRCh38 SNV anahtarlarında {nfmt(len(genome_genes))} gen sembolü. Adaylarda {nfmt(len(genes))} sembolün {nfmt(genes.single_class.astype(bool).sum())} tanesi tek sınıfta. En çok aday {genes.iloc[0].gene} ({nfmt(genes.iloc[0].n)}). Çoklu gen ilişkisinde varyant her ilgili gen içinde bir kez sayıldı. GeneID için eksik veya standart dışı değerler ayrıca sayıldı. {csv('genes')} · {csv('gene_snv_counts')} · {csv('gene_quality')}\n\n"+images(9,10)),
        ('Eksik değer analizi',
         f"En yüksek eksiklik {missing.iloc[0].column_name} alanında ({nfmt(missing.iloc[0].missing)} satır, {pct(missing.iloc[0].missing,raw)}). Boş ve tire yer tutucuları ile belirli koordinat/kimlik alanlarında -1 ve alel alanlarında na ayrı sayıldı. `not provided` gibi semantik kategoriler ham tabloda korundu. Doldurma uygulanmadı. {csv('missing')}\n\n"+images(11)),
        ('Tekrarlanan ve çelişkili kayıtlar',
         f"{nfmt(exact.duplicate_groups)} tam eş satır grubu ve {nfmt(exact.extra_rows)} ek kopya. {nfmt(allele.repeated_ids)} AlleleID ve {nfmt(variation.repeated_ids)} VariationID birden fazla satırda yer aldı. {nfmt(variation.in_both_builds)} VariationID hem GRCh37 hem GRCh38'de göründü. Geçerli GRCh38 SNV anahtarlarının {nfmt(key.repeated_keys)} tanesi tekrarlı, {nfmt(key.opposite_binary_keys)} tanesi karşıt ikili sınıflı ve {nfmt(key.different_label_keys)} tanesi farklı normalize etiketli. {nfmt(key.multi_alt_loci)} kromozom–konum çifti birden fazla ALT içerdi. {csv('exact_duplicates')} · {csv('AlleleID_repeats')} · {csv('VariationID_repeats')} · {csv('key_audit')}"),
        ('Genomik koordinat ve alel kalitesi',
         f"{nfmt(quality.any_failure)} SNV satırı en az bir VCF kontrolünü geçemedi. Kromozom {nfmt(quality.invalid_chrom)}, pozisyon {nfmt(quality.invalid_pos)}, REF {nfmt(quality.invalid_ref)}, ALT {nfmt(quality.invalid_alt)}, REF=ALT {nfmt(quality.ref_equals_alt)}. Nedenler örtüşebilir. Birincil kromozomlar 1–22, X, Y ve MT. Pozisyon pozitif tamsayı, aleller tek A/C/G/T ve birbirinden farklı olmalıdır. Anahtar CHROM:POS:REF:ALT. Bu aşamada referans dizisine karşı doğrulama yapılmadı. {csv('quality')}"),
        ('Klinik etiket dönüşümü',
         f"Benign ve likely benign 0, pathogenic ve likely pathogenic 1. Aynı sınıfın iki bileşenli slash biçimleri tam eşleşmeyle kabul edildi. {nfmt(eligible)} geçerli VCF satırı ikili etikete eşleşti. Özgün etiketler korundu. VUS, çelişkili sınıflandırma ve öteki etiketler kapsam dışı. {csv('exclusion_reasons')}"),
        ('Sınıf dengesizliği',
         f"Son adaylarda benign {nfmt(benign)} ({pct(benign,candidates)}), patojenik {nfmt(pathogenic)} ({pct(pathogenic,candidates)}). Çoğunluk/azınlık oranı {max(benign,pathogenic)/min(benign,pathogenic):.2f}. Herhangi bir dengeleme uygulanmadı. {csv('class_balance')}\n\n"+images(12)),
        ('Veri filtreleme sonuçları',
         bullets(f'{r.stage} · {nfmt(r.n)} kalan, {nfmt(r.lost)} ayrılan' for r in flow.itertuples())+
         f"\n\nUygun etiket sonrasında karşıt sınıflar nedeniyle {nfmt(losses.opposite)}, farklı yorum içeren aynı anahtarlar nedeniyle {nfmt(losses.mixed)}, eş sınıflı tekrarların tekilleştirilmesiyle {nfmt(losses.duplicate_rows)} satır ayrıldı. Kromozom 22 satırı pilot alt küme seçimini gösterir. {csv('flow')} · {csv('candidate_losses')}\n\n"+images(13)),
        ('22. kromozomun pilot çalışmaya uygunluğu',
         f"Kromozom 22’de {nfmt(chr22)} aday, {nfmt(pilot.at[22,'benign'])} benign ve {nfmt(pilot.at[22,'pathogenic'])} patojenik; kromozom 21’de toplam {nfmt(pilot.at[21,'benign']+pilot.at[21,'pathogenic'])} aday var. İki sınıfın varlığı anahtar eşlemesini sınamak için yeterli örnek sağlar. Missense anotasyonu sonrası korunacak örnek miktarı bu aşamada ölçülmedi. {csv('chr21_22')}"),
        ('Performans ve kaynak tüketimi',
         f"İzlenen analiz adımları {metrics['runtime_seconds']:.1f} saniye. Bir saniyelik örneklemeyle en yüksek süreç RSS {metrics['peak_sampled_rss_bytes']/2**30:.2f} GiB. Başlangıçta kullanılabilir RAM {metrics['initial_available_ram_bytes']/2**30:.2f} GiB ve gözlenen en düşük {metrics['min_available_ram_bytes']/2**30:.2f} GiB. Serbest disk {metrics['free_disk_bytes']/2**30:.2f} GiB. DuckDB çalışma dosyası {metrics['scratch_database_bytes']/2**20:.1f} MiB, rapor varlıkları ve Parquet toplamı {sum(assets.values())/2**20:.1f} MiB. Dosya boyutları ve doğrulamalar [ölçüm kaydında](../../../logs/clinvar_metrics.json)."),
        ('Veri sızıntısı ve veri yanlılığı açısından ön değerlendirme',
         'Genlerin bir kısmı yalnızca bir sınıfa katkı veriyor. Rastgele ayrımda aynı gen ve benzer varyantlar iki tarafa geçebilir. Gen bazlı değerlendirmede çoklu gen ilişkileri ve ilişkili transkriptler birlikte ele alınmalıdır. ClinVar sınıfları ve türevleri model girdisi olarak kullanılmayacaktır. Hazır skorlarda ClinVar kökenli eğitim verisi örnek çakışması ayrıca incelenmelidir.'),
        ('Elde edilen bulgular',
         f'GRCh38 ham satırların {pct(grch38,raw)} oranını kapsıyor. GRCh38 SNV satırlarının {pct(valid,snv)} oranında VCF biçim koşulları sağlandı ve {pct(candidates,snv)} oranı benzersiz aday oldu. Bu sayıların paydası kayıt kapsamına göre değişir.'),
        ('Çalışmanın sınırlılıkları',
         'ClinVar gönderim ve gen kapsaması seçilim yanlılığı içerebilir. VCF alanları sözdizimsel olarak sınandı. Transkript bazında missense doğrulaması, FASTA karşılaştırması, kromozom uzunluğu sınaması ve bağımsız anotasyonlar sonraki aşamadadır. Gen sembolleri ayırıcıyla ayrıldı ve HGNC yeniden eşlemesi yapılmadı. Arşiv sürümü NCBI adı ve boyutuyla eşleştirildi.'),
        ('Alınan yöntemsel kararlar',
         'Orijinal etiket ve inceleme durumu korundu. Karşıt sınıflı veya başka anlamlı germline yorumla karışan aday anahtarları çıkarıldı. Aynı sınıflı tekrar varsa önce inceleme düzeyi, sonra sayısal VariationID ve AlleleID kullanıldı. Ham tabloda bütün satırlar korundu. [Teknik kararlar](../../../docs/TECHNICAL_DECISIONS.md)'),
        ('Sonraki aşamada yapılacak işlemler',
         'Ön analiz onayı sonrasında referans alel ve transkript sonuçlarının doğrulanması, 22. kromozomda missense aday kapsamının ölçülmesi ve bağımsız veri kaynaklarıyla anahtar eşleşmesinin değerlendirilmesi planlanır.'),
        ('Kaynakça',
         bullets([f'[NCBI ClinVar erişim ve yayın döngüsü]({NCBI}maintenance_use/)',
                   f'[NCBI dosya ve varyant tanımları]({NCBI}ftp_primer/)',
                   '[NCBI TSV sütun tanımları](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/README)',
                   f'[NCBI kimlikler]({NCBI}identifiers/)',f'[NCBI germline ve somatik sınıflandırma]({NCBI}clinsig/)',
                   f'[NCBI inceleme düzeyi]({NCBI}review_status/)',
                   '[NCBI ClinVar arşivi](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/)']))]
    REPORT.write_text('# ClinVar ön analiz raporu\n\n'+'\n\n'.join(
        f'## {i}. {title}\n\n{body}' for i,(title,body) in enumerate(sections,1))+'\n', encoding='utf-8')


