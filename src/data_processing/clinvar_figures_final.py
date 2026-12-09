"""Render the 18 ClinVar figures from validated CSVs without reading raw or Parquet data."""
import json
import textwrap
from pathlib import Path
from xml.etree import ElementTree

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
import pandas as pd
from PIL import Image

from .clinvar_io import ROOT
from .clinvar_eda import CRITICAL, TABLES

FIGURES = ROOT/'reports/figures/clinvar'
BLUE = '#225c85'
ORANGE = '#ab451a'
SLATE = '#65758a'
LIGHT_BLUE = '#568797'
CLASS_COLORS = {'Benign': BLUE, 'Patojenik': ORANGE}
INK = '#182633'
STAR_LABELS = ['Eşiksiz', '≥1 yıldız', '≥2 yıldız', '≥3 yıldız', '≥4 yıldız']
FIGURE_NOTES = {
 '01_assembly': 'Veri kapsamı · Ham ClinVar. GRCh37 ve GRCh38 satırları benzer büyüklüktedir. Satır sayıları referans sürümleri arasındaki aynı varyant temsillerini içerebilir.',
 '02_type': 'Veri kapsamı · Ham ClinVar ve GRCh38, hamda en sık 15 tür. Her iki kapsamda SNV baskındır. Nadir türleri görünür kılmak için eksen logaritmiktir. Sıfırların çubuğu yoktur.',
 '03_clinical_raw': 'Veri kapsamı · Ham ClinVar, en sık 15 özgün etiket. Belirsiz anlam en kalabalık gruptur. Tire klinik etiketin bulunmadığını gösterir. Sayımlar kayıt düzeyindedir.',
 '04_clinical_snv': 'Veri kapsamı · GRCh38 SNV, en sık 15 özgün etiket. Belirsiz anlamın ağırlığı bu alt kümede de sürer. Grafik koordinat ve klinik etiket filtreleri öncesini gösterir.',
 '05_review': 'Veri kapsamı · Tüm GRCh38 SNV kayıtları. Bir yıldız en sık görülen inceleme düzeyidir. Yıldız inceleme statüsünü gösterir. Eşleşmeyen durumlar bilinmiyor olarak sayılır.',
 '06_clinical_review': 'Veri kapsamı · İkili germline etikete eşleşen GRCh38 SNV kayıtları. Sınıf dengesi inceleme düzeyine göre değişir. Buradaki sayımlar belirli yıldız düzeylerine aittir. Grafik 16 kümülatif eşikleri gösterir.',
 '07_chromosome': 'Veri kapsamı · Ham ClinVar ve GRCh38 SNV. Kayıt sayıları kromozoma göre farklılaşır. Şekil kromozom uzunluğuna veya kapsanabilir bölgeye göre normalleştirilmiş yoğunluk göstermez.',
 '08_candidate_chromosome': 'Veri kapsamı · Benzersiz aday SNV’ler, birincil kromozomlar. Kromozomlara göre iki sınıfın temsil miktarı değişir. Gönderim kapsamı ve gen dağılımı sayıları etkileyebilir.',
 '09_gene_histogram': 'Veri kapsamı · Geçerli anahtarı ve gen sembolü bulunan GRCh38 SNV’ler. En çok gen 21–100 SNV aralığındadır. Çok genli bir SNV her ilgili gen içinde bir kez sayılır.',
 '10_top_genes': 'Veri kapsamı · Geçerli benzersiz GRCh38 SNV sayısı en yüksek 20 gen. TTN ilk sıradadır. Gen uzunluğu ve ClinVar gönderim kapsamı için düzeltme uygulanmamıştır.',
 '11_missing': 'Veri kapsamı · Ham ClinVar, önceden seçilmiş 10 alan. Bu alanlar içinde ReviewStatus ve ClinicalSignificance en yüksek eksikliği gösterir. Alanlara özgü yer tutucu kuralları CSV’de belgelenmiştir.',
 '12_class': 'Veri kapsamı · Tüm benzersiz GRCh38 aday SNV’ler. Benign adayların payı %87,13. Sınıf oranı ClinVar gönderimlerini ve uygulanan seçim kurallarını yansıtır.',
 '13_flow': 'Veri kapsamı · Ham ClinVar’dan benzersiz GRCh38 adaya filtreleme, ardından pilot alt küme. Etiket adımı 2.747.420 satırı ayırır. 22. kromozom seçimi pilot kapsamını belirler.',
 '14_chr21_22': 'Veri kapsamı · 21. ve 22. kromozomun GRCh38 SNV kayıtları ve benzersiz adayları. 22. kromozom her iki sınıfta daha fazla aday içerir. Ham SNV ile aday sayıları iç içe kapsamlardır.',
 '15_gene_classes': 'Veri kapsamı · En az bir adayla ilişkili 18.644 gen sembolü. 13.098 sembol tek sınıfta temsil edilir. Bu, olası gen bazlı sınıf yanlılığı göstergesidir. Veri sızıntısının gerçekleştiğine dair doğrudan kanıt sayılmaz.',
 '16_review_thresholds': 'Veri kapsamı · Tüm benzersiz GRCh38 adayları ve 22. kromozom alt kümesi. En az iki yıldızda sırasıyla 409.653 ve 9.256 aday kalır. Panellerin doğrusal sayı ölçekleri farklıdır. Nihai eşik seçimi açıktır.',
 '17_class_composition': 'Veri kapsamı · Tüm 1.544.531 aday ve 22. kromozomdaki 33.080 aday. Patojenik payı sırasıyla %12,87 ve %10,97. Çubuklar kendi kapsamına göre %100’e ölçeklenir. Pilot, tüm adayların alt kümesidir.',
 '18_label_exclusions': 'Veri kapsamı · VCF biçim kontrollerini geçen ve klinik etiket nedeniyle ayrılan 2.747.420 GRCh38 SNV satırı. Tam Uncertain significance eşleşmesi baskındır. Diğer etiket grubunda 369 VUS alt türü veya VUS içeren birleşik etiket vardır. Yuvarlama nedeniyle gösterilen yüzdeler %99,99 eder.',
}


def count_text(value):
    return f'{value:,.0f}'.replace(',', '.')


def percent_text(value, decimals=2):
    return f'%{value:.{decimals}f}'.replace('.', ',')


def read(name):
    return pd.read_csv(TABLES/f'{name}.csv', keep_default_na=False)


def style(ax, xlabel, formatter=None):
    ax.set_xlabel(xlabel, labelpad=7)
    ax.tick_params(axis='both', length=0, pad=6)
    ax.grid(axis='x', color='#dce4eb', linewidth=.7)
    ax.set_axisbelow(True)
    ax.spines[['top','right','left']].set_visible(False)
    ax.spines['bottom'].set_color('#9babba')
    if formatter:
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: formatter(x)))


def panel(ax, frame, xlabel, *, colors=None, labels=None, annotations=False,
          log=False, formatter=count_text):
    if frame.empty or (frame < 0).any().any():
        raise ValueError('Grafik verisi boş veya negatif')
    series = list(frame.columns)
    colors = colors or [CLASS_COLORS.get(k, [LIGHT_BLUE, SLATE, BLUE][i]) for i,k in enumerate(series)]
    y = np.arange(len(frame))
    bar_height = .72 / len(series)
    values = frame.to_numpy()
    maximum = float(values.max())
    minimum = min(values[values > 0]) if log else 0
    if log:
        ax.set_xscale('log')
        edge = float(minimum) * .8
        ax.set_xlim(edge, maximum*1.5)
    else:
        edge = 0
        ax.set_xlim(0, max(1, maximum*(1.32 if annotations else 1.05)))
    for i, label in enumerate(series):
        original = values[:,i]
        shown = original > 0 if log else np.ones(len(original),dtype=bool)
        vertical = y + (i - (len(series)-1)/2)*bar_height
        bars = ax.barh(vertical[shown], original[shown]-edge, left=edge, height=bar_height*.91,
                       color=colors[i], label=label)
        assert np.allclose([bar.get_width()+edge for bar in bars], original[shown])
        if annotations and not log:
            for j,value in enumerate(original):
                annotation = annotations(value,int(j)) if callable(annotations) else formatter(value)
                ax.annotate(annotation, (value,vertical[j]), xytext=(4,0),textcoords='offset points',
                            ha='left',va='center',fontsize=9,color=INK)
    ax.set_yticks(y, labels or [textwrap.fill(str(x) or 'Boş',42) for x in frame.index])
    ax.invert_yaxis()
    style(ax, xlabel+(' · logaritmik ölçek' if log else ''), None if log else formatter)


def show_legend(ax, **kwargs):
    ax.legend(frameon=False, fontsize=9, **kwargs)


def class_pivot(frame, index):
    return frame.pivot(index=index,columns='label',values='n').reindex(columns=[0,1]).fillna(0).rename(columns={0:'Benign',1:'Patojenik'})


def create(output):
    output.mkdir(parents=True,exist_ok=True)
    evidence = {}
    def save(fig, name, title, frames):
        fig.suptitle(title,fontsize=17,fontweight='bold',color=INK,x=.025,ha='left')
        data = {label: {'categories': [str(k) for k in frame.index],
                        'series': {str(k): frame[k].tolist() for k in frame.columns}}
                for label,frame in frames.items()}
        metadata={'source':'NCBI ClinVar 2026-12','figure':name,'values':data}
        evidence[name]=metadata
        for ext in ('png','svg'):
            fig.savefig(output/f'{name}.{ext}',dpi=300,facecolor='white',
                        metadata={'Description':json.dumps(metadata,ensure_ascii=False)})
        plt.close(fig)

    def single(name,title,frame,unit='Kayıt sayısı',*,colors=None,labels=None,annotations=False,log=False,formatter=count_text):
        fig,ax=plt.subplots(figsize=(11.2,max(3,1.25+.32*len(frame))),layout='constrained')
        panel(ax,frame,unit,colors=colors,labels=labels,annotations=annotations,log=log,formatter=formatter)
        if len(frame.columns)>1:
            show_legend(ax,loc='lower right')
        save(fig,name,title,{'panel':frame})

    def scoped(file,scope,limit=None):
        data=read(file)
        return data.loc[data.scope==scope].set_index('category')[['n']].head(limit) if limit else data.loc[data.scope==scope].set_index('category')[['n']]

    with plt.rc_context({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,
                         'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,
                         'svg.fonttype':'none','savefig.dpi':300}):
        single('01_assembly','Genom referans sürümleri · ham ClinVar',scoped('Assembly','Ham'),
               labels=[{'na':'Belirtilmemiş (na)'}.get(x,x) for x in scoped('Assembly','Ham').index],annotations=True)
        types=read('Type').pivot(index='category',columns='scope',values='n').fillna(0)
        types=types[['Ham','GRCh38']].sort_values('Ham',ascending=False).head(15)
        type_labels={'single nucleotide variant':'Tek nükleotid varyantı','Deletion':'Delesyon',
                     'Duplication':'Duplikasyon','Microsatellite':'Mikrosatellit','Indel':'İndel',
                     'copy number gain':'Kopya sayısı artışı','Insertion':'İnsersiyon',
                     'copy number loss':'Kopya sayısı kaybı','Inversion':'İnversiyon',
                     'Variation':'Varyasyon','Translocation':'Translokasyon','Complex':'Karmaşık varyant',
                     'protein only':'Yalnız protein düzeyi','fusion':'Füzyon','Tandem duplication':'Tandem duplikasyon'}
        single('02_type','Varyant türleri · ham ClinVar ve GRCh38',types,
               labels=[type_labels.get(k,k) for k in types.index],log=True)
        for name,scope in [('03_clinical_raw','Ham'),('04_clinical_snv','GRCh38 SNV')]:
            data=scoped('ClinicalSignificance',scope,15)
            clinical_labels={'Uncertain significance':'Belirsiz anlam','Likely benign':'Olası benign',
                 '-':'Etiket yok (–)','Pathogenic':'Patojenik','Benign':'Benign',
                 'Conflicting classifications of pathogenicity':'Çelişkili patojenite sınıflandırmaları',
                 'Likely pathogenic':'Olası patojenik','Benign/Likely benign':'Benign / Olası benign',
                 'Pathogenic/Likely pathogenic':'Patojenik / Olası patojenik',
                 'not provided':'Belirtilmemiş','drug response':'İlaç yanıtı','other':'Diğer',
                 'no classification for the single variant':'Tek varyant için sınıflandırma yok',
                 'risk factor':'Risk etmeni','association':'İlişki'}
            labels=[textwrap.fill(clinical_labels.get(x,x),42) for x in data.index]
            colors=[BLUE if x in {'Benign','Likely benign','Benign/Likely benign'}
                    else ORANGE if x in {'Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'}
                    else SLATE for x in data.index]
            single(name,f'En sık 15 klinik etiket · {scope}',data,labels=labels,
                   colors=[colors],annotations=True)
        stars=read('review_stars')
        levels=['0','1','2','3','4','Bilinmiyor']
        labels=[f'{x} yıldız' for x in levels[:5]]+[levels[-1]]
        stars['stars']=stars.stars.astype(str).replace('','Bilinmiyor')
        single('05_review','Germline inceleme düzeyleri · GRCh38 SNV',
               stars.loc[stars.scope=='GRCh38 SNV'].set_index('stars')[['n']].reindex(levels).fillna(0),
               labels=labels,annotations=True)
        review=read('review_by_class')
        review=review[review['class'].isin(CLASS_COLORS)].copy()
        review['stars']=review.stars.astype(str).replace('','Bilinmiyor')
        single('06_clinical_review','İnceleme düzeyleri · ikili etikete eşleşen GRCh38 SNV',
               review.pivot_table(index='stars',columns='class',values='n',aggfunc='sum',fill_value=0)
               .reindex(index=levels,columns=list(CLASS_COLORS)).fillna(0),
               labels=labels,annotations=True)
        chrom=read('Chromosome').pivot(index='category',columns='scope',values='n').fillna(0)
        order=[str(i) for i in range(1,23)]+['X','Y','MT']
        all_order=order+[x for x in chrom.index if x not in order]
        single('07_chromosome','Kromozom dağılımı · ham ClinVar ve GRCh38 SNV',
               chrom[['Ham','GRCh38 SNV']].reindex(all_order),labels=[{'na':'Belirtilmemiş','Un':'Un'}.get(x,x) for x in all_order])
        single('08_candidate_chromosome','Kromozom ve klinik sınıf · benzersiz GRCh38 adayları',
               class_pivot(read('candidate_chromosome'),'chrom').reindex(order).fillna(0))
        snv_genes=read('gene_snv_counts')
        histogram=read('gene_histogram').set_index('variant_count_bin')
        assert histogram.n.sum()==len(snv_genes)
        single('09_gene_histogram','Gen başına benzersiz GRCh38 SNV',histogram,'Gen sembolü sayısı',annotations=True)
        single('10_top_genes','En çok benzersiz GRCh38 SNV içeren 20 gen',
               snv_genes.head(20).set_index('gene')[['n']],'Benzersiz SNV sayısı',annotations=True)
        missing=read('missing').set_index('column_name').loc[CRITICAL,['pct']].sort_values('pct',ascending=False)
        single('11_missing','Önemli alanlarda eksiklik · ham ClinVar',missing,'Eksik kayıt payı',
               annotations=True,formatter=percent_text)
        balance=read('class_balance').set_index('label').loc[[0,1]]
        labels=list(CLASS_COLORS)
        counts=pd.DataFrame({'n':balance.n.tolist()},index=labels)
        single('12_class','İkili sınıf dağılımı · benzersiz GRCh38 adayları',counts,
               colors=[[CLASS_COLORS[x] for x in labels]],
               annotations=lambda n,j: f'{count_text(n)} · {percent_text(balance.pct.iloc[j])}')

        flow=read('flow').set_index('stage')
        clean=flow.iloc[:-1][['n','lost']].rename(columns={'n':'Kalan','lost':'Bu adımda ayrılan'})
        pilot=flow.iloc[[-2,-1]][['n']].rename(index={'Benzersiz aday':'Tüm benzersiz adaylar','Kromozom 22':'22. kromozom alt kümesi'})
        assert clean['Bu adımda ayrılan'].sum()==flow.n.iloc[0]-pilot.n.iloc[0]
        fig,(ax1,ax2)=plt.subplots(2,1,figsize=(11.2,6.4),layout='constrained',
                                  gridspec_kw={'height_ratios':[3,1.25]})
        ax1.set_title('A  ·  Analiz kapsamı ve filtreleme',loc='left',fontweight='bold')
        panel(ax1,clean,'Kayıt sayısı',annotations=True)
        show_legend(ax1,loc='lower right')
        ax2.set_title('B  ·  Pilot alt küme seçimi',loc='left',fontweight='bold')
        panel(ax2,pilot,'Benzersiz aday sayısı',colors=[SLATE],annotations=True)
        save(fig,'13_flow','ClinVar kayıt akışı ve pilot alt küme',{'filtreleme':clean,'pilot':pilot})

        chrom_compare=read('chr21_22').set_index('chrom').rename(columns={'snv':'GRCh38 SNV','benign':'Benign','pathogenic':'Patojenik'})
        single('14_chr21_22','Kromozom 21 ve 22 · GRCh38 SNV ve benzersiz adaylar',
               chrom_compare,colors=[SLATE,BLUE,ORANGE],annotations=True)
        genes=read('asama_01_1_gene_representation').set_index('category')[['symbols']]
        gene_rows=read('genes')
        assert genes.symbols.tolist()==[int((gene_rows.pathogenic==0).sum()),int((gene_rows.benign==0).sum()),
                                        int(((gene_rows.benign>0)&(gene_rows.pathogenic>0)).sum())]
        single('15_gene_classes','Aday gen sembollerinin klinik sınıflara göre temsili',genes,'Gen sembolü sayısı',
               colors=[[BLUE,ORANGE,SLATE]],
               labels=['Yalnız benign','Yalnız patojenik','Her iki sınıf'],
               annotations=lambda n,_: f'{count_text(n)} · {percent_text(100*n/genes.symbols.sum())}')

        all_stars=class_pivot(read('review_thresholds'),'threshold').reindex(range(5)).fillna(0)
        pilot_stars=read('asama_01_1_chr22_thresholds').set_index('threshold')[['benign','pathogenic']]
        pilot_stars.columns=list(CLASS_COLORS)
        assert all_stars.iloc[0].tolist()==balance.n.tolist()
        assert pilot_stars.iloc[0].tolist()==chrom_compare.loc[22,['Benign','Patojenik']].tolist()
        assert (all_stars.diff().iloc[1:]<=0).all().all() and (pilot_stars.diff().iloc[1:]<=0).all().all()
        fig,axes=plt.subplots(1,2,figsize=(14,5.9),layout='constrained')
        for ax,title,data in zip(axes,['A  ·  Tüm GRCh38 adayları','B  ·  22. kromozom adayları'],[all_stars,pilot_stars]):
            panel(ax,data,'Kalan benzersiz aday sayısı',labels=STAR_LABELS,annotations=True)
            ax.set_title(title,loc='left',fontweight='bold',pad=11)
        show_legend(axes[0],loc='lower right')
        save(fig,'16_review_thresholds','İnceleme eşiklerine göre kalan adaylar',{'tümü':all_stars,'kromozom 22':pilot_stars})

        comparison=pd.DataFrame([balance.n.tolist(),pilot_stars.iloc[0].tolist()],
                                index=['Tüm GRCh38 adayları','22. kromozom adayları'],columns=list(CLASS_COLORS))
        shares=comparison.div(comparison.sum(axis=1),axis=0)*100
        assert np.allclose(shares.sum(axis=1),100) and np.allclose(shares.iloc[0],balance.pct)
        fig,ax=plt.subplots(figsize=(11.2,3.45),layout='constrained')
        left=np.zeros(len(shares))
        for label,color in CLASS_COLORS.items():
            widths=shares[label].to_numpy()
            bars=ax.barh(range(len(shares)),widths,left=left,height=.51,color=color,label=label)
            assert np.allclose([bar.get_width() for bar in bars],widths)
            for i,width in enumerate(widths):
                ax.text(left[i]+width/2,i,percent_text(width),color='white',ha='center',va='center',fontweight='bold')
            left=left+widths
        ax.set_yticks(range(len(shares)),[f'{k}\n(n = {count_text(v)})' for k,v in comparison.sum(axis=1).items()])
        ax.invert_yaxis()
        ax.set_xlim(0,100)
        ax.set_xticks(range(0,101,20))
        style(ax,'Kapsam içindeki aday payı',lambda v: percent_text(v,0))
        show_legend(ax,loc='upper right',bbox_to_anchor=(1,1.22),ncol=2)
        save(fig,'17_class_composition','Klinik sınıf oranı · tüm adaylar ve kromozom 22',{'yüzde':shares,'sayı':comparison})

        excluded=read('asama_01_1_label_exclusions').groupby('reason').n.sum().sort_values(ascending=False).to_frame()
        assert excluded.n.sum()==flow.n.iloc[3]-flow.n.iloc[4]
        a01=read('exclusion_reasons').set_index('reason').n
        assert excluded.n.to_dict()==a01.loc[excluded.index].to_dict()
        single('18_label_exclusions','Klinik etiket nedeniyle ayrılan GRCh38 SNV kayıtları',excluded,
               labels=[{'Belirsiz anlam':'Tam belirsiz anlam eşleşmesi',
                        'Etiket yok / belirtilmemiş':'Etiket yok veya belirtilmemiş'}.get(x,x) for x in excluded.index],
               annotations=lambda n,_: f'{count_text(n)} · {percent_text(100*n/excluded.n.sum())}')

    assert list(evidence)==list(FIGURE_NOTES)
    for name,metadata in evidence.items():
        with Image.open(output/f'{name}.png') as image:
            assert min(image.info['dpi'])>=299 and json.loads(image.info['Description'])==metadata
            image.verify()
        svg=ElementTree.parse(output/f'{name}.svg')
        description=svg.find('.//{http://purl.org/dc/elements/1.1/}description')
        assert description is not None and json.loads(description.text)==metadata
    return evidence

