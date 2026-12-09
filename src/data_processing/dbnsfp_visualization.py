"""Create figures from validated independent dbNSFP tables."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd
import seaborn as sns
from PIL import Image
from xml.etree import ElementTree

from .clinvar_io import ROOT
from .dbnsfp_io import TABLES, LOGS

FIGURES=ROOT/'reports/figures/dbnsfp'
BLUE='#225c85'
ORANGE='#ab451a'
SLATE='#65758a'
GROUP={'A':'A · Biyolojik','B':'B · Popülasyon','C':'C · Hazır skor','D':'D · Kimlik ve denetim'}


def table(name,**kwargs):
    return pd.read_csv(TABLES/f'{name}.csv',**kwargs)


def figures(metrics):
    results={}
    cols=table('column_profile')
    summary=metrics['summary']
    n=summary['rows']
    variants=summary['unique_variants']
    sns.set_theme(style='whitegrid',palette=[BLUE,ORANGE,SLATE],font='DejaVu Sans',font_scale=.93)
    plt.rcParams.update({'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
    def save(fig,name,title,note,source,headline=True):
        if headline:
            fig.suptitle(title,fontweight='bold',fontsize=15,x=.02,ha='left')
        results[name]=dict(title=title,note=note,tables=source)
        for ext in ('png','svg'):
            target=FIGURES/f'{name}.{ext}'
            fig.savefig(target,dpi=300,facecolor='white',metadata={'Description':note})
            if ext=='png':
                with Image.open(target) as im:
                    assert min(im.info['dpi'])>=299
                    im.verify()
            else:
                ElementTree.parse(target)
        plt.close(fig)

    def horizontal(ax,series,xlabel,color=BLUE):
        y=np.arange(len(series))
        bars=ax.barh(y,series,color=color)
        ax.set_yticks(y,series.index.astype(str))
        ax.invert_yaxis()
        ax.set_xlabel(xlabel)
        ax.set_xlim(0,max(1,float(series.max())*1.24))
        ax.grid(axis='y',visible=False)
        return bars

    fig,axes=plt.subplots(1,2,figsize=(13,4.4),layout='constrained')
    horizontal(axes[0],cols.groupby('group').size().rename(index=GROUP),'Sütun sayısı')
    horizontal(axes[1],cols.inferred_dtype.value_counts(),'Sütun sayısı',SLATE)
    axes[0].set_title('Keşifsel özellik grubu')
    axes[1].set_title('Gözlenen bileşen türü')
    save(fig,'01_schema','dbNSFP sütun yapısı',f'{len(cols)} sütunun keşifsel grupları ve gözlenen türleri. Ham TSV tüm alanları metin olarak taşır.',['column_profile'])

    fig,axes=plt.subplots(1,2,figsize=(14,5.5),layout='constrained')
    top=cols[cols.group.isin(['A','C'])].nlargest(14,'missing_pct').set_index('column')
    horizontal(axes[0],top.missing_pct,'Tamamen eksik satır (%)')
    sns.boxplot(cols,x='missing_pct',y=cols.group.map(GROUP),hue=cols.group.map(GROUP),legend=False,ax=axes[1])
    axes[1].set(xlabel='Tamamen eksik satır (%)',ylabel='Özellik grubu')
    save(fig,'02_missing','Alan ve özellik grubuna göre eksiklik',f'{n:,} satır üzerinden sütun eksiklikleri. Sol panel Grup A ve C’nin en eksik 14 alanını, sağ panel her grubun sütun bazlı dağılımını gösterir.',['column_profile'])

    fig,axes=plt.subplots(1,2,figsize=(14,5.3),layout='constrained')
    bands=pd.cut(cols.missing_pct,[-1e-9,0,10,30,50,80,100],labels=['0','>0–10','>10–30','>30–50','>50–80','>80–100'])
    horizontal(axes[0],bands.value_counts(sort=False),'Sütun sayısı')
    axes[0].set_ylabel('Tam eksiklik (%)')
    tx=cols[(cols.transcript_specific)&(cols.multi_rows>0)].nlargest(10,'partly_missing').set_index('column')
    frame=pd.DataFrame({'Tam':tx.missing_pct,'Kısmi':100*tx.partly_missing/tx.total})
    frame.iloc[::-1].plot.barh(ax=axes[1],color=[BLUE,ORANGE])
    axes[1].set(xlabel='Satır payı (%)',ylabel='Transkript bağlantılı sütun')
    save(fig,'03_missing_components','Eksiklik düzeyleri ve kısmi anotasyon',f'{len(cols)} sütun ve {n:,} satır. Kısmi eksiklikte aynı hücrede dolu ve nokta/boş bileşen vardır. Sağ panel kısmi eksikliği en fazla olan 10 çoklu alanı gösterir.',['column_profile'])

    fig,axes=plt.subplots(1,3,figsize=(15.5,4.2),layout='constrained')
    duplicates=table('multiplicity').set_index('source_rows').variants
    horizontal(axes[0],duplicates,'Benzersiz anahtar')
    axes[0].set_ylabel('Anahtar başına ham satır')
    db=table('reference_dbnsfp').set_index('reference_status').n.reindex(['Eşleşti','Uyuşmadı','Referans belirsiz'],fill_value=0)
    horizontal(axes[1],db,'dbNSFP anahtar sayısı')
    clinical=table('reference_clinvar').pivot(index='reference_status',columns='label',values='n').fillna(0)
    clinical=clinical.reindex(['Eşleşti','Uyuşmadı','Referans belirsiz'],fill_value=0).rename(columns={0:'Benign',1:'Patojenik'})
    clinical.iloc[::-1].plot.barh(ax=axes[2],color=[BLUE,ORANGE])
    axes[2].set(xlabel='ClinVar aday sayısı',ylabel='')
    save(fig,'04_key_reference','Anahtar tekrarları ve bağımsız FASTA denetimleri',
        f'{variants:,} dbNSFP anahtarı ve {int(clinical.to_numpy().sum()):,} ClinVar pilot adayı ayrı ayrı NC_000022.11 ile karşılaştırıldı. Sol panel doğrusal ölçekte anahtar çokluğunu gösterir.',['multiplicity','reference_dbnsfp','reference_clinvar'])

    fig,axes=plt.subplots(1,2,figsize=(13,4.6),layout='constrained')
    molecular=table('molecular_variants').set_index('consequence').n
    horizontal(axes[0],molecular,'Benzersiz anahtar (çakışabilen kategoriler)')
    audit=pd.Series({'En az bir missense':summary['missense'],'Başka belirli sonuç':summary['other_known'],'Belirsiz':summary['unknown']})
    horizontal(axes[1],audit,'Benzersiz anahtar (ayrık gruplar)',SLATE)
    save(fig,'05_consequences','Moleküler sonuç ve missense kapsamı',
         f'{variants:,} benzersiz anahtar. Solda aynı anahtar birden fazla kategoriye katkı verebilir. Sağda missense önceliklidir. ClinVar ile eşleştirme yapılmadı.',['molecular_variants'])

    fig,axes=plt.subplots(2,2,figsize=(13,8),layout='constrained')
    counts=table('identifier_counts')
    for ax,field,label in zip(axes.flat,('transcripts','genes','proteins'),('Transkript','Gen','Protein')):
        cells=counts.groupby(field).n.sum()
        ax.bar(cells.index,cells,color=BLUE)
        ax.set_yscale('log')
        ax.set(xlabel=f'Anahtar başına {label.lower()} sayısı',ylabel='Anahtar sayısı (log)')
    genes=table('genes')
    axes.flat[3].hist(genes.n,bins=35,color=SLATE)
    axes.flat[3].set(xlabel='Gen sembolü başına anahtar sayısı',ylabel='Gen sembolü sayısı')
    save(fig,'06_identifier_distributions','Gen, protein ve transkript dağılımları',
      f'{variants:,} benzersiz anahtar. Çok düşük frekanslı kimlik sayıları için log eksen kullanıldı. Gen histogramında bir anahtar birden fazla gene katkı verebilir.',['identifier_counts','genes'])

    fig,axes=plt.subplots(1,2,figsize=(13,5.2),layout='constrained')
    horizontal(axes[0],genes.head(15).set_index('gene').n,'Benzersiz anahtar')
    pos=table('amino_positions')
    axes[1].plot(pos.lower_aa,pos.n,color=BLUE)
    axes[1].set(xlabel='Amino asit konumu, 100’lük aralık başlangıcı',ylabel='Missense anotasyonu sayısı')
    save(fig,'07_genes_positions','Öne çıkan genler ve amino asit konumu',
        f'{len(genes):,} gen sembolünden ilk 15 ve {int(pos.n.sum()):,} doğrulanmış missense anotasyonunun konum dağılımı. Gen uzunluğuna göre normalizasyon uygulanmadı.',['genes','amino_positions'])

    aa=table('amino_pairs')
    fig,axes=plt.subplots(1,3,figsize=(17.5,5.6),layout='constrained',gridspec_kw={'width_ratios':[1,1,3]})
    for ax,key,label in zip(axes[:2],('aaref','aaalt'),('Referans','Alternatif')):
        horizontal(ax,aa.groupby(key).n.sum().sort_values(ascending=False),'Anotasyon')
        ax.set_title(label)
    mat=aa.pivot(index='aaref',columns='aaalt',values='n').fillna(0)
    sns.heatmap(mat,cmap='Blues',ax=axes[2],cbar_kws={'label':'Anotasyon sayısı'})
    axes[2].set(xlabel='Alternatif amino asit',ylabel='Referans amino asit')
    save(fig,'08_amino_changes','Missense amino asit değişimleri',
        f'{int(aa.n.sum()):,} hizalanmış missense anotasyonu. Aynı genomik anahtara ait farklı transkriptler ayrı gözlemlerdir.',['amino_pairs'])

    sample=table('score_display_sample')
    bio=[c for c in ['GERP++_RS','phyloP100way_vertebrate','phastCons100way_vertebrate'] if c in sample]
    pred=[c for c in ['CADD_raw','REVEL_score','ClinPred_score','PrimateAI_score','MetaSVM_score','BayesDel_addAF_score'] if c in sample]
    for name,fields,title in [('09_conservation',bio,'Korunmuşluk skorlarının dağılımı'),('10_prediction',pred,'Hazır tahmin skorlarının dağılımı')]:
        fig,axes=plt.subplots(int(np.ceil(len(fields)/3)),3,figsize=(13,3.3*int(np.ceil(len(fields)/3))),layout='constrained',squeeze=False)
        for ax,col in zip(axes.flat,fields):
            values=sample[col].dropna()
            ax.hist(values,bins=34,color=BLUE)
            ax.set(xlabel=col,ylabel='Gözlem sayısı',title=f'n = {len(values):,}')
        for ax in list(axes.flat)[len(fields):]:
            ax.set_visible(False)
        save(fig,name,title,f'En çok {len(sample):,} tek satırlı anahtardan sabit tohumlu grafik örneklemi. Eksik değerler özellik başına çıkarıldı. Her panel kendi skor eksenindedir.',['score_display_sample'])

    fig,axes=plt.subplots(1,3,figsize=(13.5,4.4),layout='constrained')
    selected=[c for c in ['REVEL_score','ClinPred_score','PrimateAI_score'] if c in sample]
    subset=sample[selected].melt(var_name='Skor',value_name='Değer').dropna()
    sns.violinplot(subset,x='Skor',y='Değer',cut=0,inner='quart',ax=axes[0],color=BLUE)
    sns.boxplot(subset,x='Skor',y='Değer',ax=axes[1],color=BLUE)
    for col in selected:
        sns.kdeplot(sample[col].dropna(),clip=(0,1),label=col,ax=axes[2])
    axes[2].set(xlabel='Skor',ylabel='Tahmini yoğunluk')
    axes[2].legend(fontsize=8)
    for ax in axes[:2]:
        ax.tick_params(axis='x',rotation=24)
    save(fig,'11_violin_box_density','Aynı ölçekli skorların örneklem dağılımları',
        f'{len(sample):,} anahtarlık grafik örnekleminden [0,1] ölçeğindeki üç skor. Violin ve yoğunluk eğrileri düzleştirilmiş gösterimlerdir.',['score_display_sample'])

    stats=table('numeric_statistics')
    relevant=stats[stats.column.isin(bio+pred)].copy()
    out=(100*(relevant.below_iqr+relevant.above_iqr)/relevant.valid).set_axis(relevant.column)
    fig,ax=plt.subplots(figsize=(10,5.2),layout='constrained')
    horizontal(ax,out.sort_values(ascending=False),'1,5 IQR sınırı dışındaki geçerli değer (%)')
    save(fig,'12_outliers','Seçilmiş skorlarda IQR uçları',
         'Tam sütun istatistiklerinden geçerli sayısal değerlerin alt ve üst IQR sınırına göre payı. Uç değerler aday veri hatası veya biyolojik uç olabilir. Silme uygulanmadı.',['numeric_statistics'])

    pearson=table('pearson',index_col=0)
    spearman=table('spearman',index_col=0)
    common=table('pearson_pair_counts',index_col=0)
    def heat(ax,data,title,low=-1,high=1, cmap='vlag'):
        sns.heatmap(data,vmin=low,vmax=high,cmap=cmap,ax=ax,square=True,
                    xticklabels=True,yticklabels=True,cbar_kws={'shrink':.65})
        ax.set_title(title)
        ax.tick_params(labelsize=6.5)
    for name,matrix,count,method in [('13_pearson',pearson,metrics['numeric']['pearson_rows'],'Pearson'),
                                     ('14_spearman',spearman,metrics['numeric']['spearman_rows'],'Spearman')]:
        fig,ax=plt.subplots(figsize=(13,11),layout='constrained')
        heat(ax,matrix,f'{method} korelasyonu · {count:,} anahtar')
        save(fig,name,f'{method} korelasyonu',
            f'{count:,} tek satırlı anahtar. Çift bazında eksikler çıkarıldı. Spearman sabit tohumlu örnekleme dayanır. Ortak paydalar ayrı CSV’dedir. Korelasyon nedensellik ya da model başarısı ölçüsü değildir.',
            [method.lower(),method.lower()+'_pair_counts'],headline=False)

    bio_fields=[x for x in pearson if x.startswith(('GERP','phyloP','phastCons','SiPhy'))]
    ready=[x for x in pearson if x not in bio_fields]
    fig,axes=plt.subplots(1,2,figsize=(16,8.6),layout='constrained')
    heat(axes[0],pearson.loc[bio_fields,bio_fields],'Korunmuşluk özellikleri')
    heat(axes[1],pearson.loc[ready,ready],'Hazır skorlar ve türevleri')
    save(fig,'15_group_relationship','Özellik gruplarında Pearson ilişkileri',
         f'{metrics["numeric"]["pearson_rows"]:,} tek satırlı anahtar. Paneller aynı renk ölçeğinde. Ham ve rankscore birlikte yüksek ilişki gösterebilir.',['pearson','pearson_pair_counts'])

    fig,axes=plt.subplots(1,2,figsize=(12,4.7),layout='constrained')
    paired=[('CADD_raw','CADD_phred'),('phyloP100way_vertebrate','phastCons100way_vertebrate')]
    for ax,(x,y) in zip(axes,paired):
        data=sample[[x,y]].dropna()
        plotted=ax.hexbin(data[x],data[y],gridsize=34,mincnt=1,cmap='Blues',bins='log')
        ax.set(xlabel=x,ylabel=y,title=f'Ortak n = {len(data):,}')
        fig.colorbar(plotted,ax=ax,label='Bin içi sıklık (log renk ölçeği)')
    save(fig,'16_hexbin','Seçilmiş skor çiftlerinin ortak dağılımı',
         f'{len(sample):,} gözlemden örneklem. CADD raw ve PHRED ortak kökenlidir. Korunmuşluk ölçüleri aynı bilgiye farklı tepki verebilir.',['score_display_sample'])

    fig,ax=plt.subplots(figsize=(12,10),layout='constrained')
    heat(ax,100*common/metrics['numeric']['pearson_rows'],'Ortak geçerli gözlem payı (%)',0,100,'Blues')
    save(fig,'17_shared_coverage','Skor çiftlerinin ortak veri kapsamı',
         f'{metrics["numeric"]["pearson_rows"]:,} tek satırlı anahtar üzerinden iki alanın birden geçerli olduğu pay. Yüksek ortak kapsam biyolojik ilişkiyi göstermez.',['pearson_pair_counts'],headline=False)

    (LOGS/'dbnsfp_figures.json').write_text(json.dumps(results,indent=2,ensure_ascii=False),encoding='utf8')
    return results

