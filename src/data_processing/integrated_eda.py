"""Stage 05: exploratory analysis of the integrated chromosome 22 pilot table (no model training)."""
import json
import logging
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from .clinvar_io import ROOT, sha
from .integration_pilot import OUTPUT as INTEGRATED
from .stage_common import (BLUE, ORANGE, SLATE, CLASS_COLORS, CLASS_NAMES, average_precision, dec, fmt, pct,
                           roc_auc, save_figure, style, write_table)
from ..utils.resource_monitor import ResourceMonitor, atomic_json

TABLES = ROOT/'reports/tables/integrated'
FIGURES = ROOT/'reports/figures/integrated'
REPORT = ROOT/'reports/eda/integrated/BIRLESIK_VERI_ANALIZ_RAPORU.md'
MANIFEST = ROOT/'reports/manifests/integrated_eda_metrics.json'
LOGS = ROOT/'logs'

# Amino acid side-chain volumes in solution (Å^3).
# Source: Zamyatnin AA. Protein volume in solution. Prog Biophys Mol Biol. 1972;24:107-123.
# https://doi.org/10.1016/0079-6107(72)90005-3
VOLUME = {'A': 88.6, 'R': 173.4, 'N': 114.1, 'D': 111.1, 'C': 108.5, 'Q': 143.8, 'E': 138.4, 'G': 60.1,
          'H': 153.2, 'I': 166.7, 'L': 166.7, 'K': 168.6, 'M': 162.9, 'F': 189.9, 'P': 112.7, 'S': 89.0,
          'T': 116.1, 'W': 227.8, 'Y': 193.6, 'V': 140.0}
AA_ORDER = list('GAVLIMFWPSTCYNQDEKRH')

CONSERVATION = ['phyloP100way_vertebrate', 'phyloP30way_mammalian', 'phyloP17way_primate',
                'phastCons100way_vertebrate', 'phastCons30way_mammalian', 'phastCons17way_primate',
                'GERP++_RS', 'GERP++_NR', 'SiPhy_29way_logOdds', 'bStatistic']
POPULATION = ['gnomad_log10_af', 'gnomad_af', 'gnomad_af_grpmax', 'gnomad_fafmax_faf95_max', 'gnomad_nhomalt', 'gnomad_an']
BIOLOGICAL_EXTRA = ['aa_volume_diff', 'aa_volume_absdiff']
KEY_DISTRIBUTIONS = ['phyloP100way_vertebrate', 'GERP++_RS', 'phastCons100way_vertebrate', 'gnomad_log10_af',
                     'SIFT_score', 'Polyphen2_HDIV_score', 'CADD_phred', 'REVEL_score', 'aa_volume_absdiff']

# Leakage / circularity table. training: the tool's labels come from ClinVar or HGMD-like clinical
# databases; af: population frequency is an input. Risk levels drive the recommendation.
LEAKAGE = [
    # tool, columns prefix, clinical training source, AF input, risk, note
    ('ClinPred', 'ClinPred', 'ClinVar', 'Evet (gnomAD AF)', 'Yüksek', 'Doğrudan ClinVar etiketleriyle eğitildi.'),
    ('BayesDel (addAF)', 'BayesDel_addAF', 'ClinVar ile kalibrasyon', 'Evet (MaxAF)', 'Yüksek', 'AF girdisi BA1 döngüselliği taşır.'),
    ('MetaSVM', 'MetaSVM', 'HGMD/UniProt + nötr derlem', 'Evet (MAF)', 'Yüksek', 'Diğer tahmincileri ve frekansı birleştirir.'),
    ('MetaLR', 'MetaLR', 'HGMD/UniProt + nötr derlem', 'Evet (MAF)', 'Yüksek', 'Diğer tahmincileri ve frekansı birleştirir.'),
    ('M-CAP', 'M-CAP', 'HGMD, ClinVar', 'Nadir varyant kapsamı', 'Yüksek', 'Klinik veri kümeleriyle eğitildi.'),
    ('REVEL', 'REVEL', 'HGMD (pozitif), ESP/ExAC (negatif)', 'Negatif örnek seçimi', 'Yüksek', 'Topluluk modeli; HGMD ile ClinVar örtüşür.'),
    ('MVP', 'MVP', 'HGMD, ClinVar, UniProt', 'Hayır', 'Yüksek', 'Klinik veri kümeleriyle eğitildi.'),
    ('MPC', 'MPC', 'ClinVar', 'ExAC kısıt modeli', 'Yüksek', 'ClinVar patojenik varyantlarıyla ağırlıklandırıldı.'),
    ('VEST4', 'VEST4', 'HGMD', 'Hayır', 'Yüksek', 'HGMD ile eğitildi.'),
    ('MutPred', 'MutPred', 'HGMD, SwissVar', 'Hayır', 'Yüksek', 'Klinik veri kümeleriyle eğitildi.'),
    ('fathmm-MKL', 'fathmm-MKL', 'HGMD', 'Hayır', 'Yüksek', 'HGMD ile eğitildi.'),
    ('fathmm-XF', 'fathmm-XF', 'HGMD/ClinVar', 'Hayır', 'Yüksek', 'Klinik veri kümeleriyle eğitildi.'),
    ('FATHMM', 'FATHMM', 'HGMD', 'Hayır', 'Orta', 'Hastalık varyantlarıyla ağırlıklandırıldı.'),
    ('MutationTaster', 'MutationTaster', 'HGMD, ClinVar', 'Evet (1000G/ExAC)', 'Orta', 'Klinik kaynak ve popülasyon bilgisi kullanır.'),
    ('PolyPhen-2 HDIV/HVAR', 'Polyphen2', 'UniProt hastalık mutasyonları', 'Hayır', 'Orta', 'Hastalık mutasyonları ClinVar ile örtüşebilir.'),
    ('DEOGEN2', 'DEOGEN2', 'Humsavar (UniProt)', 'Hayır', 'Orta', 'Klinik kaynaklı etiketler.'),
    ('BayesDel (noAF)', 'BayesDel_noAF', 'ClinVar ile kalibrasyon', 'Hayır', 'Orta', 'Eşik ClinVar ile ayarlandı.'),
    ('CADD / DANN', 'CADD|DANN', 'Simüle ve gözlenen varyantlar', 'Dolaylı', 'Düşük', 'Klinik etiketle eğitilmedi.'),
    ('PrimateAI', 'PrimateAI', 'Primat yaygın varyantları (benign)', 'Yaygın varyant tasarımı', 'Düşük', 'Klinik etiketle eğitilmedi.'),
    ('SIFT / SIFT4G / PROVEAN / LRT / MutationAssessor / LIST-S2', 'SIFT|PROVEAN|LRT|MutationAssessor|LIST-S2', 'Yok (dizi korunmuşluğu)', 'Hayır', 'Düşük', 'Denetimsiz veya klinik dışı.'),
    ('Eigen / GenoCanyon / fitCons / LINSIGHT', 'Eigen|GenoCanyon|fitCons|LINSIGHT', 'Yok', 'Hayır', 'Düşük', 'Denetimsiz veya fonksiyonel genomik.'),
    ('Korunmuşluk (phyloP, phastCons, GERP++, SiPhy)', 'phyloP|phastCons|GERP|SiPhy|bStatistic', 'Yok', 'Hayır', 'Düşük', 'Biyolojik özellik.'),
    ('gnomAD v4.1.1 AF', 'gnomad_', 'Yok', 'Kendisi', 'Orta (BA1)', 'ClinVar benign etiketleri AF≥%5 (BA1) ile verilmiş olabilir; döngüsellik.'),
]
RECOMMEND = {'Yüksek': 'Ana modelden çıkar; yalnız karşılaştırma (hazır skor) deneyinde kullan',
             'Orta': 'Ayrı grup; sızıntı duyarlılık analizi ile kullan',
             'Orta (BA1)': 'Kullan, ancak BA1 varyantları çıkarılmış duyarlılık analizi yap',
             'Düşük': 'Ana modelde kullanılabilir'}


def load():
    df = pd.read_parquet(INTEGRATED)
    df['gnomad_log10_af'] = np.where(df.gnomad_af > 0, np.log10(df.gnomad_af.where(df.gnomad_af > 0)), np.nan)
    df['aa_volume_diff'] = [VOLUME.get(b, np.nan) - VOLUME.get(a, np.nan) for a, b in zip(df.aaref, df.aaalt)]
    df['aa_volume_absdiff'] = df.aa_volume_diff.abs()
    # Presence in gnomAD as a 0/1 indicator; the missing AF itself is never filled.
    df['gnomad_present'] = df.in_gnomad.astype(float)
    df['last_evaluated'] = pd.to_datetime(df.LastEvaluated, format='%b %d, %Y', errors='coerce')
    return df


def feature_columns(df):
    skip = {'label', 'stars', 'pos', 'aapos', 'missense_transcripts', 'VariationID', 'AlleleID', 'GeneID',
            'NumberSubmitters', 'gnomad_ac'}
    numeric = [c for c in df.columns if c not in skip and pd.api.types.is_numeric_dtype(df[c])
               and not pd.api.types.is_bool_dtype(df[c])]
    return numeric


def group_of(col):
    if col.startswith('gnomad_'):
        return 'B · Popülasyon'
    if col in CONSERVATION or col.startswith(('phyloP', 'phastCons', 'GERP', 'SiPhy', 'bStatistic')) or col in BIOLOGICAL_EXTRA:
        return 'A · Biyolojik'
    return 'C · Hazır tahminci'


def raw_counterpart(col, columns):
    """Name of the raw score a rankscore was derived from, if that raw score is present."""
    if not col.endswith('_rankscore'):
        return None
    base = re.sub(r'(_converted)?_rankscore$', '', col)
    for candidate in (base + '_score', base, base + '_raw', base.replace('-raw', '_raw')):
        if candidate != col and candidate in columns:
            return candidate
    return None


def leakage_level(col):
    for tool, pattern, *_rest in LEAKAGE:
        if re.search(pattern, col):
            return tool, _rest[2]
    return '', ''


def gene_split_simulation(df, folds=5, seed=2026):
    """Deterministic greedy gene-grouped folds versus random folds: class share spread, descriptive only."""
    rng = np.random.default_rng(seed)
    genes = df.groupby('gene').size().sort_values(ascending=False)
    load_ = np.zeros(folds)
    assign = {}
    for g, n in genes.items():
        k = int(np.argmin(load_))
        assign[g] = k
        load_[k] += n
    gene_fold = df.gene.map(assign)
    random_fold = rng.integers(0, folds, len(df))
    rows = []
    for name, fold in (('Gene göre', gene_fold), ('Rastgele', random_fold)):
        for k in range(folds):
            part = df[fold == k]
            rows.append(dict(split=name, fold=k + 1, n=len(part), pathogenic=int(part.label.sum()),
                             pathogenic_pct=100 * part.label.mean() if len(part) else np.nan,
                             genes=part.gene.nunique()))
    return pd.DataFrame(rows)


def analyse(df):
    out = {}
    out['class_balance'] = df.label.value_counts().rename_axis('label').reset_index(name='n').assign(
        pct=lambda x: 100 * x.n / x.n.sum())
    g = df.groupby('gene').agg(n=('label', 'size'), pathogenic=('label', 'sum'))
    g['benign'] = g.n - g.pathogenic
    g['category'] = np.select([g.pathogenic == 0, g.benign == 0], ['Yalnız benign', 'Yalnız patojenik'], 'İki sınıf')
    out['genes'] = g.reset_index().sort_values('n', ascending=False)
    out['gene_categories'] = g.groupby('category').agg(genes=('n', 'size'), variants=('n', 'sum'),
                                                       pathogenic=('pathogenic', 'sum')).reset_index()
    out['gene_split_simulation'] = gene_split_simulation(df)
    out['stars_by_class'] = df.groupby(['stars', 'label']).size().unstack(fill_value=0).reset_index()
    feats = feature_columns(df)
    miss = []
    for c in feats:
        miss.append(dict(feature=c, group=group_of(c), missing_all=100 * df[c].isna().mean(),
                         missing_benign=100 * df.loc[df.label == 0, c].isna().mean(),
                         missing_pathogenic=100 * df.loc[df.label == 1, c].isna().mean()))
    out['missing_by_class'] = pd.DataFrame(miss).sort_values('missing_all', ascending=False)
    out['gnomad_by_class'] = df.assign(
        af_bin=np.select([~df.in_gnomad, df.gnomad_af.isna(), df.gnomad_af == 0, df.gnomad_af < 1e-4,
                          df.gnomad_af < 1e-2, df.gnomad_af < 0.05],
                         ['gnomAD’de yok', 'AF yok (AN=0)', 'AC=0', '<1e-4', '1e-4–1e-2', '1e-2–5e-2'], '≥%5 (BA1)')
    ).groupby(['af_bin', 'label']).size().unstack(fill_value=0).reset_index()
    rows = []
    y = df.label.to_numpy()
    for c in feats:
        s = df[c].to_numpy(dtype=float)
        auc = roc_auc(s, y)
        ap_hi = average_precision(s, y)
        ap_lo = average_precision(-s, y)
        tool, risk = leakage_level(c)
        cov = 100 * np.mean(~np.isnan(s))
        rows.append(dict(feature=c, group=group_of(c), coverage_pct=cov, roc_auc=auc,
                         roc_auc_oriented=max(auc, 1 - auc) if not np.isnan(auc) else np.nan,
                         direction='Yüksek değer patojenik' if auc >= 0.5 else 'Düşük değer patojenik',
                         pr_auc_oriented=ap_hi if auc >= 0.5 else ap_lo,
                         pr_auc_baseline=float(y[~np.isnan(s)].mean()) if cov else np.nan,
                         leakage_tool=tool, leakage_risk=risk,
                         rankscore_of=raw_counterpart(c, feats) or ''))
    out['univariate_auc'] = pd.DataFrame(rows).sort_values('roc_auc_oriented', ascending=False)
    recent = df.last_evaluated >= '2021-01-01'
    temp = []
    for c in ['ClinPred_score', 'REVEL_score', 'MetaSVM_score', 'BayesDel_addAF_score', 'CADD_phred',
              'SIFT_score', 'phyloP100way_vertebrate', 'gnomad_log10_af']:
        if c in df:
            a_old = roc_auc(df.loc[~recent, c], df.loc[~recent, 'label'])
            a_new = roc_auc(df.loc[recent, c], df.loc[recent, 'label'])
            temp.append(dict(feature=c, auc_last_evaluated_before_2021=max(a_old, 1 - a_old),
                             auc_last_evaluated_2021_or_later=max(a_new, 1 - a_new),
                             n_before=int((~recent).sum()), n_after=int(recent.sum())))
    out['temporal_auc'] = pd.DataFrame(temp)
    usable = [c for c in feats if df[c].notna().mean() >= 0.5 and df[c].nunique() > 5]
    usable = [c for c in usable if raw_counterpart(c, usable) is None]
    # Drop exact monotone transforms of another kept column (same Spearman ranks).
    usable = [c for c in usable if c not in ('gnomad_log10_af', 'gnomad_faf99', 'CADD_raw', 'gnomad_present')]
    corr = df[usable].corr(method='spearman', min_periods=1000)
    out['_corr'] = corr
    pairs = []
    cols = corr.columns
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            r = corr.iat[i, j]
            if pd.notna(r) and abs(r) >= 0.8:
                pairs.append(dict(x=cols[i], y=cols[j], spearman=r))
    out['high_correlations'] = pd.DataFrame(pairs, columns=['x', 'y', 'spearman']).sort_values('spearman', key=abs, ascending=False)
    aa = df[df.aaref.isin(VOLUME) & df.aaalt.isin(VOLUME)]
    mat_n = aa.groupby(['aaref', 'aaalt']).size().unstack(fill_value=0).reindex(index=AA_ORDER, columns=AA_ORDER, fill_value=0)
    mat_p = aa.groupby(['aaref', 'aaalt']).label.mean().unstack().reindex(index=AA_ORDER, columns=AA_ORDER)
    out['_aa_n'], out['_aa_p'] = mat_n, mat_p
    out['aa_substitutions'] = aa.groupby(['aaref', 'aaalt']).agg(n=('label', 'size'), pathogenic=('label', 'sum')).reset_index()
    out['aa_volume_table'] = pd.DataFrame({'amino_acid': list(VOLUME), 'volume_A3': list(VOLUME.values()),
                                           'source': 'Zamyatnin 1972, doi:10.1016/0079-6107(72)90005-3'})
    out['aa_volume_by_class'] = df.groupby('label').aa_volume_absdiff.describe().reset_index()
    lk = pd.DataFrame(LEAKAGE, columns=['tool', 'column_pattern', 'clinical_training', 'af_input', 'risk', 'note'])
    lk['recommendation'] = lk.risk.map(RECOMMEND)
    aucs = out['univariate_auc'][out['univariate_auc'].coverage_pct >= 50]
    lk['max_oriented_auc_in_pilot'] = [aucs[aucs.feature.str.contains(p)].roc_auc_oriented.max() for p in lk.column_pattern]
    out['leakage'] = lk
    ba1 = df.gnomad_fafmax_faf95_max.ge(0.05) | df.gnomad_af.ge(0.05)
    out['ba1_by_class'] = pd.DataFrame([dict(scope='AF≥%5 veya faf95max≥%5 (BA1)', benign=int((ba1 & (df.label == 0)).sum()),
                                             pathogenic=int((ba1 & (df.label == 1)).sum()))])
    return out, feats


def figures(df, out):
    style()
    reg = {}
    cb = out['class_balance']
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.bar([CLASS_NAMES[i] for i in cb.label], cb.n, color=[CLASS_COLORS[i] for i in cb.label])
    for i, (n, p) in enumerate(zip(cb.n, cb.pct)):
        ax.text(i, n, f'{fmt(n)}\n{pct(p, 100)}', ha='center', va='bottom')
    ax.set_ylabel('Varyant')
    save_figure(fig, FIGURES, '01_class_balance', reg, 'Sınıf dengesi', 'Birleşik pilot veri seti.')
    g = out['genes']
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    axes[0].hist(g.n, bins=np.logspace(0, np.log10(g.n.max() + 1), 30), color=SLATE)
    axes[0].set_xscale('log'); axes[0].set_xlabel('Gen başına varyant (log)'); axes[0].set_ylabel('Gen')
    cat = out['gene_categories']
    axes[1].bar(cat.category, cat.variants, color=[BLUE, ORANGE, SLATE][:len(cat)])
    axes[1].set_ylabel('Varyant'); axes[1].set_title('Genin sınıf bileşimine göre varyantlar', fontsize=10)
    save_figure(fig, FIGURES, '02_genes', reg, 'Gen başına dağılım', 'Tek sınıflı genler gene göre bölmede katlar arası dengesizlik yaratır.')
    sim = out['gene_split_simulation']
    fig, ax = plt.subplots(figsize=(7, 3.5))
    for name, color, off in (('Rastgele', SLATE, -.2), ('Gene göre', ORANGE, .2)):
        s = sim[sim.split == name]
        ax.bar(s.fold + off, s.pathogenic_pct, .4, color=color, label=name)
    ax.set_xlabel('Kat'); ax.set_ylabel('Patojenik %'); ax.legend()
    save_figure(fig, FIGURES, '03_split_balance', reg, 'Beş katlı bölmede patojenik oranı', 'Betimsel benzetim; model eğitimi yapılmadı.')
    st = out['stars_by_class']
    fig, ax = plt.subplots(figsize=(6, 3.5))
    x = np.arange(len(st))
    ax.bar(x - .2, st.get(0, 0), .4, color=BLUE, label='Benign')
    ax.bar(x + .2, st.get(1, 0), .4, color=ORANGE, label='Patojenik')
    ax.set_xticks(x, st.stars.astype(str)); ax.set_xlabel('Yıldız'); ax.set_yscale('log'); ax.legend()
    save_figure(fig, FIGURES, '04_stars', reg, 'İnceleme yıldızı', 'Logaritmik ölçek.')
    m = out['missing_by_class']
    m = m[m.missing_all > 0].head(30)
    fig, ax = plt.subplots(figsize=(8, max(4, .25 * len(m))))
    y = np.arange(len(m))
    ax.barh(y - .2, m.missing_benign, .4, color=BLUE, label='Benign')
    ax.barh(y + .2, m.missing_pathogenic, .4, color=ORANGE, label='Patojenik')
    ax.set_yticks(y, m.feature); ax.invert_yaxis(); ax.set_xlabel('Eksik %'); ax.legend()
    save_figure(fig, FIGURES, '05_missing_by_class', reg, 'Sınıfa göre eksiklik', 'En çok eksik 30 özellik.')
    feats = [c for c in KEY_DISTRIBUTIONS if c in df]
    fig, axes = plt.subplots(3, 3, figsize=(12, 9))
    for ax, c in zip(axes.flat, feats):
        for lbl in (0, 1):
            v = df.loc[df.label == lbl, c].dropna()
            if len(v) > 1:
                ax.hist(v, bins=40, density=True, alpha=.55, color=CLASS_COLORS[lbl], label=CLASS_NAMES[lbl])
        ax.set_title(c, fontsize=10)
    axes.flat[0].legend()
    fig.tight_layout()
    save_figure(fig, FIGURES, '06_distributions', reg, 'Sınıfa göre özellik dağılımları', 'Yoğunluk histogramları; eksik değerler çıkarıldı.')
    gb = out['gnomad_by_class'].set_index('af_bin')
    order = ['gnomAD’de yok', 'AF yok (AN=0)', 'AC=0', '<1e-4', '1e-4–1e-2', '1e-2–5e-2', '≥%5 (BA1)']
    gb = gb.reindex([o for o in order if o in gb.index])
    share = gb.div(gb.sum(axis=0), axis=1) * 100
    fig, ax = plt.subplots(figsize=(8, 3.8))
    x = np.arange(len(share))
    ax.bar(x - .2, share.get(0, 0), .4, color=BLUE, label='Benign')
    ax.bar(x + .2, share.get(1, 0), .4, color=ORANGE, label='Patojenik')
    ax.set_xticks(x, share.index, rotation=20, ha='right'); ax.set_ylabel('Sınıf içi %'); ax.legend()
    save_figure(fig, FIGURES, '07_gnomad_by_class', reg, 'gnomAD frekans sınıfları', 'Her sınıf kendi toplamına bölündü.')
    corr = out['_corr']
    fig, ax = plt.subplots(figsize=(13, 11))
    sns.heatmap(corr, cmap='RdBu_r', center=0, vmin=-1, vmax=1, ax=ax, xticklabels=True, yticklabels=True, cbar_kws={'label': 'Spearman'})
    ax.tick_params(labelsize=6)
    save_figure(fig, FIGURES, '08_correlation', reg, 'Özellikler arası Spearman korelasyonu', 'En az %50 kapsamlı sayısal özellikler.')
    u = out['univariate_auc'].dropna(subset=['roc_auc'])
    u = u[(u.rankscore_of == '') & (u.coverage_pct >= 50)].head(35)
    colors = {'A · Biyolojik': BLUE, 'B · Popülasyon': '#3f7d4e', 'C · Hazır tahminci': ORANGE}
    fig, ax = plt.subplots(figsize=(8, 9))
    ax.barh(u.feature, u.roc_auc_oriented, color=[colors[g] for g in u.group])
    ax.invert_yaxis(); ax.set_xlim(.5, 1); ax.set_xlabel('Yönlendirilmiş ROC-AUC (betimsel, kapsam ≥ %50)')
    for gname, col in colors.items():
        ax.barh([], [], color=col, label=gname)
    ax.legend(loc='lower right')
    save_figure(fig, FIGURES, '09_univariate_auc', reg, 'Tek değişkenli ayırt edicilik', 'İlk 35 özellik; model değil, tek özelliğin sıralama gücü.')
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    sns.heatmap(np.log10(out['_aa_n'].replace(0, np.nan)), cmap='Greys', ax=axes[0], cbar_kws={'label': 'log10 varyant'})
    axes[0].set_xlabel('Alternatif amino asit'); axes[0].set_ylabel('Referans amino asit')
    sns.heatmap(out['_aa_p'] * 100, cmap='OrRd', ax=axes[1], vmin=0, vmax=100, cbar_kws={'label': 'Patojenik %'})
    axes[1].set_xlabel('Alternatif amino asit'); axes[1].set_ylabel('')
    save_figure(fig, FIGURES, '10_aa_matrix', reg, 'Amino asit değişim matrisi', 'Sol: varyant sayısı; sağ: patojenik oranı. Tek nükleotit değişimiyle oluşamayan hücreler boştur.')
    fig, ax = plt.subplots(figsize=(7, 3.8))
    for lbl in (0, 1):
        ax.hist(df.loc[df.label == lbl, 'aa_volume_diff'].dropna(), bins=40, density=True, alpha=.55,
                color=CLASS_COLORS[lbl], label=CLASS_NAMES[lbl])
    ax.set_xlabel('Hacim farkı ALT − REF (Å³)'); ax.legend()
    save_figure(fig, FIGURES, '11_aa_volume', reg, 'Amino asit hacim farkı', 'Hacimler: Zamyatnin 1972.')
    return reg


def report(df, out, reg, feats, resources):
    cb = out['class_balance'].set_index('label').n
    n0, n1 = int(cb.get(0, 0)), int(cb.get(1, 0))
    gc = out['gene_categories'].set_index('category')
    sim = out['gene_split_simulation']
    span = lambda s: (s.pathogenic_pct.min(), s.pathogenic_pct.max())
    gmin, gmax = span(sim[sim.split == 'Gene göre'])
    rmin, rmax = span(sim[sim.split == 'Rastgele'])
    u = out['univariate_auc'].dropna(subset=['roc_auc'])
    u = u[(u.rankscore_of == '') & (u.coverage_pct >= 50)]
    top = u.head(8)
    bio = u[u.group == 'A · Biyolojik'].head(3)
    full = out['univariate_auc'].dropna(subset=['roc_auc'])
    pop = full[full.group == 'B · Popülasyon'].head(2)
    hc = out['high_correlations']
    lk = out['leakage']
    ba1 = out['ba1_by_class'].iloc[0]
    temporal = out['temporal_auc']
    vb = out['aa_volume_by_class'].set_index('label')
    fu = out['univariate_auc'].set_index('feature')
    gp = float(fu.loc['gnomad_present', 'roc_auc_oriented']) if 'gnomad_present' in fu.index else float('nan')
    gaf = float(fu.loc['gnomad_af', 'roc_auc_oriented']) if 'gnomad_af' in fu.index else float('nan')
    fig = lambda name: f"![{reg[name]['title']}](../../figures/integrated/{name}.png)\n\n{reg[name]['note']}\n" if name in reg else ''
    tbl = lambda name: f"[{name}.csv](../../tables/integrated/{name}.csv)"
    gene_line = ', '.join(f"{k}: {fmt(int(r.genes))} gen / {fmt(int(r.variants))} varyant" for k, r in gc.iterrows())
    L = ['# Birleşik veri analizi raporu · Aşama 05', '', '## Yöntem özeti', '',
         f"- **Ne yapıldı:** Aşama 04’te oluşturulan birleşik kromozom 22 pilot tablosu ({fmt(len(df))} missense varyant, {len(feats)} sayısal özellik) model eğitimi yapılmadan incelendi. Sınıf dengesi, gen dağılımı, yıldız düzeyi, sınıf bazında eksiklik, sınıfa göre özellik dağılımları, özellikler arası korelasyon, tek değişkenli ayırt edicilik (ROC-AUC/PR-AUC), amino asit değişimleri ve veri sızıntısı riski değerlendirildi.",
         '- **Neden yapıldı:** Modelleme öncesinde hangi özelliklerin bilgi taşıdığı, hangilerinin birbirini tekrar ettiği, eksikliğin sınıfa bağlı olup olmadığı ve hangi hazır skorların ClinVar etiketlerini dolaylı olarak “bildiği” belirlenmelidir. Aksi hâlde model başarısı olduğundan yüksek görünür (sızıntı/döngüsellik).',
         f"- **Ne bulundu:** Veri seti dengesizdir (benign {fmt(n0)}, patojenik {fmt(n1)}; patojenik payı {pct(n1, n0 + n1)}). Genlerin çoğu tek sınıflıdır, ancak varyantların çoğu iki sınıflı genlerdedir ({gene_line}). En yüksek tek değişkenli AUC’ler hazır tahmincilerdedir; ilk sıradaki {top.iloc[0].feature} ({dec(top.iloc[0].roc_auc_oriented)}). Biyolojik özelliklerden en güçlüsü {bio.iloc[0].feature if len(bio) else '—'} ({dec(bio.iloc[0].roc_auc_oriented) if len(bio) else '—'}), popülasyon özelliklerinden {pop.iloc[0].feature if len(pop) else '—'} ({dec(pop.iloc[0].roc_auc_oriented) if len(pop) else '—'}; kapsam %{dec(pop.iloc[0].coverage_pct, 1) if len(pop) else '—'}, yalnız gnomAD’de bulunan varyantlarda). |ρ|≥0,8 olan {fmt(len(hc))} özellik çifti vardır.",
         f"- **Alınan kararlar:** AUC’ler yalnız betimseldir; model değerlendirmesi değildir. Klinik veriyle eğitilmiş {fmt(int((lk.risk == 'Yüksek').sum()))} araç “yüksek sızıntı riski” olarak işaretlendi ve ana modelden çıkarılması önerildi. gnomAD AF için BA1 döngüselliği nedeniyle duyarlılık analizi önerildi. Rankscore ile ham skor çiftlerinden korelasyon analizinde yalnız ham skor tutuldu.", '',
         '## 1. Veri seti', '',
         f"`data/processed/pilot_chr22_integrated.parquet`, SHA-256 `{sha(INTEGRATED)[:16]}…`. {fmt(len(df))} satır, {df.gene.nunique()} gen. Özellik grupları: A biyolojik (korunmuşluk, amino asit hacmi), B popülasyon (gnomAD v4.1.1), C hazır tahminciler (dbNSFP 4.1a).", '',
         '## 2. Sınıf dengesi', '', f"Benign {fmt(n0)} ({pct(n0, n0 + n1)}), patojenik {fmt(n1)} ({pct(n1, n0 + n1)}). Dengesizlik nedeniyle model aşamasında PR-AUC ve sınıf ağırlıklandırma önerilir. {tbl('class_balance')}", '', fig('01_class_balance'),
         '## 3. Genlere göre dağılım ve gene göre bölmeye etkisi', '',
         f"Gen kategorileri: {gene_line}. Tek sınıflı genler, gene göre bölmede bazı katların patojenik varyant bakımından fakir kalmasına yol açar. Basit bir beş katlı gen gruplu benzetimde katların patojenik oranı %{dec(gmin, 1)}–%{dec(gmax, 1)} arasında, rastgele bölmede %{dec(rmin, 1)}–%{dec(rmax, 1)} arasında değişti. Bu nedenle gene göre bölmede sınıf oranını koruyan gruplu katlama (StratifiedGroupKFold benzeri) önerilir. Ayrıca bir genin tüm varyantlarının aynı sınıfta olması, gen kimliğini dolaylı olarak öğrenen özellikleri (gen düzeyi skorlar) rastgele bölmede avantajlı kılar; araştırma sorusundaki rastgele ve gen bazlı karşılaştırmanın gerekçesi budur. {tbl('genes')} · {tbl('gene_categories')} · {tbl('gene_split_simulation')}", '',
         fig('02_genes'), fig('03_split_balance'),
         '## 4. İnceleme yıldızı', '', f"Yıldız dağılımı sınıfa göre verilmiştir. {tbl('stars_by_class')}", '', fig('04_stars'),
         '## 5. Sınıf bazında eksiklik', '',
         f"Eksiklik sınıfa göre farklıysa, eksik olma durumu kendisi bir sinyal hâline gelir ve dikkatsiz doldurma sızıntıya yol açar. gnomAD’de bulunmama oranı benign sınıfta {pct(int((~df.in_gnomad & (df.label == 0)).sum()), n0)}, patojenik sınıfta {pct(int((~df.in_gnomad & (df.label == 1)).sum()), n1)}. Bu beklenen biyolojik bir durumdur (patojenik varyantlar çok nadirdir); ancak modelde “eksik” bilgisinin açık bir bayrakla verilmesi gerekir. Hazır tahmincilerin çoğunda eksiklik %20’nin altındadır. İstisnalar LINSIGHT (neredeyse tamamen eksik), MutPred (benign sınıfta belirgin biçimde daha fazla eksik, sınıfa bağlı eksiklik), MPC ve MutationAssessor’dür (%20–30). " + tbl('missing_by_class'), '', fig('05_missing_by_class'),
         '## 6. Sınıfa göre özellik dağılımları', '', 'Korunmuşluk skorları, gnomAD AF ve hazır tahmincilerin sınıf dağılımları aşağıdadır.', '', fig('06_distributions'),
         '## 7. gnomAD frekansı ve sınıf', '',
         f"BA1 ölçütünü (AF veya faf95max ≥ %5) sağlayan benign {fmt(int(ba1.benign))}, patojenik {fmt(int(ba1.pathogenic))} varyant vardır. Yalnız gnomAD’de bulunma bilgisi (0/1) tek başına {dec(gp)} AUC verir. AF değerinin AUC’si ({dec(gaf)}) yalnız gnomAD’de bulunan varyantlarda hesaplandığı için bu iki değer birlikte okunmalıdır. {tbl('gnomad_by_class')} · {tbl('ba1_by_class')}", '', fig('07_gnomad_by_class'),
         '## 8. Özellikler arası korelasyon', '',
         f"En az %50 kapsamlı özelliklerde Spearman korelasyonu hesaplandı. |ρ|≥0,8 olan {fmt(len(hc))} çift bulundu. En yüksek çiftler: " + '; '.join(f"{r.x}–{r.y} ({dec(r.spearman, 2)})" for r in hc.head(6).itertuples()) + f". Yüksek korelasyonlu çiftlerden biri model aşamasında elenebilir veya gruplu önem analizi yapılabilir. {tbl('high_correlations')}", '', fig('08_correlation'),
         '## 9. Tek değişkenli ayırt edicilik', '',
         'Her özellik için, eksik değerler çıkarılarak ROC-AUC ve PR-AUC hesaplandı. AUC < 0,5 olan özelliklerde yön ters çevrildi (ör. SIFT’te düşük skor zararlıdır). Bu değerler model başarısı değildir; yalnız tek bir özelliğin sınıfları sıralama gücünü betimler. Tabloda kapsamı en az %50 olan özellikler gösterildi; ham skoru bulunan rankscore sütunları (aynı sıralama) tekrar etmemek için gösterilmedi. Tam liste CSV dosyasındadır. PR-AUC için rastgele tahmin düzeyi, patojenik payına eşittir.', '',
         '| Özellik | Grup | Kapsam % | ROC-AUC | PR-AUC | Sızıntı riski |', '|---|---|---:|---:|---:|---|']
    for r in u.head(15).itertuples():
        L.append(f"| {r.feature} | {r.group} | {dec(r.coverage_pct, 1)} | {dec(r.roc_auc_oriented)} | {dec(r.pr_auc_oriented)} | {r.leakage_risk or '—'} |")
    L += ['', tbl('univariate_auc'), '', fig('09_univariate_auc'),
          '## 10. Amino asit değişimleri', '',
          f"Referans ve alternatif amino asit matrisi ile hacim farkı (Zamyatnin 1972) incelendi. Mutlak hacim farkının ortalaması benign {dec(vb.loc[0, 'mean'], 1) if 0 in vb.index else '—'} Å³, patojenik {dec(vb.loc[1, 'mean'], 1) if 1 in vb.index else '—'} Å³. Hacim tablosu kaynağıyla birlikte kodda ve {tbl('aa_volume_table')} dosyasındadır. {tbl('aa_substitutions')} · {tbl('aa_volume_by_class')}", '',
          fig('10_aa_matrix'), fig('11_aa_volume'),
          '## 11. Veri sızıntısı ve döngüsellik', '',
          'Bazı hazır tahminciler ClinVar ya da HGMD gibi klinik veritabanlarındaki etiketlerle eğitilmiştir. Aynı varyantlar bu çalışmanın ClinVar etiketlerinde de yer aldığından, bu skorlar etiketi kısmen “ezberlemiş” olabilir. Ayrıca ClinVar’daki bazı benign etiketler, ACMG BA1 ölçütü gereği yüksek popülasyon frekansına (AF ≥ %5) dayanarak verilmiştir; bu da AF özelliği ile etiket arasında döngüsellik yaratır.', '',
          '| Araç | Klinik eğitim verisi | AF girdisi | Risk | Pilotta en yüksek AUC (kapsam ≥ %50) | Öneri |', '|---|---|---|---|---:|---|']
    for r in lk.itertuples():
        L.append(f"| {r.tool} | {r.clinical_training} | {r.af_input} | {r.risk} | {dec(r.max_oriented_auc_in_pilot)} | {r.recommendation} |")
    if len(temporal):
        L += ['', 'Zamansal bir yaklaşık denetim olarak, ClinVar son değerlendirme tarihi 2021 öncesi ve sonrası olan varyantlarda AUC karşılaştırıldı. Hazır skorların eğitim verileri 2020 ve öncesine aittir; tarih sonrası varyantlarda AUC düşüşü sızıntı belirtisi olarak yorumlanabilir. Son değerlendirme tarihi ilk gönderim tarihi olmadığından bu yalnız bir yaklaşık göstergedir. Hazır skorlarda belirgin bir düşüş görülmedi. gnomAD AF’nin AUC’sinin yeni değerlendirmelerde düşmesi, eski benign sınıflandırmaların frekansa (BA1/BS1) daha fazla dayanmış olabileceğini düşündürür. Ancak 2021 öncesi grup küçüktür; bu bulgu kesin bir sonuç olarak yorumlanmamalıdır.', '',
              '| Özellik | AUC (<2021) | AUC (≥2021) |', '|---|---:|---:|']
        for r in temporal.itertuples():
            L.append(f"| {r.feature} | {dec(r.auc_last_evaluated_before_2021)} | {dec(r.auc_last_evaluated_2021_or_later)} |")
        L += ['', f"n(<2021) = {fmt(int(temporal.n_before.iloc[0]))}, n(≥2021) = {fmt(int(temporal.n_after.iloc[0]))}. {tbl('temporal_auc')} · {tbl('leakage')}"]
    L += ['', '## 12. Sonraki aşama için öneriler', '',
          '- Ana model özellikleri: A grubu (korunmuşluk, amino asit) + B grubu (gnomAD v4.1.1) + düşük riskli C araçları. Yüksek riskli araçlar yalnız karşılaştırma deneyinde kullanılmalı.',
          '- Gene göre bölmede sınıf oranını koruyan gruplu katlama; rastgele bölme ile yan yana raporlama.',
          '- gnomAD AF eksikliği için açık “gnomAD’de yok” bayrağı; BA1 varyantları çıkarılmış duyarlılık analizi.',
          '- Dengesiz sınıflar nedeniyle birincil ölçüt PR-AUC, ek olarak ROC-AUC ve MCC.', '',
          '## 13. Sınırlılıklar', '',
          '- Yalnız kromozom 22 pilotu; gen sayısı sınırlıdır ve sonuçlar tüm genoma genellenemez.',
          '- Sızıntı tablosu yayınlanmış eğitim verisi tanımlarına dayanır; araçların eğitim kümeleriyle varyant düzeyinde kesişim ölçülmedi.',
          '- Tek değişkenli AUC’ler etkileşimleri ve eksik değer örüntüsünü yansıtmaz.', '',
          '## 14. Performans', '',
          f"Süre {dec(resources['runtime_seconds'], 1)} sn, en yüksek örneklenen bellek {fmt(resources['peak_sampled_rss_bytes'] // 1024**2)} MiB.", '',
          '## 15. Kaynakça', '',
          '- Zamyatnin AA. Protein volume in solution. Prog Biophys Mol Biol 1972;24:107–123. https://doi.org/10.1016/0079-6107(72)90005-3',
          '- Grimm DG ve ark. The evaluation of tools used to predict the impact of missense variants is hindered by two types of circularity. Hum Mutat 2015;36:513–523. https://doi.org/10.1002/humu.22768',
          '- Richards S. ve ark. ACMG/AMP standartları. Genet Med 2015. https://doi.org/10.1038/gim.2015.30',
          '- Liu X. ve ark. dbNSFP v4. Genome Med 2020. https://doi.org/10.1186/s13073-020-00803-9', '']
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text('\n'.join(L), encoding='utf-8')


def main():
    LOGS.mkdir(exist_ok=True)
    logging.basicConfig(filename=LOGS/'integrated_eda.log', encoding='utf-8', level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')
    with ResourceMonitor(LOGS/'integrated_eda_checkpoint.json') as monitor:
        df = load()
        out, feats = analyse(df)
        for name, frame in out.items():
            if not name.startswith('_'):
                write_table(frame, TABLES, name)
        reg = figures(df, out)
    resources = monitor.results(ROOT)
    report(df, out, reg, feats, resources)
    u = out['univariate_auc']
    metrics = dict(stage='05', input=dict(path=INTEGRATED.relative_to(ROOT).as_posix(), sha256=sha(INTEGRATED), rows=len(df)),
                   features=len(feats), class_counts=df.label.value_counts().to_dict(),
                   gene_categories=out['gene_categories'].to_dict('records'),
                   top_univariate=u.head(10)[['feature', 'roc_auc_oriented', 'pr_auc_oriented']].to_dict('records'),
                   high_correlation_pairs=len(out['high_correlations']), figures=reg, resources=resources)
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(MANIFEST, metrics)
    return metrics


if __name__ == '__main__':
    main()
