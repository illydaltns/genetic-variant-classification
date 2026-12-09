"""Stage 03: independent exploratory analysis of gnomAD v4.1.1 exomes chromosome 22."""
import json
import logging
import time

import duckdb
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .clinvar_io import ROOT, sha, sql_string
from .gnomad_io import CONFIG, LOGS, PARQUET, POPULATIONS, ingest, source
from .stage_common import BLUE, ORANGE, SLATE, GREEN, dec, fmt, pct, save_figure, style, write_table
from ..utils.resource_monitor import ResourceMonitor, atomic_json

TABLES = ROOT/'reports/tables/gnomad'
FIGURES = ROOT/'reports/figures/gnomad'
REPORT = ROOT/'reports/eda/gnomad/GNOMAD_ON_ANALIZ_RAPORU.md'
MANIFEST = ROOT/'reports/manifests/gnomad_chr22_metrics.json'
DBNSFP_CACHE = ROOT/'logs/dbnsfp_chr22_source.parquet'
DBNSFP_MISSENSE = ROOT/'data/interim/dbnsfp/dbnsfp_chr22_missense_candidates.parquet'
POP_NAMES = {'afr': 'Afrika/Afrika kökenli Amerikalı', 'amr': 'Karışık Amerika', 'asj': 'Aşkenaz Yahudi',
             'eas': 'Doğu Asya', 'fin': 'Fin', 'mid': 'Orta Doğu', 'nfe': 'Fin dışı Avrupa',
             'remaining': 'Diğer/kalan', 'sas': 'Güney Asya'}
AF_BIN_SQL = """CASE WHEN af IS NULL THEN '1 · AF yok (AN=0)'
    WHEN ac = 0 OR af = 0 THEN '2 · AC=0 (gözlenmedi)'
    WHEN af < 1e-4 THEN '3 · Ultra nadir (<1e-4)'
    WHEN af < 1e-2 THEN '4 · Nadir (1e-4–1e-2)'
    ELSE '5 · Yaygın (≥1e-2)' END"""


def connect():
    db = duckdb.connect()
    db.execute("SET memory_limit='4GB'")
    db.execute("SET threads=4")
    db.execute(f"SET temp_directory={sql_string(LOGS/'gnomad-spill')}")
    db.execute(f"CREATE VIEW g AS SELECT * FROM read_parquet({sql_string(PARQUET)})")
    return db


def q(db, sql):
    return db.execute(sql).df()


def tables(db):
    out = {}
    out['overview'] = q(db, """SELECT count(*) allele_records, count(DISTINCT variant_key) unique_keys,
        count(DISTINCT pos) positions, count(*) FILTER (WHERE is_snv) snv,
        count(*) FILTER (WHERE NOT is_snv) non_snv,
        count(*) FILTER (WHERE row_alt_count > 1) split_from_multiallelic_rows,
        count(*) FILTER (WHERE n_alt_alleles > 1) originally_multiallelic_site,
        count(*) FILTER (WHERE filter = 'PASS') pass, count(*) FILTER (WHERE is_snv AND filter='PASS') pass_snv,
        max(an) max_an FROM g""")
    out['allele_types'] = q(db, """SELECT coalesce(allele_type,'yok') allele_type, count(*) n,
        count(*) FILTER (WHERE filter='PASS') pass FROM g GROUP BY 1 ORDER BY n DESC""")
    out['filter_values'] = q(db, """SELECT filter, count(*) n, 100.0*count(*)/sum(count(*)) OVER () pct
        FROM g GROUP BY 1 ORDER BY n DESC""")
    out['filter_components'] = q(db, """SELECT component, count(*) n, 100.0*count(*)/(SELECT count(*) FROM g) pct_of_alleles
        FROM (SELECT unnest(string_split(filter, ';')) component FROM g) GROUP BY 1 ORDER BY n DESC""")
    out['af_bins'] = q(db, f"""SELECT {AF_BIN_SQL} af_bin, count(*) all_alleles,
        count(*) FILTER (WHERE is_snv) snv, count(*) FILTER (WHERE filter='PASS') pass,
        count(*) FILTER (WHERE is_snv AND filter='PASS') pass_snv FROM g GROUP BY 1 ORDER BY 1""")
    out['af_log_hist'] = q(db, """SELECT floor(log10(af)*4)/4 log10_af_bin, count(*) n,
        count(*) FILTER (WHERE filter='PASS') pass FROM g WHERE af > 0 AND is_snv GROUP BY 1 ORDER BY 1""")
    max_an = int(out['overview'].max_an[0])
    out['an_coverage'] = q(db, f"""SELECT CASE WHEN an IS NULL THEN 'yok' WHEN an = 0 THEN '0'
          WHEN an < {max_an}*0.25 THEN '<%25' WHEN an < {max_an}*0.5 THEN '%25–50'
          WHEN an < {max_an}*0.8 THEN '%50–80' ELSE '≥%80' END an_fraction_of_max,
        count(*) n, count(*) FILTER (WHERE filter='PASS') pass FROM g GROUP BY 1 ORDER BY 1""")
    out['an_quantiles'] = q(db, """SELECT quantile_cont(an, [0.01,0.05,0.25,0.5,0.75,0.95,0.99]) q,
        min(an) min_an, max(an) max_an, avg(an) mean_an FROM g""")
    fields = ['ac', 'an', 'af', 'nhomalt', 'grpmax', 'af_grpmax', 'faf95', 'fafmax_faf95_max',
              *[f'af_{p}' for p in POPULATIONS], 'allele_type', 'rsid']
    total = int(out['overview'].allele_records[0])
    rows = []
    for f in fields:
        n_missing = db.execute(f'SELECT count(*) FILTER (WHERE {f} IS NULL) FROM g').fetchone()[0]
        n_missing_pass = db.execute(f"SELECT count(*) FILTER (WHERE {f} IS NULL AND filter='PASS') FROM g").fetchone()[0]
        rows.append(dict(field=f, missing=n_missing, missing_pct=100*n_missing/total, missing_pass=n_missing_pass))
    out['missing'] = pd.DataFrame(rows)
    pop_rows = []
    for p in POPULATIONS:
        r = db.execute(f"""SELECT count(af_{p}), count(*) FILTER (WHERE af_{p} > 0), avg(af_{p}),
            quantile_cont(af_{p}, 0.5) FILTER (WHERE af_{p} > 0), count(*) FILTER (WHERE af_{p} >= 0.01),
            count(*) FILTER (WHERE af_{p} >= 0.05) FROM g WHERE is_snv AND filter='PASS'""").fetchone()
        pop_rows.append(dict(population=p, name=POP_NAMES[p], non_missing=r[0], af_positive=r[1], mean_af=r[2],
                             median_af_positive=r[3], af_ge_1pct=r[4], af_ge_5pct=r[5]))
    out['populations'] = pd.DataFrame(pop_rows)
    out['grpmax'] = q(db, """SELECT coalesce(grpmax,'yok') grpmax, count(*) n FROM g
        WHERE is_snv AND filter='PASS' GROUP BY 1 ORDER BY n DESC""")
    out['nhomalt'] = q(db, """SELECT CASE WHEN nhomalt IS NULL THEN 'yok' WHEN nhomalt=0 THEN '0'
        WHEN nhomalt=1 THEN '1' WHEN nhomalt<=10 THEN '2–10' WHEN nhomalt<=100 THEN '11–100' ELSE '>100' END nhomalt_bin,
        count(*) n FROM g WHERE is_snv AND filter='PASS' GROUP BY 1 ORDER BY 1""")
    out['faf_thresholds'] = q(db, """SELECT count(*) FILTER (WHERE fafmax_faf95_max >= 0.05) ba1_faf_ge_5pct,
        count(*) FILTER (WHERE af_grpmax >= 0.05) grpmax_af_ge_5pct,
        count(*) FILTER (WHERE fafmax_faf95_max >= 0.001) faf_ge_0_1pct,
        count(*) FILTER (WHERE fafmax_faf95_max IS NULL) faf_missing, count(*) pass_snv
        FROM g WHERE is_snv AND filter='PASS'""")
    out['region_flags'] = q(db, """SELECT count(*) FILTER (WHERE lcr) lcr, count(*) FILTER (WHERE segdup) segdup,
        count(*) FILTER (WHERE non_par) non_par, count(*) FILTER (WHERE was_mixed) was_mixed, count(*) total FROM g""")
    return out


def concordance(db):
    """gnomAD v2.1.1 exome AF carried by dbNSFP 4.1a versus independent v4.1.1 AF on dbNSFP missense keys."""
    if not (DBNSFP_CACHE.is_file() and DBNSFP_MISSENSE.is_file()):
        return None, None
    db.execute(f"""CREATE OR REPLACE TEMP TABLE v2 AS SELECT concat_ws(':', "#chr", "pos(1-based)", ref, alt) variant_key,
        any_value(try_cast(nullif("gnomAD_exomes_AF", '.') AS DOUBLE)) af_v2,
        any_value(try_cast(nullif("gnomAD_exomes_AN", '.') AS BIGINT)) an_v2
        FROM read_parquet({sql_string(DBNSFP_CACHE)}) GROUP BY 1""")
    db.execute(f"""CREATE OR REPLACE TEMP TABLE c AS SELECT m.variant_key, v2.af_v2, v2.an_v2,
        g.af af_v4, g.an an_v4, g.filter, g.variant_key IS NOT NULL in_v4
        FROM read_parquet({sql_string(DBNSFP_MISSENSE)}) m LEFT JOIN v2 USING (variant_key)
        LEFT JOIN g ON g.variant_key = m.variant_key""")
    presence = q(db, """SELECT CASE WHEN af_v2 IS NOT NULL AND in_v4 THEN 'v2.1 ve v4.1 kaydı'
          WHEN af_v2 IS NOT NULL THEN 'Yalnız v2.1 (dbNSFP)' WHEN in_v4 THEN 'Yalnız v4.1'
          ELSE 'İkisinde de yok' END category, count(*) n FROM c GROUP BY 1 ORDER BY n DESC""")
    both = q(db, """SELECT af_v2, af_v4, filter FROM c WHERE af_v2 > 0 AND af_v4 > 0""")
    stats = {}
    if len(both):
        lv2, lv4 = np.log10(both.af_v2), np.log10(both.af_v4)
        ratio = np.abs(lv4 - lv2)
        stats = dict(pairs=len(both), pearson_log10=float(np.corrcoef(lv2, lv4)[0, 1]),
                     spearman=float(both.af_v2.rank().corr(both.af_v4.rank())),
                     median_abs_log10_ratio=float(np.median(ratio)), within_2fold=float((ratio <= np.log10(2)).mean()),
                     pass_pairs=int((both['filter'] == 'PASS').sum()))
        bins = pd.cut(both.af_v2, [0, 1e-4, 1e-2, 1], labels=['<1e-4', '1e-4–1e-2', '≥1e-2'])
        by_bin = both.assign(bin=bins, within=ratio <= np.log10(2)).groupby('bin', observed=True).agg(
            pairs=('within', 'size'), within_2fold=('within', 'mean'),
            median_v2=('af_v2', 'median'), median_v4=('af_v4', 'median')).reset_index()
        stats['by_bin'] = by_bin.to_dict('records')
        sample = both.sample(min(len(both), 60000), random_state=2026)
        stats['_sample'] = sample
    common_rare = q(db, """SELECT count(*) FILTER (WHERE af_v2 >= 0.01 AND af_v4 < 0.01) v2_common_v4_not,
        count(*) FILTER (WHERE af_v4 >= 0.01 AND af_v2 < 0.01) v4_common_v2_not FROM c WHERE af_v2 IS NOT NULL AND af_v4 IS NOT NULL""")
    stats['class_switch'] = common_rare.iloc[0].to_dict()
    return presence, stats


def figures(out, conc):
    style()
    reg = {}
    f = out['filter_components'].head(8)
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.barh(f.component[::-1], f.n[::-1], color=BLUE)
    ax.set_xlabel('Alel kaydı (bir kayıt birden fazla filtre taşıyabilir)')
    save_figure(fig, FIGURES, '01_filter', reg, 'gnomAD FILTER bileşenleri',
                'PASS dışındaki kayıtlarda AC0 ve AS_VQSR baskındır.')
    a = out['af_bins']
    fig, ax = plt.subplots(figsize=(9, 4.2))
    x = np.arange(len(a))
    ax.bar(x - .2, a.snv, .4, label='Tüm SNV', color=SLATE)
    ax.bar(x + .2, a.pass_snv, .4, label='PASS SNV', color=BLUE)
    ax.set_xticks(x, [s.split(' · ')[1] for s in a.af_bin], rotation=15, ha='right')
    ax.set_ylabel('Alel sayısı')
    ax.legend()
    save_figure(fig, FIGURES, '02_af_bins', reg, 'Alel frekansı sınıfları',
                'Ultra nadir eşik 1e-4, nadir eşik 1e-2. AF yok: AN=0.')
    h = out['af_log_hist']
    fig, ax = plt.subplots(figsize=(9, 4))
    ax.bar(h.log10_af_bin, h.n, width=.24, color=SLATE, label='Tüm SNV')
    ax.bar(h.log10_af_bin, h['pass'], width=.24, color=BLUE, label='PASS SNV')
    for t in (-4, -2):
        ax.axvline(t, color=ORANGE, ls='--', lw=1)
    ax.set_yscale('log')
    ax.set_xlabel('log10(AF), AF>0')
    ax.set_ylabel('Alel sayısı (log)')
    ax.legend()
    save_figure(fig, FIGURES, '03_af_log_hist', reg, 'AF dağılımı (log ölçek)',
                'Kesikli çizgiler 1e-4 ve 1e-2 eşikleridir.')
    c = out['an_coverage']
    fig, ax = plt.subplots(figsize=(7, 3.8))
    ax.bar(c.an_fraction_of_max, c.n, color=SLATE, label='Tüm')
    ax.bar(c.an_fraction_of_max, c['pass'], color=BLUE, label='PASS')
    ax.set_xlabel('AN / en yüksek AN')
    ax.set_ylabel('Alel kaydı')
    ax.legend()
    save_figure(fig, FIGURES, '04_an_coverage', reg, 'AN kapsamı',
                'AN, genotiplenmiş alel sayısıdır; düşük AN düşük kapsamı gösterir.')
    p = out['populations']
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.bar(p.population, p.af_ge_1pct, color=BLUE, label='AF ≥ %1')
    ax.bar(p.population, p.af_ge_5pct, color=ORANGE, label='AF ≥ %5')
    ax.set_ylabel('PASS SNV sayısı')
    ax.legend()
    save_figure(fig, FIGURES, '05_population_af', reg, 'Popülasyonlara göre yaygın alel sayısı',
                'Her popülasyon kendi AF değeriyle değerlendirildi.')
    n = out['nhomalt']
    fig, ax = plt.subplots(figsize=(7, 3.8))
    ax.bar(n.nhomalt_bin, n.n, color=GREEN)
    ax.set_yscale('log')
    ax.set_ylabel('PASS SNV (log)')
    ax.set_xlabel('Homozigot alternatif birey sayısı')
    save_figure(fig, FIGURES, '06_nhomalt', reg, 'nhomalt dağılımı', 'PASS SNV kayıtları.')
    m = out['missing'].sort_values('missing_pct')
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.barh(m.field, m.missing_pct, color=SLATE)
    ax.set_xlabel('Eksik oranı (%)')
    save_figure(fig, FIGURES, '07_missing', reg, 'Alan eksiklikleri', 'VCF "." değerleri eksik sayıldı, 0 ile doldurulmadı.')
    if conc and conc[1] and '_sample' in conc[1]:
        s = conc[1]['_sample']
        fig, ax = plt.subplots(figsize=(5.5, 5))
        hb = ax.hexbin(np.log10(s.af_v2), np.log10(s.af_v4), gridsize=60, bins='log', cmap='Blues', mincnt=1)
        lim = [-6.5, 0]
        ax.plot(lim, lim, color=ORANGE, lw=1)
        ax.set_xlabel('log10 AF · gnomAD v2.1.1 (dbNSFP 4.1a)')
        ax.set_ylabel('log10 AF · gnomAD v4.1.1')
        fig.colorbar(hb, ax=ax, label='Varyant (log)')
        save_figure(fig, FIGURES, '08_v2_v4_concordance', reg, 'v2.1 ve v4.1 AF tutarlılığı',
                    'dbNSFP missense anahtarları; iki sürümde AF>0 olan çiftlerden sabit tohumlu örnek.')
    return reg


def report(out, conc, meta, ing, reg, resources):
    o = out['overview'].iloc[0]
    total = int(o.allele_records)
    fb = out['filter_components'].set_index('component').n
    ab = out['af_bins'].set_index('af_bin')
    pass_snv = int(o.pass_snv)
    def af(label, col='pass_snv'):
        match = [i for i in ab.index if i.startswith(label)]
        return int(ab.loc[match[0], col]) if match else 0
    ft = out['faf_thresholds'].iloc[0]
    rf = out['region_flags'].iloc[0]
    aq = out['an_quantiles'].iloc[0]
    pop = out['populations']
    fig = lambda name: f"![{reg[name]['title']}](../../figures/gnomad/{name}.png)\n\n{reg[name]['note']}\n" if name in reg else ''
    tbl = lambda name: f"[{name}.csv](../../tables/gnomad/{name}.csv)"
    lines = [
        '# gnomAD ön analiz raporu · Aşama 03', '',
        '## Yöntem özeti', '',
        f"- **Ne yapıldı:** gnomAD v{meta['version']} exome site VCF dosyasının kromozom 22 bölümü ({fmt(meta['bytes'])} bayt) resmi Google Cloud deposundan indirildi, SHA-256 ve MD5 ile doğrulandı ve diske açılmadan akış hâlinde okundu. Her alternatif alel ayrı bir kayıt olarak `data/interim/gnomad/gnomad_exomes_chr22.parquet` dosyasına yazıldı. Ardından FILTER, alel frekansı (AF), AN kapsamı, eksik alanlar, popülasyon AF değerleri ve nhomalt incelendi. Son olarak dbNSFP 4.1a içindeki eski gnomAD v2.1.1 frekanslarıyla karşılaştırma yapıldı.",
        '- **Neden yapıldı:** Popülasyon frekansı, patojenite sınıflandırmasında ayrı bir özellik grubudur (popülasyon grubu). dbNSFP 4.1a yalnızca 2018–2020 tarihli gnomAD v2.1.1 ve v3.0 frekanslarını taşır. Bağımsız ve güncel bir kaynak, hem daha büyük örneklem (yaklaşık 730 bin exome) sağlar hem de ClinVar’ın AF tabanlı benign etiketleme (ACMG BA1) döngüselliğinin ölçülmesine izin verir.',
        f"- **Ne bulundu:** {fmt(ing['vcf_rows'])} VCF satırından {fmt(total)} alel kaydı elde edildi; {fmt(int(o.snv))} kayıt SNV’dir. Yalnız {fmt(int(o['pass']))} kayıt ({pct(int(o['pass']), total)}) PASS filtresindedir. PASS SNV’lerin {pct(af('3'), pass_snv)} kadarı ultra nadirdir (AF<1e-4), yalnız {pct(af('5'), pass_snv)} kadarı yaygındır (AF≥%1).",
        '- **Alınan kararlar:** (1) Genomes yerine exomes kullanıldı. (2) Burak Kaya’nın pilot betiğiyle aynı sürüm (v4.1.1) seçildi. (3) Çok alelli satırlar alellere ayrıldı. (4) Eksik AF sıfır yapılmadı. (5) FILTER bilgisi silinmeden saklandı; PASS kısıtı entegrasyon aşamasında bayrak olarak kullanılacaktır. Alternatifler ve gerekçeler 13. bölümde ve `docs/ASAMA_03_05_KARARLAR.md` dosyasında verilmiştir.', '',
        '## 1. Amaç ve kapsam', '',
        'Bu aşamada gnomAD, ClinVar ve dbNSFP’den bağımsız bir popülasyon frekansı kaynağı olarak tek başına incelendi. Model eğitimi yapılmadı. Kapsam GRCh38 kromozom 22 ile sınırlıdır ve önceki aşamaların pilot kapsamıyla aynıdır.', '',
        '## 2. Kaynak, sürüm ve bütünlük', '',
        f"- Dosya: `{meta['path']}`, sürüm {meta['version']}, GRCh38. [Resmi adres]({meta['url']})",
        f"- Boyut {fmt(meta['bytes'])} bayt. SHA-256 `{meta['sha256']}`. Google Cloud MD5 `{meta['md5']}` eşleşti.",
        f"- gnomAD genomes v4.1 kromozom 22 dosyası {fmt(meta['genomes_alternative']['bytes'])} bayttır. Missense varyantlar kodlayan bölgede yer aldığı ve exome örneklemi daha büyük olduğu için genomes bu pilotta kullanılmadı.",
        '- Lisans: gnomAD verileri kısıtlamasız kullanım için yayımlanır (CC0 1.0). Ham dosya depoya eklenmedi; `configs/gnomad_source.json` ile yeniden indirilir.', '',
        '## 3. Veri işleme yöntemi', '',
        f"BGZF blok başlıkları okunarak {fmt(ing['bgzf_blocks'])} sıkıştırılmış blok belirlendi ve bloklar {fmt(ing['groups'])} gruba bölündü. Gruplar {ing['workers']} işlemde paralel çözüldü. Bir satır iki grubun sınırına denk geldiğinde satırı önceki grup tamamladı, sonraki grup atladı; böylece her VCF satırı tam bir kez okundu. Bu durum, alel kayıtlarının VCF satırlarındaki ALT sayısıyla uzlaştırılmasıyla doğrulandı. INFO alanından yalnız gerekli anahtarlar (AC, AN, AF, nhomalt, grpmax, AF_grpmax, faf95, faf99, fafmax_faf95_max, dokuz popülasyon AF’si, allele_type, lcr/segdup) okundu. Anahtar `kromozom:pozisyon:REF:ALT` biçimindedir; `chr` öneki kaldırıldı ve ClinVar ile dbNSFP anahtarlarıyla aynı biçim kullanıldı.", '',
        '## 4. Genel sayılar', '',
        f"- VCF satırı {fmt(ing['vcf_rows'])}, alel kaydı {fmt(total)}, benzersiz anahtar {fmt(int(o.unique_keys))}, benzersiz pozisyon {fmt(int(o.positions))}.",
        f"- SNV {fmt(int(o.snv))} ({pct(int(o.snv), total)}), SNV dışı (indel ve karmaşık) {fmt(int(o.non_snv))}.",
        f"- Dosyada çok alelli satırdan ayrılan kayıt sayısı {fmt(int(o.split_from_multiallelic_rows))}. gnomAD v4 site VCF’i alelleri önceden ayrı satırlara yazmıştır. Aynı pozisyonda birden fazla alternatif alel bulunan sitelere ait alel kaydı (`n_alt_alleles>1`) {fmt(int(o.originally_multiallelic_site))}.",
        f"- Tekrar eden anahtar {fmt(total - int(o.unique_keys))}. {tbl('overview')} · {tbl('allele_types')}", '',
        '## 5. FILTER dağılımı', '',
        f"PASS {fmt(int(fb.get('PASS', 0)))}, AC0 {fmt(int(fb.get('AC0', 0)))} (yüksek kaliteli genotipte alel gözlenmedi), AS_VQSR {fmt(int(fb.get('AS_VQSR', 0)))} (alel bazlı kalite modeli başarısız). AC0, alelin yüksek kaliteli genotiplerde hiç gözlenmediğini gösterir; bu kayıtlardaki AF=0, düşük kaliteli çağrılardan gelen bir kaydın işaretidir ve gerçek popülasyon frekansıyla aynı anlamı taşımaz. Bu nedenle FILTER bilgisi entegrasyonda saklanır. {tbl('filter_values')} · {tbl('filter_components')}", '',
        fig('01_filter'),
        '## 6. Alel frekansı dağılımı', '',
        f"PASS SNV’lerde: AF yok {fmt(af('1'))}, AC=0 {fmt(af('2'))}, ultra nadir (<1e-4) {fmt(af('3'))}, nadir (1e-4–1e-2) {fmt(af('4'))}, yaygın (≥%1) {fmt(af('5'))}. Dağılım, büyük örneklemli exome verisinde beklendiği gibi ultra nadir alellerde yoğunlaşmaktadır. {tbl('af_bins')} · {tbl('af_log_hist')}", '',
        fig('02_af_bins'), fig('03_af_log_hist'),
        '## 7. AN kapsamı', '',
        f"En yüksek AN {fmt(int(o.max_an))} (yaklaşık {fmt(int(o.max_an) // 2)} birey). AN medyanı {fmt(float(aq.q[3]))}, %5 yüzdeliği {fmt(float(aq.q[1]))}. Düşük AN, o konumda az sayıda bireyin yeterli kalitede genotiplendiğini gösterir; bu kayıtlarda AF belirsizliği yüksektir. {tbl('an_coverage')} · {tbl('an_quantiles')}", '',
        fig('04_an_coverage'),
        '## 8. Eksik alanlar', '',
        'VCF içinde `.` değerleri eksik olarak saklandı ve sıfırla doldurulmadı. AN=0 olan konumlarda AF tanımsızdır. Popülasyon AF eksikliği, o popülasyonda AN=0 olmasından kaynaklanır. ' + tbl('missing'), '',
        fig('07_missing'),
        '## 9. Popülasyon frekansları', '',
        'PASS SNV’lerde popülasyon başına AF ≥ %1 olan alel sayısı: ' + ', '.join(f"{r.population} {fmt(int(r.af_ge_1pct))}" for r in pop.itertuples()) + '. grpmax, frekansın en yüksek olduğu popülasyonu gösterir. ' + tbl('populations') + ' · ' + tbl('grpmax'), '',
        fig('05_population_af'),
        '## 10. Homozigotluk ve filtreleme frekansı', '',
        f"nhomalt, alternatif alel için homozigot birey sayısıdır; ağır erken başlangıçlı hastalıklarda yüksek nhomalt, benign yönde kanıt olarak yorumlanır. PASS SNV’lerde fafmax_faf95_max ≥ %5 (ACMG BA1 eşiği) olan alel {fmt(int(ft.ba1_faf_ge_5pct))}, ≥ %0,1 olan {fmt(int(ft.faf_ge_0_1pct))}. Bu alanlar 05. aşamada döngüsellik riski bakımından değerlendirilir. {tbl('nhomalt')} · {tbl('faf_thresholds')}", '',
        fig('06_nhomalt'),
        '## 11. Bölgesel bayraklar', '',
        f"Düşük karmaşıklık (lcr) {fmt(int(rf.lcr))}, segmental duplikasyon (segdup) {fmt(int(rf.segdup))}. Bu bölgelerde hizalama ve genotipleme hatası olasılığı yüksektir. {tbl('region_flags')}", '',
    ]
    if conc and conc[0] is not None:
        pres, st = conc
        lines += ['## 12. dbNSFP 4.1a (gnomAD v2.1.1) ile v4.1.1 AF tutarlılığı', '',
                  'dbNSFP 4.1a missense anahtarları, dbNSFP’nin taşıdığı `gnomAD_exomes_AF` (v2.1.1, GRCh38’e taşınmış) ve bağımsız v4.1.1 AF değerleri karşılaştırıldı.', '']
        lines += [f"- {r.category}: {fmt(int(r.n))}" for r in pres.itertuples()]
        if st.get('pairs'):
            lines += ['', f"İki sürümde AF>0 olan {fmt(st['pairs'])} çiftte log10 AF Pearson katsayısı {dec(st['pearson_log10'])}, Spearman {dec(st['spearman'])}. Mutlak log10 oran medyanı {dec(st['median_abs_log10_ratio'])}; çiftlerin {pct(st['within_2fold'], 1)} kadarı iki kat fark içindedir. v2.1’de yaygın (≥%1) olup v4.1’de yaygın olmayan alel {fmt(int(st['class_switch']['v2_common_v4_not']))}, tersi {fmt(int(st['class_switch']['v4_common_v2_not']))}. Ultra nadir alellerde uyum daha düşüktür; bu durum örnek boyutundaki büyük farkın (v2.1 yaklaşık 125 bin, v4.1 yaklaşık 730 bin exome) beklenen sonucudur. [dbnsfp_v2_v4_presence.csv](../../tables/gnomad/dbnsfp_v2_v4_presence.csv) · [dbnsfp_v2_v4_concordance.csv](../../tables/gnomad/dbnsfp_v2_v4_concordance.csv)", '']
        lines.append(fig('08_v2_v4_concordance'))
    lines += ['## 13. Yöntemsel kararlar ve alternatifler', '',
              '- **Exomes / genomes:** Exomes seçildi. Alternatif genomes (8,7 GB, yaklaşık 76 bin genom) kodlayan bölgede daha az bireyle daha düşük çözünürlük verir ve indirme maliyeti yüksektir. İleride iki kaynağın birleşik frekansı ayrı bir duyarlılık analizi olarak eklenebilir.',
              '- **Sürüm v4.1.1:** v4.1 ile aynı veri kümesinin düzeltilmiş yayınıdır ve takımdaki gnomAD pilotuyla tutarlıdır.',
              '- **FILTER:** Kayıtlar silinmedi. Alternatif olarak yalnız PASS kayıtlarının tutulması, AC0/AS_VQSR bilgisini kaybettirir. Model aşamasında yalnız PASS kayıtların AF değerini kullanma seçeneği bayrakla korunur.',
              '- **Eksik AF:** Sıfır yapılmadı. gnomAD’de bulunmayan bir varyantın AF değeri “bilinmiyor”dur. Bu değer, kapsam dışı ya da gerçekten gözlenmemiş anlamına gelebilir. Bu ayrım `in_gnomad` bayrağıyla korunur.',
              '- **Paralel okuma:** Tek işlemle okuma, bu bilgisayarda birkaç kat daha uzun sürerdi; sonuç aynıdır (birim testle denetlendi).', '',
              '## 14. Sınırlılıklar', '',
              '- Yalnız kromozom 22 incelendi. gnomAD v4 exome verisinin önemli bir bölümü UK Biobank kaynaklıdır; bu nedenle örneklem Avrupa kökenli (nfe) bireylere doğru kaymıştır ve diğer popülasyonlarda frekans tahminleri daha belirsizdir.',
              '- AF değeri popülasyon yapısına duyarlıdır. Tek bir genel AF, popülasyona özgü yaygın alelleri gizleyebilir; bu nedenle grpmax ve faf95 da saklandı.', '',
              '## 15. Performans', '',
              f"Akış okuması {dec(ing.get('seconds', 0), 1)} sn ({ing['workers']} işlem), tablo/grafik/rapor üretimi {dec(resources['runtime_seconds'], 1)} sn, örneklenen en yüksek bellek {fmt(resources['peak_sampled_rss_bytes'] // 1024**2)} MiB. Parquet boyutu {fmt(ing['parquet_bytes'])} bayt.", '',
              '## 16. Kaynakça', '',
              '- Chen S. ve ark. A genomic mutational constraint map using variation in 76,156 human genomes. Nature 2024. https://doi.org/10.1038/s41586-023-06045-0',
              '- gnomAD v4.1 yayın notu: https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/',
              '- Richards S. ve ark. ACMG/AMP varyant yorumlama standartları. Genet Med 2015. https://doi.org/10.1038/gim.2015.30', '']
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text('\n'.join(lines), encoding='utf-8')


def main(skip_ingest=False):
    LOGS.mkdir(exist_ok=True)
    logging.basicConfig(filename=LOGS/'gnomad_eda.log', encoding='utf-8', level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')
    meta = source()
    raw = ROOT/meta['path']
    with ResourceMonitor(LOGS/'gnomad_resource_checkpoint.json') as monitor:
        if sha(raw) != meta['sha256']:
            raise ValueError('gnomAD SHA-256 eşleşmedi')
        ing_path = LOGS/'gnomad_ingest.json'
        if skip_ingest and PARQUET.is_file() and ing_path.is_file():
            ing = json.loads(ing_path.read_text(encoding='utf-8'))
        else:
            print('gnomAD akış okuması başladı', flush=True)
            t = time.time()
            ing = ingest(raw)
            ing['seconds'] = round(time.time() - t, 1)
            atomic_json(ing_path, ing)
        print('gnomAD Parquet hazır', ing, flush=True)
        with connect() as db:
            out = tables(db)
            conc = concordance(db)
        for name, frame in out.items():
            write_table(frame, TABLES, name)
        if conc[0] is not None:
            write_table(conc[0], TABLES, 'dbnsfp_v2_v4_presence')
            st = {k: v for k, v in conc[1].items() if not k.startswith('_') and k not in ('by_bin', 'class_switch')}
            rows = [dict(scope='Tümü', **st)] + [dict(scope=f"v2.1 AF {r['bin']}", pairs=r['pairs'], within_2fold=r['within_2fold'],
                                                      median_v2=r['median_v2'], median_v4=r['median_v4']) for r in conc[1].get('by_bin', [])]
            write_table(pd.DataFrame(rows), TABLES, 'dbnsfp_v2_v4_concordance')
        reg = figures(out, conc)
    resources = monitor.results(ROOT)
    report(out, conc, meta, ing, reg, resources)
    o = out['overview'].iloc[0].to_dict()
    metrics = dict(stage='03', source=meta, ingest=ing, overview=o,
                   af_bins=out['af_bins'].to_dict('records'),
                   concordance={k: v for k, v in (conc[1] or {}).items() if not k.startswith('_')},
                   figures=reg, resources=resources)
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(MANIFEST, metrics)
    logging.info('Tamamlandı %s', o)
    return metrics


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--skip-ingest', action='store_true', help='Var olan Parquet dosyasını yeniden kullan')
    main(parser.parse_args().skip_ingest)
