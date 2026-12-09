"""Stage 04: chromosome 22 pilot integration of ClinVar, dbNSFP and gnomAD.

Every filtering step is counted per class (benign 0 / pathogenic 1). The output
has one row per GRCh38 variant key; gnomAD is a left join and a missing gnomAD
frequency stays missing (never 0).
"""
import argparse
import json
import logging

import duckdb
import numpy as np
import pandas as pd

from .clinvar_io import ROOT, sha, sql_string
from .stage_common import dec, fmt, pct, write_table
from ..utils.resource_monitor import ResourceMonitor, atomic_json

CLINVAR = ROOT/'data/interim/clinvar/clinvar_grch38_chr22_candidates.parquet'
DBNSFP = ROOT/'data/interim/dbnsfp'
REFERENCE = DBNSFP/'dbnsfp_chr22_reference_validation.parquet'
MISSENSE = DBNSFP/'dbnsfp_chr22_missense_candidates.parquet'
TRANSCRIPTS = DBNSFP/'dbnsfp_chr22_transcript_annotations.parquet'
NORMALIZED = DBNSFP/'dbnsfp_chr22_normalized.parquet'
GNOMAD = ROOT/'data/interim/gnomad/gnomad_exomes_chr22.parquet'
OUTPUT = ROOT/'data/processed/pilot_chr22_integrated.parquet'
TABLES = ROOT/'reports/tables/integration'
REPORT = ROOT/'reports/eda/integration/PILOT_ENTEGRASYON_RAPORU.md'
MANIFEST = ROOT/'reports/manifests/pilot_chr22_integration.json'
LOGS = ROOT/'logs'

# Raw score lists (one value per transcript/protein) are reduced to the most damaging value,
# the same rule dbNSFP uses for its rankscores. For these tools a lower raw score is more damaging.
LOWER_IS_DAMAGING = {'SIFT_score', 'SIFT4G_score', 'FATHMM_score', 'PROVEAN_score'}
# MutationTaster_score is a probability of the predicted class (disease or polymorphism),
# so its raw value is not monotonic; SiPhy_29way_pi is a 4-base frequency vector.
EXCLUDED_RAW = {'MutationTaster_score', 'SiPhy_29way_pi'}
LIST_SCORES = {'SIFT_score', 'SIFT4G_score', 'Polyphen2_HDIV_score', 'Polyphen2_HVAR_score',
               'MutationAssessor_score', 'FATHMM_score', 'PROVEAN_score', 'VEST4_score', 'MVP_score',
               'MPC_score', 'DEOGEN2_score', 'LIST-S2_score'}
GNOMAD_COLUMNS = ['filter', 'ac', 'an', 'af', 'nhomalt', 'grpmax', 'af_grpmax', 'faf95', 'faf99',
                  'fafmax_faf95_max', 'af_afr', 'af_amr', 'af_asj', 'af_eas', 'af_fin', 'af_mid',
                  'af_nfe', 'af_remaining', 'af_sas', 'lcr', 'segdup']
CLINVAR_COLUMNS = ['variant_key', 'chrom', 'pos', 'ref', 'alt', 'label', 'stars', 'ReviewStatus',
                   'ClinicalSignificance', 'GeneSymbol', 'GeneID', 'VariationID', 'AlleleID',
                   'LastEvaluated', 'NumberSubmitters']
STEPS = ['1 · ClinVar chr22 adayı', '2 · Yıldız filtresi', '3 · dbNSFP anahtarı', '4 · Missense',
         '5a · gnomAD’de bulunan', '5b · gnomAD’de bulunmayan']


def score_value(raw, name):
    """Parse a dbNSFP cell; '.' is missing. Lists keep the most damaging value."""
    if raw is None:
        return np.nan
    values = []
    for part in str(raw).replace(',', ';').split(';'):
        part = part.strip()
        if part in ('', '.', 'NA'):
            continue
        try:
            values.append(float(part))
        except ValueError:
            continue
    if not values:
        return np.nan
    if len(values) == 1:
        return values[0]
    return min(values) if name in LOWER_IS_DAMAGING else max(values)


def representative_sql():
    """Ordered rule for the representative missense transcript of a variant key."""
    return """row_number() OVER (PARTITION BY variant_key ORDER BY
        (canonical = 'YES') DESC, starts_with(coalesce(appris, ''), 'principal') DESC,
        (gencode_basic = 'Y') DESC, try_cast(tsl AS INTEGER) ASC NULLS LAST, transcript ASC)"""


def rule_used(row):
    if row['canonical'] == 'YES':
        return 'VEP_canonical'
    if str(row['appris'] or '').startswith('principal'):
        return 'APPRIS principal'
    if row['gencode_basic'] == 'Y':
        return 'GENCODE basic'
    if row['tsl'] not in (None, '', '.', 'NA'):
        return 'En düşük TSL'
    return 'Transkript kimliği sırası'


def gene_for_transcript(genename, transcripts, transcript):
    """dbNSFP gene names are aligned with Ensembl transcript ids; fall back to the single gene."""
    genes = str(genename or '').split(';')
    ids = str(transcripts or '').split(';')
    if transcript in ids and len(genes) == len(ids):
        return genes[ids.index(transcript)]
    distinct = sorted(set(genes) - {'', '.'})
    return distinct[0] if len(distinct) == 1 else None


def flow_table(db, min_stars):
    """Per-class counts after every step; db must expose clin, ref, mis and g views."""
    db.execute(f"""CREATE OR REPLACE TEMP TABLE steps AS SELECT c.variant_key, c.label,
        coalesce(c.stars, -1) >= {int(min_stars)} star_ok,
        r.variant_key IS NOT NULL in_dbnsfp, m.variant_key IS NOT NULL is_missense,
        gk.variant_key IS NOT NULL in_gnomad
        FROM clin c LEFT JOIN (SELECT DISTINCT variant_key FROM ref) r USING (variant_key)
        LEFT JOIN (SELECT DISTINCT variant_key FROM mis) m USING (variant_key)
        LEFT JOIN (SELECT DISTINCT variant_key FROM g) gk USING (variant_key)""")
    conditions = ['TRUE', 'star_ok', 'star_ok AND in_dbnsfp', 'star_ok AND in_dbnsfp AND is_missense',
                  'star_ok AND in_dbnsfp AND is_missense AND in_gnomad',
                  'star_ok AND in_dbnsfp AND is_missense AND NOT in_gnomad']
    rows = []
    for step, cond in zip(STEPS, conditions):
        b, p = db.execute(f"""SELECT count(*) FILTER (WHERE label=0 AND {cond}),
                              count(*) FILTER (WHERE label=1 AND {cond}) FROM steps""").fetchone()
        rows.append(dict(step=step, benign=b, pathogenic=p, total=b + p))
    flow = pd.DataFrame(rows)
    for cls in ('benign', 'pathogenic', 'total'):
        start = flow[cls].iloc[0]
        previous = flow[cls].shift(1)
        previous.iloc[4:] = flow[cls].iloc[3]
        flow[f'{cls}_pct_of_previous'] = np.where(previous > 0, 100 * flow[cls] / previous, np.nan)
        flow[f'{cls}_pct_of_start'] = 100 * flow[cls] / start if start else np.nan
        flow.loc[0, f'{cls}_pct_of_previous'] = 100.0
    flow['pathogenic_share'] = 100 * flow.pathogenic / flow.total.replace(0, np.nan)
    return flow


def integrate(db, min_stars, score_columns):
    """Build the integrated table from views clin, ref, mis, tx, norm and g."""
    flow = flow_table(db, min_stars)
    db.execute("""CREATE OR REPLACE TEMP TABLE selected AS SELECT c.* FROM clin c JOIN steps s USING (variant_key)
        WHERE s.star_ok AND s.in_dbnsfp AND s.is_missense""")
    db.execute(f"""CREATE OR REPLACE TEMP TABLE rep AS SELECT * FROM (
        SELECT t.*, {representative_sql()} rn, count(*) OVER (PARTITION BY variant_key) missense_transcripts
        FROM tx t WHERE consequence = 'Missense' AND variant_key IN (SELECT variant_key FROM selected)) WHERE rn = 1""")
    consequence_other = db.execute("""SELECT s.label, list_sort(list_distinct(list(t.consequence))) consequences
        FROM steps s JOIN tx t USING (variant_key) WHERE s.star_ok AND s.in_dbnsfp AND NOT s.is_missense
        GROUP BY s.variant_key, s.label""").df()
    available = {row[0] for row in db.execute('DESCRIBE norm').fetchall()}
    score_columns = [c for c in score_columns if c in available]
    quoted = ', '.join('n.' + '"' + c.replace('"', '""') + '"' for c in score_columns)
    frame = db.execute(f"""SELECT r.variant_key, r.row_id, r.transcript, r.protein, r.aapos, r.aaref, r.aaalt,
        r.canonical, r.appris, r.gencode_basic, r.tsl, r.missense_transcripts, r.hgvsp_vep,
        n.genename, n.Ensembl_transcriptid, n.gene_symbols, {quoted}
        FROM rep r JOIN norm n USING (row_id)""").df()
    frame['representative_rule'] = frame.apply(rule_used, axis=1)
    frame['gene'] = [gene_for_transcript(g, t, x) for g, t, x in
                     zip(frame.genename, frame.Ensembl_transcriptid, frame.transcript)]
    missense_genes = db.execute("""SELECT t.variant_key, list_sort(list_distinct(list(t.transcript))) tx
        FROM tx t WHERE consequence='Missense' AND variant_key IN (SELECT variant_key FROM selected)
        GROUP BY 1""").df()
    gene_lists = []
    lookup = frame.set_index('variant_key')[['genename', 'Ensembl_transcriptid']]
    for key, txs in zip(missense_genes.variant_key, missense_genes.tx):
        g, t = lookup.loc[key]
        gene_lists.append(sorted({x for x in (gene_for_transcript(g, t, tr) for tr in txs) if x}))
    frame = frame.merge(pd.DataFrame({'variant_key': missense_genes.variant_key, 'missense_genes': gene_lists}),
                        on='variant_key', how='left')
    frame['multi_gene'] = frame.missense_genes.map(lambda x: len(x) > 1 if isinstance(x, list) else False)
    for col in score_columns:
        if col in EXCLUDED_RAW:
            frame = frame.drop(columns=col)
            continue
        frame[col] = [score_value(v, col) for v in frame[col]]
    frame['aapos'] = pd.to_numeric(frame.aapos, errors='coerce')
    clin = db.execute(f"SELECT {', '.join(CLINVAR_COLUMNS)} FROM selected").df()
    gcols = ', '.join(f'g.{c} AS gnomad_{c}' for c in GNOMAD_COLUMNS)
    gn = db.execute(f"""SELECT s.variant_key, g.variant_key IS NOT NULL AS in_gnomad, {gcols}
        FROM selected s LEFT JOIN g USING (variant_key)""").df()
    gn['gnomad_pass'] = gn.gnomad_filter.eq('PASS')
    out = clin.merge(frame.drop(columns=['genename', 'Ensembl_transcriptid', 'row_id', 'gene_symbols']),
                     on='variant_key', how='left').merge(gn, on='variant_key', how='left')
    out = out.rename(columns={'GeneSymbol': 'clinvar_gene'})
    out['gene_agrees_clinvar'] = [bool(g) and g in str(c).replace(',', ';').replace('|', ';').split(';')
                                  for g, c in zip(out.gene, out.clinvar_gene)]
    out = out.sort_values(['pos', 'ref', 'alt']).reset_index(drop=True)
    return out, flow, consequence_other


def score_columns_from_profile():
    profile = pd.read_csv(ROOT/'reports/tables/dbnsfp/column_profile.csv')
    numeric = profile[profile.inferred_dtype.str.startswith('Sayısal') & profile.group.isin(['A', 'C'])]
    keep = [c for c in numeric.column if c.endswith(('_score', '_rankscore', '_raw', '_phred'))
            or c.startswith(('phyloP', 'phastCons', 'GERP', 'SiPhy', 'bStatistic'))]
    return keep


def connect(min_stars):
    db = duckdb.connect()
    db.execute("SET memory_limit='4GB'")
    db.execute(f"SET temp_directory={sql_string(LOGS/'integration-spill')}")
    for name, path in (('clin', CLINVAR), ('ref', REFERENCE), ('mis', MISSENSE), ('tx', TRANSCRIPTS),
                       ('norm', NORMALIZED), ('g', GNOMAD)):
        db.execute(f"CREATE VIEW {name} AS SELECT * FROM read_parquet({sql_string(path)})")
    return db


def write_report(flow, out, other, params, inputs, sensitivity=None):
    f = flow.set_index('step')
    start, final = f.iloc[0], f.loc[STEPS[3]]
    rules = out.representative_rule.value_counts()
    other_counts = other.assign(c=other.consequences.map(lambda x: ', '.join(x))).groupby(['c', 'label']).size().unstack(fill_value=0)
    lines = ['# Pilot veri entegrasyonu raporu · Aşama 04', '', '## Yöntem özeti', '',
             f"- **Ne yapıldı:** ClinVar kromozom 22 adayları (Aşama 01), dbNSFP 4.1a missense adayları ve transkript anotasyonları (Aşama 02) ile gnomAD v4.1.1 exome frekansları (Aşama 03) aynı genomik anahtar (`kromozom:pozisyon:REF:ALT`, GRCh38) üzerinden birleştirildi. Sonuç, varyant başına bir satır içeren `data/processed/pilot_chr22_integrated.parquet` dosyasıdır ({fmt(len(out))} varyant).",
             '- **Neden yapıldı:** Model eğitimi için etiket (ClinVar), biyolojik ve hazır tahmin özellikleri (dbNSFP) ile popülasyon frekansı (gnomAD) tek tabloda olmalıdır. Her filtre adımında benign ve patojenik sınıfların ayrı sayılması, filtrelerin sınıf dengesini nasıl değiştirdiğini gösterir. Bu, proje kararı olarak raporlanmalıdır.',
             f"- **Ne bulundu:** {fmt(int(start.total))} ClinVar adayından (benign {fmt(int(start.benign))}, patojenik {fmt(int(start.pathogenic))}) yıldız ≥{params['min_stars']} ve missense filtrelerinden sonra {fmt(int(final.total))} varyant kaldı (benign {fmt(int(final.benign))}, patojenik {fmt(int(final.pathogenic))}; patojenik payı {pct(int(final.pathogenic), int(final.total))}). Kalan oranı benign sınıfta {pct(int(final.benign), int(start.benign))}, patojenik sınıfta {pct(int(final.pathogenic), int(start.pathogenic))} oldu. gnomAD’de bulunan varyant {fmt(int(f.loc[STEPS[4]].total))}, bulunmayan {fmt(int(f.loc[STEPS[5]].total))}.",
             '- **Alınan kararlar:** Asgari yıldız 1 (en az bir gönderenin kriter sunması). Missense, en az bir transkriptte missense olmak olarak tanımlandı. Temsilci transkript sırası: VEP canonical > APPRIS principal > GENCODE basic > en düşük TSL > transkript kimliği. Liste hâlindeki skorlarda en zararlı değer alındı. gnomAD sol birleştirmeyle eklendi; eksik AF sıfırla doldurulmadı. Alternatifler aşağıdadır.', '',
             '## 1. Girdiler', '']
    lines += [f"- `{k}` · SHA-256 `{v['sha256'][:16]}…`, {fmt(v['rows'])} satır" for k, v in inputs.items()]
    lines += ['', '## 2. Sınıf bazında akış', '', '| Adım | Benign | Patojenik | Toplam | Benign kalan % (önceki) | Patojenik kalan % (önceki) | Patojenik payı |', '|---|---:|---:|---:|---:|---:|---:|']
    for r in flow.itertuples():
        lines.append(f"| {r.step} | {fmt(r.benign)} | {fmt(r.pathogenic)} | {fmt(r.total)} | {dec(r.benign_pct_of_previous, 2)} | {dec(r.pathogenic_pct_of_previous, 2)} | {dec(r.pathogenic_share, 2)} |")
    dropped = int(flow.iloc[1].benign) - int(flow.iloc[2].benign)
    lines += ['', '5a ve 5b satırlarındaki yüzdeler 4. adıma göredir. [flow_by_class.csv](../../tables/integration/flow_by_class.csv)', '',
              f"3. adımda benign adayların büyük bölümü ({pct(dropped, int(flow.iloc[1].benign))}) düştü, patojeniklerin ise çoğu kaldı. Bunun nedeni, dbNSFP’nin yalnız protein dizisini değiştiren (nonsynonymous) ve splice-site SNV’lerini içermesidir. ClinVar’daki benign SNV’lerin çoğu sinonim, intronik veya UTR varyantıdır ve dbNSFP’de yer almaz. 4. adımda ise patojenik varyantların büyük bölümü stop-gain veya splice-site olduğu için missense kapsamı dışında kaldı (3. bölüm). Sonuçta patojenik payı {pct(int(flow.iloc[0].pathogenic), int(flow.iloc[0].total))} düzeyinden {pct(int(flow.iloc[3].pathogenic), int(flow.iloc[3].total))} düzeyine çıktı.", '',
              '## 3. Missense olmayan dbNSFP eşleşmeleri', '',
              'dbNSFP’de bulunup hiçbir transkriptte missense olmayan anahtarların sonuç kategorileri (sütunlar: 0 benign, 1 patojenik):', '']
    for idx, row in other_counts.iterrows():
        lines.append(f"- {idx}: benign {fmt(int(row.get(0, 0)))}, patojenik {fmt(int(row.get(1, 0)))}")
    lines += ['', 'Patojenik sınıfta stop-gain ve splice-site gibi kayıpların oranı yüksektir; bu varyantlar missense kapsamı dışında bırakıldı.', '']
    if sensitivity is not None:
        lines += ['## 3b. Yıldız eşiğine duyarlılık', '', 'Missense adımından sonra kalan varyant sayısı, farklı asgari yıldız eşikleri için:', '',
                  '| Asgari yıldız | Benign | Patojenik | Toplam | Patojenik payı | gnomAD’de bulunan |', '|---:|---:|---:|---:|---:|---:|']
        for r in sensitivity.itertuples():
            lines.append(f"| {r.min_stars} | {fmt(r.benign)} | {fmt(r.pathogenic)} | {fmt(r.total)} | {pct(r.pathogenic, r.total)} | {fmt(r.in_gnomad)} |")
        lines += ['', '[star_threshold_sensitivity.csv](../../tables/integration/star_threshold_sensitivity.csv)', '']
    lines += ['## 4. Temsilci transkript', '']
    lines += [f"- {k}: {fmt(int(v))}" for k, v in rules.items()]
    lines += [f"- Birden fazla missense transkripti olan varyant: {fmt(int((out.missense_transcripts > 1).sum()))}",
              f"- Missense transkriptleri birden fazla gene ait olan varyant: {fmt(int(out.multi_gene.sum()))}. Bu varyantlarda gen, temsilci transkriptin genidir; tüm genler `missense_genes` sütununda saklanır.",
              f"- Temsilci gen ile ClinVar GeneSymbol uyumu: {pct(int(out.gene_agrees_clinvar.sum()), len(out))}.", '',
              '## 5. gnomAD birleştirmesi', '',
              f"- gnomAD’de bulunan {fmt(int(out.in_gnomad.sum()))}, bunlardan PASS {fmt(int(out.gnomad_pass.sum()))}. AF tanımsız (AN=0) {fmt(int((out.in_gnomad & out.gnomad_af.isna()).sum()))}.",
              '- gnomAD’de bulunmayan varyantlarda `gnomad_af` boştur. Bu durum “gözlenmedi” ya da “kapsanmadı” anlamına gelebilir; ayrım `in_gnomad` bayrağıyla korunur. Model aşamasında bu değer için açık bir eksik değer stratejisi seçilmelidir.', '',
              '## 6. Kararlar ve alternatifler', '',
              '- **Yıldız eşiği 1:** 0 yıldız, gerekçe sunmayan gönderimlerdir. 2 yıldızda kalan varyant sayısı belirgin biçimde azalır (3b bölümü) ve gen çeşitliliği düşer. `--min-stars` ile 0–4 arası yeniden çalıştırılabilir.',
              '- **Missense tanımı:** “En az bir transkriptte missense” seçildi. Alternatif “yalnız canonical transkriptte missense” daha katıdır; temsilci transkript bilgisi bu alternatife geçişi kolaylaştırır.',
              '- **Skor listeleri:** En zararlı değer alındı (SIFT, SIFT4G, FATHMM, PROVEAN için en küçük; diğerleri için en büyük). Bu kural dbNSFP rankscore tanımıyla uyumludur. MutationTaster ham skoru tek yönlü olmadığı için çıkarıldı; rankscore korundu.',
              '- **Gen:** Gene göre bölme için temsilci transkriptin dbNSFP geni kullanıldı. ClinVar GeneSymbol ayrıca saklandı.', '']
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text('\n'.join(lines), encoding='utf-8')


def main(min_stars=1):
    LOGS.mkdir(exist_ok=True)
    logging.basicConfig(filename=LOGS/'integration.log', encoding='utf-8', level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')
    inputs = {}
    for path in (CLINVAR, REFERENCE, MISSENSE, TRANSCRIPTS, NORMALIZED, GNOMAD):
        with duckdb.connect() as d:
            rows = d.execute(f"SELECT count(*) FROM read_parquet({sql_string(path)})").fetchone()[0]
        inputs[path.relative_to(ROOT).as_posix()] = dict(sha256=sha(path), rows=rows)
    with ResourceMonitor(LOGS/'integration_checkpoint.json') as monitor:
        with connect(min_stars) as db:
            rows = []
            for stars in range(0, 5):
                f = flow_table(db, stars).set_index('step')
                rows.append(dict(min_stars=stars, benign=int(f.loc[STEPS[3]].benign),
                                 pathogenic=int(f.loc[STEPS[3]].pathogenic), total=int(f.loc[STEPS[3]].total),
                                 in_gnomad=int(f.loc[STEPS[4]].total)))
            sensitivity = pd.DataFrame(rows)
            out, flow, other = integrate(db, min_stars, score_columns_from_profile())
    assert out.variant_key.is_unique, 'Tekrar eden anahtar'
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    tmp = OUTPUT.with_suffix('.parquet.tmp')
    out.to_parquet(tmp, index=False, compression='zstd')
    tmp.replace(OUTPUT)
    write_table(flow, TABLES, 'flow_by_class')
    write_table(out.representative_rule.value_counts().rename_axis('rule').reset_index(name='n'), TABLES, 'representative_rule')
    write_table(other.assign(consequences=other.consequences.map(lambda x: ';'.join(x)))
                .groupby(['consequences', 'label']).size().reset_index(name='n'), TABLES, 'non_missense_consequences')
    params = dict(min_stars=min_stars, key='chrom:pos:ref:alt (GRCh38)',
                  missense='en az bir transkriptte Missense (dbNSFP Aşama 02 kuralı)',
                  representative_transcript='VEP_canonical > APPRIS principal > GENCODE basic > min TSL > transcript id',
                  list_scores='en zararlı değer', gnomad_join='left, eksik AF korunur')
    write_table(sensitivity, TABLES, 'star_threshold_sensitivity')
    write_report(flow, out, other, params, inputs, sensitivity)
    manifest = dict(stage='04', parameters=params, inputs=inputs,
                    output=dict(path=OUTPUT.relative_to(ROOT).as_posix(), rows=len(out), columns=list(out.columns),
                                sha256=sha(OUTPUT), bytes=OUTPUT.stat().st_size),
                    flow=flow.to_dict('records'), class_counts=out.label.value_counts().to_dict(),
                    in_gnomad=int(out.in_gnomad.sum()), multi_gene=int(out.multi_gene.sum()),
                    resources=monitor.results(ROOT))
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(MANIFEST, manifest)
    print(flow.to_string(), flush=True)
    return manifest


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--min-stars', type=int, default=1)
    main(parser.parse_args().min_stars)
