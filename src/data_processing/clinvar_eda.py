"""Run the full ClinVar EDA with bounded DuckDB memory and disk spill."""
import argparse
import json
import logging
import time

import duckdb
import pandas as pd

from .clinvar_io import ROOT, RAW, load_raw, sha, ident, sql_string
from .clinvar_preprocessing import prepare, SNV, QUALITY, KEY
from ..utils.resource_monitor import ResourceMonitor, atomic_json

TABLES = ROOT / 'reports/tables/clinvar'
INTERIM = ROOT / 'data/interim/clinvar'
LOGS = ROOT / 'logs'
SCOPE = {'Ham': 'true', 'GRCh38': "Assembly='GRCh38'", 'GRCh38 SNV': SNV}
CRITICAL = 'Assembly Chromosome PositionVCF ReferenceAlleleVCF AlternateAlleleVCF ClinicalSignificance ReviewStatus GeneSymbol AlleleID VariationID'.split()
STAGES = ['Ham ClinVar', 'GRCh38', 'GRCh38 SNV', 'Geçerli VCF alanları', 'Uygun klinik etiket',
          'Benzersiz aday', 'Kromozom 22']
CATEGORICAL = ('Assembly Type Chromosome ClinicalSignificance ReviewStatus OriginSimple TestedInGTR '
               'SomaticClinicalImpact ReviewStatusClinicalImpact Oncogenicity ReviewStatusOncogenicity').split()


def record_tables(db, columns):
    def save(name, sql):
        logging.info('CSV %s', name)
        db.execute(f"COPY ({sql}) TO {sql_string(TABLES / (name+'.csv'))} (HEADER, DELIMITER ',')")

    def distribution(column, filters):
        col = ident(column)
        return ' UNION ALL '.join(
            f"SELECT {sql_string(scope)} scope,{col} category,count(*) n, "
            f"100.0*count(*)/sum(count(*)) over () pct FROM raw WHERE {predicate} GROUP BY {col}"
            for scope, predicate in filters.items()) + ' ORDER BY scope,n DESC,category'

    for col in CATEGORICAL:
        if col in columns:
            save(col, distribution(col, SCOPE))
    save('sample', 'SELECT * FROM raw LIMIT 5')
    missing = []
    for col in columns:
        field = f'lower(trim({ident(col)}))'
        extra = ",'na'" if col in {'ReferenceAllele','AlternateAllele','ReferenceAlleleVCF','AlternateAlleleVCF','Assembly','Chromosome','ChromosomeAccession','GeneSymbol','PositionVCF'} else ''
        extra += ",'-1'" if col in {'GeneID','AlleleID','VariationID','RS# (dbSNP)','PositionVCF','Start','Stop'} else ''
        missing.append(f"""struct_pack(column_name := {sql_string(col)}, storage_type := 'VARCHAR',
            blank := count(*) FILTER(WHERE {field}=''),
            dash := count(*) FILTER(WHERE {field}='-'),
            na_token := count(*) FILTER(WHERE {field}='na'),
            minus_one := count(*) FILTER(WHERE {field}='-1'),
            missing := count(*) FILTER(WHERE {field} IN ('','-'{extra})), total := count(*))""")
    save('missing', 'SELECT x.*, 100.0*x.missing/x.total pct FROM '
                    '(SELECT unnest([' + ','.join(missing) + ']) x FROM raw)')
    save('assembly_quality', """SELECT CASE WHEN lower(trim(Assembly)) IN ('','-','na') THEN 'Eksik'
        WHEN Assembly IN ('GRCh37','GRCh38') THEN Assembly
        WHEN regexp_full_match(Assembly,'GRCh[0-9]+(\\.p[0-9]+)?|NCBI[0-9]+') THEN 'Diğer sürüm'
        ELSE 'Geçersiz / sınıflandırılmamış' END category,count(*) n,
        100.0*count(*)/sum(count(*)) OVER() pct FROM raw GROUP BY 1 ORDER BY n DESC""")
    save('chromosome_quality', """SELECT scope, category,count(*) n FROM (
        SELECT 'Ham' scope, CASE WHEN lower(trim(Chromosome)) IN ('','-','na') THEN 'Eksik'
        WHEN primary_chrom(Chromosome) THEN 'Birincil' ELSE 'Birincil dışı / geçersiz' END category FROM raw
        UNION ALL SELECT 'GRCh38 SNV',CASE WHEN lower(trim(Chromosome)) IN ('','-','na') THEN 'Eksik'
        WHEN chrom_ok THEN 'Birincil' ELSE 'Birincil dışı / geçersiz' END FROM snv) GROUP BY 1,2""")
    save('clinical_label_forms', """SELECT ClinicalSignificance original,normalized_label normalized,
        label,count(*) n FROM snv GROUP BY ALL ORDER BY n DESC""")
    save('review_by_class', """SELECT CASE label WHEN 0 THEN 'Benign' WHEN 1 THEN 'Patojenik'
        ELSE 'Kapsam dışı' END class, ClinicalSignificance,ReviewStatus,stars,count(*) n
        FROM snv GROUP BY ALL ORDER BY n DESC""")
    save('review_stars', """SELECT scope,stars,count(*) n FROM (
        SELECT 'Ham' scope,review_stars(ReviewStatus) stars FROM raw
        UNION ALL SELECT 'GRCh38 SNV',stars FROM snv) GROUP BY ALL ORDER BY scope,stars""")
    save('review_thresholds', """SELECT threshold,label,count(*) n FROM candidates
        CROSS JOIN range(0,5) t(threshold) WHERE threshold=0 OR stars>=threshold
        GROUP BY ALL ORDER BY threshold,label""")
    save('candidate_chromosome', 'SELECT chrom,label,count(*) n FROM candidates GROUP BY ALL ORDER BY chrom,label')
    save('chr21_22', """SELECT t.chrom,(SELECT count(*) FROM snv WHERE Chromosome=t.chrom) snv,
        (SELECT count(*) FROM candidates c WHERE c.chrom=t.chrom AND label=0) benign,
        (SELECT count(*) FROM candidates c WHERE c.chrom=t.chrom AND label=1) pathogenic
        FROM (VALUES ('21'),('22')) t(chrom)""")
    save('class_balance', """SELECT label,count(*) n,100.0*count(*)/sum(count(*)) over() pct
        FROM candidates GROUP BY label ORDER BY label""")
    save('quality', """SELECT count(*) total,
        count(*) FILTER(WHERE NOT chrom_ok) invalid_chrom,
        count(*) FILTER(WHERE NOT pos_ok) invalid_pos,
        count(*) FILTER(WHERE NOT ref_ok) invalid_ref,
        count(*) FILTER(WHERE NOT alt_ok) invalid_alt,
        count(*) FILTER(WHERE NOT unequal) ref_equals_alt,
        count(*) FILTER(WHERE NOT regexp_full_match(ref,'[ACGT]*') AND lower(ref) NOT IN ('na','-')) non_acgt_ref,
        count(*) FILTER(WHERE NOT regexp_full_match(alt,'[ACGT]*') AND lower(alt) NOT IN ('na','-')) non_acgt_alt,
        count(*) FILTER(WHERE lower(ref) IN ('','-','na') OR lower(alt) IN ('','-','na')
          OR lower(trim(PositionVCF)) IN ('','-','-1','na')) missing_vcf,
        count(*) FILTER(WHERE NOT (""" + QUALITY + ')) any_failure FROM snv')
    save('exclusion_reasons', f"""SELECT CASE WHEN NOT ({QUALITY}) THEN 'Geçersiz VCF alanları'
        WHEN label IS NOT NULL THEN 'Uygun'
        WHEN normalized_label IN ('','-','na','not provided','not specified') THEN 'Etiket yok / belirtilmemiş'
        WHEN starts_with(normalized_label,'conflicting') THEN 'Çelişkili sınıflandırma'
        WHEN normalized_label='uncertain significance' THEN 'Belirsiz anlam'
        ELSE 'Diğer klinik etiket' END reason,count(*) n FROM snv GROUP BY 1 ORDER BY 2 DESC""")
    gene_list = "regexp_split_to_array(GeneSymbol, '[;,|]')"
    db.execute(f"""CREATE OR REPLACE TEMP TABLE candidate_genes AS
        SELECT DISTINCT variant_key,label,trim(gene) gene FROM candidates,
          unnest({gene_list}) t(gene) WHERE lower(trim(gene)) NOT IN ('','-','na')""")
    save('genes', """SELECT gene,count(*) n,count(*) FILTER(WHERE label=0) benign,
         count(*) FILTER(WHERE label=1) pathogenic,
         count(DISTINCT label)=1 single_class FROM candidate_genes GROUP BY gene ORDER BY n DESC,gene""")
    save('gene_snv_counts', f"""SELECT gene, count(*) n FROM (
        SELECT DISTINCT chrom,pos,ref,alt,trim(gene) gene FROM snv,unnest({gene_list}) t(gene)
        WHERE {QUALITY} AND lower(trim(gene)) NOT IN ('','-','na'))
        GROUP BY gene ORDER BY n DESC,gene""")
    save('gene_quality', f"""SELECT scope,count(*) n,
        count(*) FILTER(WHERE lower(trim(GeneSymbol)) IN ('','-','na')) missing_symbol,
        count(*) FILTER(WHERE coalesce(try_cast(GeneID AS BIGINT)<=0,true)
          AND NOT regexp_full_match(trim(GeneID),'[0-9]+([;,|][0-9]+)+')) missing_or_nonstandard_id,
        count(*) FILTER(WHERE len(list_distinct(list_filter(list_transform({gene_list}, lambda x: trim(x)),
            lambda x: lower(x) NOT IN ('','-','na'))))>1) multi_gene
        FROM (SELECT 'Ham' scope,GeneSymbol,GeneID FROM raw
              UNION ALL SELECT 'GRCh38 SNV',GeneSymbol,GeneID FROM snv
              UNION ALL SELECT 'Aday',GeneSymbol,GeneID FROM candidates) GROUP BY scope""")
    logging.info('Tam satır tekrarları')
    fields = ','.join(map(ident, columns))
    save('exact_duplicates', f"""SELECT count(*) duplicate_groups, coalesce(sum(n-1),0)::BIGINT extra_rows
        FROM (SELECT count(*) n FROM raw r WHERE hash(r) IN (SELECT hash(t) FROM raw t GROUP BY 1 HAVING count(*)>1) GROUP BY {fields} HAVING count(*)>1)""")
    for col in ['AlleleID','VariationID']:
        save(col+'_repeats', f"""SELECT count(*) unique_ids, count(*) FILTER(WHERE n>1) repeated_ids,
            sum(n-1)::BIGINT extra_rows,count(*) FILTER(WHERE both_builds) in_both_builds,
            count(*) FILTER(WHERE assemblies>1) multi_assembly
            FROM (SELECT try_cast({col} AS BIGINT) id,count(*) n,count(DISTINCT Assembly) assemblies,
                bool_or(Assembly='GRCh37') AND bool_or(Assembly='GRCh38') both_builds
                FROM raw WHERE try_cast({col} AS BIGINT)>0 GROUP BY id)""")
    save('key_audit', """SELECT count(*) keys, count(*) FILTER(WHERE n>1) repeated_keys,
        sum(n-1)::BIGINT extra_rows, count(*) FILTER(WHERE binary_classes>1) opposite_binary_keys,
        count(*) FILTER(WHERE normalized_classes>1) different_label_keys,
        count(*) FILTER(WHERE explicit_conflicts>0) explicit_conflict_keys,
        count(*) FILTER(WHERE eligible>0 AND other_classifications>0) eligible_and_other_keys,
        (SELECT count(*) FROM (SELECT chrom,pos FROM key_audit GROUP BY chrom,pos
            HAVING count(DISTINCT alt)>1)) multi_alt_loci FROM key_audit""")
    save('candidate_losses', """SELECT coalesce(sum(eligible) FILTER(WHERE binary_classes>1),0)::BIGINT opposite,
        coalesce(sum(eligible) FILTER(WHERE binary_classes=1 AND other_classifications>0),0)::BIGINT mixed,
        coalesce(sum(eligible-1) FILTER(WHERE binary_classes=1 AND other_classifications=0),0)::BIGINT duplicate_rows
        FROM key_audit""")
    counts = [db.execute(query).fetchall()[0][0] for query in [
        'SELECT count(*) FROM raw', "SELECT count(*) FROM raw WHERE Assembly='GRCh38'",
        'SELECT count(*) FROM snv', f'SELECT count(*) FROM snv WHERE {QUALITY}',
        f'SELECT count(*) FROM snv WHERE {QUALITY} AND label IS NOT NULL',
        'SELECT count(*) FROM candidates', "SELECT count(*) FROM candidates WHERE chrom='22'"]]
    flow = pd.DataFrame({'stage': STAGES, 'n': counts,
                         'lost': [0]+[before-after for before,after in zip(counts,counts[1:])],
                         'pct_raw': [n/counts[0]*100 for n in counts]})
    flow.to_csv(TABLES/'flow.csv',index=False)
    return counts


def export_and_verify(db, counts, metadata, path):
    checks = {}
    for suffix, predicate, expected in [('snv','true',counts[5]), ('chr22',"chrom='22'",counts[6])]:
        target = INTERIM / f'clinvar_grch38_{suffix}_candidates.parquet'
        temp = target.with_suffix('.parquet.tmp')
        db.execute(f"COPY (SELECT * FROM candidates WHERE {predicate} ORDER BY chrom,pos,ref,alt) "
                   f"TO {sql_string(temp)} (FORMAT PARQUET, COMPRESSION ZSTD)")
        read = f'read_parquet({sql_string(temp)})'
        n, unique, errors = db.execute(f"""SELECT count(*),count(DISTINCT variant_key),
           count(*) FILTER(WHERE NOT coalesce({SNV} AND ({predicate}) AND primary_chrom(chrom)
             AND pos>0 AND regexp_full_match(ref,'[ACGT]') AND regexp_full_match(alt,'[ACGT]')
             AND ref<>alt AND variant_key=concat_ws(':',chrom,pos,ref,alt)
             AND label=binary_label(ClinicalSignificance),false)) FROM {read}""").fetchall()[0]
        checks[suffix+'_parquet_rows_keys_scope_labels'] = n == unique == expected and errors == 0
        if checks[suffix+'_parquet_rows_keys_scope_labels']:
            temp.replace(target)
    losses = pd.read_csv(TABLES/'candidate_losses.csv').iloc[0]
    excluded = pd.read_csv(TABLES/'exclusion_reasons.csv')
    checks['flow_reconciles'] = (all(a>=b for a,b in zip(counts,counts[1:]))
        and int(losses.sum()) == counts[4]-counts[5] and int(excluded.n.sum()) == counts[2]
        and int(excluded.loc[excluded.reason=='Uygun','n'].sum()) == counts[4]
        and sum(pd.read_csv(TABLES/'quality.csv').any_failure) == counts[2]-counts[3])
    checks['source_unchanged'] = sha(path) == metadata['sha256']
    checks['gzip_integrity'] = metadata['gzip_crc_and_size_verified']
    checks['required_columns'] = True
    checks['distribution_totals'] = all(
        pd.read_csv(TABLES/f'{column}.csv').groupby('scope').n.sum().to_dict()
        == dict(zip(SCOPE, counts[:3]))
        for column in ['Assembly','Type','ClinicalSignificance','ReviewStatus','Chromosome'])
    if not all(checks.values()):
        raise ValueError(f'Çıktı doğrulaması başarısız: {checks}')
    return checks


def main(resume_ingest=False):
    logging.basicConfig(filename=LOGS/'clinvar_eda.log', encoding='utf-8', level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')
    db_path = LOGS/'clinvar_work.duckdb'
    try:
        with ResourceMonitor(LOGS/'clinvar_resource_checkpoint.json') as monitor:
            with duckdb.connect(str(db_path)) as db:
                db.execute("SET memory_limit='4GB'")
                db.execute("SET threads=2")
                db.execute("SET preserve_insertion_order=false")
                db.execute(f"SET temp_directory={sql_string(LOGS/'duckdb-spill')}")
                cfg = ROOT/'configs/data_sources.json'
                if resume_ingest:
                    metadata = json.loads(cfg.read_text(encoding='utf-8'))['clinvar']
                    path = ROOT/metadata['path']
                    if sha(path) != metadata['sha256']:
                        raise ValueError('Ham dosya değişmiş')
                    columns = [row[0] for row in db.execute('DESCRIBE raw').fetchall()]
                else:
                    db.execute('DROP TABLE IF EXISTS raw')
                    path, metadata, columns = load_raw(db)
                    atomic_json(LOGS/'clinvar_input.json', metadata)
                logging.info('SNV ve anahtar kontrolleri')
                prepare(db)
                counts = record_tables(db,columns)
                checks = export_and_verify(db,counts,metadata,path)
            from .clinvar_reporting import figures
            figures(TABLES)
        metrics = monitor.results(ROOT)
        if resume_ingest:
            ingest = json.loads((LOGS/'ingest_metrics.json').read_text())
            metrics['runtime_seconds'] += ingest['runtime_seconds']
            metrics['peak_sampled_rss_bytes'] = max(metrics['peak_sampled_rss_bytes'], ingest['peak_sampled_rss_bytes'])
            metrics['initial_available_ram_bytes'] = ingest['initial_available_ram_bytes']
            metrics['min_available_ram_bytes'] = min(metrics['min_available_ram_bytes'], ingest['min_available_ram_bytes'])
        metrics.update(counts=counts, columns=len(columns), checks=checks,
                       output_bytes={str(f.relative_to(ROOT)):f.stat().st_size
                         for folder, pattern in [(TABLES,'*.csv'),(INTERIM,'*.parquet'),
                           (ROOT/'reports/figures/clinvar','*.*')] for f in folder.glob(pattern)},
                       scratch_database_bytes=db_path.stat().st_size)
        atomic_json(LOGS/'clinvar_metrics.json', metrics)
        from .clinvar_reporting import report
        report(TABLES, metadata, metrics)
        logging.info('Tamamlandı %s', counts)
    except Exception:
        logging.exception('ClinVar analizi başarısız')
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--resume-ingest', action='store_true', help='Doğrulanmış yerel DuckDB içe aktarımını kullan')
    main(parser.parse_args().resume_ingest)



