"""Audit ClinVar 01.1 using only cached ClinVar and existing Parquet outputs."""
import argparse
import json
from pathlib import Path
from xml.etree import ElementTree

import duckdb
import pandas as pd
from PIL import Image

from .clinvar_io import ROOT, sha, sql_string
from .clinvar_eda import TABLES, INTERIM, SCOPE
from .clinvar_preprocessing import create_rules, SNV


def audit(baseline=None):
    def csv(name):
        return pd.read_csv(TABLES/f'{name}.csv', keep_default_na=False)

    artifacts = {'csv': sorted(TABLES.glob('*.csv')),
                 'png': sorted(p for p in (ROOT/'reports/figures/clinvar').glob('*.png') if int(p.name[:2])<=14),
                 'svg': sorted(p for p in (ROOT/'reports/figures/clinvar').glob('*.svg') if int(p.name[:2])<=14)}
    for name in ('asama_01_1_label_exclusions','asama_01_1_allele_missing',
                 'asama_01_1_chr22_thresholds','asama_01_1_gene_representation'):
        existing = TABLES/f'{name}.csv'
        if existing in artifacts['csv']:
            artifacts['csv'].remove(existing)
    assert [len(artifacts[k]) for k in ('csv','png','svg')] == [34,14,14]
    if baseline is not None:
        for files in artifacts.values():
            for path in files:
                assert sha(path)==sha(baseline/path.relative_to(ROOT)), path
    for path in artifacts['png']:
        with Image.open(path) as im:
            assert min(im.info['dpi'])>=299
            im.verify()
    for path in artifacts['svg']:
        assert ElementTree.parse(path).getroot().tag.endswith('}svg')
    assert {p.stem for p in artifacts['png']} == {p.stem for p in artifacts['svg']}
    assert all(not pd.read_csv(path).empty for path in artifacts['csv'])
    metadata=json.loads((ROOT/'configs/data_sources.json').read_text(encoding='utf-8'))['clinvar']
    paths=[ROOT / metadata['path']]
    raw_hashes={str(path):sha(path) for path in paths}
    assert set(raw_hashes.values())=={metadata['sha256']}
    all_path=INTERIM/'clinvar_grch38_snv_candidates.parquet'
    pilot_path=INTERIM/'clinvar_grch38_chr22_candidates.parquet'
    parquet_hashes={str(path):sha(path) for path in (all_path,pilot_path)}
    flow=csv('flow')
    assert flow.lost.tolist()==[0]+[-v for v in flow.n.diff().iloc[1:]]
    metrics=json.loads((ROOT/'logs/clinvar_metrics.json').read_text(encoding='utf-8'))
    assert flow.n.tolist()==metrics['counts']
    with duckdb.connect(str(ROOT/'logs/clinvar_work.duckdb'),read_only=True) as db:
        db.execute("SET memory_limit='3GB'")
        db.execute("SET threads=2")
        create_rules(db)
        db.execute(f"CREATE TEMP VIEW candidates AS SELECT * FROM read_parquet({sql_string(all_path)})")
        db.execute(f"CREATE TEMP VIEW pilot AS SELECT * FROM read_parquet({sql_string(pilot_path)})")
        scope_sql=', '.join(f'count(*) FILTER (WHERE {p})' for p in SCOPE.values())
        assert list(db.execute(f'SELECT {scope_sql} FROM raw').fetchall()[0])==flow.n.tolist()[:3]
        assert len(db.execute('DESCRIBE raw').fetchall())==metrics['columns']
        for name in ('Assembly','Type','ClinicalSignificance','ReviewStatus','Chromosome'):
            assert csv(name).groupby('scope').n.sum().to_dict()==dict(zip(SCOPE,flow.n.iloc[:3]))
        exclusions=db.execute(f"""WITH s AS (
           SELECT ClinicalSignificance original, norm_label(ClinicalSignificance) normalized,
                  try_cast(trim(PositionVCF) AS BIGINT) pos,
                  upper(trim(ReferenceAlleleVCF)) ref,upper(trim(AlternateAlleleVCF)) alt
           FROM raw WHERE {SNV} AND primary_chrom(Chromosome)
             AND regexp_full_match(trim(PositionVCF),'[0-9]+')
           )
           SELECT CASE WHEN normalized='uncertain significance' THEN 'Belirsiz anlam'
                WHEN starts_with(normalized,'conflicting') THEN 'Çelişkili sınıflandırma'
                WHEN normalized IN ('','-','na','not provided','not specified') THEN 'Etiket yok / belirtilmemiş'
                ELSE 'Diğer klinik etiket' END AS reason,
                original, normalized, count(*) n
           FROM s WHERE pos>0 AND regexp_full_match(ref,'[ACGT]') AND regexp_full_match(alt,'[ACGT]')
             AND ref<>alt AND binary_label(original) IS NULL
           GROUP BY ALL ORDER BY reason,n DESC,original""").df()
        got=exclusions.groupby('reason').n.sum().to_dict()
        expected=csv('exclusion_reasons').set_index('reason').n.to_dict()
        assert got=={k:v for k,v in expected.items() if k not in ('Uygun','Geçersiz VCF alanları')}
        assert exclusions.n.sum()==flow.n.iloc[3]-flow.n.iloc[4]==2747420
        assert got['Etiket yok / belirtilmemiş']+got['Diğer klinik etiket']==245511

        allele_fields=['ReferenceAllele','AlternateAllele','ReferenceAlleleVCF','AlternateAlleleVCF']
        details=[]
        for scope,predicate in SCOPE.items():
            totals=' ,'.join(
                f"count(*) FILTER (WHERE lower(trim({field})) IN ('','-','na')) "
                f", count(*) FILTER (WHERE lower(trim({field}))='na') "
                f", count(*) FILTER (WHERE trim({field})='-')"
                for field in allele_fields)
            data=db.execute(f'SELECT count(*), {totals} FROM raw WHERE {predicate}').fetchall()[0]
            for i,field in enumerate(allele_fields):
                n,na,dash=data[1+i*3:4+i*3]
                details.append((scope,field,data[0],n,na,dash,100*n/data[0]))
        alleles=pd.DataFrame(details,columns=['scope','field','total','missing','na','dash','pct'])
        assert alleles.query("scope=='Ham'").set_index('field').missing.to_dict()==csv('missing').set_index('column_name').loc[allele_fields,'missing'].to_dict()

        for name,n in [('candidates',flow.n.iloc[5]),('pilot',flow.n.iloc[6])]:
            total,unique,bad=db.execute(f"""SELECT count(*),count(DISTINCT variant_key),
                count(*) FILTER(WHERE NOT coalesce({SNV} AND primary_chrom(chrom)
                   AND pos>0 AND regexp_full_match(ref,'[ACGT]') AND regexp_full_match(alt,'[ACGT]')
                   AND ref<>alt AND variant_key=concat_ws(':',chrom,pos,ref,alt)
                   AND label=binary_label(ClinicalSignificance) AND stars IS NOT DISTINCT FROM review_stars(ReviewStatus), false))
                FROM {name}""").fetchall()[0]
            assert total==unique==n and bad==0
        assert db.execute("""SELECT count(*) FROM (
            (SELECT * FROM pilot EXCEPT ALL SELECT * FROM candidates WHERE chrom='22')
            UNION ALL
            (SELECT * FROM candidates WHERE chrom='22' EXCEPT ALL SELECT * FROM pilot)
        )""").fetchall()==[(0,)]
        thresholds=db.execute("""SELECT threshold,
          count(*) FILTER (WHERE label=0) benign,count(*) FILTER (WHERE label=1) pathogenic,
          count(label) total,100.0*count(*) FILTER (WHERE label=1)/nullif(count(label),0) pathogenic_pct
          FROM range(5) t(threshold) LEFT JOIN pilot
          ON threshold=0 OR stars>=threshold
          WHERE label IS NOT NULL OR variant_key IS NULL GROUP BY threshold ORDER BY threshold""").df()
        pilot_csv=csv('chr21_22').set_index('chrom').loc[22]
        assert tuple(thresholds.iloc[0][['benign','pathogenic']])==tuple(pilot_csv[['benign','pathogenic']])
        assert thresholds.total.is_monotonic_decreasing
        for name,query in {
          'class_balance': 'SELECT label,count(*) n FROM candidates GROUP BY label ORDER BY label',
          'candidate_chromosome': 'SELECT chrom,label,count(*) n FROM candidates GROUP BY ALL ORDER BY chrom,label',
          'review_thresholds': """SELECT threshold,label,count(*) n FROM candidates CROSS JOIN range(5) t(threshold)
               WHERE threshold=0 OR stars>=threshold GROUP BY ALL ORDER BY threshold,label""",
          'genes': """SELECT gene,count(*) n,count(*) FILTER(WHERE label=0) benign,
             count(*) FILTER(WHERE label=1) pathogenic,count(DISTINCT label)=1 single_class
             FROM (SELECT DISTINCT variant_key,label,trim(gene) gene FROM candidates,
                unnest(regexp_split_to_array(GeneSymbol,'[;,|]')) t(gene)
                WHERE lower(trim(gene)) NOT IN ('','-','na'))
             GROUP BY gene ORDER BY n DESC,gene""",
        }.items():
            actual=db.execute(query).df()
            pd.testing.assert_frame_equal(actual,csv(name)[actual.columns],check_dtype=False)
        genes=csv('genes')
        conditions={'Yalnız benign':genes.pathogenic.eq(0),
                    'Yalnız patojenik':genes.benign.eq(0),
                    'İki sınıf':genes.benign.gt(0)&genes.pathogenic.gt(0)}
        gene_summary=pd.DataFrame([
            dict(category=category, symbols=int(mask.sum()),
                 symbols_one_candidate=int((mask & genes.n.eq(1)).sum()),
                 symbols_at_least_10_candidates=int((mask & genes.n.ge(10)).sum()),
                 variant_gene_pairs=int(genes.loc[mask,'n'].sum()))
            for category,mask in conditions.items()])
        assert gene_summary.symbols.sum()==len(genes)
        assert gene_summary.symbols.iloc[:2].sum()==13098
        assert genes.single_class.sum()==13098

    assert raw_hashes=={str(path):sha(path) for path in paths}
    assert parquet_hashes=={str(path):sha(path) for path in (all_path,pilot_path)}
    for name,table in [('label_exclusions',exclusions),('allele_missing',alleles),
                       ('chr22_thresholds',thresholds),('gene_representation',gene_summary)]:
        table.to_csv(TABLES/f'asama_01_1_{name}.csv',index=False)
    result=dict(raw_hashes=raw_hashes,parquet_hashes=parquet_hashes,
                baseline_artifacts={kind:len(files) for kind,files in artifacts.items()},
                flow=flow.n.tolist(), excluded_by_reason=got, checked_genes=len(genes),
                graphics='14 PNG (300 DPI) ve 14 SVG; önceki teslimle SHA-256 eşleşti.')
    (ROOT/'logs/asama_01_1_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('baseline',nargs='?',type=Path,help='Aşama 01 çıktı kopyalarının kökü')
    audit(parser.parse_args().baseline)

