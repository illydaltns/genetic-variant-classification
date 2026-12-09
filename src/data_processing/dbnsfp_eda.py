"""Run independent full chromosome 22 QC and the ClinVar pilot FASTA check."""
from collections import Counter
import json
import logging
import re

import duckdb
import pandas as pd
import pyarrow.parquet as pq

from .clinvar_io import ROOT, ident, sha, sql_string
from .dbnsfp_io import CACHE, DATA, README, INTERIM, LOGS, TABLES, ingest
from .dbnsfp_preprocessing import NORMALIZED, TRANSCRIPTS, MISSENSE, REFERENCE, PILOT_AUDIT, annotate, audit_clinvar, variant_tables
from .reference_validation import ACCESSION, CHR22_LENGTH, DOWNLOAD, FASTA, URL, load_reference
from ..utils.resource_monitor import ResourceMonitor, atomic_json


def write(db,name,sql):
    db.execute(f'COPY ({sql}) TO {sql_string(TABLES/(name+".csv"))} (HEADER)')


def connect():
    db=duckdb.connect()
    db.execute("SET memory_limit='2300MB'")
    db.execute("SET threads=2")
    db.execute("SET preserve_insertion_order=false")
    db.execute(f"SET temp_directory={sql_string(LOGS/'dbnsfp-spill')}")
    db.execute(f'CREATE VIEW raw AS SELECT * FROM read_parquet({sql_string(CACHE)})')
    return db


def definitions():
    text=README.read_text(encoding='utf8',errors='replace')
    section=text.split('Columns of dbNSFP_variant:',1)[1].split('Columns of dbNSFP_gene:',1)[0]
    starts=list(re.finditer(r'(?m)^(\d+)\s+([^\s:]+)\s*:',section))
    result={}
    for i,m in enumerate(starts):
        end=starts[i+1].start() if i+1<len(starts) else len(section)
        result[int(m[1])]=(m[2],' '.join(section[m.end():end].split())[:1250])
    return result


def group(name,index):
    if re.search(r'ClinVar|dbSNP|^hg1[89]|^Ensembl|^UniProt|^HGV|^APPRIS|canonical|GENCODE|^TSL|^rs_',name,re.I) or index in (0,1,2,3,12):
        return 'D'
    if re.search(r'gnomad|1000g|^ESP|^ExAC|^UK10K|^TOPMed',name,re.I):
        return 'B'
    if re.search(r'phyloP|phastCons|GERP|SiPhy|^bStatistic|^aa(ref|alt|pos)$|refcodon|codon|strand|Interpro|^Ancestral',name,re.I):
        return 'A'
    if 36<=index<150:
        return 'C'
    return 'D'


def profile(db,columns,total):
    doc=definitions()
    rows=[]
    for index,name in enumerate(columns):
        ref,description=doc.get(index+1,('',''))
        documented=ref.lstrip('#').lower()==name.lstrip('#').lower()
        if not documented:
            exact=[(i,d) for i,(k,d) in doc.items() if k.lstrip('#').lower()==name.lstrip('#').lower()]
            if exact:
                index_ref,description=exact[0]
                documented=True
        else:
            index_ref=index+1
        feature_group=group(name,index)
        sep='[,;]' if re.search(r'multiple|separat',description,re.I) and re.search(r',|;',description) else '[;]'
        if re.search(r'separated by "[,]"',description,re.I):
            sep='[,;]'
        if name=='SiPhy_29way_pi':
            sep=':'
        expected_numeric=bool(re.search(r'score|_raw|_phred|_AF$|_AC$|_AN$|phyloP|phastCons|GERP|SiPhy',name,re.I))
        statement=f"""WITH f AS (SELECT {ident(name)} s,count(*) n FROM raw GROUP BY 1), v AS (
            SELECT s,n,regexp_split_to_array(s,{sql_string(sep)}) parts FROM f), p AS (
            SELECT *,len(parts) k,len(list_filter(parts,lambda x: trim(x) IN ('','.'))) missing,
              len(list_filter(parts,lambda x: trim(x) NOT IN ('','.') AND
                  NOT coalesce(isfinite(try_cast(trim(x) AS DOUBLE)),false))) invalid FROM v)
            SELECT count(*) distinct_strings,
              coalesce(sum(n) FILTER(WHERE s='.'),0)::BIGINT dots,
              coalesce(sum(n) FILTER(WHERE s=''),0)::BIGINT blank,
              coalesce(sum(n) FILTER(WHERE k=missing),0)::BIGINT fully_missing,
              coalesce(sum(n) FILTER(WHERE missing>0 AND missing<k),0)::BIGINT partly_missing,
              coalesce(sum(n) FILTER(WHERE k>1),0)::BIGINT multi_rows,
              sum(k*n)::BIGINT components,sum(missing*n)::BIGINT missing_components,
              sum(invalid*n)::BIGINT non_numeric_components,
              coalesce(sum(n) FILTER(WHERE s='NA'),0)::BIGINT na_token
            FROM p"""
        row=db.execute(statement).df().iloc[0].to_dict()
        typed='Tümü eksik' if row['fully_missing']==total else (
            'Sayısal liste' if row['multi_rows'] else 'Sayısal skaler') if not row['non_numeric_components'] else (
            'Metin / liste' if row['multi_rows'] else 'Metin / kategorik')
        row.update(column=name,source_index=index+1,total=total,raw_dtype='VARCHAR',inferred_dtype=typed,
            group=feature_group,missing_pct=100*row['fully_missing']/total,
            missing_component_pct=100*row['missing_components']/row['components'],
            expected_numeric=expected_numeric,conversion_failures=row['non_numeric_components'] if expected_numeric else None,
            documented=bool(documented),readme_field=index_ref if documented else '',
            separator=sep if row['multi_rows'] else '',
            transcript_specific=bool(re.search(r'corresponding to|matching|transcript.specific',description,re.I)),
            readme_note=description if documented else '')
        rows.append(row)
        if (index+1)%40==0:
            print(f'Profil: {index+1}/{len(columns)} sütun',flush=True)
    frame=pd.DataFrame(rows)
    frame.drop(columns='readme_note').to_csv(TABLES/'column_profile.csv',index=False)
    return frame


def qc(db, reused_raw=False):
    for name,sql in {
        'sample': 'SELECT * FROM raw LIMIT 5',
        'variant_quality': """SELECT reference_status,count(*) n,count(DISTINCT variant_key) unique_keys
            FROM normalized GROUP BY 1 ORDER BY n DESC""",
        'reference_dbnsfp': 'SELECT reference_status,count(*) n FROM variants GROUP BY 1',
        'reference_clinvar': f'SELECT label,reference_status,count(*) n FROM read_parquet({sql_string(PILOT_AUDIT)}) GROUP BY 1,2',
        'reference_exceptions_dbnsfp': "SELECT variant_key,pos,ref,alt,reference_base,reference_status FROM variants WHERE reference_status<>'Eşleşti' ORDER BY pos",
        'reference_exceptions_clinvar': f"""SELECT * FROM read_parquet({sql_string(PILOT_AUDIT)})
            WHERE reference_status<>'Eşleşti' ORDER BY pos""",
        'multiplicity': 'SELECT source_rows,count(*) variants FROM variants GROUP BY 1 ORDER BY 1',
        'positions_multiple_alt': """SELECT count(*) loci FROM (
            SELECT chrom,pos FROM variants GROUP BY 1,2 HAVING count(DISTINCT alt)>1)""",
        'molecular_transcripts': 'SELECT consequence,count(*) n FROM transcripts GROUP BY 1 ORDER BY n DESC',
        'molecular_variants': """SELECT consequence,count(*) n FROM variants,
            unnest(consequences) u(consequence) GROUP BY 1 ORDER BY n DESC""",
        'amino_pairs': """SELECT aaref,aaalt,count(*) n FROM transcripts
            WHERE consequence='Missense' GROUP BY 1,2 ORDER BY aaref,aaalt""",
        'amino_positions': """SELECT floor(try_cast(aapos AS BIGINT)/100)::BIGINT*100 lower_aa,count(*) n
            FROM transcripts WHERE consequence='Missense' GROUP BY 1 ORDER BY 1""",
        'genes': """SELECT gene,count(*) n FROM variants,unnest(genes) u(gene)
            GROUP BY 1 ORDER BY n DESC,gene""",
        'identifier_counts': """SELECT len(genes) genes,len(transcripts) transcripts,len(proteins) proteins,
            count(*) n FROM variants GROUP BY 1,2,3 ORDER BY n DESC""",
        'multiple_annotations': """SELECT variant_key,source_rows,len(genes) gene_count,
            len(transcripts) transcript_count,len(proteins) protein_count,
            array_to_string(consequences,';') outcome FROM variants
            WHERE source_rows>1 AND len(consequences)>1 ORDER BY source_rows DESC,variant_key LIMIT 250""",
        'canonical_coverage': """SELECT count(DISTINCT variant_key) FILTER(WHERE canonical='YES') canonical_any,
            count(DISTINCT variant_key) FILTER(WHERE canonical='YES' AND consequence='Missense') canonical_missense,
            count(DISTINCT variant_key) FILTER(WHERE starts_with(appris,'principal')) appris_any,
            count(DISTINCT variant_key) FILTER(WHERE starts_with(appris,'principal') AND consequence='Missense') appris_missense,
            count(DISTINCT variant_key) FILTER(WHERE consequence='Missense') any_missense
            FROM transcripts""",
    }.items():
        logging.info(name)
        write(db,name,sql)
    if not reused_raw:
        fields=','.join(ident(x) for x in pq.ParquetFile(CACHE).schema_arrow.names)
        write(db,'exact_duplicates',f"""SELECT count(*) groups,coalesce(sum(n-1),0)::BIGINT extra_rows
            FROM (SELECT count(*) n FROM raw r WHERE hash(r) IN
            (SELECT hash(t) FROM raw t GROUP BY 1 HAVING count(*)>1) GROUP BY {fields} HAVING count(*)>1)""")
    summary=db.execute("""SELECT count(*) unique_variants,count(DISTINCT pos) positions,
        count(*) FILTER(WHERE len(transcripts)>1) multiple_transcripts,
        count(*) FILTER(WHERE len(genes)>1) multiple_genes,
        count(*) FILTER(WHERE len(proteins)>1) multiple_proteins,
        count(*) FILTER(WHERE len(genes)=0) missing_gene_symbol,
        count(*) FILTER(WHERE len(gene_ids)=0) missing_gene_id,
        count(*) FILTER(WHERE len(transcripts)=0) missing_transcript,
        count(*) FILTER(WHERE len(proteins)=0) missing_protein,
        count(*) FILTER(WHERE list_contains(consequences,'Missense')) missense,
        count(*) FILTER(WHERE NOT list_contains(consequences,'Missense') AND
          len(list_filter(consequences,lambda x:x IN ('Splice-site','Stop-gain','Stop-loss','Synonymous')))>0) other_known,
        count(*) FILTER(WHERE len(list_filter(consequences,lambda x:x IN
          ('Splice-site','Stop-gain','Stop-loss','Synonymous','Missense')))=0) unknown,
        count(*) FILTER(WHERE len(list_filter(consequences,lambda x:x IN
          ('Splice-site','Stop-gain','Stop-loss','Synonymous','Missense')))>1) multiple_known_consequences,
        count(*) FILTER(WHERE source_rows>1) repeated_variant_keys,
        sum(source_rows-1)::BIGINT extra_key_rows FROM variants""").df().iloc[0].to_dict()
    for field in ('genes','gene_ids','transcripts','proteins'):
        summary['unique_'+field]=db.execute(f'SELECT count(DISTINCT value) FROM variants, unnest({field}) u(value)').fetchall()[0][0]
    return summary


def main():
    logging.basicConfig(filename=LOGS/'dbnsfp_eda.log',encoding='utf8',level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')
    try:
        meta=ingest()
        from pathlib import Path
        from .dbnsfp_preprocessing import PILOT
        pinned = json.loads((ROOT/'configs/data_sources.json').read_text(encoding='utf8'))
        clinvar = ROOT/pinned['clinvar']['path']
        if sha(clinvar) != pinned['clinvar']['sha256']:
            raise ValueError('ClinVar kaynağı sabit arşivle eşleşmedi')
        protected={str(path):sha(path) for path in
            [clinvar,PILOT,PILOT.with_name('clinvar_grch38_snv_candidates.parquet'),DATA,README,FASTA]}
        if protected[str(FASTA)] != pinned['reference_chr22']['sha256']:
            raise ValueError('FASTA SHA-256 eşleşmedi')
        assert all(sha(Path(path))==digest for path,digest in protected.items())
        with ResourceMonitor(LOGS/'dbnsfp_resource_checkpoint.json') as monitor:
            seq=load_reference()
            print('FASTA doğrulaması ve transkript çözümü',flush=True)
            anomalies=annotate(seq)
            audit_clinvar(seq)
            pd.DataFrame([{'column':c,'misaligned_rows':anomalies[c]} for c in
               ('Ensembl_proteinid','aapos','HGVSp_VEP','HGVSp_snpEff','HGVSp_ANNOVAR','HGVSc_VEP',
                'VEP_canonical','APPRIS','TSL','GENCODE_basic')]).to_csv(TABLES/'alignment.csv',index=False)
            with connect() as db:
                variant_tables(db)
                summary=qc(db)
                print('Genomik kalite tamamlandı',summary,flush=True)
                fields=profile(db,meta['columns'],meta['rows'])
                from .dbnsfp_statistics import statistics
                stats=statistics(db,fields)
            from .dbnsfp_documentation import dictionary
            dictionary(fields)
        meta.update(annotation='GENCODE 29 / Ensembl 94 (Ekim 2018)',dbsnp='151',clinvar_component='20200609',
            population_sources=['1000 Genomes','ESP','ExAC 0.3','gnomAD exome 2.1','gnomAD genome 3.0','UK10K'])
        manifest=ROOT/'configs/data_sources.json'
        existing=json.loads(manifest.read_text(encoding='utf8'))
        existing.update(dbnsfp=meta,reference_chr22=dict(accession=ACCESSION,assembly='GRCh38.p14 Primary Assembly',
            length=CHR22_LENGTH,path=str(FASTA),sha256=sha(FASTA),source=URL,download=DOWNLOAD,
            unknown_bases=seq.count(b'N'), ambiguity_codes={chr(base):seq.count(base) for base in b'RYSWKMBDHV' if seq.count(base)}))
        atomic_json(LOGS/'dbnsfp_input.json', existing)
        assert all(sha(Path(path))==digest for path,digest in protected.items())
        summary.update(rows=meta['rows'],columns=len(meta['columns']),
           transcript_annotations=pq.ParquetFile(TRANSCRIPTS).metadata.num_rows,
           strict_missense_candidates=pq.ParquetFile(MISSENSE).metadata.num_rows)
        assert summary['unique_variants']==pq.ParquetFile(REFERENCE).metadata.num_rows
        assert pq.ParquetFile(NORMALIZED).metadata.num_rows==meta['rows']
        assert summary['unknown']+summary['missense']+summary['other_known']==summary['unique_variants']
        result=dict(summary=summary,numeric=stats,source=meta,reference=existing['reference_chr22'],
              analysis_resources=monitor.results(ROOT),protected_sha256=protected,
              output_bytes={str(path.relative_to(ROOT)):path.stat().st_size for path in
                [*INTERIM.glob('*.parquet'),PILOT_AUDIT,*TABLES.glob('*.csv')]})
        atomic_json(LOGS/'dbnsfp_metrics.json', result)
        logging.info('Tamamlandı %s',summary)
    except Exception:
        logging.exception('dbNSFP analiz hatası')
        raise


if __name__=='__main__':
    main()



