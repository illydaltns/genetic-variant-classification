"""Stream aligned transcript annotations and independent FASTA checks."""
from collections import Counter
from contextlib import ExitStack

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from .clinvar_io import ROOT, sha, sql_string
from .dbnsfp_io import CACHE, INTERIM, TABLES
from .dbnsfp_transcripts import CORE, MISSING, aligned, consequence, ids, split
from .reference_validation import load_reference, reference_status, variant_key

PILOT=ROOT/'data/interim/clinvar/clinvar_grch38_chr22_candidates.parquet'
PILOT_AUDIT=PILOT.with_name('clinvar_chr22_reference_validation.parquet')
NORMALIZED=INTERIM/'dbnsfp_chr22_normalized.parquet'
TRANSCRIPTS=INTERIM/'dbnsfp_chr22_transcript_annotations.parquet'
MISSENSE=INTERIM/'dbnsfp_chr22_missense_candidates.parquet'
REFERENCE=INTERIM/'dbnsfp_chr22_reference_validation.parquet'
TX_COLUMNS=['transcript','protein','aapos','aaref','aaalt','hgvsp_vep','hgvsp_snpeff','hgvsp_annovar',
            'hgvsc_vep','canonical','appris','tsl','gencode_basic','consequence']
ALIGN=['Ensembl_proteinid','aapos','HGVSp_VEP','HGVSp_snpEff','HGVSp_ANNOVAR','HGVSc_VEP',
       'VEP_canonical','APPRIS','TSL','GENCODE_basic']


def annotate(seq):
    source=pq.ParquetFile(CACHE)
    columns=CORE+[x for x in source.schema_arrow.names if x not in CORE and
        (x.endswith(('_score','_rankscore','_raw','_phred','_pred')) or x.startswith(('phyloP','phastCons','GERP','SiPhy')))]
    normalized_tmp=NORMALIZED.with_suffix('.tmp')
    tx_tmp=TRANSCRIPTS.with_suffix('.tmp')
    anomalies=Counter()
    offsets=0
    with ExitStack() as stack:
        norm_writer=tx_writer=None
        for batch in source.iter_batches(columns=columns,batch_size=8192):
            data=batch.to_pydict()
            summary={k:[] for k in ['row_id','chrom','pos','variant_key','reference_status','reference_base',
                                    'gene_symbols','gene_ids','transcript_ids','protein_ids','row_consequences']}
            tx={k:[] for k in ['row_id','variant_key',*TX_COLUMNS]}
            for i,values in enumerate(zip(*(data[name] for name in CORE))):
                record=dict(zip(CORE,values))
                chrom,raw_pos,ref,alt=values[:4]
                pos=int(raw_pos) if raw_pos.isdecimal() else None
                key=variant_key(chrom,pos,ref,alt)
                status,base=reference_status(seq,chrom,pos,ref,alt)
                rowid=offsets+i
                transcript_list=split(record['Ensembl_transcriptid'])
                lists=[]
                for name in ALIGN:
                    value,ok=aligned(record[name],len(transcript_list))
                    if not ok:
                        anomalies[name]+=1
                    lists.append(value)
                consequences=set()
                for transcript,core in zip(transcript_list,zip(*lists)):
                    protein,aapos,vep,snpeff,annovar,hgvsc,canonical,appris,tsl,basic=core
                    aaref,aaalt=record['aaref'],record['aaalt']
                    result=consequence(aaref,aaalt,aapos,protein,transcript,(vep,snpeff,annovar))
                    consequences.add(result)
                    if transcript not in MISSING or result=='Splice-site':
                        packed=(rowid,key,transcript,protein,aapos,aaref,aaalt,vep,snpeff,annovar,
                                hgvsc,canonical,appris,tsl,basic,result)
                        for target,value in zip(tx.values(),packed):
                            target.append(value)
                packed=(rowid,chrom,pos,key,status,base,ids(record['genename']),ids(record['Ensembl_geneid']),
                        ids(record['Ensembl_transcriptid']),ids(record['Ensembl_proteinid']),sorted(consequences))
                for target,value in zip(summary.values(),packed):
                    target.append(value)
            arrays=[pa.array(summary[k],type=pa.int64() if k in ('pos','row_id') else
                            pa.list_(pa.string()) if k.endswith(('symbols','ids','consequences')) else pa.string())
                    for k in summary]
            norm=pa.Table.from_arrays([*batch.columns,*arrays],names=[*columns,*summary])
            transcripts=pa.Table.from_arrays([pa.array(vals,type=pa.int64() if k=='row_id' else pa.string())
                for k,vals in tx.items()],names=list(tx))
            if norm_writer is None:
                norm_writer=stack.enter_context(pq.ParquetWriter(normalized_tmp,norm.schema,compression='zstd'))
                tx_writer=stack.enter_context(pq.ParquetWriter(tx_tmp,transcripts.schema,compression='zstd'))
            norm_writer.write_table(norm)
            tx_writer.write_table(transcripts)
            offsets+=batch.num_rows
    assert offsets==source.metadata.num_rows
    normalized_tmp.replace(NORMALIZED)
    tx_tmp.replace(TRANSCRIPTS)
    return anomalies


def audit_clinvar(seq):
    table=pq.read_table(PILOT,columns=['variant_key','chrom','pos','ref','alt','label'])
    results=[reference_status(seq,*args) for args in zip(*(table[k].to_pylist() for k in ('chrom','pos','ref','alt')))]
    output=table.append_column('reference_status',pa.array([r[0] for r in results]))
    output=output.append_column('reference_base',pa.array([r[1] for r in results],type=pa.string()))
    pq.write_table(output,PILOT_AUDIT,compression='zstd')


def variant_tables(db):
    db.execute(f'CREATE VIEW normalized AS SELECT * FROM read_parquet({sql_string(NORMALIZED)})')
    db.execute(f'CREATE VIEW transcripts AS SELECT * FROM read_parquet({sql_string(TRANSCRIPTS)})')
    db.execute("""CREATE TEMP TABLE variants AS SELECT variant_key,any_value(chrom) chrom, any_value(pos) pos,
       any_value(ref) ref,any_value(alt) alt,any_value(reference_status) reference_status,
       any_value(reference_base) reference_base,count(*) source_rows,
       list_sort(list_distinct(flatten(list(gene_symbols)))) genes,
       list_sort(list_distinct(flatten(list(gene_ids)))) gene_ids,
       list_sort(list_distinct(flatten(list(transcript_ids)))) transcripts,
       list_sort(list_distinct(flatten(list(protein_ids)))) proteins,
       list_sort(list_distinct(flatten(list(row_consequences)))) consequences
       FROM normalized WHERE variant_key IS NOT NULL GROUP BY variant_key""")
    db.execute(f"""COPY (SELECT variant_key,chrom,pos,ref,alt,reference_status,reference_base,source_rows
        FROM variants ORDER BY pos,ref,alt) TO {sql_string(REFERENCE)} (FORMAT PARQUET,COMPRESSION ZSTD)""")
    db.execute(f"""COPY (SELECT * FROM variants WHERE list_contains(consequences,'Missense')
        AND reference_status='Eşleşti' ORDER BY pos,ref,alt) TO {sql_string(MISSENSE)} (FORMAT PARQUET,COMPRESSION ZSTD)""")

