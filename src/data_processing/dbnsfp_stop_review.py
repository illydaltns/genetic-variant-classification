"""Refresh only the affected transcript outcomes when reviewing stop notation."""
from collections import defaultdict
import json

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from .dbnsfp_eda import connect, qc
from ..utils.resource_monitor import atomic_json
from .dbnsfp_io import LOGS
from .dbnsfp_preprocessing import NORMALIZED, TRANSCRIPTS, MISSENSE, variant_tables
from .dbnsfp_transcripts import consequence


def rewrite(path,column, transform):
    original=pq.ParquetFile(path)
    temp=path.with_suffix('.review.tmp')
    index=original.schema_arrow.get_field_index(column)
    with pq.ParquetWriter(temp,original.schema_arrow,compression='zstd') as writer:
        for batch in original.iter_batches(batch_size=16384):
            table=pa.Table.from_batches([batch])
            replacement=pa.array(transform(table),type=original.schema_arrow.field(index).type)
            writer.write_table(table.set_column(index,column,replacement))
    original.close()
    temp.replace(path)


def main():
    changes=defaultdict(set)
    def adjust(table):
        old=table['consequence'].to_pylist()
        mask=pc.or_(pc.equal(table['aaref'],'X'),pc.equal(table['aaalt'],'X'))
        if not pc.any(mask).as_py():
            return old
        indices=pc.indices_nonzero(mask).to_pylist()
        part=table.take(indices).to_pydict()
        for j,i in enumerate(indices):
            tx=part['transcript'][j]
            revised=consequence(part['aaref'][j],part['aaalt'][j],part['aapos'][j],
                part['protein'][j],tx,(part['hgvsp_vep'][j],part['hgvsp_snpeff'][j],part['hgvsp_annovar'][j]))
            changes[part['row_id'][j]].add(revised)
            old[i]=revised
        return old
    rewrite(TRANSCRIPTS,'consequence',adjust)
    def aggregate(table):
        old=table['row_consequences'].to_pylist()
        return [sorted(changes.get(row,previous)) for row,previous in zip(table['row_id'].to_pylist(),old)]
    rewrite(NORMALIZED,'row_consequences',aggregate)
    with connect() as db:
        variant_tables(db)
        revised=qc(db, reused_raw=True)
    path=LOGS/'dbnsfp_metrics.json'
    metrics=json.loads(path.read_text(encoding='utf8'))
    metrics['summary'].update(revised,strict_missense_candidates=pq.ParquetFile(MISSENSE).metadata.num_rows)
    s=metrics['summary']
    assert s['unknown']+s['missense']+s['other_known']==s['unique_variants']
    metrics['stop_notation_review']=dict(affected_source_rows=len(changes),method='X yalnız tutarlı HGVS Ter/* kanıtıyla stop olarak sayıldı')
    for file in (NORMALIZED,TRANSCRIPTS,MISSENSE):
        metrics['output_bytes'][str(file.relative_to(LOGS.parent))]=file.stat().st_size
    atomic_json(path,metrics)
    print(revised,flush=True)


if __name__=='__main__':
    main()

