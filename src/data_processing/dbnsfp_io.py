"""Verified streaming ingestion of dbNSFP v4.1a chromosome 22."""
import gzip
import hashlib
import json
from pathlib import Path

import pyarrow as pa
import pyarrow.csv as csv
import pyarrow.parquet as pq

from .clinvar_io import ROOT, sha
from ..utils.resource_monitor import ResourceMonitor, atomic_json

RAW=ROOT/'data/raw/dbnsfp'
TABLES=ROOT/'reports/tables/dbnsfp'
INTERIM=ROOT/'data/interim/dbnsfp'
LOGS=ROOT/'logs'
DATA=RAW/'dbNSFP4.1a_variant.chr22.gz'
README=RAW/'dbNSFP4.1a.readme.txt'
CACHE=LOGS/'dbnsfp_chr22_source.parquet'
META=LOGS/'dbnsfp_ingest.json'
SOURCE='https://zenodo.org/records/4323592'
MD5={DATA:'3a92fa6bdf3058cccaa09ad781602fbd',README:'77112c5c31749301b4abbce2a04931ff'}


def file_md5(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'md5').hexdigest()


def ingest():
    for path,expected in MD5.items():
        if file_md5(path)!=expected:
            raise ValueError(f'Zenodo MD5 eşleşmedi: {path}')
    if CACHE.is_file() and META.is_file():
        old=json.loads(META.read_text(encoding='utf8'))
        if old['sha256']==sha(DATA) and pq.ParquetFile(CACHE).metadata.num_rows==old['rows']:
            return old
    with ResourceMonitor(LOGS/'dbnsfp_ingest_checkpoint.json') as monitor:
        with gzip.open(DATA,'rt',encoding='utf-8') as stream:
            header=stream.readline().rstrip('\r\n').split('\t')
        required={'#chr','pos(1-based)','ref','alt','aaref','aaalt','aapos','Ensembl_transcriptid'}
        if len(set(header))!=len(header) or not required.issubset(header):
            raise ValueError('dbNSFP başlığı beklenen şemaya uymuyor')
        intermediate=CACHE.with_suffix('.tmp')
        rows=0
        with gzip.open(DATA,'rb') as stream:
            reader=csv.open_csv(stream,read_options=csv.ReadOptions(block_size=8*1024**2),
                parse_options=csv.ParseOptions(delimiter='\t',quote_char=False),
                convert_options=csv.ConvertOptions(column_types={name:pa.string() for name in header},
                    strings_can_be_null=False))
            with pq.ParquetWriter(intermediate,reader.schema,compression='zstd') as writer:
                for batch in reader:
                    writer.write_batch(batch)
                    rows+=batch.num_rows
        if pq.ParquetFile(intermediate).metadata.num_rows!=rows:
            raise ValueError('Parquet satır sayısı eşleşmedi')
        intermediate.replace(CACHE)
    details=dict(path=str(DATA),version='4.1a',release_date='2020-06-16',source=SOURCE,
        source_md5=MD5[DATA],readme_md5=MD5[README],readme_sha256=sha(README),sha256=sha(DATA),
        compressed_bytes=DATA.stat().st_size,cache_bytes=CACHE.stat().st_size,rows=rows,
        gzip_to_eof=True,delimiter='\t',columns=header,reference_assembly='GRCh38',
        license='CC BY-NC 4.0; bileşen sağlayıcılarının koşulları ayrıca uygulanabilir',
        resources=monitor.results(ROOT))
    atomic_json(META,details)
    return details


if __name__=='__main__':
    result=ingest()
    print(result['rows'],len(result['columns']),result['cache_bytes'],flush=True)

