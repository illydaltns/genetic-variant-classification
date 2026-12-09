"""Read and validate the source without extracting the gzip to disk."""
from pathlib import Path
from datetime import datetime
import gzip
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / 'data/raw/clinvar'
SOURCE = 'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/variant_summary_2026-12.txt.gz'
OFFICIAL_MD5 = '0df8dab38e3446f6ca6c5a2457778bb4'
MD5_URL = 'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz.md5'
EXPECTED = '7d914c8f4bb038110e3a3f79ae6771459a0c4df5b457f72a484fd16cc0cbf647'
REQUIRED = set('AlleleID VariationID Assembly Type GeneID GeneSymbol ClinicalSignificance ReviewStatus Chromosome PositionVCF ReferenceAlleleVCF AlternateAlleleVCF'.split())


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def sql_string(value):
    return "'" + str(value).replace("'", "''") + "'"


def ident(column):
    return '"' + column.replace('"', '""') + '"'


def load_raw(db, verify_gzip=True, chromosome=None):
    pinned = json.loads((ROOT / 'configs/data_sources.json').read_text(encoding='utf-8'))['clinvar']
    path = ROOT / pinned['path']
    original_hash = sha(path)
    if original_hash != pinned['sha256']:
        raise ValueError('ClinVar SHA-256 eşleşmedi. scripts/verify_data.py clinvar ile denetleyin.')
    with gzip.open(path, 'rt', encoding='utf-8', newline='') as stream:
        header = next(stream).rstrip('\r\n').split('\t')
    columns = [header[0].removeprefix('#'), *header[1:]]
    if not REQUIRED.issubset(columns) or len(set(columns)) != len(columns):
        raise ValueError('Beklenmeyen ClinVar şeması')
    if verify_gzip:
        with gzip.open(path, 'rb') as stream:
            while stream.read(8 * 1024 * 1024):
                pass
    stats = path.stat()
    metadata = dict(name=path.name, original_name=pinned["original_name"], path=pinned["path"],
                    compressed_bytes=stats.st_size,
                    local_modified=datetime.fromtimestamp(stats.st_mtime).astimezone().isoformat(),
                    official_archive_url=SOURCE, sha256=original_hash, gzip_crc_and_size_verified=verify_gzip,
                    format='gzip UTF-8 TSV', delimiter='\t', header=header)
    if original_hash == EXPECTED and stats.st_size == 458604222:
        metadata.update(archive_version='2026-12', archive_release_date='2026-12-03',
                        ncbi_current_md5=OFFICIAL_MD5, ncbi_current_md5_url=MD5_URL,
                        provenance='NCBI arşiv adı ve sıkıştırılmış bayt boyutu eşleşiyor. Yerel dosyanın MD5 değeri NCBI yayındaki varyant özeti MD5 değeriyle eşleşti.')
    else:
        metadata.update(archive_version=None, archive_release_date=None)
    schema = '{' + ','.join(sql_string(col) + ":'VARCHAR'" for col in columns) + '}'
    predicate = f" WHERE trim(Chromosome)={sql_string(chromosome)}" if chromosome is not None else ""
    db.execute(f"""CREATE TABLE raw AS SELECT * FROM read_csv({sql_string(path)},
               columns={schema}, delim='\t', header=true, quote='', escape='',
               force_not_null={json.dumps(columns)}, parallel=false, auto_detect=false){predicate}""")
    return path, metadata, columns


