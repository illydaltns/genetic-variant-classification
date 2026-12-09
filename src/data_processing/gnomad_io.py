"""Stream gnomAD v4.1.1 exomes chromosome 22 sites VCF into a per-allele Parquet table.

The bgzip file is never decompressed to disk or held in memory. BGZF block
boundaries are indexed from the block headers, groups of blocks are parsed in
parallel worker processes and every worker writes its own Parquet part. A line
that crosses a group boundary is completed by the earlier group and skipped by
the later one, so every VCF row is parsed exactly once.
"""
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import re
import struct
import zlib

import pyarrow as pa
import pyarrow.parquet as pq

from .clinvar_io import ROOT, sha, sql_string

CONFIG = ROOT/'configs/gnomad_source.json'
INTERIM = ROOT/'data/interim/gnomad'
PARQUET = INTERIM/'gnomad_exomes_chr22.parquet'
LOGS = ROOT/'logs'
PARTS = LOGS/'gnomad_parts'

POPULATIONS = ('afr', 'amr', 'asj', 'eas', 'fin', 'mid', 'nfe', 'remaining', 'sas')
# INFO fields with one value per alternate allele (VCF Number=A).
PER_ALLELE_INT = ('AC', 'nhomalt', 'AC_grpmax', 'AN_grpmax', 'nhomalt_grpmax')
PER_ALLELE_FLOAT = ('AF', 'AF_grpmax', 'faf95', 'faf99', 'fafmax_faf95_max',
                    *(f'AF_{p}' for p in POPULATIONS))
PER_ALLELE_STR = ('grpmax', 'fafmax_faf95_max_gen_anc')
# INFO fields with one value per VCF row (Number=1).
PER_ROW_INT = ('AN', 'n_alt_alleles')
PER_ROW_STR = ('allele_type', 'variant_type')
FLAGS = ('lcr', 'segdup', 'non_par', 'was_mixed')
WANTED = (*PER_ALLELE_INT, *PER_ALLELE_FLOAT, *PER_ALLELE_STR, *PER_ROW_INT, *PER_ROW_STR)
INFO_PATTERN = re.compile(r'(?:^|;)(' + '|'.join(map(re.escape, WANTED)) + r')=([^;]*)')
FLAG_PATTERN = re.compile(r'(?:^|;)(' + '|'.join(FLAGS) + r')(?=;|$)')
BASES = frozenset('ACGT')

SCHEMA = pa.schema([
    ('variant_key', pa.string()), ('chrom', pa.string()), ('pos', pa.int64()),
    ('ref', pa.string()), ('alt', pa.string()), ('rsid', pa.string()),
    ('filter', pa.string()), ('is_snv', pa.bool_()), ('allele_index', pa.int8()),
    ('row_alt_count', pa.int8()),
    *[(name.lower(), pa.int64()) for name in PER_ALLELE_INT],
    *[(name.lower(), pa.float64()) for name in PER_ALLELE_FLOAT],
    *[(name.lower(), pa.string()) for name in PER_ALLELE_STR],
    ('an', pa.int64()), ('n_alt_alleles', pa.int64()),
    *[(name, pa.string()) for name in PER_ROW_STR],
    *[(name, pa.bool_()) for name in FLAGS],
])


def number(text, kind):
    """Return None for VCF missing values instead of inventing zero."""
    if text in ('', '.', 'NA', 'nan'):
        return None
    try:
        return kind(text)
    except ValueError:
        return None


def key(chrom, pos, ref, alt):
    """ClinVar-compatible key: chromosome without the chr prefix, 1-based VCF position."""
    return f"{chrom.removeprefix('chr')}:{pos}:{ref}:{alt}"


def parse_line(line):
    """Split one VCF data line into one record per alternate allele."""
    chrom, pos, rsid, ref, alts, _qual, filt, info = line.rstrip('\r\n').split('\t', 7)
    alternatives = alts.split(',')
    found = dict(INFO_PATTERN.findall(info))
    flags = set(FLAG_PATTERN.findall(info))
    count = len(alternatives)
    per_allele = {}
    for names, kind in ((PER_ALLELE_INT, int), (PER_ALLELE_FLOAT, float), (PER_ALLELE_STR, str)):
        for name in names:
            raw = found.get(name)
            parts = raw.split(',') if raw is not None else ['.'] * count
            if len(parts) != count:
                parts = ['.'] * count
            per_allele[name] = [number(p, kind) if kind is not str else (None if p in ('', '.') else p)
                                for p in parts]
    row = {name: number(found.get(name, '.'), int) for name in PER_ROW_INT}
    row.update({name: found.get(name) for name in PER_ROW_STR})
    row.update({name: name in flags for name in FLAGS})
    plain = chrom.removeprefix('chr')
    position = int(pos)
    records = []
    for index, alt in enumerate(alternatives):
        record = {'variant_key': key(chrom, position, ref, alt), 'chrom': plain, 'pos': position,
                  'ref': ref, 'alt': alt, 'rsid': None if rsid == '.' else rsid, 'filter': filt,
                  'is_snv': ref in BASES and alt in BASES and ref != alt,
                  'allele_index': index + 1, 'row_alt_count': count}
        for name, values in per_allele.items():
            record[name.lower()] = values[index]
        record['an'] = row['AN']
        record['n_alt_alleles'] = row['n_alt_alleles']
        for name in (*PER_ROW_STR, *FLAGS):
            record[name] = row[name]
        records.append(record)
    return records


def block_offsets(path):
    """Read only BGZF headers and return the start offset of every block."""
    offsets = []
    size = path.stat().st_size
    with path.open('rb') as stream:
        position = 0
        while position < size:
            stream.seek(position)
            header = stream.read(18)
            if len(header) < 18 or header[:4] != b'\x1f\x8b\x08\x04' or header[12:14] != b'BC':
                raise ValueError(f'BGZF başlığı geçersiz: bayt {position}')
            block_size = struct.unpack('<H', header[16:18])[0] + 1
            offsets.append(position)
            position += block_size
    return offsets


def iter_text(stream, start, end):
    """Decompress BGZF members in [start, end); end None means until EOF."""
    stream.seek(start)
    position = start
    while end is None or position < end:
        header = stream.read(18)
        if len(header) < 18:
            return
        block_size = struct.unpack('<H', header[16:18])[0] + 1
        body = stream.read(block_size - 18)
        position += block_size
        data = zlib.decompress(header + body, wbits=31)
        if data:
            yield data


def parse_group(task):
    """Worker: parse the rows that start inside one group of blocks."""
    path, index, start, end, part = task
    columns = {field.name: [] for field in SCHEMA}
    stats = {'vcf_rows': 0, 'header_lines': 0}
    writer = None

    def flush():
        nonlocal writer
        if not columns['variant_key']:
            return
        table = pa.Table.from_pydict(columns, schema=SCHEMA)
        if writer is None:
            writer = pq.ParquetWriter(part, SCHEMA, compression='zstd')
        writer.write_table(table)
        for values in columns.values():
            values.clear()

    def handle(line):
        if line.startswith('#'):
            stats['header_lines'] += 1
            return
        if not line.strip():
            return
        stats['vcf_rows'] += 1
        for record in parse_line(line):
            for name, value in record.items():
                columns[name].append(value)
        if len(columns['variant_key']) >= 50_000:
            flush()

    with open(path, 'rb') as stream:
        pending = b''
        skip_first = index > 0
        for data in iter_text(stream, start, end):
            data = pending + data
            lines = data.split(b'\n')
            pending = lines.pop()
            for raw in lines:
                if skip_first:
                    skip_first = False
                    continue
                handle(raw.decode('utf-8'))
        if end is not None:
            # Complete the row that crosses into the next group.
            for data in iter_text(stream, end, None):
                cut = data.find(b'\n')
                if cut >= 0:
                    pending += data[:cut]
                    break
                pending += data
        if pending and not skip_first:
            handle(pending.decode('utf-8'))
    flush()
    if writer is not None:
        writer.close()
    return stats


def ingest(path, workers=None, groups=240):
    """Parse the whole file in parallel and publish the final Parquet atomically."""
    import duckdb
    INTERIM.mkdir(parents=True, exist_ok=True)
    PARTS.mkdir(parents=True, exist_ok=True)
    for old in PARTS.glob('*.parquet'):
        old.unlink()
    offsets = block_offsets(path)
    # The final BGZF member is the empty EOF marker.
    step = max(1, len(offsets) // groups)
    starts = offsets[::step]
    tasks = []
    for i, start in enumerate(starts):
        end = starts[i + 1] if i + 1 < len(starts) else None
        tasks.append((str(path), i, start, end, str(PARTS/f'part_{i:05d}.parquet')))
    workers = workers or max(1, min(10, (os.cpu_count() or 2) - 2))
    totals = {'vcf_rows': 0, 'header_lines': 0}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for stats in pool.map(parse_group, tasks):
            for name, value in stats.items():
                totals[name] += value
    temp = PARQUET.with_suffix('.parquet.tmp')
    with duckdb.connect() as db:
        db.execute("SET memory_limit='4GB'")
        db.execute(f"SET temp_directory={sql_string(LOGS/'gnomad-spill')}")
        db.execute(f"""COPY (SELECT * FROM read_parquet({sql_string(PARTS/'*.parquet')})
                   ORDER BY pos, ref, alt) TO {sql_string(temp)} (FORMAT PARQUET, COMPRESSION ZSTD)""")
        rows, keys = db.execute(f"SELECT count(*), count(DISTINCT variant_key) FROM read_parquet({sql_string(temp)})").fetchone()
        alleles = db.execute(f"SELECT sum(row_alt_count) FILTER (WHERE allele_index=1) FROM read_parquet({sql_string(temp)})").fetchone()[0]
    if alleles != rows:
        raise ValueError('Alel sayısı VCF satırlarındaki ALT sayısıyla uzlaşmadı')
    temp.replace(PARQUET)
    for old in PARTS.glob('*.parquet'):
        old.unlink()
    return dict(bgzf_blocks=len(offsets), groups=len(tasks), workers=workers,
                vcf_rows=totals['vcf_rows'], header_lines=totals['header_lines'],
                allele_records=rows, unique_keys=keys, parquet=str(PARQUET.relative_to(ROOT)),
                parquet_bytes=PARQUET.stat().st_size, parquet_sha256=sha(PARQUET))


def source():
    return json.loads(CONFIG.read_text(encoding='utf-8'))
