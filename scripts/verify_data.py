"""Verify the exact dataset revisions listed in the project manifest."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sources():
    return json.loads((ROOT / 'configs/data_sources.json').read_text(encoding='utf-8'))['downloads']


def entries(source):
    return [(name, entry) for name, group in sources().items() if source in ('all', name) for entry in group]


def verify(path, entry):
    if not path.is_file():
        raise ValueError(f"Eksik dosya: {entry['path']}")
    if entry.get('bytes') is not None and path.stat().st_size != entry['bytes']:
        raise ValueError(f"Boyut eşleşmedi: {entry['path']}")
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    if digest != entry['sha256']:
        raise ValueError(f"SHA-256 eşleşmedi: {entry['path']}")
    if entry.get('md5'):
        with path.open('rb') as stream:
            if hashlib.file_digest(stream, lambda: hashlib.md5(usedforsecurity=False)).hexdigest() != entry['md5']:
                raise ValueError(f"MD5 eşleşmedi: {entry['path']}")
    if entry.get('accession'):
        with path.open('rb') as stream:
            if stream.readline().split()[0] != b'>' + entry['accession'].encode('ascii'):
                raise ValueError('FASTA erişim numarası eşleşmedi')
            if sum(len(line.strip()) for line in stream) != entry['bases']:
                raise ValueError('FASTA uzunluğu eşleşmedi')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', choices=['all', *sources()])
    for _, entry in entries(parser.parse_args().source):
        verify(ROOT / entry['path'], entry)
        print(f"Doğrulandı {entry['path']}")


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc))

