"""Entry point for stages 03-05 (gnomAD, pilot integration, integrated analysis).

Kept separate from scripts/run_pipeline.py so that shared files stay untouched.

    python scripts/run_stage03_05.py download      # gnomAD v4.1.1 exomes chr22, resumable
    python scripts/run_stage03_05.py verify
    python scripts/run_stage03_05.py gnomad [--skip-ingest]
    python scripts/run_stage03_05.py integration [--min-stars 1]
    python scripts/run_stage03_05.py integrated_eda
    python scripts/run_stage03_05.py all [--min-stars 1]

Stages 04-05 need the local stage 01-02 Parquet outputs; create them first with
`python scripts/run_pipeline.py clinvar --replace` and `... dbnsfp --replace`.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
from download_data import download  # noqa: E402
from verify_data import verify  # noqa: E402

CONFIG = ROOT/'configs/gnomad_source.json'
REQUIRED = {
    'integration': ['data/interim/clinvar/clinvar_grch38_chr22_candidates.parquet',
                    'data/interim/dbnsfp/dbnsfp_chr22_missense_candidates.parquet',
                    'data/interim/dbnsfp/dbnsfp_chr22_transcript_annotations.parquet',
                    'data/interim/dbnsfp/dbnsfp_chr22_normalized.parquet',
                    'data/interim/gnomad/gnomad_exomes_chr22.parquet'],
    'integrated_eda': ['data/processed/pilot_chr22_integrated.parquet'],
}


def entry():
    meta = json.loads(CONFIG.read_text(encoding='utf-8'))
    return {key: meta[key] for key in ('path', 'url', 'sha256', 'md5', 'bytes')}


def module(name, *args):
    subprocess.run([sys.executable, '-E', '-m', f'src.data_processing.{name}', *args], cwd=ROOT, check=True)


def require(stage):
    missing = [p for p in REQUIRED.get(stage, []) if not (ROOT/p).is_file()]
    if missing:
        raise SystemExit('Eksik girdi: ' + ', '.join(missing))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('stage', choices=['download', 'verify', 'gnomad', 'integration', 'integrated_eda', 'all'])
    parser.add_argument('--min-stars', type=int, default=1, help='ClinVar asgari inceleme yıldızı (varsayılan 1)')
    parser.add_argument('--skip-ingest', action='store_true', help='gnomAD Parquet varsa yeniden okuma')
    args = parser.parse_args()
    (ROOT/'logs').mkdir(exist_ok=True)
    stages = ['download', 'gnomad', 'integration', 'integrated_eda'] if args.stage == 'all' else [args.stage]
    for stage in stages:
        if stage == 'download':
            download(entry())
            print('Hazır', entry()['path'])
        elif stage == 'verify':
            verify(ROOT/entry()['path'], entry())
            print('Doğrulandı', entry()['path'])
        elif stage == 'gnomad':
            module('gnomad_eda', *(['--skip-ingest'] if args.skip_ingest else []))
        elif stage == 'integration':
            require(stage)
            module('integration_pilot', '--min-stars', str(args.min_stars))
        elif stage == 'integrated_eda':
            require(stage)
            module('integrated_eda')


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc))
