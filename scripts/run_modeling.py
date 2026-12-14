"""Modelling pilot on the stage 07 chr22 final dataset (no hyperparameter search).

    python scripts/run_modeling.py                    # all experiments, 1000 bootstrap resamples
    python scripts/run_modeling.py --report-only      # rebuild figures and report from saved tables
    python scripts/run_modeling.py --quick --bootstrap 50 --skip-team   # fast smoke run

Needs data/final/chr22_final_dataset.parquet and data/splits/chr22_final_*_80_20.parquet
(python scripts/build_final_dataset.py).
"""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
REQUIRED = ['data/final/chr22_final_dataset.parquet', 'data/processed/pilot_chr22_integrated.parquet',
            'data/splits/chr22_final_gene_80_20.parquet', 'data/splits/chr22_final_random_80_20.parquet']


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--bootstrap', type=int, default=1000)
    parser.add_argument('--skip-team', action='store_true', help='ekip uyumlu karşılaştırma deneyini atla')
    parser.add_argument('--quick', action='store_true')
    parser.add_argument('--report-only', action='store_true')
    args = parser.parse_args()
    missing = [p for p in REQUIRED if not (ROOT/p).is_file()]
    if missing:
        raise SystemExit('Eksik girdi: ' + ', '.join(missing))
    base = [sys.executable, '-E', '-X', 'utf8', '-m']
    if args.report_only:
        cmd = base + ['src.modeling.reporting']
    else:
        cmd = base + ['src.modeling.experiments', '--bootstrap', str(args.bootstrap)]
        cmd += ['--skip-team'] * args.skip_team + ['--quick'] * args.quick
    subprocess.run(cmd, cwd=ROOT, check=True)


if __name__ == '__main__':
    main()
