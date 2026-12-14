"""Stage 07 entry point: final chr22 dataset, G1-G5 feature groups and splits (no modelling).

    python scripts/build_final_dataset.py                        # >=1 star, 80/20, high-risk tools excluded
    python scripts/build_final_dataset.py --min-stars 0          # team pilot cohort (no star threshold)
    python scripts/build_final_dataset.py --af-pass-only         # gnomAD values only for PASS records
    python scripts/build_final_dataset.py --include-high-risk    # keep ClinVar/HGMD-trained predictors
    python scripts/build_final_dataset.py --scheme 70_15_15      # primary scheme label (both are written)

Needs the local stage 01-03 Parquet outputs (see scripts/run_stage03_05.py).
"""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
REQUIRED = ['data/interim/clinvar/clinvar_grch38_chr22_candidates.parquet',
            'data/interim/dbnsfp/dbnsfp_chr22_missense_candidates.parquet',
            'data/interim/dbnsfp/dbnsfp_chr22_transcript_annotations.parquet',
            'data/interim/dbnsfp/dbnsfp_chr22_normalized.parquet',
            'data/interim/gnomad/gnomad_exomes_chr22.parquet']


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--min-stars', type=int, default=1)
    parser.add_argument('--af-pass-only', action='store_true')
    parser.add_argument('--include-high-risk', action='store_true')
    parser.add_argument('--scheme', choices=['80_20', '70_15_15'], default='80_20')
    parser.add_argument('--seed', type=int, default=2026)
    args = parser.parse_args()
    missing = [p for p in REQUIRED if not (ROOT/p).is_file()]
    if missing:
        raise SystemExit('Eksik girdi: ' + ', '.join(missing))
    cmd = [sys.executable, '-E', '-m', 'src.data_processing.final_dataset', '--min-stars', str(args.min_stars),
           '--scheme', args.scheme, '--seed', str(args.seed)]
    cmd += ['--af-pass-only'] * args.af_pass_only + ['--include-high-risk'] * args.include_high_risk
    subprocess.run(cmd, cwd=ROOT, check=True)


if __name__ == '__main__':
    main()
