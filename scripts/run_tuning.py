"""Hyperparameter tuning stage (gene-disjoint 70/15/15) and its report.

    python scripts/run_tuning.py                         # 60 trials/model, 1000 bootstrap, 5 repeated splits
    python scripts/run_tuning.py --trials 3 --bootstrap 20 --repeats 1   # quick smoke run
Runs src.modeling.tuning, then converts the Markdown report to Word.
"""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--trials', type=int, default=60)
    p.add_argument('--bootstrap', type=int, default=1000)
    p.add_argument('--repeats', type=int, default=5)
    a = p.parse_args()
    base = [sys.executable, '-E', '-X', 'utf8', '-W', 'ignore']
    subprocess.run(base + ['-m', 'src.modeling.tuning', '--trials', str(a.trials), '--bootstrap', str(a.bootstrap),
                           '--repeats', str(a.repeats)], cwd=ROOT, check=True)
    md = ROOT/'reports/eda/modeling/HIPERPARAMETRE_AYARI_RAPORU.md'
    subprocess.run(base + ['scripts/build_report_06.py', '--convert', str(md), str(md.with_suffix('.docx'))], cwd=ROOT, check=True)


if __name__ == '__main__':
    main()
