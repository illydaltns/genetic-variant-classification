"""Create project directories, verify dependencies and register a local kernel."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
DIRECTORIES = (
    'data/raw/clinvar', 'data/raw/dbnsfp', 'data/raw/gnomad', 'data/raw/reference/GRCh38',
    'data/interim/clinvar', 'data/interim/dbnsfp', 'data/processed', 'data/splits',
    'reports/eda/clinvar', 'reports/eda/dbnsfp', 'reports/tables/clinvar',
    'reports/tables/dbnsfp', 'reports/figures/clinvar', 'reports/figures/dbnsfp', 'logs',
)


def main():
    if sys.version_info[:2] != (3, 12) or sys.prefix == sys.base_prefix:
        raise SystemExit('Kurulumu proje Python 3.12 sanal ortamında çalıştırın.')
    for directory in DIRECTORIES:
        (ROOT / directory).mkdir(parents=True, exist_ok=True)
    for args in [('-m', 'pip', 'check'),
                 ('-m', 'ipykernel', 'install', '--sys-prefix', '--name', 'genetic-variant',
                  '--display-name', 'Python 3.12 (Genetic Variant Classification)'),
                 ('-m', 'unittest', 'discover', '-s', 'tests', '-v')]:
        subprocess.run([sys.executable, '-E', *args], cwd=ROOT, check=True)
    print('Proje dizinleri, bağımlılıklar, yerel Jupyter çekirdeği ve testler hazır.')


if __name__ == '__main__':
    main()

