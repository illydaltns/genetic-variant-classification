"""Run completed stages explicitly; default to reusing existing local runs."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]


def run(*args):
    subprocess.run([sys.executable,'-E',*args],cwd=ROOT,check=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['clinvar','dbnsfp','all','figures','notebooks'])
    p.add_argument('--replace',action='store_true',help='Mevcut türetilmiş çıktıları yenile')
    a=p.parse_args()
    (ROOT/'logs').mkdir(exist_ok=True)
    stages=('clinvar','dbnsfp') if a.stage=='all' else (a.stage,)
    for stage in stages:
        if stage=='clinvar':
            metrics=ROOT/'logs/clinvar_metrics.json'
            if metrics.exists() and not a.replace:
                print('Yerel ClinVar analizi mevcut. Yenilemek için --replace.')
                continue
            if not a.replace and (ROOT/'reports/eda/clinvar/CLINVAR_ON_ANALIZ_RAPORU.md').exists():
                raise SystemExit('ClinVar bilimsel teslim dosyalarını yenilemek için --replace gerekiyor.')
            run('scripts/verify_data.py','clinvar')
            run('-m','src.data_processing.clinvar_eda')
            run('-m','src.data_processing.clinvar_validation')
            run('-c',"from src.data_processing.clinvar_figures_final import create,FIGURES; create(FIGURES)")
            run('-m','src.data_processing.clinvar_notebook')
        elif stage=='dbnsfp':
            if (ROOT/'logs/dbnsfp_metrics.json').exists() and not a.replace:
                print('Yerel dbNSFP analizi mevcut. Yenilemek için --replace.')
                continue
            if not a.replace and (ROOT/'reports/eda/dbnsfp/DBNSFP_ON_ANALIZ_RAPORU.md').exists():
                raise SystemExit('dbNSFP bilimsel teslim dosyalarını yenilemek için --replace gerekiyor.')
            for name in ('dbnsfp','reference'):
                run('scripts/verify_data.py',name)
            run('-m','src.data_processing.dbnsfp_eda')
            run('-m','src.data_processing.dbnsfp_report')
        elif not a.replace:
            raise SystemExit('Yayımlanmış grafik ve Notebook dosyalarını yenilemek için --replace gerekiyor.')
        elif stage=='figures':
            run('-c',"from src.data_processing.clinvar_figures_final import create,FIGURES; create(FIGURES)")
            run('-c',"import json; from src.data_processing.dbnsfp_visualization import figures,LOGS; figures(json.loads((LOGS/'dbnsfp_metrics.json').read_text(encoding='utf8')))")
        elif stage=='notebooks':
            run('-m','src.data_processing.clinvar_notebook')
            run('-c',"import json; from src.data_processing.dbnsfp_report import notebook,LOGS; notebook(json.loads((LOGS/'dbnsfp_figures.json').read_text(encoding='utf8')))")


if __name__=='__main__':
    main()
