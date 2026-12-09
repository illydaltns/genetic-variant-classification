"""Build and execute the annotated notebook using the local ClinVar kernel."""
import json
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import nbformat as nbf

from .clinvar_io import ROOT
from .clinvar_figures_final import FIGURE_NOTES

KERNEL = 'genetic-variant'
NOTEBOOK = ROOT/'notebooks/01_clinvar_eda.ipynb'
SECTIONS = [
 ('Kaynak, şema ve ham sayılar',
  'Dosya bütünlüğünü ve satır sayısının kimlik sayısından neden farklı olduğunu incelemek için kaynak manifesti, AlleleID ve VariationID özetleri kullanılır. İlk beş kayıt şemayı gösterir.',
  """print(f"Ham kayıt: {flow.iloc[0].n:,} · Sütun: {metrics['columns']}")
print(f"Arşiv: {meta['archive_version']} · NCBI yayın günü: {meta['archive_release_date']}")
display(read('AlleleID_repeats'), read('VariationID_repeats'))"""),
 ('Genom referansı ve varyant türü',
  'Gelecekteki ortak koordinat kapsamını ölçmek için Assembly, ardından Type sayılır. Yüzdelerin paydası yalnızca ilgili veri kapsamıdır.',
  """display(read('assembly_quality'), read('Type').query("scope in ['Ham', 'GRCh38']").groupby('scope').head(6))
n = read('Type').query("scope == 'GRCh38' and category == 'single nucleotide variant'").n.iloc[0]
assert flow.iloc[2].n == n
print(f'GRCh38 içindeki {n:,} SNV sonraki biçim ve etiket kontrollerinin girdisi.')
show('01_assembly', '02_type')"""),
 ('Germline ve somatik sınıflandırma',
  'ClinicalSignificance üç kapsamda özgün yazımıyla sayılır. Germline etiket biçimleri ve somatik alanlar farklı tablolar üzerinden incelenir.',
  """labels = read('ClinicalSignificance')
assert labels.groupby('scope').n.sum().to_dict() == dict(zip(['Ham','GRCh38','GRCh38 SNV'],flow.n.iloc[:3]))
display(labels.groupby('scope').head(7), read('clinical_label_forms').head(12))
display(read('SomaticClinicalImpact').query("scope == 'GRCh38 SNV'").head(),
        read('Oncogenicity').query("scope == 'GRCh38 SNV'").head())
lead = labels.query("scope == 'GRCh38 SNV'").iloc[0]
print(f'GRCh38 SNV kapsamındaki en sık etiket {lead.category}, {lead.n:,} satır.')
show('03_clinical_raw','04_clinical_snv')"""),
 ('İnceleme düzeyleri',
  'ReviewStatus resmi yıldız kategorilerine tam eşleşmeyle dönüştürülür. İnceleme düzeyi eşikleri altında kalan benzersiz adayların miktarı ve sınıf dengesi karşılaştırılır.',
  """thresholds = read('review_thresholds').pivot(index='threshold',columns='label',values='n').fillna(0).astype(int)
display(read('review_stars'), thresholds)
print(f'En az iki yıldızla {thresholds.loc[2].sum():,} aday kalıyor. Aday Parquet dosyasına eşik uygulanmadı.')
show('05_review','06_clinical_review')"""),
 ('Kromozomlar ve pilot',
  'Chromosome değerleri ham ve GRCh38 SNV kapsamlarında sayılır. Geçerli adaylar sınıf ve kromozoma göre çaprazlanır. Pilot kapsamı 21. kromozomla karşılaştırılır.',
  """pilot = read('chr21_22')
display(read('chromosome_quality'), pilot)
chr22 = pilot.loc[pilot.chrom==22].iloc[0]
assert chr22.benign + chr22.pathogenic == flow.iloc[-1].n
print(f'22. kromozomda her iki sınıf temsil ediliyor: {chr22.benign:,} benign, {chr22.pathogenic:,} patojenik.')
show('07_chromosome','08_candidate_chromosome','14_chr21_22')"""),
 ('Genlere göre yoğunlaşma',
  'GeneSymbol çoklu semboller için ayrılır ve her genomik anahtar ilgili gen başına bir kez sayılır. GeneID kapsamı ve tek sınıfta yoğunlaşan genler izlenir.',
  """genes = read('genes')
display(read('gene_quality'), read('gene_snv_counts').head(10), genes.head(10))
print(f'{len(genes):,} aday geninin {genes.single_class.sum():,} tanesi tek sınıfa katkı veriyor. Gen bazlı değerlendirmede bu yoğunlaşma dikkate alınmalı.')
show('09_gene_histogram','10_top_genes')"""),
 ('Eksiklik ve VCF kalitesi',
  'Tüm alanlarda belirteçler ve eksik oranları sayılır. GRCh38 SNV için kromozom, pozisyon, REF ve ALT kontrolleri yürütülür. Elde edilen başarısızlık sayıları örtüşebilir.',
  """quality = read('quality')
display(read('missing').sort_values('pct',ascending=False).head(12), quality)
assert quality.any_failure.iloc[0] == flow.n.iloc[2]-flow.n.iloc[3]
print(f"{quality.any_failure.iloc[0]:,} SNV en az bir biçim koşulunu geçemedi. Referans FASTA karşılaştırması bu aşamanın dışında.")
show('11_missing')"""),
 ('Tekrarlar ve sınıf dönüşümü',
  'Tüm alanları aynı satırlar, yeniden kullanılan kimlikler ve CHROM:POS:REF:ALT düzeyinde farklı etiketler sayılır. Benign ve patojenik gruplar tam eşleşmeyle kodlanır.',
  """display(read('exact_duplicates'),read('key_audit'),read('exclusion_reasons'),read('candidate_losses'),read('class_balance'))
balance=read('class_balance').set_index('label')
assert balance.n.sum()==flow.n.iloc[-2]
print(f"Benzersiz adaylarda benign payı yüzde {balance.at[0,'pct']:.2f}, patojenik payı yüzde {balance.at[1,'pct']:.2f}.")
show('12_class')"""),
 ('Kayıt akışı ve çıktı doğrulaması',
  'Ham sayımdan pilot alt kümeye kadar kayıplar uzlaştırılır. PyArrow ile Parquet satır sayıları denetlenir. Çalıştırma sırasında kaydedilen testler ve kaynak tüketimi gösterilir.',
  """import pyarrow.parquet as pq
assert flow.lost.iloc[1:].sum()==flow.n.iloc[0]-flow.n.iloc[-1]
for suffix, count in [('snv', flow.n.iloc[-2]), ('chr22', flow.n.iloc[-1])]:
    parquet=ROOT/'data/interim/clinvar'/f'clinvar_grch38_{suffix}_candidates.parquet'
    assert pq.ParquetFile(parquet).metadata.num_rows==count
assert all(metrics['checks'].values())
display(flow, pd.Series(metrics['checks'],name='Geçti').to_frame())
print(f"{metrics['runtime_seconds']:.1f} saniye, gözlenen en yüksek RSS {metrics['peak_sampled_rss_bytes']/2**30:.2f} GiB.")
show('13_flow')"""),
 ('Gen sembollerinin klinik sınıf temsili',
  'Benzersiz aday–gen çiftlerinden türetilen ve Aşama 01.1’de doğrulanan gen temsili özeti kullanılır.',
  """gene_representation=read('asama_01_1_gene_representation')
assert gene_representation.symbols.sum()==len(read('genes'))
assert gene_representation.symbols.iloc[:2].sum()==read('genes').single_class.sum()
show('15_gene_classes')"""),
 ('İnceleme eşiklerinde kalan adaylar',
  'Genel adaylar ve kromozom 22 için beş kümülatif inceleme koşulu karşılaştırılır. Her panel kendi doğrusal sayı eksenini kullanır.',
  """all_thresholds=read('review_thresholds').pivot(index='threshold',columns='label',values='n').fillna(0)
pilot_thresholds=read('asama_01_1_chr22_thresholds')
assert all_thresholds.iloc[0].sum()==flow.n.iloc[-2]
assert pilot_thresholds.total.iloc[0]==flow.n.iloc[-1]
assert pilot_thresholds.total.is_monotonic_decreasing
show('16_review_thresholds')"""),
 ('Genel aday ve pilot sınıf oranları',
  'Her kapsam kendi toplamına bölünerek yüzde yüz yığılmış çubuk oluşturulur. Pilot genel adayların bir alt kümesidir.',
  """import numpy as np
counts=read('class_balance').sort_values('label').n.to_numpy()
pilot=read('chr21_22').set_index('chrom').loc[22,['benign','pathogenic']].to_numpy(dtype=float)
shares=np.vstack([counts/counts.sum()*100,pilot/pilot.sum()*100])
assert np.allclose(shares.sum(axis=1),100)
assert np.allclose(shares[0],read('class_balance').sort_values('label').pct)
show('17_class_composition')"""),
 ('Klinik etiket nedeniyle kapsam dışında kalanlar',
  'Yüzdelerin paydası geçerli VCF alanları olan ve yalnızca klinik etiket adımında ayrılan GRCh38 SNV satırlarıdır.',
  """exclusions=read('asama_01_1_label_exclusions').groupby('reason').n.sum()
assert exclusions.sum()==flow.n.iloc[3]-flow.n.iloc[4]
assert (exclusions.sum()==2747420)
show('18_label_exclusions')"""),
]


def register_kernel():
    directory = Path(sys.prefix)/'share/jupyter/kernels'/KERNEL
    directory.mkdir(parents=True,exist_ok=True)
    spec = dict(argv=[sys.executable,'-m','ipykernel_launcher','-f','{connection_file}'],
                display_name='Python 3.12 (Genetic Variant Classification)',language='python',
                env={'PYTHONUTF8':'1',
                     'PYTHONDONTWRITEBYTECODE':'1'})
    (directory/'kernel.json').write_text(json.dumps(spec,indent=2),encoding='utf-8')


def main():
    register_kernel()
    cells = [
       nbf.v4.new_markdown_cell('# ClinVar keşifsel veri analizi\n\n'
        'Tam ClinVar arşivinden üretilen tablolara, grafiklere ve aday SNV dosyalarına dayalı çalıştırılmış inceleme. '
        'Veriyi yeniden üretmek için proje kökünde `python -m src.data_processing.clinvar_eda` çalıştırılır.'),
       nbf.v4.new_code_cell("""from pathlib import Path
import json
import pandas as pd
from IPython.display import Image, Markdown, display
ROOT = next(path for path in [Path.cwd(), *Path.cwd().parents] if (path/'configs/data_sources.json').is_file())
TABLES = ROOT/'reports/tables/clinvar'
meta=json.loads((ROOT/'configs/data_sources.json').read_text(encoding='utf-8'))
metrics=json.loads((ROOT/'logs/clinvar_metrics.json').read_text(encoding='utf-8'))
def read(name):
    return pd.read_csv(TABLES/f'{name}.csv',keep_default_na=False)
def show(*files):
    for name in files:
        display(Image(filename=str(ROOT/'reports/figures/clinvar'/f'{name}.png'),width=900,embed=True))
        display(Markdown(f'**Grafik {int(name[:2])}.** {FIGURE_NOTES[name]}'))
flow=read('flow')""" + '\nFIGURE_NOTES = ' + repr(FIGURE_NOTES))]
    for title, method, code in SECTIONS:
        cells.extend([nbf.v4.new_markdown_cell(f'## {title}\n\n{method}'),nbf.v4.new_code_cell(code)])
    notebook = nbf.v4.new_notebook(cells=cells,metadata={'kernelspec':
                                {'display_name':'Python 3.12 (Genetic Variant Classification)','language':'python','name':KERNEL}})
    env = os.environ.copy()
    env['JUPYTER_PATH'] = str(Path(sys.prefix)/'share/jupyter')
    env.setdefault('JUPYTER_RUNTIME_DIR', str(ROOT/'logs/jupyter-runtime'))
    env.setdefault('IPYTHONDIR', str(ROOT/'logs/ipython'))
    with TemporaryDirectory(prefix='clinvar-notebook-', dir=ROOT/'logs') as directory:
        temporary = Path(directory)/NOTEBOOK.name
        nbf.write(notebook, temporary)
        subprocess.run([sys.executable, '-m', 'nbconvert', '--to', 'notebook', '--execute',
                        '--inplace', '--ExecutePreprocessor.timeout=180',
                        f'--ExecutePreprocessor.kernel_name={KERNEL}', str(temporary)],
                       cwd=ROOT/'notebooks', env=env, check=True)
        notebook = nbf.read(temporary, as_version=4)
        nbf.validate(notebook)
        nbf.write(notebook, NOTEBOOK)
    print(f'{sum(c.cell_type=="code" for c in notebook.cells)} hücre başarıyla çalıştı.')


if __name__ == '__main__':
    main()




