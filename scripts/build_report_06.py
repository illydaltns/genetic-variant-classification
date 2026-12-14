"""Stage 06: general pre-analysis report.

Steps: (1) draw the stage 07 split figure, (2) check that the key numbers written in
reports/GENEL_ON_ANALIZ_RAPORU.md agree with the manifests produced by the pipeline,
(3) convert the Markdown report to Word (Times New Roman 12 pt, 1.5 line spacing,
margins top 3 / left 4 / bottom and right 2.5 cm, figures embedded).

    python scripts/build_report_06.py            # figure + check + docx
    python scripts/build_report_06.py --check    # only the consistency check
    python scripts/build_report_06.py --convert reports/ASAMA_06_07_OZET.md reports/ASAMA_06_07_OZET.docx
"""
import argparse
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

REPORT = ROOT/'reports/GENEL_ON_ANALIZ_RAPORU.md'
DOCX = ROOT/'reports/GENEL_ON_ANALIZ_RAPORU.docx'
FIGURE = ROOT/'reports/figures/final/01_split_balance.png'


def tr(n):
    return f'{n:,}'.replace(',', '.')


def load(path):
    return json.loads((ROOT/path).read_text(encoding='utf-8'))


def split_figure():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import pandas as pd
    df = pd.read_csv(ROOT/'reports/tables/final/split_summary.csv')
    df = df[df.scheme == '80_20']
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    labels = {'gene': 'Gen bazlı', 'random': 'Rastgele katmanlı'}
    for ax, (kind, sub) in zip(axes, df.groupby('kind', sort=False)):
        x = range(len(sub))
        ax.bar(x, sub.benign, color='#225c85', label='Benign')
        ax.bar(x, sub.pathogenic, bottom=sub.benign, color='#ab451a', label='Patojenik')
        for i, r in enumerate(sub.itertuples()):
            ax.text(i, r.n + 40, f"%{r.pathogenic_share * 100:.1f} patojenik\n{r.genes} gen".replace('.', ','),
                    ha='center', fontsize=9)
        ax.set_xticks(list(x), ['Eğitim' if p == 'train' else 'Test' for p in sub.part])
        ax.set_title(labels[kind])
        ax.set_ylim(0, sub.n.max() * 1.25)
        ax.spines[['top', 'right']].set_visible(False)
    axes[0].set_ylabel('Varyant')
    axes[0].legend(frameon=False, loc='upper right')
    fig.suptitle('Nihai veri seti · 80/20 bölmeler', fontweight='bold', x=.02, ha='left')
    fig.tight_layout()
    FIGURE.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURE, dpi=200, facecolor='white', bbox_inches='tight')
    plt.close(fig)


def check():
    """Every number the report states about stages 03-05 and 07 must match the manifests."""
    text = REPORT.read_text(encoding='utf-8')
    final = load('reports/manifests/final_dataset_manifest.json')
    integ = load('reports/manifests/pilot_chr22_integration.json')
    gnom = load('reports/manifests/gnomad_chr22_metrics.json')
    c = final['counts']
    expected = {
        'nihai satır': tr(c['n']), 'nihai benign': tr(c['benign']), 'nihai patojenik': tr(c['pathogenic']),
        'gen': tr(c['genes']), 'bağlı bileşen': tr(c['split_groups']),
        'gnomAD alel': tr(gnom['overview']['allele_records']), 'gnomAD PASS': tr(gnom['overview']['pass']),
        'gnomAD SNV': tr(gnom['overview']['snv']),
        'entegrasyon gnomAD bulunan': tr(integ['in_gnomad']),
    }
    for split in ('gene_80_20', 'random_80_20'):
        for part in final['splits'][split]['parts']:
            expected[f'{split} {part["part"]} n'] = tr(part['n'])
            expected[f'{split} {part["part"]} pat'] = tr(part['pathogenic'])
    flow = {r['step']: r for r in integ['flow']}
    for step, r in flow.items():
        expected[f'akış {step} benign'] = tr(int(r['benign']))
        expected[f'akış {step} patojenik'] = tr(int(r['pathogenic']))
    problems = [f'{k}: {v}' for k, v in expected.items() if v not in text]
    for split in ('gene_80_20', 'gene_70_15_15'):
        if any(final['splits'][split]['overlap'].values()):
            problems.append(f'{split} gen kesişimi sıfır değil')
    if problems:
        raise SystemExit('Raporda manifestle uyuşmayan veya eksik sayılar:\n  ' + '\n  '.join(problems))
    print(f'Tutarlılık denetimi geçti: {len(expected)} sayı manifestlerle uyumlu.')


# ---------------------------------------------------------------- Markdown -> Word
INLINE = re.compile(r'(\*\*[^*]+\*\*|\*[^*\s][^*]*\*|`[^`]+`|\[[^\]]+\]\([^)]+\))')
LINK = re.compile(r'\[([^\]]+)\]\([^)]+\)')


def add_inline(par, text):
    from docx.shared import Pt
    for piece in INLINE.split(text):
        if not piece:
            continue
        if piece.startswith('**') and piece.endswith('**'):
            par.add_run(piece[2:-2]).bold = True
        elif piece.startswith('`') and piece.endswith('`'):
            run = par.add_run(piece[1:-1])
            run.font.name = 'Consolas'
            run.font.size = Pt(10)
        elif LINK.fullmatch(piece):
            par.add_run(LINK.fullmatch(piece).group(1))
        elif len(piece) > 2 and piece.startswith('*') and piece.endswith('*'):
            par.add_run(piece[1:-1]).italic = True
        else:
            par.add_run(piece)


def set_cell_border(table):
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    tbl = table._tbl
    borders = OxmlElement('w:tblBorders')
    for edge in ('top', 'left', 'bottom', 'right', 'insideH', 'insideV'):
        el = OxmlElement(f'w:{edge}')
        el.set(qn('w:val'), 'single')
        el.set(qn('w:sz'), '4')
        el.set(qn('w:color'), '808080')
        borders.append(el)
    tbl.tblPr.append(borders)


def to_docx(source=None, target=None):
    source, target = Path(source or REPORT), Path(target or DOCX)
    from docx import Document
    from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
    from docx.oxml.ns import qn
    from docx.shared import Cm, Pt
    doc = Document()
    for s in doc.sections:
        s.top_margin, s.left_margin, s.bottom_margin, s.right_margin = Cm(3), Cm(4), Cm(2.5), Cm(2.5)
    width = doc.sections[0].page_width - doc.sections[0].left_margin - doc.sections[0].right_margin
    for name in ('Normal', 'List Bullet', 'List Number', 'Caption'):
        st = doc.styles[name]
        st.font.name = 'Times New Roman'
        st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
        st.font.size = Pt(12)
        st.paragraph_format.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE
        st.paragraph_format.space_after = Pt(6)
    for level, size in ((1, 16), (2, 14), (3, 12)):
        st = doc.styles[f'Heading {level}']
        st.font.name = 'Times New Roman'
        st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
        st.font.size = Pt(size)
        st.font.bold = True
        st.font.color.rgb = None
        st.paragraph_format.space_before = Pt(12)
        st.paragraph_format.space_after = Pt(6)
    lines = source.read_text(encoding='utf-8').splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        if line.startswith('#'):
            level = len(line) - len(line.lstrip('#'))
            heading = line.lstrip('#').strip()
            if level == 1:
                p = doc.add_paragraph()
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                r = p.add_run(heading)
                r.bold = True
                r.font.size = Pt(16)
            else:
                doc.add_heading(heading, level=min(level - 1, 3))
            i += 1
            continue
        if line.startswith('!['):
            m = re.match(r'!\[([^\]]*)\]\(([^)]+)\)', line)
            path = (source.parent/m.group(2)).resolve()
            if path.is_file():
                doc.add_picture(str(path), width=int(width * .95))
                doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
            i += 1
            continue
        if line.startswith('|'):
            rows = []
            while i < len(lines) and lines[i].startswith('|'):
                cells = [c.strip() for c in lines[i].strip().strip('|').split('|')]
                if not all(re.fullmatch(r':?-{3,}:?', c) for c in cells):
                    rows.append(cells)
                i += 1
            table = doc.add_table(rows=len(rows), cols=len(rows[0]))
            set_cell_border(table)
            for r, cells in enumerate(rows):
                for cidx, val in enumerate(cells):
                    cell = table.cell(r, cidx)
                    cell.text = ''
                    par = cell.paragraphs[0]
                    par.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
                    par.paragraph_format.space_after = Pt(0)
                    add_inline(par, val)
                    for run in par.runs:
                        run.font.size = Pt(10)
                        if r == 0:
                            run.bold = True
            doc.add_paragraph()
            continue
        if re.match(r'^\s*[-*] ', line):
            indent = len(line) - len(line.lstrip())
            p = doc.add_paragraph(style='List Bullet')
            if indent:
                p.paragraph_format.left_indent = Cm(1.27 + indent * .3)
            add_inline(p, re.sub(r'^\s*[-*] ', '', line))
            i += 1
            continue
        if re.match(r'^\d+\. ', line):
            p = doc.add_paragraph(style='List Number')
            add_inline(p, re.sub(r'^\d+\. ', '', line))
            i += 1
            continue
        if line.startswith('```'):
            i += 1
            while i < len(lines) and not lines[i].startswith('```'):
                p = doc.add_paragraph()
                r = p.add_run(lines[i])
                r.font.name = 'Consolas'
                r.font.size = Pt(9)
                p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
                p.paragraph_format.space_after = Pt(0)
                i += 1
            i += 1
            continue
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        if line.startswith('*') and line.endswith('*') and not line.startswith('**'):
            r = p.add_run(line.strip('*'))
            r.italic = True
            r.font.size = Pt(10)
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        else:
            add_inline(p, line)
        i += 1
    doc.save(target)
    print(f'Word: {target.resolve().relative_to(ROOT)}')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--convert', nargs=2, metavar=('MD', 'DOCX'),
                        help='yalnız verilen Markdown dosyasını Word biçimine çevir')
    args = parser.parse_args()
    if args.convert:
        to_docx(ROOT/args.convert[0], ROOT/args.convert[1])
        return
    if args.check:
        check()
        return
    split_figure()
    check()
    to_docx()


if __name__ == '__main__':
    main()
