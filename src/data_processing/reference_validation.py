"""Human chromosome 22 GRCh38 accession and one-based REF checks."""
from .clinvar_io import ROOT
ACCESSION='NC_000022.11'
CHR22_LENGTH=50_818_468
FASTA=ROOT/f'data/raw/reference/GRCh38/{ACCESSION}.fasta'
URL='https://www.ncbi.nlm.nih.gov/nuccore/NC_000022.11'
DOWNLOAD='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000022.11&rettype=fasta&retmode=text'
BASES=frozenset('ACGT')


def load_reference(path=FASTA):
    with path.open('rb') as stream:
        header=stream.readline()
        if not header.startswith(b'>NC_000022.11 ') or b'GRCh38' not in header:
            raise ValueError('FASTA erişim numarası veya montaj hatalı')
        seq=b''.join(line.strip() for line in stream).upper()
    if len(seq)!=CHR22_LENGTH or seq.translate(None,b'ACGTRYSWKMBDHVN'):
        raise ValueError('FASTA uzunluğu veya alfabesi hatalı')
    return seq


def reference_status(seq, chrom, pos, ref, alt):
    if str(chrom)!='22':
        return 'Kromozom geçersiz', None
    if pos is None or not 1<=pos<=len(seq):
        return 'Konum geçersiz', None
    if ref not in BASES or alt not in BASES or ref==alt:
        return 'Alel geçersiz', None
    base=chr(seq[pos-1])
    if base not in BASES:
        return 'Referans belirsiz', base
    return ('Eşleşti' if ref==base else 'Uyuşmadı'),base


def variant_key(chrom, pos, ref, alt):
    if chrom=='22' and pos is not None and 1<=pos<=CHR22_LENGTH and ref in BASES and alt in BASES and ref!=alt:
        return f'{chrom}:{pos}:{ref}:{alt}'
    return None


