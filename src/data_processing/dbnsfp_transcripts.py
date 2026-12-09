"""Preserve positional alignment and distinguish ordinary substitutions from other outcomes."""
import re

AA='ACDEFGHIKLMNPQRSTVWY'
THREE='Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr'.split()
RESIDUE={**dict(zip(THREE,AA)),**{letter:letter for letter in AA},'*':'*','Ter':'*','U':'U','Sec':'U'}
PATTERN=re.compile(r'p\.\(?(Ter|[A-Z][a-z]{2}|[A-Z*])(\d+)(Ter|[A-Z][a-z]{2}|[A-Z*=])(?:ext(?:Ter|\*)[?0-9]+)?\)?\Z')
MISSING={'','.','NA'}
CORE=['#chr','pos(1-based)','ref','alt','aaref','aaalt','aapos','genename','Ensembl_geneid',
      'Ensembl_transcriptid','Ensembl_proteinid','HGVSp_VEP','HGVSp_snpEff','HGVSp_ANNOVAR',
      'HGVSc_VEP','VEP_canonical','APPRIS','TSL','GENCODE_basic']
ALIGN=['Ensembl_proteinid','aapos','HGVSp_VEP','HGVSp_snpEff','HGVSp_ANNOVAR','HGVSc_VEP',
       'VEP_canonical','APPRIS','TSL','GENCODE_basic']


def split(value):
    return value.split(';')


def ids(value):
    return sorted(set(split(value))-MISSING)


def aligned(value, width):
    fields=split(value)
    if len(fields)==width:
        return fields, True
    if value in MISSING:
        return [value]*width, True
    return ['.']*width, False


def aligned_transcripts(record):
    """Return positionally aligned transcript fields and the names of unaligned columns."""
    transcripts = split(record['Ensembl_transcriptid'])
    lists = []
    anomalies = []
    for name in ALIGN:
        values, ok = aligned(record[name], len(transcripts))
        lists.append(values)
        if not ok:
            anomalies.append(name)
    return zip(transcripts, zip(*lists)), anomalies


def consequence(ref, alt, pos, protein, transcript, hgvs):
    if pos=='-1' and ref==alt=='.':
        return 'Splice-site'
    if not (transcript.startswith('ENST') and protein.startswith('ENSP') and pos.isdecimal() and int(pos)>0):
        return 'Belirsiz'
    if any(re.match(r'p\.\(?Met1\?|p\.\(?M1\?', term) for term in hgvs):
        return 'Başlangıç kodonu belirsiz'
    expected_ref='*' if ref=='X' else ref
    expected_alt='*' if alt=='X' else alt
    for term in hgvs:
        match=PATTERN.fullmatch(term)
        if not match:
            continue
        left, position, right=match.groups()
        source=RESIDUE.get(left)
        target=source if right=='=' else RESIDUE.get(right)
        if (source,target,int(position))!=(expected_ref,expected_alt,int(pos)):
            continue
        if expected_ref=='*' and expected_alt in AA+'U':
            return 'Stop-loss'
        if expected_alt=='*' and expected_ref in AA+'U':
            return 'Stop-gain'
        if ref in AA and alt in AA:
            return 'Synonymous' if ref==alt else 'Missense'
    return 'Belirsiz'

