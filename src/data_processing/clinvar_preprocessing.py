"""Auditable germline and coordinate rules for GRCh38 SNVs."""
LABELS = {
    'benign': 0, 'likely benign': 0, 'benign/likely benign': 0,
    'likely benign/benign': 0,
    'pathogenic': 1, 'likely pathogenic': 1, 'pathogenic/likely pathogenic': 1,
    'likely pathogenic/pathogenic': 1,
}
STARS = {
    'practice guideline': 4, 'reviewed by expert panel': 3,
    'criteria provided, multiple submitters, no conflicts': 2,
    'criteria provided, single submitter': 1,
    'criteria provided, conflicting classifications': 1,
    'criteria provided, conflicting interpretations': 1,
    'no assertion criteria provided': 0, 'no classification provided': 0,
    'no assertion provided': 0, 'no classification for the individual variant': 0,
    'no assertion for the individual variant': 0, 'no classification for the single variant': 0, 'no interpretation for the single variant': 0,
    'no classifications from unflagged records': 0,
}
SNV = "Assembly='GRCh38' AND lower(trim(Type))='single nucleotide variant'"
QUALITY = 'chrom_ok AND pos_ok AND ref_ok AND alt_ok AND unequal'
KEY = 'chrom,pos,ref,alt'


def create_rules(db):
    db.execute("""CREATE OR REPLACE TEMP MACRO norm_label(x) AS
               lower(regexp_replace(regexp_replace(trim(x), '\\s+', ' ', 'g'), ' */ *', '/', 'g'))""")
    for name, values, source in [('binary_label', LABELS, 'norm_label(x)'),
                                  ('review_stars', STARS, 'lower(trim(x))')]:
        arms = ' '.join(f"WHEN '{key}' THEN {value}" for key, value in values.items())
        db.execute(f'CREATE OR REPLACE TEMP MACRO {name}(x) AS CASE {source} {arms} END')
    db.execute("""CREATE OR REPLACE TEMP MACRO primary_chrom(x) AS
               regexp_full_match(trim(x), '[1-9]|1[0-9]|2[0-2]|X|Y|MT')""")


def prepare(db):
    create_rules(db)
    db.execute(f"""CREATE OR REPLACE TEMP TABLE snv AS
        SELECT *, trim(Chromosome) chrom, try_cast(trim(PositionVCF) AS BIGINT) pos,
          upper(trim(ReferenceAlleleVCF)) ref, upper(trim(AlternateAlleleVCF)) alt,
          primary_chrom(Chromosome) chrom_ok,
          coalesce(regexp_full_match(trim(PositionVCF),'[0-9]+') AND pos > 0,false) pos_ok,
          regexp_full_match(ref,'[ACGT]') ref_ok, regexp_full_match(alt,'[ACGT]') alt_ok,
          ref <> alt unequal, binary_label(ClinicalSignificance) label,
          review_stars(ReviewStatus) stars, norm_label(ClinicalSignificance) normalized_label
        FROM raw WHERE {SNV}""")
    db.execute(f"""CREATE OR REPLACE TEMP TABLE key_audit AS
        SELECT {KEY}, count(*) n, count(label) eligible, count(DISTINCT label) binary_classes,
          count(DISTINCT normalized_label) normalized_classes,
          count(*) FILTER (WHERE label IS NULL AND normalized_label NOT IN
             ('','-','na','not provided','not specified')) AS other_classifications,
          count(*) FILTER (WHERE starts_with(normalized_label,'conflicting')) AS explicit_conflicts
        FROM snv WHERE {QUALITY} GROUP BY {KEY}""")
    db.execute(f"""CREATE OR REPLACE TEMP TABLE candidates AS
        SELECT s.* EXCLUDE(chrom_ok,pos_ok,ref_ok,alt_ok,unequal,normalized_label),
               concat_ws(':',chrom,pos,ref,alt) variant_key
        FROM snv s JOIN key_audit k USING (chrom,pos,ref,alt)
        WHERE {QUALITY} AND s.label IS NOT NULL AND k.binary_classes=1
          AND k.other_classifications=0
        QUALIFY row_number() OVER (PARTITION BY {KEY}
            ORDER BY stars DESC NULLS LAST, try_cast(VariationID AS BIGINT),
                      try_cast(AlleleID AS BIGINT), hash(s))=1""")


