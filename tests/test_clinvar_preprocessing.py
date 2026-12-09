import unittest

import duckdb

from src.data_processing.clinvar_preprocessing import create_rules, prepare


class ClinvarRulesTest(unittest.TestCase):
    def setUp(self):
        self.db = duckdb.connect()
        create_rules(self.db)

    def tearDown(self):
        self.db.close()

    def test_germline_labels(self):
        for value, expected in [
            (' Benign / Likely benign ', 0), ('Likely pathogenic', 1),
            ('Pathogenic/Likely pathogenic', 1), ('benign', 0),
            ('Conflicting classifications of pathogenicity', None),
            ('Conflicting classifications: Pathogenic', None),
            ('Pathogenic; risk factor', None), ('Uncertain significance', None),
            ('Pathogenic/Benign', None), ('Oncogenic', None), ('-', None),
        ]:
            with self.subTest(value=value):
                self.assertEqual(self.db.execute('SELECT binary_label(?)',[value]).fetchall()[0][0],expected)

    def test_review_categories(self):
        samples = [('criteria provided, conflicting classifications',1),
                   ('criteria provided, multiple submitters, no conflicts',2),
                   ('reviewed by expert panel',3),('practice guideline',4),
                   ('no classification for the single variant',0),('-',None)]
        for status, expected in samples:
            self.assertEqual(self.db.execute('SELECT review_stars(?)',[status]).fetchall()[0][0],expected)

    def test_key_filters_and_conflicts(self):
        self.db.execute("""CREATE TABLE raw(Assembly VARCHAR, Type VARCHAR, Chromosome VARCHAR,
            PositionVCF VARCHAR, ReferenceAlleleVCF VARCHAR, AlternateAlleleVCF VARCHAR,
            ClinicalSignificance VARCHAR, ReviewStatus VARCHAR, VariationID VARCHAR, AlleleID VARCHAR)""")
        def row(pos, alt='G', label='Benign', status='practice guideline',
                build='GRCh38', kind='single nucleotide variant', chrom='22', var='1'):
            return (build,kind,chrom,pos,'A',alt,label,status,var,var)
        self.db.executemany('INSERT INTO raw VALUES (?,?,?,?,?,?,?,?,?,?)',[
            row('10'),row('10',status='no assertion criteria provided',var='2'),
            row('10',alt='C',label='Pathogenic'),row('11'),row('11',label='Pathogenic'),
            row('12'),row('12',label='Uncertain significance'),row('0'),row('13',alt='A'),
            row('14',alt='N'),row('15',build='GRCh37'),row('16',kind='Deletion'),row('17',chrom='Un')])
        prepare(self.db)
        self.assertEqual(self.db.execute('SELECT count(*) FROM snv').fetchall()[0][0],11)
        self.assertEqual(self.db.sql('SELECT variant_key,label,stars FROM candidates ORDER BY variant_key').fetchall(),
                         [('22:10:A:C',1,4),('22:10:A:G',0,4)])
        self.assertEqual(self.db.execute('SELECT count(*) FROM key_audit WHERE binary_classes>1').fetchall()[0][0],1)


if __name__ == '__main__':
    unittest.main()



