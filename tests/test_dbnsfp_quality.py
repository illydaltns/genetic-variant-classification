"""Small synthetic controls for dbNSFP QC and descriptive statistics."""
import unittest
import numpy as np
import pandas as pd

from src.data_processing.dbnsfp_transcripts import aligned, consequence
from src.data_processing.dbnsfp_statistics import common, describe
from src.data_processing.reference_validation import reference_status, variant_key


class DbnsfpQualityTests(unittest.TestCase):
    def test_reference_lookup_is_one_based(self):
        seq=b'ACGTRN'
        self.assertEqual(reference_status(seq,'22',1,'A','C'),('Eşleşti','A'))
        self.assertEqual(reference_status(seq,'22',2,'A','G'),('Uyuşmadı','C'))
        self.assertEqual(reference_status(seq,'22',0,'A','T'),('Konum geçersiz',None))
        self.assertEqual(reference_status(seq,'22',5,'A','T'),('Referans belirsiz','R'))
        self.assertEqual(reference_status(seq,'21',1,'A','C'),('Kromozom geçersiz',None))
        self.assertEqual(reference_status(seq,'22',6,'A','A'),('Alel geçersiz',None))
        self.assertEqual(variant_key('22',2,'C','A'),'22:2:C:A')
        self.assertIsNone(variant_key('22',50_818_469,'C','A'))

    def test_alignment_preserves_empty_slots(self):
        self.assertEqual(aligned('ABC;.;DEF',3),(['ABC','.','DEF'],True))
        self.assertEqual(aligned('ABC;DEF',3),(['.','.','.'],False))
        self.assertEqual(aligned('.',2),(['.','.'],True))

    def test_missense_requires_consistent_protein_evidence(self):
        assess=lambda a,b,p,h:consequence(a,b,p,'ENSP1','ENST1',(h,))
        self.assertEqual(assess('A','V','12','p.Ala12Val'),'Missense')
        self.assertEqual(assess('A','V','11','p.Ala12Val'),'Belirsiz')
        self.assertEqual(assess('A','V','12','.'),'Belirsiz')
        self.assertEqual(assess('M','V','1','p.Met1?'),'Başlangıç kodonu belirsiz')
        self.assertEqual(assess('A','A','12','p.Ala12='),'Synonymous')
        self.assertEqual(assess('A','*','12','p.Ala12Ter'),'Stop-gain')
        self.assertEqual(assess('A','X','12','p.Ala12Ter'),'Stop-gain')
        self.assertEqual(assess('A','X','12','p.A12X'),'Belirsiz')
        self.assertEqual(assess('X','R','12','p.Ter12ArgextTer4'),'Stop-loss')
        self.assertEqual(assess('*','A','12','p.Ter12Ala'),'Stop-loss')
        self.assertEqual(assess('.','.','-1','.'),'Splice-site')

    def test_numeric_zero_is_not_missing(self):
        stats=describe(np.array([0.,.5,1.]),'REVEL_score',4,1,0,'Skaler')
        self.assertEqual(stats['minimum'],0)
        self.assertEqual(stats['valid'],3)
        self.assertEqual(stats['median'],.5)
        self.assertEqual(stats['outside_expected'],0)

    def test_pairwise_observation_counts(self):
        data=pd.DataFrame({'x':[1.,2.,3.,None],'y':[1.,None,3.,4.]})
        self.assertEqual(common(data).loc['x','y'],2)
        self.assertEqual(data.corr(method='pearson').loc['x','y'],1)
        self.assertAlmostEqual(data.corr(method='spearman').loc['x','y'],1)

