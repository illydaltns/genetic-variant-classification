import math
import struct
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
import zlib

import duckdb
import pandas as pd
import pyarrow.parquet as pq

from src.data_processing.gnomad_io import block_offsets, parse_group, parse_line
from src.data_processing.integration_pilot import integrate, score_value
from src.data_processing.stage_common import average_precision, roc_auc

INFO = 'AC={ac};AN=10;AF={af};nhomalt=0;AF_nfe={af};grpmax=nfe;allele_type=snv'


def bgzf_block(data):
    compressor = zlib.compressobj(6, zlib.DEFLATED, -15)
    body = compressor.compress(data) + compressor.flush()
    size = len(body) + 25
    header = b'\x1f\x8b\x08\x04' + b'\x00' * 4 + b'\x00\xff' + struct.pack('<H', 6) + b'BC' + struct.pack('<HH', 2, size)
    return header + body + struct.pack('<II', zlib.crc32(data) & 0xffffffff, len(data) & 0xffffffff)


class GnomadParsingTests(TestCase):
    def test_multiallelic_rows_are_split_per_allele(self):
        line = '\t'.join(['chr22', '100', 'rs1', 'C', 'A,T', '.', 'PASS', INFO.format(ac='1,2', af='0.1,0.2')])
        records = parse_line(line)
        self.assertEqual([r['variant_key'] for r in records], ['22:100:C:A', '22:100:C:T'])
        self.assertEqual([r['ac'] for r in records], [1, 2])
        self.assertEqual([r['af'] for r in records], [0.1, 0.2])
        self.assertEqual({r['an'] for r in records}, {10})
        self.assertEqual([r['row_alt_count'] for r in records], [2, 2])

    def test_key_matches_clinvar_format(self):
        record = parse_line('\t'.join(['chr22', '17000000', '.', 'g', 'a', '.', 'AC0', INFO.format(ac='0', af='0')]))[0]
        self.assertEqual(record['variant_key'], '22:17000000:g:a')
        self.assertEqual(record['chrom'], '22')
        self.assertIsNone(record['rsid'])

    def test_missing_frequency_is_not_zero(self):
        record = parse_line('\t'.join(['chr22', '5', '.', 'A', 'G', '.', 'AC0', INFO.format(ac='0', af='.')]))[0]
        self.assertIsNone(record['af'])
        self.assertEqual(record['ac'], 0)
        zero = parse_line('\t'.join(['chr22', '6', '.', 'A', 'G', '.', 'AC0', INFO.format(ac='0', af='0')]))[0]
        self.assertEqual(zero['af'], 0.0)

    def test_rows_crossing_block_boundaries_are_read_once(self):
        lines = ['##fileformat=VCFv4.2', '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO']
        lines += ['\t'.join(['chr22', str(1000 + i), '.', 'A', 'C', '.', 'PASS', INFO.format(ac='1', af='0.1')]) for i in range(40)]
        text = ('\n'.join(lines) + '\n').encode()
        chunks = [text[i:i + 97] for i in range(0, len(text), 97)]
        with TemporaryDirectory() as directory:
            path = Path(directory)/'t.vcf.bgz'
            path.write_bytes(b''.join(bgzf_block(c) for c in chunks) + bgzf_block(b''))
            offsets = block_offsets(path)
            starts = offsets[::3]
            total = []
            for i, start in enumerate(starts):
                end = starts[i + 1] if i + 1 < len(starts) else None
                part = Path(directory)/f'p{i}.parquet'
                parse_group((str(path), i, start, end, str(part)))
                if part.exists():
                    total += pq.read_table(part)['pos'].to_pylist()
            self.assertEqual(sorted(total), list(range(1000, 1040)))


class IntegrationTests(TestCase):
    def setUp(self):
        self.db = duckdb.connect()
        clin = pd.DataFrame({
            'variant_key': ['22:1:A:C', '22:2:A:G', '22:3:C:T', '22:4:G:A', '22:5:T:C'],
            'chrom': '22', 'pos': [1, 2, 3, 4, 5], 'ref': list('AACGT'), 'alt': list('CGTAC'),
            'label': [0, 1, 1, 0, 1], 'stars': [1, 2, 0, 1, 1], 'ReviewStatus': 'x', 'ClinicalSignificance': 'x',
            'GeneSymbol': ['G1', 'G1', 'G2', 'G2', 'G3'], 'GeneID': '1', 'VariationID': '1', 'AlleleID': '1',
            'LastEvaluated': 'Jan 01, 2022', 'NumberSubmitters': '1'})
        ref = pd.DataFrame({'variant_key': ['22:1:A:C', '22:2:A:G', '22:3:C:T', '22:4:G:A']})
        mis = pd.DataFrame({'variant_key': ['22:1:A:C', '22:2:A:G', '22:3:C:T']})
        tx = pd.DataFrame({
            'row_id': [10, 10, 20, 30, 40], 'variant_key': ['22:1:A:C', '22:1:A:C', '22:2:A:G', '22:3:C:T', '22:4:G:A'],
            'transcript': ['ENST2', 'ENST1', 'ENST3', 'ENST4', 'ENST5'], 'protein': 'ENSP', 'aapos': ['5', '7', '9', '3', '1'],
            'aaref': 'A', 'aaalt': 'V', 'hgvsp_vep': '.', 'hgvsp_snpeff': '.', 'hgvsp_annovar': '.', 'hgvsc_vep': '.',
            'canonical': ['.', 'YES', '.', 'YES', 'YES'], 'appris': '.', 'tsl': '1', 'gencode_basic': 'Y',
            'consequence': ['Missense', 'Missense', 'Missense', 'Missense', 'Stop-gain']})
        norm = pd.DataFrame({'row_id': [10, 20, 30, 40], 'genename': ['G1;G1', 'G1', 'G2', 'G2'],
                             'Ensembl_transcriptid': ['ENST2;ENST1', 'ENST3', 'ENST4', 'ENST5'],
                             'gene_symbols': [['G1']] * 4, 'SIFT_score': ['0.3;0.01', '.', '0.5', '0.2'],
                             'CADD_phred': ['25', '30', '1', '2']})
        g = pd.DataFrame({'variant_key': ['22:1:A:C', '22:9:A:C'], 'filter': ['PASS', 'PASS'], 'ac': [3, 1],
                          'an': [100, 100], 'af': [None, 0.01], 'nhomalt': [0, 0], 'grpmax': ['nfe', 'nfe']})
        for c in ['af_grpmax', 'faf95', 'faf99', 'fafmax_faf95_max', 'af_afr', 'af_amr', 'af_asj', 'af_eas', 'af_fin',
                  'af_mid', 'af_nfe', 'af_remaining', 'af_sas']:
            g[c] = None
        g['lcr'] = False
        g['segdup'] = False
        for name, frame in dict(clin=clin, ref=ref, mis=mis, tx=tx, norm=norm, g=g).items():
            self.db.register(name + '_df', frame)
            self.db.execute(f'CREATE VIEW {name} AS SELECT * FROM {name}_df')

    def test_star_filter_missense_and_class_flow(self):
        out, flow, _ = integrate(self.db, 1, ['SIFT_score', 'CADD_phred'])
        self.assertEqual(sorted(out.variant_key), ['22:1:A:C', '22:2:A:G'])
        f = flow.set_index('step')
        self.assertEqual(int(f.iloc[0].pathogenic), 3)
        self.assertEqual(int(f.iloc[1].pathogenic), 2)   # star 0 removed
        self.assertEqual(int(f.iloc[2].total), 3)        # 22:5 not in dbNSFP
        self.assertEqual(int(f.iloc[3].total), 2)        # 22:4 stop-gain only

    def test_missing_gnomad_frequency_is_preserved(self):
        out, _, _ = integrate(self.db, 1, ['SIFT_score', 'CADD_phred'])
        row1 = out.set_index('variant_key').loc['22:1:A:C']
        row2 = out.set_index('variant_key').loc['22:2:A:G']
        self.assertTrue(row1.in_gnomad)
        self.assertTrue(math.isnan(row1.gnomad_af))
        self.assertFalse(row2.in_gnomad)
        self.assertTrue(math.isnan(row2.gnomad_af))

    def test_unique_keys_canonical_transcript_and_scores(self):
        out, _, _ = integrate(self.db, 1, ['SIFT_score', 'CADD_phred'])
        self.assertTrue(out.variant_key.is_unique)
        row = out.set_index('variant_key').loc['22:1:A:C']
        self.assertEqual(row.transcript, 'ENST1')
        self.assertEqual(row.representative_rule, 'VEP_canonical')
        self.assertEqual(row.gene, 'G1')
        self.assertAlmostEqual(row.SIFT_score, 0.01)
        self.assertEqual(score_value('0.2;0.9', 'REVEL_score'), 0.9)
        self.assertTrue(math.isnan(score_value('.', 'CADD_phred')))

    def test_zero_star_threshold_keeps_unreviewed(self):
        out, _, _ = integrate(self.db, 0, ['CADD_phred'])
        self.assertIn('22:3:C:T', set(out.variant_key))


class DescriptiveMetricTests(TestCase):
    def test_auc_and_average_precision(self):
        self.assertEqual(roc_auc([0.1, 0.2, 0.8, 0.9], [0, 0, 1, 1]), 1.0)
        self.assertEqual(roc_auc([0.5, 0.5, 0.5, 0.5], [0, 1, 0, 1]), 0.5)
        self.assertEqual(average_precision([0.1, 0.2, 0.8, 0.9], [0, 0, 1, 1]), 1.0)
        self.assertTrue(math.isnan(roc_auc([float('nan'), 1.0], [0, 1])))
