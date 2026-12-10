"""Regression checks for per-allele gnomAD QC and position-scoped keys."""
import unittest

from scripts.gnomad_chr22_eda import CHR22_LENGTH, summarize


HEADER = [
    f"##contig=<ID=chr22,length={CHR22_LENGTH},assembly=gnomAD_GRCh38>".encode(),
    b"##INFO=<ID=AC,Number=A,Type=Integer,",
    b"##INFO=<ID=AN,Number=1,Type=Integer,",
    b"##INFO=<ID=AF,Number=A,Type=Float,",
    b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
]


class GnomadQualityTests(unittest.TestCase):
    def test_alt_cardinality_and_zero_frequencies(self):
        records = [
            b"chr22\t1\t.\tA\tG,C\t.\tPASS\tAC=0,4;AN=8;AF=0,0.5",
            b"chr22\t1\t.\tA\tG\t.\tAC0\tAN=0;AF=.;CSQ=AC=99",
            b"chr22\t2\t.\tG\tA\t.\tPASS\tAC=9;AN=8;AF=0.9",
            b"chr22\t3\t.\tT\tA\t.\tPASS\tAC=3,2;AN=8;AF=0.375",
        ]
        result = summarize(HEADER + records, b"ANN")

        self.assertEqual(result["alternate_alleles"], 5)
        self.assertEqual(result["unique_allele_keys"], 4)
        self.assertEqual(result["extra_key_occurrences"], 1)
        self.assertEqual(result["snv_reference_validation"], {"ambiguous": 2, "match": 3})
        self.assertEqual(result["info_quality"]["AF"]["zero"], 1)
        self.assertEqual(result["info_quality"]["AF"]["missing"], 1)
        self.assertEqual(result["pass_info_quality"]["AF"]["missing"], 0)
        self.assertEqual(result["info_quality"]["AC"]["missing"], 1)
        self.assertEqual(result["info_quality"]["AC"]["wrong_cardinality_rows"], 1)
        self.assertEqual(result["ac_an_af_consistency"]["ac_greater_than_an"], 1)
        self.assertEqual(result["ac_an_af_consistency"]["af_ratio_discrepant"], 1)

    def test_rejects_decreasing_positions(self):
        records = [
            b"chr22\t2\t.\tA\tG\t.\tPASS\tAC=1;AN=8;AF=0.125",
            b"chr22\t1\t.\tA\tG\t.\tPASS\tAC=1;AN=8;AF=0.125",
        ]
        with self.assertRaisesRegex(ValueError, "coordinate or sort order"):
            summarize(HEADER + records, b"AA")
