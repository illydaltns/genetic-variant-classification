import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from scripts.build_chr22_integration import DbnsfpEvidence, Transcript, gnomad_evidence, join, key, summarize
from scripts.gnomad_chr22_eda import CHR22_LENGTH


class Chr22IntegrationTests(unittest.TestCase):
    def test_canonical_priority_and_conflicting_transcript_exclusion(self):
        dbnsfp = DbnsfpEvidence()
        dbnsfp.transcripts.update({
            "ENST1": {Transcript("ENST1", "ENSP1", 9, "A", "V", True, "principal1", "1")},
            "ENST2": {Transcript("ENST2", "ENSP2", 9, "A", "V", False, "principal1", "1")},
            "ENST3": {
                Transcript("ENST3", "ENSP3", 9, "A", "V", True, "principal1", "1"),
                Transcript("ENST3", "ENSP3", 10, "A", "V", True, "principal1", "1"),
            },
        })
        dbnsfp.conservation.update({"gerp_rs": {1.5, 2.0}, "phylop100": {0.0}})
        evidence = dbnsfp.integration_fields()
        self.assertEqual(evidence["transcript"], "ENST1")
        self.assertEqual(evidence["transcripts_with_conflicting_protein_evidence"], 1)
        self.assertEqual(evidence["conservation_conflicts"], ["gerp_rs"])
        self.assertEqual(evidence["phylop100"], 0.0)
        self.assertNotIn("gerp_rs", evidence)

    def test_allele_aligned_frequency_and_missing_match_preserve_rows(self):
        content = [
            f"##contig=<ID=chr22,length={CHR22_LENGTH},assembly=gnomAD_GRCh38>",
            "##INFO=<ID=AC,Number=A,Type=Integer,",
            "##INFO=<ID=AN,Number=1,Type=Integer,",
            "##INFO=<ID=AF,Number=A,Type=Float,",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            "chr22\t1\t.\tA\tG,T\t.\tPASS\tAC=1,7;AN=10;AF=0.1,0.7",
            "chr22\t2\t.\tT\tG\t.\tAC0\tAC=0;AN=10;AF=0",
        ]
        pass_key, filter_key, absent_key, unchecked_key = (
            key(1, "A", "T"), key(2, "T", "G"), key(2, "T", "A"), key(3, "C", "T")
        )
        candidates = {
            k: {"variant_key": str(k), "label": 0, "clinvar_ref_match": k != unchecked_key}
            for k in (pass_key, filter_key, absent_key, unchecked_key)
        }
        with TemporaryDirectory() as folder:
            path = Path(folder) / "test.vcf.bgz"
            with gzip.open(path, "wt", encoding="ascii") as stream:
                stream.write("\n".join(content))
            gn = gnomad_evidence(path, set(candidates) - {unchecked_key})
        table = join(candidates, {}, gn)
        rows = table.to_pylist()
        self.assertEqual([row["gnomad_status"] for row in rows],
                         ["pass_af", "filtered", "not_observed", "not_checked"])
        self.assertEqual([row["gnomad_pass_af"] for row in rows], [0.7, None, None, None])
        self.assertEqual(rows[1]["gnomad_af"], 0.0)
        counts, = summarize(table)["by_label"]
        self.assertEqual(counts["clinvar_candidates"], 4)
        self.assertEqual(counts["gnomad_key_match"], 2)
