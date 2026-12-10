import unittest

import duckdb

from scripts.chr22_combined_eda import correlations


class CombinedEdaTests(unittest.TestCase):
    def test_spearman_uses_pairwise_observations_and_average_tied_ranks(self):
        with duckdb.connect() as db:
            db.execute("""CREATE TABLE cohort AS SELECT * FROM (VALUES
                (0, 4.0, 2.0, 4.0, 4.0, 0.2),
                (0, 3.0, 1.0, 3.0, 3.0, 0.1),
                (0, 3.0, 2.0, 3.0, 3.0, 0.2),
                (0, 1.0, NULL, 1.0, 1.0, NULL),
                (1, 2.0, 3.0, 2.0, 2.0, 0.3)
            ) AS fixture(label,gerp_rs,phylop100,phastcons100,siphy_logodds,gnomad_pass_af)""")
            pair = next(p for p in correlations(db, 0) if p["x"] == "gerp_rs" and p["y"] == "phylop100")
            self.assertEqual(pair["n"], 3)
            self.assertAlmostEqual(pair["spearman"], 0.5)
            self.assertTrue(all(p["spearman"] is None for p in correlations(db, 1)))
