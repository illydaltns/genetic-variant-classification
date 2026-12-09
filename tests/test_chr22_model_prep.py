import unittest

from scripts.prepare_chr22_model_data import (
    NUMERIC, annotation_entities, audit_partitions, connected_groups, model_features, train_medians,
)


class ModelPrepTests(unittest.TestCase):
    def test_transitive_links_across_sources_and_versioned_identifiers(self):
        variants = [
            ("first", ["GENE_A"], ["GENE_B"], "ENST1.1", "ENSP1.1"),
            ("second", ["GENE_C"], ["GENE_B"], "ENST2", "ENSP2"),
            ("third", ["GENE_D"], ["GENE_E"], "ENST1.2", "ENSP3"),
            ("fourth", ["GENE_F"], ["GENE_F"], "ENST4", "ENSP4"),
        ]
        rows = [{"variant_key": key, "clinvar_genes": left, "dbnsfp_genes": right, "transcript": tx, "protein": protein}
                for key, left, right, tx, protein in variants]
        groups = connected_groups({row["variant_key"]: annotation_entities(row) for row in rows})
        self.assertEqual(groups["first"], groups["second"])
        self.assertEqual(groups["first"], groups["third"])
        self.assertNotEqual(groups["first"], groups["fourth"])

    def test_imputation_uses_only_training_values_and_distinguishes_observed_zero(self):
        rows = []
        for key, value, af in (("a", 2.0, -8.0), ("b", 4.0, -4.0), ("c", 99.0, None), ("d", 99.0, -1.0)):
            rows.append({"variant_key": key, **dict.fromkeys(NUMERIC, value), "af_log10": af,
                         "aa_ref": "A", "aa_alt": "V"})
        filled = train_medians(rows, {"a": "train", "b": "train", "c": "validation", "d": "test"})
        self.assertEqual(filled["gerp_rs"], {"median": 3.0, "training_observed": 2})
        self.assertEqual(filled["af_log10"], {"median": -6.0, "training_observed": 2})
        validation = model_features(rows[2], filled)
        self.assertEqual(validation["af_log10"], -6.0)
        self.assertEqual(validation["af_missing"], 1)
        self.assertEqual(validation["gerp_rs"], 99.0)
        self.assertEqual(model_features(rows[0], filled)["af_missing"], 0)
        self.assertEqual(model_features(rows[0], filled)["af_log10"], -8.0)

    def test_grouped_protocol_rejects_gene_overlap(self):
        assignments = {f"{part}{label}": part for part in ("train", "validation", "test") for label in (0, 1)}
        rows = [{"variant_key": key, "label": int(key[-1]), "af_log10": None, "review_stars": 0} for key in assignments]
        entities = {key: ["gene:COMMON"] for key in assignments}
        groups = {key: "gene:COMMON" for key in assignments}
        with self.assertRaisesRegex(ValueError, "spans multiple partitions"):
            audit_partitions(rows, assignments, entities, groups, require_disjoint=True)
