import unittest

import numpy as np

try:
    from scripts.train_chr22_models import metrics, select_threshold
except ModuleNotFoundError as error:
    if error.name not in {"joblib", "lightgbm", "scipy", "sklearn", "threadpoolctl", "xgboost"}:
        raise
    raise unittest.SkipTest("Modeling dependencies are optional. Install requirements-modeling.txt.") from error


class ModelEvaluationTests(unittest.TestCase):
    def test_validation_f1_tie_chooses_higher_threshold(self):
        y = np.array([1, 0, 0, 1])
        scores = np.array([0.9, 0.8, 0.7, 0.6])
        self.assertEqual(select_threshold(y, scores), 0.9)

    def test_evaluation_keeps_supplied_threshold_and_reporting_denominators(self):
        result = metrics(np.array([1, 0, 0, 1]), np.array([0.9, 0.8, 0.7, 0.6]), 0.8)
        self.assertEqual(result["confusion_matrix"], {"tn": 1, "fp": 1, "fn": 1, "tp": 1})
        self.assertEqual(result["f1"], 0.5)
        self.assertEqual(result["prevalence"], 0.5)
        single_class = metrics(np.array([0, 0]), np.array([0.8, 0.7]), 0.8)
        self.assertIsNone(single_class["average_precision"])
        self.assertIsNone(single_class["roc_auc"])
