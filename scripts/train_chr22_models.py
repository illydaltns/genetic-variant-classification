"""Select CHR22 tree models on validation and compare them on the fixed test sets."""
import argparse
from dataclasses import dataclass
from importlib.metadata import version
import json
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

import joblib
from lightgbm import LGBMClassifier
import numpy as np
import pyarrow.parquet as pq
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (average_precision_score, confusion_matrix, f1_score, precision_recall_curve,
                             precision_score, recall_score, roc_auc_score)
from xgboost import XGBClassifier

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.prepare_chr22_model_data import FEATURE_SETS, PARTS, SEED, SUMMARY as INPUT_MANIFEST
from src.data_processing.clinvar_io import sha
from src.utils.resource_monitor import atomic_json

SUMMARY = ROOT / "reports/manifests/chr22_model_results.json"
FIGURE = ROOT / "reports/figures/modeling/chr22_model_ap.png"
MODELS = ROOT / "models/chr22"
RARE_AF_MAX = 1e-3
JOBS = 2
PROTOCOLS = ("random", "gene_grouped")
GRID = {
    "random_forest": (
        {"n_estimators": 250, "max_depth": 7, "min_samples_leaf": 4},
        {"n_estimators": 250, "max_depth": None, "min_samples_leaf": 2},
    ),
    "xgboost": (
        {"n_estimators": 200, "max_depth": 3, "learning_rate": 0.05},
        {"n_estimators": 250, "max_depth": 5, "learning_rate": 0.05},
    ),
    "lightgbm": (
        {"n_estimators": 200, "num_leaves": 15, "min_child_samples": 25, "learning_rate": 0.05},
        {"n_estimators": 250, "num_leaves": 31, "min_child_samples": 15, "learning_rate": 0.05},
    ),
}


@dataclass
class SelectedModel:
    estimator: object
    feature_set: str
    algorithm: str
    parameters: dict
    balance_training: bool
    validation_ap: float
    threshold: float
    validation_metrics: dict


def load_protocol(spec):
    tables = []
    for role in ("model_table", "split_table"):
        path = ROOT / spec[role]["path"]
        if sha(path) != spec[role]["sha256"]:
            raise ValueError(f"Preparation manifest checksum differs for {role}.")
        tables.append(pq.read_table(path))
    model, split = tables
    for name in ("variant_key", "label", "partition"):
        if model[name].to_pylist() != split[name].to_pylist():
            raise ValueError(f"Split and model input disagree on {name}.")
    keys = model["variant_key"].to_pylist()
    if not keys or any(key is None for key in keys) or len(set(keys)) != len(keys):
        raise ValueError("Missing or nonunique input variant keys.")
    columns = sorted({name for features in FEATURE_SETS.values() for name in features})
    values = {name: model[name].to_numpy() for name in columns}
    partitions = np.array(model["partition"].to_pylist())
    labels = model["label"].to_numpy()
    af = np.array(split["gnomad_pass_af"].to_pylist(), dtype=float)
    if set(partitions) != set(PARTS) or set(labels) != {0, 1}:
        raise ValueError("Unexpected partition or label in the model input.")
    for part in PARTS:
        if set(labels[partitions == part]) != {0, 1}:
            raise ValueError(f"Both labels are required in {part}.")
    return values, partitions, labels, af


def estimator(algorithm, parameters):
    common = {"random_state": SEED, "n_jobs": JOBS}
    if algorithm == "random_forest":
        return RandomForestClassifier(**common, **parameters)
    if algorithm == "xgboost":
        return XGBClassifier(**common, **parameters, objective="binary:logistic", tree_method="hist",
                             eval_metric="logloss", verbosity=0)
    return LGBMClassifier(**common, **parameters, objective="binary", deterministic=True,
                          force_col_wise=True, verbosity=-1)


def probabilities(model, x):
    if isinstance(model, LGBMClassifier):
        return model.booster_.predict(x, num_threads=JOBS)
    return model.predict_proba(x)[:, 1]


def select_threshold(y, scores):
    precision, recall, thresholds = precision_recall_curve(y, scores)
    precision, recall = precision[:-1], recall[:-1]
    f1 = np.divide(2 * precision * recall, precision + recall, out=np.zeros_like(precision),
                   where=(precision + recall) > 0)
    return float(thresholds[np.flatnonzero(f1 == f1.max())[-1]])


def metrics(y, scores, threshold):
    predicted = scores >= threshold
    tn, fp, fn, tp = confusion_matrix(y, predicted, labels=[0, 1]).ravel()
    both = np.unique(y).size == 2
    return {
        "n": int(y.size), "positive": int(fn + tp),
        "prevalence": float((fn + tp) / y.size) if y.size else None,
        "roc_auc": float(roc_auc_score(y, scores)) if both else None,
        "average_precision": float(average_precision_score(y, scores)) if both else None,
        "f1": float(f1_score(y, predicted, zero_division=0)) if y.size else None,
        "precision": float(precision_score(y, predicted, zero_division=0)) if y.size else None,
        "recall": float(recall_score(y, predicted, zero_division=0)) if y.size else None,
        "specificity": float(tn / (tn + fp)) if tn + fp else None,
        "confusion_matrix": {"tn": int(tn), "fp": int(fp), "fn": int(fn), "tp": int(tp)},
    }


def select_model(algorithm, feature_set, x_train, y_train, x_val, y_val):
    weight_positive = np.count_nonzero(y_train == 0) / np.count_nonzero(y_train == 1)
    weights = np.where(y_train == 1, weight_positive, 1.0)
    best = None
    for parameters in GRID[algorithm]:
        for weighted in (False, True):
            model = estimator(algorithm, parameters)
            model.fit(x_train, y_train, sample_weight=weights if weighted else None)
            prediction = probabilities(model, x_val)
            ap = float(average_precision_score(y_val, prediction))
            if best is None or ap > best.validation_ap:
                threshold = select_threshold(y_val, prediction)
                best = SelectedModel(model, feature_set, algorithm, parameters, weighted, ap, threshold,
                                     metrics(y_val, prediction, threshold))
    return best


def save_model(path, selection):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, suffix=".tmp", delete=False) as stream:
        tmp_path = Path(stream.name)
    try:
        joblib.dump({
            "estimator": selection.estimator, "feature_columns": FEATURE_SETS[selection.feature_set],
            "threshold": selection.threshold, "algorithm": selection.algorithm,
        }, tmp_path, compress=3)
        tmp_path.replace(path)
    finally:
        tmp_path.unlink(missing_ok=True)


def select_protocol(data):
    values, partitions, labels, _ = data
    train, val = partitions == "train", partitions == "validation"
    selected = []
    for feature_set, names in FEATURE_SETS.items():
        x_train = np.column_stack([values[name][train] for name in names])
        x_val = np.column_stack([values[name][val] for name in names])
        if not np.isfinite(x_train).all() or not np.isfinite(x_val).all():
            raise ValueError(f"Unprepared train or validation feature in {feature_set}.")
        for algorithm in GRID:
            selected.append(select_model(algorithm, feature_set, x_train, labels[train], x_val, labels[val]))
    return selected


def evaluate_protocol(protocol, data, selected, model_dir):
    values, partitions, labels, af = data
    test = partitions == "test"
    measured = np.isfinite(af[test])
    masks = {"all": np.ones_like(measured), "observed_af": measured,
             "rare_observed_af": measured & (af[test] < RARE_AF_MAX)}
    results = []
    y = labels[test]
    for choice in selected:
        x_test = np.column_stack([values[name][test] for name in FEATURE_SETS[choice.feature_set]])
        if not np.isfinite(x_test).all():
            raise ValueError(f"Unprepared test feature in {choice.feature_set}.")
        score = probabilities(choice.estimator, x_test)
        path = model_dir / f"{protocol}__{choice.feature_set}__{choice.algorithm}.joblib"
        save_model(path, choice)
        results.append({
            "algorithm": choice.algorithm, "feature_set": choice.feature_set, "parameters": choice.parameters,
            "balanced_training_weights": choice.balance_training, "threshold": choice.threshold,
            "validation": choice.validation_metrics,
            "test": {name: metrics(y[mask], score[mask], choice.threshold) for name, mask in masks.items()},
            "local_model_file": path.name,
        })
    return results


def plot_results(data, path):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), layout="constrained", sharex=True, sharey=True)
    fig.suptitle("Kromozom 22 · Sabit test kümelerinde ortalama kesinlik (AP)")
    features = ["Biyoloji", "Biyoloji + AF", "Biyoloji + AF + eksiklik", "AF eksikliği"]
    positions = np.arange(len(features))
    for ax, protocol, title in zip(axes, PROTOCOLS, ("Rastgele tabakalı", "Gen bazlı")):
        rows = data["protocols"][protocol]["results"]
        scores = {(r["feature_set"], r["algorithm"]): r["test"]["all"]["average_precision"] for r in rows}
        for i, (key, name, color) in enumerate(zip(GRID, ("Random Forest", "XGBoost", "LightGBM"),
                                                    ("#36688d", "#d28a43", "#677c55"))):
            ax.barh(positions + (i - 1) * 0.24, [scores[(f, key)] for f in FEATURE_SETS],
                    0.23, color=color, label=name)
        ax.axvline(rows[0]["test"]["all"]["prevalence"], color="#555", ls="--", lw=1,
                   label="Patojenik oranı")
        ax.set(title=title, xlabel="Test AP", xlim=(0, 1), yticks=positions, yticklabels=features)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", alpha=0.2)
        ax.set_axisbelow(True)
    axes[0].invert_yaxis()
    handles, labels = axes[1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=4, frameon=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared-manifest", type=Path, default=INPUT_MANIFEST)
    parser.add_argument("--summary", type=Path, default=SUMMARY)
    parser.add_argument("--figure", type=Path, default=FIGURE)
    parser.add_argument("--model-dir", type=Path, default=MODELS)
    args = parser.parse_args()
    manifest = json.loads(args.prepared_manifest.read_text(encoding="utf-8"))
    if manifest["feature_sets"] != FEATURE_SETS:
        raise ValueError("Prepared feature sets do not match the model policy.")
    inputs = {protocol: load_protocol(manifest["protocols"][protocol]) for protocol in PROTOCOLS}
    selections = {}
    winners = {}
    for protocol, data in inputs.items():
        selected = select_protocol(data)
        winner = max(selected, key=lambda item: item.validation_ap)
        winners[protocol] = {"algorithm": winner.algorithm, "feature_set": winner.feature_set}
        selections[protocol] = selected
        print(f"{protocol}: validation locked ({winner.algorithm}, {winner.feature_set}).", flush=True)
    result = {
        "seed": SEED, "prepared_manifest_sha256": sha(args.prepared_manifest), "rare_af_upper_exclusive": RARE_AF_MAX,
        "versions": {package: version(package) for package in
                     ("numpy", "pyarrow", "scipy", "scikit-learn", "xgboost", "lightgbm", "joblib", "matplotlib")},
        "selection": {"model": "validation average precision", "threshold": "validation positive-class F1",
                      "refit_after_selection": False, "test_subsets_use_same_threshold": True},
        "protocols": {
            protocol: {"validation_winner": winners[protocol],
                       "results": evaluate_protocol(protocol, data, selections[protocol], args.model_dir)}
            for protocol, data in inputs.items()
        },
    }
    plot_results(result, args.figure)
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(args.summary, result)
    print("Evaluated 24 selected protocol, feature-set and model combinations.", flush=True)


if __name__ == "__main__":
    main()
