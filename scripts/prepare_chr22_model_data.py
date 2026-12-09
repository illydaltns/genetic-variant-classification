"""Prepare reproducible random and leakage-checked gene splits for chr22 models."""
import argparse
from collections import Counter, defaultdict
from math import isfinite, log10
from pathlib import Path
from random import Random
from statistics import median
import sys
from tempfile import NamedTemporaryFile

import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.build_chr22_integration import CONSERVATION, PARQUET
from src.data_processing.clinvar_io import sha
from src.data_processing.dbnsfp_transcripts import AA
from src.utils.resource_monitor import atomic_json

SEED = 2026
PARTS = ("train", "validation", "test")
RATIOS = (0.70, 0.15, 0.15)
LABELS = (0, 1)
AF_FLOOR = 1e-8
MISSING_SYMBOLS = {"", ".", "-", "NA", "-1"}
SCORES = tuple(CONSERVATION.values())
NUMERIC = (*SCORES, "af_log10")
AA_CODES = frozenset(AA)
AA_FEATURES = tuple(f"{kind}_{aa}" for kind in ("aa_ref", "aa_alt") for aa in AA)
FEATURE_SETS = {
    "biology": [*SCORES, *AA_FEATURES],
    "biology_plus_af": [*SCORES, *AA_FEATURES, "af_log10"],
    "biology_plus_af_and_missingness": [*SCORES, *AA_FEATURES, "af_log10", "af_missing"],
    "af_missingness_only": ["af_missing"],
}
INPUT_COLUMNS = (
    "variant_key", "label", "review_stars", "clinvar_genes", "dbnsfp_genes",
    "transcript", "protein", "aa_ref", "aa_alt", *SCORES, "gnomad_pass_af",
)
METADATA = [("variant_key", pa.string()), ("partition", pa.string()), ("label", pa.int8())]
SPLIT_SCHEMA = pa.schema([
    *METADATA, ("group", pa.string()), ("review_stars", pa.int8()), ("af_observed", pa.bool_()),
    ("gnomad_pass_af", pa.float64()),
])
MODEL_SCHEMA = pa.schema([
    *METADATA, *((name, pa.float64()) for name in NUMERIC),
    *((name, pa.int8()) for name in (*AA_FEATURES, "af_missing")),
])
SUMMARY = ROOT / "reports/manifests/chr22_model_prep.json"


def load_cohort(path):
    rows = pq.read_table(path, columns=list(INPUT_COLUMNS), filters=[("missense_cohort", "=", True)]).to_pylist()
    rows.sort(key=lambda row: row["variant_key"] or "")
    if not rows or any(not row["variant_key"] for row in rows) or len({r["variant_key"] for r in rows}) != len(rows):
        raise ValueError("The missense cohort must have nonempty and unique variant keys.")
    for row in rows:
        if row["label"] not in LABELS or any(r not in AA_CODES for r in (row["aa_ref"], row["aa_alt"])):
            raise ValueError(f"Unexpected label or amino acid for {row['variant_key']}.")
        if row["aa_ref"] == row["aa_alt"]:
            raise ValueError(f"Identical amino acids for missense candidate {row['variant_key']}.")
        for name in (*SCORES, "gnomad_pass_af"):
            if row[name] is not None and not isfinite(row[name]):
                raise ValueError(f"Nonfinite {name} for {row['variant_key']}.")
        af = row["gnomad_pass_af"]
        if af is not None and not 0 <= af <= 1:
            raise ValueError(f"Frequency outside [0, 1] for {row['variant_key']}.")
        row["af_log10"] = log10(max(af, AF_FLOOR)) if af is not None else None
    return rows


def annotation_entities(row):
    symbols = {value.strip().upper() for column in ("clinvar_genes", "dbnsfp_genes")
               for value in row[column] or [] if value is not None}
    genes = {"gene:" + name for name in symbols - MISSING_SYMBOLS}
    if not genes or not row["transcript"] or not row["protein"]:
        raise ValueError(f"Missing grouping annotations for {row['variant_key']}.")
    return sorted(genes | {
        "transcript:" + row["transcript"].split(".", 1)[0],
        "protein:" + row["protein"].split(".", 1)[0],
    })


def connected_groups(entities):
    parents = {entity: entity for group in entities.values() for entity in group}

    def root(entity):
        while parents[entity] != entity:
            parents[entity] = parents[parents[entity]]
            entity = parents[entity]
        return entity

    for group in entities.values():
        for other in group[1:]:
            first, second = sorted((root(group[0]), root(other)))
            parents[second] = first
    return {variant: root(group[0]) for variant, group in entities.items()}


def target_counts(rows):
    label_counts = Counter(row["label"] for row in rows)
    targets = {part: {} for part in PARTS}
    for label in LABELS:
        n = label_counts[label]
        exact = [n * ratio for ratio in RATIOS]
        rounded = [int(count) for count in exact]
        by_remainder = sorted(range(len(PARTS)), key=lambda i: (-(exact[i] - rounded[i]), i))
        for index in by_remainder[:n - sum(rounded)]:
            rounded[index] += 1
        for part, count in zip(PARTS, rounded):
            targets[part][label] = count
    if any(count == 0 for target in targets.values() for count in target.values()):
        raise ValueError("Each partition needs a positive target for both labels.")
    return targets


def stratified_assignments(rows, targets):
    assignments = {}
    generator = Random(SEED)
    for label in LABELS:
        keys = sorted(row["variant_key"] for row in rows if row["label"] == label)
        generator.shuffle(keys)
        start = 0
        for part in PARTS:
            end = start + targets[part][label]
            assignments.update((key, part) for key in keys[start:end])
            start = end
    return assignments


def grouped_assignments(rows, groups, targets):
    members = defaultdict(list)
    for row in rows:
        members[groups[row["variant_key"]]].append(row)
    group_order = sorted(members)
    Random(SEED).shuffle(group_order)
    group_order.sort(key=lambda group: -len(members[group]))
    counts = {part: Counter() for part in PARTS}
    assignments = {}

    def increase(part, addition):
        return sum(
            (addition[label] ** 2 + 2 * addition[label] * (counts[part][label] - targets[part][label]))
            / targets[part][label]
            for label in LABELS
        )

    for group in group_order:
        addition = Counter(row["label"] for row in members[group])
        selected = min(PARTS, key=lambda part: increase(part, addition))
        counts[selected].update(addition)
        assignments.update((row["variant_key"], selected) for row in members[group])
    return assignments


def train_medians(rows, assignments):
    train = [row for row in rows if assignments[row["variant_key"]] == "train"]
    result = {}
    for name in NUMERIC:
        values = [row[name] for row in train if row[name] is not None]
        if not values:
            raise ValueError(f"No observed training values for {name}.")
        result[name] = {"median": median(values), "training_observed": len(values)}
    return result


def model_features(row, imputation):
    numbers = {name: row[name] if row[name] is not None else imputation[name]["median"] for name in NUMERIC}
    amino_acids = {f"{kind}_{aa}": int(row[kind] == aa) for kind in ("aa_ref", "aa_alt") for aa in AA}
    return {**numbers, **amino_acids, "af_missing": int(row["af_log10"] is None)}


def audit_partitions(rows, assignments, entities, groups, require_disjoint):
    if set(assignments) != {row["variant_key"] for row in rows}:
        raise ValueError("A variant key is missing from the split or has no input row.")
    parts = {part: [] for part in PARTS}
    for row in rows:
        parts[assignments[row["variant_key"]]].append(row)
    audit = {}
    memberships = defaultdict(set)
    group_memberships = defaultdict(set)
    for part, members in parts.items():
        audit[part] = {}
        for label in LABELS:
            selected = [row for row in members if row["label"] == label]
            if not selected:
                raise ValueError(f"Partition {part} has no records for label {label}.")
            audit[part][label] = {
                "n": len(selected), "af_observed": sum(row["af_log10"] is not None for row in selected),
                "min_two_stars": sum((row["review_stars"] or 0) >= 2 for row in selected),
            }
        for row in members:
            key = row["variant_key"]
            for entity in entities[key]:
                memberships[entity].add(part)
            group_memberships[groups[key]].add(part)
    overlaps = Counter(entity.split(":", 1)[0] for entity, seen in memberships.items() if len(seen) > 1)
    overlaps["connected_group"] = sum(len(seen) > 1 for seen in group_memberships.values())
    if require_disjoint and any(overlaps.values()):
        raise ValueError("Gene, transcript, protein or connected group spans multiple partitions.")
    return {"by_partition": audit, "cross_partition_overlap": {
        name: overlaps[name] for name in ("gene", "transcript", "protein", "connected_group")
    }}


def write_parquet(path, table):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, suffix=".tmp", delete=False) as stream:
        temporary = Path(stream.name)
    try:
        pq.write_table(table, temporary, compression="zstd")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def prepare_protocol(rows, assignments, groups, entities, name):
    audit = audit_partitions(rows, assignments, entities, groups, require_disjoint=name == "gene_grouped")
    imputation = train_medians(rows, assignments)
    split_rows, model_rows = [], []
    for row in rows:
        key = row["variant_key"]
        meta = {"variant_key": key, "partition": assignments[key], "label": row["label"]}
        split_rows.append({**meta, "group": groups[key], "review_stars": row["review_stars"],
                           "af_observed": row["af_log10"] is not None, "gnomad_pass_af": row["gnomad_pass_af"]})
        model_rows.append({**meta, **model_features(row, imputation)})
    split_path = ROOT / f"data/splits/chr22_{name}.parquet"
    model_path = ROOT / f"data/processed/chr22_model_{name}.parquet"
    write_parquet(split_path, pa.Table.from_pylist(split_rows, schema=SPLIT_SCHEMA))
    write_parquet(model_path, pa.Table.from_pylist(model_rows, schema=MODEL_SCHEMA))
    return {
        **audit, "training_imputation": imputation,
        "split_table": {"path": split_path.relative_to(ROOT).as_posix(), "sha256": sha(split_path)},
        "model_table": {"path": model_path.relative_to(ROOT).as_posix(), "sha256": sha(model_path)},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=PARQUET)
    args = parser.parse_args()
    rows = load_cohort(args.input)
    entities = {row["variant_key"]: annotation_entities(row) for row in rows}
    groups = connected_groups(entities)
    targets = target_counts(rows)
    protocols = {
        "random": stratified_assignments(rows, targets),
        "gene_grouped": grouped_assignments(rows, groups, targets),
    }
    result = {
        "policy": "chr22 model preparation v1", "input_parquet_sha256": sha(args.input), "n": len(rows),
        "seed": SEED, "target_fractions": dict(zip(PARTS, RATIOS)), "class_targets": targets,
        "connected_groups": len(set(groups.values())), "largest_group": max(Counter(groups.values()).values()),
        "af_log10_floor": AF_FLOOR, "feature_sets": FEATURE_SETS,
        "protocols": {name: prepare_protocol(rows, assignments, groups, entities, name)
                      for name, assignments in protocols.items()},
    }
    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(SUMMARY, result)
    print(f"Prepared {len(rows):,} missense candidates for both split protocols.")


if __name__ == "__main__":
    main()
