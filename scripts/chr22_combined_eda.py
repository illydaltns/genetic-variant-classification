"""Describe the integrated chr22 missense cohort before feature preparation."""
import argparse
from itertools import combinations
from pathlib import Path
import sys

import duckdb

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.build_chr22_integration import CONSERVATION, PARQUET
from src.data_processing.clinvar_io import sha, sql_string
from src.utils.resource_monitor import atomic_json

SUMMARY = ROOT / "reports/manifests/chr22_combined_eda.json"
FIGURES = ROOT / "reports/figures/integration"
FEATURES = [*CONSERVATION.values(), "gnomad_pass_af"]
LABELS = {0: "Benign", 1: "Patojenik"}
AF_GROUPS = ("zero", "lt_0.0001", "lt_0.001", "lt_0.01", "ge_0.01")
STATUSES = ("pass_af", "filtered", "not_observed", "pass_no_af")


def records(db, query):
    return db.sql(query).to_arrow_table().to_pylist()


def prepare_cohort(db, source):
    db.execute(f"""CREATE TEMP VIEW cohort AS
        SELECT * FROM read_parquet({sql_string(source)}) WHERE missense_cohort""")
    total, unique_keys, invalid = db.execute("""SELECT count(*), count(DISTINCT variant_key),
        count(*) FILTER (WHERE label IS NULL OR label NOT IN (0, 1)
           OR gnomad_status IS NULL OR gnomad_status NOT IN ('pass_af','filtered','not_observed','pass_no_af')
           OR (gnomad_status = 'pass_af') <> (gnomad_pass_af IS NOT NULL)
           OR gnomad_pass_af < 0 OR gnomad_pass_af > 1 OR NOT isfinite(gnomad_pass_af))
        FROM cohort""").fetchone()
    if not total or total != unique_keys or invalid:
        raise ValueError("Missing, duplicated or invalid integrated missense cohort rows.")
    for source_name, column in (("clinvar", "clinvar_genes"), ("dbnsfp", "dbnsfp_genes")):
        db.execute(f"""CREATE TEMP VIEW {source_name}_genes AS
            SELECT DISTINCT variant_key, label, upper(trim(item)) gene
            FROM cohort, unnest({column}) AS annotation(item)
            WHERE upper(trim(item)) NOT IN ('', '.', '-', 'NA', '-1')""")


def gene_profile(db, source):
    membership = f"{source}_genes"
    return {
        "by_label": records(db, f"""WITH counts AS (
            SELECT variant_key, label, count(*) genes FROM {membership} GROUP BY ALL
        ) SELECT c.label, count(*) FILTER (WHERE m.genes IS NULL) no_gene,
            count(*) FILTER (WHERE m.genes > 1) multiple_genes,
            (SELECT count(DISTINCT gene) FROM {membership} g WHERE g.label = c.label) distinct_genes
        FROM cohort c LEFT JOIN counts m USING (variant_key, label) GROUP BY c.label ORDER BY c.label"""),
        "label_overlap": records(db, f"""WITH per_gene AS (
            SELECT gene, count(DISTINCT label) labels, min(label) first_label FROM {membership} GROUP BY gene
        ) SELECT count(*) FILTER (WHERE labels = 2) both_labels,
            count(*) FILTER (WHERE labels = 1 AND first_label = 0) only_benign,
            count(*) FILTER (WHERE labels = 1 AND first_label = 1) only_pathogenic FROM per_gene""")[0],
        "top_genes": records(db, f"""SELECT gene, count(*) n,
            count(*) FILTER (WHERE label = 0) benign, count(*) FILTER (WHERE label = 1) pathogenic
            FROM {membership} GROUP BY gene ORDER BY n DESC, gene LIMIT 10"""),
    }


def correlations(db, subset):
    filters = "" if subset is None else f"AND label = {subset}"
    result = []
    for a, b in combinations(FEATURES, 2):
        # The ranks must be calculated after pairwise deletion. Give ties their average rank.
        data = records(db, f"""WITH pairs AS (
            SELECT {a} x, {b} y FROM cohort
            WHERE isfinite({a}) AND isfinite({b}) {filters}
        ), ranks AS (
            SELECT x, y,
                rank() OVER (ORDER BY x) + (count(*) OVER (PARTITION BY x) - 1) / 2.0 rx,
                rank() OVER (ORDER BY y) + (count(*) OVER (PARTITION BY y) - 1) / 2.0 ry
            FROM pairs
        ) SELECT count(*) n,
            CASE WHEN count(DISTINCT x)>1 AND count(DISTINCT y)>1 THEN corr(x,y) END pearson,
            CASE WHEN count(DISTINCT x)>1 AND count(DISTINCT y)>1 THEN corr(rx,ry) END spearman
          FROM ranks""")[0]
        result.append({"x": a, "y": b, **data})
    return result


def summarize(db):
    missing = ", ".join(f"count(*) FILTER (WHERE NOT coalesce(isfinite({name}), false)) {name}"
                        for name in FEATURES)
    by_label = records(db, f"""SELECT label, count(*) n, {missing},
        count(*) FILTER (WHERE canonical) canonical_transcript,
        count(*) FILTER (WHERE missense_transcripts > 1) multiple_missense_transcripts
        FROM cohort GROUP BY label ORDER BY label""")
    review = records(db, """SELECT star_threshold, label,
        count(*) FILTER (WHERE star_threshold = 0 OR review_stars >= star_threshold) n,
        count(*) FILTER (WHERE (star_threshold = 0 OR review_stars >= star_threshold)
                        AND gnomad_pass_af IS NOT NULL) af_available
        FROM cohort CROSS JOIN (VALUES (0), (1), (2)) AS levels(star_threshold)
        GROUP BY star_threshold, label ORDER BY star_threshold, label""")
    af_bins = records(db, """WITH grouped AS (
        SELECT label, CASE WHEN gnomad_pass_af = 0 THEN 'zero'
            WHEN gnomad_pass_af < 0.0001 THEN 'lt_0.0001'
            WHEN gnomad_pass_af < 0.001 THEN 'lt_0.001'
            WHEN gnomad_pass_af < 0.01 THEN 'lt_0.01' ELSE 'ge_0.01' END af_group
        FROM cohort WHERE gnomad_pass_af IS NOT NULL
    ) SELECT label, af_group, count(*) n FROM grouped GROUP BY ALL ORDER BY label, af_group""")
    distinct_sources = records(db, """SELECT label, count(*) disjoint_gene_symbols FROM cohort c
        WHERE EXISTS (SELECT 1 FROM clinvar_genes g WHERE g.variant_key = c.variant_key)
          AND EXISTS (SELECT 1 FROM dbnsfp_genes g WHERE g.variant_key = c.variant_key)
          AND NOT EXISTS (SELECT 1 FROM clinvar_genes a JOIN dbnsfp_genes b USING (variant_key,gene)
                          WHERE a.variant_key = c.variant_key)
        GROUP BY label ORDER BY label""")
    quantiles = " UNION ALL ".join(f"""SELECT label, '{name}' feature, count(*) n,
             quantile_cont({name}, 0.25) q1, median({name}) median, quantile_cont({name}, 0.75) q3
             FROM cohort WHERE isfinite({name}) GROUP BY label""" for name in CONSERVATION.values())
    return {
        "scope": "GRCh38 chr22 integrated missense cohort",
        "by_label": by_label,
        "gnomad_status_by_label": records(db, """SELECT label, gnomad_status, count(*) n
             FROM cohort GROUP BY ALL ORDER BY label, gnomad_status"""),
        "af_bins_by_label": af_bins,
        "af_quantiles_by_label": records(db, """SELECT label, count(*) n,
            min(gnomad_pass_af) minimum, quantile_cont(gnomad_pass_af, 0.25) q1,
            median(gnomad_pass_af) median, quantile_cont(gnomad_pass_af, 0.75) q3, max(gnomad_pass_af) maximum
            FROM cohort WHERE gnomad_pass_af IS NOT NULL GROUP BY label ORDER BY label"""),
        "conservation_quantiles_by_label": records(db, f"SELECT * FROM ({quantiles}) ORDER BY feature, label"),
        "review_thresholds": review,
        "genes": {source: gene_profile(db, source) for source in ("clinvar", "dbnsfp")},
        "disjoint_source_gene_symbols": distinct_sources,
        "correlations": {name: correlations(db, subset) for name, subset in (
            ("all", None), ("benign", 0), ("pathogenic", 1)
        )},
    }


def plot(data, figure_dir):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    import numpy as np

    figure_dir.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), layout="constrained")
    status, frequency, genes = axes
    totals = {row["label"]: row["n"] for row in data["by_label"]}
    status_counts = {(r["label"], r["gnomad_status"]): r["n"] for r in data["gnomad_status_by_label"]}
    offsets = [0.0, 0.0]
    for raw, name, color in zip(STATUSES, ("PASS ve AF var", "Filtreli", "Anahtar yok", "PASS, AF eksik"),
                                ("#386a91", "#e3ab5c", "#a8b2bb", "#634b79")):
        values = [100 * status_counts.get((label, raw), 0) / totals[label] if label in totals else 0
                  for label in LABELS]
        if not any(values):
            continue
        status.barh(list(LABELS.values()), values, left=offsets, label=name, color=color)
        offsets = [previous + value for previous, value in zip(offsets, values)]
    status.set(xlim=(0, 100), xlabel="Sınıftaki adayların payı (%)", title="gnomAD kapsaması")
    status.legend(fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.3), ncol=2, frameon=False)

    af_counts = {(r["label"], r["af_group"]): r["n"] for r in data["af_bins_by_label"]}
    positions = np.arange(len(AF_GROUPS))
    for label, name, color in ((0, "Benign", "#386a91"), (1, "Patojenik", "#a34851")):
        values = [af_counts.get((label, group), 0) for group in AF_GROUPS]
        denominator = sum(values)
        frequency.bar(positions + (label - 0.5) * 0.36,
                      [100 * value / denominator if denominator else 0 for value in values],
                      0.36, label=name, color=color)
    frequency.set(xticks=positions, xticklabels=["0", "<10⁻⁴", "10⁻⁴–10⁻³", "10⁻³–10⁻²", "≥10⁻²"],
                  ylabel="AF gözlenen adayların payı (%)", title="Gözlenen alel frekansı")
    frequency.legend(fontsize=8, frameon=False)

    top = data["genes"]["dbnsfp"]["top_genes"][:8][::-1]
    genes.barh([r["gene"] for r in top], [r["benign"] for r in top], color="#386a91")
    genes.barh([r["gene"] for r in top], [r["pathogenic"] for r in top],
               left=[r["benign"] for r in top], color="#a34851")
    genes.set(xlabel="Varyant–gen çifti sayısı", title="En sık dbNSFP genleri")
    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
    fig.savefig(figure_dir / "chr22_combined_overview.png", dpi=150)
    plt.close(fig)

    short_names = ["GERP++ RS", "phyloP", "phastCons", "SiPhy", "gnomAD AF"]
    fig, ax = plt.subplots(figsize=(7, 6), layout="constrained")
    grid = np.eye(len(FEATURES))
    for pair in data["correlations"]["all"]:
        i, j = (FEATURES.index(pair[name]) for name in ("x", "y"))
        grid[i, j] = grid[j, i] = pair["spearman"] if pair["spearman"] is not None else np.nan
    plot_image = ax.imshow(grid, vmin=-1, vmax=1, cmap="coolwarm")
    for i, values in enumerate(grid):
        for j, value in enumerate(values):
            if i != j and np.isfinite(value):
                ax.text(j, i, f"{value:.2f}".replace(".", ","), ha="center", va="center",
                        color="white" if abs(value) > 0.60 else "black")
    ax.set(xticks=range(len(FEATURES)), xticklabels=short_names,
           yticks=range(len(FEATURES)), yticklabels=short_names, title="Missense kohortunda Spearman korelasyonu")
    ax.tick_params(axis="x", labelrotation=20)
    fig.colorbar(plot_image, ax=ax, shrink=0.75, label="Spearman ρ")
    fig.savefig(figure_dir / "chr22_combined_spearman.png", dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=PARQUET)
    parser.add_argument("--summary", type=Path, default=SUMMARY)
    parser.add_argument("--figures-dir", type=Path, default=FIGURES)
    args = parser.parse_args()
    with duckdb.connect() as db:
        prepare_cohort(db, args.input)
        data = summarize(db)
    data["input_parquet_sha256"] = sha(args.input)
    plot(data, args.figures_dir)
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(args.summary, data)
    print(f"Analyzed {sum(row['n'] for row in data['by_label']):,} missense candidates.")


if __name__ == "__main__":
    main()
