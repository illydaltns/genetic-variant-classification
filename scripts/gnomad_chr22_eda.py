"""Stream the pinned chr22 gnomAD exome sites VCF and summarize data quality."""
import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.data_processing.reference_validation import CHR22_LENGTH, FASTA, load_reference

VCF = ROOT / "data/raw/gnomad/gnomad.exomes.v4.1.1.sites.chr22.vcf.bgz"
OUTPUT = ROOT / "reports/manifests/gnomad_chr22_eda.json"
BASES = frozenset((b"A", b"C", b"G", b"T"))
INFO_FIELDS = ((b"AC", b"AC=", b";AC=", int), (b"AN", b"AN=", b";AN=", int), (b"AF", b"AF=", b";AF=", float))
AF_BINS = ("zero", "lt_0.0001", "lt_0.001", "lt_0.01", "ge_0.01")
QUALITY_COUNTS = ("expected", "valid", "zero", "missing", "invalid", "unusable", "wrong_cardinality_rows")


def allele_type(ref, alt):
    if not ref or not alt or (ref + alt).translate(None, b"ACGT"):
        return "symbolic_or_non_acgt"
    if ref == alt:
        return "identical_ref_alt"
    if len(ref) == len(alt):
        return "SNV" if len(ref) == 1 else "MNV"
    return "length_changing"


def parse_info(info, alt_count, quality):
    values = {}
    for name, initial_tag, later_tag, convert in INFO_FIELDS:
        count = 1 if name == b"AN" else alt_count
        quality[name]["expected"] += count
        raw = b"."
        start = 0 if info.startswith(initial_tag) else info.find(later_tag)
        if start >= 0:
            start += len(initial_tag) if info.startswith(initial_tag) else len(later_tag)
            end = info.find(b";", start)
            raw = info[start:] if end == -1 else info[start:end]
        parts = [b"."] * count if raw == b"." else raw.split(b",")
        if len(parts) != count:
            quality[name]["wrong_cardinality_rows"] += 1
            quality[name]["unusable"] += count
            values[name] = [None] * count
            continue
        parsed = []
        for part in parts:
            if part == b".":
                quality[name]["missing"] += 1
                parsed.append(None)
                continue
            try:
                value = convert(part)
            except ValueError:
                value = None
            if value is None or value < 0 or (name == b"AF" and not 0 <= value <= 1):
                quality[name]["invalid"] += 1
                parsed.append(None)
                continue
            quality[name]["valid"] += 1
            quality[name]["zero"] += value == 0
            parsed.append(value)
        values[name] = parsed
    return values[b"AC"], values[b"AN"][0], values[b"AF"]


def closing_position(keys, key_counts):
    key_counts["unique_allele_keys"] += len(keys)
    key_counts["keys_with_multiple_occurrences"] += sum(n > 1 for n in keys.values())
    key_counts["extra_key_occurrences"] += sum(n - 1 for n in keys.values())


def snv_reference_status(ref, base):
    if base not in BASES:
        return "ambiguous"
    return "match" if ref == base else "mismatch"


def af_bin(value):
    if value == 0:
        return AF_BINS[0]
    for upper, label in zip((0.0001, 0.001, 0.01), AF_BINS[1:]):
        if value < upper:
            return label
    return AF_BINS[-1]


def validate_header(header):
    for declaration in (
        f"##contig=<ID=chr22,length={CHR22_LENGTH},assembly=gnomAD_GRCh38>".encode(),
        b"##INFO=<ID=AC,Number=A,Type=Integer,",
        b"##INFO=<ID=AN,Number=1,Type=Integer,",
        b"##INFO=<ID=AF,Number=A,Type=Float,",
        b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ):
        if not any(line.startswith(declaration) for line in header):
            raise ValueError(f"Missing VCF declaration: {declaration.decode()}")


def summarize(lines, sequence, progress=0):
    header = []
    kinds, pass_kinds, bins, pass_bins = Counter(), Counter(), Counter(), Counter()
    filters, ref_counts, pass_ref_counts, af_counts, pass_af_counts = (Counter() for _ in range(5))
    rows, keys, key_counts, consistency = (Counter() for _ in range(4))
    pass_quality = {name: Counter() for name in (b"AC", b"AN", b"AF")}
    filtered_quality = {name: Counter() for name in pass_quality}
    first = previous = None
    for line in lines:
        if line.startswith(b"#"):
            header.append(line)
            continue
        if first is None:
            validate_header(header)
        chrom, raw_pos, _, ref, raw_alt, _, filter_value, info = line.rstrip(b"\r\n").split(b"\t", 7)
        pos = int(raw_pos)
        if chrom != b"chr22" or not 1 <= pos <= len(sequence) or (previous is not None and pos < previous):
            raise ValueError(f"Unexpected chr22 coordinate or sort order at {chrom!r}:{pos}")
        if pos != previous:
            closing_position(keys, key_counts)
            keys.clear()
        first = pos if first is None else first
        previous = pos
        alts = raw_alt.split(b",")
        count = len(alts)
        passing = filter_value == b"PASS"
        rows["vcf_rows"] += 1
        rows["multiallelic_rows"] += count > 1
        rows["alternate_alleles"] += count
        filters[filter_value.decode("ascii")] += 1
        coordinate_bin = (pos - 1) // 1_000_000
        bins[coordinate_bin] += 1
        if passing:
            pass_bins[coordinate_bin] += 1
        ac_values, an, af_values = parse_info(info, count, pass_quality if passing else filtered_quality)
        base = sequence[pos - 1:pos]
        for alt, ac, af in zip(alts, ac_values, af_values):
            keys[(ref, alt)] += 1
            kind = allele_type(ref, alt)
            kinds[kind] += 1
            if passing:
                pass_kinds[kind] += 1
            if kind == "SNV":
                status = snv_reference_status(ref, base)
                ref_counts[status] += 1
                if passing:
                    pass_ref_counts[status] += 1
            if af is not None:
                group = af_bin(af)
                af_counts[group] += 1
                if passing:
                    pass_af_counts[group] += 1
            if ac is not None and an is not None:
                consistency["ac_an_evaluable_alleles"] += 1
                consistency["ac_greater_than_an"] += ac > an
                consistency["an_zero_alleles"] += an == 0
                consistency["af_present_when_an_zero"] += an == 0 and af is not None
                if an > 0 and af is not None:
                    consistency["af_ratio_evaluable_alleles"] += 1
                    consistency["af_ratio_discrepant"] += not math.isclose(af, ac / an, rel_tol=5e-5, abs_tol=1e-12)
        if progress and rows["vcf_rows"] % progress == 0:
            print(f"{rows['vcf_rows']:,} VCF rows through chr22:{pos:,}.", file=sys.stderr, flush=True)
    if first is None:
        raise ValueError("The VCF contains no variant records.")
    closing_position(keys, key_counts)
    return {
        "release": "gnomAD v4.1.1 Exomes",
        "assembly": "GRCh38",
        "scope": "chr22, all rows including records with filters",
        "first_observed_position": first,
        "last_observed_position": previous,
        **rows,
        **key_counts,
        "filter_by_vcf_row": dict(sorted(filters.items())),
        "allele_types": dict(sorted(kinds.items())),
        "pass_allele_types": dict(sorted(pass_kinds.items())),
        "snv_reference_validation": dict(sorted(ref_counts.items())),
        "pass_snv_reference_validation": dict(sorted(pass_ref_counts.items())),
        "info_quality": {
            name.decode(): {key: counts[key] + filtered_quality[name][key] for key in QUALITY_COUNTS}
            for name, counts in pass_quality.items()
        },
        "pass_info_quality": {
            name.decode(): {key: counts[key] for key in QUALITY_COUNTS}
            for name, counts in pass_quality.items()
        },
        "ac_an_af_consistency": dict(consistency),
        "af_bins": {label: af_counts[label] for label in AF_BINS},
        "pass_af_bins": {label: pass_af_counts[label] for label in AF_BINS},
        "position_windows": [
            {"start": i * 1_000_000 + 1, "end": min((i + 1) * 1_000_000, len(sequence)),
             "vcf_rows": bins[i], "pass_rows": pass_bins[i]}
            for i in range((len(sequence) + 999_999) // 1_000_000)
        ],
    }


def write_result(path, result):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as stream:
            temporary = Path(stream.name)
            json.dump(result, stream, indent=2, allow_nan=False)
            stream.write("\n")
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def plot_summary(result, path):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    figure, (density, frequency) = plt.subplots(2, 1, figsize=(10, 7), layout="constrained")
    figure.suptitle("gnomAD v4.1.1 ekzomları · Kromozom 22", fontsize=15)
    windows = result["position_windows"]
    left = [(window["start"] - 1) / 1_000_000 for window in windows]
    widths = [(window["end"] - window["start"] + 1) / 1_000_000 for window in windows]
    for name, label, color in (("vcf_rows", "Tüm kayıtlar", "#4378a0"), ("pass_rows", "PASS", "#e9aa48")):
        density.bar(left, [window[name] for window in windows], width=widths, align="edge",
                    label=label, color=color)
    density.set(xlabel="GRCh38 konumu (Mb)", ylabel="VCF satırı", xlim=(0, CHR22_LENGTH / 1_000_000))
    density.legend(frameon=False)

    labels = ["0", "0 < AF < 10⁻⁴", "10⁻⁴ ≤ AF < 10⁻³", "10⁻³ ≤ AF < 10⁻²", "≥ 0,01", "Eksik"]
    heights = list(result["af_bins"].values()) + [result["info_quality"]["AF"]["missing"]]
    frequency.bar(labels, heights, color=["#4378a0"] * 5 + ["#777777"])
    frequency.set(xlabel="Alel frekansı (AF)", ylabel="Alternatif alel sayısı")
    frequency.set_yscale("symlog", linthresh=1)
    frequency.bar_label(frequency.containers[0], labels=[f"{n:,}".replace(",", ".") for n in heights],
                        padding=3, fontsize=9)
    frequency.margins(y=0.16)
    for axes in (density, frequency):
        axes.spines[["top", "right"]].set_visible(False)
        axes.grid(axis="y", alpha=0.22)
        axes.set_axisbelow(True)
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=150)
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", type=Path, default=VCF)
    parser.add_argument("--reference", type=Path, default=FASTA)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--figure", type=Path, help="Optional PNG summary figure.")
    args = parser.parse_args()
    with gzip.open(args.vcf, "rb") as lines:
        result = summarize(lines, load_reference(args.reference), progress=250_000)
    if args.figure:
        plot_summary(result, args.figure)
    write_result(args.output, result)
    print(f"{result['vcf_rows']:,} VCF rows. Summary written to {args.output}.")


if __name__ == "__main__":
    main()
