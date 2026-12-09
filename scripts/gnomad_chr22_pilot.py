"""Audit the first fixed-width window with records in gnomAD v4.1.1 Exomes chr22."""
import argparse
from collections import Counter
import json
import math
from urllib.request import Request, urlopen
import zlib


URL = (
    "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1.1/"
    "vcf/exomes/gnomad.exomes.v4.1.1.sites.chr22.vcf.bgz"
)
BASES = set("ACGT")


def remote_lines(byte_limit):
    request = Request(URL, headers={"Range": f"bytes=0-{byte_limit - 1}"})
    with urlopen(request, timeout=30) as response:
        if response.status != 206 or not response.headers.get("Content-Range", "").startswith("bytes 0-"):
            raise RuntimeError("The source did not return the requested byte range.")
        payload = response.read(byte_limit)
    tail = b""
    while payload:
        decoder = zlib.decompressobj(wbits=31)
        block = decoder.decompress(payload)
        if not decoder.eof:
            break
        lines = (tail + block).split(b"\n")
        tail = lines.pop()
        yield from (line.decode("utf-8") for line in lines)
        payload = decoder.unused_data


def audit(lines, width):
    start = previous = last_in_window = None
    counts, filters, kinds, keys = Counter(), Counter(), Counter(), Counter()
    fields = {name: Counter() for name in ("AC", "AN", "AF")}
    for line in lines:
        if line.startswith("#"):
            continue
        chrom, pos, _, ref, alts, _, filter_value, info = line.split("\t", 7)
        pos = int(pos)
        if chrom != "chr22" or (previous is not None and pos < previous):
            raise ValueError("The input is not sorted chr22 data.")
        previous = pos
        if start is None:
            start = pos
        if pos >= start + width:
            break
        last_in_window = pos
        alternatives = alts.split(",")
        counts["vcf_rows"] += 1
        counts["multiallelic_rows"] += len(alternatives) > 1
        filters[filter_value] += 1
        tags = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
        for name, metrics in fields.items():
            value = tags.get(name, ".")
            n = 1 if name == "AN" else len(alternatives)
            parts = ["."] * n if value == "." else value.split(",")
            if len(parts) != n:
                metrics["wrong_cardinality_rows"] += 1
                metrics["unusable"] += n
                continue
            for part in parts:
                if part == ".":
                    metrics["missing"] += 1
                    continue
                try:
                    number = float(part) if name == "AF" else int(part)
                    valid = math.isfinite(number) and number >= 0 and (name != "AF" or number <= 1)
                except ValueError:
                    valid = False
                if not valid:
                    metrics["invalid"] += 1
                else:
                    metrics["valid"] += 1
                    metrics["zero"] += number == 0
        for alt in alternatives:
            keys[(chrom, pos, ref, alt)] += 1
            kind = "SNV" if ref in BASES and alt in BASES and ref != alt else "other"
            kinds[kind] += 1
    else:
        raise RuntimeError("Byte range ended before the complete window. Increase --max-mib.")

    return {
        "source": URL,
        "assembly": "GRCh38",
        "window_1_based_inclusive": f"chr22:{start}-{start + width - 1}",
        "last_observed_position_in_window": last_in_window,
        "vcf_rows": counts["vcf_rows"],
        "multiallelic_rows": counts["multiallelic_rows"],
        "alternate_alleles": sum(keys.values()),
        "unique_allele_keys": len(keys),
        "keys_with_multiple_occurrences": sum(n > 1 for n in keys.values()),
        "extra_key_occurrences": sum(n - 1 for n in keys.values()),
        "filter_by_vcf_row": filters,
        "allele_type_counts": kinds,
        "info_quality": {
            name: {key: metrics[key] for key in ("valid", "zero", "missing", "invalid", "unusable", "wrong_cardinality_rows")}
            for name, metrics in fields.items()
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width", type=int, default=100_000, help="Window size in bases.")
    parser.add_argument("--max-mib", type=int, default=8, help="Maximum compressed data to request.")
    args = parser.parse_args()
    if args.width < 1 or not 1 <= args.max_mib <= 32:
        parser.error("width must be positive and max-mib must be between 1 and 32.")
    print(json.dumps(audit(remote_lines(args.max_mib * 1024 * 1024), args.width), indent=2))


if __name__ == "__main__":
    main()
