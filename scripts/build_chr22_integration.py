"""Join the pinned ClinVar, dbNSFP and gnomAD chr22 sources for exploratory analysis."""
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
import gzip
from itertools import chain
import math
import re
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.gnomad_chr22_eda import VCF, parse_info, validate_header
from scripts.verify_data import entries, verify
from src.data_processing.clinvar_io import load_raw
from src.data_processing.clinvar_preprocessing import prepare
from src.data_processing.dbnsfp_io import DATA
from src.data_processing.dbnsfp_transcripts import CORE, MISSING, aligned_transcripts, consequence, ids
from src.data_processing.reference_validation import load_reference, reference_status
from src.utils.resource_monitor import atomic_json

PARQUET = ROOT / "data/processed/chr22_integration.parquet"
SUMMARY = ROOT / "reports/manifests/chr22_integration.json"
CONSERVATION = {
    "GERP++_RS": "gerp_rs",
    "phyloP100way_vertebrate": "phylop100",
    "phastCons100way_vertebrate": "phastcons100",
    "SiPhy_29way_logOdds": "siphy_logodds",
}
DBNSFP_COLUMNS = [*CORE, *CONSERVATION]


def key(position, ref, alt):
    return position, ref.encode("ascii"), alt.encode("ascii")


def clinvar_candidates(sequence):
    with duckdb.connect() as db:
        load_raw(db, verify_gzip=False, chromosome="22")
        prepare(db)
        records = db.execute("""SELECT chrom,pos,ref,alt,variant_key,label,stars,
                                    VariationID,AlleleID,GeneSymbol
                             FROM candidates ORDER BY pos,ref,alt""").fetchall()
    if not records:
        raise ValueError("ClinVar has no eligible chr22 candidates.")
    candidates = {}
    for chrom, pos, ref, alt, variant_key, label, stars, variation_id, allele_id, genes in records:
        status, _ = reference_status(sequence, chrom, pos, ref, alt)
        candidates[key(pos, ref, alt)] = {
            "variant_key": variant_key, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
            "label": label, "review_stars": stars, "clinvar_variation_id": variation_id,
            "clinvar_allele_id": allele_id, "clinvar_genes": ids(genes), "clinvar_ref_match": status == "Eşleşti",
        }
    if len(candidates) != len(records):
        raise ValueError("Duplicate ClinVar candidate keys.")
    return candidates


@dataclass(frozen=True)
class Transcript:
    transcript: str
    protein: str
    aa_position: int
    aa_ref: str
    aa_alt: str
    canonical: bool
    appris: str
    tsl: str

    def rank(self):
        principal = re.fullmatch(r"principal([1-5])?", self.appris)
        support = re.match(r"^([1-5])(?:\s|$)", self.tsl)
        return (
            not self.canonical, int(principal[1] or 1) if principal else 6,
            int(support[1]) if support else 6, self.transcript, self.protein, self.aa_position,
            self.appris, self.tsl,
        )


TRANSCRIPT_COLUMNS = {
    "transcript": pa.string(), "protein": pa.string(), "aa_position": pa.int32(), "aa_ref": pa.string(),
    "aa_alt": pa.string(), "canonical": pa.bool_(), "appris": pa.string(), "tsl": pa.string(),
}
SCHEMA = pa.schema([
    ("variant_key", pa.string()), ("chrom", pa.string()), ("pos", pa.int64()), ("ref", pa.string()),
    ("alt", pa.string()), ("label", pa.int8()), ("review_stars", pa.int8()),
    ("clinvar_variation_id", pa.string()), ("clinvar_allele_id", pa.string()),
    ("clinvar_genes", pa.list_(pa.string())), ("clinvar_ref_match", pa.bool_()),
    ("dbnsfp_source_rows", pa.int32()), ("dbnsfp_genes", pa.list_(pa.string())),
    ("missense_transcripts", pa.int32()), ("transcripts_with_conflicting_protein_evidence", pa.int32()),
    ("conservation_conflicts", pa.list_(pa.string())),
    *TRANSCRIPT_COLUMNS.items(), *((name, pa.float64()) for name in CONSERVATION.values()),
    ("missense_cohort", pa.bool_()), ("gnomad_status", pa.string()), ("gnomad_filter", pa.string()),
    ("gnomad_ac", pa.int64()), ("gnomad_an", pa.int64()), ("gnomad_af", pa.float64()),
    ("gnomad_pass_af", pa.float64()),
])


@dataclass
class DbnsfpEvidence:
    source_rows: int = 0
    genes: set = field(default_factory=set)
    transcripts: dict = field(default_factory=lambda: defaultdict(set))
    conservation: dict = field(default_factory=lambda: defaultdict(set))

    def add(self, record):
        self.source_rows += 1
        self.genes.update(ids(record["genename"]))
        for source, column in CONSERVATION.items():
            value = record[source]
            if value not in MISSING:
                number = float(value)
                if not math.isfinite(number):
                    raise ValueError(f"Non-finite dbNSFP value in {source}.")
                self.conservation[column].add(number)
        aligned_rows, _ = aligned_transcripts(record)
        for transcript, values in aligned_rows:
            protein, pos, vep, snpeff, annovar, _, canonical, appris, tsl, _ = values
            ref, alt = record["aaref"], record["aaalt"]
            if consequence(ref, alt, pos, protein, transcript, (vep, snpeff, annovar)) == "Missense":
                self.transcripts[transcript].add(Transcript(
                    transcript, protein, int(pos), ref, alt, canonical.upper() == "YES",
                    appris.strip().lower(), tsl.strip(),
                ))

    def integration_fields(self):
        eligible = []
        conflicts = 0
        for versions in self.transcripts.values():
            consequences = {(tx.protein, tx.aa_position, tx.aa_ref, tx.aa_alt) for tx in versions}
            if len(consequences) > 1:
                conflicts += 1
            else:
                eligible.extend(versions)
        selected = min(eligible, key=Transcript.rank, default=None)
        return {
            "dbnsfp_source_rows": self.source_rows, "dbnsfp_genes": sorted(self.genes),
            "missense_transcripts": len(self.transcripts),
            "transcripts_with_conflicting_protein_evidence": conflicts,
            "conservation_conflicts": sorted(column for column, values in self.conservation.items() if len(values) > 1),
            **{column: next(iter(values)) for column, values in self.conservation.items() if len(values) == 1},
            **(asdict(selected) if selected else {}),
        }


def dbnsfp_evidence(path, included):
    matched = defaultdict(DbnsfpEvidence)
    with gzip.open(path, "rb") as stream:
        header = stream.readline().rstrip(b"\r\n").decode().split("\t")
        if len(header) != len(set(header)) or header[:4] != CORE[:4] or not set(DBNSFP_COLUMNS) <= set(header):
            raise ValueError("Unexpected dbNSFP v4.1a schema.")
        indexes = [header.index(name) for name in DBNSFP_COLUMNS]
        for line in stream:
            chrom, pos, ref, alt, _ = line.split(b"\t", 4)
            if chrom != b"22" or not pos.isdigit():
                continue
            lookup = (int(pos), ref, alt)
            if lookup in included:
                values = line.rstrip(b"\r\n").split(b"\t")
                record = {name: values[index].decode() for name, index in zip(DBNSFP_COLUMNS, indexes)}
                matched[lookup].add(record)
    return matched


def gnomad_evidence(path, included, progress=0):
    matched = {}
    quality = {name: Counter() for name in (b"AC", b"AN", b"AF")}
    with gzip.open(path, "rb") as stream:
        header = []
        for line in stream:
            if line.startswith(b"#"):
                header.append(line)
                continue
            validate_header(header)
            break
        else:
            raise ValueError("Empty gnomAD chr22 VCF.")
        for row_number, line in enumerate(chain((line,), stream), start=1):
            if progress and row_number % progress == 0:
                print(f"gnomAD rows scanned: {row_number:,}.", flush=True)
            chrom, pos, _, ref, alternates, tail = line.split(b"\t", 5)
            if chrom != b"chr22":
                raise ValueError("Unexpected contig in gnomAD chr22 VCF.")
            alts = alternates.split(b",")
            coord = int(pos)
            keys = [(coord, ref, alt) for alt in alts]
            if not any(lookup in included for lookup in keys):
                continue
            _, filter_value, info = tail.rstrip(b"\r\n").split(b"\t", 2)
            ac_values, an, af_values = parse_info(info, len(alts), quality)
            for lookup, ac, af in zip(keys, ac_values, af_values):
                if lookup not in included:
                    continue
                if lookup in matched:
                    raise ValueError(f"Duplicate matched gnomAD key {lookup!r}.")
                passed = filter_value == b"PASS"
                usable_af = passed and af is not None and an is not None and an > 0
                status = "pass_af" if usable_af else "pass_no_af" if passed else "filtered"
                matched[lookup] = {
                    "gnomad_status": status, "gnomad_filter": filter_value.decode("ascii"),
                    "gnomad_ac": ac, "gnomad_an": an, "gnomad_af": af,
                    "gnomad_pass_af": af if usable_af else None,
                }
    return matched


def join(candidates, dbnsfp, gnomad):
    rows = []
    empty_dbnsfp = DbnsfpEvidence().integration_fields()
    for lookup, clinvar in candidates.items():
        annotations = dbnsfp[lookup].integration_fields() if lookup in dbnsfp else empty_dbnsfp
        cohort = clinvar["clinvar_ref_match"] and annotations.get("transcript") is not None
        default_status = "not_observed" if clinvar["clinvar_ref_match"] else "not_checked"
        rows.append({
            **clinvar, **annotations, "missense_cohort": cohort, "gnomad_status": default_status,
            **gnomad.get(lookup, {}),
        })
    return pa.Table.from_pylist(rows, schema=SCHEMA)


def summarize(table):
    with duckdb.connect() as db:
        db.register("integrated", table)
        counts = db.sql("""SELECT label, count(*) clinvar_candidates,
            count(*) FILTER (WHERE clinvar_ref_match) reference_match,
            count(*) FILTER (WHERE clinvar_ref_match AND dbnsfp_source_rows > 0) dbnsfp_key_match,
            count(*) FILTER (WHERE missense_cohort) missense_cohort,
            count(*) FILTER (WHERE missense_cohort AND review_stars >= 1) missense_min_one_star,
            count(*) FILTER (WHERE missense_cohort AND review_stars >= 2) missense_min_two_stars,
            count(*) FILTER (WHERE missense_cohort AND missense_transcripts > 1) missense_multiple_transcripts,
            count(*) FILTER (WHERE missense_cohort AND canonical) missense_selected_canonical,
            count(*) FILTER (WHERE transcripts_with_conflicting_protein_evidence > 0) transcript_conflict_keys,
            count(*) FILTER (WHERE len(conservation_conflicts) > 0) conservation_conflict_keys,
            count(*) FILTER (WHERE clinvar_ref_match AND gnomad_status <> 'not_observed') gnomad_key_match,
            count(*) FILTER (WHERE missense_cohort AND gnomad_status = 'not_observed') cohort_gnomad_not_observed,
            count(*) FILTER (WHERE missense_cohort AND gnomad_status = 'filtered') cohort_gnomad_filtered,
            count(*) FILTER (WHERE missense_cohort AND gnomad_status = 'pass_no_af') cohort_gnomad_pass_no_af,
            count(*) FILTER (WHERE missense_cohort AND gnomad_status = 'pass_af') cohort_gnomad_pass_af,
            count(*) FILTER (WHERE missense_cohort AND gerp_rs IS NULL) cohort_gerp_missing,
            count(*) FILTER (WHERE missense_cohort AND phylop100 IS NULL) cohort_phylop_missing,
            count(*) FILTER (WHERE missense_cohort AND phastcons100 IS NULL) cohort_phastcons_missing,
            count(*) FILTER (WHERE missense_cohort AND siphy_logodds IS NULL) cohort_siphy_missing
            FROM integrated GROUP BY label ORDER BY label""").to_arrow_table().to_pylist()
        unique_keys = db.execute("SELECT count(DISTINCT variant_key) FROM integrated").fetchone()[0]
        if unique_keys != len(table):
            raise ValueError("Integration does not contain exactly one row per variant key.")
    return {"scope": "human GRCh38 chr22", "policy": "chr22 integration v1", "by_label": counts}


def main():
    for source in ("dbnsfp", "gnomad", "reference"):
        for _, entry in entries(source):
            verify(ROOT / entry["path"], entry)
    candidates = clinvar_candidates(load_reference())
    print(f"ClinVar anchors: {len(candidates):,}.", flush=True)
    included = {lookup for lookup, record in candidates.items() if record["clinvar_ref_match"]}
    annotations = dbnsfp_evidence(DATA, included)
    print(f"dbNSFP keys: {len(annotations):,}.", flush=True)
    population = gnomad_evidence(VCF, included, progress=1_000_000)
    print(f"gnomAD keys: {len(population):,}.", flush=True)
    table = join(candidates, annotations, population)
    result = summarize(table)
    PARQUET.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=PARQUET.parent, suffix=".tmp", delete=False) as stream:
        temporary = Path(stream.name)
    try:
        pq.write_table(table, temporary, compression="zstd")
        if pq.ParquetFile(temporary).metadata.num_rows != len(table):
            raise ValueError("Integrated Parquet row count mismatch.")
        temporary.replace(PARQUET)
    finally:
        temporary.unlink(missing_ok=True)
    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(SUMMARY, result)


if __name__ == "__main__":
    main()
