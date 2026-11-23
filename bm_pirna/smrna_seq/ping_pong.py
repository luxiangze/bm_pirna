"""Compute opposite-strand 5-prime overlap signatures on TE references."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import asdict, dataclass
from datetime import datetime
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import tempfile
from typing import Iterable
from zoneinfo import ZoneInfo

from bm_pirna.config import INTERIM_DATA_DIR, PROCESSED_DATA_DIR, PROJ_ROOT

TIME_ZONE = ZoneInfo("Asia/Shanghai")
MIN_LENGTH = 23
MAX_LENGTH = 35
MAX_OVERLAP = 20
MISMATCHES = 1
RANDOM_SEED = 20260917
VALID_SEQUENCE = re.compile(r"^[ACGT]+$")
VALID_CIGAR = re.compile(r"^(\d+)M$")
REQUIRED_SAMPLE_COLUMNS = (
    "sample",
    "species",
    "group",
    "replicate",
    "batch",
    "fastq",
    "reference",
    "bowtie_index",
)


@dataclass(frozen=True)
class SampleSpec:
    """Describe one biological replicate and its declared inputs."""

    sample: str
    species: str
    group: str
    replicate: int
    batch: str
    fastq: Path
    reference: Path
    bowtie_index: Path


@dataclass(frozen=True)
class Alignment:
    """Represent one deduplicated best-stratum alignment."""

    sequence_id: str
    reference_id: str
    strand: str
    five_prime: int
    cigar: str
    mismatches: int


@dataclass
class CollapseStats:
    """Store FASTQ validation and sequence-collapsing counts."""

    input_reads: int = 0
    retained_reads: int = 0
    dropped_length_reads: int = 0
    invalid_sequence_reads: int = 0
    unique_sequences: int = 0


def project_path(value: str) -> Path:
    """Resolve a project-relative path and reject paths outside the project."""
    raw = Path(value)
    path = Path(os.path.abspath(raw if raw.is_absolute() else PROJ_ROOT / raw))
    try:
        path.relative_to(PROJ_ROOT.absolute())
    except ValueError as exc:
        raise ValueError(f"Path must be inside the project: {value}") from exc
    return path


def display_path(path: Path) -> str:
    """Return a stable project-relative path when possible."""
    try:
        return str(path.absolute().relative_to(PROJ_ROOT.absolute()))
    except ValueError:
        return str(path.resolve())


def sha256_file(path: Path) -> str:
    """Calculate a file SHA-256 digest without loading the file into memory."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_json(path: Path, payload: dict[str, object]) -> None:
    """Write JSON atomically in the destination directory."""
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
    temporary.replace(path)


def command_version(command: list[str]) -> str:
    """Return the first non-empty version line for an executable."""
    completed = subprocess.run(command, check=True, capture_output=True, text=True)
    text = completed.stdout or completed.stderr
    return next((line.strip() for line in text.splitlines() if line.strip()), "unknown")


def read_sample_manifest(path: Path) -> list[SampleSpec]:
    """Read and strictly validate the explicit sample manifest."""
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("Sample manifest has no header")
        missing = set(REQUIRED_SAMPLE_COLUMNS) - set(reader.fieldnames)
        if missing:
            raise ValueError(f"Sample manifest is missing columns: {sorted(missing)}")
        rows = list(reader)
    if not rows:
        raise ValueError("Sample manifest has no samples")

    samples: list[SampleSpec] = []
    for row_number, row in enumerate(rows, start=2):
        if any(not row[column].strip() for column in REQUIRED_SAMPLE_COLUMNS):
            raise ValueError(f"Empty required field at sample manifest line {row_number}")
        try:
            replicate = int(row["replicate"])
        except ValueError as exc:
            raise ValueError(f"Invalid replicate at line {row_number}") from exc
        sample = SampleSpec(
            sample=row["sample"].strip(),
            species=row["species"].strip(),
            group=row["group"].strip(),
            replicate=replicate,
            batch=row["batch"].strip(),
            fastq=project_path(row["fastq"].strip()),
            reference=project_path(row["reference"].strip()),
            bowtie_index=project_path(row["bowtie_index"].strip()),
        )
        if not sample.fastq.is_file():
            raise FileNotFoundError(f"FASTQ does not exist: {sample.fastq}")
        if not sample.reference.is_file():
            raise FileNotFoundError(f"Reference does not exist: {sample.reference}")
        samples.append(sample)

    names = [sample.sample for sample in samples]
    if len(names) != len(set(names)):
        raise ValueError("Sample names must be unique")
    for species in {sample.species for sample in samples}:
        subset = [sample for sample in samples if sample.species == species]
        if len({sample.batch for sample in subset}) != 1:
            raise ValueError(f"Species {species} must use exactly one batch")
        if len({sample.reference for sample in subset}) != 1:
            raise ValueError(f"Species {species} must use exactly one reference")
        if len({sample.bowtie_index for sample in subset}) != 1:
            raise ValueError(f"Species {species} must use exactly one Bowtie index")
    return samples


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """Read FASTA records while enforcing unique first-token identifiers."""
    records: list[tuple[str, str]] = []
    identifier: str | None = None
    sequence_parts: list[str] = []
    with path.open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if identifier is not None:
                    records.append((identifier, "".join(sequence_parts).upper()))
                identifier = line[1:].split()[0]
                if not identifier:
                    raise ValueError(f"Empty FASTA identifier at {path}:{line_number}")
                sequence_parts = []
            elif identifier is None:
                raise ValueError(f"Sequence before FASTA header at {path}:{line_number}")
            else:
                sequence_parts.append(line)
    if identifier is not None:
        records.append((identifier, "".join(sequence_parts).upper()))
    if not records:
        raise ValueError(f"Reference FASTA has no records: {path}")
    identifiers = [identifier for identifier, _ in records]
    if len(identifiers) != len(set(identifiers)):
        raise ValueError(f"Reference FASTA identifiers are not unique: {path}")
    if any(not sequence for _, sequence in records):
        raise ValueError(f"Reference FASTA contains an empty sequence: {path}")
    return records


def read_source_fasta(path: Path) -> tuple[list[tuple[str, str]], dict[str, str], bool]:
    """Read a source FASTA and assign deterministic unique identifiers."""
    raw_records: list[tuple[str, str]] = []
    identifier: str | None = None
    sequence_parts: list[str] = []
    with path.open() as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if identifier is not None:
                    raw_records.append((identifier, "".join(sequence_parts).upper()))
                identifier = line[1:].split()[0]
                if not identifier:
                    raise ValueError(f"Empty FASTA identifier at {path}:{line_number}")
                sequence_parts = []
            elif identifier is None:
                raise ValueError(f"Sequence before FASTA header at {path}:{line_number}")
            else:
                sequence_parts.append(line)
    if identifier is not None:
        raw_records.append((identifier, "".join(sequence_parts).upper()))
    if not raw_records or any(not sequence for _, sequence in raw_records):
        raise ValueError(f"Reference FASTA has no records or contains an empty sequence: {path}")

    identifier_counts: Counter[str] = Counter()
    records: list[tuple[str, str]] = []
    original_ids: dict[str, str] = {}
    for original_id, sequence in raw_records:
        identifier_counts[original_id] += 1
        occurrence = identifier_counts[original_id]
        normalized_id = (
            original_id if occurrence == 1 else f"{original_id}__duplicate_{occurrence}"
        )
        records.append((normalized_id, sequence))
        original_ids[normalized_id] = original_id
    return records, original_ids, len(identifier_counts) != len(raw_records)


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    """Write normalized single-line FASTA records."""
    with path.open("w") as handle:
        for identifier, sequence in records:
            handle.write(f">{identifier}\n{sequence}\n")


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of an uppercase DNA sequence."""
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def audit_reference(
    species: str,
    reference: Path,
    records: list[tuple[str, str]],
    original_ids: dict[str, str],
) -> tuple[list[dict[str, object]], dict[str, str]]:
    """Audit exact and reverse-complement reference duplication."""
    by_sequence: dict[str, list[str]] = defaultdict(list)
    for identifier, sequence in records:
        by_sequence[sequence].append(identifier)

    representative = {identifier: min(by_sequence[sequence]) for identifier, sequence in records}
    rows: list[dict[str, object]] = []
    for identifier, sequence in records:
        exact_ids = sorted(by_sequence[sequence])
        reverse_ids = sorted(by_sequence.get(reverse_complement(sequence), []))
        reverse_ids = [item for item in reverse_ids if item not in exact_ids]
        if len(exact_ids) > 1:
            duplicate_type = "exact"
        elif reverse_ids:
            duplicate_type = "reverse_complement"
        else:
            duplicate_type = "unique"
        rows.append(
            {
                "species": species,
                "reference_path": display_path(reference),
                "original_id": original_ids[identifier],
                "reference_id": identifier,
                "length": len(sequence),
                "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
                "duplicate_type": duplicate_type,
                "representative_id": representative[identifier],
                "exact_group_size": len(exact_ids),
                "reverse_complement_ids": ";".join(reverse_ids),
            }
        )
    return rows, representative


def inspect_index(index_prefix: Path) -> list[tuple[str, str]]:
    """Recover indexed sequences with bowtie-inspect."""
    completed = subprocess.run(
        ["bowtie-inspect", str(index_prefix)], check=True, capture_output=True, text=True
    )
    with tempfile.NamedTemporaryFile(mode="w+", suffix=".fa") as handle:
        handle.write(completed.stdout)
        handle.flush()
        return read_fasta(Path(handle.name))


def ensure_matching_index(
    reference: Path,
    records: list[tuple[str, str]],
    requested_prefix: Path,
    run_interim: Path,
    threads: int,
    force_rebuild: bool = False,
) -> tuple[Path, bool]:
    """Use a verified index or build an isolated replacement index."""
    del threads
    if not force_rebuild:
        try:
            indexed_records = inspect_index(requested_prefix)
            if indexed_records == records:
                return requested_prefix, False
        except (FileNotFoundError, subprocess.CalledProcessError, ValueError):
            pass

    index_dir = run_interim / "reference_index"
    index_dir.mkdir()
    prefix = index_dir / "te_reference"
    normalized_reference = index_dir / "normalized_te_reference.fasta"
    write_fasta(normalized_reference, records)
    log_path = index_dir / "bowtie_build.log"
    with log_path.open("w") as log_handle:
        subprocess.run(
            ["bowtie-build", "-f", str(normalized_reference), str(prefix)],
            check=True,
            stdout=log_handle,
            stderr=subprocess.STDOUT,
        )
    if inspect_index(prefix) != records:
        raise RuntimeError(f"Newly built Bowtie index does not match {reference}")
    return prefix, True


def open_fastq(path: Path):
    """Open gzip-compressed or plain FASTQ text."""
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def collapse_fastq(
    fastq: Path, fasta_output: Path, abundance_output: Path, sample_name: str
) -> tuple[dict[str, int], CollapseStats]:
    """Validate FASTQ and collapse identical retained sequences."""
    sequence_counts: Counter[str] = Counter()
    stats = CollapseStats()
    with open_fastq(fastq) as handle:
        record_number = 0
        while True:
            header = handle.readline()
            if not header:
                break
            sequence_line = handle.readline()
            plus = handle.readline()
            quality_line = handle.readline()
            record_number += 1
            if not sequence_line or not plus or not quality_line:
                raise ValueError(f"Truncated FASTQ record {record_number}: {fastq}")
            sequence = sequence_line.strip().upper()
            quality = quality_line.rstrip("\r\n")
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Malformed FASTQ record {record_number}: {fastq}")
            if len(sequence) != len(quality):
                raise ValueError(
                    f"Sequence/quality length mismatch at record {record_number}: {fastq}"
                )
            stats.input_reads += 1
            if not MIN_LENGTH <= len(sequence) <= MAX_LENGTH:
                stats.dropped_length_reads += 1
            elif not VALID_SEQUENCE.fullmatch(sequence):
                stats.invalid_sequence_reads += 1
            else:
                sequence_counts[sequence] += 1
                stats.retained_reads += 1
    if not sequence_counts:
        raise ValueError(f"No valid {MIN_LENGTH}-{MAX_LENGTH} nt reads remain: {fastq}")

    abundance_by_id: dict[str, int] = {}
    ordered = sorted(sequence_counts.items(), key=lambda item: (-item[1], item[0]))
    with fasta_output.open("w") as fasta_handle, abundance_output.open("w", newline="") as table:
        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
        writer.writerow(("sequence_id", "sequence", "read_count"))
        for index, (sequence, count) in enumerate(ordered, start=1):
            sequence_id = f"{sample_name}__seq{index:08d}"
            fasta_handle.write(f">{sequence_id}\n{sequence}\n")
            writer.writerow((sequence_id, sequence, count))
            abundance_by_id[sequence_id] = count
    stats.unique_sequences = len(abundance_by_id)
    return abundance_by_id, stats


def parse_sam(path: Path, abundance_by_id: dict[str, int]) -> list[Alignment]:
    """Parse all mapped best-stratum alignments and remove exact SAM duplicates."""
    alignments: set[Alignment] = set()
    with path.open() as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                raise ValueError(f"Malformed SAM line {line_number}: {path}")
            flag = int(fields[1])
            if flag & 0x4:
                continue
            sequence_id = fields[0]
            if sequence_id not in abundance_by_id:
                raise ValueError(f"Unknown sequence identifier in SAM: {sequence_id}")
            reference_id = fields[2]
            position = int(fields[3])
            cigar = fields[5]
            cigar_match = VALID_CIGAR.fullmatch(cigar)
            if cigar_match is None:
                raise ValueError(
                    f"Unsupported CIGAR {cigar!r}; this analysis accepts only ungapped M alignments"
                )
            reference_span = int(cigar_match.group(1))
            strand = "-" if flag & 0x10 else "+"
            five_prime = position + reference_span - 1 if strand == "-" else position
            tags = {item.split(":", 2)[0]: item.split(":", 2)[2] for item in fields[11:]}
            mismatch_text = tags.get("NM")
            if mismatch_text is None:
                raise ValueError(f"SAM line {line_number} has no NM mismatch tag")
            alignments.add(
                Alignment(
                    sequence_id=sequence_id,
                    reference_id=reference_id,
                    strand=strand,
                    five_prime=five_prime,
                    cigar=cigar,
                    mismatches=int(mismatch_text),
                )
            )
    return sorted(
        alignments,
        key=lambda item: (
            item.reference_id,
            item.five_prime,
            item.strand,
            item.sequence_id,
            item.mismatches,
        ),
    )


def run_alignment(
    collapsed_fasta: Path,
    abundance_by_id: dict[str, int],
    index_prefix: Path,
    sample_dir: Path,
    sample_name: str,
    threads: int,
) -> tuple[list[Alignment], list[str]]:
    """Run Bowtie 1, parse SAM, and produce a coordinate-sorted indexed BAM."""
    log_path = sample_dir / "bowtie.log"
    bam_path = sample_dir / f"{sample_name}.te.sorted.bam"
    command = [
        "bowtie",
        "-f",
        "-v",
        str(MISMATCHES),
        "-a",
        "--best",
        "--strata",
        "-S",
        "--seed",
        str(RANDOM_SEED),
        "-p",
        str(threads),
        str(index_prefix),
        str(collapsed_fasta),
    ]
    with tempfile.TemporaryDirectory(dir=sample_dir) as temporary_dir:
        sam_path = Path(temporary_dir) / f"{sample_name}.sam"
        with sam_path.open("w") as sam_handle, log_path.open("w") as log_handle:
            subprocess.run(command, check=True, stdout=sam_handle, stderr=log_handle)
        alignments = parse_sam(sam_path, abundance_by_id)
        subprocess.run(
            ["samtools", "sort", "-@", str(threads), "-o", str(bam_path), str(sam_path)],
            check=True,
        )
    subprocess.run(["samtools", "index", "-@", str(threads), str(bam_path)], check=True)
    return alignments, command


def alignment_counts(alignments: Iterable[Alignment]) -> Counter[str]:
    """Count deduplicated best alignments per collapsed sequence."""
    return Counter(alignment.sequence_id for alignment in alignments)


def collapse_reference_alignments(
    alignments: Iterable[Alignment], representatives: dict[str, str]
) -> list[Alignment]:
    """Collapse exact duplicate reference entries and duplicate mapped loci."""
    collapsed = {
        Alignment(
            sequence_id=item.sequence_id,
            reference_id=representatives[item.reference_id],
            strand=item.strand,
            five_prime=item.five_prime,
            cigar=item.cigar,
            mismatches=item.mismatches,
        )
        for item in alignments
    }
    return sorted(
        collapsed,
        key=lambda item: (
            item.reference_id,
            item.five_prime,
            item.strand,
            item.sequence_id,
            item.mismatches,
        ),
    )


def _endpoint_index(
    alignments: Iterable[Alignment], weights: dict[str, float] | None = None
) -> tuple[
    dict[tuple[str, int], set[str]],
    dict[tuple[str, int], set[str]],
    dict[tuple[str, int], dict[str, float]],
    dict[tuple[str, int], dict[str, float]],
]:
    plus_ids: dict[tuple[str, int], set[str]] = defaultdict(set)
    minus_ids: dict[tuple[str, int], set[str]] = defaultdict(set)
    plus_weights: dict[tuple[str, int], dict[str, float]] = defaultdict(dict)
    minus_weights: dict[tuple[str, int], dict[str, float]] = defaultdict(dict)
    for alignment in alignments:
        key = (alignment.reference_id, alignment.five_prime)
        ids = minus_ids if alignment.strand == "-" else plus_ids
        values = minus_weights if alignment.strand == "-" else plus_weights
        ids[key].add(alignment.sequence_id)
        if weights is not None:
            values[key][alignment.sequence_id] = weights[alignment.sequence_id]
    return plus_ids, minus_ids, plus_weights, minus_weights


def count_site_pairs(alignments: Iterable[Alignment]) -> dict[int, float]:
    """Count distinct valid opposite-strand 5-prime site pairs."""
    plus_ids, minus_ids, _, _ = _endpoint_index(alignments)
    counts = {overlap: 0.0 for overlap in range(1, MAX_OVERLAP + 1)}
    for (reference_id, plus_position), plus_sequences in plus_ids.items():
        for overlap in counts:
            minus_sequences = minus_ids.get((reference_id, plus_position + overlap - 1))
            if minus_sequences and len(plus_sequences | minus_sequences) >= 2:
                counts[overlap] += 1.0
    return counts


def count_weighted_pairs(
    alignments: Iterable[Alignment], abundance_by_id: dict[str, int]
) -> dict[int, float]:
    """Count abundance-weighted sequence pairs with fractional multimapping weights."""
    alignments = list(alignments)
    best_hit_counts = alignment_counts(alignments)
    weights = {
        sequence_id: abundance_by_id[sequence_id] / count
        for sequence_id, count in best_hit_counts.items()
    }
    plus_ids, minus_ids, plus_weights, minus_weights = _endpoint_index(alignments, weights)
    counts = {overlap: 0.0 for overlap in range(1, MAX_OVERLAP + 1)}
    for (reference_id, plus_position), plus_sequences in plus_ids.items():
        plus_values = plus_weights[(reference_id, plus_position)]
        for overlap in counts:
            minus_key = (reference_id, plus_position + overlap - 1)
            minus_sequences = minus_ids.get(minus_key)
            if not minus_sequences:
                continue
            minus_values = minus_weights[minus_key]
            total = sum(plus_values.values()) * sum(minus_values.values())
            self_pair = sum(
                plus_values[item] * minus_values[item] for item in plus_sequences & minus_sequences
            )
            counts[overlap] += total - self_pair
    return counts


def brute_force_counts(
    alignments: Iterable[Alignment], abundance_by_id: dict[str, int] | None = None
) -> dict[int, float]:
    """Provide a slow reference implementation for synthetic tests."""
    alignments = list(alignments)
    hit_counts = alignment_counts(alignments)
    counts = {overlap: 0.0 for overlap in range(1, MAX_OVERLAP + 1)}
    seen_sites: set[tuple[str, int, int]] = set()
    for plus in alignments:
        if plus.strand != "+":
            continue
        for minus in alignments:
            if minus.strand != "-" or plus.reference_id != minus.reference_id:
                continue
            if plus.sequence_id == minus.sequence_id:
                continue
            overlap = minus.five_prime - plus.five_prime + 1
            if overlap not in counts:
                continue
            if abundance_by_id is None:
                seen_sites.add((plus.reference_id, plus.five_prime, minus.five_prime))
            else:
                counts[overlap] += (
                    abundance_by_id[plus.sequence_id]
                    / hit_counts[plus.sequence_id]
                    * abundance_by_id[minus.sequence_id]
                    / hit_counts[minus.sequence_id]
                )
    if abundance_by_id is None:
        for _, plus_position, minus_position in seen_sites:
            counts[minus_position - plus_position + 1] += 1.0
    return counts


def distribution_rows(
    sample: SampleSpec,
    mode: str,
    metric_type: str,
    counts: dict[int, float],
) -> list[dict[str, object]]:
    """Convert overlap counts to tidy count and percentage rows."""
    total = sum(counts.values())
    return [
        {
            "species": sample.species,
            "batch": sample.batch,
            "sample": sample.sample,
            "group": sample.group,
            "replicate": sample.replicate,
            "analysis_mode": mode,
            "metric_type": metric_type,
            "overlap_nt": overlap,
            "count": counts[overlap],
            "percentage": 100.0 * counts[overlap] / total if total > 0 else None,
        }
        for overlap in range(1, MAX_OVERLAP + 1)
    ]


def summary_row(
    sample: SampleSpec,
    mode: str,
    metric_type: str,
    counts: dict[int, float],
) -> dict[str, object]:
    """Calculate descriptive 10-nt peak metrics for one sample and mode."""
    total = sum(counts.values())
    background = [counts[index] for index in range(1, MAX_OVERLAP + 1) if index != 10]
    background_mean = statistics.mean(background)
    background_sd = statistics.stdev(background)
    c10 = counts[10]
    if total > 0:
        peak_overlap = max(counts, key=lambda index: (counts[index], -index))
        p10 = 100.0 * c10 / total
    else:
        peak_overlap = None
        p10 = None
    return {
        "species": sample.species,
        "batch": sample.batch,
        "sample": sample.sample,
        "group": sample.group,
        "replicate": sample.replicate,
        "analysis_mode": mode,
        "metric_type": metric_type,
        "c10": c10,
        "p10": p10,
        "background_mean": background_mean,
        "background_sd": background_sd,
        "enrichment_10": c10 / background_mean if background_mean > 0 else None,
        "z10": (c10 - background_mean) / background_sd if background_sd > 0 else None,
        "peak_overlap_nt": peak_overlap,
        "peak_count": counts[peak_overlap] if peak_overlap is not None else None,
        "total_count_1_20": total,
    }


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    """Write a non-empty list of dictionaries as a tab-separated table."""
    if not rows:
        raise ValueError(f"Refusing to write empty table: {path}")
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "" if value is None else value for key, value in row.items()})


def validate_sample_outputs(rows: list[dict[str, object]]) -> None:
    """Verify bins, percentages, and subset constraints for one sample."""
    by_mode: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        by_mode[str(row["analysis_mode"])].append(row)
    for mode, mode_rows in by_mode.items():
        if len(mode_rows) != MAX_OVERLAP:
            raise RuntimeError(f"Mode {mode} does not contain 20 overlap bins")
        if {int(row["overlap_nt"]) for row in mode_rows} != set(range(1, 21)):
            raise RuntimeError(f"Mode {mode} has invalid overlap bins")
        counts = [float(row["count"]) for row in mode_rows]
        if any(not math.isfinite(value) or value < -1e-9 for value in counts):
            raise RuntimeError(f"Mode {mode} has an invalid count")
        percentages = [row["percentage"] for row in mode_rows]
        if sum(counts) > 0 and not math.isclose(
            sum(float(value) for value in percentages), 100.0, abs_tol=1e-8
        ):
            raise RuntimeError(f"Mode {mode} percentages do not sum to 100")
        if sum(counts) == 0 and any(value is not None for value in percentages):
            raise RuntimeError(f"Mode {mode} should have missing percentages")
    main = sum(float(row["count"]) for row in by_mode["site_pairs_all_best"])
    for subset in ("site_pairs_unique_best", "site_pairs_zero_mismatch"):
        if sum(float(row["count"]) for row in by_mode[subset]) > main + 1e-9:
            raise RuntimeError(f"Subset mode {subset} exceeds the main site count")


def sample_modes(
    sample: SampleSpec,
    alignments: list[Alignment],
    abundance_by_id: dict[str, int],
    representatives: dict[str, str],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Calculate all fixed primary and sensitivity analysis modes."""
    hit_counts = alignment_counts(alignments)
    unique_alignments = [item for item in alignments if hit_counts[item.sequence_id] == 1]
    zero_mismatch = [item for item in alignments if item.mismatches == 0]
    collapsed_reference = collapse_reference_alignments(alignments, representatives)
    modes = (
        ("site_pairs_all_best", "distinct_site_pairs", count_site_pairs(alignments)),
        (
            "weighted_pairs_all_best",
            "abundance_weighted_read_pairs",
            count_weighted_pairs(alignments, abundance_by_id),
        ),
        (
            "site_pairs_unique_best",
            "distinct_site_pairs",
            count_site_pairs(unique_alignments),
        ),
        (
            "site_pairs_zero_mismatch",
            "distinct_site_pairs",
            count_site_pairs(zero_mismatch),
        ),
        (
            "site_pairs_deduplicated_reference",
            "distinct_site_pairs",
            count_site_pairs(collapsed_reference),
        ),
        (
            "weighted_pairs_deduplicated_reference",
            "abundance_weighted_read_pairs",
            count_weighted_pairs(collapsed_reference, abundance_by_id),
        ),
    )
    distributions: list[dict[str, object]] = []
    summaries: list[dict[str, object]] = []
    for mode, metric_type, counts in modes:
        distributions.extend(distribution_rows(sample, mode, metric_type, counts))
        summaries.append(summary_row(sample, mode, metric_type, counts))
    validate_sample_outputs(distributions)
    return distributions, summaries


def methods_text(reference: Path) -> str:
    """Return manuscript-ready methods and explicit limitations."""
    return f"""# TE-reference 5-prime overlap analysis

## Methods

Structural-RNA-filtered small-RNA reads were validated, restricted to {MIN_LENGTH}-{MAX_LENGTH} nt,
and collapsed by exact sequence while retaining raw sequence abundance. Reads containing bases other
than A, C, G, or T were excluded. Collapsed reads were aligned to `{display_path(reference)}` with
Bowtie 1 using `-f -v {MISMATCHES} -a --best --strata -S --seed {RANDOM_SEED}`. All alignments in the
best mismatch stratum were retained. Duplicate source FASTA identifiers, when present, were assigned
deterministic `__duplicate_N` suffixes in a run-local normalized reference and the corresponding
mapping was recorded in `reference_audit.tsv`. For each ungapped alignment, the plus-strand 5-prime coordinate
was SAM POS and the minus-strand 5-prime coordinate was POS plus the CIGAR reference span minus one.
Within each sample and TE reference sequence, opposite-strand pairs with 1-20 nt 5-prime overlap were
counted. A distinct site pair `(TE ID, plus 5-prime coordinate, minus 5-prime coordinate)` contributed
at most one count, and a pair was accepted only when its two ends were supported by different
collapsed sequences. Per-sample percentages were calculated across the 1-20 nt counts.

For the abundance-weighted sensitivity analysis, a collapsed sequence with raw abundance `a` and `N`
best-stratum alignments contributed `a/N` to each alignment; a pair of different sequences contributed
the product of their two alignment weights. Additional sensitivity analyses retained only sequences
with one best alignment, retained only zero-mismatch alignments, or collapsed exactly identical TE
reference entries to a deterministic representative. Reverse-complement reference duplicates were
audited but not merged. The descriptive 10-nt enrichment was C10 divided by the mean of positions
1-9 and 11-20; Z10 used the sample standard deviation of those 19 background positions.

## Interpretation and limitations

These results describe 5-prime overlaps on a TE reference library, not genomic locus-resolved read
pairs. A 10-nt enrichment supports a ping-pong-like processing signature but does not establish that
every TE-mapping read is a piRNA. Its absence does not exclude primary or non-ping-pong piRNAs.
Fractional multimapping assumes uniform allocation among best alignments, and abundance-weighted pair
counts scale nonlinearly with sequencing depth. Z10 is a descriptive standardized peak height, not a
p-value. Structural-RNA removal was inherited from the upstream workflow and was not independently
reclassified in this analysis.
"""


def create_run_directories(samples: list[SampleSpec], run_id: str) -> dict[str, tuple[Path, Path]]:
    """Create non-overwriting interim and processed directories per species."""
    directories: dict[str, tuple[Path, Path]] = {}
    for species in sorted({sample.species for sample in samples}):
        batch = next(sample.batch for sample in samples if sample.species == species)
        interim = INTERIM_DATA_DIR / batch / run_id
        processed = PROCESSED_DATA_DIR / batch / run_id
        directories[species] = (interim, processed)
    conflicts = [path for paths in directories.values() for path in paths if path.exists()]
    if conflicts:
        conflict_text = ", ".join(display_path(path) for path in conflicts)
        raise FileExistsError(f"Run directory already exists: {conflict_text}")
    for interim, processed in directories.values():
        interim.mkdir(parents=True)
        processed.mkdir(parents=True)
    return directories


def run_analysis(samples_path: Path, threads: int) -> dict[str, Path]:
    """Run the complete multi-species analysis with one shared run identifier."""
    if threads < 1:
        raise ValueError("--threads must be at least 1")
    samples = read_sample_manifest(samples_path)
    timestamp = datetime.now(TIME_ZONE)
    run_id = f"ping_pong_signature_{timestamp:%Y%m%d_%H%M%S}"
    directories = create_run_directories(samples, run_id)
    manifests: dict[str, dict[str, object]] = {}
    for species, (_, processed) in directories.items():
        species_samples = [sample for sample in samples if sample.species == species]
        manifest = {
            "schema_version": 1,
            "analysis": "TE-reference opposite-strand 5-prime overlap signature",
            "run_id": run_id,
            "created_at": timestamp.isoformat(),
            "timezone": str(TIME_ZONE),
            "status": "running",
            "species": species,
            "sample_manifest": display_path(samples_path),
            "parameters": {
                "minimum_length_nt": MIN_LENGTH,
                "maximum_length_nt": MAX_LENGTH,
                "maximum_mismatches": MISMATCHES,
                "overlap_range_nt": [1, MAX_OVERLAP],
                "bowtie_options": ["-f", "-v 1", "-a", "--best", "--strata", "-S"],
                "random_seed": RANDOM_SEED,
                "threads": threads,
                "self_pairs_excluded": True,
            },
            "inputs": [
                {"sample": sample.sample, "fastq": display_path(sample.fastq)}
                for sample in species_samples
            ],
            "reference": display_path(species_samples[0].reference),
            "software": {"python": sys.version.split()[0]},
            "command": [sys.executable, *sys.argv],
        }
        manifests[species] = manifest
        atomic_json(processed / "manifest.json", manifest)

    try:
        for species, (_, processed) in directories.items():
            species_samples = [sample for sample in samples if sample.species == species]
            manifests[species]["sample_manifest_sha256"] = sha256_file(samples_path)
            manifests[species]["inputs"] = [
                {
                    "sample": sample.sample,
                    "fastq": display_path(sample.fastq),
                    "fastq_sha256": sha256_file(sample.fastq),
                }
                for sample in species_samples
            ]
            manifests[species]["reference_sha256"] = sha256_file(species_samples[0].reference)
            manifests[species]["lockfiles"] = {
                name: sha256_file(PROJ_ROOT / name)
                for name in ("pixi.lock", "renv.lock")
                if (PROJ_ROOT / name).is_file()
            }
            manifests[species]["software"].update(
                {
                    "bowtie": command_version(["bowtie", "--version"]),
                    "samtools": command_version(["samtools", "--version"]),
                }
            )
            atomic_json(processed / "manifest.json", manifests[species])

        result_paths: dict[str, Path] = {}
        for species, (run_interim, run_processed) in directories.items():
            species_samples = [sample for sample in samples if sample.species == species]
            reference = species_samples[0].reference
            records, original_ids, identifiers_normalized = read_source_fasta(reference)
            audit_rows, representatives = audit_reference(
                species, reference, records, original_ids
            )
            write_tsv(run_processed / "reference_audit.tsv", audit_rows)
            index_prefix, rebuilt = ensure_matching_index(
                reference,
                records,
                species_samples[0].bowtie_index,
                run_interim,
                threads,
                force_rebuild=identifiers_normalized,
            )
            manifests[species]["bowtie_index"] = display_path(index_prefix)
            manifests[species]["bowtie_index_rebuilt"] = rebuilt
            manifests[species]["reference_identifiers_normalized"] = identifiers_normalized

            distribution_output: list[dict[str, object]] = []
            summary_output: list[dict[str, object]] = []
            qc_output: list[dict[str, object]] = []
            alignment_commands: list[list[str]] = []
            for sample in sorted(species_samples, key=lambda item: (item.group, item.replicate)):
                print(f"[{species}] Processing {sample.sample}", flush=True)
                sample_dir = run_interim / sample.sample
                sample_dir.mkdir()
                collapsed_fasta = sample_dir / "collapsed_reads.fasta"
                abundance_path = sample_dir / "sequence_abundance.tsv"
                abundance_by_id, collapse_stats = collapse_fastq(
                    sample.fastq, collapsed_fasta, abundance_path, sample.sample
                )
                alignments, command = run_alignment(
                    collapsed_fasta,
                    abundance_by_id,
                    index_prefix,
                    sample_dir,
                    sample.sample,
                    threads,
                )
                alignment_commands.append(command)
                distributions, summaries = sample_modes(
                    sample, alignments, abundance_by_id, representatives
                )
                distribution_output.extend(distributions)
                summary_output.extend(summaries)

                hit_counts = alignment_counts(alignments)
                aligned_ids = set(hit_counts)
                unique_ids = {identifier for identifier, count in hit_counts.items() if count == 1}
                multimap_ids = {
                    identifier for identifier, count in hit_counts.items() if count > 1
                }
                qc_output.append(
                    {
                        "species": sample.species,
                        "batch": sample.batch,
                        "sample": sample.sample,
                        "group": sample.group,
                        "replicate": sample.replicate,
                        **asdict(collapse_stats),
                        "aligned_unique_sequences": len(aligned_ids),
                        "unaligned_unique_sequences": len(abundance_by_id) - len(aligned_ids),
                        "unique_best_sequences": len(unique_ids),
                        "multimapped_best_sequences": len(multimap_ids),
                        "total_best_alignments": len(alignments),
                        "aligned_read_abundance": sum(
                            abundance_by_id[item] for item in aligned_ids
                        ),
                        "unique_best_read_abundance": sum(
                            abundance_by_id[item] for item in unique_ids
                        ),
                    }
                )
                print(
                    f"[{species}] {sample.sample}: {collapse_stats.retained_reads} retained reads, "
                    f"{len(abundance_by_id)} unique sequences, {len(alignments)} best alignments",
                    flush=True,
                )

            write_tsv(run_processed / "overlap_distribution.tsv", distribution_output)
            write_tsv(run_processed / "ping_pong_summary.tsv", summary_output)
            write_tsv(run_processed / "alignment_qc.tsv", qc_output)
            (run_processed / "methods_and_limitations.md").write_text(methods_text(reference))
            manifests[species]["alignment_commands"] = alignment_commands
            manifests[species]["output_files"] = [
                "alignment_qc.tsv",
                "methods_and_limitations.md",
                "overlap_distribution.tsv",
                "ping_pong_summary.tsv",
                "reference_audit.tsv",
            ]
            manifests[species]["status"] = "complete"
            manifests[species]["completed_at"] = datetime.now(TIME_ZONE).isoformat()
            atomic_json(run_processed / "manifest.json", manifests[species])
            result_paths[species] = run_processed
        return result_paths
    except Exception as exc:
        for species, (_, processed) in directories.items():
            manifests[species]["status"] = "failed"
            manifests[species]["failed_at"] = datetime.now(TIME_ZONE).isoformat()
            manifests[species]["error"] = f"{type(exc).__name__}: {exc}"
            atomic_json(processed / "manifest.json", manifests[species])
        raise


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Compute TE-reference opposite-strand 5-prime overlap signatures."
    )
    parser.add_argument("--samples", required=True, type=project_path, help="Sample manifest TSV")
    parser.add_argument("--threads", type=int, default=16, help="Threads per sample (default: 16)")
    return parser


def main() -> None:
    """Run the command-line entry point."""
    args = build_parser().parse_args()
    results = run_analysis(args.samples, args.threads)
    print("Completed result directories:")
    for species, path in sorted(results.items()):
        print(f"  {species}: {display_path(path)}")


if __name__ == "__main__":
    main()
