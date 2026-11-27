"""Convert SilkBase RepeatMasker output and TE class table into a TEtranscripts GTF.

Reads RepeatMasker ``.out`` annotations for the SilkBase *Bombyx mori* assembly
and joins TE accession names against ``bm_te_class.csv`` so every GTF record
carries the four attributes required by ``TEcount`` / ``TEtranscripts``:
``gene_id``, ``transcript_id``, ``family_id``, and ``class_id``.
"""

from collections import Counter
from collections.abc import Iterator
import csv
from dataclasses import dataclass
from pathlib import Path

from loguru import logger
import typer

from bm_pirna.config import EXTERNAL_DATA_DIR

app = typer.Typer(add_completion=False)

DEFAULT_RM_OUT = (
    EXTERNAL_DATA_DIR / "bm_silkbase" / "TE_repeatmasker_output" / "Bomo_genome_assembly.fa.out"
)
DEFAULT_CLASS_CSV = EXTERNAL_DATA_DIR / "bm_te_class.csv"
DEFAULT_OUTPUT = EXTERNAL_DATA_DIR / "bm_silkbase_te_tetranscripts.gtf"

# Non-TE repeat classes excluded by TEtranscripts/makeTEgtf.pl conventions.
EXCLUDED_RM_CLASSES = frozenset(
    {
        "Low_complexity",
        "Simple_repeat",
        "rRNA",
        "scRNA",
        "snRNA",
        "srpRNA",
        "tRNA",
        "Satellite",
    }
)

# TEToolkit.TEindex builds colon-delimited IDs and parses GTF attributes on "; " and spaces.
FORBIDDEN_ATTR_CHARS = frozenset(':;" \t\r\n')


@dataclass(frozen=True, slots=True)
class RepeatMaskerHit:
    """Single RepeatMasker `.out` hit normalized to 1-based closed GTF coordinates."""

    chrom: str
    start: int
    end: int
    strand: str
    te_name: str
    rm_class: str
    is_overlapping_star: bool


@dataclass(frozen=True)
class ConversionSummary:
    """Summary statistics from converting RepeatMasker output to TEtranscripts GTF."""

    total_rows: int
    written_rows: int
    skipped_non_te: int
    skipped_star: int
    unique_tes: int
    classified_tes: int
    unmapped_tes: int
    unmapped_rows: int
    class_counts: dict[str, int]


def validate_gtf_token(value: str, field_name: str) -> str:
    """Ensure a GTF token or attribute value is non-empty and free of delimiters."""
    if not value:
        raise ValueError(f"{field_name} must not be empty.")
    bad_chars = sorted(ch for ch in value if ch in FORBIDDEN_ATTR_CHARS)
    if bad_chars:
        raise ValueError(
            f"{field_name} {value!r} contains forbidden GTF/TEindex characters: {bad_chars}"
        )
    return value


def parse_class_family(prediction: str, unknown_label: str = "Unknown") -> tuple[str, str]:
    """Split a ``Class/Family`` prediction into validated ``(class_id, family_id)``."""
    unknown = validate_gtf_token(unknown_label.strip(), "unknown_label")
    cleaned = prediction.strip()
    if not cleaned:
        return unknown, unknown

    if "/" in cleaned:
        class_id, family_id = cleaned.split("/", 1)
    else:
        # TEindex requires both class_id and family_id to be non-empty.
        class_id = family_id = cleaned

    return (
        validate_gtf_token(class_id, "class_id"),
        validate_gtf_token(family_id, "family_id"),
    )


def load_te_class_map(
    csv_path: Path, unknown_label: str = "Unknown"
) -> dict[str, tuple[str, str]]:
    """Load TE accession -> ``(class_id, family_id)`` mapping from CSV."""
    if not csv_path.is_file():
        raise FileNotFoundError(f"TE class CSV not found: {csv_path}")

    mapping: dict[str, tuple[str, str]] = {}
    with csv_path.open("r", newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fieldnames = set(reader.fieldnames or ())
        required = {"accession", "prediction"}
        if not required.issubset(fieldnames):
            raise ValueError(
                f"TE class CSV {csv_path} missing required columns {sorted(required)}; "
                f"found {reader.fieldnames}"
            )

        for line_num, row in enumerate(reader, start=2):
            accession = validate_gtf_token((row["accession"] or "").strip(), "accession")
            class_family = parse_class_family(row["prediction"] or "", unknown_label)
            previous = mapping.get(accession)
            if previous is not None and previous != class_family:
                raise ValueError(
                    f"Conflicting class predictions for {accession!r} at {csv_path}:{line_num}: "
                    f"{previous} vs {class_family}"
                )
            mapping[accession] = class_family

    return mapping


def iter_repeatmasker_out(
    rm_out_path: Path, exclude_overlapping_star: bool = False
) -> Iterator[RepeatMaskerHit]:
    """Yield parsed hits from a RepeatMasker ``.out`` file."""
    if not rm_out_path.is_file():
        raise FileNotFoundError(f"RepeatMasker .out file not found: {rm_out_path}")

    with rm_out_path.open("r", encoding="utf-8") as fh:
        header_lines = [fh.readline() for _ in range(3)]
        header_text = "".join(header_lines[:2])
        if "SW" not in header_text or "score" not in header_text:
            raise ValueError(
                f"File {rm_out_path} does not have the standard RepeatMasker .out header."
            )

        for line_num, line in enumerate(fh, start=4):
            stripped = line.strip()
            if not stripped:
                continue

            parts = stripped.split()
            if len(parts) < 15:
                raise ValueError(
                    f"Malformed RepeatMasker .out line at {rm_out_path}:{line_num}: "
                    f"expected >= 15 fields, got {len(parts)}"
                )

            chrom = validate_gtf_token(parts[4], "chrom")
            start = int(parts[5])
            end = int(parts[6])
            if start < 1 or end < start:
                raise ValueError(
                    f"Invalid RepeatMasker coordinates at {rm_out_path}:{line_num}: "
                    f"{chrom}:{start}-{end}"
                )

            raw_strand = parts[8]
            if raw_strand == "+":
                strand = "+"
            elif raw_strand == "C":
                strand = "-"
            else:
                raise ValueError(
                    f"Unexpected strand {raw_strand!r} at {rm_out_path}:{line_num}; "
                    "expected '+' or 'C'."
                )

            te_name = validate_gtf_token(parts[9], "te_name")
            rm_class = parts[10]
            is_overlapping_star = parts[-1] == "*"
            if exclude_overlapping_star and is_overlapping_star:
                continue

            yield RepeatMaskerHit(
                chrom=chrom,
                start=start,
                end=end,
                strand=strand,
                te_name=te_name,
                rm_class=rm_class,
                is_overlapping_star=is_overlapping_star,
            )


def _format_gtf_line(
    hit: RepeatMaskerHit,
    source: str,
    transcript_id: str,
    family_id: str,
    class_id: str,
) -> str:
    attrs = (
        f'gene_id "{hit.te_name}"; '
        f'transcript_id "{transcript_id}"; '
        f'family_id "{family_id}"; '
        f'class_id "{class_id}";'
    )
    return f"{hit.chrom}\t{source}\texon\t{hit.start}\t{hit.end}\t.\t{hit.strand}\t.\t{attrs}\n"


def convert_repeatmasker_to_gtf(
    rm_out_path: Path,
    class_csv_path: Path,
    output_gtf_path: Path,
    *,
    source: str = "RepeatMasker",
    unknown_label: str = "Unknown",
    exclude_overlapping_star: bool = False,
) -> ConversionSummary:
    """Convert RepeatMasker ``.out`` annotations into a TEtranscripts-compatible GTF."""
    validated_source = validate_gtf_token(source.strip(), "source")
    validated_unknown = validate_gtf_token(unknown_label.strip(), "unknown_label")
    class_map = load_te_class_map(class_csv_path, validated_unknown)

    total_rows = 0
    skipped_non_te = 0
    skipped_star = 0
    kept_hits: list[RepeatMaskerHit] = []

    for hit in iter_repeatmasker_out(rm_out_path, exclude_overlapping_star=False):
        total_rows += 1
        base_rm_class = hit.rm_class.split("/", 1)[0]
        if base_rm_class in EXCLUDED_RM_CLASSES:
            skipped_non_te += 1
            continue
        if exclude_overlapping_star and hit.is_overlapping_star:
            skipped_star += 1
            continue
        kept_hits.append(hit)

    kept_hits.sort(key=lambda h: (h.chrom, h.start, h.end, h.strand, h.te_name))

    te_occurrence: Counter[str] = Counter()
    class_counts: Counter[str] = Counter()
    seen_tes: set[str] = set()
    unmapped_tes: set[str] = set()
    unmapped_rows = 0

    output_gtf_path.parent.mkdir(parents=True, exist_ok=True)
    with output_gtf_path.open("w", encoding="utf-8") as out_fh:
        for hit in kept_hits:
            seen_tes.add(hit.te_name)
            occ = te_occurrence[hit.te_name]
            te_occurrence[hit.te_name] = occ + 1
            transcript_id = hit.te_name if occ == 0 else f"{hit.te_name}_dup{occ}"

            class_family = class_map.get(hit.te_name)
            if class_family is None:
                class_id = family_id = validated_unknown
                unmapped_tes.add(hit.te_name)
                unmapped_rows += 1
            else:
                class_id, family_id = class_family

            class_label = class_id if class_id == family_id else f"{class_id}/{family_id}"
            class_counts[class_label] += 1
            out_fh.write(
                _format_gtf_line(hit, validated_source, transcript_id, family_id, class_id)
            )

    classified_tes = len(seen_tes) - len(unmapped_tes)
    summary = ConversionSummary(
        total_rows=total_rows,
        written_rows=len(kept_hits),
        skipped_non_te=skipped_non_te,
        skipped_star=skipped_star,
        unique_tes=len(seen_tes),
        classified_tes=classified_tes,
        unmapped_tes=len(unmapped_tes),
        unmapped_rows=unmapped_rows,
        class_counts=dict(class_counts),
    )

    logger.info(
        f"Parsed {summary.total_rows:,} RepeatMasker rows from {rm_out_path}; "
        f"wrote {summary.written_rows:,} GTF records to {output_gtf_path} "
        f"(skipped_non_te={summary.skipped_non_te:,}, skipped_star={summary.skipped_star:,})."
    )
    logger.info(
        f"Unique TEs: {summary.unique_tes:,} "
        f"(classified={summary.classified_tes:,}, unmapped->{validated_unknown}={summary.unmapped_tes:,}, "
        f"unmapped_rows={summary.unmapped_rows:,})."
    )
    for klass, count in class_counts.most_common(10):
        logger.info(f"  {klass}: {count:,}")

    return summary


@app.command()
def main(
    rm_out: Path = typer.Option(
        DEFAULT_RM_OUT,
        "--rm-out",
        help="Path to SilkBase RepeatMasker .out file.",
    ),
    te_class_csv: Path = typer.Option(
        DEFAULT_CLASS_CSV,
        "--te-class-csv",
        help="Path to CSV mapping TE accession to Class/Family prediction.",
    ),
    output: Path = typer.Option(
        DEFAULT_OUTPUT,
        "--output",
        "-o",
        help="Output TEtranscripts-compatible GTF path.",
    ),
    source: str = typer.Option(
        "RepeatMasker",
        "--source",
        help="GTF source column (column 2).",
    ),
    unknown_label: str = typer.Option(
        "Unknown",
        "--unknown-label",
        help="Fallback class_id/family_id for TEs missing from the class CSV.",
    ),
    exclude_overlapping_star: bool = typer.Option(
        False,
        "--exclude-overlapping-star",
        help="Exclude RepeatMasker rows marked with trailing '*'.",
    ),
) -> None:
    """Build a TEtranscripts-compatible GTF from SilkBase RepeatMasker annotations."""
    convert_repeatmasker_to_gtf(
        rm_out_path=rm_out,
        class_csv_path=te_class_csv,
        output_gtf_path=output,
        source=source,
        unknown_label=unknown_label,
        exclude_overlapping_star=exclude_overlapping_star,
    )
    logger.success("Done.")


if __name__ == "__main__":
    app()
