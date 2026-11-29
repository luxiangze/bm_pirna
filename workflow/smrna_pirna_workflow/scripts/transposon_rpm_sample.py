"""Align one sample's collapsed FASTA to a TE Bowtie1 index and compute per-TE RPM."""

import argparse
from collections import defaultdict
from pathlib import Path
import subprocess
import tempfile

from loguru import logger

from bm_pirna.smrna_seq.transposon_rpm import (
    calculate_rpm,
    load_library_sizes,
    parse_collapsed_fasta_counts,
)


def validate_bowtie_index(index: Path) -> None:
    """Ensure Bowtie1 index files (.ebwt or .ebwtl) exist."""
    if not (Path(f"{index}.1.ebwt").is_file() or Path(f"{index}.1.ebwtl").is_file()):
        raise FileNotFoundError(f"Bowtie1 index not found for prefix: {index}")


def stream_bowtie_te_counts(
    fasta_file: Path,
    index: Path,
    read_counts: dict[str, int],
    threads: int,
    mismatches: int,
) -> dict[str, float]:
    """Stream Bowtie1 SAM alignments and fractionally split multi-mapping read counts."""
    cmd = [
        "bowtie",
        "-p",
        str(threads),
        "-v",
        str(mismatches),
        "-a",
        "--best",
        "--strata",
        "-x",
        str(index),
        "-f",
        str(fasta_file),
        "-S",
    ]
    read_to_transposons: dict[str, list[str]] = defaultdict(list)

    # Write stderr to a temporary file rather than PIPE to avoid deadlocking on large logs.
    with tempfile.TemporaryFile(mode="w+") as stderr_handle:
        proc = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=stderr_handle,
            text=True,
        )
        assert proc.stdout is not None
        for line in proc.stdout:
            if not line or line.startswith("@"):
                continue
            stripped = line.rstrip("\r\n")
            if not stripped:
                continue
            fields = stripped.split("\t")
            if len(fields) < 3:
                continue
            read_id = fields[0]
            flag = int(fields[1])
            transposon_id = fields[2]
            if (flag & 4) or transposon_id == "*":
                continue
            read_to_transposons[read_id].append(transposon_id)

        proc.stdout.close()
        returncode = proc.wait()
        if returncode != 0:
            stderr_handle.seek(0)
            stderr_text = stderr_handle.read().strip()
            raise RuntimeError(f"bowtie failed with exit code {returncode}: {stderr_text}")

    te_counts: dict[str, float] = defaultdict(float)
    for read_id, te_list in read_to_transposons.items():
        count = read_counts.get(read_id, 1)
        share = count / len(te_list)
        for te_id in te_list:
            te_counts[te_id] += share

    return dict(te_counts)


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Calculate per-transposon fractional counts and RPM for one sample."
    )
    parser.add_argument("--sample", required=True, help="Sample identifier")
    parser.add_argument("--fasta", required=True, type=Path, help="Collapsed FASTA file")
    parser.add_argument(
        "--filtered-counts",
        required=True,
        type=Path,
        help="filtered_read_counts.tsv from structural RNA exclusion",
    )
    parser.add_argument("--index", required=True, type=Path, help="TE Bowtie1 index prefix")
    parser.add_argument("--mismatches", type=int, default=1, help="Allowed mismatches (-v)")
    parser.add_argument("--threads", type=int, default=8, help="Bowtie1 thread count")
    parser.add_argument("--output", required=True, type=Path, help="Output <sample>.te_rpm.tsv")
    return parser.parse_args()


def main() -> None:
    """Compute per-TE fractional counts and RPM for one sample."""
    args = parse_args()
    if not args.fasta.is_file():
        raise FileNotFoundError(f"Collapsed FASTA not found: {args.fasta}")
    if not args.filtered_counts.is_file():
        raise FileNotFoundError(f"Filtered counts TSV not found: {args.filtered_counts}")
    validate_bowtie_index(args.index)

    library_sizes = load_library_sizes(args.filtered_counts)
    read_counts = parse_collapsed_fasta_counts(args.fasta)
    total_reads = sum(read_counts.values())

    lib_size = library_sizes.get(args.sample)
    if lib_size is None:
        logger.warning(f"No library size found for {args.sample}; falling back to {total_reads}")
        lib_size = total_reads

    args.output.parent.mkdir(parents=True, exist_ok=True)
    if not read_counts or lib_size <= 0:
        logger.warning(
            f"[{args.sample}] Empty reads or zero library size ({lib_size}); writing empty RPM table"
        )
        with open(args.output, "w") as handle:
            handle.write("transposon_ID\tcount\trpm\n")
        return

    te_counts = stream_bowtie_te_counts(
        fasta_file=args.fasta,
        index=args.index,
        read_counts=read_counts,
        threads=args.threads,
        mismatches=args.mismatches,
    )
    te_rpm = calculate_rpm(te_counts, lib_size)

    with open(args.output, "w") as handle:
        handle.write("transposon_ID\tcount\trpm\n")
        for te_id in sorted(te_counts):
            handle.write(f"{te_id}\t{te_counts[te_id]}\t{te_rpm[te_id]}\n")

    logger.info(
        f"[{args.sample}] {len(te_counts)} transposon(s) hit (library_size={lib_size:,})"
    )


if __name__ == "__main__":
    main()
