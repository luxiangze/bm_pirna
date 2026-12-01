"""Count post-structural-RNA reads mapping to the host genome for RPM normalization."""

import argparse
from pathlib import Path
import re
import subprocess
import tempfile

from loguru import logger

from bowtie_filter_sample import count_reads_seqkit, validate_bowtie_index, write_count_tsv

PROCESSED_PATTERN = re.compile(r"#\s+reads processed:\s+(\d+)")
ALIGNED_PATTERN = re.compile(r"#\s+reads with at least one alignment:\s+(\d+)")


def parse_bowtie_summary(stderr_text: str) -> tuple[int, int]:
    """Extract (reads_processed, reads_aligned) from Bowtie1 stderr summary."""
    processed_match = PROCESSED_PATTERN.search(stderr_text)
    if not processed_match:
        raise ValueError(f"Missing Bowtie1 'reads processed' line in stderr: {stderr_text!r}")
    input_reads = int(processed_match.group(1))

    if input_reads == 0:
        return 0, 0

    aligned_match = ALIGNED_PATTERN.search(stderr_text)
    if not aligned_match:
        raise ValueError(
            f"Missing Bowtie1 'reads with at least one alignment' line in stderr: {stderr_text!r}"
        )
    mapped_reads = int(aligned_match.group(1))
    if not (0 <= mapped_reads <= input_reads):
        raise ValueError(
            f"Invalid Bowtie1 counts: mapped_reads ({mapped_reads}) > input_reads ({input_reads})"
        )
    return input_reads, mapped_reads


def count_genome_mapped_reads(
    sample: str,
    input_file: Path,
    index: Path,
    mismatches: int,
    threads: int,
    output_file: Path,
) -> tuple[int, int]:
    """Run Bowtie1 (-v N -k 1) against the genome and emit a 4-column count TSV."""
    if not input_file.is_file():
        raise FileNotFoundError(f"Input FASTQ not found: {input_file}")
    if mismatches < 0:
        raise ValueError(f"--mismatches must be >= 0, got {mismatches}")
    validate_bowtie_index(index, aligner="bowtie1")

    seqkit_count = count_reads_seqkit(input_file)
    if seqkit_count == 0:
        logger.warning(f"{sample}: 0 input reads; writing zero genome-mapped count")
        write_count_tsv(output_file, sample, 0, 0)
        return 0, 0

    cmd = [
        "bowtie",
        "-p",
        str(threads),
        "-v",
        str(mismatches),
        "-k",
        "1",
        "-q",
        str(index),
        str(input_file),
        "/dev/null",
    ]
    with tempfile.TemporaryFile(mode="w+") as stderr_handle:
        proc = subprocess.run(
            cmd,
            stdout=subprocess.DEVNULL,
            stderr=stderr_handle,
            text=True,
            check=False,
        )
        stderr_handle.seek(0)
        stderr_text = stderr_handle.read().strip()
        if proc.returncode != 0:
            raise RuntimeError(
                f"bowtie genome count failed with exit code {proc.returncode}: {stderr_text}"
            )

    input_reads, mapped_reads = parse_bowtie_summary(stderr_text)
    if input_reads != seqkit_count:
        raise ValueError(
            f"Read count mismatch for {sample}: seqkit={seqkit_count}, bowtie={input_reads}"
        )

    write_count_tsv(output_file, sample, input_reads, mapped_reads)
    mapped_pct = (mapped_reads / input_reads * 100.0) if input_reads > 0 else 0.0
    logger.info(
        f"[{sample}] genome_mapped (-v {mismatches} -k 1): "
        f"{input_reads:,} -> {mapped_reads:,} ({mapped_pct:.2f}%)"
    )
    return input_reads, mapped_reads


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Count reads mapping to host genome with Bowtie1 (-v N -k 1)."
    )
    parser.add_argument("--sample", required=True, help="Sample identifier")
    parser.add_argument("--input", required=True, type=Path, help="Input FASTQ/FASTQ.gz")
    parser.add_argument("--index", required=True, type=Path, help="Genome Bowtie1 index prefix")
    parser.add_argument("--mismatches", type=int, default=1, help="Allowed mismatches (-v)")
    parser.add_argument("--threads", type=int, default=8, help="Bowtie1 thread count")
    parser.add_argument("--output", required=True, type=Path, help="Output filter_count.tsv path")
    return parser.parse_args()


def main() -> None:
    """CLI entry point."""
    args = parse_args()
    count_genome_mapped_reads(
        sample=args.sample,
        input_file=args.input,
        index=args.index,
        mismatches=args.mismatches,
        threads=args.threads,
        output_file=args.output,
    )


if __name__ == "__main__":
    main()
