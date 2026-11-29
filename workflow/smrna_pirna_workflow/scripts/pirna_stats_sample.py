"""Compute per-sample piRNA sequence statistics and collapsed FASTA."""

import argparse
from pathlib import Path

from loguru import logger

from bm_pirna.smrna_seq.stats import (
    analyze_fastq,
    write_collapsed_fasta,
    write_first_nt_distribution,
    write_length_distribution,
    write_nt_composition,
    write_summary_stats,
    write_tenth_nt_distribution,
)


def compute_sample_stats(sample: str, input_fastq: Path, output_dir: Path) -> None:
    """Analyze one FASTQ file and emit per-sample TSVs and collapsed FASTA."""
    if not input_fastq.is_file():
        raise FileNotFoundError(f"Input FASTQ not found: {input_fastq}")

    output_dir.mkdir(parents=True, exist_ok=True)
    stats = analyze_fastq(input_fastq)
    # Override sample_name explicitly so dotted names (e.g. control.v1) are preserved.
    stats.sample_name = sample

    write_summary_stats([stats], output_dir / f"{sample}.summary_stats.tsv")
    write_length_distribution([stats], output_dir / f"{sample}.length_distribution.tsv")
    write_first_nt_distribution([stats], output_dir / f"{sample}.first_nt_distribution.tsv")
    write_tenth_nt_distribution([stats], output_dir / f"{sample}.tenth_nt_distribution.tsv")
    write_nt_composition([stats], output_dir / f"{sample}.nt_composition.tsv")
    write_collapsed_fasta(stats, output_dir / f"{sample}.fa")

    logger.info(
        f"[{sample}] total_reads={stats.total_reads:,}, "
        f"unique_seqs={len(stats.seq_counts):,}"
    )


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Compute piRNA sequence stats and collapsed FASTA for one sample."
    )
    parser.add_argument("--sample", required=True, help="Sample identifier")
    parser.add_argument("--input", required=True, type=Path, help="Input FASTQ/FASTQ.gz")
    parser.add_argument(
        "--output-dir",
        required=True,
        type=Path,
        help="Output directory for per-sample TSVs and collapsed FASTA",
    )
    return parser.parse_args()


def main() -> None:
    """Run per-sample piRNA statistics."""
    args = parse_args()
    compute_sample_stats(args.sample, args.input, args.output_dir)


if __name__ == "__main__":
    main()
