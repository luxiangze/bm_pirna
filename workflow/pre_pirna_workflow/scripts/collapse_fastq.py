#!/usr/bin/env python3
"""Collapse smRNA-seq FASTQ reads by sequence while preserving exact counts.

Writes a compressed FASTA with deterministic count-descending sequence order and
headers in the form ``>s{index}|{count}`` so downstream Bowtie alignment can
reconstruct per-locus read counts in ELAND3 ``.map`` format.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import gzip
import logging
from pathlib import Path
import sys

LOGGER = logging.getLogger("collapse_fastq")


def collapse_fastq(
    fastq_path: Path,
    sample: str,
    output_fasta_path: Path,
    stats_tsv_path: Path | None = None,
) -> dict[str, int | str]:
    """Count identical sequences in ``fastq_path`` and write collapsed FASTA."""
    if not fastq_path.is_file():
        raise FileNotFoundError(f"FASTQ file not found: {fastq_path}")

    seq_counts: Counter[str] = Counter()
    total_reads = 0
    min_len = sys.maxsize
    max_len = 0

    opener = gzip.open if fastq_path.suffix == ".gz" or fastq_path.name.endswith(".fq.gz") else open
    with opener(fastq_path, "rt", encoding="ascii", errors="strict") as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline().strip().upper().replace("U", "T")
            plus = fh.readline()
            qual = fh.readline()
            if not seq or not plus or not qual:
                raise ValueError(f"Truncated FASTQ record near read {total_reads + 1} in {fastq_path}")
            total_reads += 1
            slen = len(seq)
            if slen < min_len:
                min_len = slen
            if slen > max_len:
                max_len = slen
            seq_counts[seq] += 1

    if total_reads == 0:
        raise ValueError(f"Input FASTQ is empty: {fastq_path}")

    reads_24_31 = 0
    unique_24_31 = 0
    ordered = sorted(seq_counts.items(), key=lambda kv: (-kv[1], kv[0]))

    output_fasta_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(output_fasta_path, "wt", encoding="ascii") as out_fh:
        for idx, (seq, count) in enumerate(ordered, start=1):
            out_fh.write(f">s{idx}|{count}\n{seq}\n")
            if 24 <= len(seq) <= 31:
                reads_24_31 += count
                unique_24_31 += 1

    stats: dict[str, int | str] = {
        "sample": sample,
        "input_reads": total_reads,
        "input_unique_seqs": len(ordered),
        "input_24_31_reads": reads_24_31,
        "input_24_31_unique_seqs": unique_24_31,
        "min_len": min_len,
        "max_len": max_len,
    }

    if stats_tsv_path is not None:
        stats_tsv_path.parent.mkdir(parents=True, exist_ok=True)
        with stats_tsv_path.open("w", encoding="utf-8", newline="") as sfh:
            writer = csv.DictWriter(sfh, fieldnames=list(stats.keys()), delimiter="\t")
            writer.writeheader()
            writer.writerow(stats)

    LOGGER.info(
        "Collapsed %s: %d reads -> %d unique sequences (24-31 nt reads=%d, len=%d-%d).",
        sample,
        total_reads,
        len(ordered),
        reads_24_31,
        min_len,
        max_len,
    )
    return stats


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(description="Collapse FASTQ reads to counted FASTA.")
    parser.add_argument("--fastq", type=Path, required=True, help="Input FASTQ(.gz) path.")
    parser.add_argument("--sample", required=True, help="Sample identifier.")
    parser.add_argument(
        "--output-fasta",
        type=Path,
        required=True,
        help="Output collapsed FASTA(.gz) path.",
    )
    parser.add_argument(
        "--stats-tsv",
        type=Path,
        default=None,
        help="Optional collapsing summary TSV output path.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    collapse_fastq(
        fastq_path=args.fastq,
        sample=args.sample,
        output_fasta_path=args.output_fasta,
        stats_tsv_path=args.stats_tsv,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
