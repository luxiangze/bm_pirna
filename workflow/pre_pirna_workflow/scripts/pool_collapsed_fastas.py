#!/usr/bin/env python3
"""Merge multiple per-sample collapsed FASTAs into a single pooled counted FASTA."""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import gzip
import logging
from pathlib import Path
import sys

LOGGER = logging.getLogger("pool_collapsed_fastas")


def _open_maybe_gz(path: Path):
    if path.suffix == ".gz" or path.name.endswith(".fa.gz") or path.name.endswith(".fasta.gz"):
        return gzip.open(path, "rt", encoding="ascii", errors="strict")
    return path.open("r", encoding="ascii", errors="strict")


def _parse_count_header(header: str, path: Path) -> int:
    if not header.startswith(">") or "|" not in header:
        raise ValueError(f"Expected '>id|count' FASTA header in {path}, got {header!r}")
    _, count_str = header[1:].strip().split("|", 1)
    return int(count_str)


def pool_collapsed_fastas(
    pool_name: str,
    fasta_paths: list[Path],
    output_fasta_path: Path,
    stats_tsv_path: Path | None = None,
) -> dict[str, int | str]:
    """Sum sequence counts across multiple collapsed FASTA files."""
    if not fasta_paths:
        raise ValueError("At least one input collapsed FASTA is required.")

    merged_counts: Counter[str] = Counter()
    for path in sorted(fasta_paths):
        if not path.is_file():
            raise FileNotFoundError(f"Collapsed FASTA not found: {path}")
        with _open_maybe_gz(path) as fh:
            for header in fh:
                header = header.strip()
                if not header:
                    continue
                seq = fh.readline().strip().upper().replace("U", "T")
                if not seq:
                    raise ValueError(f"Missing sequence line after {header!r} in {path}")
                count = _parse_count_header(header, path)
                merged_counts[seq] += count

    if not merged_counts:
        raise ValueError(f"No sequences found when building pool {pool_name}.")

    ordered = sorted(merged_counts.items(), key=lambda kv: (-kv[1], kv[0]))
    total_reads = 0
    reads_24_31 = 0
    unique_24_31 = 0
    min_len = sys.maxsize
    max_len = 0

    output_fasta_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(output_fasta_path, "wt", encoding="ascii") as out_fh:
        for idx, (seq, count) in enumerate(ordered, start=1):
            out_fh.write(f">s{idx}|{count}\n{seq}\n")
            total_reads += count
            slen = len(seq)
            if slen < min_len:
                min_len = slen
            if slen > max_len:
                max_len = slen
            if 24 <= slen <= 31:
                reads_24_31 += count
                unique_24_31 += 1

    stats: dict[str, int | str] = {
        "sample": pool_name,
        "n_member_samples": len(fasta_paths),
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
        "Pooled %s (%d samples): %d reads, %d unique sequences (24-31 nt reads=%d).",
        pool_name,
        len(fasta_paths),
        total_reads,
        len(ordered),
        reads_24_31,
    )
    return stats


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(description="Pool per-sample collapsed FASTAs by exact sequence.")
    parser.add_argument("--pool-name", required=True, help="Output pool name.")
    parser.add_argument(
        "--fastas",
        type=Path,
        nargs="+",
        required=True,
        help="Input collapsed FASTA(.gz) files.",
    )
    parser.add_argument(
        "--output-fasta",
        type=Path,
        required=True,
        help="Output pooled collapsed FASTA(.gz) path.",
    )
    parser.add_argument(
        "--stats-tsv",
        type=Path,
        default=None,
        help="Optional pool summary TSV output path.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    pool_collapsed_fastas(
        pool_name=args.pool_name,
        fasta_paths=args.fastas,
        output_fasta_path=args.output_fasta,
        stats_tsv_path=args.stats_tsv,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
