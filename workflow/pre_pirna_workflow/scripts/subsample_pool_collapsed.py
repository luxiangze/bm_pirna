#!/usr/bin/env python3
"""Deterministically subsample collapsed FASTAs to equal read depth and pool them.

Uses NumPy's exact multivariate hypergeometric sampler (sampling without
replacement from each replicate's sequence-count distribution) with a fixed
random seed so deep WT replicates (e.g., ``WT_rep12`` at 42.6M reads) do not
dominate the pooled proTRAC read-density threshold.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import gzip
import logging
from pathlib import Path
import sys

import numpy as np

LOGGER = logging.getLogger("subsample_pool_collapsed")


def _open_maybe_gz(path: Path):
    if path.suffix == ".gz" or path.name.endswith(".fa.gz") or path.name.endswith(".fasta.gz"):
        return gzip.open(path, "rt", encoding="ascii", errors="strict")
    return path.open("r", encoding="ascii", errors="strict")


def _read_collapsed_fasta(path: Path) -> tuple[list[str], np.ndarray]:
    """Read a ``>id|count`` collapsed FASTA into aligned sequence and count arrays."""
    if not path.is_file():
        raise FileNotFoundError(f"Collapsed FASTA not found: {path}")
    seqs: list[str] = []
    counts: list[int] = []
    with _open_maybe_gz(path) as fh:
        for raw_hdr in fh:
            hdr = raw_hdr.strip()
            if not hdr:
                continue
            if not hdr.startswith(">") or "|" not in hdr:
                raise ValueError(f"Expected '>id|count' FASTA header in {path}, got {hdr!r}")
            _, cnt_str = hdr[1:].split("|", 1)
            seq = fh.readline().strip().upper().replace("U", "T")
            if not seq:
                raise ValueError(f"Missing sequence after {hdr!r} in {path}")
            cnt = int(cnt_str)
            if cnt <= 0:
                continue
            seqs.append(seq)
            counts.append(cnt)
    return seqs, np.asarray(counts, dtype=np.int64)


def subsample_and_pool_collapsed(
    pool_name: str,
    fasta_paths: list[Path],
    output_fasta_path: Path,
    reads_per_sample: int | None = None,
    seed: int = 42,
    stats_tsv_path: Path | None = None,
) -> dict[str, int | str]:
    """Subsample each collapsed FASTA without replacement to equal depth and merge."""
    if not fasta_paths:
        raise ValueError("At least one input collapsed FASTA is required.")

    ordered_paths = sorted(fasta_paths, key=lambda p: p.name)
    loaded: list[tuple[Path, list[str], np.ndarray, int]] = []
    for path in ordered_paths:
        seqs, counts = _read_collapsed_fasta(path)
        total = int(counts.sum())
        if total <= 0:
            raise ValueError(f"Input collapsed FASTA has 0 reads: {path}")
        loaded.append((path, seqs, counts, total))

    min_total = min(item[3] for item in loaded)
    target_reads = min_total if reads_per_sample is None or reads_per_sample <= 0 else reads_per_sample
    if target_reads > min_total:
        raise ValueError(
            f"Requested reads_per_sample={target_reads} exceeds smallest input ({min_total})."
        )

    rng = np.random.default_rng(seed)
    merged: Counter[str] = Counter()

    for path, seqs, counts, total in loaded:
        if total == target_reads:
            drawn = counts
        else:
            drawn = rng.multivariate_hypergeometric(counts, target_reads, method="marginals")
        nz_indices = np.flatnonzero(drawn)
        for idx in nz_indices:
            merged[seqs[int(idx)]] += int(drawn[int(idx)])
        LOGGER.info(
            "Subsampled %s: %d -> %d reads (%d unique kept, seed=%d).",
            path.name,
            total,
            int(drawn.sum()),
            int(nz_indices.size),
            seed,
        )

    ordered = sorted(merged.items(), key=lambda kv: (-kv[1], kv[0]))
    total_reads = 0
    reads_24_31 = 0
    unique_24_31 = 0
    min_len = sys.maxsize
    max_len = 0

    output_fasta_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(output_fasta_path, "wt", encoding="ascii") as out_fh:
        for idx, (seq, cnt) in enumerate(ordered, start=1):
            out_fh.write(f">s{idx}|{cnt}\n{seq}\n")
            total_reads += cnt
            slen = len(seq)
            if slen < min_len:
                min_len = slen
            if slen > max_len:
                max_len = slen
            if 24 <= slen <= 31:
                reads_24_31 += cnt
                unique_24_31 += 1

    stats: dict[str, int | str] = {
        "sample": pool_name,
        "n_member_samples": len(loaded),
        "reads_per_sample": target_reads,
        "seed": seed,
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
        "Equal-depth pool %s (%d samples x %d reads): %d total reads, %d unique (24-31nt=%d).",
        pool_name,
        len(loaded),
        target_reads,
        total_reads,
        len(ordered),
        reads_24_31,
    )
    return stats


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Deterministically subsample collapsed FASTAs to equal depth and pool."
    )
    parser.add_argument("--pool-name", required=True, help="Output pool name.")
    parser.add_argument(
        "--fastas",
        type=Path,
        nargs="+",
        required=True,
        help="Input collapsed FASTA(.gz) files.",
    )
    parser.add_argument(
        "--reads-per-sample",
        type=int,
        default=0,
        help="Target reads per sample (0 = use minimum total reads across inputs).",
    )
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42).")
    parser.add_argument("--output-fasta", type=Path, required=True, help="Output .fa.gz path.")
    parser.add_argument("--stats-tsv", type=Path, default=None, help="Optional stats TSV path.")
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    subsample_and_pool_collapsed(
        pool_name=args.pool_name,
        fasta_paths=args.fastas,
        output_fasta_path=args.output_fasta,
        reads_per_sample=args.reads_per_sample if args.reads_per_sample > 0 else None,
        seed=args.seed,
        stats_tsv_path=args.stats_tsv,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
