#!/usr/bin/env python3
"""Exact O(H) memory-efficient replacement for Rosenkranz reallocate.pl v1.1.

Reallocates read counts of multi-mapping small RNA sequences across their
genomic hits proportionally to local uniquely mapping (hits == 1) transcription
density within ``+/- perimeter`` bp evaluated on a ``resolution`` bp bin grid.

Input ELAND3 .map MUST be coordinate-sorted (``LC_ALL=C sort -k1,1 -k2,2n``).
Output adds columns 8 (genomic hit count) and 9 (allocated locus reads), matching
``reallocate.pl v1.1`` and ``proTRAC_2.4.3.pl`` ``@d == 9`` expectations.
"""

from __future__ import annotations

import argparse
from array import array
import csv
import logging
from pathlib import Path
import sys

import numpy as np

LOGGER = logging.getLogger("reallocate_eland3")


def _weight_kernel(dist: np.ndarray, perimeter: int, shape: str) -> np.ndarray:
    """Compute distance weights matching ``reallocate.pl`` v1.1 formulas."""
    if shape == "b":
        # Algebraically identical to reallocate.pl L138:
        # 1 - ((cos(((orbit - dist) / orbit) * pi) + 1) / 2)
        return 0.5 * (1.0 + np.cos(np.pi * (dist / float(perimeter))))
    if shape == "e":
        return ((float(perimeter) - dist) / float(perimeter)) ** 2
    if shape == "l":
        return (float(perimeter) - dist) / float(perimeter)
    if shape == "n":
        return np.ones_like(dist, dtype=np.float64)
    raise ValueError(f"Unsupported shape {shape!r}; expected one of 'b', 'e', 'l', 'n'.")


def _score_chrom_strand(
    unique_pos: np.ndarray,
    unique_reads: np.ndarray,
    multi_bins: np.ndarray,
    max_bin: int,
    perimeter: int,
    resolution: int,
    shape: str,
) -> np.ndarray:
    """Evaluate local unique-read density at multi-mapper bin centers."""
    scores = np.zeros(max_bin + 1, dtype=np.float64)
    if unique_pos.size == 0 or multi_bins.size == 0:
        return scores

    half_res = resolution // 2
    centers = multi_bins.astype(np.int64) * resolution + half_res
    left_idxs = np.searchsorted(unique_pos, centers - perimeter, side="left")
    right_idxs = np.searchsorted(unique_pos, centers + perimeter, side="right")

    for bin_idx, center, lo, hi in zip(multi_bins, centers, left_idxs, right_idxs):
        if hi <= lo:
            continue
        dists = np.abs(unique_pos[lo:hi] - center)
        weights = _weight_kernel(dists, perimeter, shape)
        scores[int(bin_idx)] = float(np.dot(unique_reads[lo:hi], weights))

    return scores


def reallocate_eland3(
    input_map: Path,
    output_map: Path,
    *,
    perimeter: int = 10000,
    resolution: int = 1000,
    shape: str = "b",
    cutoff: float = 0.0,
    stats_tsv: Path | None = None,
) -> dict[str, int | float | str]:
    """Reallocate multi-mapping ELAND3 hits in 3 linear passes."""
    if not input_map.is_file():
        raise FileNotFoundError(f"Input ELAND3 map not found: {input_map}")
    if perimeter <= 0 or resolution <= 0 or resolution >= perimeter:
        raise ValueError(
            f"Require 0 < resolution ({resolution}) < perimeter ({perimeter})."
        )
    if shape not in {"b", "e", "l", "n"}:
        raise ValueError(f"Invalid weighting shape {shape!r}; expected b/e/l/n.")

    # Pass 1: count genomic hits and read counts per unique read sequence (col 4),
    # and record max coordinate per chromosome.
    seq_to_id: dict[str, int] = {}
    hits_arr = array("I")
    reads_arr = array("I")
    chrom_max_pos: dict[str, int] = {}
    total_input_hits = 0

    with input_map.open("r", encoding="ascii") as fh:
        for line in fh:
            if not line or line.startswith(("trans_id", "#")):
                continue
            parts = line.rstrip("\r\n").split("\t")
            chrom = parts[0]
            pos = int(parts[1])
            reads = int(parts[3])
            seq = parts[4]
            total_input_hits += 1

            seq_id = seq_to_id.get(seq)
            if seq_id is None:
                seq_id = len(hits_arr)
                seq_to_id[seq] = seq_id
                hits_arr.append(1)
                reads_arr.append(reads)
            else:
                hits_arr[seq_id] += 1

            prev_max = chrom_max_pos.get(chrom, 0)
            if pos > prev_max:
                chrom_max_pos[chrom] = pos

    if total_input_hits == 0:
        raise ValueError(f"Input ELAND3 map contains no alignments: {input_map}")

    hits_np = np.frombuffer(hits_arr, dtype=np.uint32)
    reads_np = np.frombuffer(reads_arr, dtype=np.uint32)
    n_unique_seqs = len(seq_to_id)
    total_scores = np.zeros(n_unique_seqs, dtype=np.float64)

    # Free chrom max helper dict? Small; instead store compact float64 grids per (chrom, strand).
    score_grids: dict[tuple[str, str], np.ndarray] = {}

    # Pass 2: stream chromosome-by-chromosome (input must be chrom+pos sorted).
    def _flush_chromosome(
        chrom: str,
        uniq_pos_by_s: dict[str, list[int]],
        uniq_reads_by_s: dict[str, list[int]],
        multi_pos_by_s: dict[str, list[int]],
        multi_sids_by_s: dict[str, list[int]],
    ) -> None:
        max_bin = chrom_max_pos[chrom] // resolution
        for strand in ("+", "-"):
            m_pos_list = multi_pos_by_s[strand]
            if not m_pos_list:
                continue
            m_pos_arr = np.asarray(m_pos_list, dtype=np.int64)
            m_bins = m_pos_arr // resolution
            unique_bins = np.unique(m_bins)

            u_pos_arr = np.asarray(uniq_pos_by_s[strand], dtype=np.int64)
            u_reads_arr = np.asarray(uniq_reads_by_s[strand], dtype=np.float64)
            grid = _score_chrom_strand(
                u_pos_arr,
                u_reads_arr,
                unique_bins,
                max_bin,
                perimeter,
                resolution,
                shape,
            )
            score_grids[(chrom, strand)] = grid

            m_sids_arr = np.asarray(multi_sids_by_s[strand], dtype=np.int64)
            np.add.at(total_scores, m_sids_arr, grid[m_bins])

    current_chrom: str | None = None
    uniq_pos_by_s: dict[str, list[int]] = {"+": [], "-": []}
    uniq_reads_by_s: dict[str, list[int]] = {"+": [], "-": []}
    multi_pos_by_s: dict[str, list[int]] = {"+": [], "-": []}
    multi_sids_by_s: dict[str, list[int]] = {"+": [], "-": []}
    seen_chroms: set[str] = set()

    with input_map.open("r", encoding="ascii") as fh:
        for line in fh:
            if not line or line.startswith(("trans_id", "#")):
                continue
            parts = line.rstrip("\r\n").split("\t")
            chrom = parts[0]
            pos = int(parts[1])
            seq = parts[4]
            strand = parts[6]
            seq_id = seq_to_id[seq]

            if chrom != current_chrom:
                if current_chrom is not None:
                    seen_chroms.add(current_chrom)
                    _flush_chromosome(
                        current_chrom,
                        uniq_pos_by_s,
                        uniq_reads_by_s,
                        multi_pos_by_s,
                        multi_sids_by_s,
                    )
                if chrom in seen_chroms:
                    raise ValueError(
                        f"Input ELAND3 map is not grouped/sorted by chromosome ({chrom} repeated): {input_map}"
                    )
                current_chrom = chrom
                uniq_pos_by_s = {"+": [], "-": []}
                uniq_reads_by_s = {"+": [], "-": []}
                multi_pos_by_s = {"+": [], "-": []}
                multi_sids_by_s = {"+": [], "-": []}

            if hits_np[seq_id] == 1:
                uniq_pos_by_s[strand].append(pos)
                uniq_reads_by_s[strand].append(int(reads_np[seq_id]))
            else:
                multi_pos_by_s[strand].append(pos)
                multi_sids_by_s[strand].append(seq_id)

    if current_chrom is not None:
        _flush_chromosome(
            current_chrom,
            uniq_pos_by_s,
            uniq_reads_by_s,
            multi_pos_by_s,
            multi_sids_by_s,
        )

    # Pass 3: stream and write 9-column weighted ELAND3 output.
    output_map.parent.mkdir(parents=True, exist_ok=True)
    emitted_hits = 0
    emitted_unique_hits = 0
    emitted_multi_hits = 0
    dropped_multi_hits = 0

    with (
        input_map.open("r", encoding="ascii") as in_fh,
        output_map.open("w", encoding="ascii") as out_fh,
    ):
        for raw_line in in_fh:
            if not raw_line.strip():
                continue
            if raw_line.startswith(("trans_id", "#")):
                out_fh.write(raw_line)
                continue
            stripped = raw_line.rstrip("\r\n")
            parts = stripped.split("\t")
            chrom = parts[0]
            pos = int(parts[1])
            reads_str = parts[3]
            seq = parts[4]
            strand = parts[6]

            seq_id = seq_to_id[seq]
            hit_cnt = int(hits_np[seq_id])
            if hit_cnt == 1:
                out_fh.write(f"{stripped}\t1\t{reads_str}\n")
                emitted_hits += 1
                emitted_unique_hits += 1
            else:
                seq_reads = float(reads_np[seq_id])
                tot = float(total_scores[seq_id])
                if tot > 0.0:
                    local_score = float(score_grids[(chrom, strand)][pos // resolution])
                    alloc = seq_reads * (local_score / tot)
                else:
                    alloc = seq_reads / float(hit_cnt)
                if alloc > cutoff:
                    out_fh.write(f"{stripped}\t{hit_cnt}\t{alloc:.8g}\n")
                    emitted_hits += 1
                    emitted_multi_hits += 1
                else:
                    dropped_multi_hits += 1

    stats: dict[str, int | float | str] = {
        "input_hits": total_input_hits,
        "unique_sequences": n_unique_seqs,
        "output_hits": emitted_hits,
        "output_unique_mapper_hits": emitted_unique_hits,
        "output_multi_mapper_hits": emitted_multi_hits,
        "dropped_multi_mapper_hits": dropped_multi_hits,
        "retention_pct": round(100.0 * emitted_hits / total_input_hits, 3),
    }

    if stats_tsv is not None:
        stats_tsv.parent.mkdir(parents=True, exist_ok=True)
        with stats_tsv.open("w", encoding="utf-8", newline="") as sfh:
            writer = csv.DictWriter(sfh, fieldnames=list(stats.keys()), delimiter="\t")
            writer.writeheader()
            writer.writerow(stats)

    LOGGER.info(
        "Reallocated %s: %d -> %d hits (unique=%d, multi_kept=%d, multi_dropped=%d, %.2f%% retained).",
        input_map.name,
        total_input_hits,
        emitted_hits,
        emitted_unique_hits,
        emitted_multi_hits,
        dropped_multi_hits,
        stats["retention_pct"],
    )
    return stats


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Fast exact NumPy/Python implementation of Rosenkranz reallocate.pl."
    )
    parser.add_argument("--input-map", type=Path, required=True, help="Sorted 7-col ELAND3 .map.")
    parser.add_argument("--output-map", type=Path, required=True, help="Output 9-col weighted .map.")
    parser.add_argument("--perimeter", type=int, default=10000, help="Perimeter bp (default: 10000).")
    parser.add_argument("--resolution", type=int, default=1000, help="Bin resolution bp (default: 1000).")
    parser.add_argument(
        "--shape",
        default="b",
        choices=["b", "e", "l", "n"],
        help="Distance weight shape (default: b).",
    )
    parser.add_argument("--cutoff", type=float, default=0.0, help="Min allocated reads cutoff (default: 0).")
    parser.add_argument("--stats-tsv", type=Path, default=None, help="Optional summary stats TSV path.")
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    reallocate_eland3(
        input_map=args.input_map,
        output_map=args.output_map,
        perimeter=args.perimeter,
        resolution=args.resolution,
        shape=args.shape,
        cutoff=args.cutoff,
        stats_tsv=args.stats_tsv,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
