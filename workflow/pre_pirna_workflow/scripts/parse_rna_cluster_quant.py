#!/usr/bin/env python3
"""Parse featureCounts (Unique & Fractional) and STAR Log.final.out for RNA precursor quantification."""

from __future__ import annotations

import argparse
import csv
import logging
from pathlib import Path
import re
import sys

LOGGER = logging.getLogger("parse_rna_cluster_quant")

_STAR_UNIQ_RE = re.compile(r"Uniquely mapped reads number\s*\|\s*(\d+)")
_STAR_MULTI_RE = re.compile(r"Number of reads mapped to multiple loci\s*\|\s*(\d+)")
_STAR_INPUT_RE = re.compile(r"Number of input reads\s*\|\s*(\d+)")


def parse_star_log_final(log_path: Path) -> tuple[int, int, int]:
    """Extract ``(input_pairs, unique_mapped_pairs, multi_mapped_pairs)`` from STAR ``Log.final.out``."""
    if not log_path.is_file():
        raise FileNotFoundError(f"STAR Log.final.out not found: {log_path}")
    text = log_path.read_text(encoding="utf-8", errors="replace")
    m_in = _STAR_INPUT_RE.search(text)
    m_uniq = _STAR_UNIQ_RE.search(text)
    m_multi = _STAR_MULTI_RE.search(text)
    if not (m_in and m_uniq and m_multi):
        raise ValueError(f"Could not parse required mapped-read counts from {log_path}")
    return int(m_in.group(1)), int(m_uniq.group(1)), int(m_multi.group(1))


def parse_featurecounts_table(fc_path: Path) -> dict[str, tuple[int, float]]:
    """Parse ``featureCounts`` output into ``{gene_id: (length_bp, count)}``."""
    if not fc_path.is_file():
        raise FileNotFoundError(f"featureCounts table not found: {fc_path}")
    out: dict[str, tuple[int, float]] = {}
    with fc_path.open("r", encoding="utf-8", errors="replace") as fh:
        header_seen = False
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if not header_seen:
                header_seen = True
                continue
            if len(parts) < 7:
                continue
            out[parts[0]] = (int(parts[5]), float(parts[6]))
    return out


def merge_rna_quant_sample(
    sample_id: str,
    rna_sample: str,
    unique_fc_path: Path,
    frac_fc_path: Path,
    star_log_path: Path,
    output_tsv_path: Path,
) -> dict[str, float | int | str]:
    """Combine Unique & Fractional RNA-seq featureCounts with STAR library-size CPM/RPKM."""
    input_pairs, uniq_lib, multi_lib = parse_star_log_final(star_log_path)
    total_mapped_lib = max(1, uniq_lib + multi_lib)
    uniq_lib_safe = max(1, uniq_lib)

    uniq_counts = parse_featurecounts_table(unique_fc_path)
    frac_counts = parse_featurecounts_table(frac_fc_path)

    locus_ids = list(frac_counts.keys())
    output_tsv_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "sample_id",
        "rna_sample",
        "unstranded_locus_id",
        "length_bp",
        "rna_input_pairs",
        "rna_lib_unique_pairs",
        "rna_lib_total_mapped_pairs",
        "rna_unique_pairs",
        "rna_frac_pairs",
        "rna_unique_cpm",
        "rna_frac_cpm",
        "rna_unique_rpkm",
        "rna_frac_rpkm",
    ]
    with output_tsv_path.open("w", encoding="utf-8", newline="") as out_fh:
        writer = csv.DictWriter(out_fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for lid in locus_ids:
            length_bp, f_cnt = frac_counts[lid]
            _, u_cnt = uniq_counts.get(lid, (length_bp, 0.0))
            u_cpm = u_cnt * 1_000_000.0 / uniq_lib_safe
            f_cpm = f_cnt * 1_000_000.0 / total_mapped_lib
            len_kb = max(0.001, length_bp / 1000.0)
            writer.writerow(
                {
                    "sample_id": sample_id,
                    "rna_sample": rna_sample,
                    "unstranded_locus_id": lid,
                    "length_bp": length_bp,
                    "rna_input_pairs": input_pairs,
                    "rna_lib_unique_pairs": uniq_lib,
                    "rna_lib_total_mapped_pairs": total_mapped_lib,
                    "rna_unique_pairs": round(u_cnt, 4),
                    "rna_frac_pairs": round(f_cnt, 4),
                    "rna_unique_cpm": round(u_cpm, 4),
                    "rna_frac_cpm": round(f_cpm, 4),
                    "rna_unique_rpkm": round(u_cpm / len_kb, 4),
                    "rna_frac_rpkm": round(f_cpm / len_kb, 4),
                }
            )

    tot_frac = sum(v[1] for v in frac_counts.values())
    LOGGER.info(
        "Parsed RNA precursor counts for %s (%s): %d loci, total frac pairs=%.1f / %d mapped pairs.",
        sample_id,
        rna_sample,
        len(locus_ids),
        tot_frac,
        total_mapped_lib,
    )
    return {
        "sample_id": sample_id,
        "n_loci": len(locus_ids),
        "total_frac_pairs": tot_frac,
        "total_mapped_pairs": total_mapped_lib,
    }


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Merge featureCounts Unique/Fractional RNA cluster counts with STAR Log.final.out."
    )
    parser.add_argument("--sample-id", required=True, help="Unified manifest sample_id.")
    parser.add_argument("--rna-sample", required=True, help="RNA-seq sample directory name.")
    parser.add_argument("--unique-fc", type=Path, required=True, help="Unique featureCounts file.")
    parser.add_argument("--frac-fc", type=Path, required=True, help="Fractional featureCounts file.")
    parser.add_argument("--star-log", type=Path, required=True, help="STAR Log.final.out path.")
    parser.add_argument("--output-tsv", type=Path, required=True, help="Output merged RNA TSV.")
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    merge_rna_quant_sample(
        sample_id=args.sample_id,
        rna_sample=args.rna_sample,
        unique_fc_path=args.unique_fc,
        frac_fc_path=args.frac_fc,
        star_log_path=args.star_log,
        output_tsv_path=args.output_tsv,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
