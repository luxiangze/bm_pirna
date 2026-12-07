#!/usr/bin/env python3
"""Quantify mature piRNA cluster levels directly from sorted weighted ELAND3 maps.

Performs an exact single-pass O(N) sweep-line quantification over coordinate-sorted
``*.weighted.eland3.map[.gz]`` files against ``master_pirna_clusters.stranded.gtf``.
Produces unique (``hits == 1``), fractional (``reads / hits``), and proTRAC
reallocated (column 9) counts, SilkBase-genome-mapped RPM, non-piRNA-anchored
(miRNA/siRNA-like) RPM to avoid compositional collapse in core piRNA KOs, and
per-cluster 1U/10A nucleotide bias statistics.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from dataclasses import dataclass
import gzip
import logging
from pathlib import Path
import re
import sys

LOGGER = logging.getLogger("quantify_smrna_clusters")

_ATTR_RE = re.compile(r'(\w+)\s+"([^"]+)"')


@dataclass(frozen=True)
class StrandedFeature:
    """Single stranded cluster or bidirectional arm feature parsed from GTF."""

    feature_id: str
    parent_cluster_id: str
    chrom: str
    start: int
    end: int
    strand: str


def parse_stranded_gtf(gtf_path: Path) -> list[StrandedFeature]:
    """Parse exon features from ``master_pirna_clusters.stranded.gtf``."""
    if not gtf_path.is_file():
        raise FileNotFoundError(f"Stranded GTF not found: {gtf_path}")

    features: list[StrandedFeature] = []
    with gtf_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "exon":
                continue
            attrs = dict(_ATTR_RE.findall(parts[8]))
            fid = attrs.get("gene_id")
            if not fid:
                raise ValueError(f"Missing gene_id attribute in GTF line: {line[:120]}")
            parent_id = attrs.get("parent_cluster_id", fid)
            features.append(
                StrandedFeature(
                    feature_id=fid,
                    parent_cluster_id=parent_id,
                    chrom=parts[0],
                    start=int(parts[3]),
                    end=int(parts[4]),
                    strand=parts[6],
                )
            )
    if not features:
        raise ValueError(f"No exon features found in {gtf_path}")
    return features


def _open_maybe_gz(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="ascii", errors="strict")
    return path.open("r", encoding="ascii", errors="strict")


def quantify_smrna_clusters(
    sample: str,
    weighted_map_path: Path,
    stranded_gtf_path: Path,
    mapping_stats_path: Path,
    output_tsv_path: Path,
    pimin: int = 24,
    pimax: int = 31,
) -> dict[str, float | int | str]:
    """Quantify mature piRNA cluster metrics in one streaming pass over weighted ELAND3."""
    if not weighted_map_path.is_file():
        raise FileNotFoundError(f"Weighted ELAND3 map not found: {weighted_map_path}")
    if not mapping_stats_path.is_file():
        raise FileNotFoundError(f"Mapping stats TSV not found: {mapping_stats_path}")

    with mapping_stats_path.open("r", encoding="utf-8", newline="") as fh:
        ms_row = next(csv.DictReader(fh, delimiter="\t"))
    mapped_reads = int(ms_row["mapped_reads"])
    mapped_24_31_reads = int(ms_row["mapped_24_31_reads"])
    mapped_non_pirna_reads = max(1, mapped_reads - mapped_24_31_reads)

    features = parse_stranded_gtf(stranded_gtf_path)
    n_feat = len(features)

    # Index features by (chrom, strand) sorted by (start, end).
    by_chrom_strand: dict[tuple[str, str], list[tuple[int, int, int]]] = defaultdict(list)
    for idx, feat in enumerate(features):
        by_chrom_strand[(feat.chrom, feat.strand)].append((feat.start, feat.end, idx))
    for key in by_chrom_strand:
        by_chrom_strand[key].sort(key=lambda x: (x[0], x[1]))

    # Sweep-line cursor per (chrom, strand)
    ptrs: dict[tuple[str, str], int] = {k: 0 for k in by_chrom_strand}

    uniq_24_31 = [0.0] * n_feat
    frac_24_31 = [0.0] * n_feat
    realloc_24_31 = [0.0] * n_feat
    realloc_all = [0.0] * n_feat
    realloc_1u = [0.0] * n_feat
    realloc_10a = [0.0] * n_feat

    prev_chrom = ""
    prev_pos = -1

    with _open_maybe_gz(weighted_map_path) as fh:
        for line_num, raw_line in enumerate(fh, start=1):
            line = raw_line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                raise ValueError(
                    f"Expected >=9 columns in weighted ELAND3 {weighted_map_path} L{line_num}"
                )
            chrom = parts[0]
            pos = int(parts[1])
            if chrom == prev_chrom and pos < prev_pos:
                raise ValueError(
                    f"Weighted map is not coordinate-sorted on {chrom}: {pos} < {prev_pos}"
                )
            if chrom != prev_chrom:
                prev_chrom = chrom
            prev_pos = pos

            strand = parts[6]
            key_exact = (chrom, strand)
            key_dot = (chrom, ".")
            cand_keys: tuple[tuple[str, str], ...]
            has_exact = key_exact in by_chrom_strand
            has_dot = key_dot in by_chrom_strand
            if not has_exact and not has_dot:
                continue
            cand_keys = (key_exact, key_dot) if (has_exact and has_dot) else (
                (key_exact,) if has_exact else (key_dot,)
            )

            orig_seq = parts[4]
            slen = len(orig_seq)
            hit_end = pos + slen - 1

            matched_indices: list[int] = []
            for key in cand_keys:
                flist = by_chrom_strand[key]
                p = ptrs[key]
                flen = len(flist)
                while p < flen and flist[p][1] < pos:
                    p += 1
                ptrs[key] = p
                j = p
                while j < flen and flist[j][0] <= hit_end:
                    if flist[j][1] >= pos:
                        matched_indices.append(flist[j][2])
                    j += 1

            if not matched_indices:
                continue

            reads = float(parts[3])
            hits = int(parts[7])
            alloc = float(parts[8])
            is_pi = pimin <= slen <= pimax
            is_1u = is_pi and (orig_seq[0] == "T" or orig_seq[0] == "U")
            is_10a = is_pi and slen >= 10 and orig_seq[9] == "A"
            frac_val = reads / hits if hits > 0 else 0.0
            uniq_val = reads if hits == 1 else 0.0

            # If a read bridges two adjacent features (rare), divide equally to conserve counts.
            n_m = len(matched_indices)
            scale = 1.0 if n_m == 1 else 1.0 / n_m
            alloc_s = alloc * scale
            frac_s = frac_val * scale
            uniq_s = uniq_val * scale

            for idx in matched_indices:
                realloc_all[idx] += alloc_s
                if is_pi:
                    realloc_24_31[idx] += alloc_s
                    frac_24_31[idx] += frac_s
                    uniq_24_31[idx] += uniq_s
                    if is_1u:
                        realloc_1u[idx] += alloc_s
                    if is_10a:
                        realloc_10a[idx] += alloc_s

    scale_mapped_all = 1_000_000.0 / max(1, mapped_reads)
    scale_mapped_24_31 = 1_000_000.0 / max(1, mapped_24_31_reads)
    scale_non_pirna = 1_000_000.0 / mapped_non_pirna_reads

    output_tsv_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "sample",
        "feature_id",
        "parent_cluster_id",
        "chrom",
        "start",
        "end",
        "strand",
        "length_bp",
        "mapped_reads",
        "mapped_24_31_reads",
        "mapped_non_pirna_reads",
        "unique_reads_24_31",
        "fractional_reads_24_31",
        "reallocated_reads_24_31",
        "reallocated_reads_all",
        "unique_rpm_mapped",
        "fractional_rpm_mapped",
        "reallocated_rpm_mapped",
        "reallocated_rpm_non_pirna",
        "reallocated_rpm_24_31",
        "pct_1U_24_31",
        "pct_10A_24_31",
        "pct_24_31_of_all",
    ]
    with output_tsv_path.open("w", encoding="utf-8", newline="") as out_fh:
        writer = csv.DictWriter(out_fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for idx, feat in enumerate(features):
            r_pi = realloc_24_31[idx]
            r_all = realloc_all[idx]
            pct_1u = 100.0 * realloc_1u[idx] / r_pi if r_pi > 0 else 0.0
            pct_10a = 100.0 * realloc_10a[idx] / r_pi if r_pi > 0 else 0.0
            pct_pi = 100.0 * r_pi / r_all if r_all > 0 else 0.0
            writer.writerow(
                {
                    "sample": sample,
                    "feature_id": feat.feature_id,
                    "parent_cluster_id": feat.parent_cluster_id,
                    "chrom": feat.chrom,
                    "start": feat.start,
                    "end": feat.end,
                    "strand": feat.strand,
                    "length_bp": feat.end - feat.start + 1,
                    "mapped_reads": mapped_reads,
                    "mapped_24_31_reads": mapped_24_31_reads,
                    "mapped_non_pirna_reads": mapped_non_pirna_reads,
                    "unique_reads_24_31": round(uniq_24_31[idx], 4),
                    "fractional_reads_24_31": round(frac_24_31[idx], 4),
                    "reallocated_reads_24_31": round(r_pi, 4),
                    "reallocated_reads_all": round(r_all, 4),
                    "unique_rpm_mapped": round(uniq_24_31[idx] * scale_mapped_all, 4),
                    "fractional_rpm_mapped": round(frac_24_31[idx] * scale_mapped_all, 4),
                    "reallocated_rpm_mapped": round(r_pi * scale_mapped_all, 4),
                    "reallocated_rpm_non_pirna": round(r_pi * scale_non_pirna, 4),
                    "reallocated_rpm_24_31": round(r_pi * scale_mapped_24_31, 4),
                    "pct_1U_24_31": round(pct_1u, 2),
                    "pct_10A_24_31": round(pct_10a, 2),
                    "pct_24_31_of_all": round(pct_pi, 2),
                }
            )

    tot_pi = sum(realloc_24_31)
    LOGGER.info(
        "Quantified %s across %d stranded features: total reallocated 24-31nt=%.1f (%.2f%% of mapped 24-31nt).",
        sample,
        n_feat,
        tot_pi,
        100.0 * tot_pi / max(1, mapped_24_31_reads),
    )
    return {
        "sample": sample,
        "n_features": n_feat,
        "total_reallocated_24_31": tot_pi,
        "total_unique_24_31": sum(uniq_24_31),
        "mapped_reads": mapped_reads,
        "mapped_24_31_reads": mapped_24_31_reads,
    }


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Quantify mature piRNA cluster levels from sorted weighted ELAND3 maps."
    )
    parser.add_argument("--sample", required=True, help="Sample identifier.")
    parser.add_argument(
        "--weighted-map",
        type=Path,
        required=True,
        help="Coordinate-sorted weighted ELAND3 map (.map or .map.gz).",
    )
    parser.add_argument(
        "--stranded-gtf",
        type=Path,
        required=True,
        help="Master stranded GTF (master_pirna_clusters.stranded.gtf).",
    )
    parser.add_argument(
        "--mapping-stats",
        type=Path,
        required=True,
        help="Sample mapping_stats.tsv from bowtie_to_eland3.py.",
    )
    parser.add_argument("--output-tsv", type=Path, required=True, help="Output quantification TSV.")
    parser.add_argument("--pimin", type=int, default=24)
    parser.add_argument("--pimax", type=int, default=31)
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    quantify_smrna_clusters(
        sample=args.sample,
        weighted_map_path=args.weighted_map,
        stranded_gtf_path=args.stranded_gtf,
        mapping_stats_path=args.mapping_stats,
        output_tsv_path=args.output_tsv,
        pimin=args.pimin,
        pimax=args.pimax,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
