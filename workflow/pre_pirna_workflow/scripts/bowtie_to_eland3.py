#!/usr/bin/env python3
"""Align collapsed small-RNA FASTA with Bowtie1 and emit sorted ELAND3 .map.

Key guarantees required by ``reallocate.pl`` and ``proTRAC_2.4.3.pl``:
1. Bowtie prints 0-based coordinates in column 3; ELAND3 requires 1-based coordinates.
2. For reverse-strand (``-``) hits, Bowtie prints the genomic-strand (reverse-complemented)
   sequence in column 4, whereas ``proTRAC_2.4.3.pl`` evaluates 1U/10A directly on
   ELAND3 column 4. Therefore ELAND3 column 4 MUST store the original 5'->3' RNA
   read sequence (reverse-complemented back when ``strand == '-'``).
3. Both ``reallocate.pl`` and ``proTRAC_2.4.3.pl`` require hits sorted lexicographically
   by chromosome and numerically by 1-based start coordinate (``LC_ALL=C sort -k1,1 -k2,2n``).
"""

from __future__ import annotations

import argparse
from array import array
import csv
import gzip
import logging
import os
from pathlib import Path
import re
import subprocess
import sys

LOGGER = logging.getLogger("bowtie_to_eland3")
_RC_TABLE = str.maketrans("ATGCUNatgcun", "TACGANTACGAN")
_SUPPRESSED_RE = re.compile(r"#\s*reads with alignments suppressed due to -m:\s*(\d+)")


def reverse_complement(seq: str) -> str:
    """Return DNA reverse complement with U normalized to T."""
    return seq.translate(_RC_TABLE)[::-1]


def bowtie_line_to_eland3(line: str) -> tuple[str, int, int, str, int]:
    """Convert one Bowtie default alignment line into an ELAND3 line + metadata.

    Returns ``(eland3_line, seq_idx, count, orig_seq_len, hit_count_unused)``.
    """
    parts = line.rstrip("\r\n").split("\t")
    if len(parts) < 7:
        raise ValueError(f"Expected >= 7 Bowtie columns, got {len(parts)}: {line!r}")

    qname = parts[0]
    strand = parts[1]
    chrom = parts[2]
    pos_0based = int(parts[3])
    aligned_seq = parts[4].upper().replace("U", "T")
    mismatch_field = parts[7] if len(parts) >= 8 else ""

    if strand not in {"+", "-"}:
        raise ValueError(f"Unexpected Bowtie strand {strand!r} in line: {line!r}")
    if "|" not in qname or not qname.startswith("s"):
        raise ValueError(f"Expected collapsed read ID 's<idx>|<count>', got {qname!r}")

    idx_str, count_str = qname[1:].split("|", 1)
    seq_idx = int(idx_str)
    count = int(count_str)

    # Restore original 5'->3' read orientation because Bowtie outputs genomic (+) strand bases.
    orig_seq = reverse_complement(aligned_seq) if strand == "-" else aligned_seq
    pos_1based = pos_0based + 1
    mismatches = 0 if not mismatch_field else mismatch_field.count(",") + 1

    eland3_line = (
        f"{chrom}\t{pos_1based}\t{aligned_seq}\t{count}\t{orig_seq}\t{mismatches}\t{strand}\n"
    )
    return eland3_line, seq_idx, count, len(orig_seq), mismatches


def _scan_collapsed_fasta(collapsed_fasta: Path) -> tuple[int, int, int, int]:
    """Return ``(max_seq_idx, total_unique, total_reads, reads_24_31)``."""
    total_unique = 0
    total_reads = 0
    reads_24_31 = 0
    max_seq_idx = 0

    with gzip.open(collapsed_fasta, "rt", encoding="ascii", errors="strict") as fh:
        for header in fh:
            header = header.strip()
            if not header:
                continue
            seq = fh.readline().strip()
            if not header.startswith(">s") or "|" not in header:
                raise ValueError(f"Invalid collapsed FASTA header {header!r} in {collapsed_fasta}")
            idx_str, cnt_str = header[2:].split("|", 1)
            seq_idx = int(idx_str)
            cnt = int(cnt_str)
            if seq_idx > max_seq_idx:
                max_seq_idx = seq_idx
            total_unique += 1
            total_reads += cnt
            if 24 <= len(seq) <= 31:
                reads_24_31 += cnt

    if total_unique == 0:
        raise ValueError(f"Collapsed FASTA has no sequences: {collapsed_fasta}")
    return max_seq_idx, total_unique, total_reads, reads_24_31


def _percentile_sorted(sorted_vals: list[int], pct: float) -> float:
    if not sorted_vals:
        return 0.0
    pos = (len(sorted_vals) - 1) * (pct / 100.0)
    lo = int(pos)
    hi = min(lo + 1, len(sorted_vals) - 1)
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def align_and_convert(
    collapsed_fasta: Path,
    bowtie_index: str,
    sample: str,
    output_map_path: Path,
    stats_tsv_path: Path,
    *,
    threads: int = 8,
    mismatches: int = 1,
    max_hits_per_seq: int = 0,
    sort_mem: str = "2G",
    sort_parallel: int = 2,
    sort_tmp: Path | None = None,
) -> dict[str, int | float | str]:
    """Run Bowtie1 on collapsed FASTA and write coordinate-sorted ELAND3 .map."""
    if not collapsed_fasta.is_file():
        raise FileNotFoundError(f"Collapsed FASTA not found: {collapsed_fasta}")
    idx_first_part = Path(f"{bowtie_index}.1.ebwt")
    idx_large_part = Path(f"{bowtie_index}.1.ebwtl")
    if not idx_first_part.is_file() and not idx_large_part.is_file():
        raise FileNotFoundError(f"Bowtie1 index not found at prefix: {bowtie_index}")

    max_seq_idx, input_unique, input_reads, input_24_31_reads = _scan_collapsed_fasta(collapsed_fasta)
    # Compact arrays indexed by 1-based collapsed sequence index track exact mapped stats
    # even when multi-mapping sequences emit many genomic hit rows.
    hit_counts = array("I", [0]) * (max_seq_idx + 1)
    seq_counts = array("I", [0]) * (max_seq_idx + 1)
    seq_lens = array("H", [0]) * (max_seq_idx + 1)

    output_map_path.parent.mkdir(parents=True, exist_ok=True)
    stats_tsv_path.parent.mkdir(parents=True, exist_ok=True)

    bowtie_cmd = [
        "bowtie",
        "-p",
        str(threads),
        "-f",
        "-v",
        str(mismatches),
        "-a",
        "--best",
        "--strata",
    ]
    if max_hits_per_seq > 0:
        bowtie_cmd.extend(["-m", str(max_hits_per_seq)])
    bowtie_cmd.extend([bowtie_index, "-"])

    sort_cmd = [
        "sort",
        "--parallel",
        str(max(1, sort_parallel)),
        "-t",
        "\t",
        "-k1,1",
        "-k2,2n",
        "-S",
        sort_mem,
    ]
    if sort_tmp is not None:
        sort_tmp.mkdir(parents=True, exist_ok=True)
        sort_cmd.extend(["-T", str(sort_tmp)])
    sort_env = os.environ.copy()
    sort_env["LC_ALL"] = "C"

    total_genomic_hits = 0

    with (
        gzip.open(collapsed_fasta, "rb") as gz_in,
        output_map_path.open("wb") as map_out,
    ):
        bowtie_proc = subprocess.Popen(
            bowtie_cmd,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        sort_proc = subprocess.Popen(
            sort_cmd,
            stdin=subprocess.PIPE,
            stdout=map_out,
            stderr=subprocess.PIPE,
            env=sort_env,
        )
        assert bowtie_proc.stdin is not None
        assert bowtie_proc.stdout is not None
        assert sort_proc.stdin is not None

        # Feed decompressed FASTA to Bowtie in a background thread to avoid deadlocks when
        # Bowtie output pipe fills while FASTA is still being streamed.
        import threading

        feed_errors: list[BaseException] = []

        def _feed_fasta() -> None:
            try:
                while True:
                    chunk = gz_in.read(1024 * 1024)
                    if not chunk:
                        break
                    bowtie_proc.stdin.write(chunk)
                bowtie_proc.stdin.close()
            except BaseException as exc:  # pragma: no cover - defensive pipe handling
                feed_errors.append(exc)

        feeder = threading.Thread(target=_feed_fasta, daemon=True)
        feeder.start()

        try:
            for raw_line in iter(bowtie_proc.stdout.readline, b""):
                line_str = raw_line.decode("ascii")
                eland3_line, seq_idx, count, slen, _ = bowtie_line_to_eland3(line_str)
                sort_proc.stdin.write(eland3_line.encode("ascii"))
                total_genomic_hits += 1
                if seq_idx > max_seq_idx:
                    raise IndexError(f"Sequence index {seq_idx} exceeded scanned max {max_seq_idx}")
                hit_counts[seq_idx] += 1
                seq_counts[seq_idx] = count
                seq_lens[seq_idx] = slen
        finally:
            bowtie_proc.stdout.close()
            sort_proc.stdin.close()
            feeder.join()

        bowtie_stderr = bowtie_proc.stderr.read().decode("utf-8", errors="replace") if bowtie_proc.stderr else ""
        sort_stderr = sort_proc.stderr.read().decode("utf-8", errors="replace") if sort_proc.stderr else ""
        bowtie_rc = bowtie_proc.wait()
        sort_rc = sort_proc.wait()

        if feed_errors:
            raise RuntimeError(f"Failed feeding FASTA to Bowtie: {feed_errors[0]}") from feed_errors[0]
        if bowtie_rc != 0:
            raise RuntimeError(f"Bowtie failed (exit={bowtie_rc}): {bowtie_stderr}")
        if sort_rc != 0:
            raise RuntimeError(f"POSIX sort failed (exit={sort_rc}): {sort_stderr}")

    mapped_hit_dist: list[int] = []
    mapped_unique = 0
    mapped_reads = 0
    mapped_24_31_reads = 0
    unique_mapper_reads = 0
    n_seqs_gt_100 = 0
    n_seqs_gt_1000 = 0

    for idx in range(1, max_seq_idx + 1):
        hc = hit_counts[idx]
        if hc > 0:
            cnt = seq_counts[idx]
            mapped_unique += 1
            mapped_reads += cnt
            if 24 <= seq_lens[idx] <= 31:
                mapped_24_31_reads += cnt
            if hc == 1:
                unique_mapper_reads += cnt
            if hc > 100:
                n_seqs_gt_100 += 1
            if hc > 1000:
                n_seqs_gt_1000 += 1
            mapped_hit_dist.append(hc)

    if mapped_reads == 0:
        raise RuntimeError(f"Zero reads mapped to {bowtie_index} for sample {sample}.")

    m_sup = _SUPPRESSED_RE.search(bowtie_stderr)
    suppressed_unique = int(m_sup.group(1)) if m_sup else 0

    mapped_hit_dist.sort()
    stats: dict[str, int | float | str] = {
        "sample": sample,
        "bowtie_max_hits": max_hits_per_seq,
        "suppressed_multimap_unique_seqs": suppressed_unique,
        "input_reads": input_reads,
        "input_unique_seqs": input_unique,
        "input_24_31_reads": input_24_31_reads,
        "mapped_reads": mapped_reads,
        "mapped_unique_seqs": mapped_unique,
        "mapped_24_31_reads": mapped_24_31_reads,
        "unmapped_reads": input_reads - mapped_reads,
        "mapping_rate_pct": round(100.0 * mapped_reads / input_reads, 3),
        "unique_mapper_reads": unique_mapper_reads,
        "unique_mapper_pct_of_mapped": round(100.0 * unique_mapper_reads / mapped_reads, 3),
        "total_genomic_hits": total_genomic_hits,
        "max_hits_per_seq": mapped_hit_dist[-1],
        "p99_hits_per_seq": round(_percentile_sorted(mapped_hit_dist, 99.0), 2),
        "n_seqs_gt_100_hits": n_seqs_gt_100,
        "n_seqs_gt_1000_hits": n_seqs_gt_1000,
    }

    with stats_tsv_path.open("w", encoding="utf-8", newline="") as sfh:
        writer = csv.DictWriter(sfh, fieldnames=list(stats.keys()), delimiter="\t")
        writer.writeheader()
        writer.writerow(stats)

    LOGGER.info(
        "Mapped %s: %d/%d reads (%.2f%%), 24-31nt=%d, hits=%d, max_hits=%d, p99_hits=%.1f",
        sample,
        mapped_reads,
        input_reads,
        stats["mapping_rate_pct"],
        mapped_24_31_reads,
        total_genomic_hits,
        stats["max_hits_per_seq"],
        stats["p99_hits_per_seq"],
    )
    return stats


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Align collapsed FASTA via Bowtie1 (-v 1 -a --best --strata) and write sorted ELAND3 .map."
    )
    parser.add_argument("--collapsed-fasta", type=Path, required=True, help="Input collapsed .fa.gz")
    parser.add_argument("--bowtie-index", required=True, help="Bowtie1 index prefix")
    parser.add_argument("--sample", required=True, help="Sample identifier")
    parser.add_argument("--output-map", type=Path, required=True, help="Output sorted ELAND3 .map")
    parser.add_argument("--stats-tsv", type=Path, required=True, help="Output mapping stats TSV")
    parser.add_argument("--threads", type=int, default=8, help="Bowtie threads (default: 8)")
    parser.add_argument("--mismatches", type=int, default=1, help="Allowed mismatches -v (default: 1)")
    parser.add_argument(
        "--max-hits-per-seq",
        type=int,
        default=0,
        help="Optional Bowtie -m cap; 0 keeps all best-stratum hits (default: 0)",
    )
    parser.add_argument("--sort-mem", default="2G", help="Buffer size for GNU sort -S (default: 2G)")
    parser.add_argument(
        "--sort-parallel",
        type=int,
        default=2,
        help="Threads for GNU sort --parallel (default: 2)",
    )
    parser.add_argument("--sort-tmp", type=Path, default=None, help="Temp directory for GNU sort -T")
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    align_and_convert(
        collapsed_fasta=args.collapsed_fasta,
        bowtie_index=args.bowtie_index,
        sample=args.sample,
        output_map_path=args.output_map,
        stats_tsv_path=args.stats_tsv,
        threads=args.threads,
        mismatches=args.mismatches,
        max_hits_per_seq=args.max_hits_per_seq,
        sort_mem=args.sort_mem,
        sort_parallel=args.sort_parallel,
        sort_tmp=args.sort_tmp,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
