"""Filter a single FASTQ file against a Bowtie1 index and record read counts."""

import argparse
import gzip
from pathlib import Path
import shutil
import subprocess
import tempfile

from loguru import logger


def validate_bowtie_index(index: Path) -> None:
    """Ensure Bowtie1 index files (.ebwt or .ebwtl) exist."""
    if not (Path(f"{index}.1.ebwt").is_file() or Path(f"{index}.1.ebwtl").is_file()):
        raise FileNotFoundError(f"Bowtie1 index not found for prefix: {index}")


def count_reads_seqkit(fastq_file: Path) -> int:
    """Count reads in a FASTQ/FASTQ.gz file using `seqkit stats -T`."""
    result = subprocess.run(
        ["seqkit", "stats", "-T", str(fastq_file)],
        check=True,
        capture_output=True,
        text=True,
    )
    lines = [line for line in result.stdout.strip().splitlines() if line.strip()]
    if len(lines) < 2:
        raise ValueError(f"Unexpected seqkit stats output for {fastq_file}: {result.stdout!r}")
    fields = lines[1].split("\t")
    if len(fields) < 4:
        raise ValueError(f"Malformed seqkit stats row for {fastq_file}: {lines[1]!r}")
    return int(fields[3].replace(",", ""))


def write_empty_output(output_path: Path) -> None:
    """Write a valid empty output FASTQ (gzipped when suffix is .gz)."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if str(output_path).endswith(".gz"):
        with gzip.open(output_path, "wb"):
            pass
    else:
        output_path.write_text("")


def write_count_tsv(
    output_path: Path, sample: str, input_reads: int, filtered_reads: int
) -> None:
    """Write a two-line per-sample filter count TSV."""
    retained_pct = (filtered_reads / input_reads * 100.0) if input_reads > 0 else 0.0
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w") as handle:
        handle.write("sample\tinput_reads\tfiltered_reads\tretained_pct\n")
        handle.write(f"{sample}\t{input_reads}\t{filtered_reads}\t{retained_pct:.2f}\n")


def run_bowtie_filter(
    input_file: Path,
    index: Path,
    output_file: Path,
    mode: str,
    mismatches: int,
    threads: int,
) -> None:
    """Run Bowtie1 alignment and write compressed filtered reads."""
    output_flag = "--un" if mode == "exclude" else "--al"

    with tempfile.TemporaryDirectory() as tmpdir:
        temp_fq = Path(tmpdir) / "bowtie_output.fq"
        cmd = [
            "bowtie",
            "-p",
            str(threads),
            "-v",
            str(mismatches),
            "-q",
            "-S",
            "--best",
            output_flag,
            str(temp_fq),
            str(index),
            str(input_file),
        ]
        # Redirect SAM stdout to DEVNULL to avoid buffering multi-GB SAM output in memory,
        # while capturing stderr in a temporary file for failure diagnostics.
        with tempfile.TemporaryFile(mode="w+") as stderr_handle:
            proc = subprocess.run(
                cmd,
                stdout=subprocess.DEVNULL,
                stderr=stderr_handle,
                text=True,
                check=False,
            )
            if proc.returncode != 0:
                stderr_handle.seek(0)
                stderr_text = stderr_handle.read().strip()
                raise RuntimeError(
                    f"bowtie failed with exit code {proc.returncode}: {stderr_text}"
                )

        if not temp_fq.exists():
            temp_fq.touch()

        output_file.parent.mkdir(parents=True, exist_ok=True)
        if str(output_file).endswith(".gz"):
            with open(output_file, "wb") as out_handle:
                subprocess.run(
                    ["pigz", "-p", str(threads), "-c", str(temp_fq)],
                    stdout=out_handle,
                    stderr=subprocess.PIPE,
                    check=True,
                )
        else:
            shutil.copyfile(temp_fq, output_file)


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Filter a single FASTQ file using Bowtie1 (--un or --al)."
    )
    parser.add_argument("--sample", required=True, help="Sample identifier")
    parser.add_argument("--input", required=True, type=Path, help="Input FASTQ/FASTQ.gz")
    parser.add_argument("--index", required=True, type=Path, help="Bowtie1 index prefix")
    parser.add_argument(
        "--mode",
        required=True,
        choices=["exclude", "include"],
        help="exclude (keep unaligned) or include (keep aligned)",
    )
    parser.add_argument("--mismatches", required=True, type=int, help="Allowed mismatches (-v)")
    parser.add_argument("--threads", type=int, default=8, help="Threads for bowtie and pigz")
    parser.add_argument("--output", required=True, type=Path, help="Filtered output FASTQ path")
    parser.add_argument(
        "--count-output",
        required=True,
        type=Path,
        help="Per-sample filter count TSV output path",
    )
    return parser.parse_args()


def main() -> None:
    """Filter reads for one sample and emit filtered FASTQ plus read-count summary."""
    args = parse_args()
    if not args.input.is_file():
        raise FileNotFoundError(f"Input FASTQ not found: {args.input}")
    validate_bowtie_index(args.index)

    input_reads = count_reads_seqkit(args.input)
    if input_reads == 0:
        logger.warning(f"{args.sample}: 0 input reads; writing empty filtered FASTQ")
        write_empty_output(args.output)
        write_count_tsv(args.count_output, args.sample, 0, 0)
        return

    run_bowtie_filter(
        input_file=args.input,
        index=args.index,
        output_file=args.output,
        mode=args.mode,
        mismatches=args.mismatches,
        threads=args.threads,
    )
    filtered_reads = count_reads_seqkit(args.output)
    write_count_tsv(args.count_output, args.sample, input_reads, filtered_reads)

    retained_pct = filtered_reads / input_reads * 100.0
    logger.info(
        f"[{args.sample}] {args.mode} (-v {args.mismatches}): "
        f"{input_reads:,} -> {filtered_reads:,} ({retained_pct:.2f}%)"
    )


if __name__ == "__main__":
    main()
