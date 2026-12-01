"""Filter a single FASTQ file against a Bowtie1 or Bowtie2 index and record read counts."""

import argparse
import gzip
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile

from loguru import logger

DISALLOWED_BOWTIE2_FLAGS = frozenset(
    {
        "-x",
        "-U",
        "-1",
        "-2",
        "-S",
        "--un",
        "--al",
        "--un-gz",
        "--al-gz",
        "-p",
        "--threads",
        "--local",
    }
)


def validate_bowtie_index(index: Path, aligner: str = "bowtie1") -> None:
    """Ensure Bowtie1 (.ebwt/.ebwtl) or Bowtie2 (.bt2/.bt2l) index files exist."""
    suffixes = (".1.bt2", ".1.bt2l") if aligner == "bowtie2" else (".1.ebwt", ".1.ebwtl")
    if not any(Path(f"{index}{suffix}").is_file() for suffix in suffixes):
        label = "Bowtie2" if aligner == "bowtie2" else "Bowtie1"
        raise FileNotFoundError(f"{label} index not found for prefix: {index}")


def parse_bowtie2_args(raw_args: str) -> list[str]:
    """Split extra Bowtie2 options and reject flags managed by this wrapper."""
    tokens = shlex.split(raw_args)
    for tok in tokens:
        flag = tok.split("=", 1)[0]
        if flag in DISALLOWED_BOWTIE2_FLAGS:
            raise ValueError(
                f"Disallowed flag '{flag}' in --bowtie2-args (managed or --local forbidden)"
            )
    return tokens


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


def _execute_and_compress(
    cmd: list[str], temp_fq: Path, output_file: Path, threads: int, tool_name: str
) -> None:
    """Run alignment command producing temp_fq and compress/copy to output_file."""
    # Redirect SAM stdout or pass -S /dev/null to avoid buffering multi-GB output in memory.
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
                f"{tool_name} failed with exit code {proc.returncode}: {stderr_text}"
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
        _execute_and_compress(cmd, temp_fq, output_file, threads, tool_name="bowtie")


def run_bowtie2_filter(
    input_file: Path,
    index: Path,
    output_file: Path,
    mode: str,
    bowtie2_args: list[str],
    threads: int,
) -> None:
    """Run end-to-end Bowtie2 alignment and write compressed filtered reads."""
    output_flag = "--un" if mode == "exclude" else "--al"

    with tempfile.TemporaryDirectory() as tmpdir:
        temp_fq = Path(tmpdir) / "bowtie2_output.fq"
        cmd = [
            "bowtie2",
            "-p",
            str(threads),
            "-q",
            "--end-to-end",
            *bowtie2_args,
            output_flag,
            str(temp_fq),
            "-x",
            str(index),
            "-U",
            str(input_file),
            "-S",
            "/dev/null",
        ]
        _execute_and_compress(cmd, temp_fq, output_file, threads, tool_name="bowtie2")


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Filter a single FASTQ file using Bowtie1 or Bowtie2 (--un or --al)."
    )
    parser.add_argument("--sample", required=True, help="Sample identifier")
    parser.add_argument("--input", required=True, type=Path, help="Input FASTQ/FASTQ.gz")
    parser.add_argument(
        "--index", required=True, type=Path, help="Bowtie1 or Bowtie2 index prefix"
    )
    parser.add_argument(
        "--aligner",
        choices=["bowtie1", "bowtie2"],
        default="bowtie1",
        help="Alignment engine to use (default: bowtie1)",
    )
    parser.add_argument(
        "--mode",
        required=True,
        choices=["exclude", "include"],
        help="exclude (keep unaligned) or include (keep aligned)",
    )
    parser.add_argument(
        "--mismatches",
        type=int,
        default=1,
        help="Allowed mismatches (-v) when --aligner bowtie1 (default: 1)",
    )
    parser.add_argument(
        "--bowtie2-args",
        default="--very-sensitive -L 15 -N 1",
        help="Additional Bowtie2 options when --aligner bowtie2",
    )
    parser.add_argument("--threads", type=int, default=8, help="Threads for aligner and pigz")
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
    validate_bowtie_index(args.index, aligner=args.aligner)
    parsed_bt2_args = parse_bowtie2_args(args.bowtie2_args) if args.aligner == "bowtie2" else []

    input_reads = count_reads_seqkit(args.input)
    if input_reads == 0:
        logger.warning(f"{args.sample}: 0 input reads; writing empty filtered FASTQ")
        write_empty_output(args.output)
        write_count_tsv(args.count_output, args.sample, 0, 0)
        return

    if args.aligner == "bowtie2":
        run_bowtie2_filter(
            input_file=args.input,
            index=args.index,
            output_file=args.output,
            mode=args.mode,
            bowtie2_args=parsed_bt2_args,
            threads=args.threads,
        )
        detail = f"bowtie2 {' '.join(parsed_bt2_args)}".strip()
    else:
        run_bowtie_filter(
            input_file=args.input,
            index=args.index,
            output_file=args.output,
            mode=args.mode,
            mismatches=args.mismatches,
            threads=args.threads,
        )
        detail = f"bowtie1 -v {args.mismatches}"

    filtered_reads = count_reads_seqkit(args.output)
    write_count_tsv(args.count_output, args.sample, input_reads, filtered_reads)

    retained_pct = filtered_reads / input_reads * 100.0
    logger.info(
        f"[{args.sample}] {args.mode} ({detail}): "
        f"{input_reads:,} -> {filtered_reads:,} ({retained_pct:.2f}%)"
    )


if __name__ == "__main__":
    main()
