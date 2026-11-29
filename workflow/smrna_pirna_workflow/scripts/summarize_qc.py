"""Aggregate per-sample cutadapt JSON reports into cutadapt_summary.tsv."""

import argparse
from pathlib import Path

from loguru import logger

from bm_pirna.smrna_seq.qc import parse_cutadapt_json, write_cutadapt_summary


def extract_sample_name(json_path: Path) -> str:
    """Recover exact sample name from `<sample>.cutadapt.json`."""
    suffix = ".cutadapt.json"
    if json_path.name.endswith(suffix):
        return json_path.name[: -len(suffix)]
    return json_path.stem


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Aggregate cutadapt JSON reports into a cohort summary TSV."
    )
    parser.add_argument(
        "--cutadapt-json",
        nargs="+",
        required=True,
        type=Path,
        help="Input cutadapt JSON report file(s)",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="Output summary TSV path",
    )
    return parser.parse_args()


def main() -> None:
    """Parse all cutadapt JSON files and write the sorted summary TSV."""
    args = parse_args()
    stats_list: list[tuple[str, dict]] = []
    seen_samples: set[str] = set()

    for json_path in args.cutadapt_json:
        if not json_path.is_file():
            raise FileNotFoundError(f"Cutadapt JSON report not found: {json_path}")
        sample_name = extract_sample_name(json_path)
        if sample_name in seen_samples:
            raise ValueError(f"Duplicate sample name '{sample_name}' in cutadapt JSON inputs")
        seen_samples.add(sample_name)
        stats_list.append((sample_name, parse_cutadapt_json(json_path)))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_cutadapt_summary(stats_list, args.output)
    logger.info(f"Wrote cutadapt summary for {len(stats_list)} sample(s) to {args.output}")


if __name__ == "__main__":
    main()
