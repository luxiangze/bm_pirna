"""Deterministically merge per-sample TSV files sharing an identical header."""

import argparse
from pathlib import Path

from loguru import logger


def parse_index_list(raw: str) -> list[int]:
    """Parse a comma-separated list of 0-based column indices."""
    if not raw or not raw.strip():
        return []
    return [int(item.strip()) for item in raw.split(",") if item.strip()]


def merge_tsv_files(
    input_files: list[Path],
    output_file: Path,
    sort_cols: list[int],
    numeric_cols: set[int],
) -> int:
    """Merge TSV files after verifying identical headers and sorting rows stably."""
    if not input_files:
        raise ValueError("At least one input TSV file is required")

    expected_header: str | None = None
    num_cols = 0
    rows: list[list[str]] = []

    for path in input_files:
        if not path.is_file():
            raise FileNotFoundError(f"Input TSV file not found: {path}")
        with open(path) as handle:
            lines = [line.rstrip("\r\n") for line in handle if line.rstrip("\r\n") != ""]
        if not lines:
            raise ValueError(f"Input TSV file is empty (missing header): {path}")

        header = lines[0]
        if expected_header is None:
            expected_header = header
            num_cols = len(header.split("\t"))
            for col_idx in sort_cols:
                if col_idx < 0 or col_idx >= num_cols:
                    raise ValueError(
                        f"Sort column index {col_idx} out of bounds for {num_cols} columns"
                    )
        elif header != expected_header:
            raise ValueError(
                f"Header mismatch in {path}: expected {expected_header!r}, got {header!r}"
            )

        for line in lines[1:]:
            fields = line.split("\t")
            if len(fields) != num_cols:
                raise ValueError(
                    f"Row column count mismatch in {path}: expected {num_cols}, got {len(fields)}"
                )
            rows.append(fields)

    if sort_cols:

        def sort_key(row: list[str]) -> tuple:
            key_parts = []
            for idx in sort_cols:
                value = row[idx]
                if idx in numeric_cols:
                    key_parts.append((0, float(value)))
                else:
                    key_parts.append((1, value))
            return tuple(key_parts)

        rows.sort(key=sort_key)

    output_file.parent.mkdir(parents=True, exist_ok=True)
    with open(output_file, "w") as out_handle:
        out_handle.write(f"{expected_header}\n")
        for row in rows:
            out_handle.write("\t".join(row) + "\n")

    return len(rows)


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Merge per-sample TSV tables with header validation and deterministic sorting."
    )
    parser.add_argument("--inputs", nargs="+", required=True, type=Path, help="Input TSV files")
    parser.add_argument("--output", required=True, type=Path, help="Merged output TSV path")
    parser.add_argument(
        "--sort-cols",
        default="0",
        help="Comma-separated 0-based column indices to sort by (default: '0')",
    )
    parser.add_argument(
        "--numeric-cols",
        default="",
        help="Comma-separated 0-based column indices to cast as float during sorting",
    )
    return parser.parse_args()


def main() -> None:
    """Merge input TSV files into a single deterministically sorted table."""
    args = parse_args()
    sort_cols = parse_index_list(args.sort_cols)
    numeric_cols = set(parse_index_list(args.numeric_cols))
    row_count = merge_tsv_files(
        input_files=args.inputs,
        output_file=args.output,
        sort_cols=sort_cols,
        numeric_cols=numeric_cols,
    )
    logger.info(f"Merged {len(args.inputs)} TSV file(s) -> {args.output} ({row_count} rows)")


if __name__ == "__main__":
    main()
