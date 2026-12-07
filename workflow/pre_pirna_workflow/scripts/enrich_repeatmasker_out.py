#!/usr/bin/env python3
"""Enrich SilkBase RepeatMasker .out column 11 using TE Class/Family metadata.

SilkBase's ``Bomo_genome_assembly.fa.out`` marks column 11 (``class/family``) as
``Unspecified`` for all repeat records. This script replaces column 11 with the
annotated ``Class/Family`` (or ``Unknown`` when absent) from ``bm_te_class.csv``
while preserving the standard 3-line RepeatMasker header and field layout so
``proTRAC`` (``-repeatmasker``) and downstream TE summaries parse it cleanly.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import logging
from pathlib import Path
import re
import sys

try:
    from bm_pirna.build_silkbase_te_gtf import load_te_class_map
except ImportError:  # pragma: no cover - fallback when invoked outside package env
    load_te_class_map = None

LOGGER = logging.getLogger("enrich_repeatmasker_out")
_TOKEN_RE = re.compile(r"\S+")


def _load_class_map_fallback(csv_path: Path, unknown_label: str) -> dict[str, tuple[str, str]]:
    """Fallback loader for ``bm_te_class.csv`` when ``bm_pirna`` is unavailable."""
    mapping: dict[str, tuple[str, str]] = {}
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            acc = (row.get("accession") or "").strip()
            pred = (row.get("prediction") or "").strip()
            if not acc:
                continue
            if not pred:
                mapping[acc] = (unknown_label, unknown_label)
            elif "/" in pred:
                cls_id, fam_id = pred.split("/", 1)
                mapping[acc] = (cls_id.strip(), fam_id.strip())
            else:
                mapping[acc] = (pred, pred)
    return mapping


def _format_class_family(class_id: str, family_id: str) -> str:
    """Format ``(class_id, family_id)`` into RepeatMasker column 11 string."""
    if class_id == family_id:
        return class_id
    return f"{class_id}/{family_id}"


def enrich_repeatmasker_out(
    rm_out_path: Path,
    te_class_csv_path: Path,
    output_path: Path,
    stats_tsv_path: Path | None = None,
    *,
    unknown_label: str = "Unknown",
) -> dict[str, int]:
    """Rewrite column 11 of a RepeatMasker ``.out`` file using TE class predictions."""
    if not rm_out_path.is_file():
        raise FileNotFoundError(f"RepeatMasker .out not found: {rm_out_path}")
    if not te_class_csv_path.is_file():
        raise FileNotFoundError(f"TE class CSV not found: {te_class_csv_path}")

    loader = load_te_class_map if load_te_class_map is not None else _load_class_map_fallback
    class_map = loader(te_class_csv_path, unknown_label=unknown_label)

    output_path.parent.mkdir(parents=True, exist_ok=True)

    total_rows = 0
    classified_rows = 0
    fallback_unknown_rows = 0
    kept_existing_rows = 0
    class_counts: Counter[str] = Counter()

    with (
        rm_out_path.open("r", encoding="utf-8") as in_fh,
        output_path.open("w", encoding="utf-8") as out_fh,
    ):
        header_lines = [in_fh.readline() for _ in range(3)]
        header_preview = "".join(header_lines[:2])
        if "SW" not in header_preview or "score" not in header_preview:
            raise ValueError(
                f"Input {rm_out_path} does not start with standard RepeatMasker .out header."
            )
        for hline in header_lines:
            out_fh.write(hline)

        for line_num, line in enumerate(in_fh, start=4):
            if not line.strip():
                out_fh.write(line)
                continue

            matches = list(_TOKEN_RE.finditer(line))
            if len(matches) < 15:
                raise ValueError(
                    f"Malformed RepeatMasker row at {rm_out_path}:{line_num} "
                    f"(expected >= 15 fields, got {len(matches)})."
                )

            total_rows += 1
            te_name = matches[9].group(0)
            existing_class = matches[10].group(0)

            mapped = class_map.get(te_name)
            if mapped is not None:
                new_class = _format_class_family(mapped[0], mapped[1])
                if mapped[0] == unknown_label and mapped[1] == unknown_label:
                    fallback_unknown_rows += 1
                else:
                    classified_rows += 1
            elif existing_class in {"", "Unspecified", unknown_label}:
                new_class = unknown_label
                fallback_unknown_rows += 1
            else:
                new_class = existing_class
                kept_existing_rows += 1

            base_class = new_class.split("/", 1)[0]
            class_counts[base_class] += 1

            span_start, span_end = matches[10].span()
            out_fh.write(f"{line[:span_start]}{new_class}{line[span_end:]}")

    summary = {
        "total_rows": total_rows,
        "classified_rows": classified_rows,
        "unknown_rows": fallback_unknown_rows,
        "kept_existing_rows": kept_existing_rows,
    }

    if stats_tsv_path is not None:
        stats_tsv_path.parent.mkdir(parents=True, exist_ok=True)
        with stats_tsv_path.open("w", encoding="utf-8", newline="") as sfh:
            writer = csv.writer(sfh, delimiter="\t")
            writer.writerow(["category", "label", "count", "fraction"])
            denom = total_rows if total_rows > 0 else 1
            for key in ("total_rows", "classified_rows", "unknown_rows", "kept_existing_rows"):
                writer.writerow(["summary", key, summary[key], f"{summary[key] / denom:.6f}"])
            for base_cls, cnt in class_counts.most_common():
                writer.writerow(["base_class", base_cls, cnt, f"{cnt / denom:.6f}"])

    LOGGER.info(
        "Enriched RepeatMasker .out: total=%d, classified=%d, unknown=%d, kept_existing=%d -> %s",
        total_rows,
        classified_rows,
        fallback_unknown_rows,
        kept_existing_rows,
        output_path,
    )
    return summary


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Populate column 11 of SilkBase RepeatMasker .out from bm_te_class.csv."
    )
    parser.add_argument("--rm-out", type=Path, required=True, help="Input RepeatMasker .out path.")
    parser.add_argument(
        "--te-class-csv", type=Path, required=True, help="Input TE class CSV path."
    )
    parser.add_argument("--output", type=Path, required=True, help="Output enriched .out path.")
    parser.add_argument(
        "--stats-tsv",
        type=Path,
        default=None,
        help="Optional summary statistics TSV output path.",
    )
    parser.add_argument(
        "--unknown-label",
        default="Unknown",
        help="Label used for TEs without a class prediction (default: Unknown).",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    enrich_repeatmasker_out(
        rm_out_path=args.rm_out,
        te_class_csv_path=args.te_class_csv,
        output_path=args.output,
        stats_tsv_path=args.stats_tsv,
        unknown_label=args.unknown_label,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
