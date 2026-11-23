#!/usr/bin/env python3
"""Validate YBox expression matrices and summarize Ybp RNA-seq results."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import sys


def read_table(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        delimiter = "," if path.suffix.lower() == ".csv" else "\t"
        reader = csv.DictReader(handle, delimiter=delimiter)
        if reader.fieldnames is None:
            raise ValueError(f"Table has no header: {path}")
        return list(reader.fieldnames), list(reader)


def get_gene_row(path: Path, gene_id: str) -> tuple[dict[str, str], list[str]]:
    header, rows = read_table(path)
    if "gene_id" not in header:
        raise ValueError(f"Missing gene_id column in {path}")

    matches = [row for row in rows if row.get("gene_id") == gene_id]
    if len(matches) != 1:
        raise ValueError(f"Expected one {gene_id} row in {path}, found {len(matches)}")

    sample_columns = [column for column in header if column not in {"gene_id", "gene_name"}]
    for sample in sample_columns:
        try:
            value = float(matches[0][sample])
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Non-numeric value for {gene_id}/{sample} in {path}") from exc
        if not math.isfinite(value) or value < 0:
            raise ValueError(f"Invalid value for {gene_id}/{sample} in {path}: {value}")
    return matches[0], sample_columns


def read_metadata(path: Path) -> tuple[list[str], dict[str, dict[str, str]]]:
    header, rows = read_table(path)
    required = {"sample", "condition", "replicate"}
    if not required.issubset(header):
        raise ValueError(f"Metadata must contain columns: {', '.join(sorted(required))}")
    metadata = {row["sample"]: row for row in rows}
    if len(metadata) != len(rows):
        raise ValueError("Duplicate sample IDs in differential analysis samplesheet")
    if len(metadata) != 6:
        raise ValueError(f"Expected six samples in metadata, found {len(metadata)}")
    return list(metadata), metadata


def validate_inputs(
    args: argparse.Namespace,
) -> tuple[dict[str, dict[str, str]], dict[str, object]]:
    metadata_order, metadata = read_metadata(args.metadata)
    matrices = {
        "counts": get_gene_row(args.counts, args.gene_id),
        "lengths": get_gene_row(args.lengths, args.gene_id),
        "TPM": get_gene_row(args.tpm, args.gene_id),
    }
    reference_samples = matrices["counts"][1]
    if len(reference_samples) != len(metadata_order) or set(reference_samples) != set(metadata_order):
        raise ValueError(
            "Count matrix sample columns must match metadata sample IDs: "
            f"{reference_samples} != {metadata_order}"
        )
    for name, (_, samples) in matrices.items():
        if len(samples) != len(reference_samples) or set(samples) != set(reference_samples):
            raise ValueError(f"Sample columns in {name} matrix do not match count matrix")

    gene_name = matrices["TPM"][0].get("gene_name", args.gene_id)
    if matrices["counts"][0].get("gene_name", gene_name) != gene_name:
        raise ValueError("Ybp gene_name differs between TPM and count matrices")
    return metadata, {
        "gene_id": args.gene_id,
        "gene_name": gene_name,
        "counts": matrices["counts"][0],
        "TPM": matrices["TPM"][0],
    }


def add_matrix_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--counts", type=Path, required=True)
    parser.add_argument("--lengths", type=Path, required=True)
    parser.add_argument("--tpm", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--gene-id", default="Ybp")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    validate_parser = subparsers.add_parser("validate", help="Validate rnaseq matrices")
    add_matrix_arguments(validate_parser)

    summary_parser = subparsers.add_parser("summarize", help="Write per-sample Ybp results")
    add_matrix_arguments(summary_parser)
    summary_parser.add_argument("--deseq-results", type=Path, required=True)
    summary_parser.add_argument("--contrast-id", default="condition_single_light_vs_double_light")
    summary_parser.add_argument("--output", type=Path, required=True)

    args = parser.parse_args()
    try:
        metadata, gene = validate_inputs(args)
        if args.command == "validate":
            print(f"Validated {gene['gene_id']} across six samples and three expression matrices.")
            return 0

        de_header, de_rows = read_table(args.deseq_results)
        required_de = {"gene_id", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"}
        if not required_de.issubset(de_header):
            raise ValueError("DESeq2 table is missing one or more expected result columns")
        de_matches = [row for row in de_rows if row.get("gene_id") == args.gene_id]
        if len(de_matches) > 1:
            raise ValueError(f"Duplicate {args.gene_id} rows in DESeq2 results")
        de = de_matches[0] if de_matches else {}
        status = "tested" if de else "not_tested"
        de_values = {column: de.get(column, "NA") for column in required_de - {"gene_id"}}

        args.output.parent.mkdir(parents=True, exist_ok=True)
        fields = [
            "gene_id",
            "gene_name",
            "contrast_id",
            "sample",
            "condition",
            "replicate",
            "raw_count",
            "TPM",
            "baseMean",
            "log2FoldChange",
            "lfcSE",
            "pvalue",
            "padj",
            "de_status",
        ]
        with args.output.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for sample, details in metadata.items():
                writer.writerow(
                    {
                        "gene_id": gene["gene_id"],
                        "gene_name": gene["gene_name"],
                        "contrast_id": args.contrast_id,
                        "sample": sample,
                        "condition": details["condition"],
                        "replicate": details["replicate"],
                        "raw_count": gene["counts"][sample],
                        "TPM": gene["TPM"][sample],
                        **de_values,
                        "de_status": status,
                    }
                )
        if status == "not_tested":
            print(
                f"Warning: {args.gene_id} is absent from DESeq2 results; expression values were written.",
                file=sys.stderr,
            )
        else:
            print(f"Wrote {args.output} with Ybp expression and DESeq2 results.")
        return 0
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
