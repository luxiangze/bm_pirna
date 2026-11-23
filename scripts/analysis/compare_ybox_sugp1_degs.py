#!/usr/bin/env python3
"""Compare YBox and SUGP1 knockout DEGs in the same Bombyx reference."""

from __future__ import annotations

import argparse
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
from zoneinfo import ZoneInfo

import pandas as pd

from bm_pirna.config import PROCESSED_DATA_DIR, PROJ_ROOT

YBOX_RESULTS = (
    PROJ_ROOT
    / "workflow/bm_ybox_differentialabundance_20261002/results/tables/differential/rnaseq"
    / "condition_single_light_vs_double_light_bm_ybox_20261002.deseq2.results.tsv"
)
SUGP1_RESULTS = (
    PROJ_ROOT
    / "workflow/bm_differentialabundance_20260821/results/tables/differential/contrasts"
    / "condition_control_treated_bm_differentialabundance_202607025.deseq2.results.tsv"
)
SUGP1_ANNOTATION = (
    PROCESSED_DATA_DIR / "sugp1_rnaseq_20260821/go_kegg/control_vs_sugp1/DEG_annotated.tsv"
)
OUTPUT_DIR = PROCESSED_DATA_DIR / "bm_ybox_sugp1_rnaseq_20261002"
PADJ_LIMIT = 0.05
LOG2FC_LIMIT = 1.0


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_degs(path: Path) -> tuple[int, pd.DataFrame]:
    table = pd.read_csv(path, sep="\t", dtype={"gene_id": "string"})
    required = {"gene_id", "log2FoldChange", "padj"}
    if not required.issubset(table.columns):
        raise ValueError(f"Missing DESeq2 columns in {path}: {sorted(required - set(table))}")
    if table["gene_id"].isna().any() or table["gene_id"].eq("").any():
        raise ValueError(f"Empty gene_id in {path}")
    if table["gene_id"].duplicated().any():
        raise ValueError(f"Duplicate gene_id in {path}")

    for column in ("log2FoldChange", "padj"):
        table[column] = pd.to_numeric(table[column], errors="raise")
        if not table[column].dropna().map(math.isfinite).all():
            raise ValueError(f"Non-finite {column} in {path}")
    if not table["padj"].dropna().between(0, 1).all():
        raise ValueError(f"padj outside [0, 1] in {path}")

    selected = table.loc[
        table["padj"].lt(PADJ_LIMIT) & table["log2FoldChange"].abs().gt(LOG2FC_LIMIT),
        ["gene_id", "log2FoldChange", "padj"],
    ].copy()
    return len(table), selected


def read_annotations(path: Path, expected_ids: set[str]) -> pd.DataFrame:
    table = pd.read_csv(
        path,
        sep="\t",
        dtype={"gene_id": "string", "ncbi_gene_id": "string", "description": "string"},
    )
    columns = ["gene_id", "ncbi_gene_id", "description"]
    if not set(columns).issubset(table.columns):
        raise ValueError(f"Missing annotation columns in {path}")
    if table["gene_id"].duplicated().any() or set(table["gene_id"]) != expected_ids:
        raise ValueError("SUGP1 annotations do not match the selected DEG set")
    return table[columns]


def classify(ybox_up: bool, sugp1_up: bool) -> str:
    if ybox_up and sugp1_up:
        return "both_up"
    if not ybox_up and not sugp1_up:
        return "both_down"
    if ybox_up:
        return "ybox_up_sugp1_down"
    return "ybox_down_sugp1_up"


def build_overlap(
    ybox: pd.DataFrame, sugp1: pd.DataFrame, annotations: pd.DataFrame
) -> pd.DataFrame:
    ybox = ybox.rename(columns={"log2FoldChange": "ybox_log2FoldChange", "padj": "ybox_padj"})
    sugp1 = sugp1.rename(columns={"log2FoldChange": "sugp1_log2FoldChange", "padj": "sugp1_padj"})
    overlap = ybox.merge(sugp1, on="gene_id", validate="one_to_one")
    overlap = overlap.merge(annotations, on="gene_id", validate="one_to_one")
    ybox_up = overlap["ybox_log2FoldChange"].gt(0)
    sugp1_up = overlap["sugp1_log2FoldChange"].gt(0)
    overlap["ybox_direction"] = ybox_up.map({True: "up", False: "down"})
    overlap["sugp1_direction"] = sugp1_up.map({True: "up", False: "down"})
    overlap["direction_category"] = [
        classify(y, s) for y, s in zip(ybox_up, sugp1_up, strict=True)
    ]
    columns = [
        "gene_id",
        "ncbi_gene_id",
        "description",
        "ybox_log2FoldChange",
        "ybox_padj",
        "sugp1_log2FoldChange",
        "sugp1_padj",
        "ybox_direction",
        "sugp1_direction",
        "direction_category",
    ]
    return overlap[columns].sort_values("gene_id").reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ybox-results", type=Path, default=YBOX_RESULTS)
    parser.add_argument("--sugp1-results", type=Path, default=SUGP1_RESULTS)
    parser.add_argument("--sugp1-annotation", type=Path, default=SUGP1_ANNOTATION)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    args = parser.parse_args()

    ybox_rows, ybox = read_degs(args.ybox_results)
    sugp1_rows, sugp1 = read_degs(args.sugp1_results)
    annotations = read_annotations(args.sugp1_annotation, set(sugp1["gene_id"]))
    overlap = build_overlap(ybox, sugp1, annotations)

    categories = ("both_up", "both_down", "ybox_up_sugp1_down", "ybox_down_sugp1_up")
    counts = {
        category: int(overlap["direction_category"].eq(category).sum()) for category in categories
    }
    counts.update(
        {
            "ybox_deg": len(ybox),
            "sugp1_deg": len(sugp1),
            "all_shared_deg": len(overlap),
            "same_direction": counts["both_up"] + counts["both_down"],
            "opposite_direction": counts["ybox_up_sugp1_down"] + counts["ybox_down_sugp1_up"],
        }
    )
    if counts["same_direction"] + counts["opposite_direction"] != len(overlap):
        raise ValueError("Direction categories do not sum to the shared DEG count")

    outputs = {"all_shared_deg.tsv": overlap}
    for category in categories:
        outputs[f"{category}.tsv"] = overlap.loc[overlap["direction_category"].eq(category)]
    outputs["summary.tsv"] = pd.DataFrame(
        {"metric": list(counts), "gene_count": list(counts.values())}
    )
    output_paths = [args.output_dir / name for name in (*outputs, "manifest.json")]
    existing = [str(path) for path in output_paths if path.exists()]
    if existing:
        raise FileExistsError(f"Output files already exist: {', '.join(existing)}")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, table in outputs.items():
        table.to_csv(args.output_dir / name, sep="\t", index=False, na_rep="NA")

    manifest = {
        "created_at": datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(),
        "reference": "Bombyx mori GCF_030269925.1 / ASM3026992v2",
        "gene_key": "gene_id",
        "criteria": "padj < 0.05 and abs(log2FoldChange) > 1",
        "ybox_contrast": "double_light / single_light",
        "sugp1_contrast": "sugp1 / control",
        "inputs": {
            "ybox": {
                "path": str(args.ybox_results.resolve()),
                "sha256": sha256(args.ybox_results),
                "rows": ybox_rows,
            },
            "sugp1": {
                "path": str(args.sugp1_results.resolve()),
                "sha256": sha256(args.sugp1_results),
                "rows": sugp1_rows,
            },
            "annotation": {
                "path": str(args.sugp1_annotation.resolve()),
                "sha256": sha256(args.sugp1_annotation),
            },
        },
        "counts": counts,
    }
    (args.output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Wrote {len(overlap)} shared DEGs to {args.output_dir}")
    print(json.dumps(counts, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
