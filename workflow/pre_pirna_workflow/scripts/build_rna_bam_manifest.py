#!/usr/bin/env python3
"""Build verified manifests for the 196 existing star_salmon BAMs and 6 missing RNA-seq samples.

Reconciles ``sample_manifest_202.tsv`` against:
- ``workflow/RNA-seq_workflow_silkbase/results/star_salmon``
- ``workflow/RNA-seq_workflow_silkbase_20260108/results/star_salmon``
- ``workflow/TEcount_workflow_20261127/samplesheet_s3.csv``

Explicitly isolates the 6 samples that must be aligned cleanly from RustFS
FASTQs (``FBXL14-E``, ``FBXL14-M``, ``PRMT5``, ``WT_rep10``, ``Trim``, ``WT_rep12``)
so merged or misnamed legacy BAMs (``FBXL14``, ``Control9-2``, ``Trim-1``,
``Trim-2``) are never mistakenly reused.
"""

from __future__ import annotations

import argparse
import csv
import logging
from pathlib import Path
import sys

LOGGER = logging.getLogger("build_rna_bam_manifest")

# Explicit (bam_stem, dir_index) mappings for renamed WT/KO BAMs verified via seq_id & samplesheets.
EXISTING_ALIAS_MAP: dict[str, tuple[str, int]] = {
    "WT_rep1": ("control", 0),
    "Mi-2": ("M2", 0),
    "WT_rep2": ("Control2", 1),
    "WT_rep3": ("Control3", 1),
    "WT_rep4": ("Control4", 1),
    "WT_rep5": ("Control5", 1),
    "WT_rep6": ("Control6", 1),
    "WT_rep7": ("Control7", 1),
    "WT_rep8": ("Control8", 1),
    "WT_rep9": ("Control9", 1),
    "WT_rep11": ("Control11", 1),
}

# Samples requiring fresh alignment from RustFS FASTQs (merged or absent in legacy star_salmon dirs).
MISSING_REALIGN_SAMPLES = frozenset(
    {
        "FBXL14-E",
        "FBXL14-M",
        "PRMT5",
        "WT_rep10",
        "Trim",
        "WT_rep12",
    }
)


def _s3_to_rc(uri: str, rc_alias: str = "rustfs") -> str:
    clean = uri.strip()
    if clean.startswith("s3://"):
        return f"{rc_alias}/{clean[5:].lstrip('/')}"
    return clean


def build_rna_bam_manifests(
    manifest_path: Path,
    tecount_samplesheet: Path,
    star_salmon_dirs: list[Path],
    out_existing_tsv: Path,
    out_missing_tsv: Path,
    rc_alias: str = "rustfs",
) -> tuple[int, int]:
    """Resolve 196 existing star_salmon BAMs+logs and 6 RustFS FASTQ realignment targets."""
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Sample manifest not found: {manifest_path}")
    if not tecount_samplesheet.is_file():
        raise FileNotFoundError(f"TEcount samplesheet not found: {tecount_samplesheet}")
    if len(star_salmon_dirs) < 2:
        raise ValueError("Expected at least two star_salmon directories.")

    with manifest_path.open("r", encoding="utf-8", newline="") as fh:
        manifest_rows = list(csv.DictReader(fh, delimiter="\t"))
    with tecount_samplesheet.open("r", encoding="utf-8", newline="") as fh:
        s3_by_sample = {r["sample"].strip(): r for r in csv.DictReader(fh)}

    existing_rows: list[dict[str, str]] = []
    missing_rows: list[dict[str, str]] = []

    for row in manifest_rows:
        sid = row["sample_id"].strip()
        rna_sample = row["rna_sample"].strip()

        if sid in MISSING_REALIGN_SAMPLES:
            s3_rec = s3_by_sample.get(rna_sample) or s3_by_sample.get(sid)
            if s3_rec is None:
                raise KeyError(f"Missing sample {sid!r} ({rna_sample!r}) in {tecount_samplesheet}")
            r1 = _s3_to_rc(s3_rec["fastq_1"], rc_alias=rc_alias)
            r2 = _s3_to_rc(s3_rec["fastq_2"], rc_alias=rc_alias)
            if not r1 or not r2:
                raise ValueError(f"Expected paired-end FASTQ URIs for {sid!r} in {s3_rec}")
            missing_rows.append(
                {
                    "sample_id": sid,
                    "rna_sample": rna_sample,
                    "r1_rc": r1,
                    "r2_rc": r2,
                }
            )
            continue

        bam_path: Path | None = None
        log_path: Path | None = None
        if sid in EXISTING_ALIAS_MAP:
            stem, dir_idx = EXISTING_ALIAS_MAP[sid]
            base_dir = star_salmon_dirs[dir_idx]
            cand_bam = base_dir / f"{stem}.markdup.sorted.bam"
            cand_log = base_dir / "log" / f"{stem}.Log.final.out"
            if cand_bam.is_file() and cand_log.is_file():
                bam_path = cand_bam
                log_path = cand_log
        else:
            for base_dir in star_salmon_dirs:
                for stem in dict.fromkeys((rna_sample, sid)):
                    cand_bam = base_dir / f"{stem}.markdup.sorted.bam"
                    cand_log = base_dir / "log" / f"{stem}.Log.final.out"
                    if cand_bam.is_file() and cand_log.is_file():
                        bam_path = cand_bam
                        log_path = cand_log
                        break
                if bam_path is not None:
                    break

        if bam_path is None or log_path is None:
            raise FileNotFoundError(
                f"Could not find both .markdup.sorted.bam and log/*.Log.final.out for {sid} ({rna_sample})"
            )

        existing_rows.append(
            {
                "sample_id": sid,
                "rna_sample": rna_sample,
                "bam_path": str(bam_path.resolve()),
                "star_log_path": str(log_path.resolve()),
            }
        )

    out_existing_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_existing_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sample_id", "rna_sample", "bam_path", "star_log_path"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(existing_rows)

    out_missing_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_missing_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sample_id", "rna_sample", "r1_rc", "r2_rc"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(missing_rows)

    LOGGER.info(
        "Built RNA BAM manifests: %d existing star_salmon BAMs, %d RustFS realignment samples.",
        len(existing_rows),
        len(missing_rows),
    )
    return len(existing_rows), len(missing_rows)


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Build manifests for 196 existing star_salmon BAMs and 6 missing RustFS FASTQs."
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/processed/pre_pirna_wt_20261201/sample_manifest_202.tsv"),
    )
    parser.add_argument(
        "--tecount-samplesheet",
        type=Path,
        default=Path("workflow/TEcount_workflow_20261127/samplesheet_s3.csv"),
    )
    parser.add_argument(
        "--star-salmon-dirs",
        type=Path,
        nargs="+",
        default=[
            Path("workflow/RNA-seq_workflow_silkbase/results/star_salmon"),
            Path("workflow/RNA-seq_workflow_silkbase_20260108/results/star_salmon"),
        ],
    )
    parser.add_argument(
        "--out-existing",
        type=Path,
        default=Path("workflow/pre_pirna_quant_20261201/rna_existing196_manifest.tsv"),
    )
    parser.add_argument(
        "--out-missing",
        type=Path,
        default=Path("workflow/pre_pirna_quant_20261201/rna_missing6_manifest.tsv"),
    )
    parser.add_argument("--rc-alias", default="rustfs")
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    build_rna_bam_manifests(
        manifest_path=args.manifest,
        tecount_samplesheet=args.tecount_samplesheet,
        star_salmon_dirs=args.star_salmon_dirs,
        out_existing_tsv=args.out_existing,
        out_missing_tsv=args.out_missing,
        rc_alias=args.rc_alias,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
