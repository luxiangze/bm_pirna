"""Tests for scripts/smRNA-seq/plot_pirna_length_overview.py."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import re
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = REPO_ROOT / "scripts" / "smRNA-seq" / "plot_pirna_length_overview.py"

_SPEC = importlib.util.spec_from_file_location("plot_pirna_length_overview", SCRIPT_PATH)
assert _SPEC is not None and _SPEC.loader is not None
MOD = importlib.util.module_from_spec(_SPEC)
sys.modules["plot_pirna_length_overview"] = MOD
_SPEC.loader.exec_module(MOD)


def _count_pdf_pages(pdf_path: Path) -> int:
    """Count pages in a PDF using pypdf if installed, else regex fallback."""
    try:
        from pypdf import PdfReader  # type: ignore[import-not-found]

        return len(PdfReader(str(pdf_path)).pages)
    except ImportError:
        raw = pdf_path.read_bytes()
        # Exclude /Type /Pages catalog node by matching /Type /Page not followed by s.
        return len(re.findall(rb"/Type\s*/Page(?!s)\b", raw))


def _write_synthetic_dataset(
    tmpdir: Path,
    controls: tuple[str, ...] = ("WT_rep1", "WT_rep2", "WT_rep10"),
    n_knockdowns: int = 27,
) -> tuple[Path, Path]:
    """Create a synthetic cohort TSV pair with known controls and perturbed samples."""
    lengths = list(range(23, 36))
    # Baseline piRNA profile peaking at 28 nt.
    base_weights = np.array(
        [0.03, 0.04, 0.05, 0.10, 0.26, 0.35, 0.12, 0.02, 0.01, 0.006, 0.005, 0.005, 0.004]
    )
    shifted_weights = np.array(
        [0.08, 0.09, 0.10, 0.12, 0.25, 0.20, 0.07, 0.03, 0.02, 0.015, 0.010, 0.008, 0.007]
    )

    length_rows: list[dict[str, object]] = []
    filter_rows: list[dict[str, object]] = []

    for idx, sample in enumerate(controls):
        total_mapped = 1_000_000 + idx * 50_000
        te_total = 400_000
        counts = np.round(base_weights * te_total).astype(int)
        for length, count in zip(lengths, counts):
            length_rows.append({"sample": sample, "length": length, "count": int(count)})
        filter_rows.append(
            {
                "sample": sample,
                "input_reads": total_mapped * 2,
                "filtered_reads": total_mapped,
                "retained_pct": 50.0,
            }
        )

    for idx in range(n_knockdowns):
        sample = f"Gene_{idx + 1:02d}"
        total_mapped = 1_000_000
        if idx == 0:
            weights = shifted_weights
            te_total = 320_000
        elif idx == 1:
            weights = 0.5 * base_weights + 0.5 * shifted_weights
            te_total = 360_000
        else:
            weights = base_weights
            te_total = 390_000 - idx * 500
        counts = np.round(weights * te_total).astype(int)
        for length, count in zip(lengths, counts):
            # Omit length 35 on Gene_02 to test explicit zero-filling of missing bins.
            if sample == "Gene_02" and length == 35:
                continue
            length_rows.append({"sample": sample, "length": length, "count": int(count)})
        filter_rows.append(
            {
                "sample": sample,
                "input_reads": 2_000_000,
                "filtered_reads": total_mapped,
                "retained_pct": 50.0,
            }
        )

    length_path = tmpdir / "length_distribution.tsv"
    filter_path = tmpdir / "filtered_read_counts.tsv"
    pd.DataFrame(length_rows).to_csv(length_path, sep="\t", index=False)
    pd.DataFrame(filter_rows).to_csv(filter_path, sep="\t", index=False)
    return length_path, filter_path


class TestPlotPirnaLengthOverview(unittest.TestCase):
    """End-to-end and validation tests for plot_pirna_length_overview.py."""

    def test_default_output_dirs_use_workflow_batch_name(self) -> None:
        self.assertEqual(
            MOD.DEFAULT_FIGURES_DIR.parts[-3:],
            ("reports", "figures", "smrna_pirna_workflow_20261129"),
        )
        self.assertEqual(
            MOD.DEFAULT_TABLES_DIR.parts[-3:],
            ("data", "processed", "smrna_pirna_workflow_20261129"),
        )

    def test_end_to_end_cli_outputs_metrics_and_multipage_pdf(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            length_path, filter_path = _write_synthetic_dataset(tmpdir)
            figures_dir = tmpdir / "figures"
            tables_dir = tmpdir / "tables"

            rc = MOD.main(
                [
                    "--length-dist",
                    str(length_path),
                    "--filter-summary",
                    str(filter_path),
                    "--figures-dir",
                    str(figures_dir),
                    "--tables-dir",
                    str(tables_dir),
                    "--dpi",
                    "100",
                ]
            )
            self.assertEqual(rc, 0)

            expected_tables = [
                tables_dir / "pirna_length_rpm_matrix.tsv",
                tables_dir / "pirna_length_pct_matrix.tsv",
                tables_dir / "pirna_length_overview_metrics.tsv",
            ]
            expected_figures = [
                figures_dir / "01_length_distribution_overlay.png",
                figures_dir / "01_length_distribution_overlay.pdf",
                figures_dir / "02_length_distribution_heatmap.png",
                figures_dir / "02_length_distribution_heatmap.pdf",
                figures_dir / "03_all_202_samples_faceted_curves.pdf",
                figures_dir / "03_top25_shifted_samples_grid.png",
            ]
            for path in expected_tables + expected_figures:
                self.assertTrue(path.is_file(), f"Expected file missing: {path}")
                self.assertGreater(path.stat().st_size, 0, f"Empty output file: {path}")

            metrics = pd.read_csv(tables_dir / "pirna_length_overview_metrics.tsv", sep="\t")
            self.assertEqual(len(metrics), 30)
            # Natural numeric sort ensures WT_rep2 precedes WT_rep10.
            self.assertEqual(
                metrics["sample"].iloc[:3].tolist(), ["WT_rep1", "WT_rep2", "WT_rep10"]
            )
            # Top shifted knockdown Gene_01 appears right after controls and peaks at 27 nt.
            self.assertEqual(metrics["sample"].iloc[3], "Gene_01")
            gene1 = metrics.set_index("sample").loc["Gene_01"]
            self.assertEqual(int(gene1["peak_length"]), 27)
            self.assertGreater(float(gene1["tvd_vs_control_pct"]), 15.0)
            self.assertAlmostEqual(float(gene1["total_te_rpm"]), 320_000.0, places=2)

            # Gene_02 had length 35 omitted; zero-fill ensures column '35' exists and equals 0.
            rpm_mat = pd.read_csv(tables_dir / "pirna_length_rpm_matrix.tsv", sep="\t")
            gene2_rpm = rpm_mat.set_index("sample").loc["Gene_02"]
            self.assertEqual(float(gene2_rpm["35"]), 0.0)

            # 30 samples at 5x5 per page -> 2 pages.
            self.assertEqual(
                _count_pdf_pages(figures_dir / "03_all_202_samples_faceted_curves.pdf"),
                2,
            )

    def test_validation_rejects_missing_denominator_sample(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            length_path, filter_path = _write_synthetic_dataset(tmpdir, n_knockdowns=2)
            fdf = pd.read_csv(filter_path, sep="\t")
            fdf = fdf[fdf["sample"] != "Gene_01"]
            fdf.to_csv(filter_path, sep="\t", index=False)

            with self.assertRaisesRegex(ValueError, "missing from filter_summary"):
                MOD.load_and_compute_metrics(length_path, filter_path)

    def test_validation_rejects_zero_filtered_reads(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            length_path, filter_path = _write_synthetic_dataset(tmpdir, n_knockdowns=2)
            fdf = pd.read_csv(filter_path, sep="\t")
            fdf.loc[fdf["sample"] == "Gene_01", "filtered_reads"] = 0
            fdf.to_csv(filter_path, sep="\t", index=False)

            with self.assertRaisesRegex(ValueError, "Non-positive filtered_reads"):
                MOD.load_and_compute_metrics(length_path, filter_path)

    def test_validation_rejects_unmatched_control_regex(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            length_path, filter_path = _write_synthetic_dataset(tmpdir, n_knockdowns=2)
            with self.assertRaisesRegex(ValueError, "No samples matched --control-regex"):
                MOD.load_and_compute_metrics(
                    length_path, filter_path, control_regex=r"^NON_EXISTENT_\d+$"
                )

    def test_validation_rejects_duplicate_sample_length(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            length_path, filter_path = _write_synthetic_dataset(tmpdir, n_knockdowns=2)
            ldf = pd.read_csv(length_path, sep="\t")
            dup_row = ldf.iloc[[0]].copy()
            pd.concat([ldf, dup_row], ignore_index=True).to_csv(length_path, sep="\t", index=False)

            with self.assertRaisesRegex(ValueError, "duplicate \\(sample, length\\)"):
                MOD.load_and_compute_metrics(length_path, filter_path)


if __name__ == "__main__":
    unittest.main()
