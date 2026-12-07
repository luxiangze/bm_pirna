"""Generate a 202-sample TE-derived piRNA length distribution overview.

Reads per-sample piRNA length counts and genome-mapped normalization denominators
produced by ``smrna_pirna_workflow``, exports RPM/composition/summary TSV tables to
``data/processed/smrna_pirna_workflow_20261129/``, and generates cohort overview figures
under ``reports/figures/smrna_pirna_workflow_20261129/``.

Input assumptions:
- ``length_distribution.tsv`` contains columns ``sample``, ``length``, and ``count``.
- ``filtered_read_counts.tsv`` contains columns ``sample`` and ``filtered_reads`` with
  strictly positive read counts for every sample present in ``length_distribution.tsv``.
- Control replicates match ``--control-regex`` (default ``^WT_rep\\d+$``).
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from dataclasses import dataclass
import math
from pathlib import Path
import re
from typing import Iterator

from loguru import logger
import matplotlib

# Set headless backend before importing pyplot.
matplotlib.use("Agg")

import matplotlib as mpl  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from bm_pirna.config import FIGURES_DIR, PROCESSED_DATA_DIR, PROJ_ROOT  # noqa: E402

DEFAULT_WORKFLOW_RUN = "smrna_pirna_workflow_20261129"
DEFAULT_LENGTH_DIST = (
    PROJ_ROOT
    / "workflow"
    / DEFAULT_WORKFLOW_RUN
    / "results"
    / "pirna_stats"
    / "length_distribution.tsv"
)
DEFAULT_FILTER_SUMMARY = (
    PROJ_ROOT
    / "workflow"
    / DEFAULT_WORKFLOW_RUN
    / "results"
    / "genome_mapped"
    / "filtered_read_counts.tsv"
)
DEFAULT_FIGURES_DIR = FIGURES_DIR / DEFAULT_WORKFLOW_RUN
DEFAULT_TABLES_DIR = PROCESSED_DATA_DIR / DEFAULT_WORKFLOW_RUN

CONTROL_COLOR = "#0072B2"
HIGHLIGHT_COLOR = "#D55E00"
HIGHLIGHT_TEXT_COLOR = "#B83A00"
BACKGROUND_COLOR = "#BFBFBF"
BAR_DEFAULT_COLOR = "#8FA3B0"

OKABE_ITO_ACCENTS = [
    "#D55E00",
    "#E69F00",
    "#009E73",
    "#CC79A7",
    "#56B4E9",
    "#000000",
    "#8C564B",
    "#332288",
]
HIGHLIGHT_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]
HIGHLIGHT_LINESTYLES: list[str | tuple[int, tuple[int, ...]]] = [
    "-",
    "--",
    "-.",
    ":",
    (0, (5, 1)),
    (0, (3, 1, 1, 1)),
    (0, (6, 2, 1, 2)),
    (0, (1, 1)),
]
SORT_CHOICES = ("tvd", "mean_len", "pct_27_29", "total_rpm", "name")


@dataclass(frozen=True)
class LengthOverviewData:
    """Validated length matrices, control baselines, and per-sample summary metrics."""

    lengths: list[int]
    rpm_df: pd.DataFrame
    pct_df: pd.DataFrame
    delta_pct_df: pd.DataFrame
    metrics_df: pd.DataFrame
    ctrl_rpm_mean: pd.Series
    ctrl_rpm_sd: pd.Series
    ctrl_pct_mean: pd.Series
    ctrl_pct_sd: pd.Series
    ctrl_total_rpm_mean: float
    ctrl_total_rpm_sd: float
    ctrl_mean_len_mean: float
    ctrl_mean_len_sd: float


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for the cohort length overview plotter."""
    parser = argparse.ArgumentParser(
        description="Plot a cohort-wide TE-derived piRNA length distribution overview."
    )
    parser.add_argument(
        "--length-dist",
        type=Path,
        default=DEFAULT_LENGTH_DIST,
        help="Path to pirna_stats/length_distribution.tsv.",
    )
    parser.add_argument(
        "--filter-summary",
        type=Path,
        default=DEFAULT_FILTER_SUMMARY,
        help="Path to genome_mapped/filtered_read_counts.tsv.",
    )
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=DEFAULT_FIGURES_DIR,
        help="Directory for rendered PNG/PDF figures.",
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=DEFAULT_TABLES_DIR,
        help="Directory for exported TSV summary matrices.",
    )
    parser.add_argument(
        "--length-min",
        type=int,
        default=23,
        help="Minimum read length (nt) to include.",
    )
    parser.add_argument(
        "--length-max",
        type=int,
        default=35,
        help="Maximum read length (nt) to include.",
    )
    parser.add_argument(
        "--control-regex",
        type=str,
        default=r"^WT_rep\d+$",
        help="Regex matching control replicate sample names.",
    )
    parser.add_argument(
        "--sort-by",
        choices=SORT_CHOICES,
        default="tvd",
        help="Ordering metric for non-control samples in heatmaps and facets.",
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=6,
        help="Number of top shifted non-control samples to highlight in overlay curves.",
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=300,
        help="Raster output DPI for PNG figures.",
    )
    return parser.parse_args(argv)


def natural_sort_key(name: str) -> tuple[tuple[int, int | str], ...]:
    """Build a natural alphanumeric sort key so WT_rep2 precedes WT_rep10."""
    parts = re.split(r"(\d+)", str(name))
    return tuple((0, int(part)) if part.isdigit() else (1, part.lower()) for part in parts if part)


def _validate_length_table(length_df: pd.DataFrame) -> pd.DataFrame:
    """Validate required columns, types, uniqueness, and non-negativity of counts."""
    required = {"sample", "length", "count"}
    missing = required - set(length_df.columns)
    if missing:
        raise ValueError(f"length_distribution missing required columns: {sorted(missing)}")

    cleaned = length_df[["sample", "length", "count"]].copy()
    if cleaned.isna().any().any():
        raise ValueError("length_distribution contains null values in sample/length/count.")

    cleaned["sample"] = cleaned["sample"].astype(str).str.strip()
    if (cleaned["sample"] == "").any():
        raise ValueError("length_distribution contains empty sample names.")

    cleaned["length"] = pd.to_numeric(cleaned["length"], errors="raise").astype(int)
    cleaned["count"] = pd.to_numeric(cleaned["count"], errors="raise").astype(float)
    if (cleaned["count"] < 0).any():
        raise ValueError("length_distribution contains negative counts.")
    if cleaned.duplicated(subset=["sample", "length"]).any():
        dups = cleaned[cleaned.duplicated(subset=["sample", "length"], keep=False)]
        sample_preview = ", ".join(dups["sample"].drop_duplicates().head(5).tolist())
        raise ValueError(
            f"length_distribution contains duplicate (sample, length) pairs: {sample_preview}"
        )
    return cleaned


def _validate_filter_summary(filter_df: pd.DataFrame, expected_samples: set[str]) -> pd.Series:
    """Validate normalization denominator table and return filtered_reads indexed by sample."""
    required = {"sample", "filtered_reads"}
    missing = required - set(filter_df.columns)
    if missing:
        raise ValueError(f"filter_summary missing required columns: {sorted(missing)}")

    cleaned = filter_df[["sample", "filtered_reads"]].copy()
    if cleaned.isna().any().any():
        raise ValueError("filter_summary contains null values in sample/filtered_reads.")

    cleaned["sample"] = cleaned["sample"].astype(str).str.strip()
    if (cleaned["sample"] == "").any():
        raise ValueError("filter_summary contains empty sample names.")
    if cleaned["sample"].duplicated().any():
        dups = cleaned.loc[cleaned["sample"].duplicated(), "sample"].unique().tolist()
        raise ValueError(f"filter_summary contains duplicate sample entries: {dups[:5]}")

    cleaned["filtered_reads"] = pd.to_numeric(cleaned["filtered_reads"], errors="raise").astype(
        float
    )
    denom_series = cleaned.set_index("sample")["filtered_reads"]

    missing_samples = sorted(expected_samples - set(denom_series.index))
    if missing_samples:
        raise ValueError(
            f"Samples missing from filter_summary ({len(missing_samples)}): {missing_samples[:5]}"
        )

    matched_denom = denom_series.loc[sorted(expected_samples)]
    non_positive = matched_denom[matched_denom <= 0].index.tolist()
    if non_positive:
        raise ValueError(
            f"Non-positive filtered_reads in filter_summary for samples: {non_positive[:5]}"
        )
    return matched_denom


def _window_sum(pct_df: pd.DataFrame, low: int, high: int) -> pd.Series:
    """Sum relative percentages across integer lengths intersecting [low, high]."""
    cols = [col for col in pct_df.columns if low <= int(col) <= high]
    if not cols:
        return pd.Series(0.0, index=pct_df.index)
    return pct_df[cols].sum(axis=1)


def load_and_compute_metrics(
    length_dist_path: Path,
    filter_summary_path: Path,
    length_min: int = 23,
    length_max: int = 35,
    control_regex: str = r"^WT_rep\d+$",
) -> LengthOverviewData:
    """Load TSV inputs, validate assumptions, and compute cohort RPM and shift metrics."""
    if length_min < 1 or length_min > length_max:
        raise ValueError(
            f"Invalid length range [{length_min}, {length_max}]; require 1 <= min <= max."
        )
    if not length_dist_path.is_file():
        raise ValueError(f"Length distribution file not found: {length_dist_path}")
    if not filter_summary_path.is_file():
        raise ValueError(f"Filter summary file not found: {filter_summary_path}")

    try:
        ctrl_pattern = re.compile(control_regex)
    except re.error as exc:
        raise ValueError(f"Invalid --control-regex '{control_regex}': {exc}") from exc

    raw_lengths = _validate_length_table(pd.read_csv(length_dist_path, sep="\t"))
    all_samples = sorted(raw_lengths["sample"].unique(), key=natural_sort_key)
    if not all_samples:
        raise ValueError("length_distribution contains no samples.")

    denom = _validate_filter_summary(
        pd.read_csv(filter_summary_path, sep="\t"), set(all_samples)
    ).reindex(all_samples)

    lengths = list(range(length_min, length_max + 1))
    windowed = raw_lengths[
        (raw_lengths["length"] >= length_min) & (raw_lengths["length"] <= length_max)
    ]
    count_df = (
        windowed.pivot(index="sample", columns="length", values="count")
        .reindex(index=all_samples, columns=lengths, fill_value=0.0)
        .fillna(0.0)
    )
    rpm_df = count_df.div(denom, axis=0) * 1e6
    total_te_reads = count_df.sum(axis=1)
    total_te_rpm = rpm_df.sum(axis=1)

    pct_df = rpm_df.div(total_te_rpm.replace(0.0, np.nan), axis=0).mul(100.0).fillna(0.0)

    is_control = pd.Series(
        [bool(ctrl_pattern.search(sample)) for sample in all_samples],
        index=all_samples,
        dtype=bool,
    )
    n_controls = int(is_control.sum())
    if n_controls == 0:
        raise ValueError(
            f"No samples matched --control-regex '{control_regex}' among {len(all_samples)} samples."
        )

    ddof = 1 if n_controls >= 2 else 0
    ctrl_rpm = rpm_df.loc[is_control]
    ctrl_pct = pct_df.loc[is_control]
    ctrl_rpm_mean = ctrl_rpm.mean(axis=0)
    ctrl_rpm_sd = ctrl_rpm.std(axis=0, ddof=ddof).fillna(0.0)
    ctrl_pct_mean = ctrl_pct.mean(axis=0)
    ctrl_pct_sd = ctrl_pct.std(axis=0, ddof=ddof).fillna(0.0)

    length_arr = np.asarray(lengths, dtype=float)
    weighted_sum = count_df.to_numpy(dtype=float) @ length_arr
    with np.errstate(divide="ignore", invalid="ignore"):
        mean_length = np.where(
            total_te_reads.to_numpy() > 0,
            weighted_sum / total_te_reads.to_numpy(),
            np.nan,
        )
    mean_length_series = pd.Series(mean_length, index=all_samples)
    peak_length = rpm_df.idxmax(axis=1).astype(int)

    if 27 in lengths and 28 in lengths:
        denom_28 = rpm_df[28].replace(0.0, np.nan)
        ratio_27_to_28 = rpm_df[27] / denom_28
    else:
        ratio_27_to_28 = pd.Series(np.nan, index=all_samples)

    delta_pct_df = pct_df.sub(ctrl_pct_mean, axis=1)
    tvd_vs_control_pct = 0.5 * delta_pct_df.abs().sum(axis=1)

    ctrl_total_rpm_mean = float(total_te_rpm.loc[is_control].mean())
    ctrl_total_rpm_sd = float(total_te_rpm.loc[is_control].std(ddof=ddof))
    ctrl_mean_len_mean = float(mean_length_series.loc[is_control].mean())
    ctrl_mean_len_sd = float(mean_length_series.loc[is_control].std(ddof=ddof))

    if np.isnan(ctrl_total_rpm_sd):
        ctrl_total_rpm_sd = 0.0
    if np.isnan(ctrl_mean_len_sd):
        ctrl_mean_len_sd = 0.0

    metrics_df = pd.DataFrame(
        {
            "sample": all_samples,
            "is_control": is_control.to_numpy(),
            "genome_mapped_reads": denom.round().astype(np.int64).to_numpy(),
            "total_te_reads": total_te_reads.round().astype(np.int64).to_numpy(),
            "total_te_rpm": total_te_rpm.to_numpy(),
            "mean_length": mean_length_series.to_numpy(),
            "peak_length": peak_length.to_numpy(),
            "pct_23_26": _window_sum(pct_df, 23, 26).to_numpy(),
            "pct_27_29": _window_sum(pct_df, 27, 29).to_numpy(),
            "pct_30_35": _window_sum(pct_df, 30, 35).to_numpy(),
            "ratio_27_to_28": ratio_27_to_28.to_numpy(),
            "tvd_vs_control_pct": tvd_vs_control_pct.to_numpy(),
            "delta_mean_len_vs_control": (mean_length_series - ctrl_mean_len_mean).to_numpy(),
            "delta_total_rpm_vs_control_pct": (
                (total_te_rpm - ctrl_total_rpm_mean) / ctrl_total_rpm_mean * 100.0
            ).to_numpy(),
        }
    )

    return LengthOverviewData(
        lengths=lengths,
        rpm_df=rpm_df,
        pct_df=pct_df,
        delta_pct_df=delta_pct_df,
        metrics_df=metrics_df,
        ctrl_rpm_mean=ctrl_rpm_mean,
        ctrl_rpm_sd=ctrl_rpm_sd,
        ctrl_pct_mean=ctrl_pct_mean,
        ctrl_pct_sd=ctrl_pct_sd,
        ctrl_total_rpm_mean=ctrl_total_rpm_mean,
        ctrl_total_rpm_sd=ctrl_total_rpm_sd,
        ctrl_mean_len_mean=ctrl_mean_len_mean,
        ctrl_mean_len_sd=ctrl_mean_len_sd,
    )


def _sort_non_controls(non_ctrl_df: pd.DataFrame, sort_by: str) -> pd.DataFrame:
    """Sort non-control sample metrics deterministically according to ``sort_by``."""
    work = non_ctrl_df.copy()
    work["_nat_key"] = work["sample"].map(natural_sort_key)

    if sort_by == "tvd":
        ordered = work.sort_values(
            by=["tvd_vs_control_pct", "sample"],
            ascending=[False, True],
            na_position="last",
        )
    elif sort_by == "mean_len":
        ordered = work.sort_values(
            by=["mean_length", "sample"],
            ascending=[True, True],
            na_position="last",
        )
    elif sort_by == "pct_27_29":
        ordered = work.sort_values(
            by=["pct_27_29", "sample"],
            ascending=[True, True],
            na_position="last",
        )
    elif sort_by == "total_rpm":
        ordered = work.sort_values(
            by=["total_te_rpm", "sample"],
            ascending=[True, True],
            na_position="last",
        )
    elif sort_by == "name":
        ordered = work.sort_values(by=["_nat_key", "sample"], ascending=[True, True])
    else:
        raise ValueError(f"Unsupported sort_by option: {sort_by}")

    return ordered.drop(columns=["_nat_key"])


def order_samples(metrics_df: pd.DataFrame, sort_by: str = "tvd") -> list[str]:
    """Return ordered sample IDs: controls first (natural order), then sorted knockdowns."""
    ctrl_df = metrics_df[metrics_df["is_control"]].copy()
    ctrl_df["_nat_key"] = ctrl_df["sample"].map(natural_sort_key)
    ctrl_ordered = ctrl_df.sort_values(by=["_nat_key", "sample"])["sample"].tolist()

    non_ctrl_df = metrics_df[~metrics_df["is_control"]]
    non_ctrl_ordered = _sort_non_controls(non_ctrl_df, sort_by)["sample"].tolist()
    return ctrl_ordered + non_ctrl_ordered


def export_tables(
    overview: LengthOverviewData,
    tables_dir: Path,
    sort_by: str = "tvd",
) -> tuple[Path, Path, Path]:
    """Export ordered RPM matrix, relative % matrix, and summary metrics TSVs."""
    tables_dir.mkdir(parents=True, exist_ok=True)
    ordered_samples = order_samples(overview.metrics_df, sort_by=sort_by)

    rpm_out = tables_dir / "pirna_length_rpm_matrix.tsv"
    rpm_export = overview.rpm_df.loc[ordered_samples].copy()
    rpm_export.index.name = "sample"
    rpm_export.reset_index().to_csv(rpm_out, sep="\t", index=False, float_format="%.4f")

    pct_out = tables_dir / "pirna_length_pct_matrix.tsv"
    pct_export = overview.pct_df.loc[ordered_samples].copy()
    pct_export.index.name = "sample"
    pct_export.reset_index().to_csv(pct_out, sep="\t", index=False, float_format="%.4f")

    metrics_out = tables_dir / "pirna_length_overview_metrics.tsv"
    metrics_export = overview.metrics_df.set_index("sample").loc[ordered_samples].reset_index()
    metrics_export.to_csv(metrics_out, sep="\t", index=False, float_format="%.4f")

    logger.info(
        "Exported tables ({} samples x {} lengths) to {}",
        len(ordered_samples),
        len(overview.lengths),
        tables_dir,
    )
    return rpm_out, pct_out, metrics_out


@contextmanager
def style_context() -> Iterator[None]:
    """Apply clean publication-oriented Matplotlib styling within a scoped context."""
    rc = {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.8,
        "axes.titlesize": 11.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.5,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "legend.fontsize": 8.5,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.edgecolor": "#CCCCCC",
        "legend.framealpha": 0.92,
    }
    with mpl.rc_context(rc):
        yield


def _style_clean_axes(ax: plt.Axes) -> None:
    """Remove top/right spines and apply subtle gridlines."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle="-", linewidth=0.5, color="#E6E6E6", zorder=0)


def _select_top_shifted_samples(metrics_df: pd.DataFrame, top_n: int) -> list[str]:
    """Select top-N non-control samples ranked by TVD vs control mean."""
    non_ctrl = metrics_df[~metrics_df["is_control"]]
    ordered = non_ctrl.sort_values(by=["tvd_vs_control_pct", "sample"], ascending=[False, True])
    return ordered["sample"].head(top_n).tolist()


def _place_non_overlapping_labels(
    ax: plt.Axes,
    points: list[tuple[float, float, str, str]],
    bg_points: list[tuple[float, float]] | None = None,
) -> None:
    """Place scatter annotations deterministically in axes space without collisions."""
    if not points:
        return

    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()
    xspan = max(xmax - xmin, 1e-9)
    yspan = max(ymax - ymin, 1e-9)

    pts_norm = []
    for idx, (xv, yv, label, color) in enumerate(points):
        xn = (xv - xmin) / xspan
        yn = (yv - ymin) / yspan
        pts_norm.append((idx, xv, yv, xn, yn, label, color))

    bg_norm = [((bx - xmin) / xspan, (by - ymin) / yspan) for bx, by in (bg_points or [])]

    # Initialize label positions pushed slightly away from cohort centroid.
    cx = float(np.mean([p[3] for p in pts_norm]))
    cy = float(np.mean([p[4] for p in pts_norm]))
    positions: list[list[float]] = []
    widths: list[float] = []
    height = 0.048

    for idx, _xv, _yv, xn, yn, label, _color in pts_norm:
        dx = xn - cx
        dy = yn - cy
        norm = math.hypot(dx, dy)
        if norm < 1e-6:
            angle = idx * 0.9
            ux, uy = math.cos(angle), math.sin(angle)
        else:
            ux, uy = dx / norm, dy / norm
        lx = min(0.95, max(0.05, xn + ux * 0.08))
        ly = min(0.94, max(0.06, yn + uy * 0.08))
        positions.append([lx, ly])
        widths.append(max(0.08, min(0.24, 0.0135 * len(label) + 0.025)))

    # Iterative deterministic repulsion against sibling labels, target dots, and nearby points.
    for _ in range(220):
        for i in range(len(positions)):
            fx, fy = 0.0, 0.0
            xi, yi = positions[i]
            wi = widths[i]

            # Gentle spring toward original anchor so leader lines stay short.
            ax_anchor = pts_norm[i][3]
            ay_anchor = pts_norm[i][4]
            fx += (ax_anchor - xi) * 0.022
            fy += (ay_anchor - yi) * 0.022

            # Avoid upper-left legend region in Panel C.
            if xi - wi * 0.5 < 0.36 and yi > 0.78:
                fx += 0.022
                fy -= 0.024

            # Repel from target points and nearby background scatter dots.
            for px, py in [(p[3], p[4]) for p in pts_norm] + bg_norm:
                dx = xi - px
                dy = yi - py
                if abs(dx) < (wi * 0.52 + 0.022) and abs(dy) < (height * 0.60 + 0.022):
                    dist = math.hypot(dx, dy) + 1e-4
                    fx += (dx / dist) * 0.012
                    fy += (dy / dist) * 0.012

            # Repel from other label boxes.
            for j in range(len(positions)):
                if i == j:
                    continue
                xj, yj = positions[j]
                wj = widths[j]
                req_x = 0.5 * (wi + wj) + 0.016
                req_y = height + 0.016
                dx = xi - xj
                dy = yi - yj
                if abs(dx) < req_x and abs(dy) < req_y:
                    overlap_x = req_x - abs(dx)
                    overlap_y = req_y - abs(dy)
                    sx = 1.0 if dx >= 0 else -1.0
                    sy = 1.0 if dy >= 0 else -1.0
                    if overlap_y <= overlap_x * 1.4:
                        fy += sy * overlap_y * 0.35
                    else:
                        fx += sx * overlap_x * 0.25

            # Clamp inside visible axes box leaving margin for text width.
            half_w = 0.5 * wi
            positions[i][0] = min(0.98 - half_w, max(0.02 + half_w, xi + fx))
            positions[i][1] = min(0.95, max(0.05, yi + fy))

    for i, (_idx, xv, yv, _xn, _yn, label, color) in enumerate(pts_norm):
        tx = xmin + positions[i][0] * xspan
        ty = ymin + positions[i][1] * yspan
        ax.annotate(
            label,
            xy=(xv, yv),
            xytext=(tx, ty),
            fontsize=7.8,
            fontweight="semibold",
            color=color,
            ha="center",
            va="center",
            zorder=6,
            arrowprops={
                "arrowstyle": "-",
                "color": "#666666",
                "linewidth": 0.65,
                "shrinkA": 2,
                "shrinkB": 3,
            },
            bbox={
                "boxstyle": "round,pad=0.12",
                "facecolor": "white",
                "edgecolor": "none",
                "alpha": 0.80,
            },
        )


def plot_overlay_figure(
    overview: LengthOverviewData,
    figures_dir: Path,
    top_n: int = 6,
    dpi: int = 300,
) -> tuple[Path, Path]:
    """Create 2x2 cohort overlay & scatter summary figure (PNG and PDF)."""
    lengths = np.asarray(overview.lengths, dtype=int)
    metrics_df = overview.metrics_df
    ctrl_samples = sorted(
        metrics_df.loc[metrics_df["is_control"], "sample"].tolist(),
        key=natural_sort_key,
    )
    non_ctrl_samples = metrics_df.loc[~metrics_df["is_control"], "sample"].tolist()
    top_shifted = _select_top_shifted_samples(metrics_df, top_n)
    top_set = set(top_shifted)

    with style_context():
        fig, axes = plt.subplots(2, 2, figsize=(14.5, 9.5), layout="constrained")
        ax_a, ax_b = axes[0, 0], axes[0, 1]
        ax_c, ax_d = axes[1, 0], axes[1, 1]

        # Panels A (k RPM) and B (% of TE piRNAs) share sample curves & highlights.
        for panel_ax, matrix, ctrl_mean, ctrl_sd, scale, ylabel, panel_title in [
            (
                ax_a,
                overview.rpm_df,
                overview.ctrl_rpm_mean,
                overview.ctrl_rpm_sd,
                1e-3,
                "TE piRNA abundance (k RPM)",
                "A. TE piRNA Length Distribution (Genome-Normalized RPM)",
            ),
            (
                ax_b,
                overview.pct_df,
                overview.ctrl_pct_mean,
                overview.ctrl_pct_sd,
                1.0,
                "Share of TE piRNAs (%)",
                "B. Relative Length Composition (% of TE piRNAs)",
            ),
        ]:
            _style_clean_axes(panel_ax)
            for sample in non_ctrl_samples:
                if sample in top_set:
                    continue
                panel_ax.plot(
                    lengths,
                    matrix.loc[sample].to_numpy() * scale,
                    color=BACKGROUND_COLOR,
                    linewidth=0.65,
                    alpha=0.28,
                    zorder=1,
                )

            mean_vals = ctrl_mean.to_numpy() * scale
            sd_vals = ctrl_sd.to_numpy() * scale
            panel_ax.fill_between(
                lengths,
                np.maximum(0.0, mean_vals - sd_vals),
                mean_vals + sd_vals,
                color=CONTROL_COLOR,
                alpha=0.20,
                zorder=3,
                label=f"WT mean ± 1 SD (n={len(ctrl_samples)})",
            )
            panel_ax.plot(
                lengths,
                mean_vals,
                color=CONTROL_COLOR,
                linewidth=2.3,
                marker="o",
                markersize=4.5,
                zorder=4,
            )

            tvd_lookup = metrics_df.set_index("sample")["tvd_vs_control_pct"]
            for idx, sample in enumerate(top_shifted):
                color = OKABE_ITO_ACCENTS[idx % len(OKABE_ITO_ACCENTS)]
                marker = HIGHLIGHT_MARKERS[idx % len(HIGHLIGHT_MARKERS)]
                ls = HIGHLIGHT_LINESTYLES[idx % len(HIGHLIGHT_LINESTYLES)]
                panel_ax.plot(
                    lengths,
                    matrix.loc[sample].to_numpy() * scale,
                    color=color,
                    linestyle=ls,
                    marker=marker,
                    markersize=4.2,
                    linewidth=1.7,
                    zorder=5,
                    label=f"{sample} (TVD {tvd_lookup[sample]:.1f}%)",
                )

            bg_proxy = Line2D(
                [0],
                [0],
                color=BACKGROUND_COLOR,
                linewidth=1.1,
                alpha=0.75,
                label=f"Other knockdowns (n={max(0, len(non_ctrl_samples) - len(top_shifted))})",
            )
            handles, labels = panel_ax.get_legend_handles_labels()
            handles.append(bg_proxy)
            labels.append(bg_proxy.get_label())
            panel_ax.legend(handles, labels, loc="upper right", fontsize=8.0, handlelength=2.2)

            panel_ax.set_title(panel_title, loc="left", pad=8)
            panel_ax.set_xlabel("Read length (nt)")
            panel_ax.set_ylabel(ylabel)
            panel_ax.set_xticks(lengths)
            panel_ax.set_xlim(lengths[0] - 0.3, lengths[-1] + 0.3)
            ymax = float((matrix.to_numpy() * scale).max())
            panel_ax.set_ylim(0.0, ymax * 1.08 if ymax > 0 else 1.0)

        # Panel C: Mean length vs total TE piRNA abundance scatter.
        _style_clean_axes(ax_c)
        ctrl_df = metrics_df[metrics_df["is_control"]]
        non_ctrl_df = metrics_df[~metrics_df["is_control"]]

        x_lo = overview.ctrl_mean_len_mean - 2.0 * overview.ctrl_mean_len_sd
        x_hi = overview.ctrl_mean_len_mean + 2.0 * overview.ctrl_mean_len_sd
        y_lo_k = (overview.ctrl_total_rpm_mean - 2.0 * overview.ctrl_total_rpm_sd) * 1e-3
        y_hi_k = (overview.ctrl_total_rpm_mean + 2.0 * overview.ctrl_total_rpm_sd) * 1e-3

        ax_c.add_patch(
            Rectangle(
                (x_lo, y_lo_k),
                max(x_hi - x_lo, 1e-6),
                max(y_hi_k - y_lo_k, 1e-6),
                facecolor=CONTROL_COLOR,
                alpha=0.08,
                edgecolor=CONTROL_COLOR,
                linestyle=":",
                linewidth=0.9,
                zorder=1,
            )
        )
        ax_c.axvline(
            overview.ctrl_mean_len_mean,
            color=CONTROL_COLOR,
            linestyle="--",
            linewidth=0.9,
            zorder=1,
        )
        ax_c.axhline(
            overview.ctrl_total_rpm_mean * 1e-3,
            color=CONTROL_COLOR,
            linestyle="--",
            linewidth=0.9,
            zorder=1,
        )

        sc = ax_c.scatter(
            non_ctrl_df["mean_length"],
            non_ctrl_df["total_te_rpm"] * 1e-3,
            c=non_ctrl_df["tvd_vs_control_pct"],
            cmap="YlOrRd",
            vmin=0.0,
            vmax=max(10.0, float(non_ctrl_df["tvd_vs_control_pct"].max())),
            s=36,
            edgecolors="#333333",
            linewidths=0.45,
            alpha=0.92,
            zorder=3,
            label=f"Knockdowns (n={len(non_ctrl_df)})",
        )
        ax_c.scatter(
            ctrl_df["mean_length"],
            ctrl_df["total_te_rpm"] * 1e-3,
            color=CONTROL_COLOR,
            marker="D",
            s=52,
            edgecolors="white",
            linewidths=0.8,
            zorder=4,
            label=f"WT replicates (n={len(ctrl_df)})",
        )

        cbar = fig.colorbar(sc, ax=ax_c, pad=0.02, shrink=0.9)
        cbar.set_label("Shape shift vs WT (TVD, pp)", fontsize=9.0)
        cbar.ax.tick_params(labelsize=8.5)

        # Pad Panel C bounds slightly before computing normalized label positions.
        all_mean_len = metrics_df["mean_length"].dropna()
        all_tot_k = metrics_df["total_te_rpm"] * 1e-3
        x_pad = max(0.05, (float(all_mean_len.max()) - float(all_mean_len.min())) * 0.12)
        y_pad = max(8.0, (float(all_tot_k.max()) - float(all_tot_k.min())) * 0.14)
        ax_c.set_xlim(float(all_mean_len.min()) - x_pad, float(all_mean_len.max()) + x_pad)
        ax_c.set_ylim(float(all_tot_k.min()) - y_pad, float(all_tot_k.max()) + y_pad)

        # Label top shifted knockdowns, peak-27 knockdowns, lowest RPM, and extreme controls.
        label_rows: list[pd.Series] = []
        seen_label_names: set[str] = set()
        for subset in [
            non_ctrl_df.sort_values("tvd_vs_control_pct", ascending=False).head(7),
            non_ctrl_df[non_ctrl_df["peak_length"] != 28],
            non_ctrl_df.sort_values("total_te_rpm", ascending=True).head(3),
            ctrl_df.sort_values("mean_length", ascending=False).head(1),
            ctrl_df.sort_values("total_te_rpm", ascending=True).head(1),
        ]:
            for _, row in subset.iterrows():
                sname = str(row["sample"])
                if sname not in seen_label_names and not pd.isna(row["mean_length"]):
                    seen_label_names.add(sname)
                    label_rows.append(row)

        label_points = [
            (
                float(row["mean_length"]),
                float(row["total_te_rpm"]) * 1e-3,
                str(row["sample"]),
                CONTROL_COLOR if bool(row["is_control"]) else "#7A1C00",
            )
            for row in label_rows
        ]
        bg_points = [
            (float(r["mean_length"]), float(r["total_te_rpm"]) * 1e-3)
            for _, r in metrics_df.dropna(subset=["mean_length"]).iterrows()
        ]
        _place_non_overlapping_labels(ax_c, label_points, bg_points=bg_points)

        wt_band_proxy = Patch(
            facecolor=CONTROL_COLOR,
            alpha=0.12,
            edgecolor=CONTROL_COLOR,
            linestyle=":",
            label="WT mean ± 2 SD",
        )
        h_c, l_c = ax_c.get_legend_handles_labels()
        h_c.append(wt_band_proxy)
        l_c.append(wt_band_proxy.get_label())
        ax_c.legend(h_c, l_c, loc="upper left", fontsize=8.0)
        ax_c.set_title("C. Cohort Screening: Mean Length vs Total Abundance", loc="left", pad=8)
        ax_c.set_xlabel("Weighted mean piRNA length (nt)")
        ax_c.set_ylabel("Total TE piRNA (k RPM; zoomed axis)")

        # Panel D: Individual WT replicates relative length profiles.
        _style_clean_axes(ax_d)
        wt_cmap = plt.get_cmap("tab20")
        wt_linestyles = ["-", "--", "-.", ":"]
        wt_markers = ["o", "s", "^", "v", "D", "P"]
        for idx, wt_name in enumerate(ctrl_samples):
            color = wt_cmap(idx % 20)
            ls = wt_linestyles[idx % len(wt_linestyles)]
            marker = wt_markers[idx % len(wt_markers)]
            ax_d.plot(
                lengths,
                overview.pct_df.loc[wt_name].to_numpy(),
                color=color,
                linestyle=ls,
                marker=marker,
                markersize=3.2,
                linewidth=1.35,
                alpha=0.90,
                label=wt_name,
            )

        ax_d.plot(
            lengths,
            overview.ctrl_pct_mean.to_numpy(),
            color="#111111",
            linestyle="--",
            linewidth=2.2,
            zorder=5,
            label="WT mean",
        )
        ax_d.legend(loc="upper right", ncol=2, fontsize=7.5, handlelength=2.0, columnspacing=1.0)
        ax_d.set_title(f"D. Control Replicate Profiles (n={len(ctrl_samples)})", loc="left", pad=8)
        ax_d.set_xlabel("Read length (nt)")
        ax_d.set_ylabel("Share of TE piRNAs (%)")
        ax_d.set_xticks(lengths)
        ax_d.set_xlim(lengths[0] - 0.3, lengths[-1] + 0.3)
        wt_ymax = float(overview.pct_df.loc[ctrl_samples].to_numpy().max())
        ax_d.set_ylim(0.0, wt_ymax * 1.10 if wt_ymax > 0 else 1.0)

        fig.suptitle(
            f"Bombyx TE-derived piRNA Length Distribution Overview "
            f"(N = {len(metrics_df)} samples: {len(ctrl_samples)} WT, {len(non_ctrl_samples)} knockdowns)\n"
            f"Genome-mapped RPM normalization denominator | Lengths {lengths[0]}-{lengths[-1]} nt",
            fontsize=13.0,
            fontweight="bold",
        )

        figures_dir.mkdir(parents=True, exist_ok=True)
        png_path = figures_dir / "01_length_distribution_overlay.png"
        pdf_path = figures_dir / "01_length_distribution_overlay.pdf"
        fig.savefig(png_path, dpi=dpi)
        fig.savefig(pdf_path)
        plt.close(fig)

    logger.info("Saved overlay figure: {} and {}", png_path, pdf_path)
    return png_path, pdf_path


def plot_heatmap_figure(
    overview: LengthOverviewData,
    figures_dir: Path,
    sort_by: str = "tvd",
    dpi: int = 300,
) -> tuple[Path, Path]:
    """Create aligned 3-column cohort heatmap + delta + total RPM bar figure."""
    ordered_samples = order_samples(overview.metrics_df, sort_by=sort_by)
    metrics_ord = overview.metrics_df.set_index("sample").loc[ordered_samples]
    pct_mat = overview.pct_df.loc[ordered_samples].to_numpy(dtype=float)
    delta_mat = overview.delta_pct_df.loc[ordered_samples].to_numpy(dtype=float)
    total_rpm_k = metrics_ord["total_te_rpm"].to_numpy(dtype=float) * 1e-3

    n_samples = len(ordered_samples)
    n_controls = int(metrics_ord["is_control"].sum())
    lengths = np.asarray(overview.lengths, dtype=int)
    top_shifted = set(_select_top_shifted_samples(overview.metrics_df, top_n=15))

    fig_height = max(8.5, 2.8 + 0.118 * n_samples)
    with style_context():
        fig = plt.figure(figsize=(12.8, fig_height), layout="constrained")
        gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.05, 0.62], wspace=0.06)
        ax_pct = fig.add_subplot(gs[0, 0])
        ax_delta = fig.add_subplot(gs[0, 1], sharey=ax_pct)
        ax_bar = fig.add_subplot(gs[0, 2], sharey=ax_pct)

        pct_vmax = max(42.0, float(np.percentile(pct_mat, 99.5)))
        im_pct = ax_pct.imshow(
            pct_mat,
            aspect="auto",
            interpolation="nearest",
            cmap="viridis",
            vmin=0.0,
            vmax=pct_vmax,
        )
        cbar_pct = fig.colorbar(
            im_pct,
            ax=ax_pct,
            orientation="horizontal",
            location="bottom",
            pad=0.025,
            fraction=0.035,
            aspect=26,
        )
        cbar_pct.set_label("Share of TE piRNAs (%)", fontsize=9.5)
        cbar_pct.ax.tick_params(labelsize=8.5)

        delta_bound = max(8.0, min(12.0, float(np.ceil(np.percentile(np.abs(delta_mat), 99.5)))))
        delta_norm = TwoSlopeNorm(vmin=-delta_bound, vcenter=0.0, vmax=delta_bound)
        im_delta = ax_delta.imshow(
            delta_mat,
            aspect="auto",
            interpolation="nearest",
            cmap="RdBu_r",
            norm=delta_norm,
        )
        cbar_delta = fig.colorbar(
            im_delta,
            ax=ax_delta,
            orientation="horizontal",
            location="bottom",
            pad=0.025,
            fraction=0.035,
            aspect=26,
            extend="both",
        )
        cbar_delta.set_label("Δ vs WT mean (percentage points)", fontsize=9.5)
        cbar_delta.ax.tick_params(labelsize=8.5)

        y_pos = np.arange(n_samples)
        bar_colors = [
            CONTROL_COLOR
            if bool(metrics_ord.loc[s, "is_control"])
            else (HIGHLIGHT_COLOR if s in top_shifted else BAR_DEFAULT_COLOR)
            for s in ordered_samples
        ]
        wt_mean_k = overview.ctrl_total_rpm_mean * 1e-3
        wt_sd_k = overview.ctrl_total_rpm_sd * 1e-3
        ax_bar.axvspan(
            max(0.0, wt_mean_k - wt_sd_k),
            wt_mean_k + wt_sd_k,
            color=CONTROL_COLOR,
            alpha=0.14,
            zorder=1,
        )
        ax_bar.axvline(wt_mean_k, color=CONTROL_COLOR, linestyle="--", linewidth=1.0, zorder=2)
        ax_bar.barh(y_pos, total_rpm_k, height=0.82, color=bar_colors, edgecolor="none", zorder=3)
        ax_bar.set_xlim(0.0, max(float(total_rpm_k.max()) * 1.08, 1.0))
        ax_bar.set_xlabel("Total TE piRNA (k RPM)", fontsize=9.5)
        ax_bar.spines["top"].set_visible(False)
        ax_bar.spines["right"].set_visible(False)
        ax_bar.grid(True, axis="x", linestyle="-", linewidth=0.5, color="#E6E6E6", zorder=0)

        for ax in (ax_pct, ax_delta, ax_bar):
            if 0 < n_controls < n_samples:
                line_color = "white" if ax is ax_pct else "#222222"
                ax.axhline(
                    n_controls - 0.5, color=line_color, linestyle="--", linewidth=1.1, zorder=4
                )

        for ax in (ax_pct, ax_delta):
            ax.set_xticks(np.arange(len(lengths)))
            ax.set_xticklabels([str(x) for x in lengths], fontsize=8.5)
            ax.set_xlabel("Read length (nt)", fontsize=9.5)

        ax_pct.set_yticks(y_pos)
        ax_pct.set_yticklabels(ordered_samples, fontsize=6.4)
        for tick_label, sample_name in zip(ax_pct.get_yticklabels(), ordered_samples):
            if bool(metrics_ord.loc[sample_name, "is_control"]):
                tick_label.set_color(CONTROL_COLOR)
                tick_label.set_fontweight("bold")
            elif sample_name in top_shifted:
                tick_label.set_color(HIGHLIGHT_TEXT_COLOR)
                tick_label.set_fontweight("bold")
            else:
                tick_label.set_color("#222222")

        ax_pct.set_ylim(n_samples - 0.5, -0.5)
        ax_delta.tick_params(axis="y", left=False, labelleft=False)
        ax_bar.tick_params(axis="y", left=False, labelleft=False)

        ax_pct.set_title("A. Relative Length Composition (%)", loc="left", pad=8)
        ax_delta.set_title("B. Shift vs WT Mean (Δ pp)", loc="left", pad=8)
        ax_bar.set_title("C. Total Abundance (k RPM)", loc="left", pad=8)

        fig.suptitle(
            f"All {n_samples} Samples Length Profile Matrix (Sorted by '{sort_by}'; WT replicates at top)",
            fontsize=13.0,
            fontweight="bold",
        )

        figures_dir.mkdir(parents=True, exist_ok=True)
        png_path = figures_dir / "02_length_distribution_heatmap.png"
        pdf_path = figures_dir / "02_length_distribution_heatmap.pdf"
        fig.savefig(png_path, dpi=dpi)
        fig.savefig(pdf_path)
        plt.close(fig)

    logger.info("Saved heatmap figure: {} and {}", png_path, pdf_path)
    return png_path, pdf_path


def plot_faceted_booklet(
    overview: LengthOverviewData,
    figures_dir: Path,
    sort_by: str = "tvd",
    dpi: int = 300,
    nrows: int = 5,
    ncols: int = 5,
) -> tuple[Path, Path]:
    """Generate a multi-page 5x5 faceted PDF booklet and Page-1 top-25 PNG preview."""
    metrics_df = overview.metrics_df
    ctrl_df = metrics_df[metrics_df["is_control"]].copy()
    ctrl_df["_nat_key"] = ctrl_df["sample"].map(natural_sort_key)
    ctrl_ordered = ctrl_df.sort_values(by=["_nat_key", "sample"])["sample"].tolist()

    non_ctrl_ordered = _sort_non_controls(metrics_df[~metrics_df["is_control"]], sort_by)[
        "sample"
    ].tolist()
    # Knockdowns come first so Page 1 highlights the top 25 perturbed profiles.
    booklet_order = non_ctrl_ordered + ctrl_ordered
    metrics_lookup = metrics_df.set_index("sample")
    top_shifted = set(_select_top_shifted_samples(metrics_df, top_n=15))

    lengths = np.asarray(overview.lengths, dtype=int)
    wt_mean_k = overview.ctrl_rpm_mean.to_numpy() * 1e-3
    wt_sd_k = overview.ctrl_rpm_sd.to_numpy() * 1e-3
    global_ymax_k = max(
        float((overview.rpm_df.to_numpy() * 1e-3).max()),
        float((wt_mean_k + wt_sd_k).max()),
        1.0,
    )

    per_page = nrows * ncols
    total_pages = max(1, math.ceil(len(booklet_order) / per_page))
    x_ticks = [x for x in lengths if (x - lengths[0]) % 2 == 0]

    figures_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = figures_dir / "03_all_202_samples_faceted_curves.pdf"
    preview_png_path = figures_dir / "03_top25_shifted_samples_grid.png"

    with style_context(), PdfPages(pdf_path) as pdf:
        for page_idx in range(total_pages):
            chunk = booklet_order[page_idx * per_page : (page_idx + 1) * per_page]
            fig, axes = plt.subplots(
                nrows,
                ncols,
                figsize=(15.0, 10.6),
                sharex=True,
                sharey=True,
                layout="constrained",
            )
            flat_axes = np.asarray(axes).ravel()

            for slot, ax in enumerate(flat_axes):
                if slot >= len(chunk):
                    ax.set_visible(False)
                    continue

                sample = chunk[slot]
                row = metrics_lookup.loc[sample]
                is_ctrl = bool(row["is_control"])
                peak_len = int(row["peak_length"])
                mean_len = float(row["mean_length"])
                tvd_val = float(row["tvd_vs_control_pct"])

                ax.spines["top"].set_visible(False)
                ax.spines["right"].set_visible(False)
                ax.grid(True, linestyle="-", linewidth=0.4, color="#ECECEC", zorder=0)

                ax.fill_between(
                    lengths,
                    np.maximum(0.0, wt_mean_k - wt_sd_k),
                    wt_mean_k + wt_sd_k,
                    color=CONTROL_COLOR,
                    alpha=0.18,
                    zorder=1,
                )
                ax.plot(
                    lengths,
                    wt_mean_k,
                    color=CONTROL_COLOR,
                    linestyle="--",
                    linewidth=1.0,
                    zorder=2,
                )
                curve_color = "#004C7A" if is_ctrl else HIGHLIGHT_COLOR
                ax.plot(
                    lengths,
                    overview.rpm_df.loc[sample].to_numpy() * 1e-3,
                    color=curve_color,
                    linewidth=1.55,
                    zorder=3,
                )

                mean_str = f"{mean_len:.2f}" if not math.isnan(mean_len) else "NA"
                if is_ctrl:
                    title_text = f"[WT] {sample} (μ={mean_str})"
                    title_color = CONTROL_COLOR
                elif sample in top_shifted or peak_len != 28:
                    title_text = f"{sample} (μ={mean_str}, Δ={tvd_val:.1f}%)"
                    title_color = HIGHLIGHT_TEXT_COLOR
                else:
                    title_text = f"{sample} (μ={mean_str}, Δ={tvd_val:.1f}%)"
                    title_color = "#222222"

                ax.set_title(title_text, fontsize=8.4, fontweight="bold", color=title_color, pad=3)
                ax.set_xlim(lengths[0] - 0.3, lengths[-1] + 0.3)
                ax.set_ylim(0.0, global_ymax_k * 1.06)
                ax.set_xticks(x_ticks)
                ax.tick_params(labelsize=7.5)

                if slot // ncols == nrows - 1 or slot + ncols >= len(chunk):
                    ax.tick_params(labelbottom=True)
                if slot % ncols == 0:
                    ax.set_ylabel("k RPM", fontsize=8.0)

            legend_handles = [
                Line2D([0], [0], color=HIGHLIGHT_COLOR, lw=1.6, label="Knockdown sample"),
                Line2D([0], [0], color="#004C7A", lw=1.6, label="WT replicate"),
                Line2D([0], [0], color=CONTROL_COLOR, lw=1.1, ls="--", label="WT mean"),
                Patch(facecolor=CONTROL_COLOR, alpha=0.22, label="WT ± 1 SD"),
            ]
            fig.legend(
                handles=legend_handles,
                loc="upper right",
                ncol=4,
                fontsize=8.2,
                frameon=True,
            )
            fig.suptitle(
                f"Page {page_idx + 1} / {total_pages} — All {len(booklet_order)} Samples vs "
                f"WT Mean ± 1 SD (Genome-Normalized k RPM; Sorted by '{sort_by}')",
                x=0.02,
                ha="left",
                fontsize=11.5,
                fontweight="bold",
            )
            fig.supxlabel("Read length (nt)", fontsize=10.0)

            pdf.savefig(fig)
            if page_idx == 0:
                fig.savefig(preview_png_path, dpi=dpi)
            plt.close(fig)

    logger.info(
        "Saved {}-page faceted PDF booklet ({}) and Page-1 preview ({})",
        total_pages,
        pdf_path,
        preview_png_path,
    )
    return pdf_path, preview_png_path


def _log_summary(overview: LengthOverviewData) -> None:
    """Emit transparent dataset summary statistics via loguru."""
    m = overview.metrics_df
    n_total = len(m)
    n_ctrl = int(m["is_control"].sum())
    n_non_ctrl = n_total - n_ctrl
    ctrl_pct_27_29 = float(m.loc[m["is_control"], "pct_27_29"].mean())
    top5 = _select_top_shifted_samples(m, top_n=5)
    top5_str = ", ".join(
        f"{s} (TVD={m.loc[m['sample'] == s, 'tvd_vs_control_pct'].iloc[0]:.2f}%, "
        f"mean={m.loc[m['sample'] == s, 'mean_length'].iloc[0]:.2f} nt)"
        for s in top5
    )

    logger.info(
        "Cohort summary: {} total samples ({} control, {} non-control), lengths {}-{} nt",
        n_total,
        n_ctrl,
        n_non_ctrl,
        overview.lengths[0],
        overview.lengths[-1],
    )
    logger.info(
        "WT baseline: total_te_rpm={:.1f} ± {:.1f}, mean_len={:.2f} ± {:.2f} nt, "
        "27-29nt share={:.1f}%",
        overview.ctrl_total_rpm_mean,
        overview.ctrl_total_rpm_sd,
        overview.ctrl_mean_len_mean,
        overview.ctrl_mean_len_sd,
        ctrl_pct_27_29,
    )
    if top5:
        logger.info("Top shifted non-control samples: {}", top5_str)


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for cohort piRNA length overview tables and figures."""
    args = parse_args(argv)
    if args.top_n < 1:
        raise ValueError(f"--top-n must be >= 1, got {args.top_n}")
    if args.dpi < 72:
        raise ValueError(f"--dpi must be >= 72, got {args.dpi}")

    overview = load_and_compute_metrics(
        length_dist_path=args.length_dist,
        filter_summary_path=args.filter_summary,
        length_min=args.length_min,
        length_max=args.length_max,
        control_regex=args.control_regex,
    )
    _log_summary(overview)

    export_tables(overview, tables_dir=args.tables_dir, sort_by=args.sort_by)
    plot_overlay_figure(overview, figures_dir=args.figures_dir, top_n=args.top_n, dpi=args.dpi)
    plot_heatmap_figure(overview, figures_dir=args.figures_dir, sort_by=args.sort_by, dpi=args.dpi)
    plot_faceted_booklet(
        overview, figures_dir=args.figures_dir, sort_by=args.sort_by, dpi=args.dpi
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
