#!/usr/bin/env python3
"""Integrate Stage 4 mature piRNA and precursor RNA cluster quantifications across 202 samples.

Combines per-sample smRNA-seq weighted-ELAND3 cluster quantifications and paired
unstranded RNA-seq ``featureCounts`` precursor quantifications against the Stage 3
Master piRNA Cluster Reference. Implements stratified batch-matched baseline
calibration (integrating ``WT_rep1..12``, ``a8ce6030`` endogenous unedited
controls in ``3M``, low-editing quasi-WTs in ``1E``, and unperturbed upper-quartile
controls in ``3E``), separates clean non-exonic Tier 1 clusters (``Tier1A + Tier1B``)
from exonic loci to avoid host-mRNA confounding, classifies KO genes into
transcriptional vs processing/transport quadrants, benchmarks canonical piRNA
positive controls, and exports matrices, report, and a 4-panel figure.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import logging
import math
from pathlib import Path
import statistics
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

LOGGER = logging.getLogger("integrate_precursor_mature")

# Canonical Bombyx piRNA pathway & chromatin positive controls for screen calibration.
POSITIVE_CONTROL_GENES = (
    "Siwi",
    "Ag03",
    "Vasa",
    "Spn-E",
    "Armi",
    "Mael",
    "zuc",
    "Hen1",
    "Qin",
    "DDx43",
    "GTSF1",
    "Vret",
    "Papi",
    "shut",
    "BmACh2",
    "SUGP1",
    "DHX15",
    "RNPS1",
    "Mi-2",
    "FBXL14-E",
    "FBXL14-M",
)

TIER1_LABELS = frozenset({"Tier1_WT_consensus", "Tier1A_core_WT", "Tier1B_high_sens_WT"})
TIER1A_LABELS = frozenset({"Tier1_WT_consensus", "Tier1A_core_WT"})

# Stratified batch baselines calibrated with true WTs + a8ce6030 gRNA indel typing.
M3_ENDOGENOUS_WTS = ("Prep", "MARCH6", "KWMTBOMO05502")
E1_QUASI_WT_RB1 = ("HSPA8", "HSP70-3", "Sec13", "KWMTBOMO04400")
E1_QUASI_WT_RB2 = ("CONT7", "Prp18", "KWMTBOMO01431")
E1_QUASI_WT_ALL = E1_QUASI_WT_RB1 + E1_QUASI_WT_RB2
# 3E upper-quartile unperturbed KO cohort (strictly excludes MSANTD3 NMD-knockout outlier).
E3_UNPERTURBED_KO_REFS = ("wdp", "HmgD", "shut", "Txnl1")
W5M_TRUE_WTS = ("WT_rep2", "WT_rep3", "WT_rep8", "WT_rep9", "WT_rep10")
W5E_TRUE_WTS = ("WT_rep4", "WT_rep5", "WT_rep6", "WT_rep7", "WT_rep11")

# Okabe-Ito colorblind-safe palette
OKABE_BLUE = "#0072B2"
OKABE_VERMILION = "#D55E00"
OKABE_GREEN = "#009E73"
OKABE_AMBER = "#E69F00"
OKABE_PURPLE = "#CC79A7"
OKABE_SKY = "#56B4E9"
OKABE_GREY = "#8C8C8C"

QUADRANT_COLORS = {
    "Q1_transcriptional_repressor": OKABE_AMBER,
    "Q2a_processing_precursor_accum": OKABE_VERMILION,
    "Q2b_processing_or_stability_loss": OKABE_PURPLE,
    "Q3_transcriptional_activator": OKABE_BLUE,
    "Q4_discordant_mature_up": OKABE_GREEN,
    "Q5_precursor_only_up": "#B8860B",
    "Q6_precursor_only_down": OKABE_SKY,
    "neutral_WT_like": OKABE_GREY,
    "smrna_only_no_rna": "#CCCCCC",
}


def _safe_median(vals: list[float], default: float = 0.0) -> float:
    return float(statistics.median(vals)) if vals else default


def _safe_sd(vals: list[float]) -> float:
    return float(statistics.stdev(vals)) if len(vals) >= 2 else 0.0


def _log2fc(val: float, baseline: float, pseudocount: float) -> float:
    return math.log2((max(0.0, val) + pseudocount) / (max(0.0, baseline) + pseudocount))


def _pearson_and_spearman(xs: list[float], ys: list[float]) -> tuple[float, float]:
    if len(xs) < 3:
        return 0.0, 0.0
    ax = np.asarray(xs, dtype=np.float64)
    ay = np.asarray(ys, dtype=np.float64)
    if np.std(ax) < 1e-12 or np.std(ay) < 1e-12:
        return 0.0, 0.0
    pearson = float(np.corrcoef(ax, ay)[0, 1])
    rx = np.argsort(np.argsort(ax, kind="mergesort")).astype(np.float64)
    ry = np.argsort(np.argsort(ay, kind="mergesort")).astype(np.float64)
    spearman = float(np.corrcoef(rx, ry)[0, 1])
    return pearson, spearman


def classify_quadrant(
    precursor_lfc: float | None,
    mature_lfc: float | None,
    precursor_thresh: float = 0.50,
    mature_thresh: float = 0.585,
) -> str:
    """Assign functional regulator class from precursor RNA and mature piRNA log2FC."""
    if mature_lfc is None:
        return "rna_only_no_smrna"
    if precursor_lfc is None:
        return "smrna_only_no_rna"

    pre_up = precursor_lfc >= precursor_thresh
    pre_dn = precursor_lfc <= -precursor_thresh
    mat_up = mature_lfc >= mature_thresh
    mat_dn = mature_lfc <= -mature_thresh

    if pre_up and mat_up:
        return "Q1_transcriptional_repressor"
    if pre_up and mat_dn:
        return "Q2a_processing_precursor_accum"
    if (not pre_up and not pre_dn) and mat_dn:
        return "Q2b_processing_or_stability_loss"
    if pre_dn and mat_dn:
        return "Q3_transcriptional_activator"
    if (pre_dn or (not pre_up and not pre_dn)) and mat_up:
        return "Q4_discordant_mature_up"
    if pre_up:
        return "Q5_precursor_only_up"
    if pre_dn:
        return "Q6_precursor_only_down"
    return "neutral_WT_like"


def resolve_stratified_baseline(
    stratum: str,
    cell_type: str,
    rna_batch: str,
    available_samples: set[str],
    wt_by_ct: dict[str, list[str]],
    wt_all: list[str],
    samples_by_stratum: dict[str, list[str]],
) -> tuple[list[str], str, list[str], str]:
    """Resolve primary & sensitivity baseline sample lists for a given stratum and modality."""
    preferred: list[str] = []
    primary_type = ""
    sens_list: list[str] = []
    sens_type = ""

    if stratum == "4M":
        preferred = ["WT_rep1"]
        primary_type = "same_batch_WT"
        sens_list = list(wt_all)
        sens_type = "all_WT_median"
    elif stratum == "5M":
        preferred = list(W5M_TRUE_WTS)
        primary_type = "same_batch_WT"
        sens_list = list(wt_all)
        sens_type = "all_WT_median"
    elif stratum == "5E":
        preferred = list(W5E_TRUE_WTS)
        primary_type = "same_batch_WT"
        sens_list = list(wt_all)
        sens_type = "all_WT_median"
    elif stratum == "6M":
        preferred = ["WT_rep12"]
        primary_type = "same_batch_WT"
        sens_list = list(wt_all)
        sens_type = "all_WT_median"
    elif stratum == "3M":
        preferred = list(M3_ENDOGENOUS_WTS)
        primary_type = "endogenous_unedited_WT"
        sens_list = list(samples_by_stratum.get("3M", []))
        sens_type = "stratum_3M_median"
    elif stratum == "1E":
        if rna_batch == "1":
            preferred = list(E1_QUASI_WT_RB1)
            primary_type = "quasi_WT_low_edit_rb1"
        elif rna_batch == "2":
            preferred = list(E1_QUASI_WT_RB2)
            primary_type = "quasi_WT_low_edit_rb2"
        else:
            preferred = list(E1_QUASI_WT_ALL)
            primary_type = "quasi_WT_low_edit_1E_pool"
        sens_list = list(samples_by_stratum.get("1E", []))
        sens_type = "stratum_1E_median"
    elif stratum == "3E":
        preferred = list(E3_UNPERTURBED_KO_REFS)
        primary_type = "upper_quartile_unperturbed_KO_caution"
        sens_list = list(E1_QUASI_WT_ALL)
        sens_type = "cross_stratum_1E_quasi_WT"
    elif stratum == "2E":
        preferred = list(E1_QUASI_WT_ALL)
        primary_type = "cross_stratum_1E_quasi_WT_caution"
        sens_list = list(wt_by_ct.get("E", [])) or list(wt_all)
        sens_type = "WT_E_all"
    else:
        preferred = list(wt_by_ct.get(cell_type, [])) or list(wt_all)
        primary_type = "cell_type_WT"
        sens_list = list(wt_all)
        sens_type = "all_WT_median"

    primary_avail = [s for s in preferred if s in available_samples]
    if not primary_avail:
        ct_wts = [w for w in wt_by_ct.get(cell_type, []) if w in available_samples]
        if len(ct_wts) >= 2:
            primary_avail = ct_wts
            primary_type = "fallback_cell_WT"
        else:
            primary_avail = [w for w in wt_all if w in available_samples]
            primary_type = "fallback_all_WT"

    sens_avail = [s for s in sens_list if s in available_samples]
    if not sens_avail:
        sens_avail = [w for w in wt_all if w in available_samples]
        sens_type = "fallback_all_WT"

    return primary_avail, primary_type, sens_avail, sens_type


def _write_matrix_tsv(
    out_path: Path,
    row_id_col: str,
    row_ids: list[str],
    samples: list[str],
    values: dict[str, dict[str, float]],
    decimals: int = 4,
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow([row_id_col, *samples])
        for rid in row_ids:
            row_vals = values.get(rid, {})
            writer.writerow(
                [rid]
                + [
                    ""
                    if s not in row_vals or math.isnan(row_vals[s])
                    else f"{row_vals[s]:.{decimals}f}"
                    for s in samples
                ]
            )


def _annotate_non_overlapping(
    ax: plt.Axes,
    points: list[tuple[float, float, str]],
    base_fontsize: float = 7.0,
    avoid_points: list[tuple[float, float]] | None = None,
) -> None:
    """Place scatter annotations in point-space using width-aware box collision avoidance."""
    if not points:
        return

    fig = ax.figure
    pos = ax.get_position()
    panel_w_pts = max(120.0, float(fig.get_figwidth()) * float(pos.width) * 72.0)
    panel_h_pts = max(120.0, float(fig.get_figheight()) * float(pos.height) * 72.0)
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    x_span = max(1e-6, float(x1 - x0))
    y_span = max(1e-6, float(y1 - y0))

    def to_pts(xv: float, yv: float) -> tuple[float, float]:
        return ((xv - x0) / x_span * panel_w_pts, (yv - y0) / y_span * panel_h_pts)

    anchor_pts = [to_pts(px, py) for px, py in (avoid_points or [(p[0], p[1]) for p in points])]
    # Add legend safe-zone box in lower-left if desired? Keep general margin guard [6..panel-6].
    placed_boxes: list[tuple[float, float, float, float]] = []

    # Sort farthest from data origin first so strongest hits claim tightest slots.
    ordered = sorted(points, key=lambda p: -(p[0] ** 2 + p[1] ** 2))

    # Build multi-radius (ox, oy) candidates in points (12 angles x 6 radii)
    radii = [8.0, 16.0, 26.0, 38.0, 52.0, 68.0]
    angles_deg = [25, 155, -25, -155, 65, 115, -65, -115, 0, 180, 90, -90]

    for x, y, label in ordered:
        ax_px, ax_py = to_pts(x, y)
        box_w = max(22.0, len(label) * base_fontsize * 0.62 + 5.0)
        box_h = base_fontsize * 1.45 + 4.0

        # Prefer pushing away from (0,0) and spread dense clusters vertically/radially
        dir_x = 1.0 if x >= 0 else -1.0
        dir_y = 1.0 if y >= 0 else -1.0
        candidates: list[tuple[float, float]] = []
        for r in radii:
            for deg in angles_deg:
                rad = math.radians(deg)
                ox = r * math.cos(rad)
                oy = r * math.sin(rad)
                # Bias first-pass exploration outward along quadrant direction
                candidates.append((ox * dir_x, oy * dir_y))
            for deg in angles_deg:
                rad = math.radians(deg)
                candidates.append((-r * math.cos(rad) * dir_x, -r * math.sin(rad) * dir_y))

        best_score = float("inf")
        best_offset = (8.0 * dir_x, 8.0 * dir_y)
        best_box = (ax_px, ax_px + box_w, ax_py, ax_py + box_h)

        for ox, oy in candidates:
            ha_left = ox >= 0
            lx0 = (ax_px + ox) if ha_left else (ax_px + ox - box_w)
            lx1 = lx0 + box_w
            ly0 = ax_py + oy - (box_h * 0.25 if oy >= 0 else box_h * 0.85)
            ly1 = ly0 + box_h

            # Strong penalty for clipping outside plot area or entering lower-left legend region
            margin = 5.0
            clip_pen = 0.0
            if (
                lx0 < margin
                or lx1 > panel_w_pts - margin
                or ly0 < margin
                or ly1 > panel_h_pts - margin
            ):
                clip_pen += 5000.0
            if lx0 < panel_w_pts * 0.36 and ly0 < panel_h_pts * 0.24:
                clip_pen += 1500.0

            box_overlap = 0.0
            for bx0, bx1, by0, by1 in placed_boxes:
                iw = max(0.0, min(lx1, bx1) - max(lx0, bx0) + 2.0)
                ih = max(0.0, min(ly1, by1) - max(ly0, by0) + 1.5)
                if iw > 0.0 and ih > 0.0:
                    box_overlap += iw * ih + 200.0

            dot_hits = sum(
                1
                for dpx, dpy in anchor_pts
                if (lx0 - 2.0) <= dpx <= (lx1 + 2.0) and (ly0 - 2.0) <= dpy <= (ly1 + 2.0)
            )
            dist_pen = math.hypot(ox, oy) * 0.12
            score = clip_pen + box_overlap * 10.0 + dot_hits * 35.0 + dist_pen
            if score < best_score:
                best_score = score
                best_offset = (ox, oy)
                best_box = (lx0, lx1, ly0, ly1)
                if clip_pen == 0.0 and box_overlap == 0.0 and dot_hits == 0:
                    break

        placed_boxes.append(best_box)
        ha = "left" if best_offset[0] >= 0 else "right"
        va = "bottom" if best_offset[1] >= 0 else "top"
        ax.annotate(
            label,
            xy=(x, y),
            xytext=(round(best_offset[0], 1), round(best_offset[1], 1)),
            textcoords="offset points",
            ha=ha,
            va=va,
            fontsize=base_fontsize,
            fontweight="bold",
            color="#111111",
            arrowprops={
                "arrowstyle": "-",
                "color": "#777777",
                "lw": 0.55,
                "shrinkA": 0,
                "shrinkB": 2,
            },
        )


def _plot_integration_figure(
    summary_rows: list[dict[str, object]],
    fig_png: Path,
    fig_pdf: Path,
    precursor_thresh: float,
    mature_thresh: float,
) -> None:
    """Create 4-panel stratified precursor-vs-mature piRNA screen integration figure."""
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(15.5, 11.5), constrained_layout=True)

    paired_ko = [
        r
        for r in summary_rows
        if r["is_wt"] == "false"
        and r["has_smrna"] == "true"
        and r["has_rna"] == "true"
        and r["precursor_unique_clean_lfc"] != ""
        and r["mature_non_pirna_clean_lfc"] != ""
    ]
    paired_wt = [
        r
        for r in summary_rows
        if r["is_wt"] == "true"
        and r["has_smrna"] == "true"
        and r["has_rna"] == "true"
        and r["precursor_unique_clean_lfc"] != ""
        and r["mature_non_pirna_clean_lfc"] != ""
    ]
    smrna_ko = [r for r in summary_rows if r["is_wt"] == "false" and r["has_smrna"] == "true"]
    pos_set = set(POSITIVE_CONTROL_GENES)

    # Panel A: Stratified 4-Quadrant Precursor RNA (Unique NH==1) vs Mature piRNA log2FC
    ax_a = axes[0, 0]
    by_quad: dict[str, list[dict[str, object]]] = defaultdict(list)
    for r in paired_ko:
        by_quad[str(r["quadrant_clean"])].append(r)

    for quad, col in QUADRANT_COLORS.items():
        qrows = by_quad.get(quad, [])
        if not qrows:
            continue
        ax_a.scatter(
            [float(r["precursor_unique_clean_lfc"]) for r in qrows],
            [float(r["mature_non_pirna_clean_lfc"]) for r in qrows],
            s=36,
            color=col,
            alpha=0.80,
            edgecolors="black",
            linewidths=0.4,
            label=f"{quad} (n={len(qrows)})",
        )
    if paired_wt:
        ax_a.scatter(
            [float(r["precursor_unique_clean_lfc"]) for r in paired_wt],
            [float(r["mature_non_pirna_clean_lfc"]) for r in paired_wt],
            s=36,
            color="#222222",
            marker="s",
            alpha=0.85,
            label=f"WT controls (n={len(paired_wt)})",
        )

    ax_a.axvline(precursor_thresh, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_a.axvline(-precursor_thresh, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_a.axhline(mature_thresh, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_a.axhline(-mature_thresh, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_a.axvline(0.0, color="#BBBBBB", linestyle=":", linewidth=0.7)
    ax_a.axhline(0.0, color="#BBBBBB", linestyle=":", linewidth=0.7)

    # Pad axes gently before placing non-overlapping labels.
    if paired_ko:
        xs_a = [float(r["precursor_unique_clean_lfc"]) for r in paired_ko]
        ys_a = [float(r["mature_non_pirna_clean_lfc"]) for r in paired_ko]
        ax_a.set_xlim(min(xs_a + [-1.2]) - 0.35, max(xs_a + [1.2]) + 0.35)
        ax_a.set_ylim(min(ys_a + [-1.5]) - 0.35, max(ys_a + [1.0]) + 0.45)

    # Highlight strongest non-neutral hits + canonical positive controls with visible shifts.
    key_pos_show = {
        "Siwi",
        "Vasa",
        "Armi",
        "Hsp90",
        "DDx43",
        "Papi",
        "Ag03",
        "GTSF1",
        "Mi-2",
    }
    non_pos_outliers = sorted(
        [
            r
            for r in paired_ko
            if str(r["sample_id"]) not in pos_set and str(r["quadrant_clean"]) != "neutral_WT_like"
        ],
        key=lambda r: -(
            float(r["precursor_unique_clean_lfc"]) ** 2
            + float(r["mature_non_pirna_clean_lfc"]) ** 2
        ),
    )[:11]
    label_ids_a = key_pos_show | {str(r["sample_id"]) for r in non_pos_outliers}
    pts_a = [
        (
            float(r["precursor_unique_clean_lfc"]),
            float(r["mature_non_pirna_clean_lfc"]),
            str(r["sample_id"]),
        )
        for r in paired_ko
        if str(r["sample_id"]) in label_ids_a
    ]
    all_pts_a = [
        (float(r["precursor_unique_clean_lfc"]), float(r["mature_non_pirna_clean_lfc"]))
        for r in paired_ko
    ]
    _annotate_non_overlapping(ax_a, pts_a[:20], base_fontsize=6.6, avoid_points=all_pts_a)

    ax_a.set_xlabel("Precursor RNA log2FC vs batch ref (Unique NH==1, clean Tier 1)")
    ax_a.set_ylabel("Mature piRNA log2FC vs batch ref (non-piRNA-anchored RPM)")
    ax_a.set_title("A. Batch-Calibrated Precursor RNA vs Mature piRNA 4-Quadrant")
    ax_a.legend(loc="lower left", frameon=True, framealpha=0.88, edgecolor="#CCCCCC", fontsize=6.6)

    # Panel B: Unique (NH==1) vs Fractional (Nmax=20) Precursor RNA log2FC concordance
    ax_b = axes[0, 1]
    if paired_ko:
        xs_b = [float(r["precursor_unique_clean_lfc"]) for r in paired_ko]
        ys_b = [float(r["precursor_frac_clean_lfc"]) for r in paired_ko]
        pearson_r, spearman_r = _pearson_and_spearman(xs_b, ys_b)
        is_pos = [str(r["sample_id"]) in pos_set for r in paired_ko]
        ax_b.scatter(
            [x for x, p in zip(xs_b, is_pos) if not p],
            [y for y, p in zip(ys_b, is_pos) if not p],
            s=30,
            color=OKABE_SKY,
            alpha=0.72,
            edgecolors="black",
            linewidths=0.3,
            label="KO samples",
        )
        ax_b.scatter(
            [x for x, p in zip(xs_b, is_pos) if p],
            [y for y, p in zip(ys_b, is_pos) if p],
            s=48,
            color=OKABE_VERMILION,
            alpha=0.92,
            edgecolors="black",
            linewidths=0.6,
            label="Positive controls",
        )
        lo = min(xs_b + ys_b + [-1.0]) - 0.25
        hi = max(xs_b + ys_b + [1.0]) + 0.25
        ax_b.set_xlim(lo, hi)
        ax_b.set_ylim(lo, hi)
        ax_b.plot(
            [lo, hi], [lo, hi], color=OKABE_GREY, linestyle="--", linewidth=0.9, label="y = x"
        )
        ax_b.text(
            0.03,
            0.84,
            f"Pearson r = {pearson_r:.3f}\nSpearman rho = {spearman_r:.3f}",
            transform=ax_b.transAxes,
            fontsize=8,
            bbox={"boxstyle": "round,pad=0.3", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
        )
        # Annotate top positive and negative precursor extremes + discordant Unique vs Frac hits
        pos_extremes = sorted(paired_ko, key=lambda r: -float(r["precursor_unique_clean_lfc"]))[:6]
        neg_extremes = sorted(paired_ko, key=lambda r: float(r["precursor_unique_clean_lfc"]))[:3]
        seen_b: set[str] = set()
        top_b: list[dict[str, object]] = []
        for r in pos_extremes + neg_extremes:
            sid_b = str(r["sample_id"])
            if sid_b not in seen_b:
                seen_b.add(sid_b)
                top_b.append(r)
        all_pts_b = [
            (float(r["precursor_unique_clean_lfc"]), float(r["precursor_frac_clean_lfc"]))
            for r in paired_ko
        ]
        _annotate_non_overlapping(
            ax_b,
            [
                (
                    float(r["precursor_unique_clean_lfc"]),
                    float(r["precursor_frac_clean_lfc"]),
                    str(r["sample_id"]),
                )
                for r in top_b
            ],
            base_fontsize=6.8,
            avoid_points=all_pts_b,
        )
    ax_b.set_xlabel("Precursor RNA log2FC (Unique NH==1, zero TE bleed-through)")
    ax_b.set_ylabel("Precursor RNA log2FC (Fractional Nmax=20)")
    ax_b.set_title("B. Precursor Unique vs Fractional Concordance (Clean Tier 1)")
    ax_b.legend(loc="upper left", frameon=True, framealpha=0.88, edgecolor="#CCCCCC", fontsize=7.5)

    # Panel C: Batch-calibrated Tier 1 Delta 1U% vs Delta 10A%
    ax_c = axes[1, 0]
    if smrna_ko:
        xs_c = [float(r["delta_1U_pct"]) for r in smrna_ko]
        ys_c = [float(r["delta_10A_pct"]) for r in smrna_ko]
        is_pos = [str(r["sample_id"]) in pos_set for r in smrna_ko]
        ax_c.scatter(
            [x for x, p in zip(xs_c, is_pos) if not p],
            [y for y, p in zip(ys_c, is_pos) if not p],
            s=30,
            color=OKABE_BLUE,
            alpha=0.70,
            edgecolors="black",
            linewidths=0.3,
            label="Other KO samples",
        )
        ax_c.scatter(
            [x for x, p in zip(xs_c, is_pos) if p],
            [y for y, p in zip(ys_c, is_pos) if p],
            s=48,
            color=OKABE_VERMILION,
            alpha=0.92,
            edgecolors="black",
            linewidths=0.6,
            label="Positive controls",
        )
        ax_c.set_xlim(min(xs_c + [-5.0]) - 2.0, max(xs_c + [5.0]) + 2.0)
        ax_c.set_ylim(min(ys_c + [-5.0]) - 2.0, max(ys_c + [5.0]) + 2.0)

        top_c_ids = {"Siwi", "Vasa", "Armi"} | {
            str(r["sample_id"])
            for r in sorted(
                smrna_ko,
                key=lambda r: -(abs(float(r["delta_1U_pct"])) + abs(float(r["delta_10A_pct"]))),
            )[:11]
        }
        pts_c = [
            (float(r["delta_1U_pct"]), float(r["delta_10A_pct"]), str(r["sample_id"]))
            for r in smrna_ko
            if str(r["sample_id"]) in top_c_ids
        ]
        all_pts_c = [(float(r["delta_1U_pct"]), float(r["delta_10A_pct"])) for r in smrna_ko]
        _annotate_non_overlapping(ax_c, pts_c[:14], base_fontsize=6.6, avoid_points=all_pts_c)
    ax_c.axvline(0.0, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_c.axhline(0.0, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_c.set_xlabel("Tier 1 Cluster Δ1U vs batch ref (percentage points)")
    ax_c.set_ylabel("Tier 1 Cluster Δ10A vs batch ref (percentage points)")
    ax_c.set_title("C. Batch-Calibrated Primary (1U) vs Ping-Pong (10A) Shifts")
    ax_c.legend(loc="lower left", frameon=True, framealpha=0.88, edgecolor="#CCCCCC", fontsize=7.5)

    # Panel D: Multi-metric heatmap of Canonical Positive Controls
    ax_d = axes[1, 1]
    pos_rows = [
        r for r in summary_rows if str(r["sample_id"]) in pos_set and r["has_smrna"] == "true"
    ]
    pos_rows.sort(key=lambda r: POSITIVE_CONTROL_GENES.index(str(r["sample_id"])))
    if pos_rows:
        metric_cols = [
            ("precursor_unique_clean_lfc", "Pre-RNA\nUniq LFC"),
            ("precursor_frac_clean_lfc", "Pre-RNA\nFrac LFC"),
            ("mature_non_pirna_clean_lfc", "Mat-piRNA\nNonPi LFC"),
            ("mature_mapped_all_tier1_lfc", "Mat-piRNA\nMap LFC"),
            ("global_24_31_ratio_lfc", "Global\n24-31/NonPi"),
        ]
        mat = np.full((len(pos_rows), len(metric_cols)), np.nan, dtype=np.float64)
        for i, r in enumerate(pos_rows):
            for j, (col_key, _) in enumerate(metric_cols):
                val = r.get(col_key, "")
                if val != "" and val is not None:
                    mat[i, j] = float(val)

        cmap = plt.get_cmap("RdBu_r").copy()
        cmap.set_bad(color="#EFEFEF")
        im = ax_d.imshow(mat, cmap=cmap, vmin=-2.5, vmax=2.5, aspect="auto")
        ax_d.set_xticks(list(range(len(metric_cols))))
        ax_d.set_xticklabels([lbl for _, lbl in metric_cols], fontsize=8)
        ax_d.set_yticks(list(range(len(pos_rows))))
        ax_d.set_yticklabels(
            [f"{r['sample_id']} ({r['stratum']})" for r in pos_rows], fontsize=7.5
        )
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                if not np.isnan(mat[i, j]):
                    txt_col = "white" if abs(mat[i, j]) > 1.4 else "black"
                    ax_d.text(
                        j,
                        i,
                        f"{mat[i, j]:.2f}",
                        ha="center",
                        va="center",
                        fontsize=6.5,
                        color=txt_col,
                    )
                else:
                    ax_d.text(j, i, "NA", ha="center", va="center", fontsize=6.5, color="#777777")
        fig.colorbar(im, ax=ax_d, fraction=0.046, pad=0.04, label="log2FC vs batch ref")
        ax_d.set_title(f"D. Canonical Positive Controls Calibration (n={len(pos_rows)})")
    else:
        ax_d.text(0.5, 0.5, "No positive control samples loaded", ha="center", va="center")
        ax_d.set_axis_off()

    fig_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_png, dpi=300)
    fig.savefig(fig_pdf)
    plt.close(fig)


def integrate_precursor_mature(
    manifest_path: Path,
    master_clusters_tsv: Path,
    smrna_quant_dir: Path,
    rna_quant_dir: Path | None,
    out_data_dir: Path,
    out_fig_dir: Path,
    ko_indel_tsv: Path | None = None,
    precursor_lfc_thresh: float = 0.50,
    mature_lfc_thresh: float = 0.585,
    smrna_pseudocount: float = 1.0,
    rna_pseudocount: float = 0.1,
) -> dict[str, int]:
    """Run full stratified cross-omics aggregation, normalization, 4-quadrant classification, and reporting."""
    with manifest_path.open("r", encoding="utf-8", newline="") as fh:
        manifest_rows = list(csv.DictReader(fh, delimiter="\t"))
    with master_clusters_tsv.open("r", encoding="utf-8", newline="") as fh:
        master_rows = list(csv.DictReader(fh, delimiter="\t"))

    if not manifest_rows or not master_rows:
        raise ValueError("Manifest and master_pirna_clusters.tsv must be non-empty.")

    # Optional KO gRNA indel metadata from a8ce6030
    indel_by_sample: dict[str, dict[str, str]] = {}
    if ko_indel_tsv is not None and ko_indel_tsv.is_file():
        with ko_indel_tsv.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                s = row.get("sample", "").strip()
                if s:
                    indel_by_sample[s] = row
        LOGGER.info(
            "Loaded KO indel annotations for %d samples from %s",
            len(indel_by_sample),
            ko_indel_tsv,
        )

    # Map parent cluster -> unstranded locus & metadata (supporting Tier1A/Tier1B/Tier2 & legacy Tier1_WT_consensus)
    cluster_to_locus: dict[str, str] = {}
    locus_meta: dict[str, dict[str, object]] = {}
    for row in master_rows:
        cid = row["cluster_id"]
        lid = row["unstranded_locus_id"] or cid
        cluster_to_locus[cid] = lid
        t_val = row["tier"]
        is_t1 = t_val in TIER1_LABELS or row.get("tier_group") == "Tier1_WT"
        is_t1a = t_val in TIER1A_LABELS
        if lid not in locus_meta:
            locus_meta[lid] = {
                "tier": t_val,
                "is_tier1": is_t1,
                "is_tier1a": is_t1a,
                "tier_group": "Tier1_WT" if is_t1 else "Tier2_KO_specific",
                "rna_confound_class": row["rna_confound_class"],
                "genomic_context": row["genomic_context"],
            }
        else:
            if is_t1:
                locus_meta[lid]["is_tier1"] = True
                locus_meta[lid]["tier_group"] = "Tier1_WT"
                if is_t1a:
                    locus_meta[lid]["is_tier1a"] = True
                    locus_meta[lid]["tier"] = t_val
            if row["rna_confound_class"] != "clean_non_exonic":
                locus_meta[lid]["rna_confound_class"] = row["rna_confound_class"]

    all_loci = sorted(locus_meta.keys())
    tier1_loci = [lid for lid in all_loci if locus_meta[lid]["is_tier1"]]
    tier1_loci_set = set(tier1_loci)
    clean_tier1_loci = [
        lid for lid in tier1_loci if locus_meta[lid]["rna_confound_class"] == "clean_non_exonic"
    ]
    if not clean_tier1_loci:
        clean_tier1_loci = list(tier1_loci)

    tier1a_loci = [lid for lid in all_loci if locus_meta[lid]["is_tier1a"]]
    clean_tier1a_loci = [
        lid for lid in tier1a_loci if locus_meta[lid]["rna_confound_class"] == "clean_non_exonic"
    ]
    if not clean_tier1a_loci:
        clean_tier1a_loci = list(clean_tier1_loci)

    # Load per-sample smRNA quantification files
    smrna_samples_loaded: list[str] = []
    arm_ids_order: list[str] = []
    arm_rpm_mapped: dict[str, dict[str, float]] = defaultdict(dict)
    arm_rpm_non_pirna: dict[str, dict[str, float]] = defaultdict(dict)
    arm_uniq_rpm: dict[str, dict[str, float]] = defaultdict(dict)
    arm_1u: dict[str, dict[str, float]] = defaultdict(dict)
    arm_10a: dict[str, dict[str, float]] = defaultdict(dict)

    locus_smrna_mapped: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    locus_smrna_non_pirna: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    locus_smrna_uniq: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    sample_smrna_lib: dict[str, tuple[int, int, int]] = {}
    sample_tier1_1u_num: dict[str, float] = defaultdict(float)
    sample_tier1_10a_num: dict[str, float] = defaultdict(float)
    sample_tier1_realloc_den: dict[str, float] = defaultdict(float)

    for mrow in manifest_rows:
        sid = mrow["sample_id"]
        qpath = smrna_quant_dir / f"{sid}.smrna_cluster_quant.tsv"
        if not qpath.is_file():
            continue
        smrna_samples_loaded.append(sid)
        with qpath.open("r", encoding="utf-8", newline="") as fh:
            for qrow in csv.DictReader(fh, delimiter="\t"):
                fid = qrow["feature_id"]
                if fid not in arm_rpm_mapped and len(smrna_samples_loaded) == 1:
                    arm_ids_order.append(fid)
                parent_id = qrow["parent_cluster_id"]
                lid = cluster_to_locus.get(parent_id, parent_id)

                r_map = float(qrow["reallocated_rpm_mapped"])
                r_nonpi = float(qrow["reallocated_rpm_non_pirna"])
                u_map = float(qrow["unique_rpm_mapped"])
                r_raw = float(qrow["reallocated_reads_24_31"])
                p1u = float(qrow["pct_1U_24_31"])
                p10a = float(qrow["pct_10A_24_31"])

                arm_rpm_mapped[fid][sid] = r_map
                arm_rpm_non_pirna[fid][sid] = r_nonpi
                arm_uniq_rpm[fid][sid] = u_map
                arm_1u[fid][sid] = p1u
                arm_10a[fid][sid] = p10a

                locus_smrna_mapped[lid][sid] += r_map
                locus_smrna_non_pirna[lid][sid] += r_nonpi
                locus_smrna_uniq[lid][sid] += u_map

                if sid not in sample_smrna_lib:
                    sample_smrna_lib[sid] = (
                        int(qrow["mapped_reads"]),
                        int(qrow["mapped_24_31_reads"]),
                        int(qrow["mapped_non_pirna_reads"]),
                    )
                if lid in tier1_loci_set:
                    sample_tier1_1u_num[sid] += r_raw * p1u
                    sample_tier1_10a_num[sid] += r_raw * p10a
                    sample_tier1_realloc_den[sid] += r_raw

    if not arm_ids_order:
        arm_ids_order = sorted(arm_rpm_mapped.keys())

    # Load per-sample RNA quantification files
    rna_samples_loaded: list[str] = []
    locus_rna_frac_cpm: dict[str, dict[str, float]] = defaultdict(dict)
    locus_rna_uniq_cpm: dict[str, dict[str, float]] = defaultdict(dict)
    sample_rna_lib: dict[str, tuple[int, int]] = {}

    if rna_quant_dir is not None and rna_quant_dir.is_dir():
        for mrow in manifest_rows:
            sid = mrow["sample_id"]
            rpath = rna_quant_dir / f"{sid}.rna_cluster_quant.tsv"
            if not rpath.is_file():
                continue
            rna_samples_loaded.append(sid)
            with rpath.open("r", encoding="utf-8", newline="") as fh:
                for rrow in csv.DictReader(fh, delimiter="\t"):
                    lid = rrow["unstranded_locus_id"]
                    locus_rna_frac_cpm[lid][sid] = float(rrow["rna_frac_cpm"])
                    locus_rna_uniq_cpm[lid][sid] = float(rrow["rna_unique_cpm"])
                    if sid not in sample_rna_lib:
                        sample_rna_lib[sid] = (
                            int(rrow["rna_lib_unique_pairs"]),
                            int(rrow["rna_lib_total_mapped_pairs"]),
                        )

    smrna_set = set(smrna_samples_loaded)
    rna_set = set(rna_samples_loaded)

    # Precompute sample groups & WT references
    smrna_samples_by_stratum: dict[str, list[str]] = defaultdict(list)
    rna_samples_by_stratum: dict[str, list[str]] = defaultdict(list)
    for mrow in manifest_rows:
        sid = mrow["sample_id"]
        strat = f"{mrow.get('smrna_batch', '')}{mrow['cell_type']}"
        if sid in smrna_set:
            smrna_samples_by_stratum[strat].append(sid)
        if sid in rna_set:
            rna_samples_by_stratum[strat].append(sid)

    wt_smrna_all = [
        r["sample_id"]
        for r in manifest_rows
        if r["is_wt"] == "true" and r["sample_id"] in smrna_set
    ]
    wt_smrna_by_ct = {
        ct: [
            r["sample_id"]
            for r in manifest_rows
            if r["is_wt"] == "true" and r["cell_type"] == ct and r["sample_id"] in smrna_set
        ]
        for ct in ("E", "M")
    }
    wt_rna_all = [
        r["sample_id"] for r in manifest_rows if r["is_wt"] == "true" and r["sample_id"] in rna_set
    ]
    wt_rna_by_ct = {
        ct: [
            r["sample_id"]
            for r in manifest_rows
            if r["is_wt"] == "true" and r["cell_type"] == ct and r["sample_id"] in rna_set
        ]
        for ct in ("E", "M")
    }

    def _sample_sum(mat: dict[str, dict[str, float]], loci: list[str], sid: str) -> float:
        return sum(mat.get(lid, {}).get(sid, 0.0) for lid in loci)

    # Precompute per-locus stratified baselines for locus-level log2FC matrices
    locus_smrna_lfc: dict[str, dict[str, float]] = defaultdict(dict)
    locus_rna_lfc: dict[str, dict[str, float]] = defaultdict(dict)
    for mrow in manifest_rows:
        sid = mrow["sample_id"]
        ct = mrow["cell_type"]
        rb = mrow.get("rna_batch", "")
        strat = f"{mrow.get('smrna_batch', '')}{ct}"
        if sid in smrna_set and wt_smrna_all:
            s_refs, _, _, _ = resolve_stratified_baseline(
                strat, ct, rb, smrna_set, wt_smrna_by_ct, wt_smrna_all, smrna_samples_by_stratum
            )
            for lid in all_loci:
                ref_med = _safe_median([locus_smrna_non_pirna[lid].get(w, 0.0) for w in s_refs])
                locus_smrna_lfc[lid][sid] = _log2fc(
                    locus_smrna_non_pirna[lid].get(sid, 0.0), ref_med, smrna_pseudocount
                )
        if sid in rna_set and wt_rna_all:
            r_refs, _, _, _ = resolve_stratified_baseline(
                strat, ct, rb, rna_set, wt_rna_by_ct, wt_rna_all, rna_samples_by_stratum
            )
            for lid in all_loci:
                ref_med = _safe_median([locus_rna_uniq_cpm[lid].get(w, 0.0) for w in r_refs])
                locus_rna_lfc[lid][sid] = _log2fc(
                    locus_rna_uniq_cpm[lid].get(sid, 0.0), ref_med, rna_pseudocount
                )

    # Compute per-sample stratified metrics & 4-quadrant classification
    summary_rows: list[dict[str, object]] = []
    for mrow in manifest_rows:
        sid = mrow["sample_id"]
        ct = mrow["cell_type"]
        smb = mrow.get("smrna_batch", "")
        rnb = mrow.get("rna_batch", "")
        strat = f"{smb}{ct}"
        has_sm = sid in smrna_set
        has_rn = sid in rna_set
        if not has_sm and not has_rn:
            continue

        indel_rec = indel_by_sample.get(sid, {})
        row_out: dict[str, object] = {
            "sample_id": sid,
            "rna_sample": mrow["rna_sample"],
            "gene_name": mrow["gene_name"],
            "silkbase_id": mrow["silkbase_id"],
            "cell_type": ct,
            "smrna_batch": smb,
            "rna_batch": rnb,
            "stratum": strat,
            "is_wt": mrow["is_wt"],
            "is_positive_control": "true" if sid in POSITIVE_CONTROL_GENES else "false",
            "has_smrna": "true" if has_sm else "false",
            "has_rna": "true" if has_rn else "false",
            "frag_indel_pct": indel_rec.get("frag_indel_pct", ""),
            "target_mrna_fc": indel_rec.get("target_mrna_fc", ""),
            "rnaseq_ko_status": indel_rec.get("rnaseq_ko_status", ""),
            "smrna_baseline_type": "",
            "smrna_baseline_samples": "",
            "rna_baseline_type": "",
            "rna_baseline_samples": "",
            "smrna_mapped_reads": sample_smrna_lib[sid][0] if has_sm else "",
            "smrna_mapped_24_31_reads": sample_smrna_lib[sid][1] if has_sm else "",
            "smrna_non_pirna_reads": sample_smrna_lib[sid][2] if has_sm else "",
            "rna_total_mapped_pairs": sample_rna_lib[sid][1] if has_rn else "",
            "mature_non_pirna_clean_rpm": "",
            "mature_non_pirna_clean_lfc": "",
            "mature_non_pirna_clean_z": "",
            "mature_non_pirna_clean_tier1a_lfc": "",
            "mature_non_pirna_clean_sensitivity_lfc": "",
            "mature_non_pirna_clean_vs_all_wt_lfc": "",
            "mature_non_pirna_all_tier1_lfc": "",
            "mature_mapped_all_tier1_lfc": "",
            "mature_unique_all_tier1_lfc": "",
            "global_24_31_ratio_lfc": "",
            "tier1_1U_pct": "",
            "tier1_10A_pct": "",
            "delta_1U_pct": "",
            "delta_10A_pct": "",
            "precursor_unique_clean_cpm": "",
            "precursor_unique_clean_lfc": "",
            "precursor_clean_cpm": "",
            "precursor_clean_lfc": "",
            "precursor_clean_z": "",
            "precursor_frac_clean_cpm": "",
            "precursor_frac_clean_lfc": "",
            "precursor_unique_clean_tier1a_lfc": "",
            "precursor_unique_clean_sensitivity_lfc": "",
            "precursor_unique_clean_vs_all_wt_lfc": "",
            "precursor_all_tier1_cpm": "",
            "precursor_all_tier1_lfc": "",
            "precursor_frac_all_tier1_lfc": "",
            "quadrant_clean": "",
            "quadrant_all_tier1": "",
        }

        mat_clean_lfc: float | None = None
        mat_all_lfc: float | None = None
        pre_clean_lfc: float | None = None
        pre_all_lfc: float | None = None

        if has_sm and wt_smrna_all:
            s_refs, s_btype, s_sens_refs, _ = resolve_stratified_baseline(
                strat, ct, rnb, smrna_set, wt_smrna_by_ct, wt_smrna_all, smrna_samples_by_stratum
            )
            all_wt_s_refs = wt_smrna_by_ct.get(ct, []) or wt_smrna_all

            s_nonpi_clean = _sample_sum(locus_smrna_non_pirna, clean_tier1_loci, sid)
            ref_nonpi_clean_vals = [
                _sample_sum(locus_smrna_non_pirna, clean_tier1_loci, w) for w in s_refs
            ]
            ref_nonpi_clean_med = _safe_median(ref_nonpi_clean_vals)
            mat_clean_lfc = _log2fc(s_nonpi_clean, ref_nonpi_clean_med, smrna_pseudocount)

            # Use cohort WT SD when stratified ref group has only 1 sample (e.g., 4M WT_rep1, 6M WT_rep12)
            sd_source_vals = (
                ref_nonpi_clean_vals
                if len(ref_nonpi_clean_vals) >= 2
                else [
                    _sample_sum(locus_smrna_non_pirna, clean_tier1_loci, w) for w in wt_smrna_all
                ]
            )
            sd_med = _safe_median(sd_source_vals)
            wt_sd_m = _safe_sd([_log2fc(v, sd_med, smrna_pseudocount) for v in sd_source_vals])
            mat_clean_z = mat_clean_lfc / wt_sd_m if wt_sd_m > 1e-6 else 0.0

            s_nonpi_t1a = _sample_sum(locus_smrna_non_pirna, clean_tier1a_loci, sid)
            ref_nonpi_t1a_med = _safe_median(
                [_sample_sum(locus_smrna_non_pirna, clean_tier1a_loci, w) for w in s_refs]
            )
            mat_t1a_lfc = _log2fc(s_nonpi_t1a, ref_nonpi_t1a_med, smrna_pseudocount)

            sens_nonpi_clean_med = _safe_median(
                [_sample_sum(locus_smrna_non_pirna, clean_tier1_loci, w) for w in s_sens_refs]
            )
            mat_sens_lfc = _log2fc(s_nonpi_clean, sens_nonpi_clean_med, smrna_pseudocount)

            all_wt_nonpi_clean_med = _safe_median(
                [_sample_sum(locus_smrna_non_pirna, clean_tier1_loci, w) for w in all_wt_s_refs]
            )
            mat_vs_all_wt_lfc = _log2fc(s_nonpi_clean, all_wt_nonpi_clean_med, smrna_pseudocount)

            s_nonpi_all = _sample_sum(locus_smrna_non_pirna, tier1_loci, sid)
            ref_nonpi_all_med = _safe_median(
                [_sample_sum(locus_smrna_non_pirna, tier1_loci, w) for w in s_refs]
            )
            mat_all_lfc = _log2fc(s_nonpi_all, ref_nonpi_all_med, smrna_pseudocount)

            s_map_all = _sample_sum(locus_smrna_mapped, tier1_loci, sid)
            ref_map_all_med = _safe_median(
                [_sample_sum(locus_smrna_mapped, tier1_loci, w) for w in s_refs]
            )
            mat_map_all_lfc = _log2fc(s_map_all, ref_map_all_med, smrna_pseudocount)

            s_uniq_all = _sample_sum(locus_smrna_uniq, tier1_loci, sid)
            ref_uniq_all_med = _safe_median(
                [_sample_sum(locus_smrna_uniq, tier1_loci, w) for w in s_refs]
            )
            mat_uniq_all_lfc = _log2fc(s_uniq_all, ref_uniq_all_med, smrna_pseudocount)

            ratio_s = sample_smrna_lib[sid][1] / max(1, sample_smrna_lib[sid][2])
            ref_ratio_med = _safe_median(
                [sample_smrna_lib[w][1] / max(1, sample_smrna_lib[w][2]) for w in s_refs]
            )
            global_ratio_lfc = _log2fc(ratio_s, ref_ratio_med, 0.01)

            t1_den = max(1e-9, sample_tier1_realloc_den.get(sid, 0.0))
            p1u_s = sample_tier1_1u_num.get(sid, 0.0) / t1_den
            p10a_s = sample_tier1_10a_num.get(sid, 0.0) / t1_den
            ref_1u_med = _safe_median(
                [
                    sample_tier1_1u_num.get(w, 0.0)
                    / max(1e-9, sample_tier1_realloc_den.get(w, 0.0))
                    for w in s_refs
                ]
            )
            ref_10a_med = _safe_median(
                [
                    sample_tier1_10a_num.get(w, 0.0)
                    / max(1e-9, sample_tier1_realloc_den.get(w, 0.0))
                    for w in s_refs
                ]
            )

            row_out.update(
                {
                    "smrna_baseline_type": s_btype,
                    "smrna_baseline_samples": ";".join(s_refs),
                    "mature_non_pirna_clean_rpm": round(s_nonpi_clean, 2),
                    "mature_non_pirna_clean_lfc": round(mat_clean_lfc, 4),
                    "mature_non_pirna_clean_z": round(mat_clean_z, 3),
                    "mature_non_pirna_clean_tier1a_lfc": round(mat_t1a_lfc, 4),
                    "mature_non_pirna_clean_sensitivity_lfc": round(mat_sens_lfc, 4),
                    "mature_non_pirna_clean_vs_all_wt_lfc": round(mat_vs_all_wt_lfc, 4),
                    "mature_non_pirna_all_tier1_lfc": round(mat_all_lfc, 4),
                    "mature_mapped_all_tier1_lfc": round(mat_map_all_lfc, 4),
                    "mature_unique_all_tier1_lfc": round(mat_uniq_all_lfc, 4),
                    "global_24_31_ratio_lfc": round(global_ratio_lfc, 4),
                    "tier1_1U_pct": round(p1u_s, 2),
                    "tier1_10A_pct": round(p10a_s, 2),
                    "delta_1U_pct": round(p1u_s - ref_1u_med, 2),
                    "delta_10A_pct": round(p10a_s - ref_10a_med, 2),
                }
            )

        if has_rn and wt_rna_all:
            r_refs, r_btype, r_sens_refs, _ = resolve_stratified_baseline(
                strat, ct, rnb, rna_set, wt_rna_by_ct, wt_rna_all, rna_samples_by_stratum
            )
            all_wt_r_refs = wt_rna_by_ct.get(ct, []) or wt_rna_all

            # Primary precursor axis: Unique (NH==1) CPM on clean non-exonic Tier 1 loci
            r_u_clean = _sample_sum(locus_rna_uniq_cpm, clean_tier1_loci, sid)
            ref_r_u_clean_vals = [
                _sample_sum(locus_rna_uniq_cpm, clean_tier1_loci, w) for w in r_refs
            ]
            ref_r_u_clean_med = _safe_median(ref_r_u_clean_vals)
            pre_clean_lfc = _log2fc(r_u_clean, ref_r_u_clean_med, rna_pseudocount)

            sd_r_source = (
                ref_r_u_clean_vals
                if len(ref_r_u_clean_vals) >= 2
                else [_sample_sum(locus_rna_uniq_cpm, clean_tier1_loci, w) for w in wt_rna_all]
            )
            sd_r_med = _safe_median(sd_r_source)
            wt_sd_r = _safe_sd([_log2fc(v, sd_r_med, rna_pseudocount) for v in sd_r_source])
            pre_clean_z = pre_clean_lfc / wt_sd_r if wt_sd_r > 1e-6 else 0.0

            # Sensitivity & cross-checks
            r_f_clean = _sample_sum(locus_rna_frac_cpm, clean_tier1_loci, sid)
            ref_r_f_clean_med = _safe_median(
                [_sample_sum(locus_rna_frac_cpm, clean_tier1_loci, w) for w in r_refs]
            )
            pre_f_clean_lfc = _log2fc(r_f_clean, ref_r_f_clean_med, rna_pseudocount)

            r_u_t1a = _sample_sum(locus_rna_uniq_cpm, clean_tier1a_loci, sid)
            ref_r_u_t1a_med = _safe_median(
                [_sample_sum(locus_rna_uniq_cpm, clean_tier1a_loci, w) for w in r_refs]
            )
            pre_u_t1a_lfc = _log2fc(r_u_t1a, ref_r_u_t1a_med, rna_pseudocount)

            sens_r_u_clean_med = _safe_median(
                [_sample_sum(locus_rna_uniq_cpm, clean_tier1_loci, w) for w in r_sens_refs]
            )
            pre_sens_lfc = _log2fc(r_u_clean, sens_r_u_clean_med, rna_pseudocount)

            all_wt_r_u_clean_med = _safe_median(
                [_sample_sum(locus_rna_uniq_cpm, clean_tier1_loci, w) for w in all_wt_r_refs]
            )
            pre_vs_all_wt_lfc = _log2fc(r_u_clean, all_wt_r_u_clean_med, rna_pseudocount)

            r_u_all = _sample_sum(locus_rna_uniq_cpm, tier1_loci, sid)
            ref_r_u_all_med = _safe_median(
                [_sample_sum(locus_rna_uniq_cpm, tier1_loci, w) for w in r_refs]
            )
            pre_all_lfc = _log2fc(r_u_all, ref_r_u_all_med, rna_pseudocount)

            r_f_all = _sample_sum(locus_rna_frac_cpm, tier1_loci, sid)
            ref_r_f_all_med = _safe_median(
                [_sample_sum(locus_rna_frac_cpm, tier1_loci, w) for w in r_refs]
            )
            pre_f_all_lfc = _log2fc(r_f_all, ref_r_f_all_med, rna_pseudocount)

            row_out.update(
                {
                    "rna_baseline_type": r_btype,
                    "rna_baseline_samples": ";".join(r_refs),
                    "precursor_unique_clean_cpm": round(r_u_clean, 4),
                    "precursor_unique_clean_lfc": round(pre_clean_lfc, 4),
                    "precursor_clean_cpm": round(r_u_clean, 4),
                    "precursor_clean_lfc": round(pre_clean_lfc, 4),
                    "precursor_clean_z": round(pre_clean_z, 3),
                    "precursor_frac_clean_cpm": round(r_f_clean, 4),
                    "precursor_frac_clean_lfc": round(pre_f_clean_lfc, 4),
                    "precursor_unique_clean_tier1a_lfc": round(pre_u_t1a_lfc, 4),
                    "precursor_unique_clean_sensitivity_lfc": round(pre_sens_lfc, 4),
                    "precursor_unique_clean_vs_all_wt_lfc": round(pre_vs_all_wt_lfc, 4),
                    "precursor_all_tier1_cpm": round(r_u_all, 4),
                    "precursor_all_tier1_lfc": round(pre_all_lfc, 4),
                    "precursor_frac_all_tier1_lfc": round(pre_f_all_lfc, 4),
                }
            )

        row_out["quadrant_clean"] = classify_quadrant(
            pre_clean_lfc, mat_clean_lfc, precursor_lfc_thresh, mature_lfc_thresh
        )
        row_out["quadrant_all_tier1"] = classify_quadrant(
            pre_all_lfc, mat_all_lfc, precursor_lfc_thresh, mature_lfc_thresh
        )
        summary_rows.append(row_out)

    # Write locus-level RNA Unique vs Fractional repeat-caution summary
    out_data_dir.mkdir(parents=True, exist_ok=True)
    out_fig_dir.mkdir(parents=True, exist_ok=True)

    locus_diag_rows: list[dict[str, object]] = []
    for lid in all_loci:
        meta = locus_meta[lid]
        u_vals = [
            locus_rna_uniq_cpm[lid][s] for s in rna_samples_loaded if s in locus_rna_uniq_cpm[lid]
        ]
        f_vals = [
            locus_rna_frac_cpm[lid][s] for s in rna_samples_loaded if s in locus_rna_frac_cpm[lid]
        ]
        ratios = [u / f for u, f in zip(u_vals, f_vals) if f > 0.0]
        med_u = _safe_median(u_vals)
        med_f = _safe_median(f_vals)
        med_ratio = _safe_median(ratios) if ratios else (0.0 if med_f > 0 else 1.0)
        locus_diag_rows.append(
            {
                "unstranded_locus_id": lid,
                "tier": meta["tier"],
                "tier_group": meta["tier_group"],
                "genomic_context": meta["genomic_context"],
                "rna_confound_class": meta["rna_confound_class"],
                "n_rna_samples": len(f_vals),
                "median_rna_unique_cpm": round(med_u, 4),
                "median_rna_frac_cpm": round(med_f, 4),
                "median_unique_to_frac_ratio": round(med_ratio, 4),
                "high_repeat_caution": "true" if (f_vals and med_ratio < 0.20) else "false",
            }
        )
    with (out_data_dir / "locus_rna_unique_fraction_summary.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as fh:
        writer = csv.DictWriter(fh, fieldnames=list(locus_diag_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(locus_diag_rows)

    # Write all matrix & classification TSVs
    _write_matrix_tsv(
        out_data_dir / "matrix_smrna_arm_reallocated_rpm_mapped.tsv",
        "feature_id",
        arm_ids_order,
        smrna_samples_loaded,
        arm_rpm_mapped,
    )
    _write_matrix_tsv(
        out_data_dir / "matrix_smrna_arm_reallocated_rpm_non_pirna.tsv",
        "feature_id",
        arm_ids_order,
        smrna_samples_loaded,
        arm_rpm_non_pirna,
    )
    _write_matrix_tsv(
        out_data_dir / "matrix_smrna_arm_unique_rpm_mapped.tsv",
        "feature_id",
        arm_ids_order,
        smrna_samples_loaded,
        arm_uniq_rpm,
    )
    _write_matrix_tsv(
        out_data_dir / "matrix_smrna_arm_pct_1U.tsv",
        "feature_id",
        arm_ids_order,
        smrna_samples_loaded,
        arm_1u,
        decimals=2,
    )
    _write_matrix_tsv(
        out_data_dir / "matrix_smrna_arm_pct_10A.tsv",
        "feature_id",
        arm_ids_order,
        smrna_samples_loaded,
        arm_10a,
        decimals=2,
    )
    _write_matrix_tsv(
        out_data_dir / "matrix_smrna_locus_reallocated_rpm_mapped.tsv",
        "unstranded_locus_id",
        all_loci,
        smrna_samples_loaded,
        locus_smrna_mapped,
    )
    _write_matrix_tsv(
        out_data_dir / "matrix_smrna_locus_reallocated_rpm_non_pirna.tsv",
        "unstranded_locus_id",
        all_loci,
        smrna_samples_loaded,
        locus_smrna_non_pirna,
    )
    _write_matrix_tsv(
        out_data_dir / "matrix_smrna_locus_log2fc_vs_wt.tsv",
        "unstranded_locus_id",
        all_loci,
        smrna_samples_loaded,
        locus_smrna_lfc,
    )

    if rna_samples_loaded:
        _write_matrix_tsv(
            out_data_dir / "matrix_rna_locus_frac_cpm.tsv",
            "unstranded_locus_id",
            all_loci,
            rna_samples_loaded,
            locus_rna_frac_cpm,
        )
        _write_matrix_tsv(
            out_data_dir / "matrix_rna_locus_unique_cpm.tsv",
            "unstranded_locus_id",
            all_loci,
            rna_samples_loaded,
            locus_rna_uniq_cpm,
        )
        _write_matrix_tsv(
            out_data_dir / "matrix_rna_locus_log2fc_vs_wt.tsv",
            "unstranded_locus_id",
            all_loci,
            rna_samples_loaded,
            locus_rna_lfc,
        )

    class_tsv = out_data_dir / "ko_4quadrant_classification.tsv"
    if summary_rows:
        with class_tsv.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
            writer.writeheader()
            writer.writerows(summary_rows)

    pos_rows = [r for r in summary_rows if r["is_positive_control"] == "true"]
    pos_tsv = out_data_dir / "positive_controls_benchmark.tsv"
    if summary_rows:
        with pos_tsv.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
            writer.writeheader()
            writer.writerows(pos_rows)

    fig_png = out_fig_dir / "precursor_vs_mature_4quadrant.png"
    fig_pdf = out_fig_dir / "precursor_vs_mature_4quadrant.pdf"
    _plot_integration_figure(
        summary_rows, fig_png, fig_pdf, precursor_lfc_thresh, mature_lfc_thresh
    )

    # Write concise Markdown summary report
    ko_rows = [r for r in summary_rows if r["is_wt"] == "false"]
    quad_counts = Counter(str(r["quadrant_clean"]) for r in ko_rows)
    stratum_counts = Counter(str(r["stratum"]) for r in ko_rows)
    report_lines = [
        "# Stage 4 Cross-Omics Integration Report (Stratified Batch-Calibrated)",
        "",
        "## 1. Coverage & Reference Scope",
        f"- smRNA-seq quantified samples: **{len(smrna_samples_loaded)}** (WT={len(wt_smrna_all)})",
        f"- RNA-seq quantified samples: **{len(rna_samples_loaded)}** (WT={len(wt_rna_all)})",
        f"- Master unstranded loci: **{len(all_loci)}** "
        f"(Tier 1 [1A+1B]={len(tier1_loci)}, Clean non-exonic Tier 1={len(clean_tier1_loci)}, "
        f"Clean Tier 1A={len(clean_tier1a_loci)}).",
        f"- Primary axes: X = Precursor RNA `Unique (NH==1)` log2FC on clean non-exonic Tier 1 "
        f"(sensitivity: `Frac Nmax=20` & Tier 1A); Y = Mature piRNA `non-piRNA-anchored` log2FC.",
        f"- Stratified baseline counts across KOs: {dict(sorted(stratum_counts.items()))}.",
        f"- Classification thresholds: `|Precursor log2FC| >= {precursor_lfc_thresh}`, "
        f"`|Mature log2FC| >= {mature_lfc_thresh}`.",
        "",
        "## 2. KO 4-Quadrant Classification Breakdown (Batch-Calibrated Clean Tier 1)",
    ]
    for qname, cnt in sorted(quad_counts.items()):
        report_lines.append(f"- `{qname}`: **{cnt}**")

    if pos_rows:
        report_lines.extend(
            [
                "",
                "## 3. Canonical Positive Controls Calibration",
                "| Sample | Stratum | Ref Type | Pre-RNA Uniq LFC | Pre-RNA Frac LFC | Mat-piRNA NonPi LFC | Mat-piRNA Map LFC | Δ1U% | Δ10A% | Quadrant |",
                "|---|---|---|---:|---:|---:|---:|---:|---:|---|",
            ]
        )
        for r in pos_rows:
            report_lines.append(
                f"| {r['sample_id']} | {r['stratum']} | {r['smrna_baseline_type']} | "
                f"{r['precursor_unique_clean_lfc'] if r['precursor_unique_clean_lfc'] != '' else 'NA'} | "
                f"{r['precursor_frac_clean_lfc'] if r['precursor_frac_clean_lfc'] != '' else 'NA'} | "
                f"{r['mature_non_pirna_clean_lfc'] if r['mature_non_pirna_clean_lfc'] != '' else 'NA'} | "
                f"{r['mature_mapped_all_tier1_lfc'] if r['mature_mapped_all_tier1_lfc'] != '' else 'NA'} | "
                f"{r['delta_1U_pct'] if r['delta_1U_pct'] != '' else 'NA'} | "
                f"{r['delta_10A_pct'] if r['delta_10A_pct'] != '' else 'NA'} | "
                f"{r['quadrant_clean']} |"
            )

    (out_data_dir / "stage4_integration_report.md").write_text(
        "\n".join(report_lines) + "\n", encoding="utf-8"
    )

    LOGGER.info(
        "Stage 4 integration complete: smRNA=%d, RNA=%d, KO classified=%d -> %s",
        len(smrna_samples_loaded),
        len(rna_samples_loaded),
        len(ko_rows),
        out_data_dir,
    )
    return {
        "n_smrna_samples": len(smrna_samples_loaded),
        "n_rna_samples": len(rna_samples_loaded),
        "n_ko_classified": len(ko_rows),
        "n_positive_controls": len(pos_rows),
    }


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Integrate smRNA mature piRNA and RNA-seq precursor cluster quantifications."
    )
    parser.add_argument("--manifest", type=Path, required=True, help="202-sample manifest TSV.")
    parser.add_argument(
        "--master-clusters-tsv",
        type=Path,
        required=True,
        help="Stage 3 master_pirna_clusters.tsv.",
    )
    parser.add_argument(
        "--smrna-quant-dir",
        type=Path,
        required=True,
        help="Directory holding {sample}.smrna_cluster_quant.tsv files.",
    )
    parser.add_argument(
        "--rna-quant-dir",
        type=Path,
        default=None,
        help="Optional directory holding {sample}.rna_cluster_quant.tsv files.",
    )
    parser.add_argument(
        "--ko-indel-tsv",
        type=Path,
        default=None,
        help="Optional rnaseq_grna_indel_by_sample.tsv for Cas9 editing & mRNA FC annotation.",
    )
    parser.add_argument("--out-data-dir", type=Path, required=True, help="Output data directory.")
    parser.add_argument(
        "--out-fig-dir", type=Path, required=True, help="Output figures directory."
    )
    parser.add_argument("--precursor-lfc-thresh", type=float, default=0.50)
    parser.add_argument("--mature-lfc-thresh", type=float, default=0.585)
    parser.add_argument("--smrna-pseudocount", type=float, default=1.0)
    parser.add_argument("--rna-pseudocount", type=float, default=0.1)
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    integrate_precursor_mature(
        manifest_path=args.manifest,
        master_clusters_tsv=args.master_clusters_tsv,
        smrna_quant_dir=args.smrna_quant_dir,
        rna_quant_dir=args.rna_quant_dir,
        out_data_dir=args.out_data_dir,
        out_fig_dir=args.out_fig_dir,
        ko_indel_tsv=args.ko_indel_tsv,
        precursor_lfc_thresh=args.precursor_lfc_thresh,
        mature_lfc_thresh=args.mature_lfc_thresh,
        smrna_pseudocount=args.smrna_pseudocount,
        rna_pseudocount=args.rna_pseudocount,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
