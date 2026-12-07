#!/usr/bin/env python3
"""Integrate Stage 4 mature piRNA and precursor RNA cluster quantifications across 202 samples.

Combines per-sample smRNA-seq weighted-ELAND3 cluster quantifications and paired
unstranded RNA-seq ``featureCounts`` precursor quantifications against the Stage 3
Master piRNA Cluster Reference. Computes cell-type-matched (BmE vs BmE-Masc) and
all-WT log2 fold changes, separates clean non-exonic clusters from exonic-overlapping
loci to control host-mRNA confounding, classifies KO genes into transcriptional vs
processing/transport quadrants, benchmarks canonical piRNA pathway positive controls,
and exports publication-ready TSV matrices, report, and 4-panel figure.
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


def _plot_integration_figure(
    summary_rows: list[dict[str, object]],
    fig_png: Path,
    fig_pdf: Path,
    precursor_thresh: float,
    mature_thresh: float,
) -> None:
    """Create 4-panel precursor-vs-mature piRNA screen integration figure."""
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.5), constrained_layout=True)

    paired_ko = [
        r
        for r in summary_rows
        if r["is_wt"] == "false"
        and r["has_smrna"] == "true"
        and r["has_rna"] == "true"
        and r["precursor_clean_lfc"] != ""
        and r["mature_non_pirna_clean_lfc"] != ""
    ]
    paired_wt = [
        r
        for r in summary_rows
        if r["is_wt"] == "true"
        and r["has_smrna"] == "true"
        and r["has_rna"] == "true"
        and r["precursor_clean_lfc"] != ""
        and r["mature_non_pirna_clean_lfc"] != ""
    ]
    smrna_ko = [r for r in summary_rows if r["is_wt"] == "false" and r["has_smrna"] == "true"]

    # Panel A: 4-Quadrant Precursor RNA vs Mature piRNA log2FC (Clean Non-Exonic Tier 1)
    ax_a = axes[0, 0]
    by_quad: dict[str, list[dict[str, object]]] = defaultdict(list)
    for r in paired_ko:
        by_quad[str(r["quadrant_clean"])].append(r)

    for quad, col in QUADRANT_COLORS.items():
        qrows = by_quad.get(quad, [])
        if not qrows:
            continue
        ax_a.scatter(
            [float(r["precursor_clean_lfc"]) for r in qrows],
            [float(r["mature_non_pirna_clean_lfc"]) for r in qrows],
            s=38,
            color=col,
            alpha=0.82,
            edgecolors="black",
            linewidths=0.4,
            label=f"{quad} (n={len(qrows)})",
        )
    if paired_wt:
        ax_a.scatter(
            [float(r["precursor_clean_lfc"]) for r in paired_wt],
            [float(r["mature_non_pirna_clean_lfc"]) for r in paired_wt],
            s=36,
            color="#222222",
            marker="s",
            alpha=0.85,
            label=f"WT controls (n={len(paired_wt)})",
        )

    # Annotate positive controls present in paired_ko
    pos_set = set(POSITIVE_CONTROL_GENES)
    for r in paired_ko:
        sname = str(r["sample_id"])
        if sname in pos_set:
            x = float(r["precursor_clean_lfc"])
            y = float(r["mature_non_pirna_clean_lfc"])
            ax_a.annotate(
                sname,
                xy=(x, y),
                xytext=(5, 4),
                textcoords="offset points",
                fontsize=7.5,
                fontweight="bold",
                color="#111111",
            )

    ax_a.axvline(precursor_thresh, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_a.axvline(-precursor_thresh, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_a.axhline(mature_thresh, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_a.axhline(-mature_thresh, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_a.axvline(0.0, color="#BBBBBB", linestyle=":", linewidth=0.7)
    ax_a.axhline(0.0, color="#BBBBBB", linestyle=":", linewidth=0.7)
    ax_a.set_xlabel("Precursor RNA log2FC vs WT (clean non-exonic Tier 1, frac CPM)")
    ax_a.set_ylabel("Mature piRNA log2FC vs WT (non-piRNA-anchored RPM)")
    ax_a.set_title("A. Precursor RNA vs Mature piRNA 4-Quadrant Screen")
    ax_a.legend(loc="best", frameon=False, fontsize=7)

    # Panel B: Standard genome-mapped RPM log2FC vs Non-piRNA-anchored RPM log2FC
    ax_b = axes[0, 1]
    if smrna_ko:
        xs_b = [float(r["mature_mapped_all_tier1_lfc"]) for r in smrna_ko]
        ys_b = [float(r["mature_non_pirna_all_tier1_lfc"]) for r in smrna_ko]
        is_pos = [str(r["sample_id"]) in pos_set for r in smrna_ko]
        ax_b.scatter(
            [x for x, p in zip(xs_b, is_pos) if not p],
            [y for y, p in zip(ys_b, is_pos) if not p],
            s=30,
            color=OKABE_SKY,
            alpha=0.72,
            edgecolors="black",
            linewidths=0.3,
            label="Other KO samples",
        )
        ax_b.scatter(
            [x for x, p in zip(xs_b, is_pos) if p],
            [y for y, p in zip(ys_b, is_pos) if p],
            s=52,
            color=OKABE_VERMILION,
            alpha=0.92,
            edgecolors="black",
            linewidths=0.6,
            label="Positive controls",
        )
        for r in smrna_ko:
            if str(r["sample_id"]) in pos_set:
                ax_b.annotate(
                    str(r["sample_id"]),
                    xy=(
                        float(r["mature_mapped_all_tier1_lfc"]),
                        float(r["mature_non_pirna_all_tier1_lfc"]),
                    ),
                    xytext=(4, 3),
                    textcoords="offset points",
                    fontsize=7.5,
                    fontweight="bold",
                )
        lo = min(xs_b + ys_b + [-1.0]) - 0.3
        hi = max(xs_b + ys_b + [1.0]) + 0.3
        ax_b.plot([lo, hi], [lo, hi], color=OKABE_GREY, linestyle="--", linewidth=0.9, label="y = x")
    ax_b.set_xlabel("Mature piRNA log2FC (genome-mapped RPM)")
    ax_b.set_ylabel("Mature piRNA log2FC (non-piRNA-anchored RPM)")
    ax_b.set_title("B. Normalization Robustness (Compositional Bias Check)")
    ax_b.legend(loc="upper left", frameon=False, fontsize=7.5)

    # Panel C: Delta 1U% vs Delta 10A% across Tier 1 clusters (Primary vs Ping-Pong bias)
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
            alpha=0.7,
            edgecolors="black",
            linewidths=0.3,
            label="Other KO samples",
        )
        ax_c.scatter(
            [x for x, p in zip(xs_c, is_pos) if p],
            [y for y, p in zip(ys_c, is_pos) if p],
            s=52,
            color=OKABE_VERMILION,
            alpha=0.92,
            edgecolors="black",
            linewidths=0.6,
            label="Positive controls",
        )
        for r in smrna_ko:
            if str(r["sample_id"]) in pos_set:
                ax_c.annotate(
                    str(r["sample_id"]),
                    xy=(float(r["delta_1U_pct"]), float(r["delta_10A_pct"])),
                    xytext=(4, 3),
                    textcoords="offset points",
                    fontsize=7.5,
                    fontweight="bold",
                )
    ax_c.axvline(0.0, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_c.axhline(0.0, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_c.set_xlabel("Tier 1 Cluster Δ1U vs WT (percentage points)")
    ax_c.set_ylabel("Tier 1 Cluster Δ10A vs WT (percentage points)")
    ax_c.set_title("C. Primary (1U) vs Ping-Pong (10A) Signature Shifts")
    ax_c.legend(loc="best", frameon=False, fontsize=7.5)

    # Panel D: Positive controls multi-metric heatmap
    ax_d = axes[1, 1]
    pos_rows = [
        r for r in summary_rows if str(r["sample_id"]) in pos_set and r["has_smrna"] == "true"
    ]
    pos_rows.sort(key=lambda r: POSITIVE_CONTROL_GENES.index(str(r["sample_id"])))
    if pos_rows:
        metric_cols = [
            ("precursor_clean_lfc", "Pre-RNA\nClean LFC"),
            ("precursor_all_tier1_lfc", "Pre-RNA\nAll-T1 LFC"),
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
        im = ax_d.imshow(mat, cmap=cmap, vmin=-3.0, vmax=3.0, aspect="auto")
        ax_d.set_xticks(list(range(len(metric_cols))))
        ax_d.set_xticklabels([lbl for _, lbl in metric_cols], fontsize=8)
        ax_d.set_yticks(list(range(len(pos_rows))))
        ax_d.set_yticklabels([str(r["sample_id"]) for r in pos_rows], fontsize=8)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                if not np.isnan(mat[i, j]):
                    txt_col = "white" if abs(mat[i, j]) > 1.7 else "black"
                    ax_d.text(j, i, f"{mat[i, j]:.1f}", ha="center", va="center", fontsize=7, color=txt_col)
                else:
                    ax_d.text(j, i, "NA", ha="center", va="center", fontsize=6.5, color="#777777")
        fig.colorbar(im, ax=ax_d, fraction=0.046, pad=0.04, label="log2FC vs WT")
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
    precursor_lfc_thresh: float = 0.50,
    mature_lfc_thresh: float = 0.585,
    smrna_pseudocount: float = 1.0,
    rna_pseudocount: float = 0.1,
) -> dict[str, int]:
    """Run full cross-omics aggregation, normalization, 4-quadrant classification, and reporting."""
    with manifest_path.open("r", encoding="utf-8", newline="") as fh:
        manifest_rows = list(csv.DictReader(fh, delimiter="\t"))
    with master_clusters_tsv.open("r", encoding="utf-8", newline="") as fh:
        master_rows = list(csv.DictReader(fh, delimiter="\t"))

    if not manifest_rows or not master_rows:
        raise ValueError("Manifest and master_pirna_clusters.tsv must be non-empty.")

    # Map parent cluster -> unstranded locus & metadata
    cluster_to_locus: dict[str, str] = {}
    locus_meta: dict[str, dict[str, object]] = {}
    for row in master_rows:
        cid = row["cluster_id"]
        lid = row["unstranded_locus_id"] or cid
        cluster_to_locus[cid] = lid
        if lid not in locus_meta:
            locus_meta[lid] = {
                "tier": row["tier"],
                "rna_confound_class": row["rna_confound_class"],
                "genomic_context": row["genomic_context"],
            }
        else:
            # Promote Tier1 if any constituent cluster is Tier1; mark caution if any constituent is exonic.
            if row["tier"] == "Tier1_WT_consensus":
                locus_meta[lid]["tier"] = "Tier1_WT_consensus"
            if row["rna_confound_class"] != "clean_non_exonic":
                locus_meta[lid]["rna_confound_class"] = row["rna_confound_class"]

    all_loci = sorted(locus_meta.keys())
    tier1_loci = [lid for lid in all_loci if locus_meta[lid]["tier"] == "Tier1_WT_consensus"]
    clean_tier1_loci = [
        lid for lid in tier1_loci if locus_meta[lid]["rna_confound_class"] == "clean_non_exonic"
    ]
    if not clean_tier1_loci:
        clean_tier1_loci = list(tier1_loci)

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
                if lid in locus_meta and locus_meta[lid]["tier"] == "Tier1_WT_consensus":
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

    # Identify WT reference pools by cell type (E / M) and combined
    wt_smrna_all = [r["sample_id"] for r in manifest_rows if r["is_wt"] == "true" and r["sample_id"] in smrna_set]
    wt_smrna_by_ct = {
        ct: [
            r["sample_id"]
            for r in manifest_rows
            if r["is_wt"] == "true" and r["cell_type"] == ct and r["sample_id"] in smrna_set
        ]
        for ct in ("E", "M")
    }
    wt_rna_all = [r["sample_id"] for r in manifest_rows if r["is_wt"] == "true" and r["sample_id"] in rna_set]
    wt_rna_by_ct = {
        ct: [
            r["sample_id"]
            for r in manifest_rows
            if r["is_wt"] == "true" and r["cell_type"] == ct and r["sample_id"] in rna_set
        ]
        for ct in ("E", "M")
    }

    def _wt_refs(ct: str, by_ct: dict[str, list[str]], all_refs: list[str]) -> list[str]:
        return by_ct.get(ct, []) if len(by_ct.get(ct, [])) >= 2 else all_refs

    # Compute per-sample aggregate metrics
    def _sample_sum(mat: dict[str, dict[str, float]], loci: list[str], sid: str) -> float:
        return sum(mat.get(lid, {}).get(sid, 0.0) for lid in loci)

    # Precompute per-locus WT baselines for locus-level log2FC matrices
    locus_smrna_lfc: dict[str, dict[str, float]] = defaultdict(dict)
    locus_rna_lfc: dict[str, dict[str, float]] = defaultdict(dict)
    for lid in all_loci:
        for mrow in manifest_rows:
            sid = mrow["sample_id"]
            ct = mrow["cell_type"]
            if sid in smrna_set and wt_smrna_all:
                refs = _wt_refs(ct, wt_smrna_by_ct, wt_smrna_all)
                wt_med = _safe_median([locus_smrna_non_pirna[lid].get(w, 0.0) for w in refs])
                locus_smrna_lfc[lid][sid] = _log2fc(
                    locus_smrna_non_pirna[lid].get(sid, 0.0), wt_med, smrna_pseudocount
                )
            if sid in rna_set and wt_rna_all:
                refs = _wt_refs(ct, wt_rna_by_ct, wt_rna_all)
                wt_med = _safe_median([locus_rna_frac_cpm[lid].get(w, 0.0) for w in refs])
                locus_rna_lfc[lid][sid] = _log2fc(
                    locus_rna_frac_cpm[lid].get(sid, 0.0), wt_med, rna_pseudocount
                )

    # Compute per-sample global/clean-Tier1 precursor & mature log2FC + WT z-scores + 4-quadrant labels
    summary_rows: list[dict[str, object]] = []
    for mrow in manifest_rows:
        sid = mrow["sample_id"]
        ct = mrow["cell_type"]
        has_sm = sid in smrna_set
        has_rn = sid in rna_set
        if not has_sm and not has_rn:
            continue

        row_out: dict[str, object] = {
            "sample_id": sid,
            "rna_sample": mrow["rna_sample"],
            "gene_name": mrow["gene_name"],
            "silkbase_id": mrow["silkbase_id"],
            "cell_type": ct,
            "is_wt": mrow["is_wt"],
            "is_positive_control": "true" if sid in POSITIVE_CONTROL_GENES else "false",
            "has_smrna": "true" if has_sm else "false",
            "has_rna": "true" if has_rn else "false",
            "smrna_mapped_reads": sample_smrna_lib[sid][0] if has_sm else "",
            "smrna_mapped_24_31_reads": sample_smrna_lib[sid][1] if has_sm else "",
            "smrna_non_pirna_reads": sample_smrna_lib[sid][2] if has_sm else "",
            "rna_total_mapped_pairs": sample_rna_lib[sid][1] if has_rn else "",
            "mature_non_pirna_clean_rpm": "",
            "mature_non_pirna_clean_lfc": "",
            "mature_non_pirna_clean_z": "",
            "mature_non_pirna_all_tier1_lfc": "",
            "mature_mapped_all_tier1_lfc": "",
            "mature_unique_all_tier1_lfc": "",
            "global_24_31_ratio_lfc": "",
            "tier1_1U_pct": "",
            "tier1_10A_pct": "",
            "delta_1U_pct": "",
            "delta_10A_pct": "",
            "precursor_clean_cpm": "",
            "precursor_clean_lfc": "",
            "precursor_clean_z": "",
            "precursor_all_tier1_cpm": "",
            "precursor_all_tier1_lfc": "",
            "precursor_unique_clean_lfc": "",
            "quadrant_clean": "",
            "quadrant_all_tier1": "",
        }

        mat_clean_lfc: float | None = None
        mat_all_lfc: float | None = None
        pre_clean_lfc: float | None = None
        pre_all_lfc: float | None = None

        if has_sm and wt_smrna_all:
            s_refs = _wt_refs(ct, wt_smrna_by_ct, wt_smrna_all)

            s_nonpi_clean = _sample_sum(locus_smrna_non_pirna, clean_tier1_loci, sid)
            wt_nonpi_clean_vals = [_sample_sum(locus_smrna_non_pirna, clean_tier1_loci, w) for w in s_refs]
            wt_nonpi_clean_med = _safe_median(wt_nonpi_clean_vals)
            mat_clean_lfc = _log2fc(s_nonpi_clean, wt_nonpi_clean_med, smrna_pseudocount)
            wt_nonpi_clean_lfcs = [
                _log2fc(v, wt_nonpi_clean_med, smrna_pseudocount) for v in wt_nonpi_clean_vals
            ]
            wt_sd_m = _safe_sd(wt_nonpi_clean_lfcs)
            mat_clean_z = mat_clean_lfc / wt_sd_m if wt_sd_m > 1e-6 else 0.0

            s_nonpi_all = _sample_sum(locus_smrna_non_pirna, tier1_loci, sid)
            wt_nonpi_all_med = _safe_median(
                [_sample_sum(locus_smrna_non_pirna, tier1_loci, w) for w in s_refs]
            )
            mat_all_lfc = _log2fc(s_nonpi_all, wt_nonpi_all_med, smrna_pseudocount)

            s_map_all = _sample_sum(locus_smrna_mapped, tier1_loci, sid)
            wt_map_all_med = _safe_median(
                [_sample_sum(locus_smrna_mapped, tier1_loci, w) for w in s_refs]
            )
            mat_map_all_lfc = _log2fc(s_map_all, wt_map_all_med, smrna_pseudocount)

            s_uniq_all = _sample_sum(locus_smrna_uniq, tier1_loci, sid)
            wt_uniq_all_med = _safe_median(
                [_sample_sum(locus_smrna_uniq, tier1_loci, w) for w in s_refs]
            )
            mat_uniq_all_lfc = _log2fc(s_uniq_all, wt_uniq_all_med, smrna_pseudocount)

            ratio_s = sample_smrna_lib[sid][1] / max(1, sample_smrna_lib[sid][2])
            wt_ratio_med = _safe_median(
                [sample_smrna_lib[w][1] / max(1, sample_smrna_lib[w][2]) for w in s_refs]
            )
            global_ratio_lfc = _log2fc(ratio_s, wt_ratio_med, 0.01)

            t1_den = max(1e-9, sample_tier1_realloc_den.get(sid, 0.0))
            p1u_s = sample_tier1_1u_num.get(sid, 0.0) / t1_den
            p10a_s = sample_tier1_10a_num.get(sid, 0.0) / t1_den
            wt_1u_med = _safe_median(
                [
                    sample_tier1_1u_num.get(w, 0.0) / max(1e-9, sample_tier1_realloc_den.get(w, 0.0))
                    for w in s_refs
                ]
            )
            wt_10a_med = _safe_median(
                [
                    sample_tier1_10a_num.get(w, 0.0)
                    / max(1e-9, sample_tier1_realloc_den.get(w, 0.0))
                    for w in s_refs
                ]
            )

            row_out.update(
                {
                    "mature_non_pirna_clean_rpm": round(s_nonpi_clean, 2),
                    "mature_non_pirna_clean_lfc": round(mat_clean_lfc, 4),
                    "mature_non_pirna_clean_z": round(mat_clean_z, 3),
                    "mature_non_pirna_all_tier1_lfc": round(mat_all_lfc, 4),
                    "mature_mapped_all_tier1_lfc": round(mat_map_all_lfc, 4),
                    "mature_unique_all_tier1_lfc": round(mat_uniq_all_lfc, 4),
                    "global_24_31_ratio_lfc": round(global_ratio_lfc, 4),
                    "tier1_1U_pct": round(p1u_s, 2),
                    "tier1_10A_pct": round(p10a_s, 2),
                    "delta_1U_pct": round(p1u_s - wt_1u_med, 2),
                    "delta_10A_pct": round(p10a_s - wt_10a_med, 2),
                }
            )

        if has_rn and wt_rna_all:
            r_refs = _wt_refs(ct, wt_rna_by_ct, wt_rna_all)

            r_clean = _sample_sum(locus_rna_frac_cpm, clean_tier1_loci, sid)
            wt_r_clean_vals = [_sample_sum(locus_rna_frac_cpm, clean_tier1_loci, w) for w in r_refs]
            wt_r_clean_med = _safe_median(wt_r_clean_vals)
            pre_clean_lfc = _log2fc(r_clean, wt_r_clean_med, rna_pseudocount)
            wt_r_clean_lfcs = [
                _log2fc(v, wt_r_clean_med, rna_pseudocount) for v in wt_r_clean_vals
            ]
            wt_sd_r = _safe_sd(wt_r_clean_lfcs)
            pre_clean_z = pre_clean_lfc / wt_sd_r if wt_sd_r > 1e-6 else 0.0

            r_all = _sample_sum(locus_rna_frac_cpm, tier1_loci, sid)
            wt_r_all_med = _safe_median(
                [_sample_sum(locus_rna_frac_cpm, tier1_loci, w) for w in r_refs]
            )
            pre_all_lfc = _log2fc(r_all, wt_r_all_med, rna_pseudocount)

            r_u_clean = _sample_sum(locus_rna_uniq_cpm, clean_tier1_loci, sid)
            wt_r_u_clean_med = _safe_median(
                [_sample_sum(locus_rna_uniq_cpm, clean_tier1_loci, w) for w in r_refs]
            )
            pre_u_clean_lfc = _log2fc(r_u_clean, wt_r_u_clean_med, rna_pseudocount)

            row_out.update(
                {
                    "precursor_clean_cpm": round(r_clean, 4),
                    "precursor_clean_lfc": round(pre_clean_lfc, 4),
                    "precursor_clean_z": round(pre_clean_z, 3),
                    "precursor_all_tier1_cpm": round(r_all, 4),
                    "precursor_all_tier1_lfc": round(pre_all_lfc, 4),
                    "precursor_unique_clean_lfc": round(pre_u_clean_lfc, 4),
                }
            )

        row_out["quadrant_clean"] = classify_quadrant(
            pre_clean_lfc, mat_clean_lfc, precursor_lfc_thresh, mature_lfc_thresh
        )
        row_out["quadrant_all_tier1"] = classify_quadrant(
            pre_all_lfc, mat_all_lfc, precursor_lfc_thresh, mature_lfc_thresh
        )
        summary_rows.append(row_out)

    # Write all matrix & classification TSVs
    out_data_dir.mkdir(parents=True, exist_ok=True)
    out_fig_dir.mkdir(parents=True, exist_ok=True)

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
    report_lines = [
        "# Stage 4 Cross-Omics Integration Report (Precursor RNA vs Mature piRNA)",
        "",
        "## 1. Coverage & Reference Scope",
        f"- smRNA-seq quantified samples: **{len(smrna_samples_loaded)}** (WT={len(wt_smrna_all)})",
        f"- RNA-seq quantified samples: **{len(rna_samples_loaded)}** (WT={len(wt_rna_all)})",
        f"- Master unstranded loci: **{len(all_loci)}** "
        f"(Tier 1={len(tier1_loci)}, Clean non-exonic Tier 1={len(clean_tier1_loci)}).",
        f"- Classification thresholds: `|Precursor log2FC| >= {precursor_lfc_thresh}`, "
        f"`|Mature log2FC| >= {mature_lfc_thresh}`.",
        "",
        "## 2. KO 4-Quadrant Classification Breakdown (Clean Non-Exonic Tier 1)",
    ]
    for qname, cnt in sorted(quad_counts.items()):
        report_lines.append(f"- `{qname}`: **{cnt}**")

    if pos_rows:
        report_lines.extend(
            [
                "",
                "## 3. Canonical Positive Controls Calibration",
                "| Sample | Cell | Pre-RNA Clean LFC | Mat-piRNA NonPi LFC | Mat-piRNA Map LFC | Global 24-31/NonPi LFC | Δ1U% | Δ10A% | Quadrant |",
                "|---|---|---:|---:|---:|---:|---:|---:|---|",
            ]
        )
        for r in pos_rows:
            report_lines.append(
                f"| {r['sample_id']} | {r['cell_type']} | {r['precursor_clean_lfc'] or 'NA'} | "
                f"{r['mature_non_pirna_clean_lfc'] or 'NA'} | {r['mature_mapped_all_tier1_lfc'] or 'NA'} | "
                f"{r['global_24_31_ratio_lfc'] or 'NA'} | {r['delta_1U_pct'] or 'NA'} | "
                f"{r['delta_10A_pct'] or 'NA'} | {r['quadrant_clean']} |"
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
    parser.add_argument("--out-data-dir", type=Path, required=True, help="Output data directory.")
    parser.add_argument("--out-fig-dir", type=Path, required=True, help="Output figures directory.")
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
        precursor_lfc_thresh=args.precursor_lfc_thresh,
        mature_lfc_thresh=args.mature_lfc_thresh,
        smrna_pseudocount=args.smrna_pseudocount,
        rna_pseudocount=args.rna_pseudocount,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
