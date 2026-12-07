#!/usr/bin/env python3
"""Compute batch-adjusted piRNA length matrices and 5'-anchored single-molecule metrics.

Implements the five diagnostic corrections for the 202-sample smRNA-seq dataset
(`workflow/smrna_pirna_workflow_20261129`, TE-mapped reads filtered to 23-35 nt):
1. Stratify baseline normalization by `smrna_batch x cell_type` instead of pooling all 12 WTs:
   - Strata with matched WTs (`4M`, `5E`, `5M`, `6M`): mean of same-stratum WTs.
   - Large strata without WTs (`1E`, `3E`, `3M`): median of same-stratum non-known KD samples.
   - Small stratum without WTs (`2E`, n=3): pooled `1E+3E` non-known E-cell median with explicit
     `baseline_caveat=True` and `exclude_from_rank=True` flags.
2. Compute both batch-adjusted percentage-point differences (`delta_pp`) and relative fold changes
   (`log2FC = log2((pct + 0.05) / (baseline + 0.05))`) so right-tail enrichment (31-35 nt) is not
   visually masked by the thicker left-tail baseline (23-25 nt).
3. Provide direction-aware summary metrics (`signed_peak_loss_pp = -delta_27_29_adj`, wing asymmetry)
   to separate mature peak collapse from sharper/cleaner libraries.
4. Decompose whole-library nucleotide purity (`1U`, `10A-only`, `Neither`) and track exact 20-nt
   5'-anchored canonical `1U` (top 5,000) and `10A-only` (top 3,000) piRNA species from `WT_rep3`
   to separate single-molecule 3'-end length shifts from non-piRNA degradation background.

Assumptions & input contract:
- Input collapsed FASTA headers follow `>{rank}-{read_count}` and sequences use DNA alphabet
  (`T` represents 5'-U).
- Analysis window is strictly 23-35 nt TE-mapped reads (`length_filter = '23-35'`).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from bm_pirna.config import EXTERNAL_DATA_DIR, PROCESSED_DATA_DIR, PROJ_ROOT

MIN_LEN = 23
MAX_LEN = 35
LENGTHS = list(range(MIN_LEN, MAX_LEN + 1))
LEN_COLS = [str(length) for length in LENGTHS]
LEFT_WING_COLS = ["23", "24", "25"]
RIGHT_WING_COLS = ["31", "32", "33", "34", "35"]

ANCHOR_PREFIX_LEN = 20
ANCHOR_REF_SAMPLE = "WT_rep3"
ANCHOR_MIN_MATURE_FRAC = 0.70
ANCHOR_TOP_1U = 5000
ANCHOR_TOP_10A = 3000
ANCHOR_MIN_READS_TARGET = 10
LOG2FC_PSEUDOCOUNT = 0.05
MIN_STRATUM_NONKNOWN_N = 10

DEFAULT_WORKFLOW_RESULTS = PROJ_ROOT / "workflow" / "smrna_pirna_workflow_20261129" / "results"
DEFAULT_PROCESSED_DIR = PROCESSED_DATA_DIR / "smrna_pirna_workflow_20261129"
DEFAULT_MANIFEST = PROCESSED_DATA_DIR / "pre_pirna_wt_20261201" / "sample_manifest_202.tsv"
DEFAULT_KNOWN_CSV = EXTERNAL_DATA_DIR / "known_piRNA_geneid.csv"


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Compute batch-adjusted piRNA length tables and 5'-anchored metrics."
    )
    parser.add_argument(
        "--workflow-results",
        type=Path,
        default=DEFAULT_WORKFLOW_RESULTS,
        help="Path to smrna_pirna_workflow results directory containing pirna_stats/collapsed.",
    )
    parser.add_argument(
        "--processed-dir",
        type=Path,
        default=DEFAULT_PROCESSED_DIR,
        help="Directory holding base length matrices and receiving adjusted outputs.",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=DEFAULT_MANIFEST,
        help="Path to 202-sample manifest TSV with smrna_batch and cell_type.",
    )
    parser.add_argument(
        "--known-csv",
        type=Path,
        default=DEFAULT_KNOWN_CSV,
        help="Path to known_piRNA_geneid.csv.",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=8,
        help="Number of parallel worker processes for FASTA scanning (default: 8).",
    )
    return parser.parse_args()


def _parse_collapsed_fasta_counts(
    fasta_path: Path,
    anchor_prefixes: set[str] | None = None,
) -> tuple[dict[str, int], dict[str, list[int]]]:
    """Scan a collapsed FASTA file for 23-35 nt nucleotide composition and 5'-prefix stats.

    Returns:
        comp: dict with total_reads, c_1u_only, c_10a_only, c_both, c_neither.
        prefix_stats: dict mapping 20-nt 5'-prefix -> [sum_len_x_cnt, sum_cnt, c23_26, c27_29, c30_35].
    """
    total_reads = 0
    c_1u_only = 0
    c_10a_only = 0
    c_both = 0
    c_neither = 0
    prefix_stats: dict[str, list[int]] = {}

    cnt = 0
    with fasta_path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line[0] == ">":
                try:
                    cnt = int(line.rsplit("-", 1)[-1])
                except ValueError as exc:
                    raise ValueError(
                        f"Unexpected collapsed FASTA header in {fasta_path}: {line!r}"
                    ) from exc
                continue

            seq = line.upper()
            seq_len = len(seq)
            if seq_len < MIN_LEN or seq_len > MAX_LEN:
                continue

            total_reads += cnt
            is_1u = seq[0] == "T"
            is_10a = seq[9] == "A"
            if is_1u and is_10a:
                c_both += cnt
            elif is_1u:
                c_1u_only += cnt
            elif is_10a:
                c_10a_only += cnt
            else:
                c_neither += cnt

            pref = seq[:ANCHOR_PREFIX_LEN]
            if anchor_prefixes is not None and pref not in anchor_prefixes:
                continue

            entry = prefix_stats.get(pref)
            if entry is None:
                entry = [0, 0, 0, 0, 0]
                prefix_stats[pref] = entry
            entry[0] += seq_len * cnt
            entry[1] += cnt
            if seq_len <= 26:
                entry[2] += cnt
            elif seq_len <= 29:
                entry[3] += cnt
            else:
                entry[4] += cnt

    comp = {
        "total_reads": total_reads,
        "c_1u_only": c_1u_only,
        "c_10a_only": c_10a_only,
        "c_both": c_both,
        "c_neither": c_neither,
    }
    return comp, prefix_stats


def build_anchor_reference(
    ref_fasta: Path,
    top_1u: int = ANCHOR_TOP_1U,
    top_10a: int = ANCHOR_TOP_10A,
    min_mature_frac: float = ANCHOR_MIN_MATURE_FRAC,
) -> tuple[dict[str, float], dict[str, float]]:
    """Select top canonical 1U-only and 10A-only 20-nt 5'-prefixes from reference WT sample."""
    _, prefix_stats = _parse_collapsed_fasta_counts(ref_fasta, anchor_prefixes=None)

    u1_candidates: list[tuple[int, str, float]] = []
    a10_candidates: list[tuple[int, str, float]] = []
    for pref, (sum_len, total_cnt, _, c27_29, _) in prefix_stats.items():
        if total_cnt <= 0 or (c27_29 / total_cnt) < min_mature_frac:
            continue
        is_1u = pref[0] == "T"
        is_10a = pref[9] == "A"
        mean_len = sum_len / total_cnt
        if is_1u and not is_10a:
            u1_candidates.append((total_cnt, pref, mean_len))
        elif (not is_1u) and is_10a:
            a10_candidates.append((total_cnt, pref, mean_len))

    # Deterministic descending count sort with lexicographical prefix tie-breaker
    u1_candidates.sort(key=lambda item: (-item[0], item[1]))
    a10_candidates.sort(key=lambda item: (-item[0], item[1]))

    u1_ref = {pref: mean_len for _, pref, mean_len in u1_candidates[:top_1u]}
    a10_ref = {pref: mean_len for _, pref, mean_len in a10_candidates[:top_10a]}
    if not u1_ref or not a10_ref:
        raise ValueError(
            f"Reference {ref_fasta} yielded insufficient anchors: 1U={len(u1_ref)}, 10A={len(a10_ref)}"
        )
    return u1_ref, a10_ref


def _aggregate_anchor_group(
    prefix_stats: dict[str, list[int]],
    ref_means: dict[str, float],
    min_reads: int = ANCHOR_MIN_READS_TARGET,
) -> dict[str, float]:
    """Summarize read-weighted length and paired per-prefix delta against reference."""
    sum_len = 0
    sum_cnt = 0
    c23_26 = 0
    c30_35 = 0
    paired_deltas: list[float] = []

    for pref, ref_mean in ref_means.items():
        entry = prefix_stats.get(pref)
        if entry is None or entry[1] < min_reads:
            continue
        sum_len += entry[0]
        sum_cnt += entry[1]
        c23_26 += entry[2]
        c30_35 += entry[4]
        paired_deltas.append((entry[0] / entry[1]) - ref_mean)

    if sum_cnt == 0:
        return {
            "mean_len": float("nan"),
            "paired_delta_vs_ref": float("nan"),
            "n_matched": 0,
            "pct_23_26": float("nan"),
            "pct_30_35": float("nan"),
        }

    return {
        "mean_len": sum_len / sum_cnt,
        "paired_delta_vs_ref": float(np.mean(paired_deltas)),
        "n_matched": len(paired_deltas),
        "pct_23_26": 100.0 * c23_26 / sum_cnt,
        "pct_30_35": 100.0 * c30_35 / sum_cnt,
    }


def _scan_one_sample(
    args: tuple[str, Path, dict[str, float], dict[str, float]],
) -> dict[str, object]:
    """Worker function to compute composition and 5'-anchored metrics for one sample."""
    sample, fasta_path, u1_ref, a10_ref = args
    both_set = set(u1_ref) | set(a10_ref)
    comp, prefix_stats = _parse_collapsed_fasta_counts(fasta_path, anchor_prefixes=both_set)
    total = comp["total_reads"]
    if total <= 0:
        raise ValueError(f"Sample {sample} has 0 reads in 23-35 nt window ({fasta_path})")

    u1_agg = _aggregate_anchor_group(prefix_stats, u1_ref)
    a10_agg = _aggregate_anchor_group(prefix_stats, a10_ref)

    return {
        "sample": sample,
        "collapsed_reads_23_35": total,
        "pct_1U": 100.0 * (comp["c_1u_only"] + comp["c_both"]) / total,
        "pct_1U_only": 100.0 * comp["c_1u_only"] / total,
        "pct_10A_only": 100.0 * comp["c_10a_only"] / total,
        "pct_both_1U10A": 100.0 * comp["c_both"] / total,
        "pct_neither": 100.0 * comp["c_neither"] / total,
        "anchor_1U_mean_len": u1_agg["mean_len"],
        "anchor_1U_paired_delta_vs_wt3": u1_agg["paired_delta_vs_ref"],
        "anchor_1U_n_matched": u1_agg["n_matched"],
        "anchor_1U_pct_23_26": u1_agg["pct_23_26"],
        "anchor_1U_pct_30_35": u1_agg["pct_30_35"],
        "anchor_10A_mean_len": a10_agg["mean_len"],
        "anchor_10A_paired_delta_vs_wt3": a10_agg["paired_delta_vs_ref"],
        "anchor_10A_n_matched": a10_agg["n_matched"],
        "anchor_10A_pct_23_26": a10_agg["pct_23_26"],
        "anchor_10A_pct_30_35": a10_agg["pct_30_35"],
    }


def compute_stratum_adjusted_tables(
    metrics_df: pd.DataFrame,
    pct_df: pd.DataFrame,
    manifest_df: pd.DataFrame,
    known_genes: set[str],
    seq_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Compute stratum baselines, batch-adjusted metrics, delta_pp matrix, and log2FC matrix."""
    # Validate strict 1-to-1 sample alignment across all inputs
    base_samples = set(metrics_df["sample"])
    pct_samples = set(pct_df["sample"])
    manifest_samples = set(manifest_df["smrna_sample"])
    seq_samples = set(seq_df["sample"])
    if not (base_samples == pct_samples == manifest_samples == seq_samples):
        raise ValueError(
            "Sample sets mismatch across inputs: "
            f"metrics={len(base_samples)}, pct={len(pct_samples)}, "
            f"manifest={len(manifest_samples)}, seq={len(seq_samples)}"
        )

    for col in LEN_COLS:
        if col not in pct_df.columns:
            raise ValueError(f"Missing length column {col!r} in pct_df")

    manifest_clean = manifest_df[
        ["smrna_sample", "gene_name", "silkbase_id", "seq_id", "smrna_batch", "cell_type"]
    ].rename(columns={"smrna_sample": "sample"})

    df = (
        metrics_df.rename(
            columns={
                "tvd_vs_control_pct": "tvd_unadjusted_pct",
                "delta_mean_len_vs_control": "delta_mean_len_unadjusted",
                "delta_total_rpm_vs_control_pct": "delta_total_rpm_unadjusted_pct",
            }
        )
        .merge(manifest_clean, on="sample", how="inner")
        .merge(seq_df, on="sample", how="inner")
    )
    df["stratum"] = df["smrna_batch"].astype(str) + df["cell_type"].astype(str)
    df["is_control"] = df["is_control"].astype(bool)
    df["is_known_pirna"] = df["sample"].isin(known_genes)
    df["sample_group"] = np.where(
        df["is_control"],
        "WT Control",
        np.where(df["is_known_pirna"], "Known piRNA", "Other KD"),
    )

    pct_indexed = pct_df.set_index("sample")[LEN_COLS].astype(float)
    df_indexed = df.set_index("sample")

    scalar_cols = [
        "mean_length",
        "pct_23_26",
        "pct_27_29",
        "pct_30_35",
        "ratio_27_to_28",
        "total_te_rpm",
        "pct_1U",
        "pct_10A_only",
        "pct_neither",
        "anchor_1U_mean_len",
        "anchor_1U_paired_delta_vs_wt3",
        "anchor_10A_mean_len",
        "anchor_10A_paired_delta_vs_wt3",
    ]

    # Pre-compute pooled E-cell non-known empirical reference (1E + 3E) for small-n caveat strata
    e_ref_pool = df.loc[
        df["stratum"].isin(["1E", "3E"]) & (~df["is_control"]) & (~df["is_known_pirna"]),
        "sample",
    ].tolist()

    baseline_rows: list[dict[str, object]] = []
    stratum_pct_base: dict[str, np.ndarray] = {}
    stratum_scalar_base: dict[str, dict[str, float]] = {}
    stratum_meta: dict[str, tuple[str, bool, bool]] = {}

    for stratum in sorted(df["stratum"].unique()):
        sub = df.loc[df["stratum"] == stratum]
        wt_samples = sub.loc[sub["is_control"], "sample"].tolist()
        nonknown_samples = sub.loc[
            (~sub["is_control"]) & (~sub["is_known_pirna"]), "sample"
        ].tolist()

        if len(wt_samples) > 0:
            pool = wt_samples
            method = "matched_wt_mean"
            use_mean = True
            caveat = False
            exclude_rank = False
        elif len(nonknown_samples) >= MIN_STRATUM_NONKNOWN_N:
            pool = nonknown_samples
            method = "stratum_nonknown_median"
            use_mean = False
            caveat = False
            exclude_rank = False
        else:
            if not e_ref_pool:
                raise ValueError(
                    f"No fallback E-cell reference pool available for stratum {stratum}"
                )
            pool = e_ref_pool
            method = "pooled_1E3E_nonknown_median_caveat"
            use_mean = False
            caveat = True
            exclude_rank = True

        pool_pct = pct_indexed.loc[pool].to_numpy(dtype=float)
        raw_base_pct = np.mean(pool_pct, axis=0) if use_mean else np.median(pool_pct, axis=0)
        raw_sum = float(np.sum(raw_base_pct))
        # Renormalize per-bin median vector to sum to 100.0 so signed delta_pp sums strictly to 0
        norm_base_pct = raw_base_pct * (100.0 / raw_sum)

        scalar_base: dict[str, float] = {}
        for col in scalar_cols:
            vals = df_indexed.loc[pool, col].to_numpy(dtype=float)
            scalar_base[col] = float(np.mean(vals) if use_mean else np.median(vals))

        stratum_pct_base[stratum] = norm_base_pct
        stratum_scalar_base[stratum] = scalar_base
        stratum_meta[stratum] = (method, caveat, exclude_rank)

        row: dict[str, object] = {
            "stratum": stratum,
            "smrna_batch": int(sub["smrna_batch"].iloc[0]),
            "cell_type": str(sub["cell_type"].iloc[0]),
            "n_total": int(len(sub)),
            "n_wt": int(len(wt_samples)),
            "n_known": int(sub["is_known_pirna"].sum()),
            "n_baseline_samples": int(len(pool)),
            "baseline_method": method,
            "baseline_caveat": caveat,
            "raw_pct_sum_before_norm": round(raw_sum, 4),
        }
        for col, val in zip(LEN_COLS, norm_base_pct, strict=True):
            row[f"pct_{col}"] = round(float(val), 4)
        for col, val in scalar_base.items():
            row[col] = round(val, 4)
        baseline_rows.append(row)

    baselines_df = pd.DataFrame(baseline_rows)

    # Build batch-adjusted delta_pp and log2FC matrices and per-sample adjusted metrics
    delta_pp_records: list[dict[str, object]] = []
    log2fc_records: list[dict[str, object]] = []
    adj_rows: list[dict[str, object]] = []

    left_idx = [LENGTHS.index(int(c)) for c in LEFT_WING_COLS]
    right_idx = [LENGTHS.index(int(c)) for c in RIGHT_WING_COLS]

    for row_dict in df.to_dict("records"):
        sample = str(row_dict["sample"])
        stratum = str(row_dict["stratum"])
        method, caveat, exclude_rank = stratum_meta[stratum]
        base_pct = stratum_pct_base[stratum]
        base_s = stratum_scalar_base[stratum]

        sample_pct = pct_indexed.loc[sample].to_numpy(dtype=float)
        delta_pp = sample_pct - base_pct
        log2fc = np.log2((sample_pct + LOG2FC_PSEUDOCOUNT) / (base_pct + LOG2FC_PSEUDOCOUNT))

        delta_rec: dict[str, object] = {"sample": sample}
        log2fc_rec: dict[str, object] = {"sample": sample}
        for col, d_val, l_val in zip(LEN_COLS, delta_pp, log2fc, strict=True):
            delta_rec[col] = round(float(d_val), 4)
            log2fc_rec[col] = round(float(l_val), 4)
        delta_pp_records.append(delta_rec)
        log2fc_records.append(log2fc_rec)

        tvd_adj = float(0.5 * np.sum(np.abs(delta_pp)))
        delta_27_29_adj = float(row_dict["pct_27_29"]) - base_s["pct_27_29"]
        delta_23_26_adj = float(row_dict["pct_23_26"]) - base_s["pct_23_26"]
        delta_30_35_adj = float(row_dict["pct_30_35"]) - base_s["pct_30_35"]
        signed_peak_loss = -delta_27_29_adj
        delta_mean_len_adj = float(row_dict["mean_length"]) - base_s["mean_length"]
        delta_ratio_27_28_adj = float(row_dict["ratio_27_to_28"]) - base_s["ratio_27_to_28"]
        delta_rpm_adj_pct = (
            100.0
            * (float(row_dict["total_te_rpm"]) - base_s["total_te_rpm"])
            / base_s["total_te_rpm"]
        )
        delta_1u_adj = float(row_dict["pct_1U"]) - base_s["pct_1U"]
        delta_10a_only_adj = float(row_dict["pct_10A_only"]) - base_s["pct_10A_only"]
        delta_neither_adj = float(row_dict["pct_neither"]) - base_s["pct_neither"]

        anchor_1u_delta_adj = (
            float(row_dict["anchor_1U_paired_delta_vs_wt3"])
            - base_s["anchor_1U_paired_delta_vs_wt3"]
        )
        anchor_10a_delta_adj = (
            float(row_dict["anchor_10A_paired_delta_vs_wt3"])
            - base_s["anchor_10A_paired_delta_vs_wt3"]
        )
        anchor_1u_mean_delta_adj = (
            float(row_dict["anchor_1U_mean_len"]) - base_s["anchor_1U_mean_len"]
        )
        anchor_10a_mean_delta_adj = (
            float(row_dict["anchor_10A_mean_len"]) - base_s["anchor_10A_mean_len"]
        )

        lfc_left = float(np.mean(log2fc[left_idx]))
        lfc_right = float(np.mean(log2fc[right_idx]))
        wing_asym = lfc_right - lfc_left

        # Transparent mechanism classification separating purity collapse from 3'-end length shifts
        if row_dict["is_control"]:
            pheno = "WT Control"
        elif caveat:
            pheno = "Caveat (2E, n=3)"
        elif delta_27_29_adj >= 2.5 and lfc_left < 0 and lfc_right < 0:
            pheno = "Peak sharpened (cleaner)"
        elif anchor_1u_delta_adj <= -0.07 and delta_1u_adj > -8.0:
            pheno = "3'-shortened (1U)"
        elif anchor_1u_delta_adj >= 0.055 and lfc_right >= 0.20 and wing_asym >= 0.15:
            pheno = "3'-lengthened (1U)"
        elif delta_1u_adj <= -4.5 or signed_peak_loss >= 4.0:
            pheno = "Peak collapse / background rise"
        elif anchor_10a_delta_adj <= -0.15:
            pheno = "10A-specific shortened"
        else:
            pheno = "Baseline / mild"

        out_row = dict(row_dict)
        out_row.update(
            {
                "baseline_method": method,
                "baseline_caveat": caveat,
                "exclude_from_rank": exclude_rank,
                "tvd_adj_pct": round(tvd_adj, 4),
                "signed_peak_loss_pp": round(signed_peak_loss, 4),
                "delta_27_29_adj": round(delta_27_29_adj, 4),
                "delta_23_26_adj": round(delta_23_26_adj, 4),
                "delta_30_35_adj": round(delta_30_35_adj, 4),
                "delta_mean_len_adj": round(delta_mean_len_adj, 4),
                "delta_ratio_27_28_adj": round(delta_ratio_27_28_adj, 4),
                "delta_total_rpm_adj_pct": round(delta_rpm_adj_pct, 4),
                "delta_1U_adj_pp": round(delta_1u_adj, 4),
                "delta_10A_only_adj_pp": round(delta_10a_only_adj, 4),
                "delta_neither_adj_pp": round(delta_neither_adj, 4),
                "anchor_1U_delta_adj": round(anchor_1u_delta_adj, 4),
                "anchor_10A_delta_adj": round(anchor_10a_delta_adj, 4),
                "anchor_1U_mean_delta_adj": round(anchor_1u_mean_delta_adj, 4),
                "anchor_10A_mean_delta_adj": round(anchor_10a_mean_delta_adj, 4),
                "log2fc_left_wing": round(lfc_left, 4),
                "log2fc_right_wing": round(lfc_right, 4),
                "wing_asymmetry_log2fc": round(wing_asym, 4),
                "phenotype_class": pheno,
            }
        )
        adj_rows.append(out_row)

    adj_df = pd.DataFrame(adj_rows)
    # Round raw sequence composition columns cleanly
    for col in [
        "pct_1U",
        "pct_1U_only",
        "pct_10A_only",
        "pct_both_1U10A",
        "pct_neither",
        "anchor_1U_mean_len",
        "anchor_1U_paired_delta_vs_wt3",
        "anchor_1U_pct_23_26",
        "anchor_1U_pct_30_35",
        "anchor_10A_mean_len",
        "anchor_10A_paired_delta_vs_wt3",
        "anchor_10A_pct_23_26",
        "anchor_10A_pct_30_35",
    ]:
        adj_df[col] = adj_df[col].round(4)

    # Sort deterministically: WT first, then ranked KDs by signed_peak_loss_pp descending
    adj_df = adj_df.sort_values(
        by=["is_control", "exclude_from_rank", "signed_peak_loss_pp", "sample"],
        ascending=[False, True, False, True],
    ).reset_index(drop=True)

    sample_order = adj_df["sample"].tolist()
    delta_pp_df = (
        pd.DataFrame(delta_pp_records).set_index("sample").loc[sample_order].reset_index()
    )
    log2fc_df = pd.DataFrame(log2fc_records).set_index("sample").loc[sample_order].reset_index()
    return adj_df, delta_pp_df, log2fc_df, baselines_df


def main() -> None:
    """Run batch-adjusted piRNA length and 5'-anchored computation across all 202 samples."""
    args = parse_args()
    collapsed_dir = args.workflow_results / "pirna_stats" / "collapsed"
    metrics_path = args.processed_dir / "pirna_length_overview_metrics.tsv"
    pct_path = args.processed_dir / "pirna_length_pct_matrix.tsv"

    for required in (collapsed_dir, metrics_path, pct_path, args.manifest, args.known_csv):
        if not required.exists():
            raise FileNotFoundError(f"Required input not found: {required}")

    metrics_df = pd.read_csv(metrics_path, sep="\t")
    pct_df = pd.read_csv(pct_path, sep="\t")
    manifest_df = pd.read_csv(args.manifest, sep="\t")
    known_df = pd.read_csv(args.known_csv)
    known_genes = set(known_df["gene_name"].astype(str))

    ref_fasta = collapsed_dir / f"{ANCHOR_REF_SAMPLE}.fa"
    if not ref_fasta.exists():
        raise FileNotFoundError(f"Reference anchor FASTA not found: {ref_fasta}")

    print(
        f"[1/3] Building 5'-anchor reference from {ANCHOR_REF_SAMPLE} "
        f"(top {ANCHOR_TOP_1U} 1U-only, top {ANCHOR_TOP_10A} 10A-only, "
        f">={ANCHOR_MIN_MATURE_FRAC:.0%} in 27-29 nt)..."
    )
    u1_ref, a10_ref = build_anchor_reference(ref_fasta)
    print(f"      Selected {len(u1_ref)} 1U anchors and {len(a10_ref)} 10A anchors.")

    samples = sorted(metrics_df["sample"].astype(str).tolist())
    tasks = []
    for sample in samples:
        fasta_path = collapsed_dir / f"{sample}.fa"
        if not fasta_path.exists():
            raise FileNotFoundError(f"Collapsed FASTA missing for sample {sample}: {fasta_path}")
        tasks.append((sample, fasta_path, u1_ref, a10_ref))

    print(f"[2/3] Scanning {len(tasks)} collapsed FASTA files with {args.workers} workers...")
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            seq_records = list(pool.map(_scan_one_sample, tasks))
    else:
        seq_records = [_scan_one_sample(task) for task in tasks]
    seq_df = pd.DataFrame(seq_records)

    print("[3/3] Computing stratum-specific baselines, delta_pp, log2FC, and adjusted metrics...")
    adj_df, delta_pp_df, log2fc_df, baselines_df = compute_stratum_adjusted_tables(
        metrics_df=metrics_df,
        pct_df=pct_df,
        manifest_df=manifest_df,
        known_genes=known_genes,
        seq_df=seq_df,
    )

    out_metrics = args.processed_dir / "pirna_length_batch_adjusted_metrics.tsv"
    out_delta = args.processed_dir / "pirna_length_delta_pp_adj_matrix.tsv"
    out_log2fc = args.processed_dir / "pirna_length_log2fc_adj_matrix.tsv"
    out_baselines = args.processed_dir / "pirna_length_stratum_baselines.tsv"

    adj_df.to_csv(out_metrics, sep="\t", index=False)
    delta_pp_df.to_csv(out_delta, sep="\t", index=False)
    log2fc_df.to_csv(out_log2fc, sep="\t", index=False)
    baselines_df.to_csv(out_baselines, sep="\t", index=False)

    print(f"Wrote {len(adj_df)} samples -> {out_metrics}")
    print(f"Wrote {len(delta_pp_df)} rows -> {out_delta}")
    print(f"Wrote {len(log2fc_df)} rows -> {out_log2fc}")
    print(f"Wrote {len(baselines_df)} strata -> {out_baselines}")
    print("\nPhenotype class counts:")
    print(adj_df["phenotype_class"].value_counts().to_string())


if __name__ == "__main__":
    main()
