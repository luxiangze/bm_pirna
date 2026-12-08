#!/usr/bin/env python3
"""Build the unified Master piRNA Cluster Reference (Tier 1 WT + Tier 2 KO-specific).

Implements the two-tier consensus strategy for the 202-sample Bombyx screen:
- Tier 1 (WT baseline):
  1. ``WT_all_pooled`` clusters supported by >= ``wt_min_pool_support`` individual WTs (default 2),
  2. ``WT_eqdepth_pooled`` clusters (when available) with >= ``wt_min_pool_support`` individual WTs
     not overlapping #1 (rescues moderate-depth WT clusters masked by deep WT replicates),
  3. Reproducible individual-WT consensus clusters (``>= wt_min_rep_only_support`` WTs, default 3)
     not overlapping #1 or #2;
  adjacent same-strand mono-directional fragments within ``merge_distance`` bp (default 500)
  are merged without disturbing bidirectional cluster arm boundaries.
- Tier 2 (KO-specific / De-repressed):
  KO proTRAC clusters not overlapping Tier 1 that pass strict piRNA QC (24-31 nt >= 75%,
  1U >= 50% or 10A >= 50%, and anti-mRNA-degradation exonic-sense guard), merged across
  KO samples within ``merge_distance`` bp on compatible directionality/strand.

Exports:
- ``master_pirna_clusters.tsv`` (annotated master cluster table + unstranded locus mapping)
- ``master_ko_sample_summary.tsv`` (per-sample cluster metrics across all processed samples)
- ``master_pirna_clusters.stranded.gtf`` (strand-specific arm-split exons for smRNA-seq)
- ``master_pirna_clusters.unstranded.gtf`` (non-overlapping unstranded exons for RNA-seq -s 0)
- ``master_pirna_clusters.bed`` (BED6 for genome browser inspection)
- ``master_cluster_summary.md`` and ``master_pirna_clusters_qc.{png,pdf}``
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import logging
from pathlib import Path
import statistics
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from summarize_wt_protrac import (  # noqa: E402
    MASC_LOCUS,
    OKABE_AMBER,
    OKABE_BLUE,
    OKABE_GREEN,
    OKABE_GREY,
    OKABE_SKY,
    OKABE_VERMILION,
    ProtracCluster,
    _index_gene_models,
    _index_repeatmasker_for_chroms,
    _overlaps_masc,
    _protrac_strand_symbol,
    annotate_te_composition,
    classify_genomic_context,
    compute_bidirectional_arm_bounds,
    interval_overlap_bp,
    parse_results_table,
)

LOGGER = logging.getLogger("build_master_clusters")

# High-sensitivity WT and a8ce6030-validated endogenous/quasi-WT reference panels used to separate
# constitutive high-sensitivity WT clusters (Tier1B_high_sens_WT) from true KO-specific loci.
HIGH_SENS_TRUE_WTS = ("WT_rep1", "WT_rep12")
M3_ENDOGENOUS_WTS = ("Prep", "MARCH6", "KWMTBOMO05502")
E1_QUASI_WTS = (
    "HSPA8",
    "HSP70-3",
    "Sec13",
    "KWMTBOMO04400",
    "CONT7",
    "Prp18",
    "KWMTBOMO01431",
)


@dataclass
class CandidateCluster:
    """Mutable cluster candidate during Tier 1 / Tier 2 synthesis."""

    tier: str
    origin: str
    chrom: str
    start: int
    end: int
    directionality: str
    split_start: int | None
    split_end: int | None
    hits_norm_rep: float
    density_per_kb: float
    pct_1u: float
    pct_10a: float
    pct_24_31nt: float
    pct_main_strand: float
    supporting_ko_samples: list[str]
    tier2_subtype: str = "wt_baseline"
    tier_group: str = "Tier1_WT"
    high_sens_wt_samples: tuple[str, ...] = ()
    n_high_sens_wt_support: int = 0


def _find_sample_file(search_dirs: list[Path], filename: str) -> Path | None:
    """Locate the first existing file matching ``filename`` across candidate directories."""
    for d in search_dirs:
        p = d / filename
        if p.is_file():
            return p
    return None


def _consensus_split_coords(
    members: list[ProtracCluster],
    directionality: str,
    start: int,
    end: int,
) -> tuple[int | None, int | None]:
    """Derive median split coordinates for bidirectional consensus clusters."""
    if not directionality.startswith("bi:"):
        return None, None
    s1_vals: list[int] = []
    s2_vals: list[int] = []
    for m in members:
        if m.directionality == directionality and m.split_start is not None and m.split_end is not None:
            if start <= m.split_start <= m.split_end <= end:
                s1_vals.append(m.split_start)
                s2_vals.append(m.split_end)
    if not s1_vals:
        for m in members:
            if m.directionality.startswith("bi:") and m.split_start is not None and m.split_end is not None:
                c1 = max(start, min(end, m.split_start))
                c2 = max(c1, min(end, m.split_end))
                s1_vals.append(c1)
                s2_vals.append(c2)
    if not s1_vals:
        # Deterministic midpoint fallback only if member tables lacked split markers.
        mid = (start + end) // 2
        return mid, min(end, mid + 1)
    med1 = int(round(statistics.median(s1_vals)))
    med2 = int(round(statistics.median(s2_vals)))
    med1 = max(start, min(end, med1))
    med2 = max(med1, min(end, med2))
    return med1, med2


def _group_and_merge_member_clusters(
    clusters: list[ProtracCluster],
    merge_distance: int,
) -> list[tuple[str, int, int, str, list[ProtracCluster]]]:
    """Group overlapping/nearby member clusters by chromosome and compatible strandality.

    Mono-directional ``mono:plus`` and ``mono:minus`` clusters are merged strictly on
    the same strand within ``merge_distance`` bp; bidirectional calls are grouped
    together when overlapping or within ``merge_distance`` bp.
    """
    by_bucket: dict[tuple[str, str], list[ProtracCluster]] = defaultdict(list)
    for c in clusters:
        bucket = "bi" if c.directionality.startswith("bi:") else c.directionality
        by_bucket[(c.chrom, bucket)].append(c)

    grouped: list[tuple[str, int, int, str, list[ProtracCluster]]] = []
    for (chrom, _bucket), items in sorted(by_bucket.items()):
        items.sort(key=lambda c: (c.start, c.end))
        cur_start = items[0].start
        cur_end = items[0].end
        cur_members: list[ProtracCluster] = [items[0]]

        for c in items[1:]:
            if c.start <= cur_end + merge_distance + 1:
                cur_end = max(cur_end, c.end)
                cur_members.append(c)
            else:
                dom_dir = Counter(m.directionality for m in cur_members).most_common(1)[0][0]
                grouped.append((chrom, cur_start, cur_end, dom_dir, cur_members))
                cur_start = c.start
                cur_end = c.end
                cur_members = [c]

        dom_dir = Counter(m.directionality for m in cur_members).most_common(1)[0][0]
        grouped.append((chrom, cur_start, cur_end, dom_dir, cur_members))

    grouped.sort(key=lambda x: (x[0], x[1], x[2], x[3]))
    return grouped


def _merge_adjacent_same_strand_candidates(
    candidates: list[CandidateCluster],
    merge_distance: int,
) -> list[CandidateCluster]:
    """Merge adjacent mono-directional candidates on the same strand within ``merge_distance`` bp.

    Bidirectional candidates are kept separate so their split-arm coordinates remain exact.
    """
    if not candidates:
        return []

    mono_by_key: dict[tuple[str, str], list[CandidateCluster]] = defaultdict(list)
    passthrough: list[CandidateCluster] = []
    for cand in candidates:
        if cand.directionality in {"mono:plus", "mono:minus"}:
            mono_by_key[(cand.chrom, cand.directionality)].append(cand)
        else:
            passthrough.append(cand)

    merged_out: list[CandidateCluster] = list(passthrough)
    for (_chrom, _dir), items in mono_by_key.items():
        items.sort(key=lambda c: (c.start, c.end))
        cur = items[0]
        for nxt in items[1:]:
            if nxt.start <= cur.end + merge_distance + 1:
                w1 = max(1.0, cur.hits_norm_rep)
                w2 = max(1.0, nxt.hits_norm_rep)
                new_start = min(cur.start, nxt.start)
                new_end = max(cur.end, nxt.end)
                new_len_kb = max(1, new_end - new_start + 1) / 1000.0
                origins = list(dict.fromkeys([cur.origin, nxt.origin]))
                ko_sups = sorted(set(cur.supporting_ko_samples) | set(nxt.supporting_ko_samples))
                cur = CandidateCluster(
                    tier=cur.tier,
                    origin="+".join(origins),
                    chrom=cur.chrom,
                    start=new_start,
                    end=new_end,
                    directionality=cur.directionality,
                    split_start=None,
                    split_end=None,
                    hits_norm_rep=cur.hits_norm_rep + nxt.hits_norm_rep,
                    density_per_kb=(cur.hits_norm_rep + nxt.hits_norm_rep) / new_len_kb,
                    pct_1u=(cur.pct_1u * w1 + nxt.pct_1u * w2) / (w1 + w2),
                    pct_10a=(cur.pct_10a * w1 + nxt.pct_10a * w2) / (w1 + w2),
                    pct_24_31nt=(cur.pct_24_31nt * w1 + nxt.pct_24_31nt * w2) / (w1 + w2),
                    pct_main_strand=(cur.pct_main_strand * w1 + nxt.pct_main_strand * w2) / (w1 + w2),
                    supporting_ko_samples=ko_sups,
                    tier2_subtype=(
                        "multi_KO"
                        if cur.tier in {"Tier2_KO_specific", "Tier2_true_KO_specific"}
                        and len(ko_sups) >= 2
                        else cur.tier2_subtype
                    ),
                )
            else:
                merged_out.append(cur)
                cur = nxt
        merged_out.append(cur)

    merged_out.sort(key=lambda c: (c.chrom, c.start, c.end, c.directionality))
    return merged_out


def _overlaps_any(
    chrom: str,
    start: int,
    end: int,
    intervals_by_chrom: dict[str, list[tuple[int, int]]],
) -> bool:
    return any(
        interval_overlap_bp(start, end, iv_s, iv_e) > 0
        for iv_s, iv_e in intervals_by_chrom.get(chrom, [])
    )


def _passes_ko_specific_qc(
    pct_1u: float,
    pct_10a: float,
    pct_24_31nt: float,
    genomic_context: str,
    exon_overlap_frac: float,
    te_masked_frac: float,
    min_1u_or_10a: float = 50.0,
    min_24_31: float = 75.0,
) -> tuple[bool, str]:
    """Evaluate strict biological QC for Tier 2 KO-specific piRNA clusters."""
    if pct_24_31nt < min_24_31:
        return False, "low_pirna_size_frac"
    if pct_1u < min_1u_or_10a and pct_10a < min_1u_or_10a:
        return False, "low_1U_and_10A"
    # Anti-mRNA-degradation filter: reject exon-sense-dominated non-TE loci lacking strong 1U/10A.
    if (
        genomic_context == "exonic_sense"
        and exon_overlap_frac > 0.30
        and te_masked_frac < 0.15
        and pct_1u < 65.0
        and pct_10a < 50.0
    ):
        return False, "likely_mrna_degradation"
    return True, "pass"


def export_master_dual_gtfs_and_bed(
    master_rows: list[dict[str, object]],
    stranded_gtf_path: Path,
    unstranded_gtf_path: Path,
    bed_path: Path,
) -> tuple[int, int, dict[str, str]]:
    """Export stranded GTF, non-overlapping unstranded GTF, and BED6; return cluster->locus map."""
    stranded_gtf_path.parent.mkdir(parents=True, exist_ok=True)
    unstranded_gtf_path.parent.mkdir(parents=True, exist_ok=True)
    bed_path.parent.mkdir(parents=True, exist_ok=True)

    stranded_count = 0
    raw_unstranded_by_chrom: dict[str, list[tuple[int, int, str, str, str]]] = defaultdict(list)

    with (
        stranded_gtf_path.open("w", encoding="utf-8") as sfh,
        bed_path.open("w", encoding="utf-8") as bfh,
    ):
        sfh.write(
            "##description: Master piRNA cluster reference (Tier 1 WT + Tier 2 KO-specific) "
            "stranded arm-split view for smRNA-seq quantification\n"
        )
        for row in master_rows:
            cid = str(row["cluster_id"])
            tier = str(row["tier"])
            origin = str(row["origin"])
            chrom = str(row["chrom"])
            start = int(row["start"])
            end = int(row["end"])
            directionality = str(row["directionality"])
            s1_raw = row["split_start"]
            s2_raw = row["split_end"]
            s1_val = int(s1_raw) if s1_raw not in ("", None) else None
            s2_val = int(s2_raw) if s2_raw not in ("", None) else None
            n_wt = int(row["n_wt_support"])
            n_ko = int(row["n_ko_support"])
            gen_ctx = str(row["genomic_context"])
            masc_flag = str(row["overlaps_masc_locus"]).lower()
            score = min(1000, max(0, int(round(float(row["pct_1U"]) * 10))))

            arm_bounds = compute_bidirectional_arm_bounds(start, end, directionality, s1_val, s2_val)
            if arm_bounds is not None:
                for (a_start, a_end, a_strand, arm_role), suffix in zip(
                    arm_bounds, ("_armL", "_armR")
                ):
                    arm_id = f"{cid}{suffix}"
                    attrs = (
                        f'gene_id "{arm_id}"; transcript_id "{arm_id}"; '
                        f'parent_cluster_id "{cid}"; tier "{tier}"; origin "{origin}"; '
                        f'directionality "{directionality}"; arm_role "{arm_role}"; '
                        f'n_wt_support "{n_wt}"; n_ko_support "{n_ko}"; '
                        f'genomic_context "{gen_ctx}"; masc_locus "{masc_flag}";'
                    )
                    sfh.write(
                        f"{chrom}\tpre_pirna_master\texon\t{a_start}\t{a_end}\t.\t{a_strand}\t.\t{attrs}\n"
                    )
                    bfh.write(f"{chrom}\t{a_start - 1}\t{a_end}\t{arm_id}\t{score}\t{a_strand}\n")
                    stranded_count += 1
                # Keep full contiguous span [start, end] for unstranded RNA-seq precursor view.
                raw_unstranded_by_chrom[chrom].append((start, end, cid, tier, directionality))
            else:
                strand = _protrac_strand_symbol(directionality)
                attrs = (
                    f'gene_id "{cid}"; transcript_id "{cid}"; '
                    f'parent_cluster_id "{cid}"; tier "{tier}"; origin "{origin}"; '
                    f'directionality "{directionality}"; arm_role "whole"; '
                    f'n_wt_support "{n_wt}"; n_ko_support "{n_ko}"; '
                    f'genomic_context "{gen_ctx}"; masc_locus "{masc_flag}";'
                )
                sfh.write(
                    f"{chrom}\tpre_pirna_master\texon\t{start}\t{end}\t.\t{strand}\t.\t{attrs}\n"
                )
                bfh.write(f"{chrom}\t{start - 1}\t{end}\t{cid}\t{score}\t{strand}\n")
                stranded_count += 1
                raw_unstranded_by_chrom[chrom].append((start, end, cid, tier, directionality))

    # Merge any overlapping intervals across strands so featureCounts -s 0 never drops reads
    # as ambiguous overlaps.
    unstranded_records: list[tuple[str, int, int, str, str, str]] = []
    cluster_to_unstranded: dict[str, str] = {}

    for chrom in sorted(raw_unstranded_by_chrom):
        items = sorted(raw_unstranded_by_chrom[chrom], key=lambda x: (x[0], x[1]))
        groups: list[tuple[int, int, list[str], list[str], list[str]]] = []
        for a_start, a_end, cid, tier, dir_str in items:
            if groups and a_start <= groups[-1][1]:
                g_s, g_e, g_cids, g_tiers, g_dirs = groups[-1]
                groups[-1] = (
                    g_s,
                    max(g_e, a_end),
                    g_cids + ([cid] if cid not in g_cids else []),
                    g_tiers + ([tier] if tier not in g_tiers else []),
                    g_dirs + ([dir_str] if dir_str not in g_dirs else []),
                )
            else:
                groups.append((a_start, a_end, [cid], [tier], [dir_str]))

        for g_s, g_e, g_cids, g_tiers, g_dirs in groups:
            locus_id = g_cids[0] if len(g_cids) == 1 else "__".join(g_cids)
            for cid in g_cids:
                cluster_to_unstranded[cid] = locus_id
            unstranded_records.append(
                (chrom, g_s, g_e, locus_id, "+".join(g_tiers), "+".join(g_dirs))
            )

    with unstranded_gtf_path.open("w", encoding="utf-8") as ufh:
        ufh.write(
            "##description: Master piRNA cluster reference unstranded non-overlapping view "
            "for RNA-seq featureCounts (-p --countReadPairs -s 0)\n"
        )
        for chrom, g_s, g_e, locus_id, tiers_str, dirs_str in unstranded_records:
            attrs = (
                f'gene_id "{locus_id}"; transcript_id "{locus_id}"; '
                f'parent_cluster_ids "{locus_id}"; tier "{tiers_str}"; '
                f'directionality "{dirs_str}";'
            )
            ufh.write(f"{chrom}\tpre_pirna_master\texon\t{g_s}\t{g_e}\t.\t.\t.\t{attrs}\n")

    return stranded_count, len(unstranded_records), cluster_to_unstranded


def _plot_master_qc(
    master_rows: list[dict[str, object]],
    sample_rows: list[dict[str, object]],
    fig_png: Path,
    fig_pdf: Path,
) -> None:
    """Generate a 4-panel Master piRNA Cluster Reference QC figure."""
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5), constrained_layout=True)

    # Panel A: Tier & Origin composition
    ax_a = axes[0, 0]
    t1a_rows = [r for r in master_rows if r["tier"] == "Tier1A_core_WT"]
    t1b_rows = [r for r in master_rows if r["tier"] == "Tier1B_high_sens_WT"]
    t2_rows = [r for r in master_rows if r["tier"] == "Tier2_true_KO_specific"]
    tier_bars = [
        ("Tier1A: WT_all_pooled", sum(1 for r in t1a_rows if r["origin"] == "WT_all_pooled"), OKABE_BLUE),
        ("Tier1A: WT_eqdepth_pooled", sum(1 for r in t1a_rows if r["origin"] == "WT_eqdepth_pooled"), OKABE_BLUE),
        ("Tier1A: wt_rep_only", sum(1 for r in t1a_rows if r["origin"] == "wt_rep_only_candidate"), OKABE_BLUE),
        ("Tier1B: high_sens_WT", len(t1b_rows), OKABE_SKY),
        ("Tier2: true_KO_specific", len(t2_rows), OKABE_VERMILION),
    ]
    cats = [b[0] for b in tier_bars if b[1] > 0 or "Tier1B" in b[0] or "Tier2" in b[0]]
    vals = [b[1] for b in tier_bars if b[0] in cats]
    cols = [b[2] for b in tier_bars if b[0] in cats]
    ax_a.barh(list(range(len(cats))), vals, color=cols, edgecolor="black", linewidth=0.5)
    ax_a.set_yticks(list(range(len(cats))))
    ax_a.set_yticklabels(cats, fontsize=8)
    ax_a.invert_yaxis()
    ax_a.set_xlabel("Cluster count")
    ax_a.set_xlim(0, max([5, *vals]) * 1.2)
    for y, v in enumerate(vals):
        ax_a.text(v + max([5, *vals]) * 0.02, y, str(v), va="center", fontsize=8)
    ax_a.set_title(
        f"A. Master Reference Tiers (1A={len(t1a_rows)}, 1B={len(t1b_rows)}, Tier2={len(t2_rows)})"
    )

    # Panel B: 1U% vs 10A% scatter colored by Tier (legend in lower-left empty QC region)
    ax_b = axes[0, 1]
    for rows, col, lbl, marker in (
        (t1a_rows, OKABE_BLUE, f"Tier 1A core WT (n={len(t1a_rows)})", "o"),
        (t1b_rows, OKABE_SKY, f"Tier 1B high-sens WT (n={len(t1b_rows)})", "s"),
        (t2_rows, OKABE_VERMILION, f"Tier 2 true KO-specific (n={len(t2_rows)})", "^"),
    ):
        if not rows:
            continue
        ax_b.scatter(
            [float(r["pct_1U"]) for r in rows],
            [float(r["pct_10A"]) for r in rows],
            s=42,
            color=col,
            marker=marker,
            alpha=0.8,
            edgecolors="black",
            linewidths=0.5,
            label=lbl,
        )
    ax_b.axvline(50.0, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_b.axhline(50.0, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_b.set_xlim(0, 102)
    ax_b.set_ylim(0, 102)
    ax_b.set_xlabel("Reads with 1U (%)")
    ax_b.set_ylabel("Reads with 10A (%)")
    ax_b.set_title("B. 1U vs 10A Nucleotide Bias by Tier")
    ax_b.legend(loc="lower left", frameon=True, framealpha=0.9, edgecolor="#CCCCCC", fontsize=8)

    # Panel C: Per-sample predicted cluster count distribution (WT vs KO)
    ax_c = axes[1, 0]
    wt_s = [r for r in sample_rows if r["is_wt"] == "true"]
    ko_s = [r for r in sample_rows if r["is_wt"] == "false"]
    wt_counts = [int(r["n_clusters"]) for r in wt_s]
    ko_counts = [int(r["n_clusters"]) for r in ko_s]

    if ko_counts:
        bins = max(10, min(30, len(ko_counts) // 4 + 5))
        hist_vals, _, _ = ax_c.hist(
            ko_counts,
            bins=bins,
            color=OKABE_SKY,
            alpha=0.8,
            edgecolor="black",
            linewidth=0.5,
            label=f"KO samples (n={len(ko_counts)})",
        )
        ax_c.set_ylim(0, max(1.0, float(max(hist_vals))) * 1.24)
    if wt_counts:
        med_wt = statistics.median(wt_counts)
        ax_c.axvline(
            med_wt,
            color=OKABE_VERMILION,
            linestyle="--",
            linewidth=1.5,
            label=f"WT median={med_wt:.0f} (n={len(wt_counts)})",
        )
    ax_c.set_xlabel("Predicted proTRAC clusters per sample")
    ax_c.set_ylabel("Sample count")
    ax_c.set_title("C. Screen-Wide Cluster Count Distribution")
    ax_c.legend(loc="upper right", frameon=False, fontsize=8)

    # Panel D: Genomic context & TE composition breakdown
    ax_d = axes[1, 1]
    ctx_order = ["intergenic", "intronic", "exonic_antisense", "exonic_sense", "exonic_both"]
    te_order = ["DNA", "LTR", "LINE", "RC", "SINE", "Unknown", "None"]
    ctx_c = Counter(str(r["genomic_context"]) for r in master_rows)
    te_c = Counter(str(r["top_te_class"]) for r in master_rows)
    labels_d = [f"Ctx: {k}" for k in ctx_order] + [f"TopTE: {k}" for k in te_order]
    vals_d = [ctx_c.get(k, 0) for k in ctx_order] + [te_c.get(k, 0) for k in te_order]
    cols_d = [OKABE_GREEN] * len(ctx_order) + [OKABE_AMBER] * len(te_order)
    y_d = list(range(len(labels_d)))
    ax_d.barh(y_d, vals_d, color=cols_d, edgecolor="black", linewidth=0.5)
    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels(labels_d, fontsize=8)
    ax_d.invert_yaxis()
    ax_d.set_xlabel("Master cluster count")
    ax_d.set_xlim(0, max([5, *vals_d]) * 1.2)
    for y, v in zip(y_d, vals_d):
        ax_d.text(v + max([5, *vals_d]) * 0.02, y, str(v), va="center", fontsize=8)
    ax_d.set_title("D. Genomic Context & Dominant TE Class")

    fig_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_png, dpi=300)
    fig.savefig(fig_pdf)
    plt.close(fig)


def build_master_clusters(
    manifest_path: Path,
    protrac_dirs: list[Path],
    mapping_stats_dirs: list[Path],
    gene_gtf_path: Path,
    repeatmasker_out_path: Path,
    out_data_dir: Path,
    out_fig_dir: Path,
    wt_min_pool_support: int = 2,
    wt_min_rep_only_support: int = 3,
    merge_distance: int = 500,
    ko_min_1u_or_10a: float = 50.0,
    ko_min_24_31: float = 75.0,
    high_sens_true_wts: tuple[str, ...] = HIGH_SENS_TRUE_WTS,
    m3_endogenous_wts: tuple[str, ...] = M3_ENDOGENOUS_WTS,
    e1_quasi_wts: tuple[str, ...] = E1_QUASI_WTS,
    allow_partial_samples: bool = False,
) -> dict[str, int]:
    """Synthesize Tier 1 WT + Tier 2 KO-specific Master piRNA Cluster Reference."""
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Sample manifest not found: {manifest_path}")

    with manifest_path.open("r", encoding="utf-8", newline="") as fh:
        manifest_rows = list(csv.DictReader(fh, delimiter="\t"))
    if not manifest_rows:
        raise ValueError(f"Empty sample manifest: {manifest_path}")

    wt_samples = [r for r in manifest_rows if r["is_wt"].lower() == "true"]
    ko_samples = [r for r in manifest_rows if r["is_wt"].lower() == "false"]

    # Load WT pools
    pool_clusters: dict[str, list[ProtracCluster]] = {}
    for pool_name in ("WT_all_pooled", "WT_eqdepth_pooled", "WT_E_pooled", "WT_M_pooled"):
        rt = _find_sample_file(protrac_dirs, f"{pool_name}.results.table")
        if rt is not None:
            pool_clusters[pool_name], _ = parse_results_table(rt, pool_name)
            LOGGER.info("Loaded pool %s: %d clusters", pool_name, len(pool_clusters[pool_name]))

    if "WT_all_pooled" not in pool_clusters:
        raise FileNotFoundError(
            f"WT_all_pooled.results.table not found across protrac_dirs: {protrac_dirs}"
        )

    # Load individual WT and available KO samples
    indiv_wt_clusters: dict[str, list[ProtracCluster]] = {}
    indiv_ko_clusters: dict[str, list[ProtracCluster]] = {}
    sample_summary_rows: list[dict[str, object]] = []
    missing_ko: list[str] = []

    for row in manifest_rows:
        sample = row["smrna_sample"]
        is_wt = row["is_wt"].lower() == "true"
        rt = _find_sample_file(protrac_dirs, f"{sample}.results.table")
        if rt is None:
            if is_wt or not allow_partial_samples:
                raise FileNotFoundError(
                    f"Missing results.table for sample {sample!r} in {protrac_dirs}"
                )
            missing_ko.append(sample)
            continue

        clusters, footer = parse_results_table(rt, sample)
        if is_wt:
            indiv_wt_clusters[sample] = clusters
        else:
            indiv_ko_clusters[sample] = clusters

        ms_path = _find_sample_file(mapping_stats_dirs, f"{sample}.mapping_stats.tsv")
        input_reads = mapped_reads = mapped_24_31 = 0
        if ms_path is not None:
            with ms_path.open("r", encoding="utf-8", newline="") as mfh:
                ms_row = next(csv.DictReader(mfh, delimiter="\t"))
            input_reads = int(ms_row["input_reads"])
            mapped_reads = int(ms_row["mapped_reads"])
            mapped_24_31 = int(ms_row["mapped_24_31_reads"])

        pct_24_31_in_cl = (
            100.0 * footer.clustered_reads / mapped_24_31 if mapped_24_31 > 0 else 0.0
        )
        med_1u = round(statistics.median(c.pct_1u for c in clusters), 2) if clusters else 0.0
        med_10a = round(statistics.median(c.pct_10a for c in clusters), 2) if clusters else 0.0
        med_len = int(round(statistics.median(c.size_bp for c in clusters))) if clusters else 0

        sample_summary_rows.append(
            {
                "sample": sample,
                "rna_sample": row["rna_sample"],
                "gene_name": row["gene_name"],
                "silkbase_id": row["silkbase_id"],
                "cell_type": row["cell_type"],
                "smrna_batch": row.get("smrna_batch", ""),
                "rna_batch": row.get("rna_batch", ""),
                "stratum": f"{row.get('smrna_batch', '')}{row['cell_type']}",
                "is_wt": "true" if is_wt else "false",
                "input_reads": input_reads,
                "mapped_reads": mapped_reads,
                "mapped_24_31_reads": mapped_24_31,
                "n_clusters": footer.n_clusters,
                "total_cluster_bp": footer.total_cluster_bp,
                "pct_genome": round(footer.pct_genome, 4),
                "clustered_reads": footer.clustered_reads,
                "pct_24_31_reads_in_clusters": round(pct_24_31_in_cl, 2),
                "median_size_bp": med_len,
                "median_1U_pct": med_1u,
                "median_10A_pct": med_10a,
            }
        )

    if missing_ko:
        LOGGER.warning(
            "Partial mode active: %d KO samples not yet present (loaded %d WT + %d KO).",
            len(missing_ko),
            len(indiv_wt_clusters),
            len(indiv_ko_clusters),
        )

    def _wt_support_samples(chrom: str, start: int, end: int) -> list[str]:
        sups: list[str] = []
        for r in wt_samples:
            s = r["smrna_sample"]
            if any(
                c.chrom == chrom and interval_overlap_bp(start, end, c.start, c.end) > 0
                for c in indiv_wt_clusters[s]
            ):
                sups.append(s)
        return sups

    # --- Tier 1: WT Consensus ---
    tier1_raw: list[CandidateCluster] = []
    tier1_intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)

    # 1A: WT_all_pooled with n_wt_support >= wt_min_pool_support
    for c in sorted(pool_clusters["WT_all_pooled"], key=lambda x: (x.chrom, x.start, x.end)):
        sups = _wt_support_samples(c.chrom, c.start, c.end)
        if len(sups) >= wt_min_pool_support:
            tier1_raw.append(
                CandidateCluster(
                    tier="Tier1A_core_WT",
                    origin="WT_all_pooled",
                    chrom=c.chrom,
                    start=c.start,
                    end=c.end,
                    directionality=c.directionality,
                    split_start=c.split_start,
                    split_end=c.split_end,
                    hits_norm_rep=c.hits_norm,
                    density_per_kb=c.density_per_kb,
                    pct_1u=c.pct_1u,
                    pct_10a=c.pct_10a,
                    pct_24_31nt=c.pct_pirna_size,
                    pct_main_strand=c.pct_main_strand,
                    supporting_ko_samples=[],
                )
            )
            tier1_intervals[c.chrom].append((c.start, c.end))

    n_from_all_pool = len(tier1_raw)

    # 1B: WT_eqdepth_pooled rescue (clusters not overlapping 1A, n_wt_support >= wt_min_pool_support)
    n_from_eqdepth = 0
    for c in sorted(
        pool_clusters.get("WT_eqdepth_pooled", []), key=lambda x: (x.chrom, x.start, x.end)
    ):
        if _overlaps_any(c.chrom, c.start, c.end, tier1_intervals):
            continue
        sups = _wt_support_samples(c.chrom, c.start, c.end)
        if len(sups) >= wt_min_pool_support:
            tier1_raw.append(
                CandidateCluster(
                    tier="Tier1A_core_WT",
                    origin="WT_eqdepth_pooled",
                    chrom=c.chrom,
                    start=c.start,
                    end=c.end,
                    directionality=c.directionality,
                    split_start=c.split_start,
                    split_end=c.split_end,
                    hits_norm_rep=c.hits_norm,
                    density_per_kb=c.density_per_kb,
                    pct_1u=c.pct_1u,
                    pct_10a=c.pct_10a,
                    pct_24_31nt=c.pct_pirna_size,
                    pct_main_strand=c.pct_main_strand,
                    supporting_ko_samples=[],
                )
            )
            tier1_intervals[c.chrom].append((c.start, c.end))
            n_from_eqdepth += 1

    # 1C: Individual-WT reproducible rescue (>= wt_min_rep_only_support WTs outside 1A & 1B)
    non_pooled_wt: list[ProtracCluster] = []
    for s_name, clist in indiv_wt_clusters.items():
        for c in clist:
            if not _overlaps_any(c.chrom, c.start, c.end, tier1_intervals):
                non_pooled_wt.append(c)

    n_from_rep_only = 0
    for chrom, ms, me, dom_dir, members in _group_and_merge_member_clusters(
        non_pooled_wt, merge_distance=merge_distance
    ):
        uniq_wts = {m.sample for m in members}
        if len(uniq_wts) < wt_min_rep_only_support:
            continue
        s1, s2 = _consensus_split_coords(members, dom_dir, ms, me)
        tier1_raw.append(
            CandidateCluster(
                tier="Tier1A_core_WT",
                origin="wt_rep_only_candidate",
                chrom=chrom,
                start=ms,
                end=me,
                directionality=dom_dir,
                split_start=s1,
                split_end=s2,
                hits_norm_rep=statistics.mean(m.hits_norm for m in members),
                density_per_kb=statistics.mean(m.density_per_kb for m in members),
                pct_1u=statistics.mean(m.pct_1u for m in members),
                pct_10a=statistics.mean(m.pct_10a for m in members),
                pct_24_31nt=statistics.mean(m.pct_pirna_size for m in members),
                pct_main_strand=statistics.mean(m.pct_main_strand for m in members),
                supporting_ko_samples=[],
            )
        )
        tier1_intervals[chrom].append((ms, me))
        n_from_rep_only += 1

    tier1_merged = _merge_adjacent_same_strand_candidates(tier1_raw, merge_distance=merge_distance)

    # Rebuild final Tier 1 exclusion intervals
    tier1_final_intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for c in tier1_merged:
        tier1_final_intervals[c.chrom].append((c.start, c.end))

    # --- Tier 2: KO-Specific / De-repressed Clusters ---
    ko_non_wt_calls: list[ProtracCluster] = []
    for s_name in sorted(indiv_ko_clusters):
        for c in indiv_ko_clusters[s_name]:
            if not _overlaps_any(c.chrom, c.start, c.end, tier1_final_intervals):
                ko_non_wt_calls.append(c)

    ko_grouped = _group_and_merge_member_clusters(ko_non_wt_calls, merge_distance=merge_distance)

    # Index gene models & RepeatMasker across all Tier 1 + candidate Tier 2 chromosomes
    all_chroms = {c.chrom for c in tier1_merged} | {g[0] for g in ko_grouped}
    exon_index, gene_index = _index_gene_models(gene_gtf_path)
    rm_index = _index_repeatmasker_for_chroms(repeatmasker_out_path, all_chroms)

    tier2_candidates: list[CandidateCluster] = []
    ko_qc_reject_counts: Counter[str] = Counter()

    for chrom, ms, me, dom_dir, members in ko_grouped:
        avg_1u = statistics.mean(m.pct_1u for m in members)
        avg_10a = statistics.mean(m.pct_10a for m in members)
        avg_24_31 = statistics.mean(m.pct_pirna_size for m in members)
        gen_ctx, _ov_genes, _exon_bp, exon_frac = classify_genomic_context(
            chrom, ms, me, dom_dir, exon_index, gene_index
        )
        _te_bp, te_frac, _top_cls, _top_fam, _te_br = annotate_te_composition(
            rm_index, chrom, ms, me
        )
        ok, reason = _passes_ko_specific_qc(
            pct_1u=avg_1u,
            pct_10a=avg_10a,
            pct_24_31nt=avg_24_31,
            genomic_context=gen_ctx,
            exon_overlap_frac=exon_frac,
            te_masked_frac=te_frac,
            min_1u_or_10a=ko_min_1u_or_10a,
            min_24_31=ko_min_24_31,
        )
        if not ok:
            ko_qc_reject_counts[reason] += 1
            continue

        ko_sups = sorted({m.sample for m in members})
        s1, s2 = _consensus_split_coords(members, dom_dir, ms, me)
        tier2_candidates.append(
            CandidateCluster(
                tier="Tier2_true_KO_specific",
                origin="KO_specific_de_repressed",
                chrom=chrom,
                start=ms,
                end=me,
                directionality=dom_dir,
                split_start=s1,
                split_end=s2,
                hits_norm_rep=max(m.hits_norm for m in members),
                density_per_kb=max(m.density_per_kb for m in members),
                pct_1u=avg_1u,
                pct_10a=avg_10a,
                pct_24_31nt=avg_24_31,
                pct_main_strand=statistics.mean(m.pct_main_strand for m in members),
                supporting_ko_samples=ko_sups,
                tier2_subtype="multi_KO" if len(ko_sups) >= 2 else "single_KO",
            )
        )

    tier2_merged = _merge_adjacent_same_strand_candidates(
        tier2_candidates, merge_distance=merge_distance
    )

    # Assemble final annotated master rows with Tier1A / Tier1B / Tier2 stratification.
    wt_cell_by_sample = {r["smrna_sample"]: r["cell_type"] for r in wt_samples}
    ko_cell_by_sample = {r["smrna_sample"]: r["cell_type"] for r in ko_samples}

    def _ref_hits(
        ref_names: tuple[str, ...], source_map: dict[str, list[ProtracCluster]], chrom: str, s: int, e: int
    ) -> list[str]:
        hits: list[str] = []
        for ref_s in ref_names:
            clist = source_map.get(ref_s)
            if clist and any(
                c.chrom == chrom and interval_overlap_bp(s, e, c.start, c.end) > 0 for c in clist
            ):
                hits.append(ref_s)
        return hits

    master_rows: list[dict[str, object]] = []
    tier1b_supporting_by_sample: Counter[str] = Counter()
    tier2_supporting_by_sample: Counter[str] = Counter()

    for tier_prefix, cand_list in (("piC_WT", tier1_merged), ("piC_KO", tier2_merged)):
        for idx, cand in enumerate(cand_list, start=1):
            cid = f"{tier_prefix}_{idx:04d}"
            wt_sups = _wt_support_samples(cand.chrom, cand.start, cand.end)
            ko_sups_all = sorted(
                s
                for s, clist in indiv_ko_clusters.items()
                if any(
                    c.chrom == cand.chrom
                    and interval_overlap_bp(cand.start, cand.end, c.start, c.end) > 0
                    for c in clist
                )
            )
            hi_wt_hits = _ref_hits(
                high_sens_true_wts, indiv_wt_clusters, cand.chrom, cand.start, cand.end
            )
            m3_endo_hits = _ref_hits(
                m3_endogenous_wts, indiv_ko_clusters, cand.chrom, cand.start, cand.end
            )
            e1_quasi_hits = _ref_hits(
                e1_quasi_wts, indiv_ko_clusters, cand.chrom, cand.start, cand.end
            )
            combined_hi_refs = hi_wt_hits + m3_endo_hits + e1_quasi_hits

            if cand.tier == "Tier1A_core_WT":
                resolved_tier = "Tier1A_core_WT"
                resolved_group = "Tier1_WT"
                resolved_subtype = cand.tier2_subtype
            else:
                is_tier1b = (
                    (len(hi_wt_hits) >= 2)
                    or (
                        len(hi_wt_hits) >= 1
                        and (len(m3_endo_hits) >= 1 or len(e1_quasi_hits) >= 2)
                    )
                    or (len(m3_endo_hits) >= 2)
                    or (len(e1_quasi_hits) >= 4)
                    or (len(ko_sups_all) >= 40)
                )
                if is_tier1b:
                    resolved_tier = "Tier1B_high_sens_WT"
                    resolved_group = "Tier1_WT"
                    resolved_subtype = "high_sens_wt_constitutive"
                    for s in cand.supporting_ko_samples:
                        tier1b_supporting_by_sample[s] += 1
                else:
                    resolved_tier = "Tier2_true_KO_specific"
                    resolved_group = "Tier2_KO_specific"
                    resolved_subtype = "multi_KO" if len(ko_sups_all) >= 2 else "single_KO"
                    for s in cand.supporting_ko_samples:
                        tier2_supporting_by_sample[s] += 1

            gen_ctx, overlap_genes, exon_ov_bp, exon_ov_frac = classify_genomic_context(
                cand.chrom, cand.start, cand.end, cand.directionality, exon_index, gene_index
            )
            te_bp, te_frac, top_te_cls, top_te_fam, te_break = annotate_te_composition(
                rm_index, cand.chrom, cand.start, cand.end
            )
            # Determine RNA precursor purity class (critical for unstranded RNA-seq interpretation).
            if gen_ctx in {"intergenic", "intronic"}:
                rna_confound_class = "clean_non_exonic"
            elif gen_ctx == "exonic_antisense":
                rna_confound_class = "exonic_antisense_unstranded_caution"
            else:
                rna_confound_class = "exonic_sense_or_both_caution"

            master_rows.append(
                {
                    "cluster_id": cid,
                    "unstranded_locus_id": "",  # Filled after GTF export
                    "tier": resolved_tier,
                    "tier_group": resolved_group,
                    "tier2_subtype": resolved_subtype,
                    "origin": cand.origin,
                    "chrom": cand.chrom,
                    "start": cand.start,
                    "end": cand.end,
                    "length_bp": cand.end - cand.start + 1,
                    "strand": _protrac_strand_symbol(cand.directionality),
                    "directionality": cand.directionality,
                    "split_start": cand.split_start if cand.split_start is not None else "",
                    "split_end": cand.split_end if cand.split_end is not None else "",
                    "hits_norm_rep": round(cand.hits_norm_rep, 2),
                    "density_per_kb": round(cand.density_per_kb, 2),
                    "pct_1U": round(cand.pct_1u, 2),
                    "pct_10A": round(cand.pct_10a, 2),
                    "pct_24_31nt": round(cand.pct_24_31nt, 2),
                    "pct_main_strand": round(cand.pct_main_strand, 2),
                    "n_wt_support": len(wt_sups),
                    "n_wt_E_support": sum(1 for s in wt_sups if wt_cell_by_sample.get(s) == "E"),
                    "n_wt_M_support": sum(1 for s in wt_sups if wt_cell_by_sample.get(s) == "M"),
                    "wt_supporting_samples": ";".join(wt_sups) if wt_sups else "none",
                    "n_high_sens_wt_support": len(combined_hi_refs),
                    "high_sens_wt_samples": ";".join(combined_hi_refs)
                    if combined_hi_refs
                    else "none",
                    "n_ko_support": len(ko_sups_all),
                    "n_ko_E_support": sum(
                        1 for s in ko_sups_all if ko_cell_by_sample.get(s) == "E"
                    ),
                    "n_ko_M_support": sum(
                        1 for s in ko_sups_all if ko_cell_by_sample.get(s) == "M"
                    ),
                    "ko_supporting_samples": ";".join(ko_sups_all[:30])
                    + (f";...(+{len(ko_sups_all) - 30})" if len(ko_sups_all) > 30 else "")
                    if ko_sups_all
                    else "none",
                    "genomic_context": gen_ctx,
                    "rna_confound_class": rna_confound_class,
                    "overlap_gene_ids": overlap_genes,
                    "exon_overlap_bp": exon_ov_bp,
                    "exon_overlap_frac": round(exon_ov_frac, 4),
                    "overlaps_masc_locus": _overlaps_masc(cand.chrom, cand.start, cand.end),
                    "te_masked_bp": te_bp,
                    "te_masked_frac": round(te_frac, 4),
                    "top_te_class": top_te_cls,
                    "top_te_family": top_te_fam,
                    "te_class_breakdown": te_break,
                }
            )

    # Export GTFs & BED6 and backfill unstranded_locus_id
    out_data_dir.mkdir(parents=True, exist_ok=True)
    out_fig_dir.mkdir(parents=True, exist_ok=True)
    stranded_gtf = out_data_dir / "master_pirna_clusters.stranded.gtf"
    unstranded_gtf = out_data_dir / "master_pirna_clusters.unstranded.gtf"
    bed_path = out_data_dir / "master_pirna_clusters.bed"

    n_stranded, n_unstranded, cluster_to_unstranded = export_master_dual_gtfs_and_bed(
        master_rows, stranded_gtf, unstranded_gtf, bed_path
    )
    for row in master_rows:
        row["unstranded_locus_id"] = cluster_to_unstranded[str(row["cluster_id"])]

    # Add per-sample Tier1B and Tier2_true_KO_specific hit counts to sample_summary_rows
    for srow in sample_summary_rows:
        sname = str(srow["sample"])
        srow["n_tier1b_loci"] = tier1b_supporting_by_sample.get(sname, 0)
        srow["n_tier2_ko_specific_loci"] = tier2_supporting_by_sample.get(sname, 0)

    # Write TSV tables
    master_tsv = out_data_dir / "master_pirna_clusters.tsv"
    if master_rows:
        with master_tsv.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(master_rows[0].keys()), delimiter="\t")
            writer.writeheader()
            writer.writerows(master_rows)

    sample_tsv = out_data_dir / "master_ko_sample_summary.tsv"
    if sample_summary_rows:
        with sample_tsv.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(
                fh, fieldnames=list(sample_summary_rows[0].keys()), delimiter="\t"
            )
            writer.writeheader()
            writer.writerows(sample_summary_rows)

    fig_png = out_fig_dir / "master_pirna_clusters_qc.png"
    fig_pdf = out_fig_dir / "master_pirna_clusters_qc.pdf"
    _plot_master_qc(master_rows, sample_summary_rows, fig_png, fig_pdf)

    # Verify zero unsplit bidirectional clusters
    n_bi_total = sum(1 for r in master_rows if str(r["directionality"]).startswith("bi:"))
    n_bi_split = sum(
        1
        for r in master_rows
        if str(r["directionality"]).startswith("bi:")
        and compute_bidirectional_arm_bounds(
            int(r["start"]),
            int(r["end"]),
            str(r["directionality"]),
            int(r["split_start"]) if r["split_start"] not in ("", None) else None,
            int(r["split_end"]) if r["split_end"] not in ("", None) else None,
        )
        is not None
    )

    t1a_final = [r for r in master_rows if r["tier"] == "Tier1A_core_WT"]
    t1b_final = [r for r in master_rows if r["tier"] == "Tier1B_high_sens_WT"]
    t2_final = [r for r in master_rows if r["tier"] == "Tier2_true_KO_specific"]
    total_bp_t1a = sum(int(r["length_bp"]) for r in t1a_final)
    total_bp_t1b = sum(int(r["length_bp"]) for r in t1b_final)
    total_bp_t2 = sum(int(r["length_bp"]) for r in t2_final)
    n_masc = sum(1 for r in master_rows if bool(r["overlaps_masc_locus"]))

    summary_md = out_data_dir / "master_cluster_summary.md"
    md_lines = [
        "# Master piRNA Cluster Reference Summary (Stage 3)",
        "",
        "## 1. Input Coverage",
        f"- WT replicates loaded: **{len(indiv_wt_clusters)} / {len(wt_samples)}**",
        f"- KO samples loaded: **{len(indiv_ko_clusters)} / {len(ko_samples)}**"
        + (f" (partial mode; {len(missing_ko)} pending)" if missing_ko else ""),
        f"- Pools used: {', '.join(sorted(pool_clusters.keys()))}",
        "",
        "## 2. Master Reference Tiers",
        f"- **Tier 1A (Core WT Consensus)**: **{len(t1a_final)}** clusters ({total_bp_t1a:,} bp) "
        f"[raw pre-merge sources: `WT_all_pooled`={n_from_all_pool}, "
        f"`WT_eqdepth_pooled`={n_from_eqdepth}, `wt_rep_only_candidate`={n_from_rep_only}; "
        f"same-strand merge distance={merge_distance} bp].",
        f"- **Tier 1B (High-Sensitivity WT / Endogenous-WT Constitutive)**: **{len(t1b_final)}** clusters ({total_bp_t1b:,} bp).",
        f"- **Tier 2 (True KO-Specific / De-repressed)**: **{len(t2_final)}** clusters ({total_bp_t2:,} bp) "
        f"[multi_KO={sum(1 for r in t2_final if r['tier2_subtype'] == 'multi_KO')}, "
        f"single_KO={sum(1 for r in t2_final if r['tier2_subtype'] == 'single_KO')}; "
        f"QC rejected={dict(ko_qc_reject_counts)}].",
        f"- **Total Master Clusters**: **{len(master_rows)}** "
        f"(Tier 1 WT total={len(t1a_final) + len(t1b_final)}; "
        f"bidirectional arms split: **{n_bi_split}/{n_bi_total}**; "
        f"endogenous *Masc* locus `{MASC_LOCUS[0]}:{MASC_LOCUS[1]}-{MASC_LOCUS[2]}` overlap: **{n_masc}**).",
        "",
        "## 3. Exported Quantification References",
        f"- Stranded GTF (smRNA-seq): `{stranded_gtf}` (**{n_stranded}** arm/cluster features)",
        f"- Unstranded GTF (RNA-seq `-s 0`): `{unstranded_gtf}` (**{n_unstranded}** non-overlapping loci)",
        f"- Genome browser BED6: `{bed_path}`",
        f"- Master table: `{master_tsv}`",
        f"- Per-sample summary: `{sample_tsv}`",
    ]
    summary_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    LOGGER.info(
        "Built Master Reference: Tier1A=%d (%d bp), Tier1B=%d (%d bp), Tier2=%d (%d bp), bi split=%d/%d -> %s",
        len(t1a_final),
        total_bp_t1a,
        len(t1b_final),
        total_bp_t1b,
        len(t2_final),
        total_bp_t2,
        n_bi_split,
        n_bi_total,
        out_data_dir,
    )
    return {
        "n_tier1": len(t1a_final) + len(t1b_final),
        "n_tier1a": len(t1a_final),
        "n_tier1b": len(t1b_final),
        "n_tier2": len(t2_final),
        "n_master_total": len(master_rows),
        "n_stranded_features": n_stranded,
        "n_unstranded_loci": n_unstranded,
        "n_bi_total": n_bi_total,
        "n_bi_split": n_bi_split,
        "n_ko_loaded": len(indiv_ko_clusters),
    }


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Build unified Tier 1 WT + Tier 2 KO-specific Master piRNA Cluster Reference."
    )
    parser.add_argument("--manifest", type=Path, required=True, help="202-sample manifest TSV.")
    parser.add_argument(
        "--protrac-dirs",
        type=Path,
        nargs="+",
        required=True,
        help="Directories containing {sample}.results.table files.",
    )
    parser.add_argument(
        "--mapping-stats-dirs",
        type=Path,
        nargs="+",
        required=True,
        help="Directories containing {sample}.mapping_stats.tsv files.",
    )
    parser.add_argument("--gene-gtf", type=Path, required=True, help="SilkBase gene models GTF.")
    parser.add_argument(
        "--repeatmasker-out",
        type=Path,
        required=True,
        help="Classified RepeatMasker .out file.",
    )
    parser.add_argument("--out-data-dir", type=Path, required=True, help="Output tables/GTF dir.")
    parser.add_argument("--out-fig-dir", type=Path, required=True, help="Output figures dir.")
    parser.add_argument("--wt-min-pool-support", type=int, default=2)
    parser.add_argument("--wt-min-rep-only-support", type=int, default=3)
    parser.add_argument("--merge-distance", type=int, default=500)
    parser.add_argument("--ko-min-1u-or-10a", type=float, default=50.0)
    parser.add_argument("--ko-min-24-31", type=float, default=75.0)
    parser.add_argument(
        "--high-sens-true-wts",
        default=",".join(HIGH_SENS_TRUE_WTS),
        help="Comma-separated high-sensitivity true WT replicate names for Tier1B classification.",
    )
    parser.add_argument(
        "--m3-endogenous-wts",
        default=",".join(M3_ENDOGENOUS_WTS),
        help="Comma-separated 3M endogenous unedited WT sample names for Tier1B classification.",
    )
    parser.add_argument(
        "--e1-quasi-wts",
        default=",".join(E1_QUASI_WTS),
        help="Comma-separated 1E low-editing quasi-WT sample names for Tier1B classification.",
    )
    parser.add_argument(
        "--allow-partial-samples",
        action="store_true",
        help="Allow building a preliminary reference when some KO samples are still pending.",
    )
    return parser


def _split_csv_arg(raw: str) -> tuple[str, ...]:
    return tuple(s.strip() for s in raw.split(",") if s.strip())


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    build_master_clusters(
        manifest_path=args.manifest,
        protrac_dirs=args.protrac_dirs,
        mapping_stats_dirs=args.mapping_stats_dirs,
        gene_gtf_path=args.gene_gtf,
        repeatmasker_out_path=args.repeatmasker_out,
        out_data_dir=args.out_data_dir,
        out_fig_dir=args.out_fig_dir,
        wt_min_pool_support=args.wt_min_pool_support,
        wt_min_rep_only_support=args.wt_min_rep_only_support,
        merge_distance=args.merge_distance,
        ko_min_1u_or_10a=args.ko_min_1u_or_10a,
        ko_min_24_31=args.ko_min_24_31,
        high_sens_true_wts=_split_csv_arg(args.high_sens_true_wts),
        m3_endogenous_wts=_split_csv_arg(args.m3_endogenous_wts),
        e1_quasi_wts=_split_csv_arg(args.e1_quasi_wts),
        allow_partial_samples=args.allow_partial_samples,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
