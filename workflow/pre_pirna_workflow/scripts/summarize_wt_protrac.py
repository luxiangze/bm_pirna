#!/usr/bin/env python3
"""Summarize proTRAC WT piRNA cluster predictions, E vs M concordance, and QC report.

Parses ``results.table`` and ``mapping_stats.tsv`` across the 12 individual WT
samples plus pooled controls (``WT_all_pooled``, ``WT_E_pooled``, ``WT_M_pooled``),
annotates clusters against SilkBase gene models and RepeatMasker TE classes,
flags the endogenous *Masc* locus (``KWMTBOMO00474``), exports dual-view
stranded/unstranded GTF references, and generates a multi-panel QC figure and
Markdown report.
"""

from __future__ import annotations

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import logging
from pathlib import Path
import re
import statistics
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

LOGGER = logging.getLogger("summarize_wt_protrac")

# Endogenous SilkBase Masc locus (KWMTBOMO00474) on Bomo_Chr1 with +/-10 kb pad.
MASC_LOCUS = ("Bomo_Chr1", 13756271, 13792814)

_CLUSTER_LINE_RE = re.compile(
    r"^Cluster\s+(?P<num>\d+)\t"
    r"Location:\s*(?P<chrom>[^\t]+)\t"
    r"Coordinates:\s*(?P<start>\d+)-(?P<end>\d+)\t"
    r"Size \[bp\]:\s*(?P<size_bp>\d+)\t"
    r"Hits \(absolute\):\s*(?P<hits_abs>\d+)\t"
    r"Hits \(normalized\):\s*(?P<hits_norm>[0-9.eE+-]+)\t"
    r"Hits \(normalized\) per kb:\s*(?P<density>[0-9.eE+-]+)\t"
    r"Normalized hits with 1T:\s*(?P<pct_1t>[0-9.]+)%\t"
    r"Normalized hits with 10A:\s*(?P<pct_10a>[0-9.]+)%\t"
    r"Normalized hits [^:]+:\s*(?P<pct_size>[0-9.]+)%\t"
    r"Normalized hits on the main strand\(s\):\s*(?P<pct_strand>[0-9.]+)%\t"
    r"Predicted directionality:\s*(?P<dir_raw>[^\t\n]+)"
    r"(?:\tmasked \[bp\]:\s*(?P<masked_bp>\d+))?"
)
_SPLIT_RE = re.compile(r"\(split between (\d+) and (\d+)\)")
_FOOTER_SIZE_RE = re.compile(
    r"Total size of (\d+) predicted piRNA clusters:\s*(\d+)\s*bp\s*\(([0-9.]+)%\)"
)
_FOOTER_UNIQ_RE = re.compile(
    r"Non identical sequences that can be assigned to clusters:\s*(\d+)\s*\(([0-9.]+)%\)"
)
_FOOTER_READS_RE = re.compile(
    r"Sequence reads that can be assigned to clusters:\s*(\d+)\s*\(([0-9.]+)%\)"
)
_GTF_GENE_ID_RE = re.compile(r'(?:gene_id|name)\s+"([^"]+)"')

# Okabe-Ito colorblind-safe palette.
OKABE_BLUE = "#0072B2"
OKABE_VERMILION = "#D55E00"
OKABE_GREEN = "#009E73"
OKABE_AMBER = "#E69F00"
OKABE_PURPLE = "#CC79A7"
OKABE_SKY = "#56B4E9"
OKABE_GREY = "#7F7F7F"


@dataclass(frozen=True)
class ProtracCluster:
    """Single predicted cluster parsed from proTRAC ``results.table``."""

    sample: str
    cluster_num: int
    chrom: str
    start: int
    end: int
    size_bp: int
    hits_abs: int
    hits_norm: float
    density_per_kb: float
    pct_1u: float
    pct_10a: float
    pct_pirna_size: float
    pct_main_strand: float
    directionality_raw: str
    directionality: str
    split_start: int | None
    split_end: int | None
    masked_bp: int


@dataclass(frozen=True)
class ProtracSummaryFooter:
    """Dataset-level footer summary parsed from proTRAC ``results.table``."""

    n_clusters: int
    total_cluster_bp: int
    pct_genome: float
    clustered_unique_seqs: int
    clustered_reads: int


def parse_results_table(
    results_table_path: Path, sample: str
) -> tuple[list[ProtracCluster], ProtracSummaryFooter]:
    """Parse cluster rows and footer statistics from proTRAC ``results.table``."""
    if not results_table_path.is_file():
        raise FileNotFoundError(f"proTRAC results.table not found: {results_table_path}")

    clusters: list[ProtracCluster] = []
    n_clusters = 0
    total_cluster_bp = 0
    pct_genome = 0.0
    clustered_unique_seqs = 0
    clustered_reads = 0

    with results_table_path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            match = _CLUSTER_LINE_RE.match(line)
            if match:
                dir_raw = match.group("dir_raw").strip()
                split_match = _SPLIT_RE.search(dir_raw)
                split_start = int(split_match.group(1)) if split_match else None
                split_end = int(split_match.group(2)) if split_match else None
                directionality = _SPLIT_RE.sub("", dir_raw).strip()

                clusters.append(
                    ProtracCluster(
                        sample=sample,
                        cluster_num=int(match.group("num")),
                        chrom=match.group("chrom").strip(),
                        start=int(match.group("start")),
                        end=int(match.group("end")),
                        size_bp=int(match.group("size_bp")),
                        hits_abs=int(match.group("hits_abs")),
                        hits_norm=float(match.group("hits_norm")),
                        density_per_kb=float(match.group("density")),
                        pct_1u=float(match.group("pct_1t")),
                        pct_10a=float(match.group("pct_10a")),
                        pct_pirna_size=float(match.group("pct_size")),
                        pct_main_strand=float(match.group("pct_strand")),
                        directionality_raw=dir_raw,
                        directionality=directionality,
                        split_start=split_start,
                        split_end=split_end,
                        masked_bp=int(match.group("masked_bp") or 0),
                    )
                )
                continue

            m_size = _FOOTER_SIZE_RE.search(line)
            if m_size:
                n_clusters = int(m_size.group(1))
                total_cluster_bp = int(m_size.group(2))
                pct_genome = float(m_size.group(3))
                continue
            m_uniq = _FOOTER_UNIQ_RE.search(line)
            if m_uniq:
                clustered_unique_seqs = int(m_uniq.group(1))
                continue
            m_reads = _FOOTER_READS_RE.search(line)
            if m_reads:
                clustered_reads = int(m_reads.group(1))

    footer = ProtracSummaryFooter(
        n_clusters=n_clusters if n_clusters or not clusters else len(clusters),
        total_cluster_bp=total_cluster_bp or sum(c.size_bp for c in clusters),
        pct_genome=pct_genome,
        clustered_unique_seqs=clustered_unique_seqs,
        clustered_reads=clustered_reads,
    )
    return clusters, footer


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge closed 1-based genomic intervals ``(start, end)``."""
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged: list[tuple[int, int]] = [ordered[0]]
    for start, end in ordered[1:]:
        prev_start, prev_end = merged[-1]
        if start <= prev_end + 1:
            merged[-1] = (prev_start, max(prev_end, end))
        else:
            merged.append((start, end))
    return merged


def interval_overlap_bp(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    """Return closed 1-based overlap length in base pairs."""
    lo = max(a_start, b_start)
    hi = min(a_end, b_end)
    return max(0, hi - lo + 1)


def _index_gene_models(
    gene_gtf_path: Path,
) -> tuple[
    dict[str, tuple[list[int], list[tuple[int, int, str, str]]]],
    dict[str, tuple[list[int], list[tuple[int, int, str, str]]]],
]:
    """Index SilkBase exon and gene intervals per chromosome sorted by start."""
    if not gene_gtf_path.is_file():
        raise FileNotFoundError(f"Gene GTF not found: {gene_gtf_path}")

    exon_raw: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    gene_span_raw: dict[str, list[int | str]] = {}

    with gene_gtf_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            feature = parts[2]
            if feature not in {"exon", "gene", "mRNA", "transcript"}:
                continue
            chrom = parts[0]
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            m_gid = _GTF_GENE_ID_RE.search(parts[8])
            gene_id = m_gid.group(1) if m_gid else "unknown"

            if feature == "exon":
                exon_raw[chrom].append((start, end, strand, gene_id))
            prev = gene_span_raw.get(gene_id)
            if prev is None:
                gene_span_raw[gene_id] = [chrom, start, end, strand]
            else:
                prev[1] = min(int(prev[1]), start)
                prev[2] = max(int(prev[2]), end)

    gene_raw: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    for gid, (chrom, start, end, strand) in gene_span_raw.items():
        gene_raw[str(chrom)].append((int(start), int(end), str(strand), gid))

    def _build_index(
        raw: dict[str, list[tuple[int, int, str, str]]],
    ) -> dict[str, tuple[list[int], list[tuple[int, int, str, str]]]]:
        indexed: dict[str, tuple[list[int], list[tuple[int, int, str, str]]]] = {}
        for chrom, items in raw.items():
            # Track running max_end? Better: store simple sorted tuples and binary-search upper bound,
            # scanning backwards to any item whose start <= end; gene lengths are <= 300 kb so keep
            # exact prefix max end to bound left scan cleanly or scan chromosome entries directly
            # (SilkBase chromosomes have ~500-2000 genes each, super fast).
            items.sort(key=lambda x: (x[0], x[1]))
            starts = [x[0] for x in items]
            indexed[chrom] = (starts, items)
        return indexed

    return _build_index(exon_raw), _build_index(gene_raw)


def _query_intervals(
    index: dict[str, tuple[list[int], list[tuple[int, int, str, str]]]],
    chrom: str,
    start: int,
    end: int,
) -> list[tuple[int, int, str, str]]:
    """Return all indexed intervals overlapping ``[start, end]`` on ``chrom``."""
    entry = index.get(chrom)
    if entry is None:
        return []
    starts, items = entry
    right_idx = bisect_right(starts, end)
    hits: list[tuple[int, int, str, str]] = []
    for s, e, strand, label in items[:right_idx]:
        if e >= start:
            hits.append((s, e, strand, label))
    return hits


def classify_genomic_context(
    chrom: str,
    start: int,
    end: int,
    directionality: str,
    exon_index: dict[str, tuple[list[int], list[tuple[int, int, str, str]]]],
    gene_index: dict[str, tuple[list[int], list[tuple[int, int, str, str]]]],
) -> tuple[str, str, int, float]:
    """Classify a cluster as intergenic, intronic, exonic_sense, exonic_antisense, or exonic_both."""
    cluster_strands: set[str]
    if directionality == "mono:plus":
        cluster_strands = {"+"}
    elif directionality == "mono:minus":
        cluster_strands = {"-"}
    else:
        cluster_strands = {"+", "-"}

    exon_hits = _query_intervals(exon_index, chrom, start, end)
    gene_hits = _query_intervals(gene_index, chrom, start, end)

    overlapping_genes = sorted({g[3] for g in gene_hits} | {e[3] for e in exon_hits})
    exon_intervals: list[tuple[int, int]] = []
    has_sense_exon = False
    has_antisense_exon = False

    for es, ee, estrand, _ in exon_hits:
        ov_s = max(start, es)
        ov_e = min(end, ee)
        if ov_e >= ov_s:
            exon_intervals.append((ov_s, ov_e))
            if estrand in cluster_strands:
                has_sense_exon = True
            if any(cs != estrand and estrand in {"+", "-"} for cs in cluster_strands):
                has_antisense_exon = True

    merged_exon_ov = merge_intervals(exon_intervals)
    exon_ov_bp = sum(e - s + 1 for s, e in merged_exon_ov)
    exon_ov_frac = exon_ov_bp / max(1, end - start + 1)

    if exon_ov_bp > 0:
        if has_sense_exon and has_antisense_exon:
            context = "exonic_both"
        elif has_sense_exon:
            context = "exonic_sense"
        else:
            context = "exonic_antisense"
    elif gene_hits:
        context = "intronic"
    else:
        context = "intergenic"

    gene_str = ";".join(overlapping_genes) if overlapping_genes else "none"
    return context, gene_str, exon_ov_bp, exon_ov_frac


def _index_repeatmasker_for_chroms(
    rm_out_path: Path, target_chroms: set[str]
) -> dict[str, tuple[list[int], list[tuple[int, int, str, str]]]]:
    """Load RepeatMasker hits only for chromosomes carrying clusters."""
    if not rm_out_path.is_file():
        raise FileNotFoundError(f"RepeatMasker .out not found: {rm_out_path}")

    raw: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    with rm_out_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_num, line in enumerate(fh, start=1):
            if line_num <= 3:
                continue
            stripped = line.strip()
            if not stripped:
                continue
            parts = stripped.split()
            if len(parts) < 15:
                continue
            chrom = parts[4]
            if chrom not in target_chroms:
                continue
            start = int(parts[5])
            end = int(parts[6])
            te_name = parts[9]
            class_family = parts[10]
            raw[chrom].append((start, end, class_family, te_name))

    indexed: dict[str, tuple[list[int], list[tuple[int, int, str, str]]]] = {}
    for chrom, items in raw.items():
        items.sort(key=lambda x: (x[0], x[1]))
        indexed[chrom] = ([x[0] for x in items], items)
    return indexed


def annotate_te_composition(
    rm_index: dict[str, tuple[list[int], list[tuple[int, int, str, str]]]],
    chrom: str,
    start: int,
    end: int,
) -> tuple[int, float, str, str, str]:
    """Compute union TE masked bp and base-class breakdown inside a cluster."""
    hits = _query_intervals(rm_index, chrom, start, end)
    if not hits:
        return 0, 0.0, "None", "None", "None:0"

    all_intervals: list[tuple[int, int]] = []
    by_base_class: dict[str, list[tuple[int, int]]] = defaultdict(list)
    by_family: dict[str, list[tuple[int, int]]] = defaultdict(list)

    for rs, re_pos, class_family, _te_name in hits:
        ov_s = max(start, rs)
        ov_e = min(end, re_pos)
        if ov_e >= ov_s:
            all_intervals.append((ov_s, ov_e))
            base_class = class_family.split("/", 1)[0]
            by_base_class[base_class].append((ov_s, ov_e))
            by_family[class_family].append((ov_s, ov_e))

    total_te_bp = sum(e - s + 1 for s, e in merge_intervals(all_intervals))
    te_frac = total_te_bp / max(1, end - start + 1)

    class_bp = {
        cls: sum(e - s + 1 for s, e in merge_intervals(ivs))
        for cls, ivs in by_base_class.items()
    }
    family_bp = {
        fam: sum(e - s + 1 for s, e in merge_intervals(ivs))
        for fam, ivs in by_family.items()
    }

    top_class = max(class_bp.items(), key=lambda kv: (kv[1], kv[0]))[0]
    top_family = max(family_bp.items(), key=lambda kv: (kv[1], kv[0]))[0]
    breakdown = ";".join(
        f"{cls}:{bp}" for cls, bp in sorted(class_bp.items(), key=lambda kv: (-kv[1], kv[0]))
    )
    return total_te_bp, te_frac, top_class, top_family, breakdown


def _overlaps_masc(chrom: str, start: int, end: int) -> bool:
    return chrom == MASC_LOCUS[0] and interval_overlap_bp(start, end, MASC_LOCUS[1], MASC_LOCUS[2]) > 0


def _protrac_strand_symbol(directionality: str) -> str:
    if directionality == "mono:plus":
        return "+"
    if directionality == "mono:minus":
        return "-"
    return "."


def compute_bidirectional_arm_bounds(
    start: int,
    end: int,
    directionality: str,
    split_start: int | None,
    split_end: int | None,
) -> list[tuple[int, int, str, str]] | None:
    """Compute non-overlapping 1-based ``(start, end, strand, arm_role)`` bounds for a bi-cluster.

    Accepts both ``split_start < split_end`` and ``split_start == split_end`` (cases where
    opposite-strand piRNAs initiate at the same coordinate) by nudging the boundary by 1 bp
    within ``[start, end]`` so every bidirectional cluster cleanly splits into ``+`` and ``-`` arms.
    """
    if not directionality.startswith("bi:") or split_start is None or split_end is None:
        return None
    s1 = int(split_start)
    s2 = int(split_end)
    if not (start <= s1 <= s2 <= end) or end <= start:
        return None

    if directionality == "bi:plus-minus":
        arm_left_strand, arm_right_strand = "+", "-"
    else:
        arm_left_strand, arm_right_strand = "-", "+"

    if s1 == s2:
        if s1 < end:
            left_end = s1
            right_start = s1 + 1
        else:
            left_end = s1 - 1
            right_start = s1
    else:
        left_end = s1
        right_start = s2

    if left_end < start or right_start > end:
        return None

    return [
        (start, left_end, arm_left_strand, "left_arm"),
        (right_start, end, arm_right_strand, "right_arm"),
    ]


def write_dual_view_gtfs(
    consensus_rows: list[dict[str, object]],
    stranded_gtf_path: Path,
    unstranded_gtf_path: Path,
) -> tuple[int, int]:
    """Export paired stranded (smRNA -s 1) and unstranded (RNA -s 0) GTF files."""
    stranded_gtf_path.parent.mkdir(parents=True, exist_ok=True)
    unstranded_gtf_path.parent.mkdir(parents=True, exist_ok=True)

    stranded_count = 0
    raw_unstranded_by_chrom: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)

    with stranded_gtf_path.open("w", encoding="utf-8") as sfh:
        sfh.write(
            "##description: WT consensus piRNA clusters stranded view for smRNA-seq featureCounts (-s 1)\n"
        )
        for row in consensus_rows:
            if row["origin"] != "WT_all_pooled":
                continue
            cid = str(row["cluster_id"])
            chrom = str(row["chrom"])
            start = int(row["start"])
            end = int(row["end"])
            directionality = str(row["directionality"])
            split_start = row["split_start"]
            split_end = row["split_end"]
            n_sup = int(row["n_wt_support"])
            gen_ctx = str(row["genomic_context"])
            masc_flag = str(row["overlaps_masc_locus"]).lower()

            s1_val = int(split_start) if split_start not in ("", None) else None
            s2_val = int(split_end) if split_end not in ("", None) else None
            arm_bounds = compute_bidirectional_arm_bounds(start, end, directionality, s1_val, s2_val)

            if arm_bounds is not None:
                for (a_start, a_end, a_strand, arm_role), suffix in zip(
                    arm_bounds, ("_armL", "_armR")
                ):
                    arm_id = f"{cid}{suffix}"
                    attrs = (
                        f'gene_id "{arm_id}"; transcript_id "{arm_id}"; '
                        f'parent_cluster_id "{cid}"; directionality "{directionality}"; '
                        f'arm_role "{arm_role}"; n_wt_support "{n_sup}"; '
                        f'genomic_context "{gen_ctx}"; masc_locus "{masc_flag}";'
                    )
                    sfh.write(
                        f"{chrom}\tpre_pirna_wt\texon\t{a_start}\t{a_end}\t.\t{a_strand}\t.\t{attrs}\n"
                    )
                    stranded_count += 1
                raw_unstranded_by_chrom[chrom].append((start, end, cid, directionality))
            else:
                strand = _protrac_strand_symbol(directionality)
                attrs = (
                    f'gene_id "{cid}"; transcript_id "{cid}"; '
                    f'parent_cluster_id "{cid}"; directionality "{directionality}"; '
                    f'arm_role "whole"; n_wt_support "{n_sup}"; '
                    f'genomic_context "{gen_ctx}"; masc_locus "{masc_flag}";'
                )
                sfh.write(
                    f"{chrom}\tpre_pirna_wt\texon\t{start}\t{end}\t.\t{strand}\t.\t{attrs}\n"
                )
                stranded_count += 1
                raw_unstranded_by_chrom[chrom].append((start, end, cid, directionality))

    # Merge any overlapping/adjacent intervals on the same chromosome into non-overlapping
    # unstranded exons so featureCounts -s 0 does not discard ambiguous overlap reads.
    unstranded_records: list[tuple[str, int, int, str, str]] = []
    for chrom in sorted(raw_unstranded_by_chrom):
        items = sorted(raw_unstranded_by_chrom[chrom], key=lambda x: (x[0], x[1]))
        groups: list[tuple[int, int, list[str], list[str]]] = []
        for a_start, a_end, cid, dir_str in items:
            if groups and a_start <= groups[-1][1]:
                g_start, g_end, g_cids, g_dirs = groups[-1]
                groups[-1] = (
                    g_start,
                    max(g_end, a_end),
                    g_cids + ([cid] if cid not in g_cids else []),
                    g_dirs + ([dir_str] if dir_str not in g_dirs else []),
                )
            else:
                groups.append((a_start, a_end, [cid], [dir_str]))

        for g_start, g_end, g_cids, g_dirs in groups:
            if len(g_cids) == 1:
                gene_id = g_cids[0]
            else:
                gene_id = "__".join(g_cids)
            unstranded_records.append((chrom, g_start, g_end, gene_id, "+".join(g_dirs)))

    with unstranded_gtf_path.open("w", encoding="utf-8") as ufh:
        ufh.write("##description: WT consensus piRNA clusters unstranded non-overlapping view for RNA-seq featureCounts (-s 0)\n")
        for chrom, g_start, g_end, gene_id, dirs_str in unstranded_records:
            attrs = (
                f'gene_id "{gene_id}"; transcript_id "{gene_id}"; '
                f'parent_cluster_ids "{gene_id}"; directionality "{dirs_str}";'
            )
            ufh.write(f"{chrom}\tpre_pirna_wt\texon\t{g_start}\t{g_end}\t.\t.\t.\t{attrs}\n")

    return stranded_count, len(unstranded_records)


def _compute_bp_overlap_pair(
    clusters_a: list[ProtracCluster], clusters_b: list[ProtracCluster]
) -> tuple[int, int, int, float]:
    """Compute union bp of A, union bp of B, intersection bp, and Jaccard index."""
    by_chrom_a: dict[str, list[tuple[int, int]]] = defaultdict(list)
    by_chrom_b: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for c in clusters_a:
        by_chrom_a[c.chrom].append((c.start, c.end))
    for c in clusters_b:
        by_chrom_b[c.chrom].append((c.start, c.end))

    bp_a = 0
    bp_b = 0
    bp_inter = 0
    for chrom in set(by_chrom_a) | set(by_chrom_b):
        ma = merge_intervals(by_chrom_a.get(chrom, []))
        mb = merge_intervals(by_chrom_b.get(chrom, []))
        bp_a += sum(e - s + 1 for s, e in ma)
        bp_b += sum(e - s + 1 for s, e in mb)
        for sa, ea in ma:
            for sb, eb in mb:
                bp_inter += interval_overlap_bp(sa, ea, sb, eb)

    bp_union = bp_a + bp_b - bp_inter
    jaccard = bp_inter / bp_union if bp_union > 0 else 0.0
    return bp_a, bp_b, bp_inter, jaccard


def _plot_wt_qc(
    sample_summary: list[dict[str, object]],
    consensus_rows: list[dict[str, object]],
    e_vs_m: dict[str, object],
    fig_png_path: Path,
    fig_pdf_path: Path,
) -> None:
    """Generate 4-panel WT piRNA cluster QC figure."""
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

    # Panel A: Cluster counts & % mapped 24-31nt reads in clusters per sample + pool
    ax_a = axes[0, 0]
    labels = [str(r["sample"]) for r in sample_summary]
    n_clusts = [int(r["n_clusters"]) for r in sample_summary]
    pct_expl = [float(r["pct_24_31_reads_in_clusters"]) for r in sample_summary]
    colors_a = []
    for r in sample_summary:
        grp = str(r["sample_group"])
        if grp == "individual_E" or grp == "pooled_E":
            colors_a.append(OKABE_BLUE)
        elif grp == "individual_M" or grp == "pooled_M":
            colors_a.append(OKABE_VERMILION)
        else:
            colors_a.append(OKABE_GREEN)

    x_pos = list(range(len(labels)))
    ax_a.bar(x_pos, n_clusts, color=colors_a, alpha=0.88, edgecolor="black", linewidth=0.5)
    ax_a.set_xticks(x_pos)
    ax_a.set_xticklabels(labels, rotation=40, ha="right", fontsize=8)
    ax_a.set_ylabel("Predicted piRNA clusters (count)")
    ax_a.set_ylim(0, max([10, *n_clusts]) * 1.24)
    ax_a.set_title("A. proTRAC Clusters & Explained 24-31 nt Reads")

    ax_a2 = ax_a.twinx()
    ax_a2.spines["top"].set_visible(False)
    ax_a2.plot(
        x_pos,
        pct_expl,
        color="#222222",
        marker="o",
        markersize=4,
        linewidth=1.2,
        label="% 24-31 nt in clusters",
    )
    ax_a2.set_ylabel("Mapped 24-31 nt reads in clusters (%)")
    ax_a2.set_ylim(0, max([10.0, *pct_expl]) * 1.24)

    from matplotlib.patches import Patch

    legend_a = [
        Patch(facecolor=OKABE_BLUE, edgecolor="black", label="BmE (E)"),
        Patch(facecolor=OKABE_VERMILION, edgecolor="black", label="BmE-Masc (M)"),
        Patch(facecolor=OKABE_GREEN, edgecolor="black", label="WT All Pooled"),
    ]
    ax_a.legend(handles=legend_a, loc="upper center", ncol=3, frameon=False, fontsize=8)

    # Panel B: Replicate support distribution for WT_all_pooled consensus clusters
    ax_b = axes[0, 1]
    wt_pooled_rows = [r for r in consensus_rows if r["origin"] == "WT_all_pooled"]
    support_counts = Counter(int(r["n_wt_support"]) for r in wt_pooled_rows)
    xs_sup = list(range(0, 13))
    ys_sup = [support_counts.get(k, 0) for k in xs_sup]
    ax_b.bar(xs_sup, ys_sup, color=OKABE_BLUE, edgecolor="black", linewidth=0.6)
    for x, y in zip(xs_sup, ys_sup):
        if y > 0:
            ax_b.text(x, y + max(ys_sup, default=1) * 0.02, str(y), ha="center", va="bottom", fontsize=7.5)
    ax_b.set_xticks(xs_sup)
    ax_b.set_ylim(0, max([5, *ys_sup]) * 1.22)
    ax_b.set_xlabel("Number of supporting individual WT replicates (out of 12)")
    ax_b.set_ylabel("WT_all_pooled cluster count")
    ax_b.set_title(
        f"B. Replicate Support & E/M Overlap (Jaccard={float(e_vs_m['bp_jaccard']):.2f})"
    )
    info_box = (
        f"Total WT_all_pooled: {len(wt_pooled_rows)}\n"
        f"Support >=2 WTs: {sum(1 for r in wt_pooled_rows if int(r['n_wt_support']) >= 2)}\n"
        f"WT_E_pooled: {e_vs_m['n_clusters_E']} | WT_M_pooled: {e_vs_m['n_clusters_M']}\n"
        f"Shared loci (E & M): {e_vs_m['n_shared_E_in_M']}"
    )
    ax_b.text(
        0.03,
        0.95,
        info_box,
        transform=ax_b.transAxes,
        ha="left",
        va="top",
        fontsize=8,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )

    # Panel C: 1U% vs 10A% scatter for consensus clusters colored by directionality
    ax_c = axes[1, 0]
    dir_groups: dict[str, list[dict[str, object]]] = defaultdict(list)
    for r in wt_pooled_rows:
        d = str(r["directionality"])
        key = "bi" if d.startswith("bi") else d
        dir_groups[key].append(r)

    dir_styles = {
        "mono:plus": (OKABE_BLUE, "mono:plus"),
        "mono:minus": (OKABE_VERMILION, "mono:minus"),
        "bi": (OKABE_GREEN, "bidirectional"),
    }
    for key, (col, lbl) in dir_styles.items():
        grp_rows = dir_groups.get(key, [])
        if not grp_rows:
            continue
        xs_c = [float(r["pct_1U"]) for r in grp_rows]
        ys_c = [float(r["pct_10A"]) for r in grp_rows]
        sizes_c = [max(22.0, min(220.0, 20.0 + float(r["hits_norm_pooled"]) ** 0.25 * 5.0)) for r in grp_rows]
        ax_c.scatter(
            xs_c,
            ys_c,
            s=sizes_c,
            color=col,
            alpha=0.75,
            edgecolors="black",
            linewidths=0.5,
            label=f"{lbl} (n={len(grp_rows)})",
        )
    ax_c.axhline(25.0, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_c.axvline(50.0, color=OKABE_GREY, linestyle="--", linewidth=0.8)
    ax_c.set_xlim(0, 102)
    ax_c.set_ylim(0, 102)
    ax_c.set_xlabel("Reads with 1U (%)")
    ax_c.set_ylabel("Reads with 10A (%)")
    ax_c.set_title("C. Consensus Cluster 1U / 10A Bias & Strandality")
    ax_c.legend(loc="upper right", frameon=False, fontsize=8)

    # Panel D: Genomic context and top TE class composition
    ax_d = axes[1, 1]
    ctx_order = ["intergenic", "intronic", "exonic_antisense", "exonic_sense", "exonic_both"]
    te_order = ["LTR", "LINE", "DNA", "SINE", "RC", "Unknown", "None"]
    ctx_counts = Counter(str(r["genomic_context"]) for r in wt_pooled_rows)
    te_counts = Counter(str(r["top_te_class"]) for r in wt_pooled_rows)

    ctx_vals = [ctx_counts.get(k, 0) for k in ctx_order]
    te_vals = [te_counts.get(k, 0) for k in te_order]

    y_labels = [f"Ctx: {k}" for k in ctx_order] + [f"TopTE: {k}" for k in te_order]
    y_vals = ctx_vals + te_vals
    y_colors = [OKABE_SKY] * len(ctx_order) + [OKABE_AMBER] * len(te_order)
    y_pos = list(range(len(y_labels)))

    ax_d.barh(y_pos, y_vals, color=y_colors, edgecolor="black", linewidth=0.5)
    ax_d.set_yticks(y_pos)
    ax_d.set_yticklabels(y_labels, fontsize=8)
    ax_d.invert_yaxis()
    ax_d.set_xlabel("Consensus cluster count")
    ax_d.set_title("D. Genomic Context & Dominant TE Class")
    for y, val in zip(y_pos, y_vals):
        ax_d.text(val + max(y_vals, default=1) * 0.02, y, str(val), va="center", fontsize=8)

    fig_png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_png_path, dpi=300)
    fig.savefig(fig_pdf_path)
    plt.close(fig)


def summarize_wt_protrac(
    samplesheet_path: Path,
    protrac_dir: Path,
    mapping_stats_dir: Path,
    gene_gtf_path: Path,
    repeatmasker_out_path: Path,
    out_data_dir: Path,
    out_fig_dir: Path,
) -> dict[str, object]:
    """Run full WT cluster synthesis, annotation, dual-GTF export, and QC reporting."""
    with samplesheet_path.open("r", encoding="utf-8", newline="") as fh:
        wt_meta_rows = list(csv.DictReader(fh))
    if not wt_meta_rows:
        raise ValueError(f"Empty WT samplesheet: {samplesheet_path}")

    pool_names: list[str] = []
    for row in wt_meta_rows:
        for p in (row.get("pools") or "").split(";"):
            p_clean = p.strip()
            if p_clean and p_clean not in pool_names:
                pool_names.append(p_clean)

    # Ensure deterministic ordering: individual WT_rep1..12 then WT_all_pooled, WT_E_pooled, WT_M_pooled.
    preferred_pools = [p for p in ("WT_all_pooled", "WT_E_pooled", "WT_M_pooled") if p in pool_names]
    extra_pools = [p for p in pool_names if p not in preferred_pools]
    ordered_pool_names = preferred_pools + extra_pools

    sample_entries: list[tuple[str, str, str, str]] = []
    for row in wt_meta_rows:
        s = row["sample"].strip()
        ctype = row["cell_type"].strip()
        batch = row.get("batch", "").strip()
        sample_entries.append((s, f"individual_{ctype}", ctype, batch))
    for p in ordered_pool_names:
        if p == "WT_E_pooled":
            sample_entries.append((p, "pooled_E", "E", "pooled"))
        elif p == "WT_M_pooled":
            sample_entries.append((p, "pooled_M", "M", "pooled"))
        else:
            sample_entries.append((p, "pooled_all", "E+M", "pooled"))

    sample_clusters: dict[str, list[ProtracCluster]] = {}
    sample_summary_rows: list[dict[str, object]] = []
    all_cluster_rows: list[dict[str, object]] = []

    for sample, group, ctype, batch in sample_entries:
        rt_path = protrac_dir / f"{sample}.results.table"
        ms_path = mapping_stats_dir / f"{sample}.mapping_stats.tsv"
        if not ms_path.is_file():
            raise FileNotFoundError(f"Mapping stats TSV not found: {ms_path}")

        with ms_path.open("r", encoding="utf-8", newline="") as fh:
            ms_row = next(csv.DictReader(fh, delimiter="\t"))

        clusters, footer = parse_results_table(rt_path, sample)
        sample_clusters[sample] = clusters

        input_reads = int(ms_row["input_reads"])
        mapped_reads = int(ms_row["mapped_reads"])
        mapped_24_31 = int(ms_row["mapped_24_31_reads"])

        pct_mapped_in_cl = 100.0 * footer.clustered_reads / max(1, mapped_reads)
        pct_24_31_in_cl = 100.0 * footer.clustered_reads / max(1, mapped_24_31)
        total_masked = sum(c.masked_bp for c in clusters)
        pct_masked = 100.0 * total_masked / max(1, footer.total_cluster_bp)

        n_mono_p = sum(1 for c in clusters if c.directionality == "mono:plus")
        n_mono_m = sum(1 for c in clusters if c.directionality == "mono:minus")
        n_bi = sum(1 for c in clusters if c.directionality.startswith("bi"))

        med_size = int(round(statistics.median(c.size_bp for c in clusters))) if clusters else 0
        med_1u = round(statistics.median(c.pct_1u for c in clusters), 2) if clusters else 0.0
        med_10a = round(statistics.median(c.pct_10a for c in clusters), 2) if clusters else 0.0
        med_24_31 = round(statistics.median(c.pct_pirna_size for c in clusters), 2) if clusters else 0.0

        sample_summary_rows.append(
            {
                "sample": sample,
                "sample_group": group,
                "cell_type": ctype,
                "batch": batch,
                "input_reads": input_reads,
                "mapped_reads": mapped_reads,
                "mapped_24_31_reads": mapped_24_31,
                "n_clusters": footer.n_clusters,
                "total_cluster_bp": footer.total_cluster_bp,
                "pct_genome": round(footer.pct_genome, 3),
                "clustered_reads": footer.clustered_reads,
                "pct_mapped_reads_in_clusters": round(pct_mapped_in_cl, 2),
                "pct_24_31_reads_in_clusters": round(pct_24_31_in_cl, 2),
                "n_mono_plus": n_mono_p,
                "n_mono_minus": n_mono_m,
                "n_bi": n_bi,
                "median_size_bp": med_size,
                "median_1U_pct": med_1u,
                "median_10A_pct": med_10a,
                "median_24_31_pct": med_24_31,
                "total_masked_bp": total_masked,
                "pct_masked": round(pct_masked, 2),
            }
        )

        for c in clusters:
            all_cluster_rows.append(
                {
                    "sample": sample,
                    "sample_group": group,
                    "cell_type": ctype,
                    "cluster_num": c.cluster_num,
                    "chrom": c.chrom,
                    "start": c.start,
                    "end": c.end,
                    "size_bp": c.size_bp,
                    "hits_abs": c.hits_abs,
                    "hits_norm": round(c.hits_norm, 2),
                    "density_per_kb": round(c.density_per_kb, 2),
                    "pct_1U": c.pct_1u,
                    "pct_10A": c.pct_10a,
                    "pct_24_31nt": c.pct_pirna_size,
                    "pct_main_strand": c.pct_main_strand,
                    "directionality": c.directionality,
                    "split_start": c.split_start if c.split_start is not None else "",
                    "split_end": c.split_end if c.split_end is not None else "",
                    "masked_bp": c.masked_bp,
                    "overlaps_masc_locus": _overlaps_masc(c.chrom, c.start, c.end),
                }
            )

    if "WT_all_pooled" not in sample_clusters:
        raise KeyError("Expected 'WT_all_pooled' run in proTRAC outputs for WT consensus.")

    wt_all_clusters = sorted(
        sample_clusters["WT_all_pooled"], key=lambda c: (c.chrom, c.start, c.end)
    )
    wt_e_pooled = sample_clusters.get("WT_E_pooled", [])
    wt_m_pooled = sample_clusters.get("WT_M_pooled", [])
    indiv_samples = [(r["sample"].strip(), r["cell_type"].strip()) for r in wt_meta_rows]

    target_chroms = {c.chrom for c in wt_all_clusters}
    # Check reproducible individual-WT loci not overlapping any WT_all_pooled cluster.
    pooled_by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for c in wt_all_clusters:
        pooled_by_chrom[c.chrom].append((c.start, c.end))

    non_pooled_by_chrom: dict[str, list[ProtracCluster]] = defaultdict(list)
    for s_name, _ in indiv_samples:
        for c in sample_clusters[s_name]:
            overlaps_pooled = any(
                interval_overlap_bp(c.start, c.end, ps, pe) > 0
                for ps, pe in pooled_by_chrom.get(c.chrom, [])
            )
            if not overlaps_pooled:
                non_pooled_by_chrom[c.chrom].append(c)
                target_chroms.add(c.chrom)

    # Merge non-pooled intervals across individual WTs and keep candidates seen in >=3 samples.
    rep_only_candidates: list[tuple[str, int, int, list[ProtracCluster]]] = []
    for chrom in sorted(non_pooled_by_chrom):
        ivs = [(c.start, c.end) for c in non_pooled_by_chrom[chrom]]
        for ms, me in merge_intervals(ivs):
            members = [
                c
                for c in non_pooled_by_chrom[chrom]
                if interval_overlap_bp(c.start, c.end, ms, me) > 0
            ]
            uniq_supporters = {c.sample for c in members}
            if len(uniq_supporters) >= 3:
                rep_only_candidates.append((chrom, ms, me, members))

    exon_index, gene_index = _index_gene_models(gene_gtf_path)
    rm_index = _index_repeatmasker_for_chroms(repeatmasker_out_path, target_chroms)

    def _support_metrics(
        chrom: str, start: int, end: int
    ) -> tuple[int, int, int, int, bool, bool, str]:
        sup_any: list[str] = []
        sup_ov20: list[str] = []
        sup_e = 0
        sup_m = 0
        c_len = max(1, end - start + 1)

        for s_name, ctype in indiv_samples:
            hits = [
                interval_overlap_bp(start, end, c.start, c.end)
                for c in sample_clusters[s_name]
                if c.chrom == chrom and interval_overlap_bp(start, end, c.start, c.end) > 0
            ]
            if hits:
                sup_any.append(s_name)
                if ctype == "E":
                    sup_e += 1
                else:
                    sup_m += 1
                best_ov = max(
                    interval_overlap_bp(start, end, c.start, c.end) / min(c_len, c.size_bp)
                    for c in sample_clusters[s_name]
                    if c.chrom == chrom and interval_overlap_bp(start, end, c.start, c.end) > 0
                )
                if best_ov >= 0.20:
                    sup_ov20.append(s_name)

        in_e_pool = any(
            c.chrom == chrom and interval_overlap_bp(start, end, c.start, c.end) > 0
            for c in wt_e_pooled
        )
        in_m_pool = any(
            c.chrom == chrom and interval_overlap_bp(start, end, c.start, c.end) > 0
            for c in wt_m_pooled
        )
        return (
            len(sup_any),
            len(sup_ov20),
            sup_e,
            sup_m,
            in_e_pool,
            in_m_pool,
            ";".join(sup_any) if sup_any else "none",
        )

    consensus_rows: list[dict[str, object]] = []
    for idx, c in enumerate(wt_all_clusters, start=1):
        cid = f"piC_WT_{idx:04d}"
        n_sup, n_sup20, n_e, n_m, in_ep, in_mp, sup_str = _support_metrics(c.chrom, c.start, c.end)
        gen_ctx, overlap_genes, exon_ov_bp, exon_ov_frac = classify_genomic_context(
            c.chrom, c.start, c.end, c.directionality, exon_index, gene_index
        )
        te_bp, te_frac, top_te_cls, top_te_fam, te_break = annotate_te_composition(
            rm_index, c.chrom, c.start, c.end
        )
        consensus_rows.append(
            {
                "cluster_id": cid,
                "origin": "WT_all_pooled",
                "chrom": c.chrom,
                "start": c.start,
                "end": c.end,
                "length_bp": c.size_bp,
                "strand": _protrac_strand_symbol(c.directionality),
                "directionality": c.directionality,
                "split_start": c.split_start if c.split_start is not None else "",
                "split_end": c.split_end if c.split_end is not None else "",
                "hits_norm_pooled": round(c.hits_norm, 2),
                "density_per_kb": round(c.density_per_kb, 2),
                "pct_1U": c.pct_1u,
                "pct_10A": c.pct_10a,
                "pct_24_31nt": c.pct_pirna_size,
                "pct_main_strand": c.pct_main_strand,
                "n_wt_support": n_sup,
                "n_wt_support_ov20": n_sup20,
                "n_wt_E_support": n_e,
                "n_wt_M_support": n_m,
                "in_wt_E_pooled": in_ep,
                "in_wt_M_pooled": in_mp,
                "supporting_samples": sup_str,
                "genomic_context": gen_ctx,
                "overlap_gene_ids": overlap_genes,
                "exon_overlap_bp": exon_ov_bp,
                "exon_overlap_frac": round(exon_ov_frac, 4),
                "overlaps_masc_locus": _overlaps_masc(c.chrom, c.start, c.end),
                "te_masked_bp": te_bp,
                "te_masked_frac": round(te_frac, 4),
                "top_te_class": top_te_cls,
                "top_te_family": top_te_fam,
                "te_class_breakdown": te_break,
            }
        )

    for idx, (chrom, rs, re_pos, members) in enumerate(rep_only_candidates, start=1):
        cid = f"piC_WT_repCand_{idx:04d}"
        n_sup, n_sup20, n_e, n_m, in_ep, in_mp, sup_str = _support_metrics(chrom, rs, re_pos)
        rep_dirs = Counter(m.directionality for m in members)
        dom_dir = rep_dirs.most_common(1)[0][0]
        gen_ctx, overlap_genes, exon_ov_bp, exon_ov_frac = classify_genomic_context(
            chrom, rs, re_pos, dom_dir, exon_index, gene_index
        )
        te_bp, te_frac, top_te_cls, top_te_fam, te_break = annotate_te_composition(
            rm_index, chrom, rs, re_pos
        )
        consensus_rows.append(
            {
                "cluster_id": cid,
                "origin": "wt_rep_only_candidate",
                "chrom": chrom,
                "start": rs,
                "end": re_pos,
                "length_bp": re_pos - rs + 1,
                "strand": _protrac_strand_symbol(dom_dir),
                "directionality": dom_dir,
                "split_start": "",
                "split_end": "",
                "hits_norm_pooled": round(statistics.mean(m.hits_norm for m in members), 2),
                "density_per_kb": round(statistics.mean(m.density_per_kb for m in members), 2),
                "pct_1U": round(statistics.mean(m.pct_1u for m in members), 2),
                "pct_10A": round(statistics.mean(m.pct_10a for m in members), 2),
                "pct_24_31nt": round(statistics.mean(m.pct_pirna_size for m in members), 2),
                "pct_main_strand": round(statistics.mean(m.pct_main_strand for m in members), 2),
                "n_wt_support": n_sup,
                "n_wt_support_ov20": n_sup20,
                "n_wt_E_support": n_e,
                "n_wt_M_support": n_m,
                "in_wt_E_pooled": in_ep,
                "in_wt_M_pooled": in_mp,
                "supporting_samples": sup_str,
                "genomic_context": gen_ctx,
                "overlap_gene_ids": overlap_genes,
                "exon_overlap_bp": exon_ov_bp,
                "exon_overlap_frac": round(exon_ov_frac, 4),
                "overlaps_masc_locus": _overlaps_masc(chrom, rs, re_pos),
                "te_masked_bp": te_bp,
                "te_masked_frac": round(te_frac, 4),
                "top_te_class": top_te_cls,
                "top_te_family": top_te_fam,
                "te_class_breakdown": te_break,
            }
        )

    # Compare WT_E_pooled vs WT_M_pooled directly
    bp_e, bp_m, bp_inter, jaccard = _compute_bp_overlap_pair(wt_e_pooled, wt_m_pooled)
    shared_e = sum(
        1
        for ce in wt_e_pooled
        if any(cm.chrom == ce.chrom and interval_overlap_bp(ce.start, ce.end, cm.start, cm.end) > 0 for cm in wt_m_pooled)
    )
    shared_m = sum(
        1
        for cm in wt_m_pooled
        if any(ce.chrom == cm.chrom and interval_overlap_bp(cm.start, cm.end, ce.start, ce.end) > 0 for ce in wt_e_pooled)
    )
    masc_in_e = any(_overlaps_masc(c.chrom, c.start, c.end) for c in wt_e_pooled)
    masc_in_m = any(_overlaps_masc(c.chrom, c.start, c.end) for c in wt_m_pooled)
    masc_in_all = any(_overlaps_masc(c.chrom, c.start, c.end) for c in wt_all_clusters)

    e_vs_m_summary: dict[str, object] = {
        "n_clusters_E": len(wt_e_pooled),
        "n_clusters_M": len(wt_m_pooled),
        "n_shared_E_in_M": shared_e,
        "n_shared_M_in_E": shared_m,
        "n_E_only": len(wt_e_pooled) - shared_e,
        "n_M_only": len(wt_m_pooled) - shared_m,
        "total_bp_E": bp_e,
        "total_bp_M": bp_m,
        "intersection_bp": bp_inter,
        "bp_jaccard": round(jaccard, 4),
        "bp_overlap_frac_of_E": round(bp_inter / max(1, bp_e), 4),
        "bp_overlap_frac_of_M": round(bp_inter / max(1, bp_m), 4),
        "masc_locus_in_WT_E_pooled": masc_in_e,
        "masc_locus_in_WT_M_pooled": masc_in_m,
        "masc_locus_in_WT_all_pooled": masc_in_all,
    }

    # Write TSV tables
    out_data_dir.mkdir(parents=True, exist_ok=True)
    out_fig_dir.mkdir(parents=True, exist_ok=True)

    def _write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
        with path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

    _write_tsv(
        out_data_dir / "wt_sample_summary.tsv",
        sample_summary_rows,
        list(sample_summary_rows[0].keys()),
    )
    all_fields = [
        "sample",
        "sample_group",
        "cell_type",
        "cluster_num",
        "chrom",
        "start",
        "end",
        "size_bp",
        "hits_abs",
        "hits_norm",
        "density_per_kb",
        "pct_1U",
        "pct_10A",
        "pct_24_31nt",
        "pct_main_strand",
        "directionality",
        "split_start",
        "split_end",
        "masked_bp",
        "overlaps_masc_locus",
    ]
    _write_tsv(out_data_dir / "wt_all_individual_clusters.tsv", all_cluster_rows, all_fields)

    consensus_fields = [
        "cluster_id",
        "origin",
        "chrom",
        "start",
        "end",
        "length_bp",
        "strand",
        "directionality",
        "split_start",
        "split_end",
        "hits_norm_pooled",
        "density_per_kb",
        "pct_1U",
        "pct_10A",
        "pct_24_31nt",
        "pct_main_strand",
        "n_wt_support",
        "n_wt_support_ov20",
        "n_wt_E_support",
        "n_wt_M_support",
        "in_wt_E_pooled",
        "in_wt_M_pooled",
        "supporting_samples",
        "genomic_context",
        "overlap_gene_ids",
        "exon_overlap_bp",
        "exon_overlap_frac",
        "overlaps_masc_locus",
        "te_masked_bp",
        "te_masked_frac",
        "top_te_class",
        "top_te_family",
        "te_class_breakdown",
    ]
    _write_tsv(out_data_dir / "wt_consensus_clusters.tsv", consensus_rows, consensus_fields)
    _write_tsv(
        out_data_dir / "wt_E_vs_M_comparison.tsv",
        [e_vs_m_summary],
        list(e_vs_m_summary.keys()),
    )

    stranded_gtf_path = out_data_dir / "wt_pirna_clusters.stranded.gtf"
    unstranded_gtf_path = out_data_dir / "wt_pirna_clusters.unstranded.gtf"
    n_stranded_exons, n_unstranded_exons = write_dual_view_gtfs(
        consensus_rows, stranded_gtf_path, unstranded_gtf_path
    )

    fig_png = out_fig_dir / "wt_pirna_cluster_qc.png"
    fig_pdf = out_fig_dir / "wt_pirna_cluster_qc.pdf"
    _plot_wt_qc(sample_summary_rows, consensus_rows, e_vs_m_summary, fig_png, fig_pdf)

    # Write concise Markdown QC report
    wt_pooled_rows = [r for r in consensus_rows if r["origin"] == "WT_all_pooled"]
    rep_cand_rows = [r for r in consensus_rows if r["origin"] == "wt_rep_only_candidate"]
    indiv_rows = [r for r in sample_summary_rows if str(r["sample_group"]).startswith("individual_")]
    all_pool_row = next(r for r in sample_summary_rows if r["sample"] == "WT_all_pooled")

    ctx_counts = Counter(str(r["genomic_context"]) for r in wt_pooled_rows)
    exonic_sense_outliers = [
        r
        for r in wt_pooled_rows
        if str(r["genomic_context"]) == "exonic_sense"
        and float(r["pct_1U"]) < 50.0
        and float(r["exon_overlap_frac"]) > 0.2
    ]

    report_path = out_data_dir / "wt_cluster_qc_report.md"
    report_lines = [
        "# WT piRNA Cluster Pilot QC Report (12 WT Replicates + 3 Pools)",
        "",
        "## 1. Per-Sample & Pooled Overview",
        f"- **WT_all_pooled**: {all_pool_row['n_clusters']} clusters, "
        f"{int(all_pool_row['total_cluster_bp']):,} bp ({all_pool_row['pct_genome']}% genome), "
        f"{all_pool_row['pct_24_31_reads_in_clusters']}% of mapped 24–31 nt reads inside clusters, "
        f"median length {int(all_pool_row['median_size_bp']):,} bp, median 1U={all_pool_row['median_1U_pct']}%, "
        f"median 10A={all_pool_row['median_10A_pct']}%.",
        f"- **Individual WTs (n={len(indiv_rows)})**: cluster counts range from "
        f"{min(int(r['n_clusters']) for r in indiv_rows)} to {max(int(r['n_clusters']) for r in indiv_rows)} "
        f"(median {int(round(statistics.median(int(r['n_clusters']) for r in indiv_rows)))}), "
        f"explaining {min(float(r['pct_24_31_reads_in_clusters']) for r in indiv_rows):.1f}%–"
        f"{max(float(r['pct_24_31_reads_in_clusters']) for r in indiv_rows):.1f}% of mapped 24–31 nt reads.",
        f"- **Replicate-only candidates (>=3/12 WTs outside WT_all_pooled)**: {len(rep_cand_rows)}.",
        "",
        "## 2. BmE (E, n=5) vs BmE-Masc (M, n=7) Concordance",
        f"- `WT_E_pooled`: {e_vs_m_summary['n_clusters_E']} clusters ({int(e_vs_m_summary['total_bp_E']):,} bp); "
        f"{e_vs_m_summary['n_shared_E_in_M']} overlap `WT_M_pooled` "
        f"({100.0 * float(e_vs_m_summary['bp_overlap_frac_of_E']):.1f}% of E bp).",
        f"- `WT_M_pooled`: {e_vs_m_summary['n_clusters_M']} clusters ({int(e_vs_m_summary['total_bp_M']):,} bp); "
        f"{e_vs_m_summary['n_shared_M_in_E']} overlap `WT_E_pooled` "
        f"({100.0 * float(e_vs_m_summary['bp_overlap_frac_of_M']):.1f}% of M bp).",
        f"- Base-pair Jaccard similarity (`WT_E_pooled` vs `WT_M_pooled`): **{e_vs_m_summary['bp_jaccard']}**.",
        f"- **Endogenous *Masc* locus (`{MASC_LOCUS[0]}:{MASC_LOCUS[1]}-{MASC_LOCUS[2]}`)**: "
        f"in WT_E_pooled={masc_in_e}, in WT_M_pooled={masc_in_m}, in WT_all_pooled={masc_in_all}.",
        "",
        "## 3. Consensus Cluster Structure & Context (`WT_all_pooled`)",
        f"- Support >= 2 individual WTs: {sum(1 for r in wt_pooled_rows if int(r['n_wt_support']) >= 2)}/{len(wt_pooled_rows)}; "
        f"support >= 6 WTs: {sum(1 for r in wt_pooled_rows if int(r['n_wt_support']) >= 6)}/{len(wt_pooled_rows)}.",
        f"- Genomic context breakdown: "
        + ", ".join(f"{k}={v}" for k, v in sorted(ctx_counts.items()))
        + ".",
        f"- Potential low-1U exonic-sense outliers (`exon_frac > 0.2` and `1U < 50%`): {len(exonic_sense_outliers)}.",
        "",
        "## 4. Exported Dual-View References",
        f"- Stranded GTF (`smRNA-seq -s 1`): `{stranded_gtf_path}` ({n_stranded_exons} features).",
        f"- Unstranded GTF (`RNA-seq -s 0`): `{unstranded_gtf_path}` ({n_unstranded_exons} non-overlapping features).",
        "",
        "## 5. Sample Summary Table",
        "| Sample | Group | Cell | Mapped Reads | Mapped 24-31nt | Clusters | Cluster bp | % 24-31nt in Cl | Med Len | Med 1U% | Med 10A% |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in sample_summary_rows:
        report_lines.append(
            f"| {r['sample']} | {r['sample_group']} | {r['cell_type']} | "
            f"{int(r['mapped_reads']):,} | {int(r['mapped_24_31_reads']):,} | "
            f"{r['n_clusters']} | {int(r['total_cluster_bp']):,} | "
            f"{r['pct_24_31_reads_in_clusters']}% | {int(r['median_size_bp']):,} | "
            f"{r['median_1U_pct']}% | {r['median_10A_pct']}% |"
        )
    report_path.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    LOGGER.info(
        "WT QC complete: %d WT_all_pooled clusters, %d rep-only candidates, E/M Jaccard=%.4f -> %s",
        len(wt_pooled_rows),
        len(rep_cand_rows),
        jaccard,
        out_data_dir,
    )
    return {
        "n_wt_pooled": len(wt_pooled_rows),
        "n_rep_only_candidates": len(rep_cand_rows),
        "e_vs_m": e_vs_m_summary,
    }


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Aggregate WT proTRAC results, annotate clusters, export dual GTFs, and plot QC."
    )
    parser.add_argument("--samplesheet", type=Path, required=True, help="WT samplesheet CSV.")
    parser.add_argument(
        "--protrac-dir",
        type=Path,
        required=True,
        help="Directory holding {sample}.results.table files.",
    )
    parser.add_argument(
        "--mapping-stats-dir",
        type=Path,
        required=True,
        help="Directory holding {sample}.mapping_stats.tsv files.",
    )
    parser.add_argument("--gene-gtf", type=Path, required=True, help="SilkBase gene models GTF.")
    parser.add_argument(
        "--repeatmasker-out",
        type=Path,
        required=True,
        help="Classified RepeatMasker .out file.",
    )
    parser.add_argument("--out-data-dir", type=Path, required=True, help="Output TSV/GTF/MD directory.")
    parser.add_argument("--out-fig-dir", type=Path, required=True, help="Output figures directory.")
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    summarize_wt_protrac(
        samplesheet_path=args.samplesheet,
        protrac_dir=args.protrac_dir,
        mapping_stats_dir=args.mapping_stats_dir,
        gene_gtf_path=args.gene_gtf,
        repeatmasker_out_path=args.repeatmasker_out,
        out_data_dir=args.out_data_dir,
        out_fig_dir=args.out_fig_dir,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
