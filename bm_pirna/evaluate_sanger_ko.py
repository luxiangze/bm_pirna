"""Evaluate CRISPR single-gene knockout efficiency from Sanger .ab1 chromatograms.

Aligns all unique .ab1 files against SilkBase Bombyx mori reference genome windows
around each gRNA target from piRNA_sample_info.xlsx, detects homozygous/major indels
from pairwise alignment, estimates mixed-pool editing efficiency via TIDE-like NNLS
chromatogram deconvolution downstream of the Cas9 cut site, and exports structured
evaluation tables to data/processed/.

Assumptions:
- Reference genome: data/external/bm_silkbase/Bomo_genome_assembly.fa (SilkBase)
- Gene coordinates: data/external/bm_silkbase/Bomo_gene.bed (5-column BED: chrom, start, end, strand, KWMTBOMO_ID)
- Sample metadata: data/raw/piRNA_sample_info.xlsx (sheet 'RNA-seq' contains 'gRNA')
- Chromatograms: data/raw/Single-gene_knockout_sequencing_chromatogram_file/*.ab1
- Cas9 cut site is assumed to be 3 bp upstream of the 3' PAM (NGG) end of the 20 bp protospacer.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re
import statistics
from typing import Any

from Bio import Align, SeqIO
from Bio.Seq import Seq
from loguru import logger
import numpy as np
import openpyxl
import pandas as pd
from scipy.optimize import nnls

from bm_pirna.config import EXTERNAL_DATA_DIR, PROCESSED_DATA_DIR, RAW_DATA_DIR

DEFAULT_EXCEL = RAW_DATA_DIR / "piRNA_sample_info.xlsx"
DEFAULT_AB1_DIR = RAW_DATA_DIR / "batch2_gene_ko" / "Single-gene_knockout_sequencing_chromatogram_file"
DEFAULT_GENOME_FA = EXTERNAL_DATA_DIR / "bm_silkbase" / "Bomo_genome_assembly.fa"
DEFAULT_GENE_BED = EXTERNAL_DATA_DIR / "bm_silkbase" / "Bomo_gene.bed"
DEFAULT_OUT_DIR = PROCESSED_DATA_DIR / "single_gene_ko_sanger_20261124"

WINDOW_FLANK = 1500
BASE_TO_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}

# Known manual filename typos observed in raw Sanger submissions -> normalized hint
FILENAME_ALIASES = {
    "AG03": "AGO3",
    "ANNI": "ARMI",
    "CAS2": "BMASH2",  # Sequencing vendor mistyped ASH2 as CAS2
    "ASH2": "BMASH2",
    "QCN": "QIN",
    "PARI": "PAR1",
    "VNTS9": "INTS9",
    "2C3H18": "ZC3H18",
    "2YXIN": "ZYXIN",
    "SP86": "SP8B",
    "GAPT1": "GPAT1",
    "GISF1": "GTSF1",
    "RASA": "VASA",
    "SINI": "SIWI",
    "PAPT": "PAPI",
}

# Verified gRNA corrections for typos in immutable data/raw/piRNA_sample_info.xlsx
GRNA_OVERRIDES: dict[str, list[str]] = {
    "F397-32": ["TTGGCAGGTTAAAACTGCTG"],  # 1A-1 / Acin1 (KWMTBOMO01842)
    "F397-18": ["TTGAAATGAAGCCACCTTGG"],  # 2C-1 / UBE2T (KWMTBOMO12291)
}


@dataclass
class SampleRecord:
    """One sample row parsed from piRNA_sample_info.xlsx."""

    excel_row: int
    seq_id: str
    silkbase_id: str
    sample_id_raw: str
    sample_id: str
    gene_name: str
    plot_id: str
    cell_type: str
    batch: str
    grnas: list[str]


@dataclass
class GrnaLocus:
    """Genomic location and WT flanking window for one gRNA."""

    sample: SampleRecord
    grna_index: int
    grna_seq: str
    chrom: str
    start: int  # 0-based start of protospacer on + strand
    end: int  # 0-based exclusive end
    strand: str  # '+' or '-'
    pam: str
    in_target_gene: bool
    genome_hits: int
    window_start: int  # 0-based genomic start of extracted WT window
    window_seq: str  # + strand genomic sequence
    cut_in_window: int  # 0-based index of the base immediately upstream of Cas9 cut (on + strand)


def normalize_token(text: Any) -> str:
    """Normalize sample/gene strings for fuzzy matching."""
    if text is None:
        return ""
    s = re.sub(r"[^A-Z0-9]", "", str(text).upper())
    for typo, fixed in FILENAME_ALIASES.items():
        if s == typo:
            s = fixed
    return s


def expand_filename_aliases(fname: str) -> str:
    """Return normalized filename with known vendor typo tokens replaced."""
    norm = re.sub(r"[^A-Z0-9]", "", fname.upper())
    for typo, fixed in FILENAME_ALIASES.items():
        if typo in norm:
            norm = norm.replace(typo, fixed)
    return norm


def fix_excel_sample_id(raw_val: Any) -> str:
    """Recover 96-well plate IDs like '1E-6' corrupted by Excel into scientific notation."""
    if raw_val is None:
        return ""
    if isinstance(raw_val, float):
        sci = f"{raw_val:.0e}"
        match = re.match(r"^(\d+)e-0*(\d+)$", sci)
        if match:
            return f"{match.group(1)}E-{match.group(2)}"
        return str(raw_val)
    return str(raw_val).strip()


def parse_grna_cell(raw_val: Any) -> list[str]:
    """Parse one Excel gRNA cell supporting semicolon-separated lists and JSON-like strings."""
    if raw_val is None:
        return []
    text = str(raw_val).strip()
    if not text:
        return []
    if text.startswith("{"):
        # Handle non-standard uppercase NULL in Excel hyperlink JSON strings
        match = re.search(r'"TEXT"\s*:\s*"([^"]+)"', text, flags=re.IGNORECASE)
        if match:
            text = match.group(1)
        else:
            try:
                text = str(json.loads(text).get("TEXT", ""))
            except json.JSONDecodeError:
                pass
    grnas = []
    for part in re.split(r"[;,/\s]+", text):
        cleaned = re.sub(r"[^ACGT]", "", part.upper())
        if 15 <= len(cleaned) <= 30:
            grnas.append(cleaned)
    return grnas


def load_sample_info(excel_path: Path) -> list[SampleRecord]:
    """Load sample metadata and gRNA sequences from piRNA_sample_info.xlsx (RNA-seq sheet)."""
    if not excel_path.exists():
        raise FileNotFoundError(f"Sample info Excel not found: {excel_path}")

    wb = openpyxl.load_workbook(excel_path, data_only=True)
    ws = wb["RNA-seq"]
    headers = [c for c in next(ws.iter_rows(min_row=1, max_row=1, values_only=True))[:10]]
    records: list[SampleRecord] = []

    for row_idx, row in enumerate(ws.iter_rows(min_row=2, values_only=True), start=2):
        vals = row[:10]
        if all(v is None for v in vals):
            continue
        row_dict = dict(zip(headers, vals))
        sid_raw = "" if row_dict.get("sample_id") is None else str(row_dict.get("sample_id"))
        seq_id = "" if row_dict.get("seq_id") is None else str(row_dict["seq_id"]).strip()
        grnas = GRNA_OVERRIDES.get(seq_id, parse_grna_cell(row_dict.get("gRNA")))
        records.append(
            SampleRecord(
                excel_row=row_idx,
                seq_id=seq_id,
                silkbase_id=""
                if row_dict.get("silkbase_id") is None
                else str(row_dict["silkbase_id"]).strip(),
                sample_id_raw=sid_raw,
                sample_id=fix_excel_sample_id(row_dict.get("sample_id")),
                gene_name=""
                if row_dict.get("gene_name") is None
                else str(row_dict["gene_name"]).strip(),
                plot_id="" if row_dict.get("plot_id") is None else str(row_dict["plot_id"]).strip(),
                cell_type=""
                if row_dict.get("cell type") is None
                else str(row_dict["cell type"]).strip(),
                batch="" if row_dict.get("Batch") is None else str(row_dict["Batch"]).strip(),
                grnas=grnas,
            )
        )

    n_with_grna = sum(1 for r in records if r.grnas)
    logger.info(
        f"Loaded {len(records)} rows from {excel_path.name}; "
        f"{n_with_grna} rows have >=1 valid gRNA ({sum(len(r.grnas) for r in records)} total gRNAs)."
    )
    return records


def load_gene_bed(bed_path: Path) -> dict[str, tuple[str, int, int, str]]:
    """Load SilkBase gene coordinates keyed by KWMTBOMO gene ID."""
    genes: dict[str, tuple[str, int, int, str]] = {}
    with bed_path.open() as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 5:
                genes[parts[4]] = (parts[0], int(parts[1]), int(parts[2]), parts[3])
    logger.info(f"Loaded {len(genes)} gene intervals from {bed_path.name}.")
    return genes


def locate_grnas_in_genome(
    samples: list[SampleRecord],
    genome_fa: Path,
    gene_bed: dict[str, tuple[str, int, int, str]],
) -> list[GrnaLocus]:
    """Locate all gRNAs in SilkBase genome: fast target-gene lookup first, then whole-genome fallback."""
    unique_grnas = sorted({g for s in samples for g in s.grnas})
    rc_map = {g: str(Seq(g).reverse_complement()) for g in unique_grnas}

    # Load all chromosome sequences once (~447 MB) so targeted gene lookups are instantaneous
    logger.info(f"Loading reference genome {genome_fa.name}...")
    chrom_seqs: dict[str, str] = {}
    for rec in SeqIO.parse(str(genome_fa), "fasta"):
        chrom_seqs[rec.id] = str(rec.seq).upper()

    fuzzy_aligner = Align.PairwiseAligner()
    fuzzy_aligner.mode = "local"
    fuzzy_aligner.match_score = 2.0
    fuzzy_aligner.mismatch_score = -2.0
    fuzzy_aligner.open_gap_score = -8.0
    fuzzy_aligner.extend_gap_score = -2.0

    def extract_hit(
        chrom: str, h_start: int, h_end: int, strand: str
    ) -> tuple[str, int, int, str, str, int, str]:
        cseq = chrom_seqs[chrom]
        if strand == "+":
            pam = cseq[h_end : h_end + 3]
        else:
            pam_raw = cseq[max(0, h_start - 3) : h_start]
            pam = str(Seq(pam_raw).reverse_complement()) if len(pam_raw) == 3 else ""
        w_start = max(0, h_start - WINDOW_FLANK)
        w_end = min(len(cseq), h_end + WINDOW_FLANK)
        return (chrom, h_start, h_end, strand, pam, w_start, cseq[w_start:w_end])

    def search_region_exact(
        chrom: str, reg_s: int, reg_e: int, g: str
    ) -> list[tuple[str, int, int, str, str, int, str]]:
        region = chrom_seqs[chrom][reg_s:reg_e]
        glen = len(g)
        found = []
        pos = region.find(g, 0)
        while pos != -1:
            found.append(extract_hit(chrom, reg_s + pos, reg_s + pos + glen, "+"))
            pos = region.find(g, pos + 1)
        grc = rc_map[g]
        if grc != g:
            pos = region.find(grc, 0)
            while pos != -1:
                found.append(extract_hit(chrom, reg_s + pos, reg_s + pos + glen, "-"))
                pos = region.find(grc, pos + 1)
        return found

    loci: list[GrnaLocus] = []
    unlocated = 0
    fuzzy_located = 0
    wg_cache: dict[str, list[tuple[str, int, int, str, str, int, str]]] = {}

    for sample in samples:
        target_interval = gene_bed.get(sample.silkbase_id)
        for g_idx, g in enumerate(sample.grnas, start=1):
            cand: list[tuple[str, int, int, str, str, int, str]] = []
            in_gene_flag = False

            # 1) Fast exact search inside target gene +-5kb
            if target_interval and target_interval[0] in chrom_seqs:
                chrom, g_start, g_end, _ = target_interval
                cseq_len = len(chrom_seqs[chrom])
                reg_s = max(0, g_start - 5000)
                reg_e = min(cseq_len, g_end + 5000)
                cand = search_region_exact(chrom, reg_s, reg_e, g)
                if cand:
                    in_gene_flag = True

            # 2) Whole-genome exact search if not found in target gene
            if not cand:
                if g not in wg_cache:
                    wg_hits = []
                    for chrom, cseq in chrom_seqs.items():
                        wg_hits.extend(search_region_exact(chrom, 0, len(cseq), g))
                    wg_cache[g] = wg_hits
                cand = wg_cache[g]

            # 3) Fuzzy search (<=3 mismatches) inside target gene +-2kb for BmN4 vs p50T SNPs
            if not cand and target_interval and target_interval[0] in chrom_seqs:
                chrom, g_start, g_end, _ = target_interval
                cseq = chrom_seqs[chrom]
                reg_s = max(0, g_start - 2000)
                reg_e = min(len(cseq), g_end + 2000)
                region = cseq[reg_s:reg_e]
                grc = rc_map[g]
                aln_f = next(iter(fuzzy_aligner.align(region, g)))
                aln_r = next(iter(fuzzy_aligner.align(region, grc)))
                best_aln, best_strand = (
                    (aln_f, "+") if aln_f.score >= aln_r.score else (aln_r, "-")
                )
                if best_aln.score >= len(g) * 2.0 - 12.0:
                    r_blocks, _ = best_aln.aligned
                    h_start = reg_s + int(r_blocks[0][0])
                    h_end = reg_s + int(r_blocks[-1][1])
                    cand = [extract_hit(chrom, h_start, h_end, best_strand)]
                    in_gene_flag = True
                    fuzzy_located += 1

            if not cand:
                unlocated += 1
                logger.warning(
                    f"gRNA not found in genome: {sample.seq_id} ({sample.gene_name}) {g}"
                )
                continue

            def score_hit(h: tuple[str, int, int, str, str, int, str]) -> tuple[int, int]:
                chrom, _, _, _, pam, _, _ = h
                is_ngg = 1 if (len(pam) == 3 and pam.endswith("GG")) else 0
                is_chr = 1 if chrom.startswith("Bomo_Chr") else 0
                return (is_ngg, is_chr)

            best = max(cand, key=score_hit)
            chrom, h_start, h_end, strand, pam, w_start, w_seq = best
            cut_genomic = (h_end - 3) if strand == "+" else (h_start + 3)
            loci.append(
                GrnaLocus(
                    sample=sample,
                    grna_index=g_idx,
                    grna_seq=g,
                    chrom=chrom,
                    start=h_start,
                    end=h_end,
                    strand=strand,
                    pam=pam,
                    in_target_gene=in_gene_flag,
                    genome_hits=len(cand),
                    window_start=w_start,
                    window_seq=w_seq,
                    cut_in_window=cut_genomic - w_start,
                )
            )

    logger.info(
        f"Located {len(loci)} gRNA loci in SilkBase genome "
        f"({sum(1 for x in loci if x.in_target_gene)} inside target gene +-5kb; "
        f"{fuzzy_located} via fuzzy gene lookup; {unlocated} unlocated)."
    )
    return loci


def build_kmer_index(loci: list[GrnaLocus], k: int = 15) -> dict[str, list[int]]:
    """Build a k-mer index over all WT genomic windows (both strands)."""
    index: dict[str, list[int]] = defaultdict(list)
    for idx, loc in enumerate(loci):
        w = loc.window_seq
        w_rc = str(Seq(w).reverse_complement())
        seen_local = set()
        for seq in (w, w_rc):
            for i in range(0, len(seq) - k + 1, 2):
                kmer = seq[i : i + k]
                if "N" not in kmer and kmer not in seen_local:
                    seen_local.add(kmer)
                    index[kmer].append(idx)
    return index


def make_aligner() -> Align.PairwiseAligner:
    """Configure a semi-global/local pairwise aligner suited for Sanger reads with indels."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -3.0
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -1.0
    return aligner


def extract_ab1_traces(rec: Any) -> tuple[np.ndarray, np.ndarray]:
    """Extract base peak positions and 4-channel heights ordered as [A, C, G, T]."""
    raw = rec.annotations.get("abif_raw", {})
    ploc = raw.get("PLOC2") or raw.get("PLOC1")
    fwo = raw.get("FWO_1", b"GATC")
    if isinstance(fwo, bytes):
        fwo_str = fwo.decode("ascii", errors="ignore").upper()
    else:
        fwo_str = str(fwo).upper()
    if len(fwo_str) != 4 or set(fwo_str) != {"A", "C", "G", "T"}:
        fwo_str = "GATC"

    ch_keys = ("DATA9", "DATA10", "DATA11", "DATA12")
    ch_by_base = {base: raw.get(k) for base, k in zip(fwo_str, ch_keys)}
    if not ploc or any(ch_by_base[b] is None for b in ("A", "C", "G", "T")):
        return np.array([], dtype=int), np.zeros((0, 4), dtype=float)

    n = len(ploc)
    heights = np.zeros((n, 4), dtype=float)
    for b_idx, base in enumerate(("A", "C", "G", "T")):
        trace = ch_by_base[base]
        tlen = len(trace)
        for i, pos in enumerate(ploc):
            if 0 <= pos < tlen:
                heights[i, b_idx] = float(trace[pos])
    return np.asarray(ploc, dtype=int), heights


def double_peak_metrics(
    heights: np.ndarray,
    quals: list[int],
    start: int,
    end: int,
    ratio_thresh: float = 0.25,
) -> tuple[float | None, float | None, float | None, int]:
    """Compute double-peak fraction, mean secondary/primary ratio, mean Phred Q, and valid bases."""
    s = max(0, start)
    e = min(len(heights), end)
    if e <= s:
        return None, None, None, 0
    dp = 0
    ratios = []
    q_vals = []
    for i in range(s, e):
        vals = np.sort(heights[i])[::-1]
        if vals[0] > 100.0:
            r = float(vals[1] / vals[0])
            ratios.append(r)
            if r >= ratio_thresh:
                dp += 1
            if i < len(quals):
                q_vals.append(quals[i])
    n = len(ratios)
    if n < 10:
        return None, None, None, n
    return (
        dp / n,
        float(np.mean(ratios)),
        float(np.mean(q_vals)) if q_vals else None,
        n,
    )


def estimate_tide_nnls(
    heights: np.ndarray,
    wt_orient: str,
    ab1_cut: int,
    wt_cut: int,
    max_shift: int = 20,
    decomp_start_offset: int = 5,
    decomp_len: int = 80,
) -> tuple[float | None, float | None, str]:
    """Estimate mixed-pool editing efficiency via TIDE-like NNLS over shifted WT templates."""
    r_start = ab1_cut + decomp_start_offset
    r_end = min(len(heights) - 5, r_start + decomp_len)
    eff_len = r_end - r_start
    if eff_len < 25:
        return None, None, ""

    # Normalize each base position to unit total fluorescence
    y_mat = heights[r_start:r_end].copy()
    row_sums = y_mat.sum(axis=1, keepdims=True)
    valid_mask = row_sums[:, 0] > 150.0
    if valid_mask.sum() < 20:
        return None, None, ""
    y_norm = np.zeros_like(y_mat)
    y_norm[valid_mask] = y_mat[valid_mask] / row_sums[valid_mask]
    y_vec = y_norm[valid_mask].ravel()

    shifts = list(range(-max_shift, max_shift + 1))
    design_cols = []
    valid_shifts = []
    wt_len = len(wt_orient)

    for s in shifts:
        # Shift s > 0 means insertion of s bp (WT sequence is shifted right in read coords)
        # Shift s < 0 means deletion of |s| bp (WT sequence is shifted left in read coords)
        w_start = wt_cut + decomp_start_offset - s
        w_end = w_start + eff_len
        if w_start < 0 or w_end > wt_len:
            continue
        sub = wt_orient[w_start:w_end]
        x_mat = np.zeros((eff_len, 4), dtype=float)
        for i, ch in enumerate(sub):
            b_idx = BASE_TO_IDX.get(ch)
            if b_idx is not None:
                x_mat[i, b_idx] = 1.0
        design_cols.append(x_mat[valid_mask].ravel())
        valid_shifts.append(s)

    if 0 not in valid_shifts:
        return None, None, ""

    x_design = np.column_stack(design_cols)
    weights, _ = nnls(x_design, y_vec)
    total_w = float(weights.sum())
    if total_w <= 1e-6:
        return None, None, ""

    pred = x_design @ weights
    ss_res = float(np.sum((y_vec - pred) ** 2))
    ss_tot = float(np.sum((y_vec - np.mean(y_vec)) ** 2))
    r2 = 1.0 - (ss_res / ss_tot) if ss_tot > 1e-9 else 0.0

    props = weights / total_w
    zero_idx = valid_shifts.index(0)
    wt_frac = float(props[zero_idx])
    indel_pct = max(0.0, min(100.0, (1.0 - wt_frac) * 100.0))

    # Summarize top non-zero shifts >= 3%
    top_shifts = [
        (s, float(p * 100.0))
        for s, p in zip(valid_shifts, props)
        if s != 0 and p >= 0.03
    ]
    top_shifts.sort(key=lambda x: x[1], reverse=True)
    shift_str = "; ".join(f"{s:+d}bp({p:.1f}%)" for s, p in top_shifts[:4])
    return indel_pct, r2, shift_str


def find_double_peak_onset(
    heights: np.ndarray,
    ab1_cut: int,
    search_before: int = 20,
    search_after: int = 60,
    ratio_thresh: float = 0.25,
) -> int | None:
    """Find the first position near cut site where >=3 of 5 consecutive bases have double peaks."""
    s = max(0, ab1_cut - search_before)
    e = min(len(heights) - 5, ab1_cut + search_after)
    if e <= s:
        return None
    flags = []
    for i in range(s, e + 5):
        vals = np.sort(heights[i])[::-1]
        flags.append(1 if (vals[0] > 100.0 and vals[1] / vals[0] >= ratio_thresh) else 0)
    for idx in range(0, len(flags) - 4):
        if sum(flags[idx : idx + 5]) >= 3:
            return (s + idx) - ab1_cut
    return None


def analyze_alignment_around_cut(
    aln: Align.Alignment,
    wt_orient: str,
    read_seq: str,
    wt_cut: int,
) -> dict[str, Any]:
    """Project cut site onto read coordinates and extract major-allele indels/SNVs near cut."""
    wt_blocks, rd_blocks = aln.aligned
    if len(wt_blocks) == 0:
        return {"aligned_bp": 0}

    aligned_bp = int(sum(b[1] - b[0] for b in wt_blocks))
    matches = 0
    for (ws, we), (rs, re_) in zip(wt_blocks, rd_blocks):
        for w_ch, r_ch in zip(wt_orient[ws:we], read_seq[rs:re_]):
            if w_ch == r_ch:
                matches += 1
    identity = matches / aligned_bp if aligned_bp > 0 else 0.0

    # Collect aligned anchor offsets upstream of cut site (sequencing 5'->3' before cut).
    # Use the block CLOSEST to wt_cut (length >= 15 bp) to avoid distortion from distant
    # natural BmN4 vs p50T indels located >100 bp upstream of the cut site.
    proximal_up = []
    all_blocks = []
    for (ws, we), (rs, re_) in zip(wt_blocks, rd_blocks):
        blen = int(we - ws)
        off = int(rs - ws)
        all_blocks.append((int(ws), int(we), blen, off))
        if ws < wt_cut - 5 and blen >= 15:
            proximal_up.append((int(we), blen, off))

    if proximal_up:
        # Pick the upstream block whose right edge is closest to (or crosses) wt_cut
        best_off = min(proximal_up, key=lambda x: abs(wt_cut - x[0]))[2]
        ab1_cut = int(wt_cut + best_off)
    else:
        best_off = max(all_blocks, key=lambda x: x[2])[3]
        ab1_cut = int(wt_cut + best_off)

    wt_aln_start = int(wt_blocks[0][0])
    wt_aln_end = int(wt_blocks[-1][1])
    covers_cut = (wt_aln_start <= wt_cut - 10) and (wt_aln_end >= wt_cut + 10)

    # Detect indels between consecutive alignment blocks near the cut site (+-30 bp or spanning cut)
    indels: list[tuple[int, int, int]] = []  # (wt_pos, net_bp, abs_len)
    for idx in range(len(wt_blocks) - 1):
        w_gap_start = int(wt_blocks[idx][1])
        w_gap_end = int(wt_blocks[idx + 1][0])
        r_gap_start = int(rd_blocks[idx][1])
        r_gap_end = int(rd_blocks[idx + 1][0])
        del_len = w_gap_end - w_gap_start
        ins_len = r_gap_end - r_gap_start
        net_bp = ins_len - del_len
        if net_bp == 0:
            continue
        # Check if indel overlaps or is within 30 bp of cut site
        near_cut = (
            (w_gap_start <= wt_cut + 30 and w_gap_end >= wt_cut - 30)
            or (w_gap_start <= wt_cut <= w_gap_end)
        )
        if near_cut:
            indels.append((w_gap_start - wt_cut, net_bp, max(del_len, ins_len)))

    # Count SNVs within +-15 bp of cut site inside aligned blocks
    snvs = []
    for (ws, we), (rs, re_) in zip(wt_blocks, rd_blocks):
        ov_s = max(ws, wt_cut - 15)
        ov_e = min(we, wt_cut + 15)
        for w_pos in range(ov_s, ov_e):
            r_pos = rs + (w_pos - ws)
            if wt_orient[w_pos] != read_seq[r_pos] and read_seq[r_pos] in "ACGT":
                snvs.append(f"{w_pos - wt_cut:+d}:{wt_orient[w_pos]}>{read_seq[r_pos]}")

    return {
        "aligned_bp": aligned_bp,
        "identity": identity,
        "wt_aln_start": wt_aln_start,
        "wt_aln_end": wt_aln_end,
        "covers_cut": covers_cut,
        "ab1_cut": ab1_cut,
        "indels": indels,
        "snvs": snvs,
    }


def name_consistency_score(fname: str, sample: SampleRecord) -> int:
    """Return a heuristic name-match bonus between an .ab1 filename and an Excel sample row."""
    fn_norm = expand_filename_aliases(fname)
    # Also fix leading 'I' -> '1' in plate coordinates (e.g., IB7 -> 1B7, ID9 -> 1D9)
    fn_fixed = re.sub(r"^I([A-H]\d+)", r"1\1", fn_norm)
    fn_fixed = re.sub(r"^NA(\d+)", r"1A\1", fn_fixed)

    tokens = [
        normalize_token(sample.sample_id),
        normalize_token(sample.gene_name),
        normalize_token(sample.plot_id),
    ]
    score = 0
    for tok in tokens:
        if len(tok) >= 2 and (tok in fn_norm or tok in fn_fixed):
            score += 2 if len(tok) >= 4 else 1
    return score


def classify_ko(
    mean_q: float,
    aligned_bp: int,
    identity: float,
    covers_cut: bool,
    indels: list[tuple[int, int, int]],
    snvs: list[str],
    up_dp: float | None,
    dn_dp: float | None,
    up_q: float | None,
    tide_pct: float | None,
    tide_r2: float | None,
) -> tuple[str, str]:
    """Assign a transparent knockout classification label and concise rationale."""
    if aligned_bp < 80 or identity < 0.70:
        return "低质量/未比对上", f"比对过短或一致性低(aligned={aligned_bp}bp, id={identity*100:.1f}%)"
    if mean_q < 20.0 or (up_q is not None and up_q < 18.0):
        return "低质量/需复测", f"测序质量过低(meanQ={mean_q:.1f}, upQ={up_q if up_q else 0:.1f})"

    net_indel = sum(x[1] for x in indels)
    has_major_indel = len(indels) > 0 and net_indel != 0

    if not covers_cut and not has_major_indel:
        return "未覆盖切点/需核查", "测序读长未完整覆盖Cas9切点区域"

    delta_dp = (dn_dp - up_dp) if (up_dp is not None and dn_dp is not None) else None

    if has_major_indel:
        frame = "移码" if abs(net_indel) % 3 != 0 else "非移码"
        indel_desc = ",".join(f"{x[1]:+d}bp@{x[0]:+d}" for x in indels)
        if delta_dp is not None and delta_dp >= 0.12:
            return (
                "混合池/杂合编辑(主峰含Indel)",
                f"主峰检出{frame}Indel({indel_desc})且切点下游存在套峰(ΔDP={delta_dp*100:.1f}%)",
            )
        return "纯合/主峰Indel敲除", f"主峰检出{frame}Indel({indel_desc})，峰图单峰清晰"

    if up_dp is not None and up_dp >= 0.30:
        return "低质量/上游高杂峰", f"切点上游即存在高比例杂峰(upDP={up_dp*100:.1f}%)，可能引物非特异或污染"

    # Mixed-pool editing check
    strong_jump = delta_dp is not None and delta_dp >= 0.12 and (up_dp or 0.0) < 0.15
    strong_tide = (
        tide_pct is not None
        and tide_r2 is not None
        and tide_pct >= 15.0
        and tide_r2 >= 0.60
        and (up_dp or 0.0) < 0.15
    )
    if strong_jump or strong_tide:
        parts = []
        if delta_dp is not None:
            parts.append(f"双峰跃变{(up_dp or 0)*100:.1f}%→{(dn_dp or 0)*100:.1f}%")
        if tide_pct is not None and tide_r2 is not None:
            parts.append(f"估算效率{tide_pct:.1f}%(R²={tide_r2:.2f})")
        return "混合池/杂合编辑", "；".join(parts)

    # Borderline / low efficiency / SNV only
    mild_jump = delta_dp is not None and delta_dp >= 0.05
    mild_tide = tide_pct is not None and tide_r2 is not None and tide_pct >= 5.0 and tide_r2 >= 0.70
    if mild_jump or mild_tide:
        notes = []
        if delta_dp is not None and delta_dp >= 0.05:
            notes.append(f"轻度双峰抬升{(up_dp or 0)*100:.1f}%→{(dn_dp or 0)*100:.1f}%")
        if tide_pct is not None and tide_pct >= 5.0:
            notes.append(f"基线校正效率{tide_pct:.1f}%(R²={tide_r2 or 0:.2f})")
        if snvs:
            notes.append(f"切点附近SNV({';'.join(snvs[:3])})")
        return "疑似低效率编辑/边界", "；".join(notes)

    snv_note = f"（含切点附近SNV:{';'.join(snvs[:3])}，疑似细胞系SNP或点突变）" if snvs else ""
    return (
        "疑似未编辑(WT)",
        f"切点±25bp无Indel且单峰干净(dnDP={(dn_dp or 0)*100:.1f}%, 校正效率={tide_pct or 0:.1f}%){snv_note}",
    )


def evaluate_all(
    excel_path: Path,
    ab1_dir: Path,
    genome_fa: Path,
    gene_bed_path: Path,
    out_dir: Path,
) -> None:
    """Run the full Sanger knockout evaluation pipeline and write output tables."""
    out_dir.mkdir(parents=True, exist_ok=True)

    samples = load_sample_info(excel_path)
    gene_bed = load_gene_bed(gene_bed_path)
    loci = locate_grnas_in_genome(samples, genome_fa, gene_bed)
    kmer_idx = build_kmer_index(loci, k=15)
    aligner = make_aligner()

    # Export gRNA genomic coordinates table
    loci_df = pd.DataFrame(
        [
            {
                "seq_id": loc.sample.seq_id,
                "silkbase_id": loc.sample.silkbase_id,
                "sample_id": loc.sample.sample_id,
                "gene_name": loc.sample.gene_name,
                "grna_index": loc.grna_index,
                "grna_seq": loc.grna_seq,
                "chrom": loc.chrom,
                "start_0based": loc.start,
                "end_0based": loc.end,
                "strand": loc.strand,
                "pam": loc.pam,
                "in_target_gene_5kb": loc.in_target_gene,
                "genome_exact_hits": loc.genome_hits,
            }
            for loc in loci
        ]
    )
    loci_df.to_csv(out_dir / "gRNA_genome_loci.tsv", sep="\t", index=False)

    # Deduplicate AB1 files by SHA-256
    if not ab1_dir.exists():
        raise FileNotFoundError(f"AB1 directory not found: {ab1_dir}")
    ab1_paths = sorted(ab1_dir.glob("*.ab1"))
    if not ab1_paths:
        raise FileNotFoundError(f"No .ab1 files found in: {ab1_dir}")
    seen_hashes: dict[str, str] = {}
    unique_ab1s: list[Path] = []
    duplicate_records: list[tuple[str, str]] = []
    for p in ab1_paths:
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        if h in seen_hashes:
            duplicate_records.append((p.name, seen_hashes[h]))
            continue
        seen_hashes[h] = p.name
        unique_ab1s.append(p)

    logger.info(
        f"Found {len(ab1_paths)} .ab1 files ({len(unique_ab1s)} unique, {len(duplicate_records)} duplicates)."
    )

    results = []
    for ab1_path in unique_ab1s:
        rec = SeqIO.read(str(ab1_path), "abi")
        read_seq = str(rec.seq).upper()
        quals = list(rec.letter_annotations.get("phred_quality", []))
        mean_q = float(statistics.mean(quals)) if quals else 0.0
        q20_bp = sum(q >= 20 for q in quals)
        _, heights = extract_ab1_traces(rec)

        # Step A: Find candidate WT genomic windows via 15-mer voting + filename hint
        votes: Counter[int] = Counter()
        for i in range(0, len(read_seq) - 15 + 1, 3):
            km = read_seq[i : i + 15]
            if "N" not in km and km in kmer_idx:
                for loc_i in kmer_idx[km]:
                    votes[loc_i] += 1

        # Add top k-mer candidates plus any strong filename-matched loci
        cand_indices = [idx for idx, _ in votes.most_common(12)]
        for idx, loc in enumerate(loci):
            if name_consistency_score(ab1_path.name, loc.sample) >= 2 and idx not in cand_indices:
                cand_indices.append(idx)

        best_choice = None
        best_rank = (-1.0, -1, -1.0)
        for idx in cand_indices:
            loc = loci[idx]
            w_fwd = loc.window_seq
            w_rev = str(Seq(w_fwd).reverse_complement())

            aln_f = next(iter(aligner.align(w_fwd, read_seq)))
            aln_r = next(iter(aligner.align(w_rev, read_seq)))
            if aln_f.score >= aln_r.score:
                aln = aln_f
                wt_orient = w_fwd
                wt_cut = loc.cut_in_window
                read_strand = "+"
            else:
                aln = aln_r
                wt_orient = w_rev
                wt_cut = len(w_fwd) - 1 - loc.cut_in_window
                read_strand = "-"

            n_bonus = name_consistency_score(ab1_path.name, loc.sample)
            # Rank primarily by alignment score (with small tie-breaker for filename match)
            rank = (aln.score + n_bonus * 25.0, n_bonus, aln.score)
            if rank > best_rank:
                best_rank = rank
                best_choice = (loc, aln, wt_orient, wt_cut, read_strand, votes.get(idx, 0))

        if best_choice is None or best_choice[1].score < 80.0:
            results.append(
                {
                    "ab1_file": ab1_path.name,
                    "seq_id": "",
                    "silkbase_id": "",
                    "sample_id": "",
                    "gene_name": "",
                    "grna_seq": "",
                    "chrom": "",
                    "grna_pos": "",
                    "read_len": len(read_seq),
                    "mean_q": round(mean_q, 1),
                    "q20_bp": q20_bp,
                    "aligned_bp": 0,
                    "identity_pct": 0.0,
                    "read_strand": "",
                    "covers_cut": False,
                    "ab1_cut_pos": None,
                    "major_indel_bp": 0,
                    "major_indel_detail": "",
                    "cut_snvs": "",
                    "up_dp_pct": None,
                    "dn_dp_pct": None,
                    "delta_dp_pct": None,
                    "dp_onset_rel_cut": None,
                    "tide_est_indel_pct": None,
                    "tide_r2": None,
                    "tide_top_shifts": "",
                    "ko_status": "未匹配到Excel靶点",
                    "evidence_note": "未在197个Excel样本的gRNA参考窗口中找到可靠比对",
                }
            )
            continue

        loc, aln, wt_orient, wt_cut, read_strand, _ = best_choice
        ainfo = analyze_alignment_around_cut(aln, wt_orient, read_seq, wt_cut)
        ab1_cut = ainfo["ab1_cut"]

        up_dp, _, up_q, _ = double_peak_metrics(heights, quals, ab1_cut - 60, ab1_cut - 10)
        dn_dp, _, _, _ = double_peak_metrics(heights, quals, ab1_cut + 5, ab1_cut + 90)
        delta_dp = (dn_dp - up_dp) if (up_dp is not None and dn_dp is not None) else None
        onset = find_double_peak_onset(heights, ab1_cut)
        # Baseline-corrected TIDE: subtract upstream control region NNLS noise from downstream
        up_tide_pct, _, _ = estimate_tide_nnls(
            heights, wt_orient, ab1_cut, wt_cut, max_shift=20, decomp_start_offset=-85, decomp_len=70
        )
        dn_tide_pct, tide_r2, tide_shifts = estimate_tide_nnls(
            heights, wt_orient, ab1_cut, wt_cut, max_shift=20, decomp_start_offset=5, decomp_len=80
        )
        if dn_tide_pct is not None and up_tide_pct is not None:
            tide_pct = max(0.0, dn_tide_pct - up_tide_pct)
        else:
            tide_pct = dn_tide_pct

        status, note = classify_ko(
            mean_q=mean_q,
            aligned_bp=ainfo["aligned_bp"],
            identity=ainfo["identity"],
            covers_cut=ainfo["covers_cut"],
            indels=ainfo["indels"],
            snvs=ainfo["snvs"],
            up_dp=up_dp,
            dn_dp=dn_dp,
            up_q=up_q,
            tide_pct=tide_pct,
            tide_r2=tide_r2,
        )

        net_indel = sum(x[1] for x in ainfo["indels"])
        indel_detail = "; ".join(f"{x[1]:+d}bp@{x[0]:+d}" for x in ainfo["indels"])

        results.append(
            {
                "ab1_file": ab1_path.name,
                "seq_id": loc.sample.seq_id,
                "silkbase_id": loc.sample.silkbase_id,
                "sample_id": loc.sample.sample_id,
                "gene_name": loc.sample.gene_name,
                "grna_seq": loc.grna_seq,
                "chrom": loc.chrom,
                "grna_pos": f"{loc.start}-{loc.end}({loc.strand})",
                "read_len": len(read_seq),
                "mean_q": round(mean_q, 1),
                "q20_bp": q20_bp,
                "aligned_bp": ainfo["aligned_bp"],
                "identity_pct": round(ainfo["identity"] * 100.0, 1),
                "read_strand": read_strand,
                "covers_cut": ainfo["covers_cut"],
                "ab1_cut_pos": ab1_cut,
                "major_indel_bp": net_indel,
                "major_indel_detail": indel_detail,
                "cut_snvs": "; ".join(ainfo["snvs"][:5]),
                "up_dp_pct": round(up_dp * 100.0, 1) if up_dp is not None else None,
                "dn_dp_pct": round(dn_dp * 100.0, 1) if dn_dp is not None else None,
                "delta_dp_pct": round(delta_dp * 100.0, 1) if delta_dp is not None else None,
                "dp_onset_rel_cut": onset,
                "tide_est_indel_pct": round(tide_pct, 1) if tide_pct is not None else None,
                "tide_r2": round(tide_r2, 3) if tide_r2 is not None else None,
                "tide_top_shifts": tide_shifts,
                "ko_status": status,
                "evidence_note": note,
            }
        )

    res_df = pd.DataFrame(results)
    res_df.to_csv(out_dir / "sanger_ko_evaluation.tsv", sep="\t", index=False)

    # Build per-sample summary across all 196 Excel rows with gRNA
    status_priority = {
        "纯合/主峰Indel敲除": 6,
        "混合池/杂合编辑(主峰含Indel)": 5,
        "混合池/杂合编辑": 4,
        "疑似低效率编辑/边界": 3,
        "疑似未编辑(WT)": 2,
        "未覆盖切点/需核查": 1,
        "低质量/上游高杂峰": 0,
        "低质量/需复测": 0,
        "低质量/未比对上": 0,
    }
    by_seq = defaultdict(list)
    for row in results:
        if row["seq_id"]:
            by_seq[row["seq_id"]].append(row)

    sample_rows = []
    for s in samples:
        if not s.grnas:
            continue
        matched_list = by_seq.get(s.seq_id, [])
        if not matched_list:
            best_status = "无Sanger峰图"
            best_eff = None
            best_indel = ""
            ab1_names = ""
        else:
            best_row = max(
                matched_list,
                key=lambda r: (
                    status_priority.get(r["ko_status"], -1),
                    r["tide_est_indel_pct"] if r["tide_est_indel_pct"] is not None else -1.0,
                ),
            )
            best_status = best_row["ko_status"]
            best_eff = best_row["tide_est_indel_pct"]
            best_indel = best_row["major_indel_detail"]
            ab1_names = "; ".join(r["ab1_file"] for r in matched_list)
        sample_rows.append(
            {
                "seq_id": s.seq_id,
                "silkbase_id": s.silkbase_id,
                "sample_id": s.sample_id,
                "gene_name": s.gene_name,
                "plot_id": s.plot_id,
                "batch": s.batch,
                "n_grnas": len(s.grnas),
                "grnas": ";".join(s.grnas),
                "n_ab1_files": len(matched_list),
                "best_ko_status": best_status,
                "best_est_indel_pct": best_eff,
                "best_major_indel": best_indel,
                "ab1_files": ab1_names,
            }
        )
    sample_df = pd.DataFrame(sample_rows)
    sample_df.to_csv(out_dir / "sanger_ko_by_sample.tsv", sep="\t", index=False)

    # Export combined Excel workbook for convenient inspection
    xlsx_path = out_dir / "sanger_ko_evaluation.xlsx"
    with pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
        res_df.to_excel(writer, sheet_name="AB1_Evaluation", index=False)
        sample_df.to_excel(writer, sheet_name="Sample_Summary", index=False)
        loci_df.to_excel(writer, sheet_name="gRNA_Genome_Loci", index=False)
        if duplicate_records:
            pd.DataFrame(
                duplicate_records, columns=["duplicate_file", "identical_to"]
            ).to_excel(writer, sheet_name="Duplicates_Skipped", index=False)

    # Log concise summary
    logger.info("=== AB1 Evaluation Status Breakdown (n=%d) ===" % len(res_df))
    for k, v in res_df["ko_status"].value_counts().items():
        logger.info(f"  {k}: {v}")
    logger.info("=== Per-Sample Summary (n=%d gRNA samples) ===" % len(sample_df))
    for k, v in sample_df["best_ko_status"].value_counts().items():
        logger.info(f"  {k}: {v}")
    logger.info(f"Outputs written to: {out_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Evaluate CRISPR KO from Sanger .ab1 files.")
    parser.add_argument("--excel", type=Path, default=DEFAULT_EXCEL)
    parser.add_argument("--ab1-dir", type=Path, default=DEFAULT_AB1_DIR)
    parser.add_argument("--genome", type=Path, default=DEFAULT_GENOME_FA)
    parser.add_argument("--gene-bed", type=Path, default=DEFAULT_GENE_BED)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args()
    evaluate_all(args.excel, args.ab1_dir, args.genome, args.gene_bed, args.out_dir)


if __name__ == "__main__":
    main()
