"""Evaluate CRISPR single-gene knockout efficiency from paired RNA-seq FASTQs.

Streams paired RNA-seq reads from RustFS/S3, recruits reads matching 15-bp anchor
k-mers flanking each gRNA cut site, aligns them against both spliced transcript
windows (from SilkBase GTF) and the genomic window using Biopython PairwiseAligner,
and computes read- and fragment-level cut-site indel frequencies.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from collections.abc import Iterator
import contextlib
import csv
import fcntl
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import statistics
import subprocess
import tempfile
import time
from typing import Any

from Bio import Align, SeqIO
from loguru import logger

from bm_pirna.config import EXTERNAL_DATA_DIR, PROCESSED_DATA_DIR, PROJ_ROOT

# Default paths anchored via bm_pirna.config (CCDS layout)
DEFAULT_MANIFEST = PROCESSED_DATA_DIR / "pre_pirna_wt_20261201" / "sample_manifest_202.tsv"
DEFAULT_S3_SHEET = PROJ_ROOT / "workflow" / "TEcount_workflow_20261127" / "samplesheet_s3.csv"
DEFAULT_LOCI_TSV = PROCESSED_DATA_DIR / "single_gene_ko_sanger_20261124" / "gRNA_genome_loci.tsv"
DEFAULT_GENOME_FA = EXTERNAL_DATA_DIR / "bm_silkbase" / "Bomo_genome_assembly.fa"
DEFAULT_GENE_GTF = EXTERNAL_DATA_DIR / "bm_silkbase" / "Bomo_gene_models.gtf"
DEFAULT_TECOUNT_GENES = PROCESSED_DATA_DIR / "tecount_rnaseq_20261205" / "merged_TEcount_genes.tsv"
DEFAULT_TECOUNT_TE = PROCESSED_DATA_DIR / "tecount_rnaseq_20261205" / "merged_TEcount_te.tsv"
DEFAULT_SMRNA_OV = (
    PROCESSED_DATA_DIR / "smrna_pirna_workflow_20261129" / "pirna_length_overview_metrics.tsv"
)
DEFAULT_SMRNA_STATS = (
    PROJ_ROOT
    / "workflow"
    / "smrna_pirna_workflow_20261129"
    / "results"
    / "pirna_stats"
    / "summary_stats.tsv"
)
DEFAULT_KO_CLUSTERS = (
    PROCESSED_DATA_DIR / "pre_pirna_master_20261201" / "master_ko_sample_summary.tsv"
)
DEFAULT_WT_CLUSTERS = PROCESSED_DATA_DIR / "pre_pirna_wt_20261201" / "wt_sample_summary.tsv"

DEFAULT_WORK_DIR = PROJ_ROOT / "workflow" / "rnaseq_ko_indel_20261207"
DEFAULT_OUT_DIR = PROCESSED_DATA_DIR / "rnaseq_ko_indel_20261207"

WINDOW_HALF = 300
ANCHOR_K = 15
ANCHOR_STEP = 10
ANCHOR_MIN_OFF = 12
ANCHOR_MAX_OFF = 135
SPAN_FLANK = 15
CUT_WINDOW = 10
MIN_SIDE_BASES = 5
MIN_SIDE_IDENTITY = 0.80
MIN_FLANK_BASES = 30
MIN_FLANK_IDENTITY = 0.85
MAX_FLANK_GAP_EVENTS = 3
MIN_SCORE_FRAC = 0.50
MAX_END_CLIP = 15
MAX_RECRUITED_PER_MATE = 12000
RC_DOWNLOAD_SLOTS = 4
RC_LOCK_DIR = Path("/tmp")
MIN_TMP_FREE_BYTES = 20 * (1024**3)
N_SHARDS = 16
SEED = 42

WT_PANEL_SAMPLES = [
    "Hsp90",
    "Siwi",
    "KWMTBOMO10412",
    "HIT",
    "SF3B5",
    "ZGPAT",
    "EIF4G3",
    "HSPA8",
    "Sec13",
    "TDRD3",
]
WT_CONTROL_NAMES = ["WT_rep4", "WT_rep2"]
PILOT_SAMPLES = ["Hsp90", "Siwi", "KWMTBOMO10412", "ZGPAT", "Trim", "WT_rep4"]

_RC_TABLE = str.maketrans("ACGTN", "TGCAN")

PER_SAMPLE_COLUMNS = [
    "sample",
    "rna_sample",
    "seq_id",
    "is_wt_control",
    "locus_sample",
    "grna_index",
    "grna_seq",
    "chrom",
    "cut_0based",
    "strand",
    "in_exon",
    "dist_to_exon_edge",
    "n_ref_windows",
    "recruited_reads_total",
    "recruited_reads_aligned",
    "non_spanning_reads",
    "low_identity_rejected",
    "spanning_reads",
    "indel_reads",
    "read_indel_pct",
    "spanning_fragments",
    "indel_fragments",
    "frag_indel_pct",
    "frameshift_fragments",
    "frameshift_pct",
    "inframe_fragments",
    "inframe_pct",
    "cut_snv_only_fragments",
    "discordant_pairs",
    "spliced_aligned_reads",
    "genomic_aligned_reads",
    "top_indels",
    "runtime_sec",
]


def revcomp(seq: str) -> str:
    """Return reverse complement of an uppercase DNA string."""
    return seq.translate(_RC_TABLE)[::-1]


def s3_to_rc_path(uri: str, rc_alias: str = "rustfs") -> str:
    """Convert s3://bucket/key URI into an rc object path alias/bucket/key."""
    if uri.startswith("s3://"):
        return f"{rc_alias}/{uri[5:]}"
    return uri


def resolve_rc_bin(rc_bin: str = "rc") -> str:
    """Locate the RustFS rc CLI binary."""
    found = shutil.which(rc_bin)
    if found:
        return found
    home_rc = Path.home() / ".local" / "bin" / "rc"
    if home_rc.is_file():
        return str(home_rc)
    raise FileNotFoundError(f"Could not find rc binary ({rc_bin!r} or {home_rc})")


def _load_tsv_rows(path: Path, delimiter: str = "\t") -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


def _load_transcript_exons(
    gtf_path: Path,
) -> tuple[dict[str, dict[str, list[tuple[int, int]]]], dict[str, list[tuple[int, int, str]]]]:
    """Parse SilkBase GTF into transcript exon lists and per-chrom exon intervals."""
    tx_exons: dict[str, dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    chrom_exons: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    with gtf_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "exon":
                continue
            chrom = parts[0]
            start0 = int(parts[3]) - 1
            end0 = int(parts[4])
            attrs = parts[8]
            tid = ""
            for tok in attrs.split(";"):
                tok = tok.strip()
                if tok.startswith("transcript_id"):
                    tid = tok.split('"')[1]
                    break
            if tid:
                tx_exons[chrom][tid].append((start0, end0))
                chrom_exons[chrom].append((start0, end0, tid))
    for chrom_dict in tx_exons.values():
        for tid, ivs in chrom_dict.items():
            ivs.sort()
    return tx_exons, chrom_exons


def _build_locus_windows(
    locus_row: dict[str, str],
    locus_sample: str,
    genome_idx: Any,
    chrom_seqs_cache: dict[str, str],
    tx_exons: dict[str, dict[str, list[tuple[int, int]]]],
    chrom_exons: dict[str, list[tuple[int, int, str]]],
) -> dict[str, Any]:
    """Build splice-aware transcript windows plus genomic window around a Cas9 cut site."""
    chrom = locus_row["chrom"]
    start0 = int(locus_row["start_0based"])
    end0 = int(locus_row["end_0based"])
    strand = locus_row["strand"]
    grna_seq = locus_row["grna_seq"].upper()
    pam = locus_row["pam"].upper()
    cut_0based = end0 - 3 if strand == "+" else start0 + 3

    if chrom not in chrom_seqs_cache:
        chrom_seqs_cache[chrom] = str(genome_idx[chrom].seq).upper()
    chrom_seq = chrom_seqs_cache[chrom]

    obs_grna = chrom_seq[start0:end0] if strand == "+" else revcomp(chrom_seq[start0:end0])
    obs_pam = (
        chrom_seq[end0 : end0 + 3] if strand == "+" else revcomp(chrom_seq[start0 - 3 : start0])
    )
    if obs_grna != grna_seq or obs_pam != pam:
        logger.warning(
            f"Sequence mismatch for {locus_sample} ({locus_row['seq_id']}): "
            f"expected {grna_seq}+{pam}, got {obs_grna}+{obs_pam}"
        )

    windows: list[dict[str, Any]] = []
    seen_seqs: set[tuple[str, int]] = set()

    # Check overlapping exons and build spliced transcript reference windows first
    overlaps = [iv for iv in chrom_exons.get(chrom, []) if iv[0] <= cut_0based < iv[1]]
    in_exon = len(overlaps) > 0
    dist_to_edge = max(
        (min(cut_0based - iv[0], iv[1] - 1 - cut_0based) for iv in overlaps), default=-1
    )

    matching_tids = sorted({iv[2] for iv in overlaps})
    for tid in matching_tids:
        ivs = tx_exons[chrom][tid]
        tx_parts: list[str] = []
        tx_offset = 0
        cut_tx_pos: int | None = None
        for ex_s, ex_e in ivs:
            if ex_s <= cut_0based < ex_e and cut_tx_pos is None:
                cut_tx_pos = tx_offset + (cut_0based - ex_s)
            tx_parts.append(chrom_seq[ex_s:ex_e])
            tx_offset += ex_e - ex_s
        if cut_tx_pos is None:
            continue
        tx_seq = "".join(tx_parts)
        w_start = max(0, cut_tx_pos - WINDOW_HALF)
        w_end = min(len(tx_seq), cut_tx_pos + WINDOW_HALF)
        w_seq = tx_seq[w_start:w_end]
        w_cut = cut_tx_pos - w_start
        if (w_seq, w_cut) not in seen_seqs:
            seen_seqs.add((w_seq, w_cut))
            windows.append(
                {
                    "label": f"spliced_tx:{tid}",
                    "type": "spliced_tx",
                    "seq": w_seq,
                    "cut_idx": w_cut,
                }
            )

    # Always include unspliced genomic DNA window
    g_start = max(0, cut_0based - WINDOW_HALF)
    g_end = min(len(chrom_seq), cut_0based + WINDOW_HALF)
    g_seq = chrom_seq[g_start:g_end]
    g_cut = cut_0based - g_start
    if (g_seq, g_cut) not in seen_seqs:
        seen_seqs.add((g_seq, g_cut))
        windows.append({"label": "genomic", "type": "genomic", "seq": g_seq, "cut_idx": g_cut})

    return {
        "locus_sample": locus_sample,
        "seq_id": locus_row["seq_id"],
        "grna_index": int(locus_row["grna_index"]),
        "grna_seq": grna_seq,
        "chrom": chrom,
        "cut_0based": cut_0based,
        "strand": strand,
        "in_exon": in_exon,
        "dist_to_exon_edge": dist_to_edge,
        "windows": windows,
    }


def _query_rc_sizes(rc_bin: str, rc_paths: list[str]) -> dict[str, float]:
    """Query compressed FASTQ sizes in GiB from RustFS via rc ls -r."""
    prefixes: dict[str, str] = {}
    for p in rc_paths:
        parts = p.split("/")
        if len(parts) >= 3:
            prefixes[f"{parts[0]}/{parts[1]}/{parts[2]}/"] = f"{parts[0]}/{parts[1]}"
    mult = {
        "B": 1.0 / (1024**3),
        "KiB": 1.0 / (1024**2),
        "MiB": 1.0 / 1024,
        "GiB": 1.0,
        "TiB": 1024.0,
    }
    sizes: dict[str, float] = {}
    for prefix, bucket_root in sorted(prefixes.items()):
        try:
            out = subprocess.check_output(
                [rc_bin, "--no-progress", "ls", "-r", prefix],
                text=True,
                stderr=subprocess.DEVNULL,
                timeout=60,
            )
        except (subprocess.SubprocessError, OSError) as exc:
            logger.warning(f"Failed querying sizes under {prefix} ({exc}); using uniform weights")
            continue
        for line in out.splitlines():
            m = re.search(r"\]\s+([\d.]+)\s+(B|KiB|MiB|GiB|TiB)\s+(.+)$", line.strip())
            if m:
                val = float(m.group(1)) * mult[m.group(2)]
                rel_key = m.group(3).strip()
                sizes[f"{bucket_root}/{rel_key}"] = val
    return sizes


def cmd_prepare(args: argparse.Namespace) -> None:
    """Prepare splice-aware target reference windows and Slurm shard assignments."""
    work_dir = Path(args.work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    (work_dir / "per_sample").mkdir(exist_ok=True)
    (work_dir / "logs").mkdir(exist_ok=True)

    manifest_rows = _load_tsv_rows(Path(args.manifest))
    s3_rows = {r["sample"]: r for r in _load_tsv_rows(Path(args.s3_sheet), delimiter=",")}
    loci_by_seq: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in _load_tsv_rows(Path(args.loci_tsv)):
        loci_by_seq[row["seq_id"]].append(row)

    logger.info(f"Indexing genome {args.genome_fa} and loading GTF {args.gene_gtf}...")
    genome_idx = SeqIO.index(str(args.genome_fa), "fasta")
    chrom_seqs_cache: dict[str, str] = {}
    tx_exons, chrom_exons = _load_transcript_exons(Path(args.gene_gtf))

    man_by_sample = {r["smrna_sample"]: r for r in manifest_rows}
    samples_payload: dict[str, dict[str, Any]] = {}
    no_locus_samples: list[str] = []

    for row in manifest_rows:
        if row["is_wt"] == "true":
            continue
        sample = row["smrna_sample"]
        rna_sample = row["rna_sample"]
        seq_id = row["seq_id"]
        s3 = s3_rows[rna_sample]
        loc_rows = loci_by_seq.get(seq_id, [])
        if not loc_rows:
            no_locus_samples.append(sample)
            continue
        built_loci = [
            _build_locus_windows(lr, sample, genome_idx, chrom_seqs_cache, tx_exons, chrom_exons)
            for lr in sorted(loc_rows, key=lambda x: int(x["grna_index"]))
        ]
        samples_payload[sample] = {
            "sample": sample,
            "rna_sample": rna_sample,
            "seq_id": seq_id,
            "is_wt_control": False,
            "fastq_1": s3_to_rc_path(s3["fastq_1"]),
            "fastq_2": s3_to_rc_path(s3["fastq_2"]),
            "loci": built_loci,
        }

    # Build negative-control panel loci once and attach to WT_rep4 & WT_rep2
    panel_loci: list[dict[str, Any]] = []
    for p_sample in WT_PANEL_SAMPLES:
        m = man_by_sample[p_sample]
        loc_rows = sorted(loci_by_seq[m["seq_id"]], key=lambda x: int(x["grna_index"]))
        panel_loci.append(
            _build_locus_windows(
                loc_rows[0], p_sample, genome_idx, chrom_seqs_cache, tx_exons, chrom_exons
            )
        )

    for wt_name in WT_CONTROL_NAMES:
        m = man_by_sample[wt_name]
        s3 = s3_rows[m["rna_sample"]]
        samples_payload[wt_name] = {
            "sample": wt_name,
            "rna_sample": m["rna_sample"],
            "seq_id": m["seq_id"],
            "is_wt_control": True,
            "fastq_1": s3_to_rc_path(s3["fastq_1"]),
            "fastq_2": s3_to_rc_path(s3["fastq_2"]),
            "loci": panel_loci,
        }

    # FASTQ-size-balanced LPT shard assignment across 1..N_SHARDS
    rc_paths = [p for obj in samples_payload.values() for p in (obj["fastq_1"], obj["fastq_2"])]
    try:
        rc_bin = resolve_rc_bin(getattr(args, "rc_bin", "rc"))
        rc_sizes = _query_rc_sizes(rc_bin, rc_paths)
    except FileNotFoundError:
        rc_sizes = {}

    weighted_samples: list[tuple[float, str]] = []
    for sname, obj in samples_payload.items():
        gib = rc_sizes.get(obj["fastq_1"], 2.5) + rc_sizes.get(obj["fastq_2"], 2.5)
        if gib <= 0.0:
            gib = 5.0
        weight = gib * (1.3 if obj["is_wt_control"] else 1.0)
        weighted_samples.append((weight, sname))
    weighted_samples.sort(key=lambda item: (-item[0], item[1]))

    shards: dict[str, list[str]] = {str(i): [] for i in range(1, N_SHARDS + 1)}
    shard_loads: dict[str, float] = {str(i): 0.0 for i in range(1, N_SHARDS + 1)}
    for weight, sname in weighted_samples:
        lightest = min(shards, key=lambda sid: (shard_loads[sid], int(sid)))
        shards[lightest].append(sname)
        shard_loads[lightest] += weight
    for slist in shards.values():
        slist.sort()

    min_load = min(shard_loads.values())
    max_load = max(shard_loads.values())
    logger.info(
        f"Balanced {len(samples_payload)} samples across {N_SHARDS} shards "
        f"(weighted GiB/shard: {min_load:.1f}..{max_load:.1f})"
    )

    out_json = work_dir / "targets.json"
    payload = {
        "n_shards": N_SHARDS,
        "pilot_samples": PILOT_SAMPLES,
        "no_locus_samples": no_locus_samples,
        "shards": shards,
        "samples": samples_payload,
    }
    tmp_json = out_json.with_suffix(".json.tmp")
    tmp_json.write_text(json.dumps(payload), encoding="utf-8")
    os.replace(tmp_json, out_json)

    logger.info(
        f"Prepared {len(samples_payload)} samples ({len(no_locus_samples)} missing loci: {no_locus_samples}) "
        f"into {out_json}"
    )


def _is_good_anchor(kmer: str) -> bool:
    """Filter low-complexity or ambiguous anchor k-mers."""
    if len(kmer) != ANCHOR_K or "N" in kmer:
        return False
    if len(set(kmer)) < 3:
        return False
    # Reject >=7 bp homopolymer runs
    for base in ("A", "C", "G", "T"):
        if base * 7 in kmer:
            return False
    return True


def _extract_locus_anchors(locus: dict[str, Any]) -> tuple[set[str], set[str]]:
    """Generate tiled 15-bp flanking anchor k-mers on both strands outside cut_idx ± 12."""
    fwd: set[str] = set()
    for win in locus["windows"]:
        seq = win["seq"]
        cut_idx = win["cut_idx"]
        n = len(seq)
        # Upstream flank: [cut_idx - 135, cut_idx - 12)
        up_start = max(0, cut_idx - ANCHOR_MAX_OFF)
        up_end = max(0, cut_idx - ANCHOR_MIN_OFF - ANCHOR_K + 1)
        for pos in range(up_start, up_end, ANCHOR_STEP):
            kmer = seq[pos : pos + ANCHOR_K]
            if _is_good_anchor(kmer):
                fwd.add(kmer)
        # Ensure anchor closest to cut-12 is included
        if cut_idx - ANCHOR_MIN_OFF - ANCHOR_K >= 0:
            edge_k = seq[cut_idx - ANCHOR_MIN_OFF - ANCHOR_K : cut_idx - ANCHOR_MIN_OFF]
            if _is_good_anchor(edge_k):
                fwd.add(edge_k)

        # Downstream flank: [cut_idx + 12, cut_idx + 135)
        dn_start = min(n, cut_idx + ANCHOR_MIN_OFF)
        dn_end = min(n - ANCHOR_K + 1, cut_idx + ANCHOR_MAX_OFF)
        for pos in range(dn_start, dn_end, ANCHOR_STEP):
            kmer = seq[pos : pos + ANCHOR_K]
            if _is_good_anchor(kmer):
                fwd.add(kmer)
        if dn_end - 1 >= dn_start:
            edge_k = seq[dn_end - 1 : dn_end - 1 + ANCHOR_K]
            if _is_good_anchor(edge_k):
                fwd.add(edge_k)

    rev = {revcomp(k) for k in fwd}
    return fwd, rev


@contextlib.contextmanager
def _acquire_rc_slot(
    n_slots: int = RC_DOWNLOAD_SLOTS,
    lock_dir: Path = RC_LOCK_DIR,
) -> Iterator[int]:
    """Acquire one of N global advisory flock slots to cap concurrent RustFS transfers."""
    lock_dir.mkdir(parents=True, exist_ok=True)
    slot_rng = random.Random()
    while True:
        slots = list(range(n_slots))
        slot_rng.shuffle(slots)
        for slot in slots:
            lock_path = lock_dir / f"rnaseq_ko_rc_slot_{slot}.lock"
            fh = lock_path.open("a", encoding="utf-8")
            try:
                fcntl.flock(fh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                fh.close()
                continue
            try:
                yield slot
            finally:
                with contextlib.suppress(OSError):
                    fcntl.flock(fh.fileno(), fcntl.LOCK_UN)
                fh.close()
            return
        time.sleep(0.5 + slot_rng.uniform(0.0, 0.5))


def _download_rc_to_local(
    rc_bin: str,
    rc_path: str,
    mate_tag: str,
    stage_fallback_dir: Path,
    tmp_dir: Path,
) -> Path:
    """Download one remote FASTQ.gz to local staging under flock concurrency control."""
    backoff_secs = [5, 10, 20, 30, 45]
    jitter_rng = random.Random()
    last_err = ""
    for attempt, delay in enumerate(backoff_secs, start=1):
        err_rc = tmp_dir / f"{mate_tag}_dl_{attempt}.err"
        with _acquire_rc_slot():
            tmp_free = shutil.disk_usage("/tmp").free
            stage_dir = Path("/tmp") if tmp_free >= MIN_TMP_FREE_BYTES else stage_fallback_dir
            stage_dir.mkdir(parents=True, exist_ok=True)
            local_fq = stage_dir / f"rnaseq_ko_{os.getpid()}_{mate_tag}_{time.time_ns()}.fq.gz"
            with local_fq.open("wb") as f_out, err_rc.open("wb") as f_err:
                proc = subprocess.run(
                    [rc_bin, "--no-progress", "-q", "cat", rc_path],
                    stdout=f_out,
                    stderr=f_err,
                    check=False,
                )
            if proc.returncode == 0 and local_fq.is_file() and local_fq.stat().st_size > 0:
                return local_fq
            local_fq.unlink(missing_ok=True)
            err_txt = err_rc.read_text(errors="ignore").strip()
            last_err = f"attempt={attempt} rc={proc.returncode}({err_txt})"

        logger.warning(f"Download failed for {rc_path} [{mate_tag}]: {last_err}")
        if attempt < len(backoff_secs):
            time.sleep(delay + jitter_rng.uniform(0.0, 5.0))

    raise RuntimeError(
        f"Failed downloading {rc_path} after {len(backoff_secs)} attempts: {last_err}"
    )


def _stream_recruit_mate(
    rc_bin: str,
    rc_path: str,
    anchors_file: Path,
    locus_anchors: list[tuple[set[str], set[str]]],
    mate_tag: str,
    tmp_dir: Path,
    stage_fallback_dir: Path,
    seed: int = SEED,
) -> tuple[list[int], list[list[tuple[str, str, bool, bool]]]]:
    """Stage one remote FASTQ mate locally under flock, then scan with pigz | paste | grep -F."""
    n_loci = len(locus_anchors)
    pigz_bin = shutil.which("pigz")
    base_decomp = [pigz_bin, "-dc", "-p", "2"] if pigz_bin else ["gzip", "-dc"]
    last_err = ""
    for attempt in range(1, 3):
        total_counts = [0] * n_loci
        reservoirs: list[list[tuple[str, str, bool, bool]]] = [[] for _ in range(n_loci)]
        rng = random.Random(seed + (0 if mate_tag == "R1" else 1))

        err_pigz = tmp_dir / f"{mate_tag}_pigz.err"
        err_paste = tmp_dir / f"{mate_tag}_paste.err"
        err_grep = tmp_dir / f"{mate_tag}_grep.err"

        local_fq = _download_rc_to_local(rc_bin, rc_path, mate_tag, stage_fallback_dir, tmp_dir)
        try:
            with (
                err_pigz.open("wb") as f_pz_err,
                err_paste.open("wb") as f_pa_err,
                err_grep.open("wb") as f_gr_err,
            ):
                p_pigz = subprocess.Popen(
                    [*base_decomp, str(local_fq)],
                    stdout=subprocess.PIPE,
                    stderr=f_pz_err,
                )
                p_paste = subprocess.Popen(
                    ["paste", "-", "-", "-", "-"],
                    stdin=p_pigz.stdout,
                    stdout=subprocess.PIPE,
                    stderr=f_pa_err,
                )
                env = os.environ.copy()
                env["LC_ALL"] = "C"
                p_grep = subprocess.Popen(
                    ["grep", "-F", "-f", str(anchors_file)],
                    stdin=p_paste.stdout,
                    stdout=subprocess.PIPE,
                    stderr=f_gr_err,
                    env=env,
                )
                # Close parent copies of intermediate pipe ends so EOF propagates cleanly
                assert p_pigz.stdout is not None
                assert p_paste.stdout is not None
                p_pigz.stdout.close()
                p_paste.stdout.close()

                assert p_grep.stdout is not None
                for raw_line in p_grep.stdout:
                    parts = raw_line.decode("ascii", errors="ignore").rstrip("\n").split("\t")
                    if len(parts) < 2:
                        continue
                    hdr = parts[0]
                    seq = parts[1].upper()
                    if len(seq) < ANCHOR_K:
                        continue
                    pair_id = hdr.split()[0].lstrip("@")
                    if pair_id.endswith("/1") or pair_id.endswith("/2"):
                        pair_id = pair_id[:-2]
                    seq_kmers = {seq[i : i + ANCHOR_K] for i in range(len(seq) - ANCHOR_K + 1)}
                    for l_idx, (fwd_set, rev_set) in enumerate(locus_anchors):
                        hit_fwd = bool(seq_kmers & fwd_set)
                        hit_rev = bool(seq_kmers & rev_set)
                        if not (hit_fwd or hit_rev):
                            continue
                        total_counts[l_idx] += 1
                        cnt = total_counts[l_idx]
                        rec = (pair_id, seq, hit_fwd, hit_rev)
                        buf = reservoirs[l_idx]
                        if len(buf) < MAX_RECRUITED_PER_MATE:
                            buf.append(rec)
                        else:
                            j = rng.randrange(cnt)
                            if j < MAX_RECRUITED_PER_MATE:
                                buf[j] = rec

                p_grep.stdout.close()
                rc_grep = p_grep.wait()
                rc_paste = p_paste.wait()
                rc_pigz = p_pigz.wait()
        finally:
            local_fq.unlink(missing_ok=True)

        if rc_pigz == 0 and rc_paste == 0 and rc_grep in (0, 1):
            return total_counts, reservoirs

        last_err = (
            f"attempt={attempt} "
            f"pigz={rc_pigz}({err_pigz.read_text(errors='ignore').strip()}) "
            f"paste={rc_paste}({err_paste.read_text(errors='ignore').strip()}) "
            f"grep={rc_grep}({err_grep.read_text(errors='ignore').strip()})"
        )
        logger.warning(f"Local scan failed for {rc_path} [{mate_tag}]: {last_err}")
        if attempt < 2:
            time.sleep(5)

    raise RuntimeError(f"Failed local scan of {rc_path} after 2 attempts: {last_err}")


def _make_aligner() -> Align.PairwiseAligner:
    """Create configured Biopython PairwiseAligner matching verified end-gap semantics."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -4.0
    aligner.open_internal_gap_score = -6.0
    aligner.extend_internal_gap_score = -1.0
    # Free overhanging reference flanks; penalize overhanging query clips
    aligner.end_deletion_score = 0.0
    aligner.end_insertion_score = -1.0
    return aligner


def _evaluate_alignment(
    ref_seq: str,
    cut_idx: int,
    ref_type: str,
    qry_seq: str,
    target_blocks: list[tuple[int, int]],
    query_blocks: list[tuple[int, int]],
    score: float,
) -> dict[str, Any]:
    """Classify one alignment as non_spanning, low_identity, wt, or cut-site indel."""
    if not target_blocks:
        return {"status": "non_spanning", "score": score, "ref_type": ref_type}
    q_len = len(qry_seq)
    if query_blocks[0][0] > MAX_END_CLIP or (q_len - query_blocks[-1][1]) > MAX_END_CLIP:
        return {"status": "low_identity", "score": score, "ref_type": ref_type}
    if score < MIN_SCORE_FRAC * (2.0 * q_len):
        return {"status": "low_identity", "score": score, "ref_type": ref_type}
    if target_blocks[0][0] > cut_idx - SPAN_FLANK or target_blocks[-1][1] < cut_idx + SPAN_FLANK:
        return {"status": "non_spanning", "score": score, "ref_type": ref_type}

    left_bases = 0
    left_matches = 0
    right_bases = 0
    right_matches = 0
    cut_snv = False
    c_lo = cut_idx - CUT_WINDOW
    c_hi = cut_idx + CUT_WINDOW
    snv_lo = cut_idx - 3
    snv_hi = cut_idx + 3

    for (ts, te), (qs, _qe) in zip(target_blocks, query_blocks, strict=True):
        blk_len = te - ts
        for off in range(blk_len):
            t_pos = ts + off
            q_pos = qs + off
            is_match = ref_seq[t_pos] == qry_seq[q_pos]
            if t_pos < c_lo:
                left_bases += 1
                if is_match:
                    left_matches += 1
            elif t_pos > c_hi:
                right_bases += 1
                if is_match:
                    right_matches += 1
            elif snv_lo <= t_pos <= snv_hi and not is_match:
                cut_snv = True

    cut_dels: list[int] = []
    cut_ins: list[int] = []
    left_gap_bases = 0
    right_gap_bases = 0
    flank_gap_events = 0
    for k in range(len(target_blocks) - 1):
        t_gap_s = target_blocks[k][1]
        t_gap_e = target_blocks[k + 1][0]
        q_gap_s = query_blocks[k][1]
        q_gap_e = query_blocks[k + 1][0]
        dt = t_gap_e - t_gap_s
        dq = q_gap_e - q_gap_s
        in_cut_del = dt > 0 and t_gap_s <= c_hi and t_gap_e >= c_lo
        in_cut_ins = dq > 0 and c_lo <= t_gap_s <= c_hi
        if in_cut_del:
            cut_dels.append(dt)
        elif dt > 0:
            flank_gap_events += 1
            if t_gap_e < c_lo:
                left_gap_bases += dt
            else:
                right_gap_bases += dt
        if in_cut_ins:
            cut_ins.append(dq)
        elif dq > 0:
            flank_gap_events += 1
            if t_gap_s < c_lo:
                left_gap_bases += dq
            else:
                right_gap_bases += dq

    flank_bases = left_bases + right_bases
    flank_matches = left_matches + right_matches
    flank_gap_bases = left_gap_bases + right_gap_bases
    if (
        left_bases < MIN_SIDE_BASES
        or right_bases < MIN_SIDE_BASES
        or flank_bases < MIN_FLANK_BASES
        or flank_gap_events > MAX_FLANK_GAP_EVENTS
        or (left_matches / (left_bases + left_gap_bases)) < MIN_SIDE_IDENTITY
        or (right_matches / (right_bases + right_gap_bases)) < MIN_SIDE_IDENTITY
        or (flank_matches / (flank_bases + flank_gap_bases)) < MIN_FLANK_IDENTITY
    ):
        return {"status": "low_identity", "score": score, "ref_type": ref_type}

    has_indel = len(cut_dels) > 0 or len(cut_ins) > 0
    net_indel = sum(cut_ins) - sum(cut_dels)
    if has_indel:
        if len(cut_dels) > 0 and len(cut_ins) == 0:
            sig = f"-{sum(cut_dels)}bp"
        elif len(cut_ins) > 0 and len(cut_dels) == 0:
            sig = f"+{sum(cut_ins)}bp"
        else:
            sig = f"-{sum(cut_dels)}/+{sum(cut_ins)}bp"
        is_frameshift = (net_indel % 3) != 0
    else:
        sig = "WT"
        is_frameshift = False

    return {
        "status": "indel" if has_indel else "wt",
        "score": score,
        "ref_type": ref_type,
        "has_indel": has_indel,
        "sig": sig,
        "is_frameshift": is_frameshift,
        "cut_snv_only": (not has_indel) and cut_snv,
    }


def _align_oriented_read(
    oriented_seq: str,
    locus: dict[str, Any],
    aligner: Align.PairwiseAligner,
) -> dict[str, Any]:
    """Align one oriented read against all unique windows of a locus and pick the best."""
    q_len = len(oriented_seq)
    opt_score = 2.0 * q_len

    # Fast exact-substring shortcut: 100% optimal global alignment score (2 * len)
    best_exact: dict[str, Any] | None = None
    for win in locus["windows"]:
        r_seq = win["seq"]
        c_idx = win["cut_idx"]
        pos = r_seq.find(oriented_seq)
        while pos != -1:
            spans = pos <= c_idx - SPAN_FLANK and (pos + q_len) >= c_idx + SPAN_FLANK
            cand = {
                "status": "wt" if spans else "non_spanning",
                "score": opt_score,
                "ref_type": win["type"],
                "has_indel": False,
                "sig": "WT",
                "is_frameshift": False,
                "cut_snv_only": False,
            }
            if spans:
                return cand
            if best_exact is None:
                best_exact = cand
            pos = r_seq.find(oriented_seq, pos + 1)
    if best_exact is not None:
        return best_exact

    best_res: dict[str, Any] | None = None
    best_key: tuple[float, int, int] = (-1e18, -1, -1)
    for win in locus["windows"]:
        r_seq = win["seq"]
        c_idx = win["cut_idx"]
        aln = aligner.align(r_seq, oriented_seq)[0]
        t_raw, q_raw = aln.aligned
        t_blocks = [(int(s), int(e)) for s, e in t_raw]
        q_blocks = [(int(s), int(e)) for s, e in q_raw]
        res = _evaluate_alignment(
            r_seq, c_idx, win["type"], oriented_seq, t_blocks, q_blocks, float(aln.score)
        )
        key = (
            res["score"],
            1 if win["type"] == "spliced_tx" else 0,
            1 if res["status"] in ("wt", "indel") else 0,
        )
        if best_res is None or key > best_key:
            best_res = res
            best_key = key

    assert best_res is not None
    return best_res


def _evaluate_sample(
    sample_obj: dict[str, Any],
    rc_bin: str,
    stage_fallback_dir: Path,
) -> list[dict[str, Any]]:
    """Run anchor recruitment, splice-aware alignment, and fragment calling for one sample."""
    t0 = time.monotonic()
    loci = sample_obj["loci"]
    locus_anchors = [_extract_locus_anchors(loc) for loc in loci]
    all_anchors = set()
    for fwd_s, rev_s in locus_anchors:
        all_anchors.update(fwd_s)
        all_anchors.update(rev_s)

    with tempfile.TemporaryDirectory() as tmp_str:
        tmp_dir = Path(tmp_str)
        anchors_file = tmp_dir / "anchors.txt"
        anchors_file.write_text("\n".join(sorted(all_anchors)) + "\n", encoding="utf-8")

        tot_r1, res_r1 = _stream_recruit_mate(
            rc_bin,
            sample_obj["fastq_1"],
            anchors_file,
            locus_anchors,
            "R1",
            tmp_dir,
            stage_fallback_dir,
            seed=SEED,
        )
        tot_r2, res_r2 = _stream_recruit_mate(
            rc_bin,
            sample_obj["fastq_2"],
            anchors_file,
            locus_anchors,
            "R2",
            tmp_dir,
            stage_fallback_dir,
            seed=SEED,
        )

    aligner = _make_aligner()
    out_rows: list[dict[str, Any]] = []

    for l_idx, loc in enumerate(loci):
        aln_cache: dict[str, dict[str, Any]] = {}
        recruited_total = tot_r1[l_idx] + tot_r2[l_idx]
        mate_records = [("R1", res_r1[l_idx]), ("R2", res_r2[l_idx])]
        recruited_aligned = len(res_r1[l_idx]) + len(res_r2[l_idx])

        non_spanning = 0
        low_identity = 0
        spanning_reads = 0
        indel_reads = 0
        spliced_reads = 0
        genomic_reads = 0
        frag_calls: dict[str, dict[str, dict[str, Any]]] = defaultdict(dict)

        for mate_tag, records in mate_records:
            for pair_id, seq, hit_fwd, hit_rev in records:
                cands: list[dict[str, Any]] = []
                if hit_fwd:
                    if seq not in aln_cache:
                        aln_cache[seq] = _align_oriented_read(seq, loc, aligner)
                    cands.append(aln_cache[seq])
                if hit_rev:
                    rc_seq = revcomp(seq)
                    if rc_seq not in aln_cache:
                        aln_cache[rc_seq] = _align_oriented_read(rc_seq, loc, aligner)
                    cands.append(aln_cache[rc_seq])

                best = max(
                    cands, key=lambda r: (r["score"], 1 if r["status"] in ("wt", "indel") else 0)
                )
                if best["status"] == "non_spanning":
                    non_spanning += 1
                elif best["status"] == "low_identity":
                    low_identity += 1
                else:
                    spanning_reads += 1
                    if best["ref_type"] == "spliced_tx":
                        spliced_reads += 1
                    else:
                        genomic_reads += 1
                    if best["has_indel"]:
                        indel_reads += 1
                    prev = frag_calls[pair_id].get(mate_tag)
                    if prev is None or best["score"] > prev["score"]:
                        frag_calls[pair_id][mate_tag] = best

        spanning_frags = len(frag_calls)
        indel_frags = 0
        frameshift_frags = 0
        inframe_frags = 0
        cut_snv_only_frags = 0
        discordant_pairs = 0
        indel_counter: Counter[str] = Counter()

        for calls_by_mate in frag_calls.values():
            if len(calls_by_mate) == 1:
                call = next(iter(calls_by_mate.values()))
                if call["has_indel"]:
                    indel_frags += 1
                    indel_counter[call["sig"]] += 1
                    if call["is_frameshift"]:
                        frameshift_frags += 1
                    else:
                        inframe_frags += 1
                elif call["cut_snv_only"]:
                    cut_snv_only_frags += 1
            else:
                c1 = calls_by_mate["R1"]
                c2 = calls_by_mate["R2"]
                if c1["has_indel"] and c2["has_indel"]:
                    chosen = c1 if c1["score"] >= c2["score"] else c2
                    indel_frags += 1
                    indel_counter[chosen["sig"]] += 1
                    if chosen["is_frameshift"]:
                        frameshift_frags += 1
                    else:
                        inframe_frags += 1
                elif (not c1["has_indel"]) and (not c2["has_indel"]):
                    if c1["cut_snv_only"] and c2["cut_snv_only"]:
                        cut_snv_only_frags += 1
                else:
                    discordant_pairs += 1

        read_indel_pct = (100.0 * indel_reads / spanning_reads) if spanning_reads else 0.0
        frag_indel_pct = (100.0 * indel_frags / spanning_frags) if spanning_frags else 0.0
        fs_pct = (100.0 * frameshift_frags / spanning_frags) if spanning_frags else 0.0
        if_pct = (100.0 * inframe_frags / spanning_frags) if spanning_frags else 0.0
        top_indels_str = "; ".join(f"{sig}:{cnt}" for sig, cnt in indel_counter.most_common(5))

        out_rows.append(
            {
                "sample": sample_obj["sample"],
                "rna_sample": sample_obj["rna_sample"],
                "seq_id": sample_obj["seq_id"],
                "is_wt_control": str(sample_obj["is_wt_control"]),
                "locus_sample": loc["locus_sample"],
                "grna_index": loc["grna_index"],
                "grna_seq": loc["grna_seq"],
                "chrom": loc["chrom"],
                "cut_0based": loc["cut_0based"],
                "strand": loc["strand"],
                "in_exon": str(loc["in_exon"]),
                "dist_to_exon_edge": loc["dist_to_exon_edge"],
                "n_ref_windows": len(loc["windows"]),
                "recruited_reads_total": recruited_total,
                "recruited_reads_aligned": recruited_aligned,
                "non_spanning_reads": non_spanning,
                "low_identity_rejected": low_identity,
                "spanning_reads": spanning_reads,
                "indel_reads": indel_reads,
                "read_indel_pct": f"{read_indel_pct:.2f}",
                "spanning_fragments": spanning_frags,
                "indel_fragments": indel_frags,
                "frag_indel_pct": f"{frag_indel_pct:.2f}",
                "frameshift_fragments": frameshift_frags,
                "frameshift_pct": f"{fs_pct:.2f}",
                "inframe_fragments": inframe_frags,
                "inframe_pct": f"{if_pct:.2f}",
                "cut_snv_only_fragments": cut_snv_only_frags,
                "discordant_pairs": discordant_pairs,
                "spliced_aligned_reads": spliced_reads,
                "genomic_aligned_reads": genomic_reads,
                "top_indels": top_indels_str,
                "runtime_sec": "",
            }
        )

    elapsed = time.monotonic() - t0
    elapsed_str = f"{elapsed:.1f}"
    for row in out_rows:
        row["runtime_sec"] = elapsed_str

    return out_rows


def _write_tsv_atomic(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_suffix(".tsv.tmp")
    with tmp_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(tmp_path, path)


def cmd_worker(args: argparse.Namespace) -> None:
    """Process one Slurm shard or an explicit comma-separated sample list."""
    targets = json.loads(Path(args.targets).read_text(encoding="utf-8"))
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rc_bin = resolve_rc_bin(args.rc_bin)

    if args.samples:
        sample_list = [s.strip() for s in args.samples.split(",") if s.strip()]
    elif args.shard_id is not None:
        sample_list = targets["shards"][str(args.shard_id)]
    else:
        raise ValueError("Provide either --shard-id or --samples")

    stage_fallback_dir = out_dir.parent / "tmp_stage"
    logger.info(f"Worker assigned {len(sample_list)} samples: {sample_list}")
    for sample in sample_list:
        out_tsv = out_dir / f"{sample}.tsv"
        if out_tsv.is_file() and out_tsv.stat().st_size > 0 and not args.overwrite:
            logger.info(f"Skipping completed sample {sample} ({out_tsv})")
            continue
        sample_obj = targets["samples"][sample]
        rows = _evaluate_sample(sample_obj, rc_bin, stage_fallback_dir)
        _write_tsv_atomic(out_tsv, PER_SAMPLE_COLUMNS, rows)
        logger.info(
            f"Finished {sample}: {len(rows)} locus rows in {rows[0]['runtime_sec']}s -> {out_tsv.name}"
        )


def _compute_rnaseq_summaries(
    manifest_rows: list[dict[str, str]],
    genes_tsv: Path,
    te_tsv: Path,
) -> tuple[dict[str, dict[str, float]], dict[str, float]]:
    """Compute within-batch target gene mRNA FC and non-Unknown TE RPM per sample."""
    gene_counts: dict[str, list[int]] = {}
    gene_totals: list[int] = []
    with genes_tsv.open("r", encoding="utf-8") as fh:
        snames = fh.readline().rstrip("\n").split("\t")[1:]
        gene_totals = [0] * len(snames)
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            gid = parts[0].strip('"')
            vals = [int(v) for v in parts[1:]]
            gene_counts[gid] = vals
            for i, c in enumerate(vals):
                gene_totals[i] += c

    s_to_idx = {sn: i for i, sn in enumerate(snames)}
    rb_indices: dict[tuple[str, str], list[int]] = defaultdict(list)
    cell_indices: dict[str, list[int]] = defaultdict(list)
    for m in manifest_rows:
        rs = m["rna_sample"]
        if rs in s_to_idx:
            idx = s_to_idx[rs]
            rb_indices[(m["rna_batch"], m["cell_type"])].append(idx)
            cell_indices[m["cell_type"]].append(idx)

    mrna_info: dict[str, dict[str, float]] = {}
    for m in manifest_rows:
        if m["is_wt"] == "true":
            continue
        sample = m["smrna_sample"]
        rs = m["rna_sample"]
        sid = m["silkbase_id"].strip()
        if sid not in gene_counts or rs not in s_to_idx:
            mrna_info[sample] = {
                "self_cpm": math.nan,
                "peer_med_cpm": math.nan,
                "target_mrna_fc": math.nan,
            }
            continue
        idx = s_to_idx[rs]
        peers = [i for i in rb_indices[(m["rna_batch"], m["cell_type"])] if i != idx]
        if len(peers) < 4:
            peers = [i for i in cell_indices[m["cell_type"]] if i != idx]
        vals = gene_counts[sid]
        self_cpm = 1e6 * vals[idx] / gene_totals[idx]
        peer_cpms = [1e6 * vals[i] / gene_totals[i] for i in peers]
        peer_med = statistics.median(peer_cpms)
        fc = (self_cpm + 0.5) / (peer_med + 0.5)
        mrna_info[sample] = {"self_cpm": self_cpm, "peer_med_cpm": peer_med, "target_mrna_fc": fc}

    non_unk_te: list[int] = [0] * len(snames)
    with te_tsv.open("r", encoding="utf-8") as fh:
        te_snames = fh.readline().rstrip("\n").split("\t")[1:]
        assert te_snames == snames
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if parts[0].endswith(":Unknown:Unknown"):
                continue
            for i, v in enumerate(parts[1:]):
                non_unk_te[i] += int(v)

    te_per_mgene = {sn: 1e6 * non_unk_te[i] / gene_totals[i] for i, sn in enumerate(snames)}
    return mrna_info, te_per_mgene


def _classify_ko_status(row: dict[str, Any]) -> tuple[str, str]:
    """Assign RNA-seq KO status and caveat note without masking NMD-depleted alleles."""
    if not row["has_locus"]:
        return "no_grna_locus", "no_exact_genome_locus"
    sp = int(row["spanning_fragments"])
    indel = float(row["frag_indel_pct"])
    fc = float(row["target_mrna_fc"]) if row["target_mrna_fc"] != "" else math.nan
    in_exon = row["in_exon"] == "True"
    note = "" if in_exon else "intronic_grna"

    if sp < 15:
        return "low_coverage (<15x)", note
    if indel > 2.0:
        if indel < 10.0:
            return "low_level_edited (2-10% indel)", note
        if indel < 70.0:
            return "edited_pool (10-70% indel)", note
        return "high_efficiency_ko (>=70% indel)", note

    has_high_mrna = (not math.isnan(fc)) and fc >= 0.75
    if sp >= 30:
        if has_high_mrna:
            return "unedited_strong (>=30x, <=2% indel, mRNA_FC>=0.75)", note
        return "unedited_nmd_caution (>=30x, <=2% indel, mRNA_FC<0.75)", note
    if has_high_mrna:
        return "unedited_moderate (15-29x, <=2% indel, mRNA_FC>=0.75)", note
    return "unedited_nmd_caution (15-29x, <=2% indel, mRNA_FC<0.75)", note


def _summarize_group_metrics(
    label: str, stratum: str, sample_rows: list[dict[str, Any]]
) -> dict[str, Any]:
    """Compute median multi-omics baseline summary for a group of samples."""
    if not sample_rows:
        return {
            "stratum": stratum,
            "group": label,
            "n_samples": 0,
            "samples": "",
            "med_mean_length": "",
            "med_ratio_27_to_28": "",
            "med_pct_27_29": "",
            "med_first_U_pct": "",
            "med_pct_in_clusters": "",
            "med_n_clusters": "",
            "med_te_per_mgene": "",
        }
    return {
        "stratum": stratum,
        "group": label,
        "n_samples": len(sample_rows),
        "samples": ";".join(r["sample"] for r in sample_rows),
        "med_mean_length": f"{statistics.median(float(r['mean_length']) for r in sample_rows):.4f}",
        "med_ratio_27_to_28": f"{statistics.median(float(r['ratio_27_to_28']) for r in sample_rows):.4f}",
        "med_pct_27_29": f"{statistics.median(float(r['pct_27_29']) for r in sample_rows):.2f}",
        "med_first_U_pct": f"{statistics.median(float(r['first_U_pct']) for r in sample_rows):.2f}",
        "med_pct_in_clusters": f"{statistics.median(float(r['pct_24_31_reads_in_clusters']) for r in sample_rows):.2f}",
        "med_n_clusters": f"{statistics.median(float(r['n_clusters']) for r in sample_rows):.1f}",
        "med_te_per_mgene": f"{statistics.median(float(r['te_per_mgene']) for r in sample_rows):.0f}",
    }


def cmd_merge(args: argparse.Namespace) -> None:
    """Merge per-sample indel TSVs with multi-omics metadata and identify endogenous WTs."""
    work_dir = Path(args.work_dir)
    per_sample_dir = work_dir / "per_sample"
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    targets = json.loads((work_dir / "targets.json").read_text(encoding="utf-8"))
    expected_samples = set(targets["samples"].keys())
    found_files = {p.stem: p for p in sorted(per_sample_dir.glob("*.tsv"))}
    missing = sorted(expected_samples - set(found_files.keys()))
    if missing:
        raise FileNotFoundError(f"Missing {len(missing)} per-sample TSV files: {missing[:10]}")

    all_rows: list[dict[str, str]] = []
    for sname in sorted(expected_samples):
        all_rows.extend(_load_tsv_rows(found_files[sname]))

    wt_rows = [r for r in all_rows if r["is_wt_control"] == "True"]
    ko_locus_rows = [r for r in all_rows if r["is_wt_control"] != "True"]
    _write_tsv_atomic(out_dir / "wt_negative_control_validation.tsv", PER_SAMPLE_COLUMNS, wt_rows)
    _write_tsv_atomic(
        out_dir / "rnaseq_grna_indel_by_locus.tsv", PER_SAMPLE_COLUMNS, ko_locus_rows
    )

    manifest_rows = _load_tsv_rows(Path(args.manifest))
    ov_by_s = {r["sample"]: r for r in _load_tsv_rows(Path(args.smrna_ov))}
    st_by_s = {r["sample"]: r for r in _load_tsv_rows(Path(args.smrna_stats))}
    ko_cl_by_s = {r["sample"]: r for r in _load_tsv_rows(Path(args.ko_clusters))}
    wt_cl_by_s = {r["sample"]: r for r in _load_tsv_rows(Path(args.wt_clusters))}
    mrna_info, te_per_mgene = _compute_rnaseq_summaries(
        manifest_rows, Path(args.tecount_genes), Path(args.tecount_te)
    )

    loci_by_ko: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in ko_locus_rows:
        loci_by_ko[r["sample"]].append(r)

    by_sample_rows: list[dict[str, Any]] = []
    for m in manifest_rows:
        if m["is_wt"] == "true":
            continue
        s = m["smrna_sample"]
        rs = m["rna_sample"]
        stratum = m["smrna_batch"] + m["cell_type"]
        mr = mrna_info[s]
        ov = ov_by_s[s]
        st = st_by_s[s]
        cl = ko_cl_by_s[s]
        loc_list = loci_by_ko.get(s, [])

        if not loc_list:
            prim = {
                "has_locus": False,
                "n_grnas": 0,
                "grna_index": "",
                "grna_seq": "",
                "chrom": "",
                "cut_0based": "",
                "strand": "",
                "in_exon": "False",
                "dist_to_exon_edge": -1,
                "spanning_reads": 0,
                "spanning_fragments": 0,
                "indel_fragments": 0,
                "frag_indel_pct": "0.00",
                "frameshift_pct": "0.00",
                "inframe_pct": "0.00",
                "discordant_pairs": 0,
                "spliced_aligned_reads": 0,
                "genomic_aligned_reads": 0,
                "top_indels": "",
            }
        else:
            ge15 = [r for r in loc_list if int(r["spanning_fragments"]) >= 15]
            best = (
                max(ge15, key=lambda r: (float(r["frag_indel_pct"]), int(r["spanning_fragments"])))
                if ge15
                else max(loc_list, key=lambda r: int(r["spanning_fragments"]))
            )
            prim = dict(best)
            prim["has_locus"] = True
            prim["n_grnas"] = len(loc_list)

        merged_row: dict[str, Any] = {
            "sample": s,
            "rna_sample": rs,
            "seq_id": m["seq_id"],
            "silkbase_id": m["silkbase_id"],
            "gene_name": m["gene_name"],
            "smrna_batch": m["smrna_batch"],
            "cell_type": m["cell_type"],
            "rna_batch": m["rna_batch"],
            "stratum": stratum,
            "n_grnas": prim["n_grnas"],
            "primary_grna_index": prim["grna_index"],
            "grna_seq": prim["grna_seq"],
            "chrom": prim["chrom"],
            "cut_0based": prim["cut_0based"],
            "strand": prim["strand"],
            "in_exon": prim["in_exon"],
            "dist_to_exon_edge": prim["dist_to_exon_edge"],
            "spanning_reads": prim["spanning_reads"],
            "spanning_fragments": prim["spanning_fragments"],
            "indel_fragments": prim["indel_fragments"],
            "frag_indel_pct": prim["frag_indel_pct"],
            "frameshift_pct": prim["frameshift_pct"],
            "inframe_pct": prim["inframe_pct"],
            "discordant_pairs": prim["discordant_pairs"],
            "spliced_aligned_reads": prim["spliced_aligned_reads"],
            "genomic_aligned_reads": prim["genomic_aligned_reads"],
            "top_indels": prim["top_indels"],
            "self_cpm": f"{mr['self_cpm']:.2f}" if not math.isnan(mr["self_cpm"]) else "",
            "peer_med_cpm": f"{mr['peer_med_cpm']:.2f}"
            if not math.isnan(mr["peer_med_cpm"])
            else "",
            "target_mrna_fc": f"{mr['target_mrna_fc']:.3f}"
            if not math.isnan(mr["target_mrna_fc"])
            else "",
            "mean_length": ov["mean_length"],
            "ratio_27_to_28": ov["ratio_27_to_28"],
            "pct_27_29": ov["pct_27_29"],
            "first_U_pct": st["first_U_pct"],
            "n_clusters": cl["n_clusters"],
            "pct_24_31_reads_in_clusters": cl["pct_24_31_reads_in_clusters"],
            "te_per_mgene": f"{te_per_mgene[rs]:.1f}",
            "has_locus": prim["has_locus"],
        }
        status, note = _classify_ko_status(merged_row)
        merged_row["rnaseq_ko_status"] = status
        merged_row["status_note"] = note
        by_sample_rows.append(merged_row)

    by_sample_cols = [
        "sample",
        "rna_sample",
        "seq_id",
        "silkbase_id",
        "gene_name",
        "smrna_batch",
        "cell_type",
        "rna_batch",
        "stratum",
        "n_grnas",
        "primary_grna_index",
        "grna_seq",
        "chrom",
        "cut_0based",
        "strand",
        "in_exon",
        "dist_to_exon_edge",
        "spanning_reads",
        "spanning_fragments",
        "indel_fragments",
        "frag_indel_pct",
        "frameshift_pct",
        "inframe_pct",
        "discordant_pairs",
        "spliced_aligned_reads",
        "genomic_aligned_reads",
        "top_indels",
        "self_cpm",
        "peer_med_cpm",
        "target_mrna_fc",
        "mean_length",
        "ratio_27_to_28",
        "pct_27_29",
        "first_U_pct",
        "n_clusters",
        "pct_24_31_reads_in_clusters",
        "te_per_mgene",
        "rnaseq_ko_status",
        "status_note",
    ]
    clean_by_sample = [{k: r[k] for k in by_sample_cols} for r in by_sample_rows]
    _write_tsv_atomic(out_dir / "rnaseq_grna_indel_by_sample.tsv", by_sample_cols, clean_by_sample)

    # Export endogenous WT candidates in 1E, 3E, 3M
    target_strata = ["1E", "3E", "3M"]
    endo_cands = [
        r
        for r in clean_by_sample
        if r["stratum"] in target_strata
        and r["rnaseq_ko_status"].startswith(("unedited_strong", "unedited_moderate"))
    ]
    endo_cands.sort(
        key=lambda r: (r["stratum"], -int(r["spanning_fragments"]), float(r["frag_indel_pct"]))
    )
    _write_tsv_atomic(out_dir / "endogenous_wt_candidates.tsv", by_sample_cols, endo_cands)

    # Build WT batch-5 matched-cell reference rows
    wt_b5_by_cell: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for m in manifest_rows:
        if m["is_wt"] == "true" and m["smrna_batch"] == "5":
            s = m["smrna_sample"]
            rs = m["rna_sample"]
            ov = ov_by_s[s]
            st = st_by_s[s]
            cl = wt_cl_by_s[s]
            wt_b5_by_cell[m["cell_type"]].append(
                {
                    "sample": s,
                    "mean_length": ov["mean_length"],
                    "ratio_27_to_28": ov["ratio_27_to_28"],
                    "pct_27_29": ov["pct_27_29"],
                    "first_U_pct": st["first_U_pct"],
                    "pct_24_31_reads_in_clusters": cl["pct_24_31_reads_in_clusters"],
                    "n_clusters": cl["n_clusters"],
                    "te_per_mgene": f"{te_per_mgene[rs]:.1f}",
                }
            )

    comp_rows: list[dict[str, Any]] = []
    for stratum in target_strata:
        s_rows = [r for r in clean_by_sample if r["stratum"] == stratum]
        strong_rows = [r for r in s_rows if r["rnaseq_ko_status"].startswith("unedited_strong")]
        ge15_rows = [
            r
            for r in s_rows
            if r["rnaseq_ko_status"].startswith(("unedited_strong", "unedited_moderate"))
        ]
        cell = stratum[-1]
        comp_rows.append(
            _summarize_group_metrics("endogenous_wt_strong (>=30x)", stratum, strong_rows)
        )
        comp_rows.append(
            _summarize_group_metrics("endogenous_wt_ge15x (>=15x)", stratum, ge15_rows)
        )
        comp_rows.append(_summarize_group_metrics("stratum_all_median", stratum, s_rows))
        comp_rows.append(
            _summarize_group_metrics(f"WT_batch5_{cell}", stratum, wt_b5_by_cell[cell])
        )

    comp_cols = list(comp_rows[0].keys())
    _write_tsv_atomic(out_dir / "endogenous_wt_baseline_comparison.tsv", comp_cols, comp_rows)
    logger.info(
        f"Merged 190 KO samples -> {out_dir}; identified {len(endo_cands)} endogenous WT candidates in 1E/3E/3M."
    )


def main() -> None:
    """CLI entrypoint for prepare, worker, and merge subcommands."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_prep = sub.add_parser(
        "prepare", help="Prepare targets.json with splice-aware reference windows."
    )
    p_prep.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    p_prep.add_argument("--s3-sheet", default=str(DEFAULT_S3_SHEET))
    p_prep.add_argument("--loci-tsv", default=str(DEFAULT_LOCI_TSV))
    p_prep.add_argument("--genome-fa", default=str(DEFAULT_GENOME_FA))
    p_prep.add_argument("--gene-gtf", default=str(DEFAULT_GENE_GTF))
    p_prep.add_argument("--work-dir", default=str(DEFAULT_WORK_DIR))
    p_prep.add_argument("--rc-bin", default="rc")

    p_work = sub.add_parser("worker", help="Evaluate gRNA indels for a shard or sample list.")
    p_work.add_argument("--targets", default=str(DEFAULT_WORK_DIR / "targets.json"))
    p_work.add_argument("--shard-id", type=int, default=None)
    p_work.add_argument("--samples", default=None)
    p_work.add_argument("--out-dir", default=str(DEFAULT_WORK_DIR / "per_sample"))
    p_work.add_argument("--rc-bin", default="rc")
    p_work.add_argument("--overwrite", action="store_true")

    p_merge = sub.add_parser("merge", help="Merge per-sample results and identify endogenous WTs.")
    p_merge.add_argument("--work-dir", default=str(DEFAULT_WORK_DIR))
    p_merge.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR))
    p_merge.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    p_merge.add_argument("--tecount-genes", default=str(DEFAULT_TECOUNT_GENES))
    p_merge.add_argument("--tecount-te", default=str(DEFAULT_TECOUNT_TE))
    p_merge.add_argument("--smrna-ov", default=str(DEFAULT_SMRNA_OV))
    p_merge.add_argument("--smrna-stats", default=str(DEFAULT_SMRNA_STATS))
    p_merge.add_argument("--ko-clusters", default=str(DEFAULT_KO_CLUSTERS))
    p_merge.add_argument("--wt-clusters", default=str(DEFAULT_WT_CLUSTERS))

    args = parser.parse_args()
    if args.command == "prepare":
        cmd_prepare(args)
    elif args.command == "worker":
        cmd_worker(args)
    elif args.command == "merge":
        cmd_merge(args)


if __name__ == "__main__":
    main()
