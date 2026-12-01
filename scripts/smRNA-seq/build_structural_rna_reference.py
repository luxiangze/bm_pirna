"""Build a pure structural RNA reference FASTA (no lncRNA) for Bombyx smRNA-seq.

Combines nuclear/mitochondrial tRNAscan-SE calls with NCBI RefSeq structural RNA
annotations (tRNA, rRNA, snRNA, snoRNA) on GCF_030269925.1, splices tRNA introns,
appends post-transcriptional 3'-CCA (and 5'-G for tRNA-His), and adds +/- flanking
genomic sequence for rRNA/tRNA boundary overhangs while strictly excluding lncRNAs.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import json
from pathlib import Path
import re
from urllib.parse import unquote

from loguru import logger

from bm_pirna.config import EXTERNAL_DATA_DIR

DEFAULT_GENOME_FASTA = (
    EXTERNAL_DATA_DIR
    / "bm_ncbi"
    / "GCF_030269925.1"
    / "GCF_030269925.1_ASM3026992v2_genomic_chr.fa"
)
DEFAULT_NCBI_GFF = EXTERNAL_DATA_DIR / "bm_ncbi" / "GCF_030269925.1" / "genomic_chr.gff"
DEFAULT_TRNASCAN_GFFS = [
    EXTERNAL_DATA_DIR / "bm_ncbi" / "GCF_030269925.1" / "tRNAscan-SE" / "bmo-tRNAs.gff",
    EXTERNAL_DATA_DIR / "bm_ncbi" / "GCF_030269925.1" / "tRNAscan-SE" / "bmo-mt-tRNAs.gff",
]
DEFAULT_OUTPUT_FASTA = EXTERNAL_DATA_DIR / "bm_ncbi" / "bm_structural_rna_trna_cca_flank20.fa"
DEFAULT_SUMMARY_JSON = (
    EXTERNAL_DATA_DIR / "bm_ncbi" / "bm_structural_rna_trna_cca_flank20.summary.json"
)

STRUCTURAL_FEATURE_TYPES = frozenset({"tRNA", "rRNA", "snRNA", "snoRNA"})
REVCOMP_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass(frozen=True)
class StructuralFeature:
    """Normalized structural RNA annotation parsed from GFF3."""

    source_tag: str
    feature_type: str
    feature_id: str
    chrom: str
    start: int
    end: int
    strand: str
    isotype: str
    anticodon: str
    product: str
    exons: tuple[tuple[int, int], ...]


def reverse_complement(seq: str) -> str:
    """Return DNA reverse complement."""
    return seq.translate(REVCOMP_TABLE)[::-1]


def load_genome_fasta(fasta_path: Path) -> dict[str, str]:
    """Load FASTA sequences into an uppercase chrom -> sequence dictionary."""
    if not fasta_path.is_file():
        raise FileNotFoundError(f"Genome FASTA not found: {fasta_path}")

    genome: dict[str, str] = {}
    current_name: str | None = None
    chunks: list[str] = []

    with fasta_path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name is not None:
                    genome[current_name] = "".join(chunks).upper()
                current_name = line[1:].split()[0]
                if current_name in genome:
                    raise ValueError(f"Duplicate sequence header '{current_name}' in {fasta_path}")
                chunks = []
            else:
                chunks.append(line)

    if current_name is not None:
        genome[current_name] = "".join(chunks).upper()

    if not genome:
        raise ValueError(f"Genome FASTA is empty: {fasta_path}")
    return genome


def extract_subseq(
    genome: dict[str, str],
    chrom: str,
    start_1based: int,
    end_1based: int,
    strand: str,
    flank_bp: int = 0,
) -> str:
    """Extract a 1-based inclusive subsequence (with clamped flanks) in transcript orientation."""
    seq = genome[chrom]
    s0 = max(0, start_1based - 1 - flank_bp)
    e0 = min(len(seq), end_1based + flank_bp)
    subseq = seq[s0:e0]
    return reverse_complement(subseq) if strand == "-" else subseq


def splice_feature_exons(
    genome: dict[str, str],
    chrom: str,
    exons: tuple[tuple[int, int], ...],
    strand: str,
) -> str:
    """Concatenate exons in 5'->3' transcript order to yield the mature unspliced-free sequence."""
    ordered = sorted(exons)
    if strand == "-":
        ordered.reverse()
    return "".join(extract_subseq(genome, chrom, s, e, strand, flank_bp=0) for s, e in ordered)


def parse_gff_attributes(attr_text: str) -> dict[str, str]:
    """Parse semicolon-delimited GFF3 attributes with URL decoding."""
    attrs: dict[str, str] = {}
    for item in attr_text.split(";"):
        if "=" not in item:
            continue
        key, val = item.split("=", 1)
        attrs[key.strip()] = unquote(val.strip())
    return attrs


def _validate_gff_interval(
    chrom: str,
    start: int,
    end: int,
    strand: str,
    genome: dict[str, str],
    gff_path: Path,
    line_no: int,
) -> None:
    """Validate that a GFF3 interval lies on a known contig within bounds."""
    if chrom not in genome:
        raise ValueError(f"Contig '{chrom}' at {gff_path}:{line_no} missing from genome FASTA")
    chrom_len = len(genome[chrom])
    if start < 1 or end < start or end > chrom_len:
        raise ValueError(
            f"Invalid coordinates {chrom}:{start}-{end} (len={chrom_len}) at {gff_path}:{line_no}"
        )
    if strand not in {"+", "-"}:
        raise ValueError(f"Unsupported strand '{strand}' at {gff_path}:{line_no}")


def parse_gff_structural_features(
    gff_path: Path,
    source_tag: str,
    allowed_types: frozenset[str],
    genome: dict[str, str],
) -> tuple[list[StructuralFeature], Counter[str]]:
    """Parse structural RNA features and their child exons from a GFF3 file."""
    if not gff_path.is_file():
        raise FileNotFoundError(f"GFF3 file not found: {gff_path}")

    raw_features: dict[str, dict] = {}
    exon_lines: list[tuple[int, str, int, int, str, str]] = []
    type_counts: Counter[str] = Counter()

    with gff_path.open("r", encoding="utf-8") as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                raise ValueError(f"Malformed GFF3 line {line_no} in {gff_path}: {line!r}")

            chrom, _src, ftype, start_str, end_str, _score, strand, _phase, attr_text = fields[:9]
            type_counts[ftype] += 1
            if ftype == "exon":
                exon_lines.append(
                    (line_no, chrom, int(start_str), int(end_str), strand, attr_text)
                )
                continue
            if ftype not in allowed_types:
                continue

            start = int(start_str)
            end = int(end_str)
            _validate_gff_interval(chrom, start, end, strand, genome, gff_path, line_no)

            attrs = parse_gff_attributes(attr_text)
            fid = attrs.get("ID") or f"{source_tag}_{ftype}_{chrom}_{start}_{end}_{strand}"
            raw_features[fid] = {
                "feature_type": ftype,
                "chrom": chrom,
                "start": start,
                "end": end,
                "strand": strand,
                "isotype": attrs.get("isotype", ""),
                "anticodon": attrs.get("anticodon", ""),
                "product": attrs.get("product", attrs.get("Name", "")),
            }

    exons_by_parent: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for line_no, chrom, start, end, strand, attr_text in exon_lines:
        attrs = parse_gff_attributes(attr_text)
        matched_parents = [
            p.strip() for p in attrs.get("Parent", "").split(",") if p.strip() in raw_features
        ]
        if not matched_parents:
            continue
        _validate_gff_interval(chrom, start, end, strand, genome, gff_path, line_no)
        for parent_id in matched_parents:
            exons_by_parent[parent_id].append((start, end))

    features: list[StructuralFeature] = []
    for fid, meta in raw_features.items():
        exons = tuple(sorted(exons_by_parent.get(fid, [(meta["start"], meta["end"])])))
        features.append(
            StructuralFeature(
                source_tag=source_tag,
                feature_type=meta["feature_type"],
                feature_id=fid,
                chrom=meta["chrom"],
                start=meta["start"],
                end=meta["end"],
                strand=meta["strand"],
                isotype=meta["isotype"],
                anticodon=meta["anticodon"],
                product=meta["product"],
                exons=exons,
            )
        )
    return features, type_counts


def is_histidine_trna(feat: StructuralFeature) -> bool:
    """Return True if feature is a histidine tRNA (post-transcriptional 5'-G addition)."""
    if feat.isotype.strip().lower() == "his":
        return True
    prod = feat.product.strip().lower()
    return "histidine" in prod or prod.startswith("trna-his") or "trna-his" in prod


def sanitize_record_id(text: str) -> str:
    """Normalize arbitrary GFF identifiers to whitespace-free FASTA ID tokens."""
    return re.sub(r"[^A-Za-z0-9_.:|-]+", "_", text).strip("_")


def build_candidate_sequences(
    features: list[StructuralFeature],
    genome: dict[str, str],
    flank_bp: int,
) -> list[tuple[str, str, str]]:
    """Expand structural features into (record_id, feature_type, sequence) candidates."""
    candidates: list[tuple[str, str, str]] = []
    for feat in features:
        base_tag = sanitize_record_id(
            f"{feat.source_tag}|{feat.feature_type}|{feat.feature_id}|{feat.chrom}:{feat.start}-{feat.end}({feat.strand})"
        )
        if feat.feature_type == "tRNA":
            mature = splice_feature_exons(genome, feat.chrom, feat.exons, feat.strand)
            candidates.append((f"{base_tag}|mature_CCA", "tRNA_mature_CCA", f"{mature}CCA"))
            if is_histidine_trna(feat):
                candidates.append(
                    (f"{base_tag}|mature_5G_CCA", "tRNA_mature_5G_CCA", f"G{mature}CCA")
                )
            flanked = extract_subseq(
                genome, feat.chrom, feat.start, feat.end, feat.strand, flank_bp=flank_bp
            )
            candidates.append((f"{base_tag}|flank{flank_bp}", f"tRNA_flank{flank_bp}", flanked))
        else:
            flanked = extract_subseq(
                genome, feat.chrom, feat.start, feat.end, feat.strand, flank_bp=flank_bp
            )
            candidates.append(
                (f"{base_tag}|flank{flank_bp}", f"{feat.feature_type}_flank{flank_bp}", flanked)
            )
            if len(feat.exons) > 1:
                spliced = splice_feature_exons(genome, feat.chrom, feat.exons, feat.strand)
                candidates.append((f"{base_tag}|spliced", f"{feat.feature_type}_spliced", spliced))
    return candidates


def build_structural_rna_reference(
    genome_fasta: Path,
    ncbi_gff: Path,
    trnascan_gffs: list[Path],
    output_fasta: Path,
    flank_bp: int = 20,
    summary_json: Path | None = None,
) -> dict:
    """Build a deduplicated pure structural RNA FASTA reference without lncRNAs."""
    if flank_bp < 0:
        raise ValueError(f"--flank-bp must be >= 0, got {flank_bp}")

    genome = load_genome_fasta(genome_fasta)

    ncbi_features, ncbi_type_counts = parse_gff_structural_features(
        ncbi_gff, source_tag="ncbi", allowed_types=STRUCTURAL_FEATURE_TYPES, genome=genome
    )

    trnascan_features: list[StructuralFeature] = []
    trnascan_counts: dict[str, dict[str, int]] = {}
    for gff_path in trnascan_gffs:
        tag = f"trnascan_{gff_path.stem}" if len(trnascan_gffs) > 1 else "trnascan"
        feats, counts = parse_gff_structural_features(
            gff_path,
            source_tag=tag,
            allowed_types=frozenset({"tRNA"}),
            genome=genome,
        )
        trnascan_features.extend(feats)
        trnascan_counts[str(gff_path)] = dict(counts)
        logger.info(f"Parsed {len(feats)} tRNA loci from {gff_path} (source={tag})")

    # Sort deterministically before sequence deduplication so canonical IDs are reproducible.
    all_features = [*trnascan_features, *ncbi_features]
    candidates = build_candidate_sequences(all_features, genome=genome, flank_bp=flank_bp)
    candidates.sort(key=lambda item: item[0])

    dedup_by_seq: dict[str, tuple[str, str]] = {}
    for rec_id, category, seq in candidates:
        if seq and seq not in dedup_by_seq:
            dedup_by_seq[seq] = (rec_id, category)

    output_fasta.parent.mkdir(parents=True, exist_ok=True)
    sorted_records = sorted(
        ((rec_id, category, seq) for seq, (rec_id, category) in dedup_by_seq.items()),
        key=lambda item: item[0],
    )
    with output_fasta.open("w", encoding="utf-8") as out_handle:
        for rec_id, _category, seq in sorted_records:
            out_handle.write(f">{rec_id}\n{seq}\n")

    unique_category_counts = Counter(category for _rec_id, category, _seq in sorted_records)
    ncbi_included_counts = Counter(feat.feature_type for feat in ncbi_features)
    excluded_lncrna_count = ncbi_type_counts.get("lnc_RNA", 0) + ncbi_type_counts.get("lncRNA", 0)
    total_bp = sum(len(seq) for _rec_id, _category, seq in sorted_records)

    summary = {
        "genome_fasta": str(genome_fasta),
        "ncbi_gff": str(ncbi_gff),
        "trnascan_gffs": [str(p) for p in trnascan_gffs],
        "output_fasta": str(output_fasta),
        "flank_bp": flank_bp,
        "ncbi_included_features": dict(ncbi_included_counts),
        "ncbi_excluded_lncrna_features": excluded_lncrna_count,
        "trnascan_parsed_trna_loci": len(trnascan_features),
        "trnascan_gff_feature_counts": trnascan_counts,
        "candidate_sequences_before_dedup": len(candidates),
        "unique_sequences": len(sorted_records),
        "unique_sequences_by_category": dict(unique_category_counts),
        "total_bp": total_bp,
    }

    if summary_json is not None:
        summary_json.parent.mkdir(parents=True, exist_ok=True)
        with summary_json.open("w", encoding="utf-8") as json_handle:
            json.dump(summary, json_handle, indent=2, sort_keys=True)
            json_handle.write("\n")

    logger.info(
        f"Built pure structural RNA reference {output_fasta}: "
        f"{len(candidates)} candidate(s) -> {len(sorted_records)} unique sequence(s) "
        f"({total_bp:,} bp; excluded {excluded_lncrna_count} lncRNA feature(s))"
    )
    return summary


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Build pure structural RNA FASTA (tRNA+CCA+flanks, rRNA/snRNA/snoRNA+flanks; no lncRNA)."
    )
    parser.add_argument(
        "--genome-fasta",
        type=Path,
        default=DEFAULT_GENOME_FASTA,
        help=f"Genome FASTA matching GFF contig names (default: {DEFAULT_GENOME_FASTA})",
    )
    parser.add_argument(
        "--ncbi-gff",
        type=Path,
        default=DEFAULT_NCBI_GFF,
        help=f"NCBI GFF3 annotation file (default: {DEFAULT_NCBI_GFF})",
    )
    parser.add_argument(
        "--trnascan-gff",
        nargs="+",
        type=Path,
        default=DEFAULT_TRNASCAN_GFFS,
        help="One or more tRNAscan-SE GFF3 files (nuclear and/or mitochondrial)",
    )
    parser.add_argument(
        "--flank-bp",
        type=int,
        default=20,
        help="Flanking genomic bases on both ends of structural RNA loci (default: 20)",
    )
    parser.add_argument(
        "--output-fasta",
        type=Path,
        default=DEFAULT_OUTPUT_FASTA,
        help=f"Output FASTA path (default: {DEFAULT_OUTPUT_FASTA})",
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=None,
        help=f"Optional JSON summary path (default when using default output: {DEFAULT_SUMMARY_JSON})",
    )
    return parser.parse_args()


def main() -> None:
    """CLI entry point."""
    args = parse_args()
    summary_json = args.summary_json
    if summary_json is None and args.output_fasta.resolve() == DEFAULT_OUTPUT_FASTA.resolve():
        summary_json = DEFAULT_SUMMARY_JSON

    build_structural_rna_reference(
        genome_fasta=args.genome_fasta,
        ncbi_gff=args.ncbi_gff,
        trnascan_gffs=args.trnascan_gff,
        output_fasta=args.output_fasta,
        flank_bp=args.flank_bp,
        summary_json=summary_json,
    )


if __name__ == "__main__":
    main()
