"""Aggregate per-sample TE RPM tables into cohort matrices and fold-change tables."""

import argparse
from pathlib import Path

from loguru import logger
import numpy as np
import pandas as pd

from bm_pirna.smrna_seq.transposon_rpm import (
    aggregate_rpm_by_class,
    average_rpm_across_replicates,
    calculate_fold_change,
    group_samples_by_base_name,
    load_te_class,
)


def extract_sample_name(path: Path) -> str:
    """Recover exact sample name from `<sample>.te_rpm.tsv`."""
    suffix = ".te_rpm.tsv"
    if path.name.endswith(suffix):
        return path.name[: -len(suffix)]
    return path.stem


def parse_sample_map_pairs(sample_map_file: Path) -> list[tuple[str, str]]:
    """Load and expand comparison pairs from sample_map.csv.

    Supports semicolon-separated Control_sample entries (e.g. `control;p200`),
    deduplicating expanded `(control, treated)` pairs while preserving order.
    """
    df = pd.read_csv(sample_map_file)
    required = {"Control_sample", "Treated_sample"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required column(s) in {sample_map_file}: {sorted(missing)}")

    pairs: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for row_idx, row in df.iterrows():
        raw_ctrl = row["Control_sample"]
        raw_treat = row["Treated_sample"]
        if pd.isna(raw_ctrl) or pd.isna(raw_treat):
            raise ValueError(f"Row {row_idx + 1} in {sample_map_file} has missing group name")

        controls = [part.strip() for part in str(raw_ctrl).split(";")]
        treated_parts = [part.strip() for part in str(raw_treat).split(";")]
        if any(not c for c in controls) or len(treated_parts) != 1 or not treated_parts[0]:
            raise ValueError(
                f"Invalid Control_sample/Treated_sample in {sample_map_file} row {row_idx + 1}"
            )
        treated = treated_parts[0]
        for control in controls:
            pair = (control, treated)
            if pair not in seen:
                seen.add(pair)
                pairs.append(pair)
    return pairs


def load_sample_te_tables(
    input_files: list[Path],
) -> tuple[list[str], dict[str, dict[str, float]], dict[str, dict[str, float]]]:
    """Read per-sample `<sample>.te_rpm.tsv` files into sorted count/RPM dicts."""
    by_sample: dict[str, Path] = {}
    for path in input_files:
        if not path.is_file():
            raise FileNotFoundError(f"Per-sample TE RPM file not found: {path}")
        sample = extract_sample_name(path)
        if sample in by_sample:
            raise ValueError(f"Duplicate sample '{sample}' in TE RPM inputs")
        by_sample[sample] = path

    sorted_samples = sorted(by_sample)
    sample_counts: dict[str, dict[str, float]] = {}
    sample_rpm: dict[str, dict[str, float]] = {}

    for sample in sorted_samples:
        df = pd.read_csv(by_sample[sample], sep="\t")
        required = {"transposon_ID", "count", "rpm"}
        if not required.issubset(df.columns):
            raise ValueError(
                f"Missing required column(s) in {by_sample[sample]}: {sorted(required)}"
            )
        counts: dict[str, float] = {}
        rpm: dict[str, float] = {}
        for _, row in df.iterrows():
            te_id = str(row["transposon_ID"])
            counts[te_id] = float(row["count"])
            rpm[te_id] = float(row["rpm"])
        sample_counts[sample] = counts
        sample_rpm[sample] = rpm

    return sorted_samples, sample_counts, sample_rpm


def aggregate_cohort_outputs(
    input_files: list[Path],
    output_dir: Path,
    te_class_file: Path | None = None,
    sample_map_file: Path | None = None,
    pseudocount: float = 0.01,
) -> None:
    """Aggregate TE matrices, class-level RPM tables, and pairwise fold changes."""
    output_dir.mkdir(parents=True, exist_ok=True)
    sorted_samples, sample_counts, sample_rpm = load_sample_te_tables(input_files)

    all_tes = sorted(set().union(*(rpm.keys() for rpm in sample_rpm.values())))

    rpm_data = {"transposon_ID": all_tes}
    count_data = {"transposon_ID": all_tes}
    for sample in sorted_samples:
        rpm_data[sample] = [sample_rpm[sample].get(te, 0.0) for te in all_tes]
        count_data[sample] = [sample_counts[sample].get(te, 0.0) for te in all_tes]

    pd.DataFrame(rpm_data).to_csv(output_dir / "transposon_rpm_matrix.tsv", sep="\t", index=False)
    pd.DataFrame(count_data).to_csv(
        output_dir / "transposon_count_matrix.tsv", sep="\t", index=False
    )

    if te_class_file is not None:
        if not te_class_file.is_file():
            raise FileNotFoundError(f"TE class CSV not found: {te_class_file}")
        te_class_map = load_te_class(te_class_file)
        if all_tes:
            top_class_df, sub_class_df = aggregate_rpm_by_class(sample_rpm, te_class_map)
        else:
            empty_cols = ["te_class"] + sorted_samples
            top_class_df = pd.DataFrame(columns=empty_cols)
            sub_class_df = pd.DataFrame(columns=empty_cols)
        top_class_df.to_csv(output_dir / "te_top_class_rpm_matrix.tsv", sep="\t", index=False)
        sub_class_df.to_csv(output_dir / "te_sub_class_rpm_matrix.tsv", sep="\t", index=False)

    if sample_map_file is not None:
        if not sample_map_file.is_file():
            raise FileNotFoundError(f"Sample map CSV not found: {sample_map_file}")
        comparisons = parse_sample_map_pairs(sample_map_file)
        sample_groups = group_samples_by_base_name(sorted_samples)
        averaged_rpm = average_rpm_across_replicates(sample_rpm, sample_groups)

        fc_columns = [
            "transposon_ID",
            "control",
            "treated",
            "control_rpm",
            "treated_rpm",
            "fold_change",
            "log2_fold_change",
        ]
        fc_results: list[dict] = []
        for control_name, treated_name in comparisons:
            control_rpm_data = averaged_rpm.get(control_name)
            treated_rpm_data = averaged_rpm.get(treated_name)
            if control_rpm_data is None:
                logger.warning(f"Control group not found for fold change: {control_name}")
                continue
            if treated_rpm_data is None:
                logger.warning(f"Treated group not found for fold change: {treated_name}")
                continue

            fc = calculate_fold_change(
                control_rpm_data,
                treated_rpm_data,
                pseudocount=pseudocount,
            )
            for te_id in sorted(fc):
                fold_change = fc[te_id]
                fc_results.append(
                    {
                        "transposon_ID": te_id,
                        "control": control_name,
                        "treated": treated_name,
                        "control_rpm": control_rpm_data.get(te_id, 0.0),
                        "treated_rpm": treated_rpm_data.get(te_id, 0.0),
                        "fold_change": fold_change,
                        "log2_fold_change": float(np.log2(fold_change))
                        if fold_change > 0
                        else 0.0,
                    }
                )

        fc_df = pd.DataFrame(fc_results, columns=fc_columns)
        fc_df.to_csv(output_dir / "transposon_fold_change.tsv", sep="\t", index=False)

        for control_name, treated_name in comparisons:
            comp_df = fc_df[
                (fc_df["control"] == control_name) & (fc_df["treated"] == treated_name)
            ].copy()
            if comp_df.empty:
                continue
            comp_df = comp_df.sort_values("fold_change", ascending=False)
            comp_df.to_csv(
                output_dir / f"fc_{treated_name}_vs_{control_name}.tsv",
                sep="\t",
                index=False,
            )

    logger.info(
        f"Aggregated TE RPM outputs for {len(sorted_samples)} sample(s) "
        f"({len(all_tes)} TEs) into {output_dir}"
    )


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Aggregate per-sample TE RPM tables into cohort matrices and fold changes."
    )
    parser.add_argument(
        "--inputs",
        nargs="+",
        required=True,
        type=Path,
        help="Input per-sample <sample>.te_rpm.tsv files",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        type=Path,
        help="Output directory for aggregated matrices",
    )
    parser.add_argument("--te-class", type=Path, default=None, help="Optional TE class CSV")
    parser.add_argument("--sample-map", type=Path, default=None, help="Optional sample_map CSV")
    parser.add_argument(
        "--pseudocount",
        type=float,
        default=0.01,
        help="Pseudocount for fold-change calculation (default: 0.01)",
    )
    return parser.parse_args()


def main() -> None:
    """Aggregate per-sample TE RPM outputs."""
    args = parse_args()
    aggregate_cohort_outputs(
        input_files=args.inputs,
        output_dir=args.output_dir,
        te_class_file=args.te_class,
        sample_map_file=args.sample_map,
        pseudocount=args.pseudocount,
    )


if __name__ == "__main__":
    main()
