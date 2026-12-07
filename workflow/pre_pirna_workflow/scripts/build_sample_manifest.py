#!/usr/bin/env python3
"""Build a unified 202-sample cross-omics manifest and WT pilot samplesheets.

Reconciles sample identifiers across:
- ``data/raw/piRNA_sample_info.xlsx`` (parsed via stdlib zipfile/ElementTree)
- ``workflow/smrna_pirna_workflow_20261129/samplesheet.csv``
- ``workflow/TEcount_workflow_20261127/samplesheet_s3.csv``
- Existing ``structure_rna_filtered/{sample}.fq.gz`` files
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
import zipfile

LOGGER = logging.getLogger("build_sample_manifest")

_XML_NS = {"main": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
_REL_ATTR = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"

# Known cross-omics sample aliases where completed RNA-seq runs retained historical names.
SMRNA_TO_RNA_ALIAS = {
    "WT_rep1": "control",
    "Mi-2": "M2",
}

# Explicit smRNA sample -> seq_id overrides for edge cases with typos or multiple rows.
SMRNA_TO_SEQ_ID_OVERRIDE = {
    "WT_rep1": "Control1",
    "WT_rep13": "G073-2",
    "DHX15": "DHX15",
    "RNPS1": "RNPS1",
    "SUGP1": "SUGP1",
    "Mi-2": "Mi-2",
    "FBXL14-E": "F397-49",
    "FBXL14-M": "F423-50",
    "BmACh2": "F544-18",
    "Ag03": "F397-33",
    "DDx43": "F544-5",
}

_SEQ_ID_RE = re.compile(r"\b([FG]\d{3}-\d+)\b")


def _clean_cell_text(raw: str) -> str:
    text = raw.strip()
    if text.startswith('{"text":'):
        try:
            parsed = json.loads(text)
            if isinstance(parsed, dict) and "text" in parsed:
                return str(parsed["text"]).strip()
        except json.JSONDecodeError:
            pass
    return text


def read_xlsx_sheet_records(xlsx_path: Path, sheet_name: str) -> list[dict[str, str]]:
    """Parse an Excel worksheet into dict records using Python stdlib only."""
    if not xlsx_path.is_file():
        raise FileNotFoundError(f"Excel metadata file not found: {xlsx_path}")

    with zipfile.ZipFile(xlsx_path) as zf:
        shared_strings: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sst_root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sst_root.findall("main:si", _XML_NS):
                shared_strings.append("".join(t.text or "" for t in si.findall(".//main:t", _XML_NS)))

        wb_root = ET.fromstring(zf.read("xl/workbook.xml"))
        rels_root = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels_root}

        target_path: str | None = None
        for sh in wb_root.findall(".//main:sheet", _XML_NS):
            if sh.attrib.get("name") == sheet_name:
                rid = sh.attrib[_REL_ATTR]
                target_path = "xl/" + rid_to_target[rid].lstrip("/")
                break
        if target_path is None:
            raise ValueError(f"Sheet {sheet_name!r} not found in {xlsx_path}")

        sheet_root = ET.fromstring(zf.read(target_path))
        raw_rows: list[dict[str, str]] = []
        for row in sheet_root.findall(".//main:sheetData/main:row", _XML_NS):
            row_vals: dict[str, str] = {}
            for cell in row.findall("main:c", _XML_NS):
                ref = cell.attrib.get("r", "")
                col = "".join(ch for ch in ref if ch.isalpha())
                cell_type = cell.attrib.get("t", "")
                v_el = cell.find("main:v", _XML_NS)
                if v_el is None:
                    is_el = cell.find("main:is", _XML_NS)
                    raw_val = (
                        "".join(t.text or "" for t in is_el.findall(".//main:t", _XML_NS))
                        if is_el is not None
                        else ""
                    )
                elif cell_type == "s":
                    raw_val = shared_strings[int(v_el.text or "0")]
                else:
                    raw_val = v_el.text or ""
                row_vals[col] = _clean_cell_text(raw_val)
            if any(row_vals.values()):
                raw_rows.append(row_vals)

    if not raw_rows:
        raise ValueError(f"Sheet {sheet_name!r} is empty in {xlsx_path}")

    header = raw_rows[0]
    records: list[dict[str, str]] = []
    for row_vals in raw_rows[1:]:
        rec = {header[col]: row_vals.get(col, "") for col in header if header[col]}
        if any(rec.values()):
            records.append(rec)
    return records


def _extract_seq_id_from_rna_row(rna_row: dict[str, str]) -> str | None:
    """Extract F/G sequencing ID from an RNA-seq FASTQ URI or path if present."""
    for field in ("fastq_1", "fastq_2", "bam"):
        val = (rna_row.get(field) or "").strip()
        match = _SEQ_ID_RE.search(val)
        if match:
            return match.group(1)
    return None


def _match_excel_row(
    smrna_sample: str,
    rna_row: dict[str, str],
    by_seq_id: dict[str, dict[str, str]],
    by_plot_id: dict[str, list[dict[str, str]]],
    by_lower_key: dict[str, list[dict[str, str]]],
) -> dict[str, str]:
    """Match a sample deterministically to its Excel metadata record."""
    if smrna_sample in SMRNA_TO_SEQ_ID_OVERRIDE:
        seq_id = SMRNA_TO_SEQ_ID_OVERRIDE[smrna_sample]
        if seq_id not in by_seq_id:
            raise KeyError(f"Override seq_id {seq_id!r} for {smrna_sample!r} not found in Excel.")
        return by_seq_id[seq_id]

    rna_seq_id = _extract_seq_id_from_rna_row(rna_row)
    if rna_seq_id and rna_seq_id in by_seq_id:
        return by_seq_id[rna_seq_id]

    candidates = by_plot_id.get(smrna_sample, [])
    if len(candidates) == 1:
        return candidates[0]

    lower_candidates = by_lower_key.get(smrna_sample.lower(), [])
    if len(lower_candidates) == 1:
        return lower_candidates[0]

    raise ValueError(
        f"Unable to unambiguously match sample {smrna_sample!r} "
        f"(rna_seq_id={rna_seq_id!r}, candidates={len(candidates)}, lower={len(lower_candidates)})"
    )


def build_manifests(
    xlsx_path: Path,
    smrna_samplesheet: Path,
    rna_samplesheet: Path,
    filtered_smrna_dir: Path,
    tecount_results_dir: Path,
    manifest_out: Path,
    wt_samplesheet_out: Path,
    smoke_samplesheet_out: Path,
    smoke_sample: str = "WT_rep9",
    verify_fastq_exists: bool = True,
    ko_samplesheet_out: Path | None = None,
    gate_samplesheet_out: Path | None = None,
    gate_samples: list[str] | None = None,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Generate the 202-sample paired manifest and WT pilot samplesheets."""
    with smrna_samplesheet.open("r", encoding="utf-8", newline="") as fh:
        sm_rows = list(csv.DictReader(fh))
    with rna_samplesheet.open("r", encoding="utf-8", newline="") as fh:
        rna_rows = list(csv.DictReader(fh))

    sm_by_name = {r["sample"].strip(): r for r in sm_rows}
    rna_by_name = {r["sample"].strip(): r for r in rna_rows}

    if len(sm_by_name) != len(sm_rows) or len(rna_by_name) != len(rna_rows):
        raise ValueError("Duplicate sample names detected in smRNA or RNA samplesheet.")

    xl_sm = read_xlsx_sheet_records(xlsx_path, "smRNA-seq")
    xl_rna = read_xlsx_sheet_records(xlsx_path, "RNA-seq")

    sm_by_seq_id: dict[str, dict[str, str]] = {}
    sm_by_plot_id: dict[str, list[dict[str, str]]] = {}
    sm_by_lower: dict[str, list[dict[str, str]]] = {}
    for rec in xl_sm:
        sid = rec.get("seq_id", "")
        if sid:
            sm_by_seq_id[sid] = rec
        pid = rec.get("plot_id", "")
        if pid:
            sm_by_plot_id.setdefault(pid, []).append(rec)
            sm_by_lower.setdefault(pid.lower(), []).append(rec)
        gname = rec.get("gene_name", "")
        if gname:
            sm_by_lower.setdefault(gname.lower(), []).append(rec)

    rna_by_seq_id = {rec["seq_id"]: rec for rec in xl_rna if rec.get("seq_id")}

    manifest_rows: list[dict[str, str]] = []
    wt_rows: list[dict[str, str]] = []
    matched_rna_names: set[str] = set()

    for sm_row in sm_rows:
        sm_sample = sm_row["sample"].strip()
        rna_sample = SMRNA_TO_RNA_ALIAS.get(sm_sample, sm_sample)
        if rna_sample not in rna_by_name:
            raise ValueError(
                f"smRNA sample {sm_sample!r} mapped to RNA sample {rna_sample!r}, "
                f"which is missing from {rna_samplesheet}"
            )
        matched_rna_names.add(rna_sample)
        rna_row = rna_by_name[rna_sample]

        xl_sm_rec = _match_excel_row(
            sm_sample, rna_row, sm_by_seq_id, sm_by_plot_id, sm_by_lower
        )
        seq_id = xl_sm_rec.get("seq_id", "")
        xl_rna_rec = rna_by_seq_id.get(seq_id, {})

        cell_type = xl_sm_rec.get("cell type", "") or xl_rna_rec.get("cell type", "")
        if cell_type not in {"E", "M"}:
            raise ValueError(f"Unexpected cell_type {cell_type!r} for sample {sm_sample!r}")

        is_wt = sm_sample.startswith("WT_rep")
        filtered_fq = filtered_smrna_dir / f"{sm_sample}.fq.gz"
        if verify_fastq_exists and not filtered_fq.is_file():
            raise FileNotFoundError(f"Filtered smRNA FASTQ missing on disk: {filtered_fq}")

        expected_bam = tecount_results_dir / "STAR" / rna_sample / "Aligned.out.bam"

        manifest_rec = {
            "sample_id": sm_sample,
            "smrna_sample": sm_sample,
            "rna_sample": rna_sample,
            "seq_id": seq_id,
            "silkbase_id": xl_sm_rec.get("silkbase_id", "") or xl_rna_rec.get("silkbase_id", ""),
            "gene_name": xl_sm_rec.get("gene_name", "") or xl_rna_rec.get("gene_name", ""),
            "cell_type": cell_type,
            "smrna_batch": xl_sm_rec.get("Batch", ""),
            "rna_batch": xl_rna_rec.get("Batch", ""),
            "is_wt": "true" if is_wt else "false",
            "smrna_filtered_fastq": str(filtered_fq.resolve() if verify_fastq_exists else filtered_fq),
            "rna_bam_expected": str(expected_bam),
        }
        manifest_rows.append(manifest_rec)

        if is_wt:
            pool_names = f"WT_all_pooled;WT_{cell_type}_pooled"
            wt_rows.append(
                {
                    "sample": sm_sample,
                    "fastq": manifest_rec["smrna_filtered_fastq"],
                    "cell_type": cell_type,
                    "batch": manifest_rec["smrna_batch"],
                    "is_wt": "true",
                    "pools": pool_names,
                }
            )

    unmatched_rna = sorted(set(rna_by_name) - matched_rna_names)
    if unmatched_rna:
        raise ValueError(f"RNA samples not paired to any smRNA sample: {unmatched_rna}")

    manifest_out.parent.mkdir(parents=True, exist_ok=True)
    manifest_fields = [
        "sample_id",
        "smrna_sample",
        "rna_sample",
        "seq_id",
        "silkbase_id",
        "gene_name",
        "cell_type",
        "smrna_batch",
        "rna_batch",
        "is_wt",
        "smrna_filtered_fastq",
        "rna_bam_expected",
    ]
    with manifest_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=manifest_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest_rows)

    wt_fields = ["sample", "fastq", "cell_type", "batch", "is_wt", "pools"]
    wt_rows.sort(
        key=lambda r: (
            int(r["sample"].replace("WT_rep", "")) if r["sample"].replace("WT_rep", "").isdigit() else 999,
            r["sample"],
        )
    )
    wt_samplesheet_out.parent.mkdir(parents=True, exist_ok=True)
    with wt_samplesheet_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=wt_fields)
        writer.writeheader()
        writer.writerows(wt_rows)

    smoke_candidates = [r for r in wt_rows if r["sample"] == smoke_sample]
    if not smoke_candidates:
        raise ValueError(f"Smoke test sample {smoke_sample!r} not found in WT rows.")
    smoke_row = dict(smoke_candidates[0])
    smoke_row["pools"] = ""
    smoke_samplesheet_out.parent.mkdir(parents=True, exist_ok=True)
    with smoke_samplesheet_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=wt_fields)
        writer.writeheader()
        writer.writerow(smoke_row)

    ko_rows = [
        {
            "sample": r["smrna_sample"],
            "fastq": r["smrna_filtered_fastq"],
            "cell_type": r["cell_type"],
            "batch": r["smrna_batch"],
            "is_wt": "false",
            "pools": "",
        }
        for r in manifest_rows
        if r["is_wt"] == "false"
    ]
    ko_rows.sort(key=lambda r: r["sample"].lower())

    if ko_samplesheet_out is not None:
        ko_samplesheet_out.parent.mkdir(parents=True, exist_ok=True)
        with ko_samplesheet_out.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=wt_fields)
            writer.writeheader()
            writer.writerows(ko_rows)

    if gate_samplesheet_out is not None:
        requested = gate_samples or ["Siwi", "Ag03", "Vasa"]
        ko_by_name = {r["sample"]: r for r in ko_rows}
        missing = [s for s in requested if s not in ko_by_name]
        if missing:
            raise ValueError(f"Gate KO samples not found in manifest: {missing}")
        gate_samplesheet_out.parent.mkdir(parents=True, exist_ok=True)
        with gate_samplesheet_out.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=wt_fields)
            writer.writeheader()
            for s in requested:
                writer.writerow(ko_by_name[s])

    LOGGER.info(
        "Built manifest with %d paired samples (WT=%d: E=%d, M=%d; KO=%d).",
        len(manifest_rows),
        len(wt_rows),
        sum(1 for r in wt_rows if r["cell_type"] == "E"),
        sum(1 for r in wt_rows if r["cell_type"] == "M"),
        len(ko_rows),
    )
    return manifest_rows, wt_rows


def build_arg_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Build 202-sample paired smRNA/RNA manifest and WT pilot samplesheets."
    )
    parser.add_argument(
        "--xlsx",
        type=Path,
        default=Path("data/raw/piRNA_sample_info.xlsx"),
        help="Path to piRNA_sample_info.xlsx.",
    )
    parser.add_argument(
        "--smrna-samplesheet",
        type=Path,
        default=Path("workflow/smrna_pirna_workflow_20261129/samplesheet.csv"),
        help="Path to smRNA-seq samplesheet CSV.",
    )
    parser.add_argument(
        "--rna-samplesheet",
        type=Path,
        default=Path("workflow/TEcount_workflow_20261127/samplesheet_s3.csv"),
        help="Path to TEcount RNA-seq samplesheet CSV.",
    )
    parser.add_argument(
        "--filtered-smrna-dir",
        type=Path,
        default=Path("workflow/smrna_pirna_workflow_20261129/results/structure_rna_filtered"),
        help="Directory containing structure_rna_filtered/{sample}.fq.gz.",
    )
    parser.add_argument(
        "--tecount-results-dir",
        type=Path,
        default=Path("workflow/TEcount_workflow_20261127/results"),
        help="Directory containing STAR/{rna_sample}/Aligned.out.bam.",
    )
    parser.add_argument(
        "--manifest-out",
        type=Path,
        default=Path("data/processed/pre_pirna_wt_20261201/sample_manifest_202.tsv"),
        help="Output 202-sample manifest TSV path.",
    )
    parser.add_argument(
        "--wt-samplesheet-out",
        type=Path,
        default=Path("workflow/pre_pirna_workflow_20261201/samplesheet_wt.csv"),
        help="Output 12-WT pilot samplesheet CSV path.",
    )
    parser.add_argument(
        "--smoke-samplesheet-out",
        type=Path,
        default=Path("workflow/pre_pirna_workflow_20261201/samplesheet_smoke.csv"),
        help="Output single-sample smoke test CSV path.",
    )
    parser.add_argument(
        "--smoke-sample",
        default="WT_rep9",
        help="WT sample to place in smoke test CSV (default: WT_rep9).",
    )
    parser.add_argument(
        "--ko-samplesheet-out",
        type=Path,
        default=None,
        help="Optional output 190-KO samplesheet CSV path.",
    )
    parser.add_argument(
        "--gate-samplesheet-out",
        type=Path,
        default=None,
        help="Optional output KO mini-gate samplesheet CSV path.",
    )
    parser.add_argument(
        "--gate-samples",
        default="Siwi,Ag03,Vasa",
        help="Comma-separated KO sample names for mini-gate (default: Siwi,Ag03,Vasa).",
    )
    parser.add_argument(
        "--no-verify-fastq",
        action="store_true",
        help="Skip on-disk existence check for filtered smRNA FASTQ files.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )
    args = build_arg_parser().parse_args(argv)
    gate_list = [s.strip() for s in args.gate_samples.split(",") if s.strip()]
    build_manifests(
        xlsx_path=args.xlsx,
        smrna_samplesheet=args.smrna_samplesheet,
        rna_samplesheet=args.rna_samplesheet,
        filtered_smrna_dir=args.filtered_smrna_dir,
        tecount_results_dir=args.tecount_results_dir,
        manifest_out=args.manifest_out,
        wt_samplesheet_out=args.wt_samplesheet_out,
        smoke_samplesheet_out=args.smoke_samplesheet_out,
        smoke_sample=args.smoke_sample,
        verify_fastq_exists=not args.no_verify_fastq,
        ko_samplesheet_out=args.ko_samplesheet_out,
        gate_samplesheet_out=args.gate_samplesheet_out,
        gate_samples=gate_list,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
