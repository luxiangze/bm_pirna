"""Unit tests for smrna_pirna_workflow helper scripts."""

import gzip
from pathlib import Path
import sys
import tempfile
import unittest

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "workflow" / "smrna_pirna_workflow" / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import aggregate_transposon_rpm  # noqa: E402
import merge_tsv  # noqa: E402
import pirna_stats_sample  # noqa: E402
import summarize_qc  # noqa: E402


class TestSummarizeQc(unittest.TestCase):
    """Tests for summarize_qc.py."""

    def test_extract_sample_name_preserves_dots(self) -> None:
        """Dot-containing sample names should remain intact."""
        self.assertEqual(
            summarize_qc.extract_sample_name(Path("/tmp/ctrl.v1.cutadapt.json")),
            "ctrl.v1",
        )
        self.assertEqual(
            summarize_qc.extract_sample_name(Path("/tmp/plain.json")),
            "plain",
        )

    def test_summarize_multiple_json_reports(self) -> None:
        """Multiple cutadapt JSON reports should merge sorted by sample name."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            j1 = tmp / "sample.b.cutadapt.json"
            j2 = tmp / "sample_a.cutadapt.json"
            payload = (
                '{"read_counts": {"input": 100, "read1_with_adapter": 80, '
                '"filtered": {"too_short": 10, "too_long": 5}, "output": 85}, '
                '"basepair_counts": {"input": 5000, "output": 2300}}'
            )
            j1.write_text(payload)
            j2.write_text(payload)

            stats_list = [
                (summarize_qc.extract_sample_name(p), summarize_qc.parse_cutadapt_json(p))
                for p in (j1, j2)
            ]
            out_tsv = tmp / "cutadapt_summary.tsv"
            summarize_qc.write_cutadapt_summary(stats_list, out_tsv)

            lines = out_tsv.read_text().strip().splitlines()
            self.assertEqual(len(lines), 3)
            self.assertTrue(lines[1].startswith("sample.b\t100\t80\t80.0\t"))
            self.assertTrue(lines[2].startswith("sample_a\t100\t80\t80.0\t"))


class TestMergeTsv(unittest.TestCase):
    """Tests for merge_tsv.py."""

    def test_numeric_and_stable_sorting(self) -> None:
        """Numeric column sorting should order 24 before 100 while preserving sample ties."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            f1 = tmp / "b.tsv"
            f2 = tmp / "a.tsv"
            f1.write_text("sample\tlength\tcount\nb\t30\t5\nb\t24\t2\n")
            f2.write_text("sample\tlength\tcount\na\t100\t1\na\t24\t9\n")

            out = tmp / "merged.tsv"
            row_count = merge_tsv.merge_tsv_files(
                [f1, f2], out, sort_cols=[0, 1], numeric_cols={1}
            )
            self.assertEqual(row_count, 4)
            lines = out.read_text().splitlines()
            self.assertEqual(
                lines,
                [
                    "sample\tlength\tcount",
                    "a\t24\t9",
                    "a\t100\t1",
                    "b\t24\t2",
                    "b\t30\t5",
                ],
            )

    def test_stable_sort_preserves_nt_order(self) -> None:
        """Sorting on sample column alone preserves A/T/G/C order within a sample."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            f1 = tmp / "s2.tsv"
            f2 = tmp / "s1.tsv"
            f1.write_text("sample\tnucleotide\tcount\ns2\tA\t1\ns2\tT\t2\ns2\tG\t3\ns2\tC\t4\n")
            f2.write_text("sample\tnucleotide\tcount\ns1\tA\t5\ns1\tT\t6\ns1\tG\t7\ns1\tC\t8\n")

            out = tmp / "nt.tsv"
            merge_tsv.merge_tsv_files([f1, f2], out, sort_cols=[0], numeric_cols=set())
            rows = [line.split("\t")[:2] for line in out.read_text().splitlines()[1:]]
            self.assertEqual(
                rows,
                [
                    ["s1", "A"],
                    ["s1", "T"],
                    ["s1", "G"],
                    ["s1", "C"],
                    ["s2", "A"],
                    ["s2", "T"],
                    ["s2", "G"],
                    ["s2", "C"],
                ],
            )

    def test_header_mismatch_raises(self) -> None:
        """Mismatched headers must fail explicitly."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            f1 = tmp / "a.tsv"
            f2 = tmp / "b.tsv"
            f1.write_text("col1\tcol2\nx\t1\n")
            f2.write_text("col1\tother\ny\t2\n")
            with self.assertRaises(ValueError):
                merge_tsv.merge_tsv_files([f1, f2], tmp / "out.tsv", [0], set())


class TestPirnaStatsSample(unittest.TestCase):
    """Tests for pirna_stats_sample.py."""

    def test_compute_sample_stats_and_empty_fastq(self) -> None:
        """Explicit sample name, 1U/10A calculation, collapsed FASTA, and empty FASTQ."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fq = tmp / "raw_vendor.fq.gz"
            seq1 = "TCCCCCCCCACCCCCCCCCCCCCCCCC"  # 27nt, 1T, 10A
            seq2 = "ACCCCCCCCCCCCCCCCCCCCCCCCCC"  # 27nt, 1A, 10C
            with gzip.open(fq, "wt") as handle:
                for idx, seq in enumerate([seq1, seq1, seq2], start=1):
                    handle.write(f"@r{idx}\n{seq}\n+\n{'I' * len(seq)}\n")

            out_dir = tmp / "stats"
            pirna_stats_sample.compute_sample_stats("ctrl.v1", fq, out_dir)

            summary = (out_dir / "ctrl.v1.summary_stats.tsv").read_text().splitlines()
            self.assertEqual(len(summary), 2)
            fields = summary[1].split("\t")
            self.assertEqual(fields[0], "ctrl.v1")
            self.assertEqual(fields[1], "3")
            self.assertAlmostEqual(float(fields[7]), 66.67, places=2)
            self.assertAlmostEqual(float(fields[8]), 66.67, places=2)

            collapsed = (out_dir / "ctrl.v1.fa").read_text().splitlines()
            self.assertEqual(collapsed, [">1-2", seq1, ">2-1", seq2])

            empty_fq = tmp / "empty.fq.gz"
            with gzip.open(empty_fq, "wb"):
                pass
            empty_out = tmp / "empty_stats"
            pirna_stats_sample.compute_sample_stats("empty_s", empty_fq, empty_out)
            empty_summary = (empty_out / "empty_s.summary_stats.tsv").read_text().splitlines()
            self.assertEqual(empty_summary[1].split("\t")[1], "0")
            self.assertEqual((empty_out / "empty_s.fa").read_text(), "")


class TestAggregateTransposonRpm(unittest.TestCase):
    """Tests for aggregate_transposon_rpm.py."""

    def _write_sample_te(self, path: Path, rows: list[tuple[str, float, float]]) -> None:
        lines = ["transposon_ID\tcount\trpm"]
        for te_id, cnt, rpm in rows:
            lines.append(f"{te_id}\t{cnt}\t{rpm}")
        path.write_text("\n".join(lines) + "\n")

    def test_semicolon_sample_map_and_te_class(self) -> None:
        """Semicolon multi-control sample_map expands & deduplicates pairs cleanly."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            s1 = tmp / "control_rep1.te_rpm.tsv"
            s2 = tmp / "p200_rep1.te_rpm.tsv"
            s3 = tmp / "sugp1_rep1.te_rpm.tsv"
            self._write_sample_te(s1, [("bm_1000", 10.0, 100.0)])
            self._write_sample_te(s2, [("bm_1000", 5.0, 50.0)])
            self._write_sample_te(s3, [("bm_1000", 2.0, 20.0), ("bm_1001", 4.0, 40.0)])

            te_class = tmp / "te_class.csv"
            te_class.write_text("accession,prediction\nbm_1000,LTR/Gypsy\nbm_1001,LINE/CR1\n")

            sample_map = tmp / "sample_map.csv"
            sample_map.write_text(
                "Control_sample,Treated_sample\ncontrol,sugp1\ncontrol;p200,sugp1\n"
            )

            out_dir = tmp / "out"
            aggregate_transposon_rpm.aggregate_cohort_outputs(
                [s3, s1, s2],
                out_dir,
                te_class_file=te_class,
                sample_map_file=sample_map,
                pseudocount=0.01,
            )

            self.assertTrue((out_dir / "transposon_rpm_matrix.tsv").is_file())
            self.assertTrue((out_dir / "transposon_count_matrix.tsv").is_file())
            self.assertTrue((out_dir / "te_top_class_rpm_matrix.tsv").is_file())
            self.assertTrue((out_dir / "te_sub_class_rpm_matrix.tsv").is_file())
            self.assertTrue((out_dir / "fc_sugp1_vs_control.tsv").is_file())
            self.assertTrue((out_dir / "fc_sugp1_vs_p200.tsv").is_file())

            fc_lines = (out_dir / "transposon_fold_change.tsv").read_text().splitlines()
            # 2 unique comparison pairs * 2 TEs = 4 rows + header = 5 lines (deduplicated).
            self.assertEqual(len(fc_lines), 5)

    def test_empty_te_hits_and_optional_files(self) -> None:
        """Zero TE hits and omitted te_class/sample_map should not fail."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            s1 = tmp / "s1.te_rpm.tsv"
            self._write_sample_te(s1, [])

            te_class = tmp / "te_class.csv"
            te_class.write_text("accession,prediction\nbm_1000,LTR/Gypsy\n")

            out_dir = tmp / "out_empty"
            aggregate_transposon_rpm.aggregate_cohort_outputs(
                [s1], out_dir, te_class_file=te_class, sample_map_file=None
            )
            self.assertEqual(
                (out_dir / "te_top_class_rpm_matrix.tsv").read_text().strip(),
                "te_class\ts1",
            )
            self.assertFalse((out_dir / "transposon_fold_change.tsv").exists())


if __name__ == "__main__":
    unittest.main()
