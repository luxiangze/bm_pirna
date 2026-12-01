"""Unit tests for smrna_pirna_workflow helper scripts."""

import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "workflow" / "smrna_pirna_workflow" / "scripts"
BUILD_REF_DIR = REPO_ROOT / "scripts" / "smRNA-seq"
for extra_dir in (SCRIPTS_DIR, BUILD_REF_DIR):
    if str(extra_dir) not in sys.path:
        sys.path.insert(0, str(extra_dir))

import aggregate_transposon_rpm  # noqa: E402
import bowtie_filter_sample  # noqa: E402
import build_structural_rna_reference  # noqa: E402
import count_genome_mapped  # noqa: E402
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


class TestStructuralRnaReferenceAndFiltering(unittest.TestCase):
    """Integration tests for pure structural RNA builder, Bowtie2 filter, and genome counting."""

    def test_build_structural_rna_reference_splices_cca_flanks_and_excludes_lncrna(self) -> None:
        """Builder splices tRNA introns in 5'->3' order, adds CCA/5'-G/flanks, and drops lncRNA."""
        # Construct synthetic chr1 with:
        # 1) minus-strand intron-containing Gln tRNA near position 5 (tests 5' flank clamping)
        # 2) plus-strand His tRNA + downstream rRNA with 3' overhang
        # 3) lnc_RNA that must be ignored
        exon1_seq = "GGGGATATAGCTCAGTGGTAGAGCATTCGACTGC"  # 34 nt 5' half
        intron_seq = "TTTTTTTTTT"  # 10 nt intron
        exon2_seq = "GGGTAGAGGCTCGGGTTCGATTCCCGGTACGGGAA"  # 35 nt 3' half
        mature_trna = exon1_seq + exon2_seq

        his_seq = "GCCGTGATCGTATAGTGGTTAGTACTCTGCGTTGTGGCCGCAGCAACCTCGGTTCGAATCCGAGTCACGGCA"
        rrna_seq = "ACTCTCAGCGGTGGATCACTCGGCTCGTGCGTCGATGAAGAACGCAGCCAGCTGCGTGTTTAAATGTGAACTGCAGGACACATCGAGC"
        lncrna_seq = "AACCTTGGCCAAGGTTAACCGGTTAACCTTGGCCAAGGTT"

        rc = build_structural_rna_reference.reverse_complement
        chr1_minus_trna_block = rc(exon2_seq) + rc(intron_seq) + rc(exon1_seq)
        # Prefix 4 bp to verify left-flank clamping (1..4 instead of negative coordinate),
        # pad spacers, then place His tRNA, rRNA, and lncRNA.
        prefix = "ACGT"
        trna_minus_start = len(prefix) + 1
        trna_minus_end = trna_minus_start + len(chr1_minus_trna_block) - 1
        ex2_start = trna_minus_start
        ex2_end = ex2_start + len(exon2_seq) - 1
        ex1_start = ex2_end + len(intron_seq) + 1
        ex1_end = trna_minus_end

        spacer1 = "CCCCCCCCCCCCCCCCCCCCCCCCC"
        his_start = trna_minus_end + len(spacer1) + 1
        his_end = his_start + len(his_seq) - 1

        spacer2 = "GGGGGGGGGGGGGGGGGGGGGGGGG"
        rrna_start = his_end + len(spacer2) + 1
        rrna_end = rrna_start + len(rrna_seq) - 1
        rrna_3p_flank = "GCTAAAAAAAAAAAAAAAAAAAAAAA"

        lnc_start = rrna_end + len(rrna_3p_flank) + 1
        lnc_end = lnc_start + len(lncrna_seq) - 1

        chr1 = (
            prefix
            + chr1_minus_trna_block
            + spacer1
            + his_seq
            + spacer2
            + rrna_seq
            + rrna_3p_flank
            + lncrna_seq
            + "TTTT"
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            genome_fa = tmp / "genome.fa"
            genome_fa.write_text(f">chr1\n{chr1}\n")

            ncbi_gff = tmp / "ncbi.gff"
            ncbi_gff.write_text(
                "##gff-version 3\n"
                f"chr1\tRefSeq\trRNA\t{rrna_start}\t{rrna_end}\t.\t+\t.\tID=rrna1;product=5.8S\n"
                f"chr1\tRefSeq\texon\t{rrna_start}\t{rrna_end}\t.\t+\t.\tID=ex_rrna1;Parent=rrna1\n"
                f"chr1\tRefSeq\tlnc_RNA\t{lnc_start}\t{lnc_end}\t.\t+\t.\tID=lnc1;product=test_lnc\n"
                f"chr1\tRefSeq\texon\t{lnc_start}\t{lnc_end}\t.\t+\t.\tID=ex_lnc1;Parent=lnc1\n"
            )

            tscan_gff = tmp / "tscan.gff"
            tscan_gff.write_text(
                "##gff-version 3\n"
                f"chr1\ttRNAscan-SE\ttRNA\t{trna_minus_start}\t{trna_minus_end}\t80.0\t-\t.\tID=chr1.trna1;isotype=Gln;anticodon=CTG\n"
                f"chr1\ttRNAscan-SE\texon\t{ex1_start}\t{ex1_end}\t.\t-\t.\tID=chr1.trna1.ex1;Parent=chr1.trna1\n"
                f"chr1\ttRNAscan-SE\texon\t{ex2_start}\t{ex2_end}\t.\t-\t.\tID=chr1.trna1.ex2;Parent=chr1.trna1\n"
                f"chr1\ttRNAscan-SE\ttRNA\t{his_start}\t{his_end}\t75.0\t+\t.\tID=chr1.trna2;isotype=His;anticodon=GTG\n"
                f"chr1\ttRNAscan-SE\texon\t{his_start}\t{his_end}\t.\t+\t.\tID=chr1.trna2.ex1;Parent=chr1.trna2\n"
            )

            out_fa = tmp / "pure_struct.fa"
            summary_json = tmp / "summary.json"
            summary = build_structural_rna_reference.build_structural_rna_reference(
                genome_fasta=genome_fa,
                ncbi_gff=ncbi_gff,
                trnascan_gffs=[tscan_gff],
                output_fasta=out_fa,
                flank_bp=20,
                summary_json=summary_json,
            )

            self.assertEqual(summary["ncbi_excluded_lncrna_features"], 1)
            self.assertTrue(summary_json.is_file())
            seqs = {
                line.strip()
                for line in out_fa.read_text().splitlines()
                if line and not line.startswith(">")
            }
            self.assertIn(f"{mature_trna}CCA", seqs)
            self.assertIn(f"G{his_seq}CCA", seqs)
            # Clamped left flank includes the 4-bp prefix at start of chr1 plus intronic unspliced body.
            expected_flanked_trna = rc(prefix + chr1_minus_trna_block + spacer1[:20])
            self.assertIn(expected_flanked_trna, seqs)
            self.assertTrue(any(f"{rrna_seq}GCT" in s for s in seqs))
            self.assertFalse(any(lncrna_seq in s for s in seqs))
            self.assertNotIn("lnc", out_fa.read_text().lower())

    def test_bowtie2_structural_filter_removes_indel_and_cca_trf_keeps_pirna(self) -> None:
        """Bowtie2 --end-to-end excludes 1-bp-deleted 5'-tRF and 3'-CCA tRF while keeping 27-nt 1U piRNA."""
        # Realistic 5'-tRF (with T19 RT deletion), 3'-tRF with CCA, and unrelated 27-nt 1U piRNA.
        mature_trna = "GGGGATATAGCTCAGTGGTAGAGCATTCGACTGCAGATCGGGGTAGAGGCTCGGGTTCGATTCCCGGTACGGGAA"
        ref_trna_cca = f"{mature_trna}CCA"
        trf_1bp_del = "GGGGATATAGCTCAGTGGAGAGCATTCGACTGC"  # missing T at pos 19
        trf_3p_cca = "GAGGCTCGGGTTCGATTCCCGGTACGGGAACCA"  # last 30nt + CCA
        genuine_pirna = "TAGCTGATCGATCGATGCTAGCTAGCA"  # 27nt 1U unrelated sequence

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            ref_fa = tmp / "struct.fa"
            ref_fa.write_text(f">trna1_CCA\n{ref_trna_cca}\n")
            idx_prefix = tmp / "struct_bt2"
            subprocess.run(
                ["bowtie2-build", "--quiet", str(ref_fa), str(idx_prefix)],
                check=True,
            )

            in_fq = tmp / "reads.fq.gz"
            reads = [
                ("del_trf", trf_1bp_del),
                ("cca_trf", trf_3p_cca),
                ("piRNA_1U", genuine_pirna),
            ]
            with gzip.open(in_fq, "wt") as handle:
                for name, seq in reads:
                    handle.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")

            out_fq = tmp / "filtered.fq.gz"
            count_tsv = tmp / "counts.tsv"
            parsed_args = bowtie_filter_sample.parse_bowtie2_args("--very-sensitive -L 15 -N 1")
            bowtie_filter_sample.validate_bowtie_index(idx_prefix, aligner="bowtie2")
            bowtie_filter_sample.run_bowtie2_filter(
                input_file=in_fq,
                index=idx_prefix,
                output_file=out_fq,
                mode="exclude",
                bowtie2_args=parsed_args,
                threads=2,
            )
            in_cnt = bowtie_filter_sample.count_reads_seqkit(in_fq)
            out_cnt = bowtie_filter_sample.count_reads_seqkit(out_fq)
            bowtie_filter_sample.write_count_tsv(count_tsv, "s1", in_cnt, out_cnt)

            self.assertEqual(in_cnt, 3)
            self.assertEqual(out_cnt, 1)
            with gzip.open(out_fq, "rt") as handle:
                kept_lines = [line.strip() for line in handle]
            self.assertEqual(kept_lines[1], genuine_pirna)
            with self.assertRaises(ValueError):
                bowtie_filter_sample.parse_bowtie2_args("--very-sensitive --local")

    def test_count_genome_mapped_reads_and_summary_parser(self) -> None:
        """Genome mapping count excludes exogenous reads from RPM denominator and handles empty FASTQ."""
        bombyx_chr = (
            "ACGTTAGCTAGCATCGATCGTAGCTAGCTGATCGATCGTAGCTAGCTAGCATCGATCG"
            "TAGCTAGCTGATCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCTGATCGATCGTA"
        )
        pirna_exact = bombyx_chr[10:37]
        pirna_1mm = bombyx_chr[40:50] + ("A" if bombyx_chr[50] != "A" else "G") + bombyx_chr[51:67]
        exogenous_myco = "GCCGACTTAGCTCAGCGGTAGAGCAGCTGGCTG"

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            genome_fa = tmp / "genome.fa"
            genome_fa.write_text(f">chr01\n{bombyx_chr}\n")
            idx_prefix = tmp / "genome_bt"
            subprocess.run(
                ["bowtie-build", "--quiet", str(genome_fa), str(idx_prefix)],
                check=True,
            )

            in_fq = tmp / "reads.fq.gz"
            with gzip.open(in_fq, "wt") as handle:
                for idx, seq in enumerate(
                    [pirna_exact, pirna_1mm, exogenous_myco, exogenous_myco], start=1
                ):
                    handle.write(f"@r{idx}\n{seq}\n+\n{'I' * len(seq)}\n")

            out_tsv = tmp / "s1.genome.filter_count.tsv"
            in_cnt, mapped_cnt = count_genome_mapped.count_genome_mapped_reads(
                sample="s1",
                input_file=in_fq,
                index=idx_prefix,
                mismatches=1,
                threads=2,
                output_file=out_tsv,
            )
            self.assertEqual((in_cnt, mapped_cnt), (4, 2))
            lines = out_tsv.read_text().splitlines()
            self.assertEqual(
                lines, ["sample\tinput_reads\tfiltered_reads\tretained_pct", "s1\t4\t2\t50.00"]
            )

            empty_fq = tmp / "empty.fq.gz"
            with gzip.open(empty_fq, "wb"):
                pass
            empty_tsv = tmp / "empty.genome.filter_count.tsv"
            self.assertEqual(
                count_genome_mapped.count_genome_mapped_reads(
                    sample="empty",
                    input_file=empty_fq,
                    index=idx_prefix,
                    mismatches=1,
                    threads=1,
                    output_file=empty_tsv,
                ),
                (0, 0),
            )
            with self.assertRaises(ValueError):
                count_genome_mapped.parse_bowtie_summary("no stats lines")


if __name__ == "__main__":
    unittest.main()
