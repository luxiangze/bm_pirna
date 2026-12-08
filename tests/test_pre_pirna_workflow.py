"""Unit tests for pre_pirna_workflow helper scripts and ELAND3/proTRAC contracts."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "workflow" / "pre_pirna_workflow" / "scripts"
VENDOR_DIR = Path(__file__).resolve().parents[1] / "workflow" / "pre_pirna_workflow" / "vendor"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import bowtie_to_eland3  # noqa: E402
import build_master_clusters  # noqa: E402
import build_rna_bam_manifest  # noqa: E402
import collapse_fastq  # noqa: E402
import enrich_repeatmasker_out  # noqa: E402
import integrate_precursor_mature  # noqa: E402
import parse_rna_cluster_quant  # noqa: E402
import pool_collapsed_fastas  # noqa: E402
import quantify_smrna_clusters  # noqa: E402
import reallocate_eland3  # noqa: E402
import subsample_pool_collapsed  # noqa: E402
import summarize_wt_protrac  # noqa: E402

# Matches proTRAC_2.4.3.pl L367 ELAND3 auto-detection regex.
_PROTRAC_ELAND3_COL_RE = (
    re.compile(r"^\d+$"),
    re.compile(r"^[ATGCUN]+$"),
    re.compile(r"^-?\d+(?:\.\d+)?$"),
    re.compile(r"^[ATGCUN]+$"),
    re.compile(r"^\d+$"),
    re.compile(r"^[+-]$"),
)


class PrePirnaWorkflowTests(unittest.TestCase):
    """Test core data transformations for SilkBase piRNA cluster prediction."""

    def test_enrich_repeatmasker_out(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            rm_in = tmp / "test.fa.out"
            te_csv = tmp / "bm_te_class.csv"
            rm_out = tmp / "test.classified.out"
            stats_tsv = tmp / "test.stats.tsv"

            rm_in.write_text(
                "   SW   perc perc perc  query      position in query              matching repeat          position in repeat\n"
                "score   div. del. ins.  sequence   begin    end          (left)   repeat   class/family begin   end    (left)     ID\n"
                "\n"
                "  742    3.1  0.0  2.3  Bomo_Chr1         5      135 (20666152) C bm_705   Unspecified  (1071)    872     745     1 *\n"
                "  700    4.8  1.3  2.0  Bomo_Chr1       200      380 (20666000) + bm_622   Unspecified       1    180  (4047)     2  \n"
                "  650    2.0  0.0  0.0  Bomo_Chr2        10       90 (10000000) + bm_999   Unspecified       1     81   (500)     3  \n",
                encoding="utf-8",
            )
            te_csv.write_text(
                "accession,prediction\nbm_705,LTR/Gypsy\nbm_622,LINE\n",
                encoding="utf-8",
            )

            summary = enrich_repeatmasker_out.enrich_repeatmasker_out(
                rm_in, te_csv, rm_out, stats_tsv
            )
            self.assertEqual(summary["total_rows"], 3)
            self.assertEqual(summary["classified_rows"], 2)
            self.assertEqual(summary["unknown_rows"], 1)

            lines = rm_out.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines), 6)
            self.assertEqual(lines[3].split()[10], "LTR/Gypsy")
            self.assertEqual(lines[4].split()[10], "LINE")
            self.assertEqual(lines[5].split()[10], "Unknown")

    def test_collapse_and_pool_fastas(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fq1 = tmp / "s1.fq.gz"
            fq2 = tmp / "s2.fq.gz"
            fa1 = tmp / "s1.collapsed.fa.gz"
            fa2 = tmp / "s2.collapsed.fa.gz"
            pooled = tmp / "pool.collapsed.fa.gz"

            seq_27nt = "T" + "A" * 8 + "A" + "C" * 17  # 27 nt, 1T and 10A
            seq_20nt = "GGGGGGGGGGGGGGGGGGGG"
            with gzip.open(fq1, "wt", encoding="ascii") as fh:
                for i in range(3):
                    fh.write(f"@r{i}\n{seq_27nt.replace('T', 'U')}\n+\n{'I' * 27}\n")
                fh.write(f"@r3\n{seq_20nt}\n+\n{'I' * 20}\n")
            with gzip.open(fq2, "wt", encoding="ascii") as fh:
                for i in range(2):
                    fh.write(f"@r{i}\n{seq_27nt}\n+\n{'I' * 27}\n")

            st1 = collapse_fastq.collapse_fastq(fq1, "s1", fa1)
            st2 = collapse_fastq.collapse_fastq(fq2, "s2", fa2)
            self.assertEqual(st1["input_reads"], 4)
            self.assertEqual(st1["input_24_31_reads"], 3)
            self.assertEqual(st2["input_reads"], 2)

            pool_st = pool_collapsed_fastas.pool_collapsed_fastas("pool", [fa1, fa2], pooled)
            self.assertEqual(pool_st["input_reads"], 6)
            self.assertEqual(pool_st["input_unique_seqs"], 2)
            self.assertEqual(pool_st["input_24_31_reads"], 5)

            with gzip.open(pooled, "rt", encoding="ascii") as fh:
                first_hdr = fh.readline().strip()
                first_seq = fh.readline().strip()
            self.assertEqual(first_hdr, ">s1|5")
            self.assertEqual(first_seq, seq_27nt)

    def test_bowtie_to_eland3_strand_and_reallocate_compat(self) -> None:
        # Original piRNA read starts with 5'-T and has A at position 10 (1T+10A).
        orig_read = "TGGGGGGGGACCCCCCCCCCATTTTGG"
        genomic_minus_col4 = bowtie_to_eland3.reverse_complement(orig_read)
        self.assertFalse(genomic_minus_col4.startswith("T"))

        line_plus = f"s1|12\t+\tBomo_Chr1\t99\t{orig_read}\tII\t0\t"
        e_plus, idx_p, cnt_p, slen_p, mm_p = bowtie_to_eland3.bowtie_line_to_eland3(line_plus)
        self.assertEqual((idx_p, cnt_p, slen_p, mm_p), (1, 12, len(orig_read), 0))
        cols_p = e_plus.rstrip("\n").split("\t")
        self.assertEqual(cols_p[1], "100")  # 0-based 99 -> 1-based 100
        self.assertEqual(cols_p[4], orig_read)

        line_minus = f"s2|25\t-\tBomo_Chr1\t199\t{genomic_minus_col4}\tII\t1\t5:A>G"
        e_minus, idx_m, cnt_m, slen_m, mm_m = bowtie_to_eland3.bowtie_line_to_eland3(line_minus)
        self.assertEqual((idx_m, cnt_m, slen_m, mm_m), (2, 25, len(orig_read), 1))
        cols_m = e_minus.rstrip("\n").split("\t")
        self.assertEqual(cols_m[1], "200")
        self.assertEqual(cols_m[2], genomic_minus_col4)
        self.assertEqual(cols_m[4], orig_read)  # Restored 5'->3' 1T/10A sequence!
        self.assertEqual(cols_m[6], "-")

        for cols in (cols_p, cols_m):
            for pattern, value in zip(_PROTRAC_ELAND3_COL_RE, cols[1:7]):
                self.assertRegex(value, pattern)

        # Verify real reallocate.pl accepts this ELAND3 format cleanly
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            map_path = tmp / "mini.eland3.map"
            map_path.write_text(e_plus + e_minus, encoding="utf-8")
            subprocess.run(
                [
                    "perl",
                    str(VENDOR_DIR / "reallocate.pl"),
                    str(map_path),
                    "10000",
                    "1000",
                    "b",
                    "0",
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            weighted = Path(f"{map_path}.weighted-10000-1000-b-0")
            self.assertTrue(weighted.is_file())
            weighted_lines = weighted.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(weighted_lines), 2)
            self.assertEqual(len(weighted_lines[0].split("\t")), 9)

    def test_summarize_wt_protrac_parser_and_dual_gtf(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            samplesheet = tmp / "samplesheet.csv"
            samplesheet.write_text(
                "sample,fastq,cell_type,batch,is_wt,pools\n"
                "WT_rep1,/tmp/w1.fq.gz,M,4,true,WT_all_pooled;WT_M_pooled\n"
                "WT_rep4,/tmp/w4.fq.gz,E,5,true,WT_all_pooled;WT_E_pooled\n",
                encoding="utf-8",
            )
            protrac_dir = tmp / "protrac"
            stats_dir = tmp / "stats"
            protrac_dir.mkdir()
            stats_dir.mkdir()

            for s, hits_n in (
                ("WT_rep1", 2500.0),
                ("WT_rep4", 2100.0),
                ("WT_E_pooled", 2100.0),
                ("WT_M_pooled", 2500.0),
                ("WT_all_pooled", 4600.0),
            ):
                (stats_dir / f"{s}.mapping_stats.tsv").write_text(
                    "sample\tinput_reads\tinput_unique_seqs\tinput_24_31_reads\tmapped_reads\tmapped_unique_seqs\tmapped_24_31_reads\n"
                    f"{s}\t100000\t10000\t80000\t90000\t9000\t75000\n",
                    encoding="utf-8",
                )
                extra_masc = ""
                if s in ("WT_all_pooled", "WT_M_pooled", "WT_rep1"):
                    extra_masc = (
                        "Cluster 2\tLocation: Bomo_Chr1\tCoordinates: 13767000-13780000\t"
                        "Size [bp]: 13001\tHits (absolute): 100\tHits (normalized): 1200\t"
                        "Hits (normalized) per kb: 92.3\tNormalized hits with 1T: 81.0%\t"
                        "Normalized hits with 10A: 34.0%\tNormalized hits 24-31 nt: 91.0%\t"
                        "Normalized hits on the main strand(s): 95.0%\t"
                        "Predicted directionality: mono:plus\tmasked [bp]: 0\n"
                    )
                (protrac_dir / f"{s}.results.table").write_text(
                    "Cluster 1\tLocation: Bomo_Chr2\tCoordinates: 1000-11000\t"
                    f"Size [bp]: 10001\tHits (absolute): 200\tHits (normalized): {hits_n}\t"
                    "Hits (normalized) per kb: 400.0\tNormalized hits with 1T: 79.5%\t"
                    "Normalized hits with 10A: 28.0%\tNormalized hits 24-31 nt: 92.5%\t"
                    "Normalized hits on the main strand(s): 88.2%\t"
                    "Predicted directionality: bi:plus-minus (split between 5000 and 5500)\t"
                    "masked [bp]: 4000\n"
                    f"{extra_masc}"
                    "\nTotal size of 2 predicted piRNA clusters: 23002 bp (0.01%)\n"
                    "Non identical sequences that can be assigned to clusters: 300 (3.3%)\n"
                    "Sequence reads that can be assigned to clusters: 5800 (6.4%)\n",
                    encoding="utf-8",
                )

            gene_gtf = tmp / "genes.gtf"
            gene_gtf.write_text(
                'Bomo_Chr1\t.\texon\t13766496\t13767174\t.\t+\t.\tgene_id "KWMTBOMO00474";\n'
                'Bomo_Chr2\t.\texon\t50000\t52000\t.\t-\t.\tgene_id "KWMTBOMO09999";\n',
                encoding="utf-8",
            )
            rm_out = tmp / "rm.classified.out"
            rm_out.write_text(
                "   SW   perc perc perc  query\nscore\n\n"
                "  742    3.1  0.0  2.3  Bomo_Chr2  2000  6000 (1000) + bm_1 LTR/Gypsy 1 4001 (0) 1\n",
                encoding="utf-8",
            )

            out_data = tmp / "out_data"
            out_fig = tmp / "out_fig"
            res = summarize_wt_protrac.summarize_wt_protrac(
                samplesheet, protrac_dir, stats_dir, gene_gtf, rm_out, out_data, out_fig
            )
            self.assertEqual(res["n_wt_pooled"], 2)
            self.assertTrue((out_fig / "wt_pirna_cluster_qc.png").is_file())
            self.assertTrue((out_data / "wt_cluster_qc_report.md").is_file())

            with (out_data / "wt_consensus_clusters.tsv").open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(rows), 2)
            chr1_row = next(r for r in rows if r["chrom"] == "Bomo_Chr1")
            chr2_row = next(r for r in rows if r["chrom"] == "Bomo_Chr2")
            self.assertEqual(chr1_row["overlaps_masc_locus"], "True")
            self.assertEqual(chr1_row["genomic_context"], "exonic_sense")
            self.assertEqual(chr2_row["genomic_context"], "intergenic")
            self.assertEqual(chr2_row["top_te_class"], "LTR")

            stranded_lines = [
                line
                for line in (out_data / "wt_pirna_clusters.stranded.gtf")
                .read_text(encoding="utf-8")
                .splitlines()
                if not line.startswith("#")
            ]
            # Bidirectional cluster split into armL (+) and armR (-) + mono:plus Masc cluster = 3 exons
            self.assertEqual(len(stranded_lines), 3)
            self.assertIn('parent_cluster_id "piC_WT_0002"', stranded_lines[1])

    def test_reallocate_eland3_matches_perl_reallocate(self) -> None:
        # Synthetic sorted 7-column ELAND3 hits covering:
        # - unique reads u1/u2 (Chr1 +) and u3 (Chr2 -)
        # - multi-mapper m1 (Chr1 + inside cluster vs desert)
        # - multi-mapper m2 (Chr1 + vs Chr2 -)
        # - desert multi-mapper m_desert (zero score everywhere -> uniform split)
        rows = [
            ("Bomo_Chr1", 5000, "T" + "A" * 25, 200, "T" + "A" * 25, 0, "+"),
            ("Bomo_Chr1", 5200, "T" + "C" * 25, 100, "T" + "C" * 25, 0, "+"),
            ("Bomo_Chr1", 5300, "T" + "G" * 25, 80, "T" + "G" * 25, 0, "+"),
            ("Bomo_Chr1", 6000, "T" + "T" * 25, 120, "T" + "T" * 25, 0, "+"),
            ("Bomo_Chr1", 8000, "A" + "C" * 25, 50, "A" + "C" * 25, 0, "+"),
            ("Bomo_Chr1", 50000, "T" + "A" * 25, 200, "T" + "A" * 25, 0, "+"),
            ("Bomo_Chr1", 90000, "G" * 26, 90, "G" * 26, 0, "+"),
            ("Bomo_Chr1", 120000, "G" * 26, 90, "G" * 26, 0, "+"),
            ("Bomo_Chr2", 25000, "T" + "T" * 25, 120, "T" + "T" * 25, 0, "-"),
            ("Bomo_Chr2", 25100, "C" * 26, 30, "C" * 26, 0, "-"),
            ("Bomo_Chr2", 25200, "T" + "G" * 25, 80, "T" + "G" * 25, 0, "-"),
            ("Bomo_Chr2", 80000, "G" * 26, 90, "G" * 26, 0, "+"),
        ]
        # Verify strictly sorted by (chrom, pos)
        self.assertEqual(rows, sorted(rows, key=lambda r: (r[0], r[1])))

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            in_map = tmp / "test.eland3.map"
            in_map.write_text(
                "".join("\t".join(map(str, r)) + "\n" for r in rows),
                encoding="utf-8",
            )

            subprocess.run(
                [
                    "perl",
                    str(VENDOR_DIR / "reallocate.pl"),
                    str(in_map),
                    "10000",
                    "1000",
                    "b",
                    "0",
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            perl_out = Path(f"{in_map}.weighted-10000-1000-b-0")
            py_out = tmp / "test.py.weighted.map"
            stats_tsv = tmp / "test.realloc_stats.tsv"
            stats = reallocate_eland3.reallocate_eland3(
                in_map,
                py_out,
                perimeter=10000,
                resolution=1000,
                shape="b",
                cutoff=0.0,
                stats_tsv=stats_tsv,
            )

            perl_records = [
                line.split("\t") for line in perl_out.read_text(encoding="utf-8").splitlines()
            ]
            py_records = [
                line.split("\t") for line in py_out.read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual(len(perl_records), len(py_records))
            self.assertEqual(stats["output_hits"], len(py_records))

            sum_by_seq_py: dict[str, float] = {}
            orig_by_seq: dict[str, int] = {}
            for p_rec, y_rec in zip(perl_records, py_records):
                self.assertEqual(p_rec[:8], y_rec[:8])
                perl_alloc = float(p_rec[8])
                py_alloc = float(y_rec[8])
                self.assertAlmostEqual(py_alloc, perl_alloc, places=4)
                seq = y_rec[4]
                sum_by_seq_py[seq] = sum_by_seq_py.get(seq, 0.0) + py_alloc
                orig_by_seq[seq] = int(y_rec[3])

            for seq, tot_alloc in sum_by_seq_py.items():
                self.assertAlmostEqual(tot_alloc, float(orig_by_seq[seq]), places=4)

    def test_subsample_pool_collapsed_deterministic(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fa1 = tmp / "WT_rep1.collapsed.fa.gz"
            fa2 = tmp / "WT_rep2.collapsed.fa.gz"
            out_a = tmp / "eq_a.collapsed.fa.gz"
            out_b = tmp / "eq_b.collapsed.fa.gz"

            with gzip.open(fa1, "wt", encoding="ascii") as fh:
                fh.write(">s1|100\n" + "T" + "A" * 25 + "\n")
                fh.write(">s2|50\n" + "T" + "C" * 25 + "\n")
            with gzip.open(fa2, "wt", encoding="ascii") as fh:
                fh.write(">s1|40\n" + "T" + "A" * 25 + "\n")
                fh.write(">s2|20\n" + "T" + "G" * 25 + "\n")

            st_a = subsample_pool_collapsed.subsample_and_pool_collapsed(
                "WT_eq", [fa1, fa2], out_a, reads_per_sample=50, seed=42
            )
            st_b = subsample_pool_collapsed.subsample_and_pool_collapsed(
                "WT_eq", [fa1, fa2], out_b, reads_per_sample=50, seed=42
            )
            self.assertEqual(st_a["input_reads"], 100)
            self.assertEqual(st_a, st_b)
            with (
                gzip.open(out_a, "rt", encoding="ascii") as f1,
                gzip.open(out_b, "rt", encoding="ascii") as f2,
            ):
                self.assertEqual(f1.read(), f2.read())

    def test_bidirectional_equal_split_bounds(self) -> None:
        # s1 == s2 interior case (mirrors piC_WT_0005 / 0034 / 0045)
        arms = summarize_wt_protrac.compute_bidirectional_arm_bounds(
            start=1000,
            end=5000,
            directionality="bi:minus-plus",
            split_start=3000,
            split_end=3000,
        )
        self.assertIsNotNone(arms)
        assert arms is not None
        self.assertEqual(arms[0], (1000, 3000, "-", "left_arm"))
        self.assertEqual(arms[1], (3001, 5000, "+", "right_arm"))

        # s1 == s2 == end boundary case
        arms_end = summarize_wt_protrac.compute_bidirectional_arm_bounds(
            start=1000,
            end=5000,
            directionality="bi:plus-minus",
            split_start=5000,
            split_end=5000,
        )
        self.assertIsNotNone(arms_end)
        assert arms_end is not None
        self.assertEqual(arms_end[0], (1000, 4999, "+", "left_arm"))
        self.assertEqual(arms_end[1], (5000, 5000, "-", "right_arm"))

    def test_build_master_clusters_tier1_tier2_and_qc(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            manifest = tmp / "manifest.tsv"
            manifest.write_text(
                "sample_id\tsmrna_sample\trna_sample\tseq_id\tsilkbase_id\tgene_name\tcell_type\tsmrna_batch\trna_batch\tis_wt\tsmrna_filtered_fastq\trna_bam_expected\n"
                "WT_rep1\tWT_rep1\tcontrol\tC1\t\tControl1\tM\t4\t6\ttrue\t/tmp/w1.fq.gz\t/tmp/c.bam\n"
                "WT_rep2\tWT_rep2\tWT_rep2\tC2\t\tControl2\tM\t5\t7\ttrue\t/tmp/w2.fq.gz\t/tmp/w2.bam\n"
                "WT_rep3\tWT_rep3\tWT_rep3\tC3\t\tControl3\tE\t5\t7\ttrue\t/tmp/w3.fq.gz\t/tmp/w3.bam\n"
                "KO_rep1\tKO_rep1\tKO_rep1\tK1\tKW1\tGeneA\tM\t5\t7\tfalse\t/tmp/k1.fq.gz\t/tmp/k1.bam\n",
                encoding="utf-8",
            )
            protrac_dir = tmp / "protrac"
            stats_dir = tmp / "stats"
            protrac_dir.mkdir()
            stats_dir.mkdir()

            def _cluster_line(
                num: int,
                chrom: str,
                s: int,
                e: int,
                p1u: float,
                p10a: float,
                p24: float,
                dstr: str,
            ) -> str:
                return (
                    f"Cluster {num}\tLocation: {chrom}\tCoordinates: {s}-{e}\t"
                    f"Size [bp]: {e - s + 1}\tHits (absolute): 100\tHits (normalized): 1200\t"
                    f"Hits (normalized) per kb: 120.0\tNormalized hits with 1T: {p1u}%\t"
                    f"Normalized hits with 10A: {p10a}%\tNormalized hits 24-31 nt: {p24}%\t"
                    f"Normalized hits on the main strand(s): 92.0%\t"
                    f"Predicted directionality: {dstr}\tmasked [bp]: 2000\n"
                )

            footer = (
                "\nTotal size of 2 predicted piRNA clusters: 20000 bp (0.01%)\n"
                "Non identical sequences that can be assigned to clusters: 100 (1.0%)\n"
                "Sequence reads that can be assigned to clusters: 2000 (20.0%)\n"
            )

            # WT_all_pooled: bi cluster with s1==s2 (supported by 3 WTs) + unsupported singleton (0 WTs)
            (protrac_dir / "WT_all_pooled.results.table").write_text(
                _cluster_line(
                    1,
                    "Bomo_Chr1",
                    1000,
                    9000,
                    85.0,
                    35.0,
                    96.0,
                    "bi:minus-plus (split between 4500 and 4500)",
                )
                + _cluster_line(2, "Bomo_Chr1", 80000, 88000, 80.0, 30.0, 95.0, "mono:plus")
                + footer,
                encoding="utf-8",
            )
            # WT_eqdepth_pooled: rescues a moderate-depth cluster on Bomo_Chr2 (supported by 2 WTs)
            (protrac_dir / "WT_eqdepth_pooled.results.table").write_text(
                _cluster_line(1, "Bomo_Chr2", 5000, 12000, 82.0, 32.0, 95.0, "mono:minus")
                + footer,
                encoding="utf-8",
            )
            # Individual WTs: all 3 support Chr1 bi + Chr3 rep-only bi; WT_rep1 & WT_rep2 support Chr2 eqdepth
            for idx, wt in enumerate(("WT_rep1", "WT_rep2", "WT_rep3"), start=1):
                lines = [
                    _cluster_line(
                        1,
                        "Bomo_Chr1",
                        1000,
                        9000,
                        84.0,
                        34.0,
                        95.0,
                        "bi:minus-plus (split between 4500 and 4500)",
                    ),
                    _cluster_line(
                        2,
                        "Bomo_Chr3",
                        20000,
                        28000,
                        83.0,
                        30.0,
                        94.0,
                        f"bi:plus-minus (split between {23990 + idx * 10} and {24000 + idx * 10})",
                    ),
                ]
                if wt in ("WT_rep1", "WT_rep2"):
                    lines.append(
                        _cluster_line(3, "Bomo_Chr2", 5000, 12000, 81.0, 31.0, 95.0, "mono:minus")
                    )
                (protrac_dir / f"{wt}.results.table").write_text(
                    "".join(lines) + footer, encoding="utf-8"
                )

            # KO_rep1: has 1 true KO-specific cluster on Chr4 + 1 low-1U exonic mRNA artifact on Chr5
            (protrac_dir / "KO_rep1.results.table").write_text(
                _cluster_line(1, "Bomo_Chr4", 10000, 18000, 78.0, 42.0, 93.0, "mono:plus")
                + _cluster_line(2, "Bomo_Chr5", 1000, 7000, 52.0, 20.0, 88.0, "mono:plus")
                + footer,
                encoding="utf-8",
            )

            for s in ("WT_rep1", "WT_rep2", "WT_rep3", "KO_rep1"):
                (stats_dir / f"{s}.mapping_stats.tsv").write_text(
                    "sample\tinput_reads\tinput_unique_seqs\tinput_24_31_reads\tmapped_reads\tmapped_unique_seqs\tmapped_24_31_reads\n"
                    f"{s}\t10000\t1000\t8000\t9000\t900\t7500\n",
                    encoding="utf-8",
                )

            gene_gtf = tmp / "genes.gtf"
            gene_gtf.write_text(
                'Bomo_Chr5\t.\texon\t1500\t6500\t.\t+\t.\tgene_id "KWMTBOMO_MRNA";\n',
                encoding="utf-8",
            )
            rm_out = tmp / "rm.out"
            rm_out.write_text(
                "   SW\nscore\n\n"
                "  700 1.0 0.0 0.0 Bomo_Chr4 11000 16000 (1000) + bm_1 LTR/Gypsy 1 5001 (0) 1\n",
                encoding="utf-8",
            )

            out_data = tmp / "master_data"
            out_fig = tmp / "master_fig"
            summary = build_master_clusters.build_master_clusters(
                manifest_path=manifest,
                protrac_dirs=[protrac_dir],
                mapping_stats_dirs=[stats_dir],
                gene_gtf_path=gene_gtf,
                repeatmasker_out_path=rm_out,
                out_data_dir=out_data,
                out_fig_dir=out_fig,
            )
            # Verify Tier1A vs Tier1B vs Tier2 classification and Tier1B promotion rule
            # Test Tier1B promotion by adding a cluster present in high-sens WT_rep1 & WT_rep12
            with (out_data / "master_pirna_clusters.tsv").open("r", encoding="utf-8") as mfh:
                mrows = {r["cluster_id"]: r for r in csv.DictReader(mfh, delimiter="\t")}
            self.assertEqual(mrows["piC_WT_0001"]["tier"], "Tier1A_core_WT")
            self.assertEqual(mrows["piC_KO_0001"]["tier"], "Tier2_true_KO_specific")
            self.assertEqual(summary["n_tier1a"], 3)
            self.assertEqual(summary["n_tier1b"], 0)

            # Re-run with WT_rep12 added supporting a KO cluster -> must become Tier1B_high_sens_WT
            with manifest.open("a", encoding="utf-8") as fh:
                fh.write(
                    "WT_rep12\tWT_rep12\tWT_rep12\tC12\t\tControl12\tM\t6\t8\ttrue\t/tmp/w12.fq.gz\t/tmp/w12.bam\n"
                    "Prep\tPrep\tPrep\tP1\tKWP\tPrep\tM\t3\t4\tfalse\t/tmp/p.fq.gz\t/tmp/p.bam\n"
                )
            (protrac_dir / "WT_rep12.results.table").write_text(
                _cluster_line(1, "Bomo_Chr1", 1000, 9000, 84.0, 34.0, 95.0, "bi:minus-plus")
                + _cluster_line(2, "Bomo_Chr6", 30000, 37000, 82.0, 30.0, 96.0, "mono:plus")
                + footer,
                encoding="utf-8",
            )
            (protrac_dir / "Prep.results.table").write_text(
                _cluster_line(1, "Bomo_Chr6", 30000, 37000, 83.0, 31.0, 96.0, "mono:plus")
                + footer,
                encoding="utf-8",
            )
            for s in ("WT_rep12", "Prep"):
                (stats_dir / f"{s}.mapping_stats.tsv").write_text(
                    "sample\tinput_reads\tinput_unique_seqs\tinput_24_31_reads\tmapped_reads\tmapped_unique_seqs\tmapped_24_31_reads\n"
                    f"{s}\t10000\t1000\t8000\t9000\t900\t7500\n",
                    encoding="utf-8",
                )
            summary_t1b = build_master_clusters.build_master_clusters(
                manifest_path=manifest,
                protrac_dirs=[protrac_dir],
                mapping_stats_dirs=[stats_dir],
                gene_gtf_path=gene_gtf,
                repeatmasker_out_path=rm_out,
                out_data_dir=tmp / "master_t1b_data",
                out_fig_dir=tmp / "master_t1b_fig",
            )
            self.assertEqual(summary_t1b["n_tier1a"], 3)
            self.assertEqual(summary_t1b["n_tier1b"], 1)
            self.assertEqual(summary_t1b["n_tier2"], 1)
            self.assertEqual(summary_t1b["n_tier1"], 4)

    def test_quantify_smrna_and_stage4_integration(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            stranded_gtf = tmp / "master.stranded.gtf"
            stranded_gtf.write_text(
                'Bomo_Chr1\tpre_pirna_master\texon\t1000\t2000\t.\t+\t.\tgene_id "piC_WT_0001_armL"; parent_cluster_id "piC_WT_0001";\n'
                'Bomo_Chr1\tpre_pirna_master\texon\t2001\t3000\t.\t-\t.\tgene_id "piC_WT_0001_armR"; parent_cluster_id "piC_WT_0001";\n',
                encoding="utf-8",
            )

            # Build gzipped weighted ELAND3 map:
            # 1) + hit in armL: unique (hits=1), 27nt, 1T+10A, reads=100, alloc=100
            # 2) - hit in armL (opposite strand -> must NOT count for + armL!)
            # 3) - hit in armR: multi-mapper (hits=4), 26nt, 1T no-10A, reads=40, alloc=30
            seq_1u10a = "T" + "C" * 8 + "A" + "G" * 17  # 27nt, 1T+10A
            seq_1u = "T" + "C" * 25  # 26nt, 1T only
            wmap_gz = tmp / "WT_rep1.weighted.eland3.map.gz"
            with gzip.open(wmap_gz, "wt", encoding="ascii") as fh:
                fh.write(f"Bomo_Chr1\t1200\t{seq_1u10a}\t100\t{seq_1u10a}\t0\t+\t1\t100.0\n")
                fh.write(f"Bomo_Chr1\t1500\t{seq_1u}\t50\t{seq_1u}\t0\t-\t1\t50.0\n")
                fh.write(f"Bomo_Chr1\t2500\t{seq_1u}\t40\t{seq_1u}\t0\t-\t4\t30.0\n")

            mstats = tmp / "WT_rep1.mapping_stats.tsv"
            mstats.write_text(
                "sample\tinput_reads\tinput_unique_seqs\tinput_24_31_reads\tmapped_reads\tmapped_unique_seqs\tmapped_24_31_reads\n"
                "WT_rep1\t1000\t100\t800\t1000\t100\t800\n",
                encoding="utf-8",
            )
            q_out = tmp / "WT_rep1.smrna_cluster_quant.tsv"
            quantify_smrna_clusters.quantify_smrna_clusters(
                "WT_rep1", wmap_gz, stranded_gtf, mstats, q_out
            )
            with q_out.open("r", encoding="utf-8") as fh:
                qrows = {r["feature_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertAlmostEqual(
                float(qrows["piC_WT_0001_armL"]["reallocated_reads_24_31"]), 100.0
            )
            self.assertAlmostEqual(float(qrows["piC_WT_0001_armL"]["unique_reads_24_31"]), 100.0)
            self.assertAlmostEqual(float(qrows["piC_WT_0001_armL"]["pct_10A_24_31"]), 100.0)
            self.assertAlmostEqual(
                float(qrows["piC_WT_0001_armR"]["reallocated_reads_24_31"]), 30.0
            )
            self.assertAlmostEqual(
                float(qrows["piC_WT_0001_armR"]["fractional_reads_24_31"]), 10.0
            )
            self.assertAlmostEqual(float(qrows["piC_WT_0001_armR"]["unique_reads_24_31"]), 0.0)

            # Test RNA featureCounts + STAR Log.final.out parser
            star_log = tmp / "Log.final.out"
            star_log.write_text(
                "Number of input reads |\t1000000\n"
                "Uniquely mapped reads number |\t800000\n"
                "Number of reads mapped to multiple loci |\t200000\n",
                encoding="utf-8",
            )
            u_fc = tmp / "u.fc.txt"
            f_fc = tmp / "f.fc.txt"
            u_fc.write_text(
                "# cmd\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tbam\npiC_WT_0001\tBomo_Chr1\t1000\t3000\t.\t2001\t40\n",
                encoding="utf-8",
            )
            f_fc.write_text(
                "# cmd\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tbam\npiC_WT_0001\tBomo_Chr1\t1000\t3000\t.\t2001\t100.0\n",
                encoding="utf-8",
            )
            rna_out = tmp / "WT_rep1.rna_cluster_quant.tsv"
            parse_rna_cluster_quant.merge_rna_quant_sample(
                "WT_rep1", "control", u_fc, f_fc, star_log, rna_out
            )
            with rna_out.open("r", encoding="utf-8") as fh:
                rrow = next(csv.DictReader(fh, delimiter="\t"))
            self.assertAlmostEqual(float(rrow["rna_frac_cpm"]), 100.0)
            self.assertAlmostEqual(float(rrow["rna_unique_cpm"]), 50.0)

            # Test Stage 4 integration & 4-quadrant classification (Q2a processing vs Q3 transcription)
            self.assertEqual(
                integrate_precursor_mature.classify_quadrant(1.2, -2.0),
                "Q2a_processing_precursor_accum",
            )
            self.assertEqual(
                integrate_precursor_mature.classify_quadrant(-1.5, -2.0),
                "Q3_transcriptional_activator",
            )
            self.assertEqual(
                integrate_precursor_mature.classify_quadrant(1.5, 1.5),
                "Q1_transcriptional_repressor",
            )
            self.assertEqual(
                integrate_precursor_mature.classify_quadrant(0.0, -1.8),
                "Q2b_processing_or_stability_loss",
            )

            # Full end-to-end integrate_precursor_mature smoke check
            manifest = tmp / "manifest.tsv"
            manifest.write_text(
                "sample_id\tsmrna_sample\trna_sample\tseq_id\tsilkbase_id\tgene_name\tcell_type\tsmrna_batch\trna_batch\tis_wt\tsmrna_filtered_fastq\trna_bam_expected\n"
                "WT_rep1\tWT_rep1\tcontrol\tC1\t\tControl1\tM\t4\t6\ttrue\t/tmp/w1.fq.gz\t/tmp/c.bam\n"
                "Siwi\tSiwi\tSiwi\tF1\tKW1\tSiwi\tM\t5\t7\tfalse\t/tmp/s.fq.gz\t/tmp/s.bam\n",
                encoding="utf-8",
            )
            master_tsv = tmp / "master_pirna_clusters.tsv"
            master_tsv.write_text(
                "cluster_id\tunstranded_locus_id\ttier\trna_confound_class\tgenomic_context\n"
                "piC_WT_0001\tpiC_WT_0001\tTier1_WT_consensus\tclean_non_exonic\tintergenic\n",
                encoding="utf-8",
            )
            sm_dir = tmp / "sm_q"
            rn_dir = tmp / "rn_q"
            sm_dir.mkdir()
            rn_dir.mkdir()
            (sm_dir / "WT_rep1.smrna_cluster_quant.tsv").write_text(
                q_out.read_text(encoding="utf-8"), encoding="utf-8"
            )
            # Siwi drops mature piRNA 8x while precursor RNA doubles (Q2a)
            (sm_dir / "Siwi.smrna_cluster_quant.tsv").write_text(
                "sample\tfeature_id\tparent_cluster_id\tchrom\tstart\tend\tstrand\tlength_bp\tmapped_reads\tmapped_24_31_reads\tmapped_non_pirna_reads\tunique_reads_24_31\tfractional_reads_24_31\treallocated_reads_24_31\treallocated_reads_all\tunique_rpm_mapped\tfractional_rpm_mapped\treallocated_rpm_mapped\treallocated_rpm_non_pirna\treallocated_rpm_24_31\tpct_1U_24_31\tpct_10A_24_31\tpct_24_31_of_all\n"
                "Siwi\tpiC_WT_0001_armL\tpiC_WT_0001\tBomo_Chr1\t1000\t2000\t+\t1001\t300\t100\t200\t10\t10\t12\t15\t33333\t33333\t40000\t60000\t120000\t70.0\t40.0\t80.0\n",
                encoding="utf-8",
            )
            (rn_dir / "WT_rep1.rna_cluster_quant.tsv").write_text(
                rna_out.read_text(encoding="utf-8"), encoding="utf-8"
            )
            (rn_dir / "Siwi.rna_cluster_quant.tsv").write_text(
                "sample_id\trna_sample\tunstranded_locus_id\tlength_bp\trna_input_pairs\trna_lib_unique_pairs\trna_lib_total_mapped_pairs\trna_unique_pairs\trna_frac_pairs\trna_unique_cpm\trna_frac_cpm\trna_unique_rpkm\trna_frac_rpkm\n"
                "Siwi\tSiwi\tpiC_WT_0001\t2001\t1000000\t800000\t1000000\t100\t250\t125.0\t250.0\t62.5\t125.0\n",
                encoding="utf-8",
            )
            int_data = tmp / "int_data"
            int_fig = tmp / "int_fig"
            ires = integrate_precursor_mature.integrate_precursor_mature(
                manifest, master_tsv, sm_dir, rn_dir, int_data, int_fig
            )
            self.assertEqual(ires["n_smrna_samples"], 2)
            self.assertEqual(ires["n_rna_samples"], 2)
            self.assertEqual(ires["n_positive_controls"], 1)
            with (int_data / "positive_controls_benchmark.tsv").open("r", encoding="utf-8") as fh:
                siwi_row = next(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(siwi_row["quadrant_clean"], "Q2a_processing_precursor_accum")
            self.assertTrue((int_fig / "precursor_vs_mature_4quadrant.png").is_file())
            self.assertTrue((int_data / "locus_rna_unique_fraction_summary.tsv").is_file())

    def test_stratified_baseline_and_rna_bam_manifest(self) -> None:
        all_samples = {
            "WT_rep1",
            "WT_rep2",
            "WT_rep4",
            "WT_rep10",
            "WT_rep12",
            "Prep",
            "MARCH6",
            "HSPA8",
            "CONT7",
            "wdp",
            "HmgD",
            "MSANTD3",
        }
        wt_by_ct = {"E": ["WT_rep4"], "M": ["WT_rep1", "WT_rep2", "WT_rep10", "WT_rep12"]}
        wt_all = ["WT_rep1", "WT_rep2", "WT_rep4", "WT_rep10", "WT_rep12"]
        by_strat = {"3M": ["Prep", "MARCH6"], "1E": ["HSPA8", "CONT7"], "3E": ["wdp", "HmgD"]}

        refs_3m, btype_3m, _, _ = integrate_precursor_mature.resolve_stratified_baseline(
            "3M", "M", "4", all_samples, wt_by_ct, wt_all, by_strat
        )
        self.assertEqual(btype_3m, "endogenous_unedited_WT")
        self.assertEqual(refs_3m, ["Prep", "MARCH6"])

        refs_1e1, btype_1e1, _, _ = integrate_precursor_mature.resolve_stratified_baseline(
            "1E", "E", "1", all_samples, wt_by_ct, wt_all, by_strat
        )
        self.assertEqual(btype_1e1, "quasi_WT_low_edit_rb1")
        self.assertEqual(refs_1e1, ["HSPA8"])

        refs_3e, btype_3e, sens_3e, _ = integrate_precursor_mature.resolve_stratified_baseline(
            "3E", "E", "2", all_samples, wt_by_ct, wt_all, by_strat
        )
        self.assertEqual(btype_3e, "upper_quartile_unperturbed_KO_caution")
        self.assertEqual(refs_3e, ["wdp", "HmgD"])
        self.assertNotIn("MSANTD3", refs_3e)
        self.assertEqual(set(sens_3e), {"HSPA8", "CONT7"})

        refs_2e, btype_2e, _, _ = integrate_precursor_mature.resolve_stratified_baseline(
            "2E", "E", "5", all_samples, wt_by_ct, wt_all, by_strat
        )
        self.assertEqual(btype_2e, "cross_stratum_1E_quasi_WT_caution")
        self.assertEqual(set(refs_2e), {"HSPA8", "CONT7"})

        # Test build_rna_bam_manifests keeps FBXL14-E/M in missing6 even if merged FBXL14.bam exists
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            ss1 = tmp / "s1"
            ss2 = tmp / "s2"
            (ss1 / "log").mkdir(parents=True)
            (ss2 / "log").mkdir(parents=True)
            for stem in ("control", "FBXL14", "Acin1"):
                (ss1 / f"{stem}.markdup.sorted.bam").write_text("bam", encoding="utf-8")
                (ss1 / "log" / f"{stem}.Log.final.out").write_text("log", encoding="utf-8")
            (ss2 / "Control2.markdup.sorted.bam").write_text("bam", encoding="utf-8")
            (ss2 / "log" / "Control2.Log.final.out").write_text("log", encoding="utf-8")

            manifest = tmp / "manifest.tsv"
            manifest.write_text(
                "sample_id\tsmrna_sample\trna_sample\tseq_id\tsilkbase_id\tgene_name\tcell_type\tsmrna_batch\trna_batch\tis_wt\tsmrna_filtered_fastq\trna_bam_expected\n"
                "WT_rep1\tWT_rep1\tcontrol\tC1\t\tControl1\tM\t4\t6\ttrue\ta\tb\n"
                "WT_rep2\tWT_rep2\tWT_rep2\tF544-20\t\tControl2\tM\t5\t7\ttrue\ta\tb\n"
                "Acin1\tAcin1\tAcin1\tF397-1\tKW1\tAcin1\tE\t1\t2\tfalse\ta\tb\n"
                "FBXL14-E\tFBXL14-E\tFBXL14-E\tF397-49\tKW2\tFBXL14\tE\t1\t1\tfalse\ta\tb\n",
                encoding="utf-8",
            )
            s3 = tmp / "samplesheet_s3.csv"
            s3.write_text(
                "sample,fastq_1,fastq_2,bam\nFBXL14-E,s3://b/r1.fq.gz,s3://b/r2.fq.gz,\n",
                encoding="utf-8",
            )
            out_ex = tmp / "ex.tsv"
            out_ms = tmp / "ms.tsv"
            n_ex, n_ms = build_rna_bam_manifest.build_rna_bam_manifests(
                manifest, s3, [ss1, ss2], out_ex, out_ms
            )
            self.assertEqual((n_ex, n_ms), (3, 1))
            self.assertIn("rustfs/b/r1.fq.gz", out_ms.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
