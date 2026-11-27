from pathlib import Path
import tempfile
import unittest

from bm_pirna.build_silkbase_te_gtf import (
    convert_repeatmasker_to_gtf,
    load_te_class_map,
    parse_class_family,
)

RM_HEADER = (
    "   SW   perc perc perc  query      position in query              "
    "matching repeat          position in repeat\n"
    "score   div. del. ins.  sequence   begin    end          (left)   "
    "repeat   class/family begin   end    (left)     ID\n"
    "\n"
)


class TestBuildSilkbaseTeGtf(unittest.TestCase):
    def test_parse_class_family(self) -> None:
        self.assertEqual(parse_class_family("LTR/Gypsy"), ("LTR", "Gypsy"))
        self.assertEqual(parse_class_family("DNA"), ("DNA", "DNA"))
        self.assertEqual(parse_class_family(""), ("Unknown", "Unknown"))
        with self.assertRaises(ValueError):
            parse_class_family("LTR/Gypsy:bad")

    def test_load_te_class_map_validation(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)

            valid_csv = root / "valid.csv"
            valid_csv.write_text(
                "accession,prediction\nbm_1,LTR/Gypsy\nbm_2,DNA\n",
                encoding="utf-8",
            )
            self.assertEqual(
                load_te_class_map(valid_csv),
                {"bm_1": ("LTR", "Gypsy"), "bm_2": ("DNA", "DNA")},
            )

            missing_col = root / "missing_col.csv"
            missing_col.write_text("id,class\nbm_1,LTR\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                load_te_class_map(missing_col)

            conflict_csv = root / "conflict.csv"
            conflict_csv.write_text(
                "accession,prediction\nbm_1,LTR/Gypsy\nbm_1,DNA/hAT\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                load_te_class_map(conflict_csv)

    def test_convert_repeatmasker_to_gtf(self) -> None:
        rm_rows = [
            (
                "  700    4.8  1.3  2.0  Bomo_Chr2       200      300 (1000) "
                "+ bm_1     Unspecified       1    100   (500)     1\n"
            ),
            (
                "  742    3.1  0.0  2.3  Bomo_Chr1        50      150 (1000) "
                "C bm_1     Unspecified  (500)   100      1       2 *\n"
            ),
            (
                "  680    2.0  0.0  1.0  Bomo_Chr1        10       40 (1000) "
                "+ bm_1     Unspecified       1     30   (570)     3\n"
            ),
            (
                "  500    1.0  0.0  0.0  Bomo_Chr1       300      350 (1000) "
                "C bm_unmapped Unspecified  (10)   50      1       4\n"
            ),
            (
                "  120    0.0  0.0  0.0  Bomo_Chr1       400      430 (1000) "
                "+ (AT)n    Simple_repeat     1     31     (0)     5\n"
            ),
            (
                "   90    0.0  0.0  0.0  Bomo_Chr1       450      480 (1000) "
                "+ A-rich   Low_complexity    1     31     (0)     6\n"
            ),
        ]

        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            rm_out = root / "test.fa.out"
            rm_out.write_text(RM_HEADER + "".join(rm_rows), encoding="utf-8")

            class_csv = root / "class.csv"
            class_csv.write_text(
                "accession,prediction\nbm_1,LTR/Gypsy\n",
                encoding="utf-8",
            )

            gtf_keep = root / "out_keep.gtf"
            summary_keep = convert_repeatmasker_to_gtf(rm_out, class_csv, gtf_keep)
            self.assertEqual(summary_keep.total_rows, 6)
            self.assertEqual(summary_keep.written_rows, 4)
            self.assertEqual(summary_keep.skipped_non_te, 2)
            self.assertEqual(summary_keep.skipped_star, 0)
            self.assertEqual(summary_keep.unique_tes, 2)
            self.assertEqual(summary_keep.classified_tes, 1)
            self.assertEqual(summary_keep.unmapped_tes, 1)
            self.assertEqual(summary_keep.unmapped_rows, 1)

            lines = gtf_keep.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines), 4)
            expected_lines = [
                (
                    "Bomo_Chr1\tRepeatMasker\texon\t10\t40\t.\t+\t.\t"
                    'gene_id "bm_1"; transcript_id "bm_1"; '
                    'family_id "Gypsy"; class_id "LTR";'
                ),
                (
                    "Bomo_Chr1\tRepeatMasker\texon\t50\t150\t.\t-\t.\t"
                    'gene_id "bm_1"; transcript_id "bm_1_dup1"; '
                    'family_id "Gypsy"; class_id "LTR";'
                ),
                (
                    "Bomo_Chr1\tRepeatMasker\texon\t300\t350\t.\t-\t.\t"
                    'gene_id "bm_unmapped"; transcript_id "bm_unmapped"; '
                    'family_id "Unknown"; class_id "Unknown";'
                ),
                (
                    "Bomo_Chr2\tRepeatMasker\texon\t200\t300\t.\t+\t.\t"
                    'gene_id "bm_1"; transcript_id "bm_1_dup2"; '
                    'family_id "Gypsy"; class_id "LTR";'
                ),
            ]
            self.assertEqual(lines, expected_lines)

            for line in lines:
                self.assertEqual(len(line.split("\t")), 9)

            gtf_no_star = root / "out_no_star.gtf"
            summary_no_star = convert_repeatmasker_to_gtf(
                rm_out, class_csv, gtf_no_star, exclude_overlapping_star=True
            )
            self.assertEqual(summary_no_star.written_rows, 3)
            self.assertEqual(summary_no_star.skipped_star, 1)

    def test_invalid_strand_and_coordinates(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            class_csv = root / "class.csv"
            class_csv.write_text("accession,prediction\nbm_1,DNA\n", encoding="utf-8")

            bad_strand = root / "bad_strand.out"
            bad_strand.write_text(
                RM_HEADER + "  700    4.8  1.3  2.0  Bomo_Chr1        10       40 (1000) "
                "- bm_1     Unspecified       1     30   (570)     1\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                convert_repeatmasker_to_gtf(bad_strand, class_csv, root / "o1.gtf")

            bad_coords = root / "bad_coords.out"
            bad_coords.write_text(
                RM_HEADER + "  700    4.8  1.3  2.0  Bomo_Chr1       100       40 (1000) "
                "+ bm_1     Unspecified       1     30   (570)     1\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                convert_repeatmasker_to_gtf(bad_coords, class_csv, root / "o2.gtf")


if __name__ == "__main__":
    unittest.main()
