import json
import math
from pathlib import Path
import random
import tempfile
import unittest
from unittest.mock import patch

import bm_pirna.smrna_seq.ping_pong as ping_pong
from bm_pirna.smrna_seq.ping_pong import (
    MAX_OVERLAP,
    Alignment,
    SampleSpec,
    brute_force_counts,
    collapse_reference_alignments,
    count_site_pairs,
    count_weighted_pairs,
    distribution_rows,
    parse_sam,
    summary_row,
)


def alignment(
    sequence_id: str,
    strand: str,
    five_prime: int,
    reference_id: str = "TE1",
    mismatches: int = 0,
) -> Alignment:
    return Alignment(sequence_id, reference_id, strand, five_prime, "25M", mismatches)


class PingPongCountingTests(unittest.TestCase):
    def test_overlap_coordinate_examples(self):
        alignments = [
            alignment("plus", "+", 100),
            alignment("minus9", "-", 108),
            alignment("minus10", "-", 109),
            alignment("minus11", "-", 110),
        ]
        counts = count_site_pairs(alignments)
        self.assertEqual(counts[9], 1)
        self.assertEqual(counts[10], 1)
        self.assertEqual(counts[11], 1)

    def test_identical_five_prime_is_one_nt(self):
        counts = count_site_pairs([alignment("a", "+", 100), alignment("b", "-", 100)])
        self.assertEqual(counts[1], 1)
        self.assertEqual(sum(counts.values()), 1)

    def test_same_strand_and_different_reference_are_excluded(self):
        alignments = [
            alignment("a", "+", 100),
            alignment("b", "+", 109),
            alignment("c", "-", 109, "TE2"),
        ]
        self.assertEqual(sum(count_site_pairs(alignments).values()), 0)

    def test_site_count_is_not_increased_by_abundance(self):
        alignments = [alignment("a", "+", 100), alignment("b", "-", 109)]
        self.assertEqual(count_site_pairs(alignments)[10], 1)
        self.assertEqual(count_weighted_pairs(alignments, {"a": 3, "b": 5})[10], 15)
        self.assertEqual(count_weighted_pairs(alignments, {"a": 6, "b": 5})[10], 30)

    def test_three_prime_variants_do_not_duplicate_site_count(self):
        alignments = [
            alignment("a_short", "+", 100),
            alignment("a_long", "+", 100),
            alignment("b", "-", 109),
        ]
        self.assertEqual(count_site_pairs(alignments)[10], 1)

    def test_fractional_multimapping_weight(self):
        alignments = [
            alignment("a", "+", 100, "TE1"),
            alignment("a", "+", 500, "TE2"),
            alignment("b", "-", 109, "TE1"),
            alignment("b", "-", 900, "TE2"),
        ]
        self.assertEqual(count_site_pairs(alignments)[10], 1)
        self.assertTrue(
            math.isclose(count_weighted_pairs(alignments, {"a": 3, "b": 5})[10], 15 / 4)
        )

    def test_self_pair_is_excluded(self):
        alignments = [alignment("same", "+", 100), alignment("same", "-", 109)]
        self.assertEqual(count_site_pairs(alignments)[10], 0)
        self.assertEqual(count_weighted_pairs(alignments, {"same": 10})[10], 0)

    def test_duplicate_alignment_record_is_ignored_by_set_semantics(self):
        records = {
            alignment("a", "+", 100),
            alignment("a", "+", 100),
            alignment("b", "-", 109),
        }
        self.assertEqual(count_site_pairs(records)[10], 1)

    def test_no_overlap_returns_twenty_zero_bins(self):
        counts = count_site_pairs([alignment("a", "+", 100)])
        self.assertEqual(len(counts), MAX_OVERLAP)
        self.assertEqual(sum(counts.values()), 0)

    def test_exact_reference_duplicates_are_collapsed(self):
        alignments = [
            alignment("a", "+", 100, "TE1"),
            alignment("a", "+", 100, "TE1_copy"),
            alignment("b", "-", 109, "TE1"),
            alignment("b", "-", 109, "TE1_copy"),
        ]
        collapsed = collapse_reference_alignments(alignments, {"TE1": "TE1", "TE1_copy": "TE1"})
        self.assertEqual(len(collapsed), 2)
        self.assertEqual(count_site_pairs(collapsed)[10], 1)
        self.assertEqual(count_weighted_pairs(collapsed, {"a": 3, "b": 5})[10], 15)

    def test_optimized_and_brute_force_implementations_match(self):
        alignments = [
            alignment("a", "+", 100, "TE1"),
            alignment("a", "+", 300, "TE2"),
            alignment("b", "-", 109, "TE1"),
            alignment("c", "-", 110, "TE1"),
            alignment("d", "+", 101, "TE1"),
            alignment("same", "+", 200, "TE1"),
            alignment("same", "-", 209, "TE1"),
        ]
        abundance = {"a": 3, "b": 5, "c": 2, "d": 7, "same": 11}
        self.assertEqual(count_site_pairs(alignments), brute_force_counts(alignments))
        optimized = count_weighted_pairs(alignments, abundance)
        brute_force = brute_force_counts(alignments, abundance)
        for overlap in range(1, MAX_OVERLAP + 1):
            self.assertTrue(math.isclose(optimized[overlap], brute_force[overlap]))

    def test_seeded_random_optimized_and_brute_force_counts_match(self):
        generator = random.Random(20260917)
        alignments = set()
        abundance = {}
        for index in range(30):
            sequence_id = f"seq{index}"
            abundance[sequence_id] = generator.randint(1, 20)
            for _ in range(generator.randint(1, 3)):
                alignments.add(
                    alignment(
                        sequence_id,
                        generator.choice(("+", "-")),
                        generator.randint(90, 125),
                        generator.choice(("TE1", "TE2")),
                    )
                )
        alignments = list(alignments)
        self.assertEqual(count_site_pairs(alignments), brute_force_counts(alignments))
        optimized = count_weighted_pairs(alignments, abundance)
        brute_force = brute_force_counts(alignments, abundance)
        for overlap in range(1, MAX_OVERLAP + 1):
            self.assertTrue(math.isclose(optimized[overlap], brute_force[overlap]))

    def test_parse_sam_retains_secondary_and_calculates_reverse_five_prime(self):
        sam = (
            "@HD\tVN:1.0\n"
            "a\t0\tTE1\t100\t255\t25M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAA\t*\tNM:i:0\n"
            "b\t272\tTE1\t85\t255\t25M\t*\t0\t0\tTTTTTTTTTTTTTTTTTTTTTTTTT\t*\tNM:i:1\n"
            "b\t272\tTE1\t85\t255\t25M\t*\t0\t0\tTTTTTTTTTTTTTTTTTTTTTTTTT\t*\tNM:i:1\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "test.sam"
            path.write_text(sam)
            parsed = parse_sam(path, {"a": 1, "b": 1})
        self.assertEqual(len(parsed), 2)
        reverse = next(item for item in parsed if item.sequence_id == "b")
        self.assertEqual(reverse.five_prime, 109)
        self.assertEqual(reverse.mismatches, 1)

    def test_parse_sam_requires_nm_tag(self):
        sam = "a\t0\tTE1\t100\t255\t25M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAA\t*\tXM:i:1\n"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "test.sam"
            path.write_text(sam)
            with self.assertRaisesRegex(ValueError, "no NM mismatch tag"):
                parse_sam(path, {"a": 1})

    def test_zero_distribution_uses_missing_percentages_and_peak_metrics(self):
        sample = SampleSpec(
            sample="sample1",
            species="species1",
            group="Control",
            replicate=1,
            batch="batch1",
            fastq=Path("input.fastq"),
            reference=Path("reference.fa"),
            bowtie_index=Path("index"),
        )
        counts = {overlap: 0.0 for overlap in range(1, MAX_OVERLAP + 1)}
        distribution = distribution_rows(sample, "test", "distinct_site_pairs", counts)
        summary = summary_row(sample, "test", "distinct_site_pairs", counts)
        self.assertEqual(len(distribution), 20)
        self.assertTrue(all(row["percentage"] is None for row in distribution))
        self.assertIsNone(summary["p10"])
        self.assertIsNone(summary["enrichment_10"])
        self.assertIsNone(summary["z10"])
        self.assertIsNone(summary["peak_overlap_nt"])

    def test_failed_initialization_marks_all_manifests_failed(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fastq = root / "reads.fastq"
            reference = root / "reference.fa"
            samples_path = root / "samples.tsv"
            fastq.write_text("@r1\nAAAAAAAAAAAAAAAAAAAAAAA\n+\nIIIIIIIIIIIIIIIIIIIIIII\n")
            reference.write_text(">TE1\nAAAAAAAAAAAAAAAAAAAAAAAAA\n")
            samples_path.write_text("placeholder\n")
            samples = [
                SampleSpec(
                    sample=f"sample{index}",
                    species=species,
                    group="Control",
                    replicate=1,
                    batch=f"batch{index}",
                    fastq=fastq,
                    reference=reference,
                    bowtie_index=root / "missing_index",
                )
                for index, species in enumerate(("species1", "species2"), start=1)
            ]
            interim = root / "interim"
            processed = root / "processed"
            with (
                patch.object(ping_pong, "INTERIM_DATA_DIR", interim),
                patch.object(ping_pong, "PROCESSED_DATA_DIR", processed),
                patch.object(ping_pong, "read_sample_manifest", return_value=samples),
                patch.object(
                    ping_pong,
                    "command_version",
                    side_effect=RuntimeError("failure"),
                ),
            ):
                with self.assertRaisesRegex(RuntimeError, "failure"):
                    ping_pong.run_analysis(samples_path, 1)
            manifests = list(processed.glob("*/ping_pong_signature_*/manifest.json"))
            self.assertEqual(len(manifests), 2)
            for manifest_path in manifests:
                manifest = json.loads(manifest_path.read_text())
                self.assertEqual(manifest["status"], "failed")
                self.assertIn("RuntimeError: failure", manifest["error"])


if __name__ == "__main__":
    unittest.main()
