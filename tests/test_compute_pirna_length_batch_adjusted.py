"""Unit tests for compute_pirna_length_batch_adjusted.py."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

_SCRIPT_PATH = (
    Path(__file__).resolve().parents[1]
    / "scripts"
    / "smRNA-seq"
    / "compute_pirna_length_batch_adjusted.py"
)
_SPEC = importlib.util.spec_from_file_location("compute_pirna_length_batch_adjusted", _SCRIPT_PATH)
assert _SPEC is not None and _SPEC.loader is not None
_MOD = importlib.util.module_from_spec(_SPEC)
sys.modules[_SPEC.name] = _MOD
_SPEC.loader.exec_module(_MOD)


class TestComputeBatchAdjusted(unittest.TestCase):
    """Test FASTA parsing, 5'-anchor selection, and stratum-specific baseline adjustments."""

    def test_parse_and_anchor_reference(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            fa_path = Path(tmpdir) / "WT_rep3.fa"
            # Construct one canonical 1U-only (T at pos 1, C at pos 10), one 10A-only (G at pos 1,
            # A at pos 10), one both (T+A), one neither (C+C), and one out-of-window sequence (22 nt)
            p_1u = "TCCCCCCCCCCCCCCCCCCC"  # len 20
            p_10a = "GCCCCCCCCACCCCCCCCCC"  # len 20, pos 10 (idx 9) = A
            p_both = "TCCCCCCCCACCCCCCCCCC"
            p_neither = "CCCCCCCCCCCCCCCCCCCC"
            fa_path.write_text(
                "\n".join(
                    [
                        ">1-100",
                        p_1u + "GGGGGGGG",  # 28 nt
                        ">2-20",
                        p_1u + "GGGGGGG",  # 27 nt
                        ">3-50",
                        p_10a + "GGGGGGG",  # 27 nt
                        ">4-10",
                        p_both + "GGGGGGGG",  # 28 nt
                        ">5-20",
                        p_neither + "GGG",  # 23 nt
                        ">6-999",
                        p_1u + "GG",  # 22 nt, excluded
                    ]
                )
                + "\n",
                encoding="utf-8",
            )

            comp, _ = _MOD._parse_collapsed_fasta_counts(fa_path)
            self.assertEqual(comp["total_reads"], 200)
            self.assertEqual(comp["c_1u_only"], 120)
            self.assertEqual(comp["c_10a_only"], 50)
            self.assertEqual(comp["c_both"], 10)
            self.assertEqual(comp["c_neither"], 20)

            u1_ref, a10_ref = _MOD.build_anchor_reference(fa_path, top_1u=5, top_10a=5)
            self.assertEqual(list(u1_ref.keys()), [p_1u])
            self.assertEqual(list(a10_ref.keys()), [p_10a])
            self.assertAlmostEqual(u1_ref[p_1u], (100 * 28 + 20 * 27) / 120, places=6)
            self.assertAlmostEqual(a10_ref[p_10a], 27.0, places=6)

    def test_stratum_baseline_rules_and_2e_caveat(self) -> None:
        lengths = [str(length) for length in range(23, 36)]
        # Build synthetic strata:
        # 5M: 1 WT + 1 Known (Siwi); 1E: 10 non-known + 1 Known (zuc); 2E: 2 non-known + 1 Known
        rows_meta = []
        rows_pct = []
        rows_seq = []

        def make_pct(peak28: float, tail23: float, tail35: float) -> dict[str, float]:
            rem = 100.0 - peak28 - tail23 - tail35
            vals = {c: rem / 10.0 for c in lengths}
            vals["28"] = peak28
            vals["23"] = tail23
            vals["35"] = tail35
            return vals

        samples_spec = [
            ("WT_5M", 5, "M", True, False, make_pct(40.0, 4.0, 0.5), 70.0, 27.70, 0.00),
            ("Siwi", 5, "M", False, True, make_pct(25.0, 8.0, 1.0), 52.0, 27.70, 0.00),
        ]
        for i in range(10):
            samples_spec.append(
                (f"NK1E_{i}", 1, "E", False, False, make_pct(35.0, 5.0, 0.5), 75.0, 27.60, -0.10)
            )
        samples_spec.append(
            ("zuc", 1, "E", False, True, make_pct(35.0, 5.0, 0.5), 75.0, 27.60, -0.10)
        )
        samples_spec.extend(
            [
                ("CRM1", 2, "E", False, False, make_pct(36.0, 4.5, 0.5), 74.0, 27.62, -0.08),
                ("GTSF1", 2, "E", False, True, make_pct(34.0, 5.5, 0.5), 73.0, 27.58, -0.12),
                ("Mi-2", 2, "E", False, False, make_pct(35.0, 5.0, 0.5), 74.0, 27.60, -0.10),
            ]
        )

        for sample, batch, cell, is_wt, is_k, pdict, pct_1u, a1u, pd1u in samples_spec:
            pct_27_29 = pdict["27"] + pdict["28"] + pdict["29"]
            pct_23_26 = sum(pdict[str(x)] for x in range(23, 27))
            pct_30_35 = sum(pdict[str(x)] for x in range(30, 36))
            mean_len = sum(int(k) * v for k, v in pdict.items()) / 100.0
            rows_meta.append(
                {
                    "sample": sample,
                    "is_control": is_wt,
                    "genome_mapped_reads": 1_000_000,
                    "total_te_reads": 350_000,
                    "total_te_rpm": 350_000.0,
                    "mean_length": mean_len,
                    "peak_length": 28,
                    "pct_23_26": pct_23_26,
                    "pct_27_29": pct_27_29,
                    "pct_30_35": pct_30_35,
                    "ratio_27_to_28": pdict["27"] / pdict["28"],
                    "tvd_vs_control_pct": 0.0,
                    "delta_mean_len_vs_control": 0.0,
                    "delta_total_rpm_vs_control_pct": 0.0,
                }
            )
            rows_pct.append({"sample": sample, **pdict})
            rows_seq.append(
                {
                    "sample": sample,
                    "collapsed_reads_23_35": 350_000,
                    "pct_1U": pct_1u,
                    "pct_1U_only": pct_1u - 5.0,
                    "pct_10A_only": 15.0,
                    "pct_both_1U10A": 5.0,
                    "pct_neither": 100.0 - pct_1u - 15.0,
                    "anchor_1U_mean_len": a1u,
                    "anchor_1U_paired_delta_vs_wt3": pd1u,
                    "anchor_1U_n_matched": 4000,
                    "anchor_1U_pct_23_26": 10.0,
                    "anchor_1U_pct_30_35": 2.0,
                    "anchor_10A_mean_len": 27.4,
                    "anchor_10A_paired_delta_vs_wt3": 0.0,
                    "anchor_10A_n_matched": 2500,
                    "anchor_10A_pct_23_26": 15.0,
                    "anchor_10A_pct_30_35": 1.0,
                }
            )

        manifest_df = pd.DataFrame(
            [
                {
                    "smrna_sample": s,
                    "gene_name": s,
                    "silkbase_id": "KWMTBOMO00001",
                    "seq_id": f"SEQ_{s}",
                    "smrna_batch": b,
                    "cell_type": c,
                }
                for s, b, c, *_ in samples_spec
            ]
        )
        known_set = {s for s, _, _, _, is_k, *_ in samples_spec if is_k}

        adj_df, delta_df, log2fc_df, base_df = _MOD.compute_stratum_adjusted_tables(
            metrics_df=pd.DataFrame(rows_meta),
            pct_df=pd.DataFrame(rows_pct),
            manifest_df=manifest_df,
            known_genes=known_set,
            seq_df=pd.DataFrame(rows_seq),
        )

        # Verify zuc matches 1E baseline -> ~0 adjusted TVD and ~0 adjusted anchor delta
        zuc_row = adj_df.loc[adj_df["sample"] == "zuc"].iloc[0]
        self.assertAlmostEqual(zuc_row["tvd_adj_pct"], 0.0, places=4)
        self.assertAlmostEqual(zuc_row["anchor_1U_delta_adj"], 0.0, places=4)

        # Verify Siwi shows symmetric ~2x log2FC in both left (23) and right (35) tails!
        siwi_lfc = log2fc_df.loc[log2fc_df["sample"] == "Siwi"].iloc[0]
        expected_23 = np.log2((8.0 + 0.05) / (4.0 + 0.05))
        expected_35 = np.log2((1.0 + 0.05) / (0.5 + 0.05))
        self.assertAlmostEqual(siwi_lfc["23"], expected_23, places=3)
        self.assertAlmostEqual(siwi_lfc["35"], expected_35, places=3)

        # Verify 2E stratum is flagged with baseline_caveat and exclude_from_rank
        gtsf1_row = adj_df.loc[adj_df["sample"] == "GTSF1"].iloc[0]
        self.assertTrue(bool(gtsf1_row["baseline_caveat"]))
        self.assertTrue(bool(gtsf1_row["exclude_from_rank"]))
        self.assertEqual(
            base_df.loc[base_df["stratum"] == "2E", "baseline_method"].iloc[0],
            "pooled_1E3E_nonknown_median_caveat",
        )

        # Verify delta_pp rows sum to ~0
        for _, row in delta_df.iterrows():
            self.assertAlmostEqual(sum(float(row[c]) for c in lengths), 0.0, places=2)


if __name__ == "__main__":
    unittest.main()
