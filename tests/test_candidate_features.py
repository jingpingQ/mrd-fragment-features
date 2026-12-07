import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from candidate_io import input_rows, match_reference
from cnv_candidates import cnv_summary, write_inputs
from fragment_candidate_counts import best_bait, nearest_bait_distance
from ratio_gc import corrected_expectation

spec = importlib.util.spec_from_file_location("fragment_ratio", ROOT / "scripts/fragment-ratio.py")
ratio = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ratio)


class CandidateFeaturesTest(unittest.TestCase):
    def test_assign_one_bait_and_measure_distance(self):
        baits = [(100, 180), (120, 150), (145, 230), (250, 300)]
        np.testing.assert_array_equal(best_bait(baits, np.array([100, 145, 230, 240]), np.array([130, 220, 250, 270])),
                                      [0, 2, -1, 3])
        np.testing.assert_array_equal(nearest_bait_distance([(100, 230), (250, 300)],
                                                            np.array([99, 100, 229, 230, 249, 250, 300])),
                                      [1, 0, 0, 1, 1, 0, 1])

    def test_zero_read_window_does_not_void_offtarget_group(self):
        first = ("offtarget", "1", "0", "100000")
        second = ("offtarget", "1", "100000", "200000")
        records = {first: ("1p.1", 100000, 0, 0), second: ("1p.1", 50000, 20, 20)}
        reference = {"sites": [(*key, "1p.1", row[1], 3, .25) for key, row in records.items()]}
        rows = list(ratio.ratio_features(records, reference, 10, 10))
        self.assertEqual(rows[0][:7], ("offtarget", "1p.1", 20, 20, 1, 150000, 50000))
        self.assertGreater(rows[0][9], 0)
        self.assertAlmostEqual(rows[0][10], 20 / .15)

    def test_gc_removes_a_within_sample_trend_and_preserves_the_pooled_expectation(self):
        gc = np.linspace(.30, .70, 240)
        depth = np.full(len(gc), 1000)
        expected = np.full(len(gc), .25)
        log_odds = np.log(expected / (1 - expected))
        observed = 1 / (1 + np.exp(-(log_odds + .35 + 2 * (gc - .50))))
        short = np.rint(depth * observed).astype(int)
        adjusted = corrected_expectation(gc, short, depth - short, expected, 10, 10)
        self.assertIsNotNone(adjusted)
        self.assertAlmostEqual(np.average(adjusted, weights=depth), .25, places=9)
        self.assertIsNone(corrected_expectation(gc[:20], short[:20], depth[:20] - short[:20], expected[:20], 10, 10))

        records, sites, gc_map = {}, [], {}
        for i in range(len(gc)):
            key = ("offtarget", "1", str(i * 100000), str((i + 1) * 100000))
            group = "1p.1" if i < len(gc) // 2 else "1p.2"
            records[key] = (group, 100000, short[i], depth[i] - short[i])
            sites.append((*key, group, 100000, 10, expected[i]))
            gc_map[key] = gc[i]
        rows = list(ratio.ratio_features(records, {"sites": sites}, 10, 10, gc_map))
        features = ratio.matrix_features(rows, include_gc=True)
        self.assertGreater(features["fragment_ratio|global|offtarget"], .34)
        self.assertGreater(abs(features["fragment_ratio|regional|offtarget|1p.1"]), .16)
        self.assertLess(abs(features["fragment_ratio|regional_gc|offtarget|1p.1"]), .05)
        self.assertFalse(any("per_mb" in column for column in features))

    def test_reference_checks_extraction_and_training_aliases(self):
        reference = {"geometry": {"padding": 150}, "training_aliases": ["M1"]}
        match_reference("M2", {"padding": 150}, reference)
        with self.assertRaisesRegex(ValueError, "training-normal"):
            match_reference("M1", {"padding": 150}, reference)
        with self.assertRaisesRegex(ValueError, "different candidate extraction"):
            match_reference("M2", {"padding": 300}, reference)

    def test_matrix_schema_preserves_training_columns_when_evaluation_has_no_cnv_bin(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "schema.json"
            settings = {"gc": False, "cnv": True}
            columns = ["fragment_ratio|global|offtarget", "cnv_candidate|long|offtarget|1|0|median"]
            path.write_text(json.dumps({"version": 1, "settings": settings, "columns": columns}))
            observed = {"M1": {"fragment_ratio|global|offtarget": 0.1}}
            self.assertEqual(ratio.matrix_columns(path, settings, observed), columns)
            with self.assertRaisesRegex(ValueError, "options do not match"):
                ratio.matrix_columns(path, {"gc": True, "cnv": True}, observed)

    def test_candidate_cnv_inputs_and_summaries(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            (path / "panel_depth.tsv").write_text(
                "chrom\tstart0\tend0\tcallable_bases\taligned_bases_100_149\taligned_bases_150_220\n"
                "1\t0\t100\t100\t0\t0\n1\t100\t200\t100\t150\t250\n")
            (path / "offtarget_readstarts.tsv").write_text(
                "chrom\tstart0\tend0\tcallable_bases\treadstarts_100_149\treadstarts_150_220\n"
                "1\t0\t1000000\t500000\t10\t15\n1\t1000000\t2000000\t100000\t40\t60\n")
            target, wig, eligible = write_inputs(path, path, [(1, 0), (1, 1000000)],
                                                ("100_149", "150_220"), .5, "M1")
            self.assertEqual([row["depth"] for row in input_rows(target)], ["4.0"])
            self.assertEqual(wig.read_text().splitlines()[1:], ["50", "0"])
            (path / "panel.cnr").write_text("chromosome\tlog2\tdepth\tweight\n1\t-20\t0\t1\n1\t2\t4\t1\n1\t0\t5\t3\n")
            (path / "offtarget.tsv").write_text("chrom\tstart0\tend0\tcorrected_log2\n1\t0\t1000000\t2\n1\t1000000\t2000000\t-5\n")
            rows = list(cnv_summary(path, "pooled_100_220", eligible))
            stats = {(r[1], r[3], r[4]): (r[5], r[6]) for r in rows}
            self.assertEqual(stats["panel", "", "mean"], (.5, 2))
            self.assertEqual(stats["offtarget", 0, "median"], (2., 1))

    def test_panel_overlap_and_candidate_outputs_from_sidecars(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            references = path / "references"
            references.mkdir()
            (references / "MRDULTRA_v3.0.0.panel.raw.bed").write_text("1\t100\t300\n")
            for name in ("filters.hg19.bed", "gaps.hg19.bed"):
                (references / name).touch()
            fasta = path / "toy.fa"
            (path / "toy.fa.fai").write_text("".join(f"{c}\t10000\t0\t60\t61\n" for c in range(1, 23)))
            (path / "method_ref").mkdir()
            (path / "method_ref/delfi_genome_windows.tsv").write_text(
                "chrom\tstart0\tend0\tarm\ttelomere_group\n1\t0\t10000\t1p\t1\n")
            coords = path / "coords/M1"
            coords.mkdir(parents=True)
            result = path / "results/M1"
            result.mkdir(parents=True)
            np.asarray([(110, 256 + 140), (113, 256 + 170), (500, 256 + 180), (700, 256 + 180)],
                       "<u4").tofile(coords / "fragments.bin")
            np.asarray([(0, 40, 1, 1), (0, 70, 2, 1), (0, 80, 1, 1), (0, 80, 1, 1)],
                       "u1").tofile(coords / "mates.bin")
            np.asarray([(0, 100), (40, 140), (0, 50), (60, 100), (70, 170), (0, 100), (80, 180), (0, 100), (80, 180)],
                       "u1").tofile(coords / "blocks.bin")
            commands = (("cnv_depth_pilot.py", "--candidate-panel-depth"), ("fragment_candidate_counts.py", "300"))
            for script, argument in commands:
                subprocess.run([sys.executable, "-B", ROOT / "src" / script, path, path, "M1", "v3", argument],
                               env={**os.environ, "MRD_FASTA": str(fasta)}, check=True)
            frozen = input_rows(result / "cnv_aligned_bases_pilot.tsv")[0]
            self.assertEqual((frozen["aligned_bases_100_149"], frozen["aligned_bases_150_220"]), ("200", "190"))
            candidate = input_rows(result / "candidates/panel_depth.tsv")[0]
            self.assertEqual((candidate["aligned_bases_100_149"], candidate["aligned_bases_150_220"]), ("140", "160"))
            length = input_rows(result / "candidates/length_counts.tsv")
            self.assertEqual([(r["region"], r["short"], r["long"]) for r in length],
                             [("panel", "1", "1"), ("offtarget", "0", "1")])
            off = input_rows(result / "candidates/offtarget_readstarts.tsv")[0]
            self.assertEqual((off["callable_bases"], off["readstarts_150_220"]), ("9400", "2"))


if __name__ == "__main__":
    unittest.main()
