"""Geometric support of the standalone relaxation profile on a toy bilayer."""

from contextlib import redirect_stdout
import csv
import importlib.util
from io import StringIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import MDAnalysis as mda
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "relaxation", ROOT / "standalone" / "pemia_membrane_relaxation_rev2.py")
relaxation = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(relaxation)


def bilayer(boxes, *, reject=(), one_leaf=False):
    # Each leaflet has one local, three inner far and one outer far phosphate.
    # Lower z values in the far field are 40, 40, 40, 41.5 A. The deviations
    # relative to their own plane are 0.0375 and -0.1125 nm (outward sign).
    xy = [(44, 40), (66, 40), (66, 41), (66, 42), (70, 63)]
    coords = np.array([(x, y, 40) for x, y in xy] +
                      [(x, y, 80) for x, y in xy] + [(40, 40, 60)], dtype=np.float32)
    coords[4, 2] = 41.5
    if one_leaf:
        coords[6:9, :2] = (70, 63)
    positions = np.repeat(coords[None], len(boxes), axis=0)
    for frame in reject:
        positions[frame, 0, 0] = 60  # no lower near phosphate
    u = mda.Universe.empty(len(coords))
    u.add_TopologyAttr("names", ["P"] * 10 + ["CA"])
    u.add_TopologyAttr("masses", np.ones(len(coords)))
    u.load_new(positions, dt=1000.0, dimensions=np.asarray(boxes, dtype=np.float32))
    return u, dict(raw_total=len(boxes), retained=len(boxes), removed=0)


class RadialSupportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        (self.root / "model.gro").touch()
        (self.root / "test.xtc").touch()
        manifest = self.root / "manifest.txt"
        manifest.write_text("sample 0 model.gro test.xtc\n")
        self.boxes = np.tile([90., 80., 120., 90., 90., 90.], (15, 1))
        self.argv = ["-m", str(manifest), "-o", str(self.root), "-q",
                     "--peptide", "name CA", "--phosphate", "name P",
                     "--min-near", "1", "--min-far", "1", "--r-bin", "0.5",
                     "--stride", "1", "--tail", "10", "--nblocks", "3",
                     "--min-radial-count", "6"]

    def analyse(self, *options, **kwargs):
        with patch.object(relaxation, "open_continuous_universe",
                          return_value=bilayer(self.boxes, **kwargs)), redirect_stdout(StringIO()):
            code = relaxation.main(self.argv + list(options))
        self.assertEqual(code, 0)
        with (self.root / "summary_relax_rev2.tsv").open() as fh:
            return next(csv.DictReader((line for line in fh if not line.startswith("#")),
                                       delimiter="\t"))

    def support(self):
        with (self.root / "sample_radial_support.tsv").open() as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def test_shrinking_x_excludes_outer_bin_and_preserves_legacy(self):
        self.boxes[7, 0] = 76  # 3.75 nm centre fits, 4.00 nm outer edge does not
        row = self.analyse()
        self.assertEqual(row["rfar_status"], "OK")
        self.assertAlmostEqual(float(row["rfar_max_abs_nm"]), 0.0375)
        self.assertEqual(row["legacy_rfar_status"], "CONTAMINATED")
        self.assertAlmostEqual(float(row["legacy_rfar_max_abs_nm"]), 0.1125)
        self.assertEqual((row["status"], row["legacy_status"]), ("OK", "WARN"))
        self.assertEqual(row["radial_excluded_bins"], "1")
        self.assertEqual(float(row["radial_min_half_box_nm"]), 3.8)
        self.assertEqual(float(row["dPP_far_nm"]), 3.9625)

    def test_shrinking_y_records_support_and_preserves_raw_profile(self):
        self.boxes[[7, 9], 1] = 76
        row = self.analyse()
        self.assertEqual(row["rfar_status"], "OK")
        bins = self.support()
        self.assertEqual(len(bins), 8)
        self.assertEqual([x["supported_frames"] for x in bins], ["11"] * 7 + ["9"])
        self.assertEqual(float(bins[-1]["outer_edge_nm"]), 4.0)
        self.assertEqual(bins[-1]["supported"], "0")
        self.assertTrue(np.isnan(float(bins[-1]["dz_lower_nm"])))
        self.assertEqual(bins[-1]["count_lower"], "0")
        raw = np.loadtxt(self.root / "sample_radial_tail.xvg", comments=("#", "@"))
        self.assertEqual(raw.shape, (8, 5))
        np.testing.assert_allclose(raw[-1], [3.75, -0.1125, 0, 11, 11])

    def test_exact_boundary_supported(self):
        row = self.analyse()
        self.assertEqual(row["rfar_status"], "CONTAMINATED")
        self.assertAlmostEqual(float(row["rfar_max_abs_nm"]), 0.1125)
        self.assertEqual(row["radial_excluded_bins"], "0")
        self.assertEqual(self.support()[-1]["supported"], "1")

    def test_bin_overshoot_at_constant_box(self):
        self.boxes[:, 1] = 79
        self.assertEqual(self.analyse()["rfar_status"], "OK")

    def test_explicit_profile_cap_excludes_partial_bin(self):
        row = self.analyse("--r-profile-max", "3.85")
        self.assertEqual(row["rfar_status"], "OK")
        last = self.support()[-1]
        self.assertEqual(last["supported_frames"], "11")
        self.assertEqual(last["within_profile_cap"], "0")

    def test_shrinking_frame_before_tail_is_ignored(self):
        self.boxes[3, 1] = 76
        self.assertEqual(self.analyse()["rfar_status"], "CONTAMINATED")

    def test_first_tail_frame_included(self):
        self.boxes[4, 1] = 76
        self.assertEqual(self.analyse()["rfar_status"], "OK")

    def test_last_tail_frame_included(self):
        self.boxes[-1, 1] = 76
        self.assertEqual(self.analyse()["rfar_status"], "OK")

    def test_stride_excludes_unvisited_frames(self):
        self.boxes[7, 1] = 76
        row = self.analyse("--stride", "2")
        self.assertEqual(row["rfar_status"], "CONTAMINATED")
        self.assertEqual(row["radial_tail_frames"], "6")

    def test_rejected_frame_cannot_limit_support(self):
        self.boxes[7, 1] = 76
        row = self.analyse(reject=[7])
        self.assertEqual(row["rfar_status"], "CONTAMINATED")
        self.assertEqual(row["skipped_frames"], "1")
        self.assertEqual(row["radial_tail_frames"], "10")
        self.assertEqual(float(row["radial_min_half_box_nm"]), 4)

    def test_no_eligible_upper_bin_warns(self):
        self.boxes[7, 0] = 76
        row = self.analyse(one_leaf=True)
        self.assertEqual(row["rfar_status"], "UNKNOWN")
        self.assertTrue(np.isnan(float(row["rfar_max_abs_nm"])))
        self.assertEqual(row["status"], "WARN")

    def test_no_eligible_far_bins_warns(self):
        self.boxes[7, 1] = 58
        row = self.analyse()
        self.assertEqual(row["rfar_status"], "UNKNOWN")
        self.assertEqual(row["status"], "WARN")
        self.assertTrue(np.isnan(float(row["rfar_max_abs_nm"])))

    def test_leaflet_count_threshold_still_applies(self):
        row = self.analyse("--min-radial-count", "12")
        self.assertEqual(row["rfar_status"], "OK")
        self.assertAlmostEqual(float(row["rfar_max_abs_nm"]), 0.0375)

    def test_invalid_min_count_rejected(self):
        with self.assertRaisesRegex(SystemExit, "min-radial-count"):
            self.analyse("--min-radial-count", "0")

    def test_invalid_lateral_length_skipped(self):
        self.boxes[7, 1] = -76
        row = self.analyse()
        self.assertEqual(row["skipped_frames"], "1")
        self.assertEqual(row["radial_tail_frames"], "10")


if __name__ == "__main__":
    unittest.main()
