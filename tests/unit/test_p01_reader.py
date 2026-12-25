"""P01 acceptance tests for saved PACF diffusion profiles and integration.

Use deliberately different primary and secondary values. A fallback to the
primary profile must fail even if the shapes, labels and units are correct.
"""

import csv
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from pemia.errors import ConfigurationError, EstimatorError
from pemia.permeability.readers import read_diffusion_series
from pemia.permeability.types import PermeabilityConfig
from pemia.permeability.workflow import run_permeability
from pemia.timeseries.integration import integrate_until_cutoff


KEY = "pacf_sensitivity_cm2_s"


def assert_profile(series, ids, blocks, means):
    """Compare against hand-calculated values in units of 10^-6 cm^2/s."""
    np.testing.assert_equal(series.labels, ("a", "b"))
    np.testing.assert_equal(series.block_ids, ids)
    np.testing.assert_allclose(series.blocks_cm2_s, np.array(blocks) * 1e-6,
                               rtol=1e-12, atol=0)
    np.testing.assert_allclose(series.point_cm2_s, np.array(means) * 1e-6,
                               rtol=1e-12, atol=0)


def write_table(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(columns)
        writer.writerows(rows)


class SavedProfiles(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.windows = self.root / "windows.tsv"
        self.blocks = self.root / "blocks.tsv"
        self.window_rows = [["a", 0, 1e-6], ["b", 1, 1e-6]]
        self.make_data(2)

    def make_data(self, count):
        self.rows = []
        self.records = {"a": [], "b": []}
        self.meta = {"windows": [], "config": {
            "pacf_cutoff": 0.01, "sensitivity_cutoffs": [0.005, 0.0]}}
        for pos, (label, start) in enumerate((("a", 2), ("b", 6))):
            for block in range(count):
                self.rows.append([label, block, "ok", 1e-6])
                d = (start + 2 * block) * 1e-6
                self.records[label].append({
                    "block": block, KEY: {"0.005": d, "0": d + 1e-6}})
            self.meta["windows"].append({
                "label": label, "xi_measured_nm": pos,
                "diagnostics": {"diffusion": {"blocks": self.records[label]}}})

    def save_tables(self):
        write_table(self.windows,
                    ["label", "xi_measured_nm", "diffusion_pacf_cm2_s_mean"],
                    self.window_rows)
        write_table(self.blocks, ["label", "block", "pacf_status", "pacf_D_cm2_s"],
                    self.rows)

    def read(self, cutoff=0.005, *, blocks=True, metadata=True):
        self.save_tables()
        return read_diffusion_series(
            self.windows, self.blocks if blocks else None, "pacf",
            self.meta if metadata else {}, cutoff, 0.5)

    def run_profile(self, minimum=3):
        self.save_tables()
        path = self.root / "metadata.json"
        self.meta["config"]["min_valid_blocks"] = minimum
        path.write_text(json.dumps(self.meta), encoding="utf-8")
        pmf = self.root / "flat.xvg"
        pmf.write_text("0 0\n1 0\n", encoding="utf-8")
        return run_permeability(PermeabilityConfig(
            pmf_path=pmf, windows_path=self.windows, output_prefix=self.root / "out",
            path_mode="symmetric-full", metadata_path=path,
            diffusion_blocks_path=self.blocks, pacf_sensitivity_cutoff=0.005,
            pmf_x_sign="as-is", pmf_zero="none", energy_unit="kcal",
            temperature_K=310.15, max_diffusion_gap_nm=1.1, max_pmf_gap_nm=1.1,
        )).results[0]

    def test_t01_metadata_alone_must_not_return_primary(self):
        with self.assertRaisesRegex(ConfigurationError, "--diffusion-blocks"):
            self.read(blocks=False)

    def test_t02_primary_point_only_still_works(self):
        for metadata in (True, False):
            series = self.read(None, blocks=False, metadata=metadata)
            np.testing.assert_array_equal(series.point_cm2_s, [1e-6, 1e-6])
            self.assertIsNone(series.blocks_cm2_s)
            self.assertEqual(series.block_ids, ())

    def test_t03_paired_alternates_survive_independent_row_permutations(self):
        self.rows = [self.rows[i] for i in (2, 1, 3, 0)]
        self.meta["windows"].reverse()
        self.records["a"].reverse()
        self.window_rows.reverse()
        assert_profile(self.read(), (0, 1), [[2, 6], [4, 8]], [3, 7])

    def test_t04_blocks_without_metadata(self):
        with self.assertRaisesRegex(ConfigurationError, "--metadata"):
            self.read(metadata=False)

    def test_t04_both_files_missing(self):
        with self.assertRaises(ConfigurationError) as error:
            self.read(metadata=False, blocks=False)
        for flag in ("--metadata", "--diffusion-blocks"):
            self.assertIn(flag, str(error.exception))

    def check_invalid_cutoff(self, value):
        # An invalid input must remain invalid even if the file has that key.
        self.meta["config"]["sensitivity_cutoffs"].append(value)
        for blocks in self.records.values():
            for block in blocks:
                block[KEY][str(value)] = 7e-6
        with self.assertRaises(ConfigurationError) as error:
            self.read(value)
        # A missing-key exception for NaN is not input validation.
        self.assertIn("cutoff", str(error.exception).lower())
        self.assertRegex(str(error.exception), r"(?i)finite|invalid|range|must|0\s*<=|\[0")

    def test_t05_negative(self):
        self.check_invalid_cutoff(-0.01)

    def test_t05_one(self):
        self.check_invalid_cutoff(1.0)

    def test_t05_nan(self):
        self.check_invalid_cutoff(float("nan"))

    def test_t05_infinity(self):
        self.check_invalid_cutoff(float("inf"))

    def test_t05_missing_saved_key_identifies_affected_record(self):
        del self.records["b"][1][KEY]["0.005"]
        with self.assertRaises(ConfigurationError) as error:
            self.read()
        message = str(error.exception)
        self.assertRegex(message, r"(?i)label\s*['\"]?b\b")
        self.assertRegex(message, r"(?i)block\s*1\b")
        self.assertIn("0.005", message)

    def test_t06_zero_selects_full_lag(self):
        assert_profile(self.read(0.0), (0, 1), [[3, 7], [5, 9]], [4, 8])

    def test_t06_tiny_positive_must_not_select_zero(self):
        with self.assertRaises(ConfigurationError):
            self.read(1e-13)

    def test_t06_duplicate_numeric_aliases_are_ambiguous(self):
        self.records["a"][0][KEY]["5e-3"] = 99e-6
        with self.assertRaises(ConfigurationError):
            self.read()

    def test_t06_grid_collision_after_key_formatting(self):
        # Both grid entries serialize as "0.005" with the legacy :g format.
        self.meta["config"]["sensitivity_cutoffs"].append(0.0050000001)
        with self.assertRaises(ConfigurationError):
            self.read()

    def test_t07_duplicate_master_label(self):
        self.window_rows.append(["a", 2, 1e-6])
        with self.assertRaises(ConfigurationError):
            self.read()

    def test_t07_duplicate_metadata_label(self):
        self.meta["windows"].append(self.meta["windows"][0].copy())
        with self.assertRaises(ConfigurationError):
            self.read()

    def test_t07_duplicate_metadata_block(self):
        self.records["b"].append({"block": 0, KEY: {"0.005": 90e-6}})
        with self.assertRaises(ConfigurationError):
            self.read()

    def test_t07_duplicate_table_block(self):
        self.rows.append(self.rows[0].copy())
        with self.assertRaises(ConfigurationError):
            self.read()

    def test_t07_missing_metadata_block(self):
        self.records["a"].pop()
        with self.assertRaises(ConfigurationError):
            self.read()

    def test_t07_missing_table_row_is_different_from_a_failed_status(self):
        # Three complete profiles remain, but the files disagree about ID 3.
        self.make_data(4)
        self.rows.pop()
        with self.assertRaises(ConfigurationError):
            self.read()

    def test_t07_missing_metadata_label(self):
        self.meta["windows"].pop()
        with self.assertRaises(ConfigurationError):
            self.read()

    def test_t07_conflicting_measured_depth(self):
        self.meta["windows"][1]["xi_measured_nm"] = 9.5
        with self.assertRaises(ConfigurationError):
            self.read()

    def test_t07_extra_labels_outside_selected_windows(self):
        self.rows.append(["unused", 0, "ok", 1e-6])
        self.meta["windows"].append({"label": "unused", "xi_measured_nm": 2.0})
        assert_profile(self.read(), (0, 1), [[2, 6], [4, 8]], [3, 7])

    def check_exclusion(self, value):
        self.make_data(4)
        self.records["a"][1][KEY]["0.005"] = value
        series = self.read()
        self.assertEqual(series.qc_counts["invalid_block_rows"], 1)
        assert_profile(series, (0, 2, 3), [[2, 6], [6, 10], [8, 12]],
                       [16 / 3, 28 / 3])

    def test_t08_null_is_an_unavailable_estimate(self):
        self.check_exclusion(None)

    def test_t08_nonpositive_estimate(self):
        self.check_exclusion(-1e-6)

    def test_t08_zero_diffusion_is_unusable(self):
        self.check_exclusion(0.0)

    def test_t08_nonfinite_estimate(self):
        self.check_exclusion(float("nan"))

    def test_t08_failed_status_excludes_profile_from_mean_and_draws(self):
        self.make_data(4)
        self.rows[1][2] = "failed"
        result = self.run_profile()
        np.testing.assert_allclose(result.diffusion_cm2_s,
                                   [16e-6 / 3, 28e-6 / 3], rtol=1e-12, atol=0)
        self.assertEqual([d["diffusion_block"] for d in result.draws], [0, 2, 3])

    def test_t08_failed_primary_may_omit_sensitivity_map(self):
        # A failed primary estimator never wrote a sensitivity map. The block
        # identity still exists in both inputs and the other three are valid.
        self.make_data(4)
        self.rows[1][2:] = ["failed", ""]
        self.records["a"][1] = {"block": 1, "pacf_status": "failed"}
        result = self.run_profile()
        self.assertEqual(result.diffusion_block_ids, (0, 2, 3))
        np.testing.assert_allclose(result.diffusion_cm2_s,
                                   [16e-6 / 3, 28e-6 / 3], rtol=1e-12, atol=0)

    def test_t09_three_per_window_but_only_two_in_common(self):
        self.make_data(4)
        self.rows[3][2] = self.rows[4][2] = "failed"
        with self.assertRaisesRegex(ConfigurationError, "(?i)block"):
            self.run_profile()

    def test_t09_disjoint_sets_cannot_return_primary_from_reader(self):
        self.rows[1][2] = self.rows[2][2] = "failed"
        with self.assertRaisesRegex(ConfigurationError, "(?i)block"):
            self.read()

    def test_t09_disjoint_sets_rejected_by_workflow(self):
        self.rows[1][2] = self.rows[2][2] = "failed"
        with self.assertRaisesRegex(ConfigurationError, "(?i)block"):
            self.run_profile(minimum=2)

    def test_t09_exactly_three_shared_profiles(self):
        self.make_data(3)
        result = self.run_profile()
        np.testing.assert_allclose(result.diffusion_cm2_s, [4e-6, 8e-6],
                                   rtol=1e-12, atol=0)
        self.assertEqual([d["diffusion_block"] for d in result.draws], [0, 1, 2])


class IntegrationBoundary(unittest.TestCase):
    def test_t11_first_sample_equal_to_threshold_includes_final_trapezoid(self):
        curve = np.array([1.0, 0.5, 0.01, 0.3])
        # Unit time step. Trapezoids have areas 0.75, 0.255 and 0.155.
        for cutoff, end, area, reached in ((0.01, 2, 1.005, True),
                                           (0.005, 3, 1.16, False),
                                           (0.0, 3, 1.16, False)):
            integral = integrate_until_cutoff(curve, 1.0, cutoff)
            self.assertEqual(integral.last_index, end)
            self.assertEqual(integral.cutoff_reached, reached)
            self.assertEqual(integral.cutoff, cutoff)
            np.testing.assert_allclose(integral.integral_A2_fs, area,
                                       rtol=1e-12, atol=0)

    def test_t11_zero_uses_negative_tail_and_rejects_nonpositive_area(self):
        with self.assertRaises(EstimatorError):
            integrate_until_cutoff(np.array([1.0, 0.0, -2.0]), 1.0, 0.0)

    def test_t11_crossing_at_final_sample_is_reached(self):
        result = integrate_until_cutoff(np.array([1.0, 0.5, 0.01]), 1.0, 0.01)
        self.assertEqual(result.last_index, 2)
        self.assertTrue(result.cutoff_reached)
        np.testing.assert_allclose(result.integral_A2_fs, 1.005, rtol=1e-12, atol=0)


if __name__ == "__main__":
    unittest.main()
