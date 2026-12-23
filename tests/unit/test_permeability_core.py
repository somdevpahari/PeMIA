import tempfile
import unittest
from pathlib import Path

import numpy as np

from a1_analysis.errors import ConfigurationError
from a1_analysis.permeability.core import (
    assess_histogram_support,
    endpoint_diffusion_bounds,
    integrate_resistance,
    interpolate_diffusion,
    resolve_pmf_sign,
    select_integration_grid,
    zero_pmf_profiles,
)
from a1_analysis.permeability.readers import (
    read_diffusion_series,
    read_histogram,
    read_pmf,
)
from a1_analysis.permeability.uncertainty import propagate_uncertainty


class TestPermeabilityCore(unittest.TestCase):
    def test_constant_profile_has_analytic_half_and_symmetric_full_result(self):
        xi = np.asarray([0.0, 0.5, 1.0])
        pmf = np.zeros(3)
        diffusion = np.full(3, 2.0e-6)
        half = integrate_resistance(xi, pmf, diffusion, 300.0, 1.0)
        full = integrate_resistance(xi, pmf, diffusion, 300.0, 2.0)
        self.assertAlmostEqual(half.resistance, 0.05, places=14)
        self.assertAlmostEqual(half.permeability, 20.0, places=12)
        self.assertAlmostEqual(full.resistance, 0.10, places=14)
        self.assertAlmostEqual(full.permeability, 10.0, places=12)
        np.testing.assert_allclose(half.cumulative_fraction, [0.0, 0.5, 1.0])

    def test_bulk_zero_makes_constant_energy_offset_invariant(self):
        xi = np.asarray([0.0, 0.5, 1.0])
        profiles = np.asarray([[4.0, 2.0, 0.0], [11.0, 9.0, 7.0]])
        zeroed, offsets = zero_pmf_profiles(xi, profiles, "bulk", 1.0)
        np.testing.assert_allclose(zeroed[0], zeroed[1])
        np.testing.assert_allclose(offsets, [0.0, 7.0])

    def test_sign_auto_uses_coordinate_coverage_and_reports_ambiguity(self):
        raw = np.asarray([-2.0, -1.0, 0.0])
        diffusion = np.asarray([0.0, 1.0, 2.0])
        sign, transformed, order = resolve_pmf_sign(raw, diffusion, "auto")
        self.assertEqual(sign, "negate")
        np.testing.assert_allclose(transformed, [0.0, 1.0, 2.0])
        np.testing.assert_array_equal(order, [2, 1, 0])
        with self.assertRaisesRegex(ConfigurationError, "ambiguous"):
            resolve_pmf_sign(np.asarray([-1.0, 0.0, 1.0]), diffusion, "auto")

    def test_log_linear_diffusion_uses_geometric_midpoint(self):
        interpolated = interpolate_diffusion(
            np.asarray([0.0, 1.0]), np.asarray([1.0e-8, 1.0e-6]),
            np.asarray([0.0, 0.5, 1.0]), "log-linear")
        np.testing.assert_allclose(interpolated, [1.0e-8, 1.0e-7, 1.0e-6])

    def test_constant_endpoint_mode_extends_without_log_extrapolation(self):
        interpolated = interpolate_diffusion(
            np.asarray([0.1, 0.2]), np.asarray([1.0e-8, 1.0e-6]),
            np.asarray([0.0, 0.1, 0.15, 0.2, 0.3]), "log-linear",
            endpoint_mode="constant")
        np.testing.assert_allclose(
            interpolated, [1.0e-8, 1.0e-8, 1.0e-7, 1.0e-6, 1.0e-6])

    def test_grid_selection_rejects_extrapolation_and_internal_gaps(self):
        pmf = np.asarray([0.0, 0.1, 0.2, 0.3])
        with self.assertRaisesRegex(ConfigurationError, "does not cover"):
            select_integration_grid(
                pmf, np.asarray([0.1, 0.2, 0.3]), None, None,
                "strict", 0.11, 0.11)
        with self.assertRaisesRegex(ConfigurationError, "internal gap"):
            select_integration_grid(
                pmf, np.asarray([0.0, 0.1, 0.3]), None, None,
                "strict", 0.11, 0.15)

    def test_snap_and_support_clamp_have_explicit_distance_limits(self):
        pmf = np.asarray([0.0, 0.1, 0.2])
        selected, _, messages = select_integration_grid(
            pmf, np.asarray([0.0005, 0.1, 0.2]), None, None,
            "snap", 0.11, 0.11, endpoint_tolerance_nm=0.001)
        np.testing.assert_allclose(selected, pmf)
        self.assertIn("numerical snap", messages[0])
        with self.assertRaisesRegex(ConfigurationError, "endpoint tolerance"):
            select_integration_grid(
                pmf, np.asarray([0.01, 0.1, 0.2]), None, None,
                "snap", 0.11, 0.11, endpoint_tolerance_nm=0.001)
        selected, _, messages = select_integration_grid(
            pmf, np.asarray([0.1, 0.2]), None, None,
            "support-clamp", 0.11, 0.11, max_support_extension_nm=0.12)
        np.testing.assert_allclose(selected, pmf)
        self.assertIn("constant D", messages[0])

    def test_histogram_support_checks_every_extended_pmf_bin(self):
        diagnostics = assess_histogram_support(
            np.asarray([-0.2, -0.1, 0.0]),
            np.asarray([[0.0, 8.0], [2.0, 8.0], [1.0, 1.0]]),
            "negate", np.asarray([0.0, 0.1, 0.2]),
            np.asarray([0.15, 0.2]), 0.1, 1)
        self.assertEqual(diagnostics["extended_pmf_points"], 2)
        self.assertAlmostEqual(
            diagnostics["minimum_relative_count_in_extension"], 0.2)
        with self.assertRaisesRegex(ConfigurationError, "below the requested"):
            assess_histogram_support(
                np.asarray([-0.2, -0.1, 0.0]),
                np.asarray([[0.0, 8.0], [2.0, 8.0], [1.0, 1.0]]),
                "negate", np.asarray([0.0, 0.1, 0.2]),
                np.asarray([0.15, 0.2]), 0.25, 1)

    def test_endpoint_sensitivity_uses_first_two_measured_values(self):
        low, high = endpoint_diffusion_bounds(
            np.asarray([0.1, 0.2, 0.3]),
            np.asarray([4.0e-8, 2.0e-8, 8.0e-8]),
            np.asarray([0.0, 0.1, 0.2, 0.3]), "linear")
        self.assertEqual(low[0], 2.0e-8)
        self.assertEqual(high[0], 4.0e-8)
        np.testing.assert_allclose(low[1:], high[1:])

    def test_uncertainty_cartesian_product_preserves_profile_draws(self):
        xi = np.asarray([0.0, 1.0])
        pmfs = np.asarray([[0.0, 0.0], [0.0, 0.1]])
        diffusions = np.asarray([[1.0e-6, 1.0e-6], [2.0e-6, 2.0e-6]])
        draws, scalar, profile = propagate_uncertainty(
            xi, pmfs, diffusions, 300.0, 1.0, 0.95,
            True, True, (0, 1))
        self.assertEqual(len(draws), 4)
        self.assertEqual(scalar["draw_count"], 4)
        self.assertEqual({draw["diffusion_block"] for draw in draws}, {0, 1})
        self.assertEqual(profile["pmf_median"].shape, (2,))

    def test_wham_bootstrap_rounding_tolerance(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pmf = root / "pmf.xvg"
            bootstrap = root / "boot.xvg"
            pmf.write_text(
                '# Command line: gmx wham -temp 310.15 -unit kCal\n'
                '@ yaxis label "E (kcal mol-1)"\n'
                '-1.0000000 0\n0.0000000 1\n')
            bootstrap.write_text(
                '-0.9999999 0\n0.0000001 1\n&\n'
                '-0.9999999 0.1\n0.0000001 1.1\n&\n')
            value = read_pmf(pmf, bootstrap)
        self.assertEqual(value.detected_energy_unit, "kcal")
        self.assertAlmostEqual(value.detected_temperature_K, 310.15)
        self.assertEqual(value.bootstrap_raw.shape, (2, 2))

    def test_wham_histogram_reader_preserves_window_columns(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hist.xvg"
            path.write_text(
                '@ title "Umbrella histograms"\n'
                '-0.1 1 2\n0.0 3 4\n')
            histogram = read_histogram(path)
        np.testing.assert_allclose(histogram.xi_raw_nm, [-0.1, 0.0])
        np.testing.assert_allclose(histogram.counts_by_window, [[1, 2], [3, 4]])

    def test_saved_pacf_cutoff_replaces_point_and_block_profiles(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            windows = root / "windows.tsv"
            blocks = root / "blocks.tsv"
            windows.write_text(
                "label\txi_measured_nm\tdiffusion_pacf_cm2_s_mean\n"
                "a\t0\t1e-6\n"
                "b\t1\t1e-6\n")
            blocks.write_text(
                "label\tblock\tpacf_status\tpacf_D_cm2_s\t"
                "pacf_cutoff_last_lag_ps\tcorrelation_last_lag_ps\n"
                "a\t0\tok\t1e-6\t0.5\t1\n"
                "b\t0\tok\t1e-6\t0.5\t1\n"
                "a\t1\tok\t1e-6\t0.5\t1\n"
                "b\t1\tok\t1e-6\t0.5\t1\n")
            metadata = {"windows": []}
            for label, values in (("a", (2.0e-6, 4.0e-6)),
                                  ("b", (6.0e-6, 8.0e-6))):
                metadata["windows"].append({
                    "label": label,
                    "diagnostics": {"diffusion": {"blocks": [
                        {"block": index,
                         "pacf_sensitivity_cm2_s": {"0.005": value}}
                        for index, value in enumerate(values)]}}})
            series = read_diffusion_series(
                windows, blocks, "pacf", metadata, 0.005, 0.5)
        np.testing.assert_allclose(series.point_cm2_s, [3.0e-6, 7.0e-6])
        np.testing.assert_allclose(
            series.blocks_cm2_s,
            [[2.0e-6, 6.0e-6], [4.0e-6, 8.0e-6]])


if __name__ == "__main__":
    unittest.main()
