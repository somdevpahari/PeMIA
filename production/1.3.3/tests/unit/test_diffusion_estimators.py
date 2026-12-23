import unittest
from unittest.mock import patch

import numpy as np

from a1_analysis.errors import EstimatorError
from a1_analysis.models import AnalysisConfig
from a1_analysis.timeseries.estimator import (
    CM2_S_TO_NM2_NS,
    _estimate_one,
    analyze_diffusion_series,
    block_slices,
)
from a1_analysis.timeseries.fitting import (
    DsFitConfig,
    _corrected_bracket,
    fit_ds_intercept,
)
from a1_analysis.timeseries.integration import (
    integrate_until_cutoff,
    pacf_diffusion_cm2_s,
)
from a1_analysis.timeseries.types import SampledSeries


def ou_process(n=20000, dt_fs=2.0):
    rng = np.random.default_rng(2026)
    coefficient = float(np.exp(-dt_fs / 200.0))
    noise = float(np.sqrt(1.0 - coefficient**2))
    values = np.empty(n)
    values[0] = rng.normal()
    for index in range(1, n):
        values[index] = coefficient * values[index - 1] + rng.normal(scale=noise)
    return values


def sampled(values, dt_fs=2.0):
    values_nm = np.asarray(values) / 10.0
    return SampledSeries(
        np.arange(values_nm.size) * dt_fs / 1000.0, values_nm, dt_fs,
        {"stationarity_segment_means_nm": np.asarray([
             part.mean() for part in np.array_split(values_nm, 10)]),
         "coordinate_variance_nm2": float(values_nm.var())})


class TestPacf(unittest.TestCase):
    def test_cutoff_uses_physical_lag_and_positive_integral(self):
        result = integrate_until_cutoff(np.array([4.0, 2.0, .2, -.1]), 2.0, .1)
        self.assertEqual(result.last_index, 2)
        self.assertEqual(result.last_lag_ps, .004)
        self.assertAlmostEqual(result.integral_A2_fs, 8.2)
        self.assertTrue(result.cutoff_reached)
        self.assertAlmostEqual(pacf_diffusion_cm2_s(4.0, result), 16 / 8.2 * .1)

    def test_first_cutoff_crossing_excludes_later_rebound(self):
        result = integrate_until_cutoff(
            np.array([1.0, 0.4, 0.01, 0.8, 0.7]), 1.0, 0.01)
        self.assertEqual(result.last_index, 2)
        self.assertTrue(result.cutoff_reached)
        self.assertAlmostEqual(result.integral_A2_fs, 0.905)

    def test_unreached_cutoff_integrates_to_cap_and_is_flagged(self):
        result = integrate_until_cutoff(
            np.array([1.0, 0.4, 0.2, 0.1]), 1.0, 0.01)
        self.assertEqual(result.last_index, 3)
        self.assertFalse(result.cutoff_reached)
        self.assertAlmostEqual(result.integral_A2_fs, 1.15)

    def test_nonpositive_integral_is_rejected(self):
        with self.assertRaisesRegex(EstimatorError, "non-positive"):
            integrate_until_cutoff(np.array([1.0, -4.0, -4.0]), 1.0, 0.0)


class TestCompatibilityAndFitting(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.position_A = ou_process()

    def test_python_legacy_golden_ou_result(self):
        config = AnalysisConfig(
            peptide="", out="x", diffusion_mode="python-legacy",
            max_lag_ps=10.0, pacf_cutoff=0.0, memory_limit_mib=64,
            compute_full_series=False)
        result = _estimate_one(
            self.position_A, 2.0,
            frozenset(("diffusion-pacf", "diffusion-vacf")), config)
        # NumPy's AVX-512 and baseline paths differ by 9.2e-17 on this fit.
        self.assertAlmostEqual(result["vacf_intercept_A2_fs"],
                               0.006505674748405922, delta=2e-16)
        self.assertAlmostEqual(result["vacf_slope"],
                               0.0403774803384837, places=15)
        self.assertAlmostEqual(result["vacf_r2"],
                               0.9992935719795693, places=15)
        self.assertEqual(result["correlation_algorithm"], "fft-legacy-power2")

    def test_corrected_fit_reports_standard_and_legacy_r2(self):
        config = AnalysisConfig(
            peptide="", out="x", max_lag_ps=10.0, memory_limit_mib=64,
            ds_root_scan_points=128, ds_fit_points=128,
            compute_full_series=False)
        result = _estimate_one(
            self.position_A, 2.0, frozenset(("diffusion-vacf",)), config)
        self.assertEqual(result["vacf_status"], "ok")
        self.assertTrue(np.isfinite(result["vacf_r2"]))
        self.assertNotEqual(result["vacf_r2"], result["vacf_legacy_r2"])

    def test_invalid_vacf_has_actionable_fit_failure(self):
        vacf = np.zeros(100)
        with self.assertRaises(EstimatorError):
            fit_ds_intercept(vacf, 2, 1, 1, DsFitConfig())

    def test_corrected_root_grid_resolves_near_bound_and_never_bridges_nan(self):
        bracket = _corrected_bracket(
            lambda value: value - 1.84e-6, 1e-6, .02, 128)
        self.assertIsNotNone(bracket)
        self.assertLessEqual(bracket[0], 1.84e-6)
        self.assertGreaterEqual(bracket[1], 1.84e-6)
        gap = _corrected_bracket(
            lambda value: -1.0 if value < .4 else
            (float("nan") if value < .6 else 1.0), .1, 1.0, 128)
        self.assertIsNone(gap)


class TestBlockWorkflow(unittest.TestCase):
    def config(self, **updates):
        config = AnalysisConfig(
            peptide="", out="x", analyses=("diffusion-pacf",), nblocks=4,
            max_lag_ps=1.0, memory_limit_mib=64, compute_full_series=False,
            max_coordinate_jump_nm=None)
        for key, value in updates.items():
            setattr(config, key, value)
        return config

    def test_half_open_blocks_never_share_samples_and_legacy_does(self):
        corrected = block_slices(21, 4, "half-open", "corrected")
        self.assertEqual(sum(item.stop - item.start for item in corrected), 21)
        self.assertEqual(corrected[0].stop, corrected[1].start)
        legacy = block_slices(21, 4, "inclusive-legacy", "python-legacy")
        self.assertEqual(legacy[0].stop - 1, legacy[1].start)
        self.assertEqual(sum(item.stop - item.start for item in legacy), 24)

    def test_pacf_only_skips_vacf_and_converts_units(self):
        output = analyze_diffusion_series(
            sampled(ou_process(12000)), ("diffusion-pacf",), self.config())
        self.assertNotIn("diffusion_vacf_cm2_s", output.series)
        cm = output.series["diffusion_pacf_cm2_s"][0]
        self.assertAlmostEqual(output.series["diffusion_pacf_nm2_ns"][0],
                               cm * CM2_S_TO_NM2_NS)
        self.assertEqual(output.diagnostics["diffusion_status"], "ok")

    def test_estimator_failure_is_partial_by_default_and_strict_on_request(self):
        source = sampled(ou_process(8000))
        config = self.config(analyses=("diffusion-pacf", "diffusion-vacf"))
        with patch("a1_analysis.timeseries.estimator.fit_ds_intercept",
                   side_effect=EstimatorError("synthetic fit failure")):
            output = analyze_diffusion_series(
                source, ("diffusion-pacf", "diffusion-vacf"), config)
        self.assertEqual(output.diagnostics["diffusion_status"], "partial")
        self.assertTrue(np.all(np.isnan(output.blocks["diffusion_vacf_cm2_s"])))
        config.require_all_estimators = True
        with patch("a1_analysis.timeseries.estimator.fit_ds_intercept",
                   side_effect=EstimatorError("synthetic fit failure")), \
                self.assertRaisesRegex(EstimatorError, "block 0 vacf"):
            analyze_diffusion_series(
                source, ("diffusion-pacf", "diffusion-vacf"), config)

    def test_spring_override_requires_explicit_mass_and_temperature(self):
        config = self.config(spring_k_kj_mol_nm2=1000.0)
        with self.assertRaisesRegex(EstimatorError, "mass-amu"):
            analyze_diffusion_series(sampled(ou_process(8000)),
                                     ("diffusion-pacf",), config)


if __name__ == "__main__":
    unittest.main()
