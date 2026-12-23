import builtins
import unittest
from unittest.mock import patch

import numpy as np

from a1_analysis.errors import DependencyError, EstimatorError
from a1_analysis.timeseries.correlation import (
    autocorrelation,
    autocorrelation_direct,
    autocorrelation_fft_chunked,
    autocorrelation_fft_cpu,
    autocorrelation_fft_legacy,
    central_velocity,
    subtract_mean,
)


class TestCorrelationBackends(unittest.TestCase):
    def setUp(self):
        self.values = np.random.default_rng(44).normal(size=101)

    def test_full_and_chunked_fft_match_direct_for_every_lag(self):
        direct = autocorrelation_direct(self.values, self.values.size, 10**9)
        full = autocorrelation_fft_cpu(self.values, self.values.size, workers=2)[0]
        chunked = autocorrelation_fft_chunked(
            self.values, self.values.size, chunk_samples=11, workers=2)[0]
        np.testing.assert_allclose(full, direct, rtol=2e-13, atol=2e-13)
        np.testing.assert_allclose(chunked, direct, rtol=2e-13, atol=2e-13)

    def test_legacy_power_two_path_matches_historical_expression_exactly(self):
        result, nfft, _ = autocorrelation_fft_legacy(self.values, 30)
        expected_fft = np.fft.rfft(self.values, n=nfft)
        expected = np.fft.irfft(
            expected_fft * np.conjugate(expected_fft), n=nfft)[:30]
        expected /= np.arange(101, 71, -1)
        np.testing.assert_array_equal(result, expected)
        self.assertEqual(nfft, 256)

    def test_direct_cost_guard_prevents_accidental_quadratic_run(self):
        with self.assertRaisesRegex(EstimatorError, "direct correlation"):
            autocorrelation_direct(self.values, 100, max_operations=10)

    def test_explicit_chunk_and_auto_backend_provenance(self):
        output = autocorrelation(
            self.values, 20, backend="auto", chunk_samples=9,
            memory_limit_mib=64)
        self.assertEqual(output.backend, "cpu")
        self.assertEqual(output.algorithm, "fft-chunked")

    def test_memory_budget_automatically_selects_a_working_chunk(self):
        values = np.random.default_rng(9).normal(size=50_000)
        output = autocorrelation(values, 1000, memory_limit_mib=1)
        self.assertEqual(output.algorithm, "fft-chunked")
        self.assertLessEqual(output.estimated_peak_mib, 1.0)
        expected = autocorrelation_direct(values, 20, max_operations=10**9)
        np.testing.assert_allclose(output.values[:20], expected,
                                   rtol=2e-12, atol=2e-12)

    def test_gpu_failure_is_explicit_or_opt_in_fallback(self):
        original_import = builtins.__import__

        def blocked(name, *args, **kwargs):
            if name == "cupy":
                raise ImportError("synthetic missing cupy")
            return original_import(name, *args, **kwargs)

        with patch("builtins.__import__", side_effect=blocked):
            with self.assertRaises(DependencyError):
                autocorrelation(self.values, 20, backend="gpu",
                                memory_limit_mib=64)
            output = autocorrelation(
                self.values, 20, backend="gpu", allow_cpu_fallback=True,
                memory_limit_mib=64)
        self.assertEqual(output.backend, "cpu")
        self.assertIn("CuPy", output.fallback_reason)

    def test_legacy_mode_never_silently_switches_to_chunked_rounding(self):
        with self.assertRaisesRegex(EstimatorError, "legacy bitwise FFT"):
            autocorrelation(self.values, 20, mode="python-legacy",
                            memory_limit_mib=0)

    def test_centering_and_central_velocity_contract(self):
        centered, mean = subtract_mean(np.array([1.0, 2.0, 4.0, 8.0]))
        self.assertEqual(mean, 3.75)
        self.assertAlmostEqual(centered.mean(), 0.0)
        velocity = central_velocity(centered, 2.0)
        np.testing.assert_allclose(velocity.mean(), 0.0, atol=1e-15)


if __name__ == "__main__":
    unittest.main()
