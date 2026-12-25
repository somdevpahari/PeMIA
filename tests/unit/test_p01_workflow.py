"""Synthetic P01 permeability workflow and command-line regression tests."""

import json
import os
from dataclasses import replace
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

import pemia
from pemia.errors import ConfigurationError
from pemia.permeability import PermeabilityConfig, run_permeability


class TestPACFSensitivityWorkflow(unittest.TestCase):
    """Two endpoints on a flat PMF with paired block profiles, all in cm²/s."""

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = root = Path(temp.name)
        self.config = PermeabilityConfig(
            pmf_path=root / "pmf.xvg", windows_path=root / "windows.tsv",
            metadata_path=root / "metadata.json",
            diffusion_blocks_path=root / "blocks.tsv",
            output_prefix=root / "out", path_mode="symmetric-full",
            temperature_K=310.15, energy_unit="kcal",
            pmf_x_sign="as-is", pmf_zero="none",
            max_pmf_gap_nm=1.1, max_diffusion_gap_nm=1.1,
            min_valid_blocks=2, pacf_sensitivity_cutoff=0.005)
        self.config.pmf_path.write_text("0 0\n1 0\n")
        # VACF is deliberately inconsistent: a's block mean is 3e-6, not 5e-6.
        # This must produce the same warning with or without a PACF request.
        self.config.windows_path.write_text(
            "label\txi_measured_nm\tdiffusion_pacf_cm2_s_mean\tdiffusion_vacf_cm2_s_mean\n"
            "a\t0\t1e-6\t5e-6\nb\t1\t1e-6\t9e-6\n")
        self.config.diffusion_blocks_path.write_text(
            "label\tblock\tpacf_status\tpacf_D_cm2_s\tpacf_cutoff_last_lag_ps\t"
            "correlation_last_lag_ps\tvacf_status\tvacf_D_cm2_s\tvacf_r2\n"
            "a\t0\tok\t1e-6\t0.5\t1\tok\t2e-6\t0.99\n"
            "a\t1\tok\t1e-6\t0.5\t1\tok\t4e-6\t0.99\n"
            "b\t0\tok\t1e-6\t0.5\t1\tok\t8e-6\t0.99\n"
            "b\t1\tok\t1e-6\t0.5\t1\tok\t1e-5\t0.99\n")
        windows = []
        for label, values in (("a", (2e-6, 4e-6)), ("b", (6e-6, 8e-6))):
            blocks = [
                {"block": index, "pacf_sensitivity_cm2_s": {"0.005": value}}
                for index, value in enumerate(values)]
            windows.append({"label": label, "diagnostics": {"diffusion": {"blocks": blocks}}})
        self.config.metadata_path.write_text(json.dumps({
            "config": {"pacf_cutoff": 0.01, "sensitivity_cutoffs": [0.005]},
            "windows": windows}))

    def _check_duplicate_primary(self, estimator, status):
        # 00 and 0 are the same block. Neither a changed draw nor a failed
        # row may replace, or coexist with, a successful row for this key.
        with self.config.diffusion_blocks_path.open("a") as stream:
            stream.write(f"a\t00\t{status}\t7e-6\t0.5\t1\t{status}\t9e-6\t0.99\n")
        config = replace(self.config, estimators=(estimator,),
                         pacf_sensitivity_cutoff=None, qc_policy="ignore")
        with self.assertRaisesRegex(ConfigurationError, "duplicate.*'a'.*block 0"):
            run_permeability(config)

    def test_primary_pacf_duplicate_value(self):
        self._check_duplicate_primary("pacf", "ok")

    def test_primary_pacf_duplicate_failure(self):
        self._check_duplicate_primary("pacf", "failed")

    def test_primary_vacf_duplicate_value(self):
        self._check_duplicate_primary("vacf", "ok")

    def test_primary_vacf_duplicate_failure(self):
        self._check_duplicate_primary("vacf", "failed")

    def test_t10_reject_pacf_cutoff_with_vacf_only(self):
        with self.assertRaisesRegex(ConfigurationError, "(?i)pacf"):
            run_permeability(replace(self.config, estimators=("vacf",)))

    def _check_mixed(self, order):
        control = run_permeability(replace(
            self.config, estimators=("vacf",), pacf_sensitivity_cutoff=None))
        self.assertTrue(any("VACF" in msg for msg in control.qc_messages))
        mixed = run_permeability(replace(self.config, estimators=order))
        results = {r.estimator: r for r in mixed.results}
        np.testing.assert_allclose(results["pacf"].diffusion_cm2_s, [3e-6, 7e-6],
                                   rtol=1e-12, atol=0)
        vacf = results["vacf"]
        reference = control.results[0]
        np.testing.assert_array_equal(vacf.diffusion_cm2_s, reference.diffusion_cm2_s)
        self.assertEqual(vacf.permeability_cm_s, reference.permeability_cm_s)
        self.assertEqual(vacf.draws, reference.draws)
        self.assertEqual([s for s in mixed.qc_messages if "VACF" in s],
                         [s for s in control.qc_messages if "VACF" in s])
        self.assertEqual(mixed.provisional, control.provisional)

    def test_t10_mixed_pacf_first_preserves_vacf(self):
        self._check_mixed(("pacf", "vacf"))

    def test_t10_mixed_vacf_first_preserves_vacf(self):
        self._check_mixed(("vacf", "pacf"))

    def _cli(self, *extra):
        # Exercise the real entry point using the same package as this test.
        env = os.environ.copy()
        env["PYTHONPATH"] = str(Path(pemia.__file__).resolve().parents[1])
        return subprocess.run([
            sys.executable, "-m", "pemia", "permeability",
            "--pmf", "pmf.xvg", "--windows", "windows.tsv",
            "--metadata", "metadata.json", "--out", "out",
            "--estimators", "pacf", "--path", "symmetric-full",
            "--temperature-k", "310.15", "--energy-unit", "kcal",
            "--pmf-x-sign", "as-is", "--pmf-zero", "none",
            "--max-pmf-gap-nm", "1.1", "--max-diffusion-gap-nm", "1.1",
            "--pacf-sensitivity-cutoff", "0.005", "--no-plots", *extra],
            cwd=self.root, env=env, capture_output=True, text=True, timeout=60)

    def _check_missing_blocks(self, policy):
        saved = self.root / "out_permeability_summary.tsv"
        original = b"previous result\n"
        saved.write_bytes(original)
        process = self._cli("--qc-policy", policy, "--overwrite")
        outputs = {p.name: p.read_bytes() for p in self.root.glob("out_*")
                   if p.suffix != ".log"}
        self.assertEqual(process.returncode, 2, (
            f"files={sorted(outputs)}, summary preserved={outputs.get(saved.name) == original}, "
            f"stderr={process.stderr}"))
        self.assertIn("--diffusion-blocks", process.stderr)
        self.assertEqual(outputs, {saved.name: original})

    def test_t12_missing_blocks_warn(self):
        self._check_missing_blocks("warn")

    def test_t12_missing_blocks_strict(self):
        self._check_missing_blocks("strict")

    def test_t12_missing_blocks_ignore(self):
        self._check_missing_blocks("ignore")

    def test_t12_missing_blocks_with_fresh_prefix(self):
        process = self._cli()
        files = sorted(p.name for p in self.root.glob("out_*") if p.suffix != ".log")
        self.assertEqual(process.returncode, 2,
                         f"unexpected files={files}, stderr={process.stderr}")
        self.assertIn("--diffusion-blocks", process.stderr)
        self.assertEqual(files, [])

    def test_t13_flat_pmf_point_and_block_permeability(self):
        # Two endpoints 1 nm apart, doubled trapezoidal resistance.
        # R = 1e-7 * (1 / D_a + 1 / D_b). P(mean D) differs from mean P.
        primary = run_permeability(replace(
            self.config, pacf_sensitivity_cutoff=None)).results[0]
        selected = run_permeability(self.config).results[0]
        self.assertEqual(selected.diffusion_block_ids, (0, 1))
        self.assertEqual([d["diffusion_block"] for d in selected.draws], [0, 1])
        np.testing.assert_allclose(
            [primary.permeability_cm_s, selected.permeability_cm_s,
             *(d["permeability_cm_s"] for d in selected.draws)],
            [5., 21., 15., 80. / 3.], rtol=1e-12, atol=0)

    def test_t13_cli_applies_alternate_cutoff(self):
        process = self._cli("--diffusion-blocks", "blocks.tsv")
        self.assertEqual(process.returncode, 0, process.stderr)
        output = json.loads((self.root / "out_permeability_metadata.json").read_text())
        self.assertEqual(output["results"][0]["diffusion_block_ids"], [0, 1])
        np.testing.assert_allclose(output["results"][0]["permeability_cm_s"], 21.,
                                   rtol=1e-12, atol=0)

    def test_t14_selected_cutoff_provenance(self):
        # Proposed per-estimator contract distinguishes request and application.
        process = self._cli("--diffusion-blocks", "blocks.tsv")
        self.assertEqual(process.returncode, 0, process.stderr)
        output = json.loads((self.root / "out_permeability_metadata.json").read_text())
        pacf = output["results"][0]
        expected = {"estimator": "pacf", "primary_cutoff": 0.01,
                    "requested_cutoff": 0.005, "applied_cutoff": 0.005,
                    "diffusion_source": "saved_sensitivity",
                    "diffusion_block_ids": [0, 1], "excluded_block_ids": []}
        self.assertEqual({k: pacf.get(k) for k in expected}, expected)

    def test_t14_primary_lag_cap_is_not_alternate_qc(self):
        path = self.config.diffusion_blocks_path
        path.write_text(path.read_text().replace("\t0.5\t1\t", "\t1\t1\t"))
        primary = run_permeability(replace(self.config, pacf_sensitivity_cutoff=None))
        self.assertTrue(any("lag cap" in s for s in primary.qc_messages))
        # Saved alternate values have no lag diagnostic. The primary-only cap
        # must not cause strict QC to reject a valid alternate calculation.
        try:
            selected = run_permeability(replace(self.config, qc_policy="strict"))
        except ConfigurationError as exc:
            self.fail(f"Primary lag QC leaked into an alternate calculation: {exc}")
        self.assertFalse(selected.provisional)


if __name__ == "__main__":
    unittest.main()
