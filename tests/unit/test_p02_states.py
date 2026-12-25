"""Independent checks for window identity and paired electrostatic errors."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from pemia.cli import _config_from_args, build_parser
from pemia.electrostatics import KCAL_PER_VOLT_PER_CHARGE as K
from pemia.errors import ConfigurationError
from pemia.models import AnalysisConfig, WindowResult
from pemia.outputs import write_outputs
from pemia.validation import validate_config


def window(label, xi, u, point):
    # Block arrays in eV. Full-profile estimates intentionally differ from
    # the block averages because each profile has its own potential.
    return WindowResult(
        label, None, None, xi, .01, 40, 1.,
        series={"uelec_1d_zref_eV": (float(np.mean(u)) + xi, .1),
                "uelec_point_zref_eV": (float(np.mean(point)), .2)},
        blocks={"uelec_1d_eV": np.asarray(u, dtype=float),
                "uelec_point_eV": np.asarray(point, dtype=float)})


class TestElectrostaticStates(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.prefix = str(Path(d.name) / "trial")
        self.config = AnalysisConfig("protein", self.prefix, nblocks=2)
        self.windows = [
            window("guard", -.03, [1, 4], [2, 4]),
            window("core", .08, [6, 13], [1, 4]),
            window("b1", 4.8, [1, 3], [0, 0]),
            window("b2", 5.2, [3, 5], [2, 0])]

    def output(self, nominal=None):
        if nominal is not None:
            self.config.nominal_core_label = nominal
        paths = write_outputs(self.prefix, self.windows, self.config,
                              ("electrostatics",), ["run"], [], 0)
        return json.loads(Path(paths["metadata"]).read_text())

    def test_legacy_diagnostic_is_geometric(self):
        d = self.output()
        self.assertEqual(d["central_electrostatic_diagnostics"]["central_label"], "guard")

    def test_no_inferred_nominal_label(self):
        d = self.output()["electrostatic_states"]
        self.assertEqual(d["nearest_zero_label"], "guard")
        self.assertIsNone(d["nominal_core_label"])

    def test_both_labels_in_summary_and_metadata(self):
        data = self.output("core")
        summary = Path(self.prefix + "_summary.txt").read_text()
        self.assertIn("nearest_zero_label\tguard\n", summary)
        self.assertIn("nominal_core_label\tcore\n", summary)
        self.assertEqual(data["electrostatic_states"]["nominal_core_label"], "core")
        self.assertEqual(data["central_electrostatic_diagnostics"]["central_label"], "guard")

    def test_nominal_and_nearest_can_match(self):
        d = self.output("guard")["electrostatic_states"]
        self.assertEqual(d["nominal_core_label"], d["nearest_zero_label"])

    def test_order_and_exact_ties(self):
        self.windows[1].xi = .03
        a = self.output("core")["electrostatic_states"]
        self.windows.reverse()
        self.assertEqual(a, self.output("core")["electrostatic_states"])
        self.assertEqual(a["nearest_zero_label"], "guard")
        self.assertEqual(a["nearest_zero_ties"], ["guard", "core"])

    def test_same_signed_depth_uses_label(self):
        self.windows[0].xi = .08
        a = self.output()["electrostatic_states"]
        self.assertEqual(a["nearest_zero_label"], "core")
        self.windows.reverse()
        self.assertEqual(a, self.output()["electrostatic_states"])

    def test_unknown_label_cannot_replace_outputs(self):
        out = Path(self.prefix + "_windows.tsv")
        out.write_text("preserve")
        with self.assertRaisesRegex(ConfigurationError, "nominal"):
            self.output("absent")
        self.assertEqual(out.read_text(), "preserve")

    def test_duplicate_window_labels_fail_early(self):
        self.windows[1].label = "guard"
        with self.assertRaisesRegex(ConfigurationError, "duplicate"):
            self.output()
        self.assertFalse(Path(self.prefix + "_windows.tsv").exists())

    def test_all_windows_have_paired_bulk_relative_blocks(self):
        states = self.output()["electrostatic_states"]
        self.assertEqual(states["bulk_labels"], ["b1", "b2"])
        self.assertEqual(set(states["by_label"]), {"guard", "core", "b1", "b2"})
        row = states["by_label"]["core"]
        self.assertEqual([b["block"] for b in row["blocks"]], [0, 1])
        for key, expected in (("distributed_bulkrel_kcal", [4, 9]),
                              ("point_bulkrel_kcal", [0, 4]),
                              ("difference_kcal", [4, 5])):
            np.testing.assert_allclose([b[key] for b in row["blocks"]], np.array(expected) * K)
        self.assertAlmostEqual(row["U_minus_U_point_sem_kcal"], .5 * K)
        self.assertAlmostEqual(row["U_minus_U_point_mean_kcal"], (4.5 + .08 - 5) * K)

    def test_covariance_is_preserved(self):
        self.windows[1].blocks["uelec_1d_eV"] = np.array([6., 12.])
        row = self.output()["electrostatic_states"]["by_label"]["core"]
        self.assertAlmostEqual(row["U_minus_U_point_sem_kcal"], 0.)

    def test_unpaired_values_do_not_shift_indices(self):
        self.windows[1].blocks["uelec_point_eV"][0] = np.nan
        states = self.output()["electrostatic_states"]["by_label"]
        self.assertIsNone(states["core"]["U_minus_U_point_sem_kcal"])
        self.assertIsNone(states["core"]["blocks"][0]["difference_kcal"])
        self.assertEqual(states["core"]["blocks"][1]["block"], 1)
        self.assertIsNotNone(states["guard"]["U_minus_U_point_sem_kcal"])

    def test_inconsistent_blocks_cannot_broadcast(self):
        self.windows[1].blocks["uelec_point_eV"] = np.array([0.])
        with self.assertRaisesRegex(ConfigurationError, "block"):
            self.output()
        self.assertFalse(Path(self.prefix + "_windows.tsv").exists())

    def test_join_requires_exact_system_window_and_estimator(self):
        from pemia.electrostatic_states import paired_difference_sem
        m = {"s": self.output()}
        self.assertAlmostEqual(paired_difference_sem(m, "s", "core"), .5 * K)
        self.assertIsNone(paired_difference_sem(m, "other", "core"))
        self.assertIsNone(paired_difference_sem(m, "s", "absent"))
        self.assertIsNone(paired_difference_sem(m, "s", "core", "point"))

    def test_legacy_join_has_one_eligible_label(self):
        from pemia.electrostatic_states import paired_difference_sem
        data = {"s": {"central_electrostatic_diagnostics": {
            "central_label": "guard", "U_minus_U_point_sem_kcal": 2.4}}}
        self.assertEqual(paired_difference_sem(data, "s", "guard"), 2.4)
        self.assertIsNone(paired_difference_sem(data, "s", "core"))
        self.assertIsNone(paired_difference_sem(data, "s", "guard", "distributed"))

    def test_invalid_legacy_uncertainties_are_unavailable(self):
        from pemia.electrostatic_states import paired_difference_sem
        for sem in (None, -1., np.nan, np.inf, True, "0.4"):
            record = {"central_label": "a", "U_minus_U_point_sem_kcal": sem}
            data = {"s": {"central_electrostatic_diagnostics": record}}
            self.assertIsNone(paired_difference_sem(data, "s", "a"))

    def test_explicit_label_requires_electrostatics(self):
        self.config.analyses = ("ions",)
        self.config.nominal_core_label = "core"
        with self.assertRaisesRegex(ConfigurationError, "electrostatics"):
            validate_config(self.config)

    def test_run_and_xi_parse_label(self):
        for command in ("run", "xi"):
            args = build_parser().parse_args([
                command, "-l", "list", "-o", self.prefix, "--peptide", "protein",
                "--nominal-core-label", "C07"])
            self.assertEqual(_config_from_args(args).nominal_core_label, "C07")

    def test_missing_nominal_is_rejected_before_trajectory_io(self):
        path = Path(self.prefix + ".list")
        path.write_text("missing.tpr missing.xtc guard\n")
        proc = subprocess.run([sys.executable, "-m", "pemia", "run", "-l", str(path),
                               "-o", self.prefix, "--peptide", "protein",
                               "--analyses", "electrostatics", "--nominal-core-label",
                               "core"], capture_output=True, text=True)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("nominal core label", proc.stderr.lower())
        self.assertFalse(Path(self.prefix + "_windows.tsv").exists())
