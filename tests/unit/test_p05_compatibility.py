"""Controls for the v1.4.0 comparison and reporting-only configuration."""
from dataclasses import replace
import importlib.util
from pathlib import Path
import tempfile
import unittest

from pemia.checkpoints import analysis_fingerprint
from pemia.models import AnalysisConfig


ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "compare_builds", ROOT / "tools/check_p05_compatibility.py")
compare = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(compare)


class TestCompatibility(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.table = Path(temp.name) / "trial_windows.tsv"
        self.header = "label\txi_nm\telapsed_s\tframes_per_s\tsamples_per_s\n"
        self.original = self.header + "a\t1\t1\t2\t3\nb\t0\t2\t3\t4\n"

    def read(self, text):
        self.table.write_text(text)
        return compare.window_rows(self.table)

    def test_comparison_ignores_only_timing_and_order(self):
        old = self.read(self.original)
        new = self.read(self.header + "b\t0\t9\t8\t7\na\t1\t8\t8\t8\n")
        self.assertEqual(old, new)
        self.assertEqual(old["a"], {"label": "a", "xi_nm": "1"})

    def test_comparison_detects_last_digit_change(self):
        self.assertNotEqual(self.read(self.original),
                            self.read(self.original.replace("a\t1", "a\t1.0000000000000002")))

    def test_comparison_rejects_duplicate_labels(self):
        with self.assertRaises(ValueError):
            self.read(self.original.replace("b\t0", "a\t0"))

    def test_comparison_rejects_duplicate_columns(self):
        with self.assertRaises(ValueError):
            self.read(self.original.replace("xi_nm", "label"))

    def test_comparison_rejects_truncated_rows(self):
        with self.assertRaises(ValueError):
            self.read(self.original + "c\t1\n")

    def test_comparison_requires_timing_columns(self):
        with self.assertRaises(ValueError):
            self.read(self.original.replace("elapsed_s", "new_field"))

    def test_comparison_rejects_missing_rows(self):
        with self.assertRaises(ValueError):
            self.read(self.header)

    def test_checkpoint_distinguishes_physics_from_output_labels(self):
        cfg = AnalysisConfig("protein", "test")
        def fingerprint(config):
            return analysis_fingerprint(config, ("electrostatics",))
        self.assertEqual(fingerprint(cfg), fingerprint(replace(cfg, nominal_core_label="c")))
        self.assertNotEqual(fingerprint(cfg), fingerprint(replace(cfg, neutralize="jellium")))

    def test_legacy_summary_only_records_do_not_gain_paired_errors(self):
        from pemia.models import WindowResult
        from pemia.outputs import write_outputs
        import json

        results = [WindowResult(label, None, None, xi, .05, 20, .1, series={
            "uelec_1d_zref_eV": (xi, .03), "uelec_point_zref_eV": (.25 * xi, .01)})
            for label, xi in (("near", .2), ("bulk", 5.))]
        prefix = str(self.table.parent / "point")
        config = AnalysisConfig("protein", prefix)
        paths = write_outputs(prefix, results, config, ("electrostatics",), ["run"], [], 0)
        meta = json.loads(Path(paths["metadata"]).read_text())
        self.assertEqual(meta["central_electrostatic_diagnostics"], {})
        self.assertTrue(Path(paths["windows"]).exists())
        self.assertNotIn("electrostatic_states", meta)

    def test_point_only_records_cannot_supply_explicit_paired_results(self):
        from pemia.errors import ConfigurationError
        from pemia.models import WindowResult
        from pemia.outputs import write_outputs

        bulk = WindowResult("bulk", None, None, 5., .05, 20, .1, series={
            "uelec_1d_zref_eV": (2., .03), "uelec_point_zref_eV": (1., .01)})
        prefix = str(self.table.parent / "point")
        config = AnalysisConfig("protein", prefix, nominal_core_label="bulk")
        with self.assertRaisesRegex(ConfigurationError, "block"):
            write_outputs(prefix, [bulk], config, ("electrostatics",), ["run"], [], 0)
        self.assertFalse(Path(prefix + "_windows.tsv").exists())
