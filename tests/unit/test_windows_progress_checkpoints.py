import csv
import io
import logging
from pathlib import Path
import tempfile
import unittest

import numpy as np

from pemia.checkpoints import (
    analysis_fingerprint,
    checkpoint_path,
    load_checkpoint,
    save_checkpoint,
)
from pemia.errors import ConfigurationError
from pemia.models import AnalysisConfig, WindowResult, WindowSpec
from pemia.progress import ProgressEvent, ProgressReporter, format_duration
from pemia.windows import attach_pullx_list, frame_slice_indices, read_window_list


class FakeTrajectory:
    def __init__(self, times):
        self.frames = [type("TS", (), {"time": time})() for time in times]
        self.rewound = False

    def __iter__(self):
        return iter(self.frames)

    def rewind(self):
        self.rewound = True


class TestWindows(unittest.TestCase):
    def test_example_lists_join_by_study_label(self):
        root = Path(__file__).resolve().parents[2]
        examples = root / "examples"
        windows = read_window_list(examples / "windows.example.txt")
        paired = attach_pullx_list(windows, examples / "pullx_windows.example.txt")
        self.assertEqual([w.label for w in paired], ["w001", "w002"])
        with (root / "selection/windows.csv").open(encoding="utf-8", newline="") as handle:
            study = {r["window"]: r for r in csv.DictReader(handle)
                     if r["system"] == "bip8_popc_chol"}
        self.assertEqual(study["w001"]["state"], "core")
        for w in paired:
            with self.subTest(label=w.label):
                row = study[w.label]
                for attr, key in (("topology", "tpr"), ("trajectory", "xtc"), ("pullx", "pullx")):
                    relative_path = Path(row[key]).relative_to("P_LTX-R2R6-BIP8_POPC_CHOL")
                    self.assertEqual(getattr(w, attr), relative_path.as_posix())

    def test_list_comments_labels_and_generated_labels(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "windows.txt"
            path.write_text("# note\na.tpr a.xtc explicit\n\nb.tpr b.xtc\n")
            rows = read_window_list(path)
        self.assertEqual([row.label for row in rows], ["explicit", "w001"])

    def test_malformed_line_reports_line(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "windows.txt"
            path.write_text("only-one-field\n")
            with self.assertRaisesRegex(ConfigurationError, ":1:"):
                read_window_list(path)

    def test_duplicate_labels_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "windows.txt"
            path.write_text("a b same\nc d same\n")
            with self.assertRaisesRegex(ConfigurationError, "duplicate"):
                read_window_list(path)

    def test_filename_sanitization_collisions_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "windows.txt"
            path.write_text("a b one/two\nc d one_two\n")
            with self.assertRaisesRegex(ConfigurationError, "sanitization"):
                read_window_list(path)

    def test_frame_slice_is_inclusive(self):
        trajectory = FakeTrajectory([0, 1000, 2000, 3000])
        np.testing.assert_array_equal(
            frame_slice_indices(trajectory, 1, 2, 1), [1, 2])
        self.assertTrue(trajectory.rewound)

    def test_nonmonotonic_time_rejected(self):
        with self.assertRaisesRegex(ConfigurationError, "non-decreasing"):
            frame_slice_indices(FakeTrajectory([0, 2, 1]), None, None, 1)


class TestProgress(unittest.TestCase):
    def test_duration_format(self):
        self.assertEqual(format_duration(65), "01:05")
        self.assertEqual(format_duration(3661), "1:01:01")

    def test_noninteractive_message_has_rate_and_eta(self):
        stream = io.StringIO()
        logger = logging.getLogger("test-progress")
        logger.handlers.clear()
        logger.addHandler(logging.StreamHandler(stream))
        logger.setLevel(logging.INFO)
        reporter = ProgressReporter(2, logger, interval=0.2,
                                    stream=stream, interactive=False)
        message = reporter.update(ProgressEvent("a", 5, 10), force=True)
        self.assertIn("frames/s", message)
        self.assertIn("eta=", message)
        self.assertIn("~20", message)

    def test_done_window_is_counted(self):
        logger = logging.getLogger("test-progress-done")
        logger.handlers.clear()
        logger.addHandler(logging.NullHandler())
        reporter = ProgressReporter(1, logger, interactive=False)
        message = reporter.update(ProgressEvent("a", 10, 10, True), force=True)
        self.assertIn("windows=1/1", message)

    def test_dense_phase_uses_sample_rate_units(self):
        logger = logging.getLogger("test-progress-samples")
        logger.handlers.clear()
        logger.addHandler(logging.NullHandler())
        reporter = ProgressReporter(1, logger, interactive=False)
        message = reporter.update(ProgressEvent(
            "a", 100, 200, unit="samples", phase="diffusion-input"), force=True)
        self.assertIn("samples/s", message)
        self.assertIn("phase=diffusion-input", message)


class TestCheckpoints(unittest.TestCase):
    def setUp(self):
        self.config = AnalysisConfig(peptide="segid PROA", out="one")
        self.window = WindowSpec("top.tpr", "traj.xtc", "w001")
        self.result = WindowResult(
            "w001", "top.tpr", "traj.xtc", 1.0, 0.1, 100, 10.0)

    def test_runtime_options_do_not_change_fingerprint(self):
        first = analysis_fingerprint(self.config, ("ions",))
        self.config.workers = 8
        self.config.out = "two"
        self.config.table_decimals = 7
        self.config.analyses = ("all",)
        second = analysis_fingerprint(self.config, ("ions",))
        self.assertEqual(first, second)

    def test_scientific_option_changes_fingerprint(self):
        first = analysis_fingerprint(self.config, ("ions",))
        self.config.near_radius = 2.0
        self.assertNotEqual(first, analysis_fingerprint(self.config, ("ions",)))

    def test_round_trip_and_stale_config(self):
        with tempfile.TemporaryDirectory() as directory:
            fingerprint = analysis_fingerprint(self.config, ("ions",))
            path = save_checkpoint(directory, self.window, fingerprint, self.result)
            self.assertTrue(path.exists())
            loaded = load_checkpoint(directory, self.window, fingerprint)
            self.assertEqual(loaded.label, "w001")
            self.assertIsNone(load_checkpoint(directory, self.window, "wrong"))

    def test_safe_label(self):
        path = checkpoint_path("cache", "dist/0.1 weird")
        self.assertNotIn(" ", path.name)
        self.assertEqual(path.parent.name, "cache")

    def test_pullx_file_signature_invalidates_dense_checkpoint(self):
        with tempfile.TemporaryDirectory() as directory:
            pullx = Path(directory) / "pullx.xvg"
            pullx.write_text("0 0\n1 1\n")
            window = WindowSpec(None, None, "dense", str(pullx))
            result = WindowResult(
                "dense", None, None, 0.5, 0.1, 0, 1.0,
                pullx=str(pullx), nsamples=2)
            fingerprint = analysis_fingerprint(
                self.config, ("diffusion-pacf",))
            save_checkpoint(directory, window, fingerprint, result)
            self.assertIsNotNone(load_checkpoint(
                directory, window, fingerprint))
            pullx.write_text("0 0\n1 1\n2 2\n")
            self.assertIsNone(load_checkpoint(
                directory, window, fingerprint))


if __name__ == "__main__":
    unittest.main()
