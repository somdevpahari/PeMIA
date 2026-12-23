import logging
import tempfile
import unittest

import numpy as np

from a1_analysis.models import AnalysisConfig, WindowResult, WindowSpec
from a1_analysis.progress import ProgressEvent
from a1_analysis.runner import run_windows


def fake_worker(window, config, selected, progress_sink=None, verbose=False):
    """Spawn-picklable deterministic stand-in for the MDAnalysis engine."""
    index = int(window.label[1:])
    if progress_sink is not None:
        progress_sink.put(ProgressEvent(window.label, 0, 4))
        progress_sink.put(ProgressEvent(window.label, 4, 4, done=True))
    return WindowResult(
        window.label, window.topology, window.trajectory,
        xi=float(index), xi_sem=.01, nframes=4, elapsed_seconds=.1,
        series={"metric": (float(index), .1)},
        raw={"x": np.arange(4)} if config.per_window else {})


def failing_worker(window, config, selected, progress_sink=None, verbose=False):
    if window.label == "w1":
        raise RuntimeError("synthetic failure")
    return fake_worker(window, config, selected, progress_sink, verbose)


class TestRunner(unittest.TestCase):
    def setUp(self):
        self.windows = [WindowSpec(f"t{i}", f"x{i}", f"w{i}") for i in range(3)]
        self.logger = logging.getLogger("runner-test")
        self.logger.handlers.clear()
        self.logger.addHandler(logging.NullHandler())
        self.logger.setLevel(logging.CRITICAL)

    def config(self, workers=1, **updates):
        config = AnalysisConfig(
            peptide="segid PROA", out="out", workers=workers,
            nblocks=2, progress_interval=.2)
        for key, value in updates.items():
            setattr(config, key, value)
        return config

    def test_serial_and_spawned_results_are_identical(self):
        serial, serial_failures = run_windows(
            self.windows, self.config(1), ("ions",), self.logger,
            worker=fake_worker)
        parallel, parallel_failures = run_windows(
            self.windows, self.config(2), ("ions",), self.logger,
            worker=fake_worker)
        self.assertEqual(serial_failures, parallel_failures)
        self.assertEqual(sorted((x.label, x.xi) for x in serial),
                         sorted((x.label, x.xi) for x in parallel))

    def test_keep_going_records_failure(self):
        results, failures = run_windows(
            self.windows, self.config(1, fail_fast=False), ("ions",),
            self.logger, worker=failing_worker)
        self.assertEqual(len(results), 2)
        self.assertEqual(failures[0]["label"], "w1")

    def test_checkpoint_resume_skips_worker(self):
        with tempfile.TemporaryDirectory() as directory:
            first, _ = run_windows(
                self.windows, self.config(1), ("ions",), self.logger,
                checkpoint_dir=directory, worker=fake_worker)

            def should_not_run(*args, **kwargs):
                raise AssertionError("matching checkpoint should have been loaded")

            resumed, _ = run_windows(
                self.windows, self.config(1), ("ions",), self.logger,
                checkpoint_dir=directory, resume=True, worker=should_not_run)
        self.assertEqual(sorted(x.label for x in first),
                         sorted(x.label for x in resumed))


if __name__ == "__main__":
    unittest.main()

