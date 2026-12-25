import logging
import io
from contextlib import redirect_stderr
from pathlib import Path
import tempfile
import time
import unittest

from pemia.logging_utils import configure_logging
from pemia.models import WindowResult, WindowSpec
from pemia.progress import ProgressEvent, ProgressReporter
from pemia.runner import _log_result_diagnostics


class TestLogging(unittest.TestCase):
    def test_file_timestamps_are_utc_and_include_process_id(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "run.log"
            with redirect_stderr(io.StringIO()):
                logger = configure_logging("INFO", str(path))
                file_handler = next(
                    handler for handler in logger.handlers
                    if isinstance(handler, logging.FileHandler))
                self.assertIs(file_handler.formatter.converter, time.gmtime)
                logger.info("probe")
            text = path.read_text()
            self.assertIn("Z INFO pid=", text)
            self.assertIn("probe", text)
            for handler in logger.handlers[:]:
                logger.removeHandler(handler)
                handler.close()

    def test_inline_progress_is_also_persisted(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "run.log"
            logger = configure_logging("INFO", str(path))
            stream = io.StringIO()
            reporter = ProgressReporter(
                1, logger, interval=0.2, stream=stream, interactive=True)
            reporter.update(ProgressEvent("w0", 4, 4, done=True), force=True)
            text = path.read_text()
            self.assertIn("progress windows=1/1", stream.getvalue())
            self.assertIn("progress windows=1/1", text)
            for handler in logger.handlers[:]:
                logger.removeHandler(handler)
                handler.close()

    def test_reconfiguration_appends_instead_of_destroying_prior_log(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "run.log"
            with redirect_stderr(io.StringIO()):
                configure_logging("INFO", str(path)).info("first run")
                logger = configure_logging("INFO", str(path))
                logger.info("second run")
            text = path.read_text()
            self.assertIn("first run", text)
            self.assertIn("second run", text)
            for handler in logger.handlers[:]:
                logger.removeHandler(handler)
                handler.close()

    def test_window_geometry_summary_is_logged(self):
        stream = io.StringIO()
        logger = logging.Logger("geometry-log-test", level=logging.INFO)
        handler = logging.StreamHandler(stream)
        handler.setFormatter(logging.Formatter("%(message)s"))
        logger.addHandler(handler)
        window = WindowSpec("topol.tpr", "traj.xtc", "w0")
        result = WindowResult(
            label="w0", topology="topol.tpr", trajectory="traj.xtc",
            xi=1.0, xi_sem=0.1, nframes=10, elapsed_seconds=1.0,
            diagnostics={
                "minimum_box_lengths_nm": [8.0, 10.0, 12.0],
                "minimum_lateral_half_box_nm": 4.0,
                "configured_lateral_radii_nm": {
                    "--near-radius": 1.5, "--far-radius": 3.0},
            })
        _log_result_diagnostics(logger, window, result)
        message = stream.getvalue()
        self.assertIn("minimum box=(8.000, 10.000, 12.000) nm", message)
        self.assertIn("lateral-radius-limit=4.000 nm", message)
        self.assertIn("--far-radius=3", message)


if __name__ == "__main__":
    unittest.main()
