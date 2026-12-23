"""Real-reader smoke tests using redistribution-safe MDAnalysisTests data."""

import logging
import os
import unittest
from pathlib import Path
import tempfile
from a1_analysis.errors import GeometryError

import numpy as np

from a1_analysis.engine import analyze_window, inspect_window
from a1_analysis.models import AnalysisConfig, WindowSpec
from a1_analysis.runner import run_windows

try:
    import MDAnalysis  # noqa: F401
    from MDAnalysisTests.datafiles import TPR, XTC
except ImportError:
    HAVE_MDA_FIXTURES = False
    TPR = XTC = None
else:
    HAVE_MDA_FIXTURES = True


def fixture_config(workers=1):
    # The fixture is not a membrane system. Its solvent COM is used only as a
    # stable second group to exercise the shared geometry/reader path; the sole
    # scientific plugin under test is peptide conformation.
    return AnalysisConfig(
        peptide="protein",
        membrane="resname SOL",
        out="unused",
        analyses=("conformation",),
        begin_ns=None,
        end_ns=None,
        stride=1,
        nblocks=2,
        xi_box_margin=0.0,
        workers=workers,
        progress_interval=60.0,
    )


@unittest.skipUnless(HAVE_MDA_FIXTURES,
                     "requires MDAnalysis and MDAnalysisTests")
class TestRealMDAnalysisEngine(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Build an orthorhombic I/O fixture only. Never reinterpret a production box.
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.test_xtc = str(Path(cls.tmp.name) / "reader_fixture.xtc")
        u = MDAnalysis.Universe(TPR, XTC)
        whole = u.select_atoms("protein")
        with MDAnalysis.Writer(cls.test_xtc, n_atoms=u.atoms.n_atoms) as output:
            for frame in u.trajectory[:4]:
                # Unwrap in the ORIGINAL lattice before constructing the mock cell.
                whole.unwrap(compound="fragments", inplace=True)
                u.dimensions = [300., 300., 300., 90., 90., 90.]
                output.write(u.atoms)

    def test_triclinic_input_is_rejected(self):
        self.assertFalse(np.allclose(MDAnalysis.Universe(TPR, XTC).dimensions[3:], 90))
        with self.assertRaisesRegex(GeometryError, "triclinic"):
            inspect_window(WindowSpec(TPR, XTC, "tilted"), fixture_config(), ("conformation",))

    def test_one_universe_frame_pass_and_dry_run(self):
        window = WindowSpec(TPR, self.test_xtc, "fixture")
        config = fixture_config()
        inspection = inspect_window(window, config, ("conformation",))
        result = analyze_window(window, config, ("conformation",))
        self.assertEqual(result.nframes, 4)
        self.assertTrue(np.all(np.isfinite(result.series["alpha_basin"])))
        self.assertTrue(np.isfinite(result.xi))
        self.assertIn("alpha_basin", result.series)
        self.assertEqual(inspection["plugins"], ["conformation"])
        self.assertTrue(
            inspection["plugin_inspection"]["conformation"]["backbone_complete"])

    @unittest.skipUnless(os.environ.get("A1_RUN_SLOW_INTEGRATION") == "1",
                         "set A1_RUN_SLOW_INTEGRATION=1 for real spawn parity")
    def test_serial_and_spawned_mdanalysis_are_identical(self):
        windows = [WindowSpec(TPR, self.test_xtc, f"w{index}") for index in range(2)]
        logger = logging.getLogger("a1-integration")
        logger.handlers.clear()
        logger.addHandler(logging.NullHandler())
        serial, serial_failures = run_windows(
            windows, fixture_config(1), ("conformation",), logger)
        spawned, spawned_failures = run_windows(
            windows, fixture_config(2), ("conformation",), logger)
        self.assertEqual(len(serial), 2)
        self.assertEqual(len(spawned), 2)
        self.assertEqual(serial_failures, [])
        self.assertEqual(spawned_failures, [])
        first = sorted(serial, key=lambda result: result.label)
        second = sorted(spawned, key=lambda result: result.label)
        np.testing.assert_allclose(
            [result.xi for result in first],
            [result.xi for result in second], rtol=0, atol=1e-12)
        np.testing.assert_allclose(
            [result.series["alpha_basin"] for result in first],
            [result.series["alpha_basin"] for result in second],
            rtol=0, atol=1e-12, equal_nan=True)


if __name__ == "__main__":
    unittest.main()
