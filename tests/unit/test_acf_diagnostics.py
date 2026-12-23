from contextlib import redirect_stderr, redirect_stdout
import csv
import io
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from a1_analysis.acf_diagnostics.calculation import diagnostic_indices
from a1_analysis.acf_diagnostics.selection import (
    RepresentativeWindow,
    WindowCandidate,
    select_representatives,
)
from a1_analysis.acf_diagnostics.plotting import (
    _focused_lag_limit_ps,
    acf_lag_limit_ps,
    _region_title,
)
from a1_analysis.acf_diagnostics.types import (
    BlockDiagnostic,
    DecimatedCurve,
    RegionDiagnostic,
)
from a1_analysis.cli import main


def make_pullx(path: Path, center: float, seed: int, count: int = 6000) -> None:
    rng = np.random.default_rng(seed)
    values = np.empty(count)
    values[0] = center
    for index in range(1, count):
        values[index] = (
            center + 0.99 * (values[index - 1] - center)
            + rng.normal(scale=0.003))
    lines = ["@ title \"pull coordinate\"\n", "# time_ps coordinate_nm\n"]
    lines.extend(
        f"{index * 0.002:.6f} {value:.12g}\n"
        for index, value in enumerate(values))
    path.write_text("".join(lines))


class TestAcfDiagnosticHelpers(unittest.TestCase):
    def test_decimation_retains_early_tail_and_cutoff(self):
        indices = diagnostic_indices(100_000, 200, (12_345,))
        self.assertEqual(indices[0], 0)
        self.assertEqual(indices[-1], 99_999)
        self.assertIn(12_345, indices)
        self.assertLessEqual(indices.size, 201)

    def test_representative_assignment_never_reuses_a_window(self):
        candidates = tuple(
            WindowCandidate(f"w{i}", xi, Path(f"w{i}.xvg"))
            for i, xi in enumerate((0.0, 0.1, 0.2, 5.0)))
        selected = select_representatives(candidates, 0.0, 0.0, 5.0)
        self.assertTrue(all(isinstance(item, RepresentativeWindow)
                            for item in selected))
        self.assertEqual(len({item.label for item in selected}), 3)

    def test_exact_core_window_override_reserves_guarded_label(self):
        candidates = tuple(
            WindowCandidate(label, xi, Path(f"{label}.xvg"))
            for label, xi in (
                ("w000", 0.0), ("w001", 0.1),
                ("w029", 2.0), ("w068", 5.0)))
        selected = select_representatives(
            candidates, 0.0, 2.0, 5.0, {"core": "w001"})
        self.assertEqual([item.label for item in selected],
                         ["w001", "w029", "w068"])

    def test_missing_exact_window_override_is_actionable(self):
        candidates = tuple(
            WindowCandidate(f"w{i}", xi, Path(f"w{i}.xvg"))
            for i, xi in enumerate((0.0, 2.0, 5.0)))
        with self.assertRaisesRegex(Exception, "w999"):
            select_representatives(
                candidates, 0.0, 2.0, 5.0, {"core": "w999"})

    def test_plot_title_hides_window_label_by_default(self):
        curve = DecimatedCurve(
            np.array([0.0, 1.0]), np.array([1.0, 0.0]),
            np.array([np.nan, 1.0]))
        representative = RepresentativeWindow(
            "core", 0.0, "w001", 0.1, Path("w001.xvg"))
        block = BlockDiagnostic(
            0, 0.0, 1.0, 2, curve, 1.0, True, 1.0, 0.0,
            "cpu", "fft", 1.0, None)
        region = RegionDiagnostic(
            representative, 2.0, 2, 0.0, 1.0, curve, 1.0, True, 1.0,
            0.0, False, 1.0, (block,), 0.0, False, "cpu", "fft", None,
            1.0, 1.0, 2.0)
        self.assertNotIn("w001", _region_title(region, False))
        self.assertIn("w001", _region_title(region, True))

    def test_solvent_focus_limit_keeps_cutoffs_and_small_margin(self):
        curve = DecimatedCurve(
            np.array([0.0, 2000.0]), np.array([1.0, 0.0]),
            np.array([np.nan, 1.0]))
        representative = RepresentativeWindow(
            "solvent", 5.0, "w068", 5.0, Path("w068.xvg"))
        blocks = tuple(
            BlockDiagnostic(
                index, index * 10_000.0, (index + 1) * 10_000.0,
                1_000_000, curve, cutoff, True, 1.0, 0.0,
                "cpu", "fft", 1.0, None)
            for index, cutoff in enumerate((73.326, 19.2, 22.118, 21.378)))
        region = RegionDiagnostic(
            representative, 2.0, 4_000_000, 0.0, 40_000.0,
            curve, 21.448, True, 1.0, 0.0, False, 1.0, blocks,
            0.0, False, "cpu", "fft", None, 1.0, 1.0, 1.0)
        self.assertAlmostEqual(
            _focused_lag_limit_ps(region, 2000.0, False), 100.0)
        self.assertAlmostEqual(
            acf_lag_limit_ps(region, 2000.0, False), 100.0)


class TestAcfDiagnosticCli(unittest.TestCase):
    def test_end_to_end_selects_regions_writes_curves_and_pngs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            rows = []
            for index, xi in enumerate((0.0, 0.1, 2.0, 5.0)):
                pullx = root / f"pullx_{index}.xvg"
                make_pullx(pullx, xi, 100 + index)
                rows.append((f"w{index}", pullx.name, xi))
            windows = root / "windows.tsv"
            with windows.open("w", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(("label", "pullx", "xi_measured_nm"))
                writer.writerows(rows)
            pmf = root / "pmf.xvg"
            pmf.write_text("-5 0\n-2 -3\n0 2\n")
            prefix = root / "result"
            argv = [
                "acf-diagnostics", "--windows", str(windows),
                "--pmf", str(pmf), "--path-root", str(root),
                "--core-window", "w1",
                "-o", str(prefix), "--nblocks", "4",
                "--full-max-lag-ps", "2",
                "--block-max-lag-ps", ".5",
                "--plot-points", "200", "--plot-formats", "png",
                "--memory-limit-mib", "64", "--disable-jump-check"]
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                code = main(argv)

            payload = json.loads(
                Path(f"{prefix}_acf_metadata.json").read_text())
            with Path(f"{prefix}_acf_summary.tsv").open(newline="") as handle:
                summary = list(csv.DictReader(handle, delimiter="\t"))
            curve_header = Path(f"{prefix}_acf_curves.tsv").read_text().splitlines()[0]

            self.assertEqual(code, 0)
            self.assertEqual(payload["resolved"]["pmf_sign_applied"], "negate")
            self.assertEqual(
                [item["label"] for item in payload["regions"]],
                ["w1", "w2", "w3"])
            self.assertFalse(payload["config"]["plot_full_series"])
            self.assertFalse(payload["config"]["plot_window_labels"])
            self.assertEqual(len(summary), 15)  # full + four blocks, three regions.
            self.assertIn("normalized_pacf", curve_header)
            self.assertIn(
                "solvent ACF display range=",
                Path(f"{prefix}_acf_diagnostics.log").read_text())
            self.assertTrue(Path(f"{prefix}_acf_regions.png").is_file())
            for region in ("core", "surface", "solvent"):
                self.assertTrue(Path(f"{prefix}_acf_{region}.png").is_file())
                blocks = [row for row in summary
                          if row["region"] == region and row["scope"] == "block"]
                for previous, current in zip(blocks, blocks[1:]):
                    self.assertLess(
                        float(previous["end_time_ns"]),
                        float(current["start_time_ns"]))


if __name__ == "__main__":
    unittest.main()
