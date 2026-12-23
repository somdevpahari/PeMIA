from contextlib import redirect_stderr, redirect_stdout
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from a1_analysis.cli import _config_from_args, build_parser, main
from a1_analysis.engine import analyze_window, inspect_window
from a1_analysis.errors import ConfigurationError
from a1_analysis.models import AnalysisConfig, WindowSpec
from a1_analysis.registry import resolve_analyses, split_analysis_stages
from a1_analysis.validation import validate_config
from a1_analysis.windows import attach_pullx_list, read_series_window_list


def make_pullx(path: Path, count=4000):
    rng = np.random.default_rng(7)
    values = np.empty(count)
    values[0] = 0.2
    for index in range(1, count):
        values[index] = .995 * values[index - 1] + rng.normal(scale=.002)
    lines = ["@ title \"pull\"\n", "# ps nm\n"]
    lines.extend(f"{index * .002:.6f} {value:.12g}\n"
                 for index, value in enumerate(values))
    path.write_text("".join(lines))


class TestDiffusionCli(unittest.TestCase):
    def test_diffusion_profile_needs_no_peptide_and_selects_one_estimator(self):
        parser = build_parser()
        args = parser.parse_args([
            "diffusion", "-l", "series.txt", "-o", "out",
            "--estimators", "pacf", "--nblocks", "2"])
        config = _config_from_args(args)
        self.assertEqual(config.peptide, "")
        self.assertEqual(validate_config(config), ("diffusion-pacf",))

    def test_all_remains_backward_compatible_and_everything_adds_dense_stage(self):
        trajectory, dense = split_analysis_stages(resolve_analyses("all"))
        self.assertTrue(trajectory)
        self.assertFalse(dense)
        trajectory, dense = split_analysis_stages(resolve_analyses("everything"))
        self.assertTrue(trajectory)
        self.assertEqual(dense, ("diffusion-pacf", "diffusion-vacf"))

    def test_diffusion_validation_collects_unsafe_options(self):
        config = AnalysisConfig(
            peptide="", out="x", analyses=("diffusion",), pull_column=1,
            max_lag_ps=-1, memory_limit_mib=1, min_valid_blocks=9,
            nblocks=4)
        with self.assertRaises(ConfigurationError) as caught:
            validate_config(config)
        for fragment in ("pull-column", "max-lag", "memory-limit", "min-valid"):
            self.assertIn(fragment, str(caught.exception))

    def test_series_lists_and_combined_label_mapping(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "series.txt"
            path.write_text("a.xvg one\nb.xvg two\n")
            rows = read_series_window_list(path)
            self.assertEqual(rows[0], WindowSpec(None, None, "one", "a.xvg"))
            trajectories = [WindowSpec("a.tpr", "a.xtc", "one")]
            with self.assertRaisesRegex(ConfigurationError, "unknown labels"):
                attach_pullx_list(trajectories, path)

    def test_end_to_end_cli_writes_status_blocks_metadata_and_log(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pullx = root / "pullx.xvg"
            make_pullx(pullx)
            series = root / "series.txt"
            series.write_text(f"{pullx} window-0\n")
            prefix = root / "result"
            argv = [
                "diffusion", "-l", str(series), "-o", str(prefix),
                "--estimators", "pacf", "--nblocks", "2",
                "--max-lag-ps", ".1", "--memory-limit-mib", "64",
                "--no-full-series", "--disable-jump-check", "--no-checkpoints",
                "--progress-every", ".2"]
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                code = main(argv)
            self.assertEqual(code, 0)
            metadata = json.loads(Path(f"{prefix}_metadata.json").read_text())
            blocks = Path(f"{prefix}_diffusion_blocks.tsv").read_text()
            log = Path(f"{prefix}_run.log").read_text()
        self.assertEqual(metadata["schema_version"], 2)
        self.assertEqual(metadata["windows"][0]["nframes"], 0)
        self.assertEqual(metadata["windows"][0]["nsamples"], 4000)
        self.assertIn("pacf_status", blocks)
        self.assertIn("samples/s", log)

    def test_all_failed_estimator_artifact_returns_nonzero(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pullx = root / "constant.xvg"
            pullx.write_text("@ title \"constant\"\n" + "".join(
                f"{index * .002:.6f} 1.0\n" for index in range(100)))
            series = root / "series.txt"
            series.write_text(f"{pullx} constant\n")
            prefix = root / "failed"
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                code = main([
                    "diffusion", "-l", str(series), "-o", str(prefix),
                    "--estimators", "pacf", "--nblocks", "2",
                    "--max-lag-ps", ".01", "--memory-limit-mib", "64",
                    "--no-full-series", "--no-checkpoints"])
            metadata = json.loads(Path(f"{prefix}_metadata.json").read_text())
        self.assertEqual(code, 2)
        self.assertEqual(
            metadata["windows"][0]["diagnostics"]["diffusion_status"], "failed")


class TestDenseEngineWithoutMdanalysis(unittest.TestCase):
    def test_diffusion_only_engine_and_dry_run_do_not_import_a_universe(self):
        with tempfile.TemporaryDirectory() as directory:
            pullx = Path(directory) / "pullx.xvg"
            make_pullx(pullx)
            window = WindowSpec(None, None, "dense", str(pullx))
            config = AnalysisConfig(
                peptide="", out="x", analyses=("diffusion-pacf",),
                nblocks=2, max_lag_ps=.1, memory_limit_mib=64,
                compute_full_series=False, max_coordinate_jump_nm=None)
            inspection = inspect_window(window, config, ("diffusion-pacf",))
            result = analyze_window(window, config, ("diffusion-pacf",))
        self.assertTrue(inspection["ready"])
        self.assertEqual(result.nframes, 0)
        self.assertEqual(result.nsamples, 4000)
        self.assertIn("diffusion_pacf_cm2_s", result.series)


if __name__ == "__main__":
    unittest.main()
