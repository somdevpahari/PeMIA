from contextlib import redirect_stderr, redirect_stdout
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

from a1_analysis.cli import main


class TestPermeabilityCli(unittest.TestCase):
    def _inputs(self, root: Path):
        pmf = root / "pmf.xvg"
        pmf.write_text(
            '# Command line: gmx wham -temp 300 -unit kCal\n'
            '@ yaxis label "E (kcal mol-1)"\n'
            '-1.0 0\n-0.5 0\n0.0 0\n')
        bootstrap = root / "bsProfs.xvg"
        bootstrap.write_text(
            '-1.0 0\n-0.5 0\n0.0 0\n&\n'
            '-1.0 0\n-0.5 0\n0.0 0\n&\n')
        windows = root / "windows.tsv"
        with windows.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=[
                "label", "xi_measured_nm", "diffusion_pacf_cm2_s_mean",
                "diffusion_tail_warning", "diffusion_stationarity_warning"],
                delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for index, xi in enumerate((0.0, 0.5, 1.0)):
                writer.writerow({
                    "label": f"w{index}", "xi_measured_nm": xi,
                    "diffusion_pacf_cm2_s_mean": 2.0e-6,
                    "diffusion_tail_warning": "false",
                    "diffusion_stationarity_warning": "false"})
        blocks = root / "blocks.tsv"
        with blocks.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=[
                "label", "block", "pacf_status", "pacf_D_cm2_s",
                "pacf_cutoff_last_lag_ps", "correlation_last_lag_ps"],
                delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for block, value in ((0, 1.0e-6), (1, 3.0e-6)):
                for index in range(3):
                    writer.writerow({
                        "label": f"w{index}", "block": block,
                        "pacf_status": "ok", "pacf_D_cm2_s": value,
                        "pacf_cutoff_last_lag_ps": 0.5,
                        "correlation_last_lag_ps": 1.0})
        metadata = root / "metadata.json"
        metadata.write_text(json.dumps({"config": {"min_valid_blocks": 2}}))
        return pmf, bootstrap, windows, blocks, metadata

    def test_end_to_end_postprocessing_writes_auditable_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pmf, bootstrap, windows, blocks, metadata = self._inputs(root)
            prefix = root / "result"
            argv = [
                "permeability", "--pmf", str(pmf),
                "--pmf-bootstrap", str(bootstrap),
                "--windows", str(windows),
                "--diffusion-blocks", str(blocks),
                "--metadata", str(metadata), "-o", str(prefix),
                "--path", "symmetric-full", "--estimators", "pacf",
                "--bulk-min", "0.9", "--max-pmf-gap-nm", "0.6",
                "--max-diffusion-gap-nm", "0.6", "--no-plots"]
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                code = main(argv)
            summary = Path(f"{prefix}_permeability_summary.tsv").read_text()
            payload = json.loads(
                Path(f"{prefix}_permeability_metadata.json").read_text())
            draws = Path(f"{prefix}_pacf_permeability_draws.tsv").read_text()
            profile = Path(f"{prefix}_pacf_permeability_profile.tsv").read_text()
        self.assertEqual(code, 0)
        self.assertIn("10", summary)  # D/(2 L) = 10 cm/s for the point profile.
        self.assertEqual(payload["resolved"]["pmf_sign_applied"], "negate")
        self.assertEqual(payload["resolved"]["temperature_K"], 300.0)
        self.assertEqual(payload["results"][0]["scalar_uncertainty"]["draw_count"], 4)
        self.assertEqual(len(draws.strip().splitlines()), 5)
        self.assertIn("log10_resistance_density_s_cm2", profile)

    def test_support_clamp_requires_histogram_support_and_records_sensitivity(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pmf, bootstrap, windows, blocks, metadata = self._inputs(root)
            with windows.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            rows[0]["xi_measured_nm"] = "0.1"
            with windows.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=list(rows[0]), delimiter="\t",
                    lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            histogram = root / "hist.xvg"
            histogram.write_text(
                '@ title "Umbrella histograms"\n'
                '-1.0 100 0 0\n-0.5 0 100 0\n0.0 10 0 0\n')
            prefix = root / "supported"
            argv = [
                "permeability", "--pmf", str(pmf),
                "--pmf-bootstrap", str(bootstrap),
                "--pmf-histogram", str(histogram),
                "--windows", str(windows),
                "--diffusion-blocks", str(blocks),
                "--metadata", str(metadata), "-o", str(prefix),
                "--path", "symmetric-full", "--estimators", "pacf",
                "--coverage-policy", "support-clamp",
                "--max-support-extension-nm", "0.12",
                "--bulk-min", "0.9", "--max-pmf-gap-nm", "0.6",
                "--max-diffusion-gap-nm", "0.6", "--no-plots"]
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                code = main(argv)
            payload = json.loads(
                Path(f"{prefix}_permeability_metadata.json").read_text())
            profile = Path(
                f"{prefix}_pacf_permeability_profile.tsv").read_text()
            summary = Path(f"{prefix}_permeability_summary.tsv").read_text()
        self.assertEqual(code, 0)
        coverage = payload["resolved"]["coverage"]
        self.assertAlmostEqual(coverage["lower_extension_nm"], 0.1)
        self.assertEqual(coverage["extended_pmf_points"], 1)
        self.assertAlmostEqual(
            coverage["histogram_support"][
                "minimum_relative_count_in_extension"], 0.1)
        self.assertEqual(payload["status"], "provisional")
        self.assertTrue(payload["results"][0]["coverage_sensitivity"])
        self.assertIn("diffusion_endpoint_extended", profile)
        self.assertIn("\ttrue\t", profile)
        self.assertIn("coverage_sensitivity_span_factor", summary)

    def test_support_clamp_without_histogram_fails_with_actionable_message(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pmf, _, windows, _, _ = self._inputs(root)
            stderr = io.StringIO()
            with redirect_stdout(io.StringIO()), redirect_stderr(stderr):
                with self.assertRaises(SystemExit):
                    main([
                        "permeability", "--pmf", str(pmf),
                        "--windows", str(windows), "-o", str(root / "result"),
                        "--path", "half", "--coverage-policy", "support-clamp",
                        "--bulk-min", "0.9", "--no-plots"])
        self.assertIn(
            "coverage-policy support-clamp requires --pmf-histogram",
            stderr.getvalue())


if __name__ == "__main__":
    unittest.main()
