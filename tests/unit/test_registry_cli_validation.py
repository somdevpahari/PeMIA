import argparse
from contextlib import redirect_stderr, redirect_stdout
import io
import os
from pathlib import Path
import tempfile
import unittest

from a1_analysis.cli import _config_from_args, _workers, build_parser
from a1_analysis.errors import ConfigurationError
from a1_analysis.models import AnalysisConfig
from a1_analysis.registry import resolve_analyses
from a1_analysis.validation import requires_proximal_validation, validate_config


BASE = ["-l", "windows.txt", "-o", "out", "--peptide", "resname LYS ARG"]


class TestRegistry(unittest.TestCase):
    def test_all_is_stable_and_has_no_duplicate_water_plugin(self):
        selected = resolve_analyses("all")
        self.assertEqual(selected.count("hbonds-water"), 1)
        self.assertIn("desolvation", selected)
        self.assertIn("electrostatics", selected)

    def test_selected_comma_list(self):
        self.assertEqual(resolve_analyses("ions,conformation"),
                         ("ions", "conformation"))

    def test_desolvation_adds_water_hbond_dependency(self):
        self.assertEqual(resolve_analyses("desolvation"),
                         ("desolvation", "hbonds-water"))

    def test_unknown_analysis_is_actionable(self):
        with self.assertRaisesRegex(ConfigurationError, "unknown analyses"):
            resolve_analyses("magic")


class TestCliProfiles(unittest.TestCase):
    def setUp(self):
        self.parser = build_parser()

    def test_run_default_is_all_only(self):
        args = self.parser.parse_args(["run", *BASE])
        config = _config_from_args(args)
        self.assertEqual(config.analyses, ("all",))

    def test_run_explicit_selection_does_not_retain_default_all(self):
        args = self.parser.parse_args([
            "run", *BASE, "--analyses", "desolvation,ions"])
        config = _config_from_args(args)
        self.assertEqual(config.analyses, ("desolvation,ions",))
        self.assertNotIn("electrostatics", validate_config(config))

    def test_desolvation_historical_angstrom_units_are_converted(self):
        args = self.parser.parse_args([
            "desolvation", *BASE, "--shell-cutoff", "5", "--da-cutoff", "3.5"])
        config = _config_from_args(args)
        self.assertAlmostEqual(config.shell_cutoff, 0.5)
        self.assertAlmostEqual(config.hbond_da_cutoff, 0.35)
        self.assertIsNone(config.begin_ns)
        self.assertEqual(config.stride, 1)

    def test_xi_historical_nm_unit_and_defaults(self):
        args = self.parser.parse_args(["xi", *BASE])
        config = _config_from_args(args)
        self.assertAlmostEqual(config.hbond_da_cutoff, 0.35)
        self.assertIsNone(config.min_h_charge)
        self.assertEqual(config.water_hydrogen, "*")
        self.assertEqual(config.begin_ns, 60.0)
        self.assertEqual(config.stride, 10)
        self.assertEqual(resolve_analyses(config.analyses),
                         resolve_analyses("xi"))

    def test_combined_cli_uses_explicit_nm_flag(self):
        args = self.parser.parse_args([
            "run", *BASE, "--hbond-da-cutoff-nm", "0.4"])
        self.assertAlmostEqual(_config_from_args(args).hbond_da_cutoff, 0.4)

    def test_workers_auto(self):
        self.assertGreaterEqual(_workers("auto"), 1)
        self.assertEqual(_workers("3"), 3)
        with self.assertRaises(argparse.ArgumentTypeError):
            _workers("0")

    def test_argument_file_preserves_quoted_selection(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "run.args"
            path.write_text(
                'run\n-l windows.txt\n-o out\n'
                '--peptide "resname LYS ARG TRP DIPH BIF"\n'
                '--analyses ions,conformation\n')
            args = self.parser.parse_args([f"@{path}"])
        self.assertEqual(args.peptide, "resname LYS ARG TRP DIPH BIF")
        self.assertEqual(args.analyses, ["ions,conformation"])

    def test_peptide_is_required(self):
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.parser.parse_args(["run", "-l", "w", "-o", "o"])

    def test_version_is_available_before_or_after_subcommand(self):
        with redirect_stdout(io.StringIO()):
            with self.assertRaises(SystemExit) as top:
                self.parser.parse_args(["--version"])
            with self.assertRaises(SystemExit) as profile:
                self.parser.parse_args(["desolvation", "--version"])
        self.assertEqual(top.exception.code, 0)
        self.assertEqual(profile.exception.code, 0)


class TestValidation(unittest.TestCase):
    def config(self, **updates):
        config = AnalysisConfig(peptide="segid PROA", out="out")
        for key, value in updates.items():
            setattr(config, key, value)
        return config

    def test_defaults_validate(self):
        self.assertIn("desolvation", validate_config(self.config()))

    def test_errors_are_collected(self):
        config = self.config(stride=0, nblocks=1, near_radius=3,
                             far_radius=2, hbond_angle_cutoff=181)
        with self.assertRaises(ConfigurationError) as caught:
            validate_config(config)
        message = str(caught.exception)
        for fragment in ("stride", "nblocks", "far-radius", "angle-cutoff"):
            self.assertIn(fragment, message)

    def test_time_order(self):
        with self.assertRaisesRegex(ConfigurationError, "end"):
            validate_config(self.config(begin_ns=10, end_ns=5))

    def test_grid_coupling(self):
        with self.assertRaisesRegex(ConfigurationError, "desolvation-zmax"):
            validate_config(self.config(desolvation_zmax=1, core_half_width=1))

    def test_none_neutralization_is_valid_configuration(self):
        validate_config(self.config(neutralize="none"))

    def test_unselected_feature_options_are_not_artificial_requirements(self):
        config = self.config(
            analyses=("conformation",), water="", water_oxygen="",
            water_hydrogen="", phosphate="", carbonyl_o="", cation="",
            anion="", chol_resname="", chol_ref="", near_radius=-1,
            far_radius=-2, ion_slab=-1, hbond_da_cutoff=-1,
            shell_cutoff=-1, electrostatics_zmax=-1)
        self.assertEqual(validate_config(config), ("conformation",))

    def test_consumed_electrostatic_flags_are_validated(self):
        config = self.config(
            analyses=("electrostatics",), charged_atom_cutoff=float("nan"))
        with self.assertRaisesRegex(ConfigurationError, "charged-atom-cutoff"):
            validate_config(config)

    def test_proximal_validation_only_for_side_dependent_features(self):
        self.assertTrue(requires_proximal_validation(("desolvation",)))
        self.assertTrue(requires_proximal_validation(("demixing",)))
        self.assertFalse(requires_proximal_validation(("conformation",)))
        self.assertFalse(requires_proximal_validation(("hbonds", "ions")))


if __name__ == "__main__":
    unittest.main()
