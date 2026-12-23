#!/usr/bin/env python3
"""Dependency-light regression tests for :mod:`pemia_desolvation`.

The production analysis needs MDAnalysis and real TPR/XTC data, but the logic
most vulnerable to silent numerical corruption is deliberately implemented as
pure functions.  This suite verifies those functions without requiring an MD
installation:

* contiguous block SEM, including remainders and missing local-reference data;
* exact symmetric histogram construction and actual-width normalization;
* strict one-to-one alignment of all per-frame series;
* mandatory explicit peptide selection and coupled argument validation;
* orthorhombic-box and minimum-image assumptions;
* guarded raw xi, outer-window approach-side validation, and core partitioning;
* local-midplane recovery and selected-gap reporting for flat, translated, and
  strongly dimpled bilayers;
* the exact profile-normalization path used by production geometry;
* numeric, Word-ready, XVG sample-count, and JSON provenance writers;
* window-list parsing and timestamp-to-frame slicing.

Run from any directory with::

    python3 -m unittest -v /path/to/test_pemia_desolvation_rev2.py

An end-to-end scientific smoke test should additionally analyze a short,
representative TPR/XTC window from each distinct PeMIA topology.  Such trajectory
fixtures are intentionally not embedded in this lightweight suite.
"""

from __future__ import annotations

import contextlib
import csv
import importlib.util
import io
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import numpy as np


SCRIPT = Path(__file__).with_name("pemia_desolvation_rev2.py")
SPEC = importlib.util.spec_from_file_location("pemia_desolvation_rev2", SCRIPT)
if SPEC is None or SPEC.loader is None:  # pragma: no cover - import bootstrap
    raise RuntimeError(f"cannot load {SCRIPT}")
pemia = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(pemia)


class TestBlockSem(unittest.TestCase):
    def test_known_equal_blocks(self):
        # Block means are [1, 3, 5]; sample SD=2 and SEM=2/sqrt(3).
        got = pemia.block_sem([1, 1, 3, 3, 5, 5], nblocks=3)
        self.assertAlmostEqual(got, 2.0 / math.sqrt(3.0))

    def test_remainder_frames_are_retained(self):
        # array_split gives [0,0,0] and [0,10], hence means [0,5].  The old
        # floor-division implementation discarded the final value of 10.
        got = pemia.block_sem([0, 0, 0, 0, 10], nblocks=2)
        self.assertAlmostEqual(got, 2.5)

    def test_nans_do_not_shift_temporal_block_boundaries(self):
        # Original contiguous blocks: [1,nan], [3,4], [5,6].
        expected_means = np.array([1.0, 3.5, 5.5])
        expected = expected_means.std(ddof=1) / math.sqrt(3.0)
        got = pemia.block_sem([1, np.nan, 3, 4, 5, 6], nblocks=3)
        self.assertAlmostEqual(got, expected)

    def test_all_nan_block_reduces_effective_block_count(self):
        # Valid block means are 1.5 and 5.5; the middle block is undefined.
        got = pemia.block_sem([1, 2, np.nan, np.nan, 5, 6], nblocks=3)
        self.assertAlmostEqual(got, 2.0)

    def test_insufficient_information_returns_nan(self):
        self.assertTrue(math.isnan(pemia.block_sem([1.0], nblocks=2)))
        self.assertTrue(math.isnan(pemia.block_sem([1.0, 2.0], nblocks=1)))
        self.assertTrue(math.isnan(
            pemia.block_sem([np.nan, np.nan, 1.0, 2.0], nblocks=2)))

    def test_finite_mean_handles_fully_missing_series(self):
        self.assertAlmostEqual(pemia.finite_mean([1.0, np.nan, 3.0]), 2.0)
        self.assertTrue(math.isnan(pemia.finite_mean([np.nan, np.inf])))

    def test_finite_ranges_and_uniform_descriptor_summary(self):
        self.assertEqual(pemia.finite_minmax([np.nan, 3.0, -1.0, np.inf]),
                         (-1.0, 3.0))
        low, high = pemia.finite_minmax([np.nan, np.inf])
        self.assertTrue(math.isnan(low))
        self.assertTrue(math.isnan(high))
        mean, sem = pemia.summarize_series([1.0, np.nan, 3.0, 3.0], 2)
        self.assertAlmostEqual(mean, 7.0 / 3.0)
        self.assertAlmostEqual(sem, 1.0)


class TestHistogramGrid(unittest.TestCase):
    def test_default_grid_is_exact_and_symmetric(self):
        edges, width = pemia.symmetric_bin_edges(3.0, 0.1)
        self.assertEqual(edges.size, 61)
        self.assertAlmostEqual(edges[0], -3.0)
        self.assertAlmostEqual(edges[-1], 3.0)
        self.assertTrue(np.allclose(edges, -edges[::-1]))
        self.assertAlmostEqual(width, 0.1)
        self.assertTrue(np.allclose(np.diff(edges), width))

    def test_nondivisible_request_returns_actual_uniform_width(self):
        edges, width = pemia.symmetric_bin_edges(1.0, 0.3)
        self.assertAlmostEqual(edges[0], -1.0)
        self.assertAlmostEqual(edges[-1], 1.0)
        self.assertTrue(np.allclose(edges, -edges[::-1]))
        self.assertTrue(np.allclose(np.diff(edges), width))
        self.assertNotAlmostEqual(width, 0.3)
        self.assertAlmostEqual(width, 2.0 / 7.0)

    def test_cylindrical_volume_uses_actual_width(self):
        edges, actual = pemia.symmetric_bin_edges(1.0, 0.3)
        got = pemia.cylindrical_bin_volume(1.5, edges)
        self.assertAlmostEqual(got, math.pi * 1.5**2 * actual)
        self.assertNotAlmostEqual(got, math.pi * 1.5**2 * 0.3)

    def test_invalid_grids_are_rejected(self):
        for zmax, zbin in ((0.0, 0.1), (1.0, 0.0), (np.nan, 0.1)):
            with self.subTest(zmax=zmax, zbin=zbin):
                with self.assertRaises(ValueError):
                    pemia.symmetric_bin_edges(zmax, zbin)
        with self.assertRaises(ValueError):
            pemia.cylindrical_bin_volume(1.0, [0.0, 0.1, 0.3])
        with self.assertRaises(ValueError):
            pemia.cylindrical_bin_volume(0.0, [0.0, 0.1])


class TestAlignmentInvariant(unittest.TestCase):
    def test_aligned_series_return_common_length(self):
        series = {"xi": np.arange(4), "local": np.array([1, np.nan, 2, 3])}
        self.assertEqual(pemia.validate_timeseries_alignment(np.arange(4), series,
                                                          "w001"), 4)

    def test_mismatch_is_never_truncated(self):
        series = {"xi": np.arange(4), "local": np.arange(3)}
        with self.assertRaisesRegex(RuntimeError,
                                    r"w001.*hbond=4.*xi=4.*local=3"):
            pemia.validate_timeseries_alignment(np.arange(4), series, "w001")

    def test_empty_analysis_is_rejected(self):
        with self.assertRaisesRegex(RuntimeError, "produced no frames"):
            pemia.validate_timeseries_alignment([], {"xi": []}, "w000")


class TestGeometryAssumptions(unittest.TestCase):
    def test_minimum_image(self):
        delta = np.array([-6.0, -4.9, 4.9, 6.0])
        got = pemia.minimum_image(delta, 10.0)
        np.testing.assert_allclose(got, [4.0, -4.9, 4.9, -4.0])

    def test_orthorhombic_box_validation(self):
        self.assertIsNone(
            pemia.validate_orthorhombic_box([80, 80, 120, 90, 90, 90], "w"))
        with self.assertRaisesRegex(RuntimeError, "triclinic"):
            pemia.validate_orthorhombic_box([80, 80, 120, 90, 90, 60], "w")
        with self.assertRaisesRegex(RuntimeError, "lengths must be positive"):
            pemia.validate_orthorhombic_box([80, 0, 120, 90, 90, 90], "w")

    def test_guarded_xi_uses_raw_separation_before_wrapping(self):
        # The real PeMIA-like 15 nm box safely preserves +5.102 nm.
        self.assertAlmostEqual(
            pemia.guarded_reaction_coordinate(51.02, 150.0, 0.5, "bulk"),
            5.102,
        )
        # A 10 nm box would have minimum-imaged this to -4.898 nm.
        with self.assertRaisesRegex(RuntimeError, "may wrap"):
            pemia.guarded_reaction_coordinate(51.02, 100.0, 0.0, "bulk")
        # Mathematically unwrapped at 10.5 nm only when no safety margin is used.
        self.assertAlmostEqual(
            pemia.guarded_reaction_coordinate(51.02, 105.0, 0.0, "bulk"),
            5.102,
        )
        with self.assertRaisesRegex(RuntimeError, "guarded half-box"):
            pemia.guarded_reaction_coordinate(51.02, 105.0, 0.5, "bulk")

    def test_core_halves_exactly_partition_fixed_core(self):
        dz = np.array([-2.0, -0.5, 0.0, 0.5, 2.0])
        inside = np.array([True, True, True, True, True])
        fixed, proximal, distal = pemia.partition_core_counts(
            dz, inside, half_width=1.0, proximal_sign=1)
        self.assertEqual((fixed, proximal, distal), (3, 1, 2))
        self.assertEqual(proximal + distal, fixed)
        fixed, proximal, distal = pemia.partition_core_counts(
            dz, inside, half_width=1.0, proximal_sign=-1)
        self.assertEqual((fixed, proximal, distal), (3, 1, 2))
        self.assertEqual(proximal + distal, fixed)


class TestLocalMidplane(unittest.TestCase):
    def solve(self, values, min_phosphates=3):
        values = np.asarray(values, dtype=float)
        return pemia.local_midplane(
            values, np.ones(values.size, dtype=bool), min_phosphates)

    def test_flat_bilayer(self):
        mid, thick, gap, ok = self.solve(
            [-1.6, -1.5, -1.4, 1.4, 1.5, 1.6])
        self.assertTrue(ok)
        self.assertAlmostEqual(mid, 0.0)
        self.assertAlmostEqual(thick, 3.0)
        self.assertAlmostEqual(gap, 2.8)

    def test_uniformly_displaced_bilayer(self):
        mid, thick, gap, ok = self.solve(
            [-0.8, -0.7, -0.6, 2.2, 2.3, 2.4])
        self.assertTrue(ok)
        self.assertAlmostEqual(mid, 0.8)
        self.assertAlmostEqual(thick, 3.0)
        self.assertAlmostEqual(gap, 2.8)

    def test_strong_dimple_with_both_leaflets_below_global_zero(self):
        mid, thick, gap, ok = self.solve(
            [-3.4, -3.3, -3.2, -0.4, -0.3, -0.2])
        self.assertTrue(ok)
        self.assertAlmostEqual(mid, -1.8)
        self.assertAlmostEqual(thick, 3.0)
        self.assertAlmostEqual(gap, 2.8)

    def test_outside_cylinder_values_are_ignored(self):
        values = np.array([-9.0, -1.6, -1.5, -1.4, 1.4, 1.5, 1.6, 9.0])
        inside = np.array([False, True, True, True, True, True, True, False])
        mid, thick, gap, ok = pemia.local_midplane(values, inside, 3)
        self.assertTrue(ok)
        self.assertAlmostEqual(mid, 0.0)
        self.assertAlmostEqual(thick, 3.0)
        self.assertAlmostEqual(gap, 2.8)

    def test_too_few_phosphates_returns_undefined(self):
        mid, thick, gap, ok = self.solve(
            [-1.5, -1.4, 1.4, 1.5], min_phosphates=3)
        self.assertFalse(ok)
        self.assertTrue(math.isnan(mid))
        self.assertTrue(math.isnan(thick))
        self.assertTrue(math.isnan(gap))


class TestProfileNormalization(unittest.TestCase):
    def test_production_path_uses_the_histogram_edges(self):
        edges, actual = pemia.symmetric_bin_edges(1.0, 0.3)
        nbins = edges.size - 1
        fixed, adaptive, local = pemia.normalize_profiles(
            np.full(nbins, 14.0), np.full(nbins, 14.0),
            np.full(nbins, 7.0), nframes=7, n_local_ok=1,
            radius_nm=1.5, edges=edges)
        volume = math.pi * 1.5**2 * actual
        np.testing.assert_allclose(fixed, 2.0 / volume)
        np.testing.assert_allclose(adaptive, 2.0)
        np.testing.assert_allclose(local, 7.0 / volume)

    def test_undefined_local_profile_is_nan(self):
        edges = np.array([-0.5, 0.5])
        _, _, local = pemia.normalize_profiles(
            [1], [1], [0], nframes=1, n_local_ok=0,
            radius_nm=1.0, edges=edges)
        self.assertTrue(np.isnan(local).all())


class TestProximalSignValidation(unittest.TestCase):
    def test_matching_outer_windows_pass(self):
        results = [{"label": "core", "xi": 0.01},
                   {"label": "bulk1", "xi": 4.8},
                   {"label": "bulk2", "xi": 5.1}]
        self.assertEqual(pemia.validate_proximal_sign(results, 1, 4.7), 2)

    def test_reversed_sign_is_rejected(self):
        results = [{"label": "bulk", "xi": 5.1}]
        with self.assertRaisesRegex(RuntimeError, "would be reversed"):
            pemia.validate_proximal_sign(results, -1, 4.7)

    def test_missing_outer_window_cannot_self_certify(self):
        results = [{"label": "surface", "xi": 2.0}]
        with self.assertRaisesRegex(RuntimeError, "no window reaches"):
            pemia.validate_proximal_sign(results, 1, 4.7)


class TestCliAndValidation(unittest.TestCase):
    def setUp(self):
        self.parser = pemia.build_parser()

    def parse(self, *extra):
        return self.parser.parse_args([
            "--list", "windows.txt", "--out", "result",
            "--peptide", "segid PROA", *extra
        ])

    def test_peptide_selection_is_mandatory(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit) as cm:
            self.parser.parse_args(["--list", "windows.txt", "--out", "result"])
        self.assertEqual(cm.exception.code, 2)
        self.assertIn("--peptide", stderr.getvalue())

    def test_valid_defaults_pass_coupled_validation(self):
        args = self.parse()
        self.assertIsNone(pemia.validate_args(args))
        self.assertEqual(pemia.ANALYSIS_REVISION, "rev2")
        self.assertEqual(args.phosphate, "name P P1 P3")
        self.assertEqual(args.proximal_check_min_xi, 4.7)
        self.assertEqual(args.xi_box_margin, 0.5)
        self.assertEqual(args.table_decimals, 3)

    def test_invalid_coupled_options_are_reported_together(self):
        args = self.parse("--stride", "0", "--nblocks", "1",
                          "--half-width", "2", "--zmax", "1")
        with self.assertRaises(ValueError) as cm:
            pemia.validate_args(args)
        message = str(cm.exception)
        self.assertIn("--stride", message)
        self.assertIn("--nblocks", message)
        self.assertIn("--zmax must exceed --half-width", message)

    def test_end_cannot_precede_begin(self):
        with self.assertRaisesRegex(ValueError, "--end"):
            pemia.validate_args(self.parse("--begin", "80", "--end", "60"))

    def test_nonfinite_time_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "--begin"):
            pemia.validate_args(self.parse("--begin", "nan"))

    def test_new_safeguard_and_table_options_are_validated(self):
        args = self.parse(
            "--xi-box-margin", "-0.1",
            "--proximal-check-min-xi", "0",
            "--table-decimals", "11",
        )
        with self.assertRaises(ValueError) as cm:
            pemia.validate_args(args)
        message = str(cm.exception)
        self.assertIn("--xi-box-margin", message)
        self.assertIn("--proximal-check-min-xi", message)
        self.assertIn("--table-decimals", message)


def _sample_result(label="bulk", xi=5.102):
    """Return one complete synthetic result row for output-writer tests."""
    result = {
        "label": label,
        "topology": "relative/system.tpr",
        "trajectory": "relative/system.xtc",
        "xi": xi,
        "nframes": 200,
        "n_local_ok": 180,
        "gap_min": 1.10,
        "gap_max": 2.00,
        "thick_min": 2.90,
        "thick_max": 3.30,
        "prof_fixed": np.ones(60),
        "prof_adapt": np.ones(60),
        "prof_local": np.ones(60),
    }
    for index, (key, _, _, _, _) in enumerate(pemia.DESCRIPTORS, start=1):
        result[key] = (index + 0.25, index / 20.0)
    result["thick"] = (3.10, 0.04)
    result["gap"] = (1.50, 0.05)
    return result


class TestOutputWriters(unittest.TestCase):
    def test_raw_table_records_selected_gap_for_every_frame(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "raw.dat"
            series = {
                key: np.array([index, index + 0.5], dtype=float)
                for index, key in enumerate((
                    "xi", "shell", "fixed", "adapt", "prox", "dist",
                    "local", "dimple", "thick", "gap",
                ))
            }
            series["gap"] = np.array([1.25, 1.10])
            pemia.write_raw_timeseries(path, series, np.array([2.0, 3.0]))
            first_line = path.read_text(encoding="utf-8").splitlines()[0]
            self.assertIn("thickPP(nm) leafletGap(nm)", first_line)
            data = np.loadtxt(path)
            self.assertEqual(data.shape, (2, 11))
            np.testing.assert_allclose(data[:, -1], [1.25, 1.10])

    def test_xvg_keeps_three_numeric_columns_and_records_n(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "curve.xvg"
            pemia.write_xvg(
                path,
                "Synthetic curve",
                "N",
                [(5.102, 2.5, 0.25, 200)],
            )
            lines = path.read_text(encoding="utf-8").splitlines()
            self.assertIn("# nframes 200", lines)
            numeric = [line for line in lines
                       if line and not line.startswith(("#", "@"))]
            self.assertEqual(len(numeric), 1)
            self.assertEqual(len(numeric[0].split()), 3)
            np.testing.assert_allclose(
                [float(value) for value in numeric[0].split()],
                [5.102, 2.5, 0.25],
            )

    def test_numeric_summary_round_trips_as_tsv(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "summary.tsv"
            pemia.write_window_summary(path, [_sample_result()])
            with path.open(newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["window"], "bulk")
            self.assertAlmostEqual(float(row["xi_mean_nm"]), 5.102)
            self.assertEqual(int(row["nframes"]), 200)
            self.assertEqual(int(row["n_local_ok"]), 180)
            self.assertAlmostEqual(float(row["local_valid_fraction"]), 0.9)
            self.assertAlmostEqual(float(row["leaflet_gap_min_nm"]), 1.1)
            self.assertAlmostEqual(float(row["leaflet_gap_max_nm"]), 2.0)
            self.assertAlmostEqual(float(row["thick_PP_min_nm"]), 2.9)
            self.assertAlmostEqual(float(row["thick_PP_max_nm"]), 3.3)
            self.assertAlmostEqual(float(row["hb_mean"]), 1.25)
            self.assertAlmostEqual(float(row["thick_sem"]), 0.04)
            self.assertAlmostEqual(float(row["gap_mean"]), 1.5)

    def test_word_table_has_presentation_ready_mean_plus_sem_cells(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "word.tsv"
            result = _sample_result()
            result["local"] = (np.nan, np.nan)
            pemia.write_word_table(path, [result], decimals=3)
            with path.open(newline="", encoding="utf-8") as fh:
                rows = list(csv.reader(fh, delimiter="\t"))
            self.assertEqual(len(rows), 2)
            header, row = rows
            self.assertEqual(len(header), len(row))
            hb_column = header.index("Peptide-water hydrogen bonds")
            local_column = header.index(
                "Core water, local midplane reference")
            gap_column = header.index("Selected leaflet-clustering gap (nm)")
            self.assertEqual(row[hb_column], "1.250 ± 0.050")
            self.assertEqual(row[local_column], "NA")
            self.assertEqual(row[gap_column], "1.500 ± 0.050")

    def test_metadata_json_captures_versions_bins_and_window_counts(self):
        parser = pemia.build_parser()
        args = parser.parse_args([
            "--list", "windows.txt",
            "--out", "PeMIA",
            "--peptide", "segid PROA",
        ])
        edges, actual = pemia.symmetric_bin_edges(args.zmax, args.zbin)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "meta.json"
            metadata = pemia.build_metadata(
                args,
                [_sample_result()],
                ["--list", "windows.txt", "--out", "PeMIA",
                 "--peptide", "segid PROA"],
                actual,
                edges,
                {"word_table": "pemia_word_table.tsv"},
                n_outer_checked=1,
            )
            pemia.write_metadata(path, metadata)
            loaded = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual(loaded["schema"], "pemia_desolvation_metadata_v2")
        self.assertEqual(loaded["analysis_revision"], "rev2")
        self.assertEqual(loaded["histogram"]["actual_zbin_nm"], actual)
        self.assertEqual(loaded["windows"][0]["nframes"], 200)
        self.assertEqual(loaded["windows"][0]["n_local_ok"], 180)
        local_geometry = loaded["windows"][0]["local_geometry_nm"]
        self.assertEqual(
            local_geometry["selected_leaflet_gap"]["mean"], 1.5)
        self.assertEqual(
            local_geometry["selected_leaflet_gap"]["minimum"], 1.1)
        self.assertEqual(
            local_geometry["selected_leaflet_gap"]["maximum"], 2.0)
        self.assertEqual(
            local_geometry["phosphate_thickness"]["minimum"], 2.9)
        self.assertEqual(
            loaded["proximal_sign_validation"]["outer_windows_checked"], 1)
        self.assertIn("numpy", loaded["software"])
        self.assertEqual(len(loaded["script"]["sha256"]), 64)

    def test_metadata_uses_json_null_when_local_geometry_is_undefined(self):
        parser = pemia.build_parser()
        args = parser.parse_args([
            "--list", "windows.txt", "--out", "PeMIA",
            "--peptide", "segid PROA",
        ])
        edges, actual = pemia.symmetric_bin_edges(args.zmax, args.zbin)
        result = _sample_result()
        result["n_local_ok"] = 0
        result["gap"] = (np.nan, np.nan)
        result["thick"] = (np.nan, np.nan)
        for key in ("gap_min", "gap_max", "thick_min", "thick_max"):
            result[key] = np.nan

        metadata = pemia.build_metadata(
            args, [result], [], actual, edges, {}, n_outer_checked=1)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "meta.json"
            pemia.write_metadata(path, metadata)
            loaded = json.loads(path.read_text(encoding="utf-8"))
        diagnostics = loaded["windows"][0]["local_geometry_nm"]
        self.assertIsNone(diagnostics["selected_leaflet_gap"]["mean"])
        self.assertIsNone(diagnostics["phosphate_thickness"]["minimum"])


class TestMainOutputIntegration(unittest.TestCase):
    def test_main_wires_all_consolidated_outputs_without_trajectory_io(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            window_list = root / "windows.txt"
            window_list.write_text(
                "system.tpr trajectory.xtc bulk\n", encoding="utf-8")
            prefix = root / "PeMIA"
            synthetic = _sample_result()

            with mock.patch.object(pemia, "require_analysis_dependencies"), \
                 mock.patch.object(pemia, "analyse_window",
                                   return_value=synthetic), \
                 contextlib.redirect_stdout(io.StringIO()):
                pemia.main([
                    "--list", str(window_list),
                    "--out", str(prefix),
                    "--peptide", "segid PROA",
                ])

            for _, suffix, _, _, _ in pemia.DESCRIPTORS:
                self.assertTrue(Path(f"{prefix}_{suffix}.xvg").is_file())
            for suffix in (
                    "zprof_fixed.dat", "zprof_adaptive.dat", "zprof_local.dat",
                    "window_summary.tsv", "word_table.tsv", "meta.json"):
                self.assertTrue(Path(f"{prefix}_{suffix}").is_file())

            metadata = json.loads(
                Path(f"{prefix}_meta.json").read_text(encoding="utf-8"))
            self.assertEqual(metadata["windows"][0]["label"], "bulk")
            self.assertEqual(
                Path(metadata["outputs"]["word_table"]),
                Path(f"{prefix}_word_table.tsv"),
            )


class _Timestamp:
    def __init__(self, time):
        self.time = time


class _Trajectory:
    def __init__(self, times_ps):
        self._frames = [_Timestamp(t) for t in times_ps]
        self.rewound = False

    def __iter__(self):
        return iter(self._frames)

    def rewind(self):
        self.rewound = True


class _Universe:
    def __init__(self, times_ps):
        self.trajectory = _Trajectory(times_ps)


class TestFrameSlice(unittest.TestCase):
    def test_time_boundaries_are_inclusive(self):
        universe = _Universe([0, 1000, 2000, 3000, 4000])
        self.assertEqual(pemia.frame_slice(universe, 1.0, 3.0, 2), (1, 4, 2))
        self.assertTrue(universe.trajectory.rewound)

    def test_empty_time_selection_exits(self):
        with self.assertRaises(SystemExit):
            pemia.frame_slice(_Universe([0, 1000]), 2.0, 3.0, 1)

    def test_nonmonotonic_timestamps_exit(self):
        with self.assertRaises(SystemExit):
            pemia.frame_slice(_Universe([0, 2000, 1000]), None, None, 1)


class TestWindowList(unittest.TestCase):
    def test_comments_labels_and_generated_labels(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "windows.txt"
            path.write_text(
                "# PeMIA windows\n"
                "a.tpr a.xtc center\n"
                "\n"
                "b.tpr b.xtc\n",
                encoding="utf-8",
            )
            self.assertEqual(
                pemia.read_window_list(path),
                [("a.tpr", "a.xtc", "center"), ("b.tpr", "b.xtc", "w001")],
            )

    def test_malformed_row_exits_with_line_number(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "windows.txt"
            path.write_text("only_one_field\n", encoding="utf-8")
            with self.assertRaises(SystemExit) as cm:
                pemia.read_window_list(path)
            self.assertIn(":1:", str(cm.exception))


if __name__ == "__main__":
    unittest.main(verbosity=2)
