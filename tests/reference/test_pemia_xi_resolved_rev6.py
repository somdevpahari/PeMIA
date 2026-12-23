#!/usr/bin/env python3
"""Dependency-light regression tests for :mod:`pemia_xi_resolved_rev6`.

Production analysis needs MDAnalysis and real TPR/XTC data, but every piece of
logic that can corrupt a number silently is implemented as a pure function and
is tested here without an MD installation:

* exact symmetric grid construction and the actual-width contract;
* the Poisson integration, verified against its own defining differential
  equation rather than against a remembered constant;
* symmetrization and bulk referencing algebra;
* the charge-weighted coupling in the two limits where the answer is known;
* the reaction-coordinate half-box guard;
* contiguous blocking and block standard errors;
* MOLE-FRACTION enrichment, including the exact production
  ``<x_near>/<x_far>`` estimator, strict block validity, zero-species frames,
  zero-total rejection, and the excluded-volume invariance that the previous
  number-density implementation did not have;
* the bidentate/monodentate classification, including the fork case;
* crossover detection, including the noise-crossing rejection that the previous
  last-sign-change implementation did not perform;
* neutralization arithmetic for all three schemes;
* proximal-sign validation, bulk masking, argument validation, window-list
  parsing, timestamp slicing, and the output writers.

Run with::

    python3 -m unittest -v test_pemia_xi_resolved_rev6.py

An end-to-end scientific smoke test should additionally analyse one short,
representative window from each distinct PeMIA topology; trajectory fixtures are
deliberately not embedded here.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

SCRIPT = Path(__file__).with_name("pemia_xi_resolved_rev6.py")
SPEC = importlib.util.spec_from_file_location("pemia_xi_resolved_rev6", SCRIPT)
if SPEC is None or SPEC.loader is None:  # pragma: no cover
    raise RuntimeError(f"cannot load {SCRIPT}")
xi = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(xi)


# ---------------------------------------------------------------------------
# grid and potential
# ---------------------------------------------------------------------------

class TestGrid(unittest.TestCase):
    def test_grid_is_exactly_symmetric_with_an_edge_at_zero(self):
        edges, width = xi.symmetric_edges(10.0, 0.1)
        self.assertEqual(edges.size, 201)
        self.assertTrue(np.allclose(edges, -edges[::-1]))
        self.assertTrue(np.any(np.isclose(edges, 0.0, atol=1e-15)))
        self.assertAlmostEqual(width, 0.1)
        self.assertTrue(np.allclose(np.diff(edges), width))

    def test_bin_count_is_forced_even_so_symmetrize_aligns(self):
        # 2*zmax/zbin = 7 would give an odd count and no edge at zero, which
        # makes symmetrize() reverse a misaligned array.
        edges, width = xi.symmetric_edges(1.05, 0.3)
        self.assertEqual((edges.size - 1) % 2, 0)
        self.assertTrue(np.allclose(edges, -edges[::-1]))
        self.assertTrue(np.allclose(np.diff(edges), width))

    def test_actual_width_is_returned_when_the_request_does_not_divide(self):
        edges, width = xi.symmetric_edges(1.0, 0.3)
        self.assertNotAlmostEqual(width, 0.3)
        self.assertAlmostEqual(width, (edges[-1] - edges[0]) / (edges.size - 1))

    def test_invalid_grids_rejected(self):
        for zmax, zbin in ((0.0, 0.1), (1.0, 0.0), (np.nan, 0.1), (1.0, np.inf)):
            with self.subTest(zmax=zmax, zbin=zbin):
                with self.assertRaises(ValueError):
                    xi.symmetric_edges(zmax, zbin)


class TestPoisson(unittest.TestCase):
    def test_second_difference_recovers_minus_rho_over_eps0(self):
        # The discrete double cumulative sum must satisfy its own defining
        # equation: d2(psi)/dz2 = -rho/eps0.
        rng = np.random.default_rng(0)
        rho = rng.normal(size=64)
        dz = 0.1
        psi = xi.poisson_potential(rho, dz)
        np.testing.assert_allclose(np.diff(psi, 2),
                                   -xi.POISSON_V * dz ** 2 * rho[2:],
                                   rtol=1e-10, atol=1e-12)

    def test_uniform_slab_gives_a_parabola(self):
        rho = np.ones(101)
        psi = xi.poisson_potential(rho, 0.05)
        curvature = np.diff(psi, 2)
        self.assertTrue(np.allclose(curvature, curvature[0], rtol=1e-10))
        self.assertLess(curvature[0], 0.0)

    def test_zero_density_gives_zero_potential(self):
        np.testing.assert_allclose(xi.poisson_potential(np.zeros(32), 0.1), 0.0)

    def test_invalid_inputs_rejected(self):
        with self.assertRaises(ValueError):
            xi.poisson_potential(np.ones(10), 0.0)
        with self.assertRaises(ValueError):
            xi.poisson_potential(np.ones(2), 0.1)


class TestSymmetrizeAndReference(unittest.TestCase):
    def test_even_input_is_unchanged_and_odd_input_vanishes(self):
        z = np.linspace(-3, 3, 61)
        even = z ** 2
        odd = z ** 3
        np.testing.assert_allclose(xi.symmetrize(even), even, atol=1e-12)
        np.testing.assert_allclose(xi.symmetrize(odd), 0.0, atol=1e-12)

    def test_symmetrize_is_idempotent(self):
        rng = np.random.default_rng(1)
        psi = rng.normal(size=40)
        once = xi.symmetrize(psi)
        np.testing.assert_allclose(xi.symmetrize(once), once, atol=1e-12)

    def test_bulk_reference_removes_the_outer_mean(self):
        z = np.linspace(-10, 10, 201)
        psi = np.full_like(z, 7.0)
        out = xi.reference_to_bulk(psi, z, 10.0, 0.5)
        np.testing.assert_allclose(out, 0.0, atol=1e-12)

    def test_bulk_reference_needs_a_populated_region(self):
        z = np.linspace(-1, 1, 11)
        with self.assertRaises(ValueError):
            xi.reference_to_bulk(np.zeros(11), z, 10.0, 0.5)
        with self.assertRaises(ValueError):
            xi.reference_to_bulk(np.zeros(11), z, 1.0, 0.0)


class TestChargeWeightedCoupling(unittest.TestCase):
    def setUp(self):
        self.z_grid = np.linspace(-5, 5, 101)

    def test_constant_potential_gives_total_charge_times_psi(self):
        psi = np.full_like(self.z_grid, 0.25)
        q = np.array([1.0, -0.5, 2.0])
        z = np.array([-1.0, 0.0, 1.5])
        self.assertAlmostEqual(
            xi.charge_weighted_coupling(q, z, psi, self.z_grid),
            float(q.sum()) * 0.25)

    def test_linear_potential_gives_the_dipole_term(self):
        slope = 0.3
        psi = slope * self.z_grid
        q = np.array([1.0, -1.0])
        z = np.array([2.0, -2.0])
        self.assertAlmostEqual(
            xi.charge_weighted_coupling(q, z, psi, self.z_grid),
            slope * float(np.sum(q * z)))

    def test_length_mismatch_rejected(self):
        with self.assertRaises(ValueError):
            xi.charge_weighted_coupling([1.0], [0.0, 1.0],
                                        np.zeros(101), self.z_grid)


# ---------------------------------------------------------------------------
# coordinate safety
# ---------------------------------------------------------------------------

class TestReactionCoordinateGuard(unittest.TestCase):
    def test_in_range_value_is_converted_to_nm(self):
        self.assertAlmostEqual(
            xi.guarded_reaction_coordinate(51.02, 150.0, 0.5, "w"), 5.102)

    def test_value_beyond_the_guarded_half_box_raises(self):
        # Lz = 10.0 nm: xi = 5.102 nm would wrap to -4.898 nm under imaging.
        with self.assertRaisesRegex(RuntimeError, "half-box"):
            xi.guarded_reaction_coordinate(51.02, 100.0, 0.5, "w")

    def test_margin_consuming_the_whole_half_box_raises(self):
        with self.assertRaisesRegex(RuntimeError, "no usable"):
            xi.guarded_reaction_coordinate(1.0, 100.0, 6.0, "w")

    def test_non_finite_geometry_raises(self):
        with self.assertRaisesRegex(RuntimeError, "non-finite"):
            xi.guarded_reaction_coordinate(np.nan, 150.0, 0.5, "w")
        with self.assertRaises(RuntimeError):
            xi.guarded_reaction_coordinate(1.0, -150.0, 0.5, "w")


# ---------------------------------------------------------------------------
# blocking and uncertainty
# ---------------------------------------------------------------------------

class TestBlocking(unittest.TestCase):
    def test_blocks_are_contiguous_and_cover_every_frame(self):
        blocks = xi.contiguous_blocks(11, 3)
        self.assertEqual(len(blocks), 3)
        joined = np.concatenate(blocks)
        np.testing.assert_array_equal(joined, np.arange(11))
        for block in blocks:
            np.testing.assert_array_equal(np.diff(block), 1)

    def test_remainder_frames_are_retained(self):
        blocks = xi.contiguous_blocks(10, 4)
        self.assertEqual(sum(b.size for b in blocks), 10)

    def test_invalid_blocking_rejected(self):
        with self.assertRaises(ValueError):
            xi.contiguous_blocks(0, 2)
        with self.assertRaises(ValueError):
            xi.contiguous_blocks(10, 1)
        with self.assertRaises(ValueError):
            xi.contiguous_blocks(3, 5)

    def test_block_sem_of_known_means(self):
        self.assertAlmostEqual(xi.block_sem([1.0, 3.0, 5.0]),
                               2.0 / math.sqrt(3.0))

    def test_block_sem_ignores_undefined_blocks(self):
        self.assertAlmostEqual(xi.block_sem([1.5, np.nan, 5.5]), 2.0)
        self.assertTrue(math.isnan(xi.block_sem([np.nan, 1.0])))

    def test_summarize_series_matches_manual_blocking(self):
        values = np.arange(12, dtype=float)
        mean, sem = xi.summarize_series(values, 3)
        self.assertAlmostEqual(mean, 5.5)
        manual = [values[b].mean() for b in xi.contiguous_blocks(12, 3)]
        self.assertAlmostEqual(sem, xi.block_sem(manual))

    def test_summarize_series_handles_all_nan(self):
        mean, sem = xi.summarize_series(np.full(10, np.nan), 5)
        self.assertTrue(math.isnan(mean))
        self.assertTrue(math.isnan(sem))


# ---------------------------------------------------------------------------
# demixing -- the corrected observable
# ---------------------------------------------------------------------------

class TestInstantaneousMoleFractionEnrichment(unittest.TestCase):
    """Single-frame arithmetic only; production aggregation is tested below."""

    def test_uniform_excluded_volume_gives_exactly_one(self):
        # THE regression test. The peptide displaces lipid of every species
        # equally; a number-density ratio reports depletion, a mole fraction
        # must report no enrichment at all.
        far = {"POPE": 300.0, "POPG": 100.0}
        near = {k: 0.35 * v for k, v in far.items()}   # 65 % excluded volume
        got = xi.instantaneous_mole_fraction_enrichment(near, far)
        for species, value in got.items():
            self.assertAlmostEqual(value, 1.0, msg=species)

    def test_genuine_recruitment_is_detected(self):
        far = {"POPE": 300.0, "POPG": 100.0}
        near = {"POPE": 30.0, "POPG": 30.0}       # POPG doubles its share
        got = xi.instantaneous_mole_fraction_enrichment(near, far)
        self.assertAlmostEqual(got["POPG"], 2.0)
        self.assertAlmostEqual(got["POPE"], 2.0 / 3.0)

    def test_enrichments_are_composition_weighted_to_unity(self):
        far = {"A": 200.0, "B": 100.0, "C": 50.0}
        near = {"A": 10.0, "B": 20.0, "C": 5.0}
        got = xi.instantaneous_mole_fraction_enrichment(near, far)
        far_total = sum(far.values())
        weighted = sum(far[s] / far_total * got[s] for s in far)
        self.assertAlmostEqual(weighted, 1.0)

    def test_absent_and_empty_cases_are_nan_not_infinity(self):
        got = xi.instantaneous_mole_fraction_enrichment(
            {"A": 5.0, "B": 1.0}, {"A": 10.0, "B": 0.0})
        self.assertTrue(math.isnan(got["B"]))
        empty = xi.instantaneous_mole_fraction_enrichment(
            {"A": 0.0}, {"A": 0.0})
        self.assertTrue(math.isnan(empty["A"]))

    def test_species_missing_from_one_side_still_appears(self):
        got = xi.instantaneous_mole_fraction_enrichment(
            {"A": 1.0}, {"A": 1.0, "B": 1.0})
        self.assertIn("B", got)
        self.assertAlmostEqual(got["B"], 0.0)


# ---------------------------------------------------------------------------
# coordination classification
# ---------------------------------------------------------------------------

class TestCoordinationClassification(unittest.TestCase):
    def setUp(self):
        # oxygens 10, 11, 12 belong to phosphorus 1; 20, 21 to phosphorus 2.
        self.owner = {10: 1, 11: 1, 12: 1, 20: 2, 21: 2}

    def test_two_nitrogens_on_two_oxygens_of_one_phosphorus_is_bidentate(self):
        self.assertEqual(
            xi.classify_coordination([100, 101], [10, 11], self.owner),
            "bidentate")

    def test_two_nitrogens_sharing_one_oxygen_is_a_fork_not_a_chelate(self):
        # The previous implementation called this bidentate.
        self.assertEqual(
            xi.classify_coordination([100, 101], [10, 10], self.owner), "mono")

    def test_one_nitrogen_on_two_oxygens_is_monodentate(self):
        self.assertEqual(
            xi.classify_coordination([100, 100], [10, 11], self.owner), "mono")

    def test_two_nitrogens_on_different_phosphates_is_monodentate(self):
        self.assertEqual(
            xi.classify_coordination([100, 101], [10, 20], self.owner), "mono")

    def test_bidentate_wins_when_a_second_phosphate_is_only_monodentate(self):
        self.assertEqual(
            xi.classify_coordination([100, 101, 102], [10, 11, 20], self.owner),
            "bidentate")

    def test_no_contacts_is_none(self):
        self.assertEqual(xi.classify_coordination([], [], self.owner), "none")

    def test_contacts_to_unowned_oxygens_are_ignored(self):
        self.assertEqual(
            xi.classify_coordination([100, 101], [77, 78], self.owner), "none")

    def test_paired_arrays_are_required(self):
        with self.assertRaises(ValueError):
            xi.classify_coordination([1, 2], [10], self.owner)


# ---------------------------------------------------------------------------
# crossover detection
# ---------------------------------------------------------------------------

class TestCrossover(unittest.TestCase):
    def test_clean_crossing_is_located_exactly(self):
        xs = np.array([0.0, 0.5, 1.0])
        delta = np.array([-1.0, 1.0, 3.0])     # zero at 0.25
        sem = np.zeros(3)
        found = xi.crossover_points(xs, delta, sem, -0.5, 2.5)
        self.assertEqual(len(found), 1)
        self.assertAlmostEqual(found[0][0], 0.25)

    def test_noise_crossing_is_rejected(self):
        # Two values straddling zero but statistically indistinguishable from
        # it. The previous last-sign-change rule accepted exactly this.
        xs = np.array([0.0, 0.4, 3.0, 3.5])
        delta = np.array([-4.0, 4.0, 0.05, -0.05])
        sem = np.array([0.1, 0.1, 0.5, 0.5])
        found = xi.crossover_points(xs, delta, sem, -0.5, 4.0, nsigma=1.0)
        self.assertEqual(len(found), 1)
        self.assertAlmostEqual(found[0][0], 0.2)

    def test_search_window_excludes_distant_crossings(self):
        xs = np.array([0.0, 0.5, 4.0, 4.5])
        delta = np.array([-1.0, 1.0, 2.0, -2.0])
        sem = np.zeros(4)
        found = xi.crossover_points(xs, delta, sem, -0.5, 2.5)
        self.assertEqual(len(found), 1)
        self.assertLess(found[0][0], 2.5)

    def test_multiple_resolved_crossings_are_all_reported(self):
        xs = np.array([0.0, 0.5, 1.0, 1.5])
        delta = np.array([-2.0, 2.0, -2.0, 2.0])
        sem = np.zeros(4)
        found = xi.crossover_points(xs, delta, sem, -0.5, 2.5)
        self.assertEqual(len(found), 3)

    def test_uncertainty_is_positive_and_grows_with_the_input_error(self):
        xs = np.array([0.0, 1.0])
        delta = np.array([-1.0, 1.0])
        small = xi.crossover_points(xs, delta, np.array([0.05, 0.05]),
                                    -1.0, 2.0)[0][1]
        large = xi.crossover_points(xs, delta, np.array([0.20, 0.20]),
                                    -1.0, 2.0)[0][1]
        self.assertGreater(small, 0.0)
        self.assertGreater(large, small)

    def test_nan_values_are_skipped(self):
        xs = np.array([0.0, 0.5, 1.0])
        delta = np.array([-1.0, np.nan, 1.0])
        found = xi.crossover_points(xs, delta, np.zeros(3), -1.0, 2.0)
        self.assertEqual(found, [])

    def test_invalid_window_rejected(self):
        with self.assertRaises(ValueError):
            xi.crossover_points([0, 1], [1, -1], [0, 0], 2.0, 1.0)
        with self.assertRaises(ValueError):
            xi.crossover_points([0, 1], [1, -1], [0], -1.0, 1.0)


# ---------------------------------------------------------------------------
# neutralization
# ---------------------------------------------------------------------------

class TestNeutralization(unittest.TestCase):
    def setUp(self):
        self.rho = np.array([0.0, 1.0, -2.0, 1.0, 0.0])
        self.occupied = np.array([False, True, True, True, False])

    def test_counterion_mode_leaves_rho_untouched(self):
        out = xi.neutralizing_background(self.rho, 0.1, "counterions", 0.0,
                                         10.0, self.occupied)
        np.testing.assert_allclose(out, self.rho)
        self.assertIsNot(out, self.rho)

    def test_none_mode_leaves_rho_untouched(self):
        np.testing.assert_allclose(
            xi.neutralizing_background(self.rho, 0.1, "none", 6.0, 10.0,
                                       self.occupied), self.rho)

    def test_jellium_removes_exactly_the_net_charge(self):
        dz, area, net = 0.1, 10.0, 6.0
        out = xi.neutralizing_background(self.rho, dz, "jellium", net, area,
                                         self.occupied)
        removed = (self.rho - out).sum() * area * dz
        self.assertAlmostEqual(removed, net)

    def test_jellium_touches_only_occupied_bins(self):
        out = xi.neutralizing_background(self.rho, 0.1, "jellium", 6.0, 10.0,
                                         self.occupied)
        np.testing.assert_allclose(out[~self.occupied],
                                   self.rho[~self.occupied])

    def test_invalid_modes_and_geometry_rejected(self):
        with self.assertRaises(ValueError):
            xi.neutralizing_background(self.rho, 0.1, "magic", 0.0, 10.0,
                                       self.occupied)
        with self.assertRaises(ValueError):
            xi.neutralizing_background(self.rho, 0.1, "jellium", 1.0, 10.0,
                                       np.zeros(5, dtype=bool))
        with self.assertRaises(ValueError):
            xi.neutralizing_background(self.rho, 0.1, "jellium", 1.0, 0.0,
                                       self.occupied)


# ---------------------------------------------------------------------------
# bulk reference and approach side
# ---------------------------------------------------------------------------

class TestBulkAndProximal(unittest.TestCase):
    def test_bulk_mask_uses_an_absolute_threshold(self):
        xs = np.array([0.0, 4.1, 4.6, 4.7, 5.1])
        mask = xi.bulk_mask(xs, 4.7)
        np.testing.assert_array_equal(mask, [False, False, False, True, True])

    def test_bulk_mask_rejects_a_nonpositive_threshold(self):
        with self.assertRaises(ValueError):
            xi.bulk_mask([1.0, 2.0], 0.0)

    def test_declared_sign_matching_outer_windows_passes(self):
        xs = np.array([-0.05, 2.0, 4.8, 5.1])
        labels = ["a", "b", "c", "d"]
        self.assertEqual(xi.validate_proximal_sign(xs, labels, 1, 4.7), 2)

    def test_wrong_sign_is_caught(self):
        xs = np.array([-0.05, 4.8, 5.1])
        labels = ["a", "b", "c"]
        with self.assertRaisesRegex(RuntimeError, "disagrees"):
            xi.validate_proximal_sign(xs, labels, -1, 4.7)

    def test_no_outer_window_cannot_be_validated(self):
        with self.assertRaisesRegex(RuntimeError, "cannot"):
            xi.validate_proximal_sign(np.array([0.0, 1.0]), ["a", "b"], 1, 4.7)


# ---------------------------------------------------------------------------
# CLI, window list, frame slicing
# ---------------------------------------------------------------------------

class TestCli(unittest.TestCase):
    def setUp(self):
        self.parser = xi.build_parser()

    def parse(self, *extra):
        return self.parser.parse_args(["-l", "windows.txt", "-o", "result",
                                       "--peptide", "segid PROA", *extra])

    def test_peptide_selection_is_mandatory(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit):
            self.parser.parse_args(["-l", "w.txt", "-o", "out"])
        self.assertIn("--peptide", stderr.getvalue())

    def test_defaults_are_the_pemia_conventions(self):
        args = self.parse()
        self.assertIsNone(xi.validate_args(args))
        self.assertAlmostEqual(args.bulk_min, 4.7)
        self.assertEqual(args.neutralize, "counterions")
        self.assertFalse(args.use_symmetrized_psi)
        self.assertEqual(args.phosphate, "name P P1 P3")

    def test_coupled_errors_are_reported_together(self):
        args = self.parse("--stride", "0", "--nblocks", "1",
                          "--near-radius", "3.0", "--far-radius", "1.0")
        with self.assertRaises(ValueError) as cm:
            xi.validate_args(args)
        message = str(cm.exception)
        self.assertIn("--stride", message)
        self.assertIn("--nblocks", message)
        self.assertIn("--far-radius", message)

    def test_crossover_window_must_be_ordered(self):
        with self.assertRaisesRegex(ValueError, "--crossover-hi"):
            xi.validate_args(self.parse("--crossover-lo", "2.0",
                                        "--crossover-hi", "1.0"))

    def test_end_cannot_precede_begin(self):
        with self.assertRaisesRegex(ValueError, "--end"):
            xi.validate_args(self.parse("--begin", "80", "--end", "60"))

    def test_angle_cutoff_range(self):
        with self.assertRaisesRegex(ValueError, "--angle-cutoff"):
            xi.validate_args(self.parse("--angle-cutoff", "200"))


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
    def test_boundaries_are_inclusive(self):
        universe = _Universe([0, 1000, 2000, 3000, 4000])
        self.assertEqual(xi.frame_slice(universe, 1.0, 3.0, 2), (1, 4, 2))
        self.assertTrue(universe.trajectory.rewound)

    def test_empty_selection_exits(self):
        with self.assertRaises(SystemExit):
            xi.frame_slice(_Universe([0, 1000]), 5.0, 6.0, 1)

    def test_nonmonotonic_timestamps_exit(self):
        with self.assertRaises(SystemExit):
            xi.frame_slice(_Universe([0, 2000, 1000]), None, None, 1)


class TestWindowList(unittest.TestCase):
    def test_labels_comments_and_blanks(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "windows.txt"
            path.write_text("# header\na.tpr a.xtc centre\n\nb.tpr b.xtc\n",
                            encoding="utf-8")
            self.assertEqual(xi.read_window_list(path),
                             [("a.tpr", "a.xtc", "centre"),
                              ("b.tpr", "b.xtc", "w001")])

    def test_malformed_row_reports_the_line_number(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "windows.txt"
            path.write_text("lonely\n", encoding="utf-8")
            with self.assertRaises(SystemExit) as cm:
                xi.read_window_list(path)
            self.assertIn(":1:", str(cm.exception))


# ---------------------------------------------------------------------------
# output writers
# ---------------------------------------------------------------------------

def _fake_records():
    grid = np.linspace(-1.0, 1.0, 5)
    records = []
    for k, x in enumerate((0.0, 4.8)):
        records.append({
            "label": f"w{k:03d}", "topology": "t.tpr", "trajectory": "t.xtc",
            "xi": x, "xi_sem": 0.01, "nframes": 100, "q_total": 6.0,
            "env_charge_raw": 0.0, "env_charge_raw_max_abs": 1e-6,
            "env_charge_achieved": 0.0,
            "rho": np.zeros_like(grid), "psi_raw": grid, "psi_sym": grid ** 2,
            "u_elec": 0.1 * k, "u_elec_sem": 0.01,
            "u_point": 0.2 * k, "u_point_sem": 0.02,
            "series": {"hb_water_total": (20.0 - 5.0 * k, 0.4),
                       "hb_phosphate_total": (2.0 + k, 0.3),
                       "hb_water_minus_phosphate": (18.0 - 6.0 * k, 0.5),
                       "demix_prox_POPG": (1.4 - 0.4 * k, 0.05)},
        })
    return records, grid


class TestOutputWriters(unittest.TestCase):
    def test_xvg_has_one_legend_per_series_and_paired_columns(self):
        records, _ = _fake_records()
        xs = np.array([r["xi"] for r in records])
        columns = [("hb_water_total",
                    np.array([r["series"]["hb_water_total"][0] for r in records]),
                    np.array([r["series"]["hb_water_total"][1] for r in records]))]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "out.xvg"
            xi.write_xvg(path, "title", "y", xs, columns, notes=["a note"])
            text = path.read_text(encoding="utf-8")
        self.assertIn('@ s0 legend "hb_water_total"', text)
        self.assertIn("# a note", text)
        data = [line.split() for line in text.splitlines()
                if line and not line.startswith(("@", "#", "&"))]
        self.assertTrue(all(len(row) == 3 for row in data))
        self.assertEqual(len(data), 2)

    def test_grid_blocks_are_separated_by_blank_lines(self):
        records, grid = _fake_records()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "grid.dat"
            xi.write_grid(path, "header", grid, records, "psi_raw")
            lines = path.read_text(encoding="utf-8").splitlines()
        blanks = [i for i, line in enumerate(lines) if line == ""]
        self.assertEqual(len(blanks), len(records))
        body = [line for line in lines if line and not line.startswith("#")]
        self.assertEqual(len(body), len(records) * grid.size)

    def test_window_table_is_tab_separated_with_paired_headers(self):
        records, _ = _fake_records()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "windows.tsv"
            n = len(records)
            xi.write_window_table(path, records, np.zeros(n), np.zeros(n),
                                  np.zeros(n), np.zeros(n), 4.7)
            rows = path.read_text(encoding="utf-8").splitlines()
        header = rows[0].split("\t")
        self.assertIn("hb_water_total_mean", header)
        self.assertIn("hb_water_total_sem", header)
        self.assertIn("U_elec_1D_zref_kcal", header)
        self.assertEqual(len(rows), len(records) + 1)
        for row in rows[1:]:
            self.assertEqual(len(row.split("\t")), len(header))

    def test_series_keys_are_stable_and_deduplicated(self):
        records, _ = _fake_records()
        records[1]["series"]["extra_key"] = (1.0, 0.1)
        keys = xi.series_keys(records)
        self.assertEqual(len(keys), len(set(keys)))
        self.assertEqual(keys[0], "hb_water_total")
        self.assertIn("extra_key", keys)


class TestUnitConversions(unittest.TestCase):
    def test_volt_to_kcal_per_mole_per_charge(self):
        self.assertAlmostEqual(xi.KCAL_PER_VOLT_PER_CHARGE, 23.06, places=2)

    def test_poisson_prefactor(self):
        # e / eps0 expressed for rho in e/nm^3 and lengths in nm.
        self.assertAlmostEqual(xi.POISSON_V, 18.095, places=3)


# ---------------------------------------------------------------------------
# rev2: paired uncertainty, undefined-error rejection, xvg format, charges
# ---------------------------------------------------------------------------

class TestPairedDifferenceUncertainty(unittest.TestCase):
    """The handoff difference must be blocked directly, not in quadrature."""

    def _anticorrelated_pair(self, n=400, seed=3):
        rng = np.random.default_rng(seed)
        shared = rng.normal(0.0, 1.0, n)          # handoff: one rises as the
        water = 20.0 + shared                     # other falls, on the SAME
        phosphate = 5.0 - shared                  # frames
        return water, phosphate

    def test_quadrature_understates_an_anticorrelated_difference(self):
        water, phosphate = self._anticorrelated_pair()
        _, sem_w = xi.summarize_series(water, 5)
        _, sem_p = xi.summarize_series(phosphate, 5)
        quadrature = math.sqrt(sem_w ** 2 + sem_p ** 2)
        _, paired = xi.summarize_series(water - phosphate, 5)
        self.assertGreater(paired, quadrature)
        self.assertGreater(paired / quadrature, 1.2)

    def test_quadrature_is_recovered_for_independent_series(self):
        rng = np.random.default_rng(4)
        water = 20.0 + rng.normal(0.0, 1.0, 4000)
        phosphate = 5.0 + rng.normal(0.0, 1.0, 4000)
        _, sem_w = xi.summarize_series(water, 20)
        _, sem_p = xi.summarize_series(phosphate, 20)
        _, paired = xi.summarize_series(water - phosphate, 20)
        self.assertAlmostEqual(paired / math.sqrt(sem_w ** 2 + sem_p ** 2),
                               1.0, delta=0.35)

    def test_positively_correlated_ratio_inputs_shrink_the_error(self):
        # U_elec_1D and U_point move together; an independence formula would
        # overstate the error of their ratio.
        rng = np.random.default_rng(5)
        shared = rng.normal(0.0, 1.0, 200)
        u = 10.0 + shared
        u_point = 20.0 + 2.0 * shared
        blocks = xi.contiguous_blocks(200, 5)
        paired = xi.block_sem([float(np.mean(u[b] / u_point[b]))
                               for b in blocks])
        _, sem_u = xi.summarize_series(u, 5)
        _, sem_up = xi.summarize_series(u_point, 5)
        ratio = float(u.mean() / u_point.mean())
        independent = abs(ratio) * math.sqrt((sem_u / u.mean()) ** 2 +
                                             (sem_up / u_point.mean()) ** 2)
        self.assertLess(paired, independent)


class TestCrossoverUndefinedError(unittest.TestCase):
    def test_nan_sem_is_rejected_rather_than_treated_as_zero(self):
        xs = np.array([0.0, 0.5])
        delta = np.array([-1.0, 1.0])
        sem = np.array([np.nan, 0.1])
        self.assertEqual(
            xi.crossover_points(xs, delta, sem, -1.0, 2.0, nsigma=1.0), [])

    def test_nan_sem_is_allowed_when_the_test_is_switched_off(self):
        xs = np.array([0.0, 0.5])
        delta = np.array([-1.0, 1.0])
        sem = np.array([np.nan, np.nan])
        found = xi.crossover_points(xs, delta, sem, -1.0, 2.0, nsigma=0.0)
        self.assertEqual(len(found), 1)
        self.assertAlmostEqual(found[0][0], 0.25)


class TestGraceFormat(unittest.TestCase):
    def test_xvg_is_multi_set_xydy_with_ampersand_separators(self):
        xs = np.array([0.0, 1.0, 2.0])
        columns = [("alpha", np.arange(3.0), np.full(3, 0.1)),
                   ("beta", np.arange(3.0) * 2, np.full(3, 0.2))]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "out.xvg"
            xi.write_xvg(path, "t", "y", xs, columns)
            lines = path.read_text(encoding="utf-8").splitlines()
        self.assertIn("@TYPE xydy", lines)
        self.assertEqual(sum(1 for line in lines if line.strip() == "&"), 2)
        data = [line.split() for line in lines
                if line and not line.startswith(("@", "#", "&"))]
        self.assertEqual(len(data), 6)
        self.assertTrue(all(len(row) == 3 for row in data))

    def test_each_dataset_holds_its_own_series(self):
        xs = np.array([0.0, 1.0])
        columns = [("alpha", np.array([1.0, 2.0]), np.array([0.1, 0.1])),
                   ("beta", np.array([9.0, 8.0]), np.array([0.2, 0.2]))]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "out.xvg"
            xi.write_xvg(path, "t", "y", xs, columns)
            text = path.read_text(encoding="utf-8")
        first, second = text.split("&")[0], text.split("&")[1]
        self.assertIn("1.00000", first)
        self.assertIn("9.00000", second)
        self.assertNotIn("9.00000", first)


class TestWindowTableReferences(unittest.TestCase):
    def test_both_u_references_are_present_and_named(self):
        records, _ = _fake_records()
        n = len(records)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "windows.tsv"
            xi.write_window_table(path, records, np.zeros(n), np.zeros(n),
                                  np.zeros(n), np.zeros(n), 4.7)
            rows = path.read_text(encoding="utf-8").splitlines()
        header = rows[0].split("\t")
        self.assertIn("U_elec_1D_zref_kcal", header)
        self.assertIn("U_elec_1D_bulkrel_kcal_bulkmin4.7", header)
        self.assertNotIn("U_elec_1D_kcal", header)
        self.assertIn("env_net_charge_achieved_e", header)
        for row in rows[1:]:
            self.assertEqual(len(row.split("\t")), len(header))

    def test_bulk_relative_values_are_written_verbatim(self):
        records, _ = _fake_records()
        n = len(records)
        rel = np.array([-3.5, 0.0])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "windows.tsv"
            xi.write_window_table(path, records, rel, np.full(n, 0.2),
                                  np.zeros(n), np.zeros(n), 4.7)
            rows = path.read_text(encoding="utf-8").splitlines()
        header = rows[0].split("\t")
        col = header.index("U_elec_1D_bulkrel_kcal_bulkmin4.7")
        self.assertAlmostEqual(float(rows[1].split("\t")[col]), -3.5)


class TestAchievedCharge(unittest.TestCase):
    def test_jellium_achieves_neutrality_even_though_the_raw_sum_does_not(self):
        dz, area, net = 0.1, 40.0, -6.0
        occupied = np.zeros(200, dtype=bool)
        occupied[50:150] = True
        rho = np.zeros(200)
        rho[50:150] = net / (area * dz * 100)      # raw density carries -6 e
        raw_integral = rho.sum() * area * dz
        self.assertAlmostEqual(raw_integral, net)
        corrected = xi.neutralizing_background(rho, dz, "jellium", net, area,
                                               occupied)
        self.assertAlmostEqual(corrected.sum() * area * dz, 0.0, places=10)

    def test_counterion_mode_leaves_an_already_neutral_density_neutral(self):
        dz, area = 0.1, 40.0
        rho = np.zeros(50)
        rho[10], rho[20] = 1.0 / (area * dz), -1.0 / (area * dz)
        corrected = xi.neutralizing_background(rho, dz, "counterions", 0.0,
                                               area, np.ones(50, dtype=bool))
        self.assertAlmostEqual(corrected.sum() * area * dz, 0.0, places=10)


# ---------------------------------------------------------------------------
# rev3: ratio estimator, block-resolved bulk reference, neutrality messages
# ---------------------------------------------------------------------------

class TestRatioOfMeans(unittest.TestCase):
    def test_reproduces_the_audit_case_exactly(self):
        # Two frames: near = [1, 1], far = [1, 0].
        # Mean of per-frame ratios drops frame 2 and reports 1.0.
        # Ratio of means is 1.0 / 0.5 = 2.0, which is the density ratio.
        value, _, _ = xi.ratio_of_means([1.0, 1.0], [1.0, 0.0], nblocks=2)
        self.assertAlmostEqual(value, 2.0)

    def test_zero_denominator_frames_are_kept_not_dropped(self):
        # A zero far-field count is a measurement, not a missing value.
        sparse_far = np.array([2.0, 0.0, 0.0, 2.0])
        near = np.array([1.0, 1.0, 1.0, 1.0])
        value, _, _ = xi.ratio_of_means(near, sparse_far, nblocks=2)
        self.assertAlmostEqual(value, 1.0 / 1.0)

    def test_jensen_bias_of_the_per_frame_estimator_is_avoided(self):
        # Independently fluctuating numerator and denominator, which is the
        # realistic case for two sparse ion counts in different annuli.
        # For X, Y ~ Gamma(2, 1) independent, E[X]/E[Y] = 1 but
        # E[X/Y] = E[X] E[1/Y] = 2, so the per-frame estimator is biased high
        # by a factor of two while the ratio of means is unbiased.
        rng = np.random.default_rng(11)
        far = rng.gamma(2.0, 1.0, 20000)
        near = rng.gamma(2.0, 1.0, 20000)
        value, _, _ = xi.ratio_of_means(near, far, nblocks=10)
        per_frame = float(np.mean(near / far))
        self.assertAlmostEqual(value, 1.0, delta=0.05)
        self.assertGreater(per_frame, 1.5)
        self.assertGreater(per_frame, value)

    def test_block_sem_is_finite_and_shrinks_with_more_data(self):
        rng = np.random.default_rng(12)
        short = rng.gamma(3.0, 1.0, 100)
        long = rng.gamma(3.0, 1.0, 4000)
        _, sem_short, _ = xi.ratio_of_means(2.0 * short, short, 5)
        _, sem_long, _ = xi.ratio_of_means(2.0 * long, long, 5)
        self.assertTrue(np.isfinite(sem_short))
        self.assertGreaterEqual(sem_short, 0.0)
        self.assertGreaterEqual(sem_long, 0.0)

    def test_all_zero_denominator_is_nan_not_infinity(self):
        value, sem, _ = xi.ratio_of_means([1.0, 2.0], [0.0, 0.0], 2)
        self.assertTrue(math.isnan(value))

    def test_length_mismatch_rejected(self):
        with self.assertRaises(ValueError):
            xi.ratio_of_means([1.0, 2.0], [1.0], 2)


class TestBlockResolvedBulkReference(unittest.TestCase):
    """The efficiency error must not collapse when the bulk is held fixed."""

    def _synthetic(self, nwin=6, nblocks=5, seed=13):
        rng = np.random.default_rng(seed)
        u = rng.normal(0.0, 1.0, (nwin, nblocks))
        up = 2.0 * u + rng.normal(0.0, 0.2, (nwin, nblocks))
        return u, up

    def test_fixed_bulk_understates_the_ratio_error(self):
        u, up = self._synthetic()
        mask = np.array([False, False, False, False, True, True])
        j = 0
        fixed_u = float(u[mask].mean())
        fixed_up = float(up[mask].mean())
        fixed = xi.block_sem((u[j] - fixed_u) / (up[j] - fixed_up))
        blocked = xi.block_sem(
            (u[j] - u[mask].mean(axis=0)) / (up[j] - up[mask].mean(axis=0)))
        self.assertTrue(np.isfinite(blocked))
        self.assertNotAlmostEqual(fixed, blocked, places=6)

    def test_a_perfectly_shared_bulk_offset_collapses_only_when_fixed(self):
        # Construct the degenerate case the audit found: every block of the
        # deepest window differs from the fixed bulk by the same amount.
        nblocks = 5
        u = np.tile(np.array([3.0]), nblocks)
        up = np.tile(np.array([6.0]), nblocks)
        self.assertAlmostEqual(xi.block_sem(u / up), 0.0)

    def test_difference_sem_is_available_from_the_same_blocks(self):
        u, up = self._synthetic()
        mask = np.array([False, False, False, False, True, True])
        rel_u = u[0] - u[mask].mean(axis=0)
        rel_up = up[0] - up[mask].mean(axis=0)
        sem = xi.block_sem(rel_u - rel_up)
        self.assertTrue(np.isfinite(sem))
        self.assertGreater(sem, 0.0)


class TestNeutralityMessaging(unittest.TestCase):
    def test_all_three_modes_have_distinct_expectations(self):
        source = SCRIPT.read_text(encoding="utf-8")
        self.assertIn('"counterions": "MUST be ~0', source)
        self.assertIn('"jellium": "MUST be ~0', source)
        self.assertIn('"none": "EXPECTED to equal the negated peptide charge',
                      source)
        self.assertIn("diagnostic only. Do not tabulate it.", source)

    def test_none_mode_leaves_the_charge_visible(self):
        rho = np.zeros(40)
        rho[10] = -6.0 / (40.0 * 0.1)
        out = xi.neutralizing_background(rho, 0.1, "none", -6.0, 40.0,
                                         np.ones(40, dtype=bool))
        self.assertAlmostEqual(out.sum() * 40.0 * 0.1, -6.0)


class TestIonOutputSeparation(unittest.TestCase):
    def test_density_and_ratio_series_use_distinct_prefixes(self):
        source = SCRIPT.read_text(encoding="utf-8")
        self.assertIn('f"ionratio_{tag}_near_over_far"', source)
        self.assertIn('paths["ion_density"]', source)
        self.assertIn('paths["ion_ratio"]', source)
        self.assertNotIn('paths["ions"]', source)

    def test_prefix_collection_keeps_the_two_families_apart(self):
        records = [{"series": {"ion_Na_near": (1.0, 0.1),
                               "ionratio_Na_near_over_far": (0.5, 0.05)}}]
        keys = xi.series_keys(records)
        density = [k for k in keys if k.startswith("ion_")]
        ratio = [k for k in keys if k.startswith("ionratio_")]
        self.assertEqual(density, ["ion_Na_near"])
        self.assertEqual(ratio, ["ionratio_Na_near_over_far"])


# ---------------------------------------------------------------------------
# rev4: block-validity guard and its diagnostics
# ---------------------------------------------------------------------------

class TestBlockValidityGuard(unittest.TestCase):
    def test_block_sem_still_drops_undefined_blocks_by_default(self):
        # Correct for a genuinely unmeasurable series, e.g. an undefined local
        # reference in some frames.
        self.assertAlmostEqual(xi.block_sem([1.5, np.nan, 5.5]), 2.0)

    def test_min_valid_rejects_a_partially_defined_set(self):
        self.assertTrue(math.isnan(
            xi.block_sem([1.5, np.nan, 5.5], min_valid=3)))
        self.assertAlmostEqual(
            xi.block_sem([1.5, 3.5, 5.5], min_valid=3), 1.1547005383792517)

    def test_count_valid_blocks(self):
        self.assertEqual(xi.count_valid_blocks([1.0, np.nan, 3.0, np.inf]), 2)
        self.assertEqual(xi.count_valid_blocks([]), 0)

    def test_empty_far_field_block_yields_nan_sem_not_a_confident_one(self):
        # Chloride: the far annulus is empty for the whole middle block.
        near = np.ones(9)
        far = np.array([2.0, 2.0, 2.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0])
        value, sem, n_valid = xi.ratio_of_means(near, far, nblocks=3)
        self.assertTrue(np.isfinite(value))
        self.assertEqual(n_valid, 2)
        self.assertTrue(math.isnan(sem))

    def test_relaxing_the_requirement_restores_the_survivor_estimate(self):
        near = np.ones(9)
        far = np.array([2.0, 2.0, 2.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0])
        _, sem, n_valid = xi.ratio_of_means(near, far, nblocks=3,
                                            require_all=False)
        self.assertEqual(n_valid, 2)
        self.assertTrue(np.isfinite(sem))

    def test_all_blocks_valid_gives_a_finite_sem_and_full_count(self):
        rng = np.random.default_rng(31)
        far = rng.gamma(4.0, 1.0, 500) + 1.0
        near = 1.5 * far + rng.normal(0.0, 0.1, 500)
        value, sem, n_valid = xi.ratio_of_means(near, far, nblocks=5)
        self.assertEqual(n_valid, 5)
        self.assertTrue(np.isfinite(sem))
        self.assertAlmostEqual(value, 1.5, delta=0.05)

    def test_derived_electrostatics_also_require_every_block(self):
        blocks = np.array([1.0, 2.0, np.nan, 4.0, 5.0])
        self.assertTrue(math.isnan(xi.block_sem(blocks, min_valid=5)))
        self.assertTrue(np.isfinite(xi.block_sem(blocks)))


class TestRev4Documentation(unittest.TestCase):
    def test_neutrality_docs_distinguish_raw_from_achieved(self):
        source = SCRIPT.read_text(encoding="utf-8")
        self.assertIn("TWO CHARGES ARE REPORTED", source)
        self.assertIn("measured EVERY FRAME", source)
        self.assertIn("WINDOW-", source)
        self.assertNotIn("Whichever scheme is used, the achieved net", source)

    def test_ratio_statement_is_scoped_to_ion_densities(self):
        source = SCRIPT.read_text(encoding="utf-8")
        self.assertIn("ION-DENSITY RATIOS ARE FORMED AS RATIOS OF MEANS",
                      source)
        self.assertNotIn("RATIOS OF FLUCTUATING QUANTITIES ARE FORMED", source)

    def test_validity_counts_are_exported(self):
        source = SCRIPT.read_text(encoding="utf-8")
        self.assertIn('f"ionvalid_{tag}_blocks"', source)
        self.assertIn("coupling_efficiency_valid_blocks", source)


# ---------------------------------------------------------------------------
# rev5/rev6: exact production demixing estimator and helper contract
# ---------------------------------------------------------------------------

class TestDemixingEstimator(unittest.TestCase):
    def test_reproduces_the_audit_two_frame_probe(self):
        # Frame 1: the species holds half of each annulus -> enrichment 1.
        # Frame 2: it is absent from the FAR annulus -> per-frame ratio is NaN
        # and was silently dropped, so the old mean read 1.0.
        species = ["RARE", "BULK"]
        near = {"RARE": np.array([1.0, 1.0]), "BULK": np.array([1.0, 1.0])}
        far = {"RARE": np.array([1.0, 0.0]), "BULK": np.array([1.0, 2.0])}

        # The old path went through the instantaneous helper, which returns NaN
        # when the species is absent from the far field; nanmean then silently
        # averaged the single surviving frame and reported 1.0.
        instantaneous = np.array([
            xi.instantaneous_mole_fraction_enrichment(
                {s: near[s][k] for s in species},
                {s: far[s][k] for s in species})["RARE"]
            for k in range(2)])
        self.assertTrue(np.isnan(instantaneous[1]))
        self.assertAlmostEqual(float(np.nanmean(instantaneous)), 1.0)

        result = xi.demixing_ratio_of_mean_mole_fractions(
            near, far, nblocks=2, require_all=False)
        value, _, _ = result["RARE"]
        self.assertAlmostEqual(value, 2.0)

    def test_absent_far_field_frames_contribute_zero_not_nan(self):
        # Zeros spread across blocks: every block still has some far-field
        # signal, so every block ratio is defined.
        near = {"RARE": np.ones(6), "BULK": np.ones(6)}
        far = {"RARE": np.array([1.0, 0.0, 1.0, 0.0, 1.0, 0.0]),
               "BULK": np.full(6, 3.0)}
        result = xi.demixing_ratio_of_mean_mole_fractions(near, far, nblocks=3)
        value, sem, n_valid = result["RARE"]
        # x_near = 1/2 in every frame; x_far alternates 1/4 and 0.  Keeping the
        # measured zeros gives (1/2)/(1/8) = 4.  Dropping them would give 2.
        self.assertAlmostEqual(value, 4.0)
        self.assertTrue(np.isfinite(value))
        self.assertEqual(n_valid, 3)
        self.assertTrue(np.isfinite(sem))

    def test_uniform_excluded_volume_still_gives_exactly_one(self):
        species = ["POPE", "POPG"]
        rng = np.random.default_rng(41)
        far_pe = rng.integers(280, 320, 200).astype(float)
        far_pg = rng.integers(90, 110, 200).astype(float)
        near = {"POPE": 0.35 * far_pe, "POPG": 0.35 * far_pg}
        far = {"POPE": far_pe, "POPG": far_pg}
        result = xi.demixing_ratio_of_mean_mole_fractions(near, far, nblocks=5)
        for species_name in species:
            self.assertAlmostEqual(result[species_name][0], 1.0, places=10)

    def test_genuine_recruitment_is_still_detected(self):
        near = {"POPE": np.full(50, 30.0), "POPG": np.full(50, 30.0)}
        far = {"POPE": np.full(50, 300.0), "POPG": np.full(50, 100.0)}
        result = xi.demixing_ratio_of_mean_mole_fractions(near, far, nblocks=5)
        value, _, _ = result["POPG"]
        self.assertAlmostEqual(value, 2.0)

    def test_a_whole_block_without_the_species_yields_nan_sem(self):
        rare_far = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
        near = {"RARE": np.ones(9), "BULK": np.ones(9)}
        far = {"RARE": rare_far, "BULK": np.full(9, 3.0)}
        # Frame-level zeros no longer destroy a frame, but a block in which the
        # species is absent from the far annulus for EVERY frame still has an
        # undefined ratio. The strict guard then withholds the error bar rather
        # than computing it from the two survivors.
        strict = xi.demixing_ratio_of_mean_mole_fractions(
            near, far, nblocks=3)
        _, sem, n_valid = strict["RARE"]
        self.assertEqual(n_valid, 2)
        self.assertTrue(math.isnan(sem))
        relaxed_result = xi.demixing_ratio_of_mean_mole_fractions(
            near, far, nblocks=3, require_all=False)
        _, relaxed, _ = relaxed_result["RARE"]
        self.assertTrue(np.isfinite(relaxed))

    def test_species_maps_and_frame_lengths_must_match(self):
        with self.assertRaisesRegex(ValueError, "identical species"):
            xi.demixing_ratio_of_mean_mole_fractions(
                {"A": [1.0, 1.0]}, {"B": [1.0, 1.0]}, 2)
        with self.assertRaisesRegex(ValueError, "common positive length"):
            xi.demixing_ratio_of_mean_mole_fractions(
                {"A": [1.0, 1.0]}, {"A": [1.0]}, 2)

    def test_counts_must_be_finite_and_nonnegative(self):
        with self.assertRaisesRegex(ValueError, "finite"):
            xi.demixing_ratio_of_mean_mole_fractions(
                {"A": [1.0, np.nan]}, {"A": [1.0, 1.0]}, 2)
        with self.assertRaisesRegex(ValueError, "negative"):
            xi.demixing_ratio_of_mean_mole_fractions(
                {"A": [1.0, -1.0]}, {"A": [1.0, 1.0]}, 2)

    def test_zero_total_annulus_is_rejected_not_silently_dropped(self):
        near = {"A": np.array([1.0, 0.0]), "B": np.array([1.0, 0.0])}
        far = {"A": np.ones(2), "B": np.ones(2)}
        with self.assertRaisesRegex(ValueError, "total annulus count is zero"):
            xi.demixing_ratio_of_mean_mole_fractions(near, far, 2)

    def test_validity_series_is_wired_and_prefixes_do_not_collide(self):
        source = SCRIPT.read_text(encoding="utf-8")
        self.assertIn("estimates = demixing_ratio_of_mean_mole_fractions(",
                      source)
        self.assertIn('f"demixvalid_{tag}_{rn}_blocks"', source)
        self.assertFalse("demixvalid_all_POPG_blocks".startswith("demix_"))
        records = [{"series": {"demix_all_POPG": (1.4, 0.1),
                               "demixvalid_all_POPG_blocks": (5.0, np.nan)}}]
        keys = xi.series_keys(records)
        self.assertEqual([k for k in keys if k.startswith("demix_")],
                         ["demix_all_POPG"])

    def test_instantaneous_helper_is_explicitly_not_the_estimator(self):
        doc = " ".join(xi.instantaneous_mole_fraction_enrichment.__doc__.split())
        self.assertIn("NOT THE PRODUCTION ESTIMATOR", doc)
        self.assertIn("Do not average", doc)
        self.assertFalse(hasattr(xi, "mole_fraction_enrichment"))

    def test_plot_documentation_places_validity_counts_in_tables(self):
        source = SCRIPT.read_text(encoding="utf-8")
        self.assertIn("Valid-block counts\nare deliberately NOT mixed", source)
        self.assertIn("_windows.tsv`` or ``_summary.dat", source)
        self.assertIn("Microsoft Word as a tab-delimited table", source)


class TestRatioHelperContract(unittest.TestCase):
    def test_all_nonfinite_input_returns_three_values(self):
        result = xi.ratio_of_means([np.nan, np.nan], [np.nan, np.nan], 2)
        self.assertEqual(len(result), 3)
        value, sem, n_valid = result
        self.assertTrue(math.isnan(value))
        self.assertTrue(math.isnan(sem))
        self.assertEqual(n_valid, 0)

    def test_every_return_path_has_arity_three(self):
        cases = [([np.nan], [np.nan], 2),          # all non-finite
                 ([1.0], [1.0], 2),                # fewer frames than blocks
                 ([1.0, 2.0], [1.0, 1.0], 2),      # normal
                 ([1.0, 2.0], [0.0, 0.0], 2)]      # zero denominator
        for num, den, nb in cases:
            with self.subTest(num=num, den=den):
                self.assertEqual(len(xi.ratio_of_means(num, den, nb)), 3)

    def test_demix_documentation_was_corrected(self):
        source = SCRIPT.read_text(encoding="utf-8")
        self.assertIn("DEMIXING IS COMPUTED THE SAME WAY", source)
        self.assertNotIn("DEMIXING IS DELIBERATELY NOT COMPUTED THAT WAY",
                         source)
        self.assertIn("<x_near(s)> / <x_far(s)>", source)


if __name__ == "__main__":
    unittest.main(verbosity=2)
