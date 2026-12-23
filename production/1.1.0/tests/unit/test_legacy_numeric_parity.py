"""Direct numerical parity checks against the frozen validated rev2/rev6 files."""

import importlib.util
from pathlib import Path
import unittest

import numpy as np

from a1_analysis.coordination import classify_coordination
from a1_analysis.crossovers import crossover_points
from a1_analysis.electrostatics import (
    charge_weighted_coupling,
    neutralizing_background,
    poisson_potential,
    reference_to_outer_region,
    symmetrize,
)
from a1_analysis.geometry import (
    guarded_reaction_coordinate,
    local_midplane,
    minimum_image,
    partition_core_counts,
    symmetric_edges,
)
from a1_analysis.statistics import (
    demixing_ratio_of_mean_mole_fractions,
    instantaneous_mole_fraction_enrichment,
    ratio_of_means,
    sem_from_block_values,
    series_block_sem,
)


ROOT = Path(__file__).resolve().parents[2]


def load(name, filename):
    spec = importlib.util.spec_from_file_location(name, ROOT / "legacy" / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


DES = load("legacy_des", "a1_desolvation_rev2.py")
XI = load("legacy_xi", "a1_xi_resolved_rev6.py")


class TestDesolvationParity(unittest.TestCase):
    def test_block_sem_random_nan_series(self):
        rng = np.random.default_rng(22)
        values = rng.normal(size=101)
        values[[3, 25, 80]] = np.nan
        self.assertAlmostEqual(series_block_sem(values, 5), DES.block_sem(values, 5))

    def test_grid(self):
        for zmax, width in ((3, .1), (1, .31), (2.5, .07)):
            actual, dz = symmetric_edges(zmax, width)
            expected, expected_dz = DES.symmetric_bin_edges(zmax, width)
            np.testing.assert_array_equal(actual, expected)
            self.assertEqual(dz, expected_dz)

    def test_local_midplane_random_frames(self):
        rng = np.random.default_rng(7)
        for _ in range(30):
            lower = rng.normal(-18, 2, 8)
            upper = rng.normal(18, 2, 8)
            values = np.concatenate([lower, upper])
            mask = rng.random(values.size) > .1
            actual = local_midplane(values, mask, 3)
            expected = DES.local_midplane(values, mask, 3)
            np.testing.assert_allclose(actual[:3], expected[:3], equal_nan=True)
            self.assertEqual(actual[3], expected[3])

    def test_partition(self):
        rng = np.random.default_rng(4)
        values = rng.normal(size=100)
        mask = rng.random(100) > .3
        self.assertEqual(partition_core_counts(values, mask, 1.0, -1),
                         DES.partition_core_counts(values, mask, 1.0, -1))


class TestXiParity(unittest.TestCase):
    def test_even_grid(self):
        for zmax, width in ((10, .1), (1, .31), (2.5, .07)):
            actual = symmetric_edges(zmax, width, force_even_bins=True)
            expected = XI.symmetric_edges(zmax, width)
            np.testing.assert_array_equal(actual[0], expected[0])
            self.assertEqual(actual[1], expected[1])

    def test_poisson_reference_and_symmetry(self):
        rng = np.random.default_rng(8)
        rho = rng.normal(size=100)
        z = np.linspace(-4.95, 4.95, 100)
        np.testing.assert_array_equal(poisson_potential(rho, .1),
                                      XI.poisson_potential(rho, .1))
        psi = poisson_potential(rho, .1)
        np.testing.assert_array_equal(symmetrize(psi), XI.symmetrize(psi))
        np.testing.assert_array_equal(
            reference_to_outer_region(psi, z, 5, .5),
            XI.reference_to_bulk(psi, z, 5, .5))

    def test_coupling(self):
        charges = np.array([1, -1, 2.0])
        z = np.array([-.2, .3, .8])
        grid = np.linspace(-1, 1, 11)
        psi = grid**2
        self.assertEqual(charge_weighted_coupling(charges, z, psi, grid),
                         XI.charge_weighted_coupling(charges, z, psi, grid))

    def test_neutralization(self):
        rho = np.array([0, 1, 2, 0.0])
        occupied = np.array([False, True, True, False])
        for mode in ("counterions", "jellium", "none"):
            np.testing.assert_array_equal(
                neutralizing_background(rho, .1, mode, 3, 10, occupied),
                XI.neutralizing_background(rho, .1, mode, 3, 10, occupied))

    def test_ratio_random_and_sparse(self):
        rng = np.random.default_rng(9)
        numerator = rng.poisson(2, 100).astype(float)
        denominator = rng.poisson(1, 100).astype(float)
        denominator[20:40] = 0
        actual = ratio_of_means(numerator, denominator, 5)
        expected = XI.ratio_of_means(numerator, denominator, 5)
        np.testing.assert_allclose(actual, expected, equal_nan=True)

    def test_demixing(self):
        near = {"A": np.array([1, 1, 2, 2, 3, 3.]),
                "B": np.array([2, 2, 2, 2, 2, 2.])}
        far = {"A": np.array([1, 1, 0, 0, 2, 2.]),
               "B": np.array([3, 3, 4, 4, 2, 2.])}
        actual = demixing_ratio_of_mean_mole_fractions(near, far, 3)
        expected = XI.demixing_ratio_of_mean_mole_fractions(near, far, 3)
        for name in near:
            np.testing.assert_allclose(actual[name], expected[name], equal_nan=True)

    def test_instantaneous_demixing(self):
        near, far = {"A": 1, "B": 3}, {"A": 2, "B": 6}
        self.assertEqual(instantaneous_mole_fraction_enrichment(near, far),
                         XI.instantaneous_mole_fraction_enrichment(near, far))

    def test_coordination(self):
        owner = {10: 1, 11: 1, 12: 2}
        for nitrogen, oxygen in (([], []), ([1], [10]), ([1, 2], [10, 11])):
            self.assertEqual(classify_coordination(nitrogen, oxygen, owner),
                             XI.classify_coordination(nitrogen, oxygen, owner))

    def test_crossovers(self):
        xs = np.array([0, .5, 1, 1.5])
        delta = np.array([2, -1, 2, -3.])
        sem = np.full(4, .1)
        np.testing.assert_allclose(
            crossover_points(xs, delta, sem, 0, 2),
            XI.crossover_points(xs, delta, sem, 0, 2))

    def test_block_sem_values(self):
        values = np.array([1, 2, np.nan, 4, 5.])
        actual = sem_from_block_values(values, min_valid=5)
        expected = XI.block_sem(values, min_valid=5)
        self.assertTrue(np.isnan(actual) and np.isnan(expected))


if __name__ == "__main__":
    unittest.main()
