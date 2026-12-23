import math
import unittest

import numpy as np

from a1_analysis.coordination import classify_coordination
from a1_analysis.crossovers import crossover_points
from a1_analysis.electrostatics import (
    KCAL_PER_VOLT_PER_CHARGE,
    POISSON_V,
    charge_weighted_coupling,
    neutralizing_background,
    poisson_potential,
    potential_from_density,
    reference_to_outer_region,
    symmetrize,
)


class TestPoisson(unittest.TestCase):
    def test_zero_density(self):
        np.testing.assert_array_equal(poisson_potential(np.zeros(5), 0.1), np.zeros(5))

    def test_second_difference(self):
        rho = np.array([0, 1, 2, 1, 0], float)
        dz = 0.1
        psi = poisson_potential(rho, dz)
        np.testing.assert_allclose(np.diff(psi, n=2) / dz**2,
                                   -POISSON_V * rho[2:], rtol=1e-12, atol=1e-12)

    def test_symmetrize_even_and_idempotent(self):
        values = np.array([1, 2, 4, 8], float)
        even = symmetrize(values)
        np.testing.assert_allclose(even, even[::-1])
        np.testing.assert_allclose(symmetrize(even), even)

    def test_outer_reference(self):
        z = np.linspace(-0.9, 0.9, 10)
        referenced = reference_to_outer_region(np.arange(10.0), z, 1.0, 0.2)
        self.assertAlmostEqual(np.mean(referenced[np.abs(z) > 0.8]), 0.0)

    def test_charge_weighted_constant(self):
        value = charge_weighted_coupling([1, 2], [-0.5, 0.5],
                                         np.ones(5) * 3, np.linspace(-1, 1, 5))
        self.assertEqual(value, 9.0)

    def test_jellium_neutralizes(self):
        rho = np.array([0, 1, 1, 0], float)
        corrected = neutralizing_background(
            rho, 0.5, "jellium", net_charge=2.0,
            area_nm2=2.0, occupied=[False, True, True, False])
        self.assertAlmostEqual(corrected.sum() * 2.0 * 0.5, 0.0)

    def test_non_jellium_is_unchanged_copy(self):
        rho = np.array([1, 2, 3.0])
        for mode in ("counterions", "none"):
            out = neutralizing_background(rho, 1, mode, 6, 1, [1, 1, 1])
            np.testing.assert_array_equal(out, rho)
            self.assertIsNot(out, rho)

    def test_unit_constant(self):
        self.assertAlmostEqual(KCAL_PER_VOLT_PER_CHARGE, 23.06, places=2)


class TestCoordination(unittest.TestCase):
    def test_bidentate_same_phosphorus(self):
        owner = {10: 1, 11: 1}
        self.assertEqual(classify_coordination([1, 2], [10, 11], owner), "bidentate")

    def test_shared_oxygen_is_mono(self):
        owner = {10: 1}
        self.assertEqual(classify_coordination([1, 2], [10, 10], owner), "mono")

    def test_different_phosphates_are_mono(self):
        owner = {10: 1, 11: 2}
        self.assertEqual(classify_coordination([1, 2], [10, 11], owner), "mono")

    def test_unowned_is_none(self):
        self.assertEqual(classify_coordination([1], [10], {}), "none")

    def test_paired_arrays_required(self):
        with self.assertRaises(ValueError):
            classify_coordination([1], [10, 11], {10: 1, 11: 1})


class TestCrossovers(unittest.TestCase):
    def test_clean_crossing(self):
        found = crossover_points([0, 1], [1, -1], [0.1, 0.1], -1, 2)
        self.assertAlmostEqual(found[0][0], 0.5)
        self.assertGreater(found[0][1], 0)

    def test_unresolved_crossing_rejected(self):
        self.assertEqual(crossover_points(
            [0, 1], [0.1, -0.1], [1, 1], -1, 2), [])

    def test_nan_sem_rejected_when_nsigma_positive(self):
        self.assertEqual(crossover_points(
            [0, 1], [1, -1], [np.nan, 0.1], -1, 2), [])

    def test_nan_sem_allowed_when_test_disabled(self):
        self.assertEqual(len(crossover_points(
            [0, 1], [1, -1], [np.nan, np.nan], -1, 2, nsigma=0)), 1)

    def test_multiple_crossings_preserved(self):
        found = crossover_points([0, 1, 2], [1, -1, 1], [.1, .1, .1], -1, 3)
        self.assertEqual(len(found), 2)


if __name__ == "__main__":
    unittest.main()
