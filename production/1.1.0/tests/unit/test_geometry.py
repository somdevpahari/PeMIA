import math
import unittest

import numpy as np

from a1_analysis.errors import GeometryError
from a1_analysis.geometry import (
    cylindrical_bin_volume,
    dihedral,
    guarded_reaction_coordinate,
    local_midplane,
    minimum_image,
    partition_core_counts,
    symmetric_edges,
    validate_lateral_radii,
    validate_orthorhombic_box,
)


class TestGrid(unittest.TestCase):
    def test_symmetric_exact_grid(self):
        edges, width = symmetric_edges(3.0, 0.1)
        self.assertEqual(edges[0], -3.0)
        self.assertEqual(edges[-1], 3.0)
        np.testing.assert_allclose(edges, -edges[::-1])
        self.assertAlmostEqual(width, 0.1)

    def test_electrostatic_grid_forces_even_bins(self):
        edges, _ = symmetric_edges(1.0, 0.31, force_even_bins=True)
        self.assertEqual((edges.size - 1) % 2, 0)
        self.assertIn(0.0, edges)

    def test_nondivisible_grid_uses_actual_width(self):
        edges, width = symmetric_edges(1.0, 0.3)
        self.assertAlmostEqual(width, np.diff(edges)[0])
        self.assertNotAlmostEqual(width, 0.3)

    def test_cylinder_volume(self):
        edges, width = symmetric_edges(1.0, 0.2)
        self.assertAlmostEqual(cylindrical_bin_volume(1.5, edges),
                               np.pi * 1.5**2 * width)

    def test_invalid_grid(self):
        for args in ((0, 0.1), (1, 0), (np.nan, 1)):
            with self.assertRaises(ValueError):
                symmetric_edges(*args)


class TestPeriodicGeometry(unittest.TestCase):
    def test_minimum_image(self):
        np.testing.assert_allclose(minimum_image([6, -6, 1], 10), [-4, 4, 1])

    def test_box_validation(self):
        validate_orthorhombic_box([10, 11, 12, 90, 90, 90])
        with self.assertRaises(GeometryError):
            validate_orthorhombic_box([10, 11, 12, 90, 80, 90])

    def test_reaction_coordinate_guard(self):
        self.assertEqual(guarded_reaction_coordinate(20, 100, 0.5), 2.0)
        with self.assertRaisesRegex(
                GeometryError, "membrane centered/whole.*periodic image"):
            guarded_reaction_coordinate(46, 100, 0.5)
        with self.assertRaises(GeometryError):
            guarded_reaction_coordinate(1, 5, 0.5)

    def test_lateral_radius_limit_is_half_shortest_box_length(self):
        limit = validate_lateral_radii(
            100.0, 80.0, {"--far-radius": 3.999}, "probe", 12)
        self.assertEqual(limit, 4.0)
        with self.assertRaisesRegex(
                GeometryError,
                r"\[probe\] frame 12: --far-radius=4 nm.*limit 4 nm"):
            validate_lateral_radii(
                100.0, 80.0, {"--far-radius": 4.0}, "probe", 12)

    def test_lateral_radius_validation_reports_all_invalid_radii(self):
        with self.assertRaises(GeometryError) as caught:
            validate_lateral_radii(
                50.0, 60.0,
                {"--radius": 2.5, "--far-radius": 3.0}, "small")
        self.assertIn("--radius=2.5 nm", str(caught.exception))
        self.assertIn("--far-radius=3 nm", str(caught.exception))
        self.assertIn("pi*r^2", str(caught.exception))

    def test_minimum_image_is_translation_invariant_at_box_corner(self):
        central_reference = np.array([50.0, 50.0])
        central_targets = np.array([[55.0, 50.0], [90.0, 50.0]])
        shift = np.array([-49.0, -49.0])
        corner_reference = np.mod(central_reference + shift, 100.0)
        corner_targets = np.mod(central_targets + shift, 100.0)
        central = minimum_image(central_targets - central_reference, 100.0)
        corner = minimum_image(corner_targets - corner_reference, 100.0)
        np.testing.assert_allclose(corner, central)

    def test_core_partition(self):
        fixed, prox, dist = partition_core_counts(
            np.array([-2, -0.5, 0, 0.5, 2]), np.ones(5, bool), 1.0, 1)
        self.assertEqual((fixed, prox, dist), (3, 1, 2))


class TestLocalMidplane(unittest.TestCase):
    def test_flat_bilayer(self):
        z = np.array([-20, -19, -18, 18, 19, 20], float)
        mid, thickness, gap, ok = local_midplane(z, np.ones(6, bool), 3)
        self.assertTrue(ok)
        self.assertAlmostEqual(mid, 0.0)
        self.assertAlmostEqual(thickness, 38.0)
        self.assertAlmostEqual(gap, 36.0)

    def test_translated_bilayer(self):
        z = np.array([-10, -9, -8, 28, 29, 30], float)
        mid, thickness, _, ok = local_midplane(z, np.ones(6, bool), 3)
        self.assertTrue(ok)
        self.assertAlmostEqual(mid, 10.0)
        self.assertAlmostEqual(thickness, 38.0)

    def test_too_few_is_undefined(self):
        result = local_midplane([-1, 1], [True, True], 2)
        self.assertFalse(result[-1])
        self.assertTrue(math.isnan(result[0]))

    def test_mask_length_mismatch(self):
        with self.assertRaises(ValueError):
            local_midplane([1, 2], [True], 1)


class TestDihedral(unittest.TestCase):
    def test_planar_dihedral_is_finite(self):
        value = dihedral([1, 0, 0], [0, 0, 0], [0, 1, 0], [1, 1, 0])
        self.assertTrue(np.isfinite(value))

    def test_degenerate_axis_is_nan(self):
        self.assertTrue(math.isnan(dihedral([0, 0, 0], [0, 0, 0],
                                           [0, 0, 0], [1, 0, 0])))


if __name__ == "__main__":
    unittest.main()
