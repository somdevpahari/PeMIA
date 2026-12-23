import math
import unittest

import numpy as np

from a1_analysis.statistics import (
    contiguous_blocks,
    count_valid_blocks,
    demixing_ratio_of_mean_mole_fractions,
    finite_mean,
    finite_minmax,
    instantaneous_mole_fraction_enrichment,
    ratio_of_means,
    sem_from_block_values,
    series_block_means,
    series_block_sem,
    summarize_series,
)


class TestBlocking(unittest.TestCase):
    def test_contiguous_blocks_keep_remainder(self):
        blocks = contiguous_blocks(11, 5)
        np.testing.assert_array_equal(np.concatenate(blocks), np.arange(11))
        self.assertEqual([len(block) for block in blocks], [3, 2, 2, 2, 2])

    def test_invalid_block_count(self):
        with self.assertRaises(ValueError):
            contiguous_blocks(5, 1)
        with self.assertRaises(ValueError):
            contiguous_blocks(4, 5)

    def test_nan_does_not_move_boundaries(self):
        values = np.array([1.0, np.nan, 3.0, 10.0, 12.0, 14.0])
        np.testing.assert_allclose(series_block_means(values, 3), [1.0, 6.5, 13.0])

    def test_all_nan_block_withholds_strict_sem(self):
        values = np.array([1.0, 1.0, np.nan, np.nan, 3.0, 3.0])
        self.assertTrue(math.isnan(series_block_sem(values, 3, require_all=True)))
        self.assertTrue(np.isfinite(series_block_sem(values, 3, require_all=False)))

    def test_block_value_floor(self):
        values = [1.0, 1.5, np.nan]
        self.assertTrue(math.isnan(sem_from_block_values(values, min_valid=3)))
        self.assertTrue(np.isfinite(sem_from_block_values(values)))
        self.assertEqual(count_valid_blocks(values), 2)

    def test_summary_uses_finite_mean(self):
        mean, sem = summarize_series([1, np.nan, 3, 5], 2)
        self.assertEqual(mean, 3.0)
        self.assertTrue(np.isfinite(sem))

    def test_finite_helpers(self):
        self.assertTrue(math.isnan(finite_mean([np.nan])))
        self.assertEqual(finite_minmax([3, np.nan, -2]), (-2.0, 3.0))
        self.assertTrue(all(math.isnan(x) for x in finite_minmax([np.nan])))


class TestRatios(unittest.TestCase):
    def test_ratio_of_means_avoids_jensen_bias(self):
        numerator = [1.0, 9.0]
        denominator = [1.0, 3.0]
        value, _, _ = ratio_of_means(numerator, denominator, 2)
        self.assertAlmostEqual(value, 2.5)
        self.assertNotAlmostEqual(value, np.mean(np.asarray(numerator) / denominator))

    def test_zero_denominator_frame_is_retained(self):
        value, _, _ = ratio_of_means([0.0, 2.0], [0.0, 1.0], 2)
        self.assertEqual(value, 2.0)

    def test_whole_zero_block_is_invalid(self):
        value, sem, valid = ratio_of_means(
            [1, 1, 2, 2, 3, 3], [1, 1, 0, 0, 1, 1], 3)
        self.assertTrue(np.isfinite(value))
        self.assertTrue(math.isnan(sem))
        self.assertEqual(valid, 2)

    def test_all_nonfinite_contract_has_three_values(self):
        result = ratio_of_means([np.nan], [np.nan], 2)
        self.assertEqual(len(result), 3)
        self.assertEqual(result[2], 0)

    def test_length_mismatch(self):
        with self.assertRaises(ValueError):
            ratio_of_means([1], [1, 2], 2)


class TestDemixing(unittest.TestCase):
    def test_two_frame_audit_probe(self):
        near = {"A": np.array([1.0, 1.0]), "B": np.array([1.0, 1.0])}
        far = {"A": np.array([1.0, 0.0]), "B": np.array([1.0, 2.0])}
        estimate = demixing_ratio_of_mean_mole_fractions(
            near, far, 2, require_all=False)["A"][0]
        self.assertAlmostEqual(estimate, 2.0)
        instantaneous = [
            instantaneous_mole_fraction_enrichment(
                {name: values[index] for name, values in near.items()},
                {name: values[index] for name, values in far.items()})["A"]
            for index in range(2)]
        self.assertAlmostEqual(np.nanmean(instantaneous), 1.0)

    def test_uniform_composition_is_one(self):
        near = {"A": np.array([2, 4, 6, 8]), "B": np.array([8, 16, 24, 32])}
        far = {"A": np.array([1, 2, 3, 4]), "B": np.array([4, 8, 12, 16])}
        for value, _, _ in demixing_ratio_of_mean_mole_fractions(
                near, far, 2).values():
            self.assertAlmostEqual(value, 1.0)

    def test_species_absence_is_zero_not_dropped(self):
        near = {"A": np.array([2, 2, 2, 2]), "B": np.array([2, 2, 2, 2])}
        far = {"A": np.array([0, 2, 0, 2]), "B": np.array([4, 2, 4, 2])}
        value = demixing_ratio_of_mean_mole_fractions(
            near, far, 2, require_all=False)["A"][0]
        self.assertAlmostEqual(value, 2.0)

    def test_zero_total_annulus_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "total lipid count"):
            demixing_ratio_of_mean_mole_fractions(
                {"A": np.array([1, 0])}, {"A": np.array([1, 1])}, 2)

    def test_negative_and_nonfinite_counts_are_rejected(self):
        for bad in (-1.0, np.nan):
            with self.assertRaises(ValueError):
                demixing_ratio_of_mean_mole_fractions(
                    {"A": np.array([1, bad])}, {"A": np.array([1, 1])}, 2)


if __name__ == "__main__":
    unittest.main()
