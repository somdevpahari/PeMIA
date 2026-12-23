import tempfile
import unittest
from pathlib import Path

import numpy as np

from a1_analysis.errors import SeriesFormatError
from a1_analysis.timeseries.xvg import inspect_xvg, read_xvg
from a1_analysis.timeseries.readers import read_series


def write_xvg(path: Path, rows, extra=""):
    text = '@ title "pull"\n# time coordinate\n\n' + extra
    text += "".join(f"{time} {value}\n" for time, value in rows)
    path.write_text(text)


class TestStrictXvg(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.path = Path(self.directory.name) / "pullx.xvg"

    def tearDown(self):
        self.directory.cleanup()

    def test_scientific_notation_metadata_and_inclusive_slice(self):
        write_xvg(self.path, [("0e0", "1e-1"), ("2e-3", "2e-1"),
                              ("4e-3", "3e-1"), ("6e-3", "4e-1")])
        metadata = inspect_xvg(self.path, 2)
        self.assertEqual(metadata["estimated_rows"], 4)
        self.assertEqual(metadata["inferred_dt_fs"], 2.0)
        sampled = read_xvg(self.path, begin_ps=.002, end_ps=.004,
                           max_coordinate_jump_nm=None, memory_limit_mib=64)
        np.testing.assert_array_equal(sampled.times_ps, [.002, .004])
        np.testing.assert_array_equal(sampled.values_nm, [.2, .3])
        self.assertEqual(sampled.dt_fs, 2.0)

    def test_time_column_cannot_be_mistaken_for_coordinate(self):
        write_xvg(self.path, [(0, 1), (.002, 2)])
        with self.assertRaisesRegex(SeriesFormatError, "column 1 is time"):
            inspect_xvg(self.path, 1)

    def test_timestep_override_is_an_assertion(self):
        write_xvg(self.path, [(0, 1), (.002, 2), (.004, 3)])
        with self.assertRaisesRegex(SeriesFormatError, "disagrees"):
            read_xvg(self.path, dt_fs=4, max_coordinate_jump_nm=None,
                     memory_limit_mib=64)

    def test_nonuniform_and_duplicate_timestamps_are_rejected(self):
        write_xvg(self.path, [(0, 1), (.002, 2), (.005, 3), (.006, 4)])
        with self.assertRaisesRegex(SeriesFormatError, "nonuniform"):
            read_xvg(self.path, max_coordinate_jump_nm=None,
                     memory_limit_mib=64)
        write_xvg(self.path, [(0, 1), (.002, 2), (.002, 3), (.004, 4)])
        with self.assertRaises(SeriesFormatError):
            read_xvg(self.path, max_coordinate_jump_nm=None,
                     memory_limit_mib=64)

    def test_strict_malformed_row_and_audited_nonstrict_skip(self):
        write_xvg(self.path, [(0, 1), (.002, 2)], extra="not-a-data-row\n")
        with self.assertRaises(SeriesFormatError):
            read_xvg(self.path, memory_limit_mib=64)
        sampled = read_xvg(self.path, strict=False,
                           max_coordinate_jump_nm=None, memory_limit_mib=64)
        self.assertEqual(sampled.metadata["skipped_data_rows"], 1)
        self.assertEqual(sampled.values_nm.size, 2)

    def test_coordinate_jump_guard_is_actionable(self):
        write_xvg(self.path, [(0, 0), (.002, .01), (.004, 3.0)])
        with self.assertRaisesRegex(SeriesFormatError, "unwrap/reconstruct"):
            read_xvg(self.path, max_coordinate_jump_nm=.5,
                     memory_limit_mib=64)
        sampled = read_xvg(self.path, max_coordinate_jump_nm=None,
                           memory_limit_mib=64)
        self.assertAlmostEqual(sampled.metadata["maximum_coordinate_jump_nm"], 2.99)

    def test_empty_range_and_memory_budget_fail_before_analysis(self):
        write_xvg(self.path, [(0, 1), (.002, 2), (.004, 3)])
        with self.assertRaisesRegex(SeriesFormatError, "empty time selection"):
            read_xvg(self.path, begin_ps=.001, end_ps=.0015,
                     max_coordinate_jump_nm=None, memory_limit_mib=64)
        with self.assertRaisesRegex(SeriesFormatError, "memory-limit"):
            read_xvg(self.path, max_coordinate_jump_nm=None,
                     memory_limit_mib=0)

    def test_requested_end_beyond_file_is_not_silently_truncated(self):
        write_xvg(self.path, [(0, 1), (.002, 2), (.004, 3)])
        with self.assertRaisesRegex(SeriesFormatError, "input may be incomplete"):
            read_xvg(self.path, end_ps=.006, max_coordinate_jump_nm=None,
                     memory_limit_mib=64)


class TestRetainedTextFormats(unittest.TestCase):
    def test_general_accepts_scientific_notation_and_explicit_units(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "series.dat"
            path.write_text("# A\n0 1e0\n1 2e0\n2 3e0\n3 4e0\n")
            result = read_series(
                path, series_format="general", column=2, dt_fs=2,
                coordinate_scale_to_nm=.1, begin_ps=.002, end_ps=.004,
                max_coordinate_jump_nm=None, memory_limit_mib=64)
        np.testing.assert_allclose(result.values_nm, [.2, .3])
        np.testing.assert_array_equal(result.times_ps, [.002, .004])

    def test_charmm_and_namd_legacy_layouts_are_retained(self):
        with tempfile.TemporaryDirectory() as directory:
            charmm = Path(directory) / "charmm.dat"
            charmm.write_text("# values\n1.0\n2.0\n3.0\n")
            c = read_series(
                charmm, series_format="charmm", column=1, dt_fs=1,
                coordinate_scale_to_nm=.1, max_coordinate_jump_nm=None,
                memory_limit_mib=64)
            namd = Path(directory) / "namd.dat"
            namd.write_text("# colvars\n" + "".join(
                " " * 15 + f"{value:21.10f}" + "\n" for value in (1, 2, 3)))
            n = read_series(
                namd, series_format="namd", column=1, dt_fs=1,
                coordinate_scale_to_nm=.1, max_coordinate_jump_nm=None,
                memory_limit_mib=64)
        np.testing.assert_allclose(c.values_nm, [.1, .2, .3])
        np.testing.assert_allclose(n.values_nm, [.1, .2, .3])


if __name__ == "__main__":
    unittest.main()
