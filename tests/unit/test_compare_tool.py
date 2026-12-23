import importlib.util
from pathlib import Path
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "compare_legacy_tables", ROOT / "tools" / "compare_legacy_tables.py")
COMPARE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(COMPARE)


class TestLegacyComparator(unittest.TestCase):
    def test_desolvation_mapping_and_failure_detection(self):
        with tempfile.TemporaryDirectory() as directory:
            old = Path(directory) / "old.tsv"
            new = Path(directory) / "new.tsv"
            old.write_text(
                "window\txi_mean_nm\tnframes\thb_mean\n"
                "w0\t1.0\t100\t4.0\n")
            new.write_text(
                "label\txi_measured_nm\tnframes\thb_water_total_mean\n"
                "w0\t1.0\t100\t4.0\n")
            compared, failures = COMPARE.compare(
                old, new, "desolvation", 1e-6, 1e-6)
            self.assertEqual(compared, 3)
            self.assertEqual(failures, [])
            new.write_text(
                "label\txi_measured_nm\tnframes\thb_water_total_mean\n"
                "w0\t1.0\t100\t5.0\n")
            _, failures = COMPARE.compare(
                old, new, "desolvation", 1e-6, 1e-6)
            self.assertEqual(len(failures), 1)


if __name__ == "__main__":
    unittest.main()

