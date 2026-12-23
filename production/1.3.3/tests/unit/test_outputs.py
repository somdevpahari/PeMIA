import csv
import json
import math
from pathlib import Path
import tempfile
import unittest

import numpy as np

from a1_analysis.electrostatics import KCAL_PER_VOLT_PER_CHARGE
from a1_analysis.models import AnalysisConfig, WindowResult
from a1_analysis.outputs import (
    bulk_reference,
    electrostatic_columns,
    numeric_text,
    write_outputs,
    write_word_table,
    write_window_table,
    write_xvg,
)


def result(label, xi, u, point, hdiff=1.0):
    return WindowResult(
        label=label, topology=f"{label}.tpr", trajectory=f"{label}.xtc",
        xi=xi, xi_sem=0.01, nframes=100, elapsed_seconds=10.0,
        series={
            "uelec_1d_zref_eV": (u, 0.1),
            "uelec_point_zref_eV": (point, 0.2),
            "hb_water_minus_phosphate": (hdiff, 0.1),
            "hb_water_total": (5 + xi, 0.2),
            "ion_interfacial_Na_near_over_far": (1.2, 0.1),
        },
        profiles={
            "electrostatics_z_nm": np.array([-0.5, 0.5]),
            "rho_env_e_nm3": np.array([1.0, -1.0]),
        },
        blocks={
            "uelec_1d_eV": np.array([u - .1, u + .1]),
            "uelec_point_eV": np.array([point - .1, point + .1]),
        },
        diagnostics={"ionvalid_Na_blocks": 5})


class TestBulkReference(unittest.TestCase):
    def test_robust_sem_increases_for_heterogeneous_bulk(self):
        mean, legacy, robust, mask = bulk_reference(
            [0, 2, 10], [.1, .1, .1], [0, 4.8, 5.0], 4.7)
        self.assertEqual(mean, 6.0)
        self.assertEqual(mask.sum(), 2)
        self.assertGreater(robust, legacy)

    def test_no_bulk_rejected(self):
        with self.assertRaises(ValueError):
            bulk_reference([1], [.1], [0], 4.7)

    def test_electrostatic_columns_keep_both_uncertainties(self):
        records = [result("center", 0, 1, 2), result("b1", 4.8, 3, 4),
                   result("b2", 5.0, 5, 6)]
        columns, metadata = electrostatic_columns(records, 4.7)
        self.assertIn("U_elec_1D_bulkrel_legacy_kcal_sem", columns)
        self.assertIn("U_elec_1D_bulkrel_robust_kcal_sem", columns)
        self.assertEqual(metadata["bulk_window_count"], 2)
        self.assertAlmostEqual(columns["U_elec_1D_zref_kcal_mean"][0],
                               KCAL_PER_VOLT_PER_CHARGE)


class TestWriters(unittest.TestCase):
    def test_machine_numeric_text_round_trips_float64(self):
        value = np.nextafter(np.float64(1.0), np.float64(2.0))
        self.assertEqual(float(numeric_text(value)), value)

    def test_xvg_has_separate_xydy_sets(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "a.xvg"
            write_xvg(path, "title", "axis", [0, 1],
                      [("a", np.array([1, 2]), np.array([.1, .2])),
                       ("b", np.array([3, 4]), np.array([.3, .4]))])
            text = path.read_text()
        self.assertEqual(text.count("\n&\n"), 2)
        self.assertIn('@ s1 legend "b"', text)

    def test_window_table_is_machine_readable(self):
        records = [result("center", 0, 1, 2), result("bulk", 5, 2, 3)]
        derived, _ = electrostatic_columns(records, 4.7)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "windows.tsv"
            write_window_table(path, records, derived)
            with path.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(rows), 2)
        self.assertIn("xi_measured_nm", rows[0])
        self.assertIn("U_elec_1D_zref_kcal_mean", rows[0])

    def test_word_table_uses_requested_decimals_and_visible_nan_sem(self):
        record = result("center", 0, 1, 2)
        record.series["sparse"] = (3.25, np.nan)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "word.tsv"
            write_word_table(path, [record], {}, 2)
            text = path.read_text()
        self.assertIn("3.25 +/- NA", text)
        self.assertIn("center\t0.00", text)

    def test_complete_output_set_and_strict_json(self):
        records = [result("center", 0, 1, 2, 1),
                   result("mid", 1, 2, 3, -1),
                   result("bulk", 5, 3, 4, -2)]
        config = AnalysisConfig(peptide="segid PROA", out="unused",
                                nblocks=2, crossover_lo=-1,
                                crossover_hi=2, crossover_nsigma=0)
        with tempfile.TemporaryDirectory() as directory:
            prefix = str(Path(directory) / "a1")
            paths = write_outputs(prefix, records, config,
                                  ("hbonds", "electrostatics", "ions"),
                                  ["run"], [], 1)
            metadata = json.loads(Path(paths["metadata"]).read_text())
            summary = Path(paths["summary"]).read_text()
        self.assertEqual(metadata["coordinate_convention"]["pmf_import_rule"],
                         "xi_measured = -xi_PMF")
        self.assertEqual(metadata["outputs"]["metadata"], paths["metadata"])
        self.assertIn("coupling_denominator_resolved_1sem", summary)
        self.assertIn("windows", paths)

    def test_all_failed_workflow_still_publishes_failure_provenance(self):
        config = AnalysisConfig(peptide="segid PROA", out="unused", nblocks=2)
        with tempfile.TemporaryDirectory() as directory:
            prefix = str(Path(directory) / "failed")
            paths = write_outputs(
                prefix, [], config, ("conformation",), ["run"],
                [{"label": "w0", "error": "synthetic"}], 0)
            metadata = json.loads(Path(paths["metadata"]).read_text())
            failures = Path(paths["failures"]).read_text()
        self.assertEqual(metadata["windows"], [])
        self.assertIn("synthetic", failures)


if __name__ == "__main__":
    unittest.main()
