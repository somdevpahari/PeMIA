"""A03 acceptance cases. These use no trajectory readers."""
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[2]
PANEL = ROOT / "examples/a03/panel.json"
TOOL = ROOT / "tools/a03_contract.py"
sys.path.insert(0, str(TOOL.parent))
from a03_contract import (decode_segments, encode_segments, read_manifest,
                          validate_manifest)


class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(PANEL.read_text(encoding="utf-8"))
        self.rows = self.data["segments"]
        self.free, self.second, self.core, self.guard = self.rows

    def rejected(self):
        with self.assertRaises(ValueError):
            validate_manifest(self.data)

    def reject_changes(self, row, cases):
        for name, value in cases:
            with self.subTest(field=name, value=value):
                original = row[name]
                row[name] = value
                self.rejected()
                row[name] = original

    def test_four_series_roundtrip(self):
        restored = decode_segments(encode_segments(self.data))
        self.assertEqual(self.data, restored)
        self.assertEqual([(r["replica_id"], r["window_id"], r["segment_id"])
                          for r in restored["segments"]],
                         [("r01", None, "s01"), ("r02", None, "s01"),
                          ("r01", "w001", "s01"), ("r01", "w000", "s01")])
        self.assertTrue(all(r["continues_from"] is None for r in restored["segments"]))

    def test_crossed_replicas_and_windows(self):
        for row in (self.guard, self.core):
            self.rows.append(dict(row, replica_id="r02", trajectory="r02/"+row["trajectory"],
                                  pullx="r02/"+row["pullx"]))
        self.rows.reverse()
        restored = decode_segments(encode_segments(self.data))
        self.assertEqual(restored, self.data)
        self.assertEqual(sum(r["window_id"] is not None for r in restored["segments"]), 4)

    def test_explicit_null_and_text_preserved(self):
        self.free.update(replica_id="001", trajectory='dir with spaces/α "raw".xtc')
        self.assertEqual(decode_segments(encode_segments(self.data)), self.data)

    def test_schema_required(self):
        for version in (None, "a03.2", 1):
            self.data["schema_version"] = version
            self.rejected()

    def test_unknown_field_rejected(self):
        self.free["window"] = "w000"
        self.rejected()

    def test_empty_manifest_rejected(self):
        self.rows.clear()
        self.rejected()

    def test_null_fields_cannot_be_omitted(self):
        del self.free["target_nm"]
        self.rejected()

    def test_duplicate_json_members_rejected(self):
        raw = PANEL.read_text().replace('"segment_id":', '"segment_id":"bad","segment_id":', 1)
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"invalid.json"
            path.write_text(raw)
            with self.assertRaises(ValueError):
                read_manifest(path)

    def test_duplicate_segment_with_other_trajectory(self):
        self.rows.append(dict(self.free, trajectory="other.xtc"))
        self.rejected()

    def test_same_file_not_independent_replica(self):
        self.second["trajectory"] = "free/./r01.xtc"
        self.rejected()

    def test_same_pull_stream_not_two_windows(self):
        self.guard["pullx"] = self.core["pullx"]
        self.rejected()

    def test_invalid_or_reserved_identity(self):
        self.reject_changes(self.second, [("replica_id", x) for x in
                            (None, True, "", 1, " r2", "r\t2", r"\N", "r/2")])

    def test_empty_path_or_control(self):
        self.reject_changes(self.free, [("mapping", ""), ("trajectory", "a\nb"),
                                        ("topology", None), ("mapping", r"\N")])

    def test_reject_mixed_window_metadata(self):
        self.reject_changes(self.free, [(k, self.core[k]) for k in
                            ("window_id", "window_role", "target_nm", "restraint_center_nm",
                             "pull_sign", "pullx")])

    def test_umbrella_requires_identity_and_restraint(self):
        self.reject_changes(self.core, [(k, None) for k in
                            ("window_id", "window_role", "target_nm", "restraint_center_nm",
                             "pull_sign")])

    def test_structural_umbrella_without_dense_file(self):
        self.core["pullx"] = None
        validate_manifest(self.data)

    def test_sign_is_exact_integer(self):
        self.reject_changes(self.core, [("pull_sign", x) for x in (True, 1.0, 0, 2, "-1")])

    def test_nonfinite_or_boolean_number(self):
        self.reject_changes(self.guard, [(k, v) for k in
                            ("target_nm", "restraint_center_nm", "time_origin_ps")
                            for v in (float("nan"), float("inf"), False, "0.1")])

    def test_no_unit_or_mode_guessing(self):
        self.reject_changes(self.free, [("time_unit", "s"), ("length_unit", "pm"),
                            ("box_geometry", "triclinic"), ("sampling_mode", "control"),
                            ("composition", "unbiased")])

    def test_lipid_only_is_a_composition(self):
        self.second.update(system_id="bilayer", composition="lipid_only")
        self.assertEqual(decode_segments(encode_segments(self.data)), self.data)

    def test_composition_cannot_drift(self):
        self.second.update(composition="lipid_only")
        self.rejected()

    def test_unordered_explicit_continuation(self):
        later = dict(self.free, segment_id="part2", trajectory="next.xtc", continues_from="s01")
        self.rows.insert(0, later)
        self.assertEqual(decode_segments(encode_segments(self.data)), self.data)

    def test_cross_replica_or_window_parent_rejected(self):
        self.core["segment_id"] = "core_only"
        for row in (self.guard, self.free, self.second):
            self.reject_changes(row, [("continues_from", "core_only")])

    def test_self_link_rejected(self):
        self.guard["continues_from"] = "s01"
        self.rejected()

    def test_cycle_rejected(self):
        self.free["continues_from"] = "s02"
        self.rows.append(dict(self.free, segment_id="s02", trajectory="new.xtc",
                              continues_from="s01"))
        self.rejected()

    def test_fork_rejected(self):
        for part in ("s02", "s03"):
            self.rows.append(dict(self.free, segment_id=part, trajectory=part+".xtc",
                                  continues_from="s01"))
        self.rejected()

    def test_continuation_metadata_must_match(self):
        child = dict(self.core, segment_id="s02", trajectory="more.xtc", pullx="more.xvg",
                     continues_from="s01")
        self.rows.append(child)
        self.reject_changes(child, [("target_nm", 0.5), ("window_role", "guard"),
                                    ("pull_sign", 1), ("mapping", "other.json"),
                                    ("restraint_center_nm", 1.1)])

    def test_tsv_wrong_version_width_header_and_numeric_types(self):
        tsv = encode_segments(self.data)
        for bad in (tsv.replace("a03.1", "a03.2", 1), tsv.replace("replica_id", "window_id"),
                    tsv.replace("s01\t", "s01\tbad\t", 1), tsv.replace("0.012", "nan"),
                    tsv.replace("0.012", "1e999"), tsv.replace(r"\N", "", 1)):
            with self.subTest(first_line=bad[:50]), self.assertRaises(ValueError):
                decode_segments(bad)

    def test_matrix_matches_installed_registry_and_options(self):
        sys.path.insert(0, str(ROOT / "src"))
        from pemia.cli import build_parser
        from pemia.registry import DEFINITIONS
        with (ROOT/"docs/a03-compatibility.tsv").open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([r["analysis"] for r in rows], list(DEFINITIONS))
        run = next(a.choices["run"] for a in build_parser()._actions
                   if isinstance(a.choices, dict) and "run" in a.choices)
        for row in rows:
            self.assertTrue(all(row.values()))
            self.assertTrue(set(row["legacy_options"].split()) <= run._option_string_actions.keys())
            self.assertTrue(set(row["contract_fields"].split()) <= self.free.keys())

    def test_cli_roundtrip_and_no_overwrite(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)/"result"
            cmd = [sys.executable, str(TOOL), str(PANEL), "--records", str(PANEL.parent/"outputs"),
                   "--export", str(out)]
            result = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(json.loads((out/"manifest.json").read_text()), self.data)
            self.assertEqual(read_manifest(out/"segments.tsv"), self.data)
            self.assertEqual(json.loads(result.stdout)["series"], 4)
            self.assertNotEqual(subprocess.run(cmd, cwd=tmp, capture_output=True).returncode, 0)

    def test_invalid_input_does_not_create_export(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"invalid.json"
            path.write_text('{"schema_version":"a03.1","segments":[]}')
            out = Path(tmp)/"result"
            result = subprocess.run([sys.executable, str(TOOL), str(path), "--export", str(out)],
                                    capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertNotIn("Traceback", result.stderr)
            self.assertFalse(out.exists())

    def test_at_most_one_nominal_core_per_replica(self):
        self.reject_changes(self.guard, [("window_role", "core")])
        self.core["window_role"] = "other"
        validate_manifest(self.data)

    def test_structural_only_umbrella_and_source_precision(self):
        self.core.update(pullx=None, time_unit="fs", target_nm=0.012345678901234567)
        self.assertEqual(decode_segments(encode_segments(self.data)), self.data)
