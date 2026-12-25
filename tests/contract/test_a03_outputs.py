"""A03 output checks using the hand-written four-series panel."""

from pathlib import Path
import sys
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[2]
PANEL = ROOT / "examples" / "a03"
sys.path.insert(0, str(ROOT / "tools"))
from a03_contract import read_manifest, read_outputs, validate_outputs


class OutputContractTests(unittest.TestCase):
    def setUp(self):
        self.manifest = read_manifest(PANEL / "panel.json")
        self.tables = read_outputs(PANEL / "outputs")

    def row(self, table, replica="r01", window=None, frame=0):
        result, = (
            r for r in self.tables[table]
            if (r["replica_id"], r["window_id"]) == (replica, window)
            and r.get("frame_index", 0) == frame
        )
        return result

    def reject(self, row, **changes):
        with patch.dict(row, changes), self.assertRaises(ValueError):
            validate_outputs(self.manifest, self.tables)

    def test_four_series_share_local_ids_without_pooling(self):
        self.assertIsNone(validate_outputs(self.manifest, self.tables))
        self.assertEqual(len(self.tables["frames"]), 8)
        values = {(r["replica_id"], r["window_id"], r["estimate_id"]): r["value"]
                  for r in self.tables["estimates"]}
        self.assertEqual(values, {
            ("r01", None, "m1"): -0.15, ("r02", None, "m1"): 0.0,
            ("r01", "w001", "m1"): -0.20, ("r01", "w000", "m1"): -0.22,
        })

    def test_table_order_does_not_control_joins_or_event_direction(self):
        self.manifest["segments"].reverse()
        for i, rows in enumerate(self.tables.values(), 1):
            rows[:] = rows[i:] + rows[:i]
            rows.reverse()
        self.assertIsNone(validate_outputs(self.manifest, self.tables))

    def test_duplicate_keys_in_every_table(self):
        for name, rows in self.tables.items():
            with self.subTest(table=name), self.assertRaises(ValueError):
                validate_outputs(self.manifest, {**self.tables, name: rows + [rows[0].copy()]})

    def test_schema_version_is_checked_on_every_table(self):
        for name, rows in self.tables.items():
            with self.subTest(table=name):
                self.reject(rows[-1], schema_version="a03.999")

    def test_frame_must_belong_to_its_declared_segment(self):
        for field, value in (("system_id", "other"), ("replica_id", "r02"),
                             ("window_id", "w002"), ("segment_id", "s02")):
            with self.subTest(field=field):
                self.reject(self.row("frames", window="w000"), **{field: value})

    def test_frame_clock_includes_unit_and_additive_origin(self):
        row = self.row("frames", replica="r02", frame=1)
        self.assertEqual((row["source_time"], row["time_ps"]), (1.01, 10))
        self.reject(row, time_ps=1010.0)
        self.reject(row, time_ps=1.01)

    def test_simultaneous_or_reversed_frames_within_one_segment_fail(self):
        for time in (0.0, -10.0):
            with self.subTest(time=time):
                self.reject(self.row("frames", frame=1), source_time=time, time_ps=time)

    def test_box_must_have_positive_sides_and_right_angles(self):
        for field in ("lx_nm", "ly_nm", "lz_nm", "alpha_deg", "beta_deg", "gamma_deg"):
            with self.subTest(field=field):
                self.reject(self.row("frames"), **{field: 89.0 if field.endswith("_deg") else 0.0})

    def test_pull_sign_does_not_replace_measured_depth_or_nominal_role(self):
        core = self.row("frames", window="w001")
        guard = self.row("frames", window="w000")
        self.assertLess(abs(guard["measured_depth_nm"]), abs(core["measured_depth_nm"]))
        self.assertEqual((core["measured_depth_nm"], core["pull_z_nm"]), (0.070, 0.068))
        self.reject(core, pull_z_nm=core["pull_raw_nm"])
        self.reject(core, pull_z_nm=None)
        self.reject(self.row("frames"), pull_raw_nm=0.1, pull_z_nm=0.1)

    def test_zero_and_false_are_distinct_from_missing(self):
        valid = self.row("observations", replica="r02")
        missing = self.row("observations", replica="r02", frame=1)
        self.assertEqual(valid["order"], 0.0)
        self.assertIs(valid["in_contact"], False)
        self.assertIsNone(missing["order"])
        self.assertIsNone(missing["in_contact"])
        self.assertEqual(self.row("frames", replica="r02")["measured_depth_nm"], 0.0)
        self.assertIsNone(self.row("frames", replica="r02", frame=1)["measured_depth_nm"])

    def test_reason_required_exactly_when_measurement_is_missing(self):
        for table, field in (("frames", "depth_reason"), ("observations", "order_reason"),
                             ("observations", "contact_reason")):
            with self.subTest(field=field):
                self.reject(self.row(table, replica="r02", frame=1), **{field: None})
                self.reject(self.row(table, replica="r02"), **{field: "unavailable"})
        self.reject(self.row("estimates", replica="r02"), reason="unavailable")

    def test_lipid_observation_requires_a_real_frame(self):
        self.reject(self.row("observations", window="w000"), frame_index=22)

    def test_order_and_leaflet_support_must_be_physical(self):
        row = self.row("observations")
        self.reject(row, order=-0.51)
        self.reject(row, order=1.01)
        self.reject(row, support=-1)
        self.reject(row, leaflet="outside")

    def test_event_requires_observed_contact_at_both_ends(self):
        for index in (0, 1):
            with self.subTest(frame=index):
                obs = self.row("observations", frame=index)
                self.reject(obs, in_contact=False)
                self.reject(obs, in_contact=None, contact_reason="missing_geometry")

    def test_event_cannot_borrow_contacts_from_another_window_or_replica(self):
        event = self.row("events")
        self.reject(event, window_id="w000")
        self.reject(event, replica_id="r02")
        self.reject(event, lipid_id="L02")

    def test_event_direction_and_censor_status(self):
        event = self.row("events", window="w001")
        self.reject(event, start_frame_index=1, end_frame_index=0)
        self.reject(event, status="invalid")

    def test_true_endpoints_cannot_bridge_an_interrupted_contact(self):
        for name in ("frames", "observations", "contributions"):
            last = self.row(name, frame=1)
            self.tables[name].append(last.copy())
            last["frame_index"] = 2
        self.row("frames", frame=2).update(source_time=20.0, time_ps=20.0)
        self.row("events")["end_frame_index"] = 2
        middle = self.row("observations", frame=1)
        middle["order"] = 0.0
        self.row("estimates").update(n_accepted=3, accepted_exposure_ps=30.0, value=-0.10)
        self.assertIsNone(validate_outputs(self.manifest, self.tables))
        self.reject(middle, in_contact=False)
        self.reject(middle, in_contact=None, contact_reason="missing_geometry")

    def test_declared_continuation_does_not_authorize_an_event_across_segments(self):
        first = next(s for s in self.manifest["segments"]
                     if s["window_id"] is None and s["replica_id"] == "r01")
        self.manifest["segments"].append(dict(first, segment_id="s02",
                                              trajectory="free/r01-next.xtc", continues_from="s01"))
        for table in ("frames", "observations", "contributions"):
            self.row(table, frame=1).update(segment_id="s02", frame_index=0)
        event = self.row("events")
        self.tables["events"].remove(event)
        self.assertIsNone(validate_outputs(self.manifest, self.tables))
        self.tables["events"].append(dict(event, end_segment_id="s02", end_frame_index=0))
        with self.assertRaises(ValueError):
            validate_outputs(self.manifest, self.tables)

    def test_contribution_requires_matching_estimate_and_observation(self):
        row = self.row("contributions", window="w001")
        self.reject(row, estimate_id="missing")
        self.reject(row, site="sn2.C2.H2")
        self.reject(row, lipid_id="L02")

    def test_estimate_cannot_drop_or_double_count_contributors(self):
        rows = self.tables["contributions"]
        rows.remove(self.row("contributions", frame=1))
        with self.assertRaises(ValueError):
            validate_outputs(self.manifest, self.tables)
        rows.append(self.row("contributions").copy())
        with self.assertRaises(ValueError):
            validate_outputs(self.manifest, self.tables)

    def test_excluded_contribution_has_reason_and_zero_exposure(self):
        missing = self.row("contributions", replica="r02", frame=1)
        self.reject(missing, exclusion=None)
        self.reject(missing, exclusion="wrong_reason")
        self.reject(missing, exposure_ps=1.0)
        self.reject(self.row("contributions"), exposure_ps=-1.0)

    def test_counts_and_exposure_are_reconstructed_for_each_estimate(self):
        row = self.row("estimates", replica="r02")
        self.reject(row, n_accepted=2)
        self.reject(row, n_excluded=0)
        self.reject(row, accepted_exposure_ps=20.0)

    def test_mean_order_is_an_equal_observation_mean(self):
        self.row("contributions")["exposure_ps"] = 5.0
        self.row("contributions", frame=1)["exposure_ps"] = 15.0
        self.assertIsNone(validate_outputs(self.manifest, self.tables))
        self.reject(self.row("estimates"), value=-0.125)

    def test_umbrella_estimate_cannot_become_a_rate(self):
        row = self.row("estimates", window="w001")
        self.reject(row, estimator="flip_rate", units="1/ns")
        self.reject(row, units="nm")

    def test_known_bounds_determine_censoring(self):
        event = self.row("events")
        self.reject(event, status="complete")
        self.reject(event, end_frame_index=0)
        self.row("observations", frame=1)["in_contact"] = False
        event.update(end_frame_index=0, status="left_censored")
        validate_outputs(self.manifest, self.tables)
        self.reject(event, status="both_censored")

    def test_overlap_on_explicit_parent_chain(self):
        first = self.manifest["segments"][0]
        self.manifest["segments"].append(dict(first, segment_id="s02",
                                              trajectory="next.xtc", continues_from="s01"))
        child = dict(self.row("frames"), segment_id="s02", source_time=20, time_ps=20)
        self.tables["frames"].append(child)
        validate_outputs(self.manifest, self.tables)
        self.reject(child, source_time=0, time_ps=0)
        self.reject(child, source_time=10, time_ps=10)

    def test_species_site_pair_cannot_alias(self):
        self.tables["observations"].append(dict(self.row("observations"), lipid_id="L02",
                                                species="POPC.sn1", site="C2.H2"))
        self.tables["contributions"].append(dict(self.row("contributions"), lipid_id="L02",
                                                 site="C2.H2"))
        self.reject(self.row("estimates"), n_accepted=3, accepted_exposure_ps=30,
                    value=-0.5/3)

    def test_negative_exposure_even_within_tolerance(self):
        self.row("contributions")["exposure_ps"] = 0
        self.row("contributions", frame=1)["exposure_ps"] = 0
        self.reject(self.row("estimates"), accepted_exposure_ps=-1e-11)

    def test_coordinated_drop_cannot_hide_exclusion(self):
        self.tables["contributions"].remove(self.row("contributions", replica="r02", frame=1))
        self.reject(self.row("estimates", replica="r02"), n_excluded=0)

    def test_all_missing_group_needs_reason_instead_of_zero(self):
        self.row("observations", replica="r02").update(order=None, order_reason="no_normal")
        self.row("contributions", replica="r02").update(exclusion="no_normal", exposure_ps=0)
        result = self.row("estimates", replica="r02")
        result.update(value=None, reason="no_samples", n_accepted=0,
                      n_excluded=2, accepted_exposure_ps=0)
        validate_outputs(self.manifest, self.tables)
        self.reject(result, value=0, reason=None)

    def test_no_peptide_records_in_lipid_only_control(self):
        for segment in self.manifest["segments"]:
            segment["composition"] = "lipid_only"
        with self.assertRaises(ValueError):
            validate_outputs(self.manifest, self.tables)
