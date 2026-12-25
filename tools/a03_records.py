"""Referential checks for the small A03 exchange example, independent of PeMIA."""
from collections import defaultdict
import math


SERIES = ("system_id", "replica_id", "window_id")
SEGMENT = SERIES + ("segment_id",)
FRAME = SEGMENT + ("frame_index",)
OBS = FRAME + ("lipid_id", "site")
KEYS = {
    "frames": FRAME,
    "observations": OBS,
    "events": SERIES + ("lipid_id", "episode_id"),
    "estimates": SERIES + ("estimate_id",),
    "contributions": OBS + ("estimate_id",),
}


def _key(row, fields):
    return tuple(row[k] for k in fields)


def _index(rows, fields, name):
    items = {}
    for row in rows:
        key = _key(row, fields)
        if key in items:
            raise ValueError(f"duplicate {name} key {key}")
        items[key] = row
    return items


def _close(a, b):
    return math.isclose(a, b, rel_tol=0, abs_tol=1e-9)


def _reason(row, field, reason):
    if (row[field] is None) != (row[reason] is not None):
        raise ValueError(f"{reason} is required exactly when {field} is missing")


def _frames(segments, frames, clock):
    times = defaultdict(dict)
    for key, row in frames.items():
        if key[:-1] not in segments:
            raise ValueError(f"unknown segment for frame {key}")
        source = segments[key[:-1]]
        expected = row["source_time"] * clock[source["time_unit"]] + source["time_origin_ps"]
        if not _close(expected, row["time_ps"]):
            raise ValueError(f"incorrect normalized time at {key}")
        times[key[:-1]][row["frame_index"]] = row["time_ps"]
        if (min(row["lx_nm"], row["ly_nm"], row["lz_nm"]) <= 0 or
                any(row[f] != 90 for f in ("alpha_deg", "beta_deg", "gamma_deg"))):
            raise ValueError(f"invalid orthorhombic box at {key}")
        _reason(row, "measured_depth_nm", "depth_reason")
        if source["composition"] == "lipid_only" and row["measured_depth_nm"] is not None:
            raise ValueError(f"peptide depth in a lipid-only frame {key}")
        raw, z = row["pull_raw_nm"], row["pull_z_nm"]
        if source["pullx"] is None:
            if raw is not None or z is not None:
                raise ValueError(f"pull data without a declared trace at {key}")
        elif raw is None or z is None or not _close(source["pull_sign"] * raw, z):
            raise ValueError(f"missing or inconsistent pull projection at {key}")
    if times.keys() != segments.keys():
        raise ValueError("the example requires frames for every declared segment")
    for key, by_index in times.items():
        indices = sorted(by_index)
        if indices != list(range(len(indices))):
            raise ValueError(f"non-contiguous exported frame indices at {key}")
        parent = segments[key]["continues_from"]
        if parent is not None and by_index[0] <= max(times[key[:-1] + (parent,)].values()):
            raise ValueError(f"overlap with declared predecessor at {key}")
        if any(by_index[a] >= by_index[b] for a, b in zip(indices, indices[1:])):
            raise ValueError(f"non-increasing clock within {key}")


def _observations(segments, frames, observations):
    identities, states = {}, {}
    for key, row in observations.items():
        if _key(row, FRAME) not in frames:
            raise ValueError(f"orphan observation {key}")
        _reason(row, "order", "order_reason")
        _reason(row, "in_contact", "contact_reason")
        if row["order"] is not None and not -0.5 <= row["order"] <= 1:
            raise ValueError(f"order out of range at {key}")
        if (row["leaflet"] not in ("upper", "lower", "midplane", "unknown") or
                (row["support"] == 0 and row["leaflet"] != "unknown")):
            raise ValueError(f"unsupported leaflet at {key}")
        if "." in row["species"]:
            raise ValueError(f"ambiguous species and site group at {key}")
        segment = segments[_key(row, SEGMENT)]
        if segment["composition"] == "lipid_only" and row["in_contact"] is not None:
            raise ValueError(f"peptide contact in a lipid-only control at {key}")
        identity = _key(row, SERIES) + (row["lipid_id"],)
        chemistry = _key(row, ("species", "marker"))
        if identities.setdefault(identity, chemistry) != chemistry:
            raise ValueError(f"lipid mapping changed for {identity}")
        state = _key(row, ("in_contact", "contact_reason", "leaflet", "support"))
        if states.setdefault(key[:-1], state) != state:
            raise ValueError(f"conflicting molecular states at {key}")
    return states


def _events(frames, states, events):
    used = set()
    for key, row in events.items():
        segment = _key(row, SERIES) + (row["start_segment_id"],)
        start, end = row["start_frame_index"], row["end_frame_index"]
        if (start > end or segment[-1] != row["end_segment_id"] or
                row["status"] not in ("complete", "left_censored", "right_censored", "both_censored")):
            raise ValueError(f"invalid or disconnected event {key}")
        before, after = (states.get(segment + (i, row["lipid_id"]), (None,))[0]
                         for i in (start - 1, end + 1))
        if before is True or after is True:
            raise ValueError(f"incomplete contact interval at {key}")
        expected = {(True, True): "both_censored", (True, False): "left_censored",
                    (False, True): "right_censored", (False, False): "complete"}
        if row["status"] != expected[before is None, after is None]:
            raise ValueError(f"incorrect censoring at {key}")
        # A03 uses contiguous exported indices, regardless of trajectory stride.
        if end - start + 1 > len(frames):
            raise ValueError(f"missing frames in event {key}")
        for i in range(start, end + 1):
            contact = segment + (i, row["lipid_id"])
            if contact not in states or states[contact][0] is not True:
                raise ValueError(f"unobserved or interrupted contact in {key}")
            if contact in used:
                raise ValueError(f"overlapping episodes at {contact}")
            used.add(contact)


def _estimates(observations, estimates, contributions):
    available = defaultdict(int)
    for obs in observations.values():
        group = obs["species"] + "." + obs["site"]
        available[_key(obs, SERIES) + (group,)] += 1
    grouped = defaultdict(list)
    for key, row in contributions.items():
        estimate = _key(row, KEYS["estimates"])
        obs = observations.get(_key(row, OBS))
        if estimate not in estimates or obs is None:
            raise ValueError(f"unresolved contribution {key}")
        if estimates[estimate]["group_id"] != obs["species"] + "." + obs["site"]:
            raise ValueError(f"wrong molecular group at {key}")
        if row["exclusion"] != obs["order_reason"] or row["exposure_ps"] < 0:
            raise ValueError(f"invalid contribution {key}")
        if row["exclusion"] is not None and row["exposure_ps"] != 0:
            raise ValueError(f"exposure from excluded observation at {key}")
        grouped[estimate].append((obs["order"], row["exposure_ps"]))

    for key, row in estimates.items():
        _reason(row, "value", "reason")
        if _key(row, ("estimator", "units", "uncertainty_method")) != ("mean_order", "1", "none"):
            raise ValueError(f"unknown example estimator or units at {key}")
        entries = grouped[key]
        accepted = [v for v, _ in entries if v is not None]
        group = _key(row, SERIES) + (row["group_id"],)
        if (not entries or len(entries) != available[group] or row["accepted_exposure_ps"] < 0 or
                row["n_accepted"] != len(accepted) or
                row["n_excluded"] != len(entries) - len(accepted) or
                not _close(row["accepted_exposure_ps"], math.fsum(t for _, t in entries))):
            raise ValueError(f"counts or exposure disagree at {key}")
        if accepted:
            if row["value"] is None or not _close(row["value"], math.fsum(accepted)/len(accepted)):
                raise ValueError(f"mean disagrees at {key}")
        elif row["value"] is not None:
            raise ValueError(f"value without support at {key}")


def check_links(rows, tables, clock):
    segments = _index(rows, SEGMENT, "segments")
    index = {k: _index(tables[k], fields, k) for k, fields in KEYS.items()}
    _frames(segments, index["frames"], clock)
    states = _observations(segments, index["frames"], index["observations"])
    _events(index["frames"], states, index["events"])
    _estimates(index["observations"], index["estimates"], index["contributions"])
