#!/usr/bin/env python3
"""Check A03 declarations and example tables without opening any trajectory."""
import argparse
import hashlib
import json
from pathlib import Path
import posixpath
import re
import sys

from a03_records import SERIES, SEGMENT, FRAME, OBS, KEYS, check_links

VERSION = "a03.1"
NULL = r"\N"
CLOCK = {"fs": 0.001, "ps": 1.0, "ns": 1000.0}
RESTRAINT = ("window_role", "target_nm", "restraint_center_nm", "pull_sign")
SEGMENT_FIELDS = SEGMENT + (
    "sampling_mode", "composition", "topology", "trajectory", "mapping", "pullx",
    "time_unit", "time_origin_ps", "length_unit", "box_geometry", "continues_from",
) + RESTRAINT
OUTPUT_FIELDS = {
    "frames": FRAME + ("source_time", "time_ps", "lx_nm", "ly_nm", "lz_nm",
                       "alpha_deg", "beta_deg", "gamma_deg", "measured_depth_nm",
                       "depth_reason", "pull_raw_nm", "pull_z_nm"),
    "observations": FRAME + ("lipid_id", "species", "marker", "leaflet", "support",
                             "site", "order", "order_reason", "in_contact", "contact_reason"),
    "events": KEYS["events"] + ("start_segment_id", "start_frame_index",
                                "end_segment_id", "end_frame_index", "status"),
    "estimates": KEYS["estimates"] + ("group_id", "estimator", "units", "value", "reason",
                                      "uncertainty_method", "accepted_exposure_ps",
                                      "n_accepted", "n_excluded"),
    "contributions": OBS + ("estimate_id", "exposure_ps", "exclusion"),
}
INTEGER = {"pull_sign", "frame_index", "start_frame_index", "end_frame_index",
           "n_accepted", "n_excluded", "support"}
NUMBER = {"target_nm", "restraint_center_nm", "time_origin_ps", "source_time",
          "time_ps", "lx_nm", "ly_nm", "lz_nm", "alpha_deg", "beta_deg", "gamma_deg",
          "measured_depth_nm", "pull_raw_nm", "pull_z_nm", "order", "value",
          "accepted_exposure_ps", "exposure_ps"}
OPTIONAL = {"window_id", "pullx", "continues_from", *RESTRAINT, "measured_depth_nm",
            "depth_reason", "pull_raw_nm", "pull_z_nm", "order", "order_reason",
            "in_contact", "contact_reason", "value", "reason", "exclusion"}


def _fields(obj, required, where):
    if not isinstance(obj, dict) or set(obj) != set(required):
        diff = set(required).symmetric_difference(obj) if isinstance(obj, dict) else required
        raise ValueError(f"{where} needs the exact field set. Check {sorted(diff)}")


def _typed(row, columns, where):
    _fields(row, columns, where)
    for name, v in row.items():
        if v is None and name in OPTIONAL:
            continue
        if name in INTEGER:
            ok = type(v) is int and (name == "pull_sign" or v >= 0)
        elif name in NUMBER:
            ok = type(v) in (int, float) and abs(v) <= sys.float_info.max
        elif name == "in_contact":
            ok = type(v) is bool
        elif name.endswith("_id") or name == "continues_from":
            ok = isinstance(v, str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", v)
        else:
            ok = (isinstance(v, str) and v and v != NULL and v == v.strip()
                  and v.isprintable())
        if not ok:
            raise ValueError(f"{where} has invalid {name} {v!r}")


def validate_manifest(data):
    _fields(data, ("schema_version", "segments"), "manifest")
    if data["schema_version"] != VERSION:
        raise ValueError(f"expected schema_version {VERSION}")
    if not isinstance(data["segments"], list) or not data["segments"]:
        raise ValueError("segments must be a nonempty array")
    keys, compositions, settings, files, children = set(), {}, {}, {}, {}
    cores = {}
    for i, row in enumerate(data["segments"]):
        _typed(row, SEGMENT_FIELDS, f"segments[{i}]")
        key = tuple(row[k] for k in SEGMENT)
        series = key[:-1]
        if key in keys:
            raise ValueError(f"duplicate segment {key}")
        keys.add(key)
        if row["time_unit"] not in CLOCK or row["length_unit"] not in ("nm", "angstrom"):
            raise ValueError(f"unsupported source units at {key}")
        if row["box_geometry"] != "orthorhombic":
            raise ValueError(f"unsupported box geometry at {key}")
        comp = row["composition"]
        if comp not in ("peptide_membrane", "lipid_only") or compositions.setdefault(key[0], comp) != comp:
            raise ValueError(f"invalid or inconsistent composition at {key}")
        if row["sampling_mode"] == "unbiased":
            if any(row[f] is not None for f in ("window_id", "pullx", *RESTRAINT)):
                raise ValueError(f"unbiased segment has restraint fields at {key}")
        elif row["sampling_mode"] == "umbrella":
            if (row["window_id"] is None or row["window_role"] not in ("core", "guard", "other")
                    or row["pull_sign"] not in (-1, 1)
                    or row["target_nm"] is None or row["restraint_center_nm"] is None):
                raise ValueError(f"incomplete or invalid umbrella metadata at {key}")
        else:
            raise ValueError(f"unsupported sampling mode at {key}")

        if row["window_role"] == "core":
            if cores.setdefault(key[:2], row["window_id"]) != row["window_id"]:
                raise ValueError(f"multiple nominal cores for {key[:2]}")
        fixed = tuple(row[k] for k in ("topology", "mapping", *RESTRAINT))
        if settings.setdefault(series, fixed) != fixed:
            raise ValueError(f"inconsistent series metadata at {key}")
        for name in ("trajectory", "pullx"):
            if row[name] is not None:
                path = posixpath.normpath(row[name])
                if path in files:
                    raise ValueError(f"reused {name} at {key} and {files[path]}")
                files[path] = key
        if row["continues_from"] is not None:
            parent = series + (row["continues_from"],)
            if parent in children:
                raise ValueError(f"fork at {parent}")
            children[parent] = key

    missing = children.keys() - keys
    if missing:
        raise ValueError(f"missing predecessor in the same series {next(iter(missing))}")
    # Single-parent, single-child chains. Unreachable edges must form cycles.
    for root in keys.difference(children.values()):
        node = root
        while node in children:
            node = children.pop(node)
    if children:
        raise ValueError(f"cycle at {next(iter(children))}")


def _strict_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON member {key}")
        result[key] = value
    return result


def _cell(field, text):
    if text == NULL:
        return None
    if field in INTEGER or field in NUMBER or field == "in_contact":
        # Restrict numeric tokens to the same grammar as the JSON manifest.
        if text != text.strip() or text == "null":
            raise ValueError(f"invalid {field} token")
        return json.loads(text)
    return text


def _table(text, columns, name):
    header = ("schema_version", *columns)
    lines = text.splitlines()
    if not lines or lines[0].split("\t") != list(header):
        raise ValueError(f"incorrect {name} header")
    rows = []
    for line_number, line in enumerate(lines[1:], 2):
        cells = line.split("\t")
        where = f"{name} line {line_number}"
        if len(cells) != len(header) or cells[0] != VERSION:
            raise ValueError(f"{where} has wrong width or version")
        try:
            row = {k: _cell(k, v) for k, v in zip(header, cells)}
        except ValueError as exc:
            raise ValueError(f"{where} contains an invalid number or boolean") from exc
        _typed(row, header, where)
        rows.append(row)
    return rows


def encode_segments(data):
    validate_manifest(data)

    def cell(value):
        if value is None:
            return NULL
        return value if isinstance(value, str) else json.dumps(value, allow_nan=False)

    lines = ["\t".join(("schema_version", *SEGMENT_FIELDS))]
    for row in data["segments"]:
        lines.append("\t".join([VERSION] + [cell(row[k]) for k in SEGMENT_FIELDS]))
    return "\n".join(lines) + "\n"


def decode_segments(text):
    rows = _table(text, SEGMENT_FIELDS, "segments")
    for row in rows:
        del row["schema_version"]
    data = {"schema_version": VERSION, "segments": rows}
    validate_manifest(data)
    return data


def read_manifest(path):
    text = path.read_text(encoding="utf-8")
    if path.suffix == ".tsv":
        return decode_segments(text)
    data = json.loads(text, object_pairs_hook=_strict_object)
    validate_manifest(data)
    return data


def read_outputs(folder):
    return {name: _table((folder / f"{name}.tsv").read_text(encoding="utf-8"), fields, name)
            for name, fields in OUTPUT_FIELDS.items()}


def validate_outputs(manifest, tables):
    validate_manifest(manifest)
    _fields(tables, OUTPUT_FIELDS, "output tables")
    for name, fields in OUTPUT_FIELDS.items():
        for i, row in enumerate(tables[name]):
            _typed(row, ("schema_version", *fields), f"{name}[{i}]")
            if row["schema_version"] != VERSION:
                raise ValueError(f"incompatible schema version at {name}[{i}]")
    check_links(manifest["segments"], tables, CLOCK)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="input JSON or segments.tsv")
    parser.add_argument("--records", type=Path, help="also check five linked result tables")
    parser.add_argument("--export", type=Path, help="new directory for a verified round trip")
    args = parser.parse_args()
    try:
        manifest = read_manifest(args.manifest)
        text = encode_segments(manifest)
        restored = decode_segments(text)
        if restored != manifest:
            raise ValueError("manifest changed during round trip")
        rows = restored["segments"]
        sources = {"manifest": args.manifest}
        counts = {}
        if args.records is not None:
            tables = read_outputs(args.records)
            validate_outputs(restored, tables)
            counts = {k: len(v) for k, v in tables.items()}
            sources.update({n: args.records / f"{n}.tsv" for n in tables})
        result = {
            "schema_version": VERSION, "segments": len(rows),
            "series": len({tuple(r[k] for k in SERIES) for r in rows}),
            "declared_links": sum(r["continues_from"] is not None for r in rows),
            "records": counts, "roundtrip": "passed", "trajectories_read": 0,
            "sha256": {k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in sources.items()},
        }
        report = json.dumps(result, indent=2, sort_keys=True)
        if args.export is not None:
            args.export.mkdir()
            (args.export/"segments.tsv").write_text(text, encoding="utf-8")
            (args.export/"manifest.json").write_text(
                json.dumps(restored, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                encoding="utf-8")
            (args.export/"check.json").write_text(report + "\n", encoding="utf-8")
        print(report)
    except (ValueError, OSError, OverflowError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
