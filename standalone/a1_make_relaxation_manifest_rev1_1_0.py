#!/usr/bin/env python3
"""Create an A1 membrane-relaxation manifest from a list of TPR paths.

Revision 1.1.0; Python 3.8+; standard library only.

Each active input line holds one TPR path, which may be absolute or relative.
Relative entries can be located in several source roots (sharded data).
If trajectory roots are given, XTCs can likewise be found across several roots;
otherwise an XTC is inferred beside its corresponding TPR. No TPR/XTC
binary is parsed. Window coordinates are derived from dist_* names.

Examples
--------
    python a1_make_relaxation_manifest_rev1_1_0.py \\
        -i tpr-files_shard_relative.dat \\
        --source-root /data/tail40_shard_A /data/tail40_shard_B \\
        --expected-windows 55 --plan-only

    python a1_make_relaxation_manifest_rev1_1_0.py \\
        -i tpr-files_shard_relative.dat \\
        --source-root /data/tpr_A --source-root /data/tpr_B \\
        --trajectory-root /data/xtc_A /data/xtc_B \\
        --absolute-paths -o relaxation_manifest.txt --check-files

Paths already absolute in the input file are ALWAYS used as supplied.
When multiple roots contain the same relative window, an error is raised by
default to avoid silently combining the wrong window or trajectory. Use
--root-conflict first only when the root ordering is intentional.
"""

import argparse
import os
import re
import shlex
import sys
import tempfile
from decimal import Decimal
from pathlib import Path

__version__ = "1.1.0"
DIST_RE = re.compile(r"dist_(?:(p)_)?([0-9]+(?:\.[0-9]+)?)")
TAG_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
XTC_SUFFIX = "_last40ns_rezeroed_noPBC.xtc"


def absolute(path):
    """Normalize a path without dereferencing window-directory symlinks."""
    return Path(os.path.abspath(str(Path(path).expanduser())))


def positive_int(value):
    try:
        result = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError("expected a positive integer")
    if result < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return result


def flatten_roots(groups, default=()):
    """Accept --source-root A B and/or --source-root A --source-root B."""
    raw = [path for group in (groups or []) for path in group]
    raw = raw if raw else list(default)
    result = []
    for path in raw:
        normalized = absolute(path)
        if normalized not in result:
            result.append(normalized)
    return result


def identify(tpr):
    if tpr.suffix.lower() != ".tpr":
        raise ValueError("expected a .tpr filename: {}".format(tpr))
    candidates = [(p, DIST_RE.fullmatch(p.name)) for p in tpr.parents]
    candidates = [(p, m) for p, m in candidates if m]
    if len(candidates) != 1:
        raise ValueError("expected exactly one dist_X or dist_p_X directory in {}".format(tpr))
    window_dir, match = candidates[0]
    guard, token = match.groups()
    value = Decimal(token)
    shown = token if "." in token else token + ".0"
    if guard:
        if value == 0:
            raise ValueError("a zero-valued guard directory is ambiguous: {}".format(window_dir))
        label, raw, key = "guard_p" + shown, "+" + shown, value
    elif value == 0:
        label, raw, key = "core_" + shown, shown, Decimal(0)
    else:
        label, raw, key = "win_" + shown, "-" + shown, -value
    xtc_name = "umbrella_" + window_dir.name[len("dist_"):] + XTC_SUFFIX
    return window_dir, label, raw, key, xtc_name


def manifest_path(path, output, absolute_paths):
    result = str(path) if absolute_paths else os.path.relpath(str(path), str(output.parent))
    # The existing relaxation reader uses whitespace splitting and # comments.
    if "#" in result or any(c.isspace() for c in result):
        raise ValueError("the relaxation reader cannot read paths containing whitespace or '#': {}".format(result))
    return result


def choose_from_roots(relative, roots, kind, conflict_policy, check_files, allow_legacy_single=False):
    """Find a filename in roots, or preserve single-root legacy inference.

    With multiple roots, filesystem existence is necessary even without
    --check-files: otherwise there is no basis for selecting the correct root.
    --check-files additionally checks the selected file is nonempty.
    """
    candidates = [root / relative for root in roots]
    existing = [candidate for candidate in candidates if candidate.is_file()]
    if not existing:
        if allow_legacy_single and len(candidates) == 1 and not check_files:
            return candidates[0]
        raise ValueError("{} not found in {} root(s): {}\n  searched: {}".format(
            kind, len(roots), relative, ", ".join(map(str, candidates))))
    if len(existing) > 1 and conflict_policy == "error":
        raise ValueError("{} occurs in multiple roots: {}\n  matches: {}\n"
                         "  reorder roots and use --root-conflict first if intentional".format(
                             kind, relative, ", ".join(map(str, existing))))
    return existing[0]


def make_rows(args, list_path, output):
    source_roots = flatten_roots(args.source_root, default=(list_path.parent,))
    trajectory_roots = flatten_roots(args.trajectory_root)
    rows, seen, protected = [], {}, [list_path]
    with list_path.open(encoding="utf-8-sig") as handle:
        for line_no, line in enumerate(handle, 1):
            try:
                fields = shlex.split(line, comments=True, posix=True)
                if not fields:
                    continue
                if len(fields) != 1:
                    raise ValueError("expected one TPR path per line")
                supplied = Path(fields[0]).expanduser()
                if supplied.is_absolute():
                    tpr = absolute(supplied)  # Never override an explicit absolute path.
                else:
                    tpr = choose_from_roots(
                        supplied, source_roots, "TPR", args.root_conflict,
                        args.check_files, allow_legacy_single=True)
                window_dir, label, raw, key, xtc_name = identify(tpr)
                if key in seen:
                    raise ValueError("duplicate window {}; first listed on line {}".format(
                        window_dir.name, seen[key]))
                seen[key] = line_no
                if not trajectory_roots:
                    xtc = window_dir / xtc_name
                else:
                    xtc = choose_from_roots(
                        Path(window_dir.name) / xtc_name, trajectory_roots,
                        "XTC", args.root_conflict, args.check_files,
                        allow_legacy_single=True)
                if args.check_files:
                    for kind, path in (("TPR", tpr), ("XTC", xtc)):
                        if not path.is_file() or path.stat().st_size == 0:
                            raise ValueError("{} missing, empty, or not a regular file: {}".format(
                                kind, path))
                # For the same CLI arguments, preserve the original mixed
                # relative/absolute output-path style.
                tpr_text = manifest_path(
                    tpr, output, args.absolute_paths or supplied.is_absolute())
                xtc_text = manifest_path(
                    xtc, output, args.absolute_paths or supplied.is_absolute() or bool(trajectory_roots))
                rows.append((key, label, raw, tpr_text, xtc_text))
                protected.extend((tpr, xtc))
            except (ValueError, OSError) as exc:
                raise ValueError("{}:{}: {}".format(list_path, line_no, exc)) from exc
    if not rows:
        raise ValueError("the TPR list has no active entries")
    if args.expected_windows is not None and len(rows) != args.expected_windows:
        raise ValueError("expected {} windows, found {}".format(args.expected_windows, len(rows)))
    if args.order == "coordinate":
        rows.sort(key=lambda row: -row[0])  # ascending analysis coordinate = -raw
    return rows, protected


def write_manifest(output, content, overwrite):
    """Publish a complete file; refuse to replace an existing file by default."""
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
                dir=str(output.parent), prefix=".a1_manifest_", delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(content)
        if overwrite:
            os.replace(str(temporary), str(output))
        else:
            os.link(str(temporary), str(output))
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()


def build_parser():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tpr-list", "-i", required=True, type=Path,
                   help="text file containing one absolute or relative TPR path per window")
    p.add_argument("--system-tag", help="used in the default output filename")
    p.add_argument("--output", "-o", type=Path,
                   help="default: relaxation_manifest_<tag>_rev1_1_0.txt (tag optional)")
    p.add_argument("--source-root", type=Path, nargs="+", action="append", metavar="DIR",
                   help="one or more roots for relative TPR entries; can repeat; "
                        "default: directory containing the list")
    p.add_argument("--trajectory-root", type=Path, nargs="+", action="append", metavar="DIR",
                   help="one or more roots containing dist_* / final-40-ns XTCs; can repeat; "
                        "default: beside each TPR")
    p.add_argument("--root-conflict", choices=("error", "first"), default="error",
                   help="when multiple roots contain the same file: error (default), "
                        "or first existing match in supplied order")
    p.add_argument("--absolute-paths", action="store_true",
                   help="write all TPR/XTC paths as absolute paths")
    p.add_argument("--expected-windows", type=positive_int,
                   help="optional required number of distinct windows")
    p.add_argument("--order", choices=("coordinate", "input"), default="coordinate",
                   help="default: guard(s), core, then increasing analysis coordinate")
    p.add_argument("--check-files", action="store_true",
                   help="require every selected TPR/XTC to exist and be nonempty; no binary parsing")
    p.add_argument("--plan-only", action="store_true",
                   help="print the manifest and write nothing")
    p.add_argument("--overwrite", action="store_true",
                   help="replace a differing existing manifest")
    p.add_argument("--version", action="version", version="%(prog)s " + __version__)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        if args.system_tag and not TAG_RE.fullmatch(args.system_tag):
            raise ValueError("--system-tag may contain letters, digits, underscores, dots, and hyphens")
        list_path = absolute(args.tpr_list)
        suffix = "_" + args.system_tag if args.system_tag else ""
        output = absolute(args.output or Path(
            "relaxation_manifest" + suffix + "_rev1_1_0.txt"))
        rows, protected = make_rows(args, list_path, output)
        output_resolved = output.resolve()
        if any(output_resolved == path.resolve() for path in protected):
            raise ValueError("output must not replace the TPR list or a referenced TPR/XTC")
        if output.is_symlink():
            raise ValueError("output is a symbolic link: {}".format(output))
        header = (
            "# a1_make_relaxation_manifest_rev1_1_0.py " + __version__ + "\n"
            "# Coordinates inferred from dist_* names; use --negate-xi in a1_membrane_relaxation_rev2.py.\n"
            "# label\txi_ref_raw\ttpr\ttrajectory\n"
        )
        content = (header + "".join("\t".join(row[1:]) + "\n" for row in rows)).encode("utf-8")
        if args.plan_only:
            sys.stdout.write(content.decode("utf-8"))
            print("PLAN ONLY: {} windows; no files written.".format(len(rows)))
        else:
            exists = output.exists()
            if exists and not output.is_file():
                raise ValueError("output is not a regular file: {}".format(output))
            unchanged = exists and output.read_bytes() == content
            if exists and not unchanged and not args.overwrite:
                raise ValueError("output exists with different content; use a new -o filename or --overwrite")
            if unchanged:
                print("UNCHANGED: {} ({} windows)".format(output, len(rows)))
            else:
                write_manifest(output, content, args.overwrite)
                print("WROTE: {} ({} windows)".format(output, len(rows)))
        print("File checks: {}".format(
            "existence and nonempty size verified" if args.check_files
            else "not requested; multiple-root resolution uses file existence"))
        return 0
    except (OSError, ValueError) as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
