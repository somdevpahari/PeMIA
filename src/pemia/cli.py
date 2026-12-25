"""Command-line interface for combined, selected, and legacy-profile runs."""

from __future__ import annotations

import argparse
from dataclasses import replace
import json
import os
from pathlib import Path
import shlex
import sys

from . import __version__
from .engine import inspect_window
from .errors import PeMIAError
from .logging_utils import configure_logging
from .models import AnalysisConfig
from .outputs import write_outputs
from .registry import ALIASES, DEFINITIONS, split_analysis_stages
from .runner import run_windows
from .validation import (requires_proximal_validation, validate_config,
                         validate_proximal_sign)
from .windows import attach_pullx_list, read_series_window_list, read_window_list


class PeMIAArgumentParser(argparse.ArgumentParser):
    """Argument parser whose ``@file`` lines support shell quoting/comments."""

    def __init__(self, *args, **kwargs):
        kwargs.setdefault("fromfile_prefix_chars", "@")
        super().__init__(*args, **kwargs)

    def convert_arg_line_to_args(self, line):
        return shlex.split(line, comments=True)


def _workers(value: str) -> int:
    if value.lower() == "auto":
        return max(1, (os.cpu_count() or 2) - 1)
    try:
        parsed = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("workers must be an integer or 'auto'") from exc
    if parsed < 1:
        raise argparse.ArgumentTypeError("workers must be >= 1")
    return parsed


def _cutoff(value: str) -> float:
    # Full-lag selection must be explicit. Reject a nonzero input rounded
    # to zero when converted to double precision.
    from decimal import Decimal

    parsed = float(value)
    if parsed == 0 and not Decimal(value).is_zero():
        raise argparse.ArgumentTypeError("PACF cutoff underflows to zero")
    return parsed


def _cutoffs(value: str) -> tuple[float, ...]:
    try:
        parsed = tuple(_cutoff(item.strip()) for item in value.split(",")
                       if item.strip())
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            "cutoffs must be comma-separated numbers") from exc
    if not parsed:
        raise argparse.ArgumentTypeError("at least one cutoff is required")
    return parsed


def _plot_formats(value: str) -> tuple[str, ...]:
    parsed = tuple(item.strip().lower() for item in value.split(",") if item.strip())
    unsupported = sorted(set(parsed) - {"png", "pdf", "svg"})
    if not parsed or unsupported:
        detail = ("; unsupported: " + ", ".join(unsupported)) if unsupported else ""
        raise argparse.ArgumentTypeError(
            "plot formats must be comma-separated png, pdf, and/or svg" + detail)
    return tuple(dict.fromkeys(parsed))


def _add_identity_and_selection(
        parser: argparse.ArgumentParser, *,
        water_hydrogen_default: str = "H1 H2 HW1 HW2") -> None:
    parser.add_argument("-l", "--list", required=True,
                        help="window list: topology trajectory [label]")
    parser.add_argument("-o", "--out", required=True, help="output prefix")
    parser.add_argument("--peptide", required=True,
                        help="explicit peptide selection; never use 'protein' for DIPH/BIF")
    parser.add_argument("--membrane",
                        default="resname POPC POPE POPG PVCL2 PAICL2 CHL1")
    parser.add_argument("--water", default="resname TIP3 SOL")
    parser.add_argument("--water-oxygen", default="OH2 OW O", dest="water_oxygen")
    parser.add_argument(
        "--water-hydrogen", default=water_hydrogen_default,
        dest="water_hydrogen",
        help="water hydrogen atom names; '*' keeps every bonded polar H")
    parser.add_argument("--phosphate", default="name P P1 P3")
    parser.add_argument("--carbonyl-o", default="name O22 O32", dest="carbonyl_o")
    parser.add_argument("--cation", default="resname SOD NA NA+ and name SOD NA NA+")
    parser.add_argument("--anion", default="resname CLA CL CL- and name CLA CL CL-")
    parser.add_argument("--chol-resname", default="CHL1", dest="chol_resname")
    parser.add_argument("--chol-ref", default="name O3", dest="chol_ref")


def _add_common_science(parser: argparse.ArgumentParser, *, begin, stride) -> None:
    parser.add_argument("-b", "--begin", type=float, default=begin,
                        help="inclusive start time in ns")
    parser.add_argument("-e", "--end", type=float, default=None,
                        help="inclusive end time in ns")
    parser.add_argument("--stride", type=int, default=stride)
    parser.add_argument("--nblocks", type=int, default=5)
    parser.add_argument("--proximal-sign", type=int, choices=(-1, 1), default=1)
    parser.add_argument("--proximal-check-min-xi", type=float, default=4.7,
                        dest="proximal_check_min_xi")
    parser.add_argument("--xi-box-margin", type=float, default=0.5,
                        dest="xi_box_margin")


def _add_normalized_feature_options(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--hbond-da-cutoff-nm", type=float, default=0.35,
                        dest="hbond_da_cutoff")
    parser.add_argument("--angle-cutoff", type=float, default=150.0,
                        dest="hbond_angle_cutoff")
    parser.add_argument("--acceptor-mode", choices=("chemical", "gromacs"),
                        default="chemical")
    parser.add_argument("--min-h-charge", type=float, default=0.3,
                        dest="min_h_charge")
    parser.add_argument("--shell-cutoff-nm", type=float, default=0.5,
                        dest="shell_cutoff")
    parser.add_argument("--radius", type=float, default=1.5,
                        dest="cylinder_radius")
    parser.add_argument("--adaptive-radius", type=float, default=1.0,
                        dest="adaptive_radius")
    parser.add_argument("--core-half-width", type=float, default=1.0,
                        dest="core_half_width")
    parser.add_argument("--desolvation-zmax", type=float, default=3.0)
    parser.add_argument("--desolvation-zbin", type=float, default=0.1)
    parser.add_argument("--min-phosphates", type=int, default=3)
    parser.add_argument("--electrostatics-zmax", type=float, default=10.0)
    parser.add_argument("--electrostatics-zbin", type=float, default=0.1)
    parser.add_argument("--psi-ref-margin", type=float, default=0.5,
                        dest="psi_ref_margin")
    parser.add_argument("--neutralize", choices=("counterions", "jellium", "none"),
                        default="counterions")
    parser.add_argument("--use-symmetrized-psi", action="store_true")
    parser.add_argument("--charged-atom-cutoff", type=float, default=0.5)
    parser.add_argument("--bulk-min", type=float, default=4.7)
    parser.add_argument("--nominal-core-label",
                    help="exact window label designated as the electrostatic core")
    parser.add_argument("--salt-cutoff", type=float, default=0.35)
    parser.add_argument("--near-radius", type=float, default=1.5)
    parser.add_argument("--far-radius", type=float, default=3.0)
    parser.add_argument("--ion-slab", type=float, default=2.5)
    parser.add_argument("--crossover-lo", type=float, default=-0.5)
    parser.add_argument("--crossover-hi", type=float, default=2.5)
    parser.add_argument("--crossover-nsigma", type=float, default=1.0)


def _add_runtime(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--version", action="version",
                        version=f"%(prog)s {__version__}")
    parser.add_argument("--workers", type=_workers, default=1,
                        metavar="N|auto", help="independent window processes")
    parser.add_argument("--start-method", choices=("spawn", "forkserver", "fork"),
                        default="spawn", help="spawn is safest with MDAnalysis")
    parser.add_argument("--progress-every", type=float, default=5.0,
                        dest="progress_interval", help="progress/log interval in seconds")
    parser.add_argument("--log-file", default=None,
                        help="default: <out>_run.log")
    parser.add_argument("--log-level", choices=("DEBUG", "INFO", "WARNING", "ERROR"),
                        default="INFO")
    parser.add_argument("--checkpoint-dir", default=None,
                        help="default: <out>_checkpoints")
    parser.add_argument("--no-checkpoints", action="store_true")
    parser.add_argument("--resume", action="store_true",
                        help="reuse checkpoints only when options and input stats match")
    parser.add_argument("--per-window", action="store_true",
                        help="save compressed raw arrays for every window")
    parser.add_argument("--table-decimals", type=int, default=3)
    parser.add_argument("--keep-going", action="store_true",
                        help="record failed windows and continue; default is fail-fast")
    parser.add_argument("--dry-run", action="store_true",
                        help="prepare all selected modules and sample one frame of the first window")
    parser.add_argument("--overwrite", action="store_true",
                        help="allow replacement of existing final output files")
    parser.add_argument("-v", "--verbose", action="store_true")


def _add_diffusion_options(parser: argparse.ArgumentParser) -> None:
    group = parser.add_argument_group("dense pull-coordinate diffusion")
    group.add_argument("--pull-column", type=int, default=2,
                       help="1-based XVG coordinate column; column 1 is time")
    group.add_argument("--series-format",
                       choices=("gromacs", "general", "charmm", "namd"),
                       default="gromacs")
    group.add_argument("--coordinate-scale-to-nm", type=float, default=None,
                       help="required for non-GROMACS input (raw value times this = nm)")
    group.add_argument("--series-time-origin-ps", type=float, default=0.0,
                       help="synthetic first timestamp for formats without a time column")
    group.add_argument("--sample-dt-fs", type=float, default=None,
                       help="optional timestep assertion; otherwise inferred from XVG")
    group.add_argument("--dt-relative-tolerance", type=float, default=1.0e-6)
    group.add_argument("--max-lag-ps", type=float, default=1000.0)
    group.add_argument("--pacf-cutoff", type=float, default=0.01)
    group.add_argument("--sensitivity-cutoffs", type=_cutoffs,
                       default=(0.02, 0.01, 0.005, 0.001, 0.0),
                       metavar="C1,C2,...")
    group.add_argument("--diffusion-mode",
                       choices=("corrected", "python-legacy", "cpp-legacy"),
                       default="corrected")
    group.add_argument("--block-boundaries",
                       choices=("auto", "half-open", "inclusive-legacy"),
                       default="auto")
    group.add_argument("--correlation-method", choices=("fft", "direct"),
                       default="fft")
    group.add_argument("--backend", choices=("auto", "cpu", "gpu"),
                       default="auto", dest="correlation_backend",
                       help="auto is deterministic CPU; GPU is explicit")
    group.add_argument("--allow-cpu-fallback", action="store_true",
                       help="permit a logged CPU fallback after a GPU failure")
    group.add_argument("--gpu-device", type=int, default=0)
    group.add_argument("--fft-workers", type=_workers, default=1,
                       metavar="N|auto", help="CPU threads within each window process")
    group.add_argument("--fft-chunk-samples", type=int, default=None,
                       help="force exact bounded-memory lag-limited FFT chunks")
    group.add_argument("--memory-limit-mib", type=int, default=2048)
    group.add_argument("--direct-max-operations", type=int, default=50_000_000)
    group.add_argument("--allow-skipped-lines", action="store_true",
                       help="non-strict slow reader; skipped row count remains in metadata")
    group.add_argument("--max-coordinate-jump-nm", type=float, default=0.5)
    group.add_argument("--disable-jump-check", action="store_true")
    group.add_argument("--stationarity-segments", type=int, default=10)
    group.add_argument("--stationarity-threshold-sigma", type=float, default=1.0)
    group.add_argument("--tail-threshold", type=float, default=0.02)
    group.add_argument("--min-valid-blocks", type=int, default=2)
    group.add_argument("--full-series", action=argparse.BooleanOptionalAction,
                       default=True, dest="compute_full_series")
    group.add_argument("--save-correlation-curves", action="store_true")
    group.add_argument("--save-ds-curves", action="store_true")
    group.add_argument("--require-all-estimators", action="store_true",
                       help="turn a partial PACF/VACF block result into a window failure")
    group.add_argument("--spring-k-kj-mol-nm2", type=float, default=0.0)
    group.add_argument("--mass-amu", type=float, default=None)
    group.add_argument("--temperature-k", type=float, default=None,
                       dest="temperature_K")
    advanced = parser.add_argument_group("advanced D(s) fitting")
    advanced.add_argument("--ds-s-start", type=float, default=1.0e-6)
    advanced.add_argument("--ds-s-end", type=float, default=None)
    advanced.add_argument("--ds-s-increment", type=float, default=1.0e-4)
    advanced.add_argument("--ds-root-scan-points", type=int, default=256)
    advanced.add_argument("--ds-fit-points", type=int, default=256)


def build_parser() -> argparse.ArgumentParser:
    parser = PeMIAArgumentParser(
        prog="pemia", description="PeMIA | Peptide Membrane Interaction Analysis")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(
        dest="command", required=True, parser_class=PeMIAArgumentParser)

    run = subparsers.add_parser(
        "run", help="run all or any comma-separated feature selection",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    _add_identity_and_selection(run)
    _add_common_science(run, begin=None, stride=1)
    _add_normalized_feature_options(run)
    _add_diffusion_options(run)
    _add_runtime(run)
    run.add_argument("--analyses", action="append", default=None,
                     help="all, everything, diffusion, or comma-separated features")
    run.add_argument("--pullx-list", default=None,
                     help="pullx [label] list attached by label when diffusion is selected")

    des = subparsers.add_parser(
        "desolvation", help="rev2-compatible flag profile using the new engine",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    _add_identity_and_selection(des)
    _add_common_science(des, begin=None, stride=1)
    _add_runtime(des)
    des.add_argument("--shell-cutoff", type=float, default=5.0,
                     help="historical unit: Angstrom")
    des.add_argument("--radius", type=float, default=1.5,
                     dest="cylinder_radius")
    des.add_argument("--radius-lat", type=float, default=1.0,
                     dest="adaptive_radius")
    des.add_argument("--half-width", type=float, default=1.0,
                     dest="core_half_width")
    des.add_argument("--zmax", type=float, default=3.0,
                     dest="desolvation_zmax")
    des.add_argument("--zbin", type=float, default=0.1,
                     dest="desolvation_zbin")
    des.add_argument("--min-phosphates", type=int, default=3)
    des.add_argument("--da-cutoff", type=float, default=3.5,
                     help="historical unit: Angstrom")
    des.add_argument("--angle-cutoff", type=float, default=150.0,
                     dest="hbond_angle_cutoff")
    des.add_argument("--acceptor-mode", choices=("chemical", "gromacs"),
                     default="chemical")
    des.add_argument("--min-h-charge", type=float, default=0.3,
                     dest="min_h_charge")

    xi = subparsers.add_parser(
        "xi", help="xi rev6-compatible flag profile using the new engine",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    _add_identity_and_selection(xi, water_hydrogen_default="*")
    _add_common_science(xi, begin=60.0, stride=10)
    _add_runtime(xi)
    xi.add_argument("--bulk-min", type=float, default=4.7)
    xi.add_argument("--nominal-core-label",
                    help="exact window label designated as the electrostatic core")
    xi.add_argument("--zmax", type=float, default=10.0,
                    dest="electrostatics_zmax")
    xi.add_argument("--zbin", type=float, default=0.1,
                    dest="electrostatics_zbin")
    xi.add_argument("--psi-ref-margin", type=float, default=0.5)
    xi.add_argument("--neutralize", choices=("counterions", "jellium", "none"),
                    default="counterions")
    xi.add_argument("--use-symmetrized-psi", action="store_true")
    xi.add_argument("--charged-atom-cutoff", type=float, default=0.5)
    xi.add_argument("--da-cutoff", type=float, default=0.35,
                    help="historical xi-rev6 unit: nm")
    xi.add_argument("--angle-cutoff", type=float, default=150.0,
                    dest="hbond_angle_cutoff")
    xi.add_argument("--salt-cutoff", type=float, default=0.35)
    xi.add_argument("--near-radius", type=float, default=1.5)
    xi.add_argument("--far-radius", type=float, default=3.0)
    xi.add_argument("--ion-slab", type=float, default=2.5)
    xi.add_argument("--crossover-lo", type=float, default=-0.5)
    xi.add_argument("--crossover-hi", type=float, default=2.5)
    xi.add_argument("--crossover-nsigma", type=float, default=1.0)

    diffusion = subparsers.add_parser(
        "diffusion", help="PACF/VACF diffusion from dense GROMACS pullx series",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    diffusion.add_argument("-l", "--list", required=True,
                           help="series list: pullx [label]")
    diffusion.add_argument("-o", "--out", required=True, help="output prefix")
    diffusion.add_argument("-b", "--begin", type=float, default=None,
                           help="inclusive start time in ns")
    diffusion.add_argument("-e", "--end", type=float, default=None,
                           help="inclusive end time in ns")
    diffusion.add_argument("--nblocks", type=int, default=4)
    diffusion.add_argument("--estimators", action="append", default=None,
                           help="pacf, vacf, or both; comma-separated/repeatable")
    _add_diffusion_options(diffusion)
    _add_runtime(diffusion)

    permeability = subparsers.add_parser(
        "permeability",
        help="post-process PMF and diffusion into resistance/permeability",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    permeability.add_argument("--pmf", required=True,
                              help="GROMACS WHAM PMF XVG")
    permeability.add_argument(
        "--pmf-bootstrap", default=None,
        help="WHAM bsProfs XVG; whole profiles retain spatial covariance")
    permeability.add_argument(
        "--pmf-histogram", default=None,
        help="GROMACS WHAM -hist XVG; required by support-clamp coverage")
    permeability.add_argument("--windows", required=True,
                              help="PeMIA <prefix>_windows.tsv")
    permeability.add_argument(
        "--diffusion-blocks", default=None,
        help="PeMIA <prefix>_diffusion_blocks.tsv for uncertainty")
    permeability.add_argument(
        "--metadata", default=None,
        help="PeMIA <prefix>_metadata.json for provenance/sensitivity cutoffs")
    permeability.add_argument("-o", "--out", required=True,
                              help="output prefix")
    permeability.add_argument(
        "--path", dest="path_mode", required=True,
        choices=("half", "symmetric-full", "full"),
        help="half/supplied full integrate once; symmetric-full doubles half resistance")
    permeability.add_argument("--estimators", action="append", default=None,
                              help="pacf, vacf, or both; comma-separated/repeatable")
    permeability.add_argument("--temperature-k", type=float, default=None,
                              help="otherwise inferred from the WHAM command header")
    permeability.add_argument("--energy-unit", choices=("auto", "kcal", "kj"),
                              default="auto")
    permeability.add_argument("--pmf-x-sign", choices=("auto", "as-is", "negate"),
                              default="auto")
    permeability.add_argument("--pmf-zero", choices=("bulk", "right", "left", "none"),
                              default="bulk")
    permeability.add_argument("--bulk-min", type=float, default=4.7,
                              dest="bulk_min_nm")
    permeability.add_argument("--xi-min", type=float, default=None,
                              dest="xi_min_nm")
    permeability.add_argument("--xi-max", type=float, default=None,
                              dest="xi_max_nm")
    permeability.add_argument("--interpolation", choices=("log-linear", "linear"),
                              default="log-linear")
    permeability.add_argument(
        "--coverage-policy",
        choices=("strict", "overlap", "snap", "support-clamp"),
        default="strict",
        help="endpoint rule; support-clamp retains PMF bins only with histogram support")
    permeability.add_argument(
        "--endpoint-tolerance-nm", type=float, default=0.001,
        help="largest numerical endpoint mismatch accepted by coverage-policy snap")
    permeability.add_argument(
        "--max-support-extension-nm", type=float, default=0.12,
        help="largest endpoint distance allowed for support-clamp")
    permeability.add_argument(
        "--min-histogram-relative-count", type=float, default=0.01,
        help="minimum combined count/max-bin count in every extended PMF bin")
    permeability.add_argument(
        "--min-histogram-contributors", type=int, default=1,
        help="minimum histogram columns with nonzero counts per extended PMF bin")
    permeability.add_argument("--max-diffusion-gap-nm", type=float, default=0.25)
    permeability.add_argument("--max-pmf-gap-nm", type=float, default=0.05)
    permeability.add_argument(
        "--pacf-sensitivity-cutoff", type=_cutoff, default=None,
        help="select a saved PACF cutoff (0 uses full lag). Requires PACF, "
             "--metadata and --diffusion-blocks")
    permeability.add_argument("--min-valid-blocks", type=int, default=None,
                              help="default: value in metadata, otherwise 2")
    permeability.add_argument("--confidence", type=float, default=0.95)
    permeability.add_argument("--qc-policy", choices=("warn", "strict", "ignore"),
                              default="warn")
    permeability.add_argument("--vacf-min-r2", type=float, default=0.5)
    permeability.add_argument("--plots", action=argparse.BooleanOptionalAction,
                              default=True)
    permeability.add_argument("--plot-formats", type=_plot_formats,
                              default=("png", "pdf"), metavar="png,pdf,svg")
    permeability.add_argument("--log-file", default=None,
                              help="default: <out>_permeability.log")
    permeability.add_argument("--log-level",
                              choices=("DEBUG", "INFO", "WARNING", "ERROR"),
                              default="INFO")
    permeability.add_argument("--overwrite", action="store_true")
    permeability.add_argument("-v", "--verbose", action="store_true")
    permeability.add_argument("--version", action="version",
                              version=f"%(prog)s {__version__}")

    acf = subparsers.add_parser(
        "acf-diagnostics",
        help="plot representative core/surface/solvent position ACFs",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    acf.add_argument("--windows", required=True,
                     help="PeMIA <prefix>_windows.tsv containing pullx paths")
    acf.add_argument("-o", "--out", required=True, help="output prefix")
    acf.add_argument("--pmf", default=None,
                     help="optional WHAM PMF used to locate the surface minimum")
    acf.add_argument(
        "--path-root", default=None,
        help="base directory for relative pullx paths in the windows table")
    acf.add_argument("-b", "--begin", type=float, default=None,
                     help="inclusive selected start time in ns")
    acf.add_argument("-e", "--end", type=float, default=None,
                     help="inclusive selected end time in ns")
    acf.add_argument("--nblocks", type=int, default=4,
                     help="non-overlapping diagnostic blocks")
    acf.add_argument("--full-max-lag-ps", type=float, default=5000.0,
                     help="long lag used only for the full-series diagnostic")
    acf.add_argument("--block-max-lag-ps", type=float, default=2000.0,
                     help="lag for each non-overlapping block")
    acf.add_argument("--pacf-cutoff", type=float, default=0.01)
    acf.add_argument("--core-xi", type=float, default=0.0,
                     dest="core_xi_nm")
    acf.add_argument(
        "--surface-xi", type=float, default=None, dest="surface_xi_nm",
        help="surface target; default is PMF global minimum, or 2 nm without PMF")
    acf.add_argument("--solvent-xi", type=float, default=5.0,
                     dest="solvent_xi_nm")
    acf.add_argument(
        "--core-window", default=None, dest="core_window_label",
        help="exact windows-table label for the core (overrides nearest-xi selection)")
    acf.add_argument(
        "--surface-window", default=None, dest="surface_window_label",
        help="exact windows-table label for the surface")
    acf.add_argument(
        "--solvent-window", default=None, dest="solvent_window_label",
        help="exact windows-table label for the solvent")
    acf.add_argument("--pmf-x-sign", choices=("auto", "as-is", "negate"),
                     default="auto")
    acf.add_argument("--plot-points", type=int, default=2500,
                     help="maximum saved points per full or block curve")
    acf.add_argument("--plots", action=argparse.BooleanOptionalAction,
                     default=True)
    acf.add_argument(
        "--plot-full-series", action="store_true",
        help="also draw the long full-series curve; block-only plots are default")
    acf.add_argument(
        "--plot-window-labels", action="store_true",
        help="show umbrella labels in figure titles; xi-only titles are default")
    acf.add_argument("--plot-formats", type=_plot_formats,
                     default=("png", "pdf"), metavar="png,pdf,svg")
    acf.add_argument("--pull-column", type=int, default=2)
    acf.add_argument("--series-format",
                     choices=("gromacs", "general", "charmm", "namd"),
                     default="gromacs")
    acf.add_argument("--coordinate-scale-to-nm", type=float, default=None)
    acf.add_argument("--series-time-origin-ps", type=float, default=0.0)
    acf.add_argument("--sample-dt-fs", type=float, default=None)
    acf.add_argument("--dt-relative-tolerance", type=float, default=1.0e-6)
    acf.add_argument("--allow-skipped-lines", action="store_true")
    acf.add_argument("--max-coordinate-jump-nm", type=float, default=0.5)
    acf.add_argument("--disable-jump-check", action="store_true")
    acf.add_argument("--stationarity-segments", type=int, default=10)
    acf.add_argument("--stationarity-threshold-sigma", type=float, default=1.0)
    acf.add_argument("--tail-threshold", type=float, default=0.02)
    acf.add_argument("--diffusion-mode",
                     choices=("corrected", "python-legacy", "cpp-legacy"),
                     default="corrected")
    acf.add_argument("--block-boundaries",
                     choices=("auto", "half-open", "inclusive-legacy"),
                     default="half-open")
    acf.add_argument("--correlation-method", choices=("fft", "direct"),
                     default="fft")
    acf.add_argument("--backend", choices=("auto", "cpu", "gpu"),
                     default="auto", dest="correlation_backend")
    acf.add_argument("--allow-cpu-fallback", action="store_true")
    acf.add_argument("--gpu-device", type=int, default=0)
    acf.add_argument("--fft-workers", type=_workers, default=1,
                     metavar="N|auto")
    acf.add_argument("--fft-chunk-samples", type=int, default=None)
    acf.add_argument("--memory-limit-mib", type=int, default=2048)
    acf.add_argument("--direct-max-operations", type=int, default=50_000_000)
    acf.add_argument("--log-file", default=None,
                     help="default: <out>_acf_diagnostics.log")
    acf.add_argument("--log-level",
                     choices=("DEBUG", "INFO", "WARNING", "ERROR"),
                     default="INFO")
    acf.add_argument("--overwrite", action="store_true")
    acf.add_argument("-v", "--verbose", action="store_true")
    acf.add_argument("--version", action="version",
                     version=f"%(prog)s {__version__}")

    listing = subparsers.add_parser("list-analyses", help="show feature names and aliases")
    listing.set_defaults(_list_only=True)
    return parser


def _diffusion_names(values) -> tuple[str, ...]:
    tokens = []
    for value in values or ("both",):
        tokens.extend(item.strip().lower() for item in value.split(",") if item.strip())
    mapping = {
        "pacf": ("diffusion-pacf",), "vacf": ("diffusion-vacf",),
        "both": ("diffusion-pacf", "diffusion-vacf"),
        "diffusion-pacf": ("diffusion-pacf",),
        "diffusion-vacf": ("diffusion-vacf",),
    }
    unknown = sorted(set(tokens) - set(mapping))
    if unknown:
        raise ValueError("unknown diffusion estimators: " + ", ".join(unknown))
    requested = {name for token in tokens for name in mapping[token]}
    return tuple(name for name in ("diffusion-pacf", "diffusion-vacf")
                 if name in requested)


def _permeability_names(values) -> tuple[str, ...]:
    return tuple(name.removeprefix("diffusion-") for name in _diffusion_names(values))


def _set_diffusion_config(config: AnalysisConfig, args) -> None:
    for name in (
            "pull_column", "series_format", "coordinate_scale_to_nm",
            "series_time_origin_ps", "sample_dt_fs", "dt_relative_tolerance", "max_lag_ps",
            "pacf_cutoff", "sensitivity_cutoffs", "diffusion_mode",
            "block_boundaries", "correlation_method", "correlation_backend",
            "allow_cpu_fallback", "gpu_device", "fft_workers",
            "fft_chunk_samples", "memory_limit_mib", "direct_max_operations",
            "stationarity_segments", "stationarity_threshold_sigma",
            "tail_threshold", "min_valid_blocks",
            "compute_full_series", "save_correlation_curves", "save_ds_curves",
            "require_all_estimators", "spring_k_kj_mol_nm2", "mass_amu",
            "temperature_K", "ds_s_start", "ds_s_end", "ds_s_increment",
            "ds_root_scan_points", "ds_fit_points"):
        setattr(config, name, getattr(args, name))
    config.strict_series = not args.allow_skipped_lines
    config.max_coordinate_jump_nm = (
        None if args.disable_jump_check else args.max_coordinate_jump_nm)


def _config_from_args(args) -> AnalysisConfig:
    command = args.command
    analyses = (tuple(args.analyses or ("all",)) if command == "run" else
                ("desolvation",) if command == "desolvation" else
                ("xi",) if command == "xi" else _diffusion_names(args.estimators))
    values = vars(args)
    if command == "diffusion":
        config = AnalysisConfig(
            peptide="", out=args.out, analyses=analyses,
            begin_ns=args.begin, end_ns=args.end, stride=1,
            nblocks=args.nblocks, workers=args.workers,
            start_method=args.start_method,
            progress_interval=args.progress_interval,
            log_level="DEBUG" if args.verbose else args.log_level,
            log_file=args.log_file, per_window=args.per_window,
            table_decimals=args.table_decimals, dry_run=args.dry_run,
            fail_fast=not args.keep_going)
        _set_diffusion_config(config, args)
        return config
    config = AnalysisConfig(
        peptide=args.peptide, out=args.out, analyses=analyses,
        membrane=args.membrane, water=args.water,
        water_oxygen=args.water_oxygen, water_hydrogen=args.water_hydrogen,
        phosphate=args.phosphate, carbonyl_o=args.carbonyl_o,
        cation=args.cation, anion=args.anion,
        chol_resname=args.chol_resname, chol_ref=args.chol_ref,
        begin_ns=args.begin, end_ns=args.end, stride=args.stride,
        nblocks=args.nblocks, proximal_sign=args.proximal_sign,
        proximal_check_min_xi=args.proximal_check_min_xi,
        xi_box_margin=args.xi_box_margin,
        workers=args.workers, start_method=args.start_method,
        progress_interval=args.progress_interval,
        log_level="DEBUG" if args.verbose else args.log_level,
        log_file=args.log_file, per_window=args.per_window,
        table_decimals=args.table_decimals, dry_run=args.dry_run,
        fail_fast=not args.keep_going)
    if command in ("run", "xi"):
        config.nominal_core_label = args.nominal_core_label
    if command == "run":
        names = (
            "hbond_da_cutoff", "hbond_angle_cutoff", "acceptor_mode",
            "min_h_charge", "shell_cutoff", "cylinder_radius",
            "adaptive_radius", "core_half_width", "desolvation_zmax",
            "desolvation_zbin", "min_phosphates", "electrostatics_zmax",
            "electrostatics_zbin", "psi_ref_margin", "neutralize",
            "use_symmetrized_psi", "charged_atom_cutoff", "bulk_min",
            "salt_cutoff", "near_radius", "far_radius", "ion_slab",
            "crossover_lo", "crossover_hi", "crossover_nsigma")
        for name in names:
            setattr(config, name, values[name])
        _set_diffusion_config(config, args)
    elif command == "desolvation":
        config.shell_cutoff = args.shell_cutoff / 10.0
        config.hbond_da_cutoff = args.da_cutoff / 10.0
        for name in ("cylinder_radius", "adaptive_radius", "core_half_width",
                     "desolvation_zmax", "desolvation_zbin", "min_phosphates",
                     "hbond_angle_cutoff", "acceptor_mode", "min_h_charge"):
            setattr(config, name, values[name])
    else:
        config.hbond_da_cutoff = args.da_cutoff
        # xi rev6 admitted every topology-bonded polar hydrogen; unlike rev2,
        # it had no partial-charge filter flag.
        config.min_h_charge = None
        for name in ("bulk_min", "electrostatics_zmax", "electrostatics_zbin",
                     "psi_ref_margin", "neutralize", "use_symmetrized_psi",
                     "charged_atom_cutoff", "hbond_angle_cutoff", "salt_cutoff",
                     "near_radius", "far_radius", "ion_slab", "crossover_lo",
                     "crossover_hi", "crossover_nsigma"):
            setattr(config, name, values[name])
    return config


def _existing_outputs(prefix: str) -> list[Path]:
    path = Path(prefix)
    parent = path.parent if str(path.parent) else Path(".")
    return sorted(item for item in parent.glob(path.name + "_*")
                  if item.is_file()
                  and not item.name.endswith((
                      "_run.log", "_permeability.log", "_acf_diagnostics.log")))


def _print_analyses() -> None:
    print("Features:")
    for name, definition in DEFINITIONS.items():
        dependency = (" [depends on " + ", ".join(definition.dependencies) + "]"
                      if definition.dependencies else "")
        print(f"  {name:<16s} {definition.description}{dependency}")
    print("Aliases:")
    for name, members in ALIASES.items():
        print(f"  {name:<16s} {','.join(members)}")


def main(argv=None) -> int:
    requested = list(sys.argv[1:] if argv is None else argv)
    parser = build_parser()
    args = parser.parse_args(requested)
    if getattr(args, "_list_only", False):
        _print_analyses()
        return 0
    logger = None
    try:
        if args.command == "acf-diagnostics":
            from .acf_diagnostics.outputs import write_acf_diagnostic_outputs
            from .acf_diagnostics.types import ACFDiagnosticConfig
            from .acf_diagnostics.workflow import run_acf_diagnostics

            log_file = args.log_file or f"{args.out}_acf_diagnostics.log"
            if not args.overwrite:
                existing = _existing_outputs(args.out)
                if existing:
                    parser.error(
                        "ACF diagnostic outputs already exist; use a new --out "
                        "prefix or --overwrite: "
                        + ", ".join(str(path) for path in existing[:5]))
            logger = configure_logging(
                "DEBUG" if args.verbose else args.log_level, log_file)
            logger.info("command=%s", shlex.join(
                [sys.executable, "-m", "pemia", *requested]))
            acf_config = ACFDiagnosticConfig(
                windows_path=Path(args.windows),
                output_prefix=Path(args.out),
                pmf_path=Path(args.pmf) if args.pmf else None,
                path_root=Path(args.path_root) if args.path_root else None,
                begin_ns=args.begin,
                end_ns=args.end,
                nblocks=args.nblocks,
                full_max_lag_ps=args.full_max_lag_ps,
                block_max_lag_ps=args.block_max_lag_ps,
                pacf_cutoff=args.pacf_cutoff,
                core_xi_nm=args.core_xi_nm,
                surface_xi_nm=args.surface_xi_nm,
                solvent_xi_nm=args.solvent_xi_nm,
                core_window_label=args.core_window_label,
                surface_window_label=args.surface_window_label,
                solvent_window_label=args.solvent_window_label,
                pmf_x_sign=args.pmf_x_sign,
                plot_points=args.plot_points,
                plot_formats=args.plot_formats,
                make_plots=args.plots,
                plot_full_series=args.plot_full_series,
                plot_window_labels=args.plot_window_labels,
                pull_column=args.pull_column,
                series_format=args.series_format,
                coordinate_scale_to_nm=args.coordinate_scale_to_nm,
                series_time_origin_ps=args.series_time_origin_ps,
                sample_dt_fs=args.sample_dt_fs,
                dt_relative_tolerance=args.dt_relative_tolerance,
                strict_series=not args.allow_skipped_lines,
                max_coordinate_jump_nm=(
                    None if args.disable_jump_check
                    else args.max_coordinate_jump_nm),
                stationarity_segments=args.stationarity_segments,
                stationarity_threshold_sigma=args.stationarity_threshold_sigma,
                tail_threshold=args.tail_threshold,
                diffusion_mode=args.diffusion_mode,
                block_boundaries=args.block_boundaries,
                correlation_method=args.correlation_method,
                correlation_backend=args.correlation_backend,
                allow_cpu_fallback=args.allow_cpu_fallback,
                gpu_device=args.gpu_device,
                fft_workers=args.fft_workers,
                fft_chunk_samples=args.fft_chunk_samples,
                memory_limit_mib=args.memory_limit_mib,
                direct_max_operations=args.direct_max_operations)
            logger.info(
                "PeMIA suite %s ACF diagnostics nblocks=%d full_lag=%.6g ps "
                "block_lag=%.6g ps backend=%s fft_workers=%d",
                __version__, acf_config.nblocks,
                acf_config.full_max_lag_ps, acf_config.block_max_lag_ps,
                acf_config.correlation_backend, acf_config.fft_workers)
            if (acf_config.fft_workers > (os.cpu_count() or 1)
                    and acf_config.correlation_backend != "gpu"):
                logger.warning(
                    "fft-workers=%d exceeds detected CPUs=%d",
                    acf_config.fft_workers, os.cpu_count() or 1)
            acf_run = run_acf_diagnostics(acf_config, logger)
            paths = write_acf_diagnostic_outputs(
                acf_run, requested, log_file)
            logger.info("wrote %d ACF diagnostic artifacts with prefix %s",
                        len(paths), args.out)
            return 0
        if args.command == "permeability":
            from .permeability.outputs import write_permeability_outputs
            from .permeability.types import PermeabilityConfig
            from .permeability.workflow import run_permeability

            log_file = args.log_file or f"{args.out}_permeability.log"
            if not args.overwrite:
                existing = _existing_outputs(args.out)
                if existing:
                    parser.error(
                        "permeability outputs already exist; use a new --out prefix "
                        "or --overwrite: "
                        + ", ".join(str(path) for path in existing[:5]))
            logger = configure_logging(
                "DEBUG" if args.verbose else args.log_level, log_file)
            logger.info("command=%s", shlex.join(
                [sys.executable, "-m", "pemia", *requested]))
            permeability_config = PermeabilityConfig(
                pmf_path=Path(args.pmf),
                pmf_bootstrap_path=(Path(args.pmf_bootstrap)
                                    if args.pmf_bootstrap else None),
                pmf_histogram_path=(Path(args.pmf_histogram)
                                    if args.pmf_histogram else None),
                windows_path=Path(args.windows),
                diffusion_blocks_path=(Path(args.diffusion_blocks)
                                       if args.diffusion_blocks else None),
                metadata_path=Path(args.metadata) if args.metadata else None,
                output_prefix=Path(args.out),
                path_mode=args.path_mode,
                estimators=_permeability_names(args.estimators),
                temperature_K=args.temperature_k,
                energy_unit=args.energy_unit,
                pmf_x_sign=args.pmf_x_sign,
                pmf_zero=args.pmf_zero,
                bulk_min_nm=args.bulk_min_nm,
                interpolation=args.interpolation,
                coverage_policy=args.coverage_policy,
                endpoint_tolerance_nm=args.endpoint_tolerance_nm,
                max_support_extension_nm=args.max_support_extension_nm,
                min_histogram_relative_count=args.min_histogram_relative_count,
                min_histogram_contributors=args.min_histogram_contributors,
                xi_min_nm=args.xi_min_nm,
                xi_max_nm=args.xi_max_nm,
                max_diffusion_gap_nm=args.max_diffusion_gap_nm,
                max_pmf_gap_nm=args.max_pmf_gap_nm,
                pacf_sensitivity_cutoff=args.pacf_sensitivity_cutoff,
                min_valid_blocks=args.min_valid_blocks,
                confidence=args.confidence,
                qc_policy=args.qc_policy,
                vacf_min_r2=args.vacf_min_r2)
            permeability_run = run_permeability(permeability_config, logger)
            paths = write_permeability_outputs(
                permeability_run, requested, args.plot_formats, args.plots,
                log_file)
            logger.info("wrote %d permeability artifacts with prefix %s",
                        len(paths), args.out)
            return 0
        config = _config_from_args(args)
        selected = validate_config(config)
        _, diffusion_selected = split_analysis_stages(selected)
        if args.command == "diffusion":
            windows = read_series_window_list(args.list)
        else:
            windows = read_window_list(args.list)
            if diffusion_selected:
                if not args.pullx_list:
                    parser.error(
                        "combined trajectory+diffusion runs require --pullx-list "
                        "with '<pullx> <matching-label>' rows")
                windows = attach_pullx_list(windows, args.pullx_list)
        if (config.nominal_core_label is not None and
                config.nominal_core_label not in {w.label for w in windows}):
            parser.error(f"nominal core label {config.nominal_core_label!r} is absent from --list")
        if config.workers > len(windows):
            config = replace(config, workers=len(windows))
        log_file = args.log_file or (
            f"{args.out}_dry_run.log" if args.dry_run else f"{args.out}_run.log")
        config.log_file = log_file
        if not args.overwrite:
            existing = _existing_outputs(args.out)
            if existing and not args.dry_run:
                parser.error(
                    "final outputs already exist; use a new --out prefix or --overwrite: "
                    + ", ".join(str(path) for path in existing[:5]))
        logger = configure_logging(config.log_level, log_file)
        logger.info("command=%s", shlex.join(
            [sys.executable, "-m", "pemia", *requested]))
        logger.info("PeMIA suite %s selected=%s windows=%d workers=%d start=%s",
                    __version__, ",".join(selected), len(windows),
                    config.workers, config.start_method)
        if diffusion_selected:
            logger.info(
                "dense-series mode=%s backend=%s fft_workers=%d max_lag=%.6g ps "
                "memory_limit=%d MiB strict=%s",
                config.diffusion_mode, config.correlation_backend,
                config.fft_workers, config.max_lag_ps,
                config.memory_limit_mib, config.strict_series)
            allocated = os.cpu_count() or 1
            if config.workers * config.fft_workers > allocated:
                logger.warning(
                    "workers*fft_workers=%d exceeds detected CPUs=%d; oversubscription likely",
                    config.workers * config.fft_workers, allocated)
            if config.correlation_backend == "gpu" and config.workers > 1:
                logger.warning(
                    "%d window workers target GPU device %d; use one worker per device/job "
                    "unless contention is intentional", config.workers, config.gpu_device)
        logger.debug("normalized_config=%s", json.dumps(
            config.to_dict(), sort_keys=True, separators=(",", ":")))
        if config.neutralize == "none" and "electrostatics" in selected:
            logger.warning("neutralize=none produces diagnostic, non-tabulation electrostatics")
        if args.dry_run:
            report = inspect_window(windows[0], config, selected)
            print(json.dumps(report, indent=2, sort_keys=True))
            if report["ready"]:
                logger.info("dry run passed for %s", windows[0].label)
                return 0
            logger.error("dry run found %d issue(s) for %s",
                         len(report["issues"]), windows[0].label)
            return 2
        checkpoint_dir = None if args.no_checkpoints else (
            args.checkpoint_dir or f"{args.out}_checkpoints")
        if args.resume and checkpoint_dir is None:
            parser.error("--resume cannot be combined with --no-checkpoints")
        results, failures = run_windows(
            windows, config, selected, logger,
            checkpoint_dir=checkpoint_dir, resume=args.resume)
        checked = (validate_proximal_sign(
            results, config.proximal_sign, config.proximal_check_min_xi)
            if results and requires_proximal_validation(selected) else 0)
        paths = write_outputs(
            args.out, results, config, selected, requested,
            failures, checked)
        logger.info("wrote %d output artifacts with prefix %s", len(paths), args.out)
        partial = [result.label for result in results
                   if result.diagnostics.get("diffusion_partial")]
        if partial:
            logger.warning(
                "%d windows contain partial diffusion estimates (%s); see block table/metadata",
                len(partial), ",".join(partial))
        if failures:
            logger.error("%d windows failed; see %s", len(failures), paths.get("failures"))
            return 2
        estimator_failed = [result.label for result in results
                            if result.diagnostics.get("diffusion_status") == "failed"]
        if estimator_failed:
            logger.error(
                "all requested diffusion block estimates failed for: %s",
                ",".join(estimator_failed))
            return 2
        return 0
    except (PeMIAError, ValueError, RuntimeError, OSError) as exc:
        if logger is not None:
            logger.error("run aborted: %s", exc)
        parser.error(str(exc))
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
