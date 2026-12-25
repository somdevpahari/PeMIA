"""Central coupled-option validation for every CLI profile."""

from __future__ import annotations

import math
import multiprocessing as mp

from .errors import ConfigurationError
from .models import AnalysisConfig
from .registry import DIFFUSION_ANALYSES, resolve_analyses, split_analysis_stages


def requires_proximal_validation(selected_analyses) -> bool:
    """Return whether any selected feature assigns proximal/distal leaflets."""
    return bool({"desolvation", "demixing"} & set(selected_analyses))


def validate_config(config: AnalysisConfig) -> tuple[str, ...]:
    """Validate once before any worker opens a topology or trajectory."""
    errors = []
    selected = resolve_analyses(config.analyses)
    active = set(selected)
    if config.nominal_core_label is not None:
        if "electrostatics" not in active:
            errors.append("--nominal-core-label requires electrostatics")
        if not isinstance(config.nominal_core_label, str) or not config.nominal_core_label.strip():
            errors.append("--nominal-core-label must be non-empty")
    trajectory_selected, diffusion_selected = split_analysis_stages(selected)
    if not isinstance(config.out, str) or not config.out.strip():
        errors.append("--out must be a non-empty prefix")
    if trajectory_selected and (
            not isinstance(config.peptide, str) or not config.peptide.strip()):
        errors.append("--peptide must be a non-empty explicit selection")
    required_strings = {"--membrane": config.membrane} if trajectory_selected else {}
    if active & {"hbonds-water", "hbonds"}:
        required_strings.update({
            "--water": config.water,
            "--water-oxygen": config.water_oxygen,
            "--water-hydrogen": config.water_hydrogen,
        })
    if active & {"desolvation", "hbonds", "coordination", "demixing"}:
        required_strings["--phosphate"] = config.phosphate
    if "hbonds" in active:
        required_strings["--carbonyl-o"] = config.carbonyl_o
    if active & {"electrostatics", "ions"}:
        required_strings.update({"--cation": config.cation,
                                 "--anion": config.anion})
    if "demixing" in active:
        required_strings.update({"--chol-resname": config.chol_resname,
                                 "--chol-ref": config.chol_ref})
    for flag, value in required_strings.items():
        if not isinstance(value, str) or not value.strip():
            errors.append(f"{flag} must be non-empty")
    if config.stride < 1:
        errors.append("--stride must be >= 1")
    if config.nblocks < 2:
        errors.append("--nblocks must be >= 2")
    if config.workers < 1:
        errors.append("--workers must be >= 1 after resolving 'auto'")
    if config.start_method not in ("spawn", "forkserver", "fork"):
        errors.append("--start-method must be spawn, forkserver, or fork")
    elif config.workers > 1 and config.start_method not in mp.get_all_start_methods():
        errors.append(
            f"--start-method {config.start_method!r} is unavailable on this platform")
    if config.log_level not in ("DEBUG", "INFO", "WARNING", "ERROR"):
        errors.append("--log-level must be DEBUG, INFO, WARNING, or ERROR")
    if requires_proximal_validation(selected) and config.proximal_sign not in (-1, 1):
        errors.append("--proximal-sign must be -1 or +1")
    if "desolvation" in active and config.min_phosphates < 1:
        errors.append("--min-phosphates must be >= 1")
    if not 0 <= config.table_decimals <= 10:
        errors.append("--table-decimals must be between 0 and 10")
    if not math.isfinite(config.progress_interval) or config.progress_interval <= 0:
        errors.append("--progress-every must be finite and > 0")
    for flag, value in (("--begin", config.begin_ns), ("--end", config.end_ns)):
        if value is not None and not math.isfinite(value):
            errors.append(f"{flag} must be finite when supplied")
    if config.begin_ns is not None and config.end_ns is not None and \
            config.end_ns < config.begin_ns:
        errors.append("--end must be >= --begin")
    positive = {}
    if requires_proximal_validation(selected):
        positive["--proximal-check-min-xi"] = config.proximal_check_min_xi
    if active & {"hbonds-water", "hbonds"}:
        positive["--hbond-da-cutoff-nm"] = config.hbond_da_cutoff
    if "desolvation" in active:
        positive.update({
            "--shell-cutoff-nm": config.shell_cutoff,
            "--radius": config.cylinder_radius,
            "--adaptive-radius": config.adaptive_radius,
            "--core-half-width": config.core_half_width,
            "--desolvation-zmax": config.desolvation_zmax,
            "--desolvation-zbin": config.desolvation_zbin,
        })
    if "electrostatics" in active:
        positive.update({
            "--electrostatics-zmax": config.electrostatics_zmax,
            "--electrostatics-zbin": config.electrostatics_zbin,
            "--psi-ref-margin": config.psi_ref_margin,
            "--bulk-min": config.bulk_min,
        })
    if "coordination" in active:
        positive["--salt-cutoff"] = config.salt_cutoff
    if active & {"ions", "demixing"}:
        positive.update({"--near-radius": config.near_radius,
                         "--far-radius": config.far_radius})
    if "ions" in active:
        positive["--ion-slab"] = config.ion_slab
    for flag, value in positive.items():
        if not math.isfinite(value) or value <= 0:
            errors.append(f"{flag} must be finite and positive")
    if not math.isfinite(config.xi_box_margin) or config.xi_box_margin < 0:
        errors.append("--xi-box-margin must be finite and >= 0")
    if active & {"hbonds-water", "hbonds"}:
        if not math.isfinite(config.hbond_angle_cutoff) or \
                not 0 < config.hbond_angle_cutoff <= 180:
            errors.append("--angle-cutoff must lie in (0, 180]")
        if config.acceptor_mode not in ("chemical", "gromacs"):
            errors.append("--acceptor-mode must be chemical or gromacs")
        if config.min_h_charge is not None and not math.isfinite(config.min_h_charge):
            errors.append("--min-h-charge must be finite")
    if active & {"ions", "demixing"} and config.far_radius <= config.near_radius:
        errors.append("--far-radius must exceed --near-radius")
    if "desolvation" in active and config.desolvation_zmax <= config.core_half_width:
        errors.append("--desolvation-zmax must exceed --core-half-width")
    if "electrostatics" in active:
        if config.psi_ref_margin >= config.electrostatics_zmax:
            errors.append("--psi-ref-margin must be smaller than --electrostatics-zmax")
        if config.neutralize not in ("counterions", "jellium", "none"):
            errors.append("--neutralize must be counterions, jellium, or none")
        if not math.isfinite(config.charged_atom_cutoff) or \
                config.charged_atom_cutoff < 0:
            errors.append("--charged-atom-cutoff must be finite and >= 0")
    if "hbonds" in active:
        if not (math.isfinite(config.crossover_lo)
                and math.isfinite(config.crossover_hi)):
            errors.append("--crossover-lo/--crossover-hi must be finite")
        elif config.crossover_hi <= config.crossover_lo:
            errors.append("--crossover-hi must exceed --crossover-lo")
        if config.crossover_nsigma < 0 or not math.isfinite(config.crossover_nsigma):
            errors.append("--crossover-nsigma must be finite and >= 0")
    if diffusion_selected:
        if config.series_format not in ("gromacs", "general", "charmm", "namd"):
            errors.append("--series-format must be gromacs, general, charmm, or namd")
        minimum_column = 2 if config.series_format == "gromacs" else 1
        if not isinstance(config.pull_column, int) or config.pull_column < minimum_column:
            errors.append(
                f"--pull-column must be an integer >= {minimum_column} for "
                f"{config.series_format} input")
        if config.series_format != "gromacs":
            if config.sample_dt_fs is None:
                errors.append("non-GROMACS input requires explicit --sample-dt-fs")
            if config.coordinate_scale_to_nm is None or \
                    not math.isfinite(config.coordinate_scale_to_nm) or \
                    config.coordinate_scale_to_nm <= 0:
                errors.append(
                    "non-GROMACS input requires positive --coordinate-scale-to-nm")
        if not math.isfinite(config.series_time_origin_ps):
            errors.append("--series-time-origin-ps must be finite")
        if config.sample_dt_fs is not None and (
                not math.isfinite(config.sample_dt_fs) or config.sample_dt_fs <= 0):
            errors.append("--sample-dt-fs must be finite and positive")
        if not math.isfinite(config.dt_relative_tolerance) or \
                config.dt_relative_tolerance <= 0:
            errors.append("--dt-relative-tolerance must be finite and positive")
        if not math.isfinite(config.max_lag_ps) or config.max_lag_ps <= 0:
            errors.append("--max-lag-ps must be finite and positive")
        if not math.isfinite(config.pacf_cutoff) or \
                not 0 <= config.pacf_cutoff < 1:
            errors.append("--pacf-cutoff must lie in [0, 1)")
        if (not config.sensitivity_cutoffs or any(
                not math.isfinite(value) or not 0 <= value < 1
                for value in config.sensitivity_cutoffs)):
            errors.append("--sensitivity-cutoffs must contain values in [0, 1)")
        elif len({float(f"{value:g}") for value in config.sensitivity_cutoffs}) != len(
                config.sensitivity_cutoffs):
            errors.append("--sensitivity-cutoffs must have distinct stored keys "
                          "at six significant digits")
        if config.diffusion_mode not in ("corrected", "python-legacy", "cpp-legacy"):
            errors.append("--diffusion-mode must be corrected, python-legacy, or cpp-legacy")
        if config.block_boundaries not in ("auto", "half-open", "inclusive-legacy"):
            errors.append("--block-boundaries must be auto, half-open, or inclusive-legacy")
        if config.correlation_method not in ("fft", "direct"):
            errors.append("--correlation-method must be fft or direct")
        if config.correlation_backend not in ("auto", "cpu", "gpu"):
            errors.append("--backend must be auto, cpu, or gpu")
        if config.diffusion_mode != "corrected" and \
                config.correlation_backend == "gpu":
            errors.append(
                "legacy compatibility modes require CPU correlation; use corrected mode for GPU")
        if config.correlation_method == "direct" and \
                config.correlation_backend == "gpu":
            errors.append("direct correlation is CPU-only; choose --backend cpu or auto")
        if config.diffusion_mode != "corrected" and \
                config.fft_chunk_samples is not None:
            errors.append(
                "legacy compatibility modes do not permit chunked FFT summation")
        if config.gpu_device < 0:
            errors.append("--gpu-device must be >= 0")
        if config.fft_workers < 1:
            errors.append("--fft-workers must be >= 1")
        if config.fft_chunk_samples is not None and config.fft_chunk_samples < 1:
            errors.append("--fft-chunk-samples must be >= 1")
        if config.memory_limit_mib < 64:
            errors.append("--memory-limit-mib must be >= 64")
        if config.direct_max_operations < 1:
            errors.append("--direct-max-operations must be >= 1")
        if config.max_coordinate_jump_nm is not None and (
                not math.isfinite(config.max_coordinate_jump_nm)
                or config.max_coordinate_jump_nm <= 0):
            errors.append("--max-coordinate-jump-nm must be finite and positive")
        if config.stationarity_segments < 2:
            errors.append("--stationarity-segments must be >= 2")
        if not math.isfinite(config.stationarity_threshold_sigma) or \
                config.stationarity_threshold_sigma <= 0:
            errors.append("--stationarity-threshold-sigma must be finite and positive")
        if not math.isfinite(config.tail_threshold) or config.tail_threshold <= 0:
            errors.append("--tail-threshold must be finite and positive")
        if not 2 <= config.min_valid_blocks <= config.nblocks:
            errors.append("--min-valid-blocks must lie between 2 and nblocks")
        if (config.save_correlation_curves or config.save_ds_curves) and \
                not config.compute_full_series:
            errors.append(
                "--save-correlation-curves/--save-ds-curves require --full-series")
        if config.save_ds_curves and "diffusion-vacf" not in active:
            errors.append("--save-ds-curves requires the VACF estimator")
        if not math.isfinite(config.spring_k_kj_mol_nm2) or \
                config.spring_k_kj_mol_nm2 < 0:
            errors.append("--spring-k-kj-mol-nm2 must be finite and >= 0")
        if config.spring_k_kj_mol_nm2 > 0:
            if config.mass_amu is None or not math.isfinite(config.mass_amu) or \
                    config.mass_amu <= 0:
                errors.append("positive spring override requires --mass-amu > 0")
            if config.temperature_K is None or not math.isfinite(config.temperature_K) or \
                    config.temperature_K <= 0:
                errors.append("positive spring override requires --temperature-k > 0")
        if not math.isfinite(config.ds_s_start) or config.ds_s_start <= 0:
            errors.append("--ds-s-start must be finite and positive")
        effective_end = (config.ds_s_end if config.ds_s_end is not None else
                         (1.0 if config.diffusion_mode == "cpp-legacy" else 10.0))
        if not math.isfinite(effective_end) or effective_end <= config.ds_s_start:
            errors.append("--ds-s-end must exceed --ds-s-start")
        if not math.isfinite(config.ds_s_increment) or config.ds_s_increment <= 0:
            errors.append("--ds-s-increment must be finite and positive")
        if config.ds_root_scan_points < 16:
            errors.append("--ds-root-scan-points must be >= 16")
        if config.ds_fit_points < 32:
            errors.append("--ds-fit-points must be >= 32")
    if errors:
        raise ConfigurationError("; ".join(errors))
    return selected


def validate_proximal_sign(results, proximal_sign: int,
                           check_min_xi: float) -> int:
    """Self-certify the declared approach side using measured outer windows."""
    outer = [result for result in results if abs(float(result.xi)) >= check_min_xi]
    if not outer:
        maximum = max((abs(float(result.xi)) for result in results), default=float("nan"))
        raise ConfigurationError(
            f"no window reaches |xi| >= {check_min_xi:g} nm (maximum "
            f"{maximum:.4f} nm); --proximal-sign cannot be validated")
    wrong = [result for result in outer if proximal_sign * float(result.xi) <= 0]
    if wrong:
        detail = ", ".join(f"{result.label}:{result.xi:+.4f}" for result in wrong)
        raise ConfigurationError(
            f"--proximal-sign {proximal_sign:+d} disagrees with {detail}")
    return len(outer)
