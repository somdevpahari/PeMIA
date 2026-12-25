"""Serializable configuration and result models used across processes."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np


@dataclass(frozen=True, slots=True)
class WindowSpec:
    """One independent umbrella window with trajectory data, pullx data, or both."""

    topology: str | None
    trajectory: str | None
    label: str
    pullx: str | None = None

    @property
    def has_trajectory(self) -> bool:
        return bool(self.topology and self.trajectory)

    @property
    def has_pullx(self) -> bool:
        return bool(self.pullx)

    def source_paths(self) -> tuple[Path, ...]:
        return tuple(Path(value) for value in
                     (self.topology, self.trajectory, self.pullx) if value)


@dataclass(slots=True)
class AnalysisConfig:
    """Unit-normalized configuration for the combined engine.

    Distances are in nm unless a field ends in ``_angstrom``.  The legacy
    subcommands convert their historical units before creating this object.
    """

    peptide: str
    out: str
    analyses: tuple[str, ...] = ("all",)

    membrane: str = "resname POPC POPE POPG PVCL2 PAICL2 CHL1"
    water: str = "resname TIP3 SOL"
    water_oxygen: str = "OH2 OW O"
    water_hydrogen: str = "H1 H2 HW1 HW2"
    phosphate: str = "name P P1 P3"
    carbonyl_o: str = "name O22 O32"
    cation: str = "resname SOD NA NA+ and name SOD NA NA+"
    anion: str = "resname CLA CL CL- and name CLA CL CL-"
    chol_resname: str = "CHL1"
    chol_ref: str = "name O3"

    begin_ns: float | None = None
    end_ns: float | None = None
    stride: int = 1
    nblocks: int = 5
    proximal_sign: int = 1
    proximal_check_min_xi: float = 4.7
    xi_box_margin: float = 0.5

    hbond_da_cutoff: float = 0.35
    hbond_angle_cutoff: float = 150.0
    acceptor_mode: str = "chemical"
    # ``None`` retains every topology-bonded polar hydrogen, as xi rev6 did.
    # The desolvation and combined profiles use their charge-filtered default.
    min_h_charge: float | None = 0.3

    shell_cutoff: float = 0.5
    cylinder_radius: float = 1.5
    adaptive_radius: float = 1.0
    core_half_width: float = 1.0
    desolvation_zmax: float = 3.0
    desolvation_zbin: float = 0.1
    min_phosphates: int = 3

    electrostatics_zmax: float = 10.0
    electrostatics_zbin: float = 0.1
    psi_ref_margin: float = 0.5
    neutralize: str = "counterions"
    use_symmetrized_psi: bool = False
    charged_atom_cutoff: float = 0.5
    bulk_min: float = 4.7

    salt_cutoff: float = 0.35
    near_radius: float = 1.5
    far_radius: float = 3.0
    ion_slab: float = 2.5
    crossover_lo: float = -0.5
    crossover_hi: float = 2.5
    crossover_nsigma: float = 1.0

    workers: int = 1
    start_method: str = "spawn"
    progress_interval: float = 5.0
    log_level: str = "INFO"
    log_file: str | None = None
    per_window: bool = False
    table_decimals: int = 3
    dry_run: bool = False
    fail_fast: bool = True

    # Dense pull-coordinate / ACF analysis.  Corrected is the default for new
    # work; historical Python and C++ conventions remain explicit modes.
    pull_column: int = 2
    series_format: str = "gromacs"
    coordinate_scale_to_nm: float | None = None
    series_time_origin_ps: float = 0.0
    sample_dt_fs: float | None = None
    dt_relative_tolerance: float = 1.0e-6
    max_lag_ps: float = 1000.0
    pacf_cutoff: float = 0.01
    sensitivity_cutoffs: tuple[float, ...] = (0.02, 0.01, 0.005, 0.001, 0.0)
    diffusion_mode: str = "corrected"
    block_boundaries: str = "auto"
    correlation_method: str = "fft"
    correlation_backend: str = "auto"
    allow_cpu_fallback: bool = False
    gpu_device: int = 0
    fft_workers: int = 1
    fft_chunk_samples: int | None = None
    memory_limit_mib: int = 2048
    direct_max_operations: int = 50_000_000
    strict_series: bool = True
    max_coordinate_jump_nm: float | None = 0.5
    stationarity_segments: int = 10
    stationarity_threshold_sigma: float = 1.0
    tail_threshold: float = 0.02
    min_valid_blocks: int = 2
    compute_full_series: bool = True
    save_correlation_curves: bool = False
    save_ds_curves: bool = False
    require_all_estimators: bool = False
    spring_k_kj_mol_nm2: float = 0.0
    mass_amu: float | None = None
    temperature_K: float | None = None
    ds_s_start: float = 1.0e-6
    ds_s_end: float | None = None
    ds_s_increment: float = 1.0e-4
    ds_root_scan_points: int = 256
    ds_fit_points: int = 256
    nominal_core_label: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(slots=True)
class WindowResult:
    """Pickle-safe result returned by one worker.

    ``series`` maps a stable metric name to ``(mean, block_sem)``.  Profiles
    and block arrays remain separate so post-processing never has to parse a
    presentation table to recover scientific values.
    """

    label: str
    topology: str | None
    trajectory: str | None
    xi: float
    xi_sem: float
    nframes: int
    elapsed_seconds: float
    series: dict[str, tuple[float, float]] = field(default_factory=dict)
    profiles: dict[str, np.ndarray] = field(default_factory=dict)
    blocks: dict[str, np.ndarray] = field(default_factory=dict)
    diagnostics: dict[str, Any] = field(default_factory=dict)
    raw: dict[str, np.ndarray] = field(default_factory=dict)
    pullx: str | None = None
    nsamples: int = 0

    @property
    def frames_per_second(self) -> float:
        return self.nframes / self.elapsed_seconds if self.elapsed_seconds > 0 else float("nan")

    @property
    def samples_per_second(self) -> float:
        return self.nsamples / self.elapsed_seconds if self.elapsed_seconds > 0 else float("nan")

    def source_paths(self) -> tuple[Path, ...]:
        return tuple(Path(value) for value in
                     (self.topology, self.trajectory, self.pullx) if value)
