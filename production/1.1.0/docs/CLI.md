# CLI reference

## Commands

| Command | Purpose |
|---|---|
| `a1 run` | New combined or selected-feature workflow |
| `a1 desolvation` | Rev2-compatible flag/default profile |
| `a1 xi` | Xi-rev6-compatible flag/default profile |
| `a1 diffusion` | Dense pull-coordinate PACF and/or VACF diffusion |
| `a1 list-analyses` | Feature names, descriptions, dependencies, aliases |

Use `a1 <command> --help` for the authoritative complete flag list.

## Feature selection

| Name | Result |
|---|---|
| `desolvation` | Shell/core/local water, dimple, thickness, profiles |
| `hbonds-water` | Shared peptide–water H-bond calculation |
| `hbonds` | Water/lipid/phosphate/carbonyl H-bond families |
| `electrostatics` | rho, raw/even psi, U_elec_1D and U_point |
| `coordination` | Per-residue and total ARG/LYS phosphate coordination |
| `ions` | Interfacial Na/Cl density and near/far ratios |
| `demixing` | All/proximal leaflet mole-fraction enrichment |
| `conformation` | Backbone alpha-basin occupancy |
| `diffusion-pacf` | Position-ACF integral estimator |
| `diffusion-vacf` | VACF Laplace-domain D(s) estimator |
| `xi` | Alias for all former xi-resolved features |
| `all` | Desolvation plus every xi-resolved feature |
| `diffusion` | Alias for PACF and VACF |
| `everything` | `all` plus PACF/VACF; requires `--pullx-list` |

Selections can be comma-separated or repeated. Dependencies and duplicates are
resolved deterministically. Validation is feature-aware: only options consumed
by the resolved feature set are required, while all consumed flags are checked
before a worker opens a trajectory.

## Historical unit mapping

| Scientific value | Desolvation profile | Xi profile | Combined `run` |
|---|---:|---:|---:|
| H-bond D–A cutoff | `--da-cutoff 3.5` Å | `--da-cutoff 0.35` nm | `--hbond-da-cutoff-nm 0.35` |
| Water shell | `--shell-cutoff 5.0` Å | not applicable | `--shell-cutoff-nm 0.5` |
| Water-profile range | `--zmax 3.0` | not applicable | `--desolvation-zmax 3.0` |
| Charge-grid range | not applicable | `--zmax 10.0` | `--electrostatics-zmax 10.0` |

The `xi` profile also retains xi-rev6's topology-bonded donor rule: every
polar hydrogen is eligible. The desolvation and combined profiles retain the
rev2-compatible `--min-h-charge 0.3` filter and explicit water-H names. In the
combined command these can be changed with `--min-h-charge` and
`--water-hydrogen`; use `--water-hydrogen '*'` to keep every bonded water H.

## Runtime controls

- `--workers N|auto`: number of independent window processes.
- `--start-method spawn|forkserver|fork`: process construction.
- `--progress-every SECONDS`: terminal/log update interval.
- `--checkpoint-dir PATH`, `--resume`, `--no-checkpoints`: restart behavior.
- `--keep-going`: collect window failures and continue; default is fail-fast.
- `--per-window`: compressed raw per-frame arrays.
- `--dry-run`: one-frame selection and geometry test.
- `--overwrite`: allow replacement of final outputs.

`--verbose` selects debug logging. Every production run appends to a persistent
`<out>_run.log` unless `--log-file` chooses another path. Dry runs default to
`<out>_dry_run.log`, so checking an existing output prefix cannot truncate its
production log.

The proximal-side self-check runs only for features that use leaflet side
identity (`desolvation` or `demixing`). A single-feature H-bond, electrostatic,
coordination, ion, or conformation run therefore does not require an outer
window merely to validate an unused flag.

## Dense-series controls

- `--pull-column 2`: one-based GROMACS coordinate field. Field 1 is rejected
  because it is time.
- `--sample-dt-fs`: optional timestamp assertion for GROMACS; mandatory for
  untimed `general`, `charmm`, and `namd` formats.
- `--coordinate-scale-to-nm`: mandatory explicit raw-to-nm conversion for
  untimed formats. GROMACS coordinates are already nm.
- `--max-lag-ps`, `--pacf-cutoff`, `--sensitivity-cutoffs`: physical lag and
  PACF integration policy.
- `--diffusion-mode corrected|python-legacy|cpp-legacy`: formula contract.
- `--block-boundaries auto|half-open|inclusive-legacy`: uncertainty blocks.
- `--backend auto|cpu|gpu`, `--fft-workers`, `--fft-chunk-samples`, and
  `--memory-limit-mib`: execution policy. `auto` means deterministic CPU.
- `--max-coordinate-jump-nm`, `--stationarity-threshold-sigma`, and
  `--tail-threshold`: data-quality safeguards.
- `--save-correlation-curves`, `--save-ds-curves`, and `--per-window`: optional
  detailed arrays; these may be large.
- `--require-all-estimators`: promote partial PACF/VACF blocks to failure.

Advanced D(s) bounds and sampling are exposed under `--ds-*`; changes are
scientific options and invalidate checkpoints. Harmonic override uses
`--spring-k-kj-mol-nm2` and requires explicit `--mass-amu` and
`--temperature-k`; the historical unsafe 1 amu default is not retained.

## Periodic-radius preflight

The first dry-run frame and every production frame require each radius consumed
by the selected analyses to be strictly smaller than `min(Lx,Ly)/2`. This
applies to `--near-radius`/`--far-radius` for ions or demixing and
`--radius`/`--adaptive-radius` for desolvation. Unselected feature options do
not create artificial geometry requirements.

For example, the default `--far-radius 3.0` requires both lateral box lengths
to remain greater than 6.0 nm. A failure reports the window, frame, current box
dimensions, affected flags, and whether to reduce the radius or use a larger
box.
