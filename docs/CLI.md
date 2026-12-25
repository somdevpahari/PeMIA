# CLI reference

## Commands

| Command | Purpose |
|---|---|
| `pemia run` | New combined or selected-feature workflow |
| `pemia desolvation` | Rev2-compatible flag/default profile |
| `pemia xi` | Xi-rev6-compatible flag/default profile |
| `pemia diffusion` | Dense pull-coordinate PACF and/or VACF diffusion |
| `pemia permeability` | PMF + saved diffusion resistance/permeability post-processing |
| `pemia acf-diagnostics` | Core/surface/solvent position-ACF plots and tables |
| `pemia list-analyses` | Feature names, descriptions, dependencies, aliases |

Use `pemia <command> --help` for the authoritative complete flag list.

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

## Representative ACF controls

`pemia acf-diagnostics` reads a PeMIA `_windows.tsv` table and only the three pullx
files nearest the requested core, surface, and solvent xi values. The key
controls are:

- `--windows`, `--path-root`: saved table and optional root for relative pullx
  paths;
- `--pmf`: optional WHAM PMF whose resolved global minimum defines the default
  surface target;
- `--core-xi`, `--surface-xi`, `--solvent-xi`: explicit target overrides;
- `--core-window`, `--surface-window`, `--solvent-window`: exact label
  overrides, useful for excluding a guard window such as `w000`;
- `--full-max-lag-ps`: long full-series tail/plateau calculation and QC;
- `--block-max-lag-ps`, `--nblocks`: shorter non-overlapping block diagnostics;
- `--plot-full-series`: opt in to drawing the long curve; figures otherwise
  show only the block lag;
- `--plot-window-labels`: opt in to umbrella labels; figure titles otherwise
  identify representatives only by region and measured xi;
- `--plot-points`, `--plot-formats`, `--plots/--no-plots`: exported plot data
  density and PNG/PDF/SVG figures;
- the same input validation and correlation backend flags used by
  `pemia diffusion`, including GPU selection and bounded-memory FFT controls.

The command runs three windows sequentially. `--fft-workers` controls CPU FFT
threads; there is intentionally no independent-window `--workers` flag because
simultaneous long FFTs multiply memory use and contend for a single GPU. See
`ACF_DIAGNOSTICS.md` for lag selection and why overlapping rolling windows are
not valid uncertainty replicates.

## Permeability post-processing controls

`pemia permeability` is independent of the trajectory commands and accepts their
saved outputs. Its required scientific choice is `--path half|symmetric-full|full`.
Important controls are:

- `--pmf`, `--windows`: required WHAM and PeMIA inputs;
- `--pmf-bootstrap`, `--diffusion-blocks`, `--metadata`: correlated
  uncertainty and provenance inputs;
- `--pmf-histogram`: matching `gmx wham -hist` output required for a
  histogram-supported endpoint extension;
- `--estimators pacf|vacf|both`: separate results, never an automatic average;
- `--pmf-x-sign auto|as-is|negate`: coordinate mapping with ambiguity failure;
- `--pmf-zero bulk|right|left|none`, `--bulk-min`: additive PMF reference;
- `--energy-unit auto|kcal|kj`, `--temperature-k`: header inference or explicit
  override;
- `--interpolation log-linear|linear`: positive D interpolation;
- `--coverage-policy strict|snap|support-clamp|overlap`: reject incomplete
  coverage by default, accept only tiny numerical snaps, validate a bounded
  constant-D extension against histogram support, or diagnostically crop;
- `--endpoint-tolerance-nm`, `--max-support-extension-nm`,
  `--min-histogram-relative-count`, `--min-histogram-contributors`: explicit
  endpoint-extension safeguards;
- `--pacf-sensitivity-cutoff` selects a stored PACF profile. It requires PACF,
  `--metadata` and `--diffusion-blocks`. Zero uses the full available lag.
- `--qc-policy warn|strict|ignore`: provisional output, rejection, or retained
  diagnostics;
- `--plots/--no-plots`, `--plot-formats`: PNG/PDF/SVG diagnostic figures.

There are no worker or GPU flags: this vectorized post-processing is small and
normally completes in seconds. See `PERMEABILITY.md` for equations, path
semantics, uncertainty, and the recommended LTX-315 command.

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
