# A1 Analysis Suite

Historical reference for 1.4.0. Use the [root guide](../README.md) for installation, [the tutorial](tutorial.md) for a working example and [testing](testing.md) for this distribution.

This project combines `a1_desolvation_rev2.py`, `a1_xi_resolved_rev6.py`, and
the historical ACFCalculator into one modular suite. Sparse trajectory features
use a single-pass MDAnalysis workflow. Dense pull-coordinate PACF/VACF diffusion
uses a separate time-series stage, so 2 fs samples are never silently reduced
to the XTC output cadence.

The frozen validated scripts and their 167 tests remain under `legacy/`. They
are not overwritten, and the new numerical-core parity tests compare the
shared implementation directly against both revisions.

## Why this structure

- One shared water H-bond implementation serves desolvation and xi-resolved
  analysis instead of reading the trajectory in separate H-bond passes.
- One file per scientific feature keeps additions local without a literal
  one-function-per-file layout, which would make navigation and imports worse.
- Independent umbrella windows are parallelized with spawned processes. Each
  worker constructs its own MDAnalysis `Universe`; no trajectory reader or
  mutable AtomGroup is shared across processes.
- Progress is reported as frames, frames/s, elapsed time, and ETA both on the
  terminal and in `<prefix>_run.log`.
- Dense work reports samples/s, blocks/s, Laplace evaluations/s, phase ETA,
  tail/stationarity warnings, and partial estimator status.
- Atomic per-window checkpoints make a long run resumable and are invalidated
  automatically when a scientific option or input file size/mtime changes.
- Final tables retain measured xi. For the study’s negative-z pull projection,
  use `xi_measured = -xi_PMF` when importing the native PMF. Check the projection for each new dataset.

## Periodic-boundary safeguards

Moving the peptide to an x/y box edge or corner does not change a valid A1
measurement. Near/far ion and lipid regions and fixed water cylinders use
minimum-image lateral displacements; MDAnalysis box-aware distances are used
for H-bonds, coordination, hydration shells, and adaptive water neighbours.
Consequently, an atom drawn on the opposite face can correctly remain close to
the peptide.

For circular-region geometry, every analyzed frame enforces

```text
radius < min(Lx, Ly) / 2
```

for `--near-radius`, `--far-radius`, `--radius`, and `--adaptive-radius` when
their consuming analyses are selected. This makes `pi*r^2` and far-area
normalization valid even when an NPT box fluctuates. The run log and metadata
record the minimum box lengths, strict radius limit, and active radii.

The z reaction coordinate is deliberately not minimum-imaged: doing so could
silently reverse an umbrella window near half the box. Keep the membrane
centered/whole in z and the peptide in the intended periodic image. A violated
half-box guard stops with this corrective guidance.

For dense pull data, every selected timestamp and coordinate step is checked.
A discontinuity above `--max-coordinate-jump-nm` is fatal because pullx alone
does not carry the instantaneous box needed for safe reconstruction. With
GROMACS pull PBC handling (for example `pull-pbc-ref-prev-step-com=yes`) a box
crossing should remain continuous. Disable or raise the guard only after
inspecting the coordinate and preprocessing history.

## Installation

Use the same Python environment in which MDAnalysis and MDAnalysisTests are
installed:

```bash
cd PeMIA-1.4.0
python3 -m pip install -e .
a1 --version
```

Installation creates the `a1` command. Without installation, replace `a1`
with `python3 a1.py` in every example.

SciPy is required for corrected multithreaded and bounded-memory FFTs. GPU FFT
is optional: install the CuPy wheel matching the machine's CUDA runtime, then
request `--backend gpu`. The suite never silently changes hardware; CPU
fallback requires `--allow-cpu-fallback` and is recorded per block.

## Diffusion from pull-coordinate data

Create `pullx_windows.txt` with one path and optional label per line:

```text
/data/dist_0.0/umbrella_0.0_pullx.xvg dist_0.0
/data/dist_0.1/umbrella_0.1_pullx.xvg dist_0.1
```

Run both independent estimators:

```bash
a1 diffusion \
  -l pullx_windows.txt -o diffusion \
  -b 60 -e 100 --nblocks 4 \
  --max-lag-ps 1000 --pacf-cutoff 0.01 \
  --estimators both --workers 4
```

New work defaults to `--diffusion-mode corrected` and non-overlapping blocks.
To reproduce the supplied Python port, including its historical arithmetic and
shared block endpoints, use `--diffusion-mode python-legacy`.
`--estimators pacf` or `--estimators vacf` runs one method. VACF failure in one
block does not erase valid PACF output: the result is marked partial with its
reason. `--require-all-estimators` makes any missing estimate fail the window;
`--keep-going` continues with other windows.

For matching trajectory and pullx labels, run both stages together:

```bash
a1 run -l trajectory_windows.txt --pullx-list pullx_windows.txt \
  -o everything --peptide "resname LYS ARG TRP DIPH BIF" \
  --analyses everything -b 60 -e 100
```

The `all` alias remains trajectory-only for 1.0 compatibility; `everything`
adds PACF and VACF. Read `docs/DIFFUSION_ACF.md` before interpreting either
estimator.

## Autocorrelation figures for core, surface, and solvent

Recompute only three representative pull-coordinate ACFs and generate SI-ready
blockwise figures plus a saved full-series QC calculation with:

```bash
a1 acf-diagnostics \
  --windows a1_ltx-315_pope_popg_windows.tsv \
  --pmf profile_cumulative_40_ltx_pope_popg.xvg \
  -o acf_ltx-315_pope_popg \
  -b 0 -e 40 --nblocks 4 \
  --core-window w001 \
  --full-max-lag-ps 5000 --block-max-lag-ps 2000 \
  --backend gpu --gpu-device 0 --fft-workers 1
```

The figures show all non-overlapping 2 ns block curves, fade the ACF after each
first 0.01 crossing, stop running D at that crossing, and summarize the block
mean ± SEM. The 5 ns full-series curve remains a saved tail/stationarity QC
calculation but is plotted only with `--plot-full-series`. Figure titles use xi
rather than umbrella labels. The solvent ACF is automatically cropped to its
short cutoff-focused range in both the individual figure and the solvent row
of the combined overview; the combined core and surface ACF panels retain the
full 2 ns scale. Sliding 0--5, 1--6, 2--7 ns windows are not
independent and must not be counted as extra uncertainty replicates. See
`docs/ACF_DIAGNOSTICS.md` for 40 and 50 ns recommendations, plot
interpretation, CPU/GPU choices, and output descriptions.

## Resistance and permeability from completed outputs

No trajectory or saved ACF curve is required once the window diffusion values
exist. Combine the WHAM PMF, whole PMF bootstraps, and A1 block table with:

```bash
a1 permeability \
  --pmf profile_cumulative_40_ltx_pope_popg.xvg \
  --pmf-bootstrap bsProfs_cumulative_40_ltx_pope_popg.xvg \
  --windows a1_ltx-315_pope_popg_windows.tsv \
  --diffusion-blocks a1_ltx-315_pope_popg_diffusion_blocks.tsv \
  --metadata a1_ltx-315_pope_popg_metadata.json \
  -o permeability_ltx-315_pope_popg \
  --path symmetric-full --estimators both
```

The command writes resistance/permeability summaries, every uncertainty draw,
machine-readable profiles, provenance/QC, logs, and four-panel figures. Path
symmetry is never inferred silently. Read `docs/PERMEABILITY.md` before choosing
`half`, `symmetric-full`, or `full` or reporting the propagated interval.

If the PMF reaches slightly closer to the bilayer center than the first
window-mean diffusion coordinate, retain the full PMF only through the explicit
histogram-supported policy:

```bash
a1 permeability ... \
  --pmf-histogram histo_cumulative_40_SYSTEM.xvg \
  --coverage-policy support-clamp \
  --max-support-extension-nm 0.12
```

This holds D at the nearest measured endpoint only in histogram-supported bins,
marks those bins in the profile, and reports a separate first-two-window model
sensitivity range. `strict` remains the default; `snap` is reserved for
sub-0.001 nm numerical mismatches, and `overlap` is diagnostic cropping.

## Dry run first

```bash
a1 run \
  -l windows_ltx-315_pope_popg.txt \
  -o xi_ltx-315_pope_popg \
  --peptide "resname LYS ARG TRP DIPH BIF" \
  -b 60 -e 100 --stride 1 \
  --analyses all \
  --workers 4 \
  --dry-run -v
```

The dry run prepares every requested selection, reports donor/acceptor,
counterion, phosphate, lipid-reference, side-chain, and backbone diagnostics,
and samples the first selected frame of the first window without producing
scientific output. It also rejects a frame selection shorter than `--nblocks`.
Empty or inconsistent feature-critical selections are collected in the JSON
`issues` list and make the dry run exit nonzero after reporting all of them.

## Run all features in one trajectory pass

```bash
a1 run \
  -l windows_ltx-315_pope_popg.txt \
  -o A1_ltx-315_pope_popg \
  --peptide "resname LYS ARG TRP DIPH BIF" \
  -b 60 -e 100 --stride 1 --nblocks 5 \
  --bulk-min 4.7 --proximal-sign 1 \
  --neutralize counterions \
  --analyses all \
  --workers 4
```

One window list must contain one peptide–membrane system. Do not mix the 15
systems in a single list because bulk references, crossovers, and lipid species
are system-level quantities.

## Run one or selected features

```bash
# One feature
a1 run ... --analyses electrostatics

# Several features; dependencies are added once
a1 run ... --analyses desolvation,hbonds,coordination

# The complete former xi-resolved group
a1 run ... --analyses xi

# Show every feature and alias
a1 list-analyses
```

`desolvation` automatically adds the shared water-H-bond dependency. Selecting
both `desolvation` and `hbonds` still creates only one H-bond plugin.

## Resume and multicore behavior

```bash
a1 run ... --workers auto --resume
```

Checkpoints default to `<prefix>_checkpoints/`. `--resume` accepts a checkpoint
only when the analysis fingerprint and topology/trajectory file statistics
match. Use `--no-checkpoints` to disable them. Start with 2–4 workers and watch
memory and storage throughput; electrostatics stores a per-frame charge grid in
each active worker, so CPU count is not the only limit.

`spawn` is the default multiprocessing start method because it does not inherit
open trajectory handles. `forkserver` is also available on supporting Linux
systems. Use `fork` only after validating it on the local MDAnalysis/readers.

## Historical flag profiles

The new engine accepts two migration profiles:

```bash
a1 desolvation ...   # rev2 defaults and historical Å cutoffs
a1 xi ...            # xi rev6 defaults and nm cutoffs
```

The combined `a1 run` command removes the unit ambiguity:

- `--hbond-da-cutoff-nm 0.35`
- `--shell-cutoff-nm 0.5`
- `--desolvation-zmax 3.0`
- `--electrostatics-zmax 10.0`

The original scripts remain in `legacy/` for exact reproduction of an existing
published or audited run. The profile commands use the new combined output
schema; they do not pretend that two differently structured legacy output sets
are one file format.

## Argument files

Long commands can be stored with shell quoting and comments:

```text
run
-l windows_ltx-315_pope_popg.txt
-o A1_ltx-315_pope_popg
--peptide "resname LYS ARG TRP DIPH BIF"
-b 60
-e 100
--stride 1
--analyses all
--workers 4
```

Run it with:

```bash
a1 @ltx315_pope_popg.args
```

## Tests

```bash
python3 run_tests.py
```

This runs the modular suite plus the frozen rev2/rev6 suites. Tests that open
real MDAnalysis trajectories should be run in the production environment; see
`docs/test-design.md`.

## Documentation

- `docs/ARCHITECTURE.md` — frame flow, responsibilities, and file tree
- `docs/CLI.md` — commands, selection names, runtime flags, and unit mapping
- `docs/SCIENTIFIC_CONTRACTS.md` — formulas and non-negotiable semantics
- `docs/DIFFUSION_ACF.md` — PACF/VACF methods, modes, units, diagnostics, GPU
- `docs/ACF_DIAGNOSTICS.md` — representative ACF figures and long-lag policy
- `docs/ACF_CODE_REVIEW.md` — archived defects and per-severity resolution
- `docs/PERMEABILITY.md` — ISD formula, path choices, uncertainty, QC, command
- `docs/FAILURE_POLICY.md` — estimator, window, and workflow error behavior
- `docs/REAL_DATA_VALIDATION.md` — supplied NPAT archive regression results
- `docs/ADDING_ANALYSIS.md` — adding and testing a plugin
- `docs/ADDING_DENSE_ESTIMATOR.md` — extending dense formulas/backends safely
- `docs/PARALLELISM.md` — worker model, memory, progress, and resume
- `docs/OUTPUTS.md` — tables, curves, grids, metadata, and logs
- `docs/MIGRATION.md` — old-to-new command mapping
- `docs/test-design.md` — unit, parity, multiprocessing, and trajectory validation
- `docs/RELEASE_VALIDATION.md` — packaged checks, source hashes, and production gate

After a representative real-trajectory run, `tools/compare_legacy_tables.py`
maps the old scalar schemas to the new master table and checks numerical parity.
