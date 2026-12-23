# Changelog

## 1.4.0

- Added explicit `snap` and `support-clamp` permeability coverage policies
  while retaining `strict` as the default and `overlap` as an auditable
  diagnostic crop.
- Added `gmx wham -hist` parsing and mandatory per-bin histogram-support,
  contributor-count, coordinate-match, and maximum-distance gates for
  `support-clamp`.
- Extended the nearest measured endpoint D as a constant only after those
  gates pass, applying the same rule independently to every diffusion block.
- Added a separate deterministic endpoint-model sensitivity range using the
  first two measured D windows. It is not merged with the PMF-bootstrap ×
  diffusion-block statistical interval.
- Marked endpoint-extended rows in profile TSVs, shaded them in diagnostic
  figures, and added full coverage decisions, thresholds, support statistics,
  sensitivity values, hashes, and warnings to summaries, metadata, and logs.
- Added unit and end-to-end tests plus a documented POPC:chol command template;
  no new trajectory, ACF, CPU, or GPU calculation is required.

## 1.3.3

- Applied the cutoff-focused solvent ACF x-range to both the standalone
  solvent figure and the solvent row of the combined regional overview.
- Added an INFO log record giving the displayed solvent lag range and the
  unchanged calculation lag.
- Preserved all correlations, cutoffs, diffusion estimates, tables, and
  uncertainty calculations; this is a plotting-scope correction only.

## 1.3.2

- Cropped only the individual solvent ACF panel to the same data-driven
  cutoff-focused time range as its running-D panel. For the current
  LTX-315/POPE/POPG dataset this is 0--0.10 ns, which retains the slowest
  0.0733 ns block cutoff plus margin.
- Kept the combined three-region overview at the complete configured 2 ns
  block lag for direct cross-region comparison and post-cutoff QC.
- Preserved every correlation, cutoff, diffusion value, table, and provenance
  field unchanged; this release changes figure framing only.

## 1.3.1

- Added exact `--core-window`, `--surface-window`, and `--solvent-window`
  representative overrides, including the documented LTX-315 guard-window
  choice `--core-window w001`.
- Changed ACF figures to a block-focused 2 ns presentation by default: each
  non-overlapping time block has a distinct color, its post-cutoff ACF is faded
  and dotted, its running-D curve ends at the selected cutoff, and the block
  mean ± SEM is shown. The long full-series curve remains calculated and saved
  for QC and is drawn only with `--plot-full-series`.
- Removed umbrella labels from default figure titles in favor of measured xi;
  labels remain in TSV/JSON provenance and can be displayed with
  `--plot-window-labels`.
- Made the first-crossing contract explicit and testable: integration includes
  the trapezoid ending at the first sampled normalized ACF value at or below
  the cutoff, excludes every later rebound, and records whether the cutoff was
  reached before the lag cap.

## 1.3.0

- Added `a1 acf-diagnostics`, which selects distinct core, PMF-surface, and
  solvent windows and recomputes only those three position autocorrelations.
- Added separate long-lag full-series and shorter non-overlapping-block curves,
  running PACF diffusion estimates, cutoff/tail/stationarity warnings, and
  explicit safeguards against using overlapping windows as uncertainty
  pseudo-replicates.
- Added combined and individual PNG/PDF/SVG figures, plot-data and summary TSVs,
  a readable report, strict provenance metadata, persistent progress/ETA logs,
  CPU/GPU/bounded-memory controls, and relative pullx path resolution.
- Added representative-selection, decimation, non-overlap, PMF-sign, CLI,
  output, and headless plotting tests plus a complete lag-selection and SI
  interpretation guide.

## 1.2.0

- Replaced the archived permeability post-processor with `a1 permeability`,
  reading WHAM PMFs and native A1 diffusion tables directly.
- Added automatic-but-audited WHAM temperature/energy-unit detection, explicit
  PMF coordinate sign and zero reference, log-linear positive-D interpolation,
  strict overlap/gap checks, and mandatory half/full path semantics.
- Added stable log-space ISD quadrature with explicit local resistance density,
  integrated resistance, permeability, and log10 outputs.
- Added whole-profile uncertainty from WHAM `bsProfs` and diffusion time blocks,
  including saved PACF-cutoff reuse from metadata without raw correlations.
- Added provisional/strict/ignored QC policy, input hashes, phase logging,
  profile/draw/summary outputs, and PNG/PDF/SVG diagnostic plots.
- Added analytic, validation, cutoff-sensitivity, uncertainty, XVG, and
  end-to-end CLI regression tests plus a complete scientific guide.

## 1.1.0

- Integrated the archived PACF/VACF calculator as a dense-series stage sharing
  window scheduling, checkpoints, outputs, failure policy, and logging.
- Added strict, time-aware GROMACS XVG input with coordinate-column safety,
  inferred/validated timestep, physical slicing, finite/order/uniformity checks,
  coordinate-jump guard, and stationarity diagnostics.
- Retained general, CHARMM, and fixed-width NAMD inputs with explicit timestep
  and raw-to-nm scale instead of implicit units.
- Added corrected, Python-legacy, and C++-legacy formula modes. Corrected mode
  fixes smoothing, root-gap, fit-window, standard-R², tail-sign, and loop-bound
  defects; Python legacy retains archived arithmetic.
- Added independent PACF/VACF block status, partial-result preservation,
  cutoff/lag sensitivity, physical axes, SEM/valid counts, and strict opt-in.
- Added multithreaded SciPy FFT, exact bounded-memory lag-limited FFT, guarded
  direct correlation, and explicit CuPy GPU execution/fallback.
- Added dense phase rates/ETA, pullx-aware checkpoints, detailed atomic outputs,
  schema-v2 metadata, `diffusion`/`everything` aliases, and dry-run inspection.
- Added synthetic OU golden, backend equivalence, format, failure, CLI, and
  supplied NPAT pull-coordinate regression tests.

## 1.0.1

- Added a feature-aware, per-frame guard requiring near/far, fixed-cylinder,
  and adaptive lateral radii to remain below half the shortest lateral box
  length, including under NPT box fluctuations.
- Removed the ion far-area clamp that could convert invalid geometry into a
  misleading finite density; invalid periodic area normalization now fails
  with the frame, box dimensions, affected flags, and corrective action.
- Added minimum box dimensions, the strict lateral-radius limit, and active
  radii to window diagnostics, metadata, dry-run JSON, and persistent logs.
- Added translation-invariance regression tests for ion densities and lipid
  near/far counts when the peptide is moved from the box center to an x/y
  corner across periodic faces.
- Expanded the guarded-xi failure message to identify membrane centering and
  peptide periodic-image problems without silently minimum-imaging xi.
- Preserved all valid-geometry formulas, defaults, output names, and frozen
  rev2/rev6 sources. Version 1.0.1 changes validation, not valid-run numerics.

## 1.0.0

- Combined desolvation rev2 and xi-resolved rev6 in one per-window frame pass.
- Split shared numerical, geometry, selection, trajectory, output, and runtime
  concerns into testable modules.
- Added selectable feature registry and `all`/`xi` aliases.
- Added spawned process parallelism across umbrella windows.
- Streamed electrostatic density into full-run/block accumulators instead of a
  frame-by-bin matrix, reducing memory per parallel worker without changing
  the blockwise estimator.
- Added aggregate inline/log progress with frames/s, elapsed time, and ETA.
- Added atomic checkpoints, fingerprinted resume, atomic final text outputs,
  keep-going failure reports, and overwrite protection.
- Added strict JSON provenance, source-tree hash, runtime/dependency versions,
  selection counts, validity diagnostics, and performance metrics.
- Preserved both electrostatic bulk-uncertainty conventions under explicit names.
- Relabeled the slab-limited chloride result as interfacial recruitment.
- Added a one-SEM coupling-denominator resolution flag.
- Added source-tree launcher, installable CLI, argument files, examples, legacy
  migration profiles, and frozen original scripts/tests.
- Added modular tests, direct numerical parity checks, serial/spawn identity
  tests, and a legacy-table comparison utility.
