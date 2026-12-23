# Architecture

## Execution flow

```mermaid
flowchart TD
    CLI["CLI and validation"] --> RUNNER["Window scheduler"]
    RUNNER --> ENGINE["One window worker"]
    ENGINE --> TRAJ["Sparse trajectory stage"]
    ENGINE --> DENSE["Dense time-series stage"]
    TRAJ --> RESULT["Merged WindowResult"]
    DENSE --> RESULT
    RESULT --> PUBLISH["Checkpoint and outputs"]
```

`FrameContext` is the only producer of box lengths, area, unwrapped peptide
coordinates, peptide COM, membrane COM-z, measured xi, and the per-frame
lateral half-box radius limit. Plugins therefore cannot quietly use different
reaction-coordinate or periodic-area definitions.

`WindowResources` memoizes both AtomGroup selections and shared topology data.
For example, phosphate-to-oxygen ownership is constructed once even when both
hydrogen-bond and coordination plugins consume it.

## Package tree

| Path | Responsibility |
|---|---|
| `cli.py` | Commands, legacy profiles, flags, argument files |
| `validation.py` | Coupled-option and proximal-side invariants |
| `windows.py` | Window manifests and inclusive timestamp slicing |
| `engine.py` | One shared frame loop and collision-safe result merge |
| `runner.py` | Serial/process scheduling and error policy |
| `progress.py` | Frames/s, elapsed time, ETA, TTY/log rendering |
| `checkpoints.py` | Scientific fingerprint, input signature, atomic resume |
| `statistics.py` | Blocking, ratio-of-means, demixing validity |
| `geometry.py` | PBC, xi guard, grids, local midplane, dihedrals |
| `hydrogen_bonds.py` | Shared geometric H-bond counter |
| `electrostatics.py` | Poisson integration and coupling helpers |
| `coordination.py` | Pure coordination-state classifier |
| `selections.py` | Topology-driven chemical selections |
| `plugins/*.py` | One scientific feature per module |
| `outputs.py` | Numeric tables, XVG, profiles, summary, metadata |
| `timeseries/readers.py` | GROMACS/general/CHARMM/NAMD dispatch and units |
| `timeseries/xvg.py` | Range-efficient XVG timestamps and jump checks |
| `timeseries/correlation.py` | Direct, CPU, chunked, legacy, and GPU ACF |
| `timeseries/integration.py` | PACF cutoff integration and conversion |
| `timeseries/fitting.py` | Corrected and compatibility D(s) extrapolation |
| `timeseries/estimator.py` | Blocks, partial status, diagnostics, aggregation |

## Functional core, small stateful shell

Formulas and estimators are pure functions. Plugin classes hold only the
per-window arrays needed during a frame pass. This split gives direct numerical
tests without requiring MDAnalysis while keeping trajectory code readable.

## Result contract

Each plugin returns a `PluginResult` with non-overlapping namespaces:

- `series`: scalar `(mean, block_sem)` pairs;
- `profiles`: z axes and window-level profiles;
- `blocks`: derived block estimates needed for paired uncertainties;
- `diagnostics`: validity counts and provenance;
- `raw`: optional per-frame arrays.

The engine rejects a duplicate key instead of silently allowing one plugin to
overwrite another.

Dense analysis is deliberately not a frame plugin. A pullx file commonly has
hundreds of integration-step samples per saved XTC frame. It shares the window
scheduler, labels, multiprocessing, progress channel, checkpoints, error
policy, result merge, and publishers without conflating the two sampling grids.
