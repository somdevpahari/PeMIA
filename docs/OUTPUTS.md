# Outputs

All final text files are written atomically.

| Suffix | Contents |
|---|---|
| `_windows.tsv` | Float64 round-trip-safe master table, one row per window |
| `_word_table.tsv` | Presentation-ready `mean +/- SEM` cells |
| `_summary.txt` | Bulk, central, crossover, efficiency, and validity summary |
| `_metadata.json` | Strict JSON configuration, versions, hashes, timing, diagnostics |
| `_run.log` | Timestamped progress, rates, completion, warnings, errors |
| `_dry_run.log` | Selection/geometry preflight log (dry runs only) |
| `_<feature>.xvg` | Grace multi-set xydy curves |
| `_rho_env.dat` | Xi-by-z environment charge-density blocks |
| `_psi_env_raw.dat` | Xi-by-z raw potential blocks |
| `_psi_env_sym.dat` | Xi-by-z even potential blocks |
| `_desolvation_*_profile.dat` | Fixed/adaptive/local water profiles |
| `_failures.tsv` | Window failures when `--keep-going` is used |
| `_raw/*.npz` | Optional per-frame arrays, including frame index, time, and xi |
| `_diffusion_blocks.tsv` | One PACF/VACF status and diagnostic row per block |
| `_diffusion_cm2_s.xvg` | Window diffusion means/block SEM in cm²/s |
| `_diffusion_nm2_ns.xvg` | The same estimates in nm²/ns |
| `_diffusion_curves/*_correlation.tsv` | Optional lag-ps, ACF, and VACF curves |
| `_diffusion_curves/*_ds.tsv` | Optional D(s) fit points with physical s axis |
| `_permeability_summary.tsv` | One resistance/permeability row per estimator |
| `_permeability_summary.txt` | Human-readable path, unit, interval, and QC report |
| `_<estimator>_permeability_profile.tsv` | PMF, D, local/cumulative resistance and bands |
| `_<estimator>_permeability_draws.tsv` | PMF-bootstrap × D-block scalar draws |
| `_<estimator>_permeability_overview.*` | Four-panel diagnostic plot |
| `_permeability_metadata.json` | Formula, choices, hashes, QC, dependencies, outputs |
| `_permeability.log` | Post-processing phases, estimates, warnings, and timing |
| `_acf_regions.*` | Combined blockwise core/surface/solvent ACF and running-D overview |
| `_acf_core.*`, `_acf_surface.*`, `_acf_solvent.*` | Individual cutoff-aware, xi-labeled SI figures |
| `_acf_curves.tsv` | Plot-sized normalized ACF and running-D data |
| `_acf_summary.tsv` | Full/block lag, cutoff, diffusion, tail, and QC rows |
| `_acf_summary.txt` | Human-readable ACF selection and warning report |
| `_acf_metadata.json` | ACF contract, exact flags, selected windows, and provenance |
| `_acf_diagnostics.log` | Three-window progress, rate, ETA, and warning log |

The master table keeps source topology/trajectory paths, measured xi and SEM,
frame/timing information, every scalar mean/SEM pair, derived electrostatic
columns, and scalar validity diagnostics. Machine-readable numeric files use
17 significant digits; `_word_table.tsv` alone uses `--table-decimals`.

Electrostatic names distinguish:

- z-referenced values;
- rev6-compatible bulk-relative errors;
- heterogeneity-aware robust bulk-relative errors.

`metadata.json` records the source-tree SHA-256, exact requested argv, resolved
feature set, coordinate convention, multiprocessing policy, dependency
versions, window timing/rates, and all output paths (including itself and the
persistent log). Per-window diagnostics also include the minimum observed
`Lx`, `Ly`, and `Lz`, the corresponding strict lateral-radius limit, and every
active configured radius. The same geometry summary is emitted to the run log;
the dry-run JSON reports it for its sampled frame.

Diffusion-only rows leave topology/trajectory empty, set `nframes=0`, and store
the pull path and `nsamples`; their xi column is the mean selected pull
coordinate. Combined rows retain trajectory-measured xi and put the pull mean
and difference in diagnostics. Failed block values remain visible as `nan`
beside a status and reason. Physical lag is written in ps, never as an
unlabelled array index.

Permeability local resistance is exported in s/cm² and as
`log10_resistance_density_s_cm2`; integrated/cumulative resistance is s/cm and
permeability is cm/s. `diffusion_endpoint_extended` identifies every row where
nearest-endpoint D was used. Summary and metadata outputs keep the deterministic
first-two-window coverage sensitivity separate from the propagated PMF/D-block
interval. The profile cumulative
fraction runs from the smallest to largest reported xi, normally bilayer center
to bulk after PMF sign conversion. A `PROVISIONAL` status means output was
written under `--qc-policy warn`; the exact reasons remain in the text report,
JSON, and log.

## Coordinates and core selection

A trajectory run uses the peptide COM height minus the membrane COM
height. The dense series keeps the native signed pull projection. The
metadata field trajectory_minus_pull_coordinate_nm subtracts the raw
means without orientation correction. Check the input projection first.
With direction (0, 0, -1) for a membrane-to-peptide vector, compare the
sum of those signed means. With direction (0, 0, 1), compare their
difference. Do not treat the raw field as a sign-adjusted mismatch.

### Nominal core and nearest zero

The legacy `central_electrostatic_diagnostics.central_label` still identifies
the window with the smallest absolute mean coordinate. A guard can be
closest. For exact ties, PeMIA orders the candidates by signed depth and
then by label. The first candidate supplies the legacy diagnostic.

Use `--nominal-core-label core` with `run` or `xi` to select a window whose
exact label in the input list is `core`. This option requires electrostatics.
PeMIA validates the label before opening trajectories and checks that the
selected window succeeded before writing results. Omitting this option
leaves the nominal label null. The summary identifies the geometric window
and any explicit nominal selection separately.

The JSON object `electrostatic_states` records both labels, all ties,
the bulk reference labels and a `by_label` record for each window.
The full-profile difference uses the full potential. For each zero-based
block index, subtract the bulk mean at that index separately for the
distributed and point estimates. Each entry in `blocks` retains both
bulk-relative values and their difference in kcal/mol. The paired SEM
is the sample standard deviation of the differences divided by the square
root of the block count. It requires every block and at least two pairs.
A missing estimate stays null. Marginal SEMs cannot recover covariance.

Use a separate metadata entry for each system when selecting a paired
error. The lookup below returns a value in kcal/mol or `None` for an
unavailable match. Older files carry this error only for the central label.

```python
import json
from pathlib import Path
from pemia.electrostatic_states import paired_difference_sem

runs = {"system_A": json.loads(Path("trial_metadata.json").read_text())}
error = paired_difference_sem(runs, "system_A", "core", "U_minus_U_point")
```
