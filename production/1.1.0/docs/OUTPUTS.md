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
