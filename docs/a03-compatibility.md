# Moving a legacy analysis into the A03 contract

The [compatibility matrix](a03-compatibility.tsv) covers the ten names in the
[analysis registry](../src/pemia/registry.py). Its first columns list relevant
`pemia run` options and the segment fields that identify each data source.
The inputs, outputs and units describe the existing calculations. The final
three columns describe the proposed policies for future readers.

The [A03 manifest](a03-contract.md) records identity, source files and
sampling conventions. A03 does not change the installed commands or run
an analysis. Keep using [the existing commands](analyses.md) to reproduce
legacy results.

## Identify each source before converting

| Legacy evidence | Manifest fields | Conversion rule |
|---|---|---|
| `run`, `xi` or `desolvation` with `-l` / `--list` | `topology`, `trajectory`, `window_id` | Preserve the original label for an umbrella window. Recover any generated label against the complete original list before subsetting. Resolve relative paths against the original working directory. |
| `run --pullx-list` or `diffusion --list` | `pullx`, `window_id` | Join by exact label within the source run. Reject mismatched sets. A dense-only list cannot supply the trajectory or topology. Keep using the legacy dense command when those inputs are unavailable. |
| Run log, preparation record and topology map | `system_id`, `replica_id`, `segment_id`, `sampling_mode`, `composition`, `mapping`, `continues_from` | Supply these explicitly. An unbiased replica has a null window. A checkpoint, block or next filename cannot establish an independent replica or prove continuity. |
| Source timestamps, cell and coordinate metadata | `time_unit`, `time_origin_ps`, `length_unit`, `box_geometry` | Declare the source units once. Apply the additive time offset after converting to ps. Check a planar orthorhombic cell on each selected frame. |
| Restraint setup and `--nominal-core-label` | `window_role`, `target_nm`, `restraint_center_nm`, `pull_sign` | Use the exact designated label for the core. Obtain the role, nominal target, actual center and projection convention from verified inputs. A measured coordinate cannot supply these values. |

Every segment uses the full key `(system_id, replica_id, window_id, segment_id)`.
The TSV field lists highlight dependencies and never relax the required keys.
Identical labels in different runs need separate source mappings. Never join
windows by depth or infer a trajectory from list order.

## Retain analysis settings alongside the manifest

Keep one settings record for each original invocation. Associate each record
with the full segment keys and the original output prefix. Retain the command,
version, `requested_argv`, `resolved_analyses` and normalized `config` from
[`_metadata.json`](OUTPUTS.md), including defaults and all overrides. Preserve
the original argument file when the command refers to one. This separate
record is a proposed companion for migration. The A03 validator checks the
manifest and optional example outputs. The settings record is outside its scope. Its version is independent of the legacy metadata version.

| Legacy option | Companion setting | Meaning |
|---|---|---|
| `--analyses`, `diffusion --estimators` | `config.analyses`, `resolved_analyses` | Keep requested names and expanded dependencies. `all` resolves to eight trajectory analyses. `everything` adds both dense estimators. `desolvation` includes `hbonds-water`. Both hydrogen-bond names share one calculation. |
| `-b`, `-e`, `--stride`, `--nblocks` | `begin_ns`, `end_ns`, `stride`, `nblocks` | Inclusive limits in ns. Stride selects trajectory frames only. Blocks partition samples within a run. `xi` defaults to 60 ns and stride 10. `run` defaults to the first frame and stride 1. The default block count is five for `run` and four for `diffusion`. |
| `--peptide`, `--membrane`, `--water`, `--phosphate`, `--chol-ref` and other selections | `peptide`, `membrane`, `water`, `phosphate`, `chol_ref` and related config entries | Preserve selection expressions and verify resolved atom indices against the map. A lipid-only segment cannot provide a peptide-centered measurement. |
| `--proximal-sign`, `--xi-box-margin`, `--proximal-check-min-xi` | `proximal_sign`, `xi_box_margin`, `proximal_check_min_xi` | Record the approached side and the two distances in nm. The approached side and the pull projection are independent. |
| `desolvation --shell-cutoff`, `--da-cutoff` | `shell_cutoff`, `hbond_da_cutoff` | Divide Å by ten. The corresponding `run` flags `--shell-cutoff-nm` and `--hbond-da-cutoff-nm` already use nm. |
| `xi --da-cutoff`, `--angle-cutoff`, `--water-hydrogen` | `hbond_da_cutoff`, `hbond_angle_cutoff`, `water_hydrogen`, `min_h_charge` | The xi cutoff is in nm and the angle in degrees. The legacy xi profile defaults to all bonded polar water hydrogens and no peptide hydrogen charge threshold. |
| `desolvation --radius`, `--radius-lat`, `--half-width`, `--zmax`, `--zbin` | `cylinder_radius`, `adaptive_radius`, `core_half_width`, `desolvation_zmax`, `desolvation_zbin` | All in nm. The xi profile maps its own `--zmax` and `--zbin` to `electrostatics_zmax` and `electrostatics_zbin`. |
| `--pull-column`, `--series-format`, `--coordinate-scale-to-nm`, `--series-time-origin-ps`, `--sample-dt-fs` | `pull_column`, `series_format`, `coordinate_scale_to_nm`, `series_time_origin_ps`, `sample_dt_fs` | The GROMACS column is one-based. Retain any explicit non-GROMACS scale. A generated first timestamp for untimed input is separate from the segment clock offset. Apply each conversion once. |

For the remaining matrix flags, keep their normalized
[`AnalysisConfig` values](../src/pemia/models.py). For example,
`--salt-cutoff` maps to `salt_cutoff` in nm, `--pacf-cutoff` to
`pacf_cutoff` as a normalized correlation threshold, and `--max-lag-ps` to
`max_lag_ps` in ps. Use the [parser](../src/pemia/cli.py) for profile-specific
defaults and aliases.

## Interpret existing output safely

1. Join `_windows.tsv` to the original label map within each invocation. Preserve the unrounded `_mean` and `_sem` columns, block identities and diagnostics. A window summary cannot reconstruct individual events. Missing selections, invalid geometry and undefined ratios need explicit reasons even when a legacy file contains a zero or a nonfinite number.
2. Use whole-peptide COM height minus membrane COM height for signed depth. In a diffusion-only run, the legacy `xi_measured_nm` field contains the native mean pull projection. Keep dense-only records in legacy mode until a dedicated contract exists. Never invent topology, trajectory frames, timestamps or measured depth to fill a manifest. Compare signed values only after matching groups, projection, units and times. Restrained PACF and VACF estimates have no direct interpretation as unbiased lateral diffusion.
3. Require every active circular radius to be strictly below half the shorter lateral edge on each eligible frame. The standalone [P03 radial support rule](radial-support.md) remains separate.
4. Preserve the [P01 to P05 safeguards](p05-compatibility.md). Check cutoff provenance and duplicate diffusion blocks before filtering failures. Keep nominal and nearest-zero windows separate. Retain the charge correction on each interval's supported bins. Legacy summary-only records cannot supply a paired block error.

The existing electrostatic output writer needs at least one eligible bulk
reference window for relative results. A guard and core alone can test
manifest identity without establishing a bulk reference, a complete
profile or a kinetic estimate.
