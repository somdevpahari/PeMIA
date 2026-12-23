# Resistance and permeability post-processing

## Scope

`a1 permeability` combines an existing WHAM PMF with the diffusion profile
already written by A1. It does not reopen a trajectory or recompute a
correlation function. The implementation supersedes the archived
`compute_perm_profiles_v3.py` workflow while retaining its physical model and
adding unit/sign validation, uncertainty propagation, QC, provenance, and
figures.

Required inputs:

- the WHAM PMF (`profile*.xvg`);
- the A1 master table (`*_windows.tsv`).

Strongly recommended inputs:

- WHAM whole bootstrap profiles (`bsProfs*.xvg`);
- A1 diffusion blocks (`*_diffusion_blocks.tsv`);
- A1 metadata (`*_metadata.json`).

`bsResult*.xvg` contains pointwise standard deviations but not the correlated
profiles. It is not substituted for `bsProfs`, because independently sampling
each xi bin would destroy the PMF's spatial covariance.

## Model and units

The inhomogeneous solubility-diffusion model is

\[
r(\xi)=\frac{\exp[W(\xi)/(RT)]}{D(\xi)},\qquad
R=\int r(\xi)\,d\xi,\qquad P=R^{-1}.
\]

`W` is bulk-referenced in kcal/mol, `D` is in cm²/s, and xi is converted from
nm to cm during quadrature. Therefore local resistance density has units
s/cm², integrated resistance has units s/cm, and permeability has units cm/s.
The trapezoidal integral is evaluated in log space so a high barrier does not
overflow before `log10(P)` is available.

The PMF additive constant is physically consequential in this formula. The
default `--pmf-zero bulk --bulk-min 4.7` subtracts the mean PMF in the bulk
region independently from the primary profile and from every bootstrap
profile. Other explicit choices are `right`, `left`, and `none`.

## Coordinate and path choices

A1 diffusion uses `xi_measured`, positive from the bilayer center toward bulk.
The historical WHAM inputs use the opposite sign. `--pmf-x-sign auto` selects
the sign with uniquely better diffusion-grid coverage and records the choice;
an ambiguous profile is rejected and requires `as-is` or `negate`.

`--path` is mandatory because the same integral has different physical meaning
for a half profile and a complete transbilayer profile.

| Value | Input domain | Reported resistance |
|---|---|---|
| `half` | One center-to-bulk leaflet | Integral once; a half-path result |
| `symmetric-full` | One center-to-bulk leaflet in a symmetric bilayer | Twice the half resistance; permeability is halved |
| `full` | A supplied full transbilayer coordinate | Integral once over the supplied full domain |

Use `symmetric-full` only when the two leaflets and the permeation path can be
treated as equivalent. Do not double a profile that already spans both bulks.

By default, the complete requested PMF interval must be covered by diffusion,
and internal gaps larger than the configured limits are fatal. No endpoint is
silently clamped. `--coverage-policy overlap` explicitly trims to overlap and
records a QC warning.

## Recommended command for the current LTX-315/POPE:POPG data

The uploaded PMF is a one-leaflet profile from approximately 5 nm in bulk to
the bilayer center. For a symmetric transbilayer estimate:

```bash
a1 permeability \
  --pmf profile_cumulative_40_ltx_pope_popg.xvg \
  --pmf-bootstrap bsProfs_cumulative_40_ltx_pope_popg.xvg \
  --windows a1_ltx-315_pope_popg_windows.tsv \
  --diffusion-blocks a1_ltx-315_pope_popg_diffusion_blocks.tsv \
  --metadata a1_ltx-315_pope_popg_metadata.json \
  -o permeability_ltx-315_pope_popg \
  --path symmetric-full \
  --estimators both \
  --pmf-x-sign auto \
  --pmf-zero bulk --bulk-min 4.7 \
  --interpolation log-linear \
  --qc-policy warn \
  --plot-formats png,pdf \
  -v
```

The PMF header supplies 310.15 K and kcal/mol, so no temperature or unit flag
is required for these files. Supplying the flags is allowed; a disagreement
with the header is retained as a QC warning.

PACF is currently the primary estimator. `--estimators both` is useful as a
method-sensitivity comparison, but disagreement between PACF and VACF is not a
confidence interval and should not be averaged away.

## Uncertainty

Each WHAM bootstrap dataset is retained as one whole PMF profile. Each A1 time
block is retained as one whole diffusion profile across xi. The uncertainty
ensemble is their Cartesian product. With 100 WHAM profiles and four diffusion
blocks, 400 scalar permeability draws are written.

This preserves variation along xi within each supplied profile. It assumes the
PMF and diffusion ensembles can be combined independently. The 400 combinations
are not 400 independent simulations: the diffusion side still has only four
time blocks. Report the interval as a propagated sensitivity/uncertainty
interval, alongside the point profile and block count.

The point estimate always uses the primary PMF and master-table mean diffusion.
The summary separately reports the ensemble median, bounds, geometric mean,
and log10 values. Because permeability can be highly skewed, the median and
log10 interval are normally more informative than an arithmetic mean.

## Reusing saved cutoff sensitivities

The current metadata stores PACF block values for cutoffs 0.02, 0.01, 0.005,
0.001, and 0. A saved alternative can be post-processed without the raw ACF:

```bash
a1 permeability ... \
  --estimators pacf \
  --pacf-sensitivity-cutoff 0.005
```

Both the point diffusion profile and block ensemble are then rebuilt from that
saved cutoff. A cutoff absent from metadata, a different maximum physical lag,
or a new decay fit requires rerunning `a1 diffusion` from pullx. Raw correlation
curves are useful for visual diagnosis but are not required for the standard
resistance integral.

## QC and failure behavior

`--qc-policy warn` writes results and marks them `PROVISIONAL` when diffusion
tail, stationarity, lag-cap, incomplete-block, or VACF-fit warnings exist.
`strict` rejects such input; `ignore` retains the messages without the
provisional label. Non-positive diffusion, extrapolation, malformed units,
missing requested cutoff data, and too few complete block profiles are always
fatal because they invalidate the calculation.

The current LTX-315/POPE:POPG dataset is intentionally marked provisional:
all 70 windows carry a 2 ns tail warning, 18 carry a stationarity warning, four
PACF blocks reach the lag cap, and 72 VACF blocks have R² below 0.5. These flags
do not prove the estimates are wrong, but they prevent a defensible final
permeability claim until the longer trajectories and lag-convergence checks are
analyzed.

## Outputs

For each estimator, the command writes:

- `*_permeability_profile.tsv`: PMF, D, log10 local resistance density,
  cumulative resistance, and uncertainty bands at every xi;
- `*_permeability_draws.tsv`: every PMF-profile × diffusion-block scalar draw;
- `*_permeability_overview.png/.pdf`: four-panel PMF, D, local resistance, and
  cumulative-resistance diagnostic.

System-level files are:

- `*_permeability_summary.tsv`: one compact row per estimator;
- `*_permeability_summary.txt`: readable choices, estimates, intervals, and QC;
- `*_permeability_metadata.json`: exact command, hashes, formula contract,
  resolved units/sign/path, dependencies, QC, and output paths;
- `*_permeability.log`: timestamped phase, result, warning, and timing records.

Post-processing is vectorized and normally finishes in seconds. GPU execution
and multiple window workers would add overhead rather than speed it up; those
options belong to the earlier ACF calculation, not this integral.
