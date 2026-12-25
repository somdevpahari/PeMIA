# Resistance and permeability post-processing

For the physical model see [Marrink and Berendsen (1994)](https://doi.org/10.1021/j100066a040) and [Mazzanti and Ha-Duong (2023)](https://doi.org/10.3390/ijms24055021). Endpoint policies and QC thresholds are implementation choices. No absolute permeability ranking is reported for the 15-system study.

## Scope

`pemia permeability` combines an existing WHAM PMF with the diffusion profile
already written by PeMIA. It does not reopen a trajectory or recompute a
correlation function. The implementation supersedes the archived
`compute_perm_profiles_v3.py` workflow while retaining its physical model and
adding unit/sign validation, uncertainty propagation, QC, provenance, and
figures.

Required inputs:

- the WHAM PMF (`profile*.xvg`);
- the PeMIA master table (`*_windows.tsv`).

Strongly recommended inputs:

- WHAM whole bootstrap profiles (`bsProfs*.xvg`);
- the matching WHAM umbrella histogram (`histo*.xvg`) when using
  `--coverage-policy support-clamp`;
- PeMIA diffusion blocks (`*_diffusion_blocks.tsv`);
- PeMIA metadata (`*_metadata.json`).

`bsResult*.xvg` contains pointwise standard deviations but not the correlated
profiles. It is not substituted for `bsProfs`, because independently sampling
each xi bin would destroy the PMF's spatial covariance.

## Model and units

The inhomogeneous solubility-diffusion model is

$$
r(\xi)=\frac{\exp[W(\xi)/(RT)]}{D(\xi)},\qquad
R=\int r(\xi)\,d\xi,\qquad P=R^{-1}.
$$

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

PeMIA diffusion uses `xi_measured`, positive from the bilayer center toward bulk.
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
silently clamped. Coverage handling is an explicit scientific choice:

| Policy | Behaviour | Intended use |
|---|---|---|
| `strict` | Reject any uncovered PMF endpoint | Default and strongest contract |
| `snap` | Hold nearest endpoint D across at most `--endpoint-tolerance-nm` (default 0.001 nm) | Numerical coordinate mismatch only |
| `support-clamp` | Preserve the PMF and hold nearest endpoint D across a bounded, histogram-supported interval | Sampled core bins whose window-mean coordinate lies away from the endpoint |
| `overlap` | Delete uncovered PMF bins | Diagnostic comparison only; unsafe when deleted bins dominate resistance |

`support-clamp` requires `--pmf-histogram`. Every extended PMF bin must match a
histogram bin, have at least `--min-histogram-relative-count` of the maximum
combined histogram count (default 0.01), and have at least
`--min-histogram-contributors` nonzero window columns (default 1). Each endpoint
extension is also limited by `--max-support-extension-nm` (default 0.12 nm).
These checks establish positional sampling support for the PMF; they do not
claim that a histogram independently determines kinetics.

Within an accepted extension, the primary calculation uses the nearest
measured diffusion value. The same rule is applied separately to every
diffusion time block. A deterministic coverage-model sensitivity range is also
reported by bounding the extended D with the first two measured endpoint
windows. This range is kept separate from the PMF-bootstrap × diffusion-block
statistical interval and must not be described as another confidence interval.

## Recommended command for the current LTX-315/POPE:POPG data

The uploaded PMF is a one-leaflet profile from approximately 5 nm in bulk to
the bilayer center. For a symmetric transbilayer estimate:

```bash
pemia permeability \
  --pmf profile_cumulative_40_ltx_pope_popg.xvg \
  --pmf-bootstrap bsProfs_cumulative_40_ltx_pope_popg.xvg \
  --windows pemia_ltx-315_pope_popg_windows.tsv \
  --diffusion-blocks pemia_ltx-315_pope_popg_diffusion_blocks.tsv \
  --metadata pemia_ltx-315_pope_popg_metadata.json \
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

## Histogram-supported POPC:chol command

The current POPC:chol profiles have sampled PMF bins closer to the bilayer
center than the mean coordinate assigned to the first diffusion window. They
can be post-processed without new MD or a new ACF calculation:

```bash
pemia permeability \
  --pmf profile_cumulative_40_SYSTEM.xvg \
  --pmf-bootstrap bsProfs_cumulative_40_SYSTEM.xvg \
  --pmf-histogram histo_cumulative_40_SYSTEM.xvg \
  --windows pemia_SYSTEM_windows.tsv \
  --diffusion-blocks pemia_SYSTEM_diffusion_blocks.tsv \
  --metadata pemia_SYSTEM_metadata.json \
  -o permeability_SYSTEM \
  --path symmetric-full \
  --estimators both \
  --pmf-x-sign auto \
  --pmf-zero bulk --bulk-min 4.7 \
  --interpolation log-linear \
  --coverage-policy support-clamp \
  --max-support-extension-nm 0.12 \
  --min-histogram-relative-count 0.01 \
  --min-histogram-contributors 1 \
  --qc-policy warn \
  --plot-formats png,pdf \
  -v
```

Use the matching `profile`, `bsProfs`, `histo`, window, block, and metadata
files from the same system and analysis interval. Do not raise an extension or
lower a histogram threshold merely to force a calculation; any override is
recorded in metadata and must be justified. Apply one declared rule across all
systems being compared.

## Uncertainty

Each WHAM bootstrap dataset is retained as one whole PMF profile. Each PeMIA time
block is retained as one whole diffusion profile across xi. The uncertainty
ensemble is their Cartesian product. With 100 WHAM profiles and four diffusion
blocks, 400 scalar permeability draws are written.

This preserves variation along xi within each supplied profile. It assumes the
PMF and diffusion ensembles can be combined independently. The 400 combinations
are not 400 independent simulations: the diffusion side still has only four
time blocks. Report the interval as a propagated sensitivity/uncertainty
interval, alongside the point profile and block count.

The point estimate uses the primary PMF. By default it takes mean diffusion
from the master table. Selecting a saved PACF cutoff changes the source of
the PACF point estimate and its time-block profiles as described below.
The summary separately reports the ensemble median, bounds, geometric mean,
and log10 values. Because permeability can be highly skewed, the median and
log10 interval are normally more informative than an arithmetic mean.

### Block identity

Every participating window label and integer block ID must identify a single
row, for both PACF and VACF. For example, block IDs `0` and `00` denote
the same block. A duplicate stops the run even if one row failed or the
QC policy is `ignore`. Correct the source table before calculating
permeability. The same block ID can occur in different windows.

## Reusing saved cutoff sensitivities

The default saved PACF grid is 0.02, 0.01, 0.005, 0.001 and 0. The explicit
value 0 selects the full available lag. Omitting the option keeps the
primary calculation, which can still run with only a PMF and a window table.
To select a saved cutoff, use matching files from the same analysis.

```bash
pemia permeability --pmf profile.xvg --windows trial_windows.tsv \
  --diffusion-blocks trial_diffusion_blocks.tsv --metadata trial_metadata.json \
  --path symmetric-full --estimators pacf --pacf-sensitivity-cutoff 0.005 \
  --out trial_pacf_005
```

Both supporting files and the PACF estimator are required, including under
`--qc-policy ignore`. The requested threshold must be finite, in [0, 1)
and unambiguous. PeMIA checks the original grid when available because the
legacy writer stores keys with six significant digits. A missing key on an
eligible block, conflicting records or duplicate identifiers stop processing
before scientific outputs are written.

Window labels and block IDs link the records. Each retained block must have
successful status and a finite positive selected D for every participating
window. Failed blocks and explicit null estimates remove the entire profile.
The minimum is `--min-valid-blocks`, then the metadata setting, then two.
PeMIA uses the same retained IDs for the pointwise mean D and for the
uncertainty ensemble. A mixed run retains the independent VACF checks.

The permeability JSON records the source, primary cutoff when known,
requested and applied cutoffs, retained and excluded IDs and rejection
reasons for each estimator. The primary lag-cap count is separate. When a
different saved cutoff has no lag diagnostics, the result marks them
unavailable and does not reuse the primary warning.

A cutoff absent from metadata, a different maximum physical lag,
or a new decay fit requires rerunning `pemia diffusion` from pullx. Raw correlation
curves are useful for visual diagnosis but are not required for the standard
resistance integral.

## QC and failure behavior

`--qc-policy warn` writes results and marks them `PROVISIONAL` when diffusion
tail, stationarity, lag-cap, incomplete-block, or VACF-fit warnings exist.
`strict` rejects such input; `ignore` retains the messages without the
provisional label. Non-positive diffusion, an unapproved or unsupported
endpoint extension, malformed units, missing requested cutoff data, and too
few complete block profiles are always fatal because they invalidate the
calculation.

The current LTX-315/POPE:POPG dataset is intentionally marked provisional:
all 70 windows carry a 2 ns tail warning, 18 carry a stationarity warning, four
PACF blocks reach the lag cap, and 72 VACF blocks have R² below 0.5. These flags
do not prove the estimates are wrong, but they prevent a defensible final
permeability claim until the longer trajectories and lag-convergence checks are
analyzed.

## Outputs

For each estimator, the command writes:

- `*_permeability_profile.tsv`: PMF, D, log10 local resistance density,
  cumulative resistance, uncertainty bands, and an endpoint-extension flag at
  every xi;
- `*_permeability_draws.tsv`: every PMF-profile × diffusion-block scalar draw;
- `*_permeability_overview.png/.pdf`: four-panel PMF, D, local resistance, and
  cumulative-resistance diagnostic.

System-level files are:

- `*_permeability_summary.tsv`: one compact row per estimator, including
  histogram coverage and the separate endpoint-model sensitivity range;
- `*_permeability_summary.txt`: readable choices, estimates, intervals, and QC;
- `*_permeability_metadata.json`: exact command, hashes, formula contract,
  resolved units/sign/path, dependencies, QC, and output paths;
- `*_permeability.log`: timestamped phase, result, warning, and timing records.

Post-processing is vectorized and normally finishes in seconds. GPU execution
and multiple window workers would add overhead rather than speed it up; those
options belong to the earlier ACF calculation, not this integral.
