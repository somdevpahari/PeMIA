# Compatibility review for P01 through P05

The cumulative build includes P01 through P05. Its bundled wheel still
reports the base package version `1.4.0`. Use the [validation record](../validation/cpu-results.json)
and the branch commit to distinguish this unreleased build. Install in a
fresh environment. A same-version installation may otherwise stay in place.
The standalone relaxation script runs from the checkout.

## What changes for existing workflows

| Area | Preserved behavior | Changes to check |
|---|---|---|
| P01, [PACF sensitivity](PERMEABILITY.md#reusing-saved-cutoff-sensitivities) | Default PACF integration, primary point-only calculation, independent VACF checks | An explicit sensitivity cutoff requires matching metadata and diffusion blocks. Invalid requests fail before writing scientific outputs. The selected point estimate and ensemble use the same complete profiles. Inspect JSON provenance for exclusions. |
| P02, [electrostatics](OUTPUTS.md#nominal-core-and-nearest-zero) | Geometric central diagnostic, full-profile estimates, existing table columns | An optional nominal label and paired records appear in metadata and the summary. Signed depth then label resolve exact ties. Use the exact same system, label and estimator for paired errors. |
| P03, [radial support](radial-support.md) | Original radial XVG, raw time series, plane reference and drift rules | Outer edges must fit all accepted tail frames. Read the appended legacy columns for the previous decision and the support TSV for excluded bins. Parse the summary by column name. The last column has changed. |
| P04, [neutralization](SCIENTIFIC_CONTRACTS.md) | Default counterion removal and uncorrected profiles | Jellium now neutralizes the actual mean density on each interval's occupied bins. Varying area or changing support may change the potential and couplings. Check full and block residuals. |

P05 also restores the Python output writer for legacy results that contain
both coupling summaries and no electrostatic block arrays. These inputs
retain their tabulated values and an empty central diagnostic. A request
for explicit paired reporting still needs block data. Partial or
inconsistent block arrays are rejected before any table is written.

Source changes invalidate older analysis checkpoints. Select a new output
prefix and keep the original results. Changing the nominal label alone on
the same build leaves the physics fingerprint unchanged. Existing trajectory
and PMF inputs need no conversion.

The final review also checked primary PACF and VACF tables containing
two rows for the same window and integer block ID. Earlier versions
could replace a draw or list an ID as both retained and excluded. The
reader now rejects duplicate keys before filtering on success status.
Four synthetic tests cover conflicting values and failed duplicates
for both estimators, including equivalent integer spellings.

## Repeat the comparison

Use the original wheel from the frozen tag and the candidate wheel in this
checkout. With the [test environment](testing.md) active and the release tag
available locally, run the following from the repository root.

```bash
reference=$(mktemp)
git show v1.4.0:dist/pemia-1.4.0-py3-none-any.whl > "$reference"
python tools/check_p05_compatibility.py "$reference"
rm "$reference"
sha256sum --check --quiet SHA256SUMS
bash tools/test_all.sh --full
```

The comparison checks the original wheel digest, verifies both imported
source identities and uses one synthetic two-window input for both builds.
It requires 18 byte-identical tables and profiles plus exact agreement of
157 fields in each window. Only elapsed time, frames per second and samples
per second are excluded from the master table. The metadata comparison
covers central and bulk diagnostics, crossovers, resolved analyses and
coordinate conventions. Repeating the calculation with an explicit
nominal label must preserve the same numeric outputs.

These checks cover the default demo, targeted synthetic cases and documented
changes. They cannot establish convergence, guarantee equivalence on all
datasets or reconstruct unavailable block uncertainties.
