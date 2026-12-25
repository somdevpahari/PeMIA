# Changelog

## Unreleased

- **A03** adds a [draft exchange contract](docs/a03-contract.md), [compatibility matrix](docs/a03-compatibility.tsv) and standalone checker for a synthetic panel with two replicas and two umbrella windows. The full CPU workflow runs the new contract checks. Installed commands, package sources and the bundled wheel are unchanged.

- **P01** requires matching inputs for saved PACF sensitivity estimates. Point estimates and uncertainty draws use the same complete block profiles. Duplicate window and block keys now fail for primary PACF, sensitivity PACF and VACF runs.
- **P02** adds `--nominal-core-label`, preserves the nearest-zero diagnostic and records paired block differences for each window.
- **P03** checks radial bin edges on every accepted tail frame. The standalone relaxation summary retains legacy decisions and adds a per-bin support table. Read the summary by column name.
- **P04** neutralizes the actual mean density on the occupied bins of each interval for optional jellium calculations. Counterion removal remains the default.
- **P05** preserves summary-only Python output and adds a [wheel comparison and migration guide](docs/p05-compatibility.md). The wheel keeps the base version string. Use the [validation record](validation/cpu-results.json) to distinguish it from the frozen v1.4.0 release.

## 1.4.0

- Unified the package, command and Python import under `pemia`. The source launcher is `run_pemia.py`.
- Preserved the original study distributions, commands and earlier change history in the [study snapshot](docs/study.md).
- Compared serial and parallel results for all registered analyses. Added release checks for the bundled wheel, its documentation, license and digest.
- Matched the [example input lists](examples/README.md) to the study manifest and added a regression test for the file and label pairs. The run templates now assume 0 to 40 ns after resetting the time origin.
- Clarified installation, supported cell geometry, coordinate signs, timestamp scanning, parallel execution and the scope of the study tools.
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
- Added unit and end-to-end tests plus a documented POPC:chol command template.
