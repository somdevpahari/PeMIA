# Changelog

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
