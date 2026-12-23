# Changelog

## 1.4.0

- Unified the package, command and Python import under `pemia`. The source launcher is `run_pemia.py`.
- Preserved the original study distributions, commands and earlier change history in the [study snapshot](docs/study.md).
- Added a serial and parallel comparison for all registered analyses and a check that the wheel matches the source.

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
