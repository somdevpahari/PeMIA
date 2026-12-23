# Archived ACFCalculator review and disposition

This is the implementation record for the supplied Python port. “Resolved”
means the new suite has code, validation, diagnostics, and a focused test; it
does not mean a noisy physical estimator is forced to succeed.

| Severity | Archived behavior/risk | Disposition in 1.1.0 |
|---|---|---|
| Critical | GROMACS default field 1 reads time as position | GROMACS coordinate column defaults to 2; column 1 is rejected |
| Critical | Timestamps discarded; CLI timestep could disagree silently | Timestamp spacing inferred and fully checked; override is an assertion |
| Critical | Malformed/nonfinite/restarted data silently skipped | Strict mode fails with file/row context; opt-in skips are counted |
| Critical | Pull-coordinate PBC jumps not detected | Finite step guard with actionable reconstruction guidance |
| Critical | VACF fit failure could be hidden behind successful process exit | Per-block status/reason, partial/all-failed counts, optional strictness, nonzero all-failed exit |
| High | Python alignment differs from C++; D(s) upper ranges differ | Named corrected, Python-legacy, and C++-legacy contracts |
| High | Reported R² used `sum(y²)` rather than centered total variance | Corrected mode reports standard R² and retains legacy R² for audit |
| High | Five-point smoothing reverses the last two points | Fixed only in corrected mode; historical order retained for reproduction |
| High | Negative-bound and smoothed first derivative were computed but unused | Both constrain corrected fit selection |
| High | Root scan removed nonfinite samples and could bridge gaps; exact zeros missed | Adjacent finite combined log/linear scan with exact-root handling |
| High | Inward root-adjustment loops were uncapped | Deterministic iteration bounds and explicit failure |
| High | VACF warning divided by position variance; signed negative tails escaped | Each tail normalized by its own zero lag and checked by absolute magnitude |
| High | Runtime state enforced with Python `assert` | Explicit typed exceptions remain active under `python -O` |
| High | Harmonic override silently assumed 1 amu and 298.15 K | k uses kJ mol⁻¹ nm⁻²; mass and temperature are mandatory |
| High | Output lag was an unlabeled integer and writes were non-atomic | Physical lag ps, roots/ranges/units/provenance, atomic publication |
| Medium | Power-of-two FFT could allocate large temporary arrays | SciPy fast length plus exact lag-limited chunked CPU FFT under a budget |
| Medium | D(s) used 5,000-point root scans and ~1,000-point ranges | Corrected combined grid and configurable fit density; legacy stays exact |
| Medium | `--gpu` silently fell back and pinned one CUDA package family | Explicit backend/device, memory check, opt-in logged fallback, user-matched CuPy |
| Medium | No batch scheduler, resume, or per-phase progress | Shared process runner/checkpoints and samples/blocks/Laplace rates with ETA |
| Medium | Time/s-range settings existed in API but not normal CLI | Physical `-b/-e`, max lag, cutoff sensitivity, and advanced `--ds-*` flags |
| Medium | Adjacent shell-script blocks shared one boundary unknowingly | Corrected half-open blocks; named inclusive-legacy mode |
| Medium | PACF/VACF and blocks had no validity-aware aggregation | Independent status, finite mean, SEM floor, and valid counts |
| Optional | General numeric regex rejected scientific notation | Native float parsing; tested scientific notation |
| Optional | CHARMM/NAMD/general migration formats had implicit timing/units | Retained with mandatory timestep and raw-to-nm scale |
| Optional | No direct/FFT equivalence, I/O, CLI, GPU, golden, or failure tests | Dedicated tests plus OU golden and supplied NPAT regression fixture |

The old method’s physical sensitivity is intentionally not “fixed” by choosing
one preferred answer. Full-lag and cutoff PACF estimates differ materially in
the supplied data, while half the historical VACF blocks cannot bracket the
required singularities. Version 1.1.0 makes that evidence inspectable.
