# Failure and continuation policy

The suite distinguishes estimator outcomes, window failures, and workflow
policy. This prevents one noisy VACF block from being confused with a corrupt
input or an unavailable GPU.

## Dense estimator outcomes

- PACF integration and VACF D(s) fitting are evaluated independently per block.
- A physical/numerical estimator failure records `failed`, `nan`, and a reason.
- Other valid estimator/block values remain in tables and metadata.
- A window is `partial` when some requested block estimators fail and `failed`
  when none succeed. Both remain completed artifacts, but an all-failed result
  makes the final CLI exit nonzero.
- `--require-all-estimators` promotes any such block failure to a window error.

Input parsing, timestamp inconsistency, coordinate jumps, invalid units,
resource exhaustion, and correlation-backend failures are window errors because
no trustworthy estimator input exists.

## Across windows

Default behavior is fail-fast: the first window exception aborts scheduling.
`--keep-going` records that window in `_failures.tsv`, continues independent
windows, writes all successful/partial results, and exits with status 2. Worker
exceptions are logged with tracebacks. Completed checkpoints remain resumable.

## Exit codes

| Code | Meaning |
|---:|---|
| 0 | Requested workflow completed; partial estimators may be present unless strict mode was requested |
| 2 | CLI/configuration error, fail-fast abort, or one or more keep-going window failures |

Always inspect `diffusion_status`, valid block counts, warnings, and the failure
table rather than treating exit zero alone as scientific approval.

## Permeability post-processing

Malformed PMF/tables, ambiguous coordinate sign, unknown units/temperature,
non-positive diffusion, extrapolation, internal gaps, and too few complete
block profiles are fatal. `--qc-policy warn` instead permits non-fatal tail,
stationarity, lag-cap, and fit-quality warnings while marking every output
`PROVISIONAL`; `strict` promotes those warnings to failure. PACF and VACF can be
run as separate commands when method-specific failure isolation is required.

## Checkpoints and atomic publication

Only a completed window is checkpointed. The fingerprint includes scientific
options, source-tree hash, suite version, resolved analyses, and topology/
trajectory/pullx size and mtime. Final text/JSON and NPZ publication is atomic;
a terminated writer cannot leave a final-name half file.
