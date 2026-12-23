# Adding a dense-series estimator

Dense estimators are not MDAnalysis frame plugins. Keep input parsing,
correlation, formula fitting, orchestration, and publication separate so a new
method can be tested without a topology or CLI process.

## Extension checklist

1. Add a stable name to `registry.py` and place it in the dense-stage set.
2. Put its pure numerical formula in a focused module under `timeseries/`.
   Accept NumPy arrays plus explicit units; do not open files inside a formula.
3. Add configuration fields to `AnalysisConfig`, CLI flags, coupled validation,
   and fingerprint coverage. Defaults must be scientifically safe.
4. Call the formula from `timeseries/estimator.py` per block. Catch only
   expected estimator failures and emit status/reason; input/backend errors
   remain window failures.
5. Use a unique `series`, `blocks`, `diagnostics`, and `raw` namespace. The
   engine rejects collisions.
6. Add block-table fields and physical-axis writers only when needed. Text and
   JSON output must state units and remain atomic.
7. Emit throttled progress using a meaningful unit. Do not report a row index
   as physical time.
8. Add direct-formula tests, synthetic success/failure cases, CLI validation,
   output round trips, serial/spawn parity, and a versioned golden reference.

## Backend rules

Hardware selection belongs in `timeseries/correlation.py`, not a scientific
formula. A GPU failure must raise unless the user opted into fallback, and the
actual backend/fallback reason must be returned. Enforce a cost or memory guard
before allocating an asymptotically dangerous method.

## Review questions

- Are timestamps, units, and alignment explicit?
- Are missing/invalid blocks visible rather than compacted away?
- Does uncertainty preserve original time boundaries?
- Are legacy behaviors isolated behind a named mode?
- Can one estimator fail without deleting another estimator's valid result?
- Is every corrected-versus-legacy difference covered by a focused test?
- Can a user reproduce the result from metadata and input signatures?
