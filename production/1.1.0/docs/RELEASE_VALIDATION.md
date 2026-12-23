# Release validation

## 1.1.0 — 2026-08-18

Release `1.1.0` was packaged after the following checks:

- 165 modular tests passed, including dense input, CPU/full/chunked/direct FFT,
  GPU failure/fallback, PACF/VACF, legacy/corrected fitting, CLI, output,
  checkpoints, multiprocessing, logging, and periodic geometry.
- All 46 frozen desolvation-rev2 and 121 frozen xi-rev6 tests passed. Total:
  332 passing tests; two optional MDAnalysis real-reader tests were discovered
  and skipped because those packages are unavailable in this container.
- All 64 Python source/test/tool/legacy files parsed successfully.
- A PEP 517 wheel built offline and installed in a clean system-site-packages
  virtual environment. Module, console, diffusion profile, list, and FFT smoke
  checks reported version `1.1.0`.
- Wheel SHA-256:
  `fd3b77e901603508d871304b233d5b625fdb3c05df4159a094426d35996c7cfe`.
- The recovered 60–80 ns portion of the supplied 2 fs NPAT pullx reproduced
  both historical PACF blocks bit-for-bit. VACF reproduced the valid first
  block to 2.6e-21 cm²/s and retained the expected second-block root failure.
- Corrected first-block VACF completed with standard R² 0.99669 versus the
  misleading legacy R² 0.999987, exercising the corrected root grid and fit.
- The received `acf_data.tar.gz` copy failed gzip integrity and ended at
  81.88978 ns; requested-end validation now rejects that truncation. Full
  four-block expected values and a validator are bundled for an intact copy.
- The four frozen A1 source/test hashes remain unchanged from 1.0.0/1.0.1.

The production gate at the end of this document still applies to real A1
topology/trajectory behavior and to GPU hardware not present here.

## 1.0.1 — 2026-08-18

Release `1.0.1` was packaged after the following checks:

- 127 modular unit, numerical-parity, output, CLI, checkpoint, logging,
  multiprocessing, and periodic-geometry tests passed.
- All 46 frozen desolvation-rev2 tests and all 121 frozen xi-rev6 tests passed,
  for 294 passing tests in total.
- Ion-density and lipid-demixing outputs were invariant after translating and
  wrapping a centered configuration to an x/y box corner.
- A synthetic NPT box contraction passed while the far radius was below the
  half-box limit and failed on the exact first frame reaching that limit.
- The two real-reader integration tests were discovered and skipped because
  MDAnalysis/MDAnalysisTests are not installed in the packaging container.
- All 53 Python source/test files parsed successfully with the Python AST.
- A PEP 517 wheel was built and installed without dependency download; the
  installed module, console command, profile-version commands, and help entry
  points all reported version `1.0.1` successfully.
- Serial/spawn scheduler parity remained covered by the passing modular suite.
- The four frozen rev2/rev6 source/test hashes remained unchanged from 1.0.0.

The production acceptance gate below remains required for real A1 topology and
trajectory behavior.

## 1.0.0 — 2026-08-16

Release `1.0.0` was packaged after the following checks:

- 118 modular unit, numerical-parity, output, CLI, checkpoint, logging, and
  multiprocessing tests passed.
- All 46 frozen desolvation-rev2 tests passed.
- All 121 frozen xi-rev6 tests passed.
- The two real-reader integration tests were discovered and skipped because
  MDAnalysis/MDAnalysisTests are not installed in the packaging container.
- All 52 Python source/test files parsed successfully with the Python AST.
- PEP 517 editable-wheel construction and installation completed with no
  dependency download (`--no-index --no-deps --no-build-isolation`).
- Installed, source-tree, module, profile-version, help, and analysis-list CLI
  entry points were exercised.
- The serial and spawned schedulers produced identical deterministic test
  results; the real MDAnalysis spawned parity test is available through
  `A1_RUN_SLOW_INTEGRATION=1 python3 run_tests.py`.

The frozen source copies match the recovered revisions byte-for-byte:

| File | SHA-256 |
|---|---|
| `a1_desolvation_rev2.py` | `1aca4a6bce20d732af92584192e3fea4ae2bcc8cb1e346293f9e32d772b63841` |
| `test_a1_desolvation_rev2.py` | `7144d545f3a3ed232b786c73a1bc105e8568dc00df87845e76533df4d8754deb` |
| `a1_xi_resolved_rev6.py` | `1d36c54c78f5aa617ce6399df287e851095d7796c73490dd6030bbdbdac8b701` |
| `test_a1_xi_resolved_rev6.py` | `6b0c87764c9c9b774acfad4e0acb20afcf4f41f8d6910b60d4ed45ec7435c6c0` |

## Production acceptance gate

The packaging container cannot certify reader/topology behavior without
MDAnalysis or the A1 trajectories. In the production environment, run:

```bash
python3 -m pip install -e '.[test]'
A1_RUN_SLOW_INTEGRATION=1 python3 run_tests.py
a1 @your-system.args --dry-run -v
```

Then run one representative window through both frozen scripts and the new
engine with identical frames and use `tools/compare_legacy_tables.py`. This is
the final acceptance gate before replacing an existing production workflow.
