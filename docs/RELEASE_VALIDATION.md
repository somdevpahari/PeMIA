# Historical validation reports

These reports describe earlier builds. The wheel hashes, skip counts and examples below belong to those builds. See the [current verification record](testing.md) for this package.

## 1.4.0 — 2026-10-21

Release `1.4.0` adds explicitly bounded, WHAM-histogram-supported diffusion
endpoint handling for permeability post-processing:

- 190 modular tests passed, including constant endpoint interpolation,
  strict/snap/support-clamp distance gates, histogram coordinate/support
  rejection, first-two-window model sensitivity, and an end-to-end CLI output
  fixture.
- All 167 frozen legacy tests passed. Both optional MDAnalysis integration tests
  were discovered and skipped because `MDAnalysisTests` is not installed in the
  build runtime. Total: 357 passed and two skipped.
- Real source-tree validation succeeded for all three supplied POPC:chol
  systems with both PACF and VACF and 400 PMF-bootstrap × diffusion-block draws
  per estimator. Accepted lower extensions were 0.0320399 nm (LTX-315),
  0.0210687 nm (LTX-R2R6-Bip8), and 0.106409 nm (LTX-R2R6).
- Minimum relative combined histogram counts in the extended bins were
  0.476849, 0.892177, and 0.0402595, respectively, all above the declared 0.01
  threshold. Minimum contributing-window counts were three, two, and three.
- The deterministic PACF endpoint-model spans were 1.223-fold, 1.206-fold, and
  1.666-fold, respectively. These are exported separately from the statistical
  uncertainty ensemble.
- The built wheel installed into an isolated target, reported version `1.4.0`,
  exposed the new CLI controls, and reproduced the source-tree LTX-315 summary
  byte-for-byte.
- Wheel SHA-256:
  `d848e171a0d66c3f79a7e7e707989faad3ac93686cb999add3e4572e037e0025`.

## 1.3.3 — 2026-09-20

Release `1.3.3` corrects the combined-figure plotting scope from `1.3.2`:

- The cutoff-focused solvent ACF x-range is now applied in both the individual
  solvent figure and the solvent row of the combined overview. Core and surface
  remain on the complete configured block-lag range.
- The LTX-315/POPE/POPG v1.3.1 curve table was used for a no-recalculation
  visual regression: the combined solvent ACF spans 0--0.10 ns while combined
  core and surface ACFs remain at 0--2 ns.
- An INFO log line records the displayed solvent range and unchanged
  calculation lag for every plotted run.
- 183 modular tests and all 167 frozen legacy tests passed (350 total); the two
  optional MDAnalysis real-reader integration tests were discovered and
  skipped because their external fixtures are unavailable here.
- The wheel installed into an isolated target and reported version `1.3.3`.
  Wheel SHA-256:
  `a30fd663bc4f225dc98ee1a9d73ede9bcef9b2daa4798a2065441e3f409881ce`.

## 1.3.2 — 2026-09-20

Release `1.3.2` was packaged after the following checks:

- 183 modular tests passed, including a new deterministic solvent-focus limit
  test. All 46 frozen desolvation-rev2 and 121 frozen xi-rev6 tests passed.
  Total: 350 passing tests; two optional MDAnalysis real-reader tests were
  discovered and skipped because those packages are unavailable here.
- The individual solvent figure was regenerated from the uploaded
  LTX-315/POPE/POPG v1.3.1 curve table. Its ACF and running-D panels both span
  0--0.10 ns, retaining all four cutoff endpoints; the combined overview was
  independently confirmed to retain its complete 0--2 ns ACF range.
- No correlation or integration was recomputed for the visual test, and no
  scientific value changed. The v1.3.1 curve table was used only to validate
  v1.3.2 figure framing.
- The wheel built offline and reported version `1.3.2` after isolated
  installation. Wheel SHA-256:
  `cc412600556299889030ab879c4c1435a02381a14cc149a2d2cf226e151ec418`.
- All frozen A1 source/test hashes remain unchanged from earlier releases.

## 1.3.1 — 2026-09-20

Release `1.3.1` was packaged after the following checks:

- 182 modular tests passed, including explicit representative-label pinning,
  xi-only figure titles, first-at-or-below-cutoff stopping, later-rebound
  exclusion, unreached-cutoff status, CLI wiring, and headless block-focused
  plotting.
- All 46 frozen desolvation-rev2 and 121 frozen xi-rev6 tests passed. Total:
  349 passing tests; two optional MDAnalysis real-reader tests were discovered
  and skipped because those packages are unavailable in this container.
- All 82 Python source/test/tool/legacy files compiled successfully.
- The wheel built offline, installed into an isolated target, and its module
  and `acf-diagnostics` help entry points reported version `1.3.1` and all new
  flags.
- Wheel SHA-256:
  `d1fb0a04006ea51ec1ac2ba719e11a3f36dc6e24194271908c3127a0fa014434`.
- The supplied LTX-315/POPE/POPG table and PMF resolved
  `xi_measured=-xi_PMF`; with `--core-window w001`, representatives are `w001`
  (+0.0956203 nm), `w029` (+2.0306025 nm), and `w068` (+4.9993770 nm).
- The new block-focused layout was rendered and visually inspected against the
  uploaded LTX-315 decimated ACF curves. The raw `w001` pullx series is not in
  the review bundle, so its scientific correlation must be recomputed on the
  production node rather than inferred from `w000`.
- All frozen A1 source/test hashes remain unchanged from earlier releases.

GPU hardware was not present in this packaging environment. The diagnostic
command reuses the tested explicit CuPy backend and CPU-fallback policy; the
production CUDA node remains the hardware acceptance gate.

## 1.3.0 — 2026-09-19

Release `1.3.0` was packaged after the following checks:

- 177 modular tests passed, including new representative selection,
  mixed-resolution curve decimation, PMF sign, non-overlap, CLI, strict output,
  provenance, and headless PNG plotting tests.
- All 46 frozen desolvation-rev2 and 121 frozen xi-rev6 tests passed. Total:
  344 passing tests; two optional MDAnalysis real-reader tests were discovered
  and skipped because those packages are unavailable in this container.
- All 82 Python source/test/tool/legacy files parsed successfully.
- The wheel built offline and installed in a clean system-site-packages virtual
  environment. Module, console, and `acf-diagnostics` entry points reported
  version `1.3.0`; the installed package imported the new subpackage.
- Wheel SHA-256:
  `9b5c1fc561aa2648c2a59deb81315629a30e3605c4c6627ea0339b878cb7fe8b`.
- Synthetic OU-like pull coordinates exercised full and block correlations,
  running-D curves, cutoff/tail/stationarity warnings, progress/ETA logging,
  combined and individual plots, TSV data, and strict metadata.
- The supplied LTX-315/POPE/POPG PMF and A1 table automatically resolved
  `xi_measured=-xi_PMF` and selected `w000` (-0.0777 nm), `w029` (2.0306 nm),
  and `w068` (4.9994 nm) for core, surface, and solvent. The uploaded result
  bundle did not contain the three raw pullx series, so real long-lag figures
  remain a production-node run rather than a packaging claim.
- All wheel/source hashes verified, and the four frozen A1 source/test hashes
  remain unchanged from earlier releases.

GPU hardware was not present in this packaging environment. The diagnostic
command reuses the already tested explicit CuPy backend and CPU-fallback policy;
the production CUDA node remains the hardware acceptance gate.

## 1.2.0 — 2026-09-18

Release `1.2.0` was packaged after the following checks:

- 174 modular tests passed, including nine new analytic, input-validation,
  saved-cutoff, uncertainty, XVG, and end-to-end permeability tests.
- All 46 frozen desolvation-rev2 and 121 frozen xi-rev6 tests passed. Total:
  341 passing tests; two optional MDAnalysis real-reader tests were discovered
  and skipped because those packages are unavailable in this container.
- All 74 Python source/test/tool/legacy files parsed successfully.
- A PEP 517 wheel built offline and installed in a clean
  system-site-packages virtual environment. Module, console, permeability
  version, and real LTX-315/POPE:POPG post-processing smoke checks reported
  version `1.2.0`.
- Wheel SHA-256:
  `727902aeca07084be97ebbb5ff65834d37e1bc1844244c4d6b1d401379954601`.
- The real smoke test read 100 WHAM profiles and four A1 diffusion blocks,
  produced 400 propagated draws, automatically resolved `xi=-xi_PMF`, kcal/mol,
  and 310.15 K, and wrote a provisional PACF result of
  `1.5732105551757513e-10 cm/s` for an explicitly symmetric full path.
- PNG/PDF figure generation, log-space resistance integration, no-extrapolation
  coverage, strict JSON metadata, saved 0.005 PACF cutoff reuse, input hashes,
  and source-wheel installation were exercised.
- The four frozen A1 source/test hashes remain unchanged from earlier releases.

The result is deliberately provisional because the supplied current run has
70 tail-warning windows, 18 stationarity-warning windows, and four PACF blocks
at the lag cap. Longer-run acceptance remains a scientific gate rather than a
software-packaging failure.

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
