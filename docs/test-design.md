# Testing strategy

See the [current results and combined runner](testing.md) for PeMIA 1.4.0.

## One command

```bash
python3 run_tests.py
```

It runs:

1. modular pure/unit/CLI/output/checkpoint tests;
2. direct numerical parity tests against [rev2/rev6 test helpers](../tests/reference);
3. a real-reader `MDAnalysisTests` smoke test when those packages are present;
4. all 46 desolvation-rev2 tests;
5. all 121 xi-rev6 tests.

Dense-series coverage includes strict/range-efficient XVG input, malformed and
nonuniform timestamps, scientific notation, legacy text formats, unit/jump
guards, direct/full/chunked FFT equivalence, explicit GPU failure/fallback,
PACF cutoff integration, corrected D(s), Python-legacy OU regression within the [documented tolerance](testing.md),
partial/strict failures, CLI/output/checkpoint wiring, and a diffusion-only run
without MDAnalysis.

Permeability coverage includes an analytic flat-PMF/constant-D result, half vs
symmetric-full scaling, PMF-offset invariance, coordinate-sign resolution,
log-linear D interpolation, coverage/gap rejection, WHAM coordinate-rounding
tolerance, strict/snap/support-clamp distance rules, constant endpoint D,
WHAM-histogram support and rejection thresholds, first-two-window coverage
sensitivity, saved PACF cutoff replacement, Cartesian whole-profile
uncertainty, and end-to-end CLI/output/provenance fixtures.

Representative ACF coverage checks mixed linear/geometric export decimation,
retention of the exact first cutoff point, exclusion of a later rebound, an
explicit unreached-cutoff flag, unique and exact-label core/surface/solvent
assignment, xi-only figure titles, automatic PMF sign handling, strict
non-overlapping block boundaries, complete plot-data/metadata output, and
headless generation of the combined and three individual figures.

The modular set includes explicit periodic-translation tests: identical ion
near/far densities and lipid near/far counts are required when a centered
configuration is translated and wrapped to an x/y corner. It also simulates an
NPT lateral-box contraction and requires the first invalid frame to fail with
its radius limit. These tests do not require MDAnalysis.

The integration tests check rejection of the tilted TPR/XTC cell and use a separate orthorhombic test trajectory for Universe
creation, timestamp slicing, unwrapping, shared frame context, dry-run
inspection, and conformation output. To additionally compare a serial run with
two spawned MDAnalysis worker processes, use:

```bash
PEMIA_RUN_SLOW_INTEGRATION=1 python3 run_tests.py
```

## Production-environment integration

The machine with MDAnalysis and MDAnalysisTests should additionally run:

```bash
python3 -m pip install -e .
python3 run_tests.py
pemia run ... --analyses all --dry-run -v
```

Then analyze one complete representative window with `--workers 1` and compare
against the two reference scripts using exactly the same frame range and stride.
Required comparisons:

- frame count and measured xi;
- peptide–water H-bond mean and block SEM;
- all desolvation counts/deformation fields and profiles;
- rho, raw/even psi, `U_elec_1D`, and `U_point`;
- coordination, ion, demixing, and conformation series;
- neutrality and valid-block diagnostics.

Finally run two or more windows with `--workers 2` and compare every numeric
output to `--workers 1`. Parallelism must change timing only, never ordering or
values.

If you have the original NPAT pull coordinate, additionally run:

```bash
python3 tools/validate_acf_reference.py \
  --pullx /path/to/umbrella_0.0_pullx.xvg
```

The full legacy VACF fit is intentionally slow. Use `--estimators pacf` for a
quick data-integrity check and both estimators for a release gate.

The bundled table comparator automates the scalar portion:

```bash
python3 tools/compare_legacy_tables.py \
  --desolvation old_des_window_summary.tsv \
  --xi old_xi_windows.tsv \
  --new new_combined_windows.tsv
```

## Adding fixtures

Prefer a tiny, redistribution-safe topology/trajectory fixture. If production
residue names or DIPH/BIF parameters cannot be redistributed, keep the fixture
generator and expected summary hashes locally rather than committing sensitive
or oversized trajectories.

## Optional trajectory-reader coverage

Install matching versions of MDAnalysis and MDAnalysisTests. The PeMIA
review used 2.9.0 for both. Run the complete optional suite with

    PEMIA_RUN_SLOW_INTEGRATION=1 OPENBLAS_NUM_THREADS=1 python run_tests.py

Inspect the individual test groups for skips. The supplied tilted
fixture exercises rejection. A four-frame synthetic orthorhombic
fixture exercises the reader and serial/worker consistency. This
construction is test-only. It must never be used to convert a
production trajectory. The tests exercise I/O and conformation on
a mock selection. They do not validate every physical module.
