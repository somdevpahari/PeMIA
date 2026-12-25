# Verification and test guide

## A03 contract checks

The [exchange contract](a03-contract.md) adds a separate suite to the full CPU workflow. Run it by itself with the command below.

```bash
python -m unittest discover -s tests/contract -v
```

The 64 contract checks bring this branch to 571 public checks, including the 507 package and compatibility checks recorded below. The existing package validation record and wheel describe the unchanged runtime. The [panel](../examples/a03/panel.json) uses artificial paths and results. No molecular trajectory is needed for the exchange check.

## Package checks

The P01 through P05 changes add 108 synthetic regression cases to the
399 checks on [v1.4.0](https://github.com/somdevpahari/PeMIA/tree/v1.4.0).
The source fingerprint and bundled wheel digest identify this development build.

The full CPU workflow checks PeMIA 1.4.0, the installation wheel, both worker configurations, trajectory reading, the relaxation helper and representative-frame selection. The [study snapshot](study.md) contains the cross-version tests and historical command checks.

## Reproduce the checks

From the repository root in a Bash shell with Python 3.12, activate the environment described in the [tutorial](tutorial.md). The installed MDAnalysis and MDAnalysisTests versions must match for the documented reader tests.

```bash
python -m pip install -r requirements-test.txt
python -m pip check
bash tools/test_all.sh --full
```

The full command requires MDAnalysisTests. It enables the spawned-worker comparison. The shorter `bash tools/test_all.sh` allows optional reader checks to skip, omits the paired demonstration and skips the separate relaxation suite. Check each group for skips. The full CPU job is also defined in [GitHub Actions](../.github/workflows/validation.yml). This report covers local verification. The [Actions history](https://github.com/somdevpahari/PeMIA/actions) records hosted runs separately.

### Pick a narrower test

```bash
# Primary source, including the test-only orthorhombic reader
PEMIA_RUN_SLOW_INTEGRATION=1 OPENBLAS_NUM_THREADS=1 python run_tests.py
# Just the CLI tests for the endpoint policies added in 1.4.0
PYTHONPATH=src python -m unittest discover -s tests/unit -p 'test_permeability_cli.py' -v
# Regression tests for the development branches
PYTHONPATH=src python -m unittest discover -s tests/unit -p 'test_p0*.py' -v
# A paired synthetic example with one and two workers
python tools/test_demo.py -v
# Independent helpers
python standalone/test_relaxation_rev2.py
python selection/test_cluster.py
```

## CPU build record

| Suite | Passed |
|---|---:|
| Original modular tests | 191 |
| P01 regression tests | 51 |
| P02 regression tests | 18 |
| P03 regression tests | 15 |
| P04 regression tests | 14 |
| P05 regression tests | 10 |
| MDAnalysis reader and worker tests | 3 |
| Numerical reference tests | 167 |
| Two-window demonstration | 8 |
| Frame selection | 9 |
| Standalone relaxation checks | 21 |
| **Total** | **507** |

The full local run had no skips. This count combines test cases and standalone checks. The [machine-readable record](../validation/cpu-results.json) identifies the environment and wheel. A regression test joins the [paired input lists](../examples/README.md) and checks their labels and file paths against the study manifest. In addition, the release check compares the wheel modules, README and license with the source tree, validates the wheel digest, parses all six argument templates and checks 14 signed dihedrals. Parsing the templates does not run an analysis on external data. The [archived NPAT example](https://github.com/somdevpahari/PeMIA/blob/study-reproducibility-v1/docs/REAL_DATA_VALIDATION.md) uses a separate dataset.

## Which inputs were exercised?

| Input | Tested behavior | Scope |
|---|---|---|
| Standard MDAnalysisTests TPR and XTC | Recognition and rejection of the original tilted cell | External reader data installed as a test dependency |
| Four-frame mock orthorhombic fixture | Conformation, dry run, serial and two-worker parity | Test-only conversion after unwrapping in the original lattice |
| [Artificial two-window system](../examples/make_demo.py) | All ten registered analyses, labels, time grids, output parity and independent potential reconstruction | Real PSF, XTC and XVG file I/O with constructed coordinates |
| [Original backbone excerpt](../examples/backbone_example.pdb) | Fourteen signed dihedrals and frame-selection geometry | BIP8 POPC:CHOL w001 at 40,000 ps, 27 atoms |
| [Source fingerprint](../validation/source_ids.json) and [wheel](../dist/pemia-1.4.0-py3-none-any.whl) | Package identity, source parity and entry point | PeMIA 1.4.0 |
| Original short TPR/XTC/XVG excerpts | Optional on-cluster integration | Unavailable in this build. See [the extraction procedure](study.md). |

The eight [demo tests](../tools/test_demo.py) run the same two labels through all ten registered analyses with one and two workers. One test reconstructs a 200-bin potential by summing a triangular kernel against the charge density. Another compares the output columns using `rtol=1e-7`, `atol=1e-10` and matching NaNs, excluding timings.

A separate local check ran the bundled wheel and the pre-rename 1.4.0 source at [ddc2013](https://github.com/somdevpahari/PeMIA/tree/ddc20137bfd4e5a8036ab22f36e27390d1ef0902) on identical inputs using the [tutorial](tutorial.md) command. Eighteen TSV, XVG and DAT files matched byte for byte. For each of the two rows of the window table, 157 fields matched exactly. Only `elapsed_s`, `frames_per_s` and `samples_per_s` differed. The comparison excludes run logs, summaries, metadata and checkpoints, which record run-specific information.

## Floating-point portability

The seeded Ornstein–Uhlenbeck regression checks the historical VACF fit. With NumPy 2.3.5, the intercept was 0.006505674748405922 Å²/fs on the local CPU and 0.006505674748405830 Å²/fs on the hosted runner. Disabling AVX-512 locally reproduced the latter result. The test compares the same reference intercept with an absolute tolerance of 2 × 10⁻¹⁶ Å²/fs. The slope, R² and FFT algorithm checks are unchanged. This tolerance applies only to the test. No simulation data or estimator code changed.

On an AVX-512-capable x86 system, exercise the alternate path from the repository root with the following command.

```bash
NPY_DISABLE_CPU_FEATURES=AVX512F bash tools/test_all.sh --full
```

## Where to look when a test fails

| Area | Tests |
|---|---|
| Labels, registry, checkpointing, command line | [Registry](../tests/unit/test_registry_cli_validation.py), [windows](../tests/unit/test_windows_progress_checkpoints.py), [runner](../tests/unit/test_runner.py) |
| Structural modules and geometry | [Periodic behavior](../tests/unit/test_periodic_plugins.py), [selections](../tests/unit/test_selections_resources.py), [legacy parity](../tests/unit/test_legacy_numeric_parity.py) |
| Electrostatics and coordination | [Numerical unit checks](../tests/unit/test_electrostatics_coordination_crossovers.py), [constructed examples](../tools/test_demo.py) |
| Dense sampling and estimators | [XVG](../tests/unit/test_timeseries_xvg.py), [correlation](../tests/unit/test_timeseries_correlation.py), [estimators](../tests/unit/test_diffusion_estimators.py) |
| ACF and permeability diagnostics | [ACF](../tests/unit/test_acf_diagnostics.py), [permeability model](../tests/unit/test_permeability_core.py), [permeability CLI](../tests/unit/test_permeability_cli.py) |
| Reader and parallel execution | [MDAnalysis integration](../tests/integration/test_mdanalysis_engine.py) |
| Companion workflows | [Relaxation](../standalone/test_relaxation_rev2.py), [frame selection](../selection/test_cluster.py) |

[Full test design](test-design.md) · [Individual source files and test cases](files-1.4.0.md) · [Current release limitations](release-notes.md)

## Boundaries

The tests do not rerun molecular dynamics or WHAM. They do not measure convergence, resolve the diffusion-estimator disagreement or establish independence between windows. The local CPU test run did not exercise CUDA. The original production TPR files, XTC trajectories and full pull traces are outside the release archive.

## GPU execution

The GPU backend accelerates dense FFT correlations. Workers process independent umbrella windows. The [recorded study commands](https://github.com/somdevpahari/PeMIA/blob/study-reproducibility-v1/docs/production_commands.md) document the original GPU runs. The CPU workflow does not establish CPU and GPU numerical equivalence. See [parallel execution](PARALLELISM.md) before selecting a backend.
