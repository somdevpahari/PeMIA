# Verification and test guide

The root suite tests PeMIA 1.4.0. The release runner also checks the archived Python sources, historical command lines, standalone relaxation script and representative-frame tool. All numerical calculations below are local CPU tests.

## Reproduce the checks

From the repository root in a Bash shell with Python 3.12, activate the environment described in the [tutorial](tutorial.md). The installed MDAnalysis and MDAnalysisTests versions must match for the documented reader tests.

```bash
python -m pip install -r requirements-test.txt
python -m pip check
bash tools/test_all.sh --full
```

The full command requires MDAnalysisTests. It enables the spawned-worker comparison. The shorter `bash tools/test_all.sh` allows optional reader checks to skip, omits the additional cross-version example and skips the separate relaxation suite. Check each group for skips. The full CPU job is also defined in [GitHub Actions](../.github/workflows/validation.yml). This report covers local verification. The [Actions history](https://github.com/somdevpahari/PeMIA/actions) records hosted runs separately.

### Pick a narrower test

```bash
# Primary source, including the test-only orthorhombic reader
A1_RUN_SLOW_INTEGRATION=1 OPENBLAS_NUM_THREADS=1 python run_tests.py
# Just the CLI tests for the endpoint policies added in 1.4.0
PYTHONPATH=src python -m unittest discover -s tests/unit -p 'test_permeability_cli.py' -v
# A paired synthetic example through all versions
python tools/test_demo.py -v
# Independent helpers
python standalone/test_relaxation_rev2.py
python selection/test_cluster.py
```

## CPU build record

| Suite | 1.4.0 | 1.3.3 | 1.1.0 |
|---|---:|---:|---:|
| Modular tests | 190 | 183 | 165 |
| MDAnalysis reader tests | 3 | 3 | 3 |
| Frozen legacy tests | 167 | 167 | 167 |
| **Passed in each version** | **360** | **353** | **335** |

The cross-version demo adds eight tests, frame selection adds nine tests, and the standalone relaxation script reports 21 checks. None were skipped in the full local run. Legacy checks repeat in each version. These counts are executions, not independent physical validations or line-coverage percentages.

See the [machine-readable local test report](../validation/cpu-results.json) for group counts and environment versions. The [historical reports](RELEASE_VALIDATION.md) refer to earlier wheels, fixtures and datasets. The [NPAT example](REAL_DATA_VALIDATION.md) describes a distinct validation dataset. Its temperature, cadence and time range are not the production protocol for all 15 systems.

## Which inputs were exercised?

| Input | Tested behavior | Scope |
|---|---|---|
| Standard MDAnalysisTests TPR and XTC | Recognition and rejection of the original tilted cell | External reader data installed as a test dependency |
| Four-frame mock orthorhombic fixture | Conformation, dry run, serial and two-worker parity | Test-only conversion after unwrapping in the original lattice |
| [Artificial two-window system](../examples/make_demo.py) | All ten registered analyses, labels, time grids, output parity and independent potential reconstruction | Real PSF, XTC and XVG file I/O with constructed coordinates |
| [Original backbone excerpt](../examples/backbone_example.pdb) | Fourteen signed dihedrals and frame-selection geometry | BIP8 POPC:CHOL w001 at 40,000 ps, 27 atoms |
| [Historical source IDs](../validation/source_ids.json) and [commands](production.json) | Source integrity and parser compatibility | 15 system assignments and 931 listed windows |
| Original short TPR/XTC/XVG excerpts | Optional on-cluster integration | Unavailable in this build. See [the extraction procedure](study.md). |

The eight [demo checks](../tools/test_demo.py) read a synthetic paired dataset in each version in a separate interpreter. One independently reconstructs a 200-bin potential for each of two labels by summing a triangular kernel against the density. Another compares shared columns, excluding hardware-dependent timings. The numerical tolerances are `rtol=1e-7` and `atol=1e-10`, with matching NaNs accepted. Agreement refers to these inputs. An exact equality at a positive PACF cutoff can give a different result in 1.1.0.

## Floating-point portability

The seeded Ornstein–Uhlenbeck regression checks the historical VACF fit. With NumPy 2.3.5, the intercept was 0.006505674748405922 Å²/fs on the local CPU and 0.006505674748405830 Å²/fs on the hosted runner. Disabling AVX-512 locally reproduced the latter result. Each version now compares the same reference intercept with an absolute tolerance of 2 × 10⁻¹⁶ Å²/fs. The slope, R² and FFT algorithm checks are unchanged. This tolerance applies only to the test. No simulation data or estimator code changed.

The [original study folders](https://github.com/somdevpahari/PeMIA/tree/607ac2ebf0be437141e6d7c5676f8dc3a6404276/production) retain the previous assertions. On an AVX-512-capable x86 system, exercise the alternate path from the repository root with the following command.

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

## GPU execution in the original study

The historical [commands](production_commands.md) requested GPU processing for dense-series correlations. The archived diffusion-block tables recorded `gpu` and `fft-full` on all 3,724 blocks across 931 windows. Both estimator status fields were `ok` in those rows. The source metadata recorded four systems with one worker, four with two and seven with four. These workers process independent umbrella windows. The GPU backend accelerates the dense FFT correlations.

The production records belong to 1.1.0 and 1.3.3. Version 1.4.0 retains the 1.3.3 dense-series implementation. Successful execution alone does not establish CPU and GPU numerical equivalence, kinetic convergence or agreement between the PACF and VACF estimators.
