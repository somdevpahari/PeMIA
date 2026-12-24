# First run with PeMIA 1.4.0

This tutorial uses only local test data. It creates two artificial umbrella labels, uses both sampling frequencies and writes normal PeMIA output files. Start at the root of the source archive in a Bash shell. Existing folders and final results are protected against accidental replacement.

## 1. Install PeMIA

Use Python 3.12 to reproduce the CPU tests. The pinned test dependencies require at least Python 3.11. To run the tests and work on source, install the reference environment.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-test.txt
python -m pip install --no-deps -e .
python -c 'import pemia as a; print(a.__version__, a.__file__)'
pemia --version
pemia run --help
```

For a normal installation, `python -m pip install .` resolves the runtime requirements. Alternatively, install the bundled wheel from the extracted project root in a clean environment with `python -m pip install dist/pemia-1.4.0-py3-none-any.whl`. The wheel provides the CLI and package. The examples, review documents, companion tools, tests and reference tables are in the source bundle. You can also run `python run_pemia.py --version` from the source root with all runtime dependencies installed.

The command `pemia` is equivalent to `python -m pemia`. If their versions disagree, check `command -v pemia` and `python -c 'import pemia; print(pemia.__file__)'`. Unset any historical `PYTHONPATH` in the current shell before the tutorial.

## 2. Generate the inputs

```bash
export PEMIA="$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python examples/make_demo.py .demo
cd .demo
cat windows.txt
cat pullx.txt
```

The [generator](../examples/make_demo.py) constructs two short artificial trajectories. It uses only NumPy and MDAnalysis. For a second run choose a new directory. The PSF defines simplified bonded fragments with synthetic masses and charges, two lipid species, explicit waters and ions. It is an analysis test topology. It cannot be used for MD.

| File | Contents | Purpose |
|---|---|---|
| `demo.psf` | 86 atoms in the same order as both XTCs | Selections, masses, charges and donor bonds |
| `surface.xtc`, `bulk.xtc` | 8 frames each, 0 to 70 ps in 10 ps increments | Geometric and electrostatic observables |
| `surface.xvg`, `bulk.xvg` | 35,001 time and coordinate pairs each | Correlation and block analysis |
| `windows.txt` | Topology, trajectory and label | Sparse input list |
| `pullx.txt` | Pull-coordinate file and matching label | Dense input list |

The dense position fluctuation follows a seeded autoregressive process. The sparse trajectory uses every 5,000th sample. The XVG stores a negative-z projection in nm. XTC quantization can introduce a small difference. The test checks the signed comparison at matched times to within 0.001 nm.

**Check the sign before interpreting a discrepancy.** The field `trajectory_minus_pull_coordinate_nm` subtracts the raw means. In this example the structural depth is positive and the pull projection is negative, so the difference is about twice the depth. At matching timestamps, add these two signed coordinates to check agreement. For another system, first inspect the pull direction and group order.

## 3. Inspect and run

First check the first window, then run both. The output prefix is distinct for each command. The time arguments are omitted so the entire artificial interval is read.

```bash
pemia run -l windows.txt -o inspect --peptide 'segid PEP' \
    --analyses all --nblocks 2 --workers 1 --dry-run

pemia run -l windows.txt --pullx-list pullx.txt -o trial \
    --peptide 'segid PEP' --analyses everything --nblocks 2 \
    --max-lag-ps 1 --pacf-cutoff 0.01 --workers 1

head -n 3 trial_windows.tsv | cut -f 1,5,7,8
head -n 5 trial_diffusion_blocks.tsv | cut -f 1,3,8,9,15
```

A dry run inspects the first window and may write a log. Check the remaining windows after the full command. In `trial_metadata.json` look for the suite version, source hash, resolved analyses, failure list, coordinate convention and actual central label. In `trial_run.log` inspect warnings even after an exit status of zero.

## 4. Compare with the expected values

| Column in `trial_windows.tsv` | surface | bulk |
|---|---:|---:|
| `xi_measured_nm` | 2.0424 | 5.2390 |
| `nframes` | 8 | 8 |
| `nsamples` | 35,001 | 35,001 |
| `hb_water_total_mean` | 1 | 0 |
| `coord_ARG2_bidentate_mean` | 1 | 0 |
| `deform_thickPP_mean` in nm | 4.0 | 4.0 |
| `desolv_core_fixed_mean` | 2 | 2 |
| `demix_all_POPC_mean` | 1 | 1 |

The headgroups, waters and ions stay fixed. Moving the peptide upward removes the designed hydrogen bond and phosphate contact while leaving the membrane thickness unchanged. The surface window is the closest to zero in this panel. There is no central window. The automatic diagnostic therefore selects `surface`. This illustrates why the label requires inspection.

The 35,001 dense samples split into 17,500 and 17,501 samples. Both estimators should report `ok` for all four rows. Expect a tail warning for the surface window near 0.055 at a threshold of 0.02. A successful calculation with a warning still needs scientific review. The 1 ps cap and two blocks are for this test only. Never infer physical kinetics from the example.

```bash
python - <<'PY'
import csv, json
from pathlib import Path
meta = json.loads(Path("trial_metadata.json").read_text())
print(meta["suite_version"], meta["failures"])
print(meta["central_electrostatic_diagnostics"]["central_label"])
with open("trial_windows.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        print(row["label"], row["xi_measured_nm"], row["hb_water_total_mean"])
PY
```

## 5. Try a smaller calculation

```bash
pemia run -l windows.txt -o contacts --peptide 'segid PEP' \
    --analyses hbonds,coordination --nblocks 2 --workers 1
pemia diffusion -l pullx.txt -o dense --estimators both \
    --nblocks 2 --max-lag-ps 1 --pacf-cutoff 0.01 --workers 1
cd "$PEMIA"
python tools/test_demo.py -v
```

The last command regenerates the inputs in a temporary directory and compares one-worker and two-worker runs of the same package. It also reconstructs the electrostatic potential independently from the exported charge density. The demo provides two labels and no WHAM profiles. For the separate ACF and permeability commands, see [ACF diagnostics](ACF_DIAGNOSTICS.md), [permeability](PERMEABILITY.md) and their unit and CLI fixtures in [the file index](files-1.4.0.md).

## Move to your own data

The [command templates](../examples/README.md) require your files. Replace the example paths and selections, keep paired labels identical and check the time bounds against both inputs. Use the [workflow](workflow.md) for the first dry run.

## Reproduce the original study

Read [analysis inputs](analyses.md) before changing the selections. Follow [the study guide](study.md) to verify archived source identities and extract optional real TPR, XTC and pull-coordinate excerpts. The 931-window study requires the original inputs and the version associated with each system.
