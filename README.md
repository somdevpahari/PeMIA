# PeMIA | Peptide Membrane Interaction Analysis

> **P01 through P05 development build.** This branch includes
> [PACF cutoff selection](docs/PERMEABILITY.md#reusing-saved-cutoff-sensitivities),
> [electrostatic window labels and paired errors](docs/OUTPUTS.md#nominal-core-and-nearest-zero),
> [radial support](docs/radial-support.md),
> [background neutralization](docs/SCIENTIFIC_CONTRACTS.md) and
> [the compatibility review](docs/p05-compatibility.md).
> The branch wheel retains the base version number. Identify it by its commit
> and [wheel checksum](validation/cpu-results.json). For the original release
> use the [v1.4.0 tag](https://github.com/somdevpahari/PeMIA/tree/v1.4.0).

**Version 1.4.0** · [MIT license](LICENSE) · Python 3.10+ · [Release notes](docs/release-notes.md)

[![CPU tests on main](https://github.com/somdevpahari/PeMIA/actions/workflows/validation.yml/badge.svg?branch=main)](https://github.com/somdevpahari/PeMIA/actions/workflows/validation.yml)

Developed by **[Somdev Pahari](https://github.com/somdevpahari)**<br>
Department of Chemistry, Sungkyunkwan University, South Korea

[![ORCID](docs/badges/orcid.svg)](https://orcid.org/0000-0001-5878-247X)
[![Google Scholar](docs/badges/google-scholar.svg)](https://scholar.google.com/citations?user=Ze49mlwAAAAJ&hl=en)
[![GitHub](docs/badges/github.svg)](https://github.com/somdevpahari)

PeMIA measures how peptide hydration, hydrogen bonding, lipid contacts and membrane geometry change with insertion depth in atomistic molecular dynamics simulations. It also calculates ion distributions, electrostatic profiles and backbone angles. After scanning trajectory timestamps, PeMIA evaluates the selected structural analyses together in one loop. It can join the results to diffusion estimates by umbrella window label.

[Two-window tutorial](docs/tutorial.md) · [Command reference](docs/cli-1.4.0.md) · [Methods and equations](docs/methods.md) · [Test guide](docs/testing.md) · [Study archive](docs/study.md)

## Install PeMIA

These commands use Bash and Python 3.12 on Linux. If you have already downloaded the source, start inside its root directory and skip the first two commands.

```bash
git clone --branch review/p05-compatibility https://github.com/somdevpahari/PeMIA.git
cd PeMIA
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install .
pemia --version
python -m pemia list-analyses
```

The version command should print `pemia 1.4.0`. You can also install the [bundled wheel](dist/pemia-1.4.0-py3-none-any.whl) with `python -m pip install dist/pemia-1.4.0-py3-none-any.whl`. The [Python package](src/pemia) exposes `AnalysisConfig`, `WindowSpec` and `WindowResult`.

## Try a two-window analysis

The [demo](examples/make_demo.py) generates its own topology, trajectories and pull coordinates. Run it from the repository root. It needs no study files, GPU or GROMACS installation.

```bash
python examples/make_demo.py .demo
(
  cd .demo
  pemia run -l windows.txt --pullx-list pullx.txt -o trial \
    --peptide 'segid PEP' --analyses everything --nblocks 2 \
    --max-lag-ps 1 --pacf-cutoff 0.01 --workers 1
  head -n 3 trial_windows.tsv | cut -f 1,5,7,8
)
```

The command prints the label, measured depth in nm, frame count and dense sample count. Expect two rows, `surface` (about 2.0424 nm) and `bulk` (about 5.2390 nm), each with 8 frames and 35,001 samples. A correlation-tail warning for `surface` is expected for this short test. The artificial fragments exercise file handling and arithmetic. They have no force field or biological interpretation. The example refuses to overwrite an existing folder.

## Use your own data

- **Geometry.** Use an orthorhombic box and a whole membrane centered along z. Each active circular radius must stay below half the shorter lateral box length in every analyzed frame.
- **Topology.** Match the atom order in the topology and trajectory. Supply masses, bonds and charges for the full analysis. Set `--peptide` explicitly, including nonstandard residues. Verify the membrane, water and ion selections against your topology.
- **Coordinates.** PeMIA subtracts the membrane center-of-mass z coordinate from the peptide center-of-mass z coordinate. Check the pull direction and group order before comparing coordinates. The two signs are opposite in the demo.
- **Windows.** Start with `--analyses all` for structural analyses. Use `--analyses everything --pullx-list pullx.txt` to add diffusion. Match window labels and time origins exactly. Use `pullx` coordinate traces for diffusion. The study used `pullf` force traces separately for WHAM. Include bulk windows for analyses that require a bulk reference.

Follow the [input guide](docs/analyses.md) and [workflow](docs/workflow.md) for the first dry run. The [example argument files and lists](examples/README.md) are templates for your data. For a runnable example use the demo above.

## How the workflow fits together

```mermaid
flowchart TD
    T["Topology and trajectory list"] --> V["Validate selections, box and times"]
    V --> F["Share one analysis loop across plugins"]
    F --> A["Hydration, H bonds and coordination"]
    F --> B["Geometry, lipids, ions and backbone"]
    F --> C["Charge and potential profiles"]
    X["Dense pullx list"] --> D["Check time grid and continuity"]
    D --> E["PACF and VACF estimates"]
    A --> J["Join by exact window label"]
    B --> J
    C --> J
    E --> J
    J --> K["Tables, profiles, warnings and metadata"]
    K --> L["Inspect sampling and estimator agreement"]
    W["External WHAM profiles and histograms"] --> P["Optional permeability diagnostics"]
    L --> P
```

Use `--workers` to process independent windows in parallel. The optional [GPU backend](docs/PARALLELISM.md) uses CuPy for dense FFT correlations. WHAM runs separately.

The [fixed-leaflet analysis](standalone/pemia_membrane_relaxation_rev2.py) is a standalone diagnostic. The [representative-frame selector](selection/README.md) is specific to the original study. It checks the nine-residue sequences, 256 lipids and 4,001 frames per window in that 931-window panel.

## Verify the release

The package supports Python 3.10 and later with compatible dependencies. The pinned NumPy and SciPy test versions require at least Python 3.11. Use Python 3.12 to match the tested environment. Run these commands from the repository root after installation.

```bash
python -m pip install -r requirements-test.txt
bash tools/test_all.sh --full
```

The full CPU suite verifies the wheel against the source, parses the example arguments and tests trajectory reading, numerical results, one-worker and two-worker execution, relaxation and frame selection. See the [verification record](docs/testing.md) for scope and limitations.

## Reproduce the original study

This release contains PeMIA 1.4.0. The [study-reproducibility-v1 tag](https://github.com/somdevpahari/PeMIA/tree/study-reproducibility-v1) preserves the original software, commands and version assignments for the 931 windows. Follow the [study guide](docs/study.md) when reproducing those calculations. Start a new output directory for this installation. Its checkpoints use the `.pemia.pkl` suffix and a new source fingerprint.

## Find what you need

| Question | Guide |
|---|---|
| How do I prepare my own inputs, choose options and interpret warnings? | [Tutorial](docs/tutorial.md), [analysis guide](docs/analyses.md), [failure handling](docs/FAILURE_POLICY.md) |
| Which commands and defaults are available? | [All seven parsers](docs/cli-1.4.0.md), [CLI overview](docs/CLI.md), [output files](docs/OUTPUTS.md) |
| Where are the equations and sources? | [Definitions](docs/methods.md), [equation map](docs/equation_sources.tsv), [bibliography](docs/references.md) |
| How are time series and permeability handled? | [Diffusion](docs/DIFFUSION_ACF.md), [ACF plots](docs/ACF_DIAGNOSTICS.md), [permeability](docs/PERMEABILITY.md) |
| Which files implement each operation? | [Source and test index](docs/files-1.4.0.md), [architecture](docs/ARCHITECTURE.md), [extension guide](docs/ADDING_ANALYSIS.md) |
| How do I analyze my own trajectories? | [Inputs and workflow](docs/workflow.md), [CPU and GPU options](docs/PARALLELISM.md) |
| How do I prepare a release? | [Review checklist](docs/release.md), [changelog](CHANGELOG.md), [software citation](CITATION.cff) |

## Report a problem

[Open an issue](https://github.com/somdevpahari/PeMIA/issues) with the PeMIA version, operating system, Python and MDAnalysis versions, a minimal command, and the expected and observed behavior. Include the backend and worker count. Try the synthetic demo first. Remove credentials, private paths and unpublished data from logs before sharing.

## Citation

Pahari, S. *PeMIA (Peptide Membrane Interaction Analysis)*, version 1.4.0, computer software, 2026. [Versioned source](https://github.com/somdevpahari/PeMIA/tree/v1.4.0). Identify the version actually used for each analysis. Cite the relevant method papers separately using the [bibliography](docs/references.md).
