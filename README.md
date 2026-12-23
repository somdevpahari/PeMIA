# PeMIA | Peptide Membrane Interaction Analysis

**Version 1.4.0** · [MIT license](LICENSE) · Python 3.10+

Developed by **[Somdev Pahari](https://github.com/somdevpahari)**<br>
Department of Chemistry, Sungkyunkwan University, South Korea

[![ORCID](docs/badges/orcid.svg)](https://orcid.org/0000-0001-5878-247X)
[![Google Scholar](docs/badges/google-scholar.svg)](https://scholar.google.com/citations?user=Ze49mlwAAAAJ&hl=en)
[![GitHub](docs/badges/github.svg)](https://github.com/somdevpahari)

PeMIA measures how peptide hydration, hydrogen bonds, lipid contacts and membrane geometry change with insertion depth. It reads each selected trajectory frame once and joins structural measurements to optional diffusion estimates by umbrella window label.

[Two-window tutorial](docs/tutorial.md) · [Command reference](docs/cli-1.4.0.md) · [Methods and equations](docs/methods.md) · [Test guide](docs/testing.md) · [Study archive](docs/study.md)

## Install PeMIA

From the repository root, install the package in a fresh Python environment. The distribution, Python module and command all use the name `pemia`. The tested CPU environment uses Python 3.12.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install .
pemia --version
python -m pemia list-analyses
```

You can also install the [bundled wheel](dist/pemia-1.4.0-py3-none-any.whl) with `python -m pip install dist/pemia-1.4.0-py3-none-any.whl`. The [Python package](src/pemia) exposes `AnalysisConfig`, `WindowSpec` and `WindowResult`.

## Try a two-window analysis

The example generates its own topology, trajectories and pull coordinates. Run it in the same environment from the repository root.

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

The version check prints `pemia 1.4.0`. Expect two rows labeled `surface` and `bulk`, each with 8 frames and 35,001 samples. A correlation-tail warning for `surface` is expected for this short test. The artificial fragments exercise file handling and arithmetic. They have no force field or biological interpretation. The example refuses to overwrite an existing folder.

## How the workflow fits together

```mermaid
flowchart TD
    T["Topology and trajectory list"] --> V["Validate selections, box and times"]
    V --> F["Read each selected frame once"]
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

Use `--analyses all` for the trajectory features alone. Use `everything` with matching dense data to add diffusion. WHAM is performed separately. The [fixed-leaflet analysis](standalone/pemia_membrane_relaxation_rev2.py) and [representative frame selection](selection/README.md) are separate tools.

## Verify the release

```bash
python -m pip install -r requirements-test.txt
bash tools/test_all.sh --full
```

The full CPU suite verifies the wheel against the source, parses the example arguments and tests trajectory reading, numerical results, one-worker and two-worker execution, relaxation and frame selection. See the [verification record](docs/testing.md) for scope and limitations.

## Reproduce the original study

This branch contains PeMIA 1.4.0. The [study-reproducibility-v1 tag](https://github.com/somdevpahari/PeMIA/tree/study-reproducibility-v1) preserves the original software, commands and version assignments for the 931 windows. Follow the [study guide](docs/study.md) when reproducing those calculations. Start a new output directory for this installation. Its checkpoints use the `.pemia.pkl` suffix and a new source fingerprint.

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

## Citation

Pahari, S. *PeMIA (Peptide Membrane Interaction Analysis)*, version 1.4.0, computer software, 2026. [Repository](https://github.com/somdevpahari/PeMIA). Identify the version actually used for each analysis. Cite the relevant method papers separately using the [bibliography](docs/references.md).
