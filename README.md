# PeMIA 1.4.0

**Somdev Pahari** · Peptide and membrane analysis for molecular dynamics

PeMIA measures how peptide hydration, lipid contacts, membrane geometry and electrostatic coupling change across restrained depths. It combines trajectory observables and dense pull-coordinate statistics by window label. The Python package keeps its original distribution name `a1-analysis-suite`, its import name `a1_analysis` and its command `a1`.

**Private repository** · [MIT License](LICENSE) · Copyright (c) 2026 Somdev Pahari. The software license covers the PeMIA code. Check redistribution permissions separately for simulation data, third-party parameters and dependencies.

[Two-window tutorial](docs/tutorial.md) · [Command reference](docs/cli-1.4.0.md) · [Analysis methods](docs/methods.md) · [Tests](docs/testing.md) · [Reproducing the study](docs/study.md)

## Choose a version

| Purpose | Source | Evidence |
|---|---|---|
| Run new analyses | **[1.4.0](src/a1_analysis)** at the repository root | [Changes and limitations](docs/release-notes.md) |
| Reproduce LTX-315 in POPE:POPG | [1.1.0](production/1.1.0) | 1 system, 70 windows |
| Reproduce the remaining combinations | [1.3.3](production/1.3.3) | 14 systems, 861 windows |

The two archived packages produced the study results. All three versions share an import name. Install just one per environment or use the isolated commands in the [study guide](docs/study.md). Version 1.4.0 adds explicit controls for mismatched PMF and diffusion endpoints. These controls were not used to generate the original results.

## Try it locally

From the extracted project root on Linux or macOS, use Python 3.12 for the tested configuration. For an installation from a wheel, see [the tutorial](docs/tutorial.md). The source package supports Python 3.10 and newer.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-test.txt
python -m pip install --no-deps .
a1 --version
a1 list-analyses
python examples/make_demo.py .demo
(
  cd .demo
  a1 run -l windows.txt --pullx-list pullx.txt -o trial \
    --peptide 'segid PEP' --analyses everything --nblocks 2 \
    --max-lag-ps 1 --pacf-cutoff 0.01 --workers 1
  head -n 3 trial_windows.tsv | cut -f 1,5,7,8
)
```

Expect `a1 1.4.0`, then two rows labeled `surface` and `bulk`, each with 8 frames and 35,001 samples. A correlation-tail warning for `surface` is expected for this short test. The artificial fragments exercise file handling and arithmetic. They have no force field or biological interpretation. The example refuses to overwrite an existing folder.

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

Use `--analyses all` for the trajectory features alone. Use `everything` with matching dense data to add diffusion. WHAM is performed separately. The [fixed-leaflet analysis](standalone/a1_membrane_relaxation_rev2.py) and [representative frame selection](selection/README.md) are separate tools.

## Verify the release

```bash
python tools/check_release.py 1.4.0
python tools/test_demo.py -v
bash tools/test_all.sh --full
```

The last command includes the preceding two checks. It tests all three source trees, the trajectory reader, the synthetic panel and both companion workflows on CPU. The [verification record](docs/testing.md) identifies the datasets used and what remains untested.

## Find what you need

| Question | Guide |
|---|---|
| How do I prepare my own inputs, choose options and interpret warnings? | [Tutorial](docs/tutorial.md), [analysis guide](docs/analyses.md), [failure handling](docs/FAILURE_POLICY.md) |
| Which commands and defaults are available? | [All seven parsers](docs/cli-1.4.0.md), [CLI overview](docs/CLI.md), [output files](docs/OUTPUTS.md) |
| Where are the equations and sources? | [Definitions](docs/methods.md), [equation map](docs/equation_sources.tsv), [bibliography](docs/references.md) |
| How are time series and permeability handled? | [Diffusion](docs/DIFFUSION_ACF.md), [ACF plots](docs/ACF_DIAGNOSTICS.md), [permeability](docs/PERMEABILITY.md) |
| Which files implement each operation? | [Source and test index](docs/files-1.4.0.md), [architecture](docs/ARCHITECTURE.md), [extension guide](docs/ADDING_ANALYSIS.md) |
| How do I run the older commands? | [Version map](docs/study.md), [production commands](docs/production_commands.md), [system table](docs/systems.csv) |
| How do I prepare a release? | [Review checklist](docs/release.md), [changelog](CHANGELOG.md), [software citation](CITATION.cff) |

## Citation

Pahari, S. *PeMIA*, version 1.4.0, computer software, 2026. [Repository](https://github.com/somdevpahari/PeMIA). Identify the version actually used for each analysis. Cite the relevant method papers separately using the [bibliography](docs/references.md).
