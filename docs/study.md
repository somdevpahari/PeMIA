# Reproducing the 15-system study

The original study used two versions of the A1 Analysis Suite. PeMIA 1.4.0 is the primary package for new users. Do not substitute its version number in the study methods or metadata.

| System set | Version | Windows | Reference |
|---|---|---:|---|
| `ltx315_pope_popg` | 1.1.0 | 70 | [CLI](cli-1.1.0.md) · [source index](files-1.1.0.md) |
| 14 other systems | 1.3.3 | 861 | [CLI](cli-1.3.3.md) · [source index](files-1.3.3.md) |

[System table](systems.csv) · [Machine-readable arguments](production.json) · [Recorded commands](production_commands.md) · [Original study workflow](workflow.md)

## Verify the archive

From the source root with the CPU test environment active, run the following commands.

```bash
python tools/check_release.py 1.1.0
python tools/check_release.py 1.3.3
python tools/check_release.py 1.4.0
```

Each invocation checks the package fingerprint against [the expected identities](../validation/source_ids.json), system counts, window totals, registry expansion and parser compatibility where commands exist. It also checks 14 signed backbone angles on the supplied 27-atom example. The 1.4.0 check expects zero study commands. The Python hash is formed by hashing each package-relative `.py` path followed by its bytes in sorted path order. It excludes packaging, documentation, tests and generated files. [Input checksums](../validation/inputs.sha256) identify the supplied build inputs, including the original wheel. Those build inputs are separate from this release.

## Use an archived version safely

If your shell already has 1.4.0 installed, use a new interpreter process for the archive. From the source root, first set the project location. The following checks are read-only.

```bash
export PEMIA="$PWD"
PYTHONPATH="$PEMIA/production/1.1.0/src" python -m a1_analysis --version
PYTHONPATH="$PEMIA/production/1.3.3/src" python -m a1_analysis --version
```

For a study run, select the matching environment in a subshell. Use absolute paths in the input lists or arrange the same relative paths from a new analysis directory. Avoid overwriting existing results. The study's historical GPU option, storage paths and worker counts depend on the original machine.

```bash
(
  export PYTHONPATH="$PEMIA/production/1.3.3/src"
  python -m a1_analysis --version
  python -m a1_analysis run --help
)
```

Read [the archived workflow](workflow.md) and select the matching entry from the [recorded commands](production_commands.md). For exact replay, retain the original inputs, dependencies, time selection, atom selections, units, block definitions, processor settings and external WHAM files. The CPU verification environment is separate from the historical cluster environment.

## Optional eight-frame checks with laboratory data

These commands are for a host with the original simulation files. Set both variables to the directories containing the system subdirectories from [systems.csv](systems.csv). The extractor targets the designated `w001` only. It reads consecutive saved frames from the start of the re-zeroed final 40 ns and copies each matching TPR.

```bash
export PEMIA_ROOT1=/path/to/first/PMF_DATA
export PEMIA_ROOT2=/path/to/second/PMF_DATA
export FIXTURE_DIR="$HOME/PeMIA_fixtures"
python selection/make_fixtures.py --out "$FIXTURE_DIR"
for system in ltx315_pope_popg bip8_popc_chol; do
  python tools/test_real.py "$FIXTURE_DIR/$system"
  python tools/test_real.py "$FIXTURE_DIR/$system" --current
done
```

Choose a new destination outside both input roots. The archived check is the default. The second invocation exercises 1.4.0 with the same fixture, keeping its provenance intact. Each check verifies digests, runs structural modules in a temporary copy and compares FFT with direct covariance. The original TPR/XTC/XVG pairs are absent from this distribution. Verify the redistribution conditions and any embedded private paths before sharing a real fixture.

## Scientific interpretation

- Each system has its own ordered list. Preserve its window labels and guard. In this study `w000` is the guard and `w001` is the nominal core, even if another mean depth lies closer to zero.
- Structural depth is positive on the original upper side. The native pull projection has the opposite orientation. Compare matched frames after accounting for that sign. A difference between unadjusted means is a diagnostic field.
- The [fixed-leaflet script](../standalone/a1_membrane_relaxation_rev2.py) and [frame selection](../selection/README.md) have independent purposes. The study’s static example is not a sampled distribution.
- The [equation map](equation_sources.tsv) contains links by filename to companion manuscript analysis scripts and data as well as the PeMIA modules. Files such as `supplement.py`, `reproduce.py` and `wham.npz` belong to the separate study data package. This code release alone cannot regenerate the PMFs, uncertainty estimates or full structural tables.

[Back to the project](../README.md)
