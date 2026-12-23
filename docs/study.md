# Reproducing the original study

PeMIA 1.4.0 is the only package on `main`. The [study-reproducibility-v1 tag](https://github.com/somdevpahari/PeMIA/tree/study-reproducibility-v1) preserves the complete pre-rename checkout at [ddc2013](https://github.com/somdevpahari/PeMIA/commit/ddc20137bfd4e5a8036ab22f36e27390d1ef0902). It includes the two packages used to analyze the original study, their exact commands and their tests.

| What you need | Location in the tagged snapshot |
|---|---|
| Original package assignment by system and checksum | [System table](https://github.com/somdevpahari/PeMIA/blob/study-reproducibility-v1/docs/systems.csv) |
| Parsed arguments and command lines | [JSON](https://github.com/somdevpahari/PeMIA/blob/study-reproducibility-v1/docs/production.json) and [commands](https://github.com/somdevpahari/PeMIA/blob/study-reproducibility-v1/docs/production_commands.md) |
| Original workflow, input layout and validation | [Study guide](https://github.com/somdevpahari/PeMIA/blob/study-reproducibility-v1/docs/study.md) and [testing guide](https://github.com/somdevpahari/PeMIA/blob/study-reproducibility-v1/docs/testing.md) |
| Per-window inputs and original release IDs | [Window manifest](https://github.com/somdevpahari/PeMIA/blob/study-reproducibility-v1/selection/windows.csv) |

## Open a separate study checkout

From a clone of this repository, run the following once. Choose an unused destination. This leaves your current working directory on its existing branch.

```bash
git fetch origin tag study-reproducibility-v1
git worktree add --detach ../PeMIA-study refs/tags/study-reproducibility-v1
cd ../PeMIA-study
git rev-parse HEAD
```

Verify that the revision is `ddc20137bfd4e5a8036ab22f36e27390d1ef0902`. Use that checkout's README, isolated environment and original commands for replay. Follow its system table when citing a result. Some estimator details differ between the study releases, including the treatment of equality at a positive PACF threshold. Raw trajectories, dense traces and external WHAM inputs remain separate.

## Check the current software on a short fixture

Return to the **main checkout** and its PeMIA 1.4.0 environment for these optional checks. They verify input handling on a short excerpt. They do not reconstruct the study results.

These commands are for a host with the original simulation files. Set both variables to the directories containing the system subdirectories in [the clustering manifest](../selection/windows.csv). The extractor targets the designated `w001` only. It reads consecutive saved frames from the start of the re-zeroed final 40 ns and copies each matching TPR.

```bash
export PEMIA_ROOT1=/path/to/first/PMF_DATA
export PEMIA_ROOT2=/path/to/second/PMF_DATA
export FIXTURE_DIR="$HOME/PeMIA_fixtures"
python selection/make_fixtures.py --out "$FIXTURE_DIR"
for system in ltx315_pope_popg bip8_popc_chol; do
  python tools/test_real.py "$FIXTURE_DIR/$system"
done
```

Choose a new destination outside both input roots. Each check verifies digests, runs structural modules in a temporary copy and compares FFT with direct covariance. The original TPR/XTC/XVG pairs are absent from this distribution. Verify the redistribution conditions and any embedded private paths before sharing a real fixture.

## Scientific interpretation

- Each system has its own ordered list. Preserve its window labels and guard. In this study `w000` is the guard and `w001` is the nominal core, even if another mean depth lies closer to zero.
- Structural depth is positive on the original upper side. The native pull projection has the opposite orientation. Compare matched frames after accounting for that sign. A difference between unadjusted means is a diagnostic field.
- The [fixed-leaflet script](../standalone/pemia_membrane_relaxation_rev2.py) and [frame selection](../selection/README.md) have independent purposes. The study’s static example is not a sampled distribution.
- The [equation map](equation_sources.tsv) contains links by filename to companion manuscript analysis scripts and data as well as the PeMIA modules. Files such as `supplement.py`, `reproduce.py` and `wham.npz` belong to the separate study data package. This code release alone cannot regenerate the PMFs, uncertainty estimates or full structural tables.

[Back to the project](../README.md)
