# Migration from rev2, xi rev6, and ACFCalculator

## Exact reproduction

Use the [study tag](study.md) for the original scripts, filenames and formatting. The renamed [test helpers](../tests/reference) support numerical comparisons.

## New engine with the old flag profile

```bash
pemia desolvation \
  -l windows.txt -o pemia_des \
  --peptide "resname LYS ARG TRP DIPH BIF" \
  --stride 1 --nblocks 5

pemia xi \
  -l windows.txt -o pemia_xi \
  --peptide "resname LYS ARG TRP DIPH BIF" \
  --stride 1 --bulk-min 4.7 --neutralize counterions
```

These preserve profile defaults and cutoff units but write the new unified
schema.

## Preferred combined command

This example assumes original timestamps of 60 to 100 ns. Use `-b 0 -e 40` for a 40 ns trace with its time origin reset to zero. Confirm both time axes before combining trajectories and dense traces.

```bash
pemia run \
  -l windows.txt -o pemia_combined \
  --peptide "resname LYS ARG TRP DIPH BIF" \
  -b 60 -e 100 --stride 1 --nblocks 5 \
  --analyses all --workers 4
```

Important deliberate differences:

- `run` defaults to the full selected timestamp range and stride 1. State
  `-b/-e/--stride` explicitly for production provenance.
- Distances in `run` use explicit nm flag names.
- Water H-bonds are calculated once by the shared geometric implementation.
- Output is one coherent system-level schema; legacy filename quirks are not
  duplicated.
- Checkpoints, atomic writes, persistent logs, progress rates, and process-level
  parallelism are enabled.

Before replacing a production workflow, run one representative window through
both versions with identical frames and compare measured xi, `hb_water_total`,
desolvation scalars, rho/psi, and U values within written precision.

## ACFCalculator migration

The old invocation maps as follows:

| Historical option | New option |
|---|---|
| GROMACS `-f 2` | `--pull-column 2` (now the safe default) |
| `-s 2` fs | inferred from XVG; optionally assert `--sample-dt-fs 2` |
| `-m 500000` | `--max-lag-ps 1000` at 2 fs |
| `-c 0.01` | `--pacf-cutoff 0.01` |
| `--gpu` | `--backend gpu`; no silent fallback |
| `--spring` kcal mol⁻¹ Å⁻² | `--spring-k-kj-mol-nm2` with converted units |
| per-block shell loop | one series row plus `-b/-e/--nblocks` |

For archive reproduction use `--diffusion-mode python-legacy`; for new science
use corrected mode and report sensitivity. The old output's lag index becomes
physical `lag_ps`; fit ranges, roots, valid counts, partial errors, backend,
actual dt, and input diagnostics are now retained. `general`, `charmm`, and
`namd` inputs require explicit timestep and raw-to-nm scale.

The spring conversion is

```text
1 kJ mol^-1 nm^-2 = 0.00239005736 kcal mol^-1 A^-2
```

Unlike the old port, a spring override never assumes a 1 amu solute or default
temperature: supply both mass and temperature explicitly.

## `compute_perm_profiles_v3.py` migration

The archived script's free-energy XVG and per-window `averages.txt` inputs map
to the native PMF and PeMIA tables:

```bash
pemia permeability \
  --pmf profile.xvg --pmf-bootstrap bsProfs.xvg \
  --windows pemia_windows.tsv \
  --diffusion-blocks pemia_diffusion_blocks.tsv \
  --metadata pemia_metadata.json \
  -o permeability --path symmetric-full --estimators pacf
```

The formula is unchanged, but the migration intentionally removes silent edge
clamping and requires an explicit path interpretation. PMF units/temperature,
coordinate sign, zero reference, interpolation, integration support, input
hashes, and estimator QC are now auditable. Whole WHAM and time-block profiles
provide propagated uncertainty; the old point estimate remains identifiable in
the summary.
