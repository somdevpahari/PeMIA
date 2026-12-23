# Upgrade and run permeability endpoint support (v1.4.0)

## Install without changing the scientific Python environment

From the project root, use a dedicated environment containing the runtime dependencies. Preserve study environments separately.

```bash
conda activate mda
python -m pip install --force-reinstall --no-deps \
  ./dist/pemia-1.4.0-py3-none-any.whl
pemia --version
```

The version command must print `pemia 1.4.0`. `--no-deps` keeps the existing
NumPy, SciPy, Matplotlib, MDAnalysis, and optional CuPy versions unchanged.

## Run from existing PMF and diffusion outputs

This command performs post-processing only. It does not open trajectories,
recompute ACFs, use a GPU, or alter the input files.

```bash
pemia permeability \
  --pmf profile_cumulative_40_SYSTEM.xvg \
  --pmf-bootstrap bsProfs_cumulative_40_SYSTEM.xvg \
  --pmf-histogram histo_cumulative_40_SYSTEM.xvg \
  --windows pemia_SYSTEM_windows.tsv \
  --diffusion-blocks pemia_SYSTEM_diffusion_blocks.tsv \
  --metadata pemia_SYSTEM_metadata.json \
  -o permeability_SYSTEM \
  --path symmetric-full \
  --estimators both \
  --pmf-x-sign auto \
  --pmf-zero bulk \
  --bulk-min 4.7 \
  --interpolation log-linear \
  --coverage-policy support-clamp \
  --max-support-extension-nm 0.12 \
  --min-histogram-relative-count 0.01 \
  --min-histogram-contributors 1 \
  --qc-policy warn \
  --plot-formats png,pdf \
  -v
```

Replace every `SYSTEM` consistently and use the histogram generated from the
same WHAM inputs, coordinate range, and time interval as the PMF. Existing
output prefixes require `--overwrite`, or use a new prefix.

For a purely numerical endpoint mismatch no larger than 0.001 nm, the
alternative is:

```bash
--coverage-policy snap --endpoint-tolerance-nm 0.001
```

Do not use `overlap` for the primary estimate when the discarded central PMF
bins contain substantial resistance.

## What is recorded

The new outputs record:

- the missing lower and upper diffusion-coordinate distances;
- every PMF row receiving nearest-endpoint constant D;
- the histogram count, relative count, and number of contributing windows in
  the extended region;
- the exact acceptance thresholds and input SHA-256 hashes;
- a first-two-window endpoint-model permeability range, separate from the
  PMF-bootstrap × diffusion-block uncertainty interval;
- a provisional QC warning and shaded endpoint region in overview figures.

The strict policy remains the default, so old commands keep failing safely
instead of silently changing their scientific model.

## Validation against the supplied POPC:chol cases

| System | Lower extension (nm) | Minimum relative histogram count | Contributing windows | PACF model span |
|---|---:|---:|---:|---:|
| LTX-315 | 0.0320399 | 0.476849 | 3 | 1.223-fold |
| LTX-R2R6-Bip8 | 0.0210687 | 0.892177 | 2 | 1.206-fold |
| LTX-R2R6 | 0.106409 | 0.0402595 | 3 | 1.666-fold |

All three pass the declared 0.12 nm, 0.01 relative-count, and one-contributor
gates. The LTX-R2R6 estimate should still be described as the most
coverage-model-dependent case because it has the longest extension and weakest
central relative occupancy.
