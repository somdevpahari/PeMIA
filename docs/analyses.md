# Running the analysis on a new system

Start with [the two-window tutorial](tutorial.md). The examples below use generic input names. Replace every selection and path with values verified for your own topology. Historical settings are kept in the [study command record](production_commands.md).

## Choose the command and files

| Command | Input | When to use it |
|---|---|---|
| `a1 list-analyses` | None | See the registry, aliases and dependencies. |
| `a1 run` | A trajectory list and, for joint analysis, a matched pullx list | Use the combined interface with explicit selections. |
| `a1 desolvation` | A trajectory list | Reproduce the older desolvation flag profile. Some distance flags use Å. |
| `a1 xi` | A trajectory list | Reproduce the older xi profile and its polar hydrogen defaults. |
| `a1 diffusion` | A pullx list | Recalculate one or both diffusion estimators without reading an XTC. |
| `a1 acf-diagnostics` | A window table, dense series and region choices | Inspect correlation functions, integral convergence and cutoff behavior. |
| `a1 permeability` | A PMF and window table, with optional matched bootstrap, diffusion blocks and histograms | Diagnose resistance and kinetic sensitivity. |

See [all arguments and defaults](cli-1.4.0.md), [historical units](CLI.md), [output names](OUTPUTS.md) and [the complete numerical conventions](SCIENTIFIC_CONTRACTS.md).

### Lists and coordinates

Every noncomment row in the trajectory list holds a topology, trajectory and optional label. The dense list has one coordinate filename and optional label. Use whitespace-free paths or create simple filenames for the files. Relative paths resolve from the working directory. Use unique explicit labels when analyzing a subset. Missing labels are assigned in input order beginning with `w000`.

```text
# windows.txt
core/window.tpr core/window.xtc w001
outer/window.tpr outer/window.xtc w052
```

```text
# pullx.txt
core/pullx.xvg w001
outer/pullx.xvg w052
```

Use the actual labels for the selected system. The second column of a standard two-column pullx XVG is the coordinate in nm. The first is time in ps. Check `--pull-column` against the XVG legends when there are extra columns. Pull force files serve a different purpose and must not be read as position traces. Check topology and trajectory atom order, lengths, sampling intervals, PBC handling and time origins for every pair.

### A CPU starting point

These sample options target a re-zeroed 0 to 40 ns series with 2 fs pull output. They assume an upper-side peptide and the indicated residue names. Check for lipids missing from the default selection, especially in mixed bilayers. Verify that the peptide includes all expected terminal and modified residues. Use `--membrane` to supply the complete topology-specific list.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
a1 run -l windows.txt -o inspect \
    --peptide 'resname LYS ARG TRP DIPH BIF' --membrane 'resname POPC CHL1' \
    --analyses all -b 0 -e 40 --nblocks 4 --dry-run -v

a1 run -l windows.txt --pullx-list pullx.txt -o panel \
    --peptide 'resname LYS ARG TRP DIPH BIF' --membrane 'resname POPC CHL1' \
    --analyses everything -b 0 -e 40 --stride 1 --nblocks 4 \
    --sample-dt-fs 2 --max-lag-ps 2000 --pacf-cutoff 0.01 \
    --min-valid-blocks 3 --backend cpu --workers 2 --fft-workers 1 \
    --memory-limit-mib 2048
```

The examples illustrate the interface. They do not duplicate every production command. Inspect the frame count in the log. For instance, an endpoint-inclusive 40 ns XTC written every 10 ps has 4,001 frames before striding. An endpoint-inclusive 2 fs trace spanning the same interval has 20,000,001 samples. If the files retain absolute simulation times, choose the true start and end times or prepare synchronized re-zeroed inputs. Never hardcode 60 to 100 ns across runs of different lengths.

### What the controls do

| Option | Unit or interpretation | Check |
|---|---|---|
| `-b`, `-e` | ns, inclusive selection | Compare against both time axes. |
| `--stride` | Saved trajectory frames | Preserve dense sampling independently. |
| `--nblocks` | Requested contiguous blocks | Inspect the number of valid blocks for each metric. |
| `--proximal-sign` | Positive or negative side of the membrane | Verify the original approach direction. |
| `--near-radius`, `--far-radius` | nm, circular neighborhoods in x and y | Every active radius must be below half the shorter lateral box edge throughout the analyzed interval. |
| `--bulk-min` | Threshold in nm for outer reference windows | Include at least one actual reference for electrostatic summaries. Check the number and dispersion of reference windows. |
| `--sample-dt-fs`, `--max-lag-ps` | fs per sample, ps of configured correlation range | A block must contain sufficient samples. Inspect the last lag and tail warning. |
| `--workers`, `--fft-workers` | Window processes and FFT threads per process | Budget memory and CPU threads for the simultaneous workers. Start small. |
| `--resume` | Read compatible saved window checkpoints | Keep input files, settings and prefix consistent. Use a new prefix when changing analyses. |

## Reading the numerical output

Start with `panel_metadata.json` and `panel_run.log`. Inspect failures, exact command, selected plugins, source hash, atom counts, charge, selected frames, bulk reference and central label. Read unrounded values from `panel_windows.tsv` and the block estimates from `panel_diffusion_blocks.tsv`. Pair observations by system and label before sorting by measured depth.

| Registry selection | Implementation | Example output or check |
|---|---|---|
| `desolvation` | [Hydration and local planes](../src/a1_analysis/plugins/desolvation.py) | Compare `desolv_core_fixed_mean` and `deform_thickPP_mean` with the local profile validity counts. |
| `hbonds-water` and `hbonds` | [Triplet sampling](../src/a1_analysis/plugins/hbonds.py) | Water total equals donation plus acceptance. Phosphate and carbonyl hydrogen bonds can overlap the lipid family. |
| `coordination` | [Contact classification](../src/a1_analysis/coordination.py) | Check that the classified state fractions for each residue sum to one. Bidentate Arg requires two N and two O on the same phosphate. |
| `electrostatics` | [Environmental profiles](../src/a1_analysis/plugins/electrostatics.py) | Inspect reference region, neutralization, raw versus symmetrized potential and the charge-weighted and point-charge estimates. |
| `ions` | [Ion sampling](../src/a1_analysis/plugins/ions.py) | Inspect absolute near and far densities alongside ratios. Near-zero reference counts can dominate ratios. |
| `demixing` | [Lipid fractions](../src/a1_analysis/plugins/demixing.py) | Compare proximal and combined regions. Confirm one reference per lipid and valid denominators. |
| `conformation` | [Backbone angles](../src/a1_analysis/plugins/conformation.py) | Confirm complete N, CA and C atoms. The alpha-basin fraction measures a specified dihedral region. |
| `diffusion-pacf` and `diffusion-vacf` | [Time-series package](../src/a1_analysis/timeseries) | Check each block status, fit range, cutoff lag and correlation tail. Report sensitivity to estimator choice. |

`desolvation` resolves its water hydrogen-bond dependency automatically. `all` covers trajectory features. `everything` adds both dense estimators. Read the [method and citation guide](methods.md) before interpreting derived estimates.

## Troubleshooting

- **Box or radius check fails.** Inspect the actual cell through time. Use only supported geometry. Replacing the angles in a production file would alter the analysis.
- **Missing donors or incomplete backbone.** Verify topology bonds, charges and modified residues. Check the number of selected residues in the log. The provided backbone-only PDB is for geometry checks.
- **Window mapping mismatch.** Compare label sets in the two lists. Retain explicit labels for subsets, particularly when dropping a guard.
- **No bulk window.** Include a physically appropriate outer reference. For a local reader check, use the [short fixture test](study.md) or a feature subset that does not consume a bulk reference.
- **Undefined ratio or uncertainty.** Inspect the reference populations and valid-block counts. Preserve missing values.
- **Unexpectedly large coordinate difference.** Check the group order, projection sign, centering and cadence before diagnosing a broken trajectory.
- **Interrupted calculation.** Use `--resume` with compatible checkpoints. Review any recorded failures. `--keep-going` permits other windows to finish. A partial table still requires a completeness check.

[All options](cli-1.4.0.md) · [CPU and GPU scheduling](PARALLELISM.md) · [Study-specific run notes](workflow.md)
