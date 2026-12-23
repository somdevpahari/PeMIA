# Running the archived study workflows

For the primary 1.4.0 release, start with [the two-window tutorial](tutorial.md). The examples below refer to the historical data and command lines.

## Prepare one study directory

From the repository root choose an archived version, then enter a **fresh** working directory. The mini example below assumes that the private fixtures have already been extracted as described in [testing](testing.md).

~~~bash
export PEMIA="$PWD"
export PYTHONPATH="$PEMIA/production/1.3.3/src"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 -m a1_analysis --version
mkdir -p "$HOME/PeMIA_example_run"
cd "$HOME/PeMIA_example_run"
cp "$HOME/PeMIA_fixtures/bip8_popc_chol/"{sample.tpr,sample.xtc,trajectory.txt,pullx.xvg,pullx.txt} .
python3 -m a1_analysis run -l trajectory.txt -o trial \
    --analyses all --peptide 'resname LYS ARG TRP DIPH BIF' \
    --nblocks 2 --stride 1 --workers 1 --dry-run
~~~

Each noncomment trajectory-list row contains `topology trajectory [label]`. A dense list contains `pullx [label]`. Resolve relative paths against the directory where the suite runs. Use unique labels without whitespace. Explicit labels preserve identity for subsets. The first row of an unlabeled subset would otherwise acquire `w000`. Match exact labels across lists. A TPR supplies bonds, masses and charges. A PDB alone cannot support all modules. Use complete, unbroken molecules in an orthorhombic cell. Verify the whole membrane is centered along z. XTC times are in ps. CLI bounds `-b` and `-e` are in ns.

Example input lists for the core of BIP8 POPC:CHOL on the original data tree follow. The paths are relative to its system directory.

~~~text
dist_0.0/umbrella_0.0_wham.tpr dist_0.0/umbrella_0.0_last40ns_rezeroed_noPBC.xtc w001
~~~

~~~text
dist_0.0/umbrella_0.0_last40ns_rezeroed_pullx.xvg w001
~~~

The dry run checks the first window. The eight-frame example tests reading and topology. Use [test_real.py](../tools/test_real.py) for the eight-frame calculation without global bulk estimates. Multiwindow analyses with bulk referencing need a populated bulk region.

## Structural analysis of a complete system

In a fresh directory with the full list and resolved input paths, run the following CPU example. Choose a new output prefix for every changed protocol. The [production command archive](production_commands.md) gives the actual arguments for each system, including GPU device choices.

~~~bash
python3 -m a1_analysis run -l trajectory_windows_ltx_r2r6_bip8_popc_chol.txt \
    -o structural_bip8 --peptide 'resname LYS ARG TRP DIPH BIF' \
    --analyses all -b 0 -e 40 --stride 1 --nblocks 4 --workers 2 -v
~~~

- `--analyses all` includes the structural plugins. `everything` additionally needs a matching `--pullx-list` and requests both diffusion estimators.
- `--analyses hbonds,coordination,conformation` selects a subset. `desolvation` also registers the water hydrogen-bond feature automatically.
- `--per-window` saves additional arrays. `--keep-going` records failures while allowing the remaining windows to finish. Inspect all errors before aggregating. Use `--resume` only with compatible saved checkpoints.
- `run` uses nm for normalized distance options. Older profiles use different units on some flags. Compare both [CLI definitions](cli-1.3.3.md) before reusing a command.

## Dense pull-coordinate input

The dense series uses `pullx`. The original WHAM reconstruction used `pullf` with matching run inputs. A sparse trajectory and a force file cannot be substituted for the 2 fs coordinate series.

~~~bash
python3 -m a1_analysis diffusion -l pullx-files.dat -o dense_cpu \
    --estimators both -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 \
    --max-lag-ps 2000 --pacf-cutoff 0.01 --min-valid-blocks 3 \
    --backend cpu --workers 1 --fft-workers 1 --memory-limit-mib 2048
~~~

Use this example only with full 40 ns traces. It uses CPU execution to avoid requiring a particular GPU configuration. For the original combined command, see [recorded invocations](production_commands.md). Reproducing the GPU path also requires a compatible CuPy stack. Review failed blocks, lag truncation and signs before interpreting outputs. For optional 1.3.3 postprocessing see the [ACF guide](../production/1.3.3/docs/ACF_DIAGNOSTICS.md) and [permeability guide](../production/1.3.3/docs/PERMEABILITY.md). These capabilities do not establish a defensible absolute permeability ranking.

## Separate fixed-leaflet diagnostics

The two scripts in [standalone](../standalone) have their own input convention. The manifest generator infers a label and raw signed coordinate from the directory name. Preserve the mapping from that label to the PeMIA system and window. The historical examples at the top of the standalone code use generic labels. For A1, the guard uses `dist_p_0.1` and the nominal core uses `dist_0.0`.

~~~bash
python3 "$PEMIA/standalone/a1_make_relaxation_manifest_rev1_1_0.py" \
    -i tpr-files_shard_relative.dat --source-root "$PWD" \
    --order input --check-files -o relax_manifest.txt
python3 "$PEMIA/standalone/a1_membrane_relaxation_rev2.py" \
    -m relax_manifest.txt -o relaxation_check --negate-xi \
    --proximal-leaflet upper --r-local 1.5 --r-far 3.7 --r-bin 0.1 \
    --tail 40 --stride 10 --nblocks 4 --begin-frame 0 --nproc 1 --dry-run
~~~

For split storage, supply each correct source root or build an explicit manifest containing absolute paths. The A1 XTC and TPR path pairs are in [windows.csv](../selection/windows.csv). Inspect the raw signs, inferred file names and accessible files before omitting `--dry-run`. These commands illustrate this workflow, independent of the 15 archived suite command lines. The far reference of 3.7 nm in this diagnostic differs from the 3.0 nm far radius used for ion and demixing calculations.

## Checks after a full run

1. Match every input label once to the system manifest. Compare counts and source hashes with [systems.csv](systems.csv).
2. Review `*_metadata.json`, `*_run.log` and any `*_failures.tsv`. Inspect incomplete groups, block validity, pressure-dependent box dimensions and the signed coordinate.
3. Use `*_windows.tsv` for numerical comparisons. Use the formatted table only for presentation. The [output dictionary](../production/1.3.3/docs/OUTPUTS.md) maps suffixes to measurements.
4. Apply any state lookup by label. The closest measured mean to zero can be the guard. Use the recorded `pmf_min` assignment for the interface. WHAM, manuscript tables and plotting scripts are separate data products.
