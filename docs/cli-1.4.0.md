# Command reference for 1.4.0

Generated from the release parser. Defaults apply to the parser before validation and profile-specific conversions. See the [current tutorial](tutorial.md) and [workflow](workflow.md).

Use `python -m pemia` from the matching source environment. The installed `pemia` entry point calls the same parser.

```text
usage: pemia [-h] [--version]
             {run,desolvation,xi,diffusion,permeability,acf-diagnostics,list-analyses}
             ...

PeMIA | Peptide Membrane Interaction Analysis

positional arguments:
  {run,desolvation,xi,diffusion,permeability,acf-diagnostics,list-analyses}
    run                 run all or any comma-separated feature selection
    desolvation         rev2-compatible flag profile using the new engine
    xi                  xi rev6-compatible flag profile using the new engine
    diffusion           PACF/VACF diffusion from dense GROMACS pullx series
    permeability        post-process PMF and diffusion into
                        resistance/permeability
    acf-diagnostics     plot representative core/surface/solvent position ACFs
    list-analyses       show feature names and aliases

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

## run

```text
usage: pemia run [-h] -l LIST -o OUT --peptide PEPTIDE [--membrane MEMBRANE]
                 [--water WATER] [--water-oxygen WATER_OXYGEN]
                 [--water-hydrogen WATER_HYDROGEN] [--phosphate PHOSPHATE]
                 [--carbonyl-o CARBONYL_O] [--cation CATION] [--anion ANION]
                 [--chol-resname CHOL_RESNAME] [--chol-ref CHOL_REF]
                 [-b BEGIN] [-e END] [--stride STRIDE] [--nblocks NBLOCKS]
                 [--proximal-sign {-1,1}]
                 [--proximal-check-min-xi PROXIMAL_CHECK_MIN_XI]
                 [--xi-box-margin XI_BOX_MARGIN]
                 [--hbond-da-cutoff-nm HBOND_DA_CUTOFF]
                 [--angle-cutoff HBOND_ANGLE_CUTOFF]
                 [--acceptor-mode {chemical,gromacs}]
                 [--min-h-charge MIN_H_CHARGE]
                 [--shell-cutoff-nm SHELL_CUTOFF] [--radius CYLINDER_RADIUS]
                 [--adaptive-radius ADAPTIVE_RADIUS]
                 [--core-half-width CORE_HALF_WIDTH]
                 [--desolvation-zmax DESOLVATION_ZMAX]
                 [--desolvation-zbin DESOLVATION_ZBIN]
                 [--min-phosphates MIN_PHOSPHATES]
                 [--electrostatics-zmax ELECTROSTATICS_ZMAX]
                 [--electrostatics-zbin ELECTROSTATICS_ZBIN]
                 [--psi-ref-margin PSI_REF_MARGIN]
                 [--neutralize {counterions,jellium,none}]
                 [--use-symmetrized-psi]
                 [--charged-atom-cutoff CHARGED_ATOM_CUTOFF]
                 [--bulk-min BULK_MIN] [--nominal-core-label NOMINAL_CORE_LABEL]
                 [--salt-cutoff SALT_CUTOFF]
                 [--near-radius NEAR_RADIUS] [--far-radius FAR_RADIUS]
                 [--ion-slab ION_SLAB] [--crossover-lo CROSSOVER_LO]
                 [--crossover-hi CROSSOVER_HI]
                 [--crossover-nsigma CROSSOVER_NSIGMA]
                 [--pull-column PULL_COLUMN]
                 [--series-format {gromacs,general,charmm,namd}]
                 [--coordinate-scale-to-nm COORDINATE_SCALE_TO_NM]
                 [--series-time-origin-ps SERIES_TIME_ORIGIN_PS]
                 [--sample-dt-fs SAMPLE_DT_FS]
                 [--dt-relative-tolerance DT_RELATIVE_TOLERANCE]
                 [--max-lag-ps MAX_LAG_PS] [--pacf-cutoff PACF_CUTOFF]
                 [--sensitivity-cutoffs C1,C2,...]
                 [--diffusion-mode {corrected,python-legacy,cpp-legacy}]
                 [--block-boundaries {auto,half-open,inclusive-legacy}]
                 [--correlation-method {fft,direct}]
                 [--backend {auto,cpu,gpu}] [--allow-cpu-fallback]
                 [--gpu-device GPU_DEVICE] [--fft-workers N|auto]
                 [--fft-chunk-samples FFT_CHUNK_SAMPLES]
                 [--memory-limit-mib MEMORY_LIMIT_MIB]
                 [--direct-max-operations DIRECT_MAX_OPERATIONS]
                 [--allow-skipped-lines]
                 [--max-coordinate-jump-nm MAX_COORDINATE_JUMP_NM]
                 [--disable-jump-check]
                 [--stationarity-segments STATIONARITY_SEGMENTS]
                 [--stationarity-threshold-sigma STATIONARITY_THRESHOLD_SIGMA]
                 [--tail-threshold TAIL_THRESHOLD]
                 [--min-valid-blocks MIN_VALID_BLOCKS]
                 [--full-series | --no-full-series]
                 [--save-correlation-curves] [--save-ds-curves]
                 [--require-all-estimators]
                 [--spring-k-kj-mol-nm2 SPRING_K_KJ_MOL_NM2]
                 [--mass-amu MASS_AMU] [--temperature-k TEMPERATURE_K]
                 [--ds-s-start DS_S_START] [--ds-s-end DS_S_END]
                 [--ds-s-increment DS_S_INCREMENT]
                 [--ds-root-scan-points DS_ROOT_SCAN_POINTS]
                 [--ds-fit-points DS_FIT_POINTS] [--version]
                 [--workers N|auto] [--start-method {spawn,forkserver,fork}]
                 [--progress-every PROGRESS_INTERVAL] [--log-file LOG_FILE]
                 [--log-level {DEBUG,INFO,WARNING,ERROR}]
                 [--checkpoint-dir CHECKPOINT_DIR] [--no-checkpoints]
                 [--resume] [--per-window] [--table-decimals TABLE_DECIMALS]
                 [--keep-going] [--dry-run] [--overwrite] [-v]
                 [--analyses ANALYSES] [--pullx-list PULLX_LIST]

options:
  -h, --help            show this help message and exit
  -l LIST, --list LIST  window list: topology trajectory [label] (default:
                        None)
  -o OUT, --out OUT     output prefix (default: None)
  --peptide PEPTIDE     explicit peptide selection; never use 'protein' for
                        DIPH/BIF (default: None)
  --membrane MEMBRANE
  --water WATER
  --water-oxygen WATER_OXYGEN
  --water-hydrogen WATER_HYDROGEN
                        water hydrogen atom names; '*' keeps every bonded
                        polar H (default: H1 H2 HW1 HW2)
  --phosphate PHOSPHATE
  --carbonyl-o CARBONYL_O
  --cation CATION
  --anion ANION
  --chol-resname CHOL_RESNAME
  --chol-ref CHOL_REF
  -b BEGIN, --begin BEGIN
                        inclusive start time in ns (default: None)
  -e END, --end END     inclusive end time in ns (default: None)
  --stride STRIDE
  --nblocks NBLOCKS
  --proximal-sign {-1,1}
  --proximal-check-min-xi PROXIMAL_CHECK_MIN_XI
  --xi-box-margin XI_BOX_MARGIN
  --hbond-da-cutoff-nm HBOND_DA_CUTOFF
  --angle-cutoff HBOND_ANGLE_CUTOFF
  --acceptor-mode {chemical,gromacs}
  --min-h-charge MIN_H_CHARGE
  --shell-cutoff-nm SHELL_CUTOFF
  --radius CYLINDER_RADIUS
  --adaptive-radius ADAPTIVE_RADIUS
  --core-half-width CORE_HALF_WIDTH
  --desolvation-zmax DESOLVATION_ZMAX
  --desolvation-zbin DESOLVATION_ZBIN
  --min-phosphates MIN_PHOSPHATES
  --electrostatics-zmax ELECTROSTATICS_ZMAX
  --electrostatics-zbin ELECTROSTATICS_ZBIN
  --psi-ref-margin PSI_REF_MARGIN
  --neutralize {counterions,jellium,none}
  --use-symmetrized-psi
  --charged-atom-cutoff CHARGED_ATOM_CUTOFF
  --bulk-min BULK_MIN
  --nominal-core-label NOMINAL_CORE_LABEL
                        exact window label designated as the electrostatic core
  --salt-cutoff SALT_CUTOFF
  --near-radius NEAR_RADIUS
  --far-radius FAR_RADIUS
  --ion-slab ION_SLAB
  --crossover-lo CROSSOVER_LO
  --crossover-hi CROSSOVER_HI
  --crossover-nsigma CROSSOVER_NSIGMA
  --version             show program's version number and exit
  --workers N|auto      independent window processes (default: 1)
  --start-method {spawn,forkserver,fork}
                        spawn is safest with MDAnalysis (default: spawn)
  --progress-every PROGRESS_INTERVAL
                        progress/log interval in seconds (default: 5.0)
  --log-file LOG_FILE   default: <out>_run.log (default: None)
  --log-level {DEBUG,INFO,WARNING,ERROR}
  --checkpoint-dir CHECKPOINT_DIR
                        default: <out>_checkpoints (default: None)
  --no-checkpoints
  --resume              reuse checkpoints only when options and input stats
                        match (default: False)
  --per-window          save compressed raw arrays for every window (default:
                        False)
  --table-decimals TABLE_DECIMALS
  --keep-going          record failed windows and continue; default is fail-
                        fast (default: False)
  --dry-run             prepare all selected modules and sample one frame of
                        the first window (default: False)
  --overwrite           allow replacement of existing final output files
                        (default: False)
  -v, --verbose
  --analyses ANALYSES   all, everything, diffusion, or comma-separated
                        features (default: None)
  --pullx-list PULLX_LIST
                        pullx [label] list attached by label when diffusion is
                        selected (default: None)

dense pull-coordinate diffusion:
  --pull-column PULL_COLUMN
                        1-based XVG coordinate column; column 1 is time
                        (default: 2)
  --series-format {gromacs,general,charmm,namd}
  --coordinate-scale-to-nm COORDINATE_SCALE_TO_NM
                        required for non-GROMACS input (raw value times this =
                        nm) (default: None)
  --series-time-origin-ps SERIES_TIME_ORIGIN_PS
                        synthetic first timestamp for formats without a time
                        column (default: 0.0)
  --sample-dt-fs SAMPLE_DT_FS
                        optional timestep assertion; otherwise inferred from
                        XVG (default: None)
  --dt-relative-tolerance DT_RELATIVE_TOLERANCE
  --max-lag-ps MAX_LAG_PS
  --pacf-cutoff PACF_CUTOFF
  --sensitivity-cutoffs C1,C2,...
  --diffusion-mode {corrected,python-legacy,cpp-legacy}
  --block-boundaries {auto,half-open,inclusive-legacy}
  --correlation-method {fft,direct}
  --backend {auto,cpu,gpu}
                        auto is deterministic CPU; GPU is explicit (default:
                        auto)
  --allow-cpu-fallback  permit a logged CPU fallback after a GPU failure
                        (default: False)
  --gpu-device GPU_DEVICE
  --fft-workers N|auto  CPU threads within each window process (default: 1)
  --fft-chunk-samples FFT_CHUNK_SAMPLES
                        force exact bounded-memory lag-limited FFT chunks
                        (default: None)
  --memory-limit-mib MEMORY_LIMIT_MIB
  --direct-max-operations DIRECT_MAX_OPERATIONS
  --allow-skipped-lines
                        non-strict slow reader; skipped row count remains in
                        metadata (default: False)
  --max-coordinate-jump-nm MAX_COORDINATE_JUMP_NM
  --disable-jump-check
  --stationarity-segments STATIONARITY_SEGMENTS
  --stationarity-threshold-sigma STATIONARITY_THRESHOLD_SIGMA
  --tail-threshold TAIL_THRESHOLD
  --min-valid-blocks MIN_VALID_BLOCKS
  --full-series, --no-full-series
  --save-correlation-curves
  --save-ds-curves
  --require-all-estimators
                        turn a partial PACF/VACF block result into a window
                        failure (default: False)
  --spring-k-kj-mol-nm2 SPRING_K_KJ_MOL_NM2
  --mass-amu MASS_AMU
  --temperature-k TEMPERATURE_K

advanced D(s) fitting:
  --ds-s-start DS_S_START
  --ds-s-end DS_S_END
  --ds-s-increment DS_S_INCREMENT
  --ds-root-scan-points DS_ROOT_SCAN_POINTS
  --ds-fit-points DS_FIT_POINTS
```

| Option | Type or action | Parser default | Accepted choices |
|---|---|---|---|
| `-l, --list` | text | `required` |  |
| `-o, --out` | text | `required` |  |
| `--peptide` | text | `required` |  |
| `--membrane` | text | `resname POPC POPE POPG PVCL2 PAICL2 CHL1` |  |
| `--water` | text | `resname TIP3 SOL` |  |
| `--water-oxygen` | text | `OH2 OW O` |  |
| `--water-hydrogen` | text | `H1 H2 HW1 HW2` |  |
| `--phosphate` | text | `name P P1 P3` |  |
| `--carbonyl-o` | text | `name O22 O32` |  |
| `--cation` | text | `resname SOD NA NA+ and name SOD NA NA+` |  |
| `--anion` | text | `resname CLA CL CL- and name CLA CL CL-` |  |
| `--chol-resname` | text | `CHL1` |  |
| `--chol-ref` | text | `name O3` |  |
| `-b, --begin` | float | `None` |  |
| `-e, --end` | float | `None` |  |
| `--stride` | int | `1` |  |
| `--nblocks` | int | `5` |  |
| `--proximal-sign` | int | `1` | -1, 1 |
| `--proximal-check-min-xi` | float | `4.7` |  |
| `--xi-box-margin` | float | `0.5` |  |
| `--hbond-da-cutoff-nm` | float | `0.35` |  |
| `--angle-cutoff` | float | `150.0` |  |
| `--acceptor-mode` | text | `chemical` | chemical, gromacs |
| `--min-h-charge` | float | `0.3` |  |
| `--shell-cutoff-nm` | float | `0.5` |  |
| `--radius` | float | `1.5` |  |
| `--adaptive-radius` | float | `1.0` |  |
| `--core-half-width` | float | `1.0` |  |
| `--desolvation-zmax` | float | `3.0` |  |
| `--desolvation-zbin` | float | `0.1` |  |
| `--min-phosphates` | int | `3` |  |
| `--electrostatics-zmax` | float | `10.0` |  |
| `--electrostatics-zbin` | float | `0.1` |  |
| `--psi-ref-margin` | float | `0.5` |  |
| `--neutralize` | text | `counterions` | counterions, jellium, none |
| `--use-symmetrized-psi` | flag | `False` |  |
| `--charged-atom-cutoff` | float | `0.5` |  |
| `--bulk-min` | float | `4.7` |  |
| `--nominal-core-label` | text | unset | Exact label in the window list. Requires electrostatics. |
| `--salt-cutoff` | float | `0.35` |  |
| `--near-radius` | float | `1.5` |  |
| `--far-radius` | float | `3.0` |  |
| `--ion-slab` | float | `2.5` |  |
| `--crossover-lo` | float | `-0.5` |  |
| `--crossover-hi` | float | `2.5` |  |
| `--crossover-nsigma` | float | `1.0` |  |
| `--pull-column` | int | `2` |  |
| `--series-format` | text | `gromacs` | gromacs, general, charmm, namd |
| `--coordinate-scale-to-nm` | float | `None` |  |
| `--series-time-origin-ps` | float | `0.0` |  |
| `--sample-dt-fs` | float | `None` |  |
| `--dt-relative-tolerance` | float | `1e-06` |  |
| `--max-lag-ps` | float | `1000.0` |  |
| `--pacf-cutoff` | float | `0.01` |  |
| `--sensitivity-cutoffs` | _cutoffs | `(0.02, 0.01, 0.005, 0.001, 0.0)` |  |
| `--diffusion-mode` | text | `corrected` | corrected, python-legacy, cpp-legacy |
| `--block-boundaries` | text | `auto` | auto, half-open, inclusive-legacy |
| `--correlation-method` | text | `fft` | fft, direct |
| `--backend` | text | `auto` | auto, cpu, gpu |
| `--allow-cpu-fallback` | flag | `False` |  |
| `--gpu-device` | int | `0` |  |
| `--fft-workers` | _workers | `1` |  |
| `--fft-chunk-samples` | int | `None` |  |
| `--memory-limit-mib` | int | `2048` |  |
| `--direct-max-operations` | int | `50000000` |  |
| `--allow-skipped-lines` | flag | `False` |  |
| `--max-coordinate-jump-nm` | float | `0.5` |  |
| `--disable-jump-check` | flag | `False` |  |
| `--stationarity-segments` | int | `10` |  |
| `--stationarity-threshold-sigma` | float | `1.0` |  |
| `--tail-threshold` | float | `0.02` |  |
| `--min-valid-blocks` | int | `2` |  |
| `--full-series, --no-full-series` | flag | `True` |  |
| `--save-correlation-curves` | flag | `False` |  |
| `--save-ds-curves` | flag | `False` |  |
| `--require-all-estimators` | flag | `False` |  |
| `--spring-k-kj-mol-nm2` | float | `0.0` |  |
| `--mass-amu` | float | `None` |  |
| `--temperature-k` | float | `None` |  |
| `--ds-s-start` | float | `1e-06` |  |
| `--ds-s-end` | float | `None` |  |
| `--ds-s-increment` | float | `0.0001` |  |
| `--ds-root-scan-points` | int | `256` |  |
| `--ds-fit-points` | int | `256` |  |
| `--version` | flag | `==SUPPRESS==` |  |
| `--workers` | _workers | `1` |  |
| `--start-method` | text | `spawn` | spawn, forkserver, fork |
| `--progress-every` | float | `5.0` |  |
| `--log-file` | text | `None` |  |
| `--log-level` | text | `INFO` | DEBUG, INFO, WARNING, ERROR |
| `--checkpoint-dir` | text | `None` |  |
| `--no-checkpoints` | flag | `False` |  |
| `--resume` | flag | `False` |  |
| `--per-window` | flag | `False` |  |
| `--table-decimals` | int | `3` |  |
| `--keep-going` | flag | `False` |  |
| `--dry-run` | flag | `False` |  |
| `--overwrite` | flag | `False` |  |
| `-v, --verbose` | flag | `False` |  |
| `--analyses` | text | `None` |  |
| `--pullx-list` | text | `None` |  |

## desolvation

```text
usage: pemia desolvation [-h] -l LIST -o OUT --peptide PEPTIDE
                         [--membrane MEMBRANE] [--water WATER]
                         [--water-oxygen WATER_OXYGEN]
                         [--water-hydrogen WATER_HYDROGEN]
                         [--phosphate PHOSPHATE] [--carbonyl-o CARBONYL_O]
                         [--cation CATION] [--anion ANION]
                         [--chol-resname CHOL_RESNAME] [--chol-ref CHOL_REF]
                         [-b BEGIN] [-e END] [--stride STRIDE]
                         [--nblocks NBLOCKS] [--proximal-sign {-1,1}]
                         [--proximal-check-min-xi PROXIMAL_CHECK_MIN_XI]
                         [--xi-box-margin XI_BOX_MARGIN] [--version]
                         [--workers N|auto]
                         [--start-method {spawn,forkserver,fork}]
                         [--progress-every PROGRESS_INTERVAL]
                         [--log-file LOG_FILE]
                         [--log-level {DEBUG,INFO,WARNING,ERROR}]
                         [--checkpoint-dir CHECKPOINT_DIR] [--no-checkpoints]
                         [--resume] [--per-window]
                         [--table-decimals TABLE_DECIMALS] [--keep-going]
                         [--dry-run] [--overwrite] [-v]
                         [--shell-cutoff SHELL_CUTOFF]
                         [--radius CYLINDER_RADIUS]
                         [--radius-lat ADAPTIVE_RADIUS]
                         [--half-width CORE_HALF_WIDTH]
                         [--zmax DESOLVATION_ZMAX] [--zbin DESOLVATION_ZBIN]
                         [--min-phosphates MIN_PHOSPHATES]
                         [--da-cutoff DA_CUTOFF]
                         [--angle-cutoff HBOND_ANGLE_CUTOFF]
                         [--acceptor-mode {chemical,gromacs}]
                         [--min-h-charge MIN_H_CHARGE]

options:
  -h, --help            show this help message and exit
  -l LIST, --list LIST  window list: topology trajectory [label] (default:
                        None)
  -o OUT, --out OUT     output prefix (default: None)
  --peptide PEPTIDE     explicit peptide selection; never use 'protein' for
                        DIPH/BIF (default: None)
  --membrane MEMBRANE
  --water WATER
  --water-oxygen WATER_OXYGEN
  --water-hydrogen WATER_HYDROGEN
                        water hydrogen atom names; '*' keeps every bonded
                        polar H (default: H1 H2 HW1 HW2)
  --phosphate PHOSPHATE
  --carbonyl-o CARBONYL_O
  --cation CATION
  --anion ANION
  --chol-resname CHOL_RESNAME
  --chol-ref CHOL_REF
  -b BEGIN, --begin BEGIN
                        inclusive start time in ns (default: None)
  -e END, --end END     inclusive end time in ns (default: None)
  --stride STRIDE
  --nblocks NBLOCKS
  --proximal-sign {-1,1}
  --proximal-check-min-xi PROXIMAL_CHECK_MIN_XI
  --xi-box-margin XI_BOX_MARGIN
  --version             show program's version number and exit
  --workers N|auto      independent window processes (default: 1)
  --start-method {spawn,forkserver,fork}
                        spawn is safest with MDAnalysis (default: spawn)
  --progress-every PROGRESS_INTERVAL
                        progress/log interval in seconds (default: 5.0)
  --log-file LOG_FILE   default: <out>_run.log (default: None)
  --log-level {DEBUG,INFO,WARNING,ERROR}
  --checkpoint-dir CHECKPOINT_DIR
                        default: <out>_checkpoints (default: None)
  --no-checkpoints
  --resume              reuse checkpoints only when options and input stats
                        match (default: False)
  --per-window          save compressed raw arrays for every window (default:
                        False)
  --table-decimals TABLE_DECIMALS
  --keep-going          record failed windows and continue; default is fail-
                        fast (default: False)
  --dry-run             prepare all selected modules and sample one frame of
                        the first window (default: False)
  --overwrite           allow replacement of existing final output files
                        (default: False)
  -v, --verbose
  --shell-cutoff SHELL_CUTOFF
                        historical unit: Angstrom (default: 5.0)
  --radius CYLINDER_RADIUS
  --radius-lat ADAPTIVE_RADIUS
  --half-width CORE_HALF_WIDTH
  --zmax DESOLVATION_ZMAX
  --zbin DESOLVATION_ZBIN
  --min-phosphates MIN_PHOSPHATES
  --da-cutoff DA_CUTOFF
                        historical unit: Angstrom (default: 3.5)
  --angle-cutoff HBOND_ANGLE_CUTOFF
  --acceptor-mode {chemical,gromacs}
  --min-h-charge MIN_H_CHARGE
```

| Option | Type or action | Parser default | Accepted choices |
|---|---|---|---|
| `-l, --list` | text | `required` |  |
| `-o, --out` | text | `required` |  |
| `--peptide` | text | `required` |  |
| `--membrane` | text | `resname POPC POPE POPG PVCL2 PAICL2 CHL1` |  |
| `--water` | text | `resname TIP3 SOL` |  |
| `--water-oxygen` | text | `OH2 OW O` |  |
| `--water-hydrogen` | text | `H1 H2 HW1 HW2` |  |
| `--phosphate` | text | `name P P1 P3` |  |
| `--carbonyl-o` | text | `name O22 O32` |  |
| `--cation` | text | `resname SOD NA NA+ and name SOD NA NA+` |  |
| `--anion` | text | `resname CLA CL CL- and name CLA CL CL-` |  |
| `--chol-resname` | text | `CHL1` |  |
| `--chol-ref` | text | `name O3` |  |
| `-b, --begin` | float | `None` |  |
| `-e, --end` | float | `None` |  |
| `--stride` | int | `1` |  |
| `--nblocks` | int | `5` |  |
| `--proximal-sign` | int | `1` | -1, 1 |
| `--proximal-check-min-xi` | float | `4.7` |  |
| `--xi-box-margin` | float | `0.5` |  |
| `--version` | flag | `==SUPPRESS==` |  |
| `--workers` | _workers | `1` |  |
| `--start-method` | text | `spawn` | spawn, forkserver, fork |
| `--progress-every` | float | `5.0` |  |
| `--log-file` | text | `None` |  |
| `--log-level` | text | `INFO` | DEBUG, INFO, WARNING, ERROR |
| `--checkpoint-dir` | text | `None` |  |
| `--no-checkpoints` | flag | `False` |  |
| `--resume` | flag | `False` |  |
| `--per-window` | flag | `False` |  |
| `--table-decimals` | int | `3` |  |
| `--keep-going` | flag | `False` |  |
| `--dry-run` | flag | `False` |  |
| `--overwrite` | flag | `False` |  |
| `-v, --verbose` | flag | `False` |  |
| `--shell-cutoff` | float | `5.0` |  |
| `--radius` | float | `1.5` |  |
| `--radius-lat` | float | `1.0` |  |
| `--half-width` | float | `1.0` |  |
| `--zmax` | float | `3.0` |  |
| `--zbin` | float | `0.1` |  |
| `--min-phosphates` | int | `3` |  |
| `--da-cutoff` | float | `3.5` |  |
| `--angle-cutoff` | float | `150.0` |  |
| `--acceptor-mode` | text | `chemical` | chemical, gromacs |
| `--min-h-charge` | float | `0.3` |  |

## xi

```text
usage: pemia xi [-h] -l LIST -o OUT --peptide PEPTIDE [--membrane MEMBRANE]
                [--water WATER] [--water-oxygen WATER_OXYGEN]
                [--water-hydrogen WATER_HYDROGEN] [--phosphate PHOSPHATE]
                [--carbonyl-o CARBONYL_O] [--cation CATION] [--anion ANION]
                [--chol-resname CHOL_RESNAME] [--chol-ref CHOL_REF] [-b BEGIN]
                [-e END] [--stride STRIDE] [--nblocks NBLOCKS]
                [--proximal-sign {-1,1}]
                [--proximal-check-min-xi PROXIMAL_CHECK_MIN_XI]
                [--xi-box-margin XI_BOX_MARGIN] [--version] [--workers N|auto]
                [--start-method {spawn,forkserver,fork}]
                [--progress-every PROGRESS_INTERVAL] [--log-file LOG_FILE]
                [--log-level {DEBUG,INFO,WARNING,ERROR}]
                [--checkpoint-dir CHECKPOINT_DIR] [--no-checkpoints]
                [--resume] [--per-window] [--table-decimals TABLE_DECIMALS]
                [--keep-going] [--dry-run] [--overwrite] [-v]
                [--bulk-min BULK_MIN] [--nominal-core-label NOMINAL_CORE_LABEL]
                [--zmax ELECTROSTATICS_ZMAX]
                [--zbin ELECTROSTATICS_ZBIN] [--psi-ref-margin PSI_REF_MARGIN]
                [--neutralize {counterions,jellium,none}]
                [--use-symmetrized-psi]
                [--charged-atom-cutoff CHARGED_ATOM_CUTOFF]
                [--da-cutoff DA_CUTOFF] [--angle-cutoff HBOND_ANGLE_CUTOFF]
                [--salt-cutoff SALT_CUTOFF] [--near-radius NEAR_RADIUS]
                [--far-radius FAR_RADIUS] [--ion-slab ION_SLAB]
                [--crossover-lo CROSSOVER_LO] [--crossover-hi CROSSOVER_HI]
                [--crossover-nsigma CROSSOVER_NSIGMA]

options:
  -h, --help            show this help message and exit
  -l LIST, --list LIST  window list: topology trajectory [label] (default:
                        None)
  -o OUT, --out OUT     output prefix (default: None)
  --peptide PEPTIDE     explicit peptide selection; never use 'protein' for
                        DIPH/BIF (default: None)
  --membrane MEMBRANE
  --water WATER
  --water-oxygen WATER_OXYGEN
  --water-hydrogen WATER_HYDROGEN
                        water hydrogen atom names; '*' keeps every bonded
                        polar H (default: *)
  --phosphate PHOSPHATE
  --carbonyl-o CARBONYL_O
  --cation CATION
  --anion ANION
  --chol-resname CHOL_RESNAME
  --chol-ref CHOL_REF
  -b BEGIN, --begin BEGIN
                        inclusive start time in ns (default: 60.0)
  -e END, --end END     inclusive end time in ns (default: None)
  --stride STRIDE
  --nblocks NBLOCKS
  --proximal-sign {-1,1}
  --proximal-check-min-xi PROXIMAL_CHECK_MIN_XI
  --xi-box-margin XI_BOX_MARGIN
  --version             show program's version number and exit
  --workers N|auto      independent window processes (default: 1)
  --start-method {spawn,forkserver,fork}
                        spawn is safest with MDAnalysis (default: spawn)
  --progress-every PROGRESS_INTERVAL
                        progress/log interval in seconds (default: 5.0)
  --log-file LOG_FILE   default: <out>_run.log (default: None)
  --log-level {DEBUG,INFO,WARNING,ERROR}
  --checkpoint-dir CHECKPOINT_DIR
                        default: <out>_checkpoints (default: None)
  --no-checkpoints
  --resume              reuse checkpoints only when options and input stats
                        match (default: False)
  --per-window          save compressed raw arrays for every window (default:
                        False)
  --table-decimals TABLE_DECIMALS
  --keep-going          record failed windows and continue; default is fail-
                        fast (default: False)
  --dry-run             prepare all selected modules and sample one frame of
                        the first window (default: False)
  --overwrite           allow replacement of existing final output files
                        (default: False)
  -v, --verbose
  --bulk-min BULK_MIN
  --nominal-core-label NOMINAL_CORE_LABEL
                        exact window label designated as the electrostatic core
  --zmax ELECTROSTATICS_ZMAX
  --zbin ELECTROSTATICS_ZBIN
  --psi-ref-margin PSI_REF_MARGIN
  --neutralize {counterions,jellium,none}
  --use-symmetrized-psi
  --charged-atom-cutoff CHARGED_ATOM_CUTOFF
  --da-cutoff DA_CUTOFF
                        historical xi-rev6 unit: nm (default: 0.35)
  --angle-cutoff HBOND_ANGLE_CUTOFF
  --salt-cutoff SALT_CUTOFF
  --near-radius NEAR_RADIUS
  --far-radius FAR_RADIUS
  --ion-slab ION_SLAB
  --crossover-lo CROSSOVER_LO
  --crossover-hi CROSSOVER_HI
  --crossover-nsigma CROSSOVER_NSIGMA
```

| Option | Type or action | Parser default | Accepted choices |
|---|---|---|---|
| `-l, --list` | text | `required` |  |
| `-o, --out` | text | `required` |  |
| `--peptide` | text | `required` |  |
| `--membrane` | text | `resname POPC POPE POPG PVCL2 PAICL2 CHL1` |  |
| `--water` | text | `resname TIP3 SOL` |  |
| `--water-oxygen` | text | `OH2 OW O` |  |
| `--water-hydrogen` | text | `*` |  |
| `--phosphate` | text | `name P P1 P3` |  |
| `--carbonyl-o` | text | `name O22 O32` |  |
| `--cation` | text | `resname SOD NA NA+ and name SOD NA NA+` |  |
| `--anion` | text | `resname CLA CL CL- and name CLA CL CL-` |  |
| `--chol-resname` | text | `CHL1` |  |
| `--chol-ref` | text | `name O3` |  |
| `-b, --begin` | float | `60.0` |  |
| `-e, --end` | float | `None` |  |
| `--stride` | int | `10` |  |
| `--nblocks` | int | `5` |  |
| `--proximal-sign` | int | `1` | -1, 1 |
| `--proximal-check-min-xi` | float | `4.7` |  |
| `--xi-box-margin` | float | `0.5` |  |
| `--version` | flag | `==SUPPRESS==` |  |
| `--workers` | _workers | `1` |  |
| `--start-method` | text | `spawn` | spawn, forkserver, fork |
| `--progress-every` | float | `5.0` |  |
| `--log-file` | text | `None` |  |
| `--log-level` | text | `INFO` | DEBUG, INFO, WARNING, ERROR |
| `--checkpoint-dir` | text | `None` |  |
| `--no-checkpoints` | flag | `False` |  |
| `--resume` | flag | `False` |  |
| `--per-window` | flag | `False` |  |
| `--table-decimals` | int | `3` |  |
| `--keep-going` | flag | `False` |  |
| `--dry-run` | flag | `False` |  |
| `--overwrite` | flag | `False` |  |
| `-v, --verbose` | flag | `False` |  |
| `--bulk-min` | float | `4.7` |  |
| `--nominal-core-label` | text | unset | Exact label in the window list. Requires electrostatics. |
| `--zmax` | float | `10.0` |  |
| `--zbin` | float | `0.1` |  |
| `--psi-ref-margin` | float | `0.5` |  |
| `--neutralize` | text | `counterions` | counterions, jellium, none |
| `--use-symmetrized-psi` | flag | `False` |  |
| `--charged-atom-cutoff` | float | `0.5` |  |
| `--da-cutoff` | float | `0.35` |  |
| `--angle-cutoff` | float | `150.0` |  |
| `--salt-cutoff` | float | `0.35` |  |
| `--near-radius` | float | `1.5` |  |
| `--far-radius` | float | `3.0` |  |
| `--ion-slab` | float | `2.5` |  |
| `--crossover-lo` | float | `-0.5` |  |
| `--crossover-hi` | float | `2.5` |  |
| `--crossover-nsigma` | float | `1.0` |  |

## diffusion

```text
usage: pemia diffusion [-h] -l LIST -o OUT [-b BEGIN] [-e END]
                       [--nblocks NBLOCKS] [--estimators ESTIMATORS]
                       [--pull-column PULL_COLUMN]
                       [--series-format {gromacs,general,charmm,namd}]
                       [--coordinate-scale-to-nm COORDINATE_SCALE_TO_NM]
                       [--series-time-origin-ps SERIES_TIME_ORIGIN_PS]
                       [--sample-dt-fs SAMPLE_DT_FS]
                       [--dt-relative-tolerance DT_RELATIVE_TOLERANCE]
                       [--max-lag-ps MAX_LAG_PS] [--pacf-cutoff PACF_CUTOFF]
                       [--sensitivity-cutoffs C1,C2,...]
                       [--diffusion-mode {corrected,python-legacy,cpp-legacy}]
                       [--block-boundaries {auto,half-open,inclusive-legacy}]
                       [--correlation-method {fft,direct}]
                       [--backend {auto,cpu,gpu}] [--allow-cpu-fallback]
                       [--gpu-device GPU_DEVICE] [--fft-workers N|auto]
                       [--fft-chunk-samples FFT_CHUNK_SAMPLES]
                       [--memory-limit-mib MEMORY_LIMIT_MIB]
                       [--direct-max-operations DIRECT_MAX_OPERATIONS]
                       [--allow-skipped-lines]
                       [--max-coordinate-jump-nm MAX_COORDINATE_JUMP_NM]
                       [--disable-jump-check]
                       [--stationarity-segments STATIONARITY_SEGMENTS]
                       [--stationarity-threshold-sigma STATIONARITY_THRESHOLD_SIGMA]
                       [--tail-threshold TAIL_THRESHOLD]
                       [--min-valid-blocks MIN_VALID_BLOCKS]
                       [--full-series | --no-full-series]
                       [--save-correlation-curves] [--save-ds-curves]
                       [--require-all-estimators]
                       [--spring-k-kj-mol-nm2 SPRING_K_KJ_MOL_NM2]
                       [--mass-amu MASS_AMU] [--temperature-k TEMPERATURE_K]
                       [--ds-s-start DS_S_START] [--ds-s-end DS_S_END]
                       [--ds-s-increment DS_S_INCREMENT]
                       [--ds-root-scan-points DS_ROOT_SCAN_POINTS]
                       [--ds-fit-points DS_FIT_POINTS] [--version]
                       [--workers N|auto]
                       [--start-method {spawn,forkserver,fork}]
                       [--progress-every PROGRESS_INTERVAL]
                       [--log-file LOG_FILE]
                       [--log-level {DEBUG,INFO,WARNING,ERROR}]
                       [--checkpoint-dir CHECKPOINT_DIR] [--no-checkpoints]
                       [--resume] [--per-window]
                       [--table-decimals TABLE_DECIMALS] [--keep-going]
                       [--dry-run] [--overwrite] [-v]

options:
  -h, --help            show this help message and exit
  -l LIST, --list LIST  series list: pullx [label] (default: None)
  -o OUT, --out OUT     output prefix (default: None)
  -b BEGIN, --begin BEGIN
                        inclusive start time in ns (default: None)
  -e END, --end END     inclusive end time in ns (default: None)
  --nblocks NBLOCKS
  --estimators ESTIMATORS
                        pacf, vacf, or both; comma-separated/repeatable
                        (default: None)
  --version             show program's version number and exit
  --workers N|auto      independent window processes (default: 1)
  --start-method {spawn,forkserver,fork}
                        spawn is safest with MDAnalysis (default: spawn)
  --progress-every PROGRESS_INTERVAL
                        progress/log interval in seconds (default: 5.0)
  --log-file LOG_FILE   default: <out>_run.log (default: None)
  --log-level {DEBUG,INFO,WARNING,ERROR}
  --checkpoint-dir CHECKPOINT_DIR
                        default: <out>_checkpoints (default: None)
  --no-checkpoints
  --resume              reuse checkpoints only when options and input stats
                        match (default: False)
  --per-window          save compressed raw arrays for every window (default:
                        False)
  --table-decimals TABLE_DECIMALS
  --keep-going          record failed windows and continue; default is fail-
                        fast (default: False)
  --dry-run             prepare all selected modules and sample one frame of
                        the first window (default: False)
  --overwrite           allow replacement of existing final output files
                        (default: False)
  -v, --verbose

dense pull-coordinate diffusion:
  --pull-column PULL_COLUMN
                        1-based XVG coordinate column; column 1 is time
                        (default: 2)
  --series-format {gromacs,general,charmm,namd}
  --coordinate-scale-to-nm COORDINATE_SCALE_TO_NM
                        required for non-GROMACS input (raw value times this =
                        nm) (default: None)
  --series-time-origin-ps SERIES_TIME_ORIGIN_PS
                        synthetic first timestamp for formats without a time
                        column (default: 0.0)
  --sample-dt-fs SAMPLE_DT_FS
                        optional timestep assertion; otherwise inferred from
                        XVG (default: None)
  --dt-relative-tolerance DT_RELATIVE_TOLERANCE
  --max-lag-ps MAX_LAG_PS
  --pacf-cutoff PACF_CUTOFF
  --sensitivity-cutoffs C1,C2,...
  --diffusion-mode {corrected,python-legacy,cpp-legacy}
  --block-boundaries {auto,half-open,inclusive-legacy}
  --correlation-method {fft,direct}
  --backend {auto,cpu,gpu}
                        auto is deterministic CPU; GPU is explicit (default:
                        auto)
  --allow-cpu-fallback  permit a logged CPU fallback after a GPU failure
                        (default: False)
  --gpu-device GPU_DEVICE
  --fft-workers N|auto  CPU threads within each window process (default: 1)
  --fft-chunk-samples FFT_CHUNK_SAMPLES
                        force exact bounded-memory lag-limited FFT chunks
                        (default: None)
  --memory-limit-mib MEMORY_LIMIT_MIB
  --direct-max-operations DIRECT_MAX_OPERATIONS
  --allow-skipped-lines
                        non-strict slow reader; skipped row count remains in
                        metadata (default: False)
  --max-coordinate-jump-nm MAX_COORDINATE_JUMP_NM
  --disable-jump-check
  --stationarity-segments STATIONARITY_SEGMENTS
  --stationarity-threshold-sigma STATIONARITY_THRESHOLD_SIGMA
  --tail-threshold TAIL_THRESHOLD
  --min-valid-blocks MIN_VALID_BLOCKS
  --full-series, --no-full-series
  --save-correlation-curves
  --save-ds-curves
  --require-all-estimators
                        turn a partial PACF/VACF block result into a window
                        failure (default: False)
  --spring-k-kj-mol-nm2 SPRING_K_KJ_MOL_NM2
  --mass-amu MASS_AMU
  --temperature-k TEMPERATURE_K

advanced D(s) fitting:
  --ds-s-start DS_S_START
  --ds-s-end DS_S_END
  --ds-s-increment DS_S_INCREMENT
  --ds-root-scan-points DS_ROOT_SCAN_POINTS
  --ds-fit-points DS_FIT_POINTS
```

| Option | Type or action | Parser default | Accepted choices |
|---|---|---|---|
| `-l, --list` | text | `required` |  |
| `-o, --out` | text | `required` |  |
| `-b, --begin` | float | `None` |  |
| `-e, --end` | float | `None` |  |
| `--nblocks` | int | `4` |  |
| `--estimators` | text | `None` |  |
| `--pull-column` | int | `2` |  |
| `--series-format` | text | `gromacs` | gromacs, general, charmm, namd |
| `--coordinate-scale-to-nm` | float | `None` |  |
| `--series-time-origin-ps` | float | `0.0` |  |
| `--sample-dt-fs` | float | `None` |  |
| `--dt-relative-tolerance` | float | `1e-06` |  |
| `--max-lag-ps` | float | `1000.0` |  |
| `--pacf-cutoff` | float | `0.01` |  |
| `--sensitivity-cutoffs` | _cutoffs | `(0.02, 0.01, 0.005, 0.001, 0.0)` |  |
| `--diffusion-mode` | text | `corrected` | corrected, python-legacy, cpp-legacy |
| `--block-boundaries` | text | `auto` | auto, half-open, inclusive-legacy |
| `--correlation-method` | text | `fft` | fft, direct |
| `--backend` | text | `auto` | auto, cpu, gpu |
| `--allow-cpu-fallback` | flag | `False` |  |
| `--gpu-device` | int | `0` |  |
| `--fft-workers` | _workers | `1` |  |
| `--fft-chunk-samples` | int | `None` |  |
| `--memory-limit-mib` | int | `2048` |  |
| `--direct-max-operations` | int | `50000000` |  |
| `--allow-skipped-lines` | flag | `False` |  |
| `--max-coordinate-jump-nm` | float | `0.5` |  |
| `--disable-jump-check` | flag | `False` |  |
| `--stationarity-segments` | int | `10` |  |
| `--stationarity-threshold-sigma` | float | `1.0` |  |
| `--tail-threshold` | float | `0.02` |  |
| `--min-valid-blocks` | int | `2` |  |
| `--full-series, --no-full-series` | flag | `True` |  |
| `--save-correlation-curves` | flag | `False` |  |
| `--save-ds-curves` | flag | `False` |  |
| `--require-all-estimators` | flag | `False` |  |
| `--spring-k-kj-mol-nm2` | float | `0.0` |  |
| `--mass-amu` | float | `None` |  |
| `--temperature-k` | float | `None` |  |
| `--ds-s-start` | float | `1e-06` |  |
| `--ds-s-end` | float | `None` |  |
| `--ds-s-increment` | float | `0.0001` |  |
| `--ds-root-scan-points` | int | `256` |  |
| `--ds-fit-points` | int | `256` |  |
| `--version` | flag | `==SUPPRESS==` |  |
| `--workers` | _workers | `1` |  |
| `--start-method` | text | `spawn` | spawn, forkserver, fork |
| `--progress-every` | float | `5.0` |  |
| `--log-file` | text | `None` |  |
| `--log-level` | text | `INFO` | DEBUG, INFO, WARNING, ERROR |
| `--checkpoint-dir` | text | `None` |  |
| `--no-checkpoints` | flag | `False` |  |
| `--resume` | flag | `False` |  |
| `--per-window` | flag | `False` |  |
| `--table-decimals` | int | `3` |  |
| `--keep-going` | flag | `False` |  |
| `--dry-run` | flag | `False` |  |
| `--overwrite` | flag | `False` |  |
| `-v, --verbose` | flag | `False` |  |

## permeability

```text
usage: pemia permeability [-h] --pmf PMF [--pmf-bootstrap PMF_BOOTSTRAP]
                          [--pmf-histogram PMF_HISTOGRAM] --windows WINDOWS
                          [--diffusion-blocks DIFFUSION_BLOCKS]
                          [--metadata METADATA] -o OUT --path
                          {half,symmetric-full,full} [--estimators ESTIMATORS]
                          [--temperature-k TEMPERATURE_K]
                          [--energy-unit {auto,kcal,kj}]
                          [--pmf-x-sign {auto,as-is,negate}]
                          [--pmf-zero {bulk,right,left,none}]
                          [--bulk-min BULK_MIN_NM] [--xi-min XI_MIN_NM]
                          [--xi-max XI_MAX_NM]
                          [--interpolation {log-linear,linear}]
                          [--coverage-policy {strict,overlap,snap,support-clamp}]
                          [--endpoint-tolerance-nm ENDPOINT_TOLERANCE_NM]
                          [--max-support-extension-nm MAX_SUPPORT_EXTENSION_NM]
                          [--min-histogram-relative-count MIN_HISTOGRAM_RELATIVE_COUNT]
                          [--min-histogram-contributors MIN_HISTOGRAM_CONTRIBUTORS]
                          [--max-diffusion-gap-nm MAX_DIFFUSION_GAP_NM]
                          [--max-pmf-gap-nm MAX_PMF_GAP_NM]
                          [--pacf-sensitivity-cutoff PACF_SENSITIVITY_CUTOFF]
                          [--min-valid-blocks MIN_VALID_BLOCKS]
                          [--confidence CONFIDENCE]
                          [--qc-policy {warn,strict,ignore}]
                          [--vacf-min-r2 VACF_MIN_R2] [--plots | --no-plots]
                          [--plot-formats png,pdf,svg] [--log-file LOG_FILE]
                          [--log-level {DEBUG,INFO,WARNING,ERROR}]
                          [--overwrite] [-v] [--version]

options:
  -h, --help            show this help message and exit
  --pmf PMF             GROMACS WHAM PMF XVG (default: None)
  --pmf-bootstrap PMF_BOOTSTRAP
                        WHAM bsProfs XVG; whole profiles retain spatial
                        covariance (default: None)
  --pmf-histogram PMF_HISTOGRAM
                        GROMACS WHAM -hist XVG; required by support-clamp
                        coverage (default: None)
  --windows WINDOWS     PeMIA <prefix>_windows.tsv (default: None)
  --diffusion-blocks DIFFUSION_BLOCKS
                        PeMIA <prefix>_diffusion_blocks.tsv for uncertainty
                        (default: None)
  --metadata METADATA   PeMIA <prefix>_metadata.json for
                        provenance/sensitivity cutoffs (default: None)
  -o OUT, --out OUT     output prefix (default: None)
  --path {half,symmetric-full,full}
                        half/supplied full integrate once; symmetric-full
                        doubles half resistance (default: None)
  --estimators ESTIMATORS
                        pacf, vacf, or both; comma-separated/repeatable
                        (default: None)
  --temperature-k TEMPERATURE_K
                        otherwise inferred from the WHAM command header
                        (default: None)
  --energy-unit {auto,kcal,kj}
  --pmf-x-sign {auto,as-is,negate}
  --pmf-zero {bulk,right,left,none}
  --bulk-min BULK_MIN_NM
  --xi-min XI_MIN_NM
  --xi-max XI_MAX_NM
  --interpolation {log-linear,linear}
  --coverage-policy {strict,overlap,snap,support-clamp}
                        endpoint rule; support-clamp retains PMF bins only
                        with histogram support (default: strict)
  --endpoint-tolerance-nm ENDPOINT_TOLERANCE_NM
                        largest numerical endpoint mismatch accepted by
                        coverage-policy snap (default: 0.001)
  --max-support-extension-nm MAX_SUPPORT_EXTENSION_NM
                        largest endpoint distance allowed for support-clamp
                        (default: 0.12)
  --min-histogram-relative-count MIN_HISTOGRAM_RELATIVE_COUNT
                        minimum combined count/max-bin count in every extended
                        PMF bin (default: 0.01)
  --min-histogram-contributors MIN_HISTOGRAM_CONTRIBUTORS
                        minimum histogram columns with nonzero counts per
                        extended PMF bin (default: 1)
  --max-diffusion-gap-nm MAX_DIFFUSION_GAP_NM
  --max-pmf-gap-nm MAX_PMF_GAP_NM
  --pacf-sensitivity-cutoff PACF_SENSITIVITY_CUTOFF
                        select a saved PACF cutoff (0 uses full lag). Requires
                        PACF, --metadata and --diffusion-blocks (default: None)
  --min-valid-blocks MIN_VALID_BLOCKS
                        default: value in metadata, otherwise 2 (default:
                        None)
  --confidence CONFIDENCE
  --qc-policy {warn,strict,ignore}
  --vacf-min-r2 VACF_MIN_R2
  --plots, --no-plots
  --plot-formats png,pdf,svg
  --log-file LOG_FILE   default: <out>_permeability.log (default: None)
  --log-level {DEBUG,INFO,WARNING,ERROR}
  --overwrite
  -v, --verbose
  --version             show program's version number and exit
```

| Option | Type or action | Parser default | Accepted choices |
|---|---|---|---|
| `--pmf` | text | `required` |  |
| `--pmf-bootstrap` | text | `None` |  |
| `--pmf-histogram` | text | `None` |  |
| `--windows` | text | `required` |  |
| `--diffusion-blocks` | text | `None` |  |
| `--metadata` | text | `None` |  |
| `-o, --out` | text | `required` |  |
| `--path` | text | `required` | half, symmetric-full, full |
| `--estimators` | text | `None` |  |
| `--temperature-k` | float | `None` |  |
| `--energy-unit` | text | `auto` | auto, kcal, kj |
| `--pmf-x-sign` | text | `auto` | auto, as-is, negate |
| `--pmf-zero` | text | `bulk` | bulk, right, left, none |
| `--bulk-min` | float | `4.7` |  |
| `--xi-min` | float | `None` |  |
| `--xi-max` | float | `None` |  |
| `--interpolation` | text | `log-linear` | log-linear, linear |
| `--coverage-policy` | text | `strict` | strict, overlap, snap, support-clamp |
| `--endpoint-tolerance-nm` | float | `0.001` |  |
| `--max-support-extension-nm` | float | `0.12` |  |
| `--min-histogram-relative-count` | float | `0.01` |  |
| `--min-histogram-contributors` | int | `1` |  |
| `--max-diffusion-gap-nm` | float | `0.25` |  |
| `--max-pmf-gap-nm` | float | `0.05` |  |
| `--pacf-sensitivity-cutoff` | float | `None` |  |
| `--min-valid-blocks` | int | `None` |  |
| `--confidence` | float | `0.95` |  |
| `--qc-policy` | text | `warn` | warn, strict, ignore |
| `--vacf-min-r2` | float | `0.5` |  |
| `--plots, --no-plots` | flag | `True` |  |
| `--plot-formats` | _plot_formats | `('png', 'pdf')` |  |
| `--log-file` | text | `None` |  |
| `--log-level` | text | `INFO` | DEBUG, INFO, WARNING, ERROR |
| `--overwrite` | flag | `False` |  |
| `-v, --verbose` | flag | `False` |  |
| `--version` | flag | `==SUPPRESS==` |  |

## acf-diagnostics

```text
usage: pemia acf-diagnostics [-h] --windows WINDOWS -o OUT [--pmf PMF]
                             [--path-root PATH_ROOT] [-b BEGIN] [-e END]
                             [--nblocks NBLOCKS]
                             [--full-max-lag-ps FULL_MAX_LAG_PS]
                             [--block-max-lag-ps BLOCK_MAX_LAG_PS]
                             [--pacf-cutoff PACF_CUTOFF]
                             [--core-xi CORE_XI_NM]
                             [--surface-xi SURFACE_XI_NM]
                             [--solvent-xi SOLVENT_XI_NM]
                             [--core-window CORE_WINDOW_LABEL]
                             [--surface-window SURFACE_WINDOW_LABEL]
                             [--solvent-window SOLVENT_WINDOW_LABEL]
                             [--pmf-x-sign {auto,as-is,negate}]
                             [--plot-points PLOT_POINTS]
                             [--plots | --no-plots] [--plot-full-series]
                             [--plot-window-labels]
                             [--plot-formats png,pdf,svg]
                             [--pull-column PULL_COLUMN]
                             [--series-format {gromacs,general,charmm,namd}]
                             [--coordinate-scale-to-nm COORDINATE_SCALE_TO_NM]
                             [--series-time-origin-ps SERIES_TIME_ORIGIN_PS]
                             [--sample-dt-fs SAMPLE_DT_FS]
                             [--dt-relative-tolerance DT_RELATIVE_TOLERANCE]
                             [--allow-skipped-lines]
                             [--max-coordinate-jump-nm MAX_COORDINATE_JUMP_NM]
                             [--disable-jump-check]
                             [--stationarity-segments STATIONARITY_SEGMENTS]
                             [--stationarity-threshold-sigma STATIONARITY_THRESHOLD_SIGMA]
                             [--tail-threshold TAIL_THRESHOLD]
                             [--diffusion-mode {corrected,python-legacy,cpp-legacy}]
                             [--block-boundaries {auto,half-open,inclusive-legacy}]
                             [--correlation-method {fft,direct}]
                             [--backend {auto,cpu,gpu}] [--allow-cpu-fallback]
                             [--gpu-device GPU_DEVICE] [--fft-workers N|auto]
                             [--fft-chunk-samples FFT_CHUNK_SAMPLES]
                             [--memory-limit-mib MEMORY_LIMIT_MIB]
                             [--direct-max-operations DIRECT_MAX_OPERATIONS]
                             [--log-file LOG_FILE]
                             [--log-level {DEBUG,INFO,WARNING,ERROR}]
                             [--overwrite] [-v] [--version]

options:
  -h, --help            show this help message and exit
  --windows WINDOWS     PeMIA <prefix>_windows.tsv containing pullx paths
                        (default: None)
  -o OUT, --out OUT     output prefix (default: None)
  --pmf PMF             optional WHAM PMF used to locate the surface minimum
                        (default: None)
  --path-root PATH_ROOT
                        base directory for relative pullx paths in the windows
                        table (default: None)
  -b BEGIN, --begin BEGIN
                        inclusive selected start time in ns (default: None)
  -e END, --end END     inclusive selected end time in ns (default: None)
  --nblocks NBLOCKS     non-overlapping diagnostic blocks (default: 4)
  --full-max-lag-ps FULL_MAX_LAG_PS
                        long lag used only for the full-series diagnostic
                        (default: 5000.0)
  --block-max-lag-ps BLOCK_MAX_LAG_PS
                        lag for each non-overlapping block (default: 2000.0)
  --pacf-cutoff PACF_CUTOFF
  --core-xi CORE_XI_NM
  --surface-xi SURFACE_XI_NM
                        surface target; default is PMF global minimum, or 2 nm
                        without PMF (default: None)
  --solvent-xi SOLVENT_XI_NM
  --core-window CORE_WINDOW_LABEL
                        exact windows-table label for the core (overrides
                        nearest-xi selection) (default: None)
  --surface-window SURFACE_WINDOW_LABEL
                        exact windows-table label for the surface (default:
                        None)
  --solvent-window SOLVENT_WINDOW_LABEL
                        exact windows-table label for the solvent (default:
                        None)
  --pmf-x-sign {auto,as-is,negate}
  --plot-points PLOT_POINTS
                        maximum saved points per full or block curve (default:
                        2500)
  --plots, --no-plots
  --plot-full-series    also draw the long full-series curve; block-only plots
                        are default (default: False)
  --plot-window-labels  show umbrella labels in figure titles; xi-only titles
                        are default (default: False)
  --plot-formats png,pdf,svg
  --pull-column PULL_COLUMN
  --series-format {gromacs,general,charmm,namd}
  --coordinate-scale-to-nm COORDINATE_SCALE_TO_NM
  --series-time-origin-ps SERIES_TIME_ORIGIN_PS
  --sample-dt-fs SAMPLE_DT_FS
  --dt-relative-tolerance DT_RELATIVE_TOLERANCE
  --allow-skipped-lines
  --max-coordinate-jump-nm MAX_COORDINATE_JUMP_NM
  --disable-jump-check
  --stationarity-segments STATIONARITY_SEGMENTS
  --stationarity-threshold-sigma STATIONARITY_THRESHOLD_SIGMA
  --tail-threshold TAIL_THRESHOLD
  --diffusion-mode {corrected,python-legacy,cpp-legacy}
  --block-boundaries {auto,half-open,inclusive-legacy}
  --correlation-method {fft,direct}
  --backend {auto,cpu,gpu}
  --allow-cpu-fallback
  --gpu-device GPU_DEVICE
  --fft-workers N|auto
  --fft-chunk-samples FFT_CHUNK_SAMPLES
  --memory-limit-mib MEMORY_LIMIT_MIB
  --direct-max-operations DIRECT_MAX_OPERATIONS
  --log-file LOG_FILE   default: <out>_acf_diagnostics.log (default: None)
  --log-level {DEBUG,INFO,WARNING,ERROR}
  --overwrite
  -v, --verbose
  --version             show program's version number and exit
```

| Option | Type or action | Parser default | Accepted choices |
|---|---|---|---|
| `--windows` | text | `required` |  |
| `-o, --out` | text | `required` |  |
| `--pmf` | text | `None` |  |
| `--path-root` | text | `None` |  |
| `-b, --begin` | float | `None` |  |
| `-e, --end` | float | `None` |  |
| `--nblocks` | int | `4` |  |
| `--full-max-lag-ps` | float | `5000.0` |  |
| `--block-max-lag-ps` | float | `2000.0` |  |
| `--pacf-cutoff` | float | `0.01` |  |
| `--core-xi` | float | `0.0` |  |
| `--surface-xi` | float | `None` |  |
| `--solvent-xi` | float | `5.0` |  |
| `--core-window` | text | `None` |  |
| `--surface-window` | text | `None` |  |
| `--solvent-window` | text | `None` |  |
| `--pmf-x-sign` | text | `auto` | auto, as-is, negate |
| `--plot-points` | int | `2500` |  |
| `--plots, --no-plots` | flag | `True` |  |
| `--plot-full-series` | flag | `False` |  |
| `--plot-window-labels` | flag | `False` |  |
| `--plot-formats` | _plot_formats | `('png', 'pdf')` |  |
| `--pull-column` | int | `2` |  |
| `--series-format` | text | `gromacs` | gromacs, general, charmm, namd |
| `--coordinate-scale-to-nm` | float | `None` |  |
| `--series-time-origin-ps` | float | `0.0` |  |
| `--sample-dt-fs` | float | `None` |  |
| `--dt-relative-tolerance` | float | `1e-06` |  |
| `--allow-skipped-lines` | flag | `False` |  |
| `--max-coordinate-jump-nm` | float | `0.5` |  |
| `--disable-jump-check` | flag | `False` |  |
| `--stationarity-segments` | int | `10` |  |
| `--stationarity-threshold-sigma` | float | `1.0` |  |
| `--tail-threshold` | float | `0.02` |  |
| `--diffusion-mode` | text | `corrected` | corrected, python-legacy, cpp-legacy |
| `--block-boundaries` | text | `half-open` | auto, half-open, inclusive-legacy |
| `--correlation-method` | text | `fft` | fft, direct |
| `--backend` | text | `auto` | auto, cpu, gpu |
| `--allow-cpu-fallback` | flag | `False` |  |
| `--gpu-device` | int | `0` |  |
| `--fft-workers` | _workers | `1` |  |
| `--fft-chunk-samples` | int | `None` |  |
| `--memory-limit-mib` | int | `2048` |  |
| `--direct-max-operations` | int | `50000000` |  |
| `--log-file` | text | `None` |  |
| `--log-level` | text | `INFO` | DEBUG, INFO, WARNING, ERROR |
| `--overwrite` | flag | `False` |  |
| `-v, --verbose` | flag | `False` |  |
| `--version` | flag | `==SUPPRESS==` |  |

## list-analyses

```text
usage: pemia list-analyses [-h]

options:
  -h, --help  show this help message and exit
```

| Option | Type or action | Parser default | Accepted choices |
|---|---|---|---|

