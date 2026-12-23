# Recorded production commands

Historical invocations extracted from all 15 metadata files. Replace the interpreter with your active Python. Run only from a **new** working directory containing the appropriate lists and path mappings. These original output names may already exist on your cluster. The GPU IDs are historical and must match your allocation. Do not run these for clustering.

## ltx315_pope_popg  ·  1.1.0

```bash
python -m a1_analysis run -l trajectory_windows_ltx-315_pope_popg.txt --pullx-list pullx_windows.txt -o a1_ltx-315_pope_popg --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 0 --workers 4 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## bip8_gram_n  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx-r2r6-bip8_gram_n.txt --pullx-list pullx-files.dat -o a1_ltx-r2r6-bip8_gram_n --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 1 --workers 1 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## bip8_gram_p  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx-r2r6-bip8_gram_p.txt --pullx-list pullx-files.dat -o a1_ltx-r2r6-bip8_gram_p --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 0 --workers 4 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## bip8_pope_popg  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx-r2r6-bip8_pope_popg.txt --pullx-list pullx-files.dat -o a1_ltx-r2r6-bip8_pope_popg --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 0 --workers 4 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## r2r6_gram_n  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx-r2r6_gram_n.txt --pullx-list pullx-files.dat -o a1_ltx-r2r6_gram_n --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 1 --workers 1 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## r2r6_gram_p  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx-r2r6_gram_p.txt --pullx-list pullx-files.dat -o a1_ltx-r2r6_gram_p --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 0 --workers 4 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## r2r6_pope_popg  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx-r2r6_pope_popg.txt --pullx-list pullx-files.dat -o a1_ltx-r2r6_pope_popg --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 0 --workers 4 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## ltx315_gram_n  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx_gram_n.txt --pullx-list pullx-files.dat -o a1_ltx_gram_n --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 0 --workers 4 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## ltx315_gram_p  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx_gram_p.txt --pullx-list pullx-files.dat -o a1_ltx_gram_p --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 0 --workers 4 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## ltx315_popc_chol  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx_popc_chol.txt --pullx-list pullx-files.dat -o a1_ltx_popc_chol --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 2 --workers 2 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## ltx315_popc  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx_popc.txt --pullx-list pullx-files.dat -o a1_ltx_popc --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 1 --workers 1 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## bip8_popc_chol  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx_r2r6_bip8_popc_chol.txt --pullx-list pullx-files.dat -o a1_ltx_r2r6_bip8_popc_chol --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 3 --workers 2 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## bip8_popc  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx_r2r6_bip8_popc.txt --pullx-list pullx-files.dat -o a1_ltx_r2r6_bip8_popc --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 2 --workers 2 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## r2r6_popc_chol  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx_r2r6_popc_chol.txt --pullx-list pullx-files.dat -o a1_ltx_r2r6_popc_chol --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 3 --workers 2 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```

## r2r6_popc  ·  1.3.3

```bash
python -m a1_analysis run -l trajectory_windows_ltx_r2r6_popc.txt --pullx-list pullx-files.dat -o a1_ltx_r2r6_popc --peptide 'resname LYS ARG TRP DIPH BIF' --analyses everything -b 0 -e 40 --nblocks 4 --sample-dt-fs 2 --min-valid-blocks 3 --max-lag-ps 2000 --pacf-cutoff 0.01 --backend gpu --gpu-device 1 --workers 1 --fft-workers 1 --memory-limit-mib 2048 --keep-going -v
```
