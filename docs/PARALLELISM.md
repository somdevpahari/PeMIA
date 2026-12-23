# Parallelism, progress, and resume

## Parallel unit

Umbrella windows are independent and are the safest process-level unit. Each
worker opens a fresh topology/trajectory and performs one frame pass containing
all selected plugins. This avoids sharing non-pickleable readers and avoids
reading the same trajectory separately for desolvation and xi-resolved work.

Dense-series windows use the same process unit. Within a worker, SciPy FFT can
use `--fft-workers N`; avoid oversubscription by keeping approximately
`workers × fft-workers <= allocated CPU cores`.

The suite deliberately does not split one window among processes in version
1. Block estimates, local validity, accumulated grids, and dynamic selections
would require an additional ordered reduction layer. Window-level scaling is
already abundant for the 53–75 windows per PeMIA system.

## Choosing workers

Begin with 2–4 workers. Monitor:

- resident memory per worker;
- aggregate XTC read throughput;
- storage latency;
- frames/s in the persistent log.

Electrostatics streams charge density into one full-run sum and one sum per
statistical block, so its density storage is approximately
`(nblocks + 1) × n_z_bins × 8 bytes`, plus per-frame peptide-z and scalar plugin
arrays. `--workers auto` is a convenience, not a memory guarantee; topology,
coordinates, reader buffers, and other selections still exist per worker.

`--memory-limit-mib` is per dense-series worker. Corrected CPU mode switches to
an exact lag-limited chunked FFT when a full transform exceeds the limit.
Legacy modes refuse that change because a new summation order would defeat
numerical compatibility. GPU mode checks the configured limit and free device
memory. Multiple GPU workers contend for one device unless jobs/devices are
assigned deliberately.

If NumPy/BLAS is itself multithreaded, cap its threads when using several
window processes to avoid oversubscription, for example:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  pemia run @system.args --workers 4
```

## Progress

Workers send throttled phase counters. The parent reports frames/s for sparse
work and samples/s, blocks/s, or Laplace evaluations/s for dense phases, with
elapsed time and ETA. Before every queued window has started, total work is
estimated from discovered windows and marked with `~`. Normal log lines are
used in batch jobs; an interactive terminal receives one updating line. The
same periodic progress records are retained in the persistent log without
printing duplicate console lines.

## Checkpoints

A checkpoint is written atomically after a complete window. Its fingerprint
includes scientific configuration, resolved features, suite version, and the
package source-tree hash, but excludes worker count, output prefix, and logging.
Topology, trajectory, and pullx path, size, and mtime are also recorded.
`--resume` ignores any mismatch
rather than silently mixing results produced by different code or inputs.

Checkpoints are trusted local pickle files. Do not copy untrusted checkpoint
files into a run directory.
