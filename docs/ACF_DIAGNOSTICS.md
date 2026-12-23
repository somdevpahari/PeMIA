# Representative autocorrelation diagnostics

`pemia acf-diagnostics` recomputes compact, publication-oriented position-ACF
diagnostics for three umbrella windows: membrane core, interfacial surface, and
bulk solvent. It reads only those three pull-coordinate files. A previous run
does not need to have used `--save-correlation-curves`.

The command produces a combined six-panel figure, one two-panel figure for each
region, a plot-data table, a numeric summary, a readable report, strict JSON
provenance, and a persistent log. By default each figure shows:

- normalized restrained-coordinate PACF, `Cz(t)/Cz(0)`;
- every non-overlapping block out to the configured block lag;
- a distinct color and physical time range for each block;
- the PACF cutoff, a marker at each first crossing, and a faint dotted
  post-cutoff ACF segment that is explicitly excluded from the integral;
- each cumulative/running PACF diffusion trace only through its selected
  cutoff, plus the block mean and SEM.

The longer full-series ACF is still calculated, exported, and checked for a
persistent tail or stationarity problem, but it is not drawn by default. Add
`--plot-full-series` when that QC curve is useful. Figure titles show only the
region and measured xi by default; `--plot-window-labels` restores exact
umbrella labels for debugging.

The core and surface ACF panels retain the complete configured block-lag range.
The solvent ACF is cropped to its cutoff-focused running-D range in both the
combined overview and the individual solvent figure. The limit is the larger
of 5% of the configured block lag or 108% of the latest solvent block cutoff,
capped at the configured lag. For the current LTX-315/POPE/POPG run this gives
0--0.10 ns and retains the latest 0.0733 ns cutoff with margin. The calculation
and exported curve still retain the full requested lag; only the axes are
cropped.

## Representative-window selection

The core and solvent targets default to measured xi values of 0 and 5 nm. If a
PMF is supplied, the surface target is its global minimum after the PMF-to-PeMIA
coordinate sign has been resolved. Without a PMF, the surface fallback is 2 nm.
The nearest three *distinct* PeMIA windows are chosen jointly and recorded in all
machine-readable outputs. Override a target with `--core-xi`, `--surface-xi`,
or `--solvent-xi` when the physical interface in a system is elsewhere. Pin an
exact table label with `--core-window`, `--surface-window`, or
`--solvent-window`; pinned labels are reserved before the remaining distinct
representatives are assigned.

Relative pullx paths in `_windows.tsv` are searched relative to the current
directory and the table directory. Use `--path-root /simulation/system` when
the table was copied away from the simulation tree.

For LTX-315/POPE/POPG, `w000` is a guard window and must not be used as the
core representative. Pass `--core-window w001`; the plot will show only the
measured xi, while the exact `w001` label remains in the TSV/JSON provenance.
The PMF sign is still resolved as `xi_measured = -xi_PMF`, and the surface and
solvent representatives are selected from their measured coordinates. The
[historical selection audit](https://github.com/somdevpahari/PeMIA/blob/study-reproducibility-v1/validation/acf_ltx315_representative_selection.json) is in the study snapshot.

## Recommended LTX-315 / POPE / POPG command

For the existing 0--40 ns selection, use a 5 ns full-series diagnostic and the
same four independent 10 ns blocks used for the estimate:

```bash
pemia acf-diagnostics \
  --windows pemia_ltx-315_pope_popg_windows.tsv \
  --pmf profile_cumulative_40_ltx_pope_popg.xvg \
  --path-root /path/to/ltx-315_pope_popg \
  -o acf_ltx-315_pope_popg \
  -b 0 -e 40 \
  --nblocks 4 \
  --core-window w001 \
  --full-max-lag-ps 5000 \
  --block-max-lag-ps 2000 \
  --pacf-cutoff 0.01 \
  --backend gpu --gpu-device 0 \
  --fft-workers 1 --memory-limit-mib 2048 \
  --plot-points 2500 --plot-formats png,pdf \
  -v
```

Omit `--path-root` when running from the simulation root. On a CPU node replace
the backend line with, for example, `--backend cpu --fft-workers 4`. The 5 ns
full-series calculation remains a numeric QC check; the default figures stop
at the 2 ns block lag. The three representatives are intentionally processed
sequentially, which prevents several large FFTs from competing for one GPU or
multiplying peak memory.

For a complete absolute-time 100--150 ns extension, use:

```bash
pemia acf-diagnostics ... \
  -b 100 -e 150 --nblocks 5 \
  --full-max-lag-ps 5000 --block-max-lag-ps 2000
```

That gives five non-overlapping 10 ns uncertainty blocks. A 5 ns full-series
calculation is 10% of the 50 ns selection, while the displayed 2 ns block
curves are 20% of each 10 ns block.

## Exact first-crossing integration

For a positive cutoff such as 0.01, integration ends at the first sampled lag
where `Cz(t)/Cz(0) <= 0.01`. The trapezoid ending at that sample is included;
every later sample is excluded even if the ACF rebounds above 0.01. The cutoff
sample is always retained in the exported decimated curve. If the ACF never
reaches the cutoff, integration necessarily continues to the configured lag
cap and `cutoff_reached=false` is written; that cap-based value is a
non-converged diagnostic, not an accepted cutoff estimate.

## Why overlapping 0--5, 1--6, 2--7 ns windows are not uncertainty blocks

Successive 5 ns windows shifted by 1 ns share 80% of their samples. Their ACFs
may be useful as a rolling stationarity visualization, but they are strongly
correlated pseudo-replicates. Treating them as independent blocks would inflate
the apparent sample count and usually make the SEM too small.

Use two separate scales instead:

1. non-overlapping blocks for block agreement and uncertainty;
2. one longer ACF from the full selected series for the tail and plateau check.

As a practical starting rule, keep the full diagnostic lag at roughly 10--15%
of the selected duration and the block lag at no more than about 20% of the
shortest block. A 3--5 ns ACF from each 10 ns block uses 30--50% of that block
and has very few independent long-lag pairs. If the block ACF still has not
decayed by 2 ns, increasing the lag cap is not the primary fix: use a longer
trajectory or longer non-overlapping blocks and report that the original block
was too short.

## Reading the figures

A defensible block result has all of the following:

- the normalized ACF decays toward zero before the lag cap;
- the far tail fluctuates around zero without a persistent positive offset;
- the running diffusion curve approaches its marked cutoff endpoint smoothly;
- non-overlapping block traces tell the same qualitative story;
- the core, surface, and solvent differences are physically plausible and are
  not driven by one anomalous block.

A negative ACF lobe is not automatically an error; restrained coordinates can
oscillate. A large nonzero tail, failure to reach the cutoff, lack of a running-D
plateau, or markedly different blocks is evidence that the estimate is
lag-sensitive or nonstationary. These conditions are logged and written to the
summary rather than silently corrected.

For an SI figure, retain the combined overview or the three individual PNG/PDF
figures. The figure-facing identity is region plus measured xi; umbrella labels
remain available in `_acf_curves.tsv`, `_acf_summary.tsv`, and metadata for
reproducibility. The right panel reports the block mean and SEM rather than a
potentially non-converged full-series value.

## Outputs

| Suffix | Contents |
|---|---|
| `_acf_regions.png/.pdf` | Combined core/surface/solvent overview |
| `_acf_core.*`, `_acf_surface.*`, `_acf_solvent.*` | Individual SI-ready figures |
| `_acf_curves.tsv` | Decimated full and block curves underlying every plot |
| `_acf_summary.tsv` | Full/block cutoff, D, tail, time range, and QC values |
| `_acf_summary.txt` | Human-readable selection, method, block SEM, and warnings |
| `_acf_metadata.json` | Exact command, config, inputs, selected windows, provenance |
| `_acf_diagnostics.log` | Phase progress, elapsed time, ETA, rate, and warnings |

The exported curves are decimated only to keep the files and figures compact;
the ACF, integration, first-cutoff selection, tail test, and diffusion
calculation are performed at the full sampled resolution. The cutoff index is
always kept in the exported curve.
