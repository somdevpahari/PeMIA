# Dense-series PACF/VACF diffusion

[Hummer (2005)](https://doi.org/10.1088/1367-2630/7/1/034) and [Gaalswyk et al. (2016)](https://doi.org/10.1021/acs.jctc.6b00747) discuss the physical estimators. The discrete cutoff, fitting and block rules below describe the code.

## Scope

This stage estimates restrained one-dimensional diffusion from a dense pull
coordinate. It does not use MDAnalysis and it must not be fed the sparse XTC
sampling grid by accident. Results are estimator outputs with explicit
diagnostics, not a substitute for checking equilibrium, correlation decay,
window overlap, restraint conventions, or sensitivity to analysis choices.

Coordinates are read in nm and converted internally to Å to preserve the
historical formulas. Timestamps are ps; the estimator timestep is fs.

## Correlation construction

After subtracting the full selected-series mean, central velocity is

$$
v_i=\frac{x_{i+1}-x_{i-1}}{2\Delta t}.
$$

For a series of length $N$, every autocorrelation uses the historical
lag-unbiased normalization

$$
C(k)=\frac{1}{N-k}\sum_{i=0}^{N-k-1}y_i y_{i+k}.
$$

`--max-lag-ps 1000` with 2 fs samples requests 500,000 values, whose last lag
is 999.998 ps. Output curves label the lag in ps.

## Position-ACF estimator

For a positive cutoff in PeMIA 1.4.0, stop at the first
sampled lag k > 0 with C(k) <= cutoff * C(0). Include the trapezoid
ending at k. A cutoff of zero
integrates the entire supplied correlation. The last lag is
(n_corr - 1) * dt, because the sample count includes zero lag.
A tail warning tests the last supplied lag, even if integration stopped
earlier. Record the last included lag and cutoff status separately.

$$
I_x=\int C_x(t)\,dt,
\qquad
D_{\mathrm{PACF}}=0.1\frac{\operatorname{var}(x)^2}{I_x}.
$$

The factor 0.1 converts the historical Å²/fs result to cm²/s. The output also
multiplies cm²/s by $10^5$ to provide nm²/ns. A non-positive integral or
diffusion is invalid, not infinity. Every configured sensitivity cutoff is
re-evaluated and stored in metadata.

## VACF D(s) estimator

The discrete VACF Laplace transform is

$$
\widetilde C_v(s)=\Delta t\sum_i e^{-s i\Delta t}C_v(i).
$$

The historical denominator and frequency-dependent diffusion are

$$
g(s)=\widetilde C_v(s)
\left(s\sigma_x^2+\frac{\sigma_v^2}{s}\right)
-\sigma_x^2\sigma_v^2,
$$

$$
D(s)=-\frac{\widetilde C_v(s)\sigma_x^2\sigma_v^2}{g(s)}.
$$

The code brackets both singularities, moves inward with a capped loop, finds
the D(s) minimum, selects a positive-curvature terminal region, and extrapolates
linearly to $s=0$. Roots, fit range, slope, intercept, standard and legacy
R², curvature, evaluation count, and failure reason are retained. A failure to
bracket roots is a valid diagnostic outcome for a noisy block; it does not
fabricate an intercept.

## Formula modes

| Mode | Position alignment | D(s) range default | Blocks with `auto` | Fit behavior |
|---|---|---:|---|---|
| `corrected` | centered `x[1:-1]` | 10 fs⁻¹ | half-open | adjacent finite roots, fixed smoothing, active negative bound, contiguous curvature, standard R² |
| `python-legacy` | centered `x[1:-1]` | 10 fs⁻¹ | shared endpoints | NumPy power-of-two FFT and archived Python arithmetic/fit defects |
| `cpp-legacy` | centered `x[:-2]` | 1 fs⁻¹ | half-open | C++ alignment/range with compatibility fitting |

Compatibility is explicit. Corrected mode is the default. Legacy mode refuses
automatic chunking when memory is insufficient because changing summation
order would undermine its purpose.

## Blocks and uncertainty

Corrected blocks are contiguous, half-open, and cover every sample exactly
once. Python-legacy `auto` blocks share one endpoint, matching separate
inclusive 60–70, 70–80, 80–90, and 90–100 ns reads. Each block performs its
own correlations and fit. The primary value is the finite block mean; SEM is
the sample standard deviation of valid block estimates divided by the square
root of their count. `--min-valid-blocks` controls when SEM is released.

PACF and VACF status are independent. Partial output remains visible unless
`--require-all-estimators` is selected.

## Input contracts

GROMACS input is the production path:

- column 1 is timestamp and cannot be selected as the coordinate;
- timestep is inferred from timestamps and an override is an assertion;
- selected times must be finite, strictly increasing, and uniform;
- malformed rows fail in strict mode; non-strict skips are counted;
- time slicing is inclusive and performed before allocating unused prefixes;
- coordinate values must be finite and each jump must pass the configured gate.

`general`, `charmm`, and fixed-width `namd` formats are retained for migration.
Because they lack authoritative timestamps/units, they require both
`--sample-dt-fs` and `--coordinate-scale-to-nm`. Strict mode remains the
scientific default.

## PBC and NPAT/NPT data

The estimator sees a scalar, not atom positions or box vectors. It therefore
cannot safely minimum-image or unwrap an arbitrary jump. Use a GROMACS pull
coordinate configured for continuous COM/PBC handling, or preprocess with the
actual time-dependent box. The jump guard catches common image discontinuities.

NPAT does not change these formulas. It matters indirectly: equilibration,
barostat transients, and coordinate stationarity must be assessed. Segment mean
range in units of the coordinate standard deviation and segment variances are
exported. A warning is not an automatic correction.

## CPU, memory, and GPU policy

| Path | Intended use | Reproducibility/memory behavior |
|---|---|---|
| `fft`, CPU full | normal corrected work | SciPy fast length; `--fft-workers` threads |
| `fft`, CPU chunked | long series or tight memory | exact lag-limited pairs, bounded temporary storage |
| `fft`, legacy | archived reproduction | NumPy power-of-two order; fails if over budget |
| `direct` | small tests/reference | exact O(NL), guarded by operation limit |
| `fft`, GPU | large FFT on CUDA | explicit CuPy/device selection and free-memory check |

`auto` is CPU, not hardware roulette. GPU currently accelerates correlation;
D(s) scalar optimization remains CPU. CuPy is deliberately not pinned to a
CUDA major version by this package—install the wheel matching the workstation.
For multiple windows, choose process and FFT-thread counts together and treat
`--memory-limit-mib` as per worker.

## Recommended workflow

1. `pemia diffusion ... --dry-run -v` and verify column, time span, inferred dt,
   selected range, units, and sample count.
2. Run PACF alone first; inspect tail, cutoff endpoint, and cutoff sensitivity.
3. Run VACF; inspect valid block count, roots, range, standard R², and failures.
4. Increase maximum lag and vary block boundaries/range. A stable conclusion
   should not depend on one convenient cutoff.
5. Use `python-legacy` only for regression, and report the selected mode.

See the [archived NPAT regression](https://github.com/somdevpahari/PeMIA/blob/study-reproducibility-v1/docs/REAL_DATA_VALIDATION.md) and [exit status guide](FAILURE_POLICY.md).
