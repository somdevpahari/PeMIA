# Scientific contracts

The [method guide](methods.md) and [equation map](equation_sources.tsv) distinguish published methods from study choices and implementation conventions.

These rules are inherited from the validated rev2/rev6 audits and must not be
changed as an incidental refactor.

## Coordinate and geometry

The authoritative analysis coordinate is

$$
\xi_{\mathrm{measured}} = z(\mathrm{COM}_{\mathrm{peptide}})
 - z(\mathrm{COM}_{\mathrm{membrane}}).
$$

It is positive toward bulk. A PMF stored with the pulling-direction convention
is imported using `xi_measured = -xi_PMF`. The raw separation is guarded before
minimum imaging, and component-wise geometry requires an orthorhombic box.

Peptide-centered x/y displacements use the minimum-image convention, so
lateral translation across a periodic face must not change near/far, cylinder,
or adaptive-region membership. Every active circular radius must satisfy, on
every analyzed frame,

$$
r < \frac{\min(L_x,L_y)}{2}.
$$

This strict limit is required for a non-self-overlapping periodic disk and its
`pi*r^2` area normalization. Invalid geometry is fatal; it must never be
converted into a small fallback area. The membrane must remain centered/whole
in z because measured xi is intentionally not minimum-imaged.

## Uncertainty

Frames are assigned to contiguous blocks before missing values are handled. A
remainder is retained. Ratios are re-formed inside each block so covariance is
preserved. Sparse derived ratios use a strict validity floor: the point estimate
can remain finite while the SEM is NaN when any requested block is undefined.

## Ion ratios

For paired per-frame numerator and denominator arrays,

$$
R=\frac{\langle n_{\mathrm{near}}\rangle}
        {\langle n_{\mathrm{far}}\rangle},
$$

not `mean(near/far)`. A zero far count in one frame is a measurement and is
retained. The current chloride observable is membrane-centered and slab-limited;
it is named interfacial chloride recruitment, not peptide counterion release.

## Lipid demixing

For species $s$,

$$
E_s=\frac{\langle x_{\mathrm{near},s}\rangle}
          {\langle x_{\mathrm{far},s}\rangle}.
$$

Average-before-division prevents selection bias for rare lipids. A zero species
count contributes zero; a zero total annulus count is a fatal undefined
composition. Lipids are counted once per residue, including cardiolipin.

## Hydrogen bonds

Both directions are counted: peptide donor/family acceptor and family
donor/peptide acceptor. Phosphate and carbonyl are overlapping subsets of the
full lipid family and must never be added to it. A crossover requires a resolved
sign change at both bracketing points; NaN SEM is not treated as zero.

## Electrostatics

`U_elec_1D = sum_i q_i psi_env(z_i)` is a mean-field coupling, not a reversible
work or PMF component. Raw and symmetrized potentials are both exported; raw is
the primary default. Counterion neutralization removes the peptide and its
nearest opposite ions as one neutral unit. `neutralize=none` is diagnostic only.

### Uniform background

For `--neutralize jellium`, the full window and each time block have their
own support. A bin belongs to that support if at least one environment atom
occupied it in any sampled frame of the interval. This includes occupied
bins whose net charge is zero.

Each frame contributes its charge histogram divided by its own lateral
area and the common bin width. PeMIA averages these densities over frames,
then subtracts the mean of the occupied bins from each occupied bin.
This uniform background makes the integral of the corrected profile zero
to floating-point precision. Framewise neutralization can give a different
profile when occupancy changes. Earlier versions used the ratio of mean
charge to mean area and shared the full occupancy mask with every block.

Window metadata records `diagnostics.jellium.convention` as
`mean_density_on_occupied_bins`. The `full` record and zero-based `blocks`
list report frame and occupied-bin counts, mean area in nm², and the
integrals `integrated_before_e` and `residual_e` in elementary charges.
Both integrals use the interval's mean area times bin width times the sum
of its density bins. When area varies, the first integral can differ from
`environment_charge_raw_mean_e`, the average of the atom-charge sums.
The full residual is also reported as `environment_charge_achieved_e`.

### Bulk uncertainty

The master table exports both the rev6-compatible within-window bulk SEM and a
heterogeneity-aware bulk SEM. Their names remain explicit; one must not silently
replace the other.

## Coupling efficiency

An efficiency ratio can be arithmetically defined while its `U_point`
denominator is statistically unresolved. The summary therefore exports the
valid block count and a one-SEM denominator-resolution flag.

## Dense-series diffusion

Pull-coordinate time and coordinate columns are distinct; a coordinate column
of 1 is invalid for GROMACS. Timestamp spacing is authoritative unless an
explicit timestep assertion agrees within tolerance. A discontinuity is never
silently unwrapped without box data.

Corrected uncertainty blocks are half-open and cover each sample once. PACF
and VACF are separate estimators with separate validity. Non-positive PACF
integrals, non-positive diffusion, missing D(s) roots, or non-finite fits remain
undefined rather than being coerced to zero or infinity. Tail warnings use
absolute correlation ratio, and every output names its mode and units.

Python/C++ compatibility modes are regression contracts, not recommended
defaults. See `DIFFUSION_ACF.md` for the full equations and intentional
differences.

## Representative ACF diagnostics

Core, surface, and solvent ACF figures use the same normalized position
autocorrelation and cutoff integration as the PACF estimator. For a positive
cutoff, the trapezoid ending at the first sampled value at or below the cutoff
is included and every later lag is excluded, including any rebound. Failure to
reach the cutoff is recorded and produces a lag-cap diagnostic rather than a
silently accepted crossing.

Default figures are block-focused and stop at the block lag. The full selected
series may use a longer lag for numeric tail and stationarity QC and can be
drawn explicitly with `--plot-full-series`; it is not an additional uncertainty
replicate. Umbrella labels stay in provenance but are omitted from figure
titles unless `--plot-window-labels` is requested.

Block overlays use contiguous non-overlapping blocks. Overlapping rolling
intervals share samples and therefore must not be treated as independent in a
SEM, confidence interval, bootstrap, or effective replicate count. They may be
used only as explicitly labeled stationarity diagnostics. Export decimation is
applied after full-resolution correlation, integration, cutoff, and tail
calculations, and it always retains the selected cutoff index.

## Resistance and permeability

The post-processor uses

$$
r(\xi)=\exp[W(\xi)/(RT)]/D(\xi),\quad
R=\int r(\xi)d\xi,\quad P=1/R.
$$

It converts nm to cm inside the integral and evaluates trapezoidal terms in log
space. PMF units, temperature, coordinate sign, additive reference, integration
coverage, interpolation, and half/full-path policy are recorded scientific
inputs. No diffusion endpoint is silently clamped and non-positive D is fatal.
An endpoint may be held constant only through the explicit `snap` or
`support-clamp` policy. The latter requires matching WHAM histogram support,
obeys a maximum extension, marks all affected profile rows, and reports a
first-two-core-window sensitivity range separately from statistical
uncertainty. A histogram validates positional sampling; it does not replace
the time correlations used to estimate D.

`symmetric-full` is an explicit symmetry assumption and doubles resistance;
`full` never doubles a profile that already spans a complete bilayer. Whole
WHAM bootstrap profiles and whole diffusion block profiles remain intact during
uncertainty propagation. Cartesian combinations do not increase the number of
independent time blocks and must not be described as independent replicates.
