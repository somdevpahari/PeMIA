# From coordinates to observables

The [equation map](equation_sources.tsv) connects the main article definition and SI equations S1–S26 with the implementation. The numbers refer to the submission draft and the [supporting bibliography](references.md). Named functions below refer to the original production trees. Numerical choices such as cutoffs, species selections, angle bounds and which windows enter a comparison are study decisions. A paper cited for a general method does not validate those choices for this panel.

## Reaction coordinate and WHAM

For each frame, `engine._frame_context` unwraps the bonded peptide and computes

$$
\xi(t)=z_{\rm COM,peptide}(t)-z_{\rm COM,membrane}(t).
$$

Masses come from the topology. The raw signed separation is checked against half the box height minus a safety margin. Local displacements use periodic minimum images. Structural quantities use positive z for the initial upper side. The native pull axis here is negative z. The archive's direct subtraction of the two means has a sign mismatch for these runs. Check their sum when comparing their magnitudes in these opposite conventions.

The upstream harmonic restraint has energy $u_j(\xi)=k(\xi-\xi_j)^2/2$. The initial frame fixed the center in the study. The nominal targets label the windows. A reconstructed unbiased density gives $W(\xi)=-k_BT\ln p(\xi)+C$ per molecule, or $-RT\ln p(\xi)+C$ per mole. The reported inward rise is $W_{\rm peak}-W_{\min}$ on the study grid. The study's bootstrap resamples complete histograms within one preparation. When estimating this rise, take both extrema from the same bootstrap profile. See [Torrie and Valleau](https://doi.org/10.1016/0021-9991(77)90121-8), [Kumar et al.](https://doi.org/10.1002/jcc.540130812), [Hub et al.](https://doi.org/10.1021/ct100494z) and [GROMACS WHAM](https://manual.gromacs.org/2023.5/onlinehelp/gmx-wham.html). PeMIA consumes the external profiles where needed.

## Window estimates

For a scalar $x$ with $B$ valid block means $b_j$, the usual reported block standard error is

$$
\mathrm{SEM}=\sqrt{\frac{\sum_{j=1}^B(b_j-\bar b)^2}{B(B-1)}}.
$$

`statistics.py` partitions the trajectory into contiguous blocks, retaining the remainder. The finite-frame mean can differ slightly from the unweighted average of unequal block means. Ratios use their specific valid-block policies. Missing or undefined values must remain distinguishable from a measured zero. Block summaries diagnose variability over the recorded interval. See [Grossfield et al.](https://doi.org/10.33011/livecoms.1.1.5067) and [Flyvbjerg and Petersen](https://doi.org/10.1063/1.457480) for sampling context. The four-block protocol is a study choice.

## Hydration and membrane geometry

`plugins/desolvation.py` counts each water oxygen only once if it falls within 0.50 nm of any peptide heavy atom. The fixed-core count uses a cylinder of radius 1.5 nm centered laterally on the peptide with a 1.0 nm vertical half-width around the membrane center. The adaptive definition uses projected distances to peptide heavy atoms. In bins of thickness $\Delta z$, the cylindrical number density is $\langle N(z)\rangle/(\pi r^2\Delta z)$. The local profile uses the number of frames with a valid local midplane.

For the local phosphorus planes with vertical means $z_+$ and $z_-$ relative to the membrane center, the midpoint is $(z_++z_-)/2$ and thickness is $z_+-z_-$. The [separate relaxation analysis](../standalone/a1_membrane_relaxation_rev2.py) fixes leaflet identities at its first analyzed frame and compares local and far regions in each frame. It diagnoses drift and temporal change. Inspect the warnings before interpreting local remodeling as equilibrated. This is separate from the framewise local split in `geometry.local_midplane`.

## Hydrogen bonds, contact geometry and backbone

- `selections.py` identifies donor pairs from topology bonds. The combined production selection includes peptide polar hydrogens with $q_H\geq0.30e$ when charges are available. `hydrogen_bonds.py` counts donor–hydrogen–acceptor triplets using donor–acceptor distances up to 0.35 nm and angles at least 150°. The shared water calculation counts donation in either direction. Phosphate and carbonyl families can be subsets of the lipid family. Adding those columns to the lipid total would double count contacts.
- `plugins/coordination.py` tests ARG NE, NH1, NH2 and LYS NZ against phosphate-associated oxygens at 0.35 nm. A bidentate ARG state requires at least two different nitrogens and two different oxygens belonging to the same phosphorus. LYS has mono and none states. Check the sum of state fractions for each residue.
- `plugins/conformation.py` uses the signed torsions of the whole peptide. For the seven internal residues, the measured fraction is $f_{\alpha}(t)=\frac17\sum_{i=2}^8 I_i(t)$, with $I_i=1$ when $-160^\circ\le\phi_i\le-20^\circ$ and $-120^\circ\le\psi_i\le50^\circ$. The mean fraction becomes a percentage after multiplication by 100. This broad dihedral basin is distinct from [DSSP](https://doi.org/10.1002/bip.360221211).

The analysis relies on [MDAnalysis](https://doi.org/10.1002/jcc.21787) for selections, distances, angles, topology and trajectory access. The above observables and thresholds are implemented locally.

## Lipid composition and ions

`plugins/demixing.py` selects one marker per lipid, using O3 for CHL1 and phosphate markers for other species. With $x_{s,R}(t)=N_{s,R}(t)/\sum_a N_{a,R}(t)$, enrichment is $\langle x_{s,\mathrm{near}}\rangle/\langle x_{s,\mathrm{far}}\rangle$. This is a ratio of averages. Here near means $r\le1.5$ nm and far means $r>3.0$ nm. The proximal subset uses the sign of the marker's instantaneous displacement.

`plugins/ions.py` restricts ions to $|z-z_{\rm membrane}|\le2.5$ nm and measures projected number densities $N_{\rm near}/(\pi r_{\rm near}^2)$ and $N_{\rm far}/(L_xL_y-\pi r_{\rm far}^2)$ in each frame. Inspect absolute densities alongside their ratio. This observable measures membrane-slab recruitment. It cannot establish the number of ions released from the peptide.

## Electrostatic profiles

The production environment excludes the peptide and removes selected counterions. `plugins/electrostatics.py` divides the binned charge by each frame's area and bin width. `electrostatics.poisson_potential` performs discrete cumulative integration twice. In SI units the planar relation is $d^2\psi/dz^2=-\rho/\epsilon_0$. The code converts charge in $e$ and distance in nm and subtracts the outer-grid potential mean for $|z|>9.5$ nm. The 200 bins cover −10 to +10 nm. The unsymmetrized profile is used here.

The atom-resolved descriptor is $\langle\sum_i q_i\psi(z_i)\rangle$ and the point approximation is $\langle Q\psi(\xi)\rangle$. The reference convention matters for a charged peptide. These descriptors depend on the environmental selection and reference and do not constitute a PMF decomposition. See [Lin and Gorfe](https://doi.org/10.1063/5.0018303) for the planar potential framework. Check the archived auto-selected central label before pairing an error estimate with the nominal core.

## Diffusion and transport diagnostics

For centered positions $x_i$ the finite-lag covariance is $C_j=\sum_{i=0}^{N-j-1}x_i x_{i+j}/(N-j)$. The PACF estimator is

$$
D_{\rm PACF}=\frac{C_0^2}{\int_0^{t_c}C(t)\,dt}.
$$

The production code integrates with trapezoids. Version 1.1.0 checks strict less-than at an interval's left endpoint. Versions 1.3.3 and 1.4.0 include the first sampled point at or below the threshold. Consult `timeseries/integration.py` for the zero-cutoff behavior. Conversion from Å²/fs to cm²/s multiplies by 0.1. See [Hummer](https://doi.org/10.1088/1367-2630/7/1/034) and [Gaalswyk et al.](https://doi.org/10.1021/acs.jctc.6b00747).

For the alternative estimator, `timeseries/correlation.py` takes a centered finite difference and removes its residual mean. Write $a=\langle x^2\rangle$, $b=\langle v^2\rangle$ and $L(s)=\Delta t\sum_j e^{-sj\Delta t}C_v(j)$. The expression coded in `timeseries/fitting.py` is

$$
D(s)=\frac{-L(s)ab}{L(s)(sa+b/s)-ab}.
$$

The workflow fits an intercept as $s$ approaches zero. Inspect bracketing failures and the number of valid blocks. The finite sums and fit rules implement the generalized Langevin approach [discussed here](https://doi.org/10.1021/acs.jctc.6b00747).

The optional inhomogeneous solubility–diffusion framework uses $P^{-1}=\int \exp[(W(z)-W_{\rm bulk})/(RT)]/D(z)\,dz$ with consistent molar energy units. A factor of two for a mirrored half path assumes symmetry. See [Marrink and Berendsen](https://doi.org/10.1021/j100066a040) and [Mazzanti and Ha-Duong](https://doi.org/10.3390/ijms24055021). Because diffusion estimates disagree, the A1 study prioritizes the thermodynamic comparisons. A few example frames cannot reproduce the 40 ns quantities above.
