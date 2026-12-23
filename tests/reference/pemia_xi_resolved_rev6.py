#!/usr/bin/env python3
"""Reaction-coordinate-resolved electrostatics, hydrogen bonding, coordination,
counterion release, lipid demixing and backbone conformation for PeMIA umbrella
windows.

===============================================================================
1. WHAT THIS PROGRAM COMPUTES, AND WHAT IT DOES NOT
===============================================================================
For every umbrella window this program reports conditional averages at fixed
reaction coordinate xi.  Six independent families of observable are produced:

  (a) U_elec_1D   a mean-field one-dimensional electrostatic coupling energy
                  between the peptide's charge distribution and the planar
                  potential of its environment;
  (b) hydrogen bonds between the peptide and water / lipid / phosphate /
      carbonyl acceptors, counted in BOTH donation directions;
  (c) cationic side-chain coordination to lipid phosphate groups, resolved per
      residue and classified as bidentate or monodentate;
  (d) counterion surface densities near and far from the peptide, with the
      near/far ratio reported for BOTH ion species: sodium is the anionic
      membrane's counterion and its displacement is the classical
      polyelectrolyte release term, while chloride is the +6 peptide's own
      counterion and its release is the peptide-side half of the exchange;
  (e) lipid demixing as a local MOLE-FRACTION enrichment;
  (f) backbone alpha-basin occupancy from phi/psi.

WHY CONDITIONAL AVERAGES ARE LEGITIMATE ON BIASED TRAJECTORIES
    The umbrella restraint is a function of xi alone.  At fixed xi the Boltzmann
    weight factorizes and the ensemble in every other coordinate is unbiased, so
    <A>(xi) computed window by window requires no reweighting.  Anything that
    integrates ALONG xi -- a free energy, a population ratio between depths, a
    partition coefficient -- would require reweighting and is NOT produced here.

WHAT U_elec_1D IS NOT
    U_elec_1D = sum_i q_i psi_env(z_i) is an ENERGY evaluated in a mean field.
    It is not a reversible work, not a PMF component, and not comparable to a
    WHAM barrier.  Three approximations separate it from a free energy:
      1. psi_env is planar: it retains only the z dependence of the charge
         density, discarding all lateral structure.  The peptide is not a
         planar object.
      2. psi_env is a window average: the peptide is evaluated in a static
         field, so the environment's response to instantaneous peptide motion
         (electronic and orientational reorganization) is absent.
      3. No entropy, no cavity term, no dispersion, no reorganization free
         energy.
    Interpret it as a descriptor of how efficiently a spatially extended charge
    distribution couples to the membrane's planar field compared with a point
    charge at the same depth.  The previous version of this script called this
    quantity "work"; that name was wrong and has been removed everywhere.

===============================================================================
2. THE NEUTRAL-ENVIRONMENT PROBLEM
===============================================================================
psi_env is obtained by integrating Poisson's equation in one dimension:

    psi(z) = -(1/eps0) * INT_{-inf}^{z} dz'  INT_{-inf}^{z'} dz''  rho(z'')

Removing the peptide from the system leaves an environment carrying net charge
-q_peptide.  A net-charged slab has a potential that grows linearly with |z|
without bound, so psi_env would be meaningless.  Symmetrization does not fix
this (a V shape is symmetric) and bulk referencing does not fix it (the
divergence is z-dependent, not a constant).

Three neutralization schemes are provided through --neutralize:

  counterions  (DEFAULT)  Remove the peptide together with the n = |q_peptide|
                          counterions closest to any charged peptide atom, in
                          the minimum image.  Peptide + counterions is a neutral
                          unit, so the remaining environment is neutral.
                          CAVEAT: this deletes n discrete point charges at their
                          instantaneous positions, digging a small hole in
                          rho(z) preferentially near the peptide.  The effect is
                          bounded by comparing against the other two schemes.

  jellium                 Keep every non-peptide atom and add a uniform
                          compensating charge density over the occupied slab.
                          Removes the linear divergence but introduces a
                          parabolic term of its own, which no constant reference
                          can absorb.  Provided for sensitivity testing.

  none                    Leave the environment charged.  Physically invalid;
                          diagnostic only.  The reported potential will diverge.

TWO CHARGES ARE REPORTED, AND THEY ARE DIFFERENT QUANTITIES.

  env_net_charge_raw_e       the atomic sum over the environment selection,
                             measured EVERY FRAME and reported as a mean and a
                             maximum absolute value.  Under `counterions` it is
                             already zero; under `jellium` and `none` it is
                             about -q_peptide by construction.

  env_net_charge_achieved_e  the integral of the density that actually entered
                             Poisson's equation, computed from the WINDOW-
                             AVERAGED corrected density rather than per frame,
                             because the background is applied to that averaged
                             density.

The expectation depends on the scheme and the summary states which applies:
`counterions` and `jellium` must achieve approximately zero, and a value that is
not invalidates the electrostatics for that window; `none` is EXPECTED to retain
the full -q_peptide, and every electrostatic quantity from such a run is a
diagnostic that must not be tabulated.

SYMMETRIZATION IS NO LONGER APPLIED BY DEFAULT
    The previous version symmetrized psi_env as psi_sym(z) = [psi(z)+psi(-z)]/2
    and used the result as the only peptide-experienced potential.  That is
    wrong for this system.  A peptide bound to one leaflet perturbs the two
    interfaces differently: the proximal leaflet is thinned, dimpled and
    demixed, the distal one is not.  Symmetrization averages the potential the
    peptide actually crosses with the potential of an interface it never
    reaches, and the difference between them is exactly the observable of
    interest.  Both profiles are now exported; the RAW profile is used for
    U_elec_1D.  Use --use-symmetrized-psi to restore the old behaviour for
    comparison.

===============================================================================
3. UNCERTAINTY
===============================================================================
Scalar uncertainties are block standard errors over contiguous trajectory
blocks.  For the electrostatics this is not a variance over frames: rho, psi,
U_elec_1D and U_point are recomputed INDEPENDENTLY WITHIN EACH BLOCK, so the
reported error propagates uncertainty in the potential itself.  A frame-to-frame
standard deviation of U evaluated against a single fixed psi -- which is what
the previous version reported -- measures only how much the peptide moved and
systematically understates the true uncertainty.

Bulk-referenced quantities combine the window and bulk-set errors in quadrature,
which is valid because different windows are independent trajectories.

The two derived electrostatic numbers -- U_elec_1D - U_point and the coupling
efficiency -- go further: the bulk reference is RE-FORMED INSIDE EVERY BLOCK
rather than held fixed at its full-trajectory value.  Holding it fixed removes
the only variation the deepest window's blocks do not already share and drives
the reported error toward zero.  Pairing block b of one window with block b of
another is a resampling convention, not a claim of temporal correlation between
independent trajectories.

ION-DENSITY RATIOS ARE FORMED AS RATIOS OF MEANS.  The mean of per-frame ratios
is a different and biased estimator whenever the denominator fluctuates, and it
silently discards frames whose denominator is zero -- which selects the retained
subset by the value of the denominator itself.  A far-field annulus can easily
hold no chloride in a given frame, so both effects are live here.  See
ratio_of_means().

DEMIXING IS COMPUTED THE SAME WAY, and an earlier revision of this file argued
otherwise on a mistaken premise.  The per-frame MOLE FRACTIONS x_near and x_far
are indeed bounded in [0, 1] and have the total annulus lipid count as their
denominator, which is large and never zero.  But the reported quantity is not a
mole fraction: it is their RATIO x_near / x_far, which is unbounded above and is
undefined whenever the species is absent from the far annulus in that frame.
The relevant denominator is therefore x_far(species), not the total lipid count,
and for a minority lipid -- cardiolipin at 20 molecules in the Gram-positive
system -- a far-annulus count of zero is an ordinary occurrence rather than an
edge case.  Averaging the frames that happen to be defined would select them by
the value of the denominator, exactly the defect corrected for the ion ratios.

The enrichment is therefore formed as <x_near> / <x_far> with the same strict
block-validity guard, so a frame with no far-field cardiolipin contributes an
honest zero to the denominator average instead of disappearing.  The exact
production implementation lives in
``demixing_ratio_of_mean_mole_fractions()``.  Keeping that calculation in a
pure function is intentional: the estimator used for the table can be tested
directly without MDAnalysis or a trajectory fixture, rather than merely being
duplicated in the test suite.

WITHIN a window, quantities measured on the same frames are NOT independent and
are never combined that way.  The water-minus-phosphate difference that defines
the handoff crossover is blocked directly as a per-frame difference, because the
two series anticorrelate through the handoff and quadrature would understate the
error of their difference.  The coupling efficiency U_elec_1D / U_point is formed
inside each block for the same reason, with the opposite sign of correlation.

===============================================================================
4. THE BULK REFERENCE
===============================================================================
All bulk-referenced quantities use --bulk-min (default 4.7 nm), matching the PeMIA
PMF and hydration convention.  The previous version used xi > xi_max - 1.0 nm,
which for a 5.1 nm span placed the bulk cut at 4.1 nm.  That threshold was
abandoned in the PeMIA panel because the bulk scatter was 0.280 kcal/mol there
versus 0.035 kcal/mol at 4.7 nm.

===============================================================================
5. HYDROGEN BONDS: BOTH DIRECTIONS, AND WHAT THE SUBSETS CONTAIN
===============================================================================
A hydrogen bond is counted when the donor-acceptor distance is within
--da-cutoff and the D-H...A angle is at least --angle-cutoff.  Both directions
are evaluated for every acceptor family:

    <family>_pepdon    peptide donates to the family
    <family>_pepacc    the family donates to the peptide
    <family>_total     sum of the two

The previous version counted only the peptide-donates direction.  That is not
comparable to the bidirectional totals in pemia_desolvation.py, and the bias is
not uniform along xi: the peptide's acceptors are almost entirely backbone
carbonyls, and water donating to a backbone carbonyl is precisely the population
displaced at the interface.

SUBSET RELATIONSHIPS -- THESE SERIES ARE NOT DISJOINT
    lipid      every membrane oxygen  (name O*)
    phosphate  oxygens bonded to a phosphorus, a SUBSET of lipid
    carbonyl   ester carbonyl oxygens, a SUBSET of lipid
    lipid >= phosphate + carbonyl.  Do not add them.

Donors are assigned by connectivity: any N/O/S carrying a bonded hydrogen.
Peptide acceptors follow the "chemical" rule used throughout the PeMIA panel: O
and S always accept; N accepts only when it carries no bonded hydrogen.

THAT RULE IS APPLIED TO THE PEPTIDE ONLY, and deliberately so.  It would be
wrong for the membrane: choline nitrogen is a quaternary ammonium that carries
no hydrogen, so the rule would call it an acceptor, when in fact it has no lone
pair and cannot accept at all.  Membrane acceptors are therefore taken from
explicit oxygen selections (name O*, the phosphate oxygens, --carbonyl-o) and
never from polar_acceptors().  Membrane DONORS are safe to assign generically,
because a donor is defined by carrying a hydrogen: ethanolamine nitrogen has
three and is correctly a donor, choline nitrogen has none and is correctly not.

===============================================================================
6. COORDINATION: WHAT "BIDENTATE" MEANS HERE
===============================================================================
A side chain is bidentate to a phosphate group when TWO DISTINCT cationic
nitrogens contact TWO DISTINCT oxygens OF THE SAME PHOSPHORUS within
--salt-cutoff.  The previous version required only two distinct nitrogens on
the same phosphate group, which counts two nitrogens sharing a single oxygen as
chelation.  That is a fork, not a chelate.

Arginine offers NE, NH1 and NH2 and can chelate.  Lysine has a single NZ and
cannot, by construction, so LYS_bidentate is not reported.

Results are given BOTH as totals and as PER-RESIDUE occupancies.  All three
states are exported per residue -- ``_bidentate``, ``_mono`` and ``_none`` --
and for a given residue they sum to one, so the uncoordinated fraction is
available directly rather than by subtraction.
Totals alone are confounded by residue count: LTX-315 carries five lysines and
no arginine, the R2R6 variants carry three lysines and two arginines, so a
larger total reflects a larger number of residues as much as different
chemistry.  Per-residue occupancies at the matched substitution positions are
the comparable quantity.

===============================================================================
7. DEMIXING: MOLE FRACTION, NOT NUMBER DENSITY
===============================================================================
The previous version reported, per species, the ratio of near-field to
far-field NUMBER DENSITY.  That quantity is dominated by excluded volume: the
peptide displaces lipid of every species, so all species appear depleted near
it, and the ratio measures how much room the peptide occupies rather than
whether it selects a lipid.  The same artifact was found and corrected in the
B1 analysis, where cholesterol and POPC were both depleted near the peptide and
only their RATIO carried chemical information.

The correct observable is the local mole fraction relative to the far field:

    x_near(s) = n_near(s) / SUM_s' n_near(s')
    x_far(s)  = n_far(s)  / SUM_s' n_far(s')
    enrichment(s) = <x_near(s)> / <x_far(s)>

where the angle brackets are averages over frames taken BEFORE the division.
A uniform depletion of every species leaves every enrichment at exactly 1.0,
which is the desired behaviour and is enforced by a regression test.

The mole fractions are averaged first and divided second, never the reverse.
Dividing first gives an unbounded per-frame ratio that is undefined whenever the
species is missing from the far annulus, and averaging only the defined frames
biases the result for exactly the rare lipids the analysis exists to detect.

For uncertainty, the same calculation is repeated independently in each
contiguous block b,

    enrichment_b(s) = <x_near(s)>_b / <x_far(s)>_b,
    SEM(s) = SD_b[enrichment_b(s)] / sqrt(nblocks).

If a rare lipid is absent from the far annulus throughout one complete block,
that block ratio is undefined even though the full-trajectory ratio can remain
finite.  ``demixvalid_<tag>_<species>_blocks`` records how many block ratios
were defined; the SEM is NaN unless every block was valid.  A NaN here means
"insufficient block-resolved sampling", never zero uncertainty.  The point
estimate and the uncertainty diagnostic must therefore be read together.

Lipids are counted ONCE PER RESIDUE using a single reference atom per molecule
(phosphorus for phospholipids, --chol-ref for sterols).  Cardiolipin carries two
phosphorus atoms and would otherwise be counted twice relative to POPG.

Two variants are reported: over both leaflets, and restricted to the proximal
leaflet.  The peptide perturbs only the leaflet it approaches, so the both-
leaflet figure is diluted by roughly a factor of two; the proximal figure is the
more sensitive one.  The proximal side is identified by --proximal-sign, which
is validated against the measured outer-window xi values and cannot be silently
wrong.

===============================================================================
8. THE WATER-TO-PHOSPHATE CROSSOVER
===============================================================================
The crossover is the xi at which peptide-phosphate hydrogen bonds overtake
peptide-water hydrogen bonds.  The previous version took the LAST sign change in
(water - phosphate) anywhere along xi, which selects noise in the bulk region
whenever the two curves graze each other.  On LTX-315/POPE:POPG this reported
+0.681 nm while the curves visibly cross nearer 0.37 nm.

Crossings are now accepted only when:
  * they lie inside [--crossover-lo, --crossover-hi];
  * BOTH bracketing points are separated from zero by at least
    --crossover-nsigma times their own block SEM, so a crossing produced by
    noise in two statistically indistinguishable values is rejected.
Every accepted crossing is reported with a propagated uncertainty.  If more than
one survives, all are listed and the summary flags the ambiguity rather than
silently choosing.

===============================================================================
9. COORDINATE SAFETY
===============================================================================
The reaction coordinate is xi = z(COM_peptide) - z(COM_membrane).  The RAW
separation is checked against the half box BEFORE any minimum-image operation:
imaging first would map an out-of-range value into a plausible in-range one and
make the error undetectable.  The peptide is unwrapped by fragment every frame,
so the centre of mass, the per-atom z values entering U_elec_1D, and the
backbone dihedrals all use one consistent whole-molecule convention.

Preprocess every window identically, for example:

    gmx trjconv -s window.tpr -f window.xtc -o window_fix.xtc -pbc mol -center

Trajectories must use an orthorhombic box.

===============================================================================
10. OUTPUT FILES
===============================================================================
Written with the prefix given by --out:

    _uelec.xvg          U_elec_1D charge-weighted and point-charge, bulk
                        referenced, with block SEM
    _hbond.xvg          hydrogen bonds by acceptor family and direction
    _coordination.xvg   bidentate / monodentate totals and per-residue occupancy
    _ion_density.xvg    counterion surface densities near and far  [nm^-2]
    _ion_ratio.xvg      near/far density ratio per species  [dimensionless]
    _demix.xvg          mole-fraction enrichment <x_near>/<x_far>, both
                        leaflets and proximal only (enrichment curves only)
    _conformation.xvg   alpha-basin occupancy
    _rho_env.dat        rho_env(xi, z) grid  [e nm^-3]
    _psi_env_raw.dat    psi_env(xi, z) grid, unsymmetrized  [V]
    _psi_env_sym.dat    psi_env(xi, z) grid, symmetrized  [V]
    _windows.tsv        one numeric row per window, machine readable, including
                        ionvalid_* and demixvalid_* block-count diagnostics. U
                        is given under BOTH references with disclosing names:
                        *_zref_kcal (psi referenced to the outer grid only,
                        not comparable between systems) and *_bulkrel_kcal
                        (additionally referenced to xi >= --bulk-min, the
                        quantity plotted and quoted)
    _summary.dat        scalar summary with provenance notes and bulk/deepest
                        validity diagnostics
    _metadata.json      full provenance: command_argv and command_shell,
                        library versions, script sha256, every setting, and
                        both the raw and achieved environment charge

Every .xvg is a Grace-valid multi-set ``@TYPE xydy`` file: each series is its
own dataset of xi, mean and block SEM, separated by ``&``.  Valid-block counts
are deliberately NOT mixed into ``_demix.xvg`` or ``_ion_ratio.xvg``: a count
has a different meaning from an enrichment ratio and has no xydy error bar.
Read ``_windows.tsv`` or ``_summary.dat`` for those diagnostics.  The TSV is
also the table-compatible output: it opens directly in spreadsheet software
and can be imported into Microsoft Word as a tab-delimited table without
copying values by hand.

Units: xi and z in nm, psi in volts, U_elec_1D in kcal/mol, hydrogen bonds and
coordination as counts, ion densities in nm^-2, demixing dimensionless,
alpha-basin occupancy as a fraction.

===============================================================================
11. USAGE
===============================================================================
    python3 pemia_xi_resolved_rev6.py -l windows.txt -o xi_ltx315_popepopg \\
        --peptide "resname LYS ARG TRP DIPH BIF" -b 60 -e 100 \\
        --bulk-min 4.7 --proximal-sign 1

    python3 pemia_xi_resolved_rev6.py -l windows.txt -o test \\
        --peptide "resname LYS ARG TRP DIPH BIF" --dry-run

(--peptide is mandatory even for a dry run: the dry run exists to check that
very selection.)

Requires MDAnalysis >= 2.0 and NumPy for production analysis.  The numeric core
is importable and testable without MDAnalysis:

    python3 -m unittest -v test_pemia_xi_resolved_rev6.py
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shlex
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

try:
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import (calc_angles, capped_distance,
                                          distance_array)
except ImportError as exc:  # Allow dependency-light tests of the numeric core.
    mda = None
    calc_angles = None
    capped_distance = None
    distance_array = None
    _MDA_IMPORT_ERROR = exc
else:
    _MDA_IMPORT_ERROR = None


ANALYSIS_REVISION = "xi_rev6"

# psi [V] = POISSON_V * rho [e/nm^3] * dz^2 [nm^2]
#   e / eps0 * 1e9 = 1.602176634e-19 * 1e9 / 8.8541878128e-12
POISSON_V = 1.602176634e-19 * 1e9 / 8.8541878128e-12
# 1 volt per elementary charge = F/4184 kcal/mol = 23.0605 kcal/mol
KCAL_PER_VOLT_PER_CHARGE = 96485.332 / 4184.0


# ===========================================================================
# NUMERIC CORE -- no MDAnalysis, fully unit tested
# ===========================================================================

def symmetric_edges(zmax, requested_width):
    """Return ``(edges, actual_width)`` spanning exactly ``[-zmax, +zmax]``.

    ``np.arange`` accumulates floating point error and can emit one extra bin,
    producing a grid that is not symmetric about zero; :func:`symmetrize` then
    reverses a misaligned array and corrupts the potential silently.
    ``linspace`` with an exact bin count is correct for every input.  The actual
    width is returned because it, and not the requested width, must be used for
    the Poisson integration.
    """
    if not np.isfinite(zmax) or zmax <= 0:
        raise ValueError("zmax must be a finite positive number")
    if not np.isfinite(requested_width) or requested_width <= 0:
        raise ValueError("zbin must be a finite positive number")
    nbins = max(2, int(np.floor(2.0 * zmax / requested_width + 0.5)))
    if nbins % 2:
        nbins += 1  # keep an edge exactly at z = 0
    edges = np.linspace(-zmax, zmax, nbins + 1, dtype=float)
    return edges, float(edges[1] - edges[0])


def minimum_image(delta, length):
    """Wrap a displacement into the minimum image convention."""
    return delta - length * np.round(delta / length)


def poisson_potential(rho, dz):
    """Integrate Poisson's equation in one dimension.

    ``rho`` is a charge density in e nm^-3 on a uniform grid of spacing ``dz``
    nm.  The returned potential is in volts and is referenced to the first bin.
    The double cumulative sum is the discrete form of

        psi(z) = -(1/eps0) INT dz' INT dz'' rho(z'')

    so that d2(psi)/dz2 = -rho/eps0 up to the discretization error.
    """
    rho = np.asarray(rho, dtype=float).reshape(-1)
    if not np.isfinite(dz) or dz <= 0:
        raise ValueError("dz must be a finite positive number")
    if rho.size < 3:
        raise ValueError("rho must contain at least three bins")
    return -POISSON_V * np.cumsum(np.cumsum(rho) * dz) * dz


def symmetrize(psi):
    """Return the even part of ``psi`` on a grid symmetric about zero.

    Provided for export and for --use-symmetrized-psi.  It is NOT applied to the
    profile used for U_elec_1D: see section 2 of the module docstring.
    """
    psi = np.asarray(psi, dtype=float).reshape(-1)
    return 0.5 * (psi + psi[::-1])


def reference_to_bulk(psi, z_centres, zmax, margin=0.5):
    """Subtract the mean potential of the outermost ``margin`` nm of the grid.

    psi_env is defined only up to an additive constant.  Referencing to the
    charge-free outer region makes every window comparable and makes the
    bulk-referenced U values exactly offset free, because a constant c shifts
    both sum_i q_i psi and q_total psi by the same c q_total.
    """
    psi = np.asarray(psi, dtype=float).reshape(-1)
    z_centres = np.asarray(z_centres, dtype=float).reshape(-1)
    if psi.size != z_centres.size:
        raise ValueError("psi and z_centres must have identical lengths")
    if not np.isfinite(margin) or margin <= 0:
        raise ValueError("margin must be a finite positive number")
    mask = np.abs(z_centres) > (zmax - margin)
    if not np.any(mask):
        raise ValueError("bulk reference region contains no bins")
    return psi - float(np.nanmean(psi[mask]))


def charge_weighted_coupling(charges, z, psi_grid, z_grid):
    """Return sum_i q_i psi(z_i) with psi linearly interpolated onto each atom.

    Units follow the inputs: charges in e and psi in volts give a result in
    e*V, converted to kcal/mol by multiplying by KCAL_PER_VOLT_PER_CHARGE.
    Atoms outside the grid are clamped to the endpoint values by np.interp,
    which is correct here because the grid is required to span the whole box.
    """
    charges = np.asarray(charges, dtype=float).reshape(-1)
    z = np.asarray(z, dtype=float).reshape(-1)
    if charges.size != z.size:
        raise ValueError("charges and z must have identical lengths")
    return float(np.sum(charges * np.interp(z, z_grid, psi_grid)))


def guarded_reaction_coordinate(raw_delta_angstrom, lz_angstrom, margin_nm,
                                label):
    """Return the peptide-membrane z separation in nm, or raise.

    Minimum imaging first would map any out-of-range separation into
    ``[-Lz/2, Lz/2]`` and produce a plausible wrong number.  Because the
    documented preprocessing centres the membrane and keeps the peptide whole,
    the RAW separation must already lie inside the half box; ``margin_nm``
    reserves a safety zone before that mathematical boundary.

    This certifies coordinate identity only.  It is not an assessment of
    peptide-image interaction.
    """
    for value in (raw_delta_angstrom, lz_angstrom, margin_nm):
        if not np.isfinite(value):
            raise RuntimeError(f"[{label}] non-finite xi or box geometry")
    if lz_angstrom <= 0 or margin_nm < 0:
        raise RuntimeError(
            f"[{label}] Lz must be positive and the xi margin non-negative")
    available = 0.5 * lz_angstrom - 10.0 * margin_nm
    if available <= 0:
        raise RuntimeError(
            f"[{label}] --xi-box-margin {margin_nm:g} nm leaves no usable "
            f"half-box range for Lz = {lz_angstrom / 10.0:.4f} nm")
    if abs(raw_delta_angstrom) >= available:
        raise RuntimeError(
            f"[{label}] raw xi = {raw_delta_angstrom / 10.0:+.4f} nm is at or "
            f"beyond the guarded half-box limit {available / 10.0:.4f} nm "
            f"(Lz = {lz_angstrom / 10.0:.4f} nm); the coordinate may wrap or "
            "the trajectory may not be centred consistently")
    return float(raw_delta_angstrom / 10.0)


def contiguous_blocks(nframes, nblocks):
    """Return ``nblocks`` contiguous index arrays covering every frame.

    Contiguity preserves time ordering, which is what makes the block standard
    error an estimate of correlated-sample uncertainty rather than of
    frame-to-frame scatter.  Remainder frames are retained.
    """
    if nframes < 1:
        raise ValueError("nframes must be at least one")
    if nblocks < 2:
        raise ValueError("nblocks must be at least two")
    if nframes < nblocks:
        raise ValueError(f"cannot split {nframes} frames into {nblocks} blocks")
    return [np.asarray(b, dtype=int)
            for b in np.array_split(np.arange(nframes), nblocks)]


def block_sem(block_values, min_valid=None):
    """Standard error of a set of block means.

    Undefined blocks are dropped, which is correct for a series that is
    genuinely unmeasurable in some frames.  It is NOT correct for a derived
    ratio: two surviving blocks out of five give a standard error with one
    degree of freedom while the metadata still advertises four, and nothing in
    the output records the difference.

    Pass ``min_valid`` to require that many finite block means and return NaN
    otherwise.  Callers that form ratios pass the full block count, so a ratio
    error is either based on every block or is absent.
    """
    values = np.asarray(block_values, dtype=float).reshape(-1)
    n_total = values.size
    values = values[np.isfinite(values)]
    if min_valid is not None and values.size < min_valid:
        return float("nan")
    if values.size < 2:
        return float("nan")
    del n_total
    return float(values.std(ddof=1) / np.sqrt(values.size))


def count_valid_blocks(block_values):
    """Number of blocks with a finite mean; exported as a diagnostic."""
    values = np.asarray(block_values, dtype=float).reshape(-1)
    return int(np.count_nonzero(np.isfinite(values)))


def finite_mean(series):
    """Mean of the finite entries, or NaN, without an empty-slice warning."""
    values = np.asarray(series, dtype=float).reshape(-1)
    values = values[np.isfinite(values)]
    return float(values.mean()) if values.size else float("nan")


def summarize_series(series, nblocks):
    """Return ``(mean, block_sem)`` for a per-frame series."""
    values = np.asarray(series, dtype=float).reshape(-1)
    mean = finite_mean(values)
    if values.size < nblocks or nblocks < 2:
        return mean, float("nan")
    means = [finite_mean(values[b]) for b in contiguous_blocks(values.size,
                                                               nblocks)]
    return mean, block_sem(means)


def ratio_of_means(numerator, denominator, nblocks,
                   require_all=True):
    """Return a ratio of paired means and its block uncertainty.

    ``numerator`` and ``denominator`` are paired per-frame observables.  In this
    program they are either near/far ion surface densities or near/far lipid
    mole fractions.  The reported point estimate is

        R = mean(numerator) / mean(denominator),

    not ``mean(numerator / denominator)``.

    THE ESTIMATOR MATTERS.  Averaging per-frame ratios is not the same as the
    ratio of the averages, and for a sparse observable the difference is large
    and biased.  Two failure modes compound in the earlier per-frame version:

      * Jensen's inequality.  E[X/Y] != E[X]/E[Y] whenever Y fluctuates, and the
        per-frame mean is pulled upward by frames with a small denominator.
      * Silent frame loss.  Frames whose far-field count is zero produce an
        undefined ratio and were dropped, so the average was taken over a
        subset selected precisely by the value of the denominator.  Chloride at
        0.15 M in a far-field annulus is sparse enough for this to bite.

    Here every frame contributes to both means, a zero far-field count included,
    because a zero count is a measurement rather than a missing value.  Only
    non-finite entries are excluded.  The block SEM re-forms the ratio inside
    each block, so it inherits the numerator/denominator covariance.

    Returns ``(value, block_sem, n_valid_blocks)``.  With ``require_all`` (the
    default) the standard error is NaN unless every block yielded a defined
    ratio, so a reported error is never based on fewer degrees of freedom than
    the metadata claims.  ``n_valid_blocks`` is exported alongside the value.
    """
    num = np.asarray(numerator, dtype=float).reshape(-1)
    den = np.asarray(denominator, dtype=float).reshape(-1)
    if num.size != den.size:
        raise ValueError("numerator and denominator must have equal length")
    finite = np.isfinite(num) & np.isfinite(den)
    if not np.any(finite):
        return float("nan"), float("nan"), 0

    def _ratio(mask):
        if not np.any(mask):
            return float("nan")
        d = float(den[mask].mean())
        return float(num[mask].mean()) / d if d > 0 else float("nan")

    value = _ratio(finite)
    if num.size < nblocks or nblocks < 2:
        return value, float("nan"), 0
    block_values = []
    for block in contiguous_blocks(num.size, nblocks):
        sub = np.zeros(num.size, dtype=bool)
        sub[block] = True
        block_values.append(_ratio(sub & finite))
    n_valid = count_valid_blocks(block_values)
    # ALL blocks must be valid. A chloride far-field annulus can be empty for a
    # whole block, which makes that block's ratio undefined; silently averaging
    # the survivors would report a confident error bar computed from one or two
    # degrees of freedom. The count is returned so the caller can export it.
    sem = block_sem(block_values, min_valid=nblocks if require_all else 2)
    return value, sem, n_valid


def instantaneous_mole_fraction_enrichment(near_counts, far_counts):
    """Return the single-frame enrichment ``x_near(s) / x_far(s)``.

    ``near_counts`` and ``far_counts`` map a species label to a residue count.
    The function returns one instantaneous enrichment per species.  A species
    absent from the far field yields NaN rather than infinity.

    IMPORTANT: THIS IS A DIAGNOSTIC SINGLE-FRAME HELPER, NOT THE PRODUCTION
    ESTIMATOR.  Do not average its outputs over frames.  Such an average drops
    precisely the frames in which ``x_far(s) == 0`` and weights small non-zero
    denominators too strongly.  Production analysis calls
    :func:`demixing_ratio_of_mean_mole_fractions`, which averages ``x_near`` and
    ``x_far`` separately before division.  This helper is retained for
    one-frame chemistry checks and to regression-test the failure mode of the
    pre-rev5 estimator.

    The defining property, enforced by a regression test: multiplying every
    near-field count by a common factor -- which is exactly what excluded volume
    does -- leaves every enrichment at 1.0.  A number-density ratio does not
    have this property, which is why the previous implementation reported
    depletion for species that were not chemically disfavoured.
    """
    species = sorted(set(near_counts) | set(far_counts))
    near_total = float(sum(near_counts.get(s, 0.0) for s in species))
    far_total = float(sum(far_counts.get(s, 0.0) for s in species))
    out = {}
    for s in species:
        if near_total <= 0 or far_total <= 0:
            out[s] = float("nan")
            continue
        x_near = float(near_counts.get(s, 0.0)) / near_total
        x_far = float(far_counts.get(s, 0.0)) / far_total
        out[s] = x_near / x_far if x_far > 0 else float("nan")
    return out


def demixing_ratio_of_mean_mole_fractions(near_counts, far_counts, nblocks,
                                           require_all=True):
    """Return the production lipid-enrichment estimate for every species.

    Parameters
    ----------
    near_counts, far_counts : mapping[str, array-like]
        Per-frame lipid-residue counts in the near and far annuli.  Both maps
        must contain the same species, every series must have the same positive
        length, and counts must be finite and non-negative.
    nblocks : int
        Number of contiguous trajectory blocks used for the standard error.
    require_all : bool, optional
        Passed to :func:`ratio_of_means`.  Production uses the default ``True``
        so the SEM is withheld unless all blocks define the ratio.

    Returns
    -------
    dict[str, tuple[float, float, int]]
        ``species -> (enrichment, block_sem, n_valid_blocks)``.

    Definition
    ----------
    For frame ``t`` and species ``s``, first form compositions

        x_near,s(t) = n_near,s(t) / sum_j n_near,j(t)
        x_far,s(t)  = n_far,s(t)  / sum_j n_far,j(t).

    The full-trajectory enrichment and the corresponding block estimates are

        E_s   = mean_t[x_near,s(t)] / mean_t[x_far,s(t)]
        E_s,b = mean_{t in b}[x_near,s(t)] /
                mean_{t in b}[x_far,s(t)].

    The SEM is ``std(E_s,b, ddof=1) / sqrt(nblocks)``.  A frame in which species
    ``s`` is absent from the far annulus therefore contributes the measured
    value ``x_far,s(t) = 0``; it is not discarded.  If the species is absent for
    an entire block, that block's denominator is zero, its estimate is
    undefined, and the strict validity guard returns a NaN SEM while preserving
    the finite full-trajectory point estimate when one exists.

    A zero TOTAL lipid count has a different meaning: no composition can be
    defined for that annulus.  Rather than silently dropping such a frame and
    recreating selection bias, this function raises with an actionable message.
    With the PeMIA radii (near 1.5 nm, far > 3.0 nm), both totals should be positive
    in every frame; failure indicates a bad reference selection, unsuitable box
    geometry, or a radius that needs reconsideration.
    """
    near_species = set(near_counts)
    far_species = set(far_counts)
    if near_species != far_species:
        missing_near = sorted(far_species - near_species)
        missing_far = sorted(near_species - far_species)
        raise ValueError(
            "near_counts and far_counts must contain identical species "
            f"(missing near: {missing_near}; missing far: {missing_far})")
    if not near_species:
        raise ValueError("demixing requires at least one lipid species")

    species = sorted(near_species)
    near_arrays = [np.asarray(near_counts[s], dtype=float).reshape(-1)
                   for s in species]
    far_arrays = [np.asarray(far_counts[s], dtype=float).reshape(-1)
                  for s in species]
    lengths = {a.size for a in [*near_arrays, *far_arrays]}
    if len(lengths) != 1 or next(iter(lengths)) < 1:
        raise ValueError(
            "all near/far demixing count series must have one common positive "
            "length")

    near = np.vstack(near_arrays)
    far = np.vstack(far_arrays)
    if np.any(~np.isfinite(near)) or np.any(~np.isfinite(far)):
        raise ValueError("demixing counts must be finite in every frame")
    if np.any(near < 0) or np.any(far < 0):
        raise ValueError("demixing counts cannot be negative")

    near_total = near.sum(axis=0)
    far_total = far.sum(axis=0)
    if np.any(near_total <= 0) or np.any(far_total <= 0):
        bad_near = int(np.count_nonzero(near_total <= 0))
        bad_far = int(np.count_nonzero(far_total <= 0))
        raise ValueError(
            "lipid mole fractions are undefined because the total annulus "
            f"count is zero in {bad_near} near and {bad_far} far frame(s); "
            "check lipid reference selections and radial cutoffs")

    x_near = near / near_total
    x_far = far / far_total
    return {
        s: ratio_of_means(x_near[i], x_far[i], nblocks,
                          require_all=require_all)
        for i, s in enumerate(species)
    }


def classify_coordination(nitrogen_ids, oxygen_ids, oxygen_owner):
    """Classify one side chain's contacts with lipid phosphate groups.

    ``nitrogen_ids`` and ``oxygen_ids`` are paired arrays: contact k joins
    nitrogen ``nitrogen_ids[k]`` to oxygen ``oxygen_ids[k]``.  ``oxygen_owner``
    maps an oxygen id to the id of its phosphorus.

    Returns ``"bidentate"`` when some single phosphorus is contacted by at least
    two DISTINCT nitrogens through at least two DISTINCT oxygens, ``"mono"``
    when there is any contact but no such phosphorus, and ``"none"`` otherwise.

    Two nitrogens sharing one oxygen is a fork, not a chelate, and is classified
    monodentate.  The previous implementation counted it as bidentate.
    """
    nitrogen_ids = np.asarray(nitrogen_ids).reshape(-1)
    oxygen_ids = np.asarray(oxygen_ids).reshape(-1)
    if nitrogen_ids.size != oxygen_ids.size:
        raise ValueError("nitrogen_ids and oxygen_ids must be paired")
    if nitrogen_ids.size == 0:
        return "none"
    per_p_n = defaultdict(set)
    per_p_o = defaultdict(set)
    for n_id, o_id in zip(nitrogen_ids, oxygen_ids):
        o_id = int(o_id)
        if o_id not in oxygen_owner:
            continue
        p_id = oxygen_owner[o_id]
        per_p_n[p_id].add(int(n_id))
        per_p_o[p_id].add(o_id)
    if not per_p_n:
        return "none"
    for p_id, nset in per_p_n.items():
        if len(nset) >= 2 and len(per_p_o[p_id]) >= 2:
            return "bidentate"
    return "mono"


def crossover_points(xs, delta, delta_sem, lo, hi, nsigma=1.0):
    """Locate statistically resolved sign changes of ``delta`` within [lo, hi].

    A crossing between consecutive points is accepted only when both bracketing
    values are separated from zero by at least ``nsigma`` times their own
    standard error.  Two statistically indistinguishable values straddling zero
    do not constitute a crossing, and accepting one is how the previous
    implementation reported +0.681 nm for curves that cross near 0.37 nm.

    Returns a list of ``(x0, sigma_x0)`` with the uncertainty propagated from
    the two bracketing standard errors through the linear interpolation

        x0 = x_j + (x_{j+1} - x_j) * a / (a - b),   a = delta_j, b = delta_{j+1}
    """
    xs = np.asarray(xs, dtype=float).reshape(-1)
    delta = np.asarray(delta, dtype=float).reshape(-1)
    delta_sem = np.asarray(delta_sem, dtype=float).reshape(-1)
    if not (xs.size == delta.size == delta_sem.size):
        raise ValueError("xs, delta and delta_sem must have identical lengths")
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        raise ValueError("crossover window requires finite lo < hi")
    if nsigma < 0:
        raise ValueError("nsigma must be non-negative")

    found = []
    for j in range(xs.size - 1):
        a, b = delta[j], delta[j + 1]
        if not (np.isfinite(a) and np.isfinite(b)):
            continue
        if a == b or np.sign(a) == np.sign(b) or a == 0.0 or b == 0.0:
            continue
        sa, sb = delta_sem[j], delta_sem[j + 1]
        if nsigma > 0 and not (np.isfinite(sa) and np.isfinite(sb)):
            # An undefined error is not a small error. Treating NaN as zero
            # would accept the crossing with zero uncertainty, which is the
            # most confident possible statement about the least known point.
            continue
        sa = sa if np.isfinite(sa) else 0.0
        sb = sb if np.isfinite(sb) else 0.0
        if abs(a) < nsigma * sa or abs(b) < nsigma * sb:
            continue
        length = xs[j + 1] - xs[j]
        x0 = xs[j] + length * a / (a - b)
        if not (lo <= x0 <= hi):
            continue
        denom = (a - b) ** 2
        dx_da = length * (-b) / denom
        dx_db = length * a / denom
        sigma = float(np.sqrt((dx_da * sa) ** 2 + (dx_db * sb) ** 2))
        found.append((float(x0), sigma))
    return found


def bulk_mask(xis, bulk_min):
    """Boolean mask of windows treated as bulk, using an absolute threshold."""
    xis = np.asarray(xis, dtype=float).reshape(-1)
    if not np.isfinite(bulk_min) or bulk_min <= 0:
        raise ValueError("bulk_min must be a finite positive number")
    return xis >= bulk_min


def validate_proximal_sign(xis, labels, proximal_sign, check_min_xi):
    """Check the declared approach side against measured outer-window xi.

    Central windows are ignored because the side is ill conditioned near xi = 0.
    A wrong flag would silently swap the proximal and distal leaflets in the
    demixing analysis, so at least one qualifying outer window is required.
    """
    if proximal_sign not in (-1, 1):
        raise ValueError("proximal_sign must be -1 or +1")
    if not np.isfinite(check_min_xi) or check_min_xi <= 0:
        raise ValueError("the proximal check threshold must be positive")
    xis = np.asarray(xis, dtype=float).reshape(-1)
    outer = np.flatnonzero(np.abs(xis) >= check_min_xi)
    if outer.size == 0:
        raise RuntimeError(
            f"no window reaches |xi| = {check_min_xi:g} nm (largest measured "
            f"{np.nanmax(np.abs(xis)):.4f} nm); the approach-side flag cannot "
            "be validated")
    wrong = [i for i in outer if proximal_sign * xis[i] <= 0]
    if wrong:
        detail = ", ".join(f"{labels[i]}:{xis[i]:+.4f}" for i in wrong)
        raise RuntimeError(
            f"--proximal-sign {proximal_sign:+d} disagrees with measured outer "
            f"window xi ({detail}); the proximal leaflet would be the wrong one")
    return int(outer.size)


def neutralizing_background(rho, dz, mode, net_charge, area_nm2, occupied):
    """Apply the requested neutralization to an accumulated charge density.

    ``rho`` is in e nm^-3.  ``occupied`` is a boolean mask of bins that contain
    system atoms; a jellium background is spread over those bins only, since
    spreading it over empty vacuum bins would place compensating charge where
    there is no system.  ``counterions`` and ``none`` return ``rho`` unchanged --
    for ``counterions`` the neutralization has already happened at the atom
    selection stage, which is the point of that scheme.
    """
    rho = np.asarray(rho, dtype=float).reshape(-1)
    if mode not in ("counterions", "jellium", "none"):
        raise ValueError("mode must be counterions, jellium or none")
    if mode != "jellium":
        return rho.copy()
    occupied = np.asarray(occupied, dtype=bool).reshape(-1)
    if occupied.size != rho.size:
        raise ValueError("occupied mask must match rho")
    n_occ = int(np.count_nonzero(occupied))
    if n_occ == 0 or area_nm2 <= 0:
        raise ValueError("jellium needs a non-empty occupied slab and area")
    out = rho.copy()
    out[occupied] -= net_charge / (area_nm2 * dz * n_occ)
    return out


def read_window_list(path):
    """Read ``topology trajectory [label]`` rows, skipping blanks and comments."""
    rows = []
    with open(path) as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                sys.exit(f"{path}:{lineno}: expected '<topology> <trajectory>'")
            label = parts[2] if len(parts) > 2 else f"w{len(rows):03d}"
            rows.append((parts[0], parts[1], label))
    if not rows:
        sys.exit(f"{path}: no windows found")
    return rows


def frame_slice(universe, begin_ns, end_ns, stride):
    """Translate a time window in ns into ``(start, stop, step)`` indices."""
    times = np.array([ts.time for ts in universe.trajectory]) / 1000.0
    universe.trajectory.rewind()
    if times.size == 0:
        sys.exit("trajectory contains no frames")
    if np.any(~np.isfinite(times)) or np.any(np.diff(times) < 0):
        sys.exit("trajectory timestamps must be finite and non-decreasing")
    lo = 0 if begin_ns is None else int(np.searchsorted(times, begin_ns, "left"))
    hi = times.size if end_ns is None else int(
        np.searchsorted(times, end_ns, "right"))
    if hi <= lo:
        sys.exit(f"empty time selection {begin_ns}-{end_ns} ns "
                 f"(trajectory spans {times[0]:.1f}-{times[-1]:.1f} ns)")
    return lo, hi, stride


def validate_args(args):
    """Validate coupled CLI constraints before any trajectory is opened."""
    errors = []
    if not isinstance(args.peptide, str) or not args.peptide.strip():
        errors.append("--peptide must be a non-empty explicit selection")
    if args.stride < 1:
        errors.append("--stride must be >= 1")
    if args.nblocks < 2:
        errors.append("--nblocks must be >= 2")
    for option, value in (("--zmax", args.zmax), ("--zbin", args.zbin),
                          ("--bulk-min", args.bulk_min),
                          ("--near-radius", args.near_radius),
                          ("--far-radius", args.far_radius),
                          ("--ion-slab", args.ion_slab),
                          ("--da-cutoff", args.da_cutoff),
                          ("--salt-cutoff", args.salt_cutoff)):
        if not np.isfinite(value) or value <= 0:
            errors.append(f"{option} must be a finite positive number")
    if args.xi_box_margin < 0 or not np.isfinite(args.xi_box_margin):
        errors.append("--xi-box-margin must be finite and non-negative")
    if np.isfinite(args.near_radius) and np.isfinite(args.far_radius) and \
            args.far_radius <= args.near_radius:
        errors.append("--far-radius must exceed --near-radius")
    if not np.isfinite(args.angle_cutoff) or not 0 < args.angle_cutoff <= 180:
        errors.append("--angle-cutoff must lie in (0, 180]")
    if np.isfinite(args.crossover_lo) and np.isfinite(args.crossover_hi) and \
            args.crossover_hi <= args.crossover_lo:
        errors.append("--crossover-hi must exceed --crossover-lo")
    if args.crossover_nsigma < 0:
        errors.append("--crossover-nsigma must be non-negative")
    for option, value in (("--begin", args.begin), ("--end", args.end)):
        if value is not None and not np.isfinite(value):
            errors.append(f"{option} must be finite when supplied")
    if args.begin is not None and args.end is not None and args.end < args.begin:
        errors.append("--end must be >= --begin")
    if errors:
        raise ValueError("; ".join(errors))


def require_analysis_dependencies():
    """Fail with an actionable message when MDAnalysis is unavailable."""
    if _MDA_IMPORT_ERROR is not None:
        raise RuntimeError(
            "MDAnalysis is required for trajectory analysis but could not be "
            f"imported: {_MDA_IMPORT_ERROR}")


# ===========================================================================
# SELECTION HELPERS -- require MDAnalysis
# ===========================================================================

def polar_donor_pairs(atomgroup):
    """Return ``(heavy_indices, hydrogen_indices)`` for every polar N/O/S-H.

    Assignment is by connectivity rather than atom-name convention, so it works
    for the non-standard residues in these peptides and for every lipid family
    without a per-lipid table.
    """
    heavy, hyd = [], []
    for atom in atomgroup:
        if atom.mass > 1.5:
            continue
        for bonded in atom.bonded_atoms:
            if bonded.name[:1] in ("N", "O", "S"):
                hyd.append(atom.index)
                heavy.append(bonded.index)
                break
    return np.array(heavy, dtype=int), np.array(hyd, dtype=int)


def polar_acceptors(atomgroup):
    """Indices of acceptors under the chemical rule.

    O and S always accept.  N accepts only when it carries no bonded hydrogen:
    choline nitrogen is a quaternary ammonium with no lone pair, and
    ethanolamine nitrogen carries three hydrogens and is a donor.
    """
    keep = []
    for atom in atomgroup:
        if atom.mass <= 1.5:
            continue
        first = atom.name[:1]
        if first in ("O", "S"):
            keep.append(atom.index)
        elif first == "N":
            if not any(b.mass <= 1.5 for b in atom.bonded_atoms):
                keep.append(atom.index)
    return np.array(sorted(keep), dtype=int)


def phosphate_groups(universe, membrane_sel, phosphate_sel):
    """Map each phosphorus to the oxygens bonded to it, found geometrically.

    Any oxygen within 1.7 A of a phosphorus is taken as bonded.  This covers PC,
    PE, PG and both cardiolipin phosphates without a per-lipid atom-name table.
    """
    universe.trajectory[0]
    phos = universe.select_atoms(f"({membrane_sel}) and ({phosphate_sel})")
    oxy = universe.select_atoms(f"({membrane_sel}) and name O*")
    if phos.n_atoms == 0 or oxy.n_atoms == 0:
        return {}, np.array([], dtype=int), {}
    pairs = capped_distance(phos.positions, oxy.positions, max_cutoff=1.7,
                            box=universe.dimensions, return_distances=False)
    groups = defaultdict(list)
    for pi, oi in pairs:
        groups[int(phos.indices[pi])].append(int(oxy.indices[oi]))
    groups = {p: np.array(sorted(set(o)), dtype=int)
              for p, o in groups.items() if len(set(o)) >= 2}
    all_oxygens = (np.concatenate(list(groups.values())) if groups
                   else np.array([], dtype=int))
    owner = {int(o): p for p, oxs in groups.items() for o in oxs}
    return groups, np.sort(all_oxygens), owner


def count_hbonds(donor_pos, hydrogen_pos, acceptor_pos, box, da_cutoff_A,
                 angle_cutoff_deg):
    """Count donor-H...acceptor pairs satisfying both geometric criteria."""
    if donor_pos.shape[0] == 0 or acceptor_pos.shape[0] == 0:
        return 0
    pairs = capped_distance(donor_pos, acceptor_pos, max_cutoff=da_cutoff_A,
                            box=box, return_distances=False)
    if pairs.size == 0:
        return 0
    angles = np.degrees(calc_angles(donor_pos[pairs[:, 0]],
                                    hydrogen_pos[pairs[:, 0]],
                                    acceptor_pos[pairs[:, 1]], box=box))
    return int(np.count_nonzero(angles >= angle_cutoff_deg))


def dihedral(p0, p1, p2, p3):
    """Signed dihedral in degrees for four points already made whole."""
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    norm = np.linalg.norm(b1)
    if norm <= 0:
        return float("nan")
    b1n = b1 / norm
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1n, v), w),
                                       np.dot(v, w))))


def one_atom_per_residue(atomgroup):
    """Reduce a reference-atom selection to exactly one atom per residue.

    Cardiolipin carries two phosphorus atoms and would otherwise contribute
    twice as many reference points as POPG, biasing any composition based on
    atom counts.
    """
    seen, keep = set(), []
    for atom in atomgroup:
        key = (atom.segid, atom.resid, atom.resname)
        if key in seen:
            continue
        seen.add(key)
        keep.append(atom.index)
    return np.array(sorted(keep), dtype=int)


def report_peptide(peptide, universe, label, quiet=False):
    """Print residue composition and warn about atoms the selection missed."""
    composition = Counter(peptide.residues.resnames)
    if not quiet:
        heavy = peptide.select_atoms("prop mass > 1.5").n_atoms
        print(f"  peptide: {peptide.n_atoms} atoms ({heavy} heavy), "
              f"{peptide.n_residues} residues")
        print("           " + "  ".join(f"{k}x{v}"
                                        for k, v in sorted(composition.items())))
    try:
        segids = sorted({s for s in peptide.segids if s})
        if segids:
            whole = universe.select_atoms("segid " + " ".join(segids))
            missed = whole - peptide
            if missed.n_atoms:
                lost = Counter(missed.residues.resnames)
                print(f"  *** WARNING [{label}]: {missed.n_atoms} atoms in "
                      f"segment(s) {','.join(segids)} are not matched by "
                      f"--peptide: "
                      + ", ".join(f"{k} x{v}" for k, v in sorted(lost.items())))
                print("      A non-standard residue is probably being dropped, "
                      "which corrupts the COM, xi and every charge sum.")
    except Exception:
        pass


# ===========================================================================
# DRY RUN
# ===========================================================================

def dry_run(rows, args):
    """Load one frame of the first window and report everything checkable."""
    top, traj, label = rows[0]
    print(f"DRY RUN -- {len(rows)} window(s) listed, checking '{label}'")
    print(f"  topology   {top}")
    print(f"  trajectory {traj}")
    for path in (top, traj):
        if not os.path.exists(path):
            print(f"  *** MISSING: {path}")
            return False

    universe = mda.Universe(top, traj)
    ok = True
    print(f"\n  system     {universe.atoms.n_atoms} atoms, "
          f"{universe.residues.n_residues} residues")
    start, stop, _ = frame_slice(universe, args.begin, args.end, args.stride)
    n_used = len(range(start, stop, args.stride))
    print(f"  frames     {n_used} analysed after --stride {args.stride}")
    if n_used < args.nblocks:
        print(f"  *** fewer analysed frames than --nblocks {args.nblocks}")
        ok = False

    universe.trajectory[0]
    box = universe.dimensions
    print(f"  box        {box[0]/10:.2f} x {box[1]/10:.2f} x {box[2]/10:.2f} nm")
    if not np.allclose(box[3:6], 90.0, atol=1e-3):
        print("  *** triclinic box: component-wise minimum imaging is invalid")
        ok = False
    half = box[2] / 20.0
    if args.zmax < half:
        print(f"  *** --zmax {args.zmax} nm does not cover the half box "
              f"({half:.2f} nm); charge would be dropped from rho")
        ok = False

    for name, sel in (("peptide", args.peptide), ("membrane", args.membrane),
                      ("water", args.water), ("cation", args.cation),
                      ("anion", args.anion)):
        group = universe.select_atoms(sel)
        print(f"\n  {name:9s} '{sel}'")
        if group.n_atoms == 0:
            print("    *** matched NO atoms")
            ok = False
            continue
        composition = Counter(group.residues.resnames)
        print(f"    {group.n_atoms} atoms, {group.n_residues} residues: "
              + "  ".join(f"{k}x{v}" for k, v in sorted(composition.items())))
        if name == "peptide":
            try:
                q = float(group.charges.sum())
                print(f"    net charge {q:+.3f}")
                if abs(q - round(q)) > 0.01:
                    print("    *** non-integer net charge: the selection may "
                          "be cutting through a residue")
                    ok = False
            except Exception:
                print("    *** topology carries no charges; a .tpr is required")
                ok = False
            report_peptide(group, universe, label)

    for name, sel in (("carbonyl", f"({args.membrane}) and ({args.carbonyl_o})"),
                      ("water O", f"({args.water}) and name {args.water_oxygen}")):
        group = universe.select_atoms(sel)
        print(f"\n  {name:9s} '{sel}' -> {group.n_atoms} atoms")
        if group.n_atoms == 0:
            print("    *** matched NO atoms")
            ok = False

    peptide_group = universe.select_atoms(args.peptide)
    q_pep = float(peptide_group.charges.sum()) if peptide_group.n_atoms else 0.0
    counter_sel = args.anion if q_pep > 0 else args.cation
    counter = universe.select_atoms(counter_sel)
    n_needed = int(round(abs(q_pep)))
    print(f"\n  counterions for a {q_pep:+.1f} e peptide: '{counter_sel}' -> "
          f"{counter.n_atoms} available, {n_needed} needed")
    if args.neutralize == "counterions" and counter.n_atoms < n_needed:
        print("    *** too few counterions to neutralize the environment")
        ok = False

    lipid_species = {}
    for resname in sorted({r.resname for r in
                           universe.select_atoms(args.membrane).residues}):
        sel = args.chol_ref if resname == args.chol_resname else args.phosphate
        group = universe.select_atoms(f"resname {resname} and ({sel})")
        n_res = len(set(group.resids)) if group.n_atoms else 0
        lipid_species[resname] = (group.n_atoms, n_res)
    print("\n  lipid reference atoms (atoms / residues, must be 1 per residue "
          "after reduction):")
    for resname, (n_at, n_res) in lipid_species.items():
        flag = "" if n_res else "   *** NO reference atom"
        print(f"    {resname:8s} {n_at:5d} / {n_res:5d}{flag}")
        if n_res == 0:
            ok = False

    missing_bb = []
    for residue in peptide_group.residues:
        for name in ("N", "CA", "C"):
            if residue.atoms.select_atoms(f"name {name}").n_atoms == 0:
                missing_bb.append(f"{residue.resname}{residue.resid}:{name}")
    if missing_bb:
        print(f"\n  *** backbone incomplete, alpha-basin disabled: "
              f"{', '.join(missing_bb[:6])}")
        ok = False
    else:
        print(f"\n  backbone   complete for all {peptide_group.n_residues} "
              "residues; alpha basin will be computed")

    universe.trajectory[0]
    membrane_group = universe.select_atoms(args.membrane)
    if peptide_group.n_atoms and membrane_group.n_atoms:
        try:
            pep_pos = peptide_group.unwrap(compound="fragments", inplace=False)
            pep_com = np.average(pep_pos, axis=0, weights=peptide_group.masses)
            raw = pep_com[2] - float(membrane_group.center_of_mass()[2])
            value = guarded_reaction_coordinate(raw, float(box[2]),
                                                args.xi_box_margin, label)
            print(f"  raw xi     {value:+.4f} nm (inside the guarded half box)")
        except RuntimeError as exc:
            print(f"  *** {exc}")
            ok = False

    groups, all_ox, _ = phosphate_groups(universe, args.membrane,
                                         args.phosphate)
    print(f"\n  phosphate groups {len(groups)}, bonded oxygens {all_ox.size}")
    if not groups:
        print("    *** no phosphate groups found; check --phosphate")
        ok = False

    d_heavy, d_h = polar_donor_pairs(peptide_group)
    acceptors = polar_acceptors(peptide_group)
    print(f"  peptide donors {d_heavy.size}, acceptors {acceptors.size}")
    if d_heavy.size == 0 or acceptors.size == 0:
        print("    *** empty donor or acceptor set; check the topology bonds")
        ok = False

    try:
        q_total = float(universe.atoms.charges.sum())
        state = "neutral" if abs(q_total) < 0.01 else "*** NOT NEUTRAL"
        print(f"\n  system net charge {q_total:+.4f}  ({state})")
        if abs(q_total) >= 0.01:
            ok = False
    except Exception:
        pass

    print(f"\n  {'DRY RUN PASSED' if ok else '*** DRY RUN FAILED -- fix the above'}")
    return ok


# ===========================================================================
# PER-WINDOW ANALYSIS
# ===========================================================================

def analyse_window(top, traj, label, args, edges, z_centres, first):
    """Analyse one umbrella window and return its per-window record."""
    universe = mda.Universe(top, traj)
    universe.trajectory[0]
    if not np.allclose(universe.dimensions[3:6], 90.0, atol=1e-3):
        sys.exit(f"[{label}] triclinic boxes are unsupported")

    peptide = universe.select_atoms(args.peptide)
    membrane = universe.select_atoms(args.membrane)
    if peptide.n_atoms == 0 or membrane.n_atoms == 0:
        sys.exit(f"[{label}] empty peptide or membrane selection")
    report_peptide(peptide, universe, label, quiet=not first)

    q_peptide = peptide.charges.copy()
    q_total = float(q_peptide.sum())
    charged_pep = peptide[np.abs(peptide.charges) >= args.charged_atom_cutoff]
    if charged_pep.n_atoms == 0:
        charged_pep = peptide

    counter_sel = args.anion if q_total > 0 else args.cation
    counter = universe.select_atoms(counter_sel)
    n_counter = int(round(abs(q_total)))
    if args.neutralize == "counterions" and counter.n_atoms < n_counter:
        sys.exit(f"[{label}] only {counter.n_atoms} counterions available but "
                 f"{n_counter} are needed to neutralize the environment")

    # --- hydrogen-bond machinery, both directions --------------------------
    p_groups, phos_ox, ox_owner = phosphate_groups(universe, args.membrane,
                                                   args.phosphate)
    pep_d_heavy, pep_d_h = polar_donor_pairs(peptide)
    pep_acceptors = universe.atoms[polar_acceptors(peptide)]
    pep_donors = universe.atoms[pep_d_heavy]
    pep_hydrogens = universe.atoms[pep_d_h]
    if pep_donors.n_atoms == 0 or pep_acceptors.n_atoms == 0:
        sys.exit(f"[{label}] peptide donor or acceptor set is empty; the "
                 "topology must carry bonds")

    water = universe.select_atoms(args.water)
    lipid_o = universe.select_atoms(f"({args.membrane}) and name O*")
    carbonyl_o = universe.select_atoms(f"({args.membrane}) and ({args.carbonyl_o})")
    phosphate_o = universe.atoms[phos_ox] if phos_ox.size else universe.atoms[[]]
    water_o = universe.select_atoms(
        f"({args.water}) and name {args.water_oxygen}")

    wat_d_heavy, wat_d_h = polar_donor_pairs(water)
    lip_d_heavy, lip_d_h = polar_donor_pairs(membrane)
    water_donors = universe.atoms[wat_d_heavy]
    water_hydrogens = universe.atoms[wat_d_h]
    lipid_donors = universe.atoms[lip_d_heavy]
    lipid_hydrogens = universe.atoms[lip_d_h]

    families = [("water", water_o, water_donors, water_hydrogens),
                ("lipid", lipid_o, lipid_donors, lipid_hydrogens),
                ("phosphate", phosphate_o, lipid_donors, lipid_hydrogens),
                ("carbonyl", carbonyl_o, lipid_donors, lipid_hydrogens)]

    # --- cationic side chains, kept per residue ----------------------------
    side_chains = []
    for resname, names in (("ARG", "NE NH1 NH2"), ("LYS", "NZ")):
        for residue in universe.select_atoms(
                f"({args.peptide}) and resname {resname}").residues:
            group = residue.atoms.select_atoms(f"name {names}")
            if group.n_atoms:
                side_chains.append((f"{resname}{residue.resid}", resname, group))

    # --- lipid reference atoms, one per residue ----------------------------
    lipid_ref = {}
    for resname in sorted({r.resname for r in membrane.residues}):
        sel = args.chol_ref if resname == args.chol_resname else args.phosphate
        group = universe.select_atoms(f"resname {resname} and ({sel})")
        if group.n_atoms:
            lipid_ref[resname] = universe.atoms[one_atom_per_residue(group)]

    cations = universe.select_atoms(args.cation)
    anions = universe.select_atoms(args.anion)

    # --- backbone indices for phi/psi, local to the peptide ----------------
    local_of = {int(idx): k for k, idx in enumerate(peptide.indices)}
    backbone = []
    for residue in peptide.residues:
        try:
            n = int(residue.atoms.select_atoms("name N")[0].index)
            ca = int(residue.atoms.select_atoms("name CA")[0].index)
            c = int(residue.atoms.select_atoms("name C")[0].index)
        except IndexError:
            backbone = []
            break
        backbone.append((local_of[n], local_of[ca], local_of[c]))
    have_backbone = len(backbone) >= 3

    start, stop, step = frame_slice(universe, args.begin, args.end, args.stride)
    indices = np.arange(start, stop, step)
    if indices.size < args.nblocks:
        sys.exit(f"[{label}] {indices.size} analysed frames is fewer than "
                 f"--nblocks {args.nblocks}")

    nbins = z_centres.size
    rho_frames = np.zeros((indices.size, nbins))
    occupied = np.zeros(nbins, dtype=bool)
    env_charge = np.zeros(indices.size)
    area_frames = np.zeros(indices.size)
    z_pep_frames = np.zeros((indices.size, peptide.n_atoms))
    xi_frames = np.zeros(indices.size)

    hbonds = {f"{fam}_{d}": np.zeros(indices.size)
              for fam, _, _, _ in families for d in ("pepdon", "pepacc")}
    ion_series = {k: np.zeros(indices.size)
                  for k in ("Na_near", "Na_far", "Cl_near", "Cl_far")}
    demix_near = {rn: np.zeros(indices.size) for rn in lipid_ref}
    demix_far = {rn: np.zeros(indices.size) for rn in lipid_ref}
    demix_near_prox = {rn: np.zeros(indices.size) for rn in lipid_ref}
    demix_far_prox = {rn: np.zeros(indices.size) for rn in lipid_ref}
    coord_state = {name: [] for name, _, _ in side_chains}
    alpha = np.full(indices.size, np.nan)

    da_cut = args.da_cutoff * 10.0
    salt_cut = args.salt_cutoff * 10.0
    near_r = args.near_radius
    far_r = args.far_radius
    near_area = np.pi * near_r ** 2

    for k, frame_index in enumerate(indices):
        universe.trajectory[int(frame_index)]
        box = universe.dimensions
        lx, ly, lz = float(box[0]), float(box[1]), float(box[2])
        area = lx * ly / 100.0
        area_frames[k] = area

        pep_pos = peptide.unwrap(compound="fragments", inplace=False)
        pep_com = np.average(pep_pos, axis=0, weights=peptide.masses)
        memb_z = float(membrane.center_of_mass()[2])
        xi_frames[k] = guarded_reaction_coordinate(
            pep_com[2] - memb_z, lz, args.xi_box_margin, label)
        z_pep_frames[k] = (pep_pos[:, 2] - memb_z) / 10.0

        # ---- environment charge density --------------------------------
        if args.neutralize == "counterions" and n_counter:
            charged_positions = charged_pep.unwrap(compound="fragments",
                                                   inplace=False)
            dmat = distance_array(counter.positions, charged_positions, box=box)
            nearest = dmat.min(axis=1)
            drop = counter[np.argsort(nearest)[:n_counter]]
            env = universe.atoms - peptide - drop
        else:
            env = universe.atoms - peptide
        dz_env = minimum_image(env.positions[:, 2] - memb_z, lz) / 10.0
        if lz / 20.0 > args.zmax:
            sys.exit(f"[{label}] frame {frame_index}: --zmax {args.zmax} nm "
                     f"does not cover the half box {lz / 20.0:.3f} nm; charge "
                     "would be dropped from rho. This is checked every frame "
                     "because the box fluctuates under a barostat.")
        counts = np.histogram(dz_env, bins=edges, weights=env.charges)[0]
        occupancy = np.histogram(dz_env, bins=edges)[0]
        occupied |= occupancy > 0
        rho_frames[k] = counts / (area * args.actual_zbin)
        dropped = env.n_atoms - int(occupancy.sum())
        if dropped:
            sys.exit(f"[{label}] frame {frame_index}: {dropped} environment "
                     "atoms fell outside the charge grid")
        env_charge[k] = float(env.charges.sum())

        # ---- hydrogen bonds, both directions ---------------------------
        d_pos, h_pos = pep_donors.positions, pep_hydrogens.positions
        a_pos = pep_acceptors.positions
        for family, acceptor_group, donor_group, hydrogen_group in families:
            hbonds[f"{family}_pepdon"][k] = count_hbonds(
                d_pos, h_pos, acceptor_group.positions, box, da_cut,
                args.angle_cutoff)
            if donor_group.n_atoms and acceptor_group.n_atoms:
                # Restrict the family's donors to atoms of that family.
                mask = np.isin(donor_group.indices, acceptor_group.indices)
                if family in ("phosphate", "carbonyl"):
                    sub_d = donor_group[mask]
                    sub_h = hydrogen_group[mask]
                else:
                    sub_d, sub_h = donor_group, hydrogen_group
                hbonds[f"{family}_pepacc"][k] = count_hbonds(
                    sub_d.positions, sub_h.positions, a_pos, box, da_cut,
                    args.angle_cutoff)

        # ---- coordination, per residue ---------------------------------
        if phos_ox.size:
            ox_positions = phosphate_o.positions
            for name, resname, group in side_chains:
                pairs = capped_distance(group.positions, ox_positions,
                                        max_cutoff=salt_cut, box=box,
                                        return_distances=False)
                if pairs.size == 0:
                    coord_state[name].append("none")
                    continue
                n_ids = group.indices[pairs[:, 0]]
                o_ids = phos_ox[pairs[:, 1]]
                state = classify_coordination(n_ids, o_ids, ox_owner)
                if resname == "LYS" and state == "bidentate":
                    state = "mono"  # single NZ cannot chelate
                coord_state[name].append(state)
        else:
            for name, _, _ in side_chains:
                coord_state[name].append("none")

        # ---- radial pass: counterions and lipid composition -------------
        def lateral(positions):
            dx = minimum_image(positions[:, 0] - pep_com[0], lx)
            dy = minimum_image(positions[:, 1] - pep_com[1], ly)
            return np.sqrt(dx * dx + dy * dy) / 10.0

        far_area = max(area - np.pi * far_r ** 2, 1e-9)
        for tag, group in (("Na", cations), ("Cl", anions)):
            if group.n_atoms == 0:
                continue
            radial = lateral(group.positions)
            dz_ion = np.abs(minimum_image(group.positions[:, 2] - memb_z,
                                          lz)) / 10.0
            interfacial = dz_ion <= args.ion_slab
            ion_series[f"{tag}_near"][k] = np.count_nonzero(
                interfacial & (radial <= near_r)) / near_area
            ion_series[f"{tag}_far"][k] = np.count_nonzero(
                interfacial & (radial > far_r)) / far_area

        for resname, group in lipid_ref.items():
            radial = lateral(group.positions)
            leaflet = np.sign(minimum_image(group.positions[:, 2] - memb_z, lz))
            proximal = leaflet * args.proximal_sign > 0
            demix_near[resname][k] = np.count_nonzero(radial <= near_r)
            demix_far[resname][k] = np.count_nonzero(radial > far_r)
            demix_near_prox[resname][k] = np.count_nonzero(
                proximal & (radial <= near_r))
            demix_far_prox[resname][k] = np.count_nonzero(
                proximal & (radial > far_r))

        # ---- backbone alpha basin --------------------------------------
        if have_backbone:
            n_alpha = 0
            for r in range(1, len(backbone) - 1):
                i_n, i_ca, i_c = backbone[r]
                prev_c = backbone[r - 1][2]
                next_n = backbone[r + 1][0]
                phi = dihedral(pep_pos[prev_c], pep_pos[i_n], pep_pos[i_ca],
                               pep_pos[i_c])
                psi_angle = dihedral(pep_pos[i_n], pep_pos[i_ca], pep_pos[i_c],
                                     pep_pos[next_n])
                if -160.0 <= phi <= -20.0 and -120.0 <= psi_angle <= 50.0:
                    n_alpha += 1
            alpha[k] = n_alpha / max(len(backbone) - 2, 1)

    # --- electrostatics, recomputed independently per block ---------------
    def potential_from(rho_mean, area_mean, net_mean):
        rho_corrected = neutralizing_background(
            rho_mean, args.actual_zbin, args.neutralize, net_mean, area_mean,
            occupied)
        raw = reference_to_bulk(poisson_potential(rho_corrected,
                                                  args.actual_zbin),
                                z_centres, args.zmax, args.psi_ref_margin)
        sym = reference_to_bulk(symmetrize(
            poisson_potential(rho_corrected, args.actual_zbin)),
            z_centres, args.zmax, args.psi_ref_margin)
        return rho_corrected, raw, sym

    rho_mean = rho_frames.mean(axis=0)
    mean_area = float(area_frames.mean())
    rho_full, psi_raw, psi_sym = potential_from(
        rho_mean, mean_area, float(env_charge.mean()))
    # The ACHIEVED neutrality is the integral of the density that actually
    # entered Poisson's equation, which is not the raw atomic sum whenever a
    # background was applied. Reporting the raw sum under a "must be ~0" label
    # would flag every jellium run as broken and would hide a genuinely failed
    # counterion removal behind an assumption.
    achieved_charge = float(rho_full.sum() * mean_area * args.actual_zbin)
    psi_used = psi_sym if args.use_symmetrized_psi else psi_raw

    u_frames = np.array([
        charge_weighted_coupling(q_peptide, z_pep_frames[k], psi_used,
                                 z_centres) for k in range(indices.size)])
    u_point_frames = q_total * np.interp(xi_frames, z_centres, psi_used)

    block_u, block_u_point = [], []
    for block in contiguous_blocks(indices.size, args.nblocks):
        _, b_raw, b_sym = potential_from(rho_frames[block].mean(axis=0),
                                         float(area_frames[block].mean()),
                                         float(env_charge[block].mean()))
        b_psi = b_sym if args.use_symmetrized_psi else b_raw
        block_u.append(float(np.mean([
            charge_weighted_coupling(q_peptide, z_pep_frames[i], b_psi,
                                     z_centres) for i in block])))
        block_u_point.append(float(np.mean(
            q_total * np.interp(xi_frames[block], z_centres, b_psi))))

    # --- aggregate --------------------------------------------------------
    record = {
        "label": label, "topology": top, "trajectory": traj,
        "xi": float(xi_frames.mean()),
        "xi_sem": summarize_series(xi_frames, args.nblocks)[1],
        "nframes": int(indices.size),
        "q_total": q_total,
        "env_charge_raw": float(env_charge.mean()),
        "env_charge_raw_max_abs": float(np.abs(env_charge).max()),
        "env_charge_achieved": achieved_charge,
        "rho": rho_full, "psi_raw": psi_raw, "psi_sym": psi_sym,
        "u_elec": float(u_frames.mean()), "u_elec_sem": block_sem(block_u),
        "u_point": float(u_point_frames.mean()),
        "u_point_sem": block_sem(block_u_point),
        "u_blocks": np.asarray(block_u, dtype=float),
        "u_point_blocks": np.asarray(block_u_point, dtype=float),
        "series": {},
    }

    # PAIRED difference, block-averaged directly. water and phosphate are
    # measured on the SAME frames and anticorrelate through the handoff, so
    # sqrt(SEM_water^2 + SEM_phosphate^2) is not the error of the difference:
    # with negative covariance it understates it. Blocking the per-frame
    # difference carries the covariance automatically.
    water_total_frames = (hbonds["water_pepdon"] + hbonds["water_pepacc"])
    phos_total_frames = (hbonds["phosphate_pepdon"] + hbonds["phosphate_pepacc"])
    record["series"]["hb_water_minus_phosphate"] = summarize_series(
        water_total_frames - phos_total_frames, args.nblocks)

    for family, _, _, _ in families:
        don = hbonds[f"{family}_pepdon"]
        acc = hbonds[f"{family}_pepacc"]
        record["series"][f"hb_{family}_pepdon"] = summarize_series(
            don, args.nblocks)
        record["series"][f"hb_{family}_pepacc"] = summarize_series(
            acc, args.nblocks)
        record["series"][f"hb_{family}_total"] = summarize_series(
            don + acc, args.nblocks)

    for key, values in ion_series.items():
        record["series"][f"ion_{key}"] = summarize_series(values, args.nblocks)
    # BOTH ratios are reported and they answer different questions.
    #   Na_near_over_far  the MEMBRANE's counterion. An anionic bilayer holds a
    #                     sodium atmosphere; a cationic peptide displacing it is
    #                     the classical polyelectrolyte counterion-release
    #                     entropy term, and this ratio is that observable.
    #   Cl_near_over_far  the PEPTIDE's counterion, since every PeMIA peptide is
    #                     +6. Its release on binding is the peptide-side half of
    #                     the same exchange.
    # Reporting only the sodium ratio, as an earlier revision did, describes the
    # membrane side of a two-sided process.
    for tag in ("Na", "Cl"):
        value, sem, n_valid = ratio_of_means(
            ion_series[f"{tag}_near"], ion_series[f"{tag}_far"], args.nblocks)
        record["series"][f"ionratio_{tag}_near_over_far"] = (value, sem)
        # Exported so a NaN error bar is explicable from the table alone.
        record["series"][f"ionvalid_{tag}_blocks"] = (float(n_valid),
                                                      float("nan"))

    # DEMIXING IS A RATIO OF MEAN MOLE FRACTIONS, not a mean of instantaneous
    # enrichments. The per-frame enrichment x_near/x_far is unbounded above and
    # is undefined whenever the species is absent from the FAR annulus in that
    # frame -- which happens for a minority lipid such as cardiolipin even
    # though the total lipid count there is large. Averaging the defined frames
    # would then select the retained subset by the value of the denominator,
    # the same defect corrected for the ion ratios. Forming the ratio of the
    # averaged mole fractions lets a frame with zero far-field cardiolipin
    # contribute an honest zero to the denominator instead of vanishing.
    for tag, near_map, far_map in (("all", demix_near, demix_far),
                                   ("prox", demix_near_prox, demix_far_prox)):
        try:
            estimates = demixing_ratio_of_mean_mole_fractions(
                near_map, far_map, args.nblocks)
        except ValueError as exc:
            sys.exit(f"[{label}] {tag}-leaflet demixing is undefined: {exc}")
        for rn, (value, sem, n_valid) in estimates.items():
            record["series"][f"demix_{tag}_{rn}"] = (value, sem)
            record["series"][f"demixvalid_{tag}_{rn}_blocks"] = (
                float(n_valid), float("nan"))

    for name, resname, _ in side_chains:
        states = np.array(coord_state[name])
        for state in ("bidentate", "mono", "none"):
            if resname == "LYS" and state == "bidentate":
                continue
            record["series"][f"coord_{name}_{state}"] = summarize_series(
                (states == state).astype(float), args.nblocks)
    for resname, state in (("ARG", "bidentate"), ("ARG", "mono"),
                           ("LYS", "mono")):
        members = [n for n, rn, _ in side_chains if rn == resname]
        if not members:
            continue
        total = np.zeros(indices.size)
        for name in members:
            total += (np.array(coord_state[name]) == state).astype(float)
        record["series"][f"coord_total_{resname}_{state}"] = summarize_series(
            total, args.nblocks)

    record["series"]["alpha_basin"] = summarize_series(alpha, args.nblocks)
    record["side_chains"] = [(n, rn) for n, rn, _ in side_chains]
    record["lipid_species"] = sorted(lipid_ref)
    return record


# ===========================================================================
# OUTPUT
# ===========================================================================

def write_xvg(path, title, yaxis, xis, columns, notes=()):
    """Write a Grace-valid multi-set xydy file, one dataset per series.

    Each dataset is three columns -- xi, mean, block SEM -- and datasets are
    separated by an ``&`` line, which is what ``@TYPE xydy`` requires.  Writing
    all series side by side on one row, as an earlier revision did, produces a
    file that Grace reads as extra curves rather than as error bars: the SEM of
    series 1 becomes the y values of series 2.  Use the companion
    ``_windows.tsv`` for machine reading; this format exists to be plotted.
    """
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f'@    title "{title}"\n')
        fh.write('@    xaxis  label "\\xx\\f{} (nm)"\n')
        fh.write(f'@    yaxis  label "{yaxis}"\n')
        fh.write("@TYPE xydy\n")
        for i, (name, _, _) in enumerate(columns):
            fh.write(f'@ s{i} legend "{name}"\n')
        for note in notes:
            fh.write(f"# {note}\n")
        fh.write("# one dataset per series: xi, mean, block SEM; datasets "
                 "are separated by a single ampersand line\n")
        for i, (name, means, sems) in enumerate(columns):
            fh.write(f"# set {i}: {name}\n")
            for j, xi_value in enumerate(xis):
                fh.write(f"{xi_value:10.4f} {means[j]:14.5f} "
                         f"{sems[j]:14.5f}\n")
            fh.write("&\n")


def write_grid(path, header, z_centres, records, key):
    """Write a gnuplot splot grid: blocks of 'xi z value' separated by blanks."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"# {header}\n# xi(nm)   z(nm)   value\n")
        for record in records:
            for z, value in zip(z_centres, record[key]):
                fh.write(f"{record['xi']:10.4f} {z:10.4f} {value:16.6e}\n")
            fh.write("\n")


def series_keys(records):
    """Every series key present, in a stable order."""
    keys = []
    for record in records:
        for key in record["series"]:
            if key not in keys:
                keys.append(key)
    return keys


def write_window_table(path, records, u_rel, u_rel_sem, up_rel, up_rel_sem,
                       bulk_min):
    """One numeric row per window: the authoritative machine-readable output.

    TWO U REFERENCES ARE EXPORTED AND BOTH ARE NAMED IN THE HEADER.

    ``*_zref_kcal``  psi_env referenced only to the outer region of the charge
                     grid.  This is a per-window quantity that still carries the
                     arbitrary additive constant of psi_env, so it is NOT
                     comparable between systems.
    ``*_bulkrel_kcal``  additionally referenced to the mean of the windows with
                     xi >= bulk_min.  This is the quantity plotted in the xvg
                     and quoted in the summary, and the only one to tabulate.

    An earlier revision exported the z-referenced values under the bare name
    ``U_elec_1D_kcal`` while the xvg and summary carried the bulk-relative
    values, so the same label meant two different numbers in two files.
    """
    keys = series_keys(records)
    header = ["window", "xi_nm", "xi_sem_nm", "nframes", "q_total_e",
              "env_net_charge_raw_e", "env_net_charge_raw_max_abs_e",
              "env_net_charge_achieved_e",
              "U_elec_1D_zref_kcal", "U_elec_1D_zref_sem_kcal",
              "U_point_zref_kcal", "U_point_zref_sem_kcal",
              f"U_elec_1D_bulkrel_kcal_bulkmin{bulk_min:g}",
              "U_elec_1D_bulkrel_sem_kcal",
              f"U_point_bulkrel_kcal_bulkmin{bulk_min:g}",
              "U_point_bulkrel_sem_kcal"]
    for key in keys:
        header.extend((f"{key}_mean", f"{key}_sem"))
    conv = KCAL_PER_VOLT_PER_CHARGE
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for i, record in enumerate(records):
            row = [record["label"], f"{record['xi']:.6g}",
                   f"{record['xi_sem']:.6g}", record["nframes"],
                   f"{record['q_total']:.6g}",
                   f"{record['env_charge_raw']:.6g}",
                   f"{record['env_charge_raw_max_abs']:.6g}",
                   f"{record['env_charge_achieved']:.6g}",
                   f"{record['u_elec'] * conv:.6g}",
                   f"{record['u_elec_sem'] * conv:.6g}",
                   f"{record['u_point'] * conv:.6g}",
                   f"{record['u_point_sem'] * conv:.6g}",
                   f"{u_rel[i]:.6g}", f"{u_rel_sem[i]:.6g}",
                   f"{up_rel[i]:.6g}", f"{up_rel_sem[i]:.6g}"]
            for key in keys:
                mean, sem = record["series"].get(key, (np.nan, np.nan))
                row.extend((f"{mean:.6g}", f"{sem:.6g}"))
            writer.writerow(row)


def build_metadata(args, records, argv, edges, output_paths, n_outer_checked):
    """JSON-serializable provenance for every tabulated value."""
    script = Path(__file__).resolve()
    return {
        "schema": "pemia_xi_resolved_metadata_v1",
        "analysis_revision": ANALYSIS_REVISION,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "command_argv": [str(script), *argv],
        "command_shell": shlex.join([str(script), *argv]),
        "arguments": {k: v for k, v in vars(args).items()},
        "software": {"python": sys.version.split()[0],
                     "numpy": np.__version__,
                     "MDAnalysis": getattr(mda, "__version__", "unavailable")},
        "script": {"path": str(script),
                   "sha256": hashlib.sha256(script.read_bytes()).hexdigest()},
        "grid": {"zmin_nm": float(edges[0]), "zmax_nm": float(edges[-1]),
                 "nbins": int(edges.size - 1),
                 "requested_zbin_nm": float(args.zbin),
                 "actual_zbin_nm": float(args.actual_zbin)},
        "electrostatics": {
            "quantity": "U_elec_1D = sum_i q_i psi_env(z_i)",
            "is_not": "a reversible work, a PMF component, or a free energy",
            "neutralization": args.neutralize,
            "psi_used": "symmetrized" if args.use_symmetrized_psi else "raw",
            "bulk_reference_min_xi_nm": float(args.bulk_min),
        },
        "uncertainty": {
            "method": "block SEM; rho, psi and U recomputed within each block",
            "nblocks": int(args.nblocks),
            "nominal_degrees_of_freedom": int(args.nblocks - 1),
        },
        "proximal_sign_validation": {
            "declared_sign": int(args.proximal_sign),
            "minimum_abs_xi_nm": float(args.proximal_check_min_xi),
            "outer_windows_checked": int(n_outer_checked),
        },
        "outputs": {k: str(Path(v).resolve()) for k, v in output_paths.items()},
        "windows": [{"label": r["label"], "xi_nm": r["xi"],
                     "nframes": r["nframes"],
                     "env_net_charge_raw_e": r["env_charge_raw"],
                     "env_net_charge_achieved_e": r["env_charge_achieved"]}
                    for r in records],
    }


# ===========================================================================
# CLI
# ===========================================================================

def build_parser():
    p = argparse.ArgumentParser(
        description="xi-resolved electrostatics, hydrogen bonding, "
                    "coordination, counterion release, lipid demixing and "
                    "backbone conformation for PeMIA umbrella windows.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    p.add_argument("-l", "--list", required=True,
                   help="window list: '<topology> <trajectory> [label]' per line")
    p.add_argument("-o", "--out", required=True, help="output prefix")
    p.add_argument("--peptide", required=True,
                   help="explicit peptide selection; mandatory because the "
                        "'protein' keyword silently drops DIPH/BIF")
    p.add_argument("--membrane",
                   default="resname POPC POPE POPG PVCL2 PAICL2 CHL1")
    p.add_argument("--water", default="resname TIP3 SOL")
    p.add_argument("--water-oxygen", default="OH2 OW O", dest="water_oxygen")
    p.add_argument("--phosphate", default="name P P1 P3",
                   help="P1/P3 cover the two cardiolipin phosphates")
    p.add_argument("--carbonyl-o", default="name O22 O32", dest="carbonyl_o")
    p.add_argument("--cation", default="resname SOD NA NA+ and name SOD NA NA+")
    p.add_argument("--anion", default="resname CLA CL CL- and name CLA CL CL-")
    p.add_argument("--chol-resname", default="CHL1", dest="chol_resname")
    p.add_argument("--chol-ref", default="name O3", dest="chol_ref")

    p.add_argument("-b", "--begin", type=float, default=60.0,
                   help="start time in ns")
    p.add_argument("-e", "--end", type=float, default=None,
                   help="end time in ns")
    p.add_argument("--stride", type=int, default=10)
    p.add_argument("--nblocks", type=int, default=5,
                   help="contiguous blocks for SEM estimation")

    p.add_argument("--bulk-min", type=float, default=4.7, dest="bulk_min",
                   help="xi at or above which a window is bulk; matches the PeMIA "
                        "PMF and hydration convention")
    p.add_argument("--zmax", type=float, default=10.0,
                   help="half range of the charge/potential grid in nm")
    p.add_argument("--zbin", type=float, default=0.1)
    p.add_argument("--psi-ref-margin", type=float, default=0.5,
                   dest="psi_ref_margin",
                   help="width of the outer region defining the psi zero, nm")
    p.add_argument("--neutralize", default="counterions",
                   choices=["counterions", "jellium", "none"],
                   help="how the environment is made neutral; see section 2 of "
                        "the module docstring")
    p.add_argument("--use-symmetrized-psi", action="store_true",
                   dest="use_symmetrized_psi",
                   help="evaluate U_elec_1D against the symmetrized potential "
                        "(old behaviour); both profiles are exported regardless")
    p.add_argument("--charged-atom-cutoff", type=float, default=0.5,
                   dest="charged_atom_cutoff",
                   help="|q| above which a peptide atom is a counterion anchor")
    p.add_argument("--xi-box-margin", type=float, default=0.5,
                   dest="xi_box_margin",
                   help="safety margin before the half-box limit on raw xi, nm")

    p.add_argument("--da-cutoff", type=float, default=0.35, dest="da_cutoff",
                   help="donor-acceptor cutoff in nm")
    p.add_argument("--angle-cutoff", type=float, default=150.0,
                   dest="angle_cutoff", help="D-H...A angle cutoff in degrees")
    p.add_argument("--salt-cutoff", type=float, default=0.35,
                   dest="salt_cutoff",
                   help="cationic N to phosphate O cutoff in nm")

    p.add_argument("--near-radius", type=float, default=1.5, dest="near_radius")
    p.add_argument("--far-radius", type=float, default=3.0, dest="far_radius")
    p.add_argument("--ion-slab", type=float, default=2.5, dest="ion_slab",
                   help="|z - z_membrane| within which an ion is interfacial, nm")
    p.add_argument("--proximal-sign", type=int, default=1, choices=[1, -1],
                   dest="proximal_sign",
                   help="sign of z on the side the peptide approaches from")
    p.add_argument("--proximal-check-min-xi", type=float, default=4.7,
                   dest="proximal_check_min_xi",
                   help="|xi| above which a window validates --proximal-sign")

    p.add_argument("--crossover-lo", type=float, default=-0.5,
                   dest="crossover_lo",
                   help="lower bound of the physical crossover search, nm")
    p.add_argument("--crossover-hi", type=float, default=2.5,
                   dest="crossover_hi",
                   help="upper bound of the physical crossover search, nm")
    p.add_argument("--crossover-nsigma", type=float, default=1.0,
                   dest="crossover_nsigma",
                   help="how many block SEMs each bracketing point must clear")

    p.add_argument("--dry-run", action="store_true", dest="dry_run",
                   help="load one frame, report every selection, exit")
    p.add_argument("-v", "--verbose", action="store_true")
    return p


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        validate_args(args)
        require_analysis_dependencies()
    except (ValueError, RuntimeError) as exc:
        parser.error(str(exc))

    edges, actual_zbin = symmetric_edges(args.zmax, args.zbin)
    args.actual_zbin = actual_zbin
    z_centres = 0.5 * (edges[:-1] + edges[1:])
    if not np.isclose(actual_zbin, args.zbin, rtol=1e-12, atol=1e-12):
        print(f"note: --zbin {args.zbin:g} nm gives {edges.size - 1} symmetric "
              f"bins; using the actual width {actual_zbin:.12g} nm for the "
              "Poisson integration and every density")

    rows = read_window_list(args.list)
    if args.dry_run:
        sys.exit(0 if dry_run(rows, args) else 1)

    records = []
    for i, (top, traj, label) in enumerate(rows, 1):
        print(f"[{i}/{len(rows)}] {label}: {traj}")
        records.append(analyse_window(top, traj, label, args, edges, z_centres,
                                      first=(i == 1)))
    records.sort(key=lambda r: r["xi"])

    xis = np.array([r["xi"] for r in records])
    labels = [r["label"] for r in records]
    try:
        n_outer = validate_proximal_sign(xis, labels, args.proximal_sign,
                                         args.proximal_check_min_xi)
    except RuntimeError as exc:
        sys.exit(f"proximal-sign validation failed: {exc}")

    mask = bulk_mask(xis, args.bulk_min)
    if not np.any(mask):
        sys.exit(f"no window has xi >= --bulk-min {args.bulk_min} nm; the "
                 "bulk reference is undefined")

    conv = KCAL_PER_VOLT_PER_CHARGE
    u = np.array([r["u_elec"] for r in records]) * conv
    u_sem = np.array([r["u_elec_sem"] for r in records]) * conv
    up = np.array([r["u_point"] for r in records]) * conv
    up_sem = np.array([r["u_point_sem"] for r in records]) * conv
    u_bulk, up_bulk = float(u[mask].mean()), float(up[mask].mean())
    u_bulk_sem = float(np.sqrt(np.nansum(u_sem[mask] ** 2)) / np.count_nonzero(mask))
    up_bulk_sem = float(np.sqrt(np.nansum(up_sem[mask] ** 2)) / np.count_nonzero(mask))
    u_rel, up_rel = u - u_bulk, up - up_bulk
    u_rel_sem = np.sqrt(u_sem ** 2 + u_bulk_sem ** 2)
    up_rel_sem = np.sqrt(up_sem ** 2 + up_bulk_sem ** 2)

    out = args.out
    paths = {}

    paths["uelec"] = f"{out}_uelec.xvg"
    write_xvg(paths["uelec"], "Mean-field 1D electrostatic coupling",
              "U (kcal mol\\S-1\\N)", xis,
              [("U_elec_1D (charge weighted)", u_rel, u_rel_sem),
               ("U_point (q_total at the COM)", up_rel, up_rel_sem)],
              notes=["U_elec_1D = sum_i q_i psi_env(z_i): a mean-field energy, "
                     "NOT a reversible work or a PMF component",
                     f"psi_env: {'symmetrized' if args.use_symmetrized_psi else 'raw (unsymmetrized)'}, "
                     f"neutralization = {args.neutralize}",
                     f"referenced to the mean of windows with xi >= "
                     f"{args.bulk_min} nm",
                     "SEM from block-wise recomputation of rho, psi and U"])

    def collect(prefix):
        keys = [k for k in series_keys(records) if k.startswith(prefix)]
        columns = []
        for key in keys:
            means = np.array([r["series"].get(key, (np.nan, np.nan))[0]
                              for r in records])
            sems = np.array([r["series"].get(key, (np.nan, np.nan))[1]
                             for r in records])
            columns.append((key, means, sems))
        return columns

    paths["hbond"] = f"{out}_hbond.xvg"
    write_xvg(paths["hbond"], "Peptide hydrogen bonds by acceptor family",
              "N\\shb\\N", xis, collect("hb_"),
              notes=["both donation directions are counted: _pepdon = peptide "
                     "donates, _pepacc = the family donates to the peptide",
                     "SUBSETS OVERLAP: lipid = every membrane oxygen; "
                     "phosphate and carbonyl are subsets of lipid. Do not add.",
                     "acceptors follow the chemical rule: O and S always, N "
                     "only without a bonded hydrogen"])

    paths["coordination"] = f"{out}_coordination.xvg"
    write_xvg(paths["coordination"],
              "Cationic side-chain coordination to lipid phosphate",
              "occupancy / count", xis, collect("coord_"),
              notes=["bidentate = two distinct nitrogens contacting two "
                     "distinct oxygens of ONE phosphorus",
                     "per-residue entries are occupancies (fraction of "
                     "frames); coord_total_* entries are residue counts",
                     "LYS has a single NZ and cannot chelate, so no "
                     "LYS bidentate column exists"])

    # Densities and ratios go to SEPARATE files: one axis label cannot honestly
    # describe both nm^-2 and a dimensionless quantity, and a reader plotting
    # the old combined file would have compared numbers three orders of
    # magnitude apart under a single unit.
    paths["ion_density"] = f"{out}_ion_density.xvg"
    write_xvg(paths["ion_density"], "Interfacial counterion surface density",
              "density (nm\\S-2\\N)", xis, collect("ion_"),
              notes=[f"interfacial means |z - z_membrane| <= {args.ion_slab} nm",
                     f"near: lateral r <= {args.near_radius} nm; far: r > "
                     f"{args.far_radius} nm",
                     "counts divided by the corresponding lateral area"])

    paths["ion_ratio"] = f"{out}_ion_ratio.xvg"
    write_xvg(paths["ion_ratio"], "Counterion near/far density ratio",
              "x\\snear\\N / x\\sfar\\N (dimensionless)", xis,
              collect("ionratio_"),
              notes=["RATIO OF MEANS, not the mean of per-frame ratios: every "
                     "frame contributes to both averages, including frames "
                     "with a zero far-field count",
                     "Na is the anionic membrane's counterion; its release is "
                     "the classical polyelectrolyte entropy term",
                     "Cl is the +6 peptide's own counterion; its release is "
                     "the peptide-side half of the same exchange",
                     "< 1 means the species is displaced from the near field"])

    paths["demix"] = f"{out}_demix.xvg"
    write_xvg(paths["demix"], "Lipid mole-fraction enrichment near the peptide",
              "x\\snear\\N / x\\sfar\\N", xis, collect("demix_"),
              notes=["MOLE FRACTION, not number density: a uniform excluded-"
                     "volume depletion of every species gives exactly 1.0",
                     "ratio of AVERAGED mole fractions, not the average of "
                     "per-frame ratios; demixvalid_* counts are in "
                     "_windows.tsv and _summary.dat, not this plot file",
                     "_all spans both leaflets; _prox is restricted to the "
                     "leaflet the peptide approaches and is the sensitive one",
                     "lipids are counted once per residue, so cardiolipin's "
                     "two phosphorus atoms do not double count"])

    paths["conformation"] = f"{out}_conformation.xvg"
    write_xvg(paths["conformation"], "Backbone alpha-basin occupancy",
              "fraction", xis, collect("alpha_"),
              notes=["phi in [-160, -20] and psi in [-120, 50] degrees",
                     "this is a phi/psi basin occupancy, NOT DSSP: DSSP "
                     "reports coil almost always for a 9-mer"])

    paths["rho"] = f"{out}_rho_env.dat"
    write_grid(paths["rho"], "environment charge density (e nm^-3) vs the "
               f"membrane COM; neutralization = {args.neutralize}",
               z_centres, records, "rho")
    paths["psi_raw"] = f"{out}_psi_env_raw.dat"
    write_grid(paths["psi_raw"], "environment electrostatic potential (V), "
               "UNSYMMETRIZED, referenced to the outer grid region",
               z_centres, records, "psi_raw")
    paths["psi_sym"] = f"{out}_psi_env_sym.dat"
    write_grid(paths["psi_sym"], "environment electrostatic potential (V), "
               "symmetrized, referenced to the outer grid region",
               z_centres, records, "psi_sym")

    paths["windows"] = f"{out}_windows.tsv"
    write_window_table(paths["windows"], records, u_rel, u_rel_sem, up_rel,
                       up_rel_sem, args.bulk_min)

    # --- summary ----------------------------------------------------------
    deepest = min(records, key=lambda r: abs(r["xi"]))
    water_total = np.array([r["series"]["hb_water_total"][0] for r in records])
    water_sem = np.array([r["series"]["hb_water_total"][1] for r in records])
    phos_total = np.array([r["series"]["hb_phosphate_total"][0]
                           for r in records])
    phos_sem = np.array([r["series"]["hb_phosphate_total"][1] for r in records])
    # Use the DIRECTLY BLOCKED difference, which carries the covariance
    # between the two series. Fall back to the independence estimate only if a
    # window predates the paired series, and mark it so by leaving NaN, which
    # crossover_points now rejects rather than treating as zero error.
    delta = np.array([r["series"]["hb_water_minus_phosphate"][0]
                      for r in records])
    delta_sem = np.array([r["series"]["hb_water_minus_phosphate"][1]
                          for r in records])
    _ = (water_total, phos_total, water_sem, phos_sem)  # kept for the summary
    crossings = crossover_points(xis, delta, delta_sem, args.crossover_lo,
                                 args.crossover_hi, args.crossover_nsigma)

    # --- paired block estimates for the two derived electrostatic numbers ---
    # BOTH the window and its bulk reference are re-formed inside every block.
    # Holding the bulk reference fixed, as rev2 did, removes the only source of
    # variation that the deepest window's own blocks did not already share and
    # collapsed the reported error to zero. Block b of one window and block b of
    # another are independent trajectories; pairing them by index is a
    # resampling convention, not a claim that they are correlated in time.
    j = records.index(deepest)
    diff_sem = float("nan")
    efficiency_sem = float("nan")
    efficiency_valid = 0
    shapes = {np.shape(r["u_blocks"]) for r in records}
    if len(shapes) == 1 and next(iter(shapes))[0] >= 2:
        u_blocks = np.array([r["u_blocks"] for r in records]) * conv
        up_blocks = np.array([r["u_point_blocks"] for r in records]) * conv
        u_bulk_blocks = u_blocks[mask].mean(axis=0)
        up_bulk_blocks = up_blocks[mask].mean(axis=0)
        u_rel_blocks = u_blocks[j] - u_bulk_blocks
        up_rel_blocks = up_blocks[j] - up_bulk_blocks
        n_blocks = int(u_rel_blocks.size)
        diff_sem = block_sem(u_rel_blocks - up_rel_blocks, min_valid=n_blocks)
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio_blocks = np.where(np.abs(up_rel_blocks) > 1e-12,
                                    u_rel_blocks / up_rel_blocks, np.nan)
        efficiency_valid = count_valid_blocks(ratio_blocks)
        efficiency_sem = block_sem(ratio_blocks, min_valid=n_blocks)

    paths["summary"] = f"{out}_summary.dat"
    with open(paths["summary"], "w", encoding="utf-8") as fh:
        fh.write(f"# {ANALYSIS_REVISION}: {len(records)} windows, peptide net "
                 f"charge {records[0]['q_total']:+.2f} e\n")
        fh.write("# U_elec_1D is a mean-field 1D electrostatic coupling "
                 "energy, NOT a reversible work or a PMF component.\n")
        fh.write(f"# psi_env is {'symmetrized' if args.use_symmetrized_psi else 'raw (unsymmetrized)'}; "
                 f"neutralization = {args.neutralize}.\n")
        fh.write(f"# Bulk reference: {int(np.count_nonzero(mask))} windows with "
                 f"xi >= {args.bulk_min} nm.\n")
        fh.write(f"bulk_windows                    "
                 f"{int(np.count_nonzero(mask))}\n")
        fh.write(f"deepest_window_xi_nm            {deepest['xi']:+.4f}\n")
        fh.write(f"env_net_charge_raw_e            "
                 f"{np.mean([r['env_charge_raw'] for r in records]):+.5f}"
                 "   # atomic sum before any background\n")
        fh.write(f"env_net_charge_raw_max_abs_e    "
                 f"{max(r['env_charge_raw_max_abs'] for r in records):.5f}\n")
        expectation = {
            "counterions": "MUST be ~0: the peptide and its counterions were "
                           "removed together as a neutral unit",
            "jellium": "MUST be ~0: a uniform background was subtracted over "
                       "the occupied slab (the RAW charge is non-zero by "
                       "design)",
            "none": "EXPECTED to equal the negated peptide charge: no "
                    "neutralization was applied, so psi_env diverges and this "
                    "run is a diagnostic, NOT a valid potential",
        }[args.neutralize]
        fh.write(f"env_net_charge_achieved_e       "
                 f"{np.mean([r['env_charge_achieved'] for r in records]):+.5f}"
                 f"   # {expectation}\n")
        if args.neutralize == "none":
            fh.write("# *** --neutralize none: every electrostatic quantity in "
                     "this file is diagnostic only. Do not tabulate it.\n")
        fh.write(f"U_elec_1D_rel_kcal              {u_rel[j]:+.3f} +/- "
                 f"{u_rel_sem[j]:.3f}\n")
        fh.write(f"U_point_rel_kcal                {up_rel[j]:+.3f} +/- "
                 f"{up_rel_sem[j]:.3f}\n")
        fh.write(f"U_minus_U_point_kcal            "
                 f"{u_rel[j] - up_rel[j]:+.3f}   # offset free\n")
        fh.write(f"U_minus_U_point_sem_kcal        {diff_sem:.3f}"
                 "   # paired blocks, bulk reference re-formed per block\n")
        if abs(up_rel[j]) > 1e-12:
            ratio = u_rel[j] / up_rel[j]
            fh.write(f"coupling_efficiency             {ratio:.3f} +/- "
                     f"{efficiency_sem:.3f}   # U_elec_1D / U_point, paired "
                     "blocks\n")
            fh.write(f"coupling_efficiency_valid_blocks{efficiency_valid:>8d}"
                     f" of {args.nblocks}"
                     "   # a NaN error means not every block was defined\n")
        if crossings:
            for x0, sigma in crossings:
                fh.write(f"water_phosphate_crossover_nm    {x0:+.3f} +/- "
                         f"{sigma:.3f}\n")
            if len(crossings) > 1:
                fh.write(f"# *** {len(crossings)} statistically resolved "
                         "crossings in the search window: the handoff is not a "
                         "single point here. Inspect before quoting.\n")
        else:
            fh.write(f"# no statistically resolved water/phosphate crossing in "
                     f"[{args.crossover_lo}, {args.crossover_hi}] nm at "
                     f"{args.crossover_nsigma} sigma\n")
        for key in series_keys(records):
            bulk_values = [r["series"][key][0] for r, m in zip(records, mask)
                           if m and key in r["series"]]
            fh.write(f"{key + '_bulk':<32s}{finite_mean(bulk_values):+.4f}\n")
            fh.write(f"{key + '_deepest':<32s}"
                     f"{deepest['series'].get(key, (np.nan,))[0]:+.4f}\n")

    paths["metadata"] = f"{out}_metadata.json"
    with open(paths["metadata"], "w", encoding="utf-8") as fh:
        json.dump(build_metadata(args, records, argv, edges, paths, n_outer),
                  fh, indent=2, sort_keys=True, ensure_ascii=False)
        fh.write("\n")

    print(f"\nwrote {len(paths)} files with prefix '{out}' "
          f"({len(records)} windows)")
    print(f"  at xi = {deepest['xi']:+.3f} nm relative to bulk: "
          f"U_elec_1D {u_rel[j]:+.1f} vs U_point {up_rel[j]:+.1f} kcal/mol")


if __name__ == "__main__":
    main()
