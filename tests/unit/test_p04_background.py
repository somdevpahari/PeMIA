"""Analytic controls for full-window and blockwise charge neutralization."""

import json
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from pemia.electrostatics import POISSON_V, neutralizing_background
from pemia.models import AnalysisConfig, WindowSpec
from pemia.plugins.base import FrameContext, WindowResources
from pemia.plugins.electrostatics import ElectrostaticsPlugin


class BackgroundDensityTests(unittest.TestCase):
    def test_constant_area_matches_original_uniform_background(self):
        rho = np.array([0.0, 0.05, -0.01, 0.0])
        result = neutralizing_background(
            rho, 0.5, "jellium", 2.0, 100.0, [False, True, True, False])
        np.testing.assert_allclose(result, [0, 0.03, -0.03, 0], atol=1e-15)
        np.testing.assert_array_equal(rho, [0, 0.05, -0.01, 0])

    def test_varying_area_eliminates_one_twenty_fourth_residual(self):
        # Each frame has one charge in a 1 nm slab. The old correction
        # using mean charge and mean area would leave +1/24 e.
        density = (1 / 80 + 1 / 120) / 2
        self.assertAlmostEqual(density * 100 - 1, 1 / 24)
        result = neutralizing_background(
            [0, density, 0], 1.0, "jellium", 1.0, 100.0, [False, True, False])
        self.assertAlmostEqual(result.sum() * 100, 0.0, delta=1e-14)

    def test_mean_charge_zero_can_have_nonzero_integral(self):
        rho = [1 / 160, 0.0, -1 / 240]
        result = neutralizing_background(
            rho, 1.0, "jellium", 0.0, 100.0, [True, False, True])
        np.testing.assert_allclose(result, [1 / 192, 0, -1 / 192], atol=1e-15)

    def test_unoccupied_density_rejected(self):
        with self.assertRaises(ValueError):
            neutralizing_background([1, 2, 0], 1, "jellium", 3, 1, [1, 0, 0])

    def test_nonfinite_density_or_geometry_rejected(self):
        for charge, area, dz in [(np.nan, 1, 1), (1, np.inf, 1), (1, 1, np.nan)]:
            with self.assertRaises(ValueError, msg=f"q={charge}, area={area}, dz={dz}"):
                neutralizing_background([0, charge, 0], dz, "jellium", 1, area, [0, 1, 0])

    def test_missing_support_rejected(self):
        with self.assertRaises(ValueError):
            neutralizing_background([0, 0, 0], 1, "jellium", 0, 1, [0, 0, 0])


class _Atoms:
    """Only the atom-group operations used by the streaming plugin."""

    def __init__(self, charges, positions, indices):
        self._q, self._xyz, self.indices = charges, positions, indices
        self.n_atoms = len(indices)

    def __getitem__(self, selection):
        return _Atoms(self._q, self._xyz, self.indices[selection])

    def __sub__(self, other):
        return self[~np.isin(self.indices, other.indices)]

    @property
    def positions(self):
        return self._xyz[self.indices]

    @property
    def charges(self):
        return self._q[self.indices]

    def unwrap(self, **kwargs):
        return self.positions


def _run(mode, areas, layers, *, neutral_site=False):
    """Six 1 nm bins centred at -2.5 to 2.5 nm. The peptide is at -0.5 nm."""
    if mode == "counterions":
        # Peptide, nearest anion, mobile positive and remaining negative ion.
        charges = [1, -1, 1, -1]
        z = [-5, -4, 5, 15]
        mobile = 2
    else:
        charges, z, mobile = [-1, 1], [-5, 5], 1
        if neutral_site:
            charges.append(0)
            z.append(15)
    xyz = np.zeros((len(charges), 3))
    xyz[:, 2] = z
    atoms = _Atoms(np.asarray(charges, float), xyz, np.arange(len(charges)))
    universe = SimpleNamespace(atoms=atoms, select_atoms=lambda _: atoms[[1, 3]]
                               if mode == "counterions" else atoms[[1]])
    config = AnalysisConfig(peptide="protein", out="unused", nblocks=2,
                            neutralize=mode, electrostatics_zmax=3.0,
                            electrostatics_zbin=1.0, psi_ref_margin=1.0)
    plugin = ElectrostaticsPlugin()
    plugin.prepare(WindowResources(
        universe, config, WindowSpec(None, None, "probe"), atoms[[0]], None,
        np.arange(len(areas)), frozenset({"electrostatics"})))
    with patch("pemia.plugins.electrostatics.distance_array",
               return_value=np.array([[1.0], [20.0]])):
        for i, (area, layer) in enumerate(zip(areas, layers)):
            xyz[mobile, 2] = 10.0 * layer
            length = 10 * np.sqrt(area)
            plugin.sample(FrameContext(
                ordinal=i, frame_index=i, time_ns=float(i),
                box=np.array([length, length, 60, 90, 90, 90]),
                lx=length, ly=length, lz=60, area_nm2=area,
                lateral_half_box_nm=length / 20, membrane_z=0, xi_nm=-0.5,
                peptide_positions=xyz[:1], peptide_com=xyz[0]))
    return plugin.finalize()


def _potential(rho):
    # Independent matrix form of two rectangular integrations, dz = 1 nm.
    i = np.arange(len(rho))
    potential = -POISSON_V * (np.maximum(1 + i[:, None] - i, 0) @ rho)
    return potential - (potential[0] + potential[-1]) / 2


class BackgroundStreamingTests(unittest.TestCase):
    def test_constant_area_disjoint_blocks_have_zero_couplings(self):
        # Each block is individually uniform over its one occupied slab.
        result = _run("jellium", [100] * 4, [-0.5, -0.5, 0.5, 0.5])
        np.testing.assert_allclose(result.profiles["rho_env_e_nm3"], 0, atol=1e-15)
        for name in ("uelec_1d_eV", "uelec_point_eV"):
            np.testing.assert_allclose(result.blocks[name], 0, atol=1e-14)

    def test_varying_area_preserves_interlayer_contrast(self):
        # Correcting each instantaneous one-bin profile would erase this signal.
        result = _run("jellium", [80, 120] * 2, [-0.5, 0.5] * 2)
        rho = [0, 0, 1 / 960, -1 / 960, 0, 0]
        np.testing.assert_allclose(result.profiles["rho_env_e_nm3"], rho, atol=1e-15)
        expected = _potential(rho)
        np.testing.assert_allclose(result.profiles["psi_env_raw_V"], expected, atol=1e-14)
        for name in ("uelec_1d_eV", "uelec_point_eV"):
            np.testing.assert_allclose(result.blocks[name], [-expected[2]] * 2, atol=1e-14)

    def test_zero_net_bin_still_counts_as_occupied(self):
        result = _run("jellium", [80, 120] * 2, [-0.5] * 4, neutral_site=True)
        expected = [0, 0, 1 / 192, 0, -1 / 192, 0]
        np.testing.assert_allclose(result.profiles["rho_env_e_nm3"], expected, atol=1e-15)

    def test_full_and_block_audit_for_changing_support_and_area(self):
        result = _run("jellium", [80, 120, 60, 140], [-0.5, 0.5, -1.5, -1.5])
        diagnostics = json.loads(json.dumps(result.diagnostics, allow_nan=False))
        self.assertAlmostEqual(diagnostics["environment_charge_achieved_e"], 0, delta=1e-14)
        self.assertEqual(diagnostics["environment_charge_raw_mean_e"], 1.0)
        audit = diagnostics["jellium"]
        self.assertEqual(audit["convention"], "mean_density_on_occupied_bins")
        self.assertEqual([block["block"] for block in audit["blocks"]], [0, 1])
        records = [audit["full"], *audit["blocks"]]
        self.assertEqual([r["occupied_bins"] for r in records], [3, 2, 1])
        self.assertEqual([r["frames"] for r in records], [4, 2, 2])
        for record, charge in zip(records, [(25 / 24 + 25 / 21) / 2, 25 / 24, 25 / 21]):
            self.assertAlmostEqual(record["integrated_before_e"], charge)
            self.assertAlmostEqual(record["residual_e"], 0, delta=1e-14)

    def test_each_block_uses_its_own_mean_area(self):
        result = _run("jellium", [80, 80, 120, 120], [-0.5, 0.5] * 2)
        self.assertIn("jellium", result.diagnostics)
        audit = result.diagnostics["jellium"]
        self.assertAlmostEqual(audit["full"]["integrated_before_e"], 25 / 24)
        for block, area in zip(audit["blocks"], [80, 120]):
            self.assertEqual(block["mean_area_nm2"], area)
            self.assertAlmostEqual(block["integrated_before_e"], 1.0)
            self.assertAlmostEqual(block["residual_e"], 0.0, delta=1e-14)

    def test_uneven_blocks_are_weighted_by_frames_in_full_profile(self):
        result = _run("jellium", [100] * 5, [-0.5] * 3 + [0.5] * 2)
        np.testing.assert_allclose(result.profiles["rho_env_e_nm3"],
                                   [0, 0, 0.001, -0.001, 0, 0], atol=1e-15)
        np.testing.assert_allclose(result.blocks["uelec_1d_eV"], 0, atol=1e-14)

    def test_none_retains_nonzero_profile(self):
        result = _run("none", [80, 120] * 2, [-0.5] * 4)
        np.testing.assert_allclose(result.profiles["rho_env_e_nm3"],
                                   [0, 0, 1 / 96, 0, 0, 0], atol=1e-15)
        self.assertAlmostEqual(result.diagnostics["environment_charge_achieved_e"], 25 / 24)
        self.assertNotIn("jellium", result.diagnostics)

    def test_counterions_retains_neutral_dipole(self):
        result = _run("counterions", [80, 120] * 2, [0.5] * 4)
        rho = [0, 0, 0, 1 / 96, -1 / 96, 0]
        np.testing.assert_allclose(result.profiles["rho_env_e_nm3"], rho, atol=1e-15)
        expected = _potential(rho)
        np.testing.assert_allclose(result.profiles["psi_env_raw_V"], expected, atol=1e-14)
        for name in ("uelec_1d_eV", "uelec_point_eV"):
            np.testing.assert_allclose(result.blocks[name], [expected[2]] * 2, atol=1e-14)
        self.assertNotIn("jellium", result.diagnostics)


if __name__ == "__main__":
    unittest.main()
