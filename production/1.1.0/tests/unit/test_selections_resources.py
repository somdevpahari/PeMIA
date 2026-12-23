import unittest

import numpy as np

from a1_analysis.models import AnalysisConfig, WindowSpec
from a1_analysis.plugins.base import WindowResources
from a1_analysis.selections import polar_acceptors, polar_donor_pairs


class FakeAtom:
    def __init__(self, index, name, mass, charge=0.0):
        self.index = index
        self.name = name
        self.mass = mass
        self.charge = charge
        self.bonded_atoms = []


class TestPolarSelectionRules(unittest.TestCase):
    def setUp(self):
        self.nitrogen = FakeAtom(0, "NZ", 14.0)
        self.hydrogen = FakeAtom(1, "HZ1", 1.0, charge=0.2)
        self.oxygen = FakeAtom(2, "OD1", 16.0)
        self.nitrogen.bonded_atoms = [self.hydrogen]
        self.hydrogen.bonded_atoms = [self.nitrogen]
        self.group = [self.nitrogen, self.hydrogen, self.oxygen]

    def test_xi_rule_keeps_all_topology_bonded_polar_hydrogens(self):
        donors, hydrogens = polar_donor_pairs(self.group, None)
        np.testing.assert_array_equal(donors, [0])
        np.testing.assert_array_equal(hydrogens, [1])
        np.testing.assert_array_equal(
            polar_acceptors(self.group, "chemical", donors), [2])

    def test_rev2_charge_filter_controls_donor_and_nitrogen_acceptor(self):
        donors, hydrogens = polar_donor_pairs(self.group, 0.3)
        self.assertEqual(donors.size, 0)
        self.assertEqual(hydrogens.size, 0)
        np.testing.assert_array_equal(
            polar_acceptors(self.group, "chemical", donors), [0, 2])

    def test_acceptor_fallback_uses_all_bonded_hydrogens(self):
        np.testing.assert_array_equal(
            polar_acceptors(self.group, "chemical"), [2])


class TestSharedWindowResources(unittest.TestCase):
    def test_topology_factory_runs_once(self):
        resources = WindowResources(
            universe=None,
            config=AnalysisConfig(peptide="segid P", out="out"),
            window=WindowSpec("top", "traj", "w0"),
            peptide=None,
            membrane=None,
            frame_indices=np.arange(2),
            selected_analyses=frozenset({"hbonds", "coordination"}),
        )
        calls = []

        def factory():
            calls.append(1)
            return {"owner": 7}

        first = resources.shared("phosphate_groups", factory)
        second = resources.shared("phosphate_groups", factory)
        self.assertIs(first, second)
        self.assertEqual(calls, [1])


if __name__ == "__main__":
    unittest.main()
