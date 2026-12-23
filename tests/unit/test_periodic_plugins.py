"""Boundary-invariance and frame-local periodic-geometry regression tests."""

from __future__ import annotations

from types import SimpleNamespace
import unittest

import numpy as np

from a1_analysis.engine import _frame_context
from a1_analysis.errors import GeometryError
from a1_analysis.models import AnalysisConfig, WindowSpec
from a1_analysis.plugins.base import FrameContext, WindowResources
from a1_analysis.plugins.demixing import DemixingPlugin
from a1_analysis.plugins.ions import IonPlugin


class _Group:
    def __init__(self, positions):
        self.positions = np.asarray(positions, dtype=float)
        self.n_atoms = int(self.positions.shape[0])


def _frame(peptide_com, box=(100.0, 100.0, 120.0)) -> FrameContext:
    lx, ly, lz = map(float, box)
    peptide_com = np.asarray(peptide_com, dtype=float)
    return FrameContext(
        ordinal=0, frame_index=0, time_ns=0.0,
        box=np.asarray([lx, ly, lz, 90.0, 90.0, 90.0]),
        lx=lx, ly=ly, lz=lz, area_nm2=lx * ly / 100.0,
        lateral_half_box_nm=min(lx, ly) / 20.0,
        peptide_positions=peptide_com[None, :], peptide_com=peptide_com,
        membrane_z=60.0, xi_nm=(peptide_com[2] - 60.0) / 10.0)


def _translate_xy(positions, shift, lengths=(100.0, 100.0)):
    translated = np.array(positions, copy=True, dtype=float)
    translated[:, :2] = np.mod(
        translated[:, :2] + np.asarray(shift), np.asarray(lengths))
    return translated


class TestPeriodicPluginInvariance(unittest.TestCase):
    def setUp(self):
        self.config = AnalysisConfig(
            peptide="protein", out="unused", near_radius=1.0,
            far_radius=3.0, ion_slab=2.5, proximal_sign=1)
        self.central_com = np.array([50.0, 50.0, 60.0])
        self.shift = np.array([-49.0, -49.0])
        self.corner_com = self.central_com.copy()
        self.corner_com[:2] = np.mod(
            self.corner_com[:2] + self.shift, 100.0)

    def _sample_ions(self, cations, anions, peptide_com):
        groups = {"cations": _Group(cations), "anions": _Group(anions)}
        resources = SimpleNamespace(
            config=self.config, frame_indices=np.arange(1),
            select=lambda key, _expression: groups[key])
        plugin = IonPlugin()
        plugin.prepare(resources)
        plugin.sample(_frame(peptide_com))
        return plugin.values

    def test_ion_near_far_densities_do_not_change_at_xy_corner(self):
        cations = np.array([
            [55.0, 50.0, 60.0],  # near
            [75.0, 50.0, 60.0],  # excluded annulus
            [90.0, 50.0, 60.0],  # far across x after translation
            [50.0, 10.0, 60.0],  # far across y after translation
        ])
        anions = np.array([
            [49.0, 54.0, 60.0],  # near
            [10.0, 50.0, 60.0],  # far
            [55.0, 50.0, 95.0],  # outside membrane slab
        ])
        central = self._sample_ions(cations, anions, self.central_com)
        corner = self._sample_ions(
            _translate_xy(cations, self.shift),
            _translate_xy(anions, self.shift), self.corner_com)
        self.assertEqual(set(central), set(corner))
        for key in central:
            np.testing.assert_allclose(corner[key], central[key])

    def _sample_demixing(self, positions, peptide_com):
        plugin = DemixingPlugin()
        plugin.resources = SimpleNamespace(config=self.config)
        plugin.lipid_reference = {"POPG": _Group(positions)}
        plugin.counts = {
            region: {"POPG": np.zeros(1, dtype=float)}
            for region in ("near", "far", "near_prox", "far_prox")}
        plugin.sample(_frame(peptide_com))
        return {name: values["POPG"].copy()
                for name, values in plugin.counts.items()}

    def test_lipid_near_far_counts_do_not_change_at_xy_corner(self):
        lipids = np.array([
            [55.0, 50.0, 70.0],  # proximal near
            [90.0, 50.0, 70.0],  # proximal far
            [50.0, 10.0, 40.0],  # distal far
        ])
        central = self._sample_demixing(lipids, self.central_com)
        corner = self._sample_demixing(
            _translate_xy(lipids, self.shift), self.corner_com)
        for key in central:
            np.testing.assert_array_equal(corner[key], central[key])


class _Trajectory:
    def __init__(self, universe, boxes):
        self.universe = universe
        self.boxes = [np.asarray(box, dtype=float) for box in boxes]
        self.ts = SimpleNamespace(time=0.0)

    def __getitem__(self, index):
        self.universe.dimensions = self.boxes[int(index)].copy()
        self.ts.time = 1000.0 * int(index)
        return self.ts


class _Peptide:
    masses = np.ones(2, dtype=float)

    def unwrap(self, compound, inplace):
        if compound != "fragments" or inplace:
            raise AssertionError("unexpected unwrap contract")
        return np.asarray([[10.0, 10.0, 60.0], [12.0, 10.0, 60.0]])


class _Membrane:
    @staticmethod
    def center_of_mass():
        return np.asarray([50.0, 50.0, 50.0])


def _resources(boxes, selected):
    universe = SimpleNamespace(dimensions=np.asarray(boxes[0], dtype=float))
    universe.trajectory = _Trajectory(universe, boxes)
    return WindowResources(
        universe=universe,
        config=AnalysisConfig(peptide="protein", out="unused"),
        window=WindowSpec("topol.tpr", "traj.xtc", "probe"),
        peptide=_Peptide(), membrane=_Membrane(),
        frame_indices=np.arange(len(boxes)),
        selected_analyses=frozenset(selected))


class TestFrameLocalGeometryGuard(unittest.TestCase):
    def test_npt_box_shrinkage_is_checked_on_every_frame(self):
        boxes = [
            [100.0, 100.0, 120.0, 90.0, 90.0, 90.0],
            [50.0, 100.0, 120.0, 90.0, 90.0, 90.0],
        ]
        resources = _resources(boxes, {"ions"})
        self.assertEqual(_frame_context(resources, 0, 0).lateral_half_box_nm, 5.0)
        with self.assertRaisesRegex(
                GeometryError,
                r"\[probe\] frame 1: --far-radius=3 nm.*limit 2.5 nm"):
            _frame_context(resources, 1, 1)

    def test_unselected_radius_options_do_not_block_other_features(self):
        boxes = [[50.0, 100.0, 120.0, 90.0, 90.0, 90.0]]
        frame = _frame_context(_resources(boxes, {"conformation"}), 0, 0)
        self.assertEqual(frame.lateral_half_box_nm, 2.5)

    def test_desolvation_fixed_and_adaptive_radii_use_shared_guard(self):
        boxes = [[20.0, 100.0, 120.0, 90.0, 90.0, 90.0]]
        with self.assertRaises(GeometryError) as caught:
            _frame_context(_resources(boxes, {"desolvation"}), 0, 0)
        message = str(caught.exception)
        self.assertIn("--radius=1.5 nm", message)
        self.assertIn("--adaptive-radius=1 nm", message)
        self.assertIn("limit 1 nm", message)


if __name__ == "__main__":
    unittest.main()
