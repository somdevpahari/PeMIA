"""Exercise every analysis alias member on paired artificial data in three clean processes."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples"))
from make_demo import make_demo

VERSIONS = ("1.4.0", "1.3.3", "1.1.0")
EXPECTED = {"desolvation", "hbonds-water", "hbonds", "electrostatics", "coordination",
            "ions", "demixing", "conformation", "diffusion-pacf", "diffusion-vacf"}


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class TestDemo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.work = make_demo(Path(tmp.name) / "panel")
        cls.data, cls.metadata = {}, {}
        for version in VERSIONS:
            base = ROOT if version == "1.4.0" else ROOT / "production" / version
            env = dict(os.environ, PYTHONPATH=str(base / "src"), MPLBACKEND="Agg")
            args = [sys.executable, "-m", "a1_analysis", "run", "-l", "windows.txt",
                    "--pullx-list", "pullx.txt", "-o", version, "--peptide", "segid PEP",
                    "--analyses", "everything", "--nblocks", "2", "--max-lag-ps", "1",
                    "--pacf-cutoff", "0.01", "--workers", "1"]
            proc = subprocess.run(args, cwd=cls.work, env=env, capture_output=True,
                                  text=True, timeout=180)
            if proc.returncode:
                raise RuntimeError(proc.stdout + proc.stderr)
            cls.data[version] = rows(cls.work / f"{version}_windows.tsv")
            cls.metadata[version] = json.loads((cls.work / f"{version}_metadata.json").read_text())

    def test_versions_and_registry(self):
        ids = json.loads((ROOT / "validation/source_ids.json").read_text())
        for v, meta in self.metadata.items():
            self.assertEqual(meta["suite_version"], v)
            self.assertEqual(meta["source_tree_sha256"], ids[v])
            self.assertEqual(meta["failures"], [])
            self.assertEqual(set(meta["resolved_analyses"]), EXPECTED)
            self.assertEqual(meta["electrostatic_bulk_reference"]["bulk_window_count"], 1)
            self.assertEqual(meta["central_electrostatic_diagnostics"]["central_label"], "surface")

    def test_frame_and_sample_identity(self):
        for data in self.data.values():
            self.assertEqual([row["label"] for row in data], ["surface", "bulk"])
            for row in data:
                self.assertEqual(int(row["nframes"]), 8)
                self.assertEqual(int(row["nsamples"]), 35001)
                t, x = np.loadtxt(self.work / (row["label"] + ".xvg")).T
                np.testing.assert_allclose(t[::5000], np.arange(8)*10)
                # Match sparse timestamps. Negative projection reverses the sign.
                self.assertAlmostEqual(-x[::5000].mean(), float(row["xi_measured_nm"]), delta=0.001)

    def test_contacts_and_conformation(self):
        for data in self.data.values():
            for row, expected in zip(data, (1, 0)):
                for field in ("hb_water_total", "coord_ARG2_bidentate", "coord_total_LYS_mono"):
                    self.assertEqual(float(row[field+"_mean"]), expected)
                self.assertEqual(float(row["alpha_basin_mean"]), 1)
                for partner in ("water", "lipid", "phosphate", "carbonyl"):
                    prefix = "hb_" + partner + "_"
                    self.assertAlmostEqual(float(row[prefix+"total_mean"]),
                                           sum(float(row[prefix+part+"_mean"]) for part in ("pepacc","pepdon")))

    def test_geometry_and_composition(self):
        for data in self.data.values():
            for row in data:
                self.assertAlmostEqual(float(row["deform_thickPP_mean"]), 4, places=5)
                self.assertEqual(float(row["desolv_core_fixed_mean"]), 2)
                self.assertAlmostEqual(float(row["demix_all_POPC_mean"]), 1)
                self.assertAlmostEqual(float(row["demix_prox_POPE_mean"]), 1)
                self.assertAlmostEqual(float(row["ion_interfacial_Na_near_density_nm2_mean"]),
                                       1/(np.pi*1.5**2))
                self.assertAlmostEqual(float(row["ion_interfacial_Na_far_density_nm2_mean"]),
                                       1/(100-np.pi*3**2))

    def test_poisson_by_discrete_kernel(self):
        # Sum the lower triangular kernel directly, independently of the two cumsums.
        for v in VERSIONS:
            rho = np.loadtxt(self.work / f"{v}_rho_env.dat").reshape(2, 200, 2)
            psi = np.loadtxt(self.work / f"{v}_psi_env_raw.dat").reshape(2, 200, 2)
            idx = np.arange(200)
            kernel = np.maximum(0, idx[:, None]-idx[None, :]+1)
            for density, potential in zip(rho, psi):
                z, charge = density.T
                np.testing.assert_allclose(z, potential[:, 0])
                self.assertGreater(np.ptp(charge), 0)
                raw = -(1.602176634e-10/8.8541878128e-12) * 0.1**2 * (kernel @ charge)
                raw -= np.mean(raw[np.abs(z) > 9.5])
                np.testing.assert_allclose(raw, potential[:, 1], atol=1e-10)

    def test_diffusion_blocks_and_units(self):
        for v, data in self.data.items():
            blocks = rows(self.work / f"{v}_diffusion_blocks.tsv")
            self.assertEqual(len(blocks), 4)
            for row in data:
                group = [x for x in blocks if x["label"] == row["label"]]
                self.assertEqual([int(x["n_samples"]) for x in group], [17500, 17501])
                for metric in ("pacf", "vacf"):
                    self.assertTrue(all(x[metric+"_status"]=="ok" for x in group))
                    d = float(row[f"diffusion_{metric}_cm2_s_mean"])
                    self.assertTrue(np.isfinite(d) and d>0)
                    self.assertAlmostEqual(d * 1e5, float(row[f"diffusion_{metric}_nm2_ns_mean"]))

    def test_shared_numerical_columns(self):
        for old in VERSIONS[1:]:
            for new, previous in zip(self.data["1.4.0"], self.data[old]):
                self.assertEqual(set(new), set(previous))
                for key in new:
                    if key in ("elapsed_s", "frames_per_s", "samples_per_s"):
                        continue
                    if key in ("label", "topology", "trajectory", "pullx") or new[key] == previous[key]:
                        self.assertEqual(new[key], previous[key])
                    else:
                        np.testing.assert_allclose(float(new[key]), float(previous[key]),
                                                   atol=1e-10, rtol=1e-7, equal_nan=True,
                                                   err_msg=f"{old}: {key}")

    def test_refuse_overwrite(self):
        with self.assertRaises(FileExistsError):
            make_demo(self.work)


if __name__ == "__main__":
    unittest.main()
