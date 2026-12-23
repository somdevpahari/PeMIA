"""Create a small artificial test system. All coordinates and charges are invented.

The PSF serves as a topology for analysis only. The truncated fragments have
no force field and must never be used to start a molecular simulation.
"""
from pathlib import Path
import argparse
import numpy as np


def topology(path):
    """Write a whitespace-delimited PSF with bonds, charge and mass, in atom order."""
    atoms, xyz, bonds, masses = [], [], [], []

    def site(seg, resid, res, name, q, mass, pos, parent=None):
        i = len(atoms) + 1
        atoms.append(f"{i} {seg} {resid} {res} {name} {name} {q:.6f} {mass:.4f} 0")
        xyz.append(pos)
        masses.append(mass)
        if parent:
            bonds.append((parent, i))
        return i

    previous = None
    for j, res in enumerate(("LYS", "ARG", "LYS")):
        x = 45 + 3.4*j
        n = site("PEP", j+1, res, "N", -0.35, 14, (x, 50, 120), previous)
        site("PEP", j+1, res, "H", 0.35, 1, (x, 51, 120), n)
        ca = site("PEP", j+1, res, "CA", 0, 12, (x+1, 49.4, 120.8), n)
        previous = site("PEP", j+1, res, "C", 0.5, 12, (x+2.2, 50.2, 120.7), ca)
        site("PEP", j+1, res, "O", -0.5, 16, (x+2.2, 51.4, 120.7), previous)
        names = ("NH1", "NH2") if res == "ARG" else ("NZ",)
        for k, name in enumerate(names):
            site("PEP", j+1, res, name, 1/len(names), 14, (x+1+k, 48, 120), ca)
    npep = len(atoms)
    # Equal lipid masses above and below z=100 A. Each phosphate has two oxygens.
    for side in (1, -1):
        for j, (u, v) in enumerate(((0,-5),(-8,0),(8,0),(0,9),(-37,0),(37,0))):
            resid = 10 + j + (6 if side < 0 else 0)
            res = ("POPC", "POPE")[j % 2]
            x, y, z = 50 + u, 50 + v, 100 + 20*side
            p = site("MEM", resid, res, "P", 1, 31, (x, y, z))
            for dx, name in ((-1, "O11"), (1, "O12")):
                site("MEM", resid, res, name, -0.5, 16, (x+dx, y+1, z), p)
            site("MEM", resid, res, "O22", 0, 16, (x, y, z-3*side), p)
    for j, (x, y, z) in enumerate(((45,53,120), (50,50,100), (55,57,98), (51,54,145))):
        o = site("SOL", 30+j, "TIP3", "OH2", -0.8, 16, (x,y,z))
        site("SOL", 30+j, "TIP3", "H1", 0.4, 1, (x+1,y,z), o)
        site("SOL", 30+j, "TIP3", "H2", 0.4, 1, (x,y+1,z), o)
    for j, x in enumerate((48, 88, 51, 86, 52, 53, 54)):
        res, q, mass = ("SOD", 1, 23) if j < 2 else ("CLA", -1, 35)
        site("ION", 40+j, res, res, q, mass, (x, 44+j, 116.5 if j < 2 else 123.5))
    rows = ["PSF NAMD", "", "1 !NTITLE", "REMARKS Artificial PeMIA analysis fixture", "",
            f"{len(atoms)} !NATOM", *atoms, "", f"{len(bonds)} !NBOND: bonds"]
    for start in range(0, len(bonds), 4):
        rows.append(" ".join(str(i) for pair in bonds[start:start+4] for i in pair))
    rows.extend(["", "0 !NTHETA", "", "0 !NPHI", "", "0 !NIMPHI", ""])
    path.write_text("\n".join(rows), encoding="ascii")
    return np.asarray(xyz, dtype=np.float32), npep, masses[:npep]


def make_demo(directory):
    """Write paired lists, two 8-frame trajectories and dense native negative-z series."""
    import MDAnalysis as mda
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    xyz, npep, mass = topology(directory / "demo.psf")
    rng = np.random.default_rng(140)
    u = mda.Universe.empty(len(xyz), trajectory=True)
    traj, pull = [], []
    for label, offset in (("surface", 0), ("bulk", 32)):
        # The two timescales are intentional. Sparse positions sample the dense trace.
        noise = rng.normal(size=35001)
        drift = np.zeros_like(noise)
        for i in range(1, len(drift)):
            drift[i] = 0.96 * drift[i-1] + 0.018 * noise[i]
        with mda.Writer(str(directory / f"{label}.xtc"), n_atoms=len(xyz)) as writer:
            for frame in range(8):
                coords = xyz.copy()
                coords[:npep, 2] += offset + drift[frame*5000]
                u.atoms.positions = coords
                u.dimensions = [100, 100, 200, 90, 90, 90]
                u.trajectory.ts.time = 10.0*frame
                u.trajectory.ts.frame = frame
                writer.write(u.atoms)
        z = np.average(xyz[:npep, 2], weights=mass) - 100.0
        np.savetxt(directory / f"{label}.xvg",
                   np.column_stack((np.arange(len(drift))*0.002, -(z+offset+drift)/10)),
                   fmt=["%.3f","%.9f"], header="artificial time_ps negative_z_nm")
        traj.append(f"demo.psf {label}.xtc {label}")
        pull.append(f"{label}.xvg {label}")
    for name, rows in (("windows", traj), ("pullx", pull)):
        (directory / f"{name}.txt").write_text("\n".join(rows)+"\n")
    return directory


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new output folder, must not already exist")
    print(make_demo(parser.parse_args().directory).resolve())
