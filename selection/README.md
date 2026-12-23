# PeMIA | Representative umbrella structures

This tool selects complete, unmodified simulation frames from the final 40 ns of the PeMIA study. It does no pulling, dynamics, kinetic estimation or WHAM. The frame is representative of peptide backbone geometry within its own restrained window. Lipid, water and ion coordinates travel with the peptide in that frame. Their distributions need separate analysis.

## 1. Prepare a compute session

From the repository root work in `selection/`. Set both PMF_DATA paths below. Use the Python environment recorded in the production metadata. No GPU, GROMACS executable or new installation is needed for clustering if that environment still works.

~~~bash
cd selection
export PY="$(command -v python3)"
"$PY" -c 'import sys,numpy,MDAnalysis; print(sys.version,numpy.__version__,MDAnalysis.__version__)'
"$PY" -B test_cluster.py
"$PY" cluster.py list
~~~

The archived versions are Python 3.10.21, NumPy 1.26.4 and MDAnalysis 2.9.0. If the executable moved, activate the original `mda` environment and use `export PY="$(command -v python3)"`. The script requires Python 3.10 or newer. Confirm the binary XTC test runs without skipping in this environment. The example PDB contains the 27 backbone atoms from the final frame of BIP8 POPC:CHOL w001. Unit tests also use synthetic motions. These tests cannot validate the cluster's actual input files.

## 2. Resolve the two storage volumes

The [original study snapshot](https://github.com/somdevpahari/PeMIA/tree/study-reproducibility-v1/selection) contains the full provenance tables. This checkout retains the order, paths and physical metadata needed by the companion tool. Use the original snapshot to resume jobs started there because each report records the complete input row.

The 931-row [manifest](windows.csv) joins the trajectory metadata to the WHAM working directories. All labels and nominal positions were checked against the WHAM pair lists. The manifest contains 753 TPR/XTC pairs on `home_1` and 178 on `home_2`. Across five systems, 111 entries use separate `tail40_base_shard_rev3_2_0` directories. A recursive search or alphabetical sorting would risk a mismatch. The local environment variable overrides point to the directory ending in `PMF_DATA`. Set both to the mounted locations in your own environment.

~~~bash
# Example locations. Replace both with your actual paths.
export PEMIA_ROOT1=/home_1/PMF_DATA
export PEMIA_ROOT2=/home_2/PMF_DATA
"$PY" cluster.py list --system bip8_popc_chol --window w001
"$PY" cluster.py check --system bip8_popc_chol --window w001
"$PY" cluster.py check
~~~

`check` reads the first XTC header, checks size and readability, compares atom counts, rejects duplicate trajectory inodes and reports aggregate input sizes. It creates no output. A pass leaves TPR content, the rest of the time series and atom ordering for the pilot. A missing mount should be resolved before a full run. A one-window pilot only needs its own mount. See [systems.csv](systems.csv) for all 15 keys.

## 3. Run one core window

Choose a writable project directory separate from the input trees. Check available quota and filesystem space. For a quick estimate add the reported total TPR size to 3/4001 of the XTC total and allow extra space for CSVs, temporary outputs, logs and indexing. Each worker holds one 4001 by 4001 float32 distance array (~61 MiB) plus MDAnalysis, topology and scratch memory. Start with 2 GiB per worker and check your pilot.

~~~bash
export OUT="$HOME/PeMIA_centers_931"
df -h "$HOME"
"$PY" -u cluster.py run --system bip8_popc_chol --window w001 --out "$OUT"
"$PY" cluster.py audit --system bip8_popc_chol --window w001 --out "$OUT"
cat "$OUT/bip8_popc_chol/w001/medoids.csv"
~~~

The archive reports 87,386 atoms and mean signed depth +0.0335687113 nm for this window. Expect 4,001 frames, complete populations summing to 4,001, at most three rows and `AUDIT PASS`. The times of the medoids are determined from the real coordinates. The optional second pilot `--window w023` covers the matched interfacial minimum for this system.

To inspect in VMD or GROMACS, pair `system.tpr` with `representatives.xtc`. The XTC includes every atom in the original order. It contains the selected frames in time order. The largest cluster is the first row of `medoids.csv` and can be any output frame. For a single view use the exact `time_ps` from that row.

~~~bash
# Optional. Requires GROMACS in the current shell.
D="$OUT/bip8_popc_chol/w001"
t=$("$PY" -c 'import csv,sys; print(next(csv.DictReader(open(sys.argv[1])))["time_ps"])' "$D/medoids.csv")
printf 'System\n' | gmx trjconv -s "$D/system.tpr" -f "$D/representatives.xtc" -dump "$t" -o "$HOME/bip8_core_example.gro"
~~~

Use the original XTC/TPR pair for archiving. Some text coordinate formats truncate long residue names or wrap large atom numbers.

## 4. Process the panel and resume safely

Use one of the following modes. Run the full panel on allocated compute resources. Start with two CPU workers if permitted by the allocation. One process reads one trajectory at a time. More simultaneous readers can saturate shared storage.

~~~bash
# Interactive allocation or a normal batch script, Bash
# From the selection directory
set -o pipefail
"$PY" -u cluster.py run --workers 2 --out "$OUT" 2>&1 | tee -a "$HOME/PeMIA_cluster.log"
"$PY" cluster.py audit --out "$OUT"
~~~

To process one system add `--system bip8_popc_chol`. For Slurm, submit `sbatch cluster_array.slurm` from this directory after exporting `PY` and `OUT`. The example requests 0 through 930 with at most two simultaneous tasks. Set your local partition, account, time and memory as needed. Do not launch both modes into the same output at once. Wait until all jobs finish before auditing. For other schedulers invoke `cluster.py run --index N --out "$OUT"` with a zero-based array index.

Each completed window is verified and atomically moved into the output directory. A rerun with the same command skips only completed windows with matching settings, TPR digest, XTC size and modification time, and output hashes. The XTC identity check is a fast check, not a full input hash. If a task was killed, a hidden temporary directory may remain and will be ignored. For changed inputs, options, code, or damaged outputs, use a new destination or move only the affected window aside after checking the log. There is no automatic deletion of completed results. If a job fails, workers continue with other windows and the command returns nonzero.

A complete `audit` verifies all 931 reports and hashes, then writes `all_medoids.csv`. Expect **3,724,931 input frame observations** and at most **2,793 selected frames**. If the full audit fails, treat any old index as stale. A subset audit only reports that subset. To keep the TPRs separately, pass `--no-tpr` consistently to run and audit. The archived XTC still requires the matching topology.

## 5. Output and quality control

| File per system/window | How to interpret it |
|---|---|
| `representatives.xtc` | Chronological, byte-copied complete XTC records. Each is decoded again and compared against its source step, time, box and coordinates. |
| `system.tpr` | Unmodified matching TPR, copied by default. Confirm redistribution rights before sharing. |
| `medoids.csv` | One-based cluster number in descending population order, population, fraction, zero-based input and output indices, time in ps, instantaneous depth and mean, 95th percentile and maximum within-cluster RMSD in nm. |
| `assignments.csv` | Every source frame with its cluster, distance from its medoid, time and signed depth. |
| `report.json` | Input identifiers and metadata, script version hash, software versions, clustering settings, number of iterations, medoid rows, elapsed time and SHA-256 digests. |

Review the most diffuse windows in the index and any very small clusters. Large within-cluster distances can justify additional medoids. No cutoff here demonstrates equilibrium. Use `--k 1` through `--k 10` consistently with a new output root if you choose another target. The default is three. There is no universal required cluster count.

## 6. Optional small inputs for PeMIA tests

The production suite uses a finer pull-coordinate trace that the clustering script does not need. To prepare small **private** fixtures from two example systems, run the following once.

~~~bash
"$PY" make_fixtures.py --out "$HOME/PeMIA_fixtures"
~~~

This copies each matching TPR, the first eight consecutive XTC records (0 through 70 ps) and 35,001 synchronized native pullx samples at 2 fs for `ltx315_pope_popg/w001` and `bip8_popc_chol/w001`. It writes relative input lists and checksums. Use `--system bip8_popc_chol` to select just that fixture. A fresh target is required for each newly extracted system. See [the fixture check](../docs/study.md) to test these files. A short trace is an I/O test, with no kinetic or sampling interpretation.

## 7. Data release

Keep the scripts, both manifests, method notes, reports and assignments with the representative structures. Complete the simulation-input package separately, including preparation files, starting structures, topologies, parameters and run settings. Review embedded paths, proprietary parameters and unpublished data before release. Keep the version used for the audit with its original checksum. The full trajectories should be retained locally in case the editor requests more data.

See [METHOD.md](METHOD.md) for equations, interpretation and draft SI wording.
