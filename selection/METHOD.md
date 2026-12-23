# Structure selection for the PeMIA umbrella series

## Input contract

Every row of `windows.csv` is one PeMIA label joined by system and label to the archived mean structural depth. The nominal coordinate was checked against the WHAM pair list on the positive analysis axis. Distances denoted `p_0.1` in these folders refer to the guard at nominal −0.1 nm on this axis. The nominal core is `w001`. A mean depth closer to zero does not change the assignment. Each window is clustered separately, including the guard. The input is the processed full-system `*_last40ns_rezeroed_noPBC.xtc` and its own `*_wham.tpr`. A longer trajectory must first be prepared in the same way as the original analysis.

The script requires 4,001 samples on the 0 to 40,000 ps grid with spacing 10 ps (tolerance 0.02 ps). Native step numbers can differ from the reset times. It checks the nine-residue sequence, including DIPH or BIF at site 8, atom counts, membrane species, orthorhombic box, finite coordinates, peptide connectivity and covalent backbone distances. The measured depth is the whole-peptide minus membrane mass-center z coordinate. Its mean must match the original PeMIA value within 0.0001 nm. This cross-check is specific to these exact files. It cannot establish bitwise identity of every input atom.

## Distance

Use N, CA and C for residues 1 through 9, with equal atom weight. MDAnalysis unwraps the peptide with its topology bonds and orthorhombic unit cell. For each configuration, subtract the 27-atom geometric center. This removes translation including depth. Depth is retained in the assignments file. The box z axis is the membrane normal. Tilt and backbone bending remain part of the distance, while arbitrary azimuthal rotation about z is removed. No fitted or translated coordinates are exported.

For centered coordinate matrices $A$ and $B$ with $m=27$ rows, minimize the root mean square displacement over rotations about the z axis. Define

$$
u=\sum_i (A_{ix}B_{ix}+A_{iy}B_{iy}),\qquad
v=\sum_i (A_{ix}B_{iy}-A_{iy}B_{ix}),\qquad
w=\sum_i A_{iz}B_{iz}.
$$

The maximum of $u\cos\theta+v\sin\theta$ is $\sqrt{u^2+v^2}$. Expanding the squared distance therefore gives the following study-specific formula.

$$
d(A,B)=\sqrt{\max\left(0,\frac{\|A\|_F^2+\|B\|_F^2-2(w+\sqrt{u^2+v^2})}{m}\right)}.
$$

The calculation uses nm and float64 arithmetic, with float32 storage of the final distance matrix. Distances below $10^{-7}$ nm are treated as numerical zero. Tests compare this expression with an independent planar singular-value decomposition. This metric describes peptide backbone conformation and orientation. It cannot classify hydration, lipid defects or side-chain rotamers independently.

## Deterministic alternating k-medoids

Choose the frame with minimum summed distances to all frames. Seed each subsequent medoid with the frame farthest from its nearest selected medoid. Stop seeding if all remaining distances vanish. Assign each frame to its nearest medoid. Update each cluster center to the member minimizing the sum of within-cluster distances.

$$
m_j=\arg\min_{i\in C_j}\sum_{h\in C_j} d(i,h),\qquad
p_j=|C_j|/4001 .
$$

Ties use the first minimizing index at initialization, the first center during assignment, and retain the old center in an equal-cost update. A medoid owns its own frame. Stop when medoid indices are unchanged. A 200-iteration limit triggers a failure. Report clusters by decreasing size, using source order for tied populations. Frames in the XTC are chronological. This alternating algorithm finds a local solution. Three representatives per window is an archival choice. The fractions describe the biased trajectory in each separate window and cannot be interpreted as unbiased equilibrium populations.

## Suggested SI wording after successful audit

> We clustered each restrained trajectory independently using the 4,001 frames sampled at 10 ps intervals over its final 40 ns. We calculated pairwise backbone RMSDs over the N, Cα and C atoms of all nine residues after centering the backbone and optimizing rotation about the membrane normal. This procedure retained differences in peptide tilt. We used deterministic alternating k-medoids with a target of three representatives per window. We archived the original full-system frames corresponding to the medoids, together with their time stamps, cluster populations, assignment tables and matching topologies.

Confirm the actual options, final number of windows, number of representatives and repository accession before incorporating this text. Do not use it if the run has not been completed. Cite the deposited software and data and, where helpful, the method references below.

## Method references

- Schubert and Rousseeuw, *Information Systems* **101**, 101804 (2021), [10.1016/j.is.2021.101804](https://doi.org/10.1016/j.is.2021.101804). Background on medoid objectives and alternative optimizers. The alternating update, seeding, axial fit and tie rules above specify this implementation. No claim of using a PAM swap optimization is intended.
- Michaud-Agrawal et al., *J. Comput. Chem.* **32**, 2319–2327 (2011), [10.1002/jcc.21787](https://doi.org/10.1002/jcc.21787). [MDAnalysis 2.9.0 XTC reader](https://docs.mdanalysis.org/2.9.0/documentation_pages/lib/formats/libmdaxdr.html).
- Soares et al., *J. Chem. Inf. Model.* **63**, 3227–3229 (2023), [10.1021/acs.jcim.3c00599](https://doi.org/10.1021/acs.jcim.3c00599). The data-sharing guidance allows clustered structures for very large trajectories and does not prescribe the metric or the number of centers.
