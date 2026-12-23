# Release notes for PeMIA 1.4.0

**Status** · Private repository for PeMIA 1.4.0. Somdev Pahari is the software author. See the [MIT license](../LICENSE) and [citation metadata](../CITATION.cff).

## What changes for users

The root project is installable directly. One checkout also holds both preserved study versions. The wheel in `dist/` was rebuilt for this private package with the MIT license, author metadata and updated README. Its checksum therefore differs from the previous wheel. The 1.4.0 numerical source matches the supplied source archive and original wheel. The differences from 1.3.3 in the Python package are in the version, command line and permeability code. The structural and dense-series estimators retain their 1.3.3 implementation.

The optional `a1 permeability` command treats incomplete diffusivity coverage explicitly. Choose the policy before examining the result and preserve the reported coverage and QC fields.

| Policy | Behavior | Interpretation |
|---|---|---|
| `strict`, default | Require coverage of the requested PMF range | Start here. Examine endpoint gaps before relaxing it. |
| `snap` | Permit a mismatch within the specified tolerance | Suitable for a demonstrated numerical mismatch at the endpoint. |
| `support-clamp` | Require matching histograms and enforce distance, relative-count and contributor thresholds | Assign the nearest available D beyond measured coverage. Report the extent and model sensitivity. |
| `overlap` | Restrict to the common interval | The path changes. A cropped integral can miss central resistance. |

An extended point carries an assumed diffusivity. Histogram counts support the sampled coordinate, while the value of D beyond measured coverage remains unknown. The sensitivity range from the first two D windows is separate from the bootstrap and block ensemble. See the [model](PERMEABILITY.md) and [worked command template](UPGRADE_1.4.0.md). The study reports no absolute permeability ranking.

## Packaging changes

- Recorded the repository, license and developer in the package and citation metadata. Kept the package name and CLI.
- Added a self-contained artificial example, a cross-version test, release-specific references, installation instructions and a CPU workflow.
- Applied the reviewed test-only correction to the trajectory reader. One test requires rejection of a tilted box. The other tests use a separate orthorhombic fixture and compare serial and spawned workers.
- Documented the PACF cutoff, sign convention and automatic central-window choice. No numerical corrections were applied to the source trees. Historical validation results in [the older report](RELEASE_VALIDATION.md) describe different builds.
- Preserved all production Python modules and their source fingerprints. The [original archive commit](https://github.com/somdevpahari/PeMIA/tree/607ac2ebf0be437141e6d7c5676f8dc3a6404276/production) retains both historical folders byte for byte. Each historical folder on the current branch differs from that snapshot only in one floating-point test tolerance, as explained in the [test guide](testing.md).

## What remains important

1. The metadata field `trajectory_minus_pull_coordinate_nm` subtracts native means. For opposite conventions, compare their sum after matching sampling times. Read the direction and group order in the pulling inputs.
2. The central electrostatic diagnostic minimizes absolute measured depth. Inspect `central_label`. Guard `w000` and designated core `w001` have different roles. A paired uncertainty belongs only to its own window.
3. In 1.4.0 a positive PACF cutoff includes the trapezoid ending at the first sample at or below the threshold. A cutoff of zero uses the full supplied lag interval. Version 1.1.0 checks strict inequality. Inspect the tail separately.
4. The geometry routines reject tilted cells. Replacing cell angles in production coordinates would change the distances. Preserve the physical periodic geometry.
5. The package tests cannot establish independent sampling, temporal equilibrium or a converged kinetic coefficient. Report the available evidence and its limitations.

[Start the tutorial](tutorial.md) · [See the verification procedure](testing.md) · [Return to the repository](../README.md)
