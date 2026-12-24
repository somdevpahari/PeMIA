# Release notes for PeMIA 1.4.0

Somdev Pahari is the software author. The [v1.4.0 tag](https://github.com/somdevpahari/PeMIA/tree/v1.4.0) identifies the frozen software and wheel. See the [MIT license](../LICENSE) and [citation metadata](../CITATION.cff).

## Start here

Run the [self-contained demo](tutorial.md) first. The [input templates](../examples/README.md) require external files. The two lists now share the study labels `w001` and `w002` and use the same relative paths as the BIP8 POPC:CHOL manifest. The three run templates assume times reset to 0 to 40 ns. Change the bounds if your files use the original simulation times.

## What changes for users

Install from the project root or the bundled wheel. Run `pemia --version`, `python -m pemia --version` or `python run_pemia.py --version` to check the installation or source. In Python use `import pemia`. Update launch scripts and start a fresh output prefix for each new run. The package path and source fingerprint changed, so earlier pickled checkpoints belong with their original environment.

The optional `pemia permeability` command treats incomplete diffusivity coverage explicitly. Choose the policy before examining the result and preserve the reported coverage and QC fields.

| Policy | Behavior | Interpretation |
|---|---|---|
| `strict`, default | Require coverage of the requested PMF range | Start here. Examine endpoint gaps before relaxing it. |
| `snap` | Permit a mismatch within the specified tolerance | Suitable for a demonstrated numerical mismatch at the endpoint. |
| `support-clamp` | Require matching histograms and enforce distance, relative-count and contributor thresholds | Assign the nearest available D beyond measured coverage. Report the extent and model sensitivity. |
| `overlap` | Restrict to the common interval | The path changes. A cropped integral can miss central resistance. |

An extended point carries an assumed diffusivity. Histogram counts support the sampled coordinate, while the value of D beyond measured coverage remains unknown. The sensitivity range from the first two D windows is separate from the bootstrap and block ensemble. See the [model](PERMEABILITY.md) and [worked command template](UPGRADE_1.4.0.md). The study reports no absolute permeability ranking.

## Reproducibility

The [study snapshot](study.md) preserves the earlier package layouts and study results metadata. The 1.4.0 code in this release uses the same scientific estimators as the pre-rename 1.4.0 package. The [test guide](testing.md) describes the scope of comparison. The [renamed manifest generator](../standalone/pemia_make_relaxation_manifest.py) defaults to `relaxation_manifest.txt` when no output name or tag is supplied. Pass `-o` to set an explicit path.

## What remains important

1. The metadata field `trajectory_minus_pull_coordinate_nm` subtracts native means. For opposite conventions, compare their sum after matching sampling times. Read the direction and group order in the pulling inputs.
2. The central electrostatic diagnostic minimizes absolute measured depth. Inspect `central_label`. Guard `w000` and designated core `w001` have different roles. A paired uncertainty belongs only to its own window.
3. In 1.4.0 a positive PACF cutoff includes the trapezoid ending at the first sample at or below the threshold. A cutoff of zero uses the full supplied lag interval. Inspect the tail separately.
4. The geometry routines reject tilted cells. Replacing cell angles in production coordinates would change the distances. Preserve the physical periodic geometry.
5. The package tests cannot establish independent sampling, temporal equilibrium or a converged kinetic coefficient. Report the available evidence and its limitations.

[Start the tutorial](tutorial.md) · [See the verification procedure](testing.md) · [Return to the repository](../README.md)
