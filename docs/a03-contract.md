# A03 | Input and output contract

**Draft schema `a03.1`** · [Example manifest](../examples/a03/panel.json) · [Compatibility guide](a03-compatibility.md) · [Ten-analysis matrix](a03-compatibility.tsv)

A segment identifies one continuous stretch of one source trajectory. A window identifies a restraint condition. Two files with the same clock can therefore belong to different physical histories. This contract makes that distinction explicit before any analysis starts.

The [checker](../tools/a03_contract.py) runs from a repository checkout using Python 3.10 or later and its standard library. It reads declarations and optional example tables. It does not open the molecular files, create estimates from trajectories or add a manifest flag to the installed PeMIA commands. All values and paths in the panel are invented test inputs.

## Try the round trip

Run from the repository root. Choose a new output directory on every export.

```bash
python tools/a03_contract.py examples/a03/panel.json \
  --records examples/a03/outputs --export a03-check
python tools/a03_contract.py a03-check/segments.tsv \
  --records examples/a03/outputs
```

The first command validates JSON, writes a typed TSV representation in memory, reads it back, compares every field and checks the supplied result tables. On success it exports `segments.tsv`, reconstructed `manifest.json` and `check.json`. The second command checks the exported file independently of the JSON parser. Omit `--records` to validate the manifest alone. The report includes the schema version, counts, input SHA-256 digests and the number of trajectories read. A nonzero exit means the requested check failed.

| Replica | Window | Mode | Role | Nominal target (nm) | Restraint center (nm) | Mean measured depth (nm) |
|---|---|---|---|---:|---:|---:|
| r01 | null | unbiased | none | n/a | n/a | 1.05 |
| r02 | null | unbiased | none | n/a | n/a | 0.00 from one valid frame |
| r01 | w001 | umbrella | core | 0.000 | 0.012 | 0.060 |
| r01 | w000 | umbrella | guard | −0.100 | −0.086 | −0.010 |

Each row uses segment `s01`, indices 0 and 1, times 0 and 10 ps, and lipid `L01`. Expect four series and zero continuation links. The guard is closer to zero. The nominal core remains `w001`. Reordering rows or comparing their depths cannot establish a time sequence. A second test crosses both windows with both replicas and retains all six series, including the two unbiased controls.

## Manifest

The root object contains exactly `schema_version` and a nonempty `segments` array. Supply all 19 fields below for every segment. Use explicit JSON `null` for fields that do not apply.

| Fields | Contract |
|---|---|
| `system_id`, `replica_id`, `window_id`, `segment_id` | The four-part key is unique. The first three fields identify a series. IDs are case-sensitive ASCII strings starting with a letter or digit and continuing with letters, digits, dots, underscores or hyphens. Preserve leading zeros. Null window denotes an unbiased series. |
| `sampling_mode`, `composition` | Choose `unbiased` or `umbrella`. Separately choose `peptide_membrane` or `lipid_only`. Composition is stable within a system. Independent starts require independent replica IDs. A block or checkpoint cannot establish independence. |
| `topology`, `trajectory`, `mapping` | Required path strings. A series uses the same topology and atom mapping. The map will relate topology indices to persistent molecule IDs, residue labels and chemical sites. Its interpretation belongs to the reader. |
| `pullx` | Optional dense trace for an umbrella segment. Null for unbiased and structural-only inputs. A dense-only legacy run stays on its [existing interface](a03-compatibility.md). No synthetic topology or missing-frame reconstruction. |
| `time_unit`, `time_origin_ps`, `length_unit` | Use fs, ps or ns and a finite additive offset. Multiply source time by 0.001, 1 or 1000 respectively, then add the offset in ps. For r02, 1.01 ns with an offset of −1000 ps yields 10 ps. Use nm or angstrom for source lengths. Multiply Å by 0.1 once to get nm. Fields already suffixed with units are normalized. |
| `box_geometry` | Only `orthorhombic` is supported. Require three positive lengths, three right angles and a planar membrane normal along z. Recheck support frame by frame. |
| `continues_from` | Null starts a separate history. A non-null segment ID declares an immediate predecessor within the same series. Reject missing parents, forks, cycles and self-links. Multiple unlinked segments do not create extra independent replicas. |
| `window_role`, `target_nm`, `restraint_center_nm`, `pull_sign` | All null for unbiased segments. Umbrella rows require `guard`, `core` or `other`, two finite signed positions in nm and an integer sign of +1 or −1. Keep these fields fixed within a series. Allow at most one distinct nominal core per system and replica. |

Paths use POSIX spelling relative to the original manifest directory or an explicit absolute location. Preserve that original base when moving the exported tables. The checker compares normalized trajectory and pull path strings for accidental reuse. It does not resolve symlinks, read source files, test atom maps or prove physical independence.

A predecessor is a claim to verify. When result tables are supplied, a child must start strictly after its parent ends. Shared raw endpoints must be reconciled before export. The future reader must inspect coordinates, timestamps and changing cells before removing identical endpoints, reject conflicts and reset state at gaps. For now, every event stays inside one segment.

## Keys and output joins

Use UTF-8, tab delimiters, literal strings without quoting or escaping, one exact header and a schema version on each data row. The missing token is `\N`. Empty values, duplicate JSON members, missing or extra fields, mixed versions, nonfinite numbers and booleans used as numbers are invalid. Numeric cells follow JSON syntax. Booleans use `true` and `false`. Compare parsed values, preserving ID strings and nulls. For SQL joins use null-safe equality on `window_id` so unbiased observations survive.

The [example result tables](../examples/a03/outputs) show a small, executable output profile. Each table has a unique primary key. The [link checker](../tools/a03_records.py) resolves every reference by key, independent of row order.

| Table | Key | Interpretation |
|---|---|---|
| `segments.tsv` | Series + segment ID | Reversible representation of the manifest. No sort order conveys continuity. |
| `frames.tsv` | Segment key + frame index | Contiguous zero-based exported indices within a segment, increasing normalized time, native time, cell, measured depth or reason, and paired pull projections if supplied. |
| `observations.tsv` | Frame key + lipid ID + site | Stable species and marker, leaflet, support, signed order and contact flag. Use the same contact and leaflet state for all sites on one molecule in a frame. Count distinct lipid partners before joining site rows. |
| `events.tsv` | Series + lipid ID + episode ID | Contact episode with first and last observed positive frame references. Both references use this series. Report boundary censoring. |
| `estimates.tsv` | Series + estimate ID | Group, estimator, units, result or reason, uncertainty method, accepted exposure and accepted/excluded observation counts. |
| `contributions.tsv` | Observation key + estimate ID | Link an estimate to each observation in its group exactly once, including exclusions. The estimate inherits the observation's series. |

### Scientific conventions and exclusions

- Measured depth is whole-peptide COM z minus membrane COM z, positive toward +z, in nm. The aligned projection is `pull_sign × pull_raw_nm`. Keep the native projection and measured depth separate. Use degrees for angles and ps for times. A lipid-only control omits peptide depth and contact with reasons.
- Leaflet labels are `upper`, `lower`, `midplane` and `unknown`. Zero support requires unknown. The example stores dimensionless signed C–H order in [−0.5, 1]. A null order, contact, depth or estimate requires its reason. A valid zero or false has no missing reason.
- An observed contact episode contains only consecutive positive contacts. Missing or unobserved neighbors censor the corresponding endpoint. A known false neighbor resolves it. Use `complete`, `left_censored`, `right_censored` or `both_censored`. The example checks supplied intervals, without estimating residence times or inferring transitions between windows.
- The only example estimator is `mean_order`, in units `1`, with uncertainty method `none`. Group IDs use `species.site` with no dot in the species token. For each series and group, take the arithmetic mean of all observed orders. Sum supplied exposure separately. Excluded observations carry their order reason and zero exposure. An entirely missing group returns null with a reason. Use an absolute tolerance of 10⁻⁹ in the declared unit for clock conversion, sign conversion, means and exposure reconciliation.
- The example assigns each observation a synthetic 10 ps interval starting at its timestamp. These durations are supplied accounting values. No extra exposure is inferred from the last frame. For r02 the first order is 0 and the second is missing. Its mean is 0 with one accepted observation, 10 ps accepted exposure and one exclusion. No event or fit is needed to keep a structural estimate.

## Boundary of this check

A03 checks the exchange format and selected output invariants. Its example estimates are arithmetic fixtures. The existing ten calculations keep their original commands and output formats. See [the migration guide](a03-compatibility.md) for defaults, selections, unit conversions and retained settings. Future trajectory runs also need input and mapping hashes, software and estimator versions, resolved parameters, sampling diagnostics, warnings and exclusion counts in the run record. The A03 report fingerprints only the supplied exchange files.

Run the [contract tests](../tests/contract) with `python -m unittest discover -s tests/contract -v` in the [CPU test environment](testing.md). They cover the example, independent table permutations, crossed windows, invalid joins, exclusions, continuation failures and compatibility with the current registry.
