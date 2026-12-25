# Radial support in the relaxation check

The [standalone script](../standalone/pemia_membrane_relaxation_rev2.py)
reports leaflet displacement relative to each leaflet's far plane. A circular
bin can fit the first frame and lose part of its circumference as a periodic
box shrinks. A bin centre can also fit while the outer edge extends too far.

## Running the check

The check runs automatically. For example, with a manifest containing
topologies and trajectories, run the following from the repository root.

```bash
python standalone/pemia_membrane_relaxation_rev2.py \
    --manifest relaxation_manifest.txt --outdir relaxation_checked \
    --tail 40 --stride 10 --r-bin 0.1 --r-far 3.7
```

Choose radii appropriate for your system and write to a fresh directory to
keep existing results. The dry run reports the first frame's geometric limit.
The full analysis checks every sampled frame that passes the geometry and
occupancy checks and falls within the final interval. Frames excluded by
the stride, rejected frames and earlier times do not restrict the tail.

For each accepted frame the largest fully supported radius in the orthorhombic
lateral plane is half the shorter of the two box lengths. A bin qualifies if
its outer edge fits that radius in **every** accepted tail frame, including
frames with no atoms in that bin. Equality is allowed within 10⁻¹² nm of
roundoff. The original grid still starts at zero and uses the first frame
to set its default extent. An explicit `--r-profile-max` also caps the
outer edge. A partially covered final bin stays visible in the raw output.

## Reading the results

| Output | Interpretation |
|---|---|
| `<label>_radial_tail.xvg` | Original five columns of unscreened displacements and counts for comparison. |
| `<label>_radial_support.tsv` | Bin centre, outer edge, frames that fit the box, accepted tail frames, cap and support indicators, then both supported displacements and counts. A rejected bin has `supported=0`, NaN displacements and zero retained counts. |
| `summary_relax_rev2.tsv` | The usual `rfar_max_abs_nm`, `rfar_status` and overall `status` use the supported bins. Appended `legacy_rfar_max_abs_nm`, `legacy_rfar_status` and `legacy_status` show what the original check gives on the same accepted frames. |
| Summary diagnostics | `radial_tail_frames` counts accepted tail frames, `radial_min_half_box_nm` is their minimum geometric limit and `radial_excluded_bins` counts rejected bins across the entire grid. |

Among supported bins, each leaflet needs at least one finite displacement
with centre at or beyond `--r-far` and at least `--min-radial-count` atom
observations. If either leaflet lacks such a bin, the script reports
`UNKNOWN`, a NaN maximum and an overall warning. Otherwise, it compares the
largest absolute displacement across both leaflets to `--rfar-tol`. Only
a value strictly above the tolerance gives `CONTAMINATED`.

The support check leaves the definition of the far reference plane, the
local thickness, the time series and the drift thresholds unchanged. A
minimum box length from a denser frame selection can give a conservative
screen of archived radial profiles. To establish geometry on the actual
sampled frames, run the check with the corresponding trajectory and stride.
