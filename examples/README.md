# PeMIA examples

**For a first run**, follow the [two-window tutorial](../docs/tutorial.md). The [generator](make_demo.py) creates all the data needed for the demo. The [backbone excerpt](backbone_example.pdb) contains only 27 atoms and serves as a geometry test.

## Prepare input lists for your system

Copy the [trajectory list](windows.example.txt) and [pull-coordinate list](pullx_windows.example.txt) into your analysis directory as `windows.txt` and `pullx.txt`. Edit both copies before use. PeMIA resolves relative paths from the directory where you launch the command. Give each window the same unique label in both lists. Avoid whitespace in labels and paths.

The templates illustrate two rows of the [study manifest](../selection/windows.csv) for BIP8 in POPC:CHOL. The nominal core is `w001` and its neighbor is `w002`. The omitted guard retains `w000`. Add your remaining windows, including the bulk region for electrostatic referencing. The templates contain paths only. Both rows are near the membrane center.

## Choose a command template

| File | Inputs to supply |
|---|---|
| [run_all.args](run_all.args) | A full trajectory list for structural analyses, including bulk windows |
| [run_selected.args](run_selected.args) | A trajectory list for desolvation, hydrogen bonds and coordination |
| [run_diffusion.args](run_diffusion.args) | Dense coordinate traces listed in `pullx.txt` |
| [acf_diagnostics.args](acf_diagnostics.args) | Window table, the corresponding pullx files and a PMF. Select `--backend cpu` for a CPU run. |
| [permeability.args](permeability.args) | WHAM profile and bootstrap profiles, matched window and diffusion tables, and metadata |
| [permeability_support_clamp.args](permeability_support_clamp.args) | The same inputs plus a matching WHAM histogram. Review the [endpoint assumptions](../docs/PERMEABILITY.md) first. |

The three `run_*.args` templates assume a 40 ns interval with time reset to zero. If your files retain the original timestamps, set `-b` and `-e` in ns to the actual interval in both inputs. For example, use `-b 60 -e 100` only for a 60 to 100 ns interval. Check residue names, time grids, analysis settings, worker count and output prefix. The [study archive](../docs/study.md) records the original production commands.

For a first structural check, edit a copy of `run_all.args` in your input directory and run the following command there.

```bash
pemia @run_all.args --dry-run
```

Each argument file already includes its subcommand. The dry run inspects the first window. Verify its selections and geometry, then check the rest of the input list before removing `--dry-run`. See [the full workflow](../docs/workflow.md) for a combined analysis.
