# Cross-check in Ansys

The module writes the FEAB model as an input of Ansys Mechanical APDL and compares the Ansys results with the FEAB ones.
It is optional. It does not contain or start Ansys: you need your own license.

**Status:** nobody has run the input in Ansys yet. The tests read it back and compare it with the FEAB model. Start with a
small model and check the Ansys output (warnings and errors).

Code: `modules/feab-ansys/feab_ansys/` (`apdl.py` writer, `comparison.py` reader and comparison, `commands.py` session
commands).

## Steps

1. `export_ansys(analysis, path)` writes the input, for example `ansys/panel/panel.inp`.
2. Run it in Ansys in an empty working folder: *File > Read Input from* in Mechanical APDL, or a batch run
   (`-b -i panel.inp -o panel.out`). Ansys writes the files `feab_*.txt` into the working folder.
3. `compare_ansys(analysis, folder)` compares the files in the folder with the FEAB results.

MCP: the tools `feab_export_ansys` and `feab_compare_ansys`. The input carries the number of the model. When the model
changes after the export, the comparison refuses the old results: export again.

## What the input holds

The mesh, supports and nodal loads are those of FEAB, so a difference is a difference of the elements and solvers.

| FEAB | Ansys |
|---|---|
| tet10 (`static`, `modal`) | SOLID187 |
| tri6 shell (`shell_static`, `shell_modal`) | SHELL281 (degenerate triangle), plies and offset in SECDATA / SECOFFSET |
| tet10 and shell in `heat` | SOLID87, SHELL132 with one temperature through the thickness |
| convection, radiation to the ambient | SURF152 |

- Units: mm, t, s, N, MPa; heat in mW. Ansys node = FEAB node + 1.
- The loads are the consistent nodal forces of FEAB; for a shell with an offset with the moments of the offset.
- Temperatures of a `heat` analysis (also with two-band radiation) go over as the nodal temperature change, TREF = 0.
- `solar_load` goes over as the finished nodal heat flow, so Ansys does not check the shadows and reflections.
- Supports in local axes: the node is rotated by NMODIF.
- Combinations are not written, only the load cases.

## What is compared

| Analysis | Quantity | Limit: solids | Limit: shells |
|---|---|---|---|
| statics | displacements | 0.1 % | 3 % |
| | von Mises stress at the corner nodes | 5 % | 10 % |
| | support reactions (forces) | 0.1 % | 2 % |
| natural frequencies | frequency | 0.1 % | 3 % |
| | MAC | 0.99 | 0.95 |
| heat | temperatures | 0.1 % | 1 % |

A difference is relative to the largest FEAB value, for temperatures to their range in the model. The limits are an
engineering choice, not a standard; `tol` gives others, for example `{"U": 0.01}`. Shells have looser limits because the
elements differ: FEAB has thin flat facets without shear, SHELL281 is a curved element with shear. The difference should
fall with a finer mesh and a thinner wall. Nodes shared by a solid and a shell are left out of the stress comparison: the
average there mixes two element types.

## Not written yet

The command refuses these models: radiation between faces (`cavity_radiation`), contacts and contact conductance, bolts
and rigid remote points, elastic supports, point and surface masses, frame members, the rigid joint of a shell and a
solid, hex meshes, temperature-dependent and orthotropic materials of solids, layups in `heat`, offsets other than 0 and
±0.5, prestress. Transient heat and the responses (harmonic, random, spectrum) are not written.
