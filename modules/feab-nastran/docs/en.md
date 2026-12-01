# Nastran cross-check

This module compares FEAB results with results of Nastran: NX / Simcenter Nastran, MSC Nastran or MYSTRAN. It is
optional. FEAB works without it.

Code: the optional module `feab-nastran` (`modules/feab-nastran/feab_nastran/`: `bdf.py`, `extras.py`, `op2.py`, `comparison.py`, `run.py`, the session commands in `commands.py`). Tests: `modules/feab-nastran/tests/`.

## What you need

- To write a bulk data file (BDF): nothing more than FEAB.
- To read an OP2 file: the package pyNastran (BSD-3 licence, compatible with GPL-3.0-or-later). Install it with
  `pip install pyNastran` or `pip install feab[nastran]`. FEAB imports it only when it reads an OP2 file. If it is
  not installed, the command stops with a message that gives the install command.
- To solve the BDF without NX: MYSTRAN (MIT licence). FEAB does not ship it. FEAB finds it from the environment
  variable `FEAB_MYSTRAN`, then `tools/mystran/mystran[.exe]` (in the FEAB folder or its parent folder), then `PATH`.

## Session commands

| Command | Use |
|---|---|
| `export_bdf(analysis, path, modes=0)` | Writes the discrete model of a `static` analysis (SOL 101) or a `modal` analysis (SOL 103) to `path`. It does not solve. |
| `compare_op2(analysis, path, mode="nx", tol=None)` | Solves the analysis (if necessary), reads the OP2 file and compares. `path` = "" exports the BDF, runs MYSTRAN and compares its OP2. |

MCP: the tools are `feab_export_bdf` and `feab_compare_op2`.

## What the BDF contains

All data comes from the same discrete model that the FEAB solver uses. Thus both programs solve the same model.

- Units: mm, t, s, N, MPa. Density in t/mm^3. Thus mass is in t and `WTMASS` stays 1.
- `GRID` = FEAB node + 1. `CTETRA` (10 nodes) = FEAB element + 1.
- Node order: the FEAB tet10 order is the CalculiX C3D10 order: corners 1-4, then the mid-side nodes of the edges 1-2,
  2-3, 3-1, 1-4, 2-4, 3-4. The Nastran CTETRA order G1 ... G10 is the same. The writer copies the connectivity. A test
  checks this with the shape functions and with the mid-side positions.
- One `PSOLID` and one `MAT1` for each pair (material, density). `MAT1`: E, NU (from the isotropic elasticity
  matrix), RHO, A = alpha, TREF = 0.
- Supports: `SPC1` for zero values. `SPC` with the value D for a prescribed displacement. FEAB has one prescribed vector
  for all load cases, thus one SPC set is sufficient. (`SPCD` is not necessary for this.)
- Loads: `FORCE` cards from the FEAB consistent nodal forces (F = 1, N = force vector). Thus the load vectors are the
  same. The writer does not use `PLOAD4` or `GRAV`, because Nastran would then integrate the loads itself.
- Temperature: FEAB uses dT = T - T_ref. The BDF has `TEMP` = dT and `TEMPD` 0 for each case, `TEMPERATURE(LOAD)` in
  the subcase, and `MAT1` TREF = 0. Thus the thermal strain is alpha x dT in both programs.
- SOL 101: one `SUBCASE` for each load case (`LABEL` = case name). Output: `DISPLACEMENT`, `SPCFORCES`, `STRESS`.
- SOL 103: `EIGRL` with ND modes and NORM = MASS. `PARAM,COUPMASS,1` gives the consistent mass, as FEAB uses.
  For a free body, `export_bdf` adds 6 modes for the rigid-body modes.
- `PARAM,POST,-1`: Nastran writes an OP2 file with the geometry tables.
- Format: fixed small field (8 characters) for cards with integers only. Fixed large field (16 characters, `GRID*`,
  `MAT1*`, `FORCE*`, `SPC*`, `TEMP*`) for cards with real numbers, thus 10 significant digits stay. Each
  continuation has an explicit marker in columns 73-80 and 1-8.
- Names (title, load cases, materials) are only in `TITLE`, `LABEL` and `$` comments. The writer keeps printable
  ASCII, one line, maximum 64 characters. A name cannot start a new card or a new command.

Parts outside the mesh (`feab_nastran/extras.py`), exact and readable by MSC / NX Nastran and MYSTRAN
(MYSTRAN has no DMIG, so no DMIG is used):
- a reference point of a rigid face (remote load or support, point mass, FE bolt bearing face) = one `GRID` with 6 DOFs
  (id = mesh nodes + pair + 1);
- every constraint equation (rigid faces, tied faces, supports in local axes, cyclic symmetry) = one `MPC` (set 2,
  `MPC = 2` in the case control);
- a symmetric block (FE bolt beam stiffness and mass, the face springs of an elastic support, a point or surface mass)
  = its eigenmodes: per mode an auxiliary `GRID` (only component 1 free) tied by an `MPC` q = phi . u, with a `CELAS2`
  lambda to a grounded `GRID` (stiffness) or a `CONM2` lambda on it (mass). The energy is exactly 1/2 u^T A u;
- a held reference point (remote support): `SPC` on the GRID components;
- statics with an acceleration: the inertia of the masses on the reference points (bolt, head, nut, rigid point mass) as
  `FORCE` / `MOMENT` on their GRIDs.
The bolt preload case of FEAB is not a subcase: the load cases are the changes of the state (superposition), as in FEAB;
the comparison leaves the preload case out (`not_compared`). For a comparison with a model built natively in Nastran
(RBE2, CBAR, CONM2) the same quantities agree, the cards differ.

The writer stops with an error for: thermal analyses, a constraint equation with an offset (a prescribed non-zero value
through a rigid face), a temperature change with constraint equations, elements that are not tet10, analyses with
linked inputs (prestress).

## What the OP2 reader reads

- Displacements and SPC forces of each SOL 101 subcase. An SPC force is the force of the support on the structure.
  This is the same as the FEAB reaction (internal force minus external force on the constrained DOFs).
- CTETRA stresses. Nastran writes them for each element at the centroid and at the 4 corner grids. Nastran does not
  average them between elements. The reader averages the corner values at each grid.
- SOL 103: eigenvalues, frequencies and eigenvectors.
- The geometry (`GRID`), if the OP2 file has it.
- OP2 stores float32 values. Thus each value has approximately 7 significant digits.

## How the comparison works

1. Node match. The reader finds each FEAB node in the OP2 file:
   - by GRID id (node + 1), checked with the coordinates, or
   - by coordinates only (a pre-processor renumbered the grids), tolerance 1e-6 x model size.
   If the meshes are different, the FEAB fields are interpolated to the Nastran grids that lie in the FEAB mesh (tet10
   shape functions of the FEAB element that contains the grid; a grid more than 5 % of the element size outside is left
   out, `mapped_grids` = their number). Without the grid geometry in the OP2 only global values are compared
   (`limits`).
2. Static, same mesh: maximum relative difference of the displacements, of the reaction of each FEAB support, and
   of the reaction resultant. These values give the verdict `agrees`.
3. Static, other mesh: the reaction resultant and the displacements interpolated to the mapped grids `U_mapped`
   (verdict), the largest displacement (information only).
4. Modal: rigid-body modes are not compared (frequency below 1 % of the first elastic FEAB frequency). With the same
   mesh: MAC matrix (no weight, translations of all nodes), pairing by the largest total MAC, frequency difference
   of each pair. Near-equal frequencies (1e-4) are compared as a subspace. With another mesh: the same MAC pairing on
   the FEAB shapes interpolated to the mapped grids; without the grid geometry the frequencies in order, no MAC.
5. Stresses are information only. They are not in the verdict. Nastran gives element corner stresses (averaged by the
   reader). FEAB gives nodal stresses (Gauss point values extrapolated to the corners and averaged, the CalculiX
   rule). These are two different recoveries of the same field. The comparison uses the corner nodes only.

Default limits (`tol` changes them): displacements 1e-4, reactions 1e-4, frequencies 1e-3, MAC 0.99; another mesh
(the discretization differs): `U_mapped` 0.05, `frequency_mapped` 0.05, `mac_mapped` 0.9. Validation:
`tests/test_nastran.py::test_another_mesh_compares_mapped_displacements_and_mac` (two meshes of a cantilever:
displacements < 2 %, MAC > 0.99, frequencies < 2 %).

## Workflow for the thesis (structure computed in NX)

Method A - the same mesh (recommended for the verification of the solvers):

1. Make the FEAB model and solve it.
2. `export_bdf(analysis, "model.bdf")`.
3. Open `model.bdf` in NX (Simcenter, import of a Nastran file) or run it with the Nastran solver. Do not change the
   mesh.
4. `compare_op2(analysis, "model.op2")`. The node match is `ids`. Displacements, reactions, frequencies and MAC are
   compared node by node.

Method B - the NX model (own mesh in NX):

1. Solve the NX model. Keep the OP2 file (`PARAM,POST,-1`).
2. Make the FEAB model of the same structure (same geometry, materials, supports and loads) and solve it.
3. `compare_op2(analysis, "nx_model.op2")`. If the grids do not match, the result has global values only: frequencies
   in order, reaction resultant, largest displacement. For a field comparison, export the FEAB mesh to NX (method A).

Check the units in NX: FEAB uses mm, t, s, N, MPa. An NX model in other units gives wrong comparisons.

## State of the validation

- pyNastran 1.4.1 reads the BDF that FEAB writes: the same grids, elements, materials, loads, supports and temperatures
  (test).
- OP2 reader and comparison: tested with OP2 files that pyNastran writes from known arrays (also renumbered grids,
  another mesh, swapped modes, free body).
- MYSTRAN 19.0 round trip (`tools/mystran`): SOL 101 and SOL 103 of the cantilever; a rigid point mass on a rigid
  face with gravity and an elastic support: U to 4e-8, reactions to 6e-9, frequencies to 4e-5, MAC 1.0; a rigid remote
  force with a moment: U to 3e-8; two plates with a preloaded M10: the load case U to 3e-8, the modes with the bolt mass
  to 5e-4 (`tests/test_nastran.py`).
- NX / Simcenter Nastran: not run. The NX installation on the development computer has no solver executable.

Not yet: shells, frame beams, native RBE2 / CBAR / CONM2 cards (the parts outside the mesh are exact MPC + mode
springs and masses), SOL 105 (buckling), SOL 111 / 112 (response), SOL 200, PSOLID stress output options.

## Sources

- MSC Nastran Quick Reference Guide and Simcenter Nastran Quick Reference Guide: bulk data formats (small and large
  field, continuations), GRID, CTETRA, PSOLID, MAT1, SPC, SPC1, FORCE, TEMP, TEMPD, EIGRL, PARAM POST and COUPMASS,
  case control commands. Not checked against the document in this work (written from the known format); check the
  card fields in the guide of your Nastran version.
- pyNastran documentation: https://pynastran-git.readthedocs.io/ (BDF and OP2 reading, OP2 writing used in the tests).
- MYSTRAN: https://github.com/MYSTRANsolver/MYSTRAN (MIT licence).
