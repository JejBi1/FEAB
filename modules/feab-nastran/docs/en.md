# Nastran cross-check

The optional module `feab-nastran` compares FEAB results with Nastran: NX / Simcenter Nastran, MSC Nastran or MYSTRAN. It
writes the FEAB model as a bulk data file (BDF) and reads the results from an OP2 file.

## Workflow

**Method A: the same mesh** (recommended, it checks the solvers node by node)

1. Make the FEAB model and solve it.
2. `export_bdf(analysis, "model.bdf")`.
3. Run `model.bdf` in Nastran, or import it into NX (Simcenter). Do not change the mesh.
4. `compare_op2(analysis, "model.op2")`.

For solids in statics or free vibration MYSTRAN does steps 2 and 3 for you: `compare_op2(analysis)` without a path.

**Method B: a model with its own mesh in NX**

1. Solve the NX model. Keep the OP2 file with the geometry tables (`PARAM,POST,-1`).
2. Make the FEAB model of the same structure (geometry, materials, supports, loads) and solve it.
3. `compare_op2(analysis, "nx_model.op2")`. FEAB interpolates its fields to the Nastran grids. When the OP2 has no grid
   geometry, only global values are compared: the frequencies in order, the reaction resultant, the largest displacement.

Check the units in NX: FEAB uses mm, t, s, N, MPa. An NX model in other units gives a wrong comparison.

## What you need

| For | You need |
|---|---|
| writing a BDF | nothing more than FEAB |
| reading an OP2 | the package pyNastran (BSD-3 licence); the module brings it, else `pip install pyNastran` in the FEAB environment |
| solving without NX or MSC | MYSTRAN (MIT licence), not shipped with FEAB |

- Install the module: `"Install FEAB.bat" --modules nastran`, or `pip install -e modules/feab-nastran` in the FEAB
  environment.
- FEAB looks for MYSTRAN in the variable `FEAB_MYSTRAN`, then `tools/mystran/mystran[.exe]` in the FEAB folder, then `PATH`
  (only folders with a full path, never the working folder).

## Commands

| Command | Use |
|---|---|
| `export_bdf(analysis, path, modes=0, grid_forces=False)` | Writes the discrete model; it does not solve. `modes` = 0 takes the setting of the analysis. `grid_forces` adds the output for section forces. |
| `compare_op2(analysis, path="", mode="nx", tol=None, sections=None)` | Solves the analysis if necessary, reads the OP2 and compares. An empty `path` runs MYSTRAN. `mode` is `nx` or `msc`. |

| Analysis | Nastran solution | MYSTRAN |
|---|---|---|
| `static` | SOL 101 | yes |
| `modal` | SOL 103 | yes, not for a free body |
| `shell_static`, `shell_modal` | SOL 101, SOL 103 | no: it has no CTRIA6 |
| `harmonic`, method modal / direct | SOL 111 / SOL 108 | no: it has no frequency response |
| `random_vibration` | SOL 111 | no |

## Verdict and limits

`agrees` is true when every value below is within its limit. `tol` changes a limit.

| Value | Same mesh | Another mesh |
|---|---|---|
| displacements | `U` 1e-4 | `U_mapped` 0.05 |
| reaction of each support and the resultant | `reactions` 1e-4 | the resultant only |
| frequencies | `frequency` 1e-3 | `frequency_mapped` 0.05 |
| mode shapes (MAC) | `mac` 0.99 | `mac_mapped` 0.9 |
| mass, centre of gravity, inertia | `mass` 1e-5 | information only |
| section forces (force / the case scale, moment / scale x model size) | `sections` 1e-4 | - |
| harmonic curves and envelopes | `harmonic_direct` 1e-4, `harmonic` 2 % (static correction against residual vectors) | - |
| random RMS (1 sigma) | `random` 2 % | `random_mapped` 5 % |

- **Stresses are information only.** Nastran gives element corner stresses, averaged by the reader. FEAB extrapolates the
  Gauss values to the corners and averages them. These are two recoveries of the same field.
- **Without grid geometry** equal resultants say only that the loads are equal. Then there is no verdict (`agrees` = null);
  different resultants are a disagreement.

## How the comparison works

1. **Nodes.** FEAB finds its nodes in the OP2 by the GRID id (node + 1, checked by the coordinates), or by the coordinates
   alone (tolerance 1e-6 x model size). On another mesh it interpolates its fields to the grids inside its mesh with the
   tet10 shape functions. A grid more than 5 % of the element size outside is left out;
   `mapped_grids` is the number of grids used.
2. **Modes.** Rigid modes are left out (below 1 % of the first elastic frequency). The rest are paired by the largest total
   MAC (no weight, translations). Frequencies closer than 1e-4 are compared as a subspace.
3. **Mass properties.** The grid point weight table of the OP2 is compared with the rigid mass matrix R^T M R of FEAB
   (`feab.analyses.model_check.mass_properties`), both 6 x 6 about the origin. With shells only the masses, as information.
4. **Section forces** (`sections` = `[{name, point, normal, parts}]`, as for `section_force`). FEAB compares the force and
   the moment that the negative side exerts on the positive one, for a static solid and the OP2 of its own deck. `parts`
   without a normal is an interface between parts.
5. **Shells.** The translations, the support forces and the modes are compared. The support moments about the origin are
   information: FEAB takes them from the global balance.
6. **Harmonic.** The curves of the largest displacement amplitude and of the largest absolute acceleration
   (-w^2 u + base) and their envelopes per node. The amplitude is |u|, the largest over the phase.
7. **Random.** FEAB integrates the RMS from the transfer functions of the OP2 as in its own analysis: the variance is the
   sum of w S |H|^2 over the columns and the frequencies. It does not need the random output of Nastran.

## What the BDF contains

All data comes from the discrete model that the FEAB solver uses, so both programs solve the same model.

### Solid model

- **Units:** mm, t, s, N, MPa. The mass is in t and `WTMASS` stays 1.
- **Mesh:** `GRID` = FEAB node + 1, `CTETRA` (10 nodes) = FEAB element + 1. The node order is the same in FEAB, CalculiX
  C3D10 and Nastran; a test checks it by the shape functions and the mid-side positions.
- **Material:** one `PSOLID` and one `MAT1` for each pair of material and density.
- **Supports:** `SPC1` for zero values, `SPC` with the value D for a prescribed displacement. One set serves all load
  cases.
- **Loads:** `FORCE` cards with the consistent nodal forces of FEAB. There is no `PLOAD4` or `GRAV`: Nastran would integrate
  the loads itself.
- **Temperature:** `TEMP` = T - T_ref, `TEMPD` 0 and `MAT1` with TREF = 0, so the thermal strain is alpha x dT in both
  programs.
- **SOL 101:** one `SUBCASE` per load case (`LABEL` = its name) with displacements, support forces and stresses.
- **SOL 103:** `EIGRL` with NORM = MASS and `PARAM,COUPMASS,1` (consistent mass, as FEAB). A free body gets 6 more modes.
- **Format:** real numbers in the large field (16 characters), so 10 significant digits stay. Names stand only in `TITLE`,
  `LABEL` and `$` comments: printable ASCII, one line, at most 64 characters. A name cannot start a card or a command.

### Parts outside the mesh

These are exact and readable by NX, MSC and MYSTRAN (MYSTRAN has no DMIG, so none is used):

| FEAB | Nastran |
|---|---|
| reference point of a rigid face (remote load or support, point mass, bearing face of a bolt) | a `GRID` with 6 DOFs, id = mesh nodes + pair + 1 |
| constraint equation (rigid and tied faces, supports in local axes, cyclic symmetry) | one `MPC` (set 2) |
| symmetric block (stiffness and mass of an FE bolt, elastic support, point or surface mass) | its eigenmodes: an auxiliary `GRID` with component 1, an `MPC` q = phi . u and `CELAS2` (stiffness) or `CONM2` (mass) with the eigenvalue; the energy is exactly 1/2 u^T A u |
| held reference point | `SPC` on its components |
| acceleration in statics on the masses of the reference points | `FORCE` / `MOMENT` on their GRIDs |

The bolt preload case is not a subcase, and the comparison leaves it out (`not_compared`): the load cases are changes of
the state, as in FEAB. A model built natively in Nastran (RBE2, CBAR, CONM2) gives the same quantities with other cards.

### Shells

| FEAB | Nastran |
|---|---|
| element e | `CTRIA6` e + 1 with the same node order and normal |
| plain part | `MAT1` + `PSHELL`: the same material for membrane, bending (12I/T^3 = 1) and shear (TS/T = 5/6) |
| layup | `MAT8` per ply material, `PCOMP` with the plies from the bottom, a `CORD2R` of the layup axis in the MCID field, the ply angle THETA about the normal |
| offset of a part | `ZOFFS` = -offset x t |
| node with local axes | `CD` = a `CORD2R`; the comparison turns its results back to basic |
| supports and loads | components 1-6, `PARAM AUTOSPC YES` (CTRIA6 has no drilling stiffness), `FORCE` and `MOMENT` |

With the setting `beams` = 1 the deck also has the frame members. A B32R element is two `CBAR` on the same grids, and a
curved member a chain of chords. `PBAR` holds the section values of FEAB (A, I1 = Iz, I2 = Iy, J, K1 = A_sy / A,
K2 = A_sz / A), also of the rounded rhs whose corners the CalculiX BOX leaves out. A truss member is `CROD` + `PROD`. A
released end is an `MPC` of components 1-3 to the grid of the frame node.

### Frequency response and random vibration

- **Frequencies:** `FREQ` with exactly those of FEAB, so both programs answer at the same points.
- **Loads:** each load column of a case is a static load set (`LSEQ`, `LOADSET`) with an `RLOAD1` and a `TABLED1` of its
  amplitude. The columns of a case form one `DLOAD`.
- **Base excitation:** the inertia load -M r d of the free DOFs (`feab.analyses.harmonic.base_load_vector`). It leaves out
  the coupling of the free DOFs with the base nodes through the consistent mass. An NX model with an enforced base motion
  has this coupling. The difference comes from the elements at the base and falls with the mesh size.
- **Damping:** modal ratio `TABDMP1`, structural eta `PARAM G`, Rayleigh `PARAM ALPHA1 / ALPHA2`.
- **SOL 111:** `EIGRL` with the number of elastic modes of FEAB and `PARAM RESVEC YES` (residual vectors, the counterpart of
  the static correction).
- **Random:** one `SUBCASE` per `random_base` column with a unit base acceleration of 1 g. Its PSD is in `RANDPS` and
  `TABRND1` (LOG LOG, uncorrelated columns, as in FEAB).

### Not written

The export stops with an error for:

- heat analyses, frames (`frame_static` ...), buckling (SOL 105), transient response (SOL 112);
- a mesh other than tet10 or tri6, a static or modal analysis with a linked input (prestress);
- contacts and temperature-dependent materials;
- a temperature change in a model with constraint equations, and the temperature of shells;
- a prescribed non-zero value through a rigid face or a support in local axes.

SOL 200 and the stress output options of PSOLID are not supported either.

## What the OP2 reader reads

- Displacements and support forces of each subcase. The support force has the same meaning as the FEAB reaction.
- CTETRA stresses at the corner grids. Nastran does not average them between elements; the reader does.
- Eigenvalues, frequencies and eigenvectors; complex displacements at each frequency.
- The geometry (`GRID`) and the grid point weight table, when the file has them. Every FEAB deck asks for the table
  (`PARAM GRDPNT 0`).
- The grid point forces (`GPFORCE`), written by `export_bdf` with `grid_forces` or by `compare_op2` with `sections`. Their
  sign differs: the element rows sum to minus the load at a grid in NX / MSC, to plus the load in MYSTRAN 19.0 (measured).
  The reader finds the sign from the file.

OP2 stores float32 values, about 7 significant digits.

## State of the validation

| What | How | Agreement |
|---|---|---|
| BDF of a solid | pyNastran 1.4.1 reads it back | the same grids, elements, materials, loads, supports, temperatures |
| OP2 reader and comparison | OP2 files that pyNastran writes from known arrays | also renumbered grids, another mesh, swapped modes, a free body |
| two meshes of a cantilever (`test_another_mesh_compares_mapped_displacements_and_mac`) | mapped comparison | displacements < 2 %, frequencies < 2 %, MAC > 0.99 |
| cantilever, SOL 101 and 103; a rigid point mass with gravity and an elastic support | MYSTRAN 19.0 | U 4e-8, reactions 6e-9, frequencies 4e-5, MAC 1.0 |
| rigid remote force with a moment | MYSTRAN 19.0 | U 3e-8 |
| two plates with a preloaded M10 | MYSTRAN 19.0 | the load case U 3e-8, modes with the bolt mass 5e-4 |
| mass properties and two section cuts (`test_mystran_mass_properties_and_section_forces`) | MYSTRAN 19.0 | 3e-8, cuts 6e-8 |
| harmonic, both methods | an OP2 of the direct complex solution of the FEAB matrices | 5e-8 |
| random RMS | the same transfer functions | 1e-8 |
| shells and beams of a mixed model | pyNastran reads the deck back; an OP2 in local axes | section values 1e-9 |

- **NX / Simcenter Nastran: not run.** The development computer has no solver executable. Shells were therefore not run in
  any Nastran.
- **MYSTRAN 19.0, free body in SOL 103:** it gives wrong modes (a spurious 689 Hz mode, elastic modes missing). So
  `compare_op2` refuses a free modal model without a `path`.
- **MYSTRAN 19.0, mass in SOL 103:** its weight generator sums the diagonal of the coupled mass (measured: 37 % of the mass
  while the frequencies agree). So the masses of such a run are information only.

Code: `modules/feab-nastran/feab_nastran/`. Tests: `test_nastran.py`, `test_nastran_response.py`, `test_nastran_shell.py` in `modules/feab-nastran/tests/`.

## Sources

- MSC Nastran Quick Reference Guide and Simcenter Nastran Quick Reference Guide: bulk data formats, cards and case control.
  The card fields were written from the known format and **not checked against the document**: check them in the guide of
  your Nastran version.
- pyNastran documentation: https://pynastran-git.readthedocs.io/
- MYSTRAN: https://github.com/MYSTRANsolver/MYSTRAN (MIT licence).
