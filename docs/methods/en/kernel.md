# Kernel methods

The kernel (`feab/kernel/`) is the own finite element code of FEAB: elements, assembly, loads, stresses, heat, mass and the
interface to the solver. It has no equation solver and no eigensolver of its own ([solvers](solvers.md)).

| Topic | Entries |
|---|---|
| Elements and materials | [tet10](#tet10), [hex20](#hex20), [orthotropic_material](#orthotropic_material), [temperature_dependent_material](#temperature_dependent_material) |
| Supports and equations between nodes | [constraint_elimination](#constraint_elimination), [rigid_body_elimination](#rigid_body_elimination), [element_blocks](#element_blocks) |
| Loads and stresses | [load_integration](#load_integration), [recovery](#recovery), [thermal_strain](#thermal_strain), [mass](#mass) |
| Heat | [heat_conduction](#heat_conduction), [convection_film](#convection_film), [contact_conductance](#contact_conductance), [radiation_film](#radiation_film), [cavity_radiation](#cavity_radiation), [solar_load](#solar_load) |
| Trust in the result | [memory_plan_precision](#memory_plan_precision), [equilibrium_checks](#equilibrium_checks), [mesh_convergence](#mesh_convergence), [mesh_quality](#mesh_quality) |

- Numba compiles the kernel functions to machine code on their first use and stores them in a cache on the disk. After an installation
  or an update the window compiles them beside your work, in about a minute. Only an analysis started sooner, or without the
  window, waits for it.
- Many functions run on several threads. One thread forms each row of the matrix, always in the order of the elements. So the
  result does not depend on the number of threads, bit for bit.

## tet10

### Purpose
The ten-node tetrahedron, the only volume element of the own kernel. It carries the structural analyses (3 DOFs per node) and
the heat analyses (1 DOF per node). Meshes of hexahedra and wedges go to CalculiX, see [hex20](#hex20).

### Method
Nodes in the CalculiX C3D10 order: corners 0-3, then the mid-side nodes of the edges 01, 12, 20, 03, 13, 23.
Quadratic Lagrange shape functions with u = 1 - r - s - t:

```
corners:         u (2u - 1)   r (2r - 1)   s (2s - 1)   t (2t - 1)
mid-side nodes:  4ur   4rs   4su   4ut   4rt   4st
```

| Integral | Rule | Exact for |
|---|---|---|
| Stiffness, conductivity, body force, thermal force, stresses | 4 Gauss points, weight 1/24 each, barycentric (a, b, b, b) and permutations, a = 0.5854101966249685, b = 0.1381966011250105 | degree 2 [1]: B^T C B of a straight element |
| Mass, heat capacity | 64 points: 4 x 4 x 4 Gauss-Legendre points collapsed from the cube [4, 5] | degree 5: N_i N_j (degree 4) of a straight element |
| Faces (tri6) | 6 points (Dunavant) [6] | degree 4 |

The collapse (Duffy) map of the 64 points, with its Jacobian in the weights; n points per direction are exact to degree 2n - 3:

```
(a, b, c) -> (a, b (1 - a), c (1 - a)(1 - b))      Jacobian (1 - a)^2 (1 - b)
```

Isotropic elasticity, Voigt order xx yy zz xy xz yz with engineering shear strains:

```
lambda = E nu / ((1 + nu)(1 - 2 nu))      mu = E / (2 (1 + nu))
```

### Why this option
- A quadratic tetrahedron meshes any CAD solid automatically and does not lock in bending.
- The 4-point rule is the rule of CalculiX C3D10 [2, 3]. Results on the same mesh can be compared directly.
- A higher rule for the stiffness gives no gain on straight elements and would spoil that comparison.
- The collapsed Gauss rule is easy to generate for any order. Symmetric rules with fewer points exist but are not needed.

### Internal procedure
- Curved elements (mid-side nodes on curved faces) have a variable det J. The rules are then not exact; the error falls with the
  mesh size.
- A straight-sided element takes its mass as det J times one reference matrix. The result is the same as with the 64 points.
- det J of the stiffness is checked at the 4 Gauss points only. The check of the mesh also looks at the corners, see
  [mesh_quality](#mesh_quality).

### Checks
det J <= 0 at a Gauss point: `ElementError` "inverted or degenerate element" with the smallest value of all elements.

### Validation

| Test | Case | Limit |
|---|---|---|
| `tests/test_static.py::test_uniform_tension_is_exact` | patch test | displacements and stress 1e-9, shear stresses 1e-8 |
| `tests/test_static.py::test_cantilever_tip_deflection` | Timoshenko beam, two elements over the depth | 2 % |
| `tests/test_dynamics.py::test_lumped_mass_is_positive_and_exact` | total mass | 1e-12 |

### Sources
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7th edition. Butterworth-Heinemann, 2013. (not verified)
2. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.22, section "Ten-node tetrahedral element (C3D10)". https://www.dhondt.de/ccx_2.22.pdf
3. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.
4. M. G. Duffy: Quadrature over a pyramid or cube of integrands with a singularity at a vertex. SIAM Journal on Numerical Analysis 19 (6), 1260-1262, 1982.
5. A. H. Stroud: Approximate Calculation of Multiple Integrals. Prentice-Hall, Englewood Cliffs NJ, 1971 (conical product rules).
6. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. International Journal for Numerical Methods in Engineering 21, 1129-1148, 1985.

## hex20

### Purpose
Quadratic hexahedra and wedges for parts that a structured mesh can fill: blocks, extrusions, revolutions of a block.
CalculiX solves them; the own kernel stays tet10 only. The analyses that take them:

- `static` and `modal`, solved in CalculiX instead of the own kernel;
- `nonlinear_static` and `nonlinear_dynamic`.

### Method

| Mesh setting | Meaning |
|---|---|
| `element` | `tet10` (default) or `hex20` |
| `hex_full_integration` | false (default): C3D20R; true: C3D20 |

Gmsh makes every volume transfinite (`feab/mesh/worker.py`), with incomplete second order (serendipity):

| Volume | Element | CalculiX |
|---|---|---|
| 6 four-sided faces | 20-node hexahedron, 8-node faces | C3D20R or C3D20 |
| 2 three-sided and 3 four-sided faces | 15-node wedge, 6-node ends | C3D15 |

- The element size (`size`, `part_sizes`) gives the number of nodes of a curve. Opposite curves of a four-sided face share one
  number: the largest wins.
- The triangle of a wedge has a collapsed corner. Its two curves at that corner and the matching corner of the other triangle get
  the same number of nodes.
- The mesh stores the CalculiX node order. It is also the VTK order (cell types 25 and 26) that `export_results` writes.

Edges of the mid-side nodes (the corners are the same):

| Element | Gmsh | CalculiX |
|---|---|---|
| hexahedron, nodes 8-19 | 01 03 04 12 15 23 26 37 45 47 56 67 | 01 12 23 30 45 56 67 74 04 15 26 37 |
| wedge, nodes 6-14 | 01 02 03 12 14 25 34 35 45 | 01 12 20 34 45 53 03 14 25 |

Loads stay the consistent nodal forces of FEAB (`*CLOAD`):

| Load on | Gauss rule |
|---|---|
| 8-node face | 3 x 3 |
| 6-node end of a wedge | 6 points |
| volume of a hexahedron | 3 x 3 x 3 |
| volume of a wedge | 6 x 3 |

The derivatives of the shape functions come from the complex step [4].

### Why this option
- A structured hex20 mesh carries bending with fewer nodes than tet10 and gives smooth stresses in thin walls.
- CalculiX has the elements, so FEAB needs no own hexahedron stiffness. The loads, the reactions and the equilibrium check are the
  same as for tet10.
- A mixed tet / hex mesh is not possible: a quad8 face cannot meet a tet10 face without pyramids, which CalculiX does not have.
- FEAB sets the transfinite mesh itself. Gmsh `setTransfiniteAutomatic` skips 5-sided volumes; the own set-up also makes wedges
  and names the volume it cannot structure.

### Internal procedure
- FEAB writes the linear deck and reads the displacements, the reactions and the nodal stresses of CalculiX
  (`feab/analyses/_hex.py`). The own equilibrium check follows.
- `modal`: the frequencies and shapes are those of CalculiX. The participation factors and effective masses use lumped nodal
  masses, so they are an estimate.
- The view draws an 8-node face as 6 linear triangles.

Refused on a hex mesh, with an error that asks for a tet10 mesh:
- every other analysis type, and a prestressed base state in `static` or `modal`;
- bolts, welds, contacts, compression-only supports and tied faces;
- refinement spheres, face sizes and imprints;
- the commands for the error estimate, adaptive and hot-spot refinement, convergence, paths, section forces, cracks, bolts, welds
  and the cross-check.

### Checks
- A volume that is not a 6-sided or 5-sided block: "hex20 cannot structure volume N (part P)".
- Another element type in a volume after meshing: the same kind of error.

### Validation
`tests/test_hex20.py`:

| Case | Deviation | Limit |
|---|---|---|
| Mixed hexahedra and wedges: volume and surface area; force and weight resultants exact | | 1e-12 |
| Patch test, 2 x 2 x 2 hex20 with a moved middle node; patch test of wedges | | displacement 1e-6, stress 1e-4 |
| Cantilever, C3D20R and C3D20 against tet10 | 1e-4 | 2e-3 |
| The same cantilever against Timoshenko | 0.8 % (the clamped end) | 2 % |
| Triangular prism under force, pressure and gravity against tet10 | 1.7e-4 | 5e-3 |
| First four frequencies of a box against tet10 | 1e-4 | 2e-3 |

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.22, sections "Twenty-node brick element (C3D20)" and
   "Fifteen-node wedge element (C3D15)". https://www.dhondt.de/ccx_2.22.pdf
2. C. Geuzaine, J.-F. Remacle: Gmsh Reference Manual, sections "Node ordering" and "Transfinite meshes". https://gmsh.info/doc/texinfo/gmsh.html
3. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7th edition. Butterworth-Heinemann, 2013 (serendipity elements). (not verified)
4. J. R. R. A. Martins, P. Sturdza, J. J. Alonso: The complex-step derivative approximation. ACM Transactions on Mathematical Software 29 (3), 245-262, 2003.

## orthotropic_material

### Purpose
Elasticity with different moduli along three normal axes: fibre composites, wood, rolled or printed materials. The coordinate
systems that turn the material also serve the supports and loads in local axes.

### Method
Coordinate system: an origin, a z axis and an x axis that is made normal to z; y = z x x.
- Rectangular: the same axes everywhere.
- Cylindrical: at a point, e_r from the axis to the point, e_theta = e_z x e_r, e_z. A point on the axis takes the x axis as e_r.

| Field of the material | Meaning |
|---|---|
| `model` | `orthotropic` |
| `E`, `E2`, `E3` | E1, E2, E3 |
| `nu`, `nu13`, `nu23` | nu12, nu13, nu23 |
| `G12`, `G13`, `G23` | shear moduli |
| `k`, `k2`, `k3` | conductivity along the axes; `k2`, `k3` 0 = `k` |
| `orientation` | rectangular coordinate system of the axes 1 2 3 = x y z; empty = global |

Compliance in the material axes, Voigt order 11 22 33 12 13 23 with engineering shear, C = S^-1 [1]:

```
S11 = 1/E1        S22 = 1/E2        S33 = 1/E3
S12 = -nu12/E1    S13 = -nu13/E1    S23 = -nu23/E2
S44 = 1/G12       S55 = 1/G13       S66 = 1/G23
```

The rows of R are the material axes in global coordinates, and T transforms the strains, eps_local = T eps_global:

```
C_global = T^T C T                    (the strain energy eps^T C eps is the same in both axes [2])
K_global = R^T diag(k, k2, k3) R
```

### Why this option
- The elements take a full 6 x 6 matrix per material. So every structural analysis of solids takes an orthotropic material
  unchanged.
- One orientation per material keeps the data small. A material along a cylindrical system (wound tubes) needs a matrix per
  element; it is refused.
- The thermal expansion stays isotropic (one alpha), because the thermal force takes one alpha per material.

### Internal procedure
- CalculiX gets the matrix as `*ELASTIC, TYPE=ANISO` with 21 constants [3], Nastran as MAT9 in its order x y z xy yz zx. So a
  comparison with these programs uses exactly the matrix of FEAB.
- Solid parts take the material in structural and heat analyses. The plies of a layered shell can also be orthotropic, see
  [shells: shell_layup](shells.md#shell_layup).
- Other shell parts and 2D sections take isotropic materials in the structural analyses only; an error names the material.

### Checks
- `SchemaError`: a value of E, E2, E3, G12, G13, G23 that is not > 0; an orientation that does not exist or is not rectangular;
  the x axis of a coordinate system parallel to z.
- `DiscretizationError`: a compliance that is not positive definite. The conditions:

```
nu12^2 < E1/E2      nu13^2 < E1/E3      nu23^2 < E2/E3
1 - nu12 nu21 - nu23 nu32 - nu13 nu31 - 2 nu21 nu32 nu13 > 0
```

### Validation
`tests/test_orthotropic.py`:
- equal constants give the isotropic matrix to 1e-12; the terms of the compliance; the conductivity in the material axes;
- the strain energy does not change under a random rotation; axis 1 along global y gives E1 along y;
- uniform tension of a block along x and y, with and without rotation, is exact (patch test, 1e-9);
- the cards of CalculiX and Nastran;
- a skew material: statics and the first two natural frequencies equal those of CalculiX on the same mesh.

### Sources
1. R. M. Jones: Mechanics of Composite Materials, 2nd edition. Taylor & Francis, 1999, chapter 2. (not verified)
2. T. C. T. Ting: Anisotropic Elasticity. Oxford University Press, 1996, chapter 2 (transformation of the elasticity). (not verified)
3. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.22, *ELASTIC (TYPE=ANISO). https://www.dhondt.de/ccx_2.22.pdf

## temperature_dependent_material

### Purpose
Properties that change with the temperature (steels above 300 degC, aluminium, polymers), given as a table. FEAB evaluates the
table wherever the analysis knows the temperature. Where it does not, it uses the constants and warns.

### Method
`temperature_table` of the material has rows of `T` and any of `E`, `nu`, `alpha`, `k`, `cp`, `Re`, `Rm`.
- An empty cell: the property is not given at that temperature.
- Each property is linear between its own rows and constant below the first and above the last, as in CalculiX and Abaqus [1].
- A property that no row gives is the constant of the material. An empty table changes nothing.
- 12 materials of the library have a table; those of S235, S275 and S355 come from EN 1993-1-2 [3].

**`alpha` must be the secant value from the T_ref of the temperature load.** Handbooks list it from 20 degC. The thermal strain [1]:

```
eps_th = alpha(T) (T - T_ref)
```

Every element takes its properties at its volume mean temperature, exact for a straight tet10:

```
T_e = -1/20 sum T_corner + 1/5 sum T_mid
```

What each analysis evaluates:

| Analysis or assessment | Temperature | Properties |
|---|---|---|
| `static`, `nonlinear_static`, `nonlinear_dynamic` | T_ref + dT of the temperature load; a case without one: T_ref | E, nu, alpha; the nonlinear types also the hardening at Re(T) |
| `heat`, `transient_heat` | the solution | k(T), cp(T) |
| `modal`, `buckling` | the case of the linked static base state | E, nu, alpha per element |
| `modal` without a base state, `shell_static`, `shell_modal`, `twod_modal` | setting `material_temperature` [degC], all parts | E, nu, alpha per material; the setting itself gives no thermal strain |
| `harmonic`, `random_vibration`, `response_spectrum` | that of the modal basis | E, nu per element |
| `twod_static` with `twod_temperature` | heated parts T_ref + dT, other parts T_ref (setting `T_ref`, default 20 degC) | E, nu, alpha per case and part |
| `transient`, `explicit_dynamics` with a temperature load | T_ref | E, nu, alpha at T_ref, with a warning |
| Safety factors, plasticity assessment, margins, welds, fatigue from a static source | node temperatures of the result | Re(T), Rm(T), E(T) |
| `topology`, `arc_length`, frames, frame members, plies of layups, bolt property classes | none | the constants, with a warning |

Heat with k(T) and cp(T):
- Steady: Picard iteration, T_n+1 = K(T_n)^-1 F, in the loop and with the tolerances of the radiation
  ([analyses: heat](analyses_statics.md#heat)). Radiation keeps its Newton tangent.
- Transient, implicit: Picard iteration in every step. cp is the enthalpy secant below, so every step stores exactly the enthalpy
  change of each element.
- Transient, explicit: k and cp at the temperatures of the start of each step, kept over its sub-steps. The stable step takes the
  largest k and the smallest cp of the whole table.

```
cp_secant = (H(T_n+1) - H(T_n)) / (T_n+1 - T_n)      H = int cp dT
```

Assessments with a table:
- fatigue: Rm(T) of the hottest assessed case at each node, in the mean-stress correction, the S-N estimate S_D = 0.5 Rm(T) and the
  strain-life estimate, which also takes E(T);
- welds: f_u and f_y are the smallest Rm(T) and Re(T) on the weld lines; values given by the user and the filler class stay;
- plasticity: E(T) for the Neuber and Glinka curve;
- margins (module feab-space): Re(T), Rm(T) at every node; a combination takes the hottest of its cases.

### Why this option
- One temperature per element keeps one elasticity matrix per element. The error is that of a piecewise constant property and falls
  with the element size (slab with k(T): 0.6 % with 4 elements, 0.16 % with 10).
- Picard instead of Newton for k(T): the exact tangent is not symmetric and the solver factors symmetric matrices. Picard converges
  linearly, about 10 iterations when k doubles over the range.
- cp at T_n+1 alone would not conserve the energy of a step.

### Internal procedure
- Load cases with the same temperature field share one stiffness. Other fields are solved one after another.
- CalculiX gets `*ELASTIC` and `*EXPANSION, ZERO=T_ref` at the points of the table, and the temperatures T_ref and T_ref + dT.
- The nonlinear types also get `*PLASTIC` at every point of the Re column, the hardening curve scaled to Re(T), for
  isotropic, kinematic and combined hardening [1].
- Forces and stresses that an assessment rebuilds from the displacements use the E, nu and alpha of the solution.
- `info["temperature_dependent"]` of the result says what was evaluated.

Not covered:

| Case | What FEAB does |
|---|---|
| k(T), cp(T) with a time curve of a prescribed temperature, or in the explicit scheme with radiation | error |
| k(T), cp(T) on a shell part of a heat analysis | error; use constants or a solid part |
| Several temperature fields together with bolts, springs or load combinations | error |
| The field in `transient` and `explicit_dynamics` | values at T_ref, a warning |
| Strength of bolt property classes, plies and frame members | constants, a warning |
| Shear parameters of the strain-life critical plane | sigma_y = Re |
| A CalculiX heat deck (`*CONDUCTIVITY`, `*SPECIFIC HEAT`) | not written |

### Checks
`SchemaError`:
- the temperatures do not rise from row to row; no row gives a property;
- E, k or cp not positive; nu outside -0.99 to 0.4999;
- E or nu in the table of an orthotropic material;
- a k or cp column without a positive constant k or cp.

`DiscretizationError`:
- temperature loads with different T_ref in one analysis;
- several temperature fields with bolts, springs or combinations;
- a `material_temperature` that is not a number.

Other errors: `material_temperature` together with a temperature-dependent base state in `modal`; assessed cases of bolts or welds
with different temperature fields.

`check_setup` gives the warning `temperature_table` with the reason when an analysis uses the constants or the values at T_ref.
The result repeats it.

### Validation
`tests/test_temperature_dependent.py`:

| Case | Limit |
|---|---|
| Interpolation, enthalpy and element mean; an empty table gives the same file and results | exact |
| Steady slab, k = k0 (1 + beta T), 10 elements, against the Kirchhoff solution [2] | temperature 0.16 % (measured), flux 1 % |
| Transient with cp(T) against the backward Euler enthalpy balance | 1e-4 |
| Free bar alpha(T) (T - T_ref) L; held bar -E(T) alpha(T) dT | exact |
| Bar with a linear temperature against the 1D integral | 1 % |
| The same model in CalculiX | displacements 1e-7, von Mises 1e-5 |
| Re(T), Rm(T) in the safety factors and the plasticity assessment | |

`tests/test_temperature_coverage.py`:

| Case | Limit |
|---|---|
| Heated bar, frequencies from the base state against a constant E(320 degC); ratio sqrt(E(T) / E) | 1e-6 |
| The same with `material_temperature` | 1e-9 |
| Heated column with a held foot, buckling factor against E(320) | 1e-6 |
| Harmonic response over the heated basis, von Mises | 1e-5 |
| Shell strip at 320 degC against E(320), own solver and CalculiX | 1e-6 |
| Held 2D strip, sigma = -E(T) alpha(T) dT / (1 - nu), both solvers | 1e-4 |
| `twod_modal`, ratio sqrt(E(T) / E) | 1e-6 |
| Margins with Re(T), Rm(T) | exact |
| Error estimate eta of a uniform heated stress | 1e-6 |
| Explicit against Crank-Nicolson heat with k(T), cp(T) | 1 % of the rise |

The same file tests explicit dynamics at T_ref, the weld strengths, the S-N estimate of Rm(T), combined hardening per temperature
in the deck and the warnings.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.22, *ELASTIC, *EXPANSION (ZERO), *PLASTIC, *INITIAL CONDITIONS. https://www.dhondt.de/ccx_2.22.pdf
2. M. N. Ozisik: Heat Conduction, 2nd edition. Wiley, 1993, chapter 11 (Kirchhoff transformation). (not verified)
3. EN 1993-1-2: Design of steel structures, structural fire design, 3.2 (temperature-dependent E, fy, alpha, k, cp of steel). (not verified)

## constraint_elimination

### Purpose
Supports and prescribed values are taken out of the equations. The solver gets only the free DOFs, in structural and heat analyses.

### Method
Free DOFs f, held DOFs c with the prescribed values g:

```
K_ff u_f = F_f - K_fc g
```

- FEAB adds the term K_fc g to the right-hand side element by element. It never builds the full matrix.
- The matrix is stored as the upper triangle in CSR (row <= column, int32 indices).
- The reactions come from the internal forces, see [recovery](#recovery).

Prescribed values:

| Where | Value |
|---|---|
| All analyses | zero or a given value, constant in time |
| `transient_heat` | also a time curve of a prescribed temperature |
| `nonlinear_static` | also a value per load case: `case_displacement`, `remote_displacement` |

### Why this option
- The matrix stays symmetric positive definite and is smaller than the full one [1].
- Lagrange multipliers make the system indefinite; in FEA Studio rslab needed special settings for such systems [2].
- A penalty changes the conditioning and the accuracy of the reactions.
- rslab reads the stored upper triangle without a copy.

### Internal procedure
- A DOF held by two supports belongs to the first one; the second gets no reaction from it. When the two values differ, the first
  stays and a warning says so.
- A DOF that an equation already ties stays tied, with a warning.
- Equations between nodes are eliminated in the same way, see [rigid_body_elimination](#rigid_body_elimination).

### Checks
- A structural analysis without a support is refused. A held remote support and springs also count as a support. A free body is
  allowed in `modal`, `model_check`, `shell_modal`, `twod_modal` and `frame_modal`.
- A heat analysis is refused when nothing defines the temperature level: no prescribed temperature, convection, radiation or open
  cavity.
- A singular matrix stops the factorization ([solvers: rslab](solvers.md#rslab)).

### Validation
`tests/test_static.py`:
- `test_assembly_is_deterministic`: two assemblies are equal bit for bit;
- `test_prescribed_displacement_and_two_cases`: stress from a prescribed displacement to 1e-9.

### Sources
1. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014. (not verified)
2. FEA Studio project notes (`CLAUDE.md`, F13 step 1b: elimination instead of Lagrange multipliers); not a publication.

## rigid_body_elimination

### Purpose
Equations between nodes: a dependent DOF follows other DOFs. FEAB uses them for:

| Feature | Equation |
|---|---|
| Bearing faces of an FE `bolt` | the face is a rigid body |
| `remote_force`, `remote_support`, `remote_displacement`, `point_mass` on a rigid face | the face is a rigid body with a reference point |
| `tied`, `cyclic_symmetry` | a node follows the shape functions of the other face |
| Supports in local axes: `cylindrical_support`, `displacement` in a coordinate system | the held direction is a combination of the DOFs of one node |

### Method
The masters are DOFs of the mesh or of extra nodes outside it. A master held by a support moves its value into the offset c.
All equations form u = T w + c with the independent unknowns w:

```
u_d = sum_k a_dk u_k + c_d
T^T K T w = T^T (F - K c)                                 [1, 2]
```

- Rigid body: every node of the face follows the displacement u_ref and the rotation theta of a reference point p:
  u = u_ref + theta x (x - p).
- A reference point is free, or a remote support holds some of its components.
- With a temperature change the bearing face of a bolt expands with the mean dT of its nodes. The offset
  alpha dT_mean (x - p) is added in each load case.
- The beam of a bolt is a 12 x 12 matrix between two reference points.
- A rigid mass m with its centre of gravity at p + r and the inertia J_cg gives an exact 6 x 6 mass at the reference point:

```
m A^T A + diag(0, J_cg)        A = [I, -[r]x]        (u_cg = u_ref + theta x r)
```

### Why this option
- Lagrange multipliers make the system indefinite. In FEA Studio rslab factored such a system only with special settings [3].
- A penalty changes the conditioning and the accuracy, and its value is a guess.
- The elimination makes the system smaller and keeps one rule for supports and equations.

### Internal procedure
- The matrix gets the products of each element directly, in the order of the elements, so the result is deterministic. A model
  without equations keeps the plain assembly.
- The mass matrix and the geometric stiffness are reduced with the same T.
- The equilibrium check takes the residual of the reduced equations, T^T (F_int - F), with the end forces of the beams.

### Checks

| Conflict | FEAB |
|---|---|
| A node in two rigid bodies (the faces touch), or tied by another feature | error |
| A master that is itself dependent | error |
| The bearing face of a bolt touches a support | error |
| The rigid face of a remote load, a remote support or a point mass touches a support | the held components stay held, the others follow the body |
| A `tied` or `cyclic_symmetry` DOF that is already held or tied | it keeps that condition; a note gives the number |

Equations work in `static`, `modal`, `buckling`, `model_check`, `harmonic`, `random_vibration`, `response_spectrum`, `transient`,
`explicit_dynamics`, `nonlinear_static` and `nonlinear_dynamic`. CalculiX gets them as `*EQUATION`. `topology` and `arc_length`
refuse them.

### Validation
`tests/test_fe_bolt.py`:
- `test_the_reduced_matrix_and_solution_equal_the_explicit_dense_elimination`: the reduced matrix and the right-hand side with
  prescribed values to 1e-12, the solution to 1e-13, zero residual;
- `test_conflicts_of_the_constraint_equations_are_refused`.

### Sources
1. C. A. Felippa: Introduction to Finite Element Methods, lecture notes, University of Colorado Boulder, chapter 8
   "MultiFreedom Constraints I" (master-slave elimination). (not verified)
2. R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt: Concepts and Applications of Finite Element Analysis, 4th edition. Wiley, 2002, chapter on constraints. (not verified)
3. FEA Studio project notes (`CLAUDE.md`, F13 step 1b part 1: constraints eliminated, not added as equations;
   `fea_core/assembly/reduction.py`); not a publication.

## load_integration

### Purpose
Loads become consistent nodal forces (or nodal heats) by Gauss integration over the curved faces and the volumes.

### Method

| Load | Nodal value |
|---|---|
| Traction t | integral N_i t dA |
| Pressure p, positive into the body | -p integral N_i n dA, n outward |
| Force F on a selection | a uniform traction F / A, A = the integrated area |
| Acceleration a | integral N_i rho a dV |
| Heat flux q | q integral N_i dA |
| Heat flow P | a flux P / A |
| Heat generation P in parts of the volume V | P / V per volume |

The faces use the 6-point rule [2], the volumes the 4-point rule, see [tet10](#tet10).

### Why this option
Consistent forces do the correct work in a quadratic element [1]. Equal shares at the nodes of a tri6 face have wrong signs at the
corners and do not converge correctly.

### Internal procedure
- The integration follows the curvature of the faces. The resultant is exactly F, because the same rule gives the area.
- A selection loads its outer faces only. The interfaces between parts get no load.
- Heat is entered in W and W/m^2; the kernel calculates in mW and mW/mm^2.

### Checks
An empty selection and a load outside a load case are errors.

### Validation
- `tests/test_static.py::test_gravity_reaction_is_the_weight`: reaction = weight to 1e-12.
- `tests/test_heat.py`: `test_linear_conduction_is_exact`, heat flows of the faces to 1e-9;
  `test_heat_generation_gives_the_parabola`, temperature and total heat to 1e-9.

### Sources
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7th edition, 2013. (not verified)
2. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. IJNME 21, 1129-1148, 1985.

## recovery

### Purpose
The nodal stresses and the internal nodal forces from the displacements. The reactions and the equilibrium check use these forces.

### Method
The method of CalculiX C3D10 [1]:
1. Stress at the 4 Gauss points: sigma = C (B u - alpha dT (1, 1, 1, 0, 0, 0)).
2. Linear extrapolation from the Gauss points to the corners.
3. A mid-side node gets the mean of its two corners.
4. A node gets the plain average over its elements, not weighted by volume.

```
internal forces:  f = sum_q w det J B^T sigma            (= K u minus the thermal force)
von Mises:        sqrt(0.5 ((sx - sy)^2 + (sy - sz)^2 + (sz - sx)^2) + 3 (txy^2 + txz^2 + tyz^2))
```

### Why this option
- The points of the stiffness make the internal forces equal to K u. So the equilibrium check is exact up to round-off.
- The method of CalculiX allows a direct comparison of nodal stresses (in FEA Studio they agreed to 8e-6 [2]).
- A least-squares projection (as in NGSolve) deviated by up to 28 % at mid-side nodes in FEA Studio.

### Internal procedure
At a node shared by two parts the average mixes both materials. So the own solver of `static` and `twod_static` also keeps the value
of each part there:

| Output | Stress at a shared node |
|---|---|
| `probe_point`, field tables, extremes of the overview, safety factors | of the part, so a stress jump at an interface is not smeared |
| Colours of the view | plain average |
| Every result of CalculiX | plain average (CalculiX averages over all elements) |

The heat flux q = -k grad T uses the same extrapolation.

### Checks
The internal forces enter the [equilibrium check](#equilibrium_checks).

### Validation
- `tests/test_static.py::test_uniform_tension_is_exact`: stress to 1e-9, reaction to 1e-10.
- `tests/test_heat.py::test_uniform_temperature_free_and_restrained`: free expansion below 1e-6 MPa; restrained expansion
  -E alpha dT to 1e-9.

### Sources
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.
2. FEA Studio project notes (`CLAUDE.md`, `recovery.py`: agreement with CalculiX 8e-6); not a publication.

## heat_conduction

### Purpose
Conductivity and heat capacity of the elements and the heat flux, for the analyses [heat](analyses_statics.md#heat) and
[transient_heat](analyses_statics.md#transient_heat).

### Method

```
conductivity   K_ij = integral grad N_i^T k grad N_j dV       4 Gauss points
capacity       M_ij = rho cp integral N_i N_j dV              64 points
flux           q = -k grad T                                  Gauss points, extrapolated as the stresses
```

- Both matrices are exact on straight elements [1].
- k is isotropic, or a tensor from the conductivities of an [orthotropic material](#orthotropic_material).
- Prescribed temperatures g move to the right-hand side. A time curve of g in `transient_heat` also gives the capacity term
  -M_fc (g_n+1 - g_n) / dt.
- Thin parts conduct in their surface with one temperature through the thickness, see [shells: shell_heat](shells.md#shell_heat).

### Why this option
- The same elements and rules as in the structural analysis keep one mesh for heat and stress.
- The implicit time scheme needs the consistent capacity, the explicit one the lumped capacity ([mass](#mass)).

### Internal procedure

| Quantity | Input or result | Kernel (mm, s, mW, K) |
|---|---|---|
| Conductivity | W/(m K) | the same number in mW/(mm K) |
| Capacity rho cp | t/mm^3 times J/(kg K) | times 1e6 = mW s/(mm^3 K) |
| Heat flow | W | 1 mW = 1 N mm/s |
| Heat flux | W/m^2 | mW/mm^2 |

### Checks
- det J <= 0: `ElementError`.
- A material without k is refused; `transient_heat` also needs rho and cp.

### Validation
`tests/test_heat.py`:
- `test_linear_conduction_is_exact`: linear profile and flux to 1e-9;
- `test_transient_slab_against_the_fourier_series`: transient slab [2] to 0.4 % of the jump.

### Sources
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, Mineola NY, 2000.
2. H. S. Carslaw, J. C. Jaeger: Conduction of Heat in Solids, 2nd edition. Oxford University Press, 1959. (not verified)

## convection_film

### Purpose
The feature `convection` gives the heat flow h (T_ambient - T) on faces.

### Method

```
matrix  H_ij = h integral N_i N_j dA        load  h T_ambient integral N_i dA        [1]
```

The 6-point rule is exact on flat faces.

### Why this option
The film depends on the unknown temperature, so it belongs to the matrix. A steady model with convection only then has a unique
solution.

### Internal procedure
- h is entered in W/(m^2 K); the kernel uses mW/(mm^2 K) (factor 1e-3).
- A film changes the matrix, so it belongs to the analysis, not to a load case.
- In `transient_heat` the ambient temperature can have a time `curve`.
- `side` chooses the side of a thin part: `top`, `bottom` or `both`.
- The result lists the heat of each film, integral h (T_ambient - T) dA, positive into the body.

### Checks
A film in a load case is refused. The film heat enters the [heat balance](#equilibrium_checks).

### Validation
`tests/test_heat.py::test_convection_in_series`: surface temperature 20 + q/h and both heat flows to 1e-9.

### Sources
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.

## contact_conductance

### Purpose
Heat flow between two parts that are not bonded: a bolted or pressed joint, a thermal pad, a satellite unit on its panel. The heat
flow per area is h (T_slave - T_master). The conductance h [W/(m^2 K)] is the inverse of the contact resistance per area [1].

### Method
- Every integration point of a slave face is projected to the nearest point of the master faces.
- The point conducts only when a master face lies over it. So only the overlap counts, whichever side is the slave.
- N_s and N_m are the shape functions of the two faces at the two points:

```
v = [N_s, -N_m]        C = sum h dA v v^T        heat into the slave = -sum h dA v . T
```

C is symmetric and positive semi-definite. It carries no heat when both sides have the same temperature.

### Why this option
- The two meshes need not match. A mortar method would need the clipped overlaps of the faces.
- The edges of the master faces cut a slave face, so the integrand has kinks there. FEAB uses the 6-point rule on 4 x 4
  sub-triangles of each slave face; the error falls quickly with this division.
- Joint data give a constant h (VDI 2230, ECSS-E-HB-31-01 [2]). An h that depends on the pressure would need the structural
  contact pressure.

### Internal procedure
- "Over it" means: the projection lies beside the normal of the slave face by at most 1 % of the face size + half of the gap.
  When it lies on the free edge of the master, only 1 % of the gap is allowed.
- The conductance works in `heat` and `transient_heat`. Its heat is internal: it enters the balance at the nodes, not as the heat
  of a condition.

| Result | Meaning |
|---|---|
| `info["conductance_area_mm2"]` | coupled area and whole area of the slave |
| `info["contact_conductance_W"]` | heat across each pair |

### Checks

| Case | FEAB |
|---|---|
| The slave and the master are the same selection, or h <= 0 | `SchemaError` |
| The faces share mesh nodes (bonded parts have one temperature already) | error |
| No master face over the slave faces | error |
| Less than 99 % of the slave area coupled | warning with the share |
| A structural analysis | refused |

### Validation
`tests/test_heat.py`:

| Test | Limit |
|---|---|
| `test_contact_conductance_in_series_on_non_matching_meshes`: two cubes, 2 x 2 and 3 x 3 faces at the interface | temperatures and the jump q / h 1e-8 degC, heat 1e-9 |
| `test_contact_conductance_in_a_transient_reaches_the_steady_state` | the same steady state |
| `test_contact_conductance_only_where_the_faces_lie_over_each_other`: a foot 10 x 10 on a panel 20 x 20 | h x 100 mm^2 with either side as the slave |
| `test_contact_conductance_of_faces_apart_is_an_error_and_a_partial_one_a_warning`, `test_contact_conductance_refusals` | |

### Sources
1. F. P. Incropera, D. P. DeWitt: Fundamentals of Heat and Mass Transfer. Wiley (thermal contact resistance).
2. ECSS-E-HB-31-01 Part 3A: Thermal design handbook, thermal contact conductance. (not verified)

## radiation_film

### Purpose
The feature `radiation` gives the heat flow eps sigma (T_a^4 - T^4) between faces and a large ambient that the faces see completely
(view factor 1). For radiation between faces of the model use [cavity_radiation](#cavity_radiation).

### Method
T = sum N_j T_j + 273.15 (K) at the 6 points of the face rule:

```
nodal heat   f_i = integral N_i eps sigma (T_a^4 - T^4) dA
tangent      H_ij = -d f_i / d T_j = integral 4 eps sigma T^3 N_i N_j dA        (radiation film coefficient 4 eps sigma T^3 [1])
```

sigma = 5.670374419e-8 W/(m^2 K^4) (CODATA 2018, exact [2]), in the kernel 5.670374419e-11 mW/(mm^2 K^4).

### Why this option
- The exact tangent gives the quadratic convergence of Newton [3]. The secant film eps sigma (T^2 + T_a^2)(T + T_a) converges only
  linearly.
- The points are those of the convection film, so one set of face data serves both.

### Internal procedure
- The emissivity is grey and diffuse, one value per condition; 0 removes the condition.
- The ambient can have a time `curve` in `transient_heat`; `side` chooses the side of a thin part.
- The iterations: [analyses: heat](analyses_statics.md#heat), [analyses: transient_heat](analyses_statics.md#transient_heat).
- The integrand is not a polynomial. On a face with a non-uniform temperature the 6-point rule has an error that falls with the
  mesh size.

### Checks
- Refused: an emissivity outside 0 to 1, an ambient at or below absolute zero, a face that is also in a `cavity_radiation`.
- A face point at or below 0 K stops the Newton step.
- The radiation heat enters the [heat balance](#equilibrium_checks).

### Validation
`tests/test_radiation.py`:
- `test_plate_radiating_from_one_face_matches_the_1d_balance`: uniform face temperature, T to 4e-12 K;
- `test_energy_balance_with_radiation_only_level`: radiation heat = generation to 1e-9.

### Sources
1. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6th edition. Wiley, 2007 (radiation exchange of a small surface with large surroundings). (not verified)
2. E. Tiesinga, P. J. Mohr, D. B. Newell, B. N. Taylor: CODATA recommended values of the fundamental physical constants: 2018. Reviews of Modern Physics 93, 025010, 2021 (sigma = 5.670374419e-8 W/(m^2 K^4), exact).
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nonlinear heat transfer, Newton-Raphson iteration). (not verified)

## cavity_radiation

### Purpose
Grey diffuse radiation between the selected faces of one enclosure (cavity), with shadows, for example between the panels and boxes
inside a satellite. An open enclosure also radiates to space.

**Select every face that can block the view.** Only the faces of the enclosure cast shadows.

### Method

| Setting | Default | Meaning |
|---|---|---|
| `selections` | | faces of the enclosure |
| `emissivity` | | one value, or one per selection |
| `sides` | | sides of thin parts |
| `closed` | false | true: no heat goes to space |
| `space_temperature` | -270.15 degC (3 K) | temperature of space for an open enclosure |
| `patch_size` | 0 | size of the patches [mm]; 0 = one patch per mesh face |
| `max_patches` | 4000 | limit of the number of patches |
| `rays` | 16 | sample rays per pair; 0 = no shadows |
| `curve` | | time curve that multiplies `space_temperature` in `transient_heat`; `heat` uses factor 1 |

1. Facets and patches: every mesh face is split into 4 flat triangles. A patch joins faces of one selection that lie in one cube of
   side `patch_size` and point the same way. A patch has one temperature and one radiosity.
2. View factor of a pair of patches [1, 2]. The inner integral is exact for a flat polygon (contour formula [1, 3]), after a clip by
   the tangent plane of the point. The outer integral has 3 points per facet:

```
F_PQ = 1/A_P sum_a integral_a F_dA->Q dA
F_dA->Q = 1/(2 pi) sum_k gamma_k n . (R_k x R_k+1) / |R_k x R_k+1|
```

3. Shadows: the view factor times the visible share of `rays` fixed sample rays between the patches (Moller-Trumbore [4]).
4. Reciprocity and closure [1]: A F is made symmetric. A closed enclosure is scaled until every row sum of F is 1 (to 1e-13). In an
   open one only sums above 1 are scaled; the rest, F_space = 1 - sum, goes to space.
5. Net radiation method [1, 2] with the irradiation H, the emissive power E_b = sigma T^4 of a patch (mean over its area) and E_s of
   space:

```
J = eps E_b + (1 - eps) H        H = F J + F_space E_s
net heat out  q = A eps (E_b - H) = Q E_b - c E_s
```

Q is a constant dense matrix. The heat of a patch goes to its nodes with weights that sum to 1, so no heat is lost.

### Why this option
- The contour formula is exact also for touching and perpendicular patches, where a double Gauss rule (1/r^2) is poor.
- The hemicube has aliasing. The noise of Monte Carlo view factors falls only with 1/sqrt(N).
- Q is computed once per model; every Newton iteration and time step then costs only products with it.
- After the correction a closed enclosure conserves energy exactly at any temperatures.

### Internal procedure
- A facet of size h at the distance d < 2h is refined into 4^k sub-triangles, k = 1 + ceil(log2(h / d)), at most k = 4.
- A patch of more than 4 facets gets four times the rays, spread over its whole area. A patch over a whole wall still has an error
  of about 0.05 in the factor of a partial shadow.
- A pair with both view factors below 1e-5 is not ray tested. Neither is a pair that nothing can block, because the selections are
  convex bodies or an outer shell around everything. The second rule does not change the result.
- The heat of the cavity couples all its nodes, so the exact tangent is dense. The factored matrix gets only its local part. GMRES
  [5] on the full tangent gives the correction (relative tolerance 1e-12, restart 40, at most 5 restarts), with the factor as the
  preconditioner.
- The explicit transient takes the Gershgorin bound of the cavity for its stable step.
- Memory: Q takes 8 np^2 bytes for np patches (4000: 0.13 GB). The peak during the build is about 6 times more (4000: about 0.8 GB,
  an estimate, not measured).

`info["cavity_radiation"]` reports the patches, facets, rays and blocked pairs, the errors of reciprocity and closure before the
correction, the iterations of the scaling, the times and the memory.

### Checks
- Read the closure error: more than a few per cent means a coarse mesh, too few rays or a "closed" enclosure that leaks.
- Refused: an emissivity outside 0 to 1, a wrong number of emissivities, all emissivities 0.
- Refused: a face in two selections, in two cavities or also in `radiation` (it would radiate twice).
- Error: a space temperature below absolute zero, also at a point of the curve; more than `max_patches` patches; a patch of a closed
  enclosure that sees no other patch (its normals point out of the cavity).
- The heat enters the [heat balance](#equilibrium_checks).

### Validation
`tests/test_cavity_radiation.py`, view factors against the catalogue [3]:

| Case | Limit |
|---|---|
| Parallel squares 10 x 10 at 5, F = 0.415253 | 1e-6 |
| Perpendicular rectangles 10 x 6 and 10 x 4 with a common edge | 5e-3 |
| Coaxial discs r 5 and 8 at 6 (48-sided polygons of the same area) | 1e-2 |
| Closed cube, opposite and adjacent faces | 5e-3; closure before the correction 5e-3, after 1e-12 |
| Sphere in a sphere, r 4 and 10: F_12 = 1, F_21 = A_1 / A_2 | closure before the correction 0.05 |

Heat flows:

| Case | Deviation or limit |
|---|---|
| Plates 1000 x 1000 at 2 against sigma (T1^4 - T2^4) / (1/eps1 + 1/eps2 - 1) | +1.6 % (the open edges see black space); 8e-4 against the network with the catalogue factor; facets 125 times the gap |
| Squares 10 x 10 at 5, open to space at 3 K, against the network by hand | 1e-4; black faces 1e-5 |
| Concentric spheres, q = sigma A1 (T1^4 - T2^4) / (1/eps1 + A1/A2 (1/eps2 - 1)) [2] | 2e-3; energy balance 1e-12 |
| Concentric cylinders, L/r2 = 40, open ends, the same formula | 1e-2 |
| Two plates: conduction + cavity + space, steady | network 1e-5, heat balance 1e-8 |
| The same, transient to the steady state | 1e-3 |
| Explicit against backward Euler | 1e-2 of the rise (measured 4e-3) |
| Time curve: space at 100 degC times 2 against space at 200 degC | 1e-12 |

- `test_space_temperature_time_curve_in_transient_heat` also tests a ramp, factor 1 in the steady analysis and the refusal below
  absolute zero.
- Partial shadow (`test_half_a_screen_between_patches_of_many_facets`): squares 10 x 10 at 5, a screen over one half at mid height,
  F = 0.2071 (Monte Carlo). **Keep the patches small against the shadows:**

| `patch_size` | 0 | 2.5 mm | 5 mm | one patch per square, 16 rays |
|---|---|---|---|---|
| Error | 0.3 % | 2 % | 4 % | 12 % |

- Speed: a sphere in a sphere with 2560 patches, 10240 facets and 16 rays takes 11.5 s (view factors 6.5 s, shadows 2.2 s). Without
  the shape test of the selections it took 42.6 s, with the same view factors bit for bit.

### Sources
1. J. R. Howell, M. P. Menguc, R. Siegel: Thermal Radiation Heat Transfer, 6th edition. CRC Press, 2015 (view factors, contour integration, reciprocity, enclosure analysis). (not verified)
2. M. F. Modest: Radiative Heat Transfer, 3rd edition. Academic Press, 2013 (net radiation method, view factor algebra). (not verified)
3. J. R. Howell: A Catalog of Radiation Heat Transfer Configuration Factors, online, http://www.thermalradiation.net/indexCat.html (configurations: parallel rectangles, perpendicular rectangles with a common edge, coaxial discs, concentric spheres). (not verified)
4. T. Moller, B. Trumbore: Fast, minimum storage ray-triangle intersection. Journal of Graphics Tools 2(1), 1997, 21-28. (not verified)
5. Y. Saad, M. H. Schultz: GMRES: a generalized minimal residual algorithm for solving nonsymmetric linear systems. SIAM Journal on Scientific and Statistical Computing 7(3), 1986, 856-869 (the SciPy implementation is used). (not verified)

## solar_load

### Purpose
Sunlight absorbed by faces: the solar band of a two-band model [1]. The infrared band is [radiation](#radiation_film) or
[cavity_radiation](#cavity_radiation). A white paint absorbs 0.2 of the sunlight and emits with 0.9: one grey value cannot give
both.

### Method

| Setting | Default | Meaning |
|---|---|---|
| `selections`, `absorptivity` | | faces and their solar absorptivity alpha |
| `direction` | | direction of the light, from the Sun to the model |
| `flux` | 1361 W/m^2 | irradiance S; the default is the mean at the Earth [2] |
| `sides` | | sides of thin parts |
| `shadows` | true | shadows by all outer faces of the model |
| `reflections` | false | diffuse reflections between the selected faces |
| `divisions` | 2 | 1 to 16; 6 n^2 test points per face |
| `patch_size`, `max_patches`, `rays` | 0, 4000, 16 | view factors of the reflections, as in [cavity_radiation](#cavity_radiation) |
| `curve` | | multiplies the load over time in `transient_heat`; the direction does not turn |

```
direct light   q = alpha S cos(theta)          0 in the shade
reflections    J = (1 - alpha)(E + F J)        absorbed = alpha (E + F J), the rest goes to space
```

E is the direct light on a patch and F its view factors. A point is in the shade when its ray to the Sun hits a face.

### Why this option
A structure emits nothing in the solar band, so the absorbed light does not depend on its temperature. It is a load, not a part of
the Newton iteration.

### Internal procedure
- The edge of a shadow is as sharp as the test points: increase `divisions` for a narrow shadow.
- The view factors and the reflection matrix are computed once for all load cases.

Not included: mirror-like (specular) reflection; the albedo and the infrared of a planet and an orbit. The last three are the
`orbit_load` of the module feab-space.

### Checks
- `info["solar"]` gives per case the incident, directly absorbed, reflected and absorbed, and reflected to space power [W].
- Refused: an absorptivity outside 0 to 1, a zero direction, a face in two selections.
- A note says when the light reaches no selected face.

### Validation
`tests/test_shell_heat.py`:
- a panel in the Sun: alpha S = 2 eps sigma T^4;
- the lit area pi r^2 of a sphere and the shadow of a disc;
- reflections in a hemisphere against alpha S pi r^2 / (1 - (1 - alpha) / 2).

### Sources
1. J. R. Howell, M. P. Menguc, R. Siegel: Thermal Radiation Heat Transfer. CRC Press (semigrey enclosures, net radiation method). (not verified)
2. G. Kopp, J. L. Lean: A new, lower value of total solar irradiance. Geophysical Research Letters 38, L01706, 2011 (1360.8 W/m^2). (not verified)

## thermal_strain

### Purpose
A temperature change dT = T - T_ref of a load case gives the thermal strain alpha dT in a structural analysis.

### Method

| Load | Temperature |
|---|---|
| `uniform_temperature` | one `T` of all parts or of the given `parts` |
| `temperature_expression` | T(x, y, z, r), r = sqrt(x^2 + y^2); also pi and e, + - * / ** %, comparisons and a fixed list of functions |
| `temperature_field` | the result of a heat analysis, see [links: temperature_field](links.md#temperature_field) |

T_ref is 20 degC by default. dT of a node is the sum over all temperature loads of the case. At the 4 Gauss points:

```
f_th = sum_q w det J B^T C alpha dT_q (1, 1, 1, 0, 0, 0)        dT_q = sum_i N_i dT_i
sigma = C (epsilon - alpha dT)
```

The reactions stay the internal minus the external mechanical forces.

### Why this option
- The points are those of the stiffness and the recovery, so the equilibrium check stays exact.
- CalculiX has the same rule [1], so the results compare node for node.

### Internal procedure
- alpha is isotropic, one per material, or a table, see
  [temperature_dependent_material](#temperature_dependent_material).
- A linear dT makes the integrand degree 3, above the rule (degree 2). The rule is consistent with the recovery, so a free
  expansion is still stress-free and the balance exact.
- `transient` and `explicit_dynamics` also take a time `curve`; `temperature_field` can follow the time of its source.
- Expressions go through an own safe evaluator, without `eval`.

### Checks
- A material without alpha is refused when a case has a temperature change.
- The scale of the [equilibrium check](#equilibrium_checks) includes the thermal forces, so a stress-free expansion is judged by
  them.

### Validation
`tests/test_heat.py::test_uniform_temperature_free_and_restrained`: free expansion u = alpha dT x to 1e-12; restrained stress
-E alpha dT and reaction to 1e-9; imbalance below 1e-10.

### Sources
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.

## mass

### Purpose
Mass and heat capacity in two forms: the consistent matrix for the implicit methods and the eigen problem, the lumped diagonal for
the explicit methods.

### Method

```
consistent     M_ij = rho integral N_i N_j dV              the same for each component
lumped (HRZ)   m_i = m_e M_ii / sum_j M_jj                 m_e = mass of the element [1]
```

With HRZ every node gets a positive share and the total mass is exact.

The stable step of the explicit methods needs the largest eigenvalue of A x = lambda diag(m) x. FEAB takes the smaller of:
- the Gershgorin bound max_i sum_j |A_ij| / m_i, a guaranteed upper bound [2];
- 1.1 times the estimate of 100 power iterations from a random start with a fixed seed.

| Method | Critical step |
|---|---|
| Heat, forward Euler | 2 / lambda |
| Dynamics, central differences | 2 / sqrt(lambda) |

The step used is at most 0.9 times the critical one.

### Why this option
- A row-sum lumping gives negative corner masses for tet10; HRZ keeps all masses positive.
- A diagonal needs no factorization and no memory for it.
- The Gershgorin bound alone is often too pessimistic. The power estimate alone can be too low.

### Internal procedure
- The factor 1.1 is a margin, not a guarantee. With close top eigenvalues the estimate can be low by more than 10 %. The explicit
  solution then becomes unstable and stops at the first NaN.
- The result gives `lambda_estimate`, `lambda_gershgorin` and `critical_step_s`.

### Checks
- A material without a density is refused in the dynamic analyses and `modal`.
- A NaN stops the explicit methods: "the explicit solution became unstable".

### Validation
- `tests/test_dynamics.py::test_lumped_mass_is_positive_and_exact`: all masses positive, total to 1e-12.
- `tests/test_modal.py::test_free_body_has_six_rigid_modes`: rigid effective mass = total mass to 1e-6.
- `tests/test_dynamics.py::test_explicit_agrees_with_implicit`: the step stays below the critical one.

### Sources
1. E. Hinton, T. Rock, O. C. Zienkiewicz: A note on mass lumping and related processes in the finite element method. Earthquake Engineering and Structural Dynamics 4 (3), 245-249, 1976.
2. G. H. Golub, C. F. Van Loan: Matrix Computations, 4th edition. Johns Hopkins University Press, 2013 (Gershgorin theorem, power method). (not verified)

## element_blocks

### Purpose
Stiffness and mass outside the tet10 elements. The features that use them:
- `elastic_support`: springs on a surface;
- `point_mass`: a mass at a reference point or spread over faces;
- `surface_mass`: a mass per area of faces.

### Method
A block is a small symmetric matrix on a list of DOFs of the mesh and of the reference points. A_K and A_M are the sums of the
blocks. With the map u = T w + c of [rigid_body_elimination](#rigid_body_elimination) (without equations T selects the free DOFs):

```
stiffness  + T^T A_K T        right-hand side  - T^T A_K c        consistent mass  + T^T A_M T
```

### Why this option
- The blocks are part of the matrix, so one factorization is enough and the system stays symmetric positive definite [1].
- The map is that of the equations. A spring on a rigid face or a mass at a reference point needs no special case.

### Internal procedure
- Statics: the spring forces join the internal forces in the equilibrium check. The reaction of an elastic support is minus its
  spring forces.
- Lumped mass: exact at reference points, by HRZ per component on the mesh.
- A uniform acceleration also loads the masses of the blocks.

### Checks
- A block larger than 6000 DOFs, a DOF twice in a block, a matrix that is not symmetric: `DiscretizationError`.
- `topology` and `arc_length` refuse blocks, like the equations between nodes.

### Validation
`tests/test_masses.py` (all tests) and `tests/test_loads.py::test_rotation_loads_a_point_and_a_surface_mass`.

### Sources
1. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014, assembly of element matrices. (not verified)

## memory_plan_precision

### Purpose
Before the factorization FEAB decides whether the solve fits into the memory and in which precision. A solve that would page to the
disk never starts.

### Method
The budget is 80 % of the free RAM at the start of the solve, or the value of `set_memory_budget`. The symbolic analysis of rslab
gives the memory of each precision [2]:

| What fits | FEAB |
|---|---|
| float64 | float64 |
| only float32 | float32 with iterative refinement in float64 |
| nothing | `MemoryPlanError` with the numbers |

float32 also pays off when a large model is solved only a few times. Its limits, by the size of the float64 plan:

| Solve | float32 from |
|---|---|
| `static` | 2 GB |
| Iterations of `topology` (the final design follows the first table) | 0.5 GB |
| Time stepping, Newton iterations | only when float64 does not fit |
| Eigenvalues, `model_check`, frames | never: always float64 |

Iterative refinement [1] repeats X <- X + A^-1 (B - A X), at most 50 steps, until the backward error is at most 1e-12:

```
max_k ||r_k||_inf / (||A||_1 ||x_k||_inf + ||b_k||_inf)
```

When a solve is accepted:

| Factor | Backward error | Extra condition |
|---|---|---|
| float64 | <= 1e-12; up to 1e-8 with a warning | none |
| float32 | <= 1e-12 | error left in X <= 1e-8 |

The error left in X comes from the last correction dX, per column, with the rate q = |dX_k| / |dX_k-1| < 1:

```
max|dX| / max|X| times max(1, q / (1 - q))
```

A float32 factor that does not reach this is repeated in float64, when that plan fits the budget.

### Why this option
- float32 halves the memory of the factor. In FEA Studio it took 0.42-0.50 of the float64 time on compact bodies.
- The backward error is the right measure: the relative residual of thin parts is large with every solver.
- For float32 it is not enough, because the error of X is about cond(A) times larger:

| Case, float32 | Backward error | Error of the displacement |
|---|---|---|
| Thin plate 300 x 300 x 0.5 mm | 4e-10 after 50 steps | 10 % |
| Two materials with the ratio of E 1e6 | 4e-14 at once | 2.5e-5 |

- The limit 1e-8 can always be reached: a refinement that converges has cond(A) u32 < 1 (u32 = 6e-8), so the limit of float64 is
  below u64 / u32 = 2e-9.
- The plan prevents paging and the abort of rslab on a failed allocation.

Measured on a box 100 x 100 x 300 mm with 313 632 DOF and 2 load cases:

| Precision | Peak memory | Factor | Solve |
|---|---|---|---|
| float64 | 4.3 GB | 21.6 s | 1.1 s |
| float32 | 2.3 GB | 12.3 s | 2.9 s with 5 refinements, solution equal to 2.5e-12 |

At 79 380 DOF (0.8 GB) float32 saves only 0.4 s of 2.1 s, so `static` keeps float64 there.

### Internal procedure
- The plan counts the number of right-hand sides.
- When the default budget is too small, FEAB first releases the matrices kept from earlier solves and takes the budget again.
- A model that went back to float64 stays in float64, also for the next factors.
- The result gives the backward error; warnings of the solver come to `info["warnings"]`.
- This plan belongs to rslab. SciPy SuperLU, used when rslab is missing, has none, see [solvers: superlu](solvers.md#superlu).

### Checks
- Neither precision fits: `MemoryPlanError`.
- float32 does not converge and float64 does not fit: `MemoryPlanError` "the refinement of the float32 factor did not converge ...
  does not fit the budget".
- Backward error above 1e-8, or NaN: `SolverError` "the system is nearly singular".

### Validation
- `tests/test_solver.py` forces the float32 path (by argument and by a budget between the two plans) and the warning.
- `test_a_float32_solve_is_accepted_only_when_the_refinement_has_converged` in the same file: 1D Laplacians with 10 000 and 30 000
  unknowns. The backward error alone would accept errors of 6.6e-6 and 8.6e-5. Both solutions are within 1e-8 of float64, the second
  one after a repeat in float64.
- Every solving test needs a backward error near round-off, for example `tests/test_static.py::test_uniform_tension_is_exact`
  (1e-9).

### Sources
1. N. J. Higham: Accuracy and Stability of Numerical Algorithms, 2nd edition. SIAM, Philadelphia, 2002 (chapter 12, iterative refinement).
2. rslab documentation (`memory_plan`, `inertia`). https://pypi.org/project/rslab/

## equilibrium_checks

### Purpose
Every static and steady heat result is checked against its loads. **A result that fails the check is not given to the user.**

### Method
R = internal minus external nodal forces. In heat R = K T + H T - F - f_r with the films H and the radiation f_r. The reaction of a
support is the sum of R on its DOFs. The imbalance of a load case is:

```
structure:  sum |R_free| / (sum |F| + sum |R_fixed| + sum |F_th|)
heat:       sum |R_free| / (sum |loads| + sum |R_fixed| + sum |film heats| + sum |radiation heats| + floor)
            floor = 2e-6 sum|K| max|T|
```

F_th is the thermal force. The floor judges a body without heat flow by round-off. Contact conductances are part of K.

| Analysis | Limit | Above it |
|---|---|---|
| `static`, `shell_static`, `twod_static` | setting `equilibrium_tol`, default 1e-6 | `EquilibriumError` |
| [nonlinear_static](analyses_nonlinear.md#nonlinear_static) | setting `equilibrium_tol`, default 1e-4 | `EquilibriumError` |
| [frame_static](analyses_frames.md#frame_static): global force and moment balance | 1e-6 | error |
| `heat` | 1e-6 | `HeatBalanceError` |

### Why this option
The check finds wrong inputs and solver failures that give a plausible but wrong field [1]. In FEA Studio a solver once returned a
reaction of -136.8 N instead of 100 N without any message; this check found it [2].

### Internal procedure
- The internal forces equal K u at the same points, so a correct solution has an imbalance near 1e-12.
- The transient structural and the response analyses have no such check: the inertia forces are not in the balance.
- `transient_heat` reports the heat flows with the stored heat of the last step, but no balance value.

### Checks
The error gives the imbalance and the limit. In `static` without equations between nodes it also names the nodes with the largest
residual.

### Validation
- `tests/test_static.py::test_gravity_reaction_is_the_weight`: imbalance below 1e-10.
- `tests/test_heat.py::test_linear_conduction_is_exact`: balance below 1e-10.
- `tests/test_session.py::test_cantilever_in_worker` (slow): imbalance below 1e-8.

### Sources
1. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10 March 2026 (model checks). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
2. FEA Studio project notes (`CLAUDE.md`, conventions: the wrong reaction of a solver found by the equilibrium check); not a publication.

## mesh_convergence

### Purpose
Does a result still change when the mesh is refined, and how large is its error? The command `convergence` solves the analysis on
finer meshes, estimates the error and reports singular points.

### Method

| Parameter | Default | Meaning |
|---|---|---|
| `quantity` | `max_von_mises` | also `von_mises_at`, `displacement_at` a point, `frequency` |
| `levels` | 3 | number of meshes, the first is the current one |
| `ratio` | 1.5 | each mesh is this many times finer |
| `refine` | `global` | `global`: all sizes; `local`: only refinement spheres and face sizes |
| `component` | magnitude | x, y, z or magnitude of the displacement |
| `mode` | 1 | elastic mode of `frequency` |
| `order` | 0 | theoretical order; 0 = displacement 3, stress 2, frequency 4 [6] |

The maximum can be that of the model, of a part or of a selection. The procedure is that of Celik et al. [3] after Roache [1, 2]
with the Richardson extrapolation [4]. Mesh 1 is the finest, phi its result, V the volume and N the number of elements:

```
h = (V / N)^(1/3)      r21 = h2 / h1      r32 = h3 / h2
eps21 = phi2 - phi1    eps32 = phi3 - phi2    R = eps21 / eps32
p = |ln|eps32 / eps21| + q(p)| / ln r21       q(p) = ln((r21^p - s) / (r32^p - s))      s = sign(eps32 / eps21)
phi_ext = (r21^p phi1 - phi2) / (r21^p - 1)
e_a = |(phi1 - phi2) / phi1|                  GCI = Fs e_a / (r21^p - 1)
```

| R [5] | Behaviour |
|---|---|
| 0 < R < 1 | monotone convergence |
| -1 < R < 0 | oscillatory convergence |
| R >= 1 | monotone divergence |
| R <= -1 | oscillatory divergence |

- The observed order p comes from a fixed-point iteration. With divergence p = -|ln|eps32 / eps21|| / ln r21, a negative number.
- Fs = 1.25 with three meshes or more. Two meshes: Fs = 3.0 and p = the theoretical order (assumed).
- The error band of the finest result is phi1 (1 - GCI) to phi1 (1 + GCI); phi_ext estimates the result without a mesh error.

### Why this option
- The GCI is the published and widely used report of a mesh study. It gives an error band, not only a trend.
- Roache's check GCI32 = r21^p GCI21 is near 1 by construction when p comes from the same three meshes. So FEAB confirms the
  asymptotic range only when the convergence is monotone and p is within 25 % of the theoretical order.

### Internal procedure
- Each level solves the analysis and its sources on the same mesh again. Sources on other meshes stay, their fields are
  transferred ([links: mesh_transfer](links.md#mesh_transfer)).
- p comes from the three finest meshes. With more levels `p_triplets` gives p of every three meshes in a row.
- After the run the project has its mesh settings and results back.

`adapt_mesh` is another way: it refines only where the error is, and the refined mesh stays.
1. Solve and estimate the error of every case ([results: error_estimate](results.md#error_estimate)).
2. While the largest relative error is above `target` (0.05), put refinement spheres on the `spheres` (20) worst elements, at least
   two median element sizes apart. The radius is 2 h and the new size `factor` (0.5) times h of the element.
3. Solve again, at most `cycles` (4) times. A singular point keeps its error, so the cycles then end above the target.

### Checks

| Finding | FEAB |
|---|---|
| Divergence, or p < 0.5 | `singular` and a warning: edge of a support, point load, sharp re-entrant edge |
| r21 < 1.3 | warning |
| The maximum moves by more than 2 elements between two levels | warning |
| The maximum on the finest mesh is within 1.5 elements of a support | warning |
| Two levels with the same h (the geometry limits the size) | error |

There is no other test for singular points: a point load or a re-entrant edge shows only by its divergence.

### Validation
`tests/test_meshes.py`:
- `test_gci_of_an_exact_power_law`: phi = 2 + 0.3 h^2 gives p = 2 to 1e-10 and phi_ext = 2 to 1e-12. Two meshes use Fs = 3.0.
  phi = 10 h^-0.3 is reported as singular.
- `test_convergence_of_an_exact_frequency`: a block 40 x 10 x 10 mm on sliding supports. The first frequency is half a longitudinal
  wave [7], sqrt((lambda + 2 mu) / rho) / (2 L) = 75012.248 Hz:

| Result | Value |
|---|---|
| Element sizes | 4, 2.67 and 1.78 mm |
| Order p | 3.49 (theory 4), monotone, in the asymptotic range |
| Frequency of the finest mesh | relative error 2.2e-7 |
| Extrapolated frequency | 75012.2474 Hz, relative error 6e-9 |
| GCI band | 75012.243 to 75012.286 Hz, contains the exact value |
| Time of all three levels | 7-8 s |

- `test_convergence_flags_the_clamped_edge_and_hot_spot_refinement`: a cantilever with a clamped face. The maximum von Mises stress
  234.5, 237.0, 268.2 MPa diverges, p = -6.0. Warnings: singularity, moving maximum, maximum at the support.

### Sources
1. P. J. Roache: Perspective: A method for uniform reporting of grid refinement studies. Journal of Fluids Engineering 116 (3), 405-413, 1994.
2. P. J. Roache: Quantification of uncertainty in computational fluid dynamics. Annual Review of Fluid Mechanics 29, 123-160, 1997.
3. I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman, P. E. Raad: Procedure for estimation and reporting of uncertainty due to discretization in CFD applications. Journal of Fluids Engineering 130 (7), 078001, 2008.
4. L. F. Richardson: The approximate arithmetical solution by finite differences of physical problems involving differential equations, with an application to the stresses in a masonry dam. Philosophical Transactions of the Royal Society A 210, 307-357, 1911.
5. F. Stern, R. V. Wilson, H. W. Coleman, E. G. Paterson: Comprehensive approach to verification and validation of CFD simulations - Part 1. Journal of Fluids Engineering 123 (4), 793-802, 2001. (pages not verified)
6. G. Strang, G. J. Fix: An Analysis of the Finite Element Method. Prentice-Hall, 1973 (error orders of displacements, stresses and eigenvalues). (chapter not verified)
7. K. F. Graff: Wave Motion in Elastic Solids. Ohio State University Press, 1975 (longitudinal waves). (not verified)

## mesh_quality

### Purpose
A distorted mesh solves without an error and gives wrong stresses. FEAB finds inverted, folded and badly shaped tet10 elements
before the solve. The check runs in `check_setup`, in the command `mesh_quality` and in the window colouring Mesh quality.

### Method
Three measures of every element (`feab/mesh/quality.py`):
- Jacobian ratio = min det J / max |det J| at the 4 Gauss points of the stiffness and at the 4 corners. It is 1 with straight edges
  and the mid-side nodes in the middle. At 0 or below the element is inverted or folded.
- Radius ratio = 3 r_in / R_circ of the corner tetrahedron: 1 for the regular one, towards 0 for a sliver, needle, wedge or cap. It
  is the gamma of Gmsh [1].
- Smallest and largest dihedral angle of the corner tetrahedron (regular: 70.53 deg). An angle near 180 deg spoils the strains and
  stresses, one near 0 deg the conditioning of the stiffness matrix [3].

| Measure | Poor | Invalid | Reason |
|---|---|---|---|
| Jacobian ratio | < 0.1 | <= 0 | Gmsh optimises below `Mesh.HighOrderThresholdMin` = 0.1 [1]; ANSYS warns at max / min > 30, that is below 0.033 [2]; every solver stops on det J <= 0 |
| Radius ratio | < 0.1 | - | Gmsh optimises below gamma = 0.3 (`Mesh.OptimizeThreshold`) [1]; 0.1 marks a degenerate tet |
| Dihedral angle | < 5 deg or > 170 deg | - | the face-angle limits of Abaqus/CAE Verify Mesh [4], applied to the dihedral angles [3] |

The Jacobian ratio is minJ / maxJ of Gmsh [1] and the reciprocal of the ratio of ANSYS MAPDL [2]. A mid-side node at alpha times its
edge gives exactly (4 alpha - 1) / (3 - 4 alpha); the quarter point (alpha = 1/4) gives 0.

### Why this option
- Only the Jacobian ratio sees the mid-side nodes: a straight sliver has the ratio 1, a good corner tet with a folded curved edge a
  ratio < 0. The shape measures see what the Jacobian does not.
- A negative det J at a Gauss point is a wrong stiffness. The corners get the extrapolated stresses and a curved edge folds there
  first.
- A mesh that Gmsh would still optimise is reported.

### Internal procedure
What `check_setup` reports, each with the count, the worst element, its place and the ways to fix it:

| Code | Condition | Kind |
|---|---|---|
| `mesh_inverted` | Jacobian ratio <= 0 | error |
| `mesh_degenerate` | flat element: radius ratio < 1e-6 or dihedral angle > 179 deg; also reported by the command `mesh` | error |
| `mesh_distorted` | Jacobian ratio < 0.1 | warning |
| `mesh_poor_shape` | poor shape in 1 % of the elements or more | warning, below 1 % a note |

- The mesher already repairs the elements with a Jacobian ratio < 0.1 (`feab.mesh.quality.straighten`): it moves their mid-side
  nodes to the middle of the straight edges. The mid-side nodes on a small rounding lie on the CAD surface, and with elements
  larger than the rounding the edge reaches through the element. The other elements stay curved. The summary of the mesh gives
  the number of straightened elements.
- A flat element typically comes from an edge of one body that lies in a face of a touching body.
- Ways to fix: a finer mesh or a local refinement, `curvature_elements`, `high_order_optimize` or `second_order_linear`, removing
  small features from the geometry.
- A mesh with `cracks`: quarter-point elements have det J = 0 at the crack front on purpose. That corner is left out and the ratio
  is taken over the Gauss points (0.11 to 0.15 with straight edges).
- `mesh_quality(mesh, per_element, worst)` returns the thresholds, the counts (all and per part), the minimum, mean and maximum of
  each measure and the worst elements with their place.
- The window colours each surface node by the smallest Jacobian ratio of its elements.
- A mesh of hexahedra or of surface parts gives an empty result.
- The quality is computed once per mesh: 0.45 s for 100 000 elements, 4.5 s for 1 000 000.

### Checks
- The setup check stops the solve on inverted and flat elements and asks on distorted ones.
- The kernel also stops on det J <= 0 at a Gauss point ([tet10](#tet10)). The setup check finds it earlier, also at the corners and
  for the analyses in CalculiX.

### Validation
`tests/test_mesh_quality.py`:

| Test | Result |
|---|---|
| `test_regular_tet10_is_perfect` | ratios 1, dihedral angle 70.53 deg; no change by scale, rotation, translation |
| `test_shifted_mid_side_node_gives_the_exact_jacobian_ratio` | (4 alpha - 1) / (3 - 4 alpha) for alpha 0.4, 0.3, 0.28 to 1e-6 |
| `test_inverted_and_folded_elements_are_invalid` | swapped corners -1, quarter point 0, past it < 0 |
| `test_sliver_has_a_poor_shape_but_a_perfect_jacobian` | |

Further tests cover the messages of the setup check, one computation per mesh and the colours of the window.

### Sources
1. C. Geuzaine, J.-F. Remacle: Gmsh reference manual (options Mesh.HighOrderThresholdMin, Mesh.OptimizeThreshold; plugin AnalyseMeshQuality). https://gmsh.info/doc/texinfo/gmsh.html
2. Ansys Mechanical APDL Theory Reference, section "Element shape testing" (Jacobian ratio; SHPP limits). (section number not verified)
3. J. R. Shewchuk: What is a good linear finite element? Interpolation, conditioning, anisotropy, and quality measures. University of California at Berkeley, 2002.
4. Abaqus/CAE User's Guide, "Verifying your mesh" (default shape criteria). (not verified)
