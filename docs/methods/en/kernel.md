# Kernel methods

The kernel (`feab/kernel/`) is the own code of FEAB: reference elements, assembly, load integration, recovery,
heat conduction, mass, and the solver interface. It contains no equation solver and no eigensolver.
The kernel functions are compiled with numba (`cache=True`) and run on one thread in a fixed order.

## tet10

### Purpose
The tet10 element is the only volume element of the own kernel (hex20 / wedge15 meshes go to CalculiX, see `hex20`). It carries the structural analyses (3 DOFs per node)
and the heat analyses (1 DOF per node).

### Method
Ten nodes in the CalculiX C3D10 order: corners 0-3, mid-side nodes 01, 12, 20, 03, 13, 23.
With u = 1 - r - s - t the shape functions are the quadratic Lagrange functions:
corner N = u (2u - 1), r (2r - 1), s (2s - 1), t (2t - 1); mid-side N = 4ur, 4rs, 4su, 4ut, 4rt, 4st.

Integration rules (`feab/kernel/elements.py`):
- Stiffness, conductivity, body force, thermal force, stresses: 4 Gauss points with barycentric coordinates
  (a, b, b, b) and permutations, a = 0.5854101966249685, b = 0.1381966011250105, weight 1/24 each.
  The rule is exact to degree 2 [1]. B is linear on a straight tet10, so B^T C B (degree 2) is integrated exactly.
- Mass and heat capacity: 64 points from a 4 x 4 x 4 Gauss-Legendre rule on the cube, mapped to the tetrahedron by the
  collapse (Duffy) map (a, b, c) -> (a, b (1 - a), c (1 - a)(1 - b)) with the Jacobian (1 - a)^2 (1 - b) in the weights [4, 5].
  The rule is exact to degree 2n - 3 = 5. N_i N_j of a straight tet10 is degree 4, so the mass is exact.
- Surface (tri6): the 6-point rule of degree 4 (Dunavant) [6].

Elasticity (`iso_C`): isotropic C in Voigt order xx yy zz xy xz yz with engineering shear strains,
lambda = E nu / ((1 + nu)(1 - 2 nu)), mu = E / (2 (1 + nu)).

### Why this option
- The 4-point rule is the rule of CalculiX C3D10 [2]. Results of FEAB and CalculiX on the same mesh can be compared directly.
- A quadratic tetrahedron meshes any CAD solid automatically and does not lock in bending.
- A higher rule for the stiffness would give no gain on straight elements and would change the comparison with CalculiX.
- The collapsed Gauss rule is simple to generate for any order. Symmetric rules with fewer points exist but are not needed.

### Internal procedure
- The element matrices are formed point by point in numba (`element_K`, `element_B`); the inverse of the 3 x 3 Jacobian is explicit.
- Curved elements (mid-side nodes on curved faces) make det J vary. Then the rules are not exact; the error decreases with the mesh size.
- det J is checked only at the 4 Gauss points. The smallest value of all elements is reported.

### Checks
Smallest det J <= 0 at a Gauss point: `ElementError` "inverted or degenerate element".

### Validation
- `tests/test_static.py::test_uniform_tension_is_exact`: patch test, displacements to rtol 1e-9, stress to 1e-9, shear stresses below 1e-8.
- `tests/test_static.py::test_cantilever_tip_deflection`: Timoshenko beam deflection to 2 % with two elements over the depth.
- `tests/test_dynamics.py::test_lumped_mass_is_positive_and_exact`: total mass to 1e-12.

### Sources
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7th edition. Butterworth-Heinemann, 2013. (not verified)
2. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.22, section "Ten-node tetrahedral element (C3D10)". https://www.dhondt.de/ccx_2.22.pdf
3. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.
4. M. G. Duffy: Quadrature over a pyramid or cube of integrands with a singularity at a vertex. SIAM Journal on Numerical Analysis 19 (6), 1260-1262, 1982.
5. A. H. Stroud: Approximate Calculation of Multiple Integrals. Prentice-Hall, Englewood Cliffs NJ, 1971 (conical product rules).
6. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. International Journal for Numerical Methods in Engineering 21, 1129-1148, 1985.

## hex20

### Purpose
Quadratic hexahedra (CalculiX C3D20R, or C3D20) and wedges (C3D15) for parts that can be meshed structured (blocks,
extrusions, revolutions of a block). Only the analyses that run in CalculiX take them: `static` and `modal` (solved in
CalculiX instead of the own kernel) and `nonlinear_static`. The own kernel stays tet10 only.

### Method
Mesh setting `element` = "hex20" (default "tet10"; `hex_full_integration` true = C3D20). The Gmsh child process
(`feab/mesh/worker.py`, `structure`) makes every volume transfinite: 6 four-sided faces give hexahedra, 2 three-sided and
3 four-sided faces give wedges (the triangle has a collapsed corner, its two curves at that corner and the matching
corner of the other triangle get the same node count). The node count of a curve comes from the element size (`size`,
`part_sizes`); opposite curves of a four-sided face share one count (union-find, the largest count wins). Second order
incomplete (serendipity): 20-node hexahedra and 15-node wedges, 8-node quadrilaterals on the faces.

Node orders: Gmsh hex20 mid-side nodes 8..19 lie on the edges 01 03 04 12 15 23 26 37 45 47 56 67, CalculiX C3D20 on
01 12 23 30 45 56 67 74 04 15 26 37; the prism15 of Gmsh has 01 02 03 12 14 25 34 35 45, C3D15 01 12 20 34 45 53 03 14
25. The mesh stores the CalculiX order (`GMSH_TO_CCX_HEX`, `GMSH_TO_CCX_WEDGE`); the corners are equal. The CalculiX
order is also the VTK order (types 25, 26), used by `export_results`.

The loads stay the consistent nodal forces of FEAB (*CLOAD): quad8 faces with the 3 x 3 Gauss rule, tri6 wedge ends with
the 6-point rule, body forces with 3 x 3 x 3 Gauss (hex20) and 6 x 3 points (wedge15) (`feab/kernel/integrate.py`, shape
functions in `feab/kernel/elements.py`, derivatives by the complex step).

### Why this option
- A structured hex20 mesh carries bending with fewer nodes than tet10 and gives smooth stresses in thin walls.
- CalculiX has the elements, so FEAB writes no own hexahedron stiffness; the deck, the loads, the reactions and the
  equilibrium check are the same as for tet10.
- No mixed tet / hex mesh: a quad8 face cannot meet a tet10 face without pyramids, which CalculiX does not have.
- The own transfinite set-up (instead of Gmsh `setTransfiniteAutomatic`, which skips 5-sided volumes) also gives wedges
  and names the volume it cannot structure.

### Internal procedure
- `Mesh.cells` (c, 20): hex20 rows, wedge15 rows padded with -1; `Mesh.quads` (k, 8): quad8 faces outward, tri6 ends padded
  with -1; tets and tris are empty. `Mesh.surface` gives the faces of either kind to the selections, the loads and the view
  (a quad8 is drawn as 6 linear triangles).
- `static.solve` / `modal.solve` of a hex mesh go to `feab/analyses/_hex.py`: the linear deck of
  `feab/backends/calculix/deck.py`, U and RF from the .dat, nodal stresses from the .frd, the own equilibrium check.
  Modal participation factors and effective masses use the lumped nodal masses (an estimate; the frequencies and shapes
  are those of ccx).
- Refusals in one place each: the analysis types without `HEX20` (`feab.discrete.build`, capability "hex20") and the
  commands registered with `@command(tet10=True)` (error estimate, adaptive and hot-spot refinement, convergence, paths,
  section forces, crack assessment, bolt and weld assessments, cross-check) raise an error that says to use a tet10 mesh.
  Connections (bolts, welds, contacts, tied faces), refinement spheres, face sizes and imprints are refused on a hex mesh.

### Checks
- A volume that is not a 6-sided or a 5-sided block: the mesh fails with "hex20 cannot structure volume N (part P)".
- Another element type in a volume after meshing: the same kind of error.
- `Mesh.check`: the padding only in the padded columns, node numbers in range.

### Validation
- `tests/test_hex20.py::test_node_orders_faces_and_measures_of_a_mixed_hex_wedge_mesh`: every mid-side node halfway between
  the corners CalculiX pairs it with, positive volumes, volume and surface area to 1e-12, closed outward surface, force and
  weight resultants exact.
- `test_patch_test_of_a_distorted_hex20_block` (2 x 2 x 2 hex20, middle node moved) and `test_patch_test_of_wedge15_prism`:
  the linear displacement of uniaxial pressure to 1e-6, the uniform stress to 1e-4 (the .frd stresses of ccx).
- `test_cantilever_box_hex20_vs_tet10_vs_beam_theory`: tip deflection C3D20R and C3D20 vs tet10 within 2e-3 (measured
  1e-4), vs Timoshenko within 2 % (measured 0.8 %, the clamped end).
- `test_prism_of_wedges_vs_tet10`: a triangular prism under force, pressure and gravity, within 5e-3 of tet10 (measured 1.7e-4).
- `test_first_frequency_of_the_box_hex20_vs_tet10`: the first four frequencies within 2e-3 of tet10 (measured 1e-4).

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.22, sections "Twenty-node brick element (C3D20)" and
   "Fifteen-node wedge element (C3D15)". https://www.dhondt.de/ccx_2.22.pdf
2. C. Geuzaine, J.-F. Remacle: Gmsh Reference Manual, sections "Node ordering" and "Transfinite meshes". https://gmsh.info/doc/texinfo/gmsh.html
3. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7th edition. Butterworth-Heinemann, 2013 (serendipity elements). (not verified)
4. J. R. R. A. Martins, P. Sturdza, J. J. Alonso: The complex-step derivative approximation. ACM Transactions on Mathematical Software 29 (3), 245-262, 2003.

## orthotropic_material

### Purpose
Elasticity of fibre composites, wood, rolled or printed materials: different moduli along three normal material axes,
and the coordinate systems that orient them (also used by supports and loads in local axes).

### Method
Coordinate system (`Project.coordinate_systems`, `feab/kernel/csys.py`): origin, z axis, x axis made normal to z,
y = z x x. Rectangular: the same axes everywhere. Cylindrical: at a point, e_r from the axis to the point, e_theta = e_z x e_r,
e_z; a point on the axis takes the x axis as e_r.

Orthotropic material (`Material.model = "orthotropic"`): E1 = `E`, E2, E3, nu12 = `nu`, nu13, nu23, G12, G13, G23 in the
axes 1 2 3 = x y z of a rectangular coordinate system `orientation` ('' = global). The compliance in material axes is
S11 = 1/E1, S22 = 1/E2, S33 = 1/E3, S12 = -nu12/E1, S13 = -nu13/E1, S23 = -nu23/E2, S44 = 1/G12, S55 = 1/G13, S66 = 1/G23
(Voigt 11 22 33 12 13 23, engineering shear), C = S^-1 [1]. With the rows of R = the material axes in global coordinates
and T the strain transformation eps_local = T eps_global (engineering shear), C_global = T^T C T, so the strain energy
eps^T C eps is the same in both axes [2]. Conductivity: K_global = R^T diag(k, k2, k3) R (0 = k).

### Why this option
- The element code takes a full 6 x 6 C per material already (`Ctab`): an oriented orthotropic material is one more entry
  of that table and every structural analysis (statics, eigen analyses, dynamics, buckling, fatigue) takes it unchanged.
- One orientation per material keeps the data small. A material along a cylindrical system (wound tubes) would need a C per
  element; it is refused for now.
- The thermal expansion stays isotropic (alpha): the thermal force kernel takes one alpha per material.

### Internal procedure
- `feab.discrete.elasticity(project, material)` builds C_global; `conductivity` the 3 x 3 for the heat analyses.
- The CalculiX deck writes an anisotropic C as `*ELASTIC, TYPE=ANISO` (the 21 constants D1111 ... D2323, the order of the
  FEAB Voigt vector); the Nastran bulk data file as MAT9 (G11 ... G66 in the Nastran order x y z xy yz zx). The cross-check
  then compares the same matrix.
- Shell and 2D analyses take isotropic materials only (an error names the material).

### Checks
- S not positive definite (for example nu12^2 >= E1 / E2): `DiscretizationError` with the conditions.
- An orthotropic material without E, E2, E3, G12, G13, G23 > 0; an orientation that is not a rectangular coordinate
  system or does not exist; x parallel to z: `SchemaError`.

### Validation
- `tests/test_orthotropic.py`: equal constants give `iso_C` to 1e-12; the compliance terms; the strain energy is invariant
  under a random rotation; the axis 1 along global y gives E1 along y; uniform tension of a block along x and y with and
  without rotation is exact (patch test, rtol 1e-9); conductivity in material axes; the cards of CalculiX and Nastran.
- `tests/test_orthotropic.py::test_orthotropic_static_and_modal_agree_with_calculix`: a skew-oriented material, statics and
  the first two natural frequencies equal to CalculiX `*ELASTIC, TYPE=ANISO` on the same mesh.

### Sources
1. R. M. Jones: Mechanics of Composite Materials, 2nd edition. Taylor & Francis, 1999, chapter 2. (not verified)
2. T. C. T. Ting: Anisotropic Elasticity. Oxford University Press, 1996, chapter 2 (transformation of the elasticity). (not verified)
3. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.22, *ELASTIC (TYPE=ANISO). https://www.dhondt.de/ccx_2.22.pdf

## temperature_dependent_material

### Purpose
Material properties that change with the temperature (steels above 300 degC, aluminium, polymers): E, nu, the thermal
expansion, the conductivity, the specific heat and the strengths Re, Rm as tables in T, used wherever the analysis knows the
temperature.

### Method
`Material.temperature_table` = rows {T, E, nu, alpha, k, cp, Re, Rm}; an empty cell = the property is not given at that T.
Each property has its own points (the rows that give it): linear between them, constant below the first and above the last
(the convention of CalculiX and Abaqus [1]); a property that no row gives is the constant of the material. An empty table =
the constants everywhere, the same project file, cache key and solution path as before (nothing is interpolated).

The thermal expansion is the secant coefficient from the strain-free reference temperature T_ref of the temperature load:
eps_th = alpha(T) (T - T_ref) (CalculiX `*EXPANSION, ZERO = T_ref` with the initial temperature T_ref [1]); the table values
must be secant values from that T_ref (handbooks list them from 20 degC).

Per element the properties are evaluated once per temperature field at its volume mean temperature
T_e = -1/20 sum T_corner + 1/5 sum T_mid (exact for a straight tet10: int N_corner dV = -V/20, int N_mid dV = V/5).
- Statics (`static` on tet10): T = T_ref + dT of the load case; E(T_e), nu(T_e) give a C per element, alpha(T_e) the thermal
  forces and the stresses C (eps - alpha dT). The cases of one temperature field share one stiffness; a case without a
  temperature load is at T_ref; other fields are solved one after another.
- Steady heat: k(T_e) makes conduction nonlinear. Picard iteration with the secant matrix K(T) + H (films): T_n+1 =
  K(T_n)^-1 F, written as the Newton loop of the radiation (residual F - K(T) T, correction K(T)^-1 r, backtracking line
  search, same tolerances); with radiation the radiation part keeps its Newton tangent.
- Transient heat (implicit): K(T) and rho cp of every element per step, cp as the enthalpy secant
  (H(T_n+1) - H(T_n)) / (T_n+1 - T_n), H = int cp dT exact for the piecewise linear cp: every step stores exactly the
  enthalpy change of each element (energy balance); Picard per step and case on M(T)/dt + theta K(T).
- Transient heat (explicit, theta = 0): K(T), the lumped rho cp(T) and -K_fc(T) g at the element temperatures of the start
  of every step, kept over its sub-steps; the stable step from the largest k and the smallest cp of every material over
  its table (a bound for any temperature the solution reaches).
- CalculiX (linear static of a hex20 mesh, cross-check, nonlinear_static): `*ELASTIC` (E, nu, T) and `*EXPANSION, ZERO=T_ref`
  (alpha, T) at the points of the table, `*INITIAL CONDITIONS` T_ref, `*TEMPERATURE` T_ref + dT; nonlinear_static: `*PLASTIC`
  (isotropic, kinematic and combined, with `*CYCLIC HARDENING`) per point of the Re column, the tables scaled to Re(T)
  (CalculiX interpolates the hardening data in T [1]).
- Modal, buckling (`_temperature.at_nodes`): a linked static base state solved with temperature-dependent materials gives
  E(T), nu(T), alpha(T) per element at the temperature of its case: K, M, K_G and the prestress stresses as in the static.
  The modes carry the nodal temperature (`ModalResults.T`) to harmonic, random_vibration and response_spectrum, which
  rebuild K (static correction) and the stresses with the same E(T). Modal without a base state: the setting
  `material_temperature` (all parts at one temperature, `_temperature.uniform`: Ctab per material, also for hex20 in CalculiX).
- Shells (`shell_static`, `shell_modal`, own solver and CalculiX) and `twod_modal`: the setting `material_temperature` [degC]
  (Ctab per material at that temperature, no thermal strain: shells have no temperature load). Plies of layups and frame
  members keep their constants (a warning).
- `twod_static` with `twod_temperature`: the heated parts at T_ref + dT, the others at T_ref (setting `T_ref`, default
  20 degC); per distinct dT one solve with the materials doubled (not heated / heated), E, nu and the secant alpha of the
  tables; both solvers (`_twod.by_temperature`).
- transient, explicit_dynamics with a temperature load: E, nu, alpha of every material at T_ref (the field changes in time
  and is not evaluated), with a warning.
- Assessments at the node temperatures of the result (`results_api.node_temperatures`: T_ref + dT, or the uniform
  material temperature): `safety_rows` (result panel, report, MCP), `plasticity_assessment` (E(T) for the Neuber / Glinka
  curve), `margins` (Re(T), Rm(T) of every node, the row at the node of the smallest margin; superposed unit cases and
  combinations: the hottest of their cases), `assess_welds` (f_u, f_y = the smallest Rm(T), Re(T) on the weld lines over the
  assessed cases; a given f_u, f_y and the filler class stay), fatigue from a static source (Rm(T) of the hottest assessed
  case per node: the mean-stress correction, the S-N estimate S_D = 0.5 Rm(T), the strain-life estimate from Rm(T), E(T)).
- The nodal forces and stresses the bolt and weld assessments, the section forces and the ZZ estimate rebuild from U use the
  C and alpha of the solution (`temperature.result_elasticity`).

Coverage (where the temperature is known the tables are evaluated; otherwise the result and `check_setup` warn):

| Analysis / assessment | Temperature | Properties |
|---|---|---|
| static, nonlinear_static (tet10, hex20) | temperature load T_ref + dT | E, nu, alpha per element / CalculiX per T; Re(T) hardening |
| heat, transient_heat (implicit, explicit) | the solution | k(T), cp(T) |
| modal, buckling | the linked static base state; modal: setting material_temperature | E, nu, alpha per element |
| harmonic, random_vibration, response_spectrum | the modal basis (`ModalResults.T`) | E, nu per element |
| shell_static, shell_modal, twod_modal | setting material_temperature | E, nu per material |
| twod_static | twod_temperature + setting T_ref | E, nu, alpha per case and part |
| transient, explicit_dynamics | T_ref of the temperature load | E, nu, alpha at T_ref (warning) |
| safety rows, plasticity, margins, welds, fatigue (static source) | node temperatures of the result | Re(T), Rm(T), E(T) |
| no temperature state, topology, arc_length, frames, bolt property classes, plies, members | none | the constants (warning) |

### Why this option
- Element mean instead of the Gauss points: one C per element fits the existing kernels (`Ctab` indexed per element, the
  thermal forces and the recovery unchanged), the error is that of a piecewise constant property and falls with the
  element size (Kirchhoff slab: 0.6 % with 4, 0.16 % with 10 elements).
- Picard instead of Newton for k(T): the exact tangent of k(T_e) adds unsymmetric terms, the solver factors symmetric
  matrices. Picard keeps the pattern and the symbolic analysis; it converges linearly (about 10 iterations for k
  doubling over the range).
- Enthalpy secant for cp(T): the capacity at T_n+1 alone would not conserve the energy of a step.

### Internal procedure
- `feab/kernel/temperature.py`: `property_at`, `enthalpy`, `secant_cp`, `element_mean`, `element_elasticity`,
  `element_conductivity` (plain NumPy).
- `feab.discrete.build` puts the tables and the constants into `dm.info` (`temperature_tables`, `material_constants`) when a
  material has a table: structural always (with a temperature load also `arrays["T_ref"]`, one T_ref of all temperature
  loads of the analysis; a type without the capability "temperature_field" gets Ctab at T_ref; without a temperature load
  the warning of the constants, which `feab/analyses/_temperature.py` drops when a state arrives), heat with a k column,
  transient heat with k or cp. Nothing is added without a table (the same model, file and cache key).
- `feab/analyses/static.py` (`_by_temperature`), `heat.py` (`Conduction`, `_solve_radiation` with `cond`),
  `transient_heat.py` (`_implicit_radiation` with `cond`), `feab/backends/calculix/deck.py` (`temperature_cards`,
  `reference_temperature`), `nonlinear.py` (`plastic_temperatures`), `feab/app/results_api.py` (`node_temperatures`,
  `safety_rows`), `feab/post/plasticity.py` (`at_temperature`), `feab/analyses/_temperature.py` (`at_nodes`, `uniform`,
  `settle`, `coverage`), `buckling.attach`, `modal.attach`, `_response.attach`, `_twod.by_temperature`, `heat.Conduction`
  (`bounds`, `explicit`), `fatigue._at_temperature`, `feab/post/margins.py` (`part_margins` with `at_nodes`),
  `weld_assessment.strengths`, `bolt_assessment.CaseState`, `feab/app/checks.py` (code `temperature_table`).
- Not covered (warned): prescribed temperatures with a time curve and the explicit scheme with radiation refuse k(T) /
  cp(T) (an error); several temperature fields with bolts, springs or load combinations (an error); the field of a
  transient / explicit dynamics (values at T_ref); the strengths of bolt property classes, plies and frame members; the
  shear parameters of the strain-life critical plane (sigma_y = Re); no CalculiX heat deck exists (*CONDUCTIVITY /
  *SPECIFIC HEAT not written); the material library has constants only.

### Checks
- `SchemaError`: temperatures not rising, E, k or cp not positive, nu outside -0.99 .. 0.4999, a row without a property,
  E or nu of an orthotropic material, a k / cp column without a positive constant k / cp.
- `DiscretizationError`: temperature loads with different T_ref in one analysis; several temperature fields together with
  bolts, springs or load combinations; a setting material_temperature that is not a number. Modal: the setting together with
  a temperature-dependent base state. The bolt / weld assessments refuse assessed cases of different temperature fields.
- Warnings (result info and `check_setup` code `temperature_table`): a material with a table where the analysis uses the
  constants or the values at T_ref, with the reason.
- The equilibrium and heat balance checks of the analyses hold for the evaluated properties (relative 1e-6 / 1e-10).

### Validation
- `tests/test_temperature_dependent.py`: interpolation per column and beyond the ends, the exact enthalpy and element mean;
  empty table = the same file, cache key and path; a table equal to the constants gives the constant results; steady slab
  with k = k0 (1 + beta T) against the Kirchhoff solution (0.16 % with 10 elements, flux 1 %); transient with cp(T)
  against the backward-Euler enthalpy balance (1e-4); free bar alpha_sec(T) (T - T_ref) L exact, held bar
  -E(T) alpha(T) dT exact per field; bar with a linear temperature against the 1D integral (1 %); the same model in
  CalculiX (U 1e-7, von Mises 1e-5); Re(T), Rm(T) in the safety rows and the plasticity assessment.
- `tests/test_temperature_coverage.py`: a heated bar on symmetry planes - modal frequencies from the base state = those of a
  constant E(320) (1e-6), ratio sqrt(E(T) / E) (1e-6), the setting material_temperature the same (1e-9); a heated column
  with a held foot - buckling factor = that of E(320) (1e-6); harmonic over the heated basis = over the constant-E(320)
  basis (von Mises 1e-5); explicit dynamics at T_ref; cantilever shell strip (own solver and CalculiX) at 320 degC = E(320)
  (1e-6), Re(T) in the safety rows; held 2D strip (both solvers) sigma = -E(T) alpha(T) dT / (1 - nu) per case (1e-4),
  twod_modal ratio sqrt(E(T) / E) (1e-6); margins with Re(T), Rm(T) exact, ZZ eta < 1e-6 for a uniform heated stress (the
  C of the solution); weld strengths at the weld temperatures; fatigue S-N estimate of Rm(T); explicit against
  Crank-Nicolson transient heat with k(T), cp(T) (1 % of the rise); combined hardening per temperature in the deck; the
  warnings and an empty table = the same results bit for bit.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.22, *ELASTIC, *EXPANSION (ZERO), *PLASTIC, *INITIAL CONDITIONS. https://www.dhondt.de/ccx_2.22.pdf
2. M. N. Ozisik: Heat Conduction, 2nd edition. Wiley, 1993, chapter 11 (Kirchhoff transformation). (not verified)
3. EN 1993-1-2: Design of steel structures, structural fire design, 3.2 (temperature-dependent E, fy, alpha, k, cp of steel). (not verified)

## constraint_elimination

### Purpose
The assembly builds the stiffness (or conductivity) matrix of the free DOFs only. Supports are not equations of their own.

### Method
The DOFs split into free (f) and constrained (c) ones. With prescribed values g on the constrained DOFs the system is
K_ff u_f = F_f - K_fc g.
The term K_fc g goes to the right-hand side element by element. The matrix is stored as the upper triangle of K_ff in CSR
(row <= column, sorted columns, int32 indices).

### Why this option
- The matrix stays symmetric positive definite and smaller than the full matrix.
- Lagrange multipliers would make the system indefinite; in FEA Studio rslab needed special settings for such systems.
- A penalty would change the conditioning and the accuracy of the reactions.
- The upper CSR is the lower CSC that rslab reads without a copy.

### Internal procedure
1. `free_numbering`: -1 for a constrained DOF, else the index among the free DOFs in ascending DOF order.
2. `node_pattern`: the upper node graph of all element node pairs.
3. `dof_pattern`: the upper CSR of the free DOFs (`ncomp` = 3 structural, 1 heat).
4. `assemble_K`: elements in ascending order on one thread; each entry is found by binary search in its row.
   The same mesh gives the same matrix bit for bit.
5. The full matrix K is never built. Reactions come from the internal forces of the recovery.

A DOF held by two supports keeps its first owner (`Context.fix`); the second support gets no reaction on it.
Only zero or constant prescribed values exist. Constraint equations between nodes (rigid bodies of the bolts) are
eliminated by the same element-by-element rule: see `rigid_body_elimination`.

### Checks
- A structural analysis without any support is refused, except types that take a free body (`modal`).
- A heat analysis without a prescribed temperature and without convection is refused (the temperature level is not defined).
- A singular K_ff stops in the factorization (inertia check).

### Validation
- `tests/test_static.py::test_assembly_is_deterministic`: two assemblies are equal bit for bit.
- `tests/test_static.py::test_prescribed_displacement_and_two_cases`: stress from a prescribed displacement to rtol 1e-9.

### Sources
1. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014. (not verified)
2. FEA Studio project notes (`CLAUDE.md`, F13 step 1b: elimination instead of Lagrange multipliers); not a publication.

## rigid_body_elimination

### Purpose
Constraint equations between nodes: a dependent DOF follows other DOFs. The first use is the rigid bearing face of a
bolt. The equations are eliminated (master-slave), so the system stays symmetric positive definite.

### Method
- A dependent DOF: u_d = sum_k a_dk u_k + c_d. The masters are free DOFs of the mesh, constrained DOFs of the mesh
  (their value g moves into the offset) or DOFs of extra nodes.
- Extra nodes are points outside the mesh. They are numbered after the mesh nodes and are always free.
- With u = T w + c the reduced system is T^T K T w = T^T (F - K c) [1, 2].
- Rigid body: every node of a face follows u = u_ref + theta x (x - p) of a pair of extra nodes at p
  (displacement u_ref, rotation theta): three rows per node, three masters per row.
- Beam elements on extra nodes (12 x 12 blocks, DOFs u_a, theta_a, u_b, theta_b) are added to the reduced matrix.
- Rigid mass on a pair of extra nodes (`constraints.rigid_mass`): a body of mass m with its CG at p + r and the
  inertia J_cg has the 6 x 6 mass m A^T A + diag(0, J_cg), A = [I, -[r]x] (u_cg = u_ref + theta x r; exact for a rigid
  body). The bolt puts its head, nut and washers into its beam mass block this way.
- Expanding rigid body (`Builder.rigid_body(alpha=)`): in a load case with a temperature change the nodes follow
  u = u_ref + theta x (x - p) + alpha dT_mean (x - p). The term is a case offset c_case of the dependent DOFs
  (`Builder.thermal_offsets`): u = T w + c + c_case, right-hand side T^T (F - K c - K c_case).

### Why this option
- Lagrange multipliers make the system indefinite. In FEA Studio rslab factored such a system only with special settings.
- A penalty changes the conditioning and the accuracy, and its value is a guess.
- The elimination makes the system smaller and keeps one rule for supports and constraint equations.

### Internal procedure
1. `constraints.Builder` collects the rows of the rigid bodies and the beams while the features are discretized.
2. `constraints.assemble` makes the map M (reduced unknowns -> mesh DOFs) and the offsets: a free DOF is the row
   (its index, 1), a constrained DOF the empty row with the offset g, a dependent DOF the row of its free masters.
3. Pattern: an element that touches a dependent node couples all its nodes with the master nodes; a beam couples its
   four extra nodes. `node_pattern` takes these pairs as `extra`; `dof_pattern` makes the upper CSR.
4. `_assemble_mapped` adds T_e^T K_e T_e of every element in ascending order on one thread (deterministic) and
   subtracts T^T K c from the right-hand side. A plain mesh without constraints keeps `assemble_K`.
5. After the solve `System.extended` gives u = M w + c, and the extra DOFs. The recovery runs on the mesh as before.
6. Equilibrium: the residual of the reduced equations T^T (F_int - F) + the beam end forces replaces the residual of the
   free DOFs (`reactions_and_balance(residual=)`).
7. Eigen analyses: `System.project` reduces a matrix of all mesh DOFs (tet10 mass, K_G) to T^T A T on the same reduced
   pattern (sparse product, then the entries are placed by their keys; an entry outside the pattern is an error).
   `System.add_beams` adds the beam mass or N K_G,b on the extra DOFs. `System.rigid_motions` gives the reduced
   rigid motions (the displacement extra node moves as a point at p, the rotation extra node carries the rotation).

### Checks
- A DOF dependent twice (a node in two rigid bodies): error.
- A master that is dependent itself: error.
- A dependent DOF that is also constrained (a rigid face touches a support): error.
- Analysis types without `CONSTRAINTS = True` refuse constraint equations (now `static`, `modal`, `buckling` and
  `model_check` take them).

### Validation
- `tests/test_fe_bolt.py::test_the_reduced_matrix_and_solution_equal_the_explicit_dense_elimination`: T^T K T and the
  right-hand side with prescribed values against the explicit dense T to 1e-12, the solution to 1e-13, zero residual.
- `tests/test_fe_bolt.py::test_conflicts_of_the_constraint_equations_are_refused`.

### Sources
1. C. A. Felippa: Introduction to Finite Element Methods, lecture notes, University of Colorado Boulder, chapter 8
   "MultiFreedom Constraints I" (master-slave elimination). (not verified)
2. R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt: Concepts and Applications of Finite Element Analysis, 4th edition. Wiley, 2002, chapter on constraints. (not verified)
3. FEA Studio project notes (`CLAUDE.md`, F13 step 1b part 1: constraints eliminated, not added as equations;
   `fea_core/assembly/reduction.py`); not a publication.

## load_integration

### Purpose
The loads become consistent nodal forces (or nodal heats) by exact Gauss integration over the curved tri6 faces and the tet10 volumes.

### Method
- Traction t on faces: f_i = integral N_i t dA. The area vector at each of the 6 points is (x_r x x_s) w, outward.
- Pressure p (positive into the body): traction -p n, so f_i = -p integral N_i n dA.
- Force F on a selection: a uniform traction F / A with A = the integrated area. The resultant is exactly F.
- Body force (acceleration a): f_i = integral N_i rho a dV with the 4-point rule.
- Heat flux q: Q_i = q integral N_i dA. Heat flow P: a flux P / A. Heat generation P in parts: q = P / V per volume.

### Why this option
Consistent forces give the exact resultant and the correct work for the quadratic element.
A lumped (nodal) distribution on tri6 gives wrong signs at the corners and does not converge correctly.

### Internal procedure
- The face integration follows the curvature of the tri6 faces. The total of the force is exact because the same rule gives the area.
- Selections use outer faces only (`tri_parts[:, 1] < 0`): interfaces between parts are not loaded.
- The body force uses the density per element; the 4-point rule is exact for N_i on a straight element.
- Units of heat: W -> mW (1e3), W/m^2 -> mW/mm^2 (1e-3) (`feab.discrete`).

### Checks
An empty selection is an error. A load outside a load case is an error.

### Validation
- `tests/test_static.py::test_gravity_reaction_is_the_weight`: reaction = weight to rel 1e-12.
- `tests/test_heat.py::test_linear_conduction_is_exact`: heat flows of the faces to rel 1e-9.
- `tests/test_heat.py::test_heat_generation_gives_the_parabola`: temperature to 1e-9, total heat to 1e-9.

### Sources
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7th edition, 2013. (not verified)
2. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. IJNME 21, 1129-1148, 1985.

## recovery

### Purpose
The recovery calculates the nodal stresses and the internal nodal forces from the displacements.
The reactions and the equilibrium check use the internal forces.

### Method
This is the method of CalculiX C3D10 [1]:
1. Stress at the 4 Gauss points: sigma_q = C (B_q u_e - alpha dT_q (1, 1, 1, 0, 0, 0)).
2. Linear extrapolation to the corners: Gauss point q lies next to corner q; the extrapolation matrix is the inverse of
   the matrix of the barycentric coordinates of the points (`TET_EXTRAP`).
3. A mid-side node gets the mean of its two corners.
4. A node gets the plain average over its elements.
5. Internal forces at the same points: f = sum_q w det J B_q^T sigma_q. This is K u (minus the thermal force), so the
   reactions need no matrix.

The von Mises stress is sqrt(0.5 ((sx - sy)^2 + (sy - sz)^2 + (sz - sx)^2) + 3 (txy^2 + txz^2 + tyz^2)).

### Why this option
- The same points as the stiffness make the internal forces equal to K u exactly. Then the equilibrium check is exact up to round-off.
- The CalculiX method allows a direct comparison of nodal stresses.
- A least-squares projection (as in NGSolve) gave deviations up to 28 % at mid-side nodes in FEA Studio.

### Internal procedure
- All load cases (columns) are recovered together.
- The plain average does not weight by volume. At a node shared by two parts it is the mean of both parts; the static
  analysis therefore also keeps one value per part at such nodes (`part_sides` / `recover_sides`: the same recovery over
  the elements of each part only, `StaticResults.side_node`, `side_part`, `side_S`). `probe_point`, the field tables,
  the overview extremes and the safety rows use the value of the part, so a stress jump at an interface is not smeared.
  The view colours the plain average. CalculiX results have no sides (CalculiX averages over all elements).
- The stress of heat is the flux q = -k grad T with the same extrapolation (`feab.kernel.heat.recover`).

### Checks
The reactions from these internal forces enter the equilibrium check (see `equilibrium_checks`).

### Validation
- `tests/test_static.py::test_uniform_tension_is_exact`: stress to rtol 1e-9; reaction to 1e-10.
- `tests/test_heat.py::test_uniform_temperature_free_and_restrained`: free expansion has stress below 1e-6 MPa; restrained expansion gives -E alpha dT to 1e-9.

### Sources
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.
2. FEA Studio project notes (`CLAUDE.md`, `recovery.py`: agreement with CalculiX 8e-6); not a publication.

## heat_conduction

### Purpose
The heat kernel assembles the conductivity and the heat capacity of tet10 and recovers the heat flux.

### Method
- Conductivity K_ij = integral grad N_i^T k grad N_j dV at the 4 Gauss points (exact on straight elements).
- Capacity M_ij = rho c_p integral N_i N_j dV at the 64 points (exact on straight elements).
- Both use one pattern of the free nodes; prescribed temperatures move to the right-hand side (rhs -= K_fc g).
  Prescribed temperatures are constant in time, so the capacity adds no term to the right-hand side.
- Flux q = -k grad T at the Gauss points, extrapolated as the stresses; conduction heat K T = -integral grad N^T q dV.

### Why this option
The same element and the same rules as the structural analysis keep one mesh for heat and stress.
A transient analysis needs the consistent capacity for the implicit method and the lumped capacity for the explicit one.

### Internal procedure
- Kernel units: mm, s, mW (N mm / s), K. Conductivity W/(m K) = mW/(mm K) (factor 1).
  rho [t/mm^3] times c_p [J/(kg K)] times 1e6 gives mW s/(mm^3 K).
- The conductivity is isotropic (k times the identity), per material.
- Results are given back in W/m^2 (flux) and W (heat flows).

### Checks
Smallest det J <= 0: `ElementError`. A material without k is refused; a transient analysis also needs rho and c_p.

### Validation
- `tests/test_heat.py::test_linear_conduction_is_exact`: linear profile to 1e-9, flux to rtol 1e-9.
- `tests/test_heat.py::test_transient_slab_against_the_fourier_series`: transient slab to 0.4 % of the jump.

### Sources
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, Mineola NY, 2000.
2. H. S. Carslaw, J. C. Jaeger: Conduction of Heat in Solids, 2nd edition. Oxford University Press, 1959. (not verified)

## convection_film

### Purpose
A convection boundary condition (film) gives the heat flow h (T_ambient - T) on faces.

### Method
The film matrix H_ij = h integral N_i N_j dA is added to the conductivity, and h T_a integral N_i dA is added to the load.
The integral uses the 6-point tri6 rule, which is exact for flat faces.

### Why this option
The film depends on the unknown temperature, so it belongs to the matrix. Then a steady problem with convection only is well posed.

### Internal procedure
- h in W/(m^2 K) becomes mW/(mm^2 K) (factor 1e-3).
- A film changes the matrix, so it is a boundary condition of the analysis. A film inside a load case is refused.
- The heat of each film is reported per label: integral h (T_a - T) dA (into the body positive).

### Checks
The film heat enters the heat balance (see `equilibrium_checks`).

### Validation
`tests/test_heat.py::test_convection_in_series`: surface temperature 20 + q/h and both heat flows to rel 1e-9.

### Sources
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.

## contact_conductance

### Purpose
Heat flow across the interface of two parts that are not bonded: a bolted or pressed joint, a thermal pad, a satellite
unit on its panel. The contact conductance h [W/(m^2 K)] is the inverse of the contact resistance per area; the heat flow
per area is h (T_slave - T_master).

### Method
For every point x of the rule of a slave face the master point is its projection onto the master faces (nearest point,
`feab/kernel/surface.py`); with v = [N_s(x), -N_m(y)] on the 12 nodes of the slave face and the hit master face the
conductance matrix is C = sum h dA v v^T (`feab.kernel.heat.gap_conductance`). C is symmetric positive semi-definite, it
transfers no heat when the two sides have the same temperature (sum N = 1) and it adds the pairs of slave and master
nodes to the matrix pattern. The heat from the master into the slave faces = - sum h dA v . T.

### Why this option
- The meshes of the two parts need not match: one-sided (slave) integration with the projection is the classical
  node-to-surface coupling for heat; a mortar method would need the clipped face overlaps.
- The master faces cut a slave face, so the master shape functions are only piecewise smooth on it: the slave face rule
  is the 6-point rule on 4 x 4 sub-triangles (`GAP_DIVISIONS`), the quadrature error falls quickly with it.
- A linear h is what joint data give (VDI 2230, ECSS-E-HB-31-01 contact conductances); a pressure-dependent h would need
  the structural contact pressure.

### Internal procedure
- A point conducts only when a master face lies over it: its projection may be beside the normal of the slave face by 1 % of
  the face size + half of the gap. So a panel larger than the unit on it conducts only under the unit, whichever side is the
  slave. `info["conductance_area_mm2"]` = the coupled and the whole slave area.
- `Context.add_conductance` refuses faces that share mesh nodes (bonded parts: the same temperature already).
- The points become `tc_conn` (p, 12), `tc_v` (p, 12), `tc_w` (p,) in the discrete model; `heat.assemble` adds w v v^T
  to K in the steady and the transient heat analyses (also in the right-hand side of the prescribed temperatures).
- The conductance heat is internal: it enters the heat balance at the free nodes, not the heat of a condition; the
  heat across each pair is in info["contact_conductance_W"].

### Checks
- The slave and the master selection the same, or h <= 0: `SchemaError`.
- A structural analysis: refused (a thermal boundary condition).
- No master face over the slave faces: error. Less than 99 % of the slave area coupled: a warning with the share.

### Validation
- `tests/test_heat.py::test_contact_conductance_in_series_on_non_matching_meshes`: two cubes with 2 x 2 and 3 x 3 faces at
  the interface: the temperature of both blocks and the jump q / h exact to 1e-8 degC, the heat across rel. 1e-9.
- `test_contact_conductance_in_a_transient_reaches_the_steady_state`: the transient ends in the same steady state.
- `test_contact_conductance_only_where_the_faces_lie_over_each_other`: a foot 10 x 10 on a panel 20 x 20: h x 100 mm^2 with
  either side as the slave; `test_contact_conductance_of_faces_apart_is_an_error_and_a_partial_one_a_warning`.
- `test_contact_conductance_refusals`.

### Sources
1. F. P. Incropera, D. P. DeWitt: Fundamentals of Heat and Mass Transfer. Wiley (thermal contact resistance).
2. ECSS-E-HB-31-01 Part 3A: Thermal design handbook, thermal contact conductance. (not verified)

## radiation_film

### Purpose
A radiation boundary condition gives the heat flow eps sigma (T_a^4 - T^4) between faces and a large ambient (sink).

### Method
- Nodal heat f_i = integral N_i eps sigma (T_a^4 - T^4) dA with T = sum N_j T_j + 273.15 (K) at the 6 points of the tri6 rule.
- Tangent film H_r,ij = -d f_i / d T_j = integral 4 eps sigma T^3 N_i N_j dA at the same points (the "radiation film coefficient"
  h_r = 4 eps sigma T^3 [1]).
- sigma = 5.670374419e-8 W/(m^2 K^4) (CODATA 2018, exact [2]) = 5.670374419e-11 mW/(mm^2 K^4) in the kernel units.

### Why this option
The exact tangent gives the quadratic convergence of Newton [3]. The 6 face points are the points of the convection film, so
one set of face data serves both. A secant film eps sigma (T^2 + T_a^2)(T + T_a) is also common, but it converges only linearly.

### Internal procedure
- `feab.kernel.heat.RadiationFaces`: the face areas at the points are computed once; `evaluate(T, tangent)` gives f, the heat
  per face and H_r; `add_tangent` adds H_r to the values of the matrix on the pattern of K (no change of the pattern).
- The emissivity is grey and diffuse, one value per condition; eps = 0 removes the condition.
- The ambient is a large sink that the face sees completely (view factor 1). Radiation between faces of the model
  (view factors) is the condition `cavity_radiation` (see below).
- The analyses iterate: [analyses: heat](analyses.md#heat), [analyses: transient_heat](analyses.md#transient_heat).

### Checks
- Emissivity outside 0..1 or an ambient below absolute zero: refused. A face point at or below 0 K stops the Newton step.
- The radiation heat enters the heat balance (see `equilibrium_checks`).
- The integrand is not a polynomial of low order: on a face with a non-uniform temperature the 6-point rule has a quadrature
  error that falls with the mesh size.

### Validation
- `tests/test_radiation.py::test_plate_radiating_from_one_face_matches_the_1d_balance`: uniform face temperature, T to 4e-12 K.
- `tests/test_radiation.py::test_energy_balance_with_radiation_only_level`: radiation heat = generation to 1e-9.

### Sources
1. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6th edition. Wiley, 2007 (radiation exchange of a small surface with large surroundings). (not verified)
2. E. Tiesinga, P. J. Mohr, D. B. Newell, B. N. Taylor: CODATA recommended values of the fundamental physical constants: 2018. Reviews of Modern Physics 93, 025010, 2021 (sigma = 5.670374419e-8 W/(m^2 K^4), exact).
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nonlinear heat transfer, Newton-Raphson iteration). (not verified)

## cavity_radiation

### Purpose
The boundary condition `cavity_radiation` gives the grey diffuse radiation exchange between the selected faces of one
enclosure (cavity), for example the panels and the boxes inside a satellite. Faces can shadow each other. An open enclosure
also radiates to space at a given sink temperature (default -270.15 degC = 3 K).

### Method
- Facets: every tri6 face is split into its 4 flat sub-triangles (corner and mid-side nodes; on a curved face they lie on the
  surface). Patches: the faces of one selection whose centroids fall in one cube of side `patch_size` and whose normals have
  the same dominant axis and sign (`patch_size` 0 = one patch per face). One patch has one temperature and one radiosity.
- View factor [1, 2]: F_PQ = 1/A_P sum over the facets a of P of integral_a F_dA->Q dA. The inner part F_dA->Q is exact for an
  unobstructed flat polygon (the contour formula of a differential area to a polygon [1, 3]: F = 1/(2 pi) sum_k gamma_k
  n . (R_k x R_k+1)/|R_k x R_k+1|), after the facet of Q is clipped by the tangent plane of the point. The outer integral is a
  3-point rule on each facet, refined into 4^k sub-triangles when the facet is large against its distance d to the other
  patch: k = 1 + ceil(log2(h / d)), at most `MAX_LEVEL` = 4.
- Shadowing: the unobstructed value times the visible fraction of `rays` (default 16) fixed sample rays between the two patches
  (low-discrepancy points on their facets; a patch of more than 4 facets: at equal steps of its area, so over the whole patch). A ray is a segment tested against all facets of the enclosure (Moller-Trumbore [4]
  on a bounding-volume hierarchy); the facets of the two patches do not block. Pairs with both view factors below 1e-5 are not
  ray tested.
- Pairs that cannot be blocked are not ray tested (exact, the result does not change). Each selection (group) gets its own
  bounding-volume hierarchy and a shape test: (a) every vertex of the enclosure is on the front side of every facet plane of
  the group (the group bounds a convex region that holds the enclosure, for example an outer sphere): the group blocks no
  ray; (b) every vertex of the group is on the back side of every facet plane of the group (a convex body): a ray that starts
  or ends on this group does not meet it again. A pair with no group left that can block is visible (fraction 1).
- Reciprocity and closure [1]: G = A F is made symmetric (mean of G and G^T). Closed enclosure: symmetric scaling
  G_PQ -> s_P s_Q G_PQ until every row sum of F is 1 (to 1e-13). Open: the rows above 1 are scaled down the same way;
  F_space = 1 - row sum goes to space.
- Radiosity (net radiation method [1, 2]): J = eps E_b + (1 - eps) H, H = F J + F_space E_s, net outgoing heat
  q = A eps (E_b - H). It is linear in E_b = sigma T^4: q = Q E_b - c E_s with a constant dense matrix Q (from one LU solve of
  I - diag(1 - eps) F). E_b of a patch = area mean of sigma T^4 at the 6 points of its tri6 faces.
- Nodal heat: f_i = -sum_P (integral_P N_i dA / A_P) q_P (consistent face weights; the weights of a patch sum to 1, so the heat
  of the nodes equals the heat of the patches).

### Why this option
- The contour formula is exact for the inner integral, also for touching and perpendicular patches, where a double area
  Gauss rule (1/r^2) is poor. The hemicube needs a rasterizer and has aliasing; Monte Carlo view factors have noise that falls
  only with 1/sqrt(N). Rays are used only for the visible fraction.
- The radiosity matrix Q is computed once; then each Newton iteration costs only products with Q.
- Reciprocity and closure are physical laws: after the correction a closed enclosure conserves energy exactly
  (sum q = 0 for any temperatures).

### Internal procedure
- Ray pairs: sample i of patch P goes to sample (s i + 1) mod n_r of patch Q, s = the smallest stride >= 5 coprime with
  n_r (a permutation for every n_r; s = 5 for 16 rays). A face in two selections of one cavity, in two cavities, or
  also under `radiation` is refused (it would radiate twice).
- `feab.kernel.cavity`: `view_factors`, `radiosity_operator`, `Cavity` (one enclosure on the mesh) and `RadiationSet`
  (radiation to the ambient plus the cavities, the interface of `RadiationFaces`).
- Settings of the feature: `selections`, `emissivity` (one value or one per selection), `closed` (default false),
  `space_temperature` (degC), `patch_size` (mm, default 0), `max_patches` (default 4000), `rays` (default 16, 0 = no
  shadowing), `curve` (optional time curve: in `transient_heat` the space temperature is space_temperature * a(t), as the
  ambient of `radiation`; the steady analysis uses factor 1). A change of the space temperature changes only the vector
  c sigma T_s^4, not the view factors or Q.
- Parallel work (numba): the view factor loop runs over all patch pairs; the ray loop runs over pairs of patch rows (row k and
  row np-1-k together), so all threads get the same work. A view factor contribution of a facet a is 0 without a
  computation when the bounding sphere of the other patch is fully behind the plane of a.
- The face normals of the mesh point out of the material, i.e. into the cavity.
- The view factors are computed once per model (also for all steps of a transient analysis).
- Tangent: d q / d T = Q D (D = 4 sigma T^3 weights) couples all nodes of the enclosure, so it is dense. The factored matrix
  gets only the local part (the diagonal of Q on each face, inside the sparse pattern). The Newton correction comes from
  GMRES (SciPy [5], relative tolerance 1e-12, restart 40, at most 5 restarts) on the full tangent, with the factored sparse
  matrix as the preconditioner. Newton and its convergence test are those of [analyses: heat](analyses.md#heat).
- Explicit transient: the critical step uses the Gershgorin bound of the cavity tangent (|W|^T |Q| d).
- Memory: the dense steps are done in place. The heat analyses keep only Q (8 np^2 bytes; 4000 patches: 0.13 GB); F is
  released after Q is formed (`keep_factors=False`). The peak of the build is in the LU solve of the radiosity system: F, the
  system matrix, the right-hand side, the two work copies of the solver and the solution, about 6 x 8 np^2 bytes (4000
  patches: about 0.8 GB; an estimate from the array count, not measured). More than `max_patches` patches: clear error before the computation.
- `info["cavity_radiation"]` of the results: patches, facets, rays, blocked pairs, the reciprocity error and the closure error
  BEFORE the correction, the scaling iterations, the times and the memory.

### Checks
- Emissivity outside 0..1, one emissivity count that does not fit, a selection twice: refused by the schema.
- A space temperature below absolute zero (also with a time curve at a given time): error.
- More patches than `max_patches`: error. A patch of a closed enclosure that sees no other patch (normals out of the cavity):
  error.
- The closure error before the correction is reported: a large value (more than a few per cent) means a coarse mesh, too few
  rays or a leaking "closed" enclosure.
- The cavity heat enters the heat balance like the radiation to the ambient (see `equilibrium_checks`).

### Validation
Synthetic tri6 surfaces (`tests/test_cavity_radiation.py`, no Gmsh):
- Two parallel squares 10 x 10 at 5 [3]: F = 0.415253 against the catalogue formula, rel. error 1e-6.
- Perpendicular rectangles with a common edge (10 x 6 and 10 x 4) [3]: rel. error below 5e-3.
- Coaxial parallel discs r 5 and 8 at 6 [3] (48-sided polygons, compared with discs of the same area): rel. error below 1e-2.
- Closed cube: closure error before the correction below 5e-3, after 1e-12; opposite and adjacent faces against the catalogue
  below 5e-3.
- Sphere in a sphere (r 4 and 10, with shadowing by the inner sphere): F_12 = 1, F_21 = A_1/A_2; closure error before the
  correction below 0.05.
- Large parallel plates (1000 x 1000 at 2): net flux against sigma (T1^4 - T2^4)/(1/eps1 + 1/eps2 - 1) 1.6 % higher (the open edges see
  black space), against the
  three-surface network with the catalogue view factor 8e-4 (facets 125 times the gap).
- Squares 10 x 10 at 5 open to space at 3 K: against the hand radiosity network (one patch per square) 1e-4; black faces 1e-5.
- Concentric spheres: q = sigma A1 (T1^4 - T2^4)/(1/eps1 + A1/A2 (1/eps2 - 1)) [2] below 2e-3; closed energy balance 1e-12.
- Long concentric cylinders (L/r2 = 40, open ends): the same formula below 1e-2.
- Heat analyses (two tet10 plates, conduction + cavity + space): steady against the network with conduction 1e-5, heat balance
  below 1e-8; transient reaches the steady state to 1e-3; with radiation to the ambient on another face the balance holds,
  explicit and backward Euler transient agree within 1e-2 of the rise (4e-3).
- Time curve of the space temperature (`test_space_temperature_time_curve_in_transient_heat`): space 100 degC with a(t) = 2
  gives the result of space 200 degC to 1e-12; a ramp a = 1 -> 2 gives a temperature between the two; the steady analysis uses
  factor 1; a curve that takes the space below absolute zero is refused.
- Squares 10 x 10 at 5 with a screen over one half at mid height (`test_half_a_screen_between_patches_of_many_facets`): F = 0.2071
  (Monte Carlo): patch size 0: 0.3 %, 2.5 mm: 2 %, 5 mm: 4 %; one patch for a whole square with 16 rays: 12 %. Keep the patches
  small against the shadows.
- Speed (sphere in a sphere, level 3: 2560 patches, 10240 facets, 16 rays, same machine load): build 42.6 s -> 11.5 s
  (shadowing 33.2 s -> 2.2 s, view factors 6.8 s -> 6.5 s). The view factor matrix F is bit-identical (max change 0).

### Sources
1. J. R. Howell, M. P. Menguc, R. Siegel: Thermal Radiation Heat Transfer, 6th edition. CRC Press, 2015 (view factors, contour integration, reciprocity, enclosure analysis). (not verified)
2. M. F. Modest: Radiative Heat Transfer, 3rd edition. Academic Press, 2013 (net radiation method, view factor algebra). (not verified)
3. J. R. Howell: A Catalog of Radiation Heat Transfer Configuration Factors, online, http://www.thermalradiation.net/indexCat.html (configurations: parallel rectangles, perpendicular rectangles with a common edge, coaxial discs, concentric spheres). (not verified)
4. T. Moller, B. Trumbore: Fast, minimum storage ray-triangle intersection. Journal of Graphics Tools 2(1), 1997, 21-28. (not verified)
5. Y. Saad, M. H. Schultz: GMRES: a generalized minimal residual algorithm for solving nonsymmetric linear systems. SIAM Journal on Scientific and Statistical Computing 7(3), 1986, 856-869 (the SciPy implementation is used). (not verified)

## solar_load

### Purpose
Sunlight absorbed by faces: the solar band of a two-band radiation model. The infrared band is `radiation` or
`cavity_radiation`. A white paint has alpha 0.2 and eps 0.9: one grey value cannot give both.

### Method
- Direct light: q = alpha S cos(theta) at the points of every tri6 face; a point in the shade gets 0. S = 1361 W/m^2 is the
  mean at the Earth.
- Shadows: a ray from the point to the Sun against all outer facets of the model (Moller-Trumbore on a bounding-volume
  hierarchy, as for `cavity_radiation`).
- Reflections (option): diffuse, J = (1 - alpha)(E + F J) per patch with the view factors F of `cavity_radiation`; absorbed =
  alpha (E + F J); the rest goes to space.

### Why this option
At the temperatures of a structure nothing is emitted in the solar band, so the absorbed light does not depend on the
temperatures. It is a load, not a part of the Newton iteration. Mirror-like (specular) reflection is not included.

### Internal procedure
- `feab.kernel.solar`: `direct` (nodal loads and lit projected areas), `Reflections` (one LU solve, kept for all cases).
- `divisions` n gives 6 n^2 test points per face; the edge of a shadow is as sharp as these points.
- Not included: albedo and infrared of a planet, an orbit: that is `orbit_load`. In `transient_heat` the field `curve` scales
  the load over time, but it does not turn the direction.

### Checks
- `info["solar"]` per case: incident, directly absorbed, absorbed after reflections and reflected power [W].
- A note when the light reaches no selected face; a face in two selections is refused.

### Validation
`tests/test_shell_heat.py`: a panel in the Sun with alpha S = 2 eps sigma T^4; the lit area of a sphere pi r^2 and the shadow
of a disc; the reflections in a hemisphere against alpha S pi r^2 / (1 - (1 - alpha) / 2).

### Sources
1. J. R. Howell, M. P. Menguc, R. Siegel: Thermal Radiation Heat Transfer. CRC Press (semigrey enclosures, net radiation method). (not verified)
2. G. Kopp, J. L. Lean: A new, lower value of total solar irradiance. Geophysical Research Letters 38, L01706, 2011 (1360.8 W/m^2). (not verified)

## orbit_load

### Purpose
Heat absorbed by the faces of a spacecraft on an orbit: the Sun with the eclipse, the sunlight reflected by the planet
(albedo) and the infrared radiation of the planet. The table of the orbit is in the axes of the model; it is typed in, or
the optional module `feab-gmat` makes it from a report of GMAT. The emission of the faces is a support of its own
(`radiation`, or `cavity_radiation` to space).

### Method
- Sun: as `solar_load` (parallel beam, shadows of the model), times the visible part of the Sun.
- The planet is a sphere with a diffuse surface. A face sees it as a cap of the sky of the half angle asin(R / d). The cap is
  divided into rays: Gauss points in sin^2 of the angle from its centre (`rings`) times 12 directions. Every ray is a beam
  with the shadows of the model.
- Radiance of a ray: solar band a S mu / pi, infrared (q + q_day mu) / pi. mu = max(cos zeta, 0), zeta is the zenith angle of the
  Sun where the ray meets the surface. Absorbed: alpha times the solar band, eps times the infrared.
- Time: every point of the table is one load vector with a triangular load-time curve, so the load is linear between the
  points. `period` repeats the table. The weights of the curves are chosen so that the sum at factor 1 is the time mean: the
  steady `heat` analysis uses it.

### Why this option
The absorbed heat does not depend on the temperature, so it is a load. The kernel knows the format of no orbit program, so a
project opens and solves without the module `feab-gmat`. For a face that sees the whole planet the integration over the cap
is exact.

### Internal procedure
- `feab.kernel.orbit`: `cap_rays`, `PlanetView` (a planet direction that changes by less than 0.25 deg shares the shadow tests), `hat_tables`.
- Memory: one load vector per point of the table in `transient_heat`. A large model needs tens of points, not hundreds.
- Not included: reflections between the faces, a different albedo of ocean and land, mirror-like reflection. The time step `dt`
  must be short against the eclipse; edges shorter than the step are only approximate.

### Checks
- `info["orbit"]`: the times and the absorbed power from the Sun, the albedo and the planet [W] at every point, and the means.
- Refused: times that do not increase, a zero direction, a distance below the surface of the planet, a face in two selections.

### Validation
`tests/test_orbit_load.py`: the view factor of a sphere (R/d)^2 cos(lambda) and a plate parallel to the direction of the
planet; the albedo and the day side of a Lambert sphere (2/3); the time mean in the steady analysis; a thin plate over two
revolutions against the ordinary differential equation.

### Sources
1. D. G. Gilmore (ed.): Spacecraft Thermal Control Handbook, Vol. I. The Aerospace Press, 2002 (orbit environment). (not verified)
2. J. R. Howell: A Catalog of Radiation Heat Transfer Configuration Factors (sphere and plane element). (not verified)

## thermal_strain

### Purpose
A temperature change dT = T - T_ref of a load case makes a thermal strain alpha dT in a structural analysis.

### Method
- Thermal force f_th = sum_q w det J B_q^T C alpha dT_q (1, 1, 1, 0, 0, 0), dT_q = sum_i N_i(q) dT_i at the 4 Gauss points.
- Stress sigma = C (epsilon - alpha dT) at the same points.
- Internal forces are then K u - f_th, so the reactions stay "internal minus external mechanical forces".

### Why this option
The same points as the stiffness and the recovery keep the equilibrium check exact.
This is also the rule of CalculiX, so the results compare node for node.

### Internal procedure
- The nodal dT comes from `uniform_temperature`, from `temperature_expression` (T(x, y, z, r) - T_ref, r = sqrt(x^2 + y^2),
  evaluated by the safe evaluator `feab.kernel.expression`: numbers, the variables, + - * / ** %, comparisons and a fixed
  list of functions, no `eval`) or from `temperature_field` (a heat analysis, see [links](links.md#temperature_field)).
- dT of a node is the sum of all temperature loads of the case.
- alpha is isotropic, per material. A material without alpha is refused when a case has a temperature change.
- The integrand B^T C N dT is degree 3 on a straight element; the 4-point rule (degree 2) is not exact for it, but it is
  consistent with the recovery, so the free expansion is stress-free and the balance is exact.

### Checks
The equilibrium scale includes the size of the thermal forces (`extra_scale`), so a stress-free expansion is judged on them.

### Validation
`tests/test_heat.py::test_uniform_temperature_free_and_restrained`: free expansion u = alpha dT x to 1e-12;
restrained stress -E alpha dT to rtol 1e-9, reaction to 1e-9, imbalance below 1e-10.

### Sources
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.

## mass

### Purpose
The mass (and the heat capacity) has two forms: the consistent matrix for the implicit methods and the eigen problem,
the lumped diagonal for the explicit methods.

### Method
- Consistent: M_ij = rho integral N_i N_j dV at the 64 points, on the stiffness pattern of the free DOFs, the same value for each component.
- Lumped (HRZ): the diagonal of the consistent element matrix scaled to the element mass,
  m_i = m_e M_ii / sum_j M_jj [1]. Every node gets a positive share and the total mass is exact.

The stable step of the explicit methods needs lambda_max of A x = lambda diag(m) x:
- an estimate by 100 power iterations on diag(m)^-1/2 A diag(m)^-1/2 from a random start (seed 0),
- the Gershgorin bound max_i sum_j |A_ij| / m_i, which is a guaranteed upper bound [2].
FEAB takes lambda = min(Gershgorin, 1.1 times the estimate).
Heat (forward Euler): dt < 2 / lambda. Dynamics (central differences): dt < 2 / omega_max, omega_max = sqrt(lambda).
The used limit is 0.9 times the critical step.

### Why this option
- A row-sum lumping gives negative corner masses for tet10; HRZ keeps all masses positive.
- The explicit methods need only the diagonal: no factorization and no factor memory.
- The Gershgorin bound alone is often too pessimistic (a smaller step than needed); the power estimate alone can be too low.

### Internal procedure
- The 1.1 factor on the power estimate is a margin, not a guarantee. When the 100 iterations converge slowly (close top
  eigenvalues), the estimate can be low by more than 10 %. The explicit methods then become unstable and stop at the first NaN.
- The info of a result records `lambda_estimate`, `lambda_gershgorin` and `critical_step_s`.

### Checks
- A material without density is refused in the dynamic analyses and the modal analysis.
- A NaN in an explicit solution stops it with "the explicit solution became unstable".

### Validation
- `tests/test_dynamics.py::test_lumped_mass_is_positive_and_exact`: all masses positive, total to 1e-12.
- `tests/test_modal.py::test_free_body_has_six_rigid_modes`: rigid effective mass = total mass to 1e-6.
- `tests/test_dynamics.py::test_explicit_agrees_with_implicit`: the used step is below the critical step.

### Sources
1. E. Hinton, T. Rock, O. C. Zienkiewicz: A note on mass lumping and related processes in the finite element method. Earthquake Engineering and Structural Dynamics 4 (3), 245-249, 1976.
2. G. H. Golub, C. F. Van Loan: Matrix Computations, 4th edition. Johns Hopkins University Press, 2013 (Gershgorin theorem, power method). (not verified)

## element_blocks

### Purpose
Stiffness and mass outside the tet10 elements: surface springs, point masses on reference points or on faces, surface
masses. One mechanism for every structural analysis that eliminates constraint equations.

### Method
A block is a symmetric dense matrix K_b and / or M_b on a list of DOFs d_b (extended numbering: mesh DOFs, then the DOFs of
the extra nodes). A = the sparse sum of the blocks. With u = T w + c (no constraint equations: T selects the free DOFs,
c = the prescribed values) the reduced system gets T^T A_K T in K, - T^T A_K c on the right-hand side and T^T A_M T in the
consistent mass (`Space.block_map`, `blocks.insert_upper`). The sparsity pattern gets every pair of nodes of a block and
the masters of its dependent nodes before the assembly (`assembly.assemble(..., groups)`, `constraints.assemble`).

### Why this option
- Assembling the blocks into the pattern keeps one factorization and the symmetric positive definite system.
- Sparse products T^T A T reuse the map of the constraint elimination, so a spring on a rigid face or a mass on a pair needs
  no special case.

### Internal procedure
- Statics: the forces of the stiffness blocks A_K u join the internal forces in the equilibrium check; the reaction of an
  elastic support = - its spring forces.
- Lumped mass: blocks on extra nodes exactly; blocks on mesh DOFs by HRZ per component.
- Uniform acceleration: the mesh part of M_b a is a nodal load of the case (`Context.add_acceleration`), the part on extra
  nodes enters through `Space.inertia`.
- Analysis types without the capability "constraints" refuse blocks.

### Checks
- A block larger than 6000 DOFs, a DOF twice in a block, a non-symmetric block: `DiscretizationError`.
- An entry of T^T A T outside the pattern: `BlockError` (an internal error).

### Validation
- `tests/test_masses.py` (all tests) and `tests/test_loads.py::test_rotation_loads_a_point_and_a_surface_mass`.

### Sources
1. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014, assembly of element matrices. (not verified)

## memory_plan_precision

### Purpose
The memory plan decides before the factorization whether a solve fits into the memory and in which precision.

### Method
Precision rule (`Factorization`, precision "auto"):
1. float64 when its peak memory fits the budget (or when there is no budget),
2. float32 with iterative refinement in float64 when only float32 fits,
3. else `MemoryPlanError` with the numbers. A solve that would page is never started.

A caller that solves a large model only a few times asks for float32 already when the float64 plan needs at least
`mixed_above_gb` (it fits, but float32 is cheaper): the static analysis from `MIXED_GB` = 2 GB, the iterations of the
topology optimization from 0.5 GB (`topology.ITERATION_MIXED_GB`; its final design is solved by the plain rule).
Analyses with many solves per factor (time stepping, Newton iterations) and the eigen solvers keep the plain rule.
Measured (box 100 x 100 x 300 mm, 313 632 DOF, 2 load cases): float64 peak 4.3 GB, factor 21.6 s, solve 1.1 s;
float32 peak 2.3 GB, factor 12.3 s, solve with 5 refinements 2.9 s, solution equal to 2.5e-12.
At 79 380 DOF (plan 0.8 GB) float32 saves only 0.4 s of 2.1 s, so the static solve keeps float64 there.

Iterative refinement [1]: X <- X + A^-1 (B - A X) with the factor, until the normwise backward error
max_k ||r_k||_inf / (||A||_1 ||x_k||_inf + ||b_k||_inf) <= 1e-12, at most 50 steps.
For a symmetric matrix the 1-norm equals the infinity norm.

A float32 factor needs more: the backward error alone does not bound the error of X. The error of X is about
cond(A) times the backward error, and with a float32 factor the refinement can stall while the backward error is
already small (thin plate 300 x 300 x 0.5 mm: backward error 4e-10 after 50 steps, displacement 10 % off; two materials
with E ratio 1e6: backward error 4e-14 at once, X off 2.5e-5). So a float32 solve is accepted only when the refinement
converges: the corrections shrink (rate q = |dX_k| / |dX_k-1| < 1) and the error left after the last correction,
estimated as max|dX| / max|X| (per column) times max(1, q / (1 - q)), is at most `FORWARD_TOL` = 1e-8.
Why 1e-8: when the float32 refinement converges at all, cond(A) u32 < 1 (u32 = 6e-8), so the float64 limit
cond(A) u64 is below u64 / u32 = 2e-9 and 1e-8 is always reachable; it is also far below any engineering accuracy.
When the predicted number of steps exceeds the limit, the corrections stop shrinking, or the limit is reached, the
factor is repeated in float64 (when that plan fits the budget, else `SolverError`) and the solve starts again.

### Why this option
- float32 halves the factor memory. In FEA Studio float32 plus refinement took 0.42-0.50 of the float64 time on compact bodies.
- The backward error is the correct acceptance measure: the relative residual of thin parts is large with every solver.
- A plan before the factorization prevents paging and the abort of rslab on a failed allocation.

### Internal procedure
- Budget: 80 % of the free RAM at the start of the solve (psutil), or the session value `set_memory_budget`.
- The plan uses `memory_plan(precision, nrhs)` of the symbolic analysis for the number of right-hand sides.
- A solve is accepted between 1e-12 and 1e-8 when the 50 steps do not reach 1e-12; the info records the backward error
  and a `warning`. The heat analyses copy the solver warnings to `info["warnings"]` (the result checks of the session).
- A float32 factor that the engine refuses, or whose refinement does not converge, is repeated in float64 when the
  float64 plan fits the budget ([solvers: rslab](solvers.md#rslab)); the plan then stays float64 (also for `refactor`).
- A NaN backward error (a diverged refinement) is an error, not an accepted solve.
- The eigen driver and the frame analyses always use float64.
- The norm of the matrix is calculated once and kept for all later solves (time stepping).

### Checks
- Backward error above 1e-8 after the refinement: `SolverError` "the system is nearly singular".
- float32: a refinement that does not converge to 1e-8 and a float64 plan above the budget: `SolverError`
  "the refinement of the float32 factor did not converge ... does not fit the budget".
- `MemoryPlanError` when the chosen precision does not fit.

### Validation
Every solving test checks results that need a backward error near round-off, for example `tests/test_static.py::test_uniform_tension_is_exact` (rtol 1e-9).
`tests/test_solver.py` forces the float32 path (precision argument and a budget between the two plans) and the warning.
`tests/test_solver.py::test_a_float32_solve_is_accepted_only_when_the_refinement_has_converged`: 1D Laplacians with
10 000 and 30 000 unknowns, where the backward error alone accepted float32 solutions 6.6e-6 and 8.6e-5 off: now within
1e-8 of float64 (the second one repeated in float64); with float64 above the budget it is a `SolverError`.

### Sources
1. N. J. Higham: Accuracy and Stability of Numerical Algorithms, 2nd edition. SIAM, Philadelphia, 2002 (chapter 12, iterative refinement).
2. rslab documentation (`memory_plan`, `inertia`). https://pypi.org/project/rslab/

## equilibrium_checks

### Purpose
Every static and steady heat result is checked against its loads. A result that fails the check is not given to the user.

### Method
- Structural (`feab.post.reactions_and_balance`): R = F_int - F. The reaction of a support is the sum of R on its DOFs.
  The imbalance of a case is sum |R_free| / (sum |F| + sum |R_fixed| + sum |F_th|). Limit `EQUILIBRIUM_TOL` = 1e-6.
- Heat (`heat.heat_flows`): R = K T + H T - F - f_r(T) at the nodes (f_r = radiation); the imbalance of the free nodes is
  sum |R_free| / (sum |loads| + sum |R_fixed| + sum |film heats| + sum |radiation heats| + floor). Limit `BALANCE_TOL` = 1e-6.
  floor = 2e-6 sum|K| max|T| judges a body without heat flow by round-off.
- Frames: the global force and moment balance with the exactly integrated loads (see [analyses: frame_static](analyses.md#frame_static)).

### Why this option
The check finds wrong inputs and solver failures that give a plausible but wrong field.
In FEA Studio a solver once returned a reaction of -136.8 N instead of 100 N without any message; the equilibrium check found it.

### Internal procedure
- The internal forces of the recovery equal K u at the same points, so a correct solution gives an imbalance near 1e-12.
- The transient structural analyses and the response analyses have no equilibrium check (inertia forces are not in the balance).
- The transient heat analysis reports the heat flows with the capacity rate of the last step; its balance value is None.

### Checks
- Static: imbalance above 1e-6 raises `EquilibriumError`.
- Steady heat: imbalance above 1e-6 raises `HeatBalanceError`.

### Validation
- `tests/test_static.py::test_gravity_reaction_is_the_weight`: imbalance below 1e-10.
- `tests/test_heat.py::test_linear_conduction_is_exact`: balance below 1e-10.
- `tests/test_session.py::test_cantilever_in_worker` (slow): imbalance below 1e-8.

### Sources
1. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10 March 2026 (model checks). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
2. FEA Studio project notes (`CLAUDE.md`, conventions: the wrong reaction of a solver found by the equilibrium check); not a publication.

## mesh_convergence

### Purpose
The command `convergence` checks if a result quantity converges with the mesh. It estimates the discretization error.

### Method
Procedure of Celik et al. [3] after Roache [1, 2], with Richardson extrapolation [4]:
- representative element size h = (V / N)^(1/3), V = volume, N = elements; h1 < h2 < h3, 1 = finest; r21 = h2 / h1, r32 = h3 / h2;
- eps21 = phi2 - phi1, eps32 = phi3 - phi2, convergence ratio R = eps21 / eps32 [5]: 0 < R < 1 monotone convergence,
  -1 < R < 0 oscillatory convergence, R >= 1 or R <= -1 divergence;
- observed order p = |ln|eps32 / eps21| + q(p)| / ln r21, q(p) = ln((r21^p - s) / (r32^p - s)), s = sign(eps32 / eps21), by fixed-point iteration;
- phi_ext = (r21^p phi1 - phi2) / (r21^p - 1), e_a = |(phi1 - phi2) / phi1|, GCI_fine = Fs e_a / (r21^p - 1);
- Fs = 1.25 for three meshes or more; for two meshes Fs = 3.0 and p = the theoretical order (assumed).

### Why this option
- The GCI is the published and widely used way to report a grid refinement study. It gives an error band, not only a trend.
- The theoretical orders of tet10 on a smooth solution [6]: displacement 3, stress 2, frequency 4.
- Roache's check GCI32 = r21^p GCI21 is near 1 by construction when p comes from the same three meshes. So FEAB accepts the
  asymptotic range only when the convergence is monotone AND the observed p is within 25 % of the theoretical order.

### Internal procedure
- Levels: the mesh of the analysis, then `levels - 1` meshes, each `ratio` (default 1.5) times finer. `refine` global scales
  size, min_size, part sizes, sphere sizes and face sizes; `local` scales only the sphere and face sizes.
- The analysis and every source on the same mesh are solved again at each level. Sources on other meshes stay (their
  fields are transferred, see [links: mesh_transfer](links.md#mesh_transfer)).
- Quantities: `max_von_mises` (model, a part or a selection; with its location), `von_mises_at` and `displacement_at` a point
  (tet10 interpolation; component x, y, z or magnitude), `frequency` of the elastic mode `mode`.
- p is computed from the three finest meshes; with more levels `p_triplets` gives p of every triplet.
- After the run the mesh settings and the cached results are restored. The first level is the current mesh, so its results stay.
- All values are JSON (MCP).
- Adaptive refinement (`adapt_mesh`): solve, the Zienkiewicz-Zhu estimate of every case; while the largest relative
  error eta exceeds the target, refinement spheres go on the `spheres` elements with the largest indicator eta_e (at least
  two median element sizes apart; radius 2 h, size `factor` h of that element) and the analysis is solved again. Unlike
  `convergence` the refined mesh stays. A singular point keeps its error: the cycles then end above the target.

### Checks
- Warning: r21 below 1.3.
- Singularity: divergence, or p below 0.5. The result has `singular` and a warning (support edge, point load, sharp re-entrant edge).
- Warning: the maximum moves by more than 2 elements (2 h of the finer mesh) between two levels.
- Warning: the maximum on the finest mesh lies within 1.5 elements of the nodes of a support selection.
- Two levels with the same h (the geometry limits the size): error.
- FEAB has no other singularity classification: a point load or a re-entrant edge is found only by the non-convergence.

### Validation
- `tests/test_meshes.py::test_gci_of_an_exact_power_law`: phi = 2 + 0.3 h^2 gives p = 2 to 1e-10 and phi_ext = 2 to 1e-12; two
  meshes use Fs 3.0; phi = 10 h^-0.3 is flagged singular.
- `tests/test_meshes.py::test_convergence_of_an_exact_frequency`: block 40 x 10 x 10 mm on sliding supports, first frequency =
  half a longitudinal wave sqrt((lambda + 2 mu) / rho) / (2 L) = 75012.248 Hz (exact [7]). Sizes 4, 2.67, 1.78 mm (Gmsh):
  p = 3.49 (theory 4), monotone, asymptotic; phi_ext = 75012.2474 (relative error 6e-9, finest mesh 2.2e-7); the GCI band
  [75012.243, 75012.286] contains the exact value. 3 levels in 7-8 s.
- `tests/test_meshes.py::test_convergence_flags_the_clamped_edge_and_hot_spot_refinement`: cantilever with a clamped face, max von
  Mises 234.5, 237.0, 268.2 MPa: monotone divergence, p = -6.0, warnings singularity, maximum moving, maximum at the support.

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
A distorted mesh solves without an error and gives wrong stresses. The mesh quality check finds the inverted, folded and
badly shaped tet10 elements of a generated mesh before the solve: in the setup check, in the command `mesh_quality` and in the
window colouring Mesh quality.

### Method
Three measures of every tet10 element (`feab/mesh/quality.py`):
- Jacobian ratio = min det J / max |det J| of the isoparametric map x(r, s, t) = sum N_j x_j, sampled at the 4 Gauss points of
  the stiffness rule and at the 4 corners. With the mid-side nodes at the middle of straight edges det J is constant (ratio 1).
  Curved or shifted mid-side nodes make it vary. Ratio <= 0: det J changes sign, the element is inverted or folded. This is
  minJ / maxJ of Gmsh for high-order elements [1] and the reciprocal of the ANSYS MAPDL Jacobian ratio (max / min) [2].
  A mid-side node of one edge moved to alpha times the edge gives exactly (4 alpha - 1) / (3 - 4 alpha); the quarter point
  (alpha = 1/4) gives 0.
- Radius ratio = 3 r_in / R_circ of the corner tetrahedron: 1 for the regular tetrahedron, towards 0 for a sliver, needle, wedge
  or cap. It is the gamma measure of Gmsh [1].
- The smallest and the largest dihedral angle of the corner tetrahedron (70.53 deg for the regular one). An angle near 180 deg
  spoils the gradient of the interpolation (strains, stresses); an angle near 0 deg spoils the conditioning of the stiffness
  matrix [3].

Thresholds (constants of `feab/mesh/quality.py`):

| Measure | Poor | Invalid | Source |
|---|---|---|---|
| Jacobian ratio | < 0.1 | <= 0 | Gmsh optimises high-order elements below `Mesh.HighOrderThresholdMin` = 0.1 [1]; ANSYS warns at max / min > 30 [2]; every solver stops on det J <= 0 (CalculiX, Abaqus "negative Jacobian") |
| Radius ratio | < 0.1 | - | Gmsh optimises tets below gamma = 0.3 (`Mesh.OptimizeThreshold`) [1]; 0.1 marks a degenerate tet |
| Dihedral angle | < 5 deg or > 170 deg | - | the face-angle limits of Abaqus/CAE Verify Mesh (5 / 170 deg) [4], applied to the dihedral angles [3] |

### Why this option
- The Jacobian ratio is the only measure that sees the mid-side nodes: a straight-sided sliver has ratio 1, a perfectly shaped
  corner tet with a folded curved edge has ratio < 0. The corner shape measures see what the Jacobian does not. Both are needed.
- The samples are the points where the stiffness is integrated (a negative det J there is a wrong stiffness) and the corners
  (where the stresses are extrapolated to and where a curved edge folds first).
- Thresholds from the mesher and the solvers in use: a mesh that Gmsh would still optimise is reported.

### Internal procedure
- `tet10_quality(nodes, tets)` is vectorised NumPy in chunks of 200000 elements (one matrix product for the 8 Jacobians,
  cross products written out). A mesh without tets (hex20, surface parts) gives an empty result.
- `mesh_quality_of(mesh)` keeps the result on the mesh object: one computation per generated mesh (the session keeps one mesh
  object per mesh key), however often the setup check runs.
- `check_setup`: an inverted element = error `mesh_inverted`; a flat element (radius ratio below 1e-6 or a dihedral angle above
  179 deg, typically an edge of one body lying in a face of a touching body) = error `mesh_degenerate` with the parts, the worst
  element and the box of all of them (the command `mesh` reports them too); a Jacobian ratio below 0.1 = warning `mesh_distorted`; poor
  shapes in 1 % of the elements or more = warning `mesh_poor_shape`, fewer = a note. Each message gives the count, the worst
  element with its place and the fixes: a finer mesh or a local refinement, `curvature_elements`, `high_order_optimize` or
  `second_order_linear`, removing small features from the geometry.
- `mesh_quality(mesh, per_element, worst)`: thresholds, counts (all and per part), min / mean / max of each measure, the worst
  elements (0-based index, part, value, centroid); the arrays of all elements only with `per_element`.
- Window: the colouring Mesh quality shows per surface node the smallest Jacobian ratio of the elements at that node, with the
  legend of the results.
- Time: 0.45 s for 100 000 elements, 4.5 s for 1 000 000 (once per mesh).

### Checks
- The setup check blocks the solve on inverted elements (error) and asks on distorted ones (warning).
- The kernel stops with `ElementError` on det J <= 0 at a Gauss point (see [tet10](#tet10)); the check finds it earlier, also
  at the corners and for the CalculiX analyses.

### Validation
- `tests/test_mesh_quality.py::test_regular_tet10_is_perfect`: ratio 1, radius ratio 1, dihedral 70.53 deg; scale, rotation and
  translation do not change them.
- `tests/test_mesh_quality.py::test_shifted_mid_side_node_gives_the_exact_jacobian_ratio`: (4 alpha - 1) / (3 - 4 alpha) for
  alpha = 0.4, 0.3, 0.28 to 1e-6.
- `tests/test_mesh_quality.py::test_inverted_and_folded_elements_are_invalid`: swapped corners -1, quarter point 0, past it < 0.
- `tests/test_mesh_quality.py::test_sliver_has_a_poor_shape_but_a_perfect_jacobian`.
- `tests/test_mesh_quality.py::test_check_setup_errors_on_inverted_and_warns_on_distorted_elements`,
  `test_check_setup_warns_on_many_slivers`, `test_quality_is_computed_once_per_mesh`,
  `test_window_colours_the_surface_by_mesh_quality`.

### Sources
1. C. Geuzaine, J.-F. Remacle: Gmsh reference manual (options Mesh.HighOrderThresholdMin, Mesh.OptimizeThreshold; plugin AnalyseMeshQuality). https://gmsh.info/doc/texinfo/gmsh.html
2. Ansys Mechanical APDL Theory Reference, section "Element shape testing" (Jacobian ratio; SHPP limits). (section number not verified)
3. J. R. Shewchuk: What is a good linear finite element? Interpolation, conditioning, anisotropy, and quality measures. University of California at Berkeley, 2002.
4. Abaqus/CAE User's Guide, "Verifying your mesh" (default shape criteria). (not verified)
