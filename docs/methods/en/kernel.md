# Kernel methods

The kernel (`feab/kernel/`) is the own code of FEAB: reference elements, assembly, load integration, recovery,
heat conduction, mass, and the solver interface. It contains no equation solver and no eigensolver.
The kernel functions are compiled with numba (`cache=True`) and run on one thread in a fixed order.

## tet10

### Purpose
The tet10 element is the only volume element of FEAB. It carries the structural analyses (3 DOFs per node)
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
- The plain average does not weight by volume. At a material interface the nodal stress is the mean of both materials.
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
- `Context.add_conductance` refuses faces that share mesh nodes (bonded parts: the same temperature already).
- The points become `tc_conn` (p, 12), `tc_v` (p, 12), `tc_w` (p,) in the discrete model; `heat.assemble` adds w v v^T
  to K in the steady and the transient heat analyses (also in the right-hand side of the prescribed temperatures).
- The conductance heat is internal: it enters the heat balance at the free nodes, not the heat of a condition; the
  heat across each pair is in info["contact_conductance_W"].

### Checks
- The slave and the master selection the same, or h <= 0: `SchemaError`.
- A structural analysis: refused (a thermal boundary condition).

### Validation
- `tests/test_heat.py::test_contact_conductance_in_series_on_non_matching_meshes`: two cubes with 2 x 2 and 3 x 3 faces at
  the interface: the temperature of both blocks and the jump q / h exact to 1e-8 degC, the heat across rel. 1e-9.
- `test_contact_conductance_in_a_transient_reaches_the_steady_state`: the transient ends in the same steady state.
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
  (low-discrepancy points on their facets). A ray is a segment tested against all facets of the enclosure (Moller-Trumbore [4]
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
- Speed (sphere in a sphere, level 3: 2560 patches, 10240 facets, 16 rays, same machine load): build 42.6 s -> 11.5 s
  (shadowing 33.2 s -> 2.2 s, view factors 6.8 s -> 6.5 s). The view factor matrix F is bit-identical (max change 0).

### Sources
1. J. R. Howell, M. P. Menguc, R. Siegel: Thermal Radiation Heat Transfer, 6th edition. CRC Press, 2015 (view factors, contour integration, reciprocity, enclosure analysis). (not verified)
2. M. F. Modest: Radiative Heat Transfer, 3rd edition. Academic Press, 2013 (net radiation method, view factor algebra). (not verified)
3. J. R. Howell: A Catalog of Radiation Heat Transfer Configuration Factors, online, http://www.thermalradiation.net/indexCat.html (configurations: parallel rectangles, perpendicular rectangles with a common edge, coaxial discs, concentric spheres). (not verified)
4. T. Moller, B. Trumbore: Fast, minimum storage ray-triangle intersection. Journal of Graphics Tools 2(1), 1997, 21-28. (not verified)
5. Y. Saad, M. H. Schultz: GMRES: a generalized minimal residual algorithm for solving nonsymmetric linear systems. SIAM Journal on Scientific and Statistical Computing 7(3), 1986, 856-869 (the SciPy implementation is used). (not verified)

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
- The nodal dT comes from `uniform_temperature` or from `temperature_field` (a heat analysis, see [links](links.md#temperature_field)).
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

Iterative refinement [1]: X <- X + A^-1 (B - A X) with the factor, until the normwise backward error
max_k ||r_k||_inf / (||A||_1 ||x_k||_inf + ||b_k||_inf) <= 1e-12, at most 50 steps.
For a symmetric matrix the 1-norm equals the infinity norm.

### Why this option
- float32 halves the factor memory. In FEA Studio float32 plus refinement took 0.42-0.50 of the float64 time on compact bodies.
- The backward error is the correct acceptance measure: the relative residual of thin parts is large with every solver.
- A plan before the factorization prevents paging and the abort of rslab on a failed allocation.

### Internal procedure
- Budget: 80 % of the free RAM at the start of the solve (psutil), or the session value `set_memory_budget`.
- The plan uses `memory_plan(precision, nrhs)` of the symbolic analysis for the number of right-hand sides.
- A solve is accepted between 1e-12 and 1e-8 when the 50 steps do not reach 1e-12; the info records the backward error
  and a `warning`. The heat analyses copy the solver warnings to `info["warnings"]` (the result checks of the session).
- A float32 factor that the engine refuses is repeated in float64 when the float64 plan fits the budget
  ([solvers: rslab](solvers.md#rslab)).
- The eigen driver and the frame analyses always use float64.
- The norm of the matrix is calculated once and kept for all later solves (time stepping).

### Checks
- Backward error above 1e-8 after the refinement: `SolverError` "the system is nearly singular".
- `MemoryPlanError` when the chosen precision does not fit.

### Validation
Every solving test checks results that need a backward error near round-off, for example `tests/test_static.py::test_uniform_tension_is_exact` (rtol 1e-9).
`tests/test_solver.py` forces the float32 path (precision argument and a budget between the two plans) and the warning.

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
