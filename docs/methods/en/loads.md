# Supports and loads

The supports and loads beyond a plain fixed face, a prescribed displacement in global axes, a force and a pressure:
remote loads and supports, supports in local axes, surface springs, point and surface masses, field loads, forces and supports on curves and points. Code: `feab_plugins/remote.py`, `feab/discrete/__init__.py`
(`Context.fix_local`, `Context.rigid_face`), `feab/kernel/constraints.py`, `feab/kernel/integrate.py`, `feab/kernel/blocks.py`, `feab_plugins/masses.py`, `feab_plugins/loads.py`, `feab_plugins/structural.py`.

The constraint equations of these features are eliminated like those of the FE bolt (`kernel.md#rigid_body_elimination`),
so they work in every structural analysis with the capability "constraints": static, modal, buckling, model_check, the
response analyses and the two time integrations. The Nastran export refuses them for now (no RBE2 / RBE3 cards yet).

## remote_force

### Purpose
A force F and a moment M acting at a reference point outside the part (a lever, a shaft end, a mounted unit), carried to
the selected faces. Two behaviours: `deformable` (the faces keep their own stiffness, like Nastran RBE3 or the distributing
coupling of Abaqus) and `rigid` (the faces move as a rigid body with the point, like RBE2 or the kinematic coupling).

### Method
Area A, centroid c and the polar tensor J = int (|r|^2 I - r r^T) dA, r = x - c, of the faces (`integrate.area_properties`).
The moment about the centroid is M_c = M + (p - c) x F. The traction

t(x) = F / A + a x (x - c),   a = J^-1 M_c

has the resultant F (the linear part integrates to zero about the centroid) and the moment M about p. Its consistent nodal
forces come from the tri6 face quadrature (`integrate.remote_load`), the same as a pressure.

Rigid: every node of the faces follows u = u_ref + theta x (x - p) of a pair of extra nodes at p (`Context.rigid_face`,
`Builder.rigid_body`); the load is the same nodal force vector, which the rigid faces carry to the reference point.

Components in global axes, or in the axes of a coordinate system `csys` (a cylindrical one: its radial, tangential and axial
directions at the reference point). The load follows a load curve in the time integrations.

### Why this option
- The area-weighted distributing traction is the one closed form whose resultant and moment are exact for any face set and
  any mesh; weighting by the nodal shares (RBE3 with unit weights) would depend on the mesh.
- A rigid remote load stiffens the faces. That is the right model for a stiff mounted part and a wrong one for a flexible
  flange, so the user picks it.
- The point load (`node_load`) of a solid would be a singularity; the remote load avoids it.

### Internal procedure
- The reference point is given or the area centroid of the faces.
- A rigid face is one pair of extra nodes per (selection, point); the same pair serves every load case of the analysis, so
  the rigid faces stiffen all cases.
- A component of a face node that a support holds already stays held (the rigid face touches the support); the warning of
  the setup check names the nodes.

### Checks
- Neither a force nor a moment: `SchemaError`.
- A moment on faces that lie on a line (J singular, condition > 1e12): `DiscretizationError`.
- Two rigid features on the same nodes: `ConstraintError` names the node and the first owner.

### Validation
- `tests/test_remote.py::test_distributing_load_has_the_force_and_moment_of_the_point`: resultant to 1e-12, moment to 1e-10.
- `test_remote_force_at_the_centroid_equals_a_force`: identical to the `force` load.
- `test_remote_moment_bends_a_cantilever_like_a_beam`: tip deflection M L^2 / (2 E I) to 3 %.
- `test_rigid_remote_force_keeps_the_face_rigid`: the face nodes follow one rigid motion.

### Sources
1. MSC Nastran Quick Reference Guide, RBE2 and RBE3. (not verified)
2. Abaqus Analysis User's Guide, 35.3.2 Coupling constraints (kinematic and distributing). (not verified)

## remote_support

### Purpose
A support at a reference point that holds the selected faces as one rigid body: a rigid clamp (all six components 0), a
ball joint (rotations free), a remote displacement or rotation (a given value), or any mix.

### Method
The faces are made rigid about p (as `remote_force` rigid). The given components of the pair of extra nodes (ux uy uz in mm,
rx ry rz in rad, global axes) are held at their values (`Builder.hold`). A held extra DOF is no unknown: every dependent DOF
that names it as a master takes coefficient x value into its offset (`extra_fixed`, `extra_g` of `Constraints`).

### Why this option
- Held extra DOFs keep the system symmetric positive definite; Lagrange multipliers would not.
- The reaction of the support = the sum of the internal forces of the tied face DOFs, so the equilibrium check covers it.

### Internal procedure
- The reaction set of the support is the face DOFs that its rigid body made dependent (`Context.reaction_dofs`).
- A model held only by remote supports is accepted as supported. Eigen analyses and perturbations take the homogeneous
  constraints: the held components at 0 and no offsets (`Constraints.homogeneous`).

### Checks
- No component given: `SchemaError`.

### Validation
- `tests/test_remote.py::test_remote_support_clamping_everything_equals_a_fixed_face`.
- `test_remote_displacement_moves_the_face_and_the_reaction_balances`.
- `test_a_free_body_on_a_remote_support_only_is_accepted_and_modal_sees_the_holds`.

### Sources
1. MSC Nastran Quick Reference Guide, RBE2, SPC on the independent grid. (not verified)

## cylindrical_support

### Purpose
A pin, a hole or a bearing seat held in the radial, tangential and / or axial direction of its axis: radial only = the
faces may turn about the axis and slide along it; + tangential = no turning; + axial = held in every direction.

### Method
The axis is a cylindrical coordinate system `csys`, or it is fitted to the faces (`csys.fit_cylinder`): the axis = the
eigenvector of sum n n^T of the node normals with the smallest eigenvalue (the direction normal to all normals), the centre
= the least-squares circle (Kasa) of the nodes projected on the plane normal to the axis. At every node the held local
directions Q (rows) give the condition Q u = 0 (`Context.fix_local`).

### Why this option
- A direction along a global axis is a plain support (no equation).
- Otherwise each node gets equations among its own three DOFs: u_S = Q_S^-1 (v - Q_h g_h - Q_I u_I), S = the dependent
  components chosen as the best pivots (largest |det Q_S|) among the free ones, h = components that another support holds,
  I = the rest. The system stays positive definite and needs no penalty.

### Internal procedure
- All three directions held: a plain support with u = Q^T v in global axes.
- A node tied by another feature, or whose free components cannot carry the condition (|det| < 1e-6), is skipped; the
  setup warning names how many.
- The same mechanism gives `displacement` with a coordinate system `csys` (rectangular: its axes; cylindrical: ux = radial,
  uy = tangential, uz = axial at every node) and inclined rollers.

### Checks
- No direction held: `SchemaError`.
- Faces that are not a cylinder (RMS of |distance - R| / R above 2 %) or whose normals do not turn about an axis:
  `DiscretizationError` (give a cylindrical coordinate system instead).
- A node on the axis (no radial direction): `DiscretizationError`.

### Validation
- `tests/test_remote.py::test_fitted_cylinder`: axis, centre and radius of a meshed tube.
- `test_thick_tube_held_outside_under_inner_pressure_is_lame`: radial support of the outer face, inner pressure, the Lame
  solution, for a fitted and a given axis.
- `test_two_rotated_in_plane_components_equal_a_plain_support`, `test_an_inclined_roller_lets_the_face_slide_along_it`.
- `test_cylindrical_support_on_a_flat_face_is_refused`.

### Sources
1. I. Kasa: A circle fitting procedure and its error analysis. IEEE Trans. Instrumentation and Measurement 25 (1976) 8-14.
   (not verified)
2. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014, section 4.2.2 (skew boundary conditions). (not verified)

## elastic_support

### Purpose
Springs between faces and the ground: a foundation, a rubber pad, the stiffness of a neighbouring structure that is not
modelled. Normal stiffness kn and tangential stiffness kt per area [N/mm^3]; the stiffness of a pad of modulus E and
thickness t is E / t.

### Method
Per tri6 face K_e = int N^T S N dA, S = kn n n^T + kt (I - n n^T), n = the unit outward normal at each of the 6 points of
the face rule (`integrate.face_spring`). The face matrices are stiffness blocks outside the mesh (`kernel.md#element_blocks`).
The reaction of the support = - the sum of its spring forces K_e u.

### Why this option
- The consistent face matrix gives the exact total stiffness kn A and the right distribution on curved faces; lumped
  node springs would depend on the mesh.
- Winkler springs have no shear coupling between neighbouring points; a continuum foundation would need its own mesh.

### Internal procedure
- An elastic support counts as a support: an analysis held only by springs is solved (`DiscreteModel.supported`).
- `model_check` leaves the springs out of the free-free check (they ground the model) and adds their reactions to the 1 g
  check.
- The CalculiX and Nastran exports refuse the springs for now.

### Checks
- Both stiffnesses zero or one negative: `SchemaError`.
- An analysis type without the constraint elimination (nonlinear_static, shells, 2D): `DiscretizationError`.

### Validation
- `tests/test_masses.py::test_face_spring_and_face_mass_integrate_the_area`: r^T K r = k A per direction.
- `test_block_on_springs_under_pressure_settles_by_p_over_k`: settlement p / kn exact, reaction p A, equilibrium 1e-10.
- `test_an_elastic_support_alone_is_a_support_and_bounces_at_sqrt_kA_over_m`: vertical and yaw frequency sqrt(k A / m)
  of a stiff block on springs.

### Sources
1. E. Winkler: Die Lehre von der Elasticitaet und Festigkeit. Prag, 1867. (not verified)
2. ANSYS Mechanical User's Guide, Elastic Support (foundation stiffness per area). (not verified)

## compression_only_support

### Purpose
A support that pushes but does not pull: a part standing on a floor or a plate, a flange pressed onto a rigid base, a
foundation that lets an edge lift off. Optional foundation modulus K [MPa/mm = N/mm^3] (a compression-only Winkler
foundation), Coulomb friction mu and an initial gap.

### Method
A contact pair (`connection contact`) whose master side is a rigid ground written by the CalculiX deck
(`feab/backends/calculix/nonlinear.py`, `ground_elements`): on every supported tri6 face one C3D10 element whose face S1
is a copy of the face (the copied nodes are shared by neighbouring faces) and whose apex lies one mean edge length outside
the part; all ground nodes are held in every step. Normal behaviour: the linear penalty p = K x overclosure (K = the
`stiffness`, 0 = 10 x the smallest E per mm, quasi-rigid), friction as in the contact pair, the gap as
`*CLEARANCE VALUE = gap`. The reaction of the support = the force of the pair (*CONTACT PRINT CF, info["contacts"]); a
pair without a printed force is open (force 0).

### Why this option
- The penalty contact of CalculiX is already verified in FEAB (pressure, friction, interference); a nonlinear spring
  element (SPRINGA with a one-sided curve, GAPUNI) was tried: SPRINGA has no tangent at zero, GAPUNI gave twice the
  displacement and an unbalanced reaction in CalculiX 2.23, so it is not used.
- The ground elements need not be a mesh: their nodes are fixed, so they carry no strain; only the master surface counts.
- The penalty K is exactly the modulus of a Winkler foundation that works in compression only.

### Internal procedure
- `discretize` adds a pair with `ground` = True and no master faces; `_add_contacts` writes only the slave faces.
- The ground nodes are in the node set NG{i} (not NALL, so they are not printed); their `*BOUNDARY` follows the
  `*BOUNDARY, OP=NEW` of every step, which would otherwise drop it.
- The analysis runs with a compression-only support as its only support (no other fixed DOF needed); the part must be
  held in the other directions (rollers, friction).

### Checks
- Only the analysis type `nonlinear_static` (CalculiX): other types refuse the contact pairs (`DiscretizationError`).
- A selection without mesh faces: `DiscretizationError`.

### Validation
- `tests/test_nonlinear_static.py::test_compression_only_support_writes_a_fixed_ground_under_the_faces`: the ground
  base lies on the face, the apex outside, positive C3D10 volume, mid-side nodes at the edge mid-points, held in every step.
- `test_compression_only_support_carries_pressure`: a cube under p carries p A, the top settles by p h / E + p / K
  (rel. 1e-4) with the default penalty and with K = 100 MPa/mm.
- `test_compression_only_support_closes_its_gap_first`: gap 0.05 mm, pushed by 0.1 mm: p = (0.1 - gap) / (h / E + 1 / K)
  to 1e-5.
- `test_compression_only_support_lets_the_part_lift_off`: the cube hangs on its lifted top under its weight: the bottom
  follows by 0.1 mm, the support force is 0, the top carries the weight.

### Sources
1. CalculiX 2.23 User's Manual: *CONTACT PAIR, *SURFACE BEHAVIOR, *CLEARANCE. (not verified)
2. E. Winkler: Die Lehre von der Elasticitaet und Festigkeit. Prag, 1867. (not verified)

## point_mass

### Purpose
A unit modelled as its mass (electronics box, battery, reaction wheel, camera): mass m and inertia tensor J about its
centre of gravity at a point, carried by its mounting faces. The Nastran equivalent is CONM2 on RBE2 or RBE3.

### Method
- Rigid (RBE2): the faces are rigid about the point (as `remote_force` rigid); the 6 x 6 mass [m I, 0; 0, J] sits on the
  pair of extra nodes at the point (`constraints.rigid_mass`).
- Deformable (RBE3): the point moves as u_p = D^T u, D (3 k x 6) = the nodal forces of the distributing coupling of a unit
  force and moment at the point (`integrate.remote_operator`); the kinetic energy 1/2 u_p^T M_p u_p gives the block
  D M_p D^T on the face DOFs. For a rigid motion of the faces D^T u is exactly (t, theta), so the mass properties are exact.
- Inertia loads: a uniform acceleration a gives M_p (a, 0) (rigid: on the pair, `Space.inertia`; deformable: the block
  times a, a nodal load); a rotation gives F = m a(p) and M = - omega x (J omega) - J alpha e, carried by the distributing
  coupling.

### Why this option
- Rigid stiffens the mounting faces (a stiff unit bolted at many points); deformable leaves them their stiffness (a unit on
  a flexible panel). Both are common in spacecraft models, so the user picks.
- The RBE3 mass is a dense block over the face nodes; the size is limited to 6000 DOFs (about 2000 nodes).

### Internal procedure
- The point = the given centre of gravity, or the area centroid of the faces.
- `model_check` reports the mass properties with the point masses (R^T M R) and compares them with the sum of the element
  integration and R^T M_b R of the blocks.
- Lumped mass (explicit dynamics): the rigid block exactly; the RBE3 block by the HRZ rule per component (its rotary
  inertia is lost there).

### Checks
- Mass <= 0, an inertia tensor that is not positive semi-definite: `SchemaError`.
- Two rigid features on the same nodes: `ConstraintError`.

### Validation
- `tests/test_masses.py::test_point_mass_adds_to_the_bounce_and_its_inertia_to_the_yaw` (rigid and deformable): the bounce
  frequency sqrt(k A / (m_body + m)) and the yaw frequency sqrt(k I_p / (J_body + J_z)) to 1e-4.
- `test_gravity_on_a_point_mass_reaches_the_support` (both): reaction = weight to 1e-10.
- `test_model_check_with_a_rigid_point_mass_and_springs`: mass and CG of the model check.
- `test_lumped_mass_keeps_the_point_and_surface_masses`.

### Sources
1. MSC Nastran Quick Reference Guide, CONM2, RBE2, RBE3. (not verified)
2. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook, 2013 (units modelled as masses). (not verified)

## surface_mass

### Purpose
Mass without stiffness spread over faces: paint, thermal blankets, harness, components smeared over a panel
(non-structural mass, Nastran NSM).

### Method
Per tri6 face M_e = mu int N^T N dA (x I3) (`integrate.face_mass`), mu = the mass per area, or the total mass / the area
of the faces. Consistent mass blocks on the face DOFs; a uniform acceleration or a rotation loads them with M_e a(x).

### Why this option
- A consistent face mass keeps the mass distribution exact for the rigid motions and the first moments (CG).
- Raising the density of the part would add the mass to the whole volume and move the CG.

### Internal procedure
- Lumped mass: HRZ per component (the diagonal of the block scaled to its translational mass).

### Checks
- Neither or both of the mass per area and the total mass; a mass <= 0: `SchemaError`.

### Validation
- `tests/test_masses.py::test_surface_mass_in_gravity_and_in_the_model_check`: the reaction under 1 g and the mass and CG
  of the model check to 1e-10.

### Sources
1. MSC Nastran Quick Reference Guide, PSHELL NSM, NSM1. (not verified)

## rotation

### Purpose
The load of a part turning about an axis: the centrifugal force and the inertia of an angular acceleration (rotors, disks,
fans, wheels).

### Method
The acceleration of the d'Alembert load at x: a(x) = omega^2 r_perp - alpha e x r, r = x - c, r_perp = r - (r . e) e,
e = the unit axis, c = a point of the axis, omega = 2 pi n / 60. Nodal forces int N rho a(x) dV by the 64-point rule of the
consistent mass (`integrate.body_force_field`; exact, the field is linear in x). Surface masses: M_b a(x_nodes); point
masses: see `point_mass`.

### Why this option
- Linear statics with the stiffness of the part at rest: no stress stiffening and no spin softening. For thin fast rotors
  (blades) these change the frequencies and need a nonlinear (prestressed) analysis.
- The 4-point rule of the stiffness integrates a linear field inexactly; the mass rule is exact.

### Internal procedure
- `parts` limits the turning parts; the masses outside the mesh are loaded only when all parts turn.
- Bolt beam masses get no rotation load.

### Checks
- Zero speed and zero angular acceleration, or a zero axis: `SchemaError`.

### Validation
- `tests/test_loads.py::test_rotation_resultant_is_m_omega2_r_cg_and_the_moment_is_minus_J_alpha`: resultant and moment to
  1e-12.
- `test_rotating_bar_reaction_and_tip_displacement`: reaction to 1e-12, tip displacement rho omega^2 L^3 / (3 E) to 1 %.
- `test_rotation_loads_a_point_and_a_surface_mass`.

### Sources
1. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition, 1970, rotating disks. (not verified)

## hydrostatic_pressure

### Purpose
The pressure of a liquid at rest on wetted faces (tanks, dams, submerged parts).

### Method
p(x) = p_s + rho_f |g| max(0, (x - x_s) . g / |g|), x_s = a point of the free surface, p_s = the pressure above it; nodal
forces of the pressure field by the 6-point face rule (`integrate.pressure_field`), positive = into the body.

### Why this option
- The pressure is linear in the depth, so the face rule is exact on flat faces that do not cross the free surface. A face
  that crosses it carries the clipped field approximately (the error is in the faces at the surface only).

### Internal procedure
- The direction of gravity sets "down"; the default is -z.

### Checks
- Fluid density <= 0 or a zero gravity: `SchemaError`.

### Validation
- `tests/test_loads.py::test_linear_and_hydrostatic_pressure_resultants`: the resultant on a half-filled wall to 1e-12 (the
  surface on an element edge).

### Sources
1. Any text on hydrostatics: F = rho g h_c A.

## pressure

### Purpose
A pressure on faces, uniform or varying linearly in space (a gradient), positive = into the body.

### Method
p(x) = value + gradient . (x - origin); nodal forces int N (-p n) dA by the 6-point face rule.

### Why this option
- A linear field covers wedges of pressure (bending of a wall by a liquid without a free surface, a linearized flow load).

### Internal procedure
- A zero gradient uses the uniform formula.

### Checks
- None beyond the schema.

### Validation
- `tests/test_loads.py::test_linear_and_hydrostatic_pressure_resultants`; `tests/test_remote.py` (Lame tube).

### Sources
1. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014, consistent load vectors. (not verified)

## bearing_load

### Purpose
A radial force on a cylindrical face: a hole loaded by a pin or a bolt, a shaft in a bearing seat.

### Method
Pressure p0 max(0, s cos theta) on the faces, theta = the angle between the radial direction and the force (normal to the
axis), s = +1 or -1 = the half whose pressure has its resultant along F (a hole: the side the force points to; a shaft:
the other side). p0 = |F| / the component along F of the force of the unit shape. The axis is fitted to the faces or given
by a cylindrical coordinate system.

### Why this option
- The cosine distribution is the classical model of a pin in a hole with a small clearance; the true contact needs a
  contact analysis.
- The resultant is exactly F; there is no moment about the axis.

### Internal procedure
- Faces that cross the edge of the loaded half carry part of the load on their nodes beyond it (consistent forces).

### Checks
- An axial component of the force (above 1e-6 of |F|): `DiscretizationError`.
- Faces that carry no pressure along F, faces that are not a cylinder: `DiscretizationError`.

### Validation
- `tests/test_loads.py::test_bearing_load_has_the_force_and_loads_one_half` (hole and shaft): the resultant F to 1e-12.

### Sources
1. W. D. Pilkey, D. F. Pilkey: Peterson's Stress Concentration Factors, 3rd edition, 2008, pin-loaded lugs. (not verified)

## force

### Purpose
A total force on faces, on geometry curves (edges) or on geometry points; supports (`fixed`, `displacement`) take the same
selections. Curves and points come from the mesh: the line3 elements of every curve and the node of every point
(`Mesh.edges`, `edge_id`, `vertex_node`, `vertex_id`; a selection names them with `edges` and `points`).

### Method
- Faces: the traction F / A, nodal forces int N t dA (6-point face rule).
- Curves: the force per length F / l, nodal forces int N t dl with the 3-point Gauss rule on the line3 (`integrate.line_traction`;
  exact for straight and parabolic edges).
- Points: F / (number of points) on each point node.

### Why this option
- Distribution by area or length is what the user means by a total force on a set; a consistent nodal load keeps the
  resultant exact on curved geometry.
- Gmsh keeps the curves and points of the geometry as 1D and 0D elements of the second-order mesh; the mesh only stores them.

### Internal procedure
- A selection with `edges` or `points` takes faces only when `faces` are given too; `plane` and `box` filter the curves (all
  3 nodes) and the points as well.
- A feature that needs faces (pressure, remote loads, springs) refuses a selection of curves or points.
- The mesh cache key holds `MESH_FORMAT` = 2: meshes made before the curves were stored are made again.
- A force on a point or a line of a solid is a singularity: the displacement there grows with mesh refinement and the
  stress is not a result; the reactions and the far field are.

### Checks
- A selection whose curves or points are not in the mesh: `DiscretizationError` and the setup check `selection_empty`.
- A force on a selection with both curves and points: `DiscretizationError`.

### Validation
- `tests/test_edge_point.py::test_box_curves_and_points_and_the_rules`: curve lengths to 1e-12, the box rule, the points.
- `test_force_on_a_curve_and_on_points_has_the_resultant`, `test_a_beam_held_on_an_edge_and_two_points` (equilibrium 1e-10).
- `test_gmsh_mesh_has_the_curves_and_points_of_a_box` (slow): 12 curves of the right lengths and 8 corners from Gmsh.

### Sources
1. C. Geuzaine, J.-F. Remacle: Gmsh reference manual, element types 8 (3-node line) and 15 (point). https://gmsh.info/doc/texinfo/gmsh.html

## cyclic_symmetry

### Purpose
A sector of a body that repeats N times about an axis (a disc, a flange with N bolts, a fan): the loads and the modes that
repeat in every sector (nodal diameter 0) on 1/N of the model.

### Method
The nodes of the high cut face, turned back by the sector angle 2 pi / N about the axis, are projected onto the low cut
face: the nearest point of its tri6 faces by a Gauss-Newton iteration in the local coordinates (`kernel/surface.py`,
8 nearest faces and every other one that can be nearer, each step to the minimum over the triangle). Each component of a high node follows the turned displacement of the
low face there: u_h = R sum N_i u_i, R = the rotation by the sector angle (Rodrigues). The equations are eliminated like
the rigid faces. A node on the axis lies on both faces: u = R u leaves only the axial motion, so its two components normal
to the axis are held (`Context.fix_local`).

### Why this option
- Projecting with the shape functions of the low face does not need matching meshes on the two cuts (Gmsh does not make
  them without periodic meshing).
- Elimination keeps the system symmetric positive definite.

### Internal procedure
- The sector still turns freely about the axis: a static analysis needs a support against that turn.
- Modal analyses give the modes of nodal diameter 0 only; other nodal diameters need complex constraints.
- A component of a high node that a support holds stays held (a warning counts them).

### Checks
- A turned high node farther than 1e-3 x the model size from the low face (wrong axis or sector count): `DiscretizationError`.
- Low and high faces that share nodes off the axis: `DiscretizationError`.

### Validation
- `tests/test_cyclic.py::test_projection_onto_curved_faces_reproduces_the_points`.
- `test_a_rotating_ring_sector_with_cyclic_symmetry_equals_the_symmetric_one`: a quarter of a rotating ring (plane strain)
  equals the plane strain disc to 1 % and the model with rollers on the cuts; the high face equals R x the low face to 1e-12.
- `test_a_wrong_sector_count_is_refused`.

### Sources
1. O. C. Zienkiewicz, F. C. Scott: On the principle of repeatability and its application in analysis of turbine and pump
   impellers. Int. J. Numer. Methods Eng. 4 (1972) 445-448. (not verified)
