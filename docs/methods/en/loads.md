# Supports and loads

Supports, loads and added masses of solid models, beyond a fixed face and a displacement in global axes. Shells, frames, 2D
sections and heat analyses have loads and supports of their own and refuse these.

| Entry | Use it for | Kind | Analyses |
|---|---|---|---|
| [remote_force](#remote_force) | a force and a moment at a point outside the part | load | all; `rigid`: group C |
| [remote_support](#remote_support) | a rigid clamp, a ball joint, a given motion of a point | support | C |
| [cylindrical_support](#cylindrical_support) | a pin, a hole, a bearing seat | support | C |
| [elastic_support](#elastic_support) | springs to the ground: a foundation, a pad | support | B |
| [compression_only_support](#compression_only_support) | a base that pushes and does not pull | support | N |
| [point_mass](#point_mass) | a unit modelled as a mass and an inertia | connection | B |
| [surface_mass](#surface_mass) | paint, blankets, harness: mass without stiffness | connection | B |
| [rotation](#rotation) | centrifugal force, angular acceleration | load | all except `topology` |
| [hydrostatic_pressure](#hydrostatic_pressure) | the pressure of a liquid at rest | load | all |
| [pressure](#pressure) | a uniform or linearly varying pressure | load | all |
| [bearing_load](#bearing_load) | the radial force of a pin or a shaft | load | all |
| [force](#force) | a total force on faces, curves or points | load | all |
| [cyclic_symmetry](#cyclic_symmetry) | one sector of a body that repeats about an axis | support | C |

Groups of analyses:
- all: every structural analysis of solids that has load cases;
- C (constraint equations between nodes): `static`, `modal`, `buckling`, `model_check`, `harmonic`, `random_vibration`,
  `response_spectrum`, `transient`, `explicit_dynamics`, `nonlinear_static`, `nonlinear_dynamic`. `topology` and `arc_length`
  refuse them;
- B (stiffness and mass outside the mesh): group C without `nonlinear_static` and `nonlinear_dynamic`, because the CalculiX
  deck does not hold them;
- N (contact): `nonlinear_static` and `nonlinear_dynamic`.

On a [hex20](kernel.md#hex20) mesh CalculiX solves `static` and `modal` too: they take neither constraint equations nor
elastic supports. No analysis takes a compression-only support or a mass on this mesh.

Exports and comparisons:
- `export_calculix` writes the constraint equations and refuses springs and masses. `cross_check` refuses both.
- The Nastran export writes the equations as `MPC`, springs and masses by their eigenmodes as `CELAS2` / `CONM2` with `MPC`.
  It refuses contacts, a given non-zero value of a rigid face or of a support in local axes, and a temperature change in a
  model with constraint equations.

A load curve (`curve`, for the time integrations) belongs to `force`, `pressure`, `remote_force` and `acceleration`.

How the program eliminates the equations: [rigid_body_elimination](kernel.md#rigid_body_elimination). Integration of the nodal
forces: [load_integration](kernel.md#load_integration). Code: `feab_plugins/` (`remote.py`, `masses.py`, `loads.py`,
`structural.py`, `contact.py`, `cyclic.py`).

## remote_force

### Purpose
A force `F` and a moment `M` at a reference point `point` outside the part (a lever, a shaft end, a mounted unit), carried to the
selected faces. An empty `point` is the area centroid of the faces.

| `behavior` | The faces | Use it for | Known as |
|---|---|---|---|
| `deformable` (default) | keep their stiffness | a flexible flange | RBE3 [1], distributing coupling [2] |
| `rigid` | move as a rigid body with the point | a stiff mounted part | RBE2 [1], kinematic coupling [2] |

The components are global or in the axes of `csys`. A cylindrical system gives its radial, tangential and axial directions at the
point.

### Method
Deformable: a traction on the faces with the resultant F and the moment M about the point p.

```
t(x) = F / A + a x (x - c)      a = J^-1 M_c      M_c = M + (p - c) x F
J = int (|r|^2 I - r r^T) dA    r = x - c
A, c = area and centroid of the faces
```

The linear part has no resultant. The nodal forces are integrated as those of a pressure.

Rigid: extra nodes at p have the motion u_ref, theta. Every node of the faces follows u = u_ref + theta x (x - p).
The nodal forces are the same; the rigid faces carry them to the point.

### Why this option
- The traction weighted by the area is exact for any faces and any mesh. Weights by nodes (RBE3 with unit weights) would depend
  on the mesh.
- A point load on a node of a solid is a singularity.

### Internal procedure
- **A rigid remote load stiffens the faces in every load case of the analysis**, not only in its own.
- A selection that is already rigid (`remote_support`, a rigid `point_mass`) stays one rigid body and takes the load.
- A component of a face node that a support holds stays held: the rigid face touches the support. The setup check names the
  nodes.

### Checks
- Neither a force nor a moment: `SchemaError`.
- A moment on faces that lie on a line (J singular, condition > 1e12): `DiscretizationError`.
- Two rigid selections that share nodes: an error names the node and the feature that already holds it.

### Validation
`tests/test_remote.py`:

| Case | Limit |
|---|---|
| Resultant; moment about the point | 1e-12; 1e-10 |
| Force at the centroid against the load `force` | identical |
| Moment on a cantilever: tip deflection M L^2 / (2 E I) | 3 % |

A rigid load keeps the face nodes in one rigid motion.

### Sources
1. MSC Nastran Quick Reference Guide, RBE2 and RBE3. (not verified)
2. Abaqus Analysis User's Guide, 35.3.2 Coupling constraints (kinematic and distributing). (not verified)

## remote_support

### Purpose
Holds the selected faces as one rigid body at a reference point (`point`, empty = the area centroid of the faces).

| Support | Components |
|---|---|
| Ball joint (default) | `ux` `uy` `uz` = 0, rotations empty |
| Rigid clamp | all six = 0 |
| Remote displacement or rotation | the given value |

`ux` `uy` `uz` in mm, `rx` `ry` `rz` in rad, global axes. An empty component is free. The load `remote_displacement` changes the
value from case to case ([nonlinear_static](analyses_nonlinear.md#nonlinear_static)).

### Method
The faces are rigid about the point as in [remote_force](#remote_force). The held components are no unknowns: every node DOF that
depends on one takes coefficient x value as a constant.

### Why this option
- Held DOFs keep the system symmetric positive definite; Lagrange multipliers would not.
- The reaction = the sum of the internal forces of the tied face DOFs, so the equilibrium check covers it.

### Internal procedure
- A model held only by remote supports counts as supported.
- Eigen analyses and perturbations hold the given components at 0.

### Checks
- No component given: `SchemaError`.
- Another rigid body on nodes of the faces: an error, as in [remote_force](#remote_force).

### Validation
`tests/test_remote.py`: all six components held equal a fixed face; a given displacement moves the face and the reaction
balances; a body held only by a remote support is solved in `static` and `modal`.

### Sources
1. MSC Nastran Quick Reference Guide, RBE2, SPC on the independent grid. (not verified)

## cylindrical_support

### Purpose
Holds a pin, a hole or a bearing seat in the directions of its axis:
- `radial` (default on): the faces may turn about the axis and slide along it;
- `tangential` (off): no turning;
- `axial` (off): no sliding.

### Method
The axis is a cylindrical coordinate system `csys`, or it is fitted to the faces:
- direction = the eigenvector of sum n n^T of the node normals n with the smallest eigenvalue (normal to all normals);
- centre = the least-squares circle (Kasa [1]) of the nodes projected on the plane normal to the axis.

At every node the held local directions, the rows of Q, give the condition Q u = v (here v = 0). It is solved for the
components S and eliminated:

```
u_S = Q_S^-1 (v - Q_h g_h - Q_I u_I)
S = the dependent components: the free ones with the largest |det Q_S|
h = components that another support holds at g_h      I = the rest
```

### Why this option
- Elimination keeps the system positive definite and needs no penalty.

### Internal procedure
- A held direction along a global axis, or all three directions held (u = Q^T v), is a plain support without equations.
- A node that another feature ties, or whose free components cannot carry the condition (|det| < 1e-6), is left out. The setup
  check gives the number of these nodes.
- `displacement` with a `csys` works in the same way, also for inclined rollers. A rectangular system gives its axes, a
  cylindrical one ux = radial, uy = tangential, uz = axial at every node.

### Checks
- No direction held: `SchemaError`.
- Faces that are not a cylinder (RMS of |distance - R| / R above 2 %), or whose normals do not turn about an axis:
  `DiscretizationError`. Give a cylindrical coordinate system then.
- A node on the axis (no radial direction): `DiscretizationError`.

### Validation
`tests/test_remote.py`:
- the fitted axis, centre and radius of a meshed tube;
- a thick tube held radially outside under inner pressure against the Lame solution, with a fitted and a given axis;
- two rotated in-plane components equal a plain support; an inclined roller lets the face slide along it;
- a flat face is refused.

### Sources
1. I. Kasa: A circle fitting procedure and its error analysis. IEEE Trans. Instrumentation and Measurement 25 (1976) 8-14.
   (not verified)
2. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014, section 4.2.2 (skew boundary conditions). (not verified)

## elastic_support

### Purpose
Springs between faces and the ground: a foundation, a rubber pad, the stiffness of a neighbouring structure that is not in the
model. Stiffness per area [N/mm^3]: `k_normal` = kn, `k_tangential` = kt (default 0 = the faces slide freely). A pad of modulus
E and thickness t has the stiffness E / t.

### Method
Per face, with the unit outward normal n at each of the 6 points of the face rule:

```
K_e = int N^T S N dA      S = kn n n^T + kt (I - n n^T)
```

The face matrices are stiffness blocks outside the mesh ([element_blocks](kernel.md#element_blocks)). The reaction = - the sum of
the spring forces K_e u.

### Why this option
- The consistent face matrix gives the exact stiffness kn A, also on curved faces. Springs at the nodes would depend on the mesh.
- Winkler springs [1] do not couple neighbouring points by shear; a continuum foundation would need its own mesh.

### Internal procedure
- An analysis held only by springs is solved.
- `model_check` leaves the springs out of the free-free check and adds their reactions to the 1 g check.

### Checks
- Both stiffnesses zero or one negative: `SchemaError`.
- An analysis outside [group B](#supports-and-loads): an error.

### Validation
`tests/test_masses.py`:

| Case | Limit |
|---|---|
| r^T K r = k A per direction | 1e-12 |
| Block under pressure: settlement p / kn, reaction p A | 1e-9, equilibrium 1e-10 |
| Stiff block on springs alone: vertical and yaw frequency sqrt(k A / m) | 1e-4 |

### Sources
1. E. Winkler: Die Lehre von der Elasticitaet und Festigkeit. Prag, 1867. (not verified)
2. ANSYS Mechanical User's Guide, Elastic Support (foundation stiffness per area). (not verified)

## compression_only_support

### Purpose
A support that pushes and does not pull: a part on a floor, a flange on a rigid base, a foundation from which an edge lifts off.
The analysis starts with it as the only support. **Hold the part in the other directions** by rollers or friction.

| Field | Default | Meaning |
|---|---|---|
| `stiffness` | 0 = 10 x the smallest E per mm (almost rigid) | foundation modulus K [MPa/mm = N/mm^3] |
| `mu` | 0 | Coulomb friction |
| `gap` | 0 mm | initial gap |

### Method
A contact pair of [nonlinear_static](analyses_nonlinear.md#nonlinear_static) between the faces and a rigid ground, solved by
CalculiX:
- pressure p = K x overclosure (linear penalty), friction as in a contact pair, the gap as `*CLEARANCE`;
- the reaction = the force of the pair (`*CONTACT PRINT`, CF). A pair without a printed force is open: force 0.

The ground is one C3D10 element on every supported face. Its base is a copy of the face, its apex lies one mean edge length
outside the part. All its nodes are held in every step.

### Why this option
- K is exactly the modulus of a Winkler foundation [2] that works in compression only.
- The penalty contact of CalculiX is verified in FEAB (pressure, friction, interference).
- One-sided springs of CalculiX 2.23 are not used: SPRINGA has no tangent at zero, GAPUNI gave twice the displacement and an
  unbalanced reaction.
- The ground needs no regular mesh: its fixed nodes give no strain, only its contact face counts.

### Internal procedure
- The results do not contain the ground nodes.

### Checks
- An analysis type without contacts: `DiscretizationError`.
- A selection without mesh faces, or a hex20 mesh: `DiscretizationError`.

### Validation
`tests/test_nonlinear_static.py`:

| Case | Limit |
|---|---|
| Cube under p, K default and 100 MPa/mm: force p A, the top settles by p h / E + p / K | 1e-4 |
| Gap 0.05 mm, pushed by 0.1 mm: p = (0.1 - gap) / (h / E + 1 / K) | 1e-5 |
| Cube lifted by its top: the bottom follows by 0.1 mm, support force 0, the top carries the weight | 1e-4 mm, weight 1e-5 |

The geometry of the ground in the deck is tested too.

### Sources
1. CalculiX 2.23 User's Manual: *CONTACT PAIR, *SURFACE BEHAVIOR, *CLEARANCE. (not verified)
2. E. Winkler: Die Lehre von der Elasticitaet und Festigkeit. Prag, 1867. (not verified)

## point_mass

### Purpose
A unit modelled as its mass (electronics box, battery, reaction wheel, camera), carried by its mounting faces.

| Field | Meaning |
|---|---|
| `mass` | m [t]; 1 kg = 0.001 t |
| `point` | centre of gravity; empty = the area centroid of the faces |
| `inertia` | Ixx, Iyy, Izz, Ixy, Iyz, Ixz about the centre of gravity [t mm^2], global axes, default 0 |
| `behavior` | `rigid` (default): a stiff unit bolted at many points, stiffens the faces (CONM2 on RBE2) |
| | `deformable`: a unit on a flexible panel, the faces keep their stiffness (CONM2 on RBE3) |

### Method
- Rigid: the faces are rigid about the point as in [remote_force](#remote_force). The 6 x 6 mass M_p = [m I, 0; 0, J] sits on the
  extra nodes at the point.
- Deformable: the point moves as u_p = D^T u. The columns of D are the nodal forces of the deformable remote load for a unit force
  and moment. The kinetic energy 1/2 u_p^T M_p u_p gives the mass block D M_p D^T on the face DOFs. For a rigid motion of the
  faces D^T u is exact, so the mass properties are exact.

Inertia loads:
- a uniform acceleration a: M_p (a, 0);
- a [rotation](#rotation) omega, alpha about the axis e: F = m a(p) and M = - omega x (J omega) - J alpha e, carried as a
  deformable remote load.

### Why this option
- Both models are common in spacecraft structures, so the user picks.
- The deformable mass is a dense block over the face nodes, so it is limited to 6000 DOFs (about 2000 nodes).

### Internal procedure
- A rigid point mass on a selection that is already rigid (`remote_support`, a rigid `remote_force`) joins that body. Its mass
  acts at its own point, off the reference point of the support.
- `model_check` includes the point masses in the mass properties and in their check.
- Lumped mass (`explicit_dynamics`): the rigid mass is exact. The deformable mass is lumped by the HRZ rule per component and
  loses its rotary inertia.

### Checks
- Mass <= 0, or an inertia tensor that is not positive semi-definite: `SchemaError`.
- Two rigid selections that share nodes: an error.

### Validation
`tests/test_masses.py`, rigid and deformable:

| Case | Limit |
|---|---|
| Bounce sqrt(k A / (m_body + m)) and yaw sqrt(k I_p / (J_body + J_z)) of a body on springs | 1e-4 |
| Gravity: reaction = weight | 1e-10 |
| Mass and centre of gravity in `model_check`; lumped mass; a mass that joins a remote support at another point | |

### Sources
1. MSC Nastran Quick Reference Guide, CONM2, RBE2, RBE3. (not verified)
2. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook, 2013 (units modelled as masses). (not verified)

## surface_mass

### Purpose
Mass without stiffness spread over faces: paint, thermal blankets, harness, components smeared over a panel (non-structural mass,
Nastran NSM). Give either `per_area` [t/mm^2] (1 kg/m^2 = 1e-9 t/mm^2) or the total `mass` [t].

### Method
Per face M_e = mu int N^T N dA in each direction, mu = the mass per area, or the total mass / the area of the faces. A uniform
acceleration or a rotation loads the face with M_e a(x).

### Why this option
- A consistent face mass is exact for the rigid motions and the centre of gravity. A higher density of the part would move the
  centre of gravity.

### Internal procedure
- Lumped mass (`explicit_dynamics`): HRZ per component, the diagonal scaled to the translational mass.

### Checks
- Neither or both of `per_area` and `mass`, or a mass <= 0: `SchemaError`.

### Validation
- `tests/test_masses.py`: the reaction under 1 g, the mass and the centre of gravity in `model_check` to 1e-10.

### Sources
1. MSC Nastran Quick Reference Guide, PSHELL NSM, NSM1. (not verified)

## rotation

### Purpose
The load of a part that turns about an axis (rotor, disk, fan, wheel): the centrifugal force and the inertia of an angular
acceleration.

| Field | Default | Meaning |
|---|---|---|
| `speed` | | n [rpm] |
| `axis_point`, `axis` | (0, 0, 0), z | c = a point of the axis, direction |
| `angular_acceleration` | 0 | alpha [rad/s^2] |
| `parts` | all | the parts that turn |

### Method
The load is rho a(x) with the acceleration (d'Alembert)

```
a(x) = omega^2 r_perp - alpha e x r
r = x - c      r_perp = r - (r . e) e      omega = 2 pi n / 60      e = unit axis
```

The 64-point rule of the consistent mass integrates it exactly, because a(x) is linear in x. Surface masses give M_b a(x) at their
nodes; for point masses see [point_mass](#point_mass).

### Why this option
- The stiffness is that of the part at rest: no stress stiffening and no spin softening. **For thin fast rotors (blades) these
  effects change the frequencies** and need a nonlinear (prestressed) analysis.
- The 4-point rule of the stiffness integrates a linear field inexactly.

### Internal procedure
- With `parts` given, point and surface masses get no rotation load.
- The masses of bolt beams never get it.

### Checks
- Zero speed and zero angular acceleration, or a zero axis: `SchemaError`.
- `topology` refuses the load, because the design changes the mass.

### Validation
`tests/test_loads.py`:

| Case | Limit |
|---|---|
| Resultant m omega^2 r_cg, moment -J alpha | 1e-12 |
| Rotating bar: reaction; tip displacement rho omega^2 L^3 / (3 E) | 1e-12; 1 % |
| Load of a point mass and a surface mass | |

### Sources
1. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition, 1970, rotating disks. (not verified)

## hydrostatic_pressure

### Purpose
The pressure of a liquid at rest on wetted faces: tanks, dams, submerged parts.

### Method
```
p(x) = p_s + rho_f |g| max(0, (x - x_s) . g / |g|)
```

- rho_f = `fluid_density` (water 1e-9 t/mm^3), x_s = `surface_point`, a point of the free surface;
- p_s = `surface_pressure` (default 0), the pressure above the liquid; it acts on the dry part of the faces too;
- g = `gravity`, default (0, 0, -9810) mm/s^2; its direction is "down".

Positive p acts into the body. The 6-point face rule integrates it.

### Why this option
- The rule is exact for the linear pressure on flat faces that do not cross the free surface. A face that crosses it carries the
  clipped field approximately; the error stays in these faces.

### Internal procedure
- The load is constant in time: it has no `curve`.

### Checks
- Fluid density <= 0 or a zero gravity: `SchemaError`.

### Validation
- `tests/test_loads.py`: the resultant on a half-filled wall to 1e-12, with the free surface on an element edge.

### Sources
1. Any text on hydrostatics: F = rho g h_c A.

## pressure

### Purpose
A pressure on faces, uniform or linear in space. Positive acts into the body.

### Method
p(x) = `value` + `gradient` . (x - `origin`), defaults of the gradient and the origin 0. Nodal forces int N (-p n) dA by the
6-point face rule.

### Why this option
- A linear field covers wedges of pressure: the bending of a wall by a liquid without a free surface, a linearized flow load.

### Internal procedure
- A zero gradient uses the uniform formula.

### Checks
- None beyond the schema.

### Validation
- `tests/test_loads.py`: resultants of a uniform and a linear pressure; `tests/test_remote.py`: Lame tube.

### Sources
1. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014, consistent load vectors. (not verified)

## bearing_load

### Purpose
A radial force `F` on a cylindrical face: a hole loaded by a pin or a bolt, a shaft in a bearing seat.

### Method
Pressure p0 max(0, s cos theta), theta = the angle between the radial direction and the force:
- s = +1 or -1 selects the half whose pressure pushes along F. In a hole it is the side to which the force points, on a shaft the
  other side;
- p0 = |F| / (the force of the unit shape along F).

The axis is fitted to the faces as in [cylindrical_support](#cylindrical_support), or given by a cylindrical `csys`.

### Why this option
- The cosine is the classical model of a pin in a hole with a small clearance. The true contact needs a contact analysis.
- The resultant is exactly F, without a moment about the axis.

### Internal procedure
- Faces across the edge of the loaded half carry a part of the load on their nodes beyond it (consistent forces).

### Checks
`DiscretizationError`:
- an axial component of the force above 1e-6 |F|;
- faces that carry no pressure along F, or that are not a cylinder.

### Validation
- `tests/test_loads.py`: hole and shaft, the resultant F to 1e-12, one half loaded.

### Sources
1. W. D. Pilkey, D. F. Pilkey: Peterson's Stress Concentration Factors, 3rd edition, 2008, pin-loaded lugs. (not verified)

## force

### Purpose
A total force on faces, on geometry curves (edges) or on geometry points. The supports `fixed` and `displacement` take the same
selections. A selection names curves in `edges` and points in `points`.

**A force or a support on a point or a line of a solid is a singularity.** The displacement there grows with mesh refinement and
the stress is not a result. The reactions and the field far away are.

### Method

| Selection | Load | Nodal forces |
|---|---|---|
| Faces | F / area | int N t dA, 6-point face rule |
| Curves | F / length | int N t dl, 3-point Gauss rule; exact for straight and parabolic edges |
| Points | F / number of points | on the node of each point |

### Why this option
- A total force on a set means a distribution by area or length. Consistent nodal forces keep the resultant exact on curved
  geometry.
- Gmsh gives the curves and points as 1D and 0D elements of the mesh, so FEAB only stores them.

### Internal procedure
- A selection with `edges` or `points` takes faces only when `faces` are given too. `plane` and `box` also filter curves (all
  3 nodes of an element) and points.
- A feature that needs faces (pressure, remote loads, springs) refuses a selection of curves or points.
- A stored mesh without curves (older than mesh format 2) is made again.

### Checks
- A selection whose curves or points are not in the mesh: `DiscretizationError` and the setup check `selection_empty`.
- A force on a selection with both curves and points: `DiscretizationError`.

### Validation
`tests/test_edge_point.py`:

| Case | Limit |
|---|---|
| Curve lengths of a box | 1e-12 |
| Beam held on an edge and two points, equilibrium | 1e-10 |
| Resultant on a curve and on points; the rule `box`; Gmsh mesh of a box: 12 curves, 8 corners | |

### Sources
1. C. Geuzaine, J.-F. Remacle: Gmsh reference manual, element types 8 (3-node line) and 15 (point). https://gmsh.info/doc/texinfo/gmsh.html

## cyclic_symmetry

### Purpose
One of N equal sectors of a body that repeats about an axis (a disc, a flange with N bolts, a fan). It covers the loads and the
modes that are the same in every sector (nodal diameter 0).

Fields: `low` and `high` = the two cut faces, `sectors` = N (at least 2), `axis_point`, `axis`. The high face is the low face
turned by 2 pi / N about the axis.

**The sector still turns freely about the axis: a static analysis needs a support against this turn.**

### Method
Each node of the high face is turned back by the sector angle and projected on the nearest point of the low face. It follows the
turned displacement of this point:

```
u_h = R sum N_i u_i      R = rotation by 2 pi / N (Rodrigues)
```

- The projection is a Gauss-Newton iteration on the curved faces: the 8 nearest faces and every other face that can be nearer.
- A node on the axis lies on both faces. u = R u leaves only the axial motion, so its two components normal to the axis are held.

### Why this option
- The projection does not need the same mesh on the two cuts. Gmsh does not make it without periodic meshing.
- Elimination keeps the system symmetric positive definite.

### Internal procedure
- `modal` gives the modes of nodal diameter 0 only. Other nodal diameters need complex constraints and are not in this version.
- A component of a high node that a support holds stays held. The setup check counts them.

### Checks
`DiscretizationError`:
- a turned high node farther than 1e-3 x the model size from the low face (wrong axis or number of sectors);
- low and high faces that share nodes off the axis.

### Validation
`tests/test_cyclic.py`:

| Case | Limit |
|---|---|
| Quarter of a rotating ring in plane strain against the plane strain disc | 1 % |
| The same against the model with rollers on the cuts | 2 % |
| High face = R x low face | 1e-12 |
| Projection on curved faces; a wrong number of sectors is refused | |

### Sources
1. O. C. Zienkiewicz, F. C. Scott: On the principle of repeatability and its application in analysis of turbine and pump
   impellers. Int. J. Numer. Methods Eng. 4 (1972) 445-448. (not verified)
