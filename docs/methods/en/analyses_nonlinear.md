# Analyses: buckling and nonlinear

Choose the analysis by the question:

| Question | Analysis | Solver |
|---|---|---|
| At which load factor does an elastic part buckle? | [buckling](#buckling) | own |
| What does an elastic structure carry past a limit point (snap-through)? | [arc_length](#arc_length) | own |
| What do yield, contact, a preloaded joint, large deformation, rubber or creep do under a slow load? | [nonlinear_static](#nonlinear_static) | CalculiX |
| Which load does a yielding or imperfect part carry at most? | [nonlinear_static](#nonlinear_static) with `limit_load` | CalculiX |
| What does the same model do under a drop, an impact or a short pulse? | [nonlinear_dynamic](#nonlinear_dynamic) | CalculiX |

A model that stays linear belongs to [static](analyses_statics.md#static), [transient](analyses_dynamics.md#transient) or
[explicit_dynamics](analyses_dynamics.md#explicit_dynamics): they are faster.

CalculiX is a separate program ([solvers: calculix](solvers.md#calculix)). Where the other analyses run and what a default
"required" means: [analyses: statics](analyses_statics.md).

## buckling

### Purpose
Linear buckling of solids (tet10): the load factors of one static load case (the reference load) and the buckling shapes.
The analysis is linear: no imperfections, no plasticity, dead loads (no follower pressure). Check the result by the design
code as well, or use [nonlinear_static](#nonlinear_static) with an imperfection.

### Method
```
(K + lambda K_G) phi = 0
K_G[3i + a, 3j + b] = delta_ab integral G_i^T S G_j dV,   G_i = grad N_i
S = C (B u - alpha dT (1, 1, 1, 0, 0, 0))
```
- K_G is the geometric (initial stress) stiffness of the static state ([links: base_state](links.md#base_state)),
  integrated at the 4 Gauss points of K [2].
- S is the 3 x 3 stress, computed at these points from the displacements of the case.
- K_G is positive in tension; a compressed body has a negative K_G.
- The solver finds the largest nu of B phi = nu K phi with B = -K_G; lambda = 1/nu.
- Sturm count: the negative pivots of K + sigma K_G are the number of load factors in (0, sigma).

| Setting | Default | Meaning |
|---|---|---|
| `modes` | 4 | number of load factors |
| `base_case` | "" | the static load case to scale; empty = the only case |
| `include_preload` | 1 | with preloaded bolts: 1 = the preload stays constant, 0 = the load case alone |

Bolts ([connections: bolt](connections.md#bolt)) enter both matrices:
```
K   = T^T K T with the bolt beams
K_G = T^T K_G,solid T + sum N_b K_G,b
```
N_b is the axial force of bolt b in the case, K_G,b the geometric stiffness of the bolt beam per 1 N
(`feab.analytic.frame.beam_kg`).
- `include_preload` 1: (K + K_G,preload + lambda K_G,load) phi = 0; lambda multiplies the load, the preload stays F_V.
- `base_case` = the preload case: lambda multiplies the preload.

### Why this option
- The shared eigen driver ([solvers: arpack](solvers.md#arpack)) proves that the set of the lowest load factors is complete.
  It finds repeated pairs (a square or round column) together.
- The stress at the Gauss points, not the averaged nodal stress, makes K_G consistent with K and with the thermal strain.
- [frame_buckling](analyses_frames.md#frame_buckling) uses the same procedure and sign convention.

### Internal procedure
- Module `feab/analyses/buckling.py`. Link role `base_state` -> a `static` analysis (required).
- Supports: its own, or those of the static analysis when it has none.
- Up to 600 free DOFs dense LAPACK, else Lanczos over one rslab factor of K (shift 0, K positive definite).
- Only lambda > 0 are reported: they multiply the reference load. lambda < 0 would reverse the load.
- Shapes are scaled to the largest nodal displacement 1.
- [Temperature-dependent materials](kernel.md#temperature_dependent_material): K and S take E, nu and alpha at the
  temperature of the static case.
- The rigid bearing faces carry forces without geometric stiffness (as an RBE2 element). When a face carries a part of
  the main compression, lambda is a little too high: measured +1.6 % with a 5 mm long face on a 200 mm column.

### Checks
Errors:
- the static analysis has other bolts, other materials or another number of nodes (a result on another named mesh is
  interpolated first: [links: mesh_transfer](links.md#mesh_transfer));
- K + K_G,preload is not positive definite;
- "no compression": no principal stress is below -1e-9 of the stress scale. The scale is the larger of the largest
  principal stress and of the terms C eps and C alpha dT;
- no positive load factor.

Every pair is checked by its residual (1e-8, or backward error 1e-12) and the set by the Sturm count.

### Validation
`tests/test_buckling.py`:

| Case | Limit | Measured |
|---|---|---|
| u^T K_G u of a linear field under a uniaxial stress | 1e-12 | |
| pinned column 10 x 10 x 400 (half model), lambda against Euler with the Engesser shear correction | 2 % | -0.8 % |
| the same column, the x / y pair | 1e-3 | 1.4e-4 |
| the same column, the third half-wave | 2 % | -1.0 % |
| fixed-free column against Euler | 2 % | +0.5 % |
| heated clamped column, 4 pi^2 EI / L^2 | 3 % | -0.7 % |
| sparse path against the dense solution | 1e-8 | |

Also tested: free thermal expansion and tension have no critical load; the choice of `base_case`; the links in a session.
The bolted column: [connections: bolt](connections.md#bolt) (`tests/test_fe_bolt_eigen.py`).

### Sources
1. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2nd edition. McGraw-Hill, 1961 (chapter 2, Euler columns; section 2.17, effect of the shearing force).
2. R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt: Concepts and Applications of Finite Element Analysis, 4th edition. Wiley, 2002 (chapter on stress stiffening and buckling: the geometric stiffness of solids). (not verified)
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (linearized buckling analysis). (not verified)
4. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23, keyword *BUCKLE (the same linear buckling analysis of solids).

## nonlinear_static

### Purpose
Nonlinear statics of solids. CalculiX solves it ([solvers: calculix](solvers.md#calculix)). Use it for:
- plastic strain, residual strain and the plastic limit load, when the linear `static` stress is above the yield stress;
- contact with or without friction, gaps, interference fits, supports that push only;
- preloaded bolted joints whose parts can separate;
- large deformation (NLGEOM) and the load capacity of an imperfect slender part;
- hyperelastic materials (rubber, elastomers);
- Norton creep under a held load;
- a sequence of steps, for example load, unload, load again.

Use `static` when the model stays elastic: it is faster and its load cases can be superposed. A nonlinear result is not a
superposition of cases.

### Method
Steps: the setting `sequence` = "Case*factor, Case*factor, ...". An entry without "*" has the factor 1; empty = every load
case once with the factor 1.
- A step applies factor x (loads, prescribed displacements, temperature change) of its case.
- These values replace the values of the step before. They change linearly with the step time, which is 1 per step.
- The state (stress, plastic strain) carries over to the next step.
- CalculiX solves every increment by Newton-Raphson iteration with automatic increment control [1, 4].
- With preloaded bolts the preload case is the first step.

| Setting | Default | Meaning |
|---|---|---|
| `sequence` | "" | the steps, see above |
| `output_times` | "" | total times of extra result frames, for example "0.25, 0.5, 1.5"; step j runs over (j - 1, j] |
| `plasticity` | 1 | 0 = all materials elastic |
| `nlgeom` | 0 | 1 = large deformation |
| `rigid_faces` | auto | how the rigid faces are written: auto, equations, rigid_body (see Bolts and rigid faces) |
| `initial_increment` | 0.1 | first increment, a fraction of the step |
| `min_increment` | 1e-5 | smallest increment; below it the run stops |
| `max_increment` | 1 | largest increment |
| `max_increments` | 100 | largest number of increments per step |
| `residual_tol` | 1e-5 | residual criterion R_n of the Newton iteration (CalculiX default 0.005); correction criterion C_n = 100 R_n |
| `equilibrium_tol` | 1e-4 | limit of the equilibrium check of FEAB |
| `threads` | 0 | 0 = half of the CPU cores |
| `limit_load` | 0 | 1 = follow the load up to the limit load |
| `imperfection_mode` | 1 | the mode of the linked analysis that gives the imperfection |
| `imperfection_amplitude` | 0 | its amplitude, mm |
| `creep_time` | 0 | length of the creep hold after every step, s; 0 = no creep |
| `creep_tol` | 1e-5 | allowed creep strain error of an increment (CETOL) |
| `creep_max_increment` | 0.01 | largest creep increment, a fraction of `creep_time` |

What the analysis takes:

| Feature | Notes |
|---|---|
| mesh tet10, or hex20 / wedge15 | hex20: no bolts, welds, contacts, tied faces or compression-only supports |
| all loads of `static` | nodal forces of the undeformed geometry (dead loads); a pressure does not follow the surface |
| [temperature-dependent materials](kernel.md#temperature_dependent_material) | with a temperature load: E, nu, alpha and Re per temperature |
| contact by selections, by parts, on a weld root | see Contact |
| [compression_only_support](loads.md#compression_only_support) | see Contact |
| [tied](connections.md#tied) faces, [welds](connections.md#weld), [bolts](connections.md#bolt) | |
| rigid remote loads and supports, supports in local axes | |
| `remote_displacement`, `case_displacement` | prescribed values per step |

Plasticity: von Mises yield surface, associated flow, small strain, or the large strain formulation of CalculiX with
NLGEOM [1, 2]. A material is plastic when it has `plastic_curve` or Re > 0 and `plasticity` is 1.
- Bilinear curve: yield stress `Re` and the tangent modulus `plastic_Et` of the total strain (0 = perfectly plastic).
  The hardening modulus is H = E Et / (E - Et) [3], the table is (Re, 0), (Re + H, 1).
- Table: `plastic_curve` = [(stress, plastic strain), ...] replaces Re and `plastic_Et`. The first plastic strain is 0.
  Beyond the last point the stress stays constant.

The field `plastic_hardening` sets the behaviour after a reversal of the load [1, 2, 3]:

| Rule | Yield surface | Reverse yield after sigma_1 > Re |
|---|---|---|
| `isotropic` (default) | grows, its centre stays | -sigma_1 |
| `kinematic` | keeps the radius Re, its centre (the back stress) moves with the plastic strain | sigma_1 - 2 Re (Bauschinger effect) |
| `combined` | kinematic part b H, isotropic part (1 - b) H | sigma_1 - 2 (Re + (1 - b) H eps_p) |

b = `plastic_kinematic_share` (0 to 1, default 0.5). Kinematic and combined hardening need linear hardening: Re with
`plastic_Et`, or a `plastic_curve` of at most two points. They always run with NLGEOM; FEAB switches it on with a warning.

Hyperelasticity (field `hyperelastic`) [1, 6]: strain energy W of the deviatoric invariants plus the volumetric term
(J - 1)^2 / D1. Always with NLGEOM, never plastic (Re is ignored).

| Model | W | Constants, MPa |
|---|---|---|
| `neo_hooke` | C10 (I1 - 3) | `hyper_C10` |
| `mooney_rivlin` | C10 (I1 - 3) + C01 (I2 - 3) | `hyper_C10`, `hyper_C01` |
| `yeoh` | C10 (I1 - 3) + C20 (I1 - 3)^2 + C30 (I1 - 3)^3 | `hyper_C10`, `hyper_C20`, `hyper_C30` |
| `ogden` (N = 1) | 2 mu / alpha^2 (l1^alpha + l2^alpha + l3^alpha - 3) | `hyper_mu`, `hyper_alpha` (-) |

`hyper_D1` (1/MPa) is needed for every model. Moduli at small strain:
```
mu0 = 2 (C10 + C01)      Yeoh: 2 C10, Ogden: mu
K0  = 2 / D1
E0  = 9 K0 mu0 / (3 K0 + mu0)
nu0 = (3 K0 - 2 mu0) / (2 (3 K0 + mu0))
```

Creep (fields `creep_A`, `creep_n`, `creep_m`) [1, 7]: Norton law with time hardening, sigma = von Mises stress in MPa,
t in s:
```
eps_cr' = A sigma^n t^m
eps_cr  = A sigma^n (t1^(m+1) - t0^(m+1)) / (m + 1)      at constant stress
```
- Every load step (1 s, no creep) is followed by a hold step of `creep_time` seconds under the same loads.
- t is the total time of the job, the load steps included. The hold after one load step runs from t = 1 s to
  1 + `creep_time` (measured).
- With isotropic plasticity the material is viscoplastic; without it the creep is pure.

Contact (connection `contact`): surface-to-surface penalty contact of CalculiX [1, 5].
```
normal:      p = K g                K = `stiffness`, or 10 x the smallest E of the model per mm
tangential:  |tau| <= mu p          stick slope K / 100; mu = 0: frictionless
```
A stiffer K gives less overclosure and more Newton iterations. There are four ways to define a pair:
- `slave` and `master`: two face selections. The faces must not share mesh nodes (a shared node is a bonded joint).
- `parts` = (A, B): two touching parts that the mesher joined. FEAB copies the nodes of their interface: the slave
  faces are on B (the copies), the master faces on A. The mesh is the same on both sides, so the order does not change
  the mesh density. A selection takes outer faces only, so it cannot give this pair.
- `root_contact` of a [weld](connections.md#weld) (default true): a pair on the open root of the FE welds.
  Slave = the attached part A, master = the base part B.
- [compression_only_support](loads.md#compression_only_support): a selection that a rigid ground or an elastic foundation
  only pushes.

`interference` > 0 is an interference fit, < 0 a clearance. It replaces the geometric gap of the pair, so the faces may
coincide in the mesh (nominal sizes). The first step takes up the overlap.

Third part C on the edge of a contact by parts:
- C bonded to B by a face moves with B and uses the copied nodes;
- C bonded to A, or C that touches A and B only along a line, stays joined to A;
- C bonded by faces to both A and B is refused.

Bolts and rigid faces:
- The preload step sets N = F_V. Later steps keep the bolt elongation, so the bolt force follows the joint and the
  clamped parts can separate.
- `rigid_faces` = rigid_body is exact under large rotations. It needs a face whose nodes follow the reference point in all
  three directions and carry no bolt end.
- `rigid_faces` = equations is for small rotations only: a point at the radius r is off by r (1 - cos theta).
- auto = rigid_body with NLGEOM, else equations. Bolts, and faces that do not qualify, stay linear (a warning).

Prescribed values per step: the supports hold the same DOFs in every step, but the value may change with the load case.
Both loads need the same selection (and point) as the support that holds the DOF:
- `remote_displacement`: held components of the reference point of a [remote_support](loads.md#remote_support);
- `case_displacement`: held components of a `displacement` support.

Example, a lift with a spring moment, `sequence` "Hold*1, Lift*1"; the `remote_support` of the head holds uz only:
- case Hold = `remote_displacement` uz 0 + `remote_force` M0;
- case Lift = `remote_displacement` uz 5.5 + `remote_force` M1. The free rotations of the same reference point take the
  moment.

Only `nonlinear_static` takes these two loads; the other types have one value of a held DOF for all cases.

Limit load and imperfect parts:
- `limit_load` = 1 saves the load path after every increment (`load_path`: total time, load factor, largest |u|). When
  the structure carries no more load, the result is the last converged increment and `limit_load_factor` its factor.
- Link `imperfection` -> a `buckling` or `modal` analysis on the same mesh: the nodes move by `imperfection_amplitude` x
  the mode `imperfection_mode`, scaled to the largest |phi| = 1. With NLGEOM this is a nonlinear buckling analysis
  (GMNIA style).
- The path ends at the limit point: CalculiX 2.23 has no arc-length (Riks) control. [arc_length](#arc_length) goes past
  it, for elastic parts with nodal loads and supports only.

A run that stops without `limit_load`: the result holds the frames before the stop, a warning and `stopped`:
- the CalculiX error ("increment size smaller than minimum") and the last converged increment;
- the last state of every reference point and its tangent stiffness dRF/du;
- a reading of it. A stiffness that falls to zero or below on a displacement-controlled path is a limit point
  (snap-through) or a bifurcation.

**A result with this warning does not contain the full load.** A stop before the first frame is an error with the same
diagnosis.

Advice when a run does not converge:
1. Look for a mechanism. A part held only by a contact is free until the contact closes, and a frictionless contact holds
   nothing sideways: add a support or a little friction.
2. Lower `initial_increment`, then `min_increment`; raise `max_increments` when the run needs more steps.
3. Contact that does not settle: lower `stiffness`. More overclosure is the price.
4. A load above the limit load: load control cannot pass it. Set `limit_load` 1, or prescribe the displacement instead of
   the force.
5. Set `output_times`: the frames before the stop show where the structure fails.
6. Do not loosen `residual_tol` to get a result: the equilibrium check can then refuse it.

### Why this option
- CalculiX has the material models, the contact and the large strain formulation. The own kernel has only elastic
  geometric nonlinearity ([arc_length](#arc_length)).
- CalculiX gets the same mesh, supports and consistent nodal forces as `static`. Below the yield stress the result is the
  linear static solution of FEAB (see Validation).
- All steps are in one job: no restart file is needed and the plastic history is kept.
- Third part: a copy per node for B alone would open the bonded face B-C along the edge. When C is bonded to both A and B,
  no assignment keeps both bonds and opens A-B. FEAB does not choose one bond for the user.
- Kinematic hardening shows the Bauschinger effect under reversed load; isotropic hardening does not. Only the linear form
  is offered: its result was checked against the closed form. The meaning of a multi-point kinematic table in CalculiX was
  not checked.
- Kinematic hardening without NLGEOM is wrong in CalculiX 2.23. A uniform bar in tension to 309 MPa gave 181 MPa; a
  path of tension, unloading and compression did not converge. With NLGEOM the result follows the closed form.
- Hyperelasticity: the four models have a short constant list and can be fitted from a uniaxial test.
- D1 = 0 (incompressible) is refused: CalculiX has no hybrid (mixed u-p) C3D10. Use a small compressibility, D1 about
  1e-3 / mu0 (nu0 about 0.4995). The uniaxial test below shows no locking of the tet10 bar.
- The linear analyses keep E and nu of a hyperelastic material. A warning gives E0 and nu0 when E differs by more than 1 %
  or nu by more than 0.002.
- A separate hold step for creep keeps the ramped load step of the plastic and contact models. CalculiX applies the loads
  of a creep step at once in its first increment.

### Internal procedure
Modules: `feab/analyses/nonlinear_static.py`, `feab/backends/calculix/nonlinear.py` (deck),
`feab/backends/calculix/constraints.py` (bolts, rigid faces). The command `export_calculix` writes the deck without
solving. CalculiX runs in a temporary work folder (environment variable FEAB_CCX_WORKDIR, else the system temporary
folder), which is removed after the run.

Cards of the deck:

| Part | CalculiX cards |
|---|---|
| elements | C3D10; hex20 mesh: C3D20R, C3D20, C3D15 |
| isotropic hardening | `*PLASTIC, HARDENING=ISOTROPIC` with the hardening table |
| kinematic hardening | `*PLASTIC, HARDENING=KINEMATIC` with the same table |
| combined hardening | `*PLASTIC, HARDENING=COMBINED` (Re, 0), (Re + b H e1, e1) and `*CYCLIC HARDENING` (Re, 0), (Re + (1 - b) H e1, e1); e1 = the last plastic strain |
| hyperelastic | `*HYPERELASTIC` in place of `*ELASTIC`: NEO HOOKE C10, D1; MOONEY-RIVLIN C10, C01, D1; YEOH C10, C20, C30, D1, D2, D3; OGDEN, N=1 mu1, alpha1, D1 |
| creep | `*CREEP, LAW=NORTON` A, n, m; hold step `*VISCO` |
| step | `*STEP, INC=n[, NLGEOM]`, `*STATIC`, `*CONTROLS, PARAMETERS=FIELD` |
| loads | `*BOUNDARY`, `*CLOAD` (nodal forces of FEAB), `*TEMPERATURE`; OP=NEW from the second step |
| friction | `*FRICTION`, not written for mu = 0 |
| interference | `*CLEARANCE, MASTER, SLAVE, VALUE = - interference` |
| rigid face | `*RIGID BODY, NSET, REF NODE, ROT NODE`, or `*EQUATION` u = u_ref + theta x r |
| extra frames | `*TIME POINTS, NAME=TOUT, TIME=TOTAL TIME` with the step ends added |

- YEOH: D2 = D3 = 1e20, so that their terms vanish.
- The meaning of the two tables of combined hardening was measured against the closed form.
- Creep step: initial increment min(`initial_increment`, `creep_max_increment`) x `creep_time`,
  INC = max(`max_increments`, 2 / `creep_max_increment`).

Bolts and constraint equations: the extra nodes of FEAB are CalculiX nodes after the mesh. Every dependent DOF is one
`*EQUATION`:
```
u_d = sum a_k u_k + c_d
```
An offset c_d is the term of a node held at the step factor. The 12 x 12 stiffness K of the bolt beam is split into modes,
so that the deck holds exactly 1/2 u^T K u:
- 5 modes (bending, shear, torsion): an auxiliary node q = phi . u with a grounded spring lambda (SPRING1);
- the axial mode k B B^T with k = EA/L and B = (-e, 0, e, 0): a SPRING2 between q_a = B . u and an anchor node.

The bolt force is N = k (e . (u_b - u_a) - g), g = the anchor displacement.

The preload step loads the anchors by -F_V. Later steps lock them (`*BOUNDARY, FIXED`). In a job without any nonlinearity
CalculiX runs the steps independently from the undeformed state. FEAB then runs the preload step alone first, reads g and
holds the anchors at 0 with the equivalent load k g.

Node copies of a contact by parts or a weld root:
- The copies follow the mesh nodes. `open_root` names the original node of every copy. For every pair it has the copied
  side, the faces, the area and the parts that share the copies.
- An original node shows the result of side A, its copy the result of side B. Nodal values of an unsplit analysis (for
  example temperatures) go to the copies too.
- Around every interface node, two elements are on one side when they share a face through the node; the A-B faces are
  cut. Every B side gets one copy of the node. When every side of a node is a B side, the first side keeps the original.
- All contacts by parts and weld roots are opened in one pass. A weld root never copies a node of a third part.

Results: one result "case" per step, named "Step j: Case xf", and one per extra frame ("... @ t = 1.5").

| Result | Content |
|---|---|
| U, reactions | 7 significant digits; reaction = RF - F on the support DOFs |
| S, PEEQ, CEEQ | 6 significant digits, the nodal values of CalculiX (extrapolated from the Gauss points, averaged over the elements) |
| `contact_pressure` | CPRESS on the slave nodes, 0 elsewhere |
| `contact_opening` | COPEN; negative = overclosure |
| `contact_slip`, `contact_shear` | size of CSLIP and CSHEAR |
| `contact_status` | 0 open, 1 slipping or frictionless closed, 2 sticking; slipping = \|tau\| >= (1 - 1e-3) mu p |
| `contacts` | the force of every pair on the slave face at every step end, with its normal and tangential part; `weld_root_contact` names the pairs of the weld roots |
| `reference_history` | per reference point and increment: time, U, UR (rotations), RF, RM |
| `steps`, `increments` | case, factor and end time; increments, Newton iterations, cutbacks (with creep two entries per step: load, hold) |

- The pair force (`*CONTACT PRINT` CF) is exact; the integral of the nodal pressure is not used.
- The stresses are not the FEAB recovery of `static`, and there is no recovery of the thermal strain.
- CEEQ is the equivalent creep strain at the end of the hold. CalculiX has one inelastic strain: with plasticity and creep
  together, PEEQ and CEEQ are the same field.

Not in this version:
- follower loads; arc-length control;
- thermal expansion and inertia of bolts and rigid faces; surface springs (`elastic_support`), point and surface masses;
- kinematic or combined hardening with a multi-point curve or without NLGEOM; Armstrong-Frederick hardening;
- `output_times` together with creep; creep with kinematic or combined hardening or with `limit_load`.

### Checks
Refused before the run:

| Topic | Rule |
|---|---|
| increments | 0 < `min_increment` <= `initial_increment` <= `max_increment` <= 1, `max_increments` >= 1, 0 < `residual_tol` < 0.1 |
| hardening table | first plastic strain 0, plastic strains increasing, stresses positive and not decreasing, `plastic_Et` < E |
| hyperelastic | the constants of the model are given (not 0), D1 > 0, isotropic, no creep, mu0 > 0, mu alpha > 0 (Ogden) |
| creep | m > -1, `creep_time` >= 0, 0 < `creep_tol` < 1, 0 < `creep_max_increment` <= 1 |
| contact by selections | the faces share no nodes |
| contact by parts | the parts share mesh faces; one contact per part pair; no weld on the same pair; no selections given too |
| contact by parts, neighbours | no third part bonded to both A and B (the message names it); no part that touches itself at a node |
| prescribed values | the component is held by the support with the same selection and point |

After the run:
- An exit code other than 0, `*ERROR` in the output or a missing "Job finished" is an error with the tail of the log. When
  at least one increment converged, the result is kept with a warning.
- Every step must have its U, RF and S block at the end time of the step.
- Equilibrium: the residual RF - F on the free DOFs, relative to sum |F| + sum |reactions|, must be <= `equilibrium_tol`.
  An unloaded step is judged on the load scale of the largest step. The nodes of a `*RIGID BODY` are left out.
- An extra frame is checked against the loads interpolated within its step (measured: CalculiX ramps them so, also from one
  load case to the next).
- The limit is not round-off, because the Newton iteration stops at its residual criterion.

Warnings:
- a material without Re and `plastic_curve` stays elastic;
- hardening without PEEQ, or a contact without contact output;
- a creep material with `creep_time` 0, or `creep_time` > 0 without a creep material.

### Validation
All runs: FEA Studio build `ccx_spooles.exe` (CalculiX 2.23), structured tet10 meshes.

Plasticity, `tests/test_nonlinear_static.py`: bar 10 x 10 x 100 mm in tension, E 210 000 MPa, Re 250 MPa, Et 2100 MPa,
sigma 300 MPa, then unloaded.

| Quantity | Reference | Measured |
|---|---|---|
| strain | Re/E + (sigma - Re)/Et = 0.025 | rel. error < 1e-6 |
| residual strain | (sigma - Re)/H = 0.0235714 | 0.02357143 (< 1e-6) |
| stress | 300 MPa | 299.997 |
| PEEQ | 0.0235712 | rel. 1e-5 |
| reaction, equilibrium | 30 000 N | 2e-13 |
| with NLGEOM: Cauchy stress (308.614 MPa) x deformed cross-section | 30 000 N to 1e-4 | 29 999.7 N |
| with NLGEOM: PEEQ = (sigma - Re) / H at the true stress | 1e-4 | |
| session with `plastic_curve`, "Pull*1, Pull*0": residual plastic strain | 0.025 to 2e-5 | |

- A perfectly plastic bar loaded to 260 MPa > Re does not converge (the limit load is the yield stress).
- A cantilever 10 x 10 x 100 mm below the yield stress against `static`: U to 1e-6 of the largest displacement, von Mises
  to 1e-4, reactions to 1e-3 N.
- Three-point bending (slow): perfectly plastic beam 4 x 12 mm, span 2 x 120 mm, half model. The last converged load is
  1.59 x the first yield load (1.56 with a 2 x 8 x 40 mesh). Beam theory gives M_p = 1.5 M_e [3], a limit of the narrow
  beam. A beam 10 x 10 mm with a symmetry plane gave 1.6 to 1.8; a wide section approaches 1.5 x 2/sqrt(3) = 1.73.
- `limit_load` on this beam: collapse at 1.50 to 1.62 x the elastic limit, the load path rises to it.
- Imperfection: a cantilever column at P = Pcr / 2 with e0 x its first buckling mode deflects by e0 more (to 8 %).

Contact, the same file: two 10 mm cubes, rollers, closure D = 0.01 mm, p = D / (2 h / E + 1 / K) = 104.4776 MPa.

| Case | Limit | Measured |
|---|---|---|
| meshed apart (2 x 2 x 2 and 3 x 3 x 2): pair force / area | 1e-5 | 104.4777 MPa |
| nodal CPRESS; COPEN = -p / K | 1e-3 | 104.452 MPa |
| support reaction; equilibrium | 1e-5; 1e-6 | |
| moved 0.2 mm sideways, mu 0.3: \|F_t\| / F_n of the pair | 0.3 to 1e-4 | 0.30000 |
| one mesh 3 x 3 x 4, contact by `parts`: pair force 10 447.76 N | 1e-6 | 10 447.77 N |
| by `parts` against meshed apart: forces and all displacements | 1e-6 | 0 |
| by `parts`, sliding: \|F_t\| / F_n | | 0.3000004 |
| interference D gives the pressure of the closure D | 1e-4 | |

- In the sliding case all closed slave nodes slip. The global reaction ratio is 0.2991: the slave face tilts by 8e-4 rad
  and CalculiX applies the contact in the deformed position.
- Contact by `parts`: 49 copied nodes, 18 slave and 18 master faces on z = 10, the pressure is on side B, equilibrium 1e-11.
  A bonded model of the same mesh is not split.
- A clearance leaves the faces open.
- A session with two blocks, `add_connection(kind='contact')` and the worker process: contact pressure to 1e-3.

Third part, `tests/test_contact_third_part.py`: 10 mm cubes on one mesh (5 mm elements), frictionless, contact A-B.

| Arrangement | Load | Pair force, reaction | Equilibrium |
|---|---|---|---|
| stacked A / B / C, C bonded to B | 5000 N on C | F to 1e-6 (measured 0), reaction 3e-12 | 5e-8 |
| C beside B, touches A along the edge; shares the 5 copies | 4000 N on B, 1000 N on C | 5000 N (2e-8) | 4e-8 |
| C beside A (T-junction); shares the original nodes | 4000 N | 4000 N (3e-8) | 6e-8 |

- Stacked case: nodal pressure 49.9938 MPa against F / A = 50 MPa (1.2e-4).
- The node sharing is checked element by element against the unsplit mesh.
- Refused: C bonded to A and B (the message names 'C'); a 2 x 2 block A, B, C, D with one contact A-B (names 'C', 'D').
  Two contacts A-B and C-D on that block open the corner.

Bolts and rigid faces, `tests/test_nonlinear_static.py`; two plates 40 x 40 x 10, M10, F_V = 10 kN, F_A = 4 kN:

| Case | Limit |
|---|---|
| bonded plates: N = F_V; N under F_A = F_V + Phi F_A of `static` | 1e-6 |
| bonded plates: U = superposition of the static cases; the gap g | 2e-6; 1e-5 |
| plates with contact, preload: N = contact force = F_V | 1e-5 |
| under F_A: F_bolt - F_contact = F_A, F_V < F_bolt < F_V + 0.1 F_A | 1e-5 |
| under 3 F_A the joint is open: contact force 0, F_bolt = 3 F_A | 1e-5 |
| rigid remote force with a moment, rigid remote support with a prescribed rotation: U of `static` | 2e-6 |

Prescribed values per step, `tests/test_case_values.py`: U equals `static` to 2e-6; the frame at half of the lift has half of
the value to 1e-6. A top face turned by 0.2 rad is exact to 1e-6 as rigid_body and off by 2 % as equations.
[Tied faces](connections.md#tied), `tests/test_tied.py`: U of `static` to 2e-6.

Kinematic and combined hardening, `tests/test_nonlinear_kinematic.py`: the same bar with a 1 x 1 x 4 mesh, E 210 000 MPa,
Et 21 000 MPa (H = 23 333 MPa). The path is sigma_1, 0, -0.5 sigma_1, -0.75 sigma_1, -sigma_1.

Reference: the closed form of linear hardening at small strain [3]. The yield surface has the centre a and the radius R. A
load segment that leaves it gives:
```
dp = (|sigma - a| - R) / H,   a moves by Hk dp,   R grows by Hi dp
```

| Case | Result |
|---|---|
| Re 0.025 MPa, sigma_1 0.0309 MPa, kinematic | strain 1.3e-6 of the largest, PEEQ 1e-5, stress 1e-5, equilibrium 1e-8 |
| the same, isotropic (no NLGEOM) | strain 1e-7, PEEQ 8e-6 |
| the same, combined b = 0.5 | strain 1.4e-6, PEEQ 8e-6 |
| reverse yield, kinematic: sigma_1 - 2 Re = -0.0191 MPa | -0.01909999 MPa (5e-7) |
| Re 250 MPa, sigma_1 309 MPa, kinematic: strain | 1.3e-2 of the largest (large-strain terms of NLGEOM at strains 4e-3) |
| the same: Cauchy stress x deformed cross-section = 30 900 N | 30 899.7 N, 3e-5 |
| session, "Pull*1, Pull*-1": PEEQ | 2e-5 |

- The small stresses of the first case give strains of 4e-7, so the large-strain terms of NLGEOM are only about 1e-6.
- Isotropic hardening: no new plastic strain down to -sigma_1.
- `test_small_strain_kinematic_hardening_of_calculix_is_wrong` runs the deck without NLGEOM: the strain is wrong or the run
  does not converge.

Hyperelasticity, `tests/test_hyperelastic_creep.py`: the same bar and mesh, nominal stress P = 1 MPa, D1 = 0.002
(K0 = 1000 mu0), limit 1 %. Reference: incompressible uniaxial tension, P = dW/dlambda; for Mooney-Rivlin
P = 2 (lambda - lambda^-2)(C10 + C01 / lambda).

| Model | Constants | lambda | P(lambda), MPa |
|---|---|---|---|
| neo-Hooke | C10 0.5 | 1.46591 | 1.00055 |
| Mooney-Rivlin | C10 0.3, C01 0.2 | 1.57476 | 1.00048 |
| Yeoh | C10 0.5, C20 -0.02, C30 0.005 | 1.48852 | 1.00052 |
| Ogden | mu 1, alpha 3 | 1.39221 | 1.00067 |

The rest is the compressibility. Cauchy stress / (lambda P) is 0.9995, the end face stretches uniformly.

Creep, the same file, A 1e-12, n 3, sigma 100 MPa, `creep_time` T = 1000 s:

| Case | Reference | Measured |
|---|---|---|
| m 0, "Pull*1, Pull*0.5" | CEEQ = A sigma^n T = 1e-3; then + A (sigma / 2)^n T | -1e-5; -9e-6 |
| m -0.2 | A sigma^n ((1 + T)^0.8 - 1) / 0.8 = 3.1299e-4 | 3.1016e-4 (-0.9 %) |

The first case also checks the strain sigma / E + CEEQ, the end times 1001 s and 2002 s and the equilibrium (8e-8). The
difference of the second is the time integration of CalculiX: with m = -0.5 it was -2 % at `creep_max_increment` 0.01 and
-0.4 % at 0.001.

Tested without CalculiX: the cards of the deck, the hardening tables, the step sequence, the refusals, the small-strain
moduli, save and load.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (keywords *PLASTIC (HARDENING=ISOTROPIC, KINEMATIC, COMBINED), *CYCLIC HARDENING, *STATIC, *STEP (INC, NLGEOM), *CONTROLS, *NODE PRINT, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. J. C. Simo, T. J. R. Hughes: Computational Inelasticity. Springer, New York, 1998 (chapter 3, return mapping for J2 plasticity). (not verified)
3. J. Chakrabarty: Theory of Plasticity, 3rd edition. Elsevier, 2006 (elastic-plastic bending of beams: M_p = 1.5 M_e for a rectangle; linear hardening; isotropic and kinematic hardening, Bauschinger effect). (not verified)
4. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, Chichester, 2004 (chapter on the nonlinear solution procedure). (not verified)
5. P. Wriggers: Computational Contact Mechanics, 2nd edition. Springer, Berlin, 2006 (penalty method, Coulomb friction with a stick slope). (not verified)
6. R. W. Ogden: Non-Linear Elastic Deformations. Dover, 1997 (strain energy functions, uniaxial tension of incompressible materials). (not verified)
7. F. K. G. Odqvist, J. Hult: Kriechfestigkeit metallischer Werkstoffe. Springer, 1962; Norton creep law, see also the CalculiX 2.23 manual (*CREEP, *VISCO, *HYPERELASTIC). (not verified)

## nonlinear_dynamic

### Purpose
Nonlinear dynamics of solids: a drop, an impact, a short overload pulse or a load history. Use it when the part yields,
opens or closes a contact, or turns far. CalculiX solves it by implicit direct time integration
([solvers: calculix](solvers.md#calculix)). Use the own [transient](analyses_dynamics.md#transient) when the model stays
linear: it is faster and keeps every time step.

It takes the model of [nonlinear_static](#nonlinear_static):
- tet10 or hex20 / wedge15 meshes, large deformation (NLGEOM);
- plastic (also with temperature tables) and hyperelastic materials;
- contact with friction, compression-only supports, FE bolts.

The differences:
- `initial_velocity` works only here;
- no creep (a note), no `remote_displacement` or `case_displacement`, no `limit_load`, no imperfection;
- bolts and rigid faces stay linear with NLGEOM: small rotations only (a warning).

### Method
| Setting | Default | Meaning |
|---|---|---|
| `end_time` | required | s |
| `time_step` | required | first increment, or the fixed one, s |
| `output_interval` | 0 | time between two result frames; 0 = every increment |
| `fixed_increments` | 0 | 1 = every increment is `time_step`, no cutback; for a smooth problem without contact |
| `min_increment`, `max_increment` | 0 | limits of the automatic increment; 0 = `time_step` / 1000 and `time_step` |
| `max_increments` | 100000 | largest number of increments |
| `alpha` | -0.05 | numerical damping, from -1/3 to 0 |
| `rayleigh_a`, `rayleigh_b` | 0 | Rayleigh damping C = a M + b K |
| `nlgeom`, `plasticity`, `residual_tol`, `threads` | 0, 1, 1e-5, 0 | as in [nonlinear_static](#nonlinear_static) |

Time integration: the alpha method of Hilber, Hughes and Taylor (HHT) [1, 2], which is the Newmark method with
```
beta = (1 - alpha)^2 / 4,   gamma = 1/2 - alpha
```
- alpha = 0 is the trapezoidal rule: no numerical damping, a linear undamped model keeps its energy.
- alpha < 0 damps the highest frequencies (the mesh noise of a contact).
- The method is implicit: stable for any step of a linear problem. Choose the step for accuracy, as a fraction of the
  period of interest or of the contact duration.
- Automatic increments: CalculiX cuts the increment when the Newton iterations do not converge.

Mass and damping:
- Consistent mass from the material densities; every material needs one. The bolt beams are springs without mass.
- Rayleigh damping [3]: a mode of circular frequency w has the damping ratio zeta = a / (2 w) + b w / 2. Plastic
  dissipation damps too.

Loads:
- A load without a curve acts at full value from t = 0 (a step). Prescribed displacements and the temperature change of
  the case do the same.
- A load with a `curve` (table, ramp, sine, half_sine, as in `transient`) acts as a(t) x its value. CalculiX interpolates
  linearly: a table and a ramp are exact. A sine is sampled at 64 points per period, a half sine at 64 per pulse; the
  largest error is 1 - cos(pi / 64) = 0.12 %.
- Gravity = an `acceleration` load.
- `initial_velocity`: the velocity v of the nodes of `parts` or of a selection; empty = all nodes. A later load
  overwrites an earlier one at the same node. Without it the body starts at rest, undeformed.
- Preloaded bolts: a static step with the preload alone comes first; its end is the state at t = 0. The bolt
  elongation then stays locked.

### Why this option
- CalculiX holds the material models and the contact, validated in `nonlinear_static`. One deck writer for both analyses
  keeps them the same; the dynamic step adds only the inertia and the time integration.
- Implicit, not explicit: the time step follows the accuracy of the response, not the stability limit of the smallest
  element. An impact of a few microseconds and a load history of seconds use the same analysis.
- HHT with a small negative alpha is second-order accurate and unconditionally stable for linear problems. It damps the
  noise of a closing contact that the trapezoidal rule keeps.
- The energies and the reactions come from CalculiX, the work of the loads and the momentum from FEAB. Their balance
  is an independent check of every run.

### Internal procedure
Modules `feab/analyses/nonlinear_dynamic.py`, `feab/backends/calculix/dynamic.py`. Every load case is one CalculiX job.

| Part | CalculiX cards |
|---|---|
| dynamic step | `*STEP, INC=max_increments[, NLGEOM]`, `*DYNAMIC, ALPHA=alpha[, DIRECT]`, `*CONTROLS` |
| damping | `*DAMPING, ALPHA, BETA` in every material |
| initial velocity | `*INITIAL CONDITIONS, TYPE=VELOCITY` |
| load-time curves | `*AMPLITUDE` tables in the step time |
| preload | a `*STATIC` step before the dynamic step |
| output times | automatic increments: `*TIME POINTS`, an increment ends at every point; fixed increments: `FREQUENCY` = interval / `time_step` (CalculiX refuses TIME POINTS with DIRECT) |
| output | U, V, S, PEEQ, contact fields; RF of the supported nodes; energies ELSE and ELKE of all elements; pair forces CF |

- CalculiX keeps one `*CLOAD` per node and direction. A DOF loaded with several curves gets its own amplitude: the
  sum of their tables on the union of their times (exact).
- The bolt forces of every frame (`bolts`) come from the displacements of the beam-end nodes.
- Reaction of a support = RF - the load that acts directly on the held nodes.

Results: frames at t = 0 and at every output time, shown as a time result (animation, probes, history of a point).

| Result | Content |
|---|---|
| U, V, S, von Mises, PEEQ, contact fields | per frame |
| probe curves | over the frames; the acceleration is the central difference of the probe velocity |
| `energy` | per case: kinetic, internal, work of the loads (trapezoidal rule over the frames), balance |
| `momentum_Ns` | the consistent mass times V; exact for the momentum |
| `reactions_N`, `contacts` | reactions of every support; force, normal force and impulse of every pair |
| `increments` | increments, Newton iterations, cutbacks |

A run that stops keeps the frames up to the stop with a warning. All cases are then cut to their common frames.

### Checks
Rules of the settings:
- 0 < `min_increment` <= `time_step` <= `max_increment` <= `end_time`;
- alpha in [-1/3, 0]; Rayleigh coefficients >= 0;
- fixed increments: a whole number of steps, and an output interval that is a whole number of steps;
- a density for every material; a support, a compression-only support or an initial velocity.

Refused:
- a base acceleration history; temperature changes over time (a curve or a transient heat history);
- an initial velocity with preloaded bolts; the inertia of bolt masses under an acceleration;
- surface springs (`elastic_support`), point and surface masses;
- load cases whose automatic increments give different output times: set `output_interval` or fixed increments.

Energy balance per case:
```
balance_error = max |kinetic + internal - kinetic(0) - work| / max(work, kinetic(0), internal)
```
- The internal energy (ELSE) holds the elastic energy and the plastic dissipation: the balance holds for plasticity too.
- It does not hold the contact penalty energy, the bolt springs, the Rayleigh damping and the numerical damping of
  alpha < 0. A damped or contact run shows these as a balance error.
- The work is accurate only with a fine output interval.

The momentum change of a part equals the impulse of the forces on it; compare it with the contact impulse in `contacts`.

### Validation
`tests/test_nonlinear_dynamic.py`:

| Case | Quantity | Limit | Measured |
|---|---|---|---|
| elastic bar 10 x 10 x 100 mm, step force, against `transient` (alpha 0, step 5e-7 s) | peak tip displacement | 1 % | 0.3 % |
| | peak against twice the static value | 3 % | |
| | period 4 L / c | 2 % | 1.3 % |
| | whole history, of the peak | 5 % | 3.3 % (wave front) |
| | energy balance | 1e-3 | 2e-4 |
| block 10 x 10 x 20 on a light column (k = E A / L), step force | peak 2 F / k; at T / 2 | 1 %; 1.5 % | 0.2 %; 0 % |
| | history F / k (1 - cos w t), of F / k | 2 % | 0.5 % |
| | with zeta = 5 %: first peak F / k (1 + exp(-pi zeta / sqrt(1 - zeta^2))) | 1 % | 0.2 % |
| plastic bar (Re 250 MPa, Et = E / 100), half sine of 1.6 x the yield force | kinetic + internal energy = work | 1 % | 1e-6 |
| | plastic dissipation from the final PEEQ, of the internal energy | 50 to 120 % | |
| cube dropped at 1 m/s on a fixed cube | contact impulse = momentum change | 5 % | 0.1 % |
| preloaded bolt | N starts at F_V and ends at the static bolt force | 1e-4 | |

The dropped cube rebounds with a coefficient of restitution 0.91; the peak contact force is of the order of rho c v A [4].
Also tested in a session: the time result, its fields, a probe curve, the history of a point, save and load.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (keywords *DYNAMIC (ALPHA, DIRECT), *AMPLITUDE, *INITIAL CONDITIONS (TYPE=VELOCITY), *DAMPING, *TIME POINTS, *EL PRINT (TOTALS), *CONTACT PRINT). https://www.dhondt.de/ccx_2.23.pdf
2. H. M. Hilber, T. J. R. Hughes, R. L. Taylor: Improved numerical dissipation for time integration algorithms in structural dynamics. Earthquake Engineering and Structural Dynamics 5 (3), 283-292, 1977. (not verified)
3. A. K. Chopra: Dynamics of Structures, 4th edition. Prentice Hall, 2012 (Rayleigh damping, response of a single-degree-of-freedom system to a step force, damped free vibration). (not verified)
4. W. Goldsmith: Impact: The Theory and Physical Behaviour of Colliding Solids. Edward Arnold, London, 1960 (impact of elastic rods, contact force rho c v A). (not verified)

## arc_length

### Purpose
Geometrically nonlinear statics past limit points: the equilibrium path under a proportional load lambda F. Use it for:
- the snap-through of shallow arches and shells (modelled with solids);
- softening;
- the load capacity of a slender part.

Load control (`nonlinear_static`) stops at the limit point.

It takes tet10 solids, supports at zero and one load case with nodal, face or volume loads. The material is always linear
elastic (no plasticity). There is no contact, bolt, rigid face, spring, point mass or temperature change.

### Method
| Setting | Default | Meaning |
|---|---|---|
| `load_factor_max` | 1 | the analysis ends at this lambda |
| `max_displacement` | 0 | the analysis ends at this largest displacement, mm; 0 = off |
| `max_steps` | 200 | the analysis ends after this number of steps |
| `initial_increment` | 0.05 | first arc, as a part of the linear solution for F |
| `desired_iterations` | 6 | the arc adapts to this number of iterations |
| `max_iterations` | 25 | more iterations = the step is repeated with half the arc |
| `tolerance` | 1e-8 | convergence: \|\|R\|\| <= `tolerance` \|\|F\|\| |
| `saved_states` | 50 | largest number of saved states; the limit points are saved in addition |

Element: total Lagrangian, linear between the 2nd Piola-Kirchhoff stress S and the Green-Lagrange strain E
(St. Venant-Kirchhoff, the law of CalculiX `*ELASTIC` with NLGEOM) [1]. B is the nonlinear B of F = I + grad u:
```
f_int = int B^T S dV
K_T   = int B^T C B dV + K_sigma
```
The integration uses the 4 Gauss points of the stiffness.

Load: the load case is the reference load F, a dead load on the undeformed geometry (a face force is a nominal traction).

Arc length: Crisfield's cylindrical constraint ||du||^2 = dl^2 [2].
- Predictor: K du_t = F, dlambda = +- dl / ||du_t||. The sign keeps the direction of the step before
  (du_prev . du_t > 0).
- Corrector: full Newton with the two right-hand sides [R, F]. The constraint gives a quadratic equation for dlambda. The
  root whose increment is closest to the previous one is taken.
- The first arc is `initial_increment` x ||K^-1 F||. The next arcs scale by sqrt(`desired_iterations` / used iterations),
  limited to 0.25 ... 2 per step and to 10 x the first arc.
- At `load_factor_max` a Newton correction at the fixed load factor puts the final state exactly on it.

### Why this option
- The arc-length method is the standard way through limit points (Riks, Crisfield). The cylindrical form needs no scaling
  between forces and displacements.
- St. Venant-Kirchhoff is also the elastic law of CalculiX with NLGEOM. Both programs can be compared on the same model
  before the limit point.
- The tangent is indefinite past a limit point. The factorization accepts negative pivots
  (`Factorization(indefinite=True)`, float64). A change of their number marks a limit or bifurcation point.

### Internal procedure
- Modules `feab/analyses/arc_length.py`, `feab/kernel/nonlinear.py`. The matrix pattern is made once; every iteration
  refills the tangent.
- The saved states are the "cases" of the result, always with the first, the last and the limit points.

| Result | Content |
|---|---|
| U, reactions, equilibrium | per saved state |
| S, von Mises | nodal mean of the element mean of the 2nd Piola-Kirchhoff stress, reference axes |
| `path` | per step: load factor, displacement of the monitor node, number of negative pivots, largest displacement |
| `limit_points` | the local maxima and minima of the load factor |

The monitor node has the largest displacement in the first tangent solution. The stress is not the Cauchy stress: at large
strain it differs from the stress of `nonlinear_static`.

### Checks
`ArcLengthError`:
- not exactly one load case with a load, a temperature change, a prescribed displacement, bolts, rigid faces, springs or
  point masses;
- an arc below 1e-6 of the first one (no convergence); the message gives the load factor reached.

### Validation
`tests/test_arc_length.py`:

| Case | Limit | Measured |
|---|---|---|
| tangent at U = 0 against the linear stiffness | bit for bit | |
| tangent at a random large displacement against the central difference of f_int | 1e-8 | |
| bar in compression, nu = 0, stretch l: lambda = -E A l (l^2 - 1) / (2 P) at every step | 1e-10 | |
| the same bar: limit point l = 1 / sqrt 3, P = E A / (3 sqrt 3) | 1 % | |
| cantilever 200 x 10 x 4, tip force, against `nonlinear_static` with NLGEOM | 1e-5 | 3e-7 |

The path of the bar goes on along the falling branch with negative pivots. The tip of the cantilever deflects by 14 mm and
moves back by 0.6 mm.

### Sources
1. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (total Lagrangian formulation).
2. M. A. Crisfield: A fast incremental/iterative solution procedure that handles snap-through. Computers & Structures 13
   (1981) 55-62.
