# Analyses: buckling and nonlinear

Where an analysis runs and what a default "required" means: [analyses: statics](analyses_statics.md).

## buckling

### Purpose
Linear buckling of solids (tet10): the load factors of one static load case (the reference load) and the buckling shapes.

### Method
(K + lambda K_G) phi = 0. K_G is the geometric (initial stress) stiffness of the static state
([links: base_state](links.md#base_state)):
K_G[3i + a, 3j + b] = delta_ab integral G_i^T S G_j dV, with G_i = grad N_i and S the 3 x 3 stress, at the 4 Gauss points of K [2].
S is computed again at the points from the displacements of the case: S = C (B u - alpha dT (1, 1, 1, 0, 0, 0)),
the formula of the stress recovery. K_G is positive in tension. A compressed body has a negative K_G, so the driver solves
K phi = lambda B phi with B = -K_G as B phi = nu K phi, lambda = 1/nu, largest nu first.
The Sturm count reads the inertia of K + sigma K_G: its negative pivots are the number of load factors in (0, sigma).

### Why this option
- The shared eigen driver ([solvers: arpack](solvers.md#arpack)) proves that the set of the lowest load factors is complete.
  Repeated pairs (a square or round column) are found together.
- The stress at the Gauss points (not the averaged nodal stress) makes K_G consistent with K and with the thermal strain.
- The same procedure as `frame_buckling`, so the two types use one sign convention.

### Internal procedure
- Settings: `modes` 4, `base_case` "" (the name of the static load case; empty = the only case).
- Link role `base_state` -> a `static` analysis (required). Supports: its own, or those of the static analysis when it has none.
- Dense LAPACK up to 600 free DOFs, else Lanczos over one rslab factor of K (shift 0, K positive definite).
- Only lambda > 0 are reported: they multiply the reference load. lambda < 0 would reverse the load.
- Shapes are scaled to the largest nodal displacement 1.
- Limits: linear (no imperfections, no plasticity), dead loads (no follower pressure), the prestress is the linear static stress.
  Check the result by the design code as well.
- Bolts ([connections: bolt](connections.md#bolt)): K = T^T K T with the bolt beams. K_G = T^T K_G,solid T + sum N_b K_G,b,
  with N_b the axial force of bolt b in the case and K_G,b the geometric stiffness of the bolt beam per 1 N
  (`feab.analytic.frame.beam_kg`). Setting `include_preload` 1 (default): the preload is a constant part of the state,
  (K + K_G,preload + lambda K_G,load) phi = 0, so lambda multiplies the load and the preload stays F_V.
  0: the load case alone. `base_case` = the preload case: lambda multiplies the preload.
- The rigid bearing faces carry forces without geometric stiffness (as an RBE2 element). When a face carries a part of
  the main compression, lambda is a little too high (measured +1.6 % with a 5 mm long face on a 200 mm column).

### Checks
- With bolts: the base state and the buckling analysis must have the same bolts. K + K_G,preload not positive definite: error.
- No principal stress below -1e-9 of the stress scale (the larger of the largest principal stress and of the terms C eps and C alpha dT): error "no compression".
- No positive load factor: error. Residual of every pair (1e-8, or backward error 1e-12), Sturm completeness.
- The base state must belong to the same mesh and the same materials.

### Validation
- `tests/test_buckling.py::test_geometric_stiffness_energy_of_a_uniform_stress`: u^T K_G u of a linear field under a uniaxial stress, rtol 1e-12.
- `tests/test_buckling.py::test_pinned_column_against_euler_and_the_repeated_pair`: pinned column 10 x 10 x 400 (half model), lambda to 2 % of
  Euler with the Engesser shear correction (measured -0.8 %), the x / y pair to 1e-3 (measured 1.4e-4), the third half-wave to 2 % (measured -1.0 %).
- `tests/test_buckling.py::test_fixed_free_column_against_euler`: 2 % (measured +0.5 %).
- `tests/test_buckling.py::test_thermal_prestress_of_a_fixed_fixed_column`: heated clamped column, 4 pi^2 EI / L^2 to 3 % (measured -0.7 %).
- `tests/test_buckling.py::test_sparse_path_equals_the_dense_solution`: rtol 1e-8.
- `tests/test_buckling.py::test_free_thermal_expansion_and_tension_have_no_critical_load`, `test_base_case_is_chosen_by_name`,
  `test_session_links_static_to_buckling_and_prestressed_modal`.
- `tests/test_fe_bolt_eigen.py::test_bolted_column_buckles_like_the_bonded_one_and_the_dense_reference`: see [connections: bolt](connections.md#bolt).

### Sources
1. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2nd edition. McGraw-Hill, 1961 (chapter 2, Euler columns; section 2.17, effect of the shearing force).
2. R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt: Concepts and Applications of Finite Element Analysis, 4th edition. Wiley, 2002 (chapter on stress stiffening and buckling: the geometric stiffness of solids). (not verified)
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (linearized buckling analysis). (not verified)
4. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23, keyword *BUCKLE (the same linear buckling analysis of solids).

## nonlinear_static

### Purpose
Nonlinear statics of solids (tet10): elastic-plastic materials with isotropic, linear kinematic or linear combined
hardening, optional large deformation (NLGEOM), a sequence of load-controlled steps (for example load, unload, load again) and penalty contact between
two face selections or on the interface of two parts that are meshed together (frictionless or Coulomb friction).
CalculiX solves it
([solvers: calculix](solvers.md#calculix)). Use it when the linear `static` result is above the yield stress
and the plastic strain, the residual strain or the plastic limit load is needed.
Hyperelastic materials (rubber, elastomers) and Norton creep under a held load are part of it as well.

### Method
- Material law: von Mises yield surface, associated flow, isotropic, kinematic or combined hardening (below), small strain (no NLGEOM) or the large strain
  formulation of CalculiX (NLGEOM) [1, 2]. The hardening curve is a table of (yield stress, equivalent plastic strain).
  The first plastic strain is 0. Beyond the last point the stress stays constant (CalculiX `*PLASTIC` [1]).
- Bilinear curve from the material fields: yield stress `Re`, tangent modulus `plastic_Et` of the total strain
  (0 = perfectly plastic). The plastic hardening modulus is H = E Et / (E - Et) [3], the table is (Re, 0), (Re + H, 1).
- Table from the material field `plastic_curve` = [(stress, plastic strain), ...]: it replaces Re and plastic_Et.
- Hardening rule (material field `plastic_hardening`) [1, 2, 3]:
  - `isotropic` (default): the yield surface grows, its centre stays. After a load to sigma_1 > Re, the reverse yield
    starts at -sigma_1.
  - `kinematic`: linear kinematic hardening. The yield surface keeps the radius Re and its centre (the back stress)
    moves with the plastic strain. The reverse yield starts at sigma_1 - 2 Re (Bauschinger effect).
  - `combined`: linear hardening H split into a kinematic part b H and an isotropic part (1 - b) H,
    b = `plastic_kinematic_share` (default 0.5). The reverse yield starts at sigma_1 - 2 (Re + (1 - b) H eps_p).
  - Kinematic and combined hardening need linear hardening: Re with plastic_Et, or a `plastic_curve` of at most two points.
- Equilibrium path: Newton-Raphson iteration of CalculiX in every increment, automatic increment control
  (initial, minimum, maximum increment, maximum number of increments) [1, 4].
- Steps: the setting `sequence` = "Case*factor, Case*factor, ..." (an entry without "*" has the factor 1; empty = every
  load case once, factor 1). A step applies factor x (the loads of the case, the prescribed displacements, the temperature
  change of the case). The loads of a step replace the loads of the step before and grow linearly with the step time
  (load control). The state (stress, plastic strain) carries over to the next step. All steps are in ONE CalculiX job.
- Prescribed values per step: the supports hold the same DOFs in every step, the value may change per load case. The
  load `remote_displacement` (selection and point of a `remote_support`) sets the value of held components of its
  reference point, `case_displacement` the value of held components of a `displacement` support, in the steps of their
  case; a step goes linearly from the value at the end of the step before. Example (a lift with a spring moment): the
  remote_support of the head holds uz only; case Hold = remote_displacement uz 0 + remote_force M0, case Lift =
  remote_displacement uz 5.5 + remote_force M1, `sequence` "Hold*1, Lift*1". A remote_force on the same selection and
  point acts on the same reference node (the free rotations take the moment). Only nonlinear_static takes these loads;
  the other types refuse them (one value of a held DOF for all cases).
- Contact (connection `contact`: `slave`, `master` face selections, `mu`, `stiffness`): surface-to-surface penalty
  contact of CalculiX [1, 5]. Normal: linear pressure-overclosure p = K g, K = `stiffness` or 10 x the smallest E of the
  model per mm. Tangential: Coulomb friction |tau| <= mu p with the stick slope lambda = K / 100 (`*FRICTION`); mu = 0 =
  frictionless (no `*FRICTION` card). K and lambda are the FEA Studio values: a stiffer K gives less overclosure but more
  Newton iterations.
- Contact on a conforming mesh (connection `contact` with `parts` = (A, B) in place of `slave` and `master`): the mesher
  joins touching parts, so A and B share the nodes of their interface. Before the other features, `feab.discrete.build`
  gives the elements of part B a copy of every interface node (`feab/mesh/split.py`, the same node copy as the open weld
  root). Slave = the faces of B (the copies), master = the faces of A (the original nodes). The two sides have the same
  mesh on the interface, so the choice of the slave does not change the mesh density.
- A third part C on the edge of the interface (C also uses an interface node): the copy is made per side, not per node.
  Around every interface node the elements form sides: two elements are on one side when they share a face through the
  node, and the A-B faces are cut. The side of B gets one copy of the node. All the parts on that side use it, so a part
  bonded to B by a face moves with B. The other sides keep the original node, so a part bonded to A, or a part that
  touches A and B only along a line, stays joined to A. All the contacts by parts are opened in one pass; when every
  side of a node is a B side, the first side keeps the original node.
- Open weld root (connection `weld`, `root_contact`, default true): a pair of the same kind on the open root of every
  part pair with FE welds; slave = the faces of the attached part A on the copied root nodes, master = the faces of the
  base part B ([connections: weld](connections.md#weld)). The result info `weld_root_contact` names these pairs.
- Bolts and constraint equations (FE bolts, rigid faces of remote loads and supports, held reference points, supports
  in local axes; `feab/backends/calculix/constraints.py`): the extra nodes of FEAB are ccx nodes after the mesh (the
  extended DOF numbering of FEAB); every dependent DOF u_d = sum a_k u_k + c_d is one `*EQUATION` (an offset c_d = the
  term of a node Z held at the step factor). The 12 x 12 bolt beam K is split into the axial mode k B B^T (k = EA/L,
  B = (-e, 0, e, 0)) and the eigenmodes lambda phi phi^T of the rest (5: bending, shear, torsion); every mode gets an
  auxiliary node q = phi . u (`*EQUATION`) with a grounded spring lambda (SPRING1), so the deck holds exactly
  1/2 u^T K u. The axial mode: a SPRING2 k between q_a = B . u and an anchor node, N = k (e . (u_b - u_a) - g), g = the
  anchor displacement.
- Bolt preload: the first step is the preload case (the anchors loaded by -F_V, no other load: N = F_V); every later
  step locks the anchors where they are (`*BOUNDARY, FIXED`), so the bolt force follows the joint, and a contact pair
  between the clamped parts can open (separation). A job without any nonlinearity (no contact, no plasticity, no
  NLGEOM) runs in ccx as independent linear steps from the undeformed state, so there FEAB runs the preload step alone
  first, reads g and holds the anchors at 0 with the equivalent load k g on the axial node (1/2 k (q - g)^2).
- Interference fit (contact field `interference` > 0; < 0 = a clearance): the CalculiX card `*CLEARANCE, MASTER, SLAVE,
  VALUE = - interference` replaces the geometric gap of the pair, so the faces may coincide in the mesh (nominal sizes);
  the overlap is taken up in the first step (ramped with the step time).
- Limit load (setting `limit_load` = 1): the output after every increment (`FREQUENCY=1`) gives the load path
  (info["load_path"]: total time, load factor, largest |u|); when ccx stops because the increments no longer converge
  (the structure carries no more load), the result is the last converged increment and info["limit_load_factor"] its
  load factor (the loads of a step ramp from the step before). Geometric imperfection (link `imperfection` to a
  `buckling` or `modal` analysis on the same mesh): the nodes of the deck are moved by `imperfection_amplitude` x mode
  `imperfection_mode` scaled to the largest |phi| = 1; with NLGEOM this is a nonlinear buckling analysis (GMNIA style).
  CalculiX 2.23 has no arc-length (Riks) control (the keyword is not in its sources): the path ends at the limit point.
- A stop without `limit_load`: when ccx stops converging after at least one converged increment, the result holds the
  frames written before the stop (the steps done, or the output times), with a warning and info["stopped"]: the ccx
  error, the last converged increment (step, increment, total time from the .sta), the last state of every reference
  point and its tangent stiffness dRF/du of the last increments (from the history of the reference nodes) and a reading:
  a stiffness that falls to zero or below on a displacement-controlled path is a limit point (snap-through) or a
  bifurcation. A stop before the first frame is a CcxError with the same diagnosis. The own `arc_length` analysis
  follows a path past a limit point (supports and nodal loads only, no rigid faces).
- Hyperelastic material (material field `hyperelastic`) [1, 6]: CalculiX `*HYPERELASTIC` in place of `*ELASTIC`,
  strain energy with the deviatoric invariants and a volumetric term (J - 1)^2 / D1:
  `neo_hooke` W = C10 (I1 - 3); `mooney_rivlin` W = C10 (I1 - 3) + C01 (I2 - 3); `yeoh` W = C10 (I1 - 3) + C20 (I1 - 3)^2
  + C30 (I1 - 3)^3; `ogden` (N = 1) W = 2 mu / alpha^2 (l1^alpha + l2^alpha + l3^alpha - 3). Constants `hyper_C10`,
  `hyper_C01`, `hyper_C20`, `hyper_C30`, `hyper_mu`, `hyper_alpha`, `hyper_D1` [MPa, 1/MPa]. Small-strain moduli:
  mu0 = 2 (C10 + C01) (Yeoh 2 C10, Ogden mu), K0 = 2 / D1, E0 = 9 K0 mu0 / (3 K0 + mu0), nu0 = (3 K0 - 2 mu0) / (2 (3 K0 + mu0))
  (`feab.model.project.hyper_initial`). Large strain: always NLGEOM.
- Creep (material fields `creep_A`, `creep_n`, `creep_m`; setting `creep_time` [s]) [1, 7]: Norton law with time hardening,
  eps_cr' = A sigma^n t^m (sigma = von Mises stress in MPa, t in s), `*CREEP, LAW=NORTON`. Every load step (*STATIC, step
  time 1 s, no creep) is followed by a hold step `*VISCO` of `creep_time` s under the same loads. t is the total time of
  the job (measured: the hold after one load step runs from t = 1 s to 1 + creep_time). At constant stress
  eps_cr = A sigma^n (t1^(m+1) - t0^(m+1)) / (m + 1). Without a `*PLASTIC` card CalculiX takes a zero yield surface (pure
  creep); with isotropic `*PLASTIC` the material is viscoplastic.

### Why this option
- The owner decided that CalculiX is the backend for the nonlinear work. FEAB has no own nonlinear solver.
- The FEAB discrete model goes to the deck: the same mesh, supports and consistent nodal forces as `static`.
  Below the yield stress the result is the FEAB linear static solution (see Validation).
- Load-controlled steps in one job need no restart file and keep the plastic history between the steps.
- Third part on the interface edge: the copy follows the faces, not the node. A bonded face B-C must stay bonded, so C
  takes the copy of B; a bonded face A-C must stay bonded, so C keeps the node of A. A copy per node for B alone would
  open the bonded face B-C along the edge. When C is bonded by faces to both A and B, no assignment keeps both bonds and
  opens A-B, so FEAB refuses the model and does not choose one bond for the user.
- Kinematic hardening gives the Bauschinger effect under reversed or cyclic load (load, unload, reverse load), which
  isotropic hardening does not show. Only the linear form is offered: its CalculiX result was checked against the closed
  form (see Validation); the meaning of a multi-point kinematic table in CalculiX was not checked.
- Kinematic and combined hardening always run with NLGEOM. Measured with CalculiX 2.23: without NLGEOM the result is
  wrong (a uniform bar in tension to 309 MPa gave 181 MPa in place of the bilinear 309 MPa; a tension, unload,
  compression path did not converge). With NLGEOM the result follows the closed form. FEAB switches NLGEOM on and adds a
  warning; it does not give a small-strain result for these rules.
- The nonlinear analysis is slower than `static` and its result is not a superposition of cases: use `static` when the
  model stays elastic.
- Hyperelastic: the four models that CalculiX 2.23 has with a short constant list and that are fitted from a uniaxial test
  (Ogden with one term). D1 = 0 (incompressible) is refused: CalculiX has no hybrid (mixed u-p) C3D10, so a small
  compressibility is used (D1 about 1e-3 / mu0, nu0 about 0.4995); the uniaxial test below shows that this tet10 bar
  does not lock. The linear analyses keep E and nu of the material (the user decides); a warning names E0, nu0 of the
  constants when E or nu differ by more than 1 % or 0.002.
- Creep: a separate hold step keeps the ramped load step of the plastic and contact models (CalculiX applies the loads of a
  *VISCO step at once in its first increment). The 1 s of the load step is short against usual creep times and is in
  the total time of the law; the docs state it so that the user reads t as the total time.

### Internal procedure
- Settings: `sequence` "" (text), `plasticity` 1 (0 = all materials elastic: only NLGEOM), `nlgeom` 0,
  `initial_increment` 0.1, `min_increment` 1e-5, `max_increment` 1 (fractions of the step time 1),
  `max_increments` 100 per step, `residual_tol` 1e-5 (the CalculiX residual criterion R_n; the correction criterion is
  C_n = 100 R_n; the CalculiX default R_n is 0.005), `equilibrium_tol` 1e-4, `threads` 0 (= half of the CPU cores).
- `output_times` "" (total times of extra result frames, e.g. "0.25, 0.5, 1.5"; step j runs over (j - 1, j]): written as
  `*TIME POINTS, NAME=TOUT, TIME=TOTAL TIME` with the step ends added, `*NODE PRINT` and `*EL FILE` at these points. Every
  frame is a result "case" ('Step j: Case xf @ t = 1.5'; the step ends keep the step name); its loads for the equilibrium
  check go linearly from the end of the step before (as ccx ramps them, measured also across load cases).
- History of the reference points: the REF / ROT nodes of every rigid face (remote supports and loads, point masses) are
  printed after every increment (`*NODE PRINT, NSET=NREF, FREQUENCY=1`); `info["reference_history"]` = per reference
  point [{time, U, UR (rotations), RF, RM}].
- `rigid_faces` "auto" | "rigid_body" | "equations": a rigid face as `*RIGID BODY, NSET, REF NODE, ROT NODE` (exact under
  large rotations; every face node depends on its pair in all three components, no bolt end) or as the linear
  `*EQUATION` u = u_ref + theta x r (small rotations: off by r (1 - cos theta)); auto = rigid_body with NLGEOM. The
  equilibrium check skips the DOFs of a *RIGID BODY and of its reference nodes.
- A material is elastic-plastic when `plasticity` is 1 and it has `plastic_curve` or Re > 0. The other materials stay elastic.
- Material fields of the hardening rule: `plastic_hardening` "isotropic" | "kinematic" | "combined" (default
  "isotropic"), `plastic_kinematic_share` 0.5 (0 to 1, only for "combined").
- Module `feab/backends/calculix/nonlinear.py` writes the deck: the nodes, C3D10 elements and materials of the linear deck,
  `*PLASTIC, HARDENING=ISOTROPIC` with the hardening table, `*PLASTIC, HARDENING=KINEMATIC` with the same table, or
  `*PLASTIC, HARDENING=COMBINED` with the kinematic part (Re, 0), (Re + b H e1, e1) followed by `*CYCLIC HARDENING` with
  the isotropic part (Re, 0), (Re + (1 - b) H e1, e1) (e1 = the last plastic strain of the table; this meaning of the two
  tables in CalculiX was measured against the closed form). Function `hardening_cards` makes these tables, function
  `needs_nlgeom` says when NLGEOM is forced (`info["nlgeom_forced"]` and a warning). Then per step `*STEP, INC=n[, NLGEOM]`, `*STATIC` (initial increment, 1, minimum,
  maximum), `*CONTROLS, PARAMETERS=FIELD`, `*BOUNDARY` (the prescribed values x factor), `*CLOAD` (the FEAB nodal forces
  x factor), `*TEMPERATURE` (x factor), OP=NEW from the second step. Output only at the end of each step (FREQUENCY=99999):
  `*NODE PRINT` U, RF and `*EL FILE` S, PEEQ.
- CalculiX runs in a temporary work folder (environment variable FEAB_CCX_WORKDIR, else the system temporary folder).
  The folder is removed after the run.
- Results (`NonlinearResults` = `StaticResults` + `peeq`): one result "case" per step, named "Step j: Case xf".
  U and RF from the .dat (7 significant digits), nodal S and PEEQ from the .frd (6 significant digits, the CalculiX
  extrapolation from the Gauss points and the average over the elements). Reactions = RF - F on the support DOFs.
  `info`: steps (case, factor), increments, Newton iterations and cutbacks per step (from the .sta file), the hardening tables
  (`plastic_materials`) and the hardening rules with their card tables (`hardening`),
  the CalculiX version and time, the CalculiX warnings.
- Differences to `static`: the stresses are the CalculiX nodal values (not the FEAB recovery), a step result is the state
  at the end of that step, there is no thermal-strain recovery of the own solver.
- Contact output (`NonlinearResults.contact`, nodal fields of the slave nodes per step, 0 elsewhere): `contact_pressure`
  (CPRESS), `contact_opening` (COPEN of CalculiX: negative = overclosure), `contact_slip` (|CSLIP|), `contact_shear`
  (|CSHEAR|), `contact_status` (0 open, 1 slipping or frictionless closed, 2 sticking; slipping = |tau| >= (1 - 1e-3) mu p, mu of the pair of the node).
  The force of every pair at every step end is `info["contacts"][i]["forces"]` from `*CONTACT PRINT` CF (the force on
  the slave face, its normal and tangential parts about the mean slave normal). The CF force is exact; the integral of
  the nodal pressure is not used.
- Contact by selections: the two faces must not share mesh nodes (a shared node is a bonded joint). Contact by `parts`:
  the split of the interface (above). The interface faces of the conforming mesh are not selectable (a selection takes
  outer faces only), so the selections cannot give this pair. Contact is refused in every other analysis type.
- The split mesh: the copies are nodes n + i (n = nodes of the mesh, `info["open_root"]["original_of_extra"]` and
  `node_alias` give the original node). The results are on the split mesh: an original interface node shows side A, its
  copy shows side B. Nodal values of an unsplit analysis (for example temperatures) go to the copies through `on_mesh`
  (a copy takes the value of its original node). `info["open_root"]["pairs"]` has one record per contact (parts, copied
  side, faces, area, copied nodes).
- Weld roots and contacts compose: one call of `split.duplicate` takes the node copies of all the open weld roots and
  all the contacts by parts. A weld and a contact on the same part pair are refused (they would open the same interface).
  The open weld root never copies a node of a third part, so the copies of different part pairs are disjoint.
- Third parts (`feab_plugins/contact.py`, function `node_sides`): the sides are the connected components of a graph
  whose vertices are the pairs (element, interface node) and whose edges join the two elements of every face that is not
  cut, at each interface node of that face. A copy that more parts use is one row of `split_alias` / `split_part` and
  one row (copy, part) per further part in `split_share`. A face between two parts that use the same nodes (a bonded
  face B-C) gets the copies. `info["open_root"]["pairs"][i]["copy_shared_with"]` names the parts that use the copies of B.
- Not yet: the thermal expansion and the inertia of bolts and rigid faces (refused), surface springs and point masses (refused), kinematic or combined hardening with a multi-point curve (refused), kinematic or combined hardening
  without NLGEOM (NLGEOM is switched on), nonlinear (Armstrong-Frederick) kinematic hardening, follower loads,
  arc-length control (CalculiX 2.23 has no Riks method). A load above the limit load stops with the CalculiX error
  "increment size smaller than minimum": the frames before it and the diagnosis info["stopped"].
- Settings of creep: `creep_time` 0 (s; 0 = no hold steps), `creep_tol` 1e-5 (CETOL of `*VISCO`: the allowed creep strain
  error of an increment), `creep_max_increment` 0.01 (largest increment as a fraction of creep_time; the initial increment
  is min(initial_increment, creep_max_increment) x creep_time, INC = max(max_increments, 2 / creep_max_increment)).
- Hyperelastic and creep cards: `nonlinear.material_cards` (data line order of the manual: NEO HOOKE C10, D1;
  MOONEY-RIVLIN C10, C01, D1; YEOH C10, C20, C30, D1, D2, D3 with D2 = D3 = 0; OGDEN, N=1 mu1, alpha1, D1; NORTON A, n, m).
  `deck.material_card` writes no `*ELASTIC` for a hyperelastic material. A hyperelastic material is never plastic (Re
  ignored in this analysis).
- Creep results: `NonlinearResults.ceeq` (n, steps) = the `PE` block of the .frd at the end of the hold step, field
  "CEEQ [-]" in the viewer (`results_api.describe`). CalculiX has one equivalent inelastic strain (its CEEQ output is PEEQ):
  a creep model without plasticity has `peeq` None; with both, PEEQ and CEEQ are the same field (info["inelastic_note"]).
  info["steps"][j]["time_s"] = the total time at the end of step j; info["hyperelastic"], info["creep"] name the models;
  the increments list has two entries per step (load, hold).

### Checks
- The CalculiX run fails with the tail of its log when the exit code is not 0, when the output has `*ERROR`, or when "Job finished" is missing.
  A run without one converged increment gives an error. After at least one, the result holds the converged states with a warning (see Method).
- Every step must have its U, RF and S block at the end time of the step.
- Equilibrium: the residual RF - F on the free DOFs, relative to sum |F| + sum |reactions|, must be <= `equilibrium_tol`.
  Every step is judged on at least the load scale of the largest step (an unloaded step holds only the Newton residual and
  round-off). The limit is not round-off: the Newton iteration stops at its residual criterion.
- The hardening table: first plastic strain 0, plastic strains increasing, stresses positive and not decreasing; `plastic_Et` < E.
- `plastic_hardening` is one of the three rules (schema and deck writer); kinematic and combined hardening with a table of
  more than two points: error before the run; `plastic_kinematic_share` between 0 and 1. The deck writer refuses
  kinematic or combined hardening without NLGEOM.
- Increments: 0 < min_increment <= initial_increment <= max_increment <= 1, max_increments >= 1, 0 < residual_tol < 0.1.
- A material with hardening but no PEEQ block in the output gives a warning. A contact without the CONTACT block gives a warning.
- Contact faces that share nodes, or a contact in another analysis type: error before the run.
- Contact by parts: the parts must share mesh faces; one contact per part pair; no weld on the same pair; a third part
  bonded by faces to both A and B along the edge of the interface is refused (A and B are then one side at these
  nodes, so no copy can open the interface; the message names the third parts); a part with two separate sides at one
  node (a part that touches itself) is refused; `parts` and the selections are not given together. Error before the run.
- Hyperelastic (schema): the constants of the model are given (not 0), D1 > 0, an isotropic model, no creep, mu0 > 0
  and mu alpha > 0 (Ogden). The deck writer refuses a hyperelastic material without NLGEOM (the analysis switches it on).
- Creep: m > -1 (schema); creep with kinematic or combined hardening and creep with the limit load mode are refused;
  creep_time >= 0, 0 < creep_tol < 1, 0 < creep_max_increment <= 1. A creep material with creep_time 0, or creep_time > 0
  without a creep material, gives a warning.

### Validation
`tests/test_nonlinear_static.py` with the FEA Studio build `ccx_spooles.exe` (CalculiX 2.23), structured tet10 meshes:
- bar 10 x 10 x 100 mm in uniaxial tension, E 210 000 MPa, Re 250 MPa, Et 2100 MPa, sigma 300 MPa then unloaded:
  strain 0.025 = Re/E + (sigma - Re)/Et (measured 0.025, rel. error < 1e-6), residual strain (sigma - Re)/H = 0.0235714
  (measured 0.02357143, < 1e-6), stress 300 MPa (measured 299.997: the 6 digits of the .frd), PEEQ 0.0235712 (rel. 1e-5),
  no residual stress, reaction 30 000 N, equilibrium 2e-13; 0.65 s;
- perfectly plastic bar loaded to 260 MPa > Re: CalculiX cannot converge (the limit load is the yield stress);
- cantilever 10 x 10 x 100 mm below the yield stress: U equal to the FEAB linear static solution to 1e-6 (relative to the
  largest displacement), von Mises to 1e-4, reactions to 1e-3 N (7-digit RF of the .dat);
- the session path (material `plastic_curve`, analysis `nonlinear_static`, sequence "Pull*1, Pull*0"): residual plastic strain
  0.025 to 2e-5;
- the same bar with NLGEOM: the Cauchy stress (308.614 MPa) times the deformed cross-section is the force 30 000 N to 1e-4
  (measured 29 999.7: the 6 digits of the .frd), PEEQ = (sigma - Re) / H at the true stress to 1e-4;
- the session path with two blocks, `add_connection(kind='contact')` and the compute worker process: contact pressure to 1e-3;
- (slow) three-point bending, half model of a narrow beam 4 x 12 mm, span 2 x 120 mm, perfectly plastic: the last
  converged load factor is 1.59 x the first yield load (1.56 with a 2 x 8 x 40 mesh). Beam theory M_p = 1.5 M_e [3] is a
  limit of the narrow beam; the 3D model has lateral stresses near the load. A beam 10 x 10 mm with a symmetry plane
  gave 1.6 to 1.8 (a wide section approaches the plane strain value 1.5 x 2/sqrt(3) = 1.73); 5.4 s.
- two cubes 10 mm meshed apart (2 x 2 x 2 and 3 x 3 x 2), frictionless, rollers, closure 0.01 mm:
  p = D / (2 h / E + 1 / K) = 104.4776 MPa; pair force / area to 1e-5 (measured 104.4777), support reaction to 1e-5, nodal
  CPRESS to 1e-3 (measured 104.452), COPEN = -p / K to 1e-3, equilibrium < 1e-6; 1.1 s;
- the same cubes, upper top face moved 0.2 mm sideways and 0.01 mm down, mu 0.3: the pair force has |F_t| / F_n = 0.3
  to 1e-4 (measured 0.30000: the friction plateau mu N), all closed slave nodes slip, the global reaction ratio is 0.2991
  (the slave face tilts 8e-4 rad: CalculiX applies the contact in the deformed position); 1.7 s;
- the two cubes as ONE conforming mesh 3 x 3 x 4 (shared nodes on z = 10), contact by `parts` (Lower, Upper): 49 copied
  nodes, 18 slave and 18 master faces on z = 10. Pressed as above: pair force 10 447.77 N against p A = 10 447.76 N
  (rel. 1e-6), equal to the same cubes meshed apart (3 x 3 x 2 each) to round-off (pair force, reaction and the
  displacements of every node, matched by position and part, rel. difference < 1e-6, measured 0), the pressure is on the
  copies (side B), equilibrium 1e-11; 3.2 s. Sliding as above: |F_t| / F_n = 0.3000004, equal to the cubes meshed apart;
  4.0 s. A bonded model (static, no contact) of the same mesh is not split (the same node array);
- `tests/test_contact_third_part.py`: 10 mm cubes on one conforming tet10 mesh (5 mm elements), frictionless rollers,
  contact by `parts` (A, B). Stacked A / B / C (C bonded to B), 5000 N on C: pair force = F to 1e-6 (measured 0),
  reaction = F (3e-12), nodal pressure 49.9938 MPa against p = F / A = 50 MPa (1.2e-4), equilibrium 5e-8.
  C beside B (bonded to B, touches A only along the interface edge), 4000 N on B and 1000 N on C: C and B use the same
  5 copies on the edge line, A keeps the originals; pair force and reactions = 5000 N (2e-8), equilibrium 4e-8.
  T-junction, C beside A (bonded to A, touches B along the edge): C and A share the original nodes, B has the copies;
  pair force and reactions = 4000 N (3e-8), equilibrium 6e-8. Node sharing checked element by element (`node_alias`
  maps every element of the split mesh back to the unsplit mesh). Refused: C bonded to A and B (message names 'C'), a
  2 x 2 block A, B, C, D with one contact A-B (names 'C', 'D'); two contacts A-B and C-D on that block open the corner.
- Deck writer (also the contact cards and the C3D10 face numbers), hardening tables, step sequence, .sta reader and the
  results file without ccx.

`tests/test_nonlinear_kinematic.py` (kinematic and combined hardening), the same bar 10 x 10 x 100 mm (1 x 1 x 4 mesh),
E 210 000 MPa, Et 21 000 MPa (H = 23 333 MPa), force-controlled path sigma_1, 0, -0.5 sigma_1, -0.75 sigma_1, -sigma_1.
Reference: the closed-form small-strain path of linear hardening [3] (yield surface centre a, radius R: a load
segment that leaves the surface gives dp = (|sigma - a| - R) / H, a moves by Hk dp, R grows by Hi dp):
- scaled material Re 0.025 MPa, sigma_1 0.0309 MPa (strains 4e-7, so the large-strain terms of the forced NLGEOM are
  about 1e-6): kinematic strain at every step end to 1.3e-6 of the largest strain, PEEQ to 1e-5, stress to 1e-5 (the 6
  digits of the .frd), equilibrium 1e-8; isotropic (no NLGEOM) strain to 1e-7, PEEQ to 8e-6; combined b = 0.5 strain to
  1.4e-6, PEEQ to 8e-6; about 4 to 7 s each;
- Bauschinger effect, kinematic: the step to -0.5 sigma_1 is elastic, the start of the reverse yield from the measured
  plastic strain of the step to -0.75 sigma_1 is -0.01909999 MPa against sigma_1 - 2 Re = -0.0191 MPa (rel. 5e-7).
  Isotropic: no new plastic strain down to -sigma_1;
- engineering scale Re 250 MPa, sigma_1 309 MPa, kinematic: the small-strain closed form holds to 1.3e-2 of the largest
  strain (strains 4e-3: the large-strain terms of NLGEOM), the Cauchy stress times the deformed cross-section is the
  force at every step end to 3e-5 (measured 30 899.7 N against 30 900 N);
- the same deck without NLGEOM (test `test_small_strain_kinematic_hardening_of_calculix_is_wrong`): the strain is not
  the bilinear value (or the run does not converge): this is the reason for the forced NLGEOM;
- the session path (`add_material(plastic_hardening='kinematic')`, sequence "Pull*1, Pull*-1"): PEEQ to 2e-5;
- the hardening cards of the three rules, the refusals and the deck cards without ccx.
- `tests/test_nonlinear_static.py::test_interference_fit_of_two_blocks_carries_the_same_pressure_as_the_closure`: an
  interference D gives the pressure of the closure D, p = D / (2 h / E + 1 / K), to 1e-4; a clearance leaves the faces open.
- `test_rigid_remote_force_and_remote_support_in_calculix_equal_the_own_static`: a rigid remote force with a moment on
  the top, a rigid remote support with a prescribed rotation below: U equal to the FEAB static solution to 2e-6.
- `test_preloaded_bolt_in_calculix_equals_the_own_static_of_a_bonded_joint`: two bonded plates 40 x 40 x 10, M10,
  F_V = 10 kN, F_A = 4 kN (the linear path: preload job, load k g): N = F_V to 1e-6, N under F_A = F_V + Phi F_A of
  `static` to 1e-6, U = the superposition of the static cases to 2e-6, the gap g to 1e-5.
- `test_preloaded_bolted_joint_with_contact_separates`: the plates meshed apart with contact: preload N = contact force
  = F_V (1e-5); under F_A F_bolt - F_contact = F_A (1e-5) with F_V < F_bolt < F_V + 0.1 F_A; under 3 F_A the joint is open,
  contact force 0 and F_bolt = 3 F_A (1e-5); equilibrium 1e-5.
- `test_limit_load_mode_returns_the_collapse_load_factor_and_the_load_path`: the collapse of the three-point bending beam
  at 1.50 ... 1.62 x the elastic limit (beam theory 1.5), the load path rising to it.
- `test_imperfection_from_the_buckling_mode_is_amplified_by_one_over_one_minus_p_over_pcr`: a cantilever column at
  P = Pcr / 2 with the imperfection e0 x its first buckling mode deflects by e0 more (to 8 %).
`tests/test_hyperelastic_creep.py` (bar 10 x 10 x 100 mm, 1 x 1 x 4 tet10, rollers on three faces, force on the end
face; reference: incompressible uniaxial tension, P = dW/dlambda):
- nominal stress P = 1 MPa, D1 = 0.002 (K0 = 1000 mu0): neo-Hooke C10 0.5: lambda 1.46591, P(lambda) = 1.00055;
  Mooney-Rivlin C10 0.3, C01 0.2 (P = 2 (lambda - lambda^-2)(C10 + C01 / lambda)): lambda 1.57476, P 1.00048; Yeoh C10 0.5,
  C20 -0.02, C30 0.005: lambda 1.48852, P 1.00052; Ogden mu 1, alpha 3: lambda 1.39221, P 1.00067 (tolerance 1 %; the
  rest is the compressibility); Cauchy stress / (lambda P) 0.9995; uniform stretch of the end face; 0.4 to 0.5 s each;
- Norton creep, A 1e-12, n 3, m 0, sigma 100 MPa, two steps "Pull*1, Pull*0.5" with creep_time 1000 s: CEEQ = A sigma^n T
  = 1e-3 and 1e-3 + A (sigma / 2)^n T, measured rel. -1e-5 and -9e-6 (the 6 digits of the .frd), strain sigma / E + CEEQ,
  end times 1001 s and 2002 s, equilibrium 8e-8; 1.1 s;
- time hardening m = -0.2, T = 1000 s: A sigma^n ((1 + T)^0.8 - 1) / 0.8 = 3.1299e-4, measured 3.1016e-4 (-0.9 %, the time
  integration of CalculiX with the default increments; m = -0.5 gave -2 % at max increment 0.01 T and -0.4 % at 0.001 T);
  2.2 s;
- cards and steps of the deck, step end times, the schema refusals, the refusals of the analysis, CEEQ through save / load
  and `describe`, the small-strain moduli.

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
Nonlinear dynamics of solids (tet10, or hex20 / wedge15): a drop, an impact, a short overload pulse or a load history
that yields the part, opens or closes a contact or turns the part far. CalculiX solves it by implicit direct time
integration ([solvers: calculix](solvers.md#calculix)) with everything `nonlinear_static` holds: elastic-plastic
materials (also with temperature tables), hyperelastic materials, large deformation (NLGEOM), penalty contact pairs
with friction, compression-only supports, FE bolts. Use the own `transient` analysis when the model stays linear: it
is faster and keeps every time step.

### Method
- Time integration: the alpha method of Hilber, Hughes and Taylor (HHT) of CalculiX `*DYNAMIC` [1, 2]: Newmark with
  beta = (1 - alpha)^2 / 4, gamma = 1/2 - alpha, alpha in [-1/3, 0] (setting `alpha`, default -0.05 = the CalculiX
  default). alpha = 0 is the trapezoidal rule (no numerical damping, the energy of a linear undamped model is kept);
  alpha < 0 damps the highest frequencies (the mesh noise of a contact). Implicit: stable for any step, the step is
  chosen for accuracy.
- Increments: automatic (default; CalculiX cuts the increment back when the Newton iterations do not converge, between
  `min_increment` and `max_increment`, default time_step / 1000 and time_step) or fixed (`fixed_increments` = 1,
  `*DYNAMIC, DIRECT`: every increment = `time_step`, no cutback; for a smooth problem without contact).
- In every increment the Newton iteration of CalculiX on the nonlinear equations of motion; the residual criterion
  `residual_tol` (`*CONTROLS`) as in `nonlinear_static`.
- Materials, contact, bolts: the model part of the `nonlinear_static` deck (the same writer, `nonlinear.model_part`):
  see [nonlinear_static](#nonlinear_static). Creep is left out (a note).
- Mass: the consistent mass of CalculiX from the material densities (every material needs one).
- Damping: Rayleigh C = `rayleigh_a` M + `rayleigh_b` K (`*DAMPING, ALPHA, BETA` in every material) [3]; for a mode of
  circular frequency w the damping ratio is zeta = a / (2 w) + b w / 2. With plasticity the plastic dissipation damps
  too.
- Loads over time: a load without a curve acts at full value from t = 0 (a step). A load with a `curve` (the load-time
  curves of `transient`: table, ramp, sine, half_sine) acts as a(t) x its value: the curve goes to the deck as an
  `*AMPLITUDE` table in the step time, linear between its points (exact for a table and a ramp; a sine and a half sine
  are sampled at 64 points per period or pulse, the largest error 1 - cos(pi / 64) = 0.12 %). CalculiX keeps ONE
  `*CLOAD` per node and direction in a step, so a DOF loaded by several vectors with different curves gets one amplitude
  of its own: the sum of their tables on the union of their times (exact, the tables are linear between their points).
  Gravity = an `acceleration` load (with or without a curve).
- Initial velocity: the load feature `initial_velocity` of a case (velocity v of the nodes of parts or of a selection;
  only this analysis type takes it) -> `*INITIAL CONDITIONS, TYPE=VELOCITY`. The body starts undeformed at rest
  otherwise. The prescribed displacements and the temperature change of the case act from t = 0.
- Preloaded FE bolts: a `*STATIC` step with the preload alone first; its end is the state at t = 0; in the dynamic step
  the bolt elongation stays locked (as in `nonlinear_static`). The bolt beams are springs without mass. The bolt
  forces of every frame (info["bolts"]) come from the displacements of the beam-end nodes, which ccx prints to the .dat
  only (`*NODE PRINT` of the added nodes; the .frd leaves out nodes of no element).

### Why this option
- CalculiX already holds the material models and the contact of `nonlinear_static`, measured and validated there; the
  dynamic step adds only the inertia and the time integration. One deck writer for both keeps them the same.
- Implicit and not explicit: the time step follows the accuracy of the response (a fraction of the period of interest,
  the contact duration), not the stability limit of the smallest element; an impact of a few microseconds and a slow
  load history of seconds use the same analysis.
- HHT with a small negative alpha: second-order accurate, unconditionally stable for linear problems, and it damps the
  high-frequency noise of a closing contact that the trapezoidal rule keeps.
- Reaction of a support = RF - the load that acts directly on the held nodes.
- The energies and the reactions come from CalculiX (`ELSE`, `ELKE`, `RF`), the work of the loads and the momentum from
  FEAB: the balance of the two is an independent check of every run.

### Internal procedure
1. `feab.discrete.build` makes the same DiscreteModel as for `transient`: consistent nodal loads, their load-time
   curves (`F_step`, `curve_F`), supports, contact pairs, bolts; `initial_velocity` goes to info["excitation"].
2. `feab/analyses/nonlinear_dynamic.py`: the settings are checked (a whole number of steps with fixed increments, an
   output interval that is a whole number of steps), the material models are made by `nonlinear_static.material_models`,
   the curves are turned into amplitude tables (`amplitude_table`).
3. `feab/backends/calculix/dynamic.py` writes ONE ccx job per load case: the model part of `nonlinear.model_part` (with
   `*DAMPING`), `*ELSET EALL` (all solid elements), `*NSET NSUP` (the supported nodes), `*INITIAL CONDITIONS, TYPE=VELOCITY`,
   the `*AMPLITUDE` tables, the preload step when bolts are preloaded, and the dynamic step: `*STEP, INC=max_increments[, NLGEOM]`,
   `*DYNAMIC, ALPHA=alpha[, DIRECT]`, `*CONTROLS`, `*BOUNDARY`, `*CLOAD` (one line per DOF, see Method), `*TEMPERATURE`, the
   bolt cards.
4. Output: at the output times (`output_interval`; automatic increments: `*TIME POINTS`, CalculiX then ends an increment
   at every point; fixed increments: `FREQUENCY` = interval / time_step, CalculiX refuses TIME POINTS with DIRECT;
   0 = every increment). The frequency or the time points of CalculiX hold for every output request of the step:
   `*NODE FILE` U, V, `*EL FILE` S [, PEEQ], `*CONTACT FILE` CDIS, CSTR (.frd), `*NODE PRINT` RF of NSUP,
   `*EL PRINT, TOTALS=ONLY` ELSE, ELKE of EALL, `*CONTACT PRINT` CF (.dat).
5. Reading: the frames = t = 0 (rest with the initial velocity, or the end of the preload step) + every output time; U,
   V, S, PEEQ, contact fields per frame, the energies, the reactions of every support and the pair forces per frame.
   A run that stops (no convergence) keeps the frames up to the stop with a warning; the cases are cut to their common
   frames.
6. Results `NonlinearDynamicResults` = the `transient` results (U, von Mises, max |u| per frame) + S, V, PEEQ and the
   contact fields; the window shows them as a time result (animation over the frames, probes, history of a point).
   The probe curves come from the frames (the acceleration = the central difference of the probe velocity).
7. info: `energy` per case (kinetic, internal, work of the loads by the trapezoidal rule over the frames, the balance),
   `momentum_Ns` (row sums of the consistent mass x V: exact for the momentum), `reactions_N`, `contacts` (force,
   normal force and impulse of every pair), `increments` (increments, Newton iterations, cutbacks).

### Checks
- Settings: end_time, time_step > 0, time_step <= end_time; fixed increments need a whole number of steps and an output
  interval that is a whole number of steps; alpha in [-1/3, 0]; Rayleigh coefficients >= 0; a density for every
  material; a support, a compression-only support or an initial velocity.
- Refused: a base acceleration history, temperature changes over time (a curve or a transient heat history), an
  initial velocity with preloaded bolts, the inertia of bolt masses under an acceleration.
- Energy balance per case: balance_error = max |kinetic + internal - kinetic(0) - work| / max(work, kinetic(0),
  internal). The internal energy of CalculiX (ELSE) holds the elastic energy and the plastic dissipation, so the balance
  holds for plasticity too; it does not hold the contact penalty energy, the bolt springs, the Rayleigh damping and the
  numerical damping of alpha < 0 (a damped or contact run shows these as a balance error). The work is accurate only
  with a fine output interval.
- The momentum change of a part equals the impulse of the forces on it (contact impulse in info["contacts"]).
- CalculiX warnings and a stop before the end time are in the warnings of the result.

### Validation
`tests/test_nonlinear_dynamic.py`:
- Elastic bar 10 x 10 x 100 mm (rollers) under a step force at the free end, against the own `transient` (both alpha 0,
  the same step 5e-7 s): the peak of the tip displacement within 1 % of `transient` and 3 % of twice the static value,
  the period 4 L / c within 2 % (measured 0.3 % and 1.3 %), the whole history within 5 % of the peak (measured 3.3 %:
  the wave front of a step load), energy balance below 1e-3 (measured 2e-4).
- Mass on a spring: a heavy stiff block 10 x 10 x 20 on a light steel column (nu = 0, k = E A / L); a step force: peak
  2 F / k at T / 2 within 1 % / 1.5 % (measured 0.2 % / 0 %), the history F / k (1 - cos w t) within 2 % of F / k
  (measured 0.5 %); with Rayleigh C = a M, zeta = 5 %: the first peak F / k (1 + exp(-pi zeta / sqrt(1 - zeta^2))) within
  1 % (measured 0.2 %).
- Elastic-plastic bar (Re 250 MPa, Et = E / 100) under a half-sine pulse of 1.6 x the yield force: PEEQ stays after the
  pulse, kinetic + internal energy = the work of the force within 1 % (measured 1e-6), the plastic dissipation estimated
  from the final PEEQ is 50 to 120 % of the internal energy.
- A cube dropped at 1 m/s onto a fixed cube through a frictionless contact pair: the impulse of the contact force on
  the upper cube = its momentum change within 5 % (measured 0.1 %), it rebounds (coefficient of restitution 0.91),
  the peak contact force is of the order of rho c v A.
- Through the session: a time result (ResultView "transient", animation "time"), the fields of the frames (S, V,
  principal stresses), a probe curve over the output times, the history of a point, save / load.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (keywords *DYNAMIC (ALPHA, DIRECT), *AMPLITUDE, *INITIAL CONDITIONS (TYPE=VELOCITY), *DAMPING, *TIME POINTS, *EL PRINT (TOTALS), *CONTACT PRINT). https://www.dhondt.de/ccx_2.23.pdf
2. H. M. Hilber, T. J. R. Hughes, R. L. Taylor: Improved numerical dissipation for time integration algorithms in structural dynamics. Earthquake Engineering and Structural Dynamics 5 (3), 283-292, 1977. (not verified)
3. A. K. Chopra: Dynamics of Structures, 4th edition. Prentice Hall, 2012 (Rayleigh damping, response of a single-degree-of-freedom system to a step force, damped free vibration). (not verified)
4. W. Goldsmith: Impact: The Theory and Physical Behaviour of Colliding Solids. Edward Arnold, London, 1960 (impact of elastic rods, contact force rho c v A). (not verified)

## arc_length

### Purpose
Geometrically nonlinear statics past limit points: the equilibrium path of a structure under a proportional load
lambda F (snap-through of shallow shells and arches, softening, the load-carrying capacity of a slender part) on the own
kernel, where load control (CalculiX `nonlinear_static`) stops at the limit point.

### Method
- Element: tet10, total Lagrangian, linear elastic between the 2nd Piola-Kirchhoff stress S and the Green-Lagrange
  strain E (St. Venant-Kirchhoff, the CalculiX *ELASTIC law with NLGEOM): f_int = int B^T S dV, K_T = int B^T C B dV +
  K_sigma with the nonlinear B of F = I + grad u (`feab/kernel/nonlinear.py`, the 4 Gauss points of the stiffness) [1].
- Loads: the one load case of the analysis is the reference load F (dead load on the reference configuration: a face
  force is a nominal traction); the supports hold at zero.
- Arc length (Crisfield, cylindrical constraint ||du||^2 = dl^2) [2]: predictor K du_t = F, dlambda = +- dl / ||du_t||
  with the sign of the previous increment (du_prev . du_t > 0); full Newton corrector with the two right-hand sides
  [R, F], dlambda from the quadratic of the constraint (the root whose increment is closest to the previous one);
  convergence ||R|| <= `tolerance` ||F||. The first arc = `initial_increment` x ||K^-1 F||; the arc adapts to the
  iterations (sqrt(`desired_iterations` / used), 0.25 ... 2, at most 10 x the first); a failed step is repeated with half
  the arc.
- End: `load_factor_max` (the last step is corrected by Newton at the fixed load factor: the final state is exactly at
  it), `max_steps`, or `max_displacement`.

### Why this option
- The arc-length method is the standard way to follow a path through limit points (Riks, Crisfield); the cylindrical
  form needs no load scaling between forces and displacements.
- St. Venant-Kirchhoff is the law of CalculiX with NLGEOM and elastic material, so the two programs can be compared on
  the same model before the limit point.
- The tangent is indefinite past a limit point: the factorization accepts negative pivots (`Factorization(indefinite=
  True)`, float64) and their number is recorded per step: a change marks a limit or bifurcation point.

### Internal procedure
- `feab/analyses/arc_length.py`: the pattern of the free DOFs is made once, every iteration refills the tangent
  (`Factorization.refactor`); the states of the converged steps are kept (at most `saved_states`, always the first, the
  last and the limit points) and are the 'cases' of the results.
- Results `ArcLengthResults`: per kept state U, the nodal mean of the element mean PK2 stress (S, von Mises of S;
  reference axes), reactions and the equilibrium; `path` = load factor, the displacement of the monitor node (the
  largest displacement of the first tangent solution), the number of negative pivots and the largest displacement of
  every step; `info["arc_length"]["limit_points"]` = the local maxima and minima of the load factor.

### Checks
- More or fewer than one load case, a temperature change, a prescribed displacement, bolts, rigid faces, springs or
  point masses: `ArcLengthError`. An arc below 1e-6 of the first one (no convergence): `ArcLengthError` with the load
  factor reached.

### Validation
- `tests/test_arc_length.py::test_tangent_is_the_derivative_of_the_internal_forces`: at U = 0 the tangent = the linear
  stiffness bit for bit; at a random large displacement the tangent = the central difference of f_int to 1e-8.
- `test_bar_in_compression_passes_its_limit_point`: a bar with nu = 0 under compression, uniform stretch l: the path
  lambda = -E A l (l^2 - 1) / (2 P) to 1e-10 at every step; the limit point (l = 1 / sqrt 3, P = E A / (3 sqrt 3))
  within 1 %, the falling branch beyond it with negative pivots.
- `test_cantilever_large_deflection_against_calculix`: a cantilever 200 x 10 x 4 with a tip force (deflection 14 mm, the
  tip moves back 0.6 mm): the tip displacements equal CalculiX `nonlinear_static` NLGEOM to 1e-5 (measured 3e-7).

### Sources
1. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (total Lagrangian formulation).
2. M. A. Crisfield: A fast incremental/iterative solution procedure that handles snap-through. Computers & Structures 13
   (1981) 55-62.
