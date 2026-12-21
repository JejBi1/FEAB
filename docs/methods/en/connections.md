# Connections

A connection feature joins parts of the mesh with a model of its own. It changes the model of the whole analysis.
It is in the list `connections` of an analysis (command `add_connection`), not in the supports. The analysis
discretizes the connections after its supports. The connections are `bolt` (a beam between rigid bearing faces) and
`weld` (a line with a throat a on the bonded contact; it does not change the stiffness).

Older project files had the bolt among the supports. `Project.from_json` moves every connection feature from the
supports to the connections when it reads such a file (`feab.model.project.migrate`). The command `open` gives a note
for each moved feature (`notes`). The next `save` writes the new layout. A connection that code puts among the supports
is an error at the discretization.

## bolt

### Purpose
The FE bolt gives the forces of a bolt in a solid model: the axial force with and without the preload, the shear force
and the bending moment of the shank. The clamped parts get the preload as a load on their bearing faces.

### Method
- The head bearing face and the nut bearing face are rigid bodies (entry `rigid_body_elimination` of `kernel.md`).
  The reference point p of each face is the area centroid of the face. The two points lie on the bolt axis.
- One exact Timoshenko beam element (`feab.analytic.frame.beam_k`) joins the two reference points.
  The axis is the line between them. The length L is the grip.
- Stiffness: the compliance delta_S of VDI 2230 Part 1, 5.1.1 [1] (head, shank pieces, free thread, engaged thread, nut;
  `bolt_vdi2230.bolt_compliance` with l_K = L). The beam gets the equivalent area A_eq = L / (E delta_S).
  The bending inertia is I = pi d_eq^4 / 64 = A_eq^2 / (4 pi) of the same equivalent diameter, J = 2 I,
  the shear area is 0.9 A_eq (round section), nu = 0.3.
- Preload: the beam gets an initial elongation g. Its axial force is N = k (e . (u_b - u_a) - g), k = E A_eq / L.
  The elongation g enters as the load k g B, B = (-e, 0, e, 0).
- Unit states: "bolt j elongated by 1 mm" is a homogeneous right-hand side on the same factorization. The axial forces
  are N_i = sum_j C_ij g_j. The condition N = F_V gives C g = F_V.
- Eigen analyses (`modal`, `buckling`, `model_check`): the same elimination u = T w. The bolt beam gets the consistent
  Timoshenko mass of the real shank in the grip, and its geometric stiffness N K_G,b (`feab.analytic.frame.beam_kg`).
- Head, nut and washers: rigid masses on the two rigid bearing faces (field `fittings`, default on). The mass of each
  body is m A^T A + diag(0, J_cg), A = [I, -[r]x], r = the offset of its centre of gravity from the reference point p.
- Temperature change of a load case: the beam gets the free thermal elongation g_th = alpha_bolt L dT_mean as an
  initial elongation (dT_mean = the mean temperature change of the nodes of both bearing faces, as FEA Studio [2]).
  Each rigid bearing face expands with the part under it: u = u_ref + theta x (x - p) + alpha_part dT_face (x - p).
- Response analyses (`harmonic`, `random_vibration`, `response_spectrum`): the same elimination u = T w + c as the modal
  basis. The response is a linear perturbation about the static state of the bolt (from a linked static analysis, or
  F_V). The bolt section forces are response quantities: amplitude (harmonic), RMS (random), peak (spectrum).
  Total axial force = N_static +/- the dynamic amplitude (3 sigma for random).
- Time integrations (`transient`, `explicit_dynamics`): the same elimination. The start state is the static preload
  state, at rest. The bolt forces of every step are totals.

### Why this option
- One exact Timoshenko element is exact for forces at its ends. A chain of beam elements is not necessary.
- Rigid bearing faces are the assumption of VDI 2230 [1]. They spread the bolt force like the head and the nut.
- The initial elongation keeps the matrix of the continuous bolt (symmetric positive definite). A gap DOF that is free in
  the preload case and fixed in the load cases needs two factorizations.
- The VDI compliance gives the axial stiffness of the real bolt with its head and nut. The stress area A_s alone gives
  a stiffer bolt.
- Mass: A_eq is a stiffness quantity. It contains the compliance of the head and the nut, so it is not the metal area of
  the shank. The mass uses the metal area: pi d^2 / 4 for each unthreaded piece and the stress area A_s for the threaded
  rest (A_s is the area of the mean of the pitch and the minor diameter, a good value for the metal of the thread).
  FEA Studio gave its bolt beams the steel density in the same way.
- Head and nut mass: an M10 head and nut weigh 2.3 times the shank in a 20 mm grip. Without them the natural
  frequencies and the weight of a bolted assembly are too high and too low. A rigid mass on the rigid face is exact for
  a rigid head: the CG sits outside the face on the axis, so the mass also adds rotary inertia m r^2.
- Dynamics as a perturbation: the model is linear and the clamped parts stay bonded, so the preload does not change K
  (unless a prestressed modal basis is used). A minimum total force below zero shows that the joint opens: a warning,
  because the bonded model is then not valid.
- Expanding rigid faces: a rigid face that does not expand holds the surface of a heated part in its plane. That gave a
  bolt force of 7.6 % of k g_th for a bolt and plates of the same alpha (measured). With the expansion the free thermal
  expansion is stress free, and the force change is that of VDI 2230 5.4.2.3 [1] with the compliances of the model.

### Internal procedure
1. `Bolt.discretize` (`feab_plugins/bolt.py`) finds the face centroids, the axis and L, and calculates delta_S from
   the thread (`fasteners.thread`), the class (`fasteners.strength_class`) and the head (`fasteners.head`, l_SK).
   For a tapped joint E_M is the E of the part of the thread face.
2. The feature adds two rigid bodies (with the alpha of the part under each face, `face_alpha`) and one beam (stiffness,
   mass with the fittings, K_G per 1 N, alpha_bolt L and the nodes of both faces) to the constraint builder
   (`Context.constraint_builder`).
3. `discrete.build` checks the analysis type (only types with `CONSTRAINTS = True`: `static`, `modal`, `buckling`,
   `model_check`, `harmonic`, `random_vibration`, `response_spectrum`, `transient`, `explicit_dynamics`) and the conflicts, and puts the arrays (prefix `con_`) into the discrete model. With a temperature
   change: `con_beam_gth` (b, nc) = alpha_bolt L dT_mean per bolt and case, `con_th_dof` / `con_th_off` = the offsets
   alpha_part dT_face (x - p) of the dependent DOFs of the rigid faces per case. With an acceleration load: `con_accel`
   (3, nc) = the acceleration fields of the cases (`Context.add_acceleration`, called by the feature `acceleration`);
   the fields with a load-time curve also in `con_accel_curve` with `con_accel_curve_case` (time integrations).
4. `feab/analyses/static.py` (on the unknowns of `_space.Space`) assembles T^T K T, solves the load cases and one unit state per preloaded bolt
   in one solve, and calculates g = C^-1 F_V (`constraints.preload_gaps`). The right-hand side of a load case also has
   T^T F_th of the tet10 thermal strain, k g_th B of the bolt elongation, -T^T K c_case of the face offsets (K c by the
   recovery, the same 4-point rule as K) and M_b (a, 0, a, 0) of the bolt masses under an acceleration a. The solution
   is u = T w + c + c_case. The stresses are C (eps - alpha dT). The beam forces use the gap g_th of the case.
5. The preload case (`preload_case`, default "Bolt preload") is the last case. It is the preload state alone: no
   external load and no prescribed displacement.
6. Convention (as FEA Studio): the load cases carry no preload. The state of the joint under a load is the sum
   preload case + load case. The model is linear: the clamped parts stay bonded, there is no separation and no friction.
7. Results in `info["bolts"]`: `preload_case`, `gaps_mm` per bolt, and `forces` per bolt per case:
   `F_axial` (tension > 0), `F_shear` (|V| of the shank), `M_bending` (the larger |M| of the two ends), `M_torsion`,
   in N and N mm, of the case alone. The analytic calculator `bolt_joint` can take `F_axial` of a load case as Phi F_A,
   `F_shear` as F_Q and `M_bending` as M_b.
8. Mass and geometric stiffness (`Bolt.discretize`, `beam_mass_and_kg`): metal area A_m = (sum of pi d_i^2 / 4 l_i +
   A_s l_free) / L, rotary inertia I_m = A_m^2 / (4 pi), density `density` (default steel 7.85e-9 t/mm^3).
   The shape functions are those of the stiffness (shear parameter of A_eq). K_G,b is the beam K_G of 1 N tension
   (no torsion term). Both are stored in global axes (`con_beam_m`, `con_beam_kg`). A discrete model of an older version
   without them gets zero blocks.
9. `feab/analyses/_space.py` (`Space`): K = T^T K T of the constraint assembly. The tet10 mass and K_G are assembled on the
   pattern of all mesh DOFs and reduced by the same T (sparse T^T A T). The beam blocks go on the extra DOFs.
   The rigid bearing faces have no mass of their own: their mass is the mesh mass of the faces.
   The head, the nut and the washers are rigid masses in the beam mass block (`fitting_pieces`, `rigid_mass`): the
   6 x 6 block of the head side goes on the DOFs (u_a, theta_a), the nut side on (u_b, theta_b). Shapes from the ISO
   dimensions of `feab.analytic.fasteners`: hexagon head ISO 4014 / 4017 = hexagon prism s x k [4]; socket head
   ISO 4762 = cylinder dk x k minus the hexagon socket s x 0.5 k [5]; nut ISO 4032 = hexagon prism s x m minus the hole
   of diameter d [6]; washer ISO 7089 = annulus d1 / d2 x h, between the face and the head or the nut [7]. Chamfers,
   the washer face of the head and the thread teeth are not modelled (a few per cent of the mass). The part of the shank
   outside the grip (the end beyond the nut, the thread in a tapped hole) is not in the model. A washer adds mass only:
   its compliance is not in delta_S (model a washer that must be in the grip as a part). `info["constraints"]["beams"]`
   gives `mass_t` (all), `shank_mass_t`, `head_mass_t`, `nut_mass_t`, `washer_mass_t` and the CG `cg_mm`.
10. `modal`: T^T M T, the rigid motions in the reduced unknowns (T r = rigid motion of the mesh). The preload does not
    change K. `buckling` and the prestressed `modal`: the base static case may have bolts; N_b of the case comes from
    `info["bolts"]` of the static analysis. Setting `include_preload` (default 1): the state of the joint = preload
    case + load case. In `buckling` the preload is a constant part: (K + K_G,preload + lambda K_G,load) phi = 0.
    `model_check`: all checks on the reduced unknowns; the mass properties and the 1 g load include the bolt mass.
11. The response analyses (`harmonic`, `random_vibration`, `response_spectrum`): `feab/analyses/_space.py` assembles the
    reduced K, M (as `Space` of the eigen analyses) and maps the mode shapes of the basis back to the reduced unknowns (least squares
    of the rigid faces). An analysis without its own supports takes the supports of its basis, and its connections
    when it has none. The static correction and the modal stresses use the same reduced system. The bolt forces of the
    modes and of the correction are B = T_b K_b u_e (8 components: N, Vy, Vz, T, My and Mz at the head and the nut end).
    Static state: link `base_state` -> static analysis (preload case + setting `base_case`), else F_V. See the entries
    of `analyses.md`.
    `transient`, `explicit_dynamics`: the same space; start state u_0 = the static preload state (`_dynamics.bolt_start`),
    the preload load stays on every case. `explicit_dynamics`: the lumped mass is block diagonal, one 12 x 12 block per
    bolt (its two rigid faces and its beam mass), inverted exactly; the stability limit uses M_L^-1/2 K M_L^-1/2.
    The time integrations refuse a temperature change with bolts.
    Command `bolt_curves(analysis, bolt, case)`: the stored arrays as JSON.
12. Thermal elongation: alpha_bolt = the field `alpha`, or the alpha of the class (`fasteners.strength_class`: steel
    classes 11.5e-6 1/K, stainless A2 / A4 16e-6 1/K; typical values [8, 9]). `info["bolts"]["thermal_elongation_mm"]`
    = g_th per bolt and case. The bolt force of a load case with a temperature change includes the thermal change.
    The preload case has no temperature change.
13. Acceleration loads (gravity) in `static`: the bolt masses (shank, head, nut, washers) get the inertia load. The
    reactions then carry the total weight. The equilibrium residual subtracts these loads on the extra unknowns.
14. A free body in `modal` whose modes fail the residual check is solved again with the shift x 100 (at most twice,
    `info["shift_retries"]`): heavy masses on rigid faces make the factor of K + s M near singular on the rigid motions,
    and the accuracy of the elastic modes falls with the shift s (measured on the free bolted plates: relative residual
    1.6e-5 at s = 1e-6 min K_ii / M_ii, 7e-10 at 1e-4).

### Checks
- The head and the nut face are the same selection, or their centroids are the same point: error.
- A node in two rigid bodies, or a node of a rigid face that is also held by a support: error.
- An analysis type without the constraint elimination (`fatigue`, the frame and heat types): error.
- Dynamics: a modal basis with other bolts than the response analysis, a temperature change in a time integration with
  bolts, a base state with other bolts: error. A total axial force below zero: warning.
- A connection among the supports of an analysis: error. `add_support` does not accept the kind `bolt` and
  `add_connection` accepts only connection kinds.
- A tapped joint with a washer under the nut: error. A fitting size that is not in the tables: error (set `fittings`
  false).
- A prestress (`buckling`, prestressed `modal`) whose base state has other bolts than the analysis: error.
- The reduced mass or K_G has an entry outside the pattern of T^T K T: error (`ConstraintError`).
- Two preloaded bolts that name different preload cases, or a preload case with the name of a load case: error.
- C is not symmetric or not negative definite (a bolt is the only connection of a part): error.
- The equilibrium check includes the bolt forces. The preload case is judged on the scale sum F_V.

### Validation
- `tests/test_fe_bolt.py::test_the_bolt_element_is_the_exact_timoshenko_beam`: EA/L, GJ/L, cantilever deflection to 1e-12, rigid motions.
- `tests/test_fe_bolt.py::test_the_preload_by_unit_states_equals_the_dense_gap_formulation`: equal to the gap DOF
  formulation of CalculiX to 1e-10; N = F_V to 1e-10.
- `tests/test_fe_bolt.py::test_two_plates_preload_and_external_tension`: two bonded plates, M10 8.8, F_V = 10 kN:
  N = F_V and the clamp force = F_V to 1e-9; under F_A = 4 kN 0 < Phi < 1 and the clamp force F_V - (1 - Phi) F_A to 1e-9.
- `tests/test_fe_bolt.py::test_transverse_load_gives_bolt_shear_and_bending`, `test_the_worker_files_keep_the_constraints`.
- `tests/test_fe_bolt_eigen.py::test_the_bolt_beam_mass_is_the_real_shank`: rigid translation rho A_m L, rotation about the
  axis rho J_m L, K_G energy of a rigid rotation N L theta^2, to 1e-12.
- `tests/test_fe_bolt_eigen.py::test_modal_with_a_bolt_equals_the_dense_reduced_pencil`: two plates, M10: the reduced K and M
  equal the explicit dense T^T K T, T^T M T to 1e-12; 8 frequencies equal scipy `eigh` of the same pencil to 1e-8;
  Gamma and the total mass equal phi^T M r, r^T M r of the dense reduction to 1e-8.
- `tests/test_fe_bolt_eigen.py::test_free_bolted_assembly_total_mass_and_rigid_modes`: total mass = mesh mass + rho A_s L
  + head + nut to 1e-12, 6 rigid modes.
- `tests/test_fe_bolt_connections.py::test_the_fitting_masses_are_the_iso_dimensions`: head, nut, washer and socket head
  mass and CG against the shoelace area of the hexagon and the ISO dimensions, to 1e-12.
- `tests/test_fe_bolt_connections.py::test_the_rigid_mass_block_is_a_rigid_body`: translation m, rotation J + m r^2.
- `tests/test_fe_bolt_connections.py::test_free_body_mass_is_mesh_shank_head_nut_and_washers`: M10 with two washers:
  the bolt mass = the hand sum, the modal total mass = mesh + bolt to 1e-12.
- `tests/test_fe_bolt_connections.py::test_static_gravity_carries_the_weight_of_the_bolt`: the sum of the reactions under
  1 g and under a side acceleration = the total mass with the bolt to 1e-9; equilibrium below 1e-9.
- `tests/test_fe_bolt_connections.py::test_a_bolt_that_expands_with_its_plates_keeps_its_force`: steel plates and the
  M10 8.8 (alpha 11.5e-6), +100 K, supports that allow the free expansion: g_th = alpha L dT to 1e-12, the bolt
  force change 1e-10 N (k g_th = 8.1 kN), von Mises 2e-11 MPa, equilibrium 1e-13.
- `tests/test_fe_bolt_connections.py::test_aluminium_plates_and_a_steel_bolt_change_the_preload_like_vdi_2230`: AlMg3
  plates (alpha 23e-6), +80 K: the bolt force change = -(alpha_S - alpha_P) L dT / (delta_S + delta_P) of VDI 2230
  5.4.2.3 [1] with delta_S + delta_P = -g / F_V of the same model, to 1e-14 (5678 N; delta_P / delta_S = 0.15 here).
  The VDI cone value of delta_P is not compared: the plates 40 x 40 x 20 with a 20 x 20 face are not a VDI geometry.
- `tests/test_fe_bolt_connections.py::test_an_old_file_with_the_bolt_among_the_supports_is_moved_to_the_connections`,
  `test_add_connection_graph_cache_key_and_the_refusals`, `test_a_bolt_put_among_the_supports_by_code_is_refused`.
- `tests/test_fe_bolt_eigen.py::test_prestress_with_and_without_the_preload`: include_preload 0 with a zero load case
  gives the plain modal analysis bit for bit; with the preload the frequencies change slightly (below 1 %), N = F_V.
- `tests/test_fe_bolt_eigen.py::test_bolted_column_buckles_like_the_bonded_one_and_the_dense_reference`: column
  20 x 10 x 200 of two bonded parts with an M8 across it: lambda within 3 % of the same column without the bolt
  (measured +1.6 %, the rigid faces), the preload changes lambda by -0.16 %; the reduced K_G of the load and of the
  preload equal the dense reduction to 1e-12, lambda equals the dense pencil to 1e-8.
- `tests/test_fe_bolt_eigen.py::test_model_check_passes_on_the_bolted_assembly`: see `model_check`.
- `tests/test_fe_bolt_dynamics.py`: the response analyses and the time integrations with the bolt (modal = direct,
  quasi-static limit = static bolt force, random PSD = harmonic transfer, SRS = hand combination, preload only = at
  rest, step load settles to the static force, explicit = implicit); numbers in `analyses.md` (entries `harmonic`,
  `random_vibration`, `response_spectrum`, `transient`, `explicit_dynamics`).
- `tests/test_fe_bolt_eigen.py::test_the_response_analyses_and_the_time_integrations_take_the_bolts`: the five types
  build the constraint arrays; `fatigue` refuses.
- FEA Studio measurements of the same model against CalculiX (U1 beam, on the same mesh): axial force to 0.0011 %,
  shear and bending to 0.12 %. These are local notes, not a publication.

### Sources
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015.
2. FEA Studio project notes (`CLAUDE.md`, F13 step 1b part 2: bolts and welds on the linear path; `fea_core/joints/own.py`); not a publication.
3. ISO 898-1:2013 Mechanical properties of fasteners made of carbon steel and alloy steel - Part 1: Bolts, screws and studs.
4. ISO 4014:2022 / ISO 4017:2022 Fasteners - Hexagon head bolts / screws - Product grades A and B (dimensions s, k).
5. ISO 4762:2004 Hexagon socket head cap screws (dimensions dk, k, s; socket depth t_min = 0.5 d).
6. ISO 4032:2012 Hexagon regular nuts (style 1) - Product grades A and B (dimension m).
7. ISO 7089:2000 Plain washers - Normal series - Product grade A (dimensions d1, d2, h).
8. EN 1993-1-1:2005 Eurocode 3 - Design of steel structures - Part 1-1, 3.2.6: alpha = 12e-6 1/K for structural steel
   (the class table of FEAB uses the typical 11.5e-6 1/K of quenched and tempered bolt steel). (not verified)
9. EN 1993-1-4:2006 Eurocode 3 - Part 1-4: Stainless steels, table 2.3: alpha = 16e-6 1/K for austenitic grades
   1.4301 / 1.4401 (20 ... 100 degC). (not verified)

## bolt_assessment

### Purpose
The session command `assess_bolts(analysis, cases, per_bolt, preload_meaning, pairs, **overrides)` assesses every FE bolt of a solved static
analysis with the calculator `bolt_joint` (VDI 2230 Part 1, optional EN 1993-1-8). The bolt feature gives the bolt data.
The mesh gives the joint geometry. The FE results give the loads of each case.

### Method
- The joint plane is the interface between two consecutive clamped parts along the bolt axis. The axis e goes from the
  head point to the nut point.
- Force through the plane on the head-side part: F_t = F_bolt + F_int.
  F_bolt = sum (F_int,all - F_ext) over the nodes of the head bearing face (the force of the bolt on the face).
  F_int = sum of the nodal forces of the elements of the head-side part at the interface nodes of the bolt cell.
- Loads of the calculator: F_A = F_t . e, F_SA = F_bolt . e (equal to `F_axial` of the FE bolt),
  F_PA = F_A - F_SA, F_Q = |F_t - (F_t . e) e| (largest over the planes), M_b = `M_bending` of the FE beam.
- Load factor: Phi_FE = F_SA / F_A. The calculator gets n_FE = Phi_FE / Phi_K, with Phi_K of VDI 2230 [1].
  Thus its F_SA = n_FE Phi_K F_A and F_PA are the FE values. F_S,max = F_M,max + F_SA [1].
- Preload (`preload_meaning`): the FE bolt carries F_V in the preload case. Default "after_settlement": F_V is the
  smallest preload after the embedding loss F_Z. Thus F_M,min = F_V + F_Z and F_M,max = alpha_A F_M,min (the VDI 2230
  chain R1 / R2 [1]). "assembly_max": F_M,max = F_V, F_M,min = F_V / alpha_A. "assembly_mean": F_V is the mean
  (F_M,max + F_M,min) / 2, so F_M,max = 2 alpha_A F_V / (1 + alpha_A). Overrides `preload` / `preload_value` replace
  the rule. Without an FE preload the calculator uses F_M,zul.
- Information line per case: Phi_FE, Phi_K (n = 1), n_FE and, with a given n, Phi_n = n Phi_K.
- Fatigue: without `pairs` the fatigue row of each case uses the range case - zero (the row `fatigue` of the
  calculator, or `fe_fatigue`). With `pairs` = [[case_a, case_b, cycles]] (case_b "" = zero): sigma_a = |F_SA(a) -
  F_SA(b)| / (2 A_s) per pair, and the Miner sum D = sum n / N(S_D sigma_a) on the S-N curve of the bolt: sigma_ASV =
  0.85 (150 / d + 45) at N_D = 2e6, slope k = 3 above sigma_ASV and k2 = 5 below (VDI 2230 R9 [1], Haibach). Row
  `fatigue_pairs`: D <= 1.

### Why this option
- The VDI calculator needs the external axial load F_A of the joint. The FE bolt gives only the bolt part F_SA.
  The force through the joint plane gives F_A from the same results, without a second analysis.
- FEA Studio [2] uses the same mapping (`fea_core/joints/evaluate.step_forces`, `assess.bolt_case_forces`). FEAB ports it.
- With n_FE the rows of the calculator use the FE split of F_A. The FE includes the real load introduction, the stiffness
  of the parts and the position of the load. The VDI table of n gives only an estimate of this.
- An alternative is the VDI split with a given n. The command does this when `n`, `load_introduction_table` or
  `load_introduction` 'classic' is given. Then the FE values are only reported.
- Preload after settlement (owner decision): the FE model carries the preload that remains in service. In VDI 2230 this
  is F_V = F_M - F_Z, and its smallest value comes from F_M,min. The rows of the calculator need F_M,min (clamp force)
  and F_M,max (working stress), so FEAB adds F_Z and applies alpha_A. The other meanings are for a model whose F_V is
  the tightening force.
- Pairs of cases: a bolt that cycles between two load states (for example "operation" and "standstill") has the range
  between the two states, not the range of each state against zero. The FE results are linear, so the difference of
  two cases is the change of the bolt force between them.

### Internal procedure
1. The command solves the analysis when necessary. It builds the discrete model again (the loads F_ext of the cases).
2. Bolt data from the feature: d, pitch, class, head type, connection, shank, preload F_V.
3. Clamped layers: 4 lines parallel to the axis at the mean radius of the head face nodes (the middle of the annulus
   for a face with a hole). 200 samples per line, the part of each sample by a point location in the corner
   tetrahedra, the boundaries by bisection to 1e-9 L. All lines must cross the same parts. Thickness = the mean of
   the lines. E and alpha come from the material of the part. A tapped joint: the last part is the threaded part (E_M),
   not a layer.
4. d_W and d_h: when no node of the bearing face is nearer to the axis than 0.4 d, the face is an annulus:
   d_h = 2 r_min, d_W = sqrt(4 A / pi + d_h^2). Otherwise the ISO tables of the calculator (the origin says which).
5. Bolt cell: the interface nodes of a part pair go to the nearest bolt axis that crosses this pair. A node at the
   same distance from k axes counts 1/k in each cell (the same cells as `bolt_clamp`).
6. Every case is assessed alone. The load cases are the change under the load. The state of the joint is the
   preload case + the load case. In the preload case F_A = 0 and F_SA = F_axial - F_V = 0.
7. |F_A| <= 1e-6 x scale (scale = max(F_V, |F_axial|, sum |F_bolt|, 1 N)) is F_A = 0. When then
   |F_SA| > 1e-4 x scale (temperature, bending, prying), the rows `fe_working_stress`, `fe_fatigue` (on / off cycles,
   F_SA / (2 A_s)) and `fe_clamp_force` (F_Kerf + F_PA + F_Z <= F_M,min) use the FE values and count.
8. No joint plane (only the override `layers`): F_A is not known. The calculator gets F_A = 0. The rows `clamp_force`
   and `slip` are informative. The rows `fe_working_stress` and `fe_fatigue` count.
9. n_FE outside 0 ... 1 is used as it is, with a warning.
10. Preload: the calculator input is loaded once to get F_Z (it does not depend on the preload). Then `preload_value` =
    F_M,max of the rule and the input is loaded again. The result has `preload` per bolt (meaning, F_V, F_Z, alpha_A,
    F_M,max, F_M,min, rule) and `preload_meaning`, `preload_rule` at the top.
11. Pairs: after the cases, per bolt. F_SA of a case = the FE value (with a given n: the calculator value n Phi_K F_A).
    Output `fatigue_pairs`: per pair dF_SA, sigma_a, S_D sigma_a, N and n / N; D and the row. The bolt utilization is
    the largest of the cases and of the row `fatigue_pairs`. The table bolt x case gets the line "fatigue pairs".
12. Output: per bolt the input, the origin of each value, the geometry (segments, planes, faces); per case the FE values,
    the calculator result (rows, utilization, warnings, self-checks) and F_S,max = F_M,max + F_SA; the table bolt x case
    with the governing row.
13. Overrides: any field of `bolt_joint` except F_A, F_Q and M_b. `per_bolt` = {bolt name: fields}.

### Checks
- An analysis that is not static, without FE bolt results, an unknown case, an unknown bolt in `per_bolt`, an unknown
  field or F_A, F_Q, M_b in the overrides: error.
- Lines along the axis that cross different parts, or no part along the axis: error that asks for the override `layers`.
- Self-checks added to those of the calculator: F_bolt . e = F_axial of the FE (1e-6 x scale); F_A of the preload case
  through the plane = 0 (1e-6 x scale); the working stress of the calculator = the FE route (1e-9); F_M,min of the
  calculator = the preload rule (1e-9 x F_M,max).
- An unknown `preload_meaning`; a pair that is not [case_a, case_b, cycles], with a case that is unknown or not
  assessed, without case_a, or with cycles <= 0: error.
- Warnings: the sum of the layers differs from the FE grip by more than 1 %; a gap along the axis; no FE preload;
  `preload` / `preload_value` given as overrides (the FE preload is then not used for F_M).
- The pair fatigue row counts only for steel bolts of ISO 898-1 (sigma_ASV). It uses the limit sigma_ASV of a thread
  rolled before the heat treatment also for `rolled` "after", and the axial force only (no bending, as the VDI fatigue
  row).

### Validation
- `tests/test_bolt_assessment.py`: two bonded steel plates 40 x 40 x 10, M10 8.8, F_V = 10 kN, F_A = 4 kN, F_Q = 500 N
  on the top face. F_A through the plane = 4 kN and F_Q = 500 N to 1e-9; the calculator F_SA, F_PA = the FE values to
  1e-9; F_S,max = F_M,max + F_SA(FE) to 1e-12; the working stress equals the hand calculation of VDI 2230 R8 to 1e-12.
  Measured: Phi_FE = 0.0102, Phi_K = 0.176, n_FE = 0.058 (the load acts on the whole top face, far from the bolt).
- Preload after settlement: F_Z = 3213 N, F_M,min = F_V + F_Z = 13 213 N, F_M,max = 1.6 F_M,min = 21 142 N (to 1e-12).
  "assembly_max" gives F_M,max = F_V; "assembly_mean" gives (F_M,max + F_M,min) / 2 = F_V; `alpha_A` = 1.4 changes
  F_M,max only; a given `preload_value` is kept.
- The preload case: F_axial = F_V, F_A = 0, F_S,max = F_M,max. A given n gives the VDI split F_SA = n Phi_K F_A.
- Pairs (Tension - zero, 1e5 cycles; Tension - preload case, 3e6 cycles; S_D = 40 so that the range reaches the
  curve): D = the hand sum n / (N_D (sigma_ASV / S_D sigma_a)^5) to 1e-12 (measured D = 0.0025); unknown cases and
  cycles <= 0 are refused.
- A temperature case (bolt alpha 2.4e-5 1/K, steel plates, +50 K): F_A = 0, the bolt force falls, F_PA = -F_SA to 1e-9,
  the row `fe_clamp_force` counts.
- Error messages for the wrong inputs; the command is in `Session.commands()` (MCP tool).

### Sources
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015. Load factor Phi_n = n Phi_K, F_SA = Phi_n F_A, F_PA = (1 - Phi_n) F_A, F_S,max; R1 / R2 (F_M,min = F_Kerf + F_PA + F_Z + dF_Vth, F_M,max = alpha_A F_M,min), R9 (sigma_ASV, S-N curve of the bolt).
2. FEA Studio (local reference implementation): `fea_core/joints/evaluate.py` (`step_forces`), `fea_core/joints/assess.py` (`bolt_case_forces`, `case_forces`); not a publication.

## bolt_clamp

### Purpose
The clamp force F_K of an FE bolt joint: the compressive normal force that the clamped parts transmit through the
joint plane near the bolt. FEAB gives it in the static analysis and as a dynamic response (harmonic, random vibration,
response spectrum, transient, explicit dynamics). It checks separation (F_K below zero) and a required clamp force
(sealing, slip). It also gives an opening indicator of the bonded interface.

### Method
- Joint plane: the interface between two consecutive clamped parts along the bolt axis. FEAB finds the parts with the
  same lines parallel to the axis as `bolt_assessment`.
- Bolt cell: the interface nodes of this part pair that are nearest to the axis of this bolt (only bolts that cross the
  same part pair compete). A node at the same distance from k axes counts 1/k in each cell. One bolt takes the whole
  interface of the pair.
- The clamp force: F_K = -e . sum s_i (K_u u)_i over the cell nodes i. K_u u are the nodal forces of the elements of
  the head-side part ("upper"): the force of the nut-side part on it. e is the axis from the head to the nut, s_i the
  share of the node. F_K > 0 is compression. The part normal to e is the interface shear F_Q,int.
- Equilibrium of the head-side part: N = F_A + F_K (N = bolt axial force). Thus F_A = dN - dF_K is the axial working
  load of the case through the plane, and Phi_FE = dN / F_A.
- VDI 2230 estimate of the residual clamp force: F_K,VDI = F_V - (1 - Phi) F_A [1], with Phi = Phi_FE, and also with a
  given Phi (bolt field `clamp_phi`, for example Phi_n of `bolt_joint`). The report gives both and the difference to the
  FE value.
- Required clamp force: F_K,req = max(`clamp_min`, `slip_F_Q` / (`mu_T` `q_F`)) [1] (F_KQ = F_Q / (q_F mu_T)).
- Opening indicator (statics): sigma_nn = n . S n of the nodal stresses on the interface faces of the cell (n = outward
  normal of the head-side part), integrated with the 6-point rule of the tri6 face: the area with sigma_nn > 0 and the
  tensile force int max(sigma_nn, 0) dA.
- Dynamics: F_K = w . u is linear in the displacements, with w = K_u z and z = -e s_i on the cell nodes. It is the 9th
  component `F_clamp` of the bolt section forces and superposes like them: harmonic complex amplitude, random PSD and
  RMS, SRS combined peak, transient total history.
- Separation check: F_K,static - k x amplitude >= F_K,req. k = `k_peak` (default 1) for harmonic (largest amplitude) and
  response spectrum (peak), k = `k_random` (default 3) for random vibration (RMS = 1 sigma). The transient checks the
  minimum of the total history. F_K,static comes from the linked static analysis (`base_state`: preload case + `base_case`)
  or is F_V.

### Why this option
- The bolted joint of a satellite structure must stay closed under the launch loads. VDI 2230 gives the residual clamp
  force from F_V, F_A and Phi [1]. The FE model gives F_A and the split of it without a second model.
- The nodal forces of the head-side elements give the transmitted force exactly (it is the equilibrium of the FE
  model). The integral of the nodal stresses does not: the stresses are averages over the elements at a node
  (measured 1.5 ... 2.4 % from the exact force). The stress integral is used only for the opening indicator.
- The cell by the nearest axis is the cell of `bolt_assessment` (FEA Studio mapping [2]); the two commands give the
  same force through the plane. The equal split of the boundary nodes makes two equal bolts give equal cells.
- A linear functional of u keeps the dynamic machinery: the same modal superposition, static correction and mode
  combination as the other bolt section forces. No new solve is needed.
- k is a setting of the bolt: a 3 sigma random check is the usual choice in launch analyses, a project can ask for
  another level.

### Internal procedure
1. Discretization (`feab/discrete`, types static and the response / time-integration types): for every bolt the
   joint planes along the axis (`bolt_assessment.clamped_parts`), the cell nodes and their shares, the upper elements
   that touch the cell nodes, and the interface faces (faces of the upper elements with three corners on the interface
   and the same corners in a lower element, oriented outward of the upper part, centroid in the cell). Arrays
   `clamp_*` of the discrete model; `info.constraints.clamp.interfaces` = per plane: parts, position s, nodes, faces,
   area, `dynamic` (the plane nearest to the head).
2. Statics (`static`): the resultant of every plane from the internal forces of the upper elements for
   each case (thermal strain included). `forces[bolt][case].F_clamp` = F_K of the case alone (dynamic plane).
   `info.bolts.clamp[bolt]` = F_K,req and per plane and state (preload case + load case): F_K, F_K_case, F_Q_interface,
   F_axial_state, F_A, Phi_FE, F_K_VDI, F_K_FE_minus_VDI, the given-Phi estimate, the opening indicator and the margin
   F_K - F_K,req; per plane `preload_F_K` and `preload_F_A`.
3. Dynamics (`_space.Space.clamp_weights`): w = K_u z of the upper elements per bolt (sparse, mesh DOFs), then
   W_red = w T on the reduced unknowns. `bolt_components` adds W_red X (and w c for the totals of the time
   integrations).
4. Peaks (`bolt_dynamics.peaks`): harmonic `F_clamp_amplitude`, `F_clamp_at_Hz`; random `F_clamp_rms`, `F_clamp_3sigma`,
   `F_clamp_k_sigma`; spectrum `F_clamp_peak`; all with `static_F_clamp`, `k`, `F_clamp_min`, `F_clamp_max`, `F_K_req`,
   `clamp_margin`. Transient: `F_clamp_min`, its time, `F_clamp_max`, `F_clamp_start`, `F_clamp_final`.
5. Exposure: the static summary (`info.bolts.clamp`), the summaries of the response and time-integration analyses
   (`bolts`), the command `bolt_curves` (component `F_clamp`).

### Checks
- F_K < 0 in a static state, or F_K,static - k x amplitude < 0: warning "the joint separates". The bonded interface
  holds the parts together, so the linear results are not valid there.
- 0 <= F_K < F_K,req: warning with the required value ("slip" when the slip requirement governs).
- Opening: tensile force over the cell above 1 % of the compressive force: warning with the area fraction. Bonded
  contact cannot open; the real joint opens there. In the preload state this is usually outside the pressure cone, and
  the bonded parts are then stiffer than the real joint (Phi_FE is too small).
- No joint plane (the lines along the axis cross different parts, or only one part): no clamp force for the bolt, a
  warning in `info.constraints.clamp.warnings`; `F_clamp` = 0 and no clamp entries in the peaks.
- `slip_F_Q` without `mu_T` > 0: error of the bolt feature.

### Validation
`tests/test_fe_bolt_clamp.py`, the two bonded steel plates 40 x 40 x 10 of `test_fe_bolt.py`, M10 8.8, F_V = 10 kN:
- Static, F_A = 4 kN on the top face: F_K of the case = the internal force of the P1 elements at the interface
  (independent reference) to 1e-16; preload alone F_K = F_V to 1e-14; N = F_A + F_K to 1e-12; F_A through the plane =
  4000 N to 1e-9; Phi_FE = 0.0102; F_K = 6040.9 N = F_V - (1 - Phi_FE) F_A (difference 1e-10 N). The integral of
  sigma_nn: 2.4 % from F_K (preload 1.5 %). Tension over 41 % of the interface (preload alone 18 %).
- Requirements: `clamp_min` = 7 kN gives a negative margin and a warning; slip 1 kN / 0.1 gives F_K,req = 10 kN;
  F_A = 2 MN gives F_K < 0 and the separation warning.
- Two bolts on one interface: the sum of the preload clamp forces = 2 F_V to 1e-9, each F_V to 1.6e-4 (the box mesh is
  not mirror symmetric), the cells cover the interface area.
- Linearity: `Space.bolt_components` of the direct static solution = the static F_clamp to 1e-8.
- Harmonic at 0.5 Hz (f1 = 20.7 kHz): |F_clamp| = |static F_clamp| of "Pull" 1 kN (989.6 N) to 1e-10, "Side" 500 N
  (0.14 N) to 1e-8.
- Random: F_clamp_rms = sqrt(int PSD df) of the PSD array (147.0 N) to 1e-12; F_clamp_k_sigma = 3 RMS.
- Response spectrum: F_clamp_peak = the combined array value; k_peak = 2 and clamp_min = F_V give the required-clamp
  warning.
- Transient: preload only, F_clamp = F_V at every step to 8e-15; the damped step load settles to F_V + static F_clamp
  to 1.4e-7.

### Sources
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015. Residual clamp load F_KR = F_V - F_PA with F_PA = (1 - Phi_n) F_A; minimum clamp load against slip F_KQ = F_Q,max / (q_F mu_T,min). The numbers of the equations and steps are not verified. (not verified)
2. FEA Studio (local reference implementation): `fea_core/joints/evaluate.py` (`step_forces`: force through the joint plane, bolt cell by the nearest axis); not a publication.
3. NASA-STD-5020B (2021) Requirements for Threaded Fastening Systems in Spaceflight Hardware: separation (gapping) of preloaded joints under the limit loads as a design check. (not verified)

## bolt_ecss

### Purpose
Margins of safety of the bolted joints of a spacecraft in the form of ECSS-E-HB-32-23: separation (gapping) of the
clamped parts, bolt yield and ultimate, and slip, per FE bolt and load case (session command `bolt_margins`).

### Method
- Forces per case from the FE split of [bolt_assessment](#bolt_assessment): F_SA (bolt force increment), F_PA = F_A - F_SA
  (unloading of the clamped parts), F_Q (transverse force through the joint plane), M_b (bending of the bolt).
- Preload: the FE preload F_V is nominal; F_V,max = (1 + Gamma) F_V, F_V,min = (1 - Gamma) F_V - F_Z - dF_th (Gamma the
  scatter of the tightening method, F_Z the embedding loss of VDI 2230 unless given, dF_th a thermal loss).
- Kd = KM KP KQ. MoS_sep = F_V,min / (FOS_sep Kd F_PA) - 1 (F_PA > 0); MoS_y = 1 / sqrt((sigma / Rp0.2)^2 + 3 (tau / Rp0.2)^2) - 1
  with sigma = (F_V,max + FOSY Kd F_SA+) / A_s + FOSY Kd |M_b| / W_s and tau = FOSY Kd F_Q / A_s; MoS_u the same with Rm and
  FOSU; W_s = pi d_s^3 / 32, d_s = sqrt(4 A_s / pi); MoS_slip = mu q_F (F_V,min - Kd F_PA+) / (FOS_slip Kd F_Q) - 1 (mu > 0).
  The preload is not multiplied by the factors (it is not an external load).
- tau = 0 only when friction carries F_Q (mu given and MoS_slip >= 0). Without a friction coefficient, or when the joint slips,
  the bolt carries the whole F_Q (`F_Q_carried_by`), with the thread in the shear plane.

### Why this option
- The linear FE gives the force split of the joint (the load factor Phi from the stiffness of the real parts); the margins
  of the handbook then need only the preload range and the factors, which are project data (inputs).
- The separation itself (the nonlinear opening) is modelled by `nonlinear_static` with contact and preloaded bolts
  ([analyses: nonlinear_static](analyses.md#nonlinear_static)); the margin here is the design check of the linear
  analysis.

### Internal procedure
- `feab/post/bolt_ecss.py` (numerics), the session command `bolt_margins` runs `bolt_assessment.assess` for the forces and
  takes d, class and A_s of every bolt from its beam (`info["constraints"]["beams"]`), Rp0.2 and Rm of ISO 898-1 / 3506-1.
- Forces below 1e-6 F_V count as zero (round-off of the preload case).
- Defaults (to be replaced by the values of the project): scatter 0.25, FOSY 1.1, FOSU 1.25, FOS_sep 1.2, FOS_slip 1.1.

### Checks
- A bolt without preload, F_V,min <= 0, a factor below 1, scatter outside 0 ... 1: `CommandError`.

### Validation
- `tests/test_bolt_assessment.py::test_ecss_bolt_margins_by_hand`: two plates with M10 8.8, F_V 10 kN, F_A 4 kN, F_Q 500 N:
  the four margins by hand from the FE forces to 1e-12; the preload case has no separation and no slip margin.
- `test_a_bolt_without_friction_carries_the_transverse_force`: M8 8.8 with 20 kN across: negative without friction.

### Sources
1. ECSS-E-HB-32-23A: Space engineering - Threaded fasteners handbook. ESA-ESTEC, 2010. (not verified)
2. VDI 2230 Part 1: Systematic calculation of highly stressed bolted joints. VDI, 2015 (embedding loss F_Z).
3. NASA-STD-5020B: Requirements for threaded fastening systems in spaceflight hardware. NASA, 2021. (not verified)

## tied

### Purpose
Glue two parts that are meshed apart, with meshes that do not match on the interface (connection `tied`): a unit on a
panel, an insert in a sandwich, a bracket on a frame, parts meshed one by one. The counterpart of the Nastran glue
(BSURF / BGSET) and the Abaqus *TIE.

### Method
Every node of the slave faces is projected onto the master tri6 faces (`feab/kernel/surface.py`: nearest point by
Gauss-Newton on the curved face); within the search distance `tolerance` (0 = half of the mean master edge) its
displacement follows the master face there: u_s = sum N_i(r, s) u_i, one constraint equation per component, eliminated
like the rigid faces (u = T w + c, `feab/kernel/constraints.py`). A gap within the tolerance is bridged rigidly (no
initial stress); nodes of both faces are skipped (already joined), as are slave DOFs held by a support or tied by another
feature (a note in the warnings).

### Why this option
- Node-to-surface equations need no new unknowns and keep K symmetric positive definite (the same elimination as the
  rigid faces and the FE bolts); every structural analysis with constraint equations takes them, and the CalculiX deck of
  nonlinear_static writes them as *EQUATION.
- The tie holds a linear displacement field exactly, but its force transfer is not variationally consistent (it is not
  a mortar method), so on non-matching meshes the patch test is passed only in the limit: the stiffness error of a
  uniaxial bar falls like 1 / n with the mesh, the stress disturbance stays at the interface nodes (measured below).
  A mortar tie with tri6 faces needs dual shape functions (the corner integrals of tri6 vanish); not done.
- The finer mesh belongs on the slave side: the coarse master face then carries the fine one (the error is about 4 x
  smaller than the other way round).

### Internal procedure
- `feab_plugins/tied.py`; the warnings of skipped nodes through `Context.note`.
- A master node that is itself tied (a chain of ties) is refused by the elimination (a dependent master).

### Checks
- The same selection twice: `SchemaError`; no slave node within the tolerance, or every slave node shared with the
  master: `DiscretizationError`.

### Validation
- `tests/test_tied.py::test_matching_meshes_tied_are_exact`: matching meshes tied, uniform stress to 1e-9.
- `test_non_matching_interface_converges_and_stays_local`: interface 2 x 2 against 3 x 3 elements, refined together: the
  stiffness error of the bar 0.24 %, 0.12 %, 0.08 %; with the coarse slave about 4 x larger; the stress 2.5 mm away from
  the interface uniform to 1.5 % (locally at the interface +-10 %).
- `test_glued_cantilever_bends_like_one_piece`: tip deflection and the first frequency within 2 % of the one-piece
  cantilever.
- `test_far_nodes_are_not_tied_and_refusals`: a 4 mm gap beyond the search distance refused, bridged with a larger one.
- `test_tied_interface_in_calculix_equals_the_own_static`: the same model in the CalculiX deck (*EQUATION) to 2e-6.

### Sources
1. MSC Nastran Quick Reference Guide: BSURF, BGSET, BCTABLE (glued contact). (not verified)
2. T. A. Laursen: Computational Contact and Impact Mechanics. Springer, 2002 (node-to-segment and mortar coupling, the
   patch test).
3. B. I. Wohlmuth: A mortar finite element method using dual spaces for the Lagrange multiplier. SIAM J. Numer. Anal. 38
   (2000) 989-1012.

## weld

### Purpose
The FE weld gives the stresses in the throat of a weld in a solid model. The weld is a line with a throat thickness a.
There is no weld body and no weld mesh. The session command `assess_welds(analysis, cases, pairs)` assesses each weld of a
solved static analysis by segments: line forces, throat stresses, the checks of EN 1993-1-8 and an optional fatigue
check.

### Method
- The welded parts are A (the attached part, for example the web) and B (the base part, for example the flange). They
  are meshed conforming: they share the nodes of their contact face.
- Open weld root (`open_root`, default true): the contact stays bonded only in a strip along each weld line. The
  width of the strip is `width`, else the leg z = sqrt 2 a of a fillet weld. A butt weld without `width` bonds the
  full contact. The other nodes of the contact get copies for the elements of part A, so A and B do not share them.
  Thus the load goes from A into B only through the weld strips.
- Strip rule (`weld_assessment.ROOT_RULE`): a contact face is bonded when its centroid is within the strip width of a
  weld line of the part pair (round ends), or when a side of the face is on the line. The nodes of the bonded faces
  stay shared, also the nodes on the edge of the strip (the root line). All the other nodes of the contact get a copy:
  also the nodes on the perimeter of the contact and beyond the ends of the strips. A node that a third part also
  uses keeps its connection (no copy).
- Bonded root (`open_root` false): the contact stays bonded over its full area (the model before the open root).
- Root contact (`root_contact`, default true; only in the CalculiX analysis `nonlinear_static`): the open root gets a
  surface-to-surface penalty contact pair, the same as the connection `contact` (pressure p = K x overclosure, K =
  `root_stiffness`, 0 = 10 x the smallest E per mm; Coulomb friction `root_mu`, 0 = frictionless). Slave = the faces of
  the elements of A on the open root (the copies), master = the faces of B on them. One pair per part pair (named
  `Root A - B`). Thus the open root faces cannot pass through each other in compression and open freely in tension.
  The linear analyses (static, modal, fatigue, ...) have no contact: there the open root faces may pass through each
  other, and the strips carry all of the compression. `root_contact` false keeps this behaviour also in
  `nonlinear_static`.
- The connection `contact` with `parts` (A, B) opens a contact face with the same node copy, for the elements of part B
  ([analyses: nonlinear_static](analyses.md#nonlinear_static)). A weld and a contact on the same part pair are refused.
- A weld line lies on the edge of the contact face. Give it as a polyline (`lines`), or as the common edge of two face
  selections (`edges`, for example the side face of the web and the top face of the flange).
- Weld cell: each node of the contact goes to the nearest weld line of all the welds of the same part pair. When two
  lines are at the same distance, they share the node equally. With the open root the contact is only the strips.
  With the bonded root the option `width` keeps only the nodes within this distance of the line.
- Force of the weld: the internal nodal forces of the elements of part A at the cell nodes (the force of B on A),
  summed per segment of the line (`segments`, default 10 per line). This is the method of the bolt assessment
  (entry `bolt_assessment`) and of FEA Studio [3].
- Weld axes per segment: e along the line, n = the normal of the contact out of A into B, o = the direction in the
  contact plane, perpendicular to the line, from the inner part of the contact to the line (the side of a fillet weld).
  Line forces: f_n = F . n / L_s, f_o = F . o / L_s, f_l = F . e / L_s [N/mm].
- Fillet weld (equal legs, throat at 45 deg): sigma_perp = (f_n + f_o) / (sqrt 2 a), tau_perp = (f_n - f_o) /
  (sqrt 2 a), tau_par = f_l / a. This is `feab.analytic.welds.throat` with x = n and the weld on the side o.
  A double fillet weld is two lines (one on each side).
- Butt weld (full penetration, a = the thickness of the joint): sigma_perp = f_n / a, tau_perp = f_o / a,
  tau_par = f_l / a.
- Checks per segment: fillet weld: sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) <= f_u / (beta_w gamma_M2) and
  sigma_perp <= 0.9 f_u / gamma_M2 (EN 1993-1-8 4.5.3.2 [1], beta_w of table 4.1). Butt weld: the same equivalent
  stress <= f_y / gamma_M0 (4.7.1: the resistance of the weaker part). f_u and f_y: the fields `fu` and `fy`, else the
  lower Rm and Re of the two parts. A weaker filler (`filler`) decreases f_u (4.2).
- Fatigue (field `fatigue`): the stresses of each assessed case are the stress range. Delta sigma_w =
  sqrt(sigma_perp^2 + tau_perp^2), Delta tau_w = |tau_par|, multiplied by the fractions of the spectrum. Miner sum
  D_sigma + D_tau on the FAT curves of EN 1993-1-9 or IIW [2], or the IIW constant amplitude check of eq. (4.2). These
  are the functions of the calculator `weld` (`feab.analytic.welds`).
- Fatigue from pairs of cases (`fatigue.pairs`, or the argument `pairs` of `assess_welds`, which replaces them):
  [[case_a, case_b, cycles]], case_b "" = zero. Per segment and pair the range is the difference of the throat
  stresses (d sigma_perp, d tau_perp, d tau_par) of the two cases. Then the same Miner sum over the pairs (IIW constant
  amplitude: one pair, eq. (4.2)). Without pairs each case is the range case - zero (the spectrum).
- Structural hot-spot stress at the toe (`fatigue.hot_spot`, fillet welds only), IIW type "a" [4, 5]:
  - toe: the weld line point of the segment moved by the leg z (default sqrt 2 a, equal legs) along the plate
    surface, perpendicular to the line. On part B: along o (the surface of B continues the contact plane). On part A:
    along -n (the free face of A at the weld is assumed normal to the contact: T- and cruciform joints);
  - plate thickness t: a ray from the toe into the part (on B along n, on A along -o) to the other side of the part,
    or the given value (`t_base`, `t_attached`);
  - reference points on the surface in the direction u away from the weld: 0.4 t and 1.0 t (fine), or 0.5 t and
    1.5 t (coarse). `points` "auto" uses the fine points when the mean element edge h at the points is <= 0.6 t;
  - surface stress s = u . sigma . u. sigma = the nodal stresses of that part only (averaged over its own elements, not
    across the contact), interpolated by the tet10 shape functions at the point (point location with a Newton step on
    the quadratic map);
  - sigma_hs = 1.67 s(0.4 t) - 0.67 s(1.0 t), or 1.5 s(0.5 t) - 0.5 s(1.5 t) (`feab.analytic.welds.hot_spot`);
  - FAT 90 (load-carrying fillet weld) or FAT 100 (non-load-carrying), or the given `fat`, multiplied by the thickness
    correction (25 / t)^n for t > 25 mm, n = 0.3 (IIW) or 0.2 (EN 1993-1-9), or the given `thickness_exponent`;
  - damage per segment and plate on the normal stress curve (m = 3) of the chosen code, row `hot_spot_fatigue`
    (spectrum) or the toe part of the pair sum.

### Why this option
- Owner decision: the weld is an edge with a throat a, not a weld body. A weld body needs a weld solid in the CAD model
  and a fine mesh of it.
- Owner decision (29. 11. 2026): the default strip width of a fillet weld is the leg z = sqrt 2 a. A narrower strip
  is set in `width`.
- The force through all the welds of a part pair is exact (statics of part A). The bonded strips give this force
  without a contact analysis and without a new mesh: the copies of the nodes are made in the discrete model, so the
  Gmsh mesh and its cache stay valid.
- Open root: FEA Studio [3] found that a line of shared nodes outside the weld (the root line) carries load past the
  weld (11.9 kN instead of 20 kN through the weld). Thus the strip rule copies every contact node that is not on a
  bonded face. The nodes on the edge of the strip belong to bonded faces: they are a part of the weld cell, not a
  path past it.
- The internal nodal forces are exact for the elements of one part (`kernel.recovery`, the same rule as K). They do
  not need the stresses at the nodes.
- Limitation: the strip is a model of the weld, not a weld body. The stiffness of the weld profile is not in the
  model, and the strip lies inside the contact (a real fillet weld is beside it). When the strips of the two lines of
  a narrow part overlap (web thickness <= 2 z), the full contact stays bonded. The result has the key `limitation`.
- Limitation: in a linear analysis the open contact transfers no pressure (no contact analysis), the root faces may
  pass through each other. Under compression this is conservative for the weld. The root contact of
  `nonlinear_static` reuses the contact pair of the connection `contact` (no new mechanism): the deck writer, the
  penalty and friction law and the contact fields of the results are the same.
- Root contact: the root line (the edge of the strip) is a node line of both faces, slave and master share it. The
  contact force there acts on the same node from both sides and cancels, but CalculiX counts it in the pair force CF.
  Thus CF is a little larger than the force through the open root (1.7 % on the coarse mesh of the validation).
- The in-plane line force f_o under tension of a T-joint is not an effect of the bonded middle of the contact. It
  stays with the open root and with nu = 0 (see Validation): it is the in-plane interaction of the strip and the
  flange.
- Hot-spot stress: the IIW structural stress approach is the standard method for the toe of a fillet weld in a shell
  or solid model [4, 5]. It needs only the surface stresses of the plate, so it works without a weld body. FEA Studio
  [3] uses the same points and weights. Limitation: without a weld body the stiffening by the weld profile is not in
  the model. Thus the hot-spot stress has only the effect of the attached part through the bonded contact.
- The nodal stresses of one part (not of the whole mesh) are used, because the average across the contact mixes the
  stresses of the two plates at the toe line.

### Internal procedure
1. Open root, before all the other features: `feab.discrete.build` collects the features with `SPLITS_MESH` (the
   weld) of the analysis and of the analyses that it takes results from (links and feature sources, recursively).
   Linked analyses must have the same nodes. `Weld.split_pieces` calls `weld_assessment.open_root_pieces`: per part
   pair the contact faces, the strip widths, the bonded faces and the nodes to copy. `feab.mesh.split.duplicate`
   appends the copies after the mesh nodes (same coordinates) and renumbers the tetrahedra of A and the outer faces of
   A. The interface faces keep the original nodes (a selection takes outer faces only). The discrete model gets the
   arrays `split_alias` (original node of each copy) and `split_part`, and `info["open_root"]` (per pair: contact and
   bonded area, strip widths, number of copies; `original_of_extra` = the original node of node mesh_nodes + i).
   `split.model_mesh(mesh, dm)` makes the same split mesh again for the post-processing (`assess_welds`,
   `assess_bolts`), and `split.node_alias` maps every node back to the mesh for the display and the probes.
   `Context.on_mesh` puts nodal values of the unsplit mesh (for example the temperatures of a heat analysis without
   welds) on the split mesh.
2. `Weld.discretize` (`feab_plugins/weld.py`) checks the weld at each solve: the two parts exist and have a common face
   in the mesh, each line has two different points, and each line lies on the edge of the contact. The check samples
   each span of the line at 10 points. Each point must be within the tolerance (field `tolerance`, default half the
   mean element edge of the contact) of a node of the contact edge.
3. The contact face (`Mesh.interface_faces`): the tri6 faces of the tetrahedra of A that are also faces of a
   tetrahedron of B, oriented out of A. The contact edge: the corner and mid-side nodes of the sides used by one face.
   On the split mesh the contact faces are the bonded strips only.
4. `edges`: the nodes common to the two face selections, joined into a polyline through the sides of the faces of the
   first selection (open or closed). A branched edge or an edge of more than one piece is an error.
5. `assess_welds` solves the analysis when necessary and builds its discrete model again (the external loads and the
   supports of the cases) on the split mesh. Per part pair: the cells of all lines and the internal forces of the
   elements of A. Then per
   weld and segment: the weights of the nodes, the axes (n = the area-weighted normal of the nodes of the segment, o
   from the weighted centroid of these nodes to the line point), the line forces, the stresses and the rows.
6. Output per weld: the parts, a, f_u, f_y, beta_w, the resistances, `root` (open | bonded), `strip_width_mm`, the
   lines (length, points, cell nodes), and per
   case the segment table (s0, s1, force, f_n, f_o, f_l, sigma_perp, tau_perp, tau_par, sigma_eq, rows, utilization,
   governing row), the governing segment, the force of the weld, the force through the full contact, the share and
   the self-checks. Also a table weld x case with the governing segment, and `open_root` of the model.
7. Root contact (`nonlinear_static`, open root, `root_contact`): `Weld.discretize` (the split mesh, after
   `split_pieces`) takes the faces of the elements of A with a copied corner node whose original nodes are a face of an
   element of B: slave = the face of A, master = the face of B. They go to `Context.contacts` with `weld_root`
   (parts) and `welds`; a second weld of the same pair only adds its name. `discrete._add_contacts` writes the arrays
   `ct{i}_s`, `ct{i}_m`, `ct{i}_n` as for every pair, and the CalculiX deck writes the pair
   ([analyses: nonlinear_static](analyses.md#nonlinear_static)). The result: the contact fields (pressure, opening,
   slip, status) at the copied root nodes, the pair force in `info["contacts"]` and `info["weld_root_contact"]`
   (pair name: parts and welds). `assess_welds` assesses static analyses only; its `limitation` says that a linear
   analysis has no root contact.
8. Hot-spot: once per weld (not per case) the toes of every segment and plate (toe, u, t and its source, points,
   scheme, h, elements, FAT after the thickness correction); then per case sigma_hs of every toe. Output per weld
   `hot_spot` (detail, FAT, exponent, limit, leg, sources, toes) and per segment and case `hot_spot` (sigma_hs, the two
   point stresses, scheme, t, h, FAT, D).
9. Pairs: after the cases, from the stored throat stresses of every segment and case and the sigma_hs of the toes.
   Output per weld `fatigue_pairs`: per segment the root part (deltas, ranges, D or CV) and the toe parts (ranges, FAT,
   D), the utilization and the governing segment. The weld utilization is the largest of the cases and of the pairs;
   the table weld x case gets the line "fatigue pairs".

### Checks
- The same part twice, no line and no edge, a <= 0, a line with fewer than two points: error of the schema.
- An unknown part, parts without a common face, a line that is not on the edge of the contact (for example a line on
  the side of the web above the contact, or a line through the inner part of the contact): error at the discretization.
- A fillet line with its cell on the two sides of the line (no side of the fillet), a line without a cell node: error.
- Welds of the same part pair with the parts in the other order, or with different `open_root`: error. Strips
  without a contact face: error.
- No strength (no fu / fy and no Rm / Re), an unknown filler: error. a < 3 mm for a fillet weld, or a base material
  that is not steel (`base_material` "other": the rows are informative): warning.
- Self-checks per weld and case: the sum of the segment forces = the force of the weld cells (1e-9 x scale). With one
  weld of the pair and no `width` (or an open root): the force of the weld = the force through the full contact
  (1e-9). Equilibrium of
  part A: the force through the contact + the external loads and the reactions on the remaining nodes of A = 0
  (1e-6 x scale; not checked when A also touches other parts).
- Bonded root: a strip (`width`) that carries less than 99 % of the force through the contact: warning (the weld
  stresses are too low).
- Fatigue settings without a spectrum and without pairs; a pair with an unknown case, without case_a or with cycles
  <= 0; IIW constant amplitude with more than one pair: error. Pairs of the weld with a case that is not assessed
  (argument `cases`), or pairs of the command for a weld without fatigue settings: warning, not assessed.
- Root contact: only in `nonlinear_static`, only with the open root and only when the root has copied nodes (a
  butt weld without `width` or overlapping strips: no pair). The pair is checked as every contact pair (faces of
  elements).
- Hot-spot: a butt weld (warning, not assessed); no plate thickness (the ray does not leave the part) or a reference
  point outside the part (a short plate): warning, the toe is not assessed.

### Validation
- `tests/test_fe_weld.py`: structured tet10 T-joint, flange 40 x 100 x 10, web 10 x 100 x 30, S235, two fillet welds
  a = 5, L = 100 (the FEA Studio case W1 [3]), flange bottom clamped. The strips (leg 7.07 mm) of the two lines cover
  the 10 mm web, so the open root copies no node and the numbers below are the same for both roots.
- Force along the weld F = 10 kN on the web top: the two welds carry F to 1e-9. The mean tau_par of the two welds =
  F / (2 a L) = 10 MPa to 1e-9. Each weld carries approximately half (measured 4992 / 5008 N: the Kuhn split of the
  cubes is not mirror symmetric).
- Force across the weld F = 20 kN: the throat formula equals `welds.throat` to 1e-14, and the EN 1993-1-8 hand formula
  sigma_perp = tau_perp = f / (sqrt 2 a) for a force normal to the contact. Each segment = the formula of its line
  forces. The mean normal part (sigma_perp + tau_perp) / 2 = f_n / (sqrt 2 a) to 1e-9. Measured: f_n = 100.4 / 99.6
  N/mm, the in-plane f_o = 15.4 N/mm of the bonded contact (see the limitation), governing directional utilization
  0.097.
- Equilibrium: the sum of the two welds = the force through the contact to 1e-9 and = -F to 1e-7. The self-checks of
  part A are below 2e-10 N.
- The edge of two face selections gives the same segment forces as the given line (1e-9).
- Bonded root: a strip of 3 mm carries 44 % of the contact force and gives the warning. The fatigue rows = `welds.damage` of the
  segment stresses to 1e-12.
- Refusals: a line above the contact, a line through the inner part of the contact, a line next to the web; unknown
  parts; the schema errors; the command `assess_welds` (also an unknown case).
- `tests/test_fe_weld_root.py`, open root on a wide T-joint: flange 60 x 100 x 10, web 20 x 100 x 30, element
  2.5 x 10 x 5 mm, fillet welds a = 3 (leg 4.24 mm) at x = 20 and x = 40, loads on the web top: shear 10 kN along
  the welds, tension 20 kN, lateral 5 kN. Measured and checked:
  - bonded area 1000 of 2000 mm^2 (two strips of 5 mm), 147 copied nodes, all in the open middle (25 < x < 35);
    the copies have the coordinates of their original nodes;
  - the forces of the web elements at the copies are 0 (< 1e-9 F): the load goes only through the strips. With the
    bonded root 41 % of the tension goes through the middle half of the contact;
  - both roots: the welds carry the shear to 1e-9, the mean tau_par = F / (2 a L) to 1e-9, the self-checks pass,
    the sum of the welds under tension = -F to 1e-6;
  - line forces, open / bonded root: under shear f_l along the line within 3 N/mm of a peak of 62 N/mm (the ends
    21.5 / 18.9 N/mm); under tension f_n = 100.0 / 100.1 N/mm and f_o = 16.0 / 11.2 N/mm (with nu = 0: 13.6 /
    8.9 N/mm, so f_o is not the lateral contraction of the web and not an effect of the bonded middle); under the
    lateral load f_n = 94.1 / 101.7 N/mm (the moment goes through the strips at a larger lever);
  - `open_root` false: the displacements are the same (bit for bit) as for the model without welds;
  - no mechanism: the natural frequencies are positive, no rigid mode, 0.9 ... 7 % lower than with the bonded
    root; the total mass is the same to 1e-12 (the copies add no mass);
  - a fatigue analysis linked to the static analysis gets the same split mesh;
  - a butt weld without `width` copies no node; welds of one pair with different `open_root`: error;
  - `assess_welds` through the session; the split model in CalculiX (cross-check): displacements 2.3e-7, von Mises
    1.0e-5, reactions 1.1e-8 (agrees). The Nastran export writes the copies as their own GRID (the comparison matches
    by GRID id; matching by coordinates is not possible with coincident nodes).
- `tests/test_fe_weld_root_contact.py`, root contact in `nonlinear_static` (CalculiX): T-joint flange 60 x 20 x 10,
  web 20 x 20 x 30, element 5 x 10 x 5 mm, one fillet weld a = 3 at x = 20 (bonded column x 20 ... 25, open root
  x 25 ... 40), flange bottom clamped, web top pushed and then pulled by 20 kN. Measured and checked:
  - the pair has 12 slave and 12 master faces, every copied root node is a slave node; without `root_contact` and in
    no other analysis type there is no pair;
  - push without the root contact: the copied nodes move 0.210 mm into the flange; with it the penetration is
    5.6e-5 mm (= p / K, p max 85 MPa, K = 2.1e6 MPa/mm), the largest |u| falls from 0.346 to 0.009 mm;
  - push, statics of the web: the force at the copies (13 847 N) + the force through the bonded strip (6153 N) = 20 kN
    to 1e-5; the pair force CF = 14 082 N = the force at the copies + 1.7 % at the shared root line (see Why this
    option); tangential force 0.09 N;
  - pull: the root opens, the contact pressure and the pair force are 0, and the displacements are the same as
    without the root contact (difference 0).
- `tests/test_weld_hot_spot.py`, pairs on the T-joint: the pair damage of every segment = `welds.damage` of the hand
  differences of the segment stresses to 1e-12; the pair "Tension - zero, 1e6 cycles" = the spectrum row of the case
  to 1e-12; the command pairs replace the weld pairs.
- Extrapolation on a synthetic linear field sigma_xx = 30 + 2 x (box 60 x 20 x 10, toe on the top face): t = 10 from the
  ray, the point stresses and sigma_hs = the formula to 1e-12 for the fine and the coarse points; sigma_zz does not
  enter. The thickness correction (25 / t)^n to 1e-15.
- Plate 200 x 40 x 10, S355, axial force 20 kN (nominal 50 MPa), clamped end, transverse attachment 10 x 40 x 30 with
  two fillet welds a = 5: the base toe at x = 95 - 5 sqrt 2, t = 10 from the ray, the attachment thickness 10 from
  the ray, damage = `welds.damage` (IIW, FAT 100) to 1e-12. Measured structural SCF sigma_hs / sigma_nom = 0.995 ...
  1.003 (also with a mesh of half the size and with an attachment 40 mm long: 0.994 ... 1.006). This is in the
  plausible range 0.98 ... 1.3: the load is axial, and the weld profile is not modelled (see "Why this option"). A
  given t = 40 mm gives FAT 90 (25 / 40)^0.3 and the points at 0.4 t / 1.0 t.

### Sources
1. EN 1993-1-8:2005 Eurocode 3 - Design of steel structures - Part 1-8: Design of joints, 4.5 (fillet welds: 4.5.3.2
   directional method, table 4.1 beta_w), 4.7.1 (full penetration butt welds), 4.2 (filler metal).
2. Hobbacher A.: Recommendations for Fatigue Design of Welded Joints and Components, IIW-1823-07 (ex doc.
   XIII-2151r4-07 / XV-1254r4-07), December 2008, sections 3.2 and 4.3; EN 1993-1-9:2005, 7.1 and table 8.5.
3. FEA Studio (local reference implementation): `fea_core/joints/evaluate.py` (weld segments along the root line,
   sigma_perp, tau_perp, tau_par), `fea_core/joints/fem.py` (`open_weld_roots`), `fea_core/joints/assess.py`
   (`assess_weld`), verification case W1 (`verification/joint_cases.py`); not a publication. Hot-spot: `_toe_points`,
   `toe_hotspot`, `fat_toe` with the thickness correction.
4. Hobbacher A.: Recommendations for Fatigue Design of Welded Joints and Components, IIW-1823-07, December 2008,
   section 3.3.3 (structural hot-spot stress, surface extrapolation type "a": 0.4 t / 1.0 t with 1.67 / -0.67, coarse
   mesh 0.5 t / 1.5 t with 1.5 / -0.5), table {3.3}-1 (FAT 90 load-carrying, FAT 100 non-load-carrying fillet welds),
   section 3.5 (thickness correction, n = 0.3 for the toe of transverse fillet welds). The exact section and table
   numbers are not verified against the text.
5. Niemi E., Fricke W., Maddox S. J.: Fatigue Analysis of Welded Components - Designer's Guide to the Structural
   Hot-Spot Stress Approach. IIW / Woodhead 2006; 2nd edition: Structural Hot-Spot Stress Approach to Fatigue Analysis
   of Welded Components, Springer 2018. (not verified)
6. EN 1993-1-9:2005, annex B (hot-spot categories 100 and 90) and table 8.5 (thickness reduction (25 / t)^0.2).
   (not verified)
