# Analysis types

One entry per key of `feab.analyses.TYPES`. The settings and their defaults are the `SETTINGS` of each module;
a default "required" means that the analysis stops without the value.

The meshed types run in the compute worker process (`feab.analyses.worker`): the matrix never leaves that process, and a
failed allocation of rslab or a cancel ends only the worker. The session keeps one worker for all its solves; analyses on
the same model share the stiffness, the mass and the symbolic analysis ([solvers: rslab](solvers.md#rslab)). The frame types (`frame_*`) need no mesh and run in the main process.

The type `fatigue` is in the module [feab-fatigue](../../../modules/feab-fatigue/docs/en.md).

## static

### Purpose
Linear static analysis of solids: displacements, stresses, reactions of every load case.

### Method
K u = F + f_th for every load case, with K of the free DOFs ([kernel: constraint_elimination](kernel.md#constraint_elimination)).
All load cases are the columns of one right-hand side and use one factorization.

Temperature-dependent materials (`Material.temperature_table`): E, nu and the secant alpha of every element at its mean temperature T_ref + dT, one stiffness per temperature field ([kernel: temperature_dependent_material](kernel.md#temperature_dependent_material)).

### Why this option
One factorization for all cases is the cheapest form of a multi-case linear solve: the solve per case costs much less than the factor.
CalculiX factors again in every step; FEAB does not.

### Internal procedure
1. Assembly of K with the supports eliminated; the prescribed values go to the right-hand side.
2. Thermal forces of the cases with a temperature change ([kernel: thermal_strain](kernel.md#thermal_strain)).
3. One rslab factorization with the memory plan; one solve for all columns with refinement.
4. Recovery of the stresses and the internal forces; reactions; equilibrium check.
Settings: `equilibrium_tol` 1e-6 (also of shell_static and twod_static). Assumptions: linear elastic isotropic material, small
displacements.

### Checks
- Equilibrium imbalance above `equilibrium_tol` (default 1e-6): `EquilibriumError`, no result; the message names the 3 nodes
  with the largest residual (coordinates, part, share of the total). A few nodes holding most of it = a local defect, usually
  flat elements (`mesh_degenerate` of the setup check), not a too strict limit.
- Not positive definite (a free body, a mechanism): `SolverError`.
- A structural analysis without a support is refused before the assembly.

### Validation
- `tests/test_static.py::test_uniform_tension_is_exact`: rtol 1e-9, reaction 1e-10.
- `tests/test_static.py::test_prescribed_displacement_and_two_cases`: two cases in one solve, rtol 1e-9.
- `tests/test_static.py::test_gravity_reaction_is_the_weight`: rel 1e-12, imbalance below 1e-10.
- `tests/test_static.py::test_cantilever_tip_deflection`: beam theory with shear to 2 %.
- `tests/test_session.py::test_cantilever_in_worker` (slow, Gmsh): 2 %, imbalance below 1e-8.

### Sources
1. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014. (not verified)
2. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.

## heat

### Purpose
Steady heat conduction: temperatures, heat flux, heat flows of the boundary conditions.

### Method
(K + H) T = Q + h T_a integral N dA + f_r(T), with K the conductivity, H the film matrix, Q the heat loads.
Without radiation (f_r = 0) all load cases use one factorization.

Radiation to the ambient [1, 2]: f_r,i = integral N_i eps sigma (T_a^4 - T^4) dA, T in K
([kernel: radiation_film](kernel.md#radiation_film)). It is nonlinear, so each load case is solved by our own Newton
iteration [3] around the rslab solver: (K + H + H_r(T)) dT = r(T), H_r = integral 4 eps sigma T^3 N N dA (the tangent).
The load cases do not superpose.

Temperature-dependent conductivity k(T) (`Material.temperature_table`): the same loop with the secant (Picard) matrix K(T) assembled at every iterate ([kernel: temperature_dependent_material](kernel.md#temperature_dependent_material)).

### Why this option
The problem without radiation is linear and symmetric positive definite (with at least one prescribed temperature or one film),
so one rslab factor solves it.
With radiation, Newton with the exact tangent converges quadratically near the solution. The tangent is symmetric positive
definite for T > 0 K, so rslab solves each iteration. The tangent has the pattern of K: the symbolic analysis is made once
and only the values are factored again (`Factorization.refactor`, with the precision rule and the inertia check). The rule of the owner allows our own iteration around a
ready-made solver, not our own equation solver.

### Internal procedure
- Boundary conditions ("support" domain): `temperature` (prescribed, eliminated), `convection` (film in the matrix),
  `radiation` (emissivity 0..1, ambient (sink) temperature in degC; nonlinear), `cavity_radiation` (radiation between faces
  with view factors and shadowing, optionally open to space; nonlinear, see [kernel: cavity_radiation](kernel.md#cavity_radiation)).
- Loads of a case: `heat_flux` [W/m^2], `heat_flow` [W, spread by area], `heat_generation` [W in parts, uniform per volume],
  `solar_load` (sunlight, [kernel: solar_load](kernel.md#solar_load)), `orbit_load` (an orbit, module [feab-space](../../../modules/feab-space/docs/en.md)). Shell parts: [shells: shell_heat](shells.md#shell_heat).
- Settings: none. Results: T [degC], q [W/m^2] (from mW/mm^2), heat flows [W] per condition, positive into the body.
- Newton: start at the highest known temperature (prescribed, film and radiation ambients) on every free node.
  A backtracking line search halves the step until the residual falls and no face point is at or below 0 K.
  It also takes only steps on which |r|_1 falls.
  Converged when |r|_1 / (sum |b| + sum |K T| + sum |f_r| + the gross radiation heat of the faces) <= 1e-10 and the last correction <= 1e-6 K; at most 50 iterations.
  `info["nonlinear"]`: iterations and residual per case, number of factorizations.
- `radiation` is to a large ambient that the face sees completely (view factor 1). Radiation between the faces of the model
  is `cavity_radiation`: its tangent is dense, so the Newton correction comes from GMRES with the factored sparse tangent as
  the preconditioner ([kernel: cavity_radiation](kernel.md#cavity_radiation)); `info["cavity_radiation"]` has its statistics.
- Radiation alone (no prescribed temperature, no convection) gives a defined temperature level.

### Checks
- Heat balance above 1e-6: `HeatBalanceError` ([kernel: equilibrium_checks](kernel.md#equilibrium_checks)); the radiation heat
  is in the balance and in the heat flows of its selection [W].
- Newton without convergence, or a failed line search: `NonlinearError` with the load case.

### Validation
- `tests/test_heat.py::test_linear_conduction_is_exact`: T to 1e-9, flux to rtol 1e-9, balance below 1e-10.
- `tests/test_heat.py::test_heat_generation_gives_the_parabola`: T to 1e-9, total heat to 1e-9.
- `tests/test_heat.py::test_convection_in_series`: rel 1e-9.
- `tests/test_radiation.py::test_plate_radiating_from_one_face_matches_the_1d_balance`: k (T1 - Ts)/L = eps sigma (Ts^4 - Ta^4)
  solved by a scalar root finder; T to 1e-6 of the drop (measured 4e-12 K), heat flows rel 1e-6, 3 Newton iterations.
- `tests/test_radiation.py::test_radiation_and_convection_on_one_face`: surface temperature rel 1e-6.
- `tests/test_radiation.py::test_energy_balance_with_radiation_only_level`: radiation heats = -generation to 1e-9, balance below 1e-9.

### Sources
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.
2. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6th edition. Wiley, 2007 (radiation exchange of a small surface with large surroundings). (not verified)
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nonlinear heat transfer, Newton-Raphson iteration). (not verified)
4. E. Tiesinga, P. J. Mohr, D. B. Newell, B. N. Taylor: CODATA recommended values of the fundamental physical constants: 2018. Reviews of Modern Physics 93, 025010, 2021 (sigma = 5.670374419e-8 W/(m^2 K^4), exact).

## transient_heat

### Purpose
Transient heat conduction with a constant step: temperatures at the output times.

### Method
Implicit theta method, 0.5 <= theta <= 1:
(M/dt + theta K) T_{n+1} = (M/dt - (1 - theta) K) T_n + F
with the consistent capacity M; one factorization for every step and every case.
theta = 1 is backward Euler (first order, damps the start-up jump); theta = 0.5 is Crank-Nicolson [2] (second order,
oscillates after a sudden jump). Both are unconditionally stable for theta >= 0.5 [1].

Explicit, theta = 0 (forward Euler): C_L dT/dt = F - K T with the lumped (HRZ) capacity C_L,
T <- T + h C_L^-1 (F - K T). No factorization. Stable only for h < 2 / lambda_max(C_L^-1 K).

Radiation to the ambient f_r(T) ([kernel: radiation_film](kernel.md#radiation_film)):
- Implicit: the theta method also on f_r: M (T_{n+1} - T_n)/dt + theta (K T_{n+1} - f_r(T_{n+1})) + (1 - theta) (K T_n - f_r(T_n)) = F.
  Our own Newton iteration per step and per load case [4] with the tangent M/dt + theta (K + H_r(T_{n+1})).
- Explicit: f_r at the start of each sub-step. The critical step includes the radiation tangent:
  lambda_max(C_L^-1 (K + H_r)) <= lambda(K) + 4 T_max^3 max_i (G_i / C_i), G_i = sum eps sigma integral |N_i| sum_j |N_j| dA
  (Weyl and Gershgorin [5]); T_max = 1.05 times the hottest face point or the hottest ambient [K].

Time curves (the field `curve`, the same shapes as the load-time curves of [transient](#transient)):
- `heat_flux`, `heat_flow`, `heat_generation`: the load is a(t) times its value.
- `temperature` (prescribed), the `ambient` of `convection` and of `radiation`: the temperature is value * a(t).
  A `table` with value 1 gives the temperatures in degC directly.
- Implicit: the loads are theta-weighted like the conduction terms, theta F(t_{n+1}) + (1 - theta) F(t_n).
  A prescribed temperature g(t) gives the load -K_fc (theta g_{n+1} + (1 - theta) g_n) - M_fc (g_{n+1} - g_n) / dt
  on the free nodes (f = free, c = prescribed). Radiation takes the ambient of t_{n+1} in f_r(T_{n+1}) and the ambient
  of t_n in f_r(T_n).
- Explicit: all values at the start time of each sub-step (forward Euler). The lumped capacity has no M_fc term.

Temperature-dependent k(T) and cp(T) (implicit only): Picard per step on M(T)/dt + theta K(T), cp as the enthalpy secant, so every step stores exactly the enthalpy change ([kernel: temperature_dependent_material](kernel.md#temperature_dependent_material)).

### Why this option
- Implicit: any step; the step is chosen for accuracy. Best for slow processes on fine meshes.
- Explicit: no factor memory and cheap steps, but the critical step falls with the square of the element size.
- 0 < theta < 0.5 is refused: it is conditionally stable and needs a factor too, so it has no advantage.
- Radiation, implicit: Newton keeps the unconditional stability of the theta method. Cost: steps times cases times iterations
  numeric factorizations (one symbolic analysis); usually 2 to 3 iterations per step.
- Radiation, explicit: no factorization; the radiation tangent makes the critical step shorter at high temperatures.
- Time curves: a temperature curve multiplies the value (value * a(t)), the same rule as a load. Thus one curve
  implementation serves all features. A mean plus an oscillation is a `table`.
- A time-varying prescribed temperature changes only the right-hand side. The matrix does not change, so the implicit
  scheme needs no new factorization.
- The capacity term M_fc dg/dt is necessary for a consistent theta method: without it, Crank-Nicolson on a ramped
  surface temperature has a 20 times larger error (measured 9.2e-5 against 4.7e-6 of the ramp value).

### Internal procedure
- Settings: `end_time` (required), `dt` (required), `theta` 1.0, `frames` 10, `initial_temperature` 20 degC, `max_substeps` 1e6.
- end_time must be a whole number of steps (relative tolerance 1e-9).
- Output frames: `frames` + 1 times equally spaced, including t = 0.
- Explicit: the given dt splits into equal sub-steps below 0.9 times the critical step ([kernel: mass](kernel.md#mass)).
- Without a curve, prescribed temperatures and loads act from t = 0 and are constant. Every case starts from `initial_temperature`.
- Without any curve the program uses the former code path, bit for bit.
- Curves in the discrete model: the heat loads with a curve and the ambient heat h T_a of a convection with a curve
  (one column per case) are `curve_F`, `curve_case`, `info["curves"]` next to `F_step`; the prescribed temperatures with a
  curve are `g_curve` (index per DOF, -1 = constant; the last support written to a DOF sets its value and curve) and
  `info["g_curves"]`; `info["film_curves"]`, `info["rad_curves"]` per film / radiation label. `F`, `g`, `film_T` and
  `rad_T` hold factor 1: the steady `heat` analysis uses them.
- Prescribed temperature with a curve: kc_i = -K_fc G_i comes from one more assembly per curve (with the film
  matrices); mc_i = -M_fc G_i only from the elements that touch the prescribed nodes (64 points, as the capacity).
- The temperatures of the prescribed nodes in the output frames are g(t) of the frame time.
- The heat flows of the last step include the capacity rate M dT/dt. They use the loads, the ambients and the prescribed
  temperatures of the end time.
- `info["time_curves"]`: the number of load curves, prescribed temperature curves, convection and radiation ambient curves.
- Radiation, implicit: Newton starts from T_n; the limits are those of the steady analysis ([heat](#heat)).
  `info["nonlinear"]`: total iterations, the largest number per step, factorizations.
- Radiation, explicit: the sub-step is planned again at every step dt. When a face point becomes hotter than the plan,
  the step is repeated from its start with the new plan (`info["replans"]`).
- Cavity radiation (`cavity_radiation`, between the faces of the model): the same Newton with GMRES in every step; the view
  factors are computed once. It has no time curve (the space temperature is constant).

### Checks
- More sub-steps than `max_substeps`: error with the critical step.
- A NaN in the explicit solution: error.
- A material without rho or c_p is refused.
- A radiation ambient with a curve below absolute zero at a step: error. The curve fields: the checks of [transient](#transient).

### Validation
- `tests/test_heat.py::test_transient_slab_against_the_fourier_series`: theta 1 and 0.5, dt 0.01 s, error below 0.4 % of the temperature jump.
- `tests/test_dynamics.py::test_explicit_heat_against_the_fourier_series`: explicit, error below 1 K of a 100 K jump (lumped capacity).
- `tests/test_dynamics.py::test_explicit_refuses_too_many_substeps`.
- `tests/test_radiation.py::test_lumped_radiative_cooling_against_the_closed_form`: thin conductive plate, radiation only,
  against t(T) = rho c V / (eps sigma A) integral dT / (T^4 - T_a^4) (closed form); temperature drop within 1 %
  (measured: theta 1, dt 0.1 s: 0.22 %; theta 0.5, dt 0.25 s: 0.012 %).
- `tests/test_radiation.py::test_explicit_radiative_cooling_agrees_with_implicit`: mean temperature within 0.1 % of the drop
  (measured 0.03 K of 66 K), nodes within 1 % (lumped capacity).
- `tests/test_thermal_curves.py::test_heat_flux_ramp_into_a_slab_against_the_duhamel_series`: flux q0 t / t1 into an
  insulated slab, against the Duhamel integral of the constant-flux Fourier series [3]. Largest error of the peak surface
  temperature: theta 1 0.08 %, theta 0.5 0.0012 %, explicit 0.85 % (the lumped capacity under a surface flux; the same
  0.7 % with a constant flux and on a mesh twice as fine).
- `tests/test_thermal_curves.py::test_ramped_surface_temperature_against_the_series`: prescribed temperature b t, against
  the series solution [3]. Largest error of the ramp value: theta 1 0.032 %, theta 0.5 0.00047 %, explicit 0.43 %.
- `tests/test_thermal_curves.py::test_sine_surface_temperature_decays_like_the_semi_infinite_solid`: prescribed
  temperature A sin(omega t), period 10 s, slab of 6 penetration depths, 5 periods. The amplitude at the depth x against
  A exp(-x sqrt(omega / (2 a))) [3]: theta 0.5 within 0.4 % to 2 depths (1.1 % at 3 depths); test limit 3 % of A and
  5 % of the local value.
- `tests/test_thermal_curves.py::test_implicit_and_explicit_agree_on_the_sine_wall`: within 1.2 % of A (limit 2 %).
- `tests/test_thermal_curves.py::test_stiff_convection_with_an_ambient_curve_is_the_prescribed_temperature`: h 1e8 W/(m^2 K), within 1 % of A.
- `tests/test_thermal_curves.py::test_an_ambient_curve_that_reaches_its_value_after_one_step_equals_the_constant_ambient`:
  convection and radiation, backward Euler, the same result to 1e-9.
- `tests/test_thermal_curves.py::test_a_constant_curve_reproduces_the_load_bit_for_bit`: theta 1, 0.5 and 0.

### Sources
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000 (generalized trapezoidal method).
2. J. Crank, P. Nicolson: A practical method for numerical evaluation of solutions of partial differential equations of the heat-conduction type. Proceedings of the Cambridge Philosophical Society 43 (1), 50-67, 1947.
3. H. S. Carslaw, J. C. Jaeger: Conduction of Heat in Solids, 2nd edition. Oxford University Press, 1959 (reference series; Duhamel's theorem; periodic surface temperature of a semi-infinite solid, section 2.6). (not verified)
4. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nonlinear heat transfer, Newton-Raphson iteration). (not verified)
5. G. H. Golub, C. F. Van Loan: Matrix Computations, 4th edition. Johns Hopkins University Press, 2013 (Gershgorin, Weyl). (not verified)
6. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6th edition. Wiley, 2007 (radiation exchange of a small surface with large surroundings). (not verified)

## transient

### Purpose
Implicit structural dynamics: the displacement history under loads that change in time (load-time curves) or under a
base acceleration history. Without a curve a load is a step at t = 0.

### Method
HHT-alpha [2] (Newmark [1] when alpha = 0):
M a_{n+1} + (1 + alpha)(C v_{n+1} + K u_{n+1}) - alpha (C v_n + K u_n) = (1 + alpha) F_{n+1} - alpha F_n,
beta = (1 - alpha)^2 / 4, gamma = (1 - 2 alpha) / 2, -1/3 <= alpha <= 0.
The load has the same alpha weighting as the internal forces [2].
Consistent mass, Rayleigh damping C = a M + b K. One factorization of c0 M + c1 C + (1 + alpha) K,
c0 = 1/(beta dt^2), c1 = (1 + alpha) gamma / (beta dt), serves all steps and all cases.
Load of a case: F(t) = F_0 + sum_i a_i(t) F_i. F_0 = the loads without a curve, F_i = a load with its curve a_i(t).
Base acceleration history: all supported DOFs move together with the acceleration a_b(t) d (a rigid table).
The response is relative to the base. The load is -M r d a_b(t), r = rigid translation of the free DOFs.
Temperature change over time: dT(t) = dT_0 + sum_j a_j(t) dT_j + dT_h(t). The thermal force is linear in dT, so it is
f_th(dT_0) + sum_j a_j(t) f_th(dT_j) + f_th(dT_h(t)). dT_h(t) = the history of a transient heat analysis
(`follow_source_time`), linear between its output frames. The stresses of every output frame use the thermal strain
alpha dT(t) of the frame time.
FE bolts ([connections: bolt](connections.md#bolt)): the unknowns are the reduced unknowns w of u = T w + c. K = T^T K T,
M = T^T M T + the bolt beam masses. With a preload the start state is the static preload state u_0 = K^-1 k g B
(N = F_V in every preloaded bolt), at rest. The preload load k g B stays on every case for the whole history.

### Why this option
- alpha = 0 (average acceleration) is unconditionally stable, has no numerical damping and keeps the total energy
  of a linear undamped system with a constant load.
- alpha < 0 damps the highest (mesh) frequencies.
- Any step is stable; choose it for accuracy: about T/20 of the highest mode of interest, and short against the
  fastest change of a curve.
- A load keeps its own curve, so one case can combine a constant load and a pulse.
- The base load -M r d a_b uses the same convention as the response analyses (`harmonic`, `random_vibration`,
  `response_spectrum`): the mass coupled to the supported DOFs gets no load.
- Bolt preload as the start state: a start from zero with the preload as a step load makes the bolt and the plates
  vibrate. That vibration is not physical (the joint is assembled before the event). The static preload state is an
  equilibrium: F(0) - K u_0 is the other load only, so the history starts without a spurious vibration.

### Internal procedure
- Settings: `end_time` (required), `dt` (required), `frames` 10, `rayleigh_a` 0, `rayleigh_b` 0, `alpha` 0.
- Curve: the field `curve` of `force`, `pressure` and `acceleration`. Shapes:
  `table` = linear between the (time, factor) points, the end values hold outside the table; `period` > 0 repeats the
  table (the times of the points lie between 0 and the period);
  `ramp` = 0 until `start`, linear to 1 at `start` + `duration`, then 1;
  `half_sine` = sin(pi (t - start) / duration) during the pulse, 0 outside;
  `sine` = sin(2 pi `frequency` (t - start)) from `start` on, for `duration` (0 = no end), 0 outside.
  The other analyses (for example `static`) use the load at factor 1.
- `base_acceleration_history`: `direction`, and a `table` of (time s, acceleration g) points, or a `curve` times the
  level `g`. The direction is normalized.
- The discrete model keeps every load with a curve as a separate vector (`curve_F`, `curve_case`) next to F_0
  (`F_step`). The full F (factor 1) stays for the other analyses.
- Without curves and base excitations the program uses the former code path: the step load, bit for bit.
- Prescribed displacements are constant in time and act as a step.
- Temperature changes: without a curve a step at t = 0. `uniform_temperature` and `temperature_field` take a `curve`
  (the change is a(t) (T - T_ref)). `temperature_field` with `follow_source_time` = true takes the temperature of a
  transient heat source at every time: linear between its output frames, the last frame after its end. A curve or a
  `time` together with `follow_source_time` is refused. The other analyses use factor 1, or the end of the source.
- Storage: `dT_step` (the changes without a curve), `dT_curve` (n x curves) with `dT_curve_case`, `dT_follow<i>`
  (n x frames of the source) with `dT_follow<i>_t`. The thermal force of every source frame is computed once
  (free DOFs x frames). Memory: 2 x nodes x frames for the temperatures plus 3 x nodes x frames for the forces, in
  float64; for example 100 000 nodes and 100 frames = 0.4 GB. Fewer frames of the heat analysis cost less memory, but
  the interpolation between them is coarser. The cost is one thermal-force assembly per frame.
- Stresses with a temperature change over time: the stress recovery of the output frames takes dT at the time of each
  frame (`Recorder.results`, one recovery). The probes take dT at every step. So a frame and a probe at the same time
  use the same temperature. Without a change over time the recovery is the same as before, bit for bit.
- The initial acceleration a0 = M^-1 (F(0) - K u_0) comes from CG on the consistent mass with its diagonal as the
  preconditioner (`transient.initial_acceleration`, relative residual 1e-12, column by column); the Jacobi-scaled
  consistent mass is well conditioned, so tens of iterations replace a factorization of M (45 625 nodes, 2 columns:
  7.4 s / peak 1.5 GB -> 1.1 s / 4 MB, equal to 2.4e-13). Only when CG does not converge in 1000 iterations is M
  factored. u_0 = 0 without bolt preload.
- FE bolts (`feab/analyses/_space.py`, `_dynamics.bolt_start`): the space of the unknowns assembles T^T K T and
  T^T M T + the beam masses (shank, head, nut, washers). Loads are T^T F. The base load uses the reduced rigid
  translation, so the bolt masses get -m a_b too. An acceleration load also loads the bolt masses (with its curve).
  Preload: one more factorization of K, the unit states "bolt j elongated by 1 mm", C g = F_V
  (`constraints.preload_gaps`), u_0 = sum_j g_j x_j. The Recorder keeps the section forces of every bolt at every step:
  N, Vy, Vz, T and My, Mz at the head and at the nut end, TOTAL forces (preload included). Storage: the result key
  `bolts` (ns x 8 x nc per bolt). Summary per bolt and case: `F_axial_max`, `F_axial_min` with their times,
  `F_axial_final`, `F_shear_max`, `M_bending_max`, `M_torsion_max`, `preload_N`. Command `bolt_curves(analysis, bolt, case)`.
- Energy at the output frames: 0.5 v^T M v + 0.5 u^T K u - W. W = u^T F for a step load, otherwise the work of the
  loads by the trapezoidal rule over each step. Max |u| at every step.
- Output frames: relative displacements, von Mises stress and the absolute acceleration in g
  (relative acceleration + base acceleration; `accel_g`).
- Stresses are recovered at the output frames only.
- Probes ([probes](#probes)): the history at every time step (not only at the output frames).

### Checks
alpha outside [-1/3, 0], negative damping, a material without density: error.
A curve without points, times that do not increase, a ramp or a half sine without a positive duration, a sine without a
positive frequency: error. A sine, PSD or SRS base excitation in a time integration: error. There is no equilibrium check.
FE bolts: a temperature change in the same analysis is an error (the thermal elongation of the bolt and the expanding
bearing faces are in `static` only). A bolt axial force below zero at a step is a warning: the joint opens, and the
linear model with bonded parts is not valid there. C of the preload not negative definite: error (as `static`).

### Validation
- `tests/test_dynamics.py::test_newmark_keeps_the_energy_and_doubles_the_static_tip`: energy range below 1e-9 of the work; peak = 2 times static (dynamic load factor) to 3 %.
- `tests/test_dynamics.py::test_damped_response_settles_on_the_static_solution`: within 1e-3 of the static solution.
- `tests/test_dynamics.py::test_hht_damps_and_stays_stable`: alpha = -0.1, the energy decreases.
- `tests/test_load_curves.py::test_without_a_curve_the_step_is_unchanged_and_a_constant_curve_is_the_same`: a constant curve gives the same displacements as the step, bit for bit.
- `tests/test_load_curves.py::test_slow_ramp_gives_the_static_solution_without_overshoot`: rise time 20 T1, peak 1.006 times static, final state within 0.5 %.
- `tests/test_load_curves.py::test_half_sine_pulse_against_the_closed_form_modal_series`: half sine of length T1 on a rod, peak within 0.06 % of the closed-form modal series [4] (200 modes; the first mode carries 89 % of the peak).
- `tests/test_load_curves.py::test_ramped_constant_base_acceleration_gives_the_static_inertia_solution`: 100 g by a slow ramp, tip displacement within 0.6 % of rho a L^2 / (2 E), absolute acceleration within 0.8 % of 100 g.
- `tests/test_thermal_curves.py::test_a_slow_temperature_ramp_gives_the_static_thermal_solution`: dT 100 K by a ramp of
  20 T1, end state within 1 % of the static thermal solution (measured 0.46 %; explicit 0.013 %), peak 1.007 alpha dT L
  (limit 1.01).
- `tests/test_thermal_curves.py::test_stresses_take_the_thermal_strain_of_each_frame`: bar held at both ends, von Mises 0
  at t = 0 and E alpha dT at the end (measured 6e-5, limit 1 %).
- `tests/test_thermal_curves.py::test_follow_source_time_tracks_the_heat_history`: a bar heated at one end; the tip
  displacement at every frame (also between two heat frames) against alpha integral (T(z, t) - T_ref) dz: largest
  difference 0.3 % of the end value (limit 1 %); the static analysis takes the end of the source.
- `tests/test_thermal_curves.py::test_without_a_temperature_curve_the_result_is_unchanged`: a constant curve, bit for bit.
- `tests/test_thermal_curves.py::test_frame_and_probe_stresses_take_the_temperature_of_the_same_time`: a ramp of dT; a
  node probe equals the frame von Mises at the frame times, and the frames equal a recovery with dT(t) of each frame
  time, to 1e-9 of E alpha dT (also `explicit_dynamics`).
- `tests/test_fe_bolt_dynamics.py::test_transient_with_the_preload_only_stays_at_rest`: two bonded plates, M10,
  F_V = 10 kN, no other load: N = F_V at every step (measured 2e-16 relative, limit 1e-6), the displacement = the
  static preload state to 1e-8.
- `tests/test_fe_bolt_dynamics.py::test_transient_step_load_settles_to_the_static_bolt_force`: step loads with Rayleigh
  damping (zeta about 0.5 for the first mode), 20 T1: the bolt force minus the preload = the static bolt force of the
  case (measured N 1.2e-7, shear 5e-9, bending 5e-8 relative; limit 1e-4).
- `tests/test_fe_bolt_dynamics.py::test_a_temperature_change_with_bolts_is_refused_in_the_time_integrations`.

### Sources
1. N. M. Newmark: A method of computation for structural dynamics. Journal of the Engineering Mechanics Division, ASCE 85 (EM3), 67-94, 1959.
2. H. M. Hilber, T. J. R. Hughes, R. L. Taylor: Improved numerical dissipation for time integration algorithms in structural dynamics. Earthquake Engineering and Structural Dynamics 5 (3), 283-292, 1977 (weighting of the load with alpha). (not verified)
3. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.
4. A. K. Chopra: Dynamics of Structures, 4th edition. Prentice Hall, 2012 (response to a half-cycle sine pulse; mode superposition). (not verified)

## explicit_dynamics

### Purpose
Explicit structural dynamics for short events: impact, shock, wave travel. Loads can change in time (load-time
curves), and a base acceleration history can move the supports.

### Method
Central differences with the lumped (HRZ) mass M_L:
u_{n+1} = u_n + h v_{n+1/2},
a_{n+1} = M_L^-1 (F(t_{n+1}) - K u_{n+1} - C v_{n+1/2}),
v_{n+3/2} = v_{n+1/2} + h a_{n+1}.
Second order, conditionally stable: h < (2 / omega_max)(sqrt(1 + xi^2) - xi), xi = damping ratio of the highest mode [1].
The load of a sub-step is taken at the time of its displacement. Loads over time and the base acceleration: as
`transient`, with the lumped mass in the base load -M_L r d a_b(t).
FE bolts: the HRZ mass is reduced by the same T. M_L is then block diagonal: the free mesh DOFs keep their diagonal
masses, and each bolt has one 12 x 12 block on its four extra nodes (the masses of its two rigid faces and the bolt
beam mass). M_L^-1 is exact, block by block.

### Why this option
- No factorization and no factor memory: only products K u and a diagonal (with bolts: a diagonal and small blocks).
- Bolt mass block: the face nodes of a rigid face move as one rigid body. T^T diag(m) T of these nodes is the exact
  rigid-body mass of the face (mass, first moment and inertia about p). A diagonal of it loses the rotary inertia
  of the face. The beam mass block (consistent, with the fittings) stays in the same block. The block is small (12 x 12),
  so its exact inverse costs nothing.
- The critical step is about the time a stress wave needs to cross the smallest element, so it suits short events.
  The implicit `transient` suits slow ones.
- The sub-steps are short, so the scheme follows fast pulses without a special step setting.

### Internal procedure
- Settings: as `transient` without alpha, plus `max_substeps` 1e6.
- Curves, `base_acceleration_history` and temperature changes over time (`curve`, `follow_source_time`): the same
  fields, shapes, storage, memory and stress recovery as `transient`. The thermal force of a sub-step is taken at the time
  of its displacement, as the other loads.
- omega_max from lambda = min(Gershgorin, 1.1 times the power estimate), xi = 0.5 (b omega_max + a / omega_max);
  the used step is 0.9 times the damped limit. The given dt (the output step) splits into equal sub-steps.
- Mass-proportional damping uses the half-step velocity (first order in damping).
- Start: a_0 = M_L^-1 (F(0) - K u_0), v_{1/2} = 0.5 h a_0 (at rest; u_0 = the bolt preload state, else 0).
- FE bolts (`Space.lumped_mass`): M_L = T^T diag(m_HRZ) T + the bolt beam mass blocks. The couplings are found as the
  connected components of the off-diagonal entries; each component (one bolt, 12 unknowns) is inverted by its
  eigen decomposition (positive definite, else an error). Stability: the largest eigenvalue of M_L^-1/2 K M_L^-1/2
  (the same power iteration and Gershgorin bound as without bolts, on the transformed matrix), so the bolt blocks
  are in the limit. Preload: ONE factorization of K for the start state (only when a bolt has a preload); the
  stepping itself has no factorization. Bolt forces of every step and the summary: as `transient`.
- Without curves and base excitations the program uses the former code path: the step load, bit for bit.
- Energy: as `transient`; the work of time-varying loads by the trapezoidal rule over each sub-step.
- Output frames: relative displacements, von Mises stress and the absolute acceleration in g.
- The 1.1 margin on the power estimate is not a guarantee ([kernel: mass](kernel.md#mass)).
- Probes ([probes](#probes)): the history at every step dt (not only at the output frames; the sub-steps are not recorded).

### Checks
More sub-steps than `max_substeps`, a NaN in the solution: error. Curve and base excitation checks: as `transient`.
FE bolts: as `transient`; a lumped mass block that is not positive definite or that couples more than 60 unknowns:
error.

### Validation
- `tests/test_dynamics.py::test_explicit_agrees_with_implicit`: history of max |u| within 3 % of the peak of the implicit result;
  energy range below 1e-4 of the work; the used step is below the critical step.
- `tests/test_load_curves.py::test_implicit_and_explicit_agree_on_a_pulse`: half sine pulse, history of max |u| within 0.08 % of the implicit peak.
- `tests/test_load_curves.py::test_ramped_constant_base_acceleration_gives_the_static_inertia_solution`: tip displacement within 0.02 %, absolute acceleration within 0.07 % of 100 g.
- `tests/test_load_curves.py::test_without_a_curve_the_step_is_unchanged_and_a_constant_curve_is_the_same`.
- `tests/test_thermal_curves.py::test_a_slow_temperature_ramp_gives_the_static_thermal_solution`: also run with
  `explicit_dynamics`. The follow test of a heat history (seconds) is too long for the explicit critical step (about
  0.1 us on that bar), so it runs with `transient` only.
- The absolute acceleration of single nodes is not compared with `transient`: under a tip force all modes give
  the same share of the tip acceleration, and the lumped and the consistent mass differ there by about 20 %.
- `tests/test_fe_bolt_dynamics.py::test_explicit_agrees_with_implicit_for_the_bolt_force`: two bonded plates with a
  preloaded M10, a force ramp over 2 T1: the history of the bolt force minus F_V within 5 % of the implicit peak
  (measured 1.4 % at dt = T1/40, 2.8 % at T1/160: the lumped against the consistent mass), max |u| within 1 %.
- `tests/test_fe_bolt_dynamics.py::test_the_explicit_lumped_mass_keeps_the_mass_of_the_bolts`: r^T M_L r = the HRZ mass
  of the free DOFs + the bolt mass to 1e-12; M_L^-1 M_L x = x and M_L^-1/2 M_L^-1/2 M_L x = x to 1e-9.
- `tests/test_fe_bolt_dynamics.py::test_transient_with_the_preload_only_stays_at_rest`: also explicit, N = F_V at every
  step (measured 0).

### Sources
1. T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary: Nonlinear Finite Elements for Continua and Structures, 2nd edition. Wiley, 2014 (critical time step with damping). (not verified)
2. E. Hinton, T. Rock, O. C. Zienkiewicz: A note on mass lumping and related processes in the finite element method. Earthquake Engineering and Structural Dynamics 4 (3), 245-249, 1976.
3. A. K. Chopra: Dynamics of Structures, 4th edition. Prentice Hall, 2012 (response to a half-cycle sine pulse). (not verified)

## modal

### Purpose
Natural frequencies and mode shapes, participation factors, effective masses and the rigid modes of a free body.
The result is the basis of the response analyses ([links: basis](links.md#basis)).

### Method
K phi = lambda M phi with the consistent mass; the lowest `modes` modes.
Dense LAPACK up to 600 free DOFs, else shift-invert Lanczos of ARPACK over one rslab factor of K + s M,
completeness proved by the Sturm count ([solvers: arpack](solvers.md#arpack)).
Modes are mass-normalized (phi^T M phi = 1). Participation Gamma = phi^T M r for the six rigid motions r about the origin
(x, y, z, rx, ry, rz) of the free DOFs; effective mass Gamma^2; total mass r^T M r of the free DOFs.
Prestressed (optional link [base_state](links.md#base_state)): (K + K_G) phi = lambda M phi with the geometric stiffness of a static
state ([buckling](#buckling)): stress stiffening. No spin softening, no follower terms.

### Why this option
See [solvers: arpack](solvers.md#arpack). Effective masses are the standard measure of the basis quality for base excitation.

### Internal procedure
- Settings: `modes` 10. The analysis accepts a free body (`REQUIRES_SUPPORT` False).
- Shift s = 1e-9 min(K_ii / M_ii); a free body uses 1e-6 min(K_ii / M_ii) and asks for 6 more modes.
- Rigid mode of a free body: more than half of its kinetic energy is in the six rigid motions, or lambda < 1e-13
  max(K_ii / M_ii) (zero to round-off: separate bodies, mechanisms); its frequency is reported as 0, the largest computed one
  in `info["rigid_max_Hz"]`. The size of lambda alone does not tell: K_ii / M_ii grows with 1/h^2, so the first bending
  modes of a slender, finely meshed part lie below 1e-8 of it.
- The total mass counts the free DOFs only: the mass on supported DOFs cannot move.
- Rotational participation is about the global origin, not about the centre of mass.
- Prestress: setting `base_case` "" and the optional link `base_state` -> a `static` analysis; supports inherited from it when the
  modal analysis has none. A zero prestress (K_G = 0) gives the plain analysis bit for bit. With a prestress the shift is
  1e-6 min(K_ii / M_ii): near the critical load K + K_G is near singular, and the 1e-9 shift lost the Sturm count (measured at 98 %).
- A compression above the critical load makes K + K_G indefinite: error "above the critical load".
- Bolts ([connections: bolt](connections.md#bolt)): the analysis eliminates the same constraint equations as `static`
  (`feab/analyses/_space.py`). K = T^T K T with the bolt beams. M = T^T M T of the tet10 mass, plus the consistent
  beam mass of each bolt shank and the rigid masses of its head, nut and washers on its extra nodes. The rigid bearing
  faces add no mass of their own. A free body whose modes fail the residual check is solved again with the shift x 100
  (at most twice, `info["shift_retries"]`; heavy masses on rigid faces need it). The rigid motions r
  are the reduced motions with T r = the rigid motion of the mesh, so Gamma, the effective masses and the total mass
  include the bolt mass. The preload does not change K. With a prestress, K_G is the K_G of the joint state
  (setting `include_preload` 1: preload case + load case; 0: the load case alone).

### Checks
Residual of every elastic pair (1e-8, or backward error 1e-12), Sturm completeness, density of every material.
With bolts and a prestress: the base state and the modal analysis must have the same bolts.

### Validation
- `tests/test_modal.py::test_sparse_path_equals_the_dense_solution`: rtol 1e-8 (measured 6e-10), effective masses 1e-7.
- `tests/test_modal.py::test_cantilever_against_beam_theory_and_the_repeated_pair`: f1 to 2 % of Euler-Bernoulli; the repeated pair to 2e-3; effective mass of the pair 0.613 +- 0.03.
- `tests/test_modal.py::test_free_body_has_six_rigid_modes`: rigid effective mass = mass to 1e-6.
- `tests/test_modal.py::test_the_slow_bending_modes_of_a_slender_free_strip_are_not_rigid`: 1 x 10 x 300 mm, 59 / 163 / 319 Hz to
  0.5 % of Euler-Bernoulli; `test_two_separate_free_bodies_have_twelve_zero_modes`.
- `tests/test_modal.py::test_all_modes_sum_to_the_total_mass`: rtol 1e-9.
- `tests/test_modal.py::test_axial_mode_of_a_fixed_free_bar`: frequency 1 %, mass share 8/pi^2 to 2 %.
- `tests/test_prestress.py::test_stress_stiffening_follows_the_axial_force`: pinned column, f^2 = f0^2 (1 - N / N_cr) for N / N_cr = -0.5, 0.5, 0.9
  with N_cr from `buckling` on the same mesh, rtol 5e-4 (measured 1e-4); `test_frequency_goes_to_zero_at_the_critical_load` (98 %: 1 %);
  `test_zero_prestress_is_the_plain_analysis_exactly`; `test_plain_frequency_against_beam_theory` (measured -0.1 %).
- `tests/test_fe_bolt_eigen.py::test_modal_with_a_bolt_equals_the_dense_reduced_pencil`, `test_free_bolted_assembly_total_mass_and_rigid_modes`,
  `test_prestress_with_and_without_the_preload`: see [connections: bolt](connections.md#bolt).

### Sources
1. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.
2. T. Ericsson, A. Ruhe: Mathematics of Computation 35 (152), 1251-1268, 1980.
3. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10 March 2026 (rigid-body modes, effective mass). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
4. S. P. Timoshenko, D. H. Young, W. Weaver: Vibration Problems in Engineering, 4th edition. Wiley, 1974 (beam with an axial force: f^2 = f0^2 (1 + N / N_cr) for a simply supported beam). (not verified)

## harmonic

### Purpose
Steady sine response to forces or to a sine base excitation over a frequency range: envelopes of the displacement amplitude,
the von Mises stress and the absolute acceleration.

### Method
Two independent methods that check each other:
- `modal` (default): u(omega) = sum_j phi_j q_j + r, q_j = p_j / d_j(omega),
  d_j = lambda_j (1 + i eta) - omega^2 + i omega (2 zeta omega_j + a + b lambda_j).
  r = K^-1 F - sum_j phi_j p_j / lambda_j is the static (mode-acceleration) correction for the truncated modes [1].
- `direct`: (K (1 + i eta) + i omega (a M + b K) - omega^2 M) u = F at every frequency; one symbolic analysis, one
  complex LDL^T factor per frequency (rslab `SymmetricSweep`).
Base excitation: all supported DOFs move together (a rigid table); u is relative to the base; the load is -M r a_b.
The static correction carries the stiffness-proportional damping of K: r / (1 + i (eta + omega b)). It is quasi-static,
so this is the damping the direct method gives it.
FE bolts ([connections: bolt](connections.md#bolt)): K, M and the loads of the reduced unknowns of u = T w + c, the same
as the basis. The response is a linear perturbation about the static state of the bolt. The bolt section forces
(N, Vy, Vz, T, My and Mz at both ends) are linear in w: their complex amplitudes are a response quantity like the
stresses. Total axial force = N_static +/- the amplitude.
The largest von Mises stress over a period of the complex stress s = a + i b is
sqrt((A + B)/2 + sqrt(((A - B)/2)^2 + C^2)) with A = vm^2(a), B = vm^2(b), C = the bilinear form of a and b.

### Why this option
- Mode superposition is cheap: one factor of K, everything else is small.
- The static correction keeps the quasi-static part of the truncated modes, so the response is correct also below the first mode.
- The direct method has no truncation and checks the modal method; a modal damping ratio does not exist there.
- The static correction with the damping of K: without it the correction is real, and the phase of a quantity that
  the high modes carry (a bolt force in a bonded joint) is wrong. Measured on the bolted plates with eta = 0.02: the
  imaginary part of N was 10 times too small.
- Bolt forces as a perturbation: the model is linear, so the preload does not change K. The total force tells if the
  joint stays closed.

### Internal procedure
- Settings: `f_min`, `f_max` (required), `points` 200, `spacing` log, `method` modal, `damping` 0.01, `eta` 0, `rayleigh_a` 0, `rayleigh_b` 0, `base_case` "".
- Frequency grid: the base grid plus 7 points around every mode, f_j (1 + z x), x = -3, -1, -0.5, 0, 0.5, 1, 3,
  z = max(zeta, eta/2, 1e-4).
- Excitation `sine_base`: a constant level g or a table (Hz, g) interpolated in log-log; zero outside the table.
- Supports come from the basis analysis ([links: supports_inheritance](links.md#supports_inheritance)).
- The convention of the base motion is that of CalculiX and FEA Studio: the mass coupled to supported DOFs is not loaded.
- Absolute acceleration = -omega^2 u + base acceleration, in g (9810 mm/s^2).
- Probes ([probes](#probes)): the complex response at every frequency, the transmissibility in g per g.
- FE bolts (`feab/analyses/_space.py`, `_response.System`): the analysis takes the connections of its basis when it has
  none of its own ([links: supports_inheritance](links.md#supports_inheritance)). The mode shapes of the basis keep the
  mesh DOFs only. The extra unknowns (displacement and rotation of every rigid face) come back by least squares on the
  dependent rows (exact: the face nodes follow u_ref + theta x (x - p)). Bolt forces of the modes and of the static
  correction: local end forces T_b K_b u_e of the beam. `modal`: B(omega) = sum_j B_j q_j + B_r W / (1 + i (eta + omega b));
  `direct`: B of the solution. Stored per bolt: `forces` (frequencies x 8 x cases, complex).
- Static state of the bolts: link `base_state` (optional) -> a static analysis; N_static = its preload case + the case
  `base_case` ("" = the preload case alone). Without the link: F_V of the bolt (no shear, no bending).
  `info["bolt_preload"]` says the source.
- Summary per bolt and case (`summary()["bolts"]`): `F_axial_amplitude` (largest over the frequencies) and its
  frequency, `F_shear_amplitude`, `M_bending_amplitude` (largest over the phase and the two ends),
  `M_torsion_amplitude`, the static state, `F_axial_max`, `F_axial_min`. Command `bolt_curves(analysis, bolt, case)`:
  magnitude and phase per frequency.

### Checks
- Prescribed displacements are refused (use `sine_base`).
- `direct` with damping > 0 is refused (use eta or Rayleigh).
- Warning when the basis carries less than 90 % of the mass in an excited direction (NASA-STD-5002B goal [3]).
- The basis must be of this model: with the K and M of the response analysis K phi = lambda M phi (relative residual 1e-4 or
  backward error 1e-10) and phi^T M phi = 1 (1e-4) for every mode, else an error (for example own supports without the point
  mass of the modal analysis).
- A prestressed basis (K + K_G): the state of K_G is stored with the modes, and the response analysis (static correction,
  direct solution) uses the same K + K_G.
- FE bolts: a basis with other bolts than the analysis, or mode shapes that do not follow the rigid faces (relative
  fit residual above 1e-6): error. A base state with other bolts or without the case `base_case`: error.
  N_static - amplitude < 0: warning (the joint can separate; the linear model with bonded parts is not valid there).

### Validation
- `tests/test_response.py::test_modal_superposition_equals_the_direct_solution`: all curves rtol 1e-7, von Mises rtol 1e-7.
- `tests/test_response.py::test_truncated_basis_with_static_correction_matches_direct`: displacement rtol 2e-3, acceleration 1e-2.
- `tests/test_response.py::test_low_frequency_sine_is_the_static_inertia_load`: 0.1 Hz response = static 1 g load to 1e-5.
- `tests/test_response.py::test_a_basis_of_another_model_is_refused`: a lost point mass is an error, the same features again
  give the inherited result to 1e-9.
- `tests/test_response.py::test_the_response_on_a_prestressed_basis_has_its_stiffness`: a strip under tension, 6 modes: the
  quasi-static tip deflection = the sum of the prestressed modes to 2e-3.
- `tests/test_fe_bolt_dynamics.py::test_harmonic_bolt_force_modal_equals_direct`: two bonded plates with an M10, 30
  modes, 100 ... 6000 Hz (f1 = 20.7 kHz), eta 0.02: N modal = direct to 1e-3 (measured 6e-4; 10 modes 3.6e-3: the bolt
  force is carried by the high modes), shear and bending to 1e-4, 1e-5 at 100 Hz.
- `tests/test_fe_bolt_dynamics.py::test_harmonic_low_frequency_bolt_force_is_the_static_one`: 0.5 Hz, axial and
  transverse forces: N, shear and bending = the static bolt forces of the same load (measured 4e-10, limit 1e-6).
- `tests/test_fe_bolt_dynamics.py::test_base_state_gives_the_static_state_and_a_separation_warning`: N_static = preload
  case + `base_case` of the linked static analysis to 1e-12; a load with an amplitude above N_static gives the warning.
- `tests/test_fe_bolt_dynamics.py::test_the_mode_shapes_are_recovered_in_the_reduced_unknowns`: K phi = lambda M phi of
  the recovered reduced shapes to 1e-7, phi^T M phi = 1 to 1e-9.

### Sources
1. R. E. Cornwell, R. R. Craig, C. P. Johnson: On the application of the mode-acceleration method to structural engineering problems. Earthquake Engineering and Structural Dynamics 11 (5), 679-688, 1983.
2. R. W. Clough, J. Penzien: Dynamics of Structures, 2nd edition. McGraw-Hill, 1993 (modal superposition, Rayleigh damping). (not verified)
3. NASA-STD-5002B, section 4.9.1.2: effective mass totals "often above 80 percent, with a goal of being greater than 90 percent". NASA, 10 March 2026.

## random_vibration

### Purpose
RMS (1-sigma) response to a stationary random base acceleration given by its acceleration spectral density (PSD).

### Method
For every output the complex transfer function H(f) per unit base acceleration comes from mode superposition with the static correction.
The variance is integral |H(f)|^2 S(f) df by the trapezoidal rule. Several `random_base` excitations of one case are
uncorrelated (their variances add). The von Mises RMS is the Segalman equivalent sqrt(E[sigma^T P sigma]) [2]:
the integral of vm^2(Re H) + vm^2(Im H) times S(f).
FE bolts: the transfer function of every bolt section force H_B(f) = sum_j B_j H_j + B_r / (1 + i (eta + omega b)), as
`harmonic`. Its PSD is |H_B|^2 S(f), its RMS the square root of the integral. The shear RMS is sqrt(var Vy + var Vz),
the bending RMS sqrt(var My + var Mz) of the worse end (the same quadratic form as the von Mises RMS).

### Why this option
- The frequency-domain method is exact for a linear system and a stationary Gaussian input.
- The von Mises RMS by Segalman is rigorous; a von Mises of the RMS components is not.
- A single-mode Miles estimate [1] is only a check; the method takes all modes and the static correction.

### Internal procedure
- Settings: `f_min` 0, `f_max` 0 (0 = the range of the PSD tables), `points` 200, `spacing` log, damping as `harmonic`, `base_case` "".
- Grid: the base grid plus 41 points around every mode, f_j (1 + z x) with x = 2 tan(t), t from -1.45 to 1.45:
  the peaks are only about 2 z f_j wide, z = zeta + eta / 2 + a / (2 w_j) + b w_j / 2 of each mode (all damping settings).
- Results are 1-sigma; the summary also gives 3-sigma (`max_3sigma`). `input_grms` = sqrt(integral S df) per case.
- Fields: `u_rms_mm`, `von_mises_rms_MPa`, `acc_rms_g`; curves `input_psd_g2Hz`, `max_acc_psd_g2Hz`.
- Moments `vm_eq` (n, 4, nc): m0, m1, m2, m4 [MPa^2 Hz^p] of the equivalent von Mises stress process, for spectral fatigue ([fatigue](../../../modules/feab-fatigue/docs/en.md#fatigue)).
- The absolute acceleration transfer -omega^2 H + d is dimensionless (g per g of the base), so it multiplies the input PSD in g^2/Hz directly.
- Probes ([probes](#probes)): the response PSDs at every frequency, RMS, 3-sigma and the Miles lines in the summary.
- FE bolts: the reduced system, the static state and the links as `harmonic`. Stored per bolt: `psd` (frequencies x 8 x
  cases) [N^2/Hz, (N mm)^2/Hz]. Summary: `F_axial_rms`, `F_axial_3sigma`, `F_shear_rms`, `M_bending_rms`,
  `M_torsion_rms`, the static state, `F_axial_max` / `F_axial_min` = N_static +/- 3 sigma.

### Checks
- Forces in a case are refused (random base excitation only).
- The 90 % effective-mass warning as `harmonic`.
- FE bolts: as `harmonic`; the separation warning uses N_static - 3 sigma.

### Validation
- `tests/test_response.py::test_random_tip_rms_against_the_single_mode_formula`: tip RMS to 3 % of the single-mode formula; `input_grms` to 1e-3.
- `tests/test_response.py::test_random_acceleration_below_the_first_mode_equals_the_input`: below the first mode the structure moves
  with the base: tip acceleration RMS = input grms to 1 %, largest acceleration PSD = input PSD to 2 %.
- `tests/test_response.py::test_the_random_response_does_not_depend_on_the_grid`: 150 and 3000 points, Rayleigh a, b or eta: 0.5 %.
- `tests/test_fe_bolt_dynamics.py::test_random_bolt_psd_is_the_harmonic_transfer_and_its_rms_the_integral`: the bolt
  PSD = |N per g of the harmonic analysis|^2 x S at the common frequencies to 1e-9; the RMS = sqrt of the trapezoid
  integral of the PSD to 1e-12.

### Sources
1. J. W. Miles: On structural fatigue under random loading. Journal of the Aeronautical Sciences 21 (11), 753-762, 1954.
2. D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field: An efficient method for calculating RMS von Mises stress in a random vibration environment. Journal of Sound and Vibration 230 (2), 393-410, 2000.
3. NASA-STD-5002B, section 4.9.1.2 (effective mass goal 90 %). NASA, 10 March 2026.

## response_spectrum

### Purpose
Peak response to a base shock given by its shock response spectrum (SRS).

### Method
Mode j responds with the peak modal displacement |Gamma_j . d| SRS(f_j) / omega_j^2 (the SRS read as pseudo-acceleration).
The modal peaks combine by SRSS or by CQC with the correlation of Der Kiureghian [1, 2]:
rho_ij = 8 zeta^2 (1 + r) r^1.5 / ((1 - r^2)^2 + 4 zeta^2 r (1 + r)^2), r = omega_j / omega_i.
The missing mass (what the computed modes do not carry) is the static correction times the zero-period acceleration (the SRS
at its highest frequency); it is added by SRSS.
FE bolts: every bolt section force combines like a stress component (modal peaks B_j times the signed modal peak,
SRSS or CQC, plus B_r ZPA by SRSS). Shear peak = sqrt(Vy^2 + Vz^2) of the combined components, bending peak the same of
the worse end.

### Why this option
- The response spectrum method is the standard fast estimate for shock; CQC is correct also for close modes.
- The missing-mass term keeps the quasi-static part of the truncated modes.

### Internal procedure
- Settings: `combination` srss, `damping` 0.05 (only for CQC; the Q of the SRS should match it), `base_case` "".
- Displacements and stress components combine per component; von Mises is taken of the combined components
  (common practice; the signs of the components are lost).
- Several `shock_base` directions of one case combine by SRSS.
- The SRS table is interpolated in log-log. Above the table a mode has the value of the highest frequency (ZPA: it follows the
  base). Below the table the first slope goes on (a table that falls there: its first value), with a warning when an excited
  mode lies there: give the SRS from a lower frequency.
- Probes ([probes](#probes)): peak values by the same combination, the peak absolute acceleration in g.
- FE bolts: the reduced system, the static state and the links as `harmonic`. Stored per bolt: `peak` (1 x 8 x cases).
  Summary: `F_axial_peak`, `F_shear_peak`, `M_bending_peak`, `M_torsion_peak`, the static state, N_static +/- the peak.

### Checks
Forces in a case are refused. The 90 % effective-mass warning as `harmonic`. FE bolts: as `harmonic`; the separation
warning uses N_static - the peak.

### Validation
- `tests/test_response.py::test_shock_tip_against_the_dominant_mode`: SRSS tip displacement to 3 % of the dominant mode; CQC = SRSS to 1 % for separated modes.
- `tests/test_response.py::test_a_shock_spectrum_above_the_first_mode_still_loads_it`: a flat SRS from 10 Hz and from 500 Hz (above
  the first mode) give the same displacement; the second one with a warning.
- `tests/test_fe_bolt_dynamics.py::test_srs_bolt_peak_is_the_hand_mode_combination`: 4 modes, SRSS: the bolt axial peak
  = the hand combination of the modal bolt forces and the missing mass from a separate sparse solve K^-1 (-M r) to 1e-6;
  the modal loads = -Gamma_z of the basis to 1e-9.

### Sources
1. A. Der Kiureghian: A response spectrum method for random vibration analysis of MDF systems. Earthquake Engineering and Structural Dynamics 9 (5), 419-435, 1981.
2. E. L. Wilson, A. Der Kiureghian, E. P. Bayo: A replacement for the SRSS method in seismic analysis. Earthquake Engineering and Structural Dynamics 9 (2), 187-192, 1981. (not verified)

## frame_static

### Purpose
Statics of frames and trusses without a mesh: node displacements, reactions, diagrams N, V, T, M and the extreme normal stress.

### Method
The exact spatial Timoshenko beam element [1] (local x = member axis, y and z = principal axes):
axial EA/L, torsion GJ/L (J = Saint-Venant constant), bending in the planes xy and xz independently with
phi = 12 EI / (G A_s L^2). One element per straight member is exact for nodal loads, linear distributed loads and temperature.
Equivalent loads of a linear q: integral N^T q dx with the Timoshenko shape functions (3 Gauss points, exact to degree 5).
Hinges (released end forces): static condensation K* = K_rr - K_rc K_cc^-1 K_cr.
Diagrams come analytically from the end forces (N, V quadratic, M cubic, displacements to degree 5), sampled uniformly plus at every V = 0.

### Why this option
- The exact element needs no subdivision, so the system is small and the diagrams are exact.
- Shear deformation is included by default (`Frame.shear`); A_s = infinity gives Euler-Bernoulli.

### Internal procedure
- Settings: `samples` 21 per member (fewer for frames above 150 or 600 members: 11 or 7).
- Shear areas: [analytic: shear_areas](analytic.md#shear_areas). Shear centre = centroid, no warping.
- Arcs: chords of at most `arc_angle` (default 2 degrees), at least 8 segments (error O(h^2)).
- The section axis z without a given `up` is the global Z; a member within 18 degrees of the vertical (|x_z| >= 0.95) takes the
  global X, so the section turns when a member passes this limit. Give `up` for inclined columns.
- A released torque at the end of an arc is condensed in the end element like a hinge (the torque changes along an arc with the
  bending). The end element is a chord, so the error falls with its length: a quarter circle in steps of 2 degrees has a largest
  torque off by 8 %, in steps of 0.5 degrees by 2 %.
- Straight members without torsion (truss, released torsion) get J = 0; their interior nodes get a spring along the member axis
  of the largest rotational stiffness, so the spin mode has stiffness (`_spin_penalty`). The solution does not change.
- Temperature: axial alpha dT and curvature alpha dT_g / h (h = depth of the section outline).
- One rslab factorization in float64 for all cases, refinement to 1e-14 (at most 5 steps).
- A mechanism is reported with its node: three inverse iterations on K + 1e-8 diag(K) find the largest free motion.

### Checks
- Global force and moment balance with the exactly integrated loads: imbalance above 1e-6 is an error. The scale has a floor of
  1e-9 max(EA) (the force of a strain 1e-9).
- The nodal residual of the free translations is reported (`node_residual`).
- A node not held at all, a load on a node that no member carries, released forces that exclude each other: error with the name.

### Validation
`tests/test_frame_cases.py`: F1 cantilever with shear and torsion to 1e-9; F2 simple beam to 1e-9; F3 portal frame (slope-deflection) to 1e-5;
F4 quarter arc against Castigliano 2e-4 (0.5 degree chords) and 2e-3 (2 degrees); F5 truss to 1e-10; F6 Gerber beam 1e-10;
F10 rotated section and rotational spring 1e-10; F11 spatial frame node equilibrium 1e-10; F14 temperature 1e-12.
`tests/test_frame.py`: stiffness = strain energy (rtol 1e-11), rigid-body null space, hinge condensation (3qL/8 to 1e-12), mechanism message.

### Sources
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, New York, 1968 (Dover reprint 1985).
2. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
3. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, 2012.

## frame_modal

### Purpose
Natural frequencies of a frame.

### Method
K phi = lambda M phi with the consistent Timoshenko mass: translation rho A, rotary inertia rho I, torsion rho (I_y + I_z),
integrated with 4 Gauss points (exact to degree 7). The mass is not exact on one element (error O(h^2)), so straight members
are divided into `segments` elements. The eigen driver is the one of `modal` ([solvers: arpack](solvers.md#arpack)).

### Why this option
The same driver as `modal` gives the Sturm-proved completeness also for frames (the older FEA Studio code used plain `eigsh`).

### Internal procedure
- Settings: `modes` 10, `segments` 8. Dense LAPACK up to 900 free DOFs.
- A held frame is factored first: a mechanism is reported with its node.
- A frame without supports and springs is a free body: 6 more modes, shift 1e-6 min(K_ii / M_ii), rigid when
  lambda < 1e-8 max(K_ii / M_ii) of the matrix without the spin penalty.
- Participation, effective masses and the total mass as in `modal` (free DOFs, rotations about the origin).

### Checks
Residual of every elastic pair, Sturm completeness, density of every section material.

### Validation
- `tests/test_frame_cases.py::test_f7_natural_frequencies_of_a_simple_beam`: 1e-4, 1e-3, 5e-3 for the first three bending modes; torsion 3e-3.
- `tests/test_frame_cases.py::test_f12_torsional_frequency_converges_with_order_two`: error ratio 4.0 +- 5 % between 8 and 16 elements.
- `tests/test_frame.py::test_modal_simply_supported_timoshenko_and_buckling_euler`: Timoshenko frequency to 2e-4.

### Sources
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968.
2. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.

## frame_buckling

### Purpose
Linear buckling of a frame: load factors of the one reference load case and the buckling shapes.

### Method
(K + lambda K_G) phi = 0. K_G = integral N(x) N_v'^T N_v' dx with the Timoshenko functions (3 Gauss points), N positive in tension.
A compressed member has a negative K_G, so the driver solves K phi = lambda B phi with B = -K_G as
B phi = nu K phi, lambda = 1/nu, largest nu first. The Sturm count reads the inertia of K + sigma K_G: its negative
pivots are the number of load factors in (0, sigma). The Timoshenko functions give the Engesser shear correction [2] automatically.

### Why this option
- The own geometric stiffness over the shared eigen driver gives a proved set of the lowest load factors.
- The older FEA Studio check with MYSTRAN did not converge for spatial frames with bending-torsion modes.

### Internal procedure
- Settings: `modes` 4, `segments` 8, `torsion` 0 (1 adds the term N (I_y + I_z) / (A L) of St. Venant torsion).
- Exactly one load case (the reference load); its statics run first.
- Only lambda > 0 are reported; lambda < 0 would reverse the load.
- Shapes are scaled to max |translation| = 1.
- Limits: linear (no imperfections, no plasticity), no warping, no lateral-torsional modes. Check the members by EN 1993-1-1, 6.3 as well.

### Checks
No member in compression (N < -1e-12 max |N|): error. No positive load factor: error. Residual of every pair.

### Validation
- `tests/test_frame_cases.py::test_f13_column_buckling`: Euler beta = 1, 2, 0.699 (20.19 EI/L^2) and Engesser, 1e-3 to 1e-4 by subdivision.
- `tests/test_frame_cases.py::test_f9_buckling_euler_with_engesser`: 2e-4.
- `tests/test_frame.py::test_buckling_without_compression_is_an_error`.

### Sources
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968 (geometric stiffness).
2. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2nd edition. McGraw-Hill, 1961 (section 2.17, effect of the shearing force on the critical load).
3. EN 1993-1-1:2005 Eurocode 3: Design of steel structures - Part 1-1: General rules and rules for buildings, clause 6.3.

## model_check

### Purpose
Quality checks of a solid model before it is used for loads: mass properties, free-free modes, strain energy of rigid
motions (NASA-STD-5002B 4.9.3.1 [LAR 69] a, b, c, d), unit 1 g reactions, and the quality of a linked modal basis.
One run gives a table: each check has a value, a limit, a status (pass, fail, warning, not applicable), the reference and an explanation.

### Method
- Mass properties: rigid mass matrix R^T M R of the consistent mass of all DOFs (supports ignored), R = six rigid motions
  about the origin. It gives the mass, the CG, the inertia tensor about the origin and about the CG, and the principal moments.
- Free-free modes: the lowest 6 + `free_modes` modes of the unconstrained model (the eigen driver of `modal`).
  The rigid frequencies are the Ritz values of K on the 6 lowest computed vectors.
- Strain energy: 0.5 r^T K r and |K r| of six unit rigid motions (1 mm, 1 rad about the CG), K without supports.
- Unit 1 g: statics with the supports under 9810 mm/s^2 in X, Y and Z; the sum of the reactions against the weight.
- Modal basis (link `basis`, optional): cumulative effective mass per direction; highest mode against 1.5 x `cutoff_Hz`.
- Grid point singularities: DOFs of the unconstrained K with no stiffness.
- Unit temperature (thermo-elastic check of ECSS-E-ST-32-03): the model on an isostatic 3-2-1 support (node a: x, y, z;
  node b far from a: the two components across a-b; node c far from the line a-b: the component along the normal of the
  plane a-b-c; nodes tied by constraint equations are not used; supports and springs ignored) under a uniform +1 K with
  the alpha of every material (tet10 thermal forces of `static`). A model of one alpha expands freely, so the largest von
  Mises stress must be below 1e-6 x E alpha dT.

### Why this option
The checks of NASA-STD-5002B find modelling errors that a load analysis does not show: wrong mass, grounding (a rigid
motion that stores energy), mechanisms (more than 6 zero modes) and an incomplete modal basis. One analysis type keeps them
together with their references, so the report can quote them. The 1 g check is not in the standard; it is common industry practice
and it finds load paths to ground that the supports do not see. The unit temperature check (ECSS-E-ST-32-03) finds
elements that do not expand with the structure: rigid faces of point masses (RBE2), rigid connections, bolts and
constraint equations inside the model (in a Nastran model typically a RBE2 with alpha 0).

### Internal procedure
- Settings: `free_modes` 4, `target_mass` 0 t (0 = no check), `mass_tol` 0.01, `target_cg_x/y/z` 0 mm, `cg_tol` 0 mm
  (0 = no check), `cutoff_Hz` 0 (0 = no check). The analysis accepts a free body (`REQUIRES_SUPPORT` False).
- Rigid limit 1e-4 Hz (LAR 69 a). In float64 the rigid frequencies cannot go below the rounding floor of the stored K,
  f_floor = sqrt(eps max |r|^T |K| |r| / r^T M r) / (2 pi). A fine, stiff mesh has f_floor above 1e-4 Hz (steel, 10 mm
  tet10: about 1e-2 Hz). Then the limit is f_floor and the status is a warning, not a failure; the strain-energy check is the proof of no grounding.
- Fail: the number of modes below the limit is not 6, or the first elastic mode is below 1e3 x the limit (FEAB convention).
- Strain-energy limit: 1e-10 x max K_ii x max |r|^2 (energy) and 1e-10 x max K_ii x max |r| (force). This is the
  default of MSC Nastran GROUNDCHECK, not a NASA value.
- 1 g: weight W = m g with m from the mass properties; pass when |sum of reactions + sum of loads| / W <= 1e-6 in each direction.
  A model without supports gives "not applicable"; a mechanism gives a failure.
- Effective mass: the 90 % goal and the typical 80 % are a goal of the standard, not a requirement: a value below it is a warning.
  The basis must be fixed-base (LAR 26); a free-free basis gives a warning.
- Extra stiffness blocks of the discrete model (`arrays` `stiffness_conn`, `stiffness_blocks`) are added to K, so a spring to
  ground shows in the free-free, strain-energy and 1 g checks.
- Bolts ([connections: bolt](connections.md#bolt)): every check uses the reduced unknowns of the constraint elimination:
  K = T^T K T with the bolt beams, M = T^T M T plus the bolt mass (shank, head, nut, washers), the rigid motions mapped through T.
  The mass properties include the bolt mass (`bolt_mass_t`). The 1 g check also loads the bolt mass.
  A singular DOF of a rigid-body point is named as such.
- Unit temperature: `MATERIAL_DATA` = the session copies the material fields (alpha); fail = one alpha and a stress
  above the limit, with the node of the largest stress; warning = parts of different alpha (stressed by design); not
  applicable = no material with alpha. The bearing faces of FE bolts expand with their part and the bolt beams elongate
  by alpha L, as in `static` (offsets per 1 K: `con_th1_dof`, `con_th1_off`, `con_beam_gth1`); the rigid face of a point
  mass or of a rigid remote load does not expand, so the check finds it.

### Checks
Agreement of the mass matrix and the element integration (mass and CG to 1e-9; with bolts the integration adds the mass
of each bolt at its centre of gravity `cg_mm`); every check that cannot run gives a failure with the reason.

### Validation
- `tests/test_model_check.py::test_mass_properties_of_a_box_against_the_closed_form`: mass rho V, CG and inertia tensors (CG, origin) to 1e-9.
- `tests/test_model_check.py::test_free_free_six_rigid_modes_below_the_nasa_limit`: 6 rigid modes below 1e-4 Hz (coarse 2 m box).
- `tests/test_model_check.py::test_fine_stiff_mesh_is_at_the_rounding_floor_warning_not_failure`: rigid modes below f_floor.
- `tests/test_model_check.py::test_rigid_motion_strain_energy_is_zero`: energy below 1e-14 max K_ii max |r|^2.
- `tests/test_model_check.py::test_unit_gravity_reactions_equal_the_weight`: reactions = weight to 1e-9.
- `tests/test_model_check.py::test_grounded_model_fails_strain_energy_and_free_free`: a 1 N/mm spring to ground fails 3 checks.
- `tests/test_model_check.py::test_session_without_and_with_a_modal_basis`: optional link, effective mass, cutoff.
- `tests/test_fe_bolt_eigen.py::test_model_check_passes_on_the_bolted_assembly`: two bolted plates, mass = mesh + bolt to 1e-12,
  6 rigid modes, rigid-motion force ratio below 1e-12, 1 g reactions = weight with the bolt.
- `tests/test_model_check.py::test_unit_temperature_of_one_material_is_stress_free`: relative stress below 1e-9.
- `test_unit_temperature_finds_a_rigid_face_and_two_alphas`: a rigid point mass on the top face fails with the largest
  stress on that face; steel and aluminium parts bonded together give a warning.
- `tests/test_fe_bolt_eigen.py::test_unit_temperature_of_the_bolted_assembly_is_stress_free`: plates and M10 of one alpha pass.

### Sources
1. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10 March 2026, 4.9.3.1 [LAR 69] (model checks), 4.9.1.2 [LAR 51] (effective mass goal), 4.4.2.2 [LAR 26] (1.5 x cutoff). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
2. ATA Engineering: FEA model checking procedures (unit gravity, free-free modes); grounding webinar (GROUNDCHECK threshold 1e-10 x the largest diagonal stiffness). https://ata-e.com/resources/fea-model-checking-procedures (not verified against the MSC manual)
3. N. J. Higham: Accuracy and Stability of Numerical Algorithms, 2nd edition. SIAM, 2002 (rounding bound of a quadratic form).
4. ECSS-E-ST-32-03C: Space engineering - Structural finite element models. ESA-ESTEC, 2008 (model checks). (not verified)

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

## probes

### Purpose
The response at chosen points of the model, for example where an equipment unit sits on a panel. A probe is a point or
a selection of faces. It records curves only, not full fields. The analyses `harmonic`, `random_vibration`,
`response_spectrum`, `transient` and `explicit_dynamics` record probes.

### Method
- Point, `location` interpolate: the program finds the tet10 element that contains the point. Newton iterations on the
  curved element map give the local coordinates (r, s, t). The weights are the 10 shape functions N_i(r, s, t).
  The value of the probe is sum_i N_i v_i for every nodal quantity v.
- Point, `location` node: the nearest node, weight 1.
- Selection: the plain mean over the nodes of its faces. Corner and mid-side nodes have the same weight.
- The stress of a probe is the interpolated nodal (averaged) stress tensor. The von Mises stress is that of this tensor.
- Absolute acceleration in g = relative acceleration + base acceleration.

Per analysis type:
- `harmonic`: the complex value at every frequency (amplitude and phase): displacement, absolute acceleration, stress
  components. Von Mises: the largest value over the phase. Transmissibility = absolute acceleration / amplitude of the
  base input (g per g), and the input amplitude.
- `random_vibration`: one-sided PSDs at every frequency of the grid: displacement components, absolute acceleration
  components, stress components, and the von Mises equivalent PSD G_vm = (vm^2(Re H) + vm^2(Im H)) S(f), the quadratic
  form of Segalman [1], with the input PSD. RMS = sqrt of the trapezoidal integral over the same grid.
- `response_spectrum`: peak values at the probe by the combination of the analysis (SRSS or CQC) plus the missing mass.
  Peak absolute acceleration: mode j adds its pseudo-acceleration -phi_j p_j SRS(f_j); the missing mass adds
  (d + sum_j phi_j p_j) ZPA (p_j = -Gamma_j . d).
- `transient`, `explicit_dynamics`: the history at every time step dt, not only at the output frames: displacement,
  absolute acceleration, stress components and von Mises. The explicit sub-steps are not recorded.

### Why this option
- Interpolation with the shape functions gives the value at the point itself, between the nodes. The program reports
  a fallback to a node, so the user knows the point that the values belong to.
- The mean over a selection is the motion of a stiff unit that is fastened to a face.
- Curves only: a probe costs a few numbers per time step or frequency. The memory of the analysis does not increase
  with the number of probes in proportion to the mesh.
- The von Mises PSD by the quadratic form integrates to the Segalman RMS. A PSD of the von Mises value itself does not exist.
- The Miles formula [2] is a single-mode check of the RMS. It is not a result.

### Internal procedure
- Command `add_probe(analysis, name, point | selection, quantities, location, tolerance)`. It adds the feature `probe`
  (domain tool) to the list `probes` of the analysis. `quantities`: any of displacement, acceleration, von_mises,
  stress; default the first three.
- Discretization: one row of weights over the nodes per probe (CSR arrays `probe_ptr`, `probe_node`, `probe_w`) and a
  description per probe in `info["probes"]` (method, element, local coordinates, distance).
- A point just outside the mesh (a curved face beyond its chord, a rounding error) moves onto the nearest element when it
  is within the tolerance. Tolerance `tolerance` [mm]; 0 = 5 % of the size of the element next to the point. If this
  fails, the program uses the nearest node within the tolerance and the description says so (method "node").
- Time integrations: the probe displacement and acceleration are recorded at every step. The displacements of the
  element patch around the probe nodes are also recorded. At the end one stress recovery on that patch gives the
  stresses of all steps. The patch has all elements around the probe nodes, so the nodal averages are those of the
  whole mesh. A temperature change over time uses the change of each step.
- Results: `probes[name][key]`. Keys u_mm, acc_g, transmissibility, input_g, S_MPa, von_mises_MPa (`harmonic`,
  `response_spectrum`, `transient`, `explicit_dynamics`); u_psd_mm2Hz, acc_psd_g2Hz, S_psd_MPa2Hz,
  von_mises_psd_MPa2Hz, input_psd_g2Hz (`random_vibration`). Axis 0 = frequency, time step, or one row (peak values).
  Only the keys of the requested quantities are kept.
- Summary (`summary`): per probe and case the peaks with their frequency or time. Random: RMS, RMS of the components,
  3-sigma, peak PSD, and two Miles lines with Q = 1 / (2 zeta) at the PSD peak f_n of the probe:
  `grms` = sqrt(pi/2 f_n G_out(f_n) / Q) from the peak of the probe, `grms_sdof` = sqrt(pi/2 f_n Q G_in(f_n)).
  Owner decision (29. 11. 2026): the main check value is `grms`; the classic Miles line stays next to it as `grms_sdof`.
- Command `probe_curves(analysis, probe, quantity, case)`: the curves as JSON with 6 significant digits; complex values
  as magnitude and phase in degrees; a value that does not exist (no base input) is null.

### Checks
- A probe in an analysis type that does not record probes: error (`add_probe` and the discretization).
- Not exactly one of point and selection, an unknown quantity, a name used two times: error.
- A point outside the mesh by more than the tolerance: error.

### Validation
- `tests/test_probes.py::test_locate_interpolates_inside_and_refuses_outside`: the shape functions reproduce the point
  to 1e-10 mm; at a node the weight there is 1; a point 1e-4 mm outside moves onto the mesh; 10 mm outside: error.
- `tests/test_probes.py::test_harmonic_transmissibility_at_the_tip`: at 1 Hz |T| = 1 to 1e-4; at the first bending
  resonance |T| = Q Gamma phi of the single mode to 3 %; a probe at a node = the acceleration envelope there to 1e-9.
- `tests/test_probes.py::test_random_psd_of_a_probe_integrates_to_the_field_rms`: RMS of the probe PSDs (displacement,
  acceleration, von Mises) = the field RMS at that node to 1e-9; von Mises variance = m0; Miles `grms` = RMS of the
  first-mode band to 5 %.
- `tests/test_probes.py::test_response_spectrum_probe_at_a_node_equals_the_field`: displacement and von Mises = the
  fields to 1e-9; acceleration under a flat SRS = 100 g sqrt(sum (Gamma phi)^2 + (1 - sum Gamma phi)^2) to 1e-9 (SRSS), 2 % (CQC).
- `tests/test_probes.py::test_transient_probe_history_at_every_step_equals_the_frames` (`transient`, `explicit_dynamics`):
  at the output frames displacement and absolute acceleration = the fields to 1e-12, von Mises to 1e-9; the mean of a
  selection = the mean of its face nodes.
- `tests/test_probes.py::test_probe_refusals`, `tests/test_probes.py::test_probes_are_saved_with_the_project`.

### Sources
1. D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field: An efficient method for calculating RMS von Mises stress in a random vibration environment. Journal of Sound and Vibration 230 (2), 393-410, 2000.
2. J. W. Miles: On structural fatigue under random loading. Journal of the Aeronautical Sciences 21 (11), 753-762, 1954.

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

## topology

### Purpose
Topology optimization of solid parts: the stiffest layout of a given volume fraction under the supports and load
cases of the analysis (a concept for a bracket, a rib pattern, a lighter part), shown as the density field.

### Method
- SIMP with the modified interpolation E(x) = (x_min + (1 - x_min) x^p) E, element densities x in x_min ... 1, penalty p
  (setting `penalty`, 3) [1, 2].
- Objective: the compliance c = sum over the cases of F^T u; sensitivity dc/dx_e = -p x_e^(p-1) (1 - x_min) u_e^T K0_e u_e
  (K0_e = the solid element, `feab.kernel.assembly.element_energies`).
- Sensitivity filter (Sigmund) over the element centroids with H_ef = max(0, r - distance), r = `filter_radius` (0 = 1.5 x
  the edge of a regular tetrahedron of the mean element volume) [2].
- Optimality-criteria update with the move limit `move`, the Lagrange multiplier of the volume sum x_e V_e = f sum V_e by
  bisection; stop when the largest change of x is below `tolerance` or after `iterations`.
- Elements at loaded or supported nodes stay solid (`keep_boundary` 1); the start is uniform at the target volume.

### Why this option
- SIMP with OC and a sensitivity filter is the standard method of the literature (the 99-line code of Sigmund) and needs
  only the static solver and the element energies, both from the own kernel.
- The pattern of K and the symbolic factor are made once; every iteration refills the values (`Factorization.refactor`).
- The iterations need only the compliance sensitivities: from a float64 plan of 0.5 GB on they factor in float32 with
  refinement (`ITERATION_MIXED_GB`, the same convergence rule as every float32 solve); the final design is solved again
  by the plain rule (float64 when it fits).

### Internal procedure
- `feab/analyses/topology.py`: K assembled in parallel by `assemble_values` on the pattern made once, with the scaled
  elasticity of every element (one table row per element; no stored element matrices), the same supports and nodal loads as `static`; mechanical loads only (no temperature change, no constraint
  equations: the analysis type has no constraints capability).
- Loads of the mass (acceleration, rotation) are refused: gravity would act on the full body, not on the layout.
- Results `TopologyResults` = `StaticResults` of the final design (analysed once more after the last update) + `density`
  per node (mean of its elements, the viewer field 'density [-]'), `element_density`, `compliance` history.

### Checks
- volume_fraction outside (0, 1], no force, a temperature change, the kept elements alone above the volume: error.
- The equilibrium check of `static` on the final design.

### Validation
- `tests/test_topology.py::test_cantilever_layout`: a cantilever block 60 x 10 x 20 under a tip load: the volume fraction
  0.4 held to 1e-6, the compliance falls by more than 20 %, densities within x_min ... 1, the flanges (top and bottom)
  denser than the web zone; with volume fraction 1 the displacements equal the static solution (1e-9).
- `test_session_and_refusals`: the session runs it and the viewer has the density field; a volume fraction 1.5 is refused.
- `test_float32_iterations_give_the_float64_design`: float32 iterations give the densities of float64 iterations (1e-6)
  and the compliance history (1e-8); the final design is solved in float64.

### Sources
1. M. P. Bendsoe, O. Sigmund: Topology Optimization - Theory, Methods and Applications. Springer, 2003.
2. O. Sigmund: A 99 line topology optimization code written in Matlab. Struct. Multidisc. Optim. 21 (2001) 120-127.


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
