# Analyses: statics, heat, topology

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

Time curves (the field `curve`, the same shapes as the load-time curves of [transient](analyses_dynamics.md#transient)):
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
- A radiation ambient with a curve below absolute zero at a step: error. The curve fields: the checks of [transient](analyses_dynamics.md#transient).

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
