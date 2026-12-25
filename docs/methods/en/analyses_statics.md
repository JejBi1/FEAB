# Analyses: statics, heat, topology

Valid for all analysis types: every entry gives the defaults of its settings (command `set_settings`). A setting marked
"required" has no default; without it the solve stops and names the setting.

| Analysis types | Mesh | Where they run |
|---|---|---|
| all except `frame_*` | needed | in the compute worker, a process of its own |
| `frame_*` | none | in the main process |

- A memory failure or a cancel ends only the worker (`feab/analyses/worker.py`). The next solve starts a new one.
- One worker serves all solves of a session. Analyses on the same model share the stiffness, the mass and the symbolic
  analysis ([solvers: rslab](solvers.md#rslab)).
- The type `fatigue` is in the module [feab-fatigue](../../../modules/feab-fatigue/docs/en.md).

## static

### Purpose
Linear static analysis of solids: displacements, stresses and reactions of every load case.

### Method
```
K u = F + f_th        for every load case
```

K is the stiffness of the free DOFs ([kernel: constraint_elimination](kernel.md#constraint_elimination)), f_th are the
[thermal forces](kernel.md#thermal_strain).

Assumptions: linear elastic material, small displacements. A material is isotropic or
[orthotropic](kernel.md#orthotropic_material).

Temperature-dependent materials: E, nu and the secant alpha of every element at its mean temperature T_ref + dT, with one
stiffness per temperature field ([kernel: temperature_dependent_material](kernel.md#temperature_dependent_material)).

Setting: `equilibrium_tol` 1e-6, the limit of the equilibrium check (also of `shell_static` and `twod_static`).

### Why this option
All load cases are columns of one right-hand side and use one factorization. The solve per case costs much less than the
factor. CalculiX factors again in every step.

### Internal procedure
1. K without the supported DOFs; prescribed displacements go to the right-hand side.
2. One rslab factorization with the memory plan, one solve for all columns with refinement.
3. Stresses, internal forces, reactions and the equilibrium check.

- FE bolts add the load case of their preload. Load combinations are appended as cases.
- A [hex20](kernel.md#hex20) mesh is solved in CalculiX.

### Checks
- Imbalance above `equilibrium_tol`: `EquilibriumError`, no result. The message names the 3 nodes with the largest residual
  (coordinates, part, share of the total). When a few nodes hold most of it, the cause is a local defect, not a too strict
  limit: usually flat elements (`mesh_degenerate` of the setup check).
- Stiffness not positive definite (a free body, a mechanism): `SolverError`.
- Refused: no support; several temperature fields together with bolts, springs or load combinations.

### Validation

| Case | Deviation or limit |
|---|---|
| uniform tension | 1e-9, reaction 1e-10 |
| prescribed displacement, two cases in one solve | 1e-9 |
| gravity: reaction = weight | 1e-12, imbalance below 1e-10 |
| tip of a cantilever against beam theory with shear | 2 % |
| the same with Gmsh and the compute worker (slow) | 2 %, imbalance below 1e-8 |

The last row: `tests/test_session.py`, the others: `tests/test_static.py`.

### Sources
1. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014. (not verified)
2. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.

## heat

### Purpose
Steady heat conduction: temperatures, heat flux and the heat flow of every boundary condition.

### Method

| Boundary condition | Meaning |
|---|---|
| `temperature` | prescribed temperature |
| `convection` | film coefficient h and ambient temperature |
| `radiation` | emissivity 0 to 1, to a large ambient that the face sees completely (view factor 1); nonlinear |
| `cavity_radiation` | radiation between faces with view factors and shadowing, optionally open to space; nonlinear ([kernel](kernel.md#cavity_radiation)) |
| `contact_conductance` | heat between two parts that are not bonded ([kernel](kernel.md#contact_conductance)) |

| Load of a case | Meaning |
|---|---|
| `heat_flux` | W/m^2 on faces |
| `heat_flow` | W, spread by area |
| `heat_generation` | W in parts, uniform per volume |
| `solar_load` | sunlight ([kernel](kernel.md#solar_load)) |
| `orbit_load` | an orbit, module [feab-space](../../../modules/feab-space/docs/en.md) |

Shell parts: [shells: shell_heat](shells.md#shell_heat).

```
(K + H) T = Q + h T_a integral N dA + f_r(T)
f_r,i = integral N_i eps sigma (T_a^4 - T^4) dA        T in K
```

K is the conductivity, H the film matrix, Q the heat loads, f_r the radiation to the ambient [1, 2]
([kernel: radiation_film](kernel.md#radiation_film)).

Without radiation all load cases use one factorization. With radiation the load cases do not superpose, and each has its
own Newton iteration [3]:

```
(K + H + H_r(T)) dT = r(T)        H_r = integral 4 eps sigma T^3 N N dA
```

With a temperature-dependent k(T) the same loop uses the secant (Picard) matrix K(T) of every iterate
([kernel](kernel.md#temperature_dependent_material)).

Results: T [degC], q [W/m^2] and the heat flows [W] of the conditions, positive into the body. There are no settings.

### Why this option
- Without radiation the problem is linear, symmetric and positive definite: one rslab factor solves it.
- Newton with the exact tangent converges quadratically near the solution. For T > 0 K the tangent is symmetric positive
  definite with the pattern of K: one symbolic analysis serves all iterations.
- The tangent of `cavity_radiation` is dense. The correction therefore comes from GMRES with the factored sparse tangent as
  the preconditioner.

### Internal procedure
- Start: the highest known temperature (prescribed, ambients, space of an open cavity) in every free node.
- A line search halves the step until the residual and |r|_1 fall and no face point is at or below 0 K.
- At most 50 iterations. Converged when the last correction is at most 1e-6 K and

```
|r|_1 / (sum |b| + sum |K T| + sum |f_r| + gross radiation heat of the faces) <= 1e-10
```

- Newton without k(T) also ends after 4 iterations in a row below the residual limit (rounding of the correction).
- `info["nonlinear"]`: iterations, residual, factorizations. `info["cavity_radiation"]`: statistics of the cavities.

### Checks
- Heat balance above 1e-6: `HeatBalanceError` ([kernel: equilibrium_checks](kernel.md#equilibrium_checks)). The balance and
  the heat flows contain the radiation.
- Newton without convergence, or a failed line search: `NonlinearError` with the load case.
- Refused: no condition that sets the temperature level. `temperature`, `convection`, `radiation` or an open cavity sets it;
  radiation alone is enough, `contact_conductance` is not.
- Refused: a material without k; a temperature table of k or cp on a shell part.

### Validation

| Case | Deviation | Limit |
|---|---|---|
| linear conduction | | T and flux 1e-9, balance 1e-10 |
| heat generation (parabola) | | T and total heat 1e-9 |
| convection in series | | 1e-9 |
| plate that radiates from one face, against k (T1 - Ts)/L = eps sigma (Ts^4 - Ta^4) | T 4e-12 K, 3 Newton iterations | T 1e-6 of the drop, heat flows 1e-6 |
| radiation and convection on one face: surface temperature | | 1e-6 |
| radiation alone: radiated heat = generation | | 1e-9, balance 1e-9 |

The first three rows: `tests/test_heat.py`, the others: `tests/test_radiation.py`.

### Sources
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.
2. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6th edition. Wiley, 2007 (radiation exchange of a small surface with large surroundings). (not verified)
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nonlinear heat transfer, Newton-Raphson iteration). (not verified)
4. E. Tiesinga, P. J. Mohr, D. B. Newell, B. N. Taylor: CODATA recommended values of the fundamental physical constants: 2018. Reviews of Modern Physics 93, 025010, 2021 (sigma = 5.670374419e-8 W/(m^2 K^4), exact).

## transient_heat

### Purpose
Transient heat conduction with a constant step: temperatures at the output times. The boundary conditions and loads are
those of [heat](#heat); here they can change over time.

| `theta` | Scheme | Use |
|---|---|---|
| 1 (default) | implicit, backward Euler, first order | slow processes, fine meshes; damps the start-up jump |
| 0.5 | implicit, Crank-Nicolson [2], second order | more accurate; oscillates after a sudden jump |
| 0 | explicit, forward Euler | no factorization; the critical step falls with the square of the element size |

The step of the implicit scheme depends only on the accuracy you need.

| Setting | Default | Meaning |
|---|---|---|
| `end_time` | required | a whole number of steps (relative tolerance 1e-9) |
| `dt` | required | step |
| `theta` | 1.0 | scheme: 0, or 0.5 to 1 |
| `frames` | 10 | output times, equally spaced, plus t = 0 |
| `initial_temperature` | 20 degC | start of every load case |
| `max_substeps` | 1e6 | explicit: most sub-steps in one step dt |

### Method
Implicit, 0.5 <= theta <= 1, stable for every step [1], with the consistent capacity M:

```
(M/dt + theta K) T_n+1 = (M/dt - (1 - theta) K) T_n + theta F(t_n+1) + (1 - theta) F(t_n)
```

Without radiation and k(T), one factorization serves all steps and cases.

Explicit, with the lumped (HRZ) capacity C_L:

```
T <- T + h C_L^-1 (F - K T)        stable for h < 2 / lambda_max(C_L^-1 K)
```

The program splits dt into equal sub-steps h below 0.9 times the critical step ([kernel: mass](kernel.md#mass)).

Time curves: without a curve a value acts from t = 0 and is constant. The field `curve` has the shapes of
[transient](analyses_dynamics.md#transient).

| Feature | a(t) multiplies |
|---|---|
| `heat_flux`, `heat_flow`, `heat_generation`, `solar_load` | the load |
| `temperature` | the prescribed temperature |
| `convection`, `radiation` | the ambient temperature |
| `cavity_radiation` | the space temperature |

- `orbit_load` makes its own periodic curves.
- A `table` with the value 1 gives the temperatures directly in degC. A mean with an oscillation is a `table` too.
- The steady analysis `heat` ignores the curves (factor 1).
- When two supports hold the same node, the last one sets its temperature and curve.
- The explicit scheme takes all values at the start of each sub-step.
- A prescribed temperature g(t) gives in the implicit scheme this load on the free nodes (f = free, c = prescribed):

```
- K_fc (theta g_n+1 + (1 - theta) g_n) - M_fc (g_n+1 - g_n) / dt
```

Radiation f_r(T) ([kernel: radiation_film](kernel.md#radiation_film)), implicit: the theta method also on f_r, with the
ambient of the same time, and a Newton iteration per step and load case [4]:

```
M (T_n+1 - T_n)/dt + theta (K T_n+1 - f_r(T_n+1)) + (1 - theta) (K T_n - f_r(T_n)) = F
tangent: M/dt + theta (K + H_r(T_n+1))
```

Radiation, explicit: f_r at the start of each sub-step. The critical step includes the radiation tangent
(Weyl and Gershgorin [5]):

```
lambda_max(C_L^-1 (K + H_r)) <= lambda(K) + 4 T_max^3 max_i (G_i / C_i)
G_i = sum eps sigma integral |N_i| sum_j |N_j| dA
```

T_max is 1.05 times the hottest face point or the hottest ambient [K].

Temperature-dependent k(T) and cp(T) ([kernel](kernel.md#temperature_dependent_material)):
- implicit: Picard iteration per step on M(T)/dt + theta K(T); cp is the enthalpy secant, so every step stores exactly the
  enthalpy change;
- explicit: the values at the mean temperature of each element at the start of every step dt. The critical step takes the
  largest k and the smallest cp of the tables.

### Why this option
- 0 < theta < 0.5 is refused: it is only conditionally stable and needs a factor too, so it has no advantage.
- Radiation, implicit: Newton keeps the stability of the theta method. Every iteration of every step and case is a
  numeric factorization; usually 2 to 3 iterations per step.
- Radiation, explicit: no factorization, but the critical step is shorter at high temperatures.
- A changing prescribed temperature changes only the right-hand side: no new factorization.
- The capacity term M_fc dg/dt is necessary. Without it Crank-Nicolson on a ramped surface temperature has a 20 times
  larger error (measured 9.2e-5 against 4.7e-6 of the ramp value).

### Internal procedure
- The heat flows of the last step include the capacity rate M dT/dt, with the loads and temperatures of the end time.
- The output frames contain the prescribed temperatures g(t) of their time.
- Radiation, implicit: Newton starts from T_n with the limits of [heat](#heat). `cavity_radiation` uses the same GMRES
  correction, and its view factors are computed once.
- Radiation, explicit: the sub-step is planned again at every step dt. When a face point becomes hotter than the plan, the
  step is repeated from its start with a new plan (`info["replans"]`).
- `info["time_curves"]`: the number of curves of each kind. `info["nonlinear"]`: total iterations, the largest number in a
  step, factorizations.

### Checks
Errors:
- a material without rho or c_p;
- more sub-steps than `max_substeps` (the message gives the critical step), or a NaN in the explicit solution;
- an ambient or space temperature below absolute zero at a step;
- k(T) or cp(T) with a curve on a prescribed temperature, or with radiation in the explicit scheme.

The fields of a curve have the checks of [transient](analyses_dynamics.md#transient).

### Validation
Slab, explicit with the lumped capacity:

| Case | theta 1 | theta 0.5 | explicit | Limit |
|---|---|---|---|---|
| sudden jump, against the Fourier series, dt 0.01 s | | | | implicit 0.4 % of the jump; explicit 1 K of 100 K |
| flux ramp q0 t / t1, insulated slab, against the Duhamel integral [3], error of the peak surface temperature | 0.08 % | 0.0012 % | 0.85 % | |
| surface temperature b t, against the series [3], error of the ramp value | 0.032 % | 0.00047 % | 0.43 % | |
| thin plate that cools by radiation only, against the closed form below | 0.22 % (dt 0.1 s) | 0.012 % (dt 0.25 s) | | 1 % of the drop |

The 0.85 % come from the lumped capacity under a surface flux: a constant flux gives 0.7 %, also on a mesh twice as fine.

```
t(T) = rho c V / (eps sigma A) integral dT / (T^4 - T_a^4)
```

| Case | Deviation | Limit |
|---|---|---|
| radiative cooling, explicit against implicit | mean temperature 0.03 K of 66 K | mean 0.1 % of the drop, nodes 1 % |
| surface A sin(omega t), period 10 s, slab of 6 penetration depths, 5 periods, theta 0.5: amplitude at the depth x against A exp(-x sqrt(omega / (2 a))) [3] | 0.4 % to 2 penetration depths, 1.1 % at 3 | 3 % of A, 5 % of the local value |
| the same, implicit against explicit | 1.2 % of A | 2 % |
| the same as the ambient of a convection with h 1e8 W/(m^2 K) | 1 % of A | |
| ambient curve that reaches its value after one step, against the constant ambient (convection, radiation, theta 1) | | 1e-9 |
| constant curve against no curve, theta 1, 0.5 and 0 | equal bit for bit | |

Tests: `tests/test_heat.py`, `tests/test_dynamics.py` (explicit scheme, `max_substeps`), `tests/test_radiation.py`,
`tests/test_thermal_curves.py`.

### Sources
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000 (generalized trapezoidal method).
2. J. Crank, P. Nicolson: A practical method for numerical evaluation of solutions of partial differential equations of the heat-conduction type. Proceedings of the Cambridge Philosophical Society 43 (1), 50-67, 1947.
3. H. S. Carslaw, J. C. Jaeger: Conduction of Heat in Solids, 2nd edition. Oxford University Press, 1959 (reference series; Duhamel's theorem; periodic surface temperature of a semi-infinite solid, section 2.6). (not verified)
4. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nonlinear heat transfer, Newton-Raphson iteration). (not verified)
5. G. H. Golub, C. F. Van Loan: Matrix Computations, 4th edition. Johns Hopkins University Press, 2013 (Gershgorin, Weyl). (not verified)
6. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6th edition. Wiley, 2007 (radiation exchange of a small surface with large surroundings). (not verified)

## topology

### Purpose
The stiffest layout of solid parts for a given volume fraction under the supports and load cases of the analysis: a concept
for a bracket, a rib pattern or a lighter part, shown as a density field.

### Method

| Setting | Default | Meaning |
|---|---|---|
| `volume_fraction` | 0.4 | kept volume f, in (0, 1] |
| `penalty` | 3 | exponent p |
| `filter_radius` | 0 | filter radius r; 0 = 1.5 x the edge of a regular tetrahedron of the mean element volume |
| `iterations` | 60 | most iterations |
| `move` | 0.2 | largest change of a density in one iteration |
| `tolerance` | 0.01 | stop when the largest change is below it |
| `x_min` | 1e-3 | smallest density |
| `keep_boundary` | 1 | elements at loaded or supported nodes stay solid |

SIMP with the modified interpolation [1, 2], compliance c and its sensitivity (K0_e is the matrix of the solid element):

```
E(x) = (x_min + (1 - x_min) x^p) E        x = x_min ... 1
c = sum over the cases of F^T u
dc/dx_e = -p x_e^(p-1) (1 - x_min) u_e^T K0_e u_e
```

1. Start: uniform density at the target volume.
2. Sensitivity filter over the element centroids with the weight H_ef = max(0, r - distance) [2].
3. Optimality-criteria update; bisection gives the Lagrange multiplier of the volume sum x_e V_e = f sum V_e.

Results: those of `static` for the final design, the density (field "density [-]" per node, mean of its elements; also per
element) and the history of the compliance. A threshold of the density, for example 0.5, gives the layout.

### Why this option
- SIMP with optimality criteria and a sensitivity filter is the standard method of the literature. It needs only the static
  solver and the element energies, both from the own kernel.
- Loads of the mass (acceleration, rotation) are refused: gravity would act on the full body, not on the layout.
- The iterations need only sensitivities. From a float64 plan of 0.5 GB on they factor in float32 with refinement.

### Internal procedure
- `feab/analyses/topology.py`: the pattern of K and the symbolic factor are made once, every iteration fills in new values.
- The final design is solved once more by the plain precision rule (float64 when it fits).

### Checks
- Refused: `volume_fraction` outside (0, 1], no force, a temperature change, loads of the mass, constraint equations (FE
  bolts, ties), kept elements that alone exceed the target volume.
- The equilibrium check of `static` on the final design.

### Validation
`tests/test_topology.py`:

| Case | Result |
|---|---|
| cantilever 60 x 10 x 20, tip load, volume fraction 0.4 | volume to 1e-6, compliance falls by more than 20 %, flanges denser than the web |
| volume fraction 1 | displacements of `static` to 1e-9 |
| float32 against float64 iterations | densities 1e-6, compliance history 1e-8; final design in float64 |

A volume fraction of 1.5 is refused.

### Sources
1. M. P. Bendsoe, O. Sigmund: Topology Optimization - Theory, Methods and Applications. Springer, 2003.
2. O. Sigmund: A 99 line topology optimization code written in Matlab. Struct. Multidisc. Optim. 21 (2001) 120-127.
