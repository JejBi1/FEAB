# Analyses: vibration, response in time, model check

Where an analysis runs and what a default "required" means: [analyses: statics](analyses_statics.md).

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
state ([buckling](analyses_nonlinear.md#buckling)): stress stiffening. No spin softening, no follower terms.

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
