# Analyses: vibration, response in time, model check

Linear dynamics of solid models, the check of a model before its loads, and curves at chosen points. The load decides
the analysis:

| Load or question | Analysis |
|---|---|
| Natural frequencies, effective masses, stress stiffening | [modal](#modal) |
| Steady sine: forces or a base acceleration (`sine_base`) | [harmonic](#harmonic) |
| Random vibration: PSD of the base acceleration (`random_base`) | [random_vibration](#random_vibration) |
| Shock given by its shock response spectrum, SRS (`shock_base`) | [response_spectrum](#response_spectrum) |
| Slow event: loads or a base acceleration in time | [transient](#transient) |
| Short event without contact: impact pulse, wave travel | [explicit_dynamics](#explicit_dynamics) |
| Contact, plasticity or an initial velocity (`initial_velocity`) in time | [nonlinear_dynamic](analyses_nonlinear.md#nonlinear_dynamic) |
| Modelling errors, quality of a modal basis | [model_check](#model_check) |
| Curves at chosen points | [probes](#probes) |

- `harmonic`, `random_vibration` and `response_spectrum` need a modal analysis (link `basis`).
- A load follows its `curve` in `transient`, `explicit_dynamics` and `nonlinear_dynamic` (except temperatures), a heat load in
  `transient_heat`. The other analyses take the load at factor 1.
- `base_acceleration_history` is a load of `transient` and `explicit_dynamics` only.
- `load_history` belongs to the [fatigue](../../../modules/feab-fatigue/docs/en.md#fatigue) analysis.

Symbols: K, M = stiffness and mass; phi_j, f_j = the modes; omega_j = 2 pi f_j, lambda_j = omega_j^2; zeta = `damping`,
eta = `eta`, a = `rayleigh_a`, b = `rayleigh_b`.

Where an analysis runs and what a default "required" means: [analyses: statics](analyses_statics.md).

## modal

### Purpose
Natural frequencies, mode shapes, participation factors and effective masses of a supported or a free body.
The result is the basis of the response analyses ([links: basis](links.md#basis)).

### Method
K phi = lambda M phi with the consistent mass; the lowest `modes` modes.

| Result | Definition |
|---|---|
| mode shape | scaled to phi^T M phi = 1 |
| participation | Gamma = phi^T M r, r = the six rigid motions x, y, z, rx, ry, rz of the free DOFs about the global origin |
| effective mass | Gamma^2 |
| total mass | r^T M r of the free DOFs; the mass on supported DOFs cannot move and does not count |

Up to 600 free DOFs dense LAPACK solves the problem. Above, ARPACK (shift-invert Lanczos) uses one rslab factor of K + s M,
and the Sturm count proves that no mode is missing ([solvers: arpack](solvers.md#arpack)).

Stress stiffening (optional link [base_state](links.md#base_state) to a `static` analysis): (K + K_G) phi = lambda M phi.
K_G is the geometric stiffness of the static state, see [buckling](analyses_nonlinear.md#buckling). There is no spin
softening and there are no follower terms.

### Why this option
- The choice of the eigensolver: [solvers: arpack](solvers.md#arpack).
- Effective masses are the standard measure of the quality of a basis for base excitation.

### Internal procedure
| Setting | Default | Meaning |
|---|---|---|
| `modes` | 10 | number of modes; a free body gets 6 more |
| `base_case` | "" | load case of the analysis linked as `base_state`; empty = its only case |
| `include_preload` | 1 | base state with bolts: 1 = preload case + load case, 0 = the load case alone |
| `material_temperature` | "" | temperature of all parts for temperature-dependent materials, without thermal strain |

- Temperature-dependent materials take the temperature of the base state, else `material_temperature`, else their constants
  with a warning ([temperature_dependent_material](kernel.md#temperature_dependent_material)).
- Shift s = 1e-9 min(K_ii / M_ii). A free body, a supported body that can still move, and a prestressed body use 1e-6.
  Near the critical load K + K_G is almost singular, and 1e-9 lost the Sturm count (measured at 98 %).
- Rigid mode of a free body: more than half of its kinetic energy is in the six rigid motions, or
  lambda < 1e-13 max(K_ii / M_ii) (separate bodies, mechanisms). Its frequency is given as 0, the largest computed one in
  `info["rigid_max_Hz"]`.
- The size of lambda alone is not enough: K_ii / M_ii grows with 1/h^2, and the first bending modes of a slender, finely
  meshed part lie below 1e-8 of it.
- A base state gives its supports to a modal analysis without supports. K_G = 0 gives the result without the link bit for bit.
- A mesh of hex20 or wedge15 elements is solved in CalculiX.

FE bolts ([connections: bolt](connections.md#bolt)) use the constraint elimination of `static`: T^T K T and T^T M T.
- The bolts add their stiffness and the mass of shank, head, nut and washers; the rigid bearing faces add no mass of their own.
  Gamma, the effective masses and the total mass include the bolts.
- The preload does not change K. With a base state, K_G is that of the joint state (`include_preload`).
- Heavy masses on rigid faces can spoil the modes of a free body. When the residual check fails, FEAB solves again with
  the shift x 100, at most twice (`info["shift_retries"]`).

### Checks
- Residual of every elastic pair: relative 1e-8, or backward error 1e-12. Completeness by the Sturm count.
- A material without density: error.
- A compression above the critical load makes K + K_G indefinite: error "above the critical load".
- The base state needs the same bolts as the modal analysis: else error.
- `material_temperature` together with a base state that has temperature-dependent materials: error.

### Validation
| Case (`tests/test_modal.py`) | Deviation | Limit |
|---|---|---|
| ARPACK against LAPACK: eigenvalues; effective masses | 6e-10 | 1e-8; 1e-7 |
| Cantilever: f1 against Euler-Bernoulli; the two frequencies of the repeated pair | | 2 %; 2e-3 |
| Cantilever, effective mass share of the pair | | 0.613 +- 0.03 |
| Free body, rigid effective mass = mass | | 1e-6 |
| Free strip 1 x 10 x 300 mm against Euler-Bernoulli, 59 / 163 / 319 Hz | | 0.5 % |
| Effective masses of all modes = total mass | | 1e-9 |
| Axial mode of a fixed-free bar: frequency; mass share 8/pi^2 | | 1 %; 2 % |

Two separate free bodies have twelve zero modes.

| Case (`tests/test_prestress.py`), pinned column, N_cr from `buckling` on the same mesh | Deviation | Limit |
|---|---|---|
| f^2 = f0^2 (1 - N / N_cr) [4], N / N_cr = -0.5, 0.5, 0.9 | 1e-4 | 5e-4 |
| The same at 98 % of N_cr | | 1 % |
| f0 against beam theory | -0.1 % | |

Bolts: `tests/test_fe_bolt_eigen.py`, see [connections: bolt](connections.md#bolt).

### Sources
1. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.
2. T. Ericsson, A. Ruhe: Mathematics of Computation 35 (152), 1251-1268, 1980.
3. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10 March 2026 (rigid-body modes, effective mass). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
4. S. P. Timoshenko, D. H. Young, W. Weaver: Vibration Problems in Engineering, 4th edition. Wiley, 1974 (beam with an axial force: f^2 = f0^2 (1 + N / N_cr) for a simply supported beam). (not verified)

## harmonic

### Purpose
Steady response to sine forces or to a sine base acceleration over a frequency range. The results are the envelopes over
the frequencies of the displacement amplitude, the von Mises stress and the absolute acceleration.

### Method
Two independent methods (setting `method`) check each other. F = the load amplitude, p_j = phi_j^T F:

```
modal (default)   u = sum_j phi_j q_j + r / (1 + i (eta + omega b))
                  q_j = p_j / (lambda_j (1 + i eta) - omega^2 + i omega (2 zeta omega_j + a + b lambda_j))
                  r = K^-1 F - sum_j phi_j p_j / lambda_j
direct            (K (1 + i eta) + i omega (a M + b K) - omega^2 M) u = F
```

- r is the static (mode-acceleration) correction for the truncated modes [1]. It is quasi-static, so it carries the
  stiffness-proportional damping that the direct method gives it.
- `direct` makes one symbolic analysis and one complex LDL^T factor per frequency (rslab).
- Base excitation: all supported DOFs move together, like a rigid shaker table. The load is F = -M R d a_b, with R d = the rigid
  translation in the direction d and a_b = the base acceleration. u is relative to the base.
- Absolute acceleration = -omega^2 u + base acceleration, in g (9810 mm/s^2).
- The largest von Mises stress over a period of the complex stress s = s_1 + i s_2:

```
sqrt((A + B)/2 + sqrt(((A - B)/2)^2 + C^2))     A = vm^2(s_1), B = vm^2(s_2), C = the bilinear form of s_1 and s_2
```

FE bolts ([connections: bolt](connections.md#bolt)): the response is a linear perturbation about the static state of the bolt.
- The section forces N, Vy, Vz, T, My and Mz at both ends and the clamp force ([bolt_clamp](connections.md#bolt_clamp)) are
  response quantities like the stresses.
- Total axial force = N_static +/- the amplitude.
- N_static is the preload F_V, without shear and bending. The optional link `base_state` to a static analysis replaces it by the
  preload case + the case `base_case` (empty = the preload case alone).

### Why this option
- Mode superposition is cheap: one factor of K, everything else is small.
- The static correction keeps the quasi-static part of the truncated modes, so the response is right also below the first
  mode. Without the damping of K in it, the phase of a quantity that the high modes carry is wrong. Measured on bolted
  plates with eta = 0.02: the imaginary part of the bolt force N was 10 times too small.
- `direct` has no truncation and checks `modal`. A modal damping ratio does not exist there.
- The model is linear, so the bolt preload does not change K. The total force tells if the joint stays closed.

### Internal procedure
| Setting | Default | Meaning |
|---|---|---|
| `f_min`, `f_max` | required | frequency range in Hz, 0 < f_min < f_max |
| `points`, `spacing` | 200, log | base grid; `spacing` log or linear |
| `method` | modal | modal or direct |
| `damping` | 0.01 | zeta of every mode; **set 0 for `method` direct** |
| `eta` | 0 | structural damping |
| `rayleigh_a`, `rayleigh_b` | 0 | Rayleigh damping a M + b K |
| `base_case` | "" | case of the link `base_state` (bolts) |

- Every mode adds 7 frequencies to the base grid, for both methods:

```
f_j (1 + z x),  x = -3, -1, -0.5, 0, 0.5, 1, 3      z = max(zeta + eta/2 + a / (2 omega_j) + b omega_j / 2, 1e-4)
```

- The amplitude of a force is constant over the frequencies. `sine_base` has a level `g` or a table (Hz, g), interpolated in
  log-log and zero outside.
- The supports come from the basis, and also the connections when the analysis has none
  ([links: supports_inheritance](links.md#supports_inheritance)).
- The mass coupled to supported DOFs gets no base load, as in CalculiX and FEA Studio.
- A prestressed basis and a basis with temperature-dependent materials keep their K + K_G and E(T) in the response.
- A shell or mixed model takes a `shell_modal` basis, without bolts: [shell_response](shells.md#shell_response).
- Fields `u_mm`, `von_mises_MPa`, `acc_g`; curves `max_u_mm`, `max_vm_MPa`, `max_acc_g`; [probes](#probes).

Bolt results:
- Summary per bolt and case: `F_axial_amplitude` with its frequency, `F_shear_amplitude`, `M_bending_amplitude` (largest over the
  phase and the two ends), `M_torsion_amplitude`, the static state, `F_axial_max`, `F_axial_min`.
- `bolt_curves(analysis, bolt, case)`: magnitude and phase of the 9 components at every frequency.
- `info["bolt_preload"]` gives the source of the static state.

### Checks
Errors:
- a prescribed displacement (use `sine_base`), a load case without force and excitation, a negative damping;
- `direct` with `damping` > 0 (use `eta` or Rayleigh);
- a basis of another model, for example without a point mass. With K and M of the response every mode must satisfy
  K phi = lambda M phi (relative residual 1e-4 or backward error 1e-10) and phi^T M phi = 1 (1e-4);
- a basis or a base state with other bolts, an unknown `base_case`, modes that do not follow the rigid faces of the bolts
  (relative residual of the fit above 1e-6).

Warnings:
- the basis carries less than 90 % of the mass in an excited direction, the goal of NASA-STD-5002B [3];
- N_static - amplitude < 0: the joint can separate, and the linear model with bonded parts is not valid there.

### Validation
| Case (`tests/test_response.py`) | Limit |
|---|---|
| modal = direct, all curves and von Mises | 1e-7 |
| Truncated basis with the static correction = direct: displacement; acceleration | 2e-3; 1e-2 |
| 0.1 Hz = static 1 g load | 1e-5 |
| Prestressed strip, 6 modes: quasi-static tip deflection = sum of the prestressed modes | 2e-3 |
| The same features given again = inherited from the basis | 1e-9 |

| Case (`tests/test_fe_bolt_dynamics.py`), two bonded plates with an M10, f1 = 20.7 kHz | Deviation | Limit |
|---|---|---|
| N modal = direct, 30 modes, 100 to 6000 Hz, eta 0.02 | 6e-4 (10 modes: 3.6e-3) | 1e-3 |
| Shear and bending, the same | 1e-5 at 100 Hz | 1e-4 |
| 0.5 Hz, axial and transverse force = static bolt forces | 4e-10 | 1e-6 |
| N_static = preload case + `base_case` | | 1e-12 |
| K phi = lambda M phi and phi^T M phi = 1 in the reduced unknowns | | 1e-7; 1e-9 |

The high modes carry the bolt force, so it needs more modes than the displacement.

### Sources
1. R. E. Cornwell, R. R. Craig, C. P. Johnson: On the application of the mode-acceleration method to structural engineering problems. Earthquake Engineering and Structural Dynamics 11 (5), 679-688, 1983.
2. R. W. Clough, J. Penzien: Dynamics of Structures, 2nd edition. McGraw-Hill, 1993 (modal superposition, Rayleigh damping). (not verified)
3. NASA-STD-5002B, section 4.9.1.2: effective mass totals "often above 80 percent, with a goal of being greater than 90 percent". NASA, 10 March 2026.

## random_vibration

### Purpose
RMS (1-sigma) response to a stationary random base acceleration given by its power spectral density (PSD).

### Method
Mode superposition with the static correction gives the transfer function H(f) of every output per unit base acceleration,
as in [harmonic](#harmonic). S(f) = the input PSD.

| Output | Variance |
|---|---|
| displacement, stress component | integral \|H\|^2 S df |
| absolute acceleration | integral \|-omega^2 H + d\|^2 S df (g per g of the base, so S stays in g^2/Hz) |
| von Mises (Segalman equivalent, E[sigma^T P sigma]) [2] | integral (vm^2(Re H) + vm^2(Im H)) S df |
| bolt section force | integral \|H_B\|^2 S df |
| bolt shear; bolt bending | var Vy + var Vz; var My + var Mz of the worse end |

RMS = the square root of the variance; the integrals use the trapezoidal rule. Several `random_base` loads of one case are
uncorrelated: their variances add.

### Why this option
- The method is exact for a linear system and a stationary Gaussian input.
- The von Mises RMS of Segalman is rigorous; a von Mises stress of the RMS components is not.
- The Miles formula [1] takes one mode, so it is only a check ([probes](#probes)).

### Internal procedure
Settings: `f_min` 0 and `f_max` 0 (0 = the range of the PSD tables), `points` 200, `spacing` log; the damping settings and
`base_case` as in [harmonic](#harmonic).

- `random_base`: table (Hz, g^2/Hz), interpolated in log-log, zero outside.
- Every mode adds 41 frequencies f_j (1 + z x), x = 2 tan(t), t from -1.45 to 1.45, because its peak is only about 2 z f_j wide.
  z is that of [harmonic](#harmonic).
- Fields `u_rms_mm`, `von_mises_rms_MPa`, `acc_rms_g`; curves `input_psd_g2Hz`, `max_acc_psd_g2Hz`. `input_grms` =
  sqrt(integral S df) per case. The summary adds 3-sigma (`max_3sigma`).
- `vm_eq`: the moments m0, m1, m2, m4 [MPa^2 Hz^p] of the equivalent von Mises stress at every node, for spectral fatigue
  ([fatigue](../../../modules/feab-fatigue/docs/en.md#fatigue)).
- FE bolts: static state and links as in [harmonic](#harmonic). Summary: `F_axial_rms`, `F_axial_3sigma`, `F_shear_rms`,
  `M_bending_rms`, `M_torsion_rms`, the static state, `F_axial_max` / `F_axial_min` = N_static +/- 3 sigma. `bolt_curves`
  gives the PSD of the 9 components [N^2/Hz, (N mm)^2/Hz].

### Checks
As in [harmonic](#harmonic), with these differences:
- a force in a load case: error (random base excitation only);
- the separation warning uses N_static - 3 sigma.

### Validation
| Case (`tests/test_response.py`) | Limit |
|---|---|
| Tip RMS against the single-mode formula | 3 % |
| `input_grms` | 1e-3 |
| Below the first mode the tip moves with the base: acceleration RMS; largest PSD | 1 %; 2 % |
| 150 against 3000 points, with Rayleigh a, b or eta | 0.5 % |

`tests/test_fe_bolt_dynamics.py`: the bolt PSD = |N per g of `harmonic`|^2 S to 1e-9; its RMS = the root of the integral to 1e-12.

### Sources
1. J. W. Miles: On structural fatigue under random loading. Journal of the Aeronautical Sciences 21 (11), 753-762, 1954.
2. D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field: An efficient method for calculating RMS von Mises stress in a random vibration environment. Journal of Sound and Vibration 230 (2), 393-410, 2000.
3. NASA-STD-5002B, section 4.9.1.2 (effective mass goal 90 %). NASA, 10 March 2026.

## response_spectrum

### Purpose
Peak response to a base shock given by its shock response spectrum (SRS).

### Method
The SRS is read as a pseudo-acceleration. The peak of mode j for the direction d of the base is

```
q_j = |Gamma_j . d| SRS(f_j) / omega_j^2      CQC keeps the sign of the modal load
```

- The modal peaks combine by SRSS, or by CQC with the correlation of Der Kiureghian [1, 2]:

```
rho_ij = 8 zeta^2 (1 + r) r^1.5 / ((1 - r^2)^2 + 4 zeta^2 r (1 + r)^2)        r = omega_j / omega_i
```

- The missing mass, which the computed modes do not carry, is the static correction x ZPA. It is added by SRSS. ZPA is the
  zero-period acceleration, the SRS at its highest frequency.
- Displacements, stress components and bolt section forces combine per component. The von Mises stress is that of the combined
  components: common practice, but the signs of the components are lost.
- The bolt shear peak is sqrt(Vy^2 + Vz^2) of the combined components, the bending peak the same of My and Mz at the worse end.
- Several `shock_base` directions of one case combine by SRSS.

### Why this option
- The response spectrum method is the standard fast estimate for a shock. CQC is right also for close modes.
- The missing-mass term keeps the quasi-static part of the truncated modes.

### Internal procedure
| Setting | Default | Meaning |
|---|---|---|
| `combination` | srss | srss or cqc |
| `damping` | 0.05 | only for CQC; the Q of the SRS should match it |
| `base_case` | "" | as in [harmonic](#harmonic) |

- `shock_base`: table (Hz, g), interpolated in log-log. Above the table a mode follows the base and gets the ZPA.
- Below the table the first slope goes on; a table that starts with a fall keeps its first value there. **Give the SRS from a
  frequency below the first excited mode**: otherwise the result is an extrapolation, with a warning.
- Probes: peak values by the same combination, the absolute acceleration in g ([probes](#probes)).
- FE bolts: static state and links as in [harmonic](#harmonic). Summary: `F_axial_peak`, `F_shear_peak`, `M_bending_peak`,
  `M_torsion_peak`, the static state, N_static +/- the peak. `bolt_curves` gives the peaks of the 9 components.

### Checks
As in [harmonic](#harmonic), with these differences:
- a force in a load case: error;
- a mode below the table with more than 1e-3 of the modal load: warning;
- the separation warning uses N_static - the peak.

### Validation
| Case | Limit |
|---|---|
| SRSS tip displacement against the dominant mode | 3 % |
| CQC = SRSS for separated modes | 1 % |
| Bolt axial peak, 4 modes, SRSS = a hand combination with the missing mass of a separate solve | 1e-6 |
| Modal loads = -Gamma_z of the basis | 1e-9 |

A flat SRS from 10 Hz and from 500 Hz (above the first mode) gives the same displacement, the second one with a warning.
Tests: `tests/test_response.py`, bolts `tests/test_fe_bolt_dynamics.py`.

### Sources
1. A. Der Kiureghian: A response spectrum method for random vibration analysis of MDF systems. Earthquake Engineering and Structural Dynamics 9 (5), 419-435, 1981.
2. E. L. Wilson, A. Der Kiureghian, E. P. Bayo: A replacement for the SRSS method in seismic analysis. Earthquake Engineering and Structural Dynamics 9 (2), 187-192, 1981. (not verified)

## transient

### Purpose
Implicit dynamics: the displacement history under loads, temperatures or a base acceleration that change in time.
A load without a curve is a step at t = 0.

### Method
HHT-alpha [2], which is the Newmark method [1] for alpha = 0:

```
M a_{n+1} + (1 + alpha)(C v_{n+1} + K u_{n+1}) - alpha (C v_n + K u_n) = (1 + alpha) F_{n+1} - alpha F_n
beta = (1 - alpha)^2 / 4      gamma = (1 - 2 alpha) / 2      -1/3 <= alpha <= 0      C = a M + b K
```

The load has the same alpha weighting as the internal forces [2]. The mass is consistent. One factorization serves all steps
and all cases:

```
c0 M + c1 C + (1 + alpha) K      c0 = 1/(beta dt^2)      c1 = (1 + alpha) gamma / (beta dt)
```

Loads of a case with the curves a_i(t):

```
forces        F(t) = F_0 + sum_i a_i(t) F_i - M R d a_b(t)
temperature   dT(t) = dT_0 + sum_j a_j(t) dT_j + dT_h(t)
```

- F_0 and dT_0 = the loads without a curve; a_b(t) = the base acceleration in the direction d; R d = the rigid translation.
- The base moves all supported DOFs together. The response is relative to it.
- dT_h(t) = the history of a transient heat analysis (`follow_source_time`), linear between its output frames.
- The thermal force is linear in dT, so every part has its own force. The stresses use the thermal strain alpha dT(t) of
  their time.

FE bolts ([connections: bolt](connections.md#bolt)): the start state is the static preload state u_0, at rest (N = F_V in every
preloaded bolt). The preload stays on every case for the whole history.

### Why this option
- alpha = 0 (average acceleration) is unconditionally stable and has no numerical damping. It keeps the total energy of
  a linear undamped system with a constant load.
- alpha < 0 damps the highest (mesh) frequencies.
- Any step is stable, so choose `dt` for accuracy: about T/20 of the highest mode of interest, and short against the
  fastest change of a curve.
- Every load has its own curve, so one case can combine a constant load and a pulse.
- The base load uses the convention of the response analyses: the mass coupled to supported DOFs gets no load.
- The preload is the start state because the joint is assembled before the event. As a step load it would make the bolt
  and the plates vibrate, which is not physical.

### Internal procedure
| Setting | Default | Meaning |
|---|---|---|
| `end_time`, `dt` | required | s; `end_time` is a whole number of steps `dt` |
| `frames` | 10 | output frames of the fields, at least 1 |
| `rayleigh_a`, `rayleigh_b` | 0 | damping C = a M + b K |
| `alpha` | 0 | -1/3 to 0 |

The loads `force`, `pressure`, `acceleration`, `remote_force`, `uniform_temperature`, `temperature_expression` and
`temperature_field` take a `curve`:

| `shape` | Factor |
|---|---|
| `table` | linear between the (time, factor) points, the end values hold outside; `period` > 0 repeats the table (times between 0 and the period) |
| `ramp` | 0 until `start`, linear to 1 at `start` + `duration`, then 1 |
| `half_sine` | sin(pi (t - start) / duration) during the pulse, 0 outside |
| `sine` | sin(2 pi `frequency` (t - start)) from `start` on for `duration` (0 = no end), 0 outside |

- `base_acceleration_history`: `direction`, and a `table` (time s, acceleration g) or a `curve` times the level `g` (default 1).
- Prescribed displacements are constant in time and act as a step.
- A temperature change with a curve is a(t) (T - T_ref).
- `temperature_field` with `follow_source_time` takes the temperature of a transient heat source at every time; after its end
  the last frame holds. Other analyses use the end of the source.
- Memory of `follow_source_time`: 2 x nodes x frames for the temperatures and 3 x nodes x frames for the forces, in float64.
  Example: 100 000 nodes and 100 frames = 0.4 GB. Every frame costs one assembly of the thermal force. Fewer heat frames
  cost less, but the interpolation is coarser.
- **Temperature-dependent materials keep their values at T_ref for the whole history** (a warning says so).
- The initial acceleration M^-1 (F(0) - K u_0) comes from CG with the diagonal preconditioner, relative residual 1e-12. M is
  factored only when CG does not converge in 1000 iterations. With 45 625 nodes CG needs 1.1 s and 4 MB instead of 7.4 s
  and 1.5 GB, equal to 2.4e-13.

Results:
- Output frames: relative displacement, von Mises stress, absolute acceleration in g, and the energy
  0.5 v^T M v + 0.5 u^T K u - W. W is the work of the loads: u^T F for a step load, else the trapezoidal rule over each step.
- Every step: max |u|, the [probes](#probes) and the bolt forces. A frame and a probe at the same time use the same temperature.
- Bolt forces are totals with the preload. Summary: `F_axial_max` and `F_axial_min` with their times, `F_axial_final`,
  `F_shear_max`, `M_bending_max`, `M_torsion_max`, `preload_N`. `bolt_curves` gives the 9 components at every step.
- An acceleration load and the base acceleration act also on the bolt masses.

### Checks
There is no equilibrium check. Errors:
- `alpha` outside [-1/3, 0], a negative damping, a material without density, `end_time` that is not a multiple of `dt`;
- a curve without points, times that do not increase, a ramp or a half sine without a positive duration, a sine without a
  positive frequency, points or a `period` with a shape other than `table`;
- `follow_source_time` together with a curve or a `time`, or with a source that is not transient;
- a sine, PSD or SRS base excitation;
- FE bolts with a temperature change (the thermal elongation of a bolt is in `static` only), or a preload that the
  model cannot hold (as in `static`).

Warning: a bolt axial force below zero at a step. The joint opens, and the linear model with bonded parts is not valid there.

### Validation
T1 = the period of the first mode.

| Case | Deviation | Limit |
|---|---|---|
| Step load, undamped: energy range / work; peak = 2 x static | | 1e-9; 3 % |
| Damped step load settles on the static solution | | 1e-3 |
| A constant curve = the step, also for a temperature | bit for bit | |
| Ramp of 20 T1: peak / static; final state | 1.006 | 0.5 % |
| Half sine of length T1 on a rod, modal series of 200 modes [4] (the first carries 89 %) | 0.06 % | |
| Base acceleration 100 g by a slow ramp: tip rho a L^2 / (2 E); absolute acceleration | 0.6 %; 0.8 % | |
| dT 100 K by a ramp of 20 T1: static thermal solution; peak / (alpha dT L) | 0.46 %; 1.007 | 1 %; 1.01 |
| Bar held at both ends: von Mises 0 at t = 0, E alpha dT at the end | 6e-5 | 1 % |
| `follow_source_time`: tip displacement = alpha integral (T(z, t) - T_ref) dz at every frame | 0.3 % | 1 % |
| Ramp of dT: node probe = frame stress = recovery with dT(t) | | 1e-9 of E alpha dT |
| Bolted plates, M10, F_V = 10 kN, preload only: N = F_V at every step; displacement | 2e-16 | 1e-6; 1e-8 |
| Bolted plates, damped step load (zeta about 0.5), 20 T1: bolt N; shear; bending = static | 1.2e-7; 5e-9; 5e-8 | 1e-4 |

With alpha = -0.1 the energy decreases and the solution stays stable.
Tests: `tests/test_dynamics.py`, `tests/test_load_curves.py`, `tests/test_thermal_curves.py`, `tests/test_fe_bolt_dynamics.py`.

### Sources
1. N. M. Newmark: A method of computation for structural dynamics. Journal of the Engineering Mechanics Division, ASCE 85 (EM3), 67-94, 1959.
2. H. M. Hilber, T. J. R. Hughes, R. L. Taylor: Improved numerical dissipation for time integration algorithms in structural dynamics. Earthquake Engineering and Structural Dynamics 5 (3), 283-292, 1977 (weighting of the load with alpha). (not verified)
3. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.
4. A. K. Chopra: Dynamics of Structures, 4th edition. Prentice Hall, 2012 (response to a half-cycle sine pulse; mode superposition). (not verified)

## explicit_dynamics

### Purpose
Explicit dynamics for short events without contact: an impact pulse, a shock, wave travel. Loads, temperatures and
the base acceleration in time are those of [transient](#transient).

### Method
Central differences with the lumped (HRZ) mass M_L [2] and the sub-step h:

```
u_{n+1}   = u_n + h v_{n+1/2}
a_{n+1}   = M_L^-1 (F(t_{n+1}) - K u_{n+1} - C v_{n+1/2})
v_{n+3/2} = v_{n+1/2} + h a_{n+1}
```

The method is of second order and conditionally stable [1]:

```
h < (2 / omega_max)(sqrt(1 + xi^2) - xi)      xi = 0.5 (b omega_max + a / omega_max), damping ratio of the highest mode
```

- Every load of a sub-step, also a thermal force, is taken at the time of its displacement. The base load is -M_L R d a_b(t).
- Start at rest: a_0 = M_L^-1 (F(0) - K u_0), v_{1/2} = 0.5 h a_0. u_0 is the bolt preload state, else 0.
- FE bolts: M_L is block diagonal. The free mesh DOFs keep their diagonal masses. Each bolt has one 12 x 12 block: the masses
  of its two rigid faces and of the bolt. M_L^-1 is exact, block by block.

### Why this option
- There is no factorization and no factor memory: only products K u and a diagonal (with bolts also small blocks).
- The critical step is about the time in which a stress wave crosses the smallest element, so the method suits short
  events. The implicit `transient` suits slow ones.
- The sub-steps are short, so they follow fast pulses without a special setting.
- The nodes of a rigid bolt face move as one body. A diagonal mass would lose its rotary inertia; the exact inverse of a
  12 x 12 block costs nothing.

### Internal procedure
- Settings: those of [transient](#transient) without `alpha`, and `max_substeps` 1e6.
- Curves, memory, output frames, energy and bolt summary: as in [transient](#transient). The work of the loads counts over each
  sub-step.
- omega_max^2 = min(Gershgorin bound, 1.1 x the power estimate). `dt` splits into equal sub-steps of at most 0.9 of the damped
  limit. The factor 1.1 is a margin, not a guarantee ([kernel: mass](kernel.md#mass)).
- The bolt blocks are in the stability limit: omega_max^2 is that of M_L^-1/2 K M_L^-1/2.
- K is factored once only when a bolt has a preload, for the start state.
- Mass-proportional damping uses the velocity of the half step (first order in the damping).
- Probes, bolt forces and max |u| are recorded at every step `dt`, not at the sub-steps.

### Checks
As in [transient](#transient). Further errors:
- more sub-steps than `max_substeps`, a NaN in the solution (unstable);
- a mass block of the bolts that is not positive definite or that couples more than 60 unknowns.

### Validation
| Case, against `transient` or a closed form | Deviation | Limit |
|---|---|---|
| Step load: history of max \|u\| / implicit peak; energy range / work | | 3 %; 1e-4 |
| Half sine pulse: history of max \|u\| / implicit peak | 0.08 % | |
| Base acceleration 100 g by a slow ramp: tip displacement; absolute acceleration | 0.02 %; 0.07 % | |
| dT 100 K by a ramp of 20 T1: static thermal solution | 0.013 % | 1 % |
| Bolted plates, force ramp of 2 T1: history of N - F_V / implicit peak | 1.4 % (dt = T1/40), 2.8 % (T1/160) | 5 % |
| Bolted plates, the same: max \|u\| | | 1 % |
| Bolted plates, preload only: N = F_V | 0 | 1e-6 |
| r^T M_L r = mass of the free DOFs + bolt mass; M_L^-1 M_L x = x | | 1e-12; 1e-9 |

- The deviation of the bolt force is that of the lumped against the consistent mass.
- The absolute acceleration of single nodes is not compared with `transient`. Under a tip force all modes give the same share of
  it, and the two masses differ there by about 20 %.
- `follow_source_time` is tested with `transient` only: a heat history of seconds is too long for the critical step (about
  0.1 us on that bar).

Tests: the files of [transient](#transient). A constant curve and the stresses of frames and probes are tested there for both.

### Sources
1. T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary: Nonlinear Finite Elements for Continua and Structures, 2nd edition. Wiley, 2014 (critical time step with damping). (not verified)
2. E. Hinton, T. Rock, O. C. Zienkiewicz: A note on mass lumping and related processes in the finite element method. Earthquake Engineering and Structural Dynamics 4 (3), 245-249, 1976.
3. A. K. Chopra: Dynamics of Structures, 4th edition. Prentice Hall, 2012 (response to a half-cycle sine pulse). (not verified)

## model_check

### Purpose
Quality checks of a solid model before its loads (NASA-STD-5002B 4.9.3.1 [LAR 69] a, b, c, d [1], and common practice).
One run gives a table: value, limit, status (pass, fail, warning, not applicable), reference and explanation of each check.

### Method
R = the six rigid motions. "Free model" = the model without supports.

| Check | What it does |
|---|---|
| Mass properties | R^T M R of the consistent mass of all DOFs: mass, CG, inertia tensor about the origin and the CG, principal moments |
| Free-free modes | the lowest 6 + `free_modes` modes of the free model; rigid frequencies = Ritz values of K on the 6 lowest vectors |
| Strain energy | 0.5 r^T K r and \|K r\| of six unit rigid motions (1 mm; 1 rad about the CG) of the free model |
| Unit 1 g | statics with the supports under 9810 mm/s^2 in X, Y and Z: sum of the reactions against the weight |
| Modal basis | optional link `basis` to a `modal` analysis: effective mass per direction; highest mode against 1.5 x `cutoff_Hz` |
| Grid point singularities | DOFs of the free model without stiffness |
| Unit temperature | uniform +1 K on an isostatic 3-2-1 support (ECSS-E-ST-32-03 [4]): a model of one alpha must stay free of stress |

The 3-2-1 support holds node a in x, y, z; node b, far from a, in the two directions across a-b; node c, far from the line
a-b, along the normal of the plane a-b-c. The supports and springs of the model are left out. Nodes tied by constraint equations
are not used.

### Why this option
The checks find errors that a load analysis does not show:
- a wrong mass;
- grounding: a rigid motion that stores energy;
- mechanisms: more than 6 zero modes;
- an incomplete modal basis;
- load paths to ground outside the supports. The 1 g check is not in the standard; it is common practice in industry;
- elements that do not expand with the structure: rigid faces of point masses, rigid connections, constraint equations. In
  a Nastran model it is typically a RBE2 with alpha 0.

### Internal procedure
| Setting | Default | Meaning |
|---|---|---|
| `free_modes` | 4 | elastic modes of the free-free check |
| `target_mass`, `mass_tol` | 0 t, 0.01 | expected mass and its relative tolerance; 0 = no check |
| `target_cg_x`, `target_cg_y`, `target_cg_z`, `cg_tol` | 0 mm | expected CG; `cg_tol` 0 = no check |
| `cutoff_Hz` | 0 | highest frequency of the loads; 0 = no check |

Limits:

| Check | Fail | Warning |
|---|---|---|
| Mass properties | mass 0; deviation above `mass_tol`; CG farther than `cg_tol` | |
| Free-free modes | not 6 modes below the limit 1e-4 Hz (LAR 69 a); first elastic mode below 1e3 x the limit (convention of FEAB) | rigid modes above 1e-4 Hz but below the rounding floor |
| Strain energy | energy above 1e-10 max K_ii max \|r\|^2; force above 1e-10 max K_ii max \|r\| | |
| Unit 1 g | \|reactions + loads\| / weight above 1e-6 in a direction; a mechanism | |
| Modal basis | highest mode below 1.5 x `cutoff_Hz` (LAR 26) | effective mass below 90 % (a goal of the standard; typical 80 %); a free-free basis (it must be fixed-base) |
| Singularities | | K_ii at most 1e-12 max K_ii |
| Unit temperature | one alpha, von Mises above 1e-6 E alpha dT (with the node) | parts of different alpha: stressed by design |

- Rounding floor: in float64 the rigid frequencies cannot go below f_floor. On a fine, stiff mesh it is above 1e-4 Hz (steel,
  10 mm tet10: about 1e-2 Hz). It is then the limit, and the strain energy proves that nothing is grounded.

```
f_floor = sqrt(eps max |r|^T |K| |r| / r^T M r) / (2 pi)
```

- The strain-energy limit 1e-10 is the default of MSC Nastran GROUNDCHECK, not a NASA value.
- Not applicable: 1 g without supports, the modal basis without the link, unit temperature without an alpha.
- Springs of [elastic_support](loads.md#elastic_support) count as supports: only the 1 g check includes them, with their
  reactions. They do not fail the free-free and strain-energy checks.
- Point and surface masses are in the mass (`point_surface_mass_t`).
- FE bolts ([connections: bolt](connections.md#bolt)): all checks include the stiffness and the mass of the bolts
  (`bolt_mass_t`). A singular DOF of a rigid-body point is named as such.
- Unit temperature with bolts: the bearing faces expand with their part and the bolts elongate by alpha L, as in `static`.
  The rigid face of a point mass or of a rigid remote load does not expand, so the check finds it.

### Checks
- The mass matrix and an independent element integration agree in mass and CG to 1e-9 (bolts at their centres of gravity).
- A check that cannot run is a failure with its reason.

### Validation
| Case (`tests/test_model_check.py`) | Limit |
|---|---|
| Box: mass rho V, CG, inertia about the CG and the origin | 1e-9 |
| Coarse box of 2 m: 6 rigid modes | 1e-4 Hz |
| Rigid motions: energy / (max K_ii max \|r\|^2) | 1e-14 |
| 1 g reactions = weight | 1e-9 |
| Unit temperature, one material: relative stress | 1e-9 |

- A fine, stiff mesh has its rigid modes below f_floor: a warning, not a failure.
- A stiffness of 1 N/mm to ground outside the supports fails the free-free, strain-energy and 1 g checks.
- A rigid point mass on the top face fails the unit temperature with the largest stress on that face. Steel and aluminium
  bonded together give a warning.
- Bolted plates (`tests/test_fe_bolt_eigen.py`): mass = mesh + bolt to 1e-12, 6 rigid modes, force ratio of the rigid
  motions below 1e-12, 1 g reactions = weight with the bolt. The unit temperature passes with one alpha.

### Sources
1. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10 March 2026, 4.9.3.1 [LAR 69] (model checks), 4.9.1.2 [LAR 51] (effective mass goal), 4.4.2.2 [LAR 26] (1.5 x cutoff). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
2. ATA Engineering: FEA model checking procedures (unit gravity, free-free modes); grounding webinar (GROUNDCHECK threshold 1e-10 x the largest diagonal stiffness). https://ata-e.com/resources/fea-model-checking-procedures (not verified against the MSC manual)
3. N. J. Higham: Accuracy and Stability of Numerical Algorithms, 2nd edition. SIAM, 2002 (rounding bound of a quadratic form).
4. ECSS-E-ST-32-03C: Space engineering - Structural finite element models. ESA-ESTEC, 2008 (model checks). (not verified)

## probes

### Purpose
The response at chosen points, for example where an equipment unit sits on a panel. A probe is a point or a selection of faces.
It records curves, not fields, in the three response analyses, `transient`, `explicit_dynamics` and `nonlinear_dynamic`.

### Method
| Probe | Value |
|---|---|
| point, `location` interpolate | sum_i N_i(r, s, t) v_i of the tet10 element that contains the point; Newton iterations on the curved element give r, s, t |
| point, `location` node | the nearest node |
| selection | the plain mean over the nodes of its faces; corner and mid-side nodes have the same weight |
| point of a shell model | the nearest point of the mid-surface; the stress is that of the top surface |

The stress is the interpolated nodal (averaged) stress tensor, and the von Mises stress is that of this tensor.
The acceleration is absolute, in g.

| Analysis | Recorded |
|---|---|
| `harmonic` | complex displacement, acceleration and stress per frequency; von Mises = the largest over the phase; transmissibility = acceleration / base input (g per g); the input |
| `random_vibration` | one-sided PSDs of the components per frequency, the von Mises PSD and the input PSD; RMS = root of the trapezoidal integral |
| `response_spectrum` | peak values by the combination of the analysis with the missing mass |
| `transient`, `explicit_dynamics` | history at every step `dt`, not only at the output frames |
| [nonlinear_dynamic](analyses_nonlinear.md#nonlinear_dynamic) | history at the output frames; acceleration = central difference of the velocity |

```
von Mises PSD [1]                   G_vm = (vm^2(Re H) + vm^2(Im H)) S(f)
acceleration of response_spectrum   mode j: -phi_j p_j SRS(f_j)     missing mass: (d + sum_j phi_j p_j) ZPA     p_j = -Gamma_j . d
```

### Why this option
- The shape functions give the value at the point itself, between the nodes.
- The mean over a selection is the motion of a stiff unit that is fastened to a face.
- A probe costs a few numbers per step or frequency, whatever the size of the mesh.
- The von Mises PSD of the quadratic form integrates to the Segalman RMS. A PSD of the von Mises value itself does not exist.

### Internal procedure
Command `add_probe(analysis, name, point | selection, quantities, location, tolerance)`:

| Field | Default | Meaning |
|---|---|---|
| `quantities` | displacement, acceleration, von_mises | also `stress` |
| `location` | interpolate | interpolate or node |
| `tolerance` | 0 | mm; 0 = 5 % of the size of the element next to the point |

- A point just outside the mesh (a curved face beyond its chord, rounding) moves onto the nearest element within the tolerance. If
  this fails, the nearest node within the tolerance is used, and `info["probes"]` says method "node".
- Time integrations: the stresses are averaged over all elements around the probe nodes, so they equal those of the whole mesh.
  A temperature change over time uses the change of each step.
- `probe_curves(analysis, probe, quantity, case)` gives the curves as JSON with 6 significant digits. Complex values are
  magnitude and phase in degrees; a value that does not exist (no base input) is null. Only the requested quantities are kept.

| Analysis | Keys |
|---|---|
| `random_vibration` | `u_psd_mm2Hz`, `acc_psd_g2Hz`, `S_psd_MPa2Hz`, `von_mises_psd_MPa2Hz`, `input_psd_g2Hz` |
| the others | `u_mm`, `acc_g`, `S_MPa`, `von_mises_MPa`; `harmonic` also `transmissibility`, `input_g` |

The summary gives the peaks of each probe and case with their frequency or time. For `random_vibration` it gives RMS, RMS of the
components, 3-sigma and the peak PSD. Two Miles values [2] check the RMS with one mode, at the PSD peak f_n of the probe
with Q = 1 / (2 zeta):

```
grms      = sqrt(pi/2 f_n G_out(f_n) / Q)      from the peak of the probe
grms_sdof = sqrt(pi/2 f_n Q G_in(f_n))         the classic Miles formula
```

- Check the RMS with `grms`: it contains the transmissibility to the probe. `grms_sdof` is that of a single oscillator.
- Here zeta = max(`damping`, eta/2). The Miles values need the quantity acceleration and zeta > 0.

### Checks
Errors:
- a probe in another analysis type;
- both a point and a selection, or neither; an unknown quantity; a name used twice;
- a point outside the mesh by more than the tolerance.

### Validation
| Case (`tests/test_probes.py`) | Limit |
|---|---|
| The shape functions reproduce the point; weight 1 at a node | 1e-10 mm |
| Point 1e-4 mm outside: moves onto the mesh; 10 mm outside: error | |
| `harmonic`, tip: \|T\| = 1 at 1 Hz; \|T\| = Q Gamma phi at the first resonance | 1e-4; 3 % |
| `harmonic`, probe at a node = the acceleration envelope | 1e-9 |
| `random_vibration`: RMS of the PSDs = the field RMS at the node; von Mises variance = m0 | 1e-9 |
| `random_vibration`: `grms` = RMS of the band of the first mode | 5 % |
| `response_spectrum`: displacement and von Mises = the fields | 1e-9 |
| `response_spectrum`, flat SRS: acceleration = 100 g sqrt(sum (Gamma phi)^2 + (1 - sum Gamma phi)^2) | 1e-9 (SRSS), 2 % (CQC) |
| `transient`, `explicit_dynamics` at the frames: displacement, acceleration = the fields; von Mises | 1e-12; 1e-9 |

The mean of a selection equals the mean of its face nodes.

### Sources
1. D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field: An efficient method for calculating RMS von Mises stress in a random vibration environment. Journal of Sound and Vibration 230 (2), 393-410, 2000.
2. J. W. Miles: On structural fatigue under random loading. Journal of the Aeronautical Sciences 21 (11), 753-762, 1954.
