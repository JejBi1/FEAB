# Fatigue (feab-fatigue)

Optional FEAB module: the life of a part under a load that changes in time.

- analysis type `fatigue`: a post-processing of a linked `static` (load history: stress-life, strain-life, critical plane) or
  `random_vibration` (spectral fatigue) analysis; the entries below;
- load `load_history`: the factor of one load case of the static analysis over the time of the load block;
- calculator `fatigue_life`: nominal stresses without a mesh ([fatigue_life](fatigue_life_en.md)).

The material fields of the curves (`fatigue_*`, `en_*`) and the result fields belong to FEAB, so a project keeps them without the
module. The form of the entries is that of the [methods of FEAB](../../../docs/methods/README.md).

## fatigue

### Purpose
High-cycle fatigue of the FE model at every node. Two modes, set by the type of the linked analysis (link role `source`):
stress-life fatigue from a load history over the cases of a `static` analysis, and spectral fatigue from a
`random_vibration` analysis. The result is the damage, the life and the safety factor on the stress per node.
This is post-processing: no equations are solved.

### Method
Load history (source `static`):
- Each case of the fatigue analysis is one load block. A `load_history` channel gives the factor f_i(t) of one static
  case i: a table of (time, factor) points (linear between them) or a sine (mean + amplitude sin(2 pi cycles t / duration + phase)).
- Stress at a node: sigma(t) = sum_i f_i(t) S_i (superposition of the linear static stresses). Several channels on one case add.
- Equivalent stress with a sign (setting `equivalent`): `signed_von_mises` = von Mises with the sign of the principal
  stress of the largest magnitude, or `max_principal` = that principal stress. Principal stresses: the closed form of Smith [12].
- Interface of materials: each material is assessed with its own stress at the node (`part_stress`), not with the mean of the parts.
- Non-proportional history: the signed equivalent can lose the reversal of a shear. Half the range of the equivalent is compared
  with the equivalent of the largest stress difference between two times (`feab_fatigue.rainflow.range_loss`); when it is smaller, a
  warning recommends `critical_plane`.
- Rainflow counting: the three-point method of ASTM E1049-85 [1] on the reversals. The residue counts as half cycles,
  so a 2-point history gives one half cycle. A repeated block (`closed_blocks` 1) is first rotated to start and end at
  its largest absolute value; then every cycle of the repetition is closed.
- Mean stress (setting `mean_stress`): Goodman s_a / (1 - s_m / Rm) or Gerber s_a / (1 - (s_m / Rm)^2) [4, 5], only
  for a tensile mean (a compressive mean gives no benefit); `none` = no correction.
- S-N curve in amplitudes (Basquin with a knee [3]): N = N_D (S_D / s)^k for s >= S_D, N_D (S_D / s)^k2 below,
  k2 = 0 = fatigue limit. Miner [2]: D = sum n_i / N_i per block. Life = 1 / D blocks.
- Safety = the multiple of the stress (amplitudes and means together) at which `blocks` repetitions give D = 1.

Random vibration (source `random_vibration`):
- The random vibration analysis keeps the spectral moments m_p = integral f^p G_vm(f) df (p = 0, 1, 2, 4) of the
  equivalent von Mises stress process of Preumont and Pieffort [8]: G_vm = trace(Q G_sigma), the same quadratic form as
  the Segalman RMS, so m_0 = the von Mises variance.
- Rates: nu_0 = sqrt(m2 / m0) (zero crossings), nu_p = sqrt(m4 / m2) (peaks), irregularity gamma = m2 / sqrt(m0 m4).
- Narrow band (Bendat [7]): Rayleigh amplitudes at the rate nu_0; without a knee
  E[D] = nu_0 T / C (sqrt(2) sigma)^k Gamma(1 + k / 2), C = N_D S_D^k.
- Dirlik [6]: amplitudes with Z = s / sqrt(m0) at the rate nu_p, density
  D1 / Q e^(-Z / Q) + D2 Z / R^2 e^(-Z^2 / (2 R^2)) + D3 Z e^(-Z^2 / 2), with the coefficients of [6, 10].
- The integrals over the two branches of the S-N curve are exact (regularised incomplete gamma functions).
- Safety = the multiple of the stress at which the damage over the exposure time is 1.

### Why this option
- Superposition of static cases is exact for a linear model and is fast: one static solution per case, any history.
- The signed equivalent keeps the sign of the dominant principal stress, so a tension-compression cycle counts with its full range.
  For pure shear the sign is not defined; use the critical plane method for shear and non-proportional loading
  (`equivalent` critical_plane, entry `fatigue_critical_plane`).
- Rainflow counting is the standard method [1]. The kernel gives the same cycles as the `rainflow` package.
- Dirlik [6] is the general method for broad-band processes [9, 10]. The narrow-band formula is given as a comparison:
  it is exact for a narrow-band process and conservative for a broad-band one.
- Only four moments per node are kept, not the stress PSD: the memory stays small.

### Internal procedure
- Settings: `blocks` 1e6 (design repetitions of each block), `closed_blocks` 1, `equivalent` signed_von_mises,
  `mean_stress` goodman, `refine` 1, `marin` 1, `exposure_s` 0, `spectral_method` dirlik, `worst` 10. The settings
  `cp_*` belong to the critical plane method (entry `fatigue_critical_plane`), `life_model`, `notch`, `en_mean_stress`
  and `en_estimate` to strain-life (entry `fatigue_strain_life`); both together with `cp_criterion` fatemi_socie or
  brown_miller give the strain-based critical plane (entry `fatigue_strain_critical_plane`).
- S-N curve: the material fields `fatigue_SD`, `fatigue_ND` (1e6), `fatigue_k`, `fatigue_k2`. `fatigue_SD` 0 = an ESTIMATE from Rm
  for steels only (E >= 150 000 MPa) [4]: S_e' = 0.5 Rm (Rm <= 1400 MPa, else 700 MPa) at 1e6 cycles, 0.9 Rm at 1e3 cycles,
  a straight line in log-log between them, a fatigue limit below. The result has a warning when an estimate is used.
- `marin` = the product of the Marin factors [4]; it multiplies S_D. For the estimate the point 0.9 Rm at 1e3 stays and the slope follows.
- Time points of a block: the table points and, for a sine, 24 points per cycle plus the exact peaks. `refine` > 1 adds
  points inside every interval: the equivalent stress of a non-proportional path can have a reversal between two points.
- One channel (proportional loading): the equivalent is homogeneous (eq(f S) = f eq(S)), so the rainflow of f(t) is
  counted once and scaled per node. More channels: the equivalent history is formed and counted at every node (numba, in parallel).
- Safety: bisection on the stress multiple to a relative 1e-12 (load history) or in log space over [1e-6, 1e6] (spectral). Above 1e6: infinite.
- A node of two materials is assessed with each material; the worse result is kept (largest damage, then smallest safety).
- Fields (load history): `damage` (per block), `total_damage` (blocks x damage), `life_blocks`, `safety`, `amplitude_MPa`.
  Fields (spectral): `damage` (of `spectral_method`), `damage_dirlik`, `damage_narrow_band`, `life_s`, `safety`,
  `vm_rms_MPa`, `zero_crossing_Hz`, `peak_rate_Hz`, `irregularity`. The summary gives the worst nodes with coordinates and the S-N curves used.
- 3-sigma information (spectral): the 3-sigma von Mises stress at the node of the largest RMS, Re, and the narrow-band share of
  the damage made by amplitudes above 3 sigma, Q(1 + k / 2, 4.5).
- Design factors of space standards [11] (for example a life factor on the service life) are not applied: apply them to `blocks` or `exposure_s`.

### Checks
- The source must be a static or a random vibration analysis of the same mesh and the same materials.
- Load history: every fatigue case needs a channel; every channel must name a case of the static analysis. A load
  history in another analysis type is refused.
- A mean-stress correction needs Rm of every material. An S-N curve needs `fatigue_k` > 0 with `fatigue_SD`; an estimate needs Rm and a steel.
- Spectral: `exposure_s` > 0; the equivalent must be von Mises; load history channels are refused.
- Warnings: an estimated S-N curve; a 3-sigma von Mises stress above Re (the linear estimate is not valid there); more than 5 % of the
  narrow-band damage from amplitudes above 3 sigma (a test input clipped at 3 sigma gives less damage).

### Validation
- `modules/feab-fatigue/tests/test_fatigue.py::test_rainflow_astm_e1049_example`: the example history of ASTM E1049 [1] gives ranges 3 (0.5), 4 (1.5),
  6 (0.5), 8 (1.0), 9 (0.5); a 2-point history = one half cycle; a closed block +-1 = one full cycle.
- `modules/feab-fatigue/tests/test_fatigue.py::test_rainflow_equals_the_rainflow_package`: 200 random histories, the same cycles as the `rainflow` package.
- `modules/feab-fatigue/tests/test_fatigue.py::test_constant_amplitude_damage_is_one_over_n`: uniform 100 MPa, +-1: D = 1 / N(100) to 1e-12,
  safety 0.8 x 1000^0.2 for 1000 blocks to 1e-9, an open block = half the damage.
- `modules/feab-fatigue/tests/test_fatigue.py::test_mean_stress_correction_by_hand`: 0 -> 100 MPa, Rm 400: Goodman, Gerber and no correction by hand to 1e-12.
- `modules/feab-fatigue/tests/test_fatigue.py::test_superposition_of_two_cases_against_a_reference`: two cases, non-proportional, against a numpy
  reference (eigvalsh, counted cycles, Miner) to 1e-9; two half channels on one case = one channel to 1e-12.
- `modules/feab-fatigue/tests/test_fatigue.py::test_sine_channel_and_max_principal`: a sine of 5 cycles = 5 / N to 1e-9; uniaxial: max principal = signed von Mises.
- `modules/feab-fatigue/tests/test_fatigue.py::test_sn_estimate_from_rm_and_errors`: the estimate gives N(0.9 Rm) = 1e3, also with the Marin factor.
- `modules/feab-fatigue/tests/test_fatigue.py::test_spectral_against_flife`: a bimodal PSD; narrow band and Dirlik lives equal the values of FLife 2.2.2 [10]
  (an independent implementation) to 1e-9.
- `modules/feab-fatigue/tests/test_fatigue.py::test_narrow_band_closed_form_and_dirlik_limit`: oscillator response (gamma 0.994): narrow band = the
  closed form to 1e-12, Dirlik / narrow band = 0.994 (within 1 %), safety = D^(-1/k).
- `modules/feab-fatigue/tests/test_fatigue.py::test_spectral_fatigue_of_a_random_vibration`: cantilever on a shaker: m_0 = (von Mises RMS)^2 to 1e-12,
  narrow-band damage = the closed form at every node to 1e-10; broad-band node (gamma 0.31): Dirlik / narrow band 0.79.

### Sources
1. ASTM E1049-85 (reapproved 2017): Standard Practices for Cycle Counting in Fatigue Analysis. ASTM International. (the standard text not verified; the example values are the ones of the documentation of the `rainflow` package)
2. M. A. Miner: Cumulative damage in fatigue. Journal of Applied Mechanics 12, A159-A164, 1945.
3. O. H. Basquin: The exponential law of endurance tests. Proceedings ASTM 10, 625-630, 1910. (not verified)
4. R. G. Budynas, J. K. Nisbett: Shigley's Mechanical Engineering Design, 10th edition. McGraw-Hill, 2015, chapter 6 (endurance limit estimate, the 10^3-cycle point f Sut with f = 0.9 as the simple value, Marin factors, Goodman and Gerber lines). (not verified against the book pages)
5. J. Goodman: Mechanics Applied to Engineering. Longmans, Green, 1899; W. Gerber: Bestimmung der zulässigen Spannungen in Eisen-Constructionen. Zeitschrift des Bayerischen Architekten- und Ingenieur-Vereins 6, 1874. (not verified)
6. T. Dirlik: Application of computers in fatigue analysis. PhD thesis, University of Warwick, 1985. (not verified; the formulas are compared with FLife [10])
7. J. S. Bendat: Probability functions for random responses: prediction of peaks, fatigue damage, and catastrophic failures. NASA CR-33, 1964. (not verified)
8. A. Preumont, V. Piefort: Predicting random high-cycle fatigue life with finite elements. Journal of Vibration and Acoustics 116 (2), 245-248, 1994. (not verified)
9. A. Halfpenny: A frequency domain approach for fatigue life estimation from finite element analysis. Key Engineering Materials 167-168, 401-410, 1999. (not verified)
10. J. Slavic, M. Mrsnik, M. Cesnik, J. Javh, M. Boltezar: Vibration Fatigue by Spectral Methods. Elsevier, 2021; software FLife 2.2.2 (https://github.com/ladisk/FLife), used in the validation.
11. NASA-STD-5001B: Structural Design and Test Factors of Safety for Spaceflight Hardware; ECSS-E-ST-32-01C: Fracture control. Information only, not applied. (not verified)
12. O. K. Smith: Eigenvalues of a symmetric 3 x 3 matrix. Communications of the ACM 4 (4), 168, 1961.

## fatigue_critical_plane

### Purpose
Multiaxial high-cycle fatigue of the FE model by the critical plane method. It is an option of the `fatigue` analysis
in the load history mode (setting `equivalent` critical_plane). Use it for shear, for combined tension and torsion and
for non-proportional loading, where a signed equivalent stress has no clear sign. The result per node is the damage,
the life, the safety factor on the stress and the normal of the critical plane.

### Method
- Stress history at a node: sigma(t) = sum_i f_i(t) S_i, as in the `fatigue` entry.
- On a plane with the unit normal n: normal stress sigma_n(t) = n . sigma(t) n, shear vector
  tau(t) = sigma(t) n - sigma_n(t) n in the plane.
- Shear amplitude under non-proportional loading: tau(t) is projected onto `cp_directions` directions
  d = cos(theta) e1 + sin(theta) e2 of the plane (theta in [0, pi)). Each projection tau_d(t) is counted by rainflow.
  The direction with the largest damage decides. For an elliptical shear path this gives the major semi-axis [3].
- Findley [1] (`cp_criterion` findley): f = tau_a + k sigma_n,max for each shear cycle. sigma_n,max is the largest
  normal stress on the plane over the block. The equivalent amplitude f / lambda enters the uniaxial S-N curve, with
  lambda = (k + sqrt(1 + k^2)) / 2. Then fully reversed uniaxial tension sigma_a gives f / lambda = sigma_a.
- k comes from the ratio s = f_-1 / t_-1 of the fatigue limits in tension and in torsion (setting `cp_ratio`,
  1 < s <= 2) [2]: k = (2 - s) / (2 sqrt(s - 1)). Then pure torsion tau_a gives f / lambda = s tau_a.
- Normal stress criterion (`cp_criterion` normal): rainflow of sigma_n(t) with the mean-stress correction of the
  setting `mean_stress` (Goodman, Gerber or none). In uniaxial loading this is the max principal method.
- Damage by Miner per block on the critical plane = the plane with the largest damage. Safety = the multiple of the
  stress at which `blocks` repetitions give D = 1 on that plane.

### Why this option
- Fatigue cracks start on planes of high shear or normal stress. The critical plane method looks at these planes
  directly, so it has no sign problem in shear and it follows rotating principal directions [2].
- Findley is a common stress-based criterion for ductile metals in high-cycle fatigue [2]. The normal stress criterion
  suits brittle materials and checks the uniaxial limit.
- Projection onto directions is simple and robust for any load path. The error of the shear amplitude is at most
  1 - cos(pi / (2 cp_directions)) before the refinement (0.4 % for 18 directions).
- The plane search with a refinement finds the maximum to about 1e-5 rad. A plain grid would need about 10^10 planes
  for the same accuracy.

### Internal procedure
- Settings: `cp_criterion` findley, `cp_ratio` 1.7320508 (sqrt(3), a ductile metal), `cp_planes` 100,
  `cp_directions` 18, `cp_candidates` 3. The other settings of `fatigue` apply (`blocks`, `closed_blocks`, `refine`,
  `marin`, `worst`; `mean_stress` only for the normal criterion).
- Start normals: `cp_planes` normals of a Fibonacci lattice on the half sphere (about 14 degrees apart for 100) and the
  three principal directions at the time of the largest stress norm.
- Score of a plane: the damage per block. Where no cycle damages (below a fatigue limit), the score is -1 / amplitude,
  so the search still goes to the largest amplitude.
- The best `cp_candidates` normals that are more than twice the lattice spacing apart are refined by a pattern search:
  8 neighbour normals at the angle h; the best neighbour is taken; without an improvement h is halved, from the lattice
  spacing down to 1e-3 rad. The best plane is then refined on to 1e-5 rad.
- At the final plane the shear direction is refined by a golden-section search (40 steps) inside +-pi / (2 cp_directions)
  of the best direction.
- Rainflow on each projected history: the same ASTM E1049 three-point method as in `fatigue`; a repeated block is closed
  first (`closed_blocks`). Numba kernel `feab_fatigue/critical_plane.py`, in parallel over the nodes, in chunks of
  20 000 (node, material) pairs.
- Fields: as `fatigue` (load history) and the normal of the critical plane `plane_nx`, `plane_ny`, `plane_nz`
  (sign: n_z >= 0). The summary gives the method data (k, lambda, s, number of planes and directions).
- Time on a block of 8 281 nodes, two non-proportional channels, 103 time points (8 threads): Findley about 6 s,
  normal criterion about 0.9 s, signed von Mises 0.1 s.

### Checks
- `cp_ratio` must be in (1, 2]; `cp_planes` >= 10, `cp_directions` >= 4, `cp_candidates` >= 1.
- The method needs the load history mode (static source) and `life_model` stress_life. The strain-based criteria
  `cp_criterion` fatemi_socie and brown_miller need `life_model` strain_life (entry `fatigue_strain_critical_plane`).
- The normal criterion with a mean-stress correction needs Rm of every material.

### Validation
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_findley_k_and_lambda`: s = 2 gives k = 0; for s = sqrt(3) the torsion /
  tension relation sqrt(1 + k^2) / lambda = s to 1e-14.
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_uniaxial_findley_gives_sigma_a_and_normal_gives_max_principal`: +-100 MPa
  in x and in z: Findley amplitude = 100 MPa to 1e-8, damage = 1 / N(100) to 1e-7; normal criterion = max principal to
  1e-12, plane normal = the principal direction.
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_pure_torsion_findley_is_s_tau_a`: tau = +-60 MPa: Findley = s tau_a for
  s = sqrt(3) and 1.5 to 1e-8; plane tilt = atan(k) / 2; normal criterion = tau_a.
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_out_of_phase_tension_torsion_against_the_ellipse`: sigma sin(wt) with
  tau cos(wt) (three amplitude pairs) against an analytic reference computed in the test (harmonic normal stress, shear
  ellipse major semi-axis, dense plane grid and a local optimisation): agreement 3e-11 (limit 1e-3).
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_safety_on_the_critical_plane`: safety = (1 / (blocks D))^(1 / k) to 1e-9.
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_fe_critical_plane_uniaxial_equals_max_principal`: FE box in uniform
  tension: normal criterion = max principal at every node to 1e-9, Findley amplitude = 100 MPa, plane normal = z.

### Sources
1. W. N. Findley: A theory for the effect of mean stress on fatigue of metals under combined torsion and axial load or
   bending. Journal of Engineering for Industry 81, 301-306, 1959. (not verified)
2. D. F. Socie, G. B. Marquis: Multiaxial Fatigue. SAE International, 2000 (critical plane criteria, the relation of k
   to the ratio of the fatigue limits). (not verified against the book pages)
3. I. V. Papadopoulos, P. Davoli, C. Gorla, M. Filippini, A. Bernasconi: A comparative study of multiaxial high-cycle
   fatigue criteria for metals. International Journal of Fatigue 19 (3), 219-235, 1997 (shear amplitude of a
   non-proportional path). (not verified)
4. ASTM E1049-85 (reapproved 2017): Standard Practices for Cycle Counting in Fatigue Analysis (see the `fatigue` entry).

## fatigue_strain_life

### Purpose
Low-cycle and medium-cycle fatigue at notches, where the local stress goes above the yield strength. It is an option
of the `fatigue` analysis in the load history mode (setting `life_model` strain_life). It converts the linear-elastic
FE stress to a local elastic-plastic strain and finds the life from the strain-life curve of the material.

### Method
- The equivalent stress history e(t) (signed von Mises or max principal, setting `equivalent`) is formed from the
  linear-elastic FE stresses and counted by rainflow, as in `fatigue`. e is a pseudo-elastic stress.
- Cyclic stress-strain curve (Ramberg-Osgood): eps = sigma / E + (sigma / K')^(1 / n'). Hysteresis branches by
  Masing: the curve doubled, so the amplitudes of a cycle lie on the cyclic curve itself.
- Notch rule (setting `notch`) from the elastic amplitude e_a = range / 2:
  Neuber [3]: sigma eps = e^2 / E; Glinka (ESED) [4]: sigma^2 / (2 E) + sigma / (n' + 1) (sigma / K')^(1 / n') = e^2 / (2 E);
  `none`: sigma = e (the FE stress is taken as the local stress), eps from the curve.
- Sequence memory (setting `sequence_memory` 1, the default) [2, 9, 10, 11]: the local notch stress-strain path is
  followed along the turning points of e(t). The first loading goes on the cyclic curve from zero; every reversal starts
  a doubled (Masing) branch at the last reversal point, and the notch rule is applied to the increment of the branch:
  d_e = e - e_r, the rule above with d_e / 2, d_sigma = 2 sigma(d_e / 2), d_eps = 2 eps(d_sigma / 2). Memory rule:
  when a branch reaches the point where an earlier loop started, that loop closes and the path continues on the branch
  it came from as if the loop had not happened; beyond the largest |e| so far the path is on the cyclic curve again.
  The closed loops are the rainflow cycles of e (the closing condition of the memory rule is the rainflow condition),
  so every rainflow cycle takes its own loop: local strain amplitude = half the strain range of the loop, sigma_max and
  sigma_m = (sigma_max + sigma_min) / 2 of that loop. Small cycles after a tensile overload thus sit lower (compressive
  residual stress at the notch) and after a compressive overload higher than on the cyclic curve from zero.
- Without memory (`sequence_memory` 0): every cycle is evaluated on its own: the extreme with the larger |e| goes on
  the cyclic curve from zero, the other extreme = that one -/+ the local stress range. For constant amplitude both
  give the same result.
- Life in reversals 2N (Coffin-Manson-Basquin) [1, 2] with the mean-stress correction (setting `en_mean_stress`):
  none: eps_a = sigma'_f / E (2N)^b + eps'_f (2N)^c;
  Morrow [5]: eps_a = (sigma'_f - sigma_m) / E (2N)^b + eps'_f (2N)^c;
  Smith-Watson-Topper [6]: sigma_max eps_a = sigma'_f^2 / E (2N)^(2b) + sigma'_f eps'_f (2N)^(b+c), no damage for sigma_max <= 0.
- Miner damage per block, life in blocks = 1 / D, safety = the multiple of the elastic stress at which `blocks`
  repetitions give D = 1.

### Why this option
- At notches of metal parts the local strain decides the life when the stress goes above the yield strength.
  The strain-life method is the standard method for this case [2, 7].
- The notch rules give the local strain from one linear FE analysis. A nonlinear FE analysis is not necessary.
  Neuber is conservative (more strain); Glinka gives less strain [4, 7].
- SWT is the usual mean-stress correction for most metals; Morrow suits steels in compression-dominated loading [7].
- Material parameters are inputs. The uniform material law [8] is only an estimate for a first check.
- Sequence memory is the standard local strain procedure for variable amplitude [2, 9, 10, 11]: the local mean stress
  of a loop depends on where in the history it lies, and that is what the mean-stress corrections need. It costs one
  notch-rule solution per turning point instead of two per cycle.

### Internal procedure
- Material fields: `en_sigma_f` (sigma'_f, MPa), `en_b`, `en_eps_f` (eps'_f), `en_c`, `en_K` (K', MPa), `en_n` (n').
  `en_K` or `en_n` 0 = from compatibility of the curves: n' = b / c, K' = sigma'_f / eps'_f^n'.
- Settings: `life_model` stress_life (set strain_life), `notch` neuber, `en_mean_stress` swt, `en_estimate` none,
  `sequence_memory` 1 (0 = every cycle on its own, the results of the earlier versions).
  The other settings of `fatigue` apply (`blocks`, `closed_blocks`, `equivalent` except critical_plane, `refine`,
  `worst`); `mean_stress` and `marin` are not used.
- `en_estimate` uniform_material_law with `en_sigma_f` 0: the uniform material law of Baeumel and Seeger [8] from Rm and E.
  Steels (E >= 150 000 MPa): sigma'_f = 1.5 Rm, b = -0.087, eps'_f = 0.59 psi, c = -0.58, K' = 1.65 Rm, n' = 0.15,
  psi = 1 for Rm / E <= 0.003, else 1.375 - 125 Rm / E. Aluminium and titanium alloys: sigma'_f = 1.67 Rm,
  b = -0.095, eps'_f = 0.35, c = -0.69, K' = 1.61 Rm, n' = 0.11. The result has a warning (ESTIMATE).
- Local stress: safeguarded Newton method on [0, e] to 1e-15 relative. Life: safeguarded Newton method on log10(2N)
  in [0, 30] to 1e-14; above 1e30 reversals no damage; below one reversal 2N = 1.
- Memory path: a stack of the open reversal points; a new turning point first closes the loops it passes (pops two
  points per loop, at k = 1 the mirror point -e_r of the cyclic curve), then goes on the branch from the top of the
  stack or on the cyclic curve from zero when the stack is empty. Cycles: ASTM E1049 three-point rainflow on the
  indices of the turning points (a repeated block is closed first, `closed_blocks`, so it starts at the largest |e|).
  The safety bisection recomputes the path for every multiple of the elastic stress (the path is not proportional).
- Assumptions: stabilised cyclic curve from the first cycle (no cyclic hardening or softening, no ratcheting or mean
  stress relaxation beyond what the Masing branches give), Masing behaviour, the notch rule applied per branch with
  the uniaxial equivalent stress e (the multiaxial notch state is not followed). Without memory: each cycle is
  evaluated on its own.
- Numba kernel `feab_fatigue/strain_life.py`, in parallel over the nodes, in chunks of 20 000 (node, material) pairs.
- Fields: as `fatigue` (load history), with `strain_amplitude` (the largest local strain amplitude) in place of
  `amplitude_MPa`. The summary gives the parameters used per material (`en_parameters`).
- Time on a block of 8 281 nodes, two non-proportional channels, 103 time points: about 0.5 s.

### Checks
- Parameters given: `en_b` < 0, `en_eps_f` > 0, `en_c` < 0; E > 0. Without parameters and without the estimate: an error.
- The estimate needs Rm. The warning says that the parameters are an estimate.
- Strain-life needs the load history mode (static source). The critical plane method with strain-life uses only the
  strain-based criteria fatemi_socie and brown_miller (entry `fatigue_strain_critical_plane`).

### Validation
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_life_equation_inverted_exactly`: for 2N from 10 to 1e9 the strain from the
  equation gives back 2N to 1e-10, with no correction, Morrow and SWT.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_neuber_and_glinka`: n' = 1: both rules = the closed form e / sqrt(1 + E / K')
  to 1e-13; n' = 0.15: equal to an independent root (scipy brentq) to 1e-12; Glinka strain < Neuber strain.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_cycle_local_values`: fully reversed cycle: zero mean; pulsating cycle: mean e / 2.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_uniform_material_law_estimate`: the parameters of the law for a steel (also
  psi above Rm / E = 0.003) and an aluminium alloy; compatibility of K', n'.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_fe_life_from_the_inverted_equation`: FE box, 2N = 1e5 chosen, the stress
  amplitude from the curve: life 5e4 cycles at every node to 1e-8, safety to 1e-8.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_fe_swt_at_r_minus_one_equals_morrow_at_zero_mean`: +-600 MPa elastic,
  compatible curves: SWT = Morrow to 1e-9 with Neuber and with Glinka.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_fe_morrow_pulsating_by_hand`: 0 -> 500 MPa: Morrow and SWT damage equal to
  the equations solved by brentq to 1e-9.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_fe_strain_life_estimate_and_errors`: no parameters = an error; the estimate
  gives a result and a warning.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_memory_constant_amplitude_unchanged`: fully reversed, pulsating, tensile and
  compressive mean, every notch rule and mean-stress correction: memory = no memory to 1e-10.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_memory_local_path_by_hand`: 0 -> 800 -> 200 -> 500 -> 200 -> -800 -> 800
  (Neuber, K' 1200, n' 0.15): local stress and strain at every turning point equal to the hand calculation with
  independent brentq roots (cyclic curve, doubled branches, the closed loop continuing on the branch from 800, -800 on
  the cyclic curve) to 1e-11.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_memory_loops_counted_by_rainflow`: the ASTM E1049 example by index.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_memory_small_cycles_take_the_mean_of_their_position`: 20 small cycles
  200 <-> 500 after a peak of 800 and before -800: with memory less damage (SWT and Morrow), the mirrored history more
  damage; both damages equal to the hand calculation to 1e-9.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_fe_sequence_memory_setting`: the session with the setting 1 and 0: less
  damage with memory after the overload, equal damage for constant amplitude.
- Without memory the kernel gives the results of the earlier kernel (random histories, 3 000 nodes, every notch rule
  and correction, open and closed blocks: identical bit for bit).

### Sources
1. O. H. Basquin: The exponential law of endurance tests. Proceedings ASTM 10, 625-630, 1910; L. F. Coffin: A study of
   the effects of cyclic thermal stresses on a ductile metal. Transactions ASME 76, 931-950, 1954; S. S. Manson:
   Behavior of materials under conditions of thermal stress. NACA TN 2933, 1953. (not verified)
2. N. E. Dowling: Mechanical Behavior of Materials, 4th edition. Pearson, 2013, chapter 14 (strain-based approach,
   Neuber rule, mean-stress corrections). (not verified against the book pages)
3. H. Neuber: Theory of stress concentration for shear-strained prismatical bodies with arbitrary nonlinear stress-strain
   law. Journal of Applied Mechanics 28, 544-550, 1961. (not verified)
4. K. Molski, G. Glinka: A method of elastic-plastic stress and strain calculation at a notch root. Materials Science and
   Engineering 50, 93-100, 1981. (not verified)
5. J. Morrow: Fatigue properties of metals. Section 3.2 of Fatigue Design Handbook, SAE, 1968. (not verified)
6. K. N. Smith, P. Watson, T. H. Topper: A stress-strain function for the fatigue of metals. Journal of Materials,
   JMLSA 5 (4), 767-778, 1970. (not verified)
7. R. I. Stephens, A. Fatemi, R. R. Stephens, H. O. Fuchs: Metal Fatigue in Engineering, 2nd edition. Wiley, 2001.
   (not verified)
8. A. Baeumel, T. Seeger: Materials Data for Cyclic Loading, Supplement 1. Elsevier, 1990 (uniform material law).
   (not verified against the original; the values follow the secondary literature)
9. R. M. Wetzel (editor): Fatigue Under Complex Loading: Analyses and Experiments. SAE AE-6, 1977 (local strain
   approach, memory of the hysteresis loops). (not verified)
10. D. F. Socie, G. B. Marquis: Multiaxial Fatigue. SAE International, 2000 (variable amplitude, cycle counting and the
    material memory). (not verified)
11. R. W. Landgraf, F. D. Richards, N. R. LaPointe: Fatigue life predictions for a notched member under complex load
    histories. In [9], 95-106, 1977; S. D. Downing, D. F. Socie: Simple rainflow counting algorithms. International
    Journal of Fatigue 4 (1), 31-40, 1982. (not verified)

## fatigue_strain_critical_plane

### Purpose
Multiaxial low-cycle and medium-cycle fatigue by strain-based critical-plane criteria. It is an option of the
`fatigue` analysis in the load history mode: setting `equivalent` critical_plane together with `life_model`
strain_life and `cp_criterion` fatemi_socie or brown_miller. Use it for shear and for non-proportional loading at
notches, where the local strain goes above the elastic range. The result per node is the damage, the life, the safety
factor on the stress, the largest shear strain amplitude and the normal of the critical plane.

### Method
- Stress history at a node: sigma(t) = sum_i f_i(t) S_i (linear-elastic FE stresses, as in `fatigue`).
- Equivalent elastic amplitude e = half of the largest von Mises range over all pairs of time points of the block.
- Notch rule (setting `notch`, as in `fatigue_strain_life`) on e with the cyclic Ramberg-Osgood curve: local
  equivalent amplitude s and plastic strain amplitude ep = (s / K')^(1 / n').
- Local strain tensor (ASSUMPTION: proportional loading, a simplification in the spirit of Hoffmann and Seeger [6]):
  local stress L(t) = (s / e) sigma(t); local strain = Hooke of L(t) (E, nu) + the plastic part 3/2 p dev(L(t)),
  p = ep / s (J2 flow rule, plastic Poisson's ratio 1/2 [5]). Uniaxial: the amplitudes of `fatigue_strain_life`;
  pure shear: tau = s / sqrt(3), plastic shear strain sqrt(3) ep.
- On a plane with the normal n: normal strain eps_n(t), normal stress sigma_n(t) (local), and the engineering shear
  strain gamma_d(t) in a direction d of the plane.
- Critical plane = the plane and direction of the largest shear strain amplitude gamma_a = (max - min) / 2 of
  gamma_d(t) [1, 2, 4]. Ties: the largest amplitude belongs to the two planes of the largest shear of the governing
  strain range (eps at the time of the maximum minus eps at the time of the minimum), or to a cone of planes when two
  of its principal values are equal (a uniaxial-like range). The tie plane with the largest damage decides.
- Fatemi-Socie [1] (`cp_criterion` fatemi_socie), per rainflow cycle of gamma_d(t):
  gamma_a (1 + k sigma_n,max / sigma_y) = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0, G = E / (2 (1 + nu)).
- Brown-Miller [2, 3] (`cp_criterion` brown_miller), case A, with the Morrow term [4]:
  gamma_a + S d_eps_n = A (sigma'_f - 2 sigma_n,m) / E (2N)^b + B eps'_f (2N)^c, A = (1 + nu) + (1 - nu) S,
  B = 1.5 + 0.5 S. For nu = 0.3 this is A = 1.3 + 0.7 S [4]. S = 0.5 gives the common form
  d_gamma / 2 + d_eps_n / 2 = 1.65 sigma'_f / E (2N)^b + 1.75 eps'_f (2N)^c.
- sigma_n,max (largest local normal stress), sigma_n,m (middle of its extremes) and d_eps_n (range of the normal
  strain) are values of the block on the plane.
- Miner damage per block; life in blocks = 1 / D; safety = the multiple of the elastic stress at which `blocks`
  repetitions give D = 1.

### Why this option
- Under shear and non-proportional loading, cracks start on planes of high shear strain. The normal stress or the
  normal strain on that plane opens the crack and accelerates the growth. Both criteria use these two quantities
  [1, 2, 4].
- Fatemi-Socie suits materials that fail by shear cracks; the normal stress term also includes the mean stress and the
  additional hardening of non-proportional loading [1, 4]. Brown-Miller uses the normal strain and suits ductile
  metals [2, 4].
- With the given constants of Brown-Miller, uniaxial loading gives exactly the uniaxial strain-life curve: the
  elastic terms and the plastic terms of the two equations agree one by one (with nu_e = nu, nu_p = 0.5). So the
  criterion needs only the axial strain-life parameters.
- The notch rule on the equivalent amplitude gives a local strain from one linear FE analysis. A nonlinear FE analysis
  or a cyclic plasticity model is not necessary. The price is the proportional assumption (see Checks).

### Internal procedure
- Settings: `equivalent` critical_plane, `life_model` strain_life, `cp_criterion` fatemi_socie | brown_miller,
  `notch` neuber | glinka | none, `en_mean_stress` (Brown-Miller: morrow = with the Morrow term, none = without;
  swt is replaced by morrow with a warning; Fatemi-Socie: not used). The plane search settings `cp_planes`,
  `cp_directions`, `cp_candidates` and the other settings of `fatigue` apply (`blocks`, `closed_blocks`, `refine`,
  `worst`).
- Material fields: the strain-life fields of `fatigue_strain_life` (`en_sigma_f`, `en_b`, `en_eps_f`, `en_c`,
  `en_K`, `en_n` or the estimate `en_estimate`), and:
  `en_tau_f`, `en_b0`, `en_gamma_f`, `en_c0` (shear strain-life; 0 = ESTIMATE from the axial parameters by von Mises:
  tau'_f = sigma'_f / sqrt(3), b0 = b, gamma'_f = sqrt(3) eps'_f, c0 = c; the result then has a warning);
  `en_k_fs` (k; 0 = 1.0, assumed, with a warning); `en_sigma_y` (0 = Re, else the cyclic 0.2 % proof stress
  K' 0.002^n'); `en_bm_s` (S, default 0.5).
- Equivalent amplitude: all pairs of time points (T (T - 1) / 2 per node).
- Plane search: the same start set and pattern search as `fatigue_critical_plane` (Fibonacci half sphere, the
  principal directions and the six largest-shear planes of the strain at the time of the largest strain norm,
  refinement to 1e-5 rad). Score of a plane = the largest shear strain amplitude over `cp_directions` directions;
  the final direction by a golden-section search (40 steps).
- Ties: the eigenvectors v0, v2 of the governing strain range give the planes (v0 +- v2) / sqrt(2). When two
  principal values agree within 1e-6 of the spread, the cone of tie planes is sampled at 72 angles (5 degrees) and
  refined by a golden-section search (40 steps). A tie plane must have at least (1 - 1e-7) times the amplitude of the
  searched plane.
- On the critical plane: rainflow (ASTM E1049, the same counting as `fatigue`) of gamma_d(t); every cycle by the
  life equation, solved for log10(2N) in [0, 30] by the safeguarded Newton method of `fatigue_strain_life`.
- Safety: bisection on the stress multiple; the critical plane and direction of the design loading are kept, the
  notch rule and the plasticity are evaluated again for every multiple.
- Numba kernel `feab_fatigue/strain_critical_plane.py`, in parallel over the nodes, in chunks of 20 000
  (node, material) pairs.
- Fields: as `fatigue` (load history), `strain_amplitude` = the largest engineering shear strain amplitude on the
  critical plane, plane normal `plane_nx`, `plane_ny`, `plane_nz`. The summary gives `en_parameters`,
  `cp_strain_parameters` (with the source of every estimate) and the equation.
- Time: 8 281 nodes, two cases, 97 time points: about 2.6 s.

### Checks
- The criteria need `life_model` strain_life and the load history mode (static source); with stress_life the analysis
  stops with an error. Findley and the normal criterion stay stress-life options.
- Parameters: as `fatigue_strain_life`; `en_b0`, `en_c0` <= 0 (0 = estimate), `en_bm_s` >= 0.
- Warnings: shear parameters estimated (Fatemi-Socie), k assumed, SWT replaced by Morrow (Brown-Miller).
- Limitations: the proportional assumption scales the whole stress tensor (also the mean) by the ratio of the
  equivalent amplitude; under strongly non-proportional loading the real local strain can be larger (additional
  hardening is not modelled). The block values of sigma_n,max, sigma_n,m and d_eps_n are exact for constant amplitude
  and conservative for variable amplitude. No memory of the loading sequence.

### Validation
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_uniaxial_brown_miller_equals_strain_life_with_compatible_curves`: +-e in z
  (three amplitudes, Neuber, Glinka, none), compatible curves: Brown-Miller life = the uniaxial strain-life inversion,
  largest deviation 1.9e-14 (limit 1e-8); gamma_a = (1 + nu) s / E + 1.5 ep on the 45 degree plane.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_uniaxial_brown_miller_closed_form`: any curve, nu and S: the life equals
  the closed form A s / E + B ep = A sigma'_f / E (2N)^b + B eps'_f (2N)^c (scipy brentq) to 1e-8.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_uniaxial_fatemi_socie_closed_form`: 45 degree plane, sigma_n,max = s / 2,
  against brentq to 1e-8.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_pure_torsion_fatemi_socie_is_the_shear_strain_life_equation`: tau = +-150,
  350, 700 MPa (Neuber): Fatemi-Socie = the shear strain-life equation gamma_a = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0
  solved by brentq, largest deviation 2.2e-14 (limit 1e-8); plane x or z.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_pure_torsion_brown_miller_by_hand`: eps_n = 0 on the shear planes:
  gamma_a = 1.65 sigma'_f / E (2N)^b + 1.75 eps'_f (2N)^c, largest deviation 1.8e-14 (limit 1e-8).
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_out_of_phase_tension_torsion_against_brute_force`: tension sin(wt) with
  shear cos(wt) + mean (90 degrees out of phase; shear-dominated, tension-dominated with a cone of tie planes, and
  biaxial tension), both criteria, notch none with plasticity: against a numpy brute-force search on the same samples
  (dense plane grid and Nelder-Mead for the largest amplitude, all sample pairs for the tie planes, a dense cone grid
  for the largest damage): amplitude to 2.2e-16, damage to 1.9e-14 (limits 1e-8 and 1e-6).
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_safety_and_morrow_term`: the kernel on the history times the safety gives
  blocks D = 1 to 1e-8; the Morrow term increases the damage of a pulsating cycle.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_multiaxial_parameters_and_estimates`: the estimates and the given values.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_fe_brown_miller_uniaxial_equals_strain_life`: FE box, +-600 MPa elastic,
  Neuber: Brown-Miller = `fatigue_strain_life` at every node to 1e-8, plane at 45 degrees to z; Fatemi-Socie gives the
  estimate warning.
- Not validated against test data of a material: the proportional local strain assumption for non-proportional
  loading (not verified).

### Sources
1. A. Fatemi, D. F. Socie: A critical plane approach to multiaxial fatigue damage including out-of-phase loading.
   Fatigue and Fracture of Engineering Materials and Structures 11 (3), 149-165, 1988. (not verified)
2. M. W. Brown, K. J. Miller: A theory for fatigue failure under multiaxial stress-strain conditions. Proceedings of
   the Institution of Mechanical Engineers 187, 745-755, 1973. (not verified)
3. F. A. Kandil, M. W. Brown, K. J. Miller: Biaxial low-cycle fatigue fracture of 316 stainless steel at elevated
   temperatures. Book 280, The Metals Society, London, 203-210, 1982 (the constants A and B). (not verified)
4. D. F. Socie, G. B. Marquis: Multiaxial Fatigue. SAE International, 2000 (the Fatemi-Socie and Brown-Miller
   equations, A = 1.3 + 0.7 S, B = 1.5 + 0.5 S, the estimates of the shear parameters). (not verified against the book
   pages)
5. N. E. Dowling: Mechanical Behavior of Materials, 4th edition. Pearson, 2013 (J2 plasticity, plastic Poisson's
   ratio 0.5). (not verified against the book pages)
6. M. Hoffmann, T. Seeger: A generalized method for estimating multiaxial elastic-plastic notch stresses and strains,
   Part 1: Theory. Journal of Engineering Materials and Technology 107, 250-254, 1985 (the idea of an equivalent notch
   rule; FEAB uses a simplified proportional form, not the published method). (not verified)
7. ASTM E1049-85 (reapproved 2017): Standard Practices for Cycle Counting in Fatigue Analysis (see the `fatigue` entry).
