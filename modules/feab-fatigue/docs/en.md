# Fatigue (feab-fatigue)

Optional FEAB module: the life of a part under a load that changes in time.

- Analysis type `fatigue`: post-processing of a linked analysis (role `source`), no equations are solved. The entries below.
- Load `load_history` of this analysis: the factor of one static load case over the time of the load block.
- Calculator `fatigue_life`: nominal stresses without a mesh ([fatigue_life](fatigue_life_en.md)).

Choose the method by the load and the material:

| Load and material | Method | Settings to change | Entry |
|---|---|---|---|
| Load history, elastic stresses, many cycles, principal directions that stay | stress-life | none | [fatigue](#fatigue) |
| Random vibration (`source` = `random_vibration`) | spectral, Dirlik | `exposure_s` | [fatigue](#fatigue) |
| Shear, tension with torsion, load cases out of phase; elastic stresses | critical plane: Findley (ductile metal) or normal stress (brittle material) | `equivalent` critical_plane, `cp_criterion` findley or normal | [fatigue_critical_plane](#fatigue_critical_plane) |
| Notch with a stress above the yield strength, few cycles | strain-life | `life_model` strain_life | [fatigue_strain_life](#fatigue_strain_life) |
| The same notch under shear or load cases out of phase | strain-based critical plane | `equivalent` critical_plane, `life_model` strain_life, `cp_criterion` fatemi_socie or brown_miller | [fatigue_strain_critical_plane](#fatigue_strain_critical_plane) |

Settings of the analysis (SL stress-life, SP spectral, CP critical plane, EN strain-life, EC strain-based critical plane):

| Setting | Default | Meaning | Used by |
|---|---|---|---|
| `blocks` | 1e6 | design repetitions of each load block | SL, CP, EN, EC |
| `closed_blocks` | 1 | 1 = the block repeats, every cycle closes; 0 = an open rest counts as half cycles | SL, CP, EN, EC |
| `refine` | 1 | > 1 divides every time interval of the history | SL, CP, EN, EC |
| `worst` | 10 | number of worst nodes in the summary | all |
| `equivalent` | signed_von_mises | or max_principal, critical_plane | SL, EN; critical_plane switches to CP or EC |
| `life_model` | stress_life | or strain_life | strain_life switches to EN or EC |
| `mean_stress` | goodman | or gerber, none | SL, CP with `normal` |
| `marin` | 1 | product of the Marin factors, multiplies S_D; above 0, at most 1.5 | SL, SP, CP |
| `exposure_s` | 0 | exposure time in s, must be given | SP |
| `spectral_method` | dirlik | or narrow_band | SP |
| `cp_criterion` | findley | or normal (CP); fatemi_socie, brown_miller (EC) | CP, EC |
| `cp_ratio` | 1.7320508 | ratio of the fatigue limits tension / torsion; sqrt(3) = a ductile metal | CP with `findley` |
| `cp_planes` | 100 | start planes of the search, at least 10 | CP, EC |
| `cp_directions` | 18 | shear directions in a plane, at least 4 | CP, EC |
| `cp_candidates` | 3 | planes refined further, at least 1 | CP, EC |
| `notch` | neuber | or glinka, none | EN, EC |
| `en_mean_stress` | swt | or morrow, none | EN; EC with `brown_miller` |
| `en_estimate` | none | or uniform_material_law | EN, EC |
| `sequence_memory` | 1 | 1 = the order of the loads counts; 0 = every cycle on its own | EN |

The material fields of the curves (`fatigue_*`, `en_*`) and the result fields belong to FEAB, so a project keeps them without the
module. The form of the entries is that of the [methods of FEAB](../../../docs/methods/README.md).

## fatigue

### Purpose
High-cycle fatigue of the FE model: the damage, the life and the safety factor on the stress at every node. A `static` source
gives stress-life fatigue from a load history, a `random_vibration` source spectral fatigue over an exposure time.

### Method
Load history (source `static`): each case of the fatigue analysis is one load block. A `load_history` channel gives the
factor f_i(t) of the static case i (`load_case`):
- `shape` table: `points` (time, factor), linear between them, the end values hold outside;
- `shape` sine: `mean` + `amplitude` sin(2 pi `cycles` t / `duration` + `phase_deg`);
- `scale` (default 1) multiplies the channel. Several channels on one case add.

The stress at a node is the superposition of the linear static stresses S_i:

```
sigma(t) = sum_i f_i(t) S_i
```

1. Equivalent stress with a sign: `signed_von_mises` = von Mises with the sign of the principal stress of the largest magnitude;
   `max_principal` = that principal stress. The principal stresses come from the closed form of Smith [12].
2. Rainflow counting: the three-point method of ASTM E1049-85 [1] on the reversals. The residue counts as half cycles, so a
   2-point history gives one half cycle. A repeated block (`closed_blocks` 1) is first rotated to start and end at its largest
   absolute value; then every cycle closes.
3. Mean stress s_m [4, 5], only for a tensile mean (a compressive mean gives no benefit); s_a = amplitude of the cycle.
4. S-N curve in amplitudes (Basquin with a knee [3]) and the damage sum of Miner [2].

```
Goodman:  s = s_a / (1 - s_m / Rm)          Gerber:  s = s_a / (1 - (s_m / Rm)^2)
N = N_D (S_D / s)^k     for s >= S_D
N = N_D (S_D / s)^k2    below S_D;  k2 = 0: fatigue limit, no damage
D = sum n_i / N_i  per block            life = 1 / D  blocks
```

Safety = the multiple of the stress (amplitudes and means together) at which `blocks` repetitions give D = 1.

Random vibration (source `random_vibration`): the source keeps the spectral moments of the equivalent von Mises stress process
of Preumont and Piefort [8]. It is the same quadratic form as the Segalman RMS, so m_0 = the von Mises variance.

```
m_p = integral f^p G_vm(f) df,  p = 0, 1, 2, 4      G_vm = trace(Q G_sigma)
nu_0 = sqrt(m2 / m0)  zero crossings                nu_p = sqrt(m4 / m2)  peaks
gamma = m2 / sqrt(m0 m4)  irregularity
```

- Narrow band (Bendat [7]): Rayleigh amplitudes at the rate nu_0. Without a knee, with sigma = sqrt(m0) and the exposure time T:

```
E[D] = nu_0 T / C (sqrt(2) sigma)^k Gamma(1 + k / 2),   C = N_D S_D^k
```

- Dirlik [6]: amplitudes Z = s / sqrt(m0) at the rate nu_p, with the coefficients D1, D2, D3, Q, R of [6, 10] and the density

```
p(Z) = D1 / Q e^(-Z / Q) + D2 Z / R^2 e^(-Z^2 / (2 R^2)) + D3 Z e^(-Z^2 / 2)
```

- The integrals over the two branches of the S-N curve are exact (regularised incomplete gamma functions).
- Safety = the multiple of the stress at which the damage over the exposure time is 1.

### Why this option
- Superposition of static cases is exact for a linear model and fast: one static solution per case, any history.
- With the sign of the dominant principal stress a tension-compression cycle counts with its full range. Pure shear has no defined
  sign: use [fatigue_critical_plane](#fatigue_critical_plane) for shear and non-proportional loads.
- Rainflow counting is the standard method [1].
- Dirlik [6] is the general method for broad-band processes [9, 10]. The narrow-band formula is given for comparison: exact for a
  narrow-band process, conservative for a broad-band one.
- Four moments per node in place of the stress PSD keep the memory small.

### Internal procedure
Module `feab_fatigue/analysis.py`; settings: the [table above](#fatigue-feab-fatigue).

S-N curve of the material:
- Given: `fatigue_SD`, `fatigue_ND` (1e6), `fatigue_k`, `fatigue_k2` (0).
- `fatigue_SD` 0: an ESTIMATE from Rm, for steels only (E >= 150 000 MPa) [4]. The result has a warning.
  - S_e' = 0.5 Rm at 1e6 cycles (700 MPa when Rm > 1400 MPa), a fatigue limit below;
  - 0.9 Rm at 1e3 cycles, a straight line in log-log between the two points.
- `marin` multiplies S_D [4]. In the estimate the point 0.9 Rm at 1e3 stays and the slope follows.
- [Temperature-dependent materials](../../../docs/methods/en/kernel.md#temperature_dependent_material): the mean-stress correction
  and the estimate take Rm at the node temperature of the hottest static case. A given curve does not change (a warning).

Load history:
- Time points: the table points and, for a sine, 24 points per cycle plus the exact peaks. A sine longer than 83 333 cycles is
  refused: use fewer cycles and more repetitions (`blocks`).
- `refine` > 1 adds points inside every interval: the equivalent of a non-proportional path can have a reversal between two points.
- Channels of one static case (proportional): eq(f S) = f eq(S), so f(t) is counted once and scaled per node. Channels of more
  cases: the equivalent history is counted at every node.
- Safety: bisection to a relative 1e-12; above 1e6: infinite.

Random vibration:
- Safety: a search in the logarithm of the multiple within [1e-6, 1e6]; above: infinite.
- The summary gives at the node of the largest RMS the 3-sigma von Mises stress, Re, and the share of the narrow-band damage from
  amplitudes above 3 sigma, Q(1 + k / 2, 4.5).

Interface of materials: every material is assessed at the node and the worse result is kept (largest damage, then smallest
safety). With a `static` source each material has its own stress there, not the mean of the parts.

| `source` | Result fields |
|---|---|
| `static` | `damage` (per block), `total_damage` (blocks x damage), `life_blocks`, `safety`, `amplitude_MPa` |
| `random_vibration` | `damage` (of `spectral_method`), `damage_dirlik`, `damage_narrow_band`, `life_s`, `safety`, `vm_rms_MPa`, `zero_crossing_Hz`, `peak_rate_Hz`, `irregularity` |

The summary gives the worst nodes with coordinates and the S-N curves used.

Design factors of space standards [11] (for example a life factor) are not applied: put them into `blocks` or `exposure_s`.

### Checks
FEAB refuses:
- a source that is not `static` or `random_vibration`, or has another mesh or other materials;
- a fatigue case without a channel, a channel of an unknown static case, a `load_history` in another analysis type;
- a mean-stress correction without Rm of every material;
- `fatigue_SD` without `fatigue_k` > 0; an estimate without Rm or for a material that is not a steel;
- spectral: `exposure_s` not above 0, `equivalent` other than signed_von_mises, `load_history` channels.

Warnings:
- **Lost shear reversal: the damage is too low, use `critical_plane`.** With channels of several cases the signed equivalent can
  miss a reversal of the shear. FEAB compares its amplitude with half the equivalent of the largest stress difference between two
  times. The warning comes below 90 % at a node with more than 20 % of the largest such value.
- An estimated S-N curve.
- Spectral: a 3-sigma von Mises stress above Re (the linear estimate is not valid there); more than 5 % of the narrow-band damage
  from amplitudes above 3 sigma (a test input clipped at 3 sigma gives less damage).

### Validation
`modules/feab-fatigue/tests/test_fatigue.py`:

| Case | Result | Limit |
|---|---|---|
| Example history of ASTM E1049 [1] | ranges 3 (0.5), 4 (1.5), 6 (0.5), 8 (1.0), 9 (0.5); closed block +-1 = one full cycle | exact |
| 200 random histories | the same cycles as the `rainflow` package | |
| Uniform 100 MPa, +-1, 1000 blocks | D = 1 / N(100), open block half of it; safety 0.8 x 1000^0.2 | 1e-12; 1e-9 |
| 0 -> 100 MPa, Rm 400: Goodman, Gerber, no correction | hand calculation | 1e-12 |
| Two cases, non-proportional | numpy reference (eigvalsh, counted cycles, Miner) | 1e-9 |
| Two half channels on one case | one channel | 1e-12 |
| Sine of 5 cycles | D = 5 / N; uniaxial: max principal = signed von Mises | 1e-9 |
| Estimate from Rm | N(0.9 Rm) = 1e3, also with the Marin factor | |
| Bimodal PSD, narrow band and Dirlik | lives of FLife 2.2.2 [10], an independent implementation | 1e-9 |
| Oscillator response, gamma 0.994 | narrow band = closed form; Dirlik / narrow band 0.994; safety D^(-1/k) | 1e-12; 1 %; 1e-9 |
| Cantilever on a shaker, every node | m_0 = (von Mises RMS)^2; narrow-band damage = closed form | 1e-12; 1e-10 |
| The same, broad-band node, gamma 0.31 | Dirlik / narrow band 0.79 | |

`test_fatigue_in_the_program.py`: the own stress of each material at an interface, the estimate from Rm(T), the lost shear
reversal.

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
Multiaxial high-cycle fatigue, an option of [fatigue](#fatigue) with a load history. Use it for shear, for combined tension and
torsion and for non-proportional loads: a signed equivalent stress has no clear sign there. It adds the normal of the critical
plane to the results.

### Method
The stress history sigma(t) is that of [fatigue](#fatigue). On a plane with the unit normal n and the axes e1, e2:

```
sigma_n(t) = n . sigma(t) n                      normal stress
tau(t) = sigma(t) n - sigma_n(t) n               shear vector in the plane
tau_d(t) = tau(t) . d                            projection onto a direction of the plane
d = cos(theta) e1 + sin(theta) e2,  theta in [0, pi)
```

The shear amplitude tau_a: rainflow counts each of the `cp_directions` projections, the direction with the largest damage decides.
For an elliptical shear path this gives the major semi-axis [3].

Findley [1] (`cp_criterion` findley), for each shear cycle:

```
f = tau_a + k sigma_n,max                        sigma_n,max = largest normal stress on the plane over the block
k = (2 - s) / (2 sqrt(s - 1))                    s = f_-1 / t_-1 = cp_ratio, 1 < s <= 2 [2]
lambda = (k + sqrt(1 + k^2)) / 2                 f / lambda enters the uniaxial S-N curve
```

- s is the ratio of the fatigue limits in tension and in torsion.
- Fully reversed uniaxial tension sigma_a gives f / lambda = sigma_a; pure torsion tau_a gives s tau_a.

Normal stress (`cp_criterion` normal): rainflow of sigma_n(t) with the correction `mean_stress`. In uniaxial loading this is the
max principal method.

The critical plane is the plane with the largest Miner damage per block. Safety = the multiple of the stress at which `blocks`
repetitions give D = 1 on that plane.

### Why this option
- Fatigue cracks start on planes of high shear or normal stress. The method looks at these planes, so it has no sign problem in
  shear and follows rotating principal directions [2].
- Findley is a common criterion for ductile metals in high-cycle fatigue [2]. The normal stress criterion suits brittle materials
  and checks the uniaxial limit.
- Projection onto directions is robust for any load path. Before the refinement the error of the shear amplitude is at most
  1 - cos(pi / (2 cp_directions)), 0.4 % for 18 directions.
- The refined search finds the maximum to about 1e-5 rad. A plain grid would need about 10^10 planes for that.

### Internal procedure
Kernel `feab_fatigue/critical_plane.py`; settings: the [table above](#fatigue-feab-fatigue).
1. Start normals: `cp_planes` normals of a Fibonacci lattice on the half sphere (about 14 degrees apart for 100), and the three
   principal directions at the time of the largest stress norm.
2. Score of a plane: the damage per block. Where no cycle damages (below a fatigue limit), the score is -1 / amplitude, so the
   search still goes to the largest amplitude.
3. The best `cp_candidates` normals that are more than twice the lattice spacing apart are refined by a pattern search: 8
   neighbours at the angle h, the best one is taken. Without an improvement h is halved, from the lattice spacing to 1e-3 rad.
4. The best plane is refined on to 1e-5 rad. There a golden-section search (40 steps) refines the shear direction within
   +-pi / cp_directions of the best one.

- Fields: those of a `static` source and the plane normal `plane_nx`, `plane_ny`, `plane_nz` (sign: n_z >= 0). The summary gives
  k, lambda, s and the number of planes and directions.
- Time for 8 281 nodes, two non-proportional channels, 103 time points, 8 threads: Findley about 6 s, normal criterion about 0.9
  s, signed von Mises 0.1 s.

### Checks
- `cp_ratio` in (1, 2]; `cp_planes` >= 10, `cp_directions` >= 4, `cp_candidates` >= 1.
- Findley and the normal criterion need a `static` source and `life_model` stress_life. The criteria fatemi_socie and brown_miller
  need strain_life: [fatigue_strain_critical_plane](#fatigue_strain_critical_plane).
- The normal criterion with a mean-stress correction needs Rm of every material.

### Validation
`modules/feab-fatigue/tests/test_fatigue_critical_plane.py`:

| Case | Result | Limit |
|---|---|---|
| s = 2; s = sqrt(3) | k = 0; torsion / tension sqrt(1 + k^2) / lambda = s | 1e-14 |
| +-100 MPa in x and in z, Findley | amplitude 100 MPa; damage 1 / N(100) | 1e-8; 1e-7 |
| The same, normal criterion | max principal; plane normal = the principal direction | 1e-12 |
| Torsion tau = +-60 MPa, s = sqrt(3) and 1.5 | Findley s tau_a; plane tilt atan(k) / 2; normal criterion tau_a | 1e-8 |
| sigma sin(wt) with tau cos(wt), three amplitude pairs | analytic reference of the test: deviation 3e-11 | 1e-3 |
| Safety | (1 / (blocks D))^(1 / k) | 1e-9 |
| FE box in uniform tension | normal criterion = max principal at every node, Findley amplitude 100 MPa, plane normal z | 1e-9 |

The analytic reference of the out-of-phase case: harmonic normal stress, major semi-axis of the shear ellipse, dense plane grid
and a local optimisation.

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
Low-cycle and medium-cycle fatigue at notches, where the local stress goes above the yield strength. An option of
[fatigue](#fatigue) with a load history. It converts the linear-elastic FE stress to a local elastic-plastic strain and takes the
life from the strain-life curve of the material.

### Method
The history e(t) of the equivalent stress is formed and counted by rainflow as in [fatigue](#fatigue). e is a pseudo-elastic
stress.

Cyclic stress-strain curve (Ramberg-Osgood). A hysteresis branch is the curve doubled (Masing), so the amplitudes of a cycle lie
on the cyclic curve itself:

```
eps = sigma / E + (sigma / K')^(1 / n')
```

Notch rule (`notch`) from the elastic amplitude e_a = range / 2, here e:

```
neuber [3]:         sigma eps = e^2 / E
glinka (ESED) [4]:  sigma^2 / (2 E) + sigma / (n' + 1) (sigma / K')^(1 / n') = e^2 / (2 E)
none:               sigma = e  (the FE stress is the local stress), eps from the curve
```

Sequence memory (`sequence_memory` 1) [2, 9, 10, 11]: the local stress-strain path follows the turning points of e(t).
- The first loading goes on the cyclic curve from zero.
- Every reversal starts a doubled branch at the last reversal point e_r. The notch rule applies to the increment of the branch:

```
d_e = e - e_r      d_sigma = 2 sigma(d_e / 2)      d_eps = 2 eps(d_sigma / 2)
```

- When a branch reaches the point where an earlier loop started, that loop closes. The path continues on the branch it came from,
  as if the loop had not happened. Beyond the largest |e| so far the path is on the cyclic curve again.
- The closed loops are the rainflow cycles of e (the same closing condition). So every cycle has its own loop with the strain
  amplitude eps_a (half the strain range), sigma_max and sigma_m = (sigma_max + sigma_min) / 2.
- Small cycles after a tensile overload sit lower than on the cyclic curve from zero (compressive residual stress at the notch),
  after a compressive overload higher.

Without memory (`sequence_memory` 0) every cycle is evaluated on its own. The extreme with the larger |e| goes on the cyclic curve
from zero, the other extreme lies the local stress range away. For constant amplitude both ways give the same result.

Life in reversals 2N (Coffin-Manson-Basquin) [1, 2] with the correction `en_mean_stress`:

```
none:        eps_a = sigma'_f / E (2N)^b + eps'_f (2N)^c
morrow [5]:  eps_a = (sigma'_f - sigma_m) / E (2N)^b + eps'_f (2N)^c
swt [6]:     sigma_max eps_a = sigma'_f^2 / E (2N)^(2b) + sigma'_f eps'_f (2N)^(b+c),  no damage for sigma_max <= 0
```

SWT = Smith-Watson-Topper. Damage, life and safety: as in [fatigue](#fatigue), the safety on the elastic stress.

### Why this option
- When the stress at a notch of a metal part goes above the yield strength, the local strain decides the life. Strain-life is the
  standard method for this case [2, 7].
- The notch rules give the local strain from one linear FE analysis; a nonlinear one is not necessary. Neuber is conservative
  (more strain), Glinka gives less strain [4, 7].
- SWT is the usual mean-stress correction for most metals. Morrow suits steels in compression-dominated loading [7].
- Material parameters are inputs. The uniform material law [8] is only an estimate for a first check.
- Sequence memory is the standard procedure for variable amplitude [2, 9, 10, 11]: the mean-stress corrections need the local mean
  stress of a loop, which depends on its place in the history.

### Internal procedure
Kernel `feab_fatigue/strain_life.py`; settings: the [table above](#fatigue-feab-fatigue).

| Material field | Symbol |
|---|---|
| `en_sigma_f`, `en_b` | sigma'_f [MPa], b |
| `en_eps_f`, `en_c` | eps'_f, c |
| `en_K`, `en_n` | K' [MPa], n'; 0 = from the compatibility of the curves: n' = b / c, K' = sigma'_f / eps'_f^n' |

`en_estimate` uniform_material_law with `en_sigma_f` 0: the uniform material law of Baeumel and Seeger [8] from Rm and E. The
result has a warning (ESTIMATE). A temperature-dependent material takes Rm and E at the node temperature.

| Material | sigma'_f | b | eps'_f | c | K' | n' |
|---|---|---|---|---|---|---|
| steel (E >= 150 000 MPa) | 1.5 Rm | -0.087 | 0.59 psi | -0.58 | 1.65 Rm | 0.15 |
| aluminium and titanium alloys | 1.67 Rm | -0.095 | 0.35 | -0.69 | 1.61 Rm | 0.11 |

psi = 1 for Rm / E <= 0.003, else 1.375 - 125 Rm / E.

- Local stress: safeguarded Newton method on [0, e] to a relative 1e-15. Life: the same method on log10(2N) in [0, 30] to 1e-14.
  Above 1e30 reversals: no damage; below one reversal: 2N = 1.
- The path is not proportional to the stress, so the search for the safety computes it again for every multiple.
- Fields: as `fatigue` with a `static` source, with `strain_amplitude` (the largest local strain amplitude) in place of
  `amplitude_MPa`. The summary gives the parameters of every material (`en_parameters`).
- Time for 8 281 nodes, two non-proportional channels, 103 time points: about 0.5 s.

Assumptions:
- a stabilised cyclic curve from the first cycle: no cyclic hardening or softening;
- no ratcheting or mean stress relaxation beyond what the Masing branches give;
- the notch rule applies per branch to the uniaxial equivalent stress e; the multiaxial notch state is not followed.

### Checks
- `en_sigma_f` given: `en_b` < 0, `en_eps_f` > 0, `en_c` < 0. E > 0 always. Without parameters and without the estimate: an error.
- The estimate needs Rm.
- Strain-life needs a `static` source. With `equivalent` critical_plane it takes only fatemi_socie and brown_miller.
- The warning of a lost shear reversal ([fatigue](#fatigue)) comes here too. The remedy is then
  [fatigue_strain_critical_plane](#fatigue_strain_critical_plane), not Findley.

### Validation
`modules/feab-fatigue/tests/test_fatigue_strain_life.py`:

| Case | Result | Limit |
|---|---|---|
| 2N from 10 to 1e9; no correction, Morrow, SWT | the strain of the equation gives back 2N | 1e-10 |
| Neuber and Glinka, n' = 1; n' = 0.15 | closed form e / sqrt(1 + E / K'); root of scipy brentq, Glinka strain < Neuber strain | 1e-13; 1e-12 |
| Fully reversed cycle; pulsating cycle | mean 0; mean e / 2 | |
| Uniform material law | parameters of a steel (also psi above Rm / E = 0.003) and an aluminium alloy; K', n' compatible | |
| FE box, 2N = 1e5 chosen, amplitude from the curve | life 5e4 cycles at every node; safety | 1e-8 |
| +-600 MPa elastic, compatible curves, Neuber and Glinka | SWT = Morrow | 1e-9 |
| 0 -> 500 MPa | Morrow and SWT damage = the equations solved by brentq | 1e-9 |
| Constant amplitude, any mean, notch rule and correction | memory = no memory | 1e-10 |
| 0 -> 800 -> 200 -> 500 -> 200 -> -800 -> 800, Neuber, K' 1200, n' 0.15 | local stress and strain at every turning point = hand calculation | 1e-11 |
| Loops of the ASTM E1049 example by index | the counted cycles | exact |
| 20 small cycles 200 <-> 500 after a peak of 800 and before -800 | less damage with memory (SWT and Morrow), the mirrored history more; both = hand calculation | 1e-9 |
| Setting `sequence_memory` 1 and 0 in FEAB | less damage after the overload, equal damage for constant amplitude | |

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
Multiaxial low-cycle and medium-cycle fatigue, an option of [fatigue](#fatigue) with a load history. Use it for shear and for
non-proportional loads at notches where the local strain goes above the elastic range. It adds the largest shear strain amplitude
and the normal of the critical plane to the results.

### Method
The stress history sigma(t) is that of [fatigue](#fatigue) (linear-elastic FE stresses).

1. Equivalent elastic amplitude e = half of the largest von Mises range over all pairs of time points of the block.
2. The notch rule of [fatigue_strain_life](#fatigue_strain_life) on e gives the local equivalent amplitude s and the plastic
   strain amplitude ep = (s / K')^(1 / n').
3. Local strain tensor. ASSUMPTION: proportional loading, a simplification in the spirit of Hoffmann and Seeger [6].

   ```
   local stress  L(t) = (s / e) sigma(t)
   local strain  = Hooke of L(t) (E, nu) + 3/2 p dev(L(t)),   p = ep / s   (J2 flow, plastic Poisson's ratio 1/2 [5])
   ```

   Uniaxial loading gives the amplitudes of `fatigue_strain_life`. Pure shear gives tau = s / sqrt(3) and the plastic shear
   strain sqrt(3) ep.
4. On a plane with the normal n: the normal strain eps_n(t), the local normal stress sigma_n(t) and the engineering shear strain
   gamma_d(t) in a direction d.
5. Critical plane = the plane and direction of the largest shear strain amplitude gamma_a = (max - min) / 2 of gamma_d(t) [1, 2,
   4].

Ties: several planes can have the same largest amplitude. The one with the largest damage decides. The tie planes come from the
governing strain range (eps at the time of the maximum minus eps at the time of the minimum):
- the two planes of its largest shear;
- a cone of planes when two of its principal values are equal (a uniaxial-like range).

Life of every rainflow cycle of gamma_d(t):

```
fatemi_socie [1]:     gamma_a (1 + k sigma_n,max / sigma_y) = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0
                      G = E / (2 (1 + nu))
brown_miller [2, 3]:  gamma_a + S d_eps_n = A (sigma'_f - 2 sigma_n,m) / E (2N)^b + B eps'_f (2N)^c
                      A = (1 + nu) + (1 - nu) S,   B = 1.5 + 0.5 S
```

- Brown-Miller is case A with the Morrow term sigma_n,m [4]. For nu = 0.3, A = 1.3 + 0.7 S [4]. S = 0.5 gives the common form

```
d_gamma / 2 + d_eps_n / 2 = 1.65 sigma'_f / E (2N)^b + 1.75 eps'_f (2N)^c
```

- Values of the block on the plane: sigma_n,max = the largest local normal stress, sigma_n,m = the middle of its extremes,
  d_eps_n = the range of the normal strain.
- Damage, life and safety: as in [fatigue](#fatigue), the safety on the elastic stress.

### Why this option
- Under shear and non-proportional loads, cracks start on planes of high shear strain. The normal stress or strain on that plane
  opens the crack and accelerates its growth. Both criteria use these quantities [1, 2, 4].
- Fatemi-Socie suits materials that fail by shear cracks. Its normal stress term includes the mean stress and the additional
  hardening of non-proportional loading [1, 4].
- Brown-Miller uses the normal strain and suits ductile metals [2, 4]. With the constants above, uniaxial loading gives exactly
  the uniaxial strain-life curve: the elastic and the plastic terms agree one by one (nu_e = nu, nu_p = 0.5). So it needs only the
  axial strain-life parameters.
- The notch rule gives the local strain from one linear FE analysis, without a nonlinear analysis or a cyclic plasticity model.
  The price is the proportional assumption (see Checks).

### Internal procedure
Kernel `feab_fatigue/strain_critical_plane.py`; settings: the [table above](#fatigue-feab-fatigue).

`en_mean_stress` for Brown-Miller: morrow = with the Morrow term, none = without; swt (the default) is replaced by morrow with a
warning. Fatemi-Socie does not use it.

Material: the axial fields (or `en_estimate`) of [fatigue_strain_life](#fatigue_strain_life), and

| Field | Symbol | 0 or not given |
|---|---|---|
| `en_tau_f`, `en_b0` | tau'_f, b0 | ESTIMATE by von Mises: sigma'_f / sqrt(3), b (a warning) |
| `en_gamma_f`, `en_c0` | gamma'_f, c0 | ESTIMATE by von Mises: sqrt(3) eps'_f, c (a warning) |
| `en_k_fs` | k of Fatemi-Socie | 1.0, assumed (a warning) |
| `en_sigma_y` | sigma_y | Re; without Re the cyclic 0.2 % proof stress K' 0.002^n' |
| `en_bm_s` | S of Brown-Miller | default 0.5 |

For a temperature-dependent material the estimates and sigma_y = Re are those of the node temperature, as the axial ones; given
values do not change.

- Plane search: that of [fatigue_critical_plane](#fatigue_critical_plane) on the strain. Start planes: also the six planes of the
  largest shear at the time of the largest strain norm. Score of a plane: the largest shear strain amplitude over the directions.
- Tie planes: at 45 degrees between the extreme principal directions of the governing range. The cone (two principal values within
  1e-6 of the spread) is sampled at 72 angles (5 degrees) and refined by a golden-section search (40 steps). A tie plane has at
  least (1 - 1e-7) times the amplitude of the searched plane.
- Safety: the critical plane and direction of the design loading stay; the notch rule and the plasticity are evaluated again for
  every multiple.
- Fields: as `fatigue_critical_plane`, with `strain_amplitude` (the largest engineering shear strain amplitude on the critical
  plane) in place of `amplitude_MPa`. The summary gives `en_parameters`, `cp_strain_parameters` (with the source of every
  estimate) and the equation.
- Time for 8 281 nodes, two cases, 97 time points: about 2.6 s. It grows with the T (T - 1) / 2 pairs of the T time points.

### Checks
- The criteria need a `static` source and `life_model` strain_life; with stress_life: an error.
- Parameters: as `fatigue_strain_life`; `en_b0`, `en_c0` <= 0, `en_bm_s` >= 0.
- Warnings: estimated shear parameters and an assumed k (Fatemi-Socie), SWT replaced by Morrow (Brown-Miller).

Limitations:
- The proportional assumption scales the whole stress tensor, also the mean, by the ratio of the equivalent amplitude. **Under
  strongly non-proportional loading the real local strain can be larger**: the additional hardening is not modelled.
- The block values sigma_n,max, sigma_n,m and d_eps_n are exact for constant amplitude and conservative for variable amplitude.
- No memory of the loading sequence.

### Validation
`modules/feab-fatigue/tests/test_fatigue_strain_cp.py` (reference roots by scipy brentq):

| Case | Reference | Deviation (limit) |
|---|---|---|
| +-e in z, three amplitudes, all notch rules, compatible curves, Brown-Miller | uniaxial strain-life; gamma_a = (1 + nu) s / E + 1.5 ep at 45 degrees | 1.9e-14 (1e-8) |
| Uniaxial, any curve, nu and S, Brown-Miller | A s / E + B ep = A sigma'_f / E (2N)^b + B eps'_f (2N)^c | (1e-8) |
| Uniaxial, Fatemi-Socie | 45 degree plane, sigma_n,max = s / 2 | (1e-8) |
| Torsion +-150, 350, 700 MPa, Neuber, Fatemi-Socie | gamma_a = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0; plane x or z | 2.2e-14 (1e-8) |
| The same, Brown-Miller, eps_n = 0 | gamma_a = 1.65 sigma'_f / E (2N)^b + 1.75 eps'_f (2N)^c | 1.8e-14 (1e-8) |
| Tension sin(wt), shear cos(wt) + mean, both criteria: amplitude | numpy brute-force search | 2.2e-16 (1e-8) |
| The same: damage | numpy brute-force search | 1.9e-14 (1e-6) |
| History times the safety | blocks D = 1 | (1e-8) |
| FE box, +-600 MPa elastic, Neuber, Brown-Miller | `fatigue_strain_life` at every node, plane at 45 degrees to z | (1e-8) |

- The out-of-phase cases (90 degrees, notch none with plasticity): shear-dominated, tension-dominated with a cone of tie planes,
  biaxial tension. The brute force on the same samples: a dense plane grid with Nelder-Mead for the amplitude, all sample pairs
  for the tie planes, a dense cone grid for the damage.
- Also tested: the Morrow term increases the damage of a pulsating cycle; the estimates, the given parameters and the warning.
- Not validated against test data of a material: the proportional local strain assumption for non-proportional loading (not
  verified).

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
