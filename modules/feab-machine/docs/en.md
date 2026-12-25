# Calculators of machine parts (feab-machine)

Optional module of FEAB: thirteen analytic calculators of machine design, one entry for each.

| Calculator | Result | Standard or method | Code |
|---|---|---|---|
| [press_fit](#press_fit) | capacity, stresses and joining of an interference fit | Lame, DIN 7190-1 style | `vessels.py` |
| [helical_spring](#helical_spring) | rate, stress and buckling of a helical or disc spring | EN 13906, Almen-Laszlo | `springs.py` |
| [bonded_lap](#bonded_lap) | shear peak and peel estimate of a bonded lap joint | Volkersen, Goland-Reissner | `bonded.py` |
| [snap_fit](#snap_fit) | strain and forces of a snap-fit hook | Bayer guide | `elements.py` |
| [friction](#friction) | forces and self-locking: inclined plane, screw, belt | Coulomb, Euler-Eytelwein | `elements.py` |
| [key_spline](#key_spline) | pressure and required length of a key or spline | DIN 6892, DIN 5480, ISO 14 | `mech_joints.py` |
| [pin](#pin) | stresses of a pin or clevis pin | Roloff/Matek | `mech_joints.py` |
| [rivet](#rivet) | capacity of a riveted joint | EN 1993-1-8, allowable stresses | `mech_joints.py` |
| [flange](#flange) | bolts, stresses and rigidity of a flange with a gasket | ASME VIII-1 Appendix 2 | `flange.py` |
| [hardness](#hardness) | conversion between hardness scales and Rm | ISO 18265 | `hardness.py` |
| [shaft](#shaft) | fatigue and yield safety of a shaft section | DIN 743 | `shaft_din743.py` |
| [critical_speed](#critical_speed) | bending critical speed of a shaft | beam model, Dunkerley, Rayleigh | `critical_speed.py` |
| [rolling_bearing](#rolling_bearing) | rating life and static safety | ISO 281, ISO 76 | `bearing_iso281.py` |

Common to all entries:
- The form of the result, the self-checks and the other calculators (sections, beams, columns, plates, bolts, welds, frequencies,
  damping): [analytic calculators](../../../docs/methods/en/analytic_members.md).
- Units: mm, N, MPa, t, s; moments in N mm, speeds in 1/min. Other units are named.
- Code: `modules/feab-machine/feab_machine/`. Tests: `modules/feab-machine/tests/`.
- "By hand": the test recomputes the value from the formula of the source. A number such as (1e-12) is the tolerance.

## press_fit

### Purpose
A cylindrical interference fit in the style of DIN 7190-1 [1]: a solid or hollow shaft in a hub of the same length. Results:
- contact pressure, with the effect of temperature and speed;
- transmissible axial force and torque, press-in force;
- stresses of the shaft and of the hub;
- joining temperature of a shrink fit;
- loss speed, at which rotation releases the fit.

### Method
Contact pressure from Lame, plane stress, open ends [1, 2] (a = hub, i = shaft):

```
p = U_eff / (D_F [((1 + Q_a^2) / (1 - Q_a^2) + nu_a) / E_a + ((1 + Q_i^2) / (1 - Q_i^2) - nu_i) / E_i])
Q_a = D_F / D_a      Q_i = D_i / D_F
U_eff = U - 0.8 (Rz_shaft + Rz_hub) + D_F (alpha_i dT_i - alpha_a dT_a) - 2 du_rot
```

- U: diametral interference. 0.8 (Rz_shaft + Rz_hub): smoothing of the roughness [1]. Give `Rz_shaft` and `Rz_hub` in mm.
- dT: operating temperature minus `T_ref` (default 20 degC), for each part.
- du_rot: free radial growth of the rotating hub bore minus that of the shaft surface (Lame with the body force rho omega^2 r).

| Result | Formula |
|---|---|
| Transmissible force and torque | F = mu p_min pi D_F L, T = F D_F / 2 (`mu` 0.15) |
| Row `slip` | sqrt(F_ax^2 + (2 T / D_F)^2) <= F |
| Press-in force | mu_press p pi D_F L, p = assembly pressure of U_max (`mu_press`: default mu) |
| Hub at the bore | sigma_t = p (1 + Q_a^2) / (1 - Q_a^2), sigma_r = -p |
| Hollow shaft at the bore | sigma_t = -2 p / (1 - Q_i^2) |
| Solid shaft | sigma_r = sigma_t = -p |
| Joining temperature of the hub | T = T_ref + (U_max + s) / (alpha_a D_F), s = joining clearance (default 0.001 D_F) [1] |
| Loss speed | the speed with 2 du_rot = U_eff of U_min in operation without the rotation term |

### Why this option
Lame with plane stress is the basis of DIN 7190-1 and of the textbooks. It needs no FE model and covers the tolerance range at
once.

### Internal procedure
- Four states: assembly (T_ref, no speed) and operation, each with U_min and U_max.
- p_min, the smallest pressure of the U_min states, gives the slip resistance. The largest pressure gives the stress rows.
- `Re` of the shaft or of the hub adds a von Mises row.
- Warnings: a loose fit in operation; L / D_F > 1.5 (pressure not uniform); rotation (its stresses are not added).
- Refused: diameters outside 0 <= D_i < D_F < D_a, U_min > U_max.
- Not included: the pressure peaks at the hub ends.

### Checks
Self-check:
- The Lame radial displacements of hub and shaft close the gap U_eff / 2 (1e-10), independent of the pressure formula.
- Equal materials, solid shaft: p = E U_eff (1 - Q_a^2) / (2 D_F) (1e-12).
- Equal alpha and equal temperature: no thermal change.

### Validation
`test_analytic_vessels.py`, press-in force `test_analytic_machine.py`:

| Case | Reference | Limit |
|---|---|---|
| Steel shaft and hub, D_F 50, D_a 100, U 0.05 mm | p 78.75 MPa; hub bore sigma_t 131.25 MPa; torque by hand | 1e-12 |
| Aluminium hub on a steel shaft, both at 80 degC | dU = D_F (alpha_s - alpha_h) dT = -0.033 mm | 1e-12 |
| Smoothing 0.8 (4 + 6) um, joining temperature, bore of a hollow shaft, press-in force | by hand | 1e-12 |
| The fit at its own loss speed | operating pressure 0 | 1e-9 |
| Lame cylinder, r 50 / 100 mm, 100 MPa, against FEAB statics, tet10 | u_r; sigma_theta | 2e-3; 2e-2 |

### Sources
1. DIN 7190-1:2017 Pressverbände - Teil 1: Berechnungsgrundlagen und Gestaltungsregeln für zylindrische Pressverbände
   (interference fits, calculation and design rules). (not verified: the title, the smoothing factor 0.8 and the joining
   clearance 0.001 D_F)
2. S. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, New York, 1970. Thick-walled cylinder.
   (chapter not read; the Lame formulas are confirmed in [3])
3. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968 (checked 29. 11. 2026):
   - p. 459, example 12: equal materials, solid pin, p = E delta / (2 a) (1 - a^2 / b^2), the self-check formula of FEAB;
   - p. 569: F = pi d f l p, M_k = 0.5 pi d^2 l p f;
   - p. 570, the FEAB pressure formula: interference of a solid and a hollow pin with C_1 = (1 + Q_a^2) / (1 - Q_a^2) and
     C_2 = (1 + Q_i^2) / (1 - Q_i^2);
   - p. 573, the FEAB joining temperature: t_n = t_o + (Delta d_max + v) / (alpha_n d).

   The book uses other values for two inputs:
   - roughness loss 1.2 (k_1 R_a1 + k_2 R_a2) with the arithmetic mean roughness R_a (FEAB: 0.8 (R_z,shaft + R_z,hub));
   - joining clearance v >= (0.006 to 0.012) sqrt(d) with d and v in cm (FEAB default 0.001 D_F). At D_F = 50 mm the book
     gives 0.13 to 0.27 mm, FEAB 0.05 mm. For the book method give `joining_clearance`.

## helical_spring

### Purpose
Cylindrical helical springs of round wire and disc springs:

| `type` | Results |
|---|---|
| `compression` | rate, stress with the correction factor, solid length, buckling, mass, surge frequency |
| `extension` | the same without solid length and buckling, with an initial tension |
| `torsion` | angular rate, bending stress |
| `disc` | force, stiffness, flat force, stresses at the points OM and I-IV |

### Method
Compression and extension, w = D / d [1, 2]:

```
R = G d^4 / (8 D^3 n)           F = F0 + R s            F0 = initial tension (extension)
tau = 8 F D / (pi d^3)          tau_k = k tau           k = (w + 0.5) / (w - 0.75)  (Bergstraesser)
L_c = n_t d                     n_t = n + 2 by default
f_e = d / (2 pi n D^2) sqrt(G / (2 rho)) = (1/2) sqrt(R / m)        both ends fixed
```

The Wahl factor (4w - 1) / (4w - 4) + 0.615 / w is shown for comparison.

Buckling deflection of a compression spring [1]; a negative radicand means no buckling:

```
s_K = L0 0.5 / (1 - G/E) [1 - sqrt(1 - (1 - G/E) / (0.5 + G/E) (pi D / (nu L0))^2)]
```

The seating coefficient nu (`seating`) is 0.5 with both ends fixed (default), 0.7, 1 with both ends guided and free to turn,
or 2 with one end free.

Torsion spring [3], R_M per radian:

```
R_M = E d^4 / (64 D n)      sigma = 32 M / (pi d^3)      sigma_q = q sigma      q = (w + 0.07) / (w - 0.75)
```

Disc spring, Almen-Laszlo [4, 5, 6], delta = De / Di:

```
K1 = (1/pi) ((delta - 1) / delta)^2 / ((delta + 1) / (delta - 1) - 2 / ln delta)
K2 = (6/pi) ((delta - 1) / ln delta - 1) / ln delta
K3 = (3/pi) (delta - 1) / ln delta
F = 4 E / (1 - mu^2) t^4 / (K1 De^2) (s/t) [(h0/t - s/t)(h0/t - s/(2t)) + 1]
```

The stresses at OM and I-IV (negative = compression) follow from the standard formulas with K1, K2, K3.

### Why this option
The closed formulas of the standards need only the dimensions and the elastic constants. They give the numbers of the makers'
tables.

### Internal procedure
- Input: the deflection `s` or the force `F` (both together are refused); for a torsion spring the moment `M`.
- Default material: spring steel G = 81.5 GPa, E = 206 GPa, rho = 7.85e-9 t/mm^3; disc springs mu = 0.3.
- A compression spring with `L0` also gives s_K, the buckling state and the values at solid length: deflection s_c, force,
  uncorrected stress tau_c (static check of EN 13906-1) and tau_kc = k tau_c.
- One force of a disc spring can have more than one deflection. FEAB samples F(s) on 0..h0 (400 intervals) and takes the first
  crossing from s = 0 by bisection. The others are in `s_other_roots` and in a warning.

| Spring | Warning |
|---|---|
| Helical | index w outside 4-20 |
| Compression | s above s_K; s beyond the solid length (force and stress not valid) |
| Disc | s > 0.75 h0; s > h0 (force and stresses not valid); h0/t > sqrt(2) (falling characteristic); De/Di outside 1.5-3.5 |

- Refused: a disc force above the largest sampled force, h0 <= 0, t <= 0, De <= Di.
- Not included: material limits (permissible stress, fatigue diagrams), hooks of extension springs, legs of torsion springs,
  friction in disc stacks, contact flats (K4 = 1).

### Checks
Self-check:
- Compression, extension (1e-12):
  - rate from the torsion strain energy of the wire, 4 G Ip / (pi D^3 n);
  - stress from the deflection, G d s / (pi n D^2) = 8 F D / (pi d^3) (extension: F - F0);
  - surge frequency f_e = (1/2) sqrt(R / m).
- Torsion spring: rate from the bending strain energy, E I / (pi D n) (1e-12).
- Disc: F(h0) = 4 E t^3 h0 / ((1 - mu^2) K1 De^2) (1e-12); analytic stiffness against a central difference (1e-6).

### Validation
`test_analytic_springs.py`. Disc springs De 40 / Di 20.4 mm, E = 210 GPa, against the table of CSN 02 6060 in [5, p. 637],
all within 0.05 %:

| t [mm] | h0 [mm] | F(h0) [N] | F(0.75 h0) [N] | sigma_III [MPa] |
|---|---|---|---|---|
| 2.0 | 1.1 | 7399 | 5812 | 1678 |
| 2.2 | 0.9 | 8058 | 6201 | 1420 |
| 1.0 | 1.4 | 1177 | 1153 | 1454 |

Other cases:
- Compression spring d = 4, D = 32, n = 8, G = 78.5 GPa: R by hand. f_e 173.77 Hz against 173.83 Hz of the steel shortcut
  3.56e5 d / (n D^2) of [1] (0.03 %).
- Buckling limit L0 / D = 5.16 (steel, both ends fixed): stable 1 % below, s_K > 0 1 % above.
- Disc spring with h0/t = 2: both deflections of one force.
- Torsion and extension spring by hand.

### Sources
1. EN 13906-1:2013 Cylindrical helical springs made from round wire and bar - Calculation and design - Part 1: Compression
   springs. CEN, Brussels, 2013. (standard not read; its equations (4) to (9), (12), (15) and (20) are confirmed in the
   selection of [5], pp. 623-624: R = G d^4 / (8 D^3 n), tau = 8 D F / (pi d^3) = G d s / (pi n D^2), tau_k = k tau,
   n_t = n + 2, L_c <= n_t d, f_e = 3560 d / (n D^2) sqrt(G / rho). There G is in N/mm^2 and rho in kg/dm^3: the FEAB
   formula in other units.)
2. EN 13906-2:2013 Part 2: Extension springs. CEN, 2013. (not verified)
3. EN 13906-3:2014 Part 3: Torsion springs. CEN, 2014. (not verified)
4. EN 16983:2016 Disc springs - Calculation. CEN, 2016 (Almen-Laszlo formulas, same as DIN 2092). (standard not read;
   the FEAB results agree with the table of [5], p. 637)
5. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8. Pages 620-639
   (helical springs after CSN EN 13906-1, -2; disc springs after CSN 02 6060, table on p. 637).
6. J. O. Almen, A. László: The uniform-section disk spring. Transactions of the ASME 58 (1936), 305-314.
7. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968 (checked 29. 11. 2026).
   - pp. 979-980: y = 8 D^3 n F / (d^4 G) and tau = 8 phi D F / (pi d^3) with the Wahl factor
     phi = (D/d - 0.25) / (D/d - 1) + 0.615 / (D/d). FEAB uses the Bergsträsser factor of EN 13906-1.
   - p. 190, eq. (137): k = d^4 G / (8 i D^3).

## bonded_lap

### Purpose
The shear stress in the adhesive of a single or double lap joint: the peak against the mean F / (b L). A single lap also gives the
bending moment at the end of the overlap and an estimate of the peel stress.

### Method
Volkersen shear lag for one bond line with the force P per width [1, 3]. P enters adherend 1 at x = 0 and leaves adherend 2
at x = L:

```
tau'' = lambda^2 tau              lambda^2 = (G_a / t_a) (1 / (E1 t1) + 1 / (E2 t2))
tau'(0) = -(G_a / t_a) P / (E1 t1)      tau'(L) = (G_a / t_a) P / (E2 t2)
equal adherends:  tau_max / tau_avg = (lambda L / 2) coth(lambda L / 2)
```

- Double lap: each of the two bond lines carries F / 2 between an outer adherend and half of the inner adherend.
- tau(x) = A exp(-lambda x) + B exp(-lambda (L - x)): this form does not overflow for a long overlap (lambda L of several
  hundred).

Goland-Reissner moment factor k (single lap, equal adherends) [2], end moment M0:

```
k = cosh(u c) / (cosh(u c) + 2 sqrt(2) sinh(u c))
u = (1/t) sqrt(3 (1 - nu^2) sigma / (2E))      sigma = P / t      c = L / 2      M0 = k P t / 2
```

Peel estimate, a derivation of FEAB: the adherends are plates on the elastic adhesive (modulus E_a / t_a) under opposite end
moments M0, with a long overlap:

```
sigma_peel = 2 beta^2 M0      beta^4 = E_a / (2 D t_a)      D = E t^3 / (12 (1 - nu^2))
```

**The peel value is not verified against Goland-Reissner: use it as an order of magnitude** (a warning says so).

### Why this option
Volkersen gives the shear peak at the ends of the overlap in closed form. The Goland-Reissner factor gives the eccentricity
moment of a single lap. Their full peel solution was not available in a checked form, so the peel comes from the end moment only.

### Internal procedure
- `joint`: `single` or `double`. An empty adherend 2 takes the values of adherend 1. Double lap: `t2` = full thickness of the
  inner adherend.
- Empty `Ea` = 2 (1 + 0.4) G_a. The distribution tau(x) has `points` positions (default 21).
- Single lap with unequal adherends: k and the peel use adherend 1 (warning).
- Not included: adherend bending in the shear, the end shear force in the peel, adhesive plasticity, the spew fillet, thermal
  mismatch.

### Checks
Self-check:
- The integral of tau over the overlap equals P (closed form, 1e-10).
- tau_avg <= tau_max.
- Equal adherends: the coth formula above (1e-10).
- Goland-Reissner k >= 1 / (1 + 2 sqrt 2).

### Validation
`test_analytic_bonded.py`:

| Case | Reference | Limit |
|---|---|---|
| Aluminium 1.6 mm, G_a 1000 MPa, t_a 0.2 mm, L 12.5 mm, 5 kN on 25 mm | tau_avg 16 MPa, tau_max 31.34 MPa = 1.959 tau_avg (coth formula) | 1e-12 |
| Rigid adherends, E 1e13 MPa | tau_max = F / (b L) | 1e-4 |
| Unequal adherends | peak at the end of the softer adherend | |
| Double lap, t_inner = 2 t_outer | balanced: equal ends | |
| Long overlap, lambda L 756 | tau_max = P lambda / 2 | 1e-12 |
| Goland-Reissner k | 1 for a small load; 0.261 for a large load | 1e-6; 1e-9 |

### Sources
1. O. Volkersen: Die Nietkraftverteilung in zugbeanspruchten Nietverbindungen mit konstanten Laschenquerschnitten.
   Luftfahrtforschung 15 (1938), 41-47.
2. M. Goland, E. Reissner: The stresses in cemented joints. Journal of Applied Mechanics 11 (1944), A17-A27.
3. L. F. M. da Silva, P. J. C. das Neves, R. D. Adams, J. K. Spelt: Analytical models of adhesively bonded joints - Part I:
   Literature survey. International Journal of Adhesion and Adhesives 29 (2009), 319-330. (not verified)
4. M. Hetényi: Beams on Elastic Foundation. University of Michigan Press, Ann Arbor, 1946 (end moment on a semi-infinite
   beam, used for the peel estimate). (not verified)

## snap_fit

### Purpose
A cantilever snap-fit hook of a plastic part: the root strain at the undercut deflection against the allowed strain, and the
forces that deflect, mate and release the hook.

### Method
Rectangular arm (Bayer) [1], deflection y = the undercut:

```
eps = y h / (c L^2)             c = 2/3 (constant section), 1.09 (thickness tapering to h/2 at the tip)
P = b h^2 E_s eps / (6 L)       E_s = secant modulus at that strain
W = P (mu + tan alpha) / (1 - mu tan alpha)
```

The release force uses the return angle in the same formula. At 90 deg or mu tan alpha >= 1 the hook is self-locking.

Defaults: `taper` constant, entry angle `alpha` 30 deg, `alpha_release` 90 deg, `mu` 0.3.

### Why this option
These are the design formulas of the plastics industry, for a quick sizing before a nonlinear FE check.

### Internal procedure
`eps_allow` adds the row of the allowed strain. Warning: a sharp root corner raises the strain; use a fillet r >= h / 2.

### Checks
Self-check (constant section): P = 3 E I y / L^3 and eps = P L h / (2 E I) of beam theory (1e-12).

### Validation
`test_analytic_machine.py`, by hand (1e-12): strain, deflection force, mating force. The tapered hook strains less by the factor
(2/3) / 1.09. A 90 deg return angle is self-locking.

### Sources
1. Bayer MaterialScience: Snap-Fit Joints for Plastics - A Design Guide. (not verified)

## friction

### Purpose
Coulomb friction of three machine cases: a weight on an inclined plane, a power screw, a belt on a pulley.

### Method

| `case` | Formulas | Self-locking |
|---|---|---|
| `inclined_plane` | F_up = G (sin a + mu cos a), F_down = G (mu cos a - sin a), along the plane | tan a <= mu |
| `screw` [1, 2] | T_raise = F d2 / 2 tan(phi + rho'), T_lower = F d2 / 2 tan(rho' - phi), efficiency tan phi / tan(phi + rho') | phi <= rho' |
| `belt` (Euler-Eytelwein) [1] | T1 / T2 = exp(mu' theta), F = T1 - T2 | |

- Screw: phi = atan(lead / (pi d2)), rho' = atan(mu / cos(beta / 2)), `thread_angle` beta 60 deg by default (30 trapezoidal).
- Belt: mu' = mu, for a V-belt mu / sin(gamma / 2). Wrap angle theta 180 deg by default. Give `T_tight` or `T_slack`.
- A negative F_down or T_lower: the weight slides down, the screw turns back by itself.

### Why this option
These are the closed forms of the textbooks. The screw has no collar friction; the VDI 2230 bolt calculator has it.

### Internal procedure
`case` decides which fields are used. A missing field of the case is an error.

### Checks
Self-check: F_up = G sin(a + rho) / cos rho with rho = atan mu; efficiency = F lead / (2 pi T_raise); ln(T1 / T2) = mu' theta.

### Validation
`test_analytic_machine.py`: the three cases by hand (an M10 power screw, a flat belt and a V-belt).

### Sources
1. J. E. Shigley, C. R. Mischke: Mechanical Engineering Design. McGraw-Hill (power screws, belts).
2. H. Wittel et al.: Roloff/Matek Maschinenelemente. Springer Vieweg (screw friction angle rho').

## key_spline

### Purpose
A shaft-hub connection that transmits a torque by form: bearing pressure on the shaft and hub side, shear stress of the key,
allowable values and required length.

| `connection` | Input |
|---|---|
| `parallel_key` | shaft diameter `d`; b, h, t1, t2 from DIN 6885-1 [1] by d (26 rows, d over 6 up to 500 mm), or given |
| `involute_spline` | z, module m, reference diameter d_B (DIN 5480 [3]) |
| `straight_spline` | z, d, D, chamfer g (ISO 14 / DIN 5462 [4]) |

### Method
Peak torque T_max = K_A T. Parallel key, DIN 6892 method C [2]:

```
p = 2 T_max K_lambda / (d h' l_tr n phi)        tau = 2 T_max K_lambda / (d b l_tr n phi)
```

| Symbol | Value |
|---|---|
| h' | shaft side t1; hub side min(h - t1, t2). Keys of DIN 6885-1 have t1 + t2 > h, so it is h - t1 |
| l_tr | l - b (form A), l - b/2 (form C), l (form B); at most the hub length L_hub |
| n, phi | number of keys; phi = 1 for one key, 0.75 for two keys at 180 deg |
| K_lambda | load peak along the key, default 1 (uniform) |

Splines, Roloff/Matek [5] Gl. (12.2):

```
p = 2 T_max / (d_m h' L z phi)
```

| Spline | d_m | h' |
|---|---|---|
| Involute | pitch diameter m z | 0.5 (d_a1 - (d_a2 + 0.16 m)) = 0.82 m |
| Straight-sided | (D + d) / 2 | (D - d) / 2 - 2 g (the book: ~ 0.4 (D - d)) |

- Tip diameters of DIN 5480: d_a1 = d_B - 0.2 m (shaft), d_a2 = d_B - 2 m (hub); 0.16 m is for the tip chamfers.
- phi, the share of the teeth that bear, is 0.75 by default. Some Czech texts use 0.5 for involute and fine splines.
- Both types accept a given `d_m` and `h_eff` (h').

Allowable values:

```
p_zul = f_S Re / S_F  (or the given p_allow)        tau_zul = Re_key / (sqrt 3 S_F)
```

- Key: Re = min(Re_shaft, Re_key) on the shaft side and min(Re_hub, Re_key) on the hub side. Default `Re_key` 295 MPa.
- Spline: Re of the shaft and Re of the hub.
- Defaults: `K_A`, `f_S` and `S_F` 1.

The required length is the bearing length times the largest utilization; a key adds the rounded ends.

### Why this option
The mean bearing pressure is the design check of DIN 6892 and of the textbooks. It needs only the dimensions; K_lambda covers the
uneven load along a long key.

### Internal procedure
- Check rows: `p_shaft`, `p_hub` and, for a key, `tau_key`.
- Warnings: a key with l > 1.3 d, a spline with L > 1.5 d_m (uneven load along the length).
- Not included: chamfers of key and groove, bending and root shear of the teeth.
- Refused: a missing dimension, d outside DIN 6885-1 without b, h, t1, t2, l_tr <= 0, t1 >= h, three or more keys.

### Checks
Self-check (1e-12):
- Key, hub side: p h' l_tr d n phi / (2 T_max K_lambda) = 1. At the required length the largest utilization is exactly 1.
- Spline: p d_m h' L z phi / (2 T_max) = 1.

### Validation
By hand, with the refusals, `test_analytic_mech_joints.py`:

| Case | Values |
|---|---|
| DIN 6885-1 | rows of d = 30, 30.01 and 45 |
| Key, d 45, l 56, form A, T 500 N m, Re_shaft 370, Re_hub 250 | F_t = 2 T / d, l_tr 42, p_shaft = F_t / (5.5 x 42), p_hub = F_t / (3.5 x 42), tau = F_t / (14 x 42); allowables 295, 250 and 295 / sqrt 3 MPa; required length |
| The same, two keys, form B, K_A 1.5 | l_tr 56, p_hub |
| ISO 14 8 x 36 x 40, g 0.3 | d_m 38, h' 1.4, p, required length |
| DIN 5480 W 45 x 2 x 21 | d_m 42, h' 1.64, p |

Published values, `test_analytic_verification.py`:

| Source | Case | Printed | FEAB |
|---|---|---|---|
| [6] | the whole table DIN 6885-1: 26 rows, b, h, t1, t2 | | equal |
| [7] | d 40, T 500 N m, key 12 x 8 x 80 form A, l_tr 68, R_e,hub 265, f_S 0.9 | p_shaft 73.5 MPa (h' = t1), p_hub 122.5 MPa (h' = h - t1), p_zul,hub = 0.9 R_e = 238.5 MPa | to the last digit |
| [5] TB 12-4b | W 20 x 1.25 x 14, 45 x 2 x 21, 55 x 3 x 17, 90 x 5 x 16 | d = m z, d_a1 = d_B - 0.2 m, d_a2 = d_B - 2 m | equal; d_m and h' from them |
| [8] exercise 12.3 | DIN ISO 14 - 6 x 26 x 30, 12 kW at 1600 1/min, K_A 2, d_m 28, h' 1.6 mm, p_zul ~ 65 MPa | L ~ 22 mm | L_req 21.9 mm; p 64.6 MPa at L 22 mm, phi 0.75 |
| [9] | fine serration d 42, h 2 mm, z 38, l 75 mm, M_k 2 992 000 N mm, share 0.5 | p 49.99 MPa | 49.99 MPa |

No printed example of an involute spline of DIN 5480 (h' = 0.82 m) was found; [5] confirms its tip diameters and the spline
formula. Searched: Roloff/Matek, Decker, Haberhauer, Niemann, KISSsoft, eAssistant.

### Sources
1. DIN 6885-1:1968 Mitnehmerverbindungen ohne Anzug; Paßfedern, Nuten, hohe Form. (table checked against [6])
2. DIN 6892:2012-08 Mitnehmerverbindungen ohne Anzug - Passfedern - Berechnung und Gestaltung. Replaced by DIN 6892:2025-10.
   (standard not read: method C with h' = t1 in the shaft and h - t1 in the hub after [7] and de.wikipedia "Passfeder")
   - f_S of the standard (eAssistant handbook, table B.1: key 1.1-1.4, shaft 1.3-1.7, hub of steel 1.5, of grey iron 2.0)
     is not applied by default: f_S = 1 is conservative.
   - A course exercise sheet ("WNV Aufgaben 1", Bildungsportal Sachsen) gives the same formula with K_lambda = 1 and
     phi = 0.75 for two keys.
3. DIN 5480-1:2006 Passverzahnungen mit Evolventenflanken und Bezugsdurchmesser. (standard not read; the tip diameters
   from table TB 12-4b of [5])
4. ISO 14:1982 Straight-sided splines for cylindrical shafts with internal centering. (standard not read; the formula
   after [5])
5. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21st edition, Springer Vieweg 2013 (read
   4. 12. 2026), 12.2.2 (Gl. 12.2, splines), table TB 12-4b (DIN 5480 extract).
6. fasten.it: DIN 6885-1 (1968), table of the key and groove dimensions (read 4. 12. 2026); rows 10 ... 110 mm also on
   dswerk.de.
7. maschinenbaurechner.de: Passfeder DIN 6892, worked example (read 4. 12. 2026).
8. Roloff/Matek Maschinenelemente Aufgabensammlung, 12th ed. Vieweg 2003 (p. 222) and 15th ed. Vieweg+Teubner 2010,
   exercise 12.3 (results read 4. 12. 2026).
9. VUT Brno, bachelor thesis "Pásové vozidlo pro dopravu nákladu" (2024), section 5.2, pp. 48-49 (vut.cz).

## pin

### Purpose
Pins of machine joints: shear, bearing and bending stresses against the allowable stresses.

| `case` | Joint |
|---|---|
| `clevis` | a clevis pin in a fork and an eye |
| `single_shear` | a pin between two plates |
| `radial_pin` | a pin across a shaft and a hub under torque |
| `longitudinal_pin` | a pin along the joint line of a shaft and a hub |

### Method
All formulas follow Roloff/Matek [1]. F is K_A times the force, T is K_A times the torque, A = pi d^2 / 4 is the pin section.

| `case` | Shear tau | Bearing p |
|---|---|---|
| `clevis` | 4/3 F / (2 A), the peak at the neutral axis (Gl. 9.3) | eye p_S = F / (d t_S), fork p_G = F / (2 d t_G) |
| `single_shear` | 4/3 F / A | plate i: p_i = F / (d t_i) |
| `radial_pin` | T / (D A): two shear planes, T / D each | shaft p_W = 6 T / (d D^2), linear from the axis; hub p_N = 4 T / (d (D_N^2 - D^2)), uniform |
| `longitudinal_pin` | (2 T / D) / (d l) | (2 T / D) / (l d / 2) |

Bending of a clevis pin, sigma_b = M / (pi d^3 / 32). [1] uses 0.1 d^3, which gives a 1.8 % lower stress.

| `fit` | Pin | M |
|---|---|---|
| `loose` (default) | loose | F (t_S + 2 t_G) / 8 |
| `fixed_fork` | fitted tight in the fork | F t_S / 8 |
| `fixed_rod` | fitted tight in the eye | F t_G / 4 |

Allowable stresses are given, or estimated as a factor times Rm:

| `load` | tau_zul | sigma_b,zul | p_zul |
|---|---|---|---|
| `static` | 0.2 | 0.3 | 0.35 |
| `pulsating` | 0.15 | 0.2 | 0.25 |
| `alternating` | 0.1 | 0.15 | 0.15, an estimate of FEAB [2] |

- tau_zul and sigma_b,zul use Rm of the pin as in [1] (to Gl. 9.1 and 9.3). p_zul uses the weaker of the pin and the part
  (`Rm_part`).
- The factors 0.7 (p) and 0.8 (tau) of [1] for grooved pins are not applied: give the allowables.

### Why this option
These nominal-stress checks of the machine element books size a pin before any detailed analysis.

### Internal procedure
- Check rows: tau, sigma_b (clevis only) and one bearing row for each part.
- Warnings: the bending of a pin in single shear is not checked (the plates tilt); radial pin with d / D outside 0.2 ... 0.3; the
  cross hole of a radial pin is a notch in the shaft and is not checked here.
- Refused: a missing thickness, D_N <= D, no Rm without all three allowables.

### Checks
Self-check:
- Clevis: the mid-span moment of the loose pin from the distributed loads (eye F / t_S, forks F / (2 t_G)) equals
  F (t_S + 2 t_G) / 8 (1e-12).
- Radial pin: the torque of the triangular shaft pressure (midpoint rule, 2000 strips) equals T (1e-6), also that of the uniform
  hub pressure (1e-12).
- Single shear, longitudinal pin: tau gives back F or T (1e-12).

### Validation
By hand, with the refusals, `test_analytic_mech_joints.py`:
- Clevis d 20, F 20 kN, t_S 25, t_G 12, Rm 600: M 122.5 N m, p_S 40 MPa, sigma_b, tau, p_G, allowables 120, 180 and 210 MPa; M
  of both tight fits.
- Radial pin d 8, D 32, D_N 50 with p_zul from `Rm_part`; longitudinal pin, pulsating (p = 2 tau); single shear.

Examples 9.1 to 9.4 of [1], `test_analytic_verification.py`, to the last printed digit:

| Example | Input | Printed |
|---|---|---|
| 9.1, pin tight in the eye | F 9 kN, K_A 1.8, d 16, fork bearing over 6.5 mm, Rm 400 / 360, pulsating | tau_max 54, p 78 MPa; allowables 60, 80 and 90 MPa |
| 9.2, loose pin | F 32 kN, K_A 1.1, t_S 50, t_G 20, d 40 | M_b 3.6e5 N mm (without K_A), p 18 MPa, sigma_b 62 MPa with 0.1 d^3 (63.0 MPa here) |
| 9.3, cross pin | d 5, shaft 20, hub 40 mm, T 18 N m | p_N 12, p_W 54, tau 46 MPa |
| 9.4, two longitudinal pins | d 16, D 210, l 29, T 1060 N m on both, K_A 1.3 | p 28 MPa |

### Sources
1. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21st edition, Springer Vieweg 2013 (read
   4. 12. 2026), 9.2 to 9.6 (Gl. 9.1 to 9.4, 9.15 to 9.17, examples 9.1 to 9.4, pp. 301-306).
2. The alternating bearing factor 0.15 Rm is a FEAB estimate. Give the allowables of your own standard for design.

## rivet

### Purpose
A riveted joint under a force along the joint: rivet shear, bearing, net section, end and edge distances. `joint` is `lap` (one
shear plane) or `butt` with two cover plates (two shear planes).

| `method` | Use |
|---|---|
| `en1993` | steel joints with hot-driven rivets, EN 1993-1-8:2005 |
| `allowable` | aluminium and sheet metal, allowable stresses |

Blind rivets (`rivet` blind) use the shear and tension capacities of their maker in both methods.

### Method
n is the number of rivets on one side of the joint, m = 1 (lap) or 2 (butt):

```
F_v = F / (n m)      F_b = F / n      F_t = tension of the whole joint / n
A0 = pi d0^2 / 4     A_net = (b - n / rows d0) t      t = min(t1, t2) (lap), min(t1, 2 t2) (butt)
```

| Check | EN 1993-1-8 [1] | Allowable stresses [2] |
|---|---|---|
| Shear | F_v <= F_v,Rd = beta_Lf 0.6 f_ur A0 / gamma_M2 | F_v / A0 <= tau_zul; blind F_v <= F_v,rivet |
| Bearing | F_b <= F_b,Rd = k1 alpha_b fu d0 t / gamma_M2 | F_b / (d0 t) <= p_zul |
| Net section | F <= 0.9 A_net fu / gamma_M2 (6.2.3) | F / A_net <= sigma_zul |
| Gross section, with `fy` | F <= b t fy / gamma_M0 (6.2.3) | |
| Tension | F_t <= F_t,Rd = 0.6 f_ur A0 / gamma_M2 | blind only: F_t <= F_t,rivet |
| Shear and tension | F_v / F_v,Rd + F_t / (1.4 F_t,Rd) <= 1 | F_v / F_v,zul + F_t / F_t,zul <= 1 |

EN 1993-1-8 in detail:
- Table 3.4: alpha_b is the smaller value of the end and inner rivets, k1 that of the edge and inner rivets. The bearing uses the
  driven diameter d0.
- Clause 3.8, solid rivets: beta_Lf = 1 - (L_j - 15 d0) / (200 d0), kept within 0.75 ... 1, with L_j = (rows - 1) p1.
- Table 3.3: e1, e2 >= 1.2 d0, p1 >= 2.2 d0, p2 >= 2.4 d0. Distances above the maxima 4 t + 40 (e) and min(14 t, 200) (p) give a
  warning.
- Defaults: gamma_M0 1.0, gamma_M2 1.25.

The joint resistance is F_Rd = F / (the largest utilization of shear, bearing and section).

### Why this option
EN 1993-1-8 is the design code for riveted steel joints, found in old structures and repairs. The allowable stresses cover
light-metal and sheet-metal joints, where the data of the maker govern.

### Internal procedure
- Bearing and interaction use the EN 1993-1-8 bolt formulas of FEAB.
- The distance rows count only with EN 1993-1-8; with allowable stresses they are informative.
- Warnings: p1 or p2 not given (no check of the inner rivets), f_ur outside 400-500 MPa, solid rivets in tension.
- Refused: n not divisible by `rows`, a missing strength, no net width, solid rivets in tension with allowable stresses.
- Not included: plate bending from the eccentricity of a lap joint.

### Checks
Self-check: n m F_v = F, and the largest utilization at F = F_Rd is exactly 1 (1e-12).

### Validation
By hand, with the refusals, `test_analytic_mech_joints.py`:
- Lap joint, 4 rivets in 2 rows, d0 = 17, t = 10, b = 120, e1 = 40, e2 = 30, p1 = p2 = 60, f_ur = 400, fu = 360:
  - F_v,Rd = 43.58 kN; shear governs, F_Rd = 4 F_v,Rd;
  - F_b,Rd = 2.5 x 0.784 x 360 x 17 x 10 / 1.25 = 96.0 kN;
  - N_u,Rd = 0.9 x 860 x 360 / 1.25; the p2 minimum 2.4 d0.
- Butt joint with 4 rows at p1 = 100 (L_j = 300 > 15 d0): beta_Lf and F_v = F / 8.
- Allowable stresses: blind rivets with tension (interaction, bearing, net section); solid aluminium rivets, F_Rd from bearing.

Example 7.1 of [3], `test_analytic_verification.py`: two aluminium rivets d = 8.4 mm, R_m,rivet = 300, plates R_m = 310,
t = 6 mm, e1 = 18, e2 = 20, p = 25 mm, N_Ed = 16 kN, formulas of table 3.4. All values agree within 1 %:

| Value | Printed | FEAB |
|---|---|---|
| F_v,Rd | 7.92 kN < 8 kN (area 55 mm^2) | 7.98 kN (pi d^2 / 4 = 55.4 mm^2) |
| alpha_b, k1 (the book takes p2 = 25 mm) | 0.71, 2.47 | 0.71, 2.47 |
| F_b,Rd | 21.92 kN | 22.02 kN (unrounded factors) |
| N_u,Rd (A_net = 237 mm^2) | 52.9 kN | 52.9 kN |

No worked example of a steel riveted joint to EN 1993-1-8 was found:
- without numbers: VUT Brno notes BO002; TU Wien dissertation of Kronfuß (2009), rivet diameters only;
- DIN 18800: exercise 7.4 of the Roloff/Matek Aufgabensammlung;
- not available: Gent, Ianakiev, "Assessing riveted connections to Eurocode 3", ICE Engineering History and Heritage 170 (2),
  2017.

### Sources
1. EN 1993-1-8:2005 Eurocode 3: Design of steel structures - Part 1-8: Design of joints. Table 3.3 (distances), table 3.4
   (rivets: 0.6 f_ur A0 / gamma_M2; bearing), 3.8 (long joints), 2.2 (gamma_M2 = 1.25). Clause 6.2.3 of EN 1993-1-1:2005
   (net section).
2. The allowable stresses of the allowable-stress method come from the user (e.g. EN 1999-1-1, or the rivet maker's data).
3. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21st edition, Springer Vieweg 2013 (read
   4. 12. 2026), 7.9, example 7.1 (pp. 219-220).
   - Table 3.4 (rivet rows, A0 = the hole area) also quoted in Stahlbau-Kalender 2015 (Ungermann, Schneider: DIN EN 1993-1-8,
     sample chapter, wiley-vch.de); f_ur = 400 MPa "as driven" for S235 rivets after 3.6.1 (15).
   - Bearing: table 3.4 writes d (the fastener); FEAB uses the driven diameter d0 like [3].

## flange

### Purpose
A bolted flange joint with a gasket under internal pressure: are the bolts enough to seat the gasket and to keep it tight, and
are the flange ring and its hub within the allowable stresses?

| `flange_type` | Flange |
|---|---|
| `integral` (default) | weld neck flange with a tapered hub |
| `loose_ring` | loose ring flange without a hub |
| `loose_hub` | loose flange with a hub |

### Method
ASME BPVC Section VIII Division 1, Mandatory Appendix 2, the Taylor-Forge method [1].

Gasket (2-5):
- b0 = N/2 (flat facing, sketches 1a/1b), or given.
- b0 <= 6 mm: b = b0, G = the mean contact diameter. Otherwise b = 0.5 sqrt(25.4 b0), G = the contact OD - 2 b.
- The factors m and y come from table 2-5.1 by `gasket`, or are given.

Bolts; A_b = root area of the bolts (ISO metric coarse thread, or `bolt_area`), W = design load of the seating:

```
H = pi/4 G^2 P      H_p = 2 b pi G m P      W_m1 = H + H_p      W_m2 = pi b G y
A_m = max(W_m1 / S_b, W_m2 / S_a) <= A_b    W = (A_m + A_b) S_a / 2
```

Moments (2-3, table 2-6):

```
H_D = pi/4 B^2 P      H_G = W_m1 - H      H_T = H - H_D      h_G = (C - G)/2
integral:  R = (C - B)/2 - g1      h_D = R + g1/2      h_T = (R + g1 + h_G)/2
loose:     h_D = (C - B)/2         h_T = (h_D + h_G)/2
operating: M_o = H_D h_D + H_T h_T + H_G h_G           seating: M_o' = W h_G
```

Stresses (table 2-7.1), K = A/B, h0 = sqrt(B g0), M = M_o or M_o':

```
with a hub:   S_H = f M / (L g1^2 B)      S_R = (1.33 t e + 1) M / (L t^2 B)      S_T = Y M / (t^2 B) - Z S_R
              L = (t e + 1)/T + t^3/d
  integral:   e = F / h0        d = U h0 g0^2 / V
  loose:      e = F_L / h0      d = U h0 g0^2 / V_L      f = 1
loose ring:   S_T = Y M / (t^2 B)
```

- T, U, Y, Z come from the equations of figure 2-7.1.
- F, V, f and F_L, V_L (figures 2-7.4, 2-7.5) come from the closed forms of the code table [2, 8], not from the charts.
- F_L, V_L are the integral equations with C36 = C37 = 0. In them A = g1/g0 - 1 and C = 43.68 (h/h0)^4:

```
F_L = -[C18 (1/2 + A/6) + C21 (1/4 + 11 A/84) + C24 (1/70 + A/105) - (1/40 + A/72)] / ((C/2.73)^(1/4) (1 + A)^3 / C)
V_L = [1/4 - C24/5 - 3 C21/2 - C18] / ((2.73/C)^(1/4) (1 + A)^3)
```

Checks of both cases, with S_f = `S_fo`, S_n = `S_no` and E = `E_o` in operation, `S_fa`, `S_na` and `E_a` at seating. The default of `E_a` is 2.0e5
MPa, that of `E_o` is `E_a`:

| Check | Flange |
|---|---|
| S_H <= min(1.5 S_f, 2.5 S_n) | integral; S_n = the allowable stress of the neck or pipe welded to the hub |
| S_H <= 1.5 S_f | loose with a hub |
| S_R <= S_f, (S_H + S_R)/2 <= S_f, (S_H + S_T)/2 <= S_f | with a hub |
| S_T <= S_f | all |
| Rigidity (2-14) J = 52.14 V M / (L E g0^2 K_I h0) <= 1, K_I = 0.3 | integral |
| J = 52.14 V_L M / (L E g0^2 K_L h0) <= 1, K_L = 0.2 | loose with a hub |
| J = 109.4 M / (E t^3 K_L ln K) <= 1, K_L = 0.2 | loose ring |
| N_min = A_b S_a / (2 y pi G) <= N (gasket not crushed) | all, informative |

### Why this option
The ASME route is the most widely used closed-form flange check and the basis of many national codes. It needs only the
dimensions of the drawing. EN 1591-1 needs gasket data (Q_min, Q_smax, E_G) that are rarely available.

### Internal procedure
- Flat or raised face; for a ring joint give b0 = w/8 (warning).
- The option B1 = B + g1 for B < 20 g1 is not used (conservative, warning).
- Without `S_na`, `S_no` the limit of an integral flange is 1.5 S_f. A warning gives the S_n that the neck needs.
- An integral flange whose neck material is itself the hub has the limit 1.5 S_n in the code: it is not checked. (not verified)
- Loose flanges with a hub use the lever arms of loose flanges other than lap joints.
- Not covered: external moment or axial force; a lap joint (h_T = h_G, the lap contact diameter in h_G) and the shear in the lap
  (<= 0.8 S_n).
- The closed forms are those of the editions up to 2023. The edition 2025 moves Appendix 2 into VIII-2 4.16. It has curve fits of
  F_L, V_L (-1.8 ... +3.8 % from the closed forms) and other factors for welded slip-on flanges [6].
- Refused: a geometry outside B <= gasket ID < G_o < C < A, a missing or inconsistent hub, an unknown bolt size without
  `bolt_area`, a custom gasket without m, y.

### Checks
Self-check: H_D + H_T + H_G = W_m1; A_m S_b >= W_m1 and A_m S_a >= W_m2; with a hub, S_T and S_R give back the moment (1e-12).

### Validation
`test_analytic_flange.py`, with the refusals:
- T, U, Y, Z against table 2-7.1 (K = 1.5 and 2.0).
- F, V, f of a straight hub (g1/g0 = 1) against the chart values 0.908920, 0.550103, 1, and the trends of the charts.
- F_L, V_L tend to F, V of a straight hub for a long hub (h/h0 = 3) and rise for a short hub.
- The S_H limit with and without `S_na`, `S_no`, integral and loose with a hub; the warning with the needed S_n.
- By hand from the gasket to J (1e-12): weld neck, loose ring with a custom gasket, loose flange with a hub.

`test_analytic_verification.py`, published factors:

| Source | Input | Reference |
|---|---|---|
| [5] PV Elite, tapered hub | g1/g0 2.689, h/h0 0.238 | F 0.884, V 0.299, f 4.381; T, U, Y, Z |
| [6] | K 1.2625 | T, U, Y, Z |
| [6], Appendix 2 chain | g1/g0 2, h/h0 0.4725 | F 0.8318, V 0.2352, f 1.3239 |
| [6] | g1/g0 24/14, h/h0 0.371 | F_L 2.128, V_L 2.324 |

`test_analytic_verification.py`, worked examples (dimensions in in, stresses in psi):
- Integral flange of [4]: A = 22, B = 16, C = 20.25, t = 1.75, g0 = g1 = 0.75, h = 0.375, 16 bolts, m = 3, y = 10 000, P = 100.
  - All loads, areas, lever arms, moments, factors, stresses and J of both cases agree within 0.1 %.
  - The sheets use 0.785 and 3.14 for pi; H_T = H - H_D agrees within 0.5 %.
- Loose ring flange of [7]: A = 14.75, B = 10.875, C = 13, t = 1.375, ring gasket OD 12.125, N = 0.5, m = 1, y = 200, P = 201,
  8 bolts with 0.302 in^2, S_a = S_b = 25 000, S_fa = 20 000, S_fo = 18 600.
  - Loads, lever arms and K agree within 0.01 %, W_m1 = 25 004 lb, Y = 6.5293 (6.5290 from the unrounded K).
  - The report carries W_m1 = 41 173 lb into A_m and H_G and does not explain it. The gasket factor m = 5.405 gives this W_m1 (a
    stand-in). With it A_m, W, H_G, M_o = 35 807 and M_o' = 34 915 in lb agree within 0.01 %.
  - So do S_T = 11 371 / 11 088 psi (operating / seating); J = 0.93 / 0.85 agrees to the printed digits.
- Loose flange with a hub, the Taylor Forge problem in the CAEPIPE tutorial [9]: A = 40.375, B = 33.25, C = 38.25, t = 2.125,
  g0 = 0.875, g1 = 1.125, h = 2.5, 44 bolts of 1 in, gasket 35.75 / 34.25, m = 2.75, y = 3700, P = 400. FEAB has F_L = 1.668,
  V_L = 1.403:

| S_H, S_R, S_T [psi] | Operating | Seating | FEAB within |
|---|---|---|---|
| CAEPIPE | 21 153, 11 110, 13 826 | 14 623, 7681, 9558 | 0.15 % |
| Textbook (chart readings) | 20 800, 11 100, 13 800 | 14 400, 7660, 9500 | 2.5 % |

### Sources
1. ASME BPVC Section VIII Division 1 (2021), Mandatory Appendix 2, 2-3, 2-5, 2-7 (table 2-7.1, figure 2-7.1,
   table 2-7.6), 2-14; table 2-5.1 (gasket factors).
2. ASME BPVC Section VIII Division 2 (2021), 4.16, tables 4.16.4 and 4.16.5 (the same closed forms).
3. Moss, D. R., Basic, M.: Pressure Vessel Design Manual, 4th ed., Butterworth-Heinemann 2013, chapter 2 (flange
   design). (not verified)
4. Pressure Vessel Engineering: Loads on Flanges (pveng.com, 2016), ASME VIII-1 Appendix 2 calculation sheets.
5. Pressure Vessel Engineering: PV Elite 2017 code calculations 11110c-1 (pveng.com, 2017), flange factors.
6. Kezar Engineering: ASME VIII-1 2025 flange design changes (kezareng.com), K factors, F, V, f check points and the limits of S_H.
7. Pressure Vessel Engineering: Sample5_APV.pdf (pveng.com, 2016), Advanced Pressure Vessel 10.0.2 report to ASME VIII-1
   2007, pages 19-21, 10" inlet flange F1 (loose ring flange).
8. Closed forms of F_L, V_L. The ASME text itself was not read.
   - CoDesign Engineering, Flange design per Appendix 2 (codesignengg.com, 2025, after VIII-1 2023, table 2-7.1): V_L as
     printed, e = F_L / h0, d = U h0 g0^2 / V_L, f = 1, the loose hub rigidity with K_L = 0.2.
   - F_L as implemented in the open source program pableeee/asp (GitHub, recipientes_presion/app/models/brida.py, after a
     VB6 program of table 2-7.1).
9. SST Systems: Tutorial on flange qualification using CAEPIPE, problem 1 (sstcae.com, read 4. 12. 2026), after Taylor
   Forge, Modern Flange Design (1961).

## hardness

### Purpose
Conversion of one hardness or strength value of a steel to the other scales (HV, HBW, HRB, HRC, Rm). Estimates of the tensile
strength and of the fatigue limit are for information.

### Method
ISO 18265:2013, annex A, table A.1 [1], the former DIN 50150, for unalloyed and low-alloy steels and cast steel:

| Scale | Range |
|---|---|
| HV | 80 ... 940 |
| Rm, HBW | to 650 HV |
| HRB | 85 ... 250 HV |
| HRC | from 240 HV |

- FEAB interpolates the given value linearly in its column to HV, then from HV to the others. The columns are monotone.
- Outside a column there is no value (a warning). A given value outside its column is refused.
- Estimates: Rm = 3.2 HV = 3.4 HB (slope of the table; Shigley 2.17 [3]), sigma_W = 0.45 Rm (FKM, steel, tension-compression)
  [2], tau_W = 0.577 sigma_W. Above 650 HV they use Rm = 3.2 HV.

### Why this option
The table of the standard, not one formula: it holds over the whole range, including the bend of HRC.

### Internal procedure
Not valid for cold-worked, austenitic or case-hardened material. The conversions are approximate: ISO 18265 calls them an
indication only, and the tensile strength is the least reliable.

### Checks
Self-check: the round trip value -> HV -> value.

### Validation
- `test_analytic_hardness.py`: rows of table A.1 (HV 200, 300, 400, 600) in both directions from every scale, an interpolated HRC
  value, range warnings above 650 HV, refusals.
- `test_analytic_verification.py`: the whole table equals the published copy of table A.1 [4] (97 rows: Rm, HV, HBW, HRB, HRC),
  except for:
  - HRB 81.7 and 85.0 stand at 160 and 170 HV as in [5]; [4] shifts the two cells by one row;
  - HRC at 720 HV is 61.0; [4] prints 61.5, which is out of the monotone column.

### Sources
1. ISO 18265:2013: Metallic materials - Conversion of hardness values, annex A, table A.1.
2. FKM guideline, 7th ed., VDMA 2020, 4.2 (f_W = 0.45 for steel).
3. Budynas, R. G., Nisbett, J. K.: Shigley's Mechanical Engineering Design, 10th ed., 2.8 (Rm = 3.4 HB).
4. ws-stahl.de: Härtevergleichstabelle, "entsprechen der Norm DIN EN ISO 18265, Tabelle A.1 (Ausgabe Februar 2014)".
5. Studer-Biennaform: Vergleichstabelle Zugfestigkeit - Härte, JAS-003 (2025).

## shaft

### Purpose
Is a section of a solid or hollow round shaft safe against fatigue (infinite life) and against yielding under the maximum load?
The method is DIN 743 (2012) [1-3]. The section carries a mean and an alternating axial force, bending moment and torque, and
one notch:

| `notch` | Notch | Input |
|---|---|---|
| `plain` | none | |
| `shoulder` (default), `groove` | shoulder with a fillet, groove | D, r |
| `hole` | transverse hole | `d_hole` (d_0) |
| `key_seat`, `interference_fit` | key seat, interference fit | |
| `alpha` | notch with given form factors | r, `alpha_sigma`, `alpha_tau` |
| `beta` | notch with given notch factors | `beta_sigma`, `beta_tau` |

### Method
The components tension-compression (zd), bending (b) and torsion (t) are computed side by side [1, 2].

1. Nominal stresses, mean and amplitude separately:

```
sigma_zd = F / A      sigma_b = M_b / W_b      tau_t = T / W_t
W_b = pi d^3 / 32 (1 - (d_i / d)^4)      W_t = 2 W_b
```

At a transverse hole the net section counts [9]: A less d_0 (d - d_i), W_b and W_t each less d_0 (d^3 - d_i^3) / (6 d). For a
solid shaft W_b = pi d^3 / 32 - d_0 d^2 / 6.

2. Size of the material, sigma_B(d) = K1 R_m, sigma_S(d) = K1 R_e, sigma_W(d) = K1 sigma_W(d_B) with K1 of R_m:

| `material` | K1 of R_m | K1 of R_e |
|---|---|---|
| `quenched_tempered` (default) | 1 to 16 mm, then 1 - 0.26 lg(d_eff / 16 mm) | 1 to 16 mm, then 1 - 0.34 lg(d_eff / 16 mm) (2012 edition [8]) |
| `structural` | 1 to 100 mm, then 1 - 0.23 lg(d_eff / 100 mm) | 1 to 32 mm, then 1 - 0.26 lg(d_eff / 32 mm) |
| `none` | 1: the strengths already hold for the part | 1 |

K1 is constant above 300 mm. The default of `d_eff` is d. Without given fatigue strengths sigma_bW = 0.5 R_m, sigma_zdW = 0.4 R_m,
tau_tW = 0.3 R_m (steel, [3]).

3. Notch factor from the form factor, with the support number n and the relative stress gradient G':

```
beta = alpha / n      n = 1 + sqrt(G' mm) 10^-(0.33 + sigma_S(d) / 712 MPa)
shoulder, groove:  alpha = 1 + 1 / sqrt(a r/t + b r/d (1 + 2 r/d)^2 + c (r/t)^k d/D)      t = (D - d) / 2
phi = 1 / (4 sqrt(t / r) + 2)  for t / d <= 0.25 or D / d <= 1.5, else 0
```

| Notch | Tension | Bending | Torsion |
|---|---|---|---|
| Shoulder: a, b, c, k | 0.62, 7, 0, 0 | 0.62, 11.6, 0.2, 3 | 3.4, 38, 1, 2 |
| Shoulder: G' | 2.3 (1 + phi) / r | 2.3 (1 + phi) / r | 1.15 / r |
| Groove: a, b (c = 0) | 0.22, 2.74 | 0.2, 5.5 | 0.7, 20.6 |
| Groove: G' | 2.0 (1 + phi) / r | 2.0 (1 + phi) / r | 1.0 / r |
| Hole: alpha [9], u = d_0 / d up to 0.3 | 3 - u | 3 + 1.4 u - 2.8 sqrt(u) | 2.023 - 1.125 sqrt(u) |
| Hole (r = d_0 / 2), given alpha: G' | 2.3 / r | 2.3 / r | 1.15 / r |

The form factors of a hole are for the stresses of the net section.

4. Key seat and interference fit: test values at d_BK = 40 mm [2], converted to d:

| Notch | beta_sigma(d_BK) | beta_tau(d_BK) |
|---|---|---|
| Key seat | 3 (sigma_B(d) / 1000 MPa)^0.38 | 0.56 beta_sigma + 0.1 |
| Interference fit | 2.7 (sigma_B(d) / 1000 MPa)^0.43 | 0.65 beta_sigma |

```
beta(d) = beta(d_BK) K3(d_BK) / K3(d)      K3(d) = 1 - 0.2 lg beta(d_BK) lg(d / 7.5 mm) / lg 20
```

5. Total influence factor, with the roughness `Rz` (default 6.3 um) and the surface hardening factor `K_V` (default 1):

```
K = (beta / K2(d) + 1 / K_F - 1) / K_V
K2(d) = 1 - 0.2 lg(d / 7.5 mm) / lg 20      7.5 to 150 mm; tension K2 = 1
K_F,sigma = 1 - 0.22 lg(R_z / um) (lg(sigma_B(d) / 20 MPa) - 1)      K_F,tau = 0.575 K_F,sigma + 0.425
```

6. Strengths of the part, with K1 of R_e in sigma_FK (torsion: divided by sqrt 3):

```
sigma_WK = sigma_W(d) / K      psi_K = sigma_WK / (2 sigma_B(d) - sigma_WK)      sigma_FK = K1 K2F gamma_F R_e
```

| K2F (DIN 743-1 tables 3 and 4) | Bending | Torsion |
|---|---|---|
| Solid shaft | 1.2 | 1.2 |
| Solid shaft, hard surface layer (K_V > 1) | 1.1 | 1.1 |
| Hollow shaft | 1.1 | 1.0 |
| Hollow shaft, hard surface layer | 1.0 | 1.0 |

- Tension: K2F = 1.0.
- gamma_F = 1, 1.05, 1.1, 1.15 for alpha <= 1.5, 2, 3, > 3 (tension and bending, not hardened) [1]. It is 1 in all other cases,
  also for a notch without alpha (key seat, interference fit, given beta).

7. Permissible amplitude: the Haigh diagram of the part, limited by the yield line (`load_case`, default 1):

```
sigma_mv = sqrt((sigma_zdm + sigma_bm)^2 + 3 tau_tm^2)      tau_mv = sigma_mv / sqrt 3
load case 1, sigma_mv constant:            sigma_ADK = min(sigma_WK - psi sigma_mv, sigma_FK - sigma_mv)
load case 2, sigma_mv / sigma_a constant:  sigma_ADK = min(sigma_WK / (1 + psi sigma_mv / sigma_a),
                                                           sigma_FK / (1 + sigma_mv / sigma_a))
```

The numbering is that of DIN 743-1 (Fall 1, Fall 2). Some web pages ([4]) swap the two numbers.

8. Safety against fatigue; S_F is the same with the maximum stresses |mean| + amplitude against sigma_FK:

```
S_D = 1 / sqrt((sigma_zda / sigma_zdADK + sigma_ba / sigma_bADK)^2 + (tau_ta / tau_tADK)^2)
```

### Why this option
DIN 743 is the standard method of shaft design in German and Czech practice (Roloff/Matek, Decker). It needs no FE model. The
notch factor from alpha and G' covers shoulders and grooves of any size.

### Internal procedure
- `alpha_sigma`, `alpha_zd`, `alpha_tau` (from a chart or an FE analysis) override the formulas of a shoulder, groove or hole. The
  geometry then gives only G'. An empty `alpha_zd` takes the bending value; for a hole it takes the formula.
- Rows: `fatigue` S_min <= S_D, `yield` S_min <= S_F (`S_min` 1.2, utilization S_min / S).
- Warnings: estimated fatigue strengths, K_V taken as given, test values of a key seat or an interference fit.
  Outside the alpha formulas: D / d > 2, r / d < 0.02, d_0 / d > 0.3.
- Refused: a mean stress beyond the yield line of the part (sigma_ADK <= 0), a missing dimension or notch factor, a hole that
  leaves no net section. Also D <= d, d_i >= d, R_e >= R_m.
- Not included:
  - finite life (Zeitfestigkeit) and notch superposition (a shoulder with an undercut);
  - the K1 curves of case-hardened and nitrided steels: give the strengths of the part and `material` none;
  - the d_eff of hollow blanks: give `d_eff`.

### Checks
Self-check: every permissible amplitude lies on the boundary of the Haigh diagram at the limit mean stress of the load case,
min(sigma_WK - psi sigma_m, sigma_FK - sigma_m) - sigma_ADK = 0 (1e-9).

### Validation
`test_analytic_shaft.py`. FEAB agrees with the published examples within half a printed digit, except where noted.

Example of [4]: 42CrMo4, shoulder d = 50, D = 60, r = 3 mm, alpha 1.65 / 1.32 given, Rz = 10 um. The loads are M_ba = 600 N m
and T = 500 +- 150 N m with a constant mean stress (load case 1; [4] calls it 2). [4] takes K1 of R_m also for R_e, the rule of
the 2000 edition, so the test gives the strengths of the part. Printed values (sigma / tau):

| K1 | K2 | K_F | phi | G' | n | beta | K |
|---|---|---|---|---|---|---|---|
| 0.871 | 0.873 | 0.850 / 0.914 | 0.140 | 0.874 / 0.383 | 1.035 / 1.023 | 1.59 / 1.29 | 2.00 / 1.57 |

| sigma_bWK | tau_tWK | psi_tau | tau_tADK | sigma_bADK | S_D |
|---|---|---|---|---|---|
| 239.4 | 182.9 | 0.106 | 180.8 | 234 | 4.73 |

Other examples:
- [6], ZN743, 36CrNiMo4, shoulder d = 40, D = 50, r = 3 mm, Rz = 5 um, all three components, load case 1:
  - alpha 1.97 / 1.80 / 1.40, S_D 1.24, S_F 1.40 and all values between them;
  - sigma_bADK 158.3 against the printed 157 (1 %): the manual uses the rounded psi 0.14.
- [7], DIN 743 Beiblatt 1:
  - example 4.1, shoulder d = 42, D = 50, r = 5 mm: alpha 1.557 / 1.283, G' 0.542 / 0.23, n 1.036 / 1.024, beta 1.503 / 1.253,
    K2F, gamma_F, sigma_bFK 878.0, tau_tFK 482.7;
  - example 4.3: K1(R_e) 0.849 of a structural steel at d_eff = 122 mm.

By hand, with the refusals:
- Load case 2 with the yield branch of the torsion; the yield branch of load case 1; sigma_FK = K1(R_e) 1.2 1.05 R_e; S_F.
- Shoulder formulas; groove alpha > shoulder alpha; a larger fillet lowers alpha.
- Hole: net section, G', bending modulus against a numerical integration. Alpha at the end of the chart of [9] (u = 0.3):
  2.70 / 1.89 / 1.41 (limit 0.02).
- Key seat beta(d_BK) with its K3 conversion; plain shaft K = 1 / K2; K2F; gamma_F = 1 when hardened.

### Sources
1. DIN 743-1:2012-12 Tragfähigkeitsberechnung von Wellen und Achsen - Teil 1: Grundlagen. Beuth, Berlin. (standard not read)
   - From the text of the 2000 edition and [8]: the load cases (Fall 1 sigma_mv constant, Fall 2 sigma_mv / sigma_a constant),
     K2F (tables 3, 4) and gamma_F (table 2).
   - The examples [4], [6], [7] reproduce the chain.
2. DIN 743-2:2012-12 Teil 2: Formzahlen und Kerbwirkungszahlen. (standard not read)
   - Reproduced: the alpha formulas of the shoulder by [6] and [7]; phi, G', n, beta, K2 and K_F by [4], [6], [7]. K1 (clause 6.2)
     after [8].
   - Not verified, no published example at hand: the alpha formulas of the groove and the test values of the key seat and the
     interference fit.
3. DIN 743-3:2012-12 Teil 3: Werkstoff-Festigkeitswerte. (not read)
   - K1 of R_e of a structural steel is reproduced by [7] example 4.3.
   - K1 of R_m of a structural steel (1 - 0.23 lg(d_eff / 100 mm)) is after [8] only. [7] example 4.3 prints 1 at
     d_eff = 122 mm where the formula gives 0.980 (not verified).
4. dswerk.de: Wellenberechnung DIN 743: Schritt für Schritt mit Beispielen, example "Festigkeitsnachweis Getriebewelle"
   (read 4. 12. 2026).
5. H. Wittel et al.: Roloff/Matek Maschinenelemente, chapter 11 (shafts and axles), Springer Vieweg. (not read for this
   implementation)
6. ZN743 manual (Universität Bayreuth, for Decker: Maschinenelemente), baymp.de/docu/n743.pdf, example of a shoulder after
   DIN 743:2000 (read 4. 12. 2026).
7. DIN 743 Beiblatt 1:2000-10 Tragfähigkeitsberechnung von Wellen und Achsen - Anwendungsbeispiele, examples 4.1 and 4.3
   (values as quoted from the text).
8. MESYS AG: Calculation Basis DIN 743, mesys.ch/doc/DIN743_CalculationBasis.pdf (K1 table of the 2012 edition, load
   cases); foreword of DIN 743-2:2012 ("the decrease ... for the yield strength of tempering steels has been added").
9. S. Voigt: Übung Maschinenelemente, Achsen und Wellen: Tragfähigkeitsnachweis nach DIN 743, Hochschule Anhalt, sheet 24
   (hs-anhalt.de, read 22. 12. 2026): alpha formulas and chart of the transverse hole, nominal bending stress of the net
   section. The net moduli of tension and torsion follow the same way (not printed there).

## critical_speed

### Purpose
The bending critical speed of a shaft, at which the rotation excites a bending mode, and the distance of the operating speed `n`
from resonance.

| `model` | Shaft |
|---|---|
| `uniform` (default) | uniform shaft between bearings |
| `discs` | shaft with discs (masses at positions) |
| `spring_mass` | a given spring and mass |

### Method
Closed form of a uniform shaft [1]; lambda is pi for `simply_supported`, 4.73004 for `clamped` (both ends) and 1.87510 for
`overhung` (cantilever):

```
omega = lambda^2 / L^2 sqrt(E I / (rho A))      n_cr = 30 omega / pi
```

Beam model, the reference value n_cr of `uniform` and `discs`:
- cubic Hermite beam elements: 48 over the shaft plus the nodes at the discs and at the bearing;
- consistent mass of the shaft, disc masses at their nodes, bearings rigid or as radial springs k_b;
- critical speeds from M v = (1 / omega^2) K v, so a massless shaft works.

Bounds of the beam model [2]:

```
Dunkerley (lower):  1 / omega_D^2 = 1 / omega_shaft^2 + sum m_i a_ii
Rayleigh (upper):   omega_R^2 = y^T f / (y^T M y)      y = K^-1 f
```

- Dunkerley, `discs` only: a_ii is the flexibility at disc i (from K^-1, with the bearing springs), omega_shaft the shaft alone.
  A lower bound by Weyl's inequality.
- Rayleigh: y is the static deflection under the weights f of the discs, and of the shaft when its mass is included. An upper
  bound, as the Rayleigh quotient of the beam model.

Spring and mass: the mass hangs on the shaft spring k and the bearing spring k_b in series, so the flexibilities add:

```
omega = sqrt(k_eff / m)      1 / k_eff = 1 / k + 1 / k_b
```

Here `k_bearing` is one spring: for a mass midway between two equal bearings give the sum of both stiffnesses.

Row `resonance`: margin <= |n / n_i - 1| for the nearest critical speed n_i of the beam model (the first and all up to 2 n). The
default `margin` 0.3 keeps n / n_i below 0.7 or above 1.3.

### Why this option
Dunkerley and Rayleigh, the classic hand methods, bracket the critical speed. The beam model gives the value between them. It
also covers overhangs and elastic bearings, where no closed formula exists.

### Internal procedure
- Positions of the discs count from the left bearing (overhung: from the clamped end), up to L + `overhang`.
- `shaft_mass` (default on) includes the mass of the shaft in `discs`.
- Rigid bearings without an overhang also give the closed form of the shaft alone (`n_cr_shaft`).
- The largest static deflection under gravity (g = 9810 mm/s^2) is a result.
- Warnings: near resonance; supercritical operation (the shaft passes n_cr when it starts and stops); a deflection that changes
  sign (overhang), where Rayleigh is a poor upper bound.
- Refused:
  - `uniform` with discs or without d, `discs` without a disc, `spring_mass` without a mass;
  - a disc beyond the shaft or on a rigid bearing (it does not move);
  - `k_bearing` or `overhang` without `simply_supported`; margin > 1.
- Not included: gyroscopic moments and the rotary inertia of the discs (they raise the forward critical speed of an overhung
  disc), shear deformation, damping, bearing cross-coupling, stepped shafts (give an equivalent `I`).

### Checks
Self-check:
- Shaft alone with rigid bearings, no overhang: beam model = Euler-Bernoulli value (1e-6).
- Dunkerley <= beam model <= Rayleigh (1e-9).

### Validation
`test_analytic_critical_speed.py`, with the refusals; the resonance with the second critical speed: `test_machine_revision.py`.

| Case | Reference | Limit |
|---|---|---|
| Uniform shaft d 50, L 1000 mm (overhung 500 mm), three supports | closed form; Rayleigh above | 1e-6 |
| Rayleigh with the self-weight deflection, simply supported | sqrt(3024 / 31) / pi^2 = 1.000715 x exact | 1e-7 |
| One disc at midspan, massless shaft, all three methods | omega = sqrt(48 E I / (m L^3)) | 1e-9 |
| The same with bearing springs | flexibility L^3 / (48 E I) + 1 / (2 k_b) | 1e-9 |
| Two discs, Dunkerley | by hand, a(x, x) = x^2 (L - x)^2 / (3 E I L) | 1e-8 |
| Two discs; overhang with elastic bearings | n_D < n_cr < n_R < n_cr2; the warnings | |
| Spring and mass | the series formula by hand | |

`test_analytic_verification.py`:
- The lambda values are the roots of sin(l) = 0 and cos(l) cosh(l) = +-1 (1e-9).
- Example 7-5 of [4]: simply supported steel shaft d = 1 in, span 31 in, gears of 35 lbf at 7 in and 55 lbf at 20 in, E = 30e6
  psi, gamma = 0.282 lbf/in^3:

| Method | Printed [rad/s] | Printed [rev/min] | FEAB |
|---|---|---|---|
| Rayleigh, without the shaft mass | 124.8 | 1192 | to the last digit |
| Dunkerley, without the shaft mass | 120.3 | 1149 | 120.36 rad/s; the example rounds omega_11 and omega_22 |
| Beam model, without the shaft mass | | | 124.7 rad/s, between the bounds |
| Shaft alone | 520.4 | 4970 | to the last digit |
| Dunkerley with the shaft | 117.3 | 1120 | to the last digit |

### Sources
1. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979, table 8-1 (lambda of the
   beam end conditions).
2. S. Timoshenko, D. H. Young, W. Weaver: Vibration Problems in Engineering, 4th edition. Wiley, 1974: the Rayleigh
   method with the static deflection curve and Dunkerley's formula. (chapters not re-read; the uniform-beam Rayleigh value
   sqrt(3024 / 31) is derived in the test)
3. J. P. Den Hartog: Mechanical Vibrations, 4th edition. McGraw-Hill, 1956 (Dover 1985): critical speed of a disc on a
   shaft.
4. R. G. Budynas, J. K. Nisbett: Shigley's Mechanical Engineering Design, 8th edition. McGraw-Hill, 2008, section 7-6
   "Critical speeds for shafts", example 7-5 (pp. 374-376; sample chapter 7 on highered.mheducation.com, read
   4. 12. 2026).

## rolling_bearing

### Purpose
The rating life of a rolling bearing under a constant radial and axial load at a constant speed after ISO 281:2007 [1]: basic
life L10 and modified life L_nm (reliability a1, lubrication and contamination a_ISO). The static safety s0 follows ISO 76 [2].

### Method

```
P = X F_r + Y F_a        L10 = (C / P)^p [10^6 rev]      L10h = 10^6 L10 / (60 n)      L_nm = a1 a_ISO L10
P0 = max(X0 F_r + Y0 F_a, F_r)      s0 = C0 / P0         p = 3 (ball), 10/3 (roller)
```

Factors by `type`, with cot alpha = 1.5 / e:

| `type` | X, Y for F_a / F_r <= e | X, Y above e | X0, Y0 [2] |
|---|---|---|---|
| `deep_groove_ball`, single row, normal clearance | 1, 0 | 0.56, Y of table 3 | 0.6, 0.5 |
| `angular_contact_ball`, single or tandem | 1, 0 | X, Y by alpha | 0.5, Y0 by alpha |
| `angular_contact_ball`, pair | 1, Y1 by alpha | X2, Y2 by alpha | 1, 2 Y0 |
| `self_aligning_ball`, double row | 1, 0.42 cot alpha | 0.65, 0.65 cot alpha (table 3) | 1, 0.44 cot alpha |
| `spherical_roller`; `tapered_roller`, pair | 1, 0.45 cot alpha | 0.67, 0.67 cot alpha (table 8) | 1, 0.44 cot alpha |
| `tapered_roller`, single or tandem | 1, 0 | 0.4, Y of the catalogue | 0.5, 0.22 cot alpha |
| `cylindrical_roller` | 1, 0 | 0.92, Y given | 1, 0 |
| `thrust_ball` (alpha = 90 deg) | P = F_a | | P0 = F_a |
| `thrust_spherical_roller` | P = F_a + X F_r | | P0 = F_a + X0 F_r |
| `ball`, `roller` (own X, Y) | with e given: 1, 0 | X, Y given | ball 0.6, 0.5; roller given |

A given X0 or Y0 takes precedence, and so do the catalogue Y1, Y2 of a double-row bearing (SKF lists the rounded values for each
bearing).

Deep-groove ball bearing, ISO 281 table 3, interpolated linearly:

| f0 F_a / C0 | 0.172 | 0.345 | 0.689 | 1.03 | 1.38 | 2.07 | 3.45 | 5.17 | 6.89 |
|---|---|---|---|---|---|---|---|---|---|
| e | 0.19 | 0.22 | 0.26 | 0.28 | 0.30 | 0.34 | 0.38 | 0.42 | 0.44 |
| Y | 2.30 | 1.99 | 1.71 | 1.55 | 1.45 | 1.31 | 1.15 | 1.04 | 1.00 |

Angular contact ball bearing, ISO 281 table 3 [1], Y0 of ISO 76:

| alpha [deg] | e | X | Y | Y1 | X2 | Y2 | Y0 |
|---|---|---|---|---|---|---|---|
| 15 | 0.38 ... 0.56 | 0.44 | 1.47 ... 1.00 | 1.65 ... 1.12 | 0.72 | 2.39 ... 1.63 | 0.46 |
| 20 | 0.57 | 0.43 | 1.00 | 1.09 | 0.70 | 1.63 | 0.42 |
| 25 | 0.68 | 0.41 | 0.87 | 0.92 | 0.67 | 1.41 | 0.38 |
| 30 | 0.80 | 0.39 | 0.76 | 0.78 | 0.63 | 1.24 | 0.33 |
| 35 | 0.95 | 0.37 | 0.66 | 0.66 | 0.60 | 1.07 | 0.29 |
| 40 | 1.14 | 0.35 | 0.57 | 0.55 | 0.57 | 0.93 | 0.26 |
| 45 | 1.34 | 0.33 | 0.50 | 0.47 | 0.54 | 0.81 | 0.22 |

- 15 deg: e and Y are interpolated in f0 i F_a / C0 (0.178 ... 7.14), i = 1 for a single bearing, 2 for a pair.
- `arrangement` pair, back-to-back or face-to-face, is a double-row bearing (ISO 281 5.2.2): give C and C0 of the pair.

Cylindrical roller bearing: P = F_r (ISO 281: alpha = 0). For an axial force on a locating bearing with flanges the SKF rule [7]
applies, up to F_a = 0.5 F_r (warning above). Give e and Y:
- e = 0.2, Y = 0.6 for the series 10, 18, 19, 2, 3, 4;
- e = 0.3, Y = 0.4 for the series 12, 20, 22, 23, 28, 29, 30, 39.

Spherical roller thrust bearing, SKF [7], for F_r <= 0.55 F_a:

| `series` | 292 | 293 (default) | 294 |
|---|---|---|---|
| X | 1.1 | 1.2 | 1.3 |
| X0 | 2.5 | 2.7 | 2.9 |

This is the form of ISO 281 table 11 (X = tan alpha) and ISO 76 (2.3 tan alpha) at alpha about 50 deg. SKF allows
0.88 (F_a + X F_r) where run-out does not disturb the load distribution. FEAB does not use it (conservative).

Reliability factor a1, ISO 281 table 12 (`reliability`, default 90 %):

| % | 90 | 95 | 96 | 97 | 98 | 99 | 99.2 | 99.4 | 99.6 | 99.8 | 99.9 | 99.92 | 99.94 | 99.95 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a1 | 1 | 0.64 | 0.55 | 0.47 | 0.37 | 0.25 | 0.22 | 0.19 | 0.16 | 0.12 | 0.093 | 0.087 | 0.08 | 0.077 |

Life modification factor: `a_ISO` given (default 1), or with `C_u` and `e_C` by the equations of ISO 281:2007:

```
a_ISO = 0.1 [1 - (c1 - c2 / kappa^x)^q (e_C C_u / P)^s]^-w <= 50
kappa = nu / nu1      nu1 = 45000 n^-0.83 d_m^-0.5 (n < 1000 1/min), 4500 n^-0.5 d_m^-0.5 (n >= 1000) [mm^2/s]
```

| Bearings | c1 | q | s | w | c2, x: kappa in [0.1, 0.4) | [0.4, 1) | [1, 4] |
|---|---|---|---|---|---|---|---|
| Ball | 2.5671 | 0.83 | 1/3 | 9.3 | 2.2649, 0.054381 | 1.9987, 0.19087 | 1.9987, 0.071739 |
| Roller | 1.5859 | 1 | 0.4 | 9.185 | 1.3993, 0.054381 | 1.2348, 0.19087 | 1.2348, 0.071739 |

- `kappa` can also be given.
- Thrust ball bearings use e_C C_u / (3 P), thrust roller bearings e_C C_u / (2.5 P) (equations (37)-(42)).

### Why this option
ISO 281 is the common basis of the bearing catalogues. With the catalogue C, C0, f0 and C_u the results agree with the makers'
tools that use a_ISO. SKF uses its own a_SKF, which differs.

### Internal procedure
- Rows: `life` L_req <= L_nmh (when `L_req` is given), `static` s0_min <= s0 (`s0_min` 1).
- kappa > 4 is taken as 4 (warning).
- Other warnings: f0 F_a / C0 outside the table, F_a > 0.5 C0 (deep groove), P > 0.5 C, a1 above 99 % or a_ISO other than 1.

| Bearing | Refused |
|---|---|
| Deep groove; angular contact 15 deg | F_a without f0 |
| Angular contact | no alpha |
| Tapered roller, single | no e or Y |
| Spherical roller, self-aligning, tapered pair | no e |
| Cylindrical roller | F_a without e and Y |
| Thrust ball | a radial force |
| Spherical roller thrust | F_r > 0.55 F_a |
| `roller` (own X, Y) | no X0 or Y0 |
| All | no load; a reliability outside table 12; C_u without e_C or kappa (or nu, d_m, n); kappa < 0.1 (a_ISO not defined) |

Not included:
- variable load and speed spectra, operating clearance, the temperature factor;
- the induced axial forces of a pair of single bearings (angular contact, tapered roller): work out F_a on each bearing first;
- the table of e_C: e_C is an input.

### Checks
Self-check: P back from the life, C / L10^(1/p) = P (1e-9).

### Validation
By hand, with the refusals, `test_analytic_rolling_bearing.py`:
- 6309 (C = 55.3 kN, C0 = 31.5 kN), F_r = 10 kN, 3000 1/min: L10 = 5.53^3 = 169.1 * 10^6 rev, L10h = 939.5 h, s0 = 3.15.
- Table 3: the row f0 F_a / C0 = 1.03 (e = 0.28, Y = 1.55, X = 0.56) with P and P0; halfway between 1.03 and 1.38
  e = 0.29, Y = 1.50.
- a1 = 0.25 at 99 % and L_nmh = a1 a_ISO L10h.
- a_ISO of ball and roller bearings: continuous at kappa = 0.4 and 1 (1e-3), the cap 50, rising with kappa and e_C C_u / P.
- Every `type`: angular contact 15 deg (single, and pair with i = 2), 25 deg, 40 deg (single and pair); spherical roller 22220 E
  with e = 0.26 (Y1 = 2.6 as in the SKF table); thrust roller 293 and 294; a_ISO of the thrust bearings with 3 P and 2.5 P.

`test_analytic_verification.py`: table 3 (deep groove) and table 12 equal the text of ISO 281:2007. Published examples:

| Source | Bearing and load | Printed; FEAB when different |
|---|---|---|
| [4] examples 2, 3 | 6308, F_r 3500 N, F_a 1000 N, 800 1/min, nu 20 mm^2/s, D_pw 65 mm, e_C 0.5, C_u 1850 N, 96 % | f0 F_a / C0 0.550, e 0.24, Y 1.82, nu1 21.7, kappa 0.92, e_C C_u / P 0.24, a_ISO 7.7 (7.67) |
| [4], the same | the life; the example multiplies rounded values | P 3780 N (3783), L10h 50 900 h (50 740), L4m 216 000 h (213 900) |
| [6] | 6206, C0 10.85 kN, F_r 4 kN, F_a 1.5 kN | 0.6 F_r + 0.5 F_a = 3.15 kN < F_r, so P0 4 kN, s0 2.7 |
| [6] | the same, F_r 9 kN | s0 1.2 |
| [3] example 5 | spherical roller 24026, C0 815 kN, P0 500 kN | s0 1.63 |
| [7] example C.3 | pair 7312 BECBP back-to-back, 40 deg, F_r 1.45 kN, F_a 11.5 kN, 3000 1/min | P = 0.57 F_r + 0.93 F_a = 11.52 kN, L10h 17 400 h |
| [4] applied example 4 | tapered roller 30209 JR, e 0.40, Y 1.48, F_r 6800 N, F_a 3225 N | P 7493 N, L10 3140 * 10^6 rev |
| [8] example 4 | 32908XU, Y 2.07, e 0.29, F_r 4.18 kN, F_a 1.45 kN | P 4.67 kN |
| [9] example 4 | spherical roller 23126CE4, F_r 45 kN, F_a 8 kN (below e), Y 2.4 | P 64 200 N |

The line X0, Y0 for F_a / F_r > 0.8 is that of [5]. No catalogue example prints P0 under F_r + F_a: P0 of the types is checked
by hand against the ISO 76 factors.

### Sources
1. ISO 281:2007 Rolling bearings - Dynamic load ratings and rating life. ISO, Geneva. (table 3, table 12, the a_ISO
   equations (31)-(36) and nu1 (28), (29) compared with the text; reproduced by [4]; nu1 also in the NTN catalogue)
2. ISO 76:2006 Rolling bearings - Static load ratings. (the 2006 text not read; X0, Y0 of the types read in the previews
   of ISO 76:1987 table 2 and ISO 76:1978 tables 1, 2 on standards.iteh.ai, P0 >= F_r after [5])
3. SKF: General Catalogue 5000 E (2003), example 5 (pp. 80-81, static safety); SKF Rolling bearings catalogue,
   section "Selecting bearing size" (6309 data; not re-checked).
4. JTEKT (Koyo): Bearing knowledge 5-7, life calculation examples 2 and 3 (jtekt.co.jp, read 4. 12. 2026).
5. Static equivalent load tables (read 4. 12. 2026):
   - SKF Rolling bearings PUB BU/P1 17000/1 EN (2018), pp. 105-106, 254, 398-400: deep groove P0 = 0.6 F_r + 0.5 F_a,
     P0 < F_r -> P0 = F_r; angular contact 0.5 F_r + Y0 F_a; s0 tables 7, 8;
   - NSK CAT. E728, table 2 (X0, Y0 by bearing type and contact angle);
   - NTN CAT. 2203/E, A-41 and the deep-groove table header;
   - Schaeffler TPI 165, p. 8 (P0 = F0r for F0a / F0r <= 0.8);
   - JTEKT Bearing knowledge 5-5 (eq. 5-40, 5-41).
6. FULI Bearings: Static vs dynamic load rating (fuli-bearings.com blog, read 4. 12. 2026), the 6206 example (a bearing
   seller's page, no manufacturer example combining F_r and F_a was found).
7. SKF Rolling bearings PUB BU/P1 17000 EN (2018), read 4. 12. 2026:
   - angular contact p. 398-400 (table 10), tapered p. 680, cylindrical p. 509, self-aligning ball p. 445, spherical p. 784;
   - thrust ball p. 469, spherical roller thrust p. 917, example C.3 pp. 228-230.

   ISO 281:2007 tables 3, 8, 11 and equations (37)-(42) read in a copy of the standard.
8. NTN CAT. 2203/E, Bearing load calculation, p. A-44, example 4 (ntnglobal.com, read 4. 12. 2026).
9. NSK CAT. E1103, pp. A054-A055, examples 4 and 5 (read 4. 12. 2026).
