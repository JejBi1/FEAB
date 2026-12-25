# Calculators of machine parts (feab-machine)

Optional FEAB module: thirteen analytic calculators of machine design. One entry per calculator kind; the form of the result, the
self-checks and the calculators of FEAB itself (sections, beams, columns, plates, bolts, welds, frequencies, damping):
[analytic calculators](../../../docs/methods/en/analytic_members.md).

## press_fit

### Purpose
A cylindrical interference fit of a shaft (solid or hollow) in a hub of the same length. The calculator gives the contact
pressure, its change with temperature and speed, the transmissible axial force and torque, the shaft and hub stresses, the
joining temperature of a shrink fit and the speed at which rotation releases the fit. The method follows the style of DIN 7190-1 [1].

### Method
- Contact pressure from Lame, plane stress, open ends [1, 2]:
  p = U_eff / (D_F [((1 + Q_a^2) / (1 - Q_a^2) + nu_a) / E_a + ((1 + Q_i^2) / (1 - Q_i^2) - nu_i) / E_i]), Q_a = D_F / D_a, Q_i = D_i / D_F.
- Effective diametral interference U_eff = U - 0.8 (Rz_shaft + Rz_hub) + D_F (alpha_i dT_i - alpha_a dT_a) - 2 du_rot.
  - 0.8 (Rz_i + Rz_a) is the smoothing of the roughness [1].
  - dT = operating temperature - T_ref, per part.
  - du_rot = free radial growth of the rotating hub bore minus that of the shaft surface (the Lame solution with the body force rho omega^2 r).
- Transmissible force F = mu p_min pi D_F L, torque T = F D_F / 2. Row "slip": sqrt(F_ax^2 + (2 T / D_F)^2) <= F.
- Press-in force F_press_in_max = mu_press p_max pi D_F L (mu_press, default mu).
- Hub at the bore: sigma_t = p (1 + Q_a^2) / (1 - Q_a^2), sigma_r = -p. Hollow shaft at the bore: sigma_t = -2 p / (1 - Q_i^2).
  Solid shaft: sigma_r = sigma_t = -p.
- Joining temperature of the hub: T = T_ref + (U_max + s) / (alpha_a D_F), s = joining clearance (default 0.001 D_F) [1].
- Loss speed: the speed at which du_rot = U_eff / 2.

### Why this option
Lame with plane stress is the basis of DIN 7190-1 and of the usual textbook method. It needs no FE model and gives the
pressure range for the tolerance range at once.

### Internal procedure
- Four states: assembly (T_ref, no speed) and operation (operating temperatures and speed), each with U_min and U_max.
- p_min = the smallest pressure of the U_min states; it gives the slip resistance. The largest pressure gives the stress rows.
- `Re` of the shaft or the hub adds a von Mises row.
- Warnings: a loose fit in operation; L / D_F > 1.5 (the pressure is not uniform); rotation (the rotation stresses are not added).
- The pressure peaks at the hub ends are not included.

### Checks
Self-check:
- The Lame radial displacements of hub and shaft under the computed p close the radial gap U_eff / 2 (1e-10). This uses the
  Lame cylinder (`vessels.cylinder`), not the pressure formula.
- Equal materials, solid shaft: p = E U_eff (1 - Q_a^2) / (2 D_F) (1e-12).
- Equal alpha and equal temperature: the thermal change is zero.

### Validation
`modules/feab-machine/tests/test_analytic_vessels.py`:
- Steel shaft and hub, D_F = 50, D_a = 100, U = 0.05 mm: p = 78.75 MPa, hub bore sigma_t = 131.25 MPa, torque by hand (1e-12).
- Aluminium hub on a steel shaft, both at 80 degC: dU = D_F (alpha_s - alpha_h) dT = -0.033 mm (1e-12).
- Smoothing 0.8 (4 + 6) um and the joining temperature by hand (1e-12).
- At its own loss speed the press_fit operating pressure is zero (1e-9); hollow shaft bore stress by hand (1e-12).

### Sources
1. DIN 7190-1:2017 Pressverbände - Teil 1: Berechnungsgrundlagen und Gestaltungsregeln für zylindrische Pressverbände
   (interference fits, calculation and design rules). (not verified: the title, the smoothing factor 0.8 and the joining
   clearance 0.001 D_F)
2. S. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, New York, 1970. Thick-walled cylinder.
   (chapter not read; the Lame formulas are confirmed in [3])
3. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968 (checked 29. 11. 2026): p. 459, example 12 (equal
   materials, solid pin: p = E delta / (2 a) (1 - a^2 / b^2), the self-check formula of FEAB); p. 569 (F = pi d f l p,
   M_k = 0.5 pi d^2 l p f); p. 570 (interference of a solid and a hollow pin with C_1 = (1 + Q_a^2) / (1 - Q_a^2) and
   C_2 = (1 + Q_i^2) / (1 - Q_i^2): the FEAB pressure formula); p. 573 (joining temperature
   t_n = t_o + (Delta d_max + v) / (alpha_n d), the FEAB formula). The book uses other values for two inputs:
   - roughness loss 1.2 (k_1 R_a1 + k_2 R_a2) with the arithmetic mean roughness R_a (FEAB: 0.8 (R_z,shaft + R_z,hub));
   - joining clearance v >= (0.006 to 0.012) sqrt(d) with d and v in cm (FEAB default 0.001 D_F; at D_F = 50 mm the book
     gives 0.13 to 0.27 mm, FEAB 0.05 mm). For the book method give `joining_clearance`.

## helical_spring

### Purpose
Cylindrical helical springs of round wire (compression, extension, torsion) and disc springs. Helical: rate, stresses with
the stress correction factor, solid length, buckling of a compression spring, mass and surge frequency. Torsion spring:
angular rate and bending stress. Disc spring: force, stiffness, the flat force and the stresses at the points OM and I-IV.

### Method
- Helical compression and extension spring, w = D / d [1, 2]:
  - rate R = G d^4 / (8 D^3 n), F = F0 + R s (extension spring with an initial tension F0);
  - tau = 8 F D / (pi d^3), tau_k = k tau, k = (w + 0.5) / (w - 0.75) (Bergstraesser). The Wahl factor
    (4w - 1) / (4w - 4) + 0.615 / w is shown for comparison;
  - solid length L_c = n_t d (n_t = n + 2 by default);
  - buckling deflection [1]: s_K = L0 0.5 / (1 - G/E) [1 - sqrt(1 - (1 - G/E) / (0.5 + G/E) (pi D / (nu L0))^2)],
    nu = seating coefficient (0.5 both ends fixed, 0.7, 1 both ends guided and free to turn, 2 one end free); a negative
    radicand = no buckling;
  - surge frequency (both ends fixed) f_e = d / (2 pi n D^2) sqrt(G / (2 rho)) = (1/2) sqrt(R / m).
- Torsion spring [3]: R_M = E d^4 / (64 D n) per radian, sigma = 32 M / (pi d^3), sigma_q = q sigma,
  q = (w + 0.07) / (w - 0.75).
- Disc spring, Almen-Laszlo [4, 5], delta = De / Di:
  - K1 = (1/pi) ((delta - 1) / delta)^2 / ((delta + 1) / (delta - 1) - 2 / ln delta),
    K2 = (6/pi) ((delta - 1) / ln delta - 1) / ln delta, K3 = (3/pi) (delta - 1) / ln delta;
  - F = 4 E / (1 - mu^2) t^4 / (K1 De^2) (s/t) [(h0/t - s/t)(h0/t - s/(2t)) + 1];
  - stresses at OM, I, II, III, IV (negative = compression) by the standard formulas with K1, K2, K3.

### Why this option
These are the standard closed formulas of spring design (EN 13906 and the disc-spring standard). They need only the
dimensions and the elastic constants and give the same numbers as the spring manufacturers' tables.

### Internal procedure
- `type` selects the spring. Give `s` or `F` (disc: `s` or `F`; for a force, F(s) is sampled on 0..h0 (400
  intervals). A force above the largest sampled force is refused. The first crossing (loading from s = 0) is found by
  bisection; other deflections with the same force are listed in `s_other_roots` and in a warning). Default material: spring steel G = 81.5 GPa, E = 206 GPa, rho = 7.85e-9 t/mm^3.
- Compression spring with `L0`: deflection to solid length s_c, force, uncorrected stress tau_c (static check of
  EN 13906-1) and corrected stress tau_kc = k tau_c at solid length, s_K and the
  buckling state. A deflection above s_K gives a warning.
- Warnings: index w outside 4-20, disc s > 0.75 h0, h0/t > sqrt(2) (falling characteristic), De/Di outside 1.5-3.5.
- Not included: material limits (permissible stress, fatigue diagrams), hooks of extension springs, legs of torsion
  springs, friction in disc stacks, contact flats (K4 = 1).

### Checks
Self-check:
- Helical: rate from the torsion strain energy of the wire 4 G Ip / (pi D^3 n) (1e-12); the stress from the deflection
  G d s / (pi n D^2) equals 8 F D / (pi d^3) (1e-12); f_e = (1/2) sqrt(R / m) (1e-12).
- Torsion spring: rate from the bending strain energy E I / (pi D n) (1e-12).
- Disc: F(h0) = 4 E t^3 h0 / ((1 - mu^2) K1 De^2) (1e-12); analytic stiffness against a central difference (1e-6).

### Validation
`modules/feab-machine/tests/test_analytic_springs.py`:
- d = 4, D = 32, n = 8, G = 78.5 GPa: R by hand; f_e against the steel shortcut 3.56e5 d / (n D^2) of [1] (computed
  177.06 / reference 177.0 Hz, 0.03 %).
- Buckling limit L0 / D = 5.16 (steel, both ends fixed): stable 1 % below, s_K > 0 1 % above.
- Disc springs De 40 / Di 20.4 mm against the table of CSN 02 6060 in [5, p. 637] (E = 210 GPa):
  t = 2.0, h0 = 1.1: F(h0) 7399 N, F(0.75 h0) 5812 N, sigma_III 1678 MPa - computed 7399 / 5812 / 1678 (below 0.05 %);
  t = 2.2, h0 = 0.9: 8058 / 6201 / 1420 - computed 8058 / 6201 / 1420; t = 1.0, h0 = 1.4: 1177 / 1153 / 1454 - computed
  1177 / 1153 / 1454.
- Torsion and extension spring by hand.

### Sources
1. EN 13906-1:2013 Cylindrical helical springs made from round wire and bar - Calculation and design - Part 1: Compression
   springs. CEN, Brussels, 2013. (standard not read; its equations (4) to (9), (12), (15) and (20) are confirmed in the
   selection of [5], pp. 623-624: R = G d^4 / (8 D^3 n), tau = 8 D F / (pi d^3) = G d s / (pi n D^2), tau_k = k tau,
   n_t = n + 2, L_c <= n_t d, f_e = 3560 d / (n D^2) sqrt(G / rho) with G in N/mm^2 and rho in kg/dm^3, which is the FEAB
   formula in other units)
2. EN 13906-2:2013 Part 2: Extension springs. CEN, 2013. (not verified)
3. EN 13906-3:2014 Part 3: Torsion springs. CEN, 2014. (not verified)
4. EN 16983:2016 Disc springs - Calculation. CEN, 2016 (Almen-Laszlo formulas, same as DIN 2092). (standard not read;
   the FEAB results agree with the table of [5], p. 637)
5. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8. Pages 620-639 (helical springs after
   CSN EN 13906-1, -2; disc springs after CSN 02 6060, table on p. 637).
6. J. O. Almen, A. László: The uniform-section disk spring. Transactions of the ASME 58 (1936), 305-314.
7. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, pp. 979-980: y = 8 D^3 n F / (d^4 G) and tau = 8 phi D F /
   (pi d^3) with the Wahl factor phi = (D/d - 0.25) / (D/d - 1) + 0.615 / (D/d); p. 190, eq. (137): k = d^4 G / (8 i D^3).
   FEAB uses the Bergsträsser factor of EN 13906-1 and shows the Wahl factor for comparison (checked 29. 11. 2026).

## bonded_lap

### Purpose
Shear stress in the adhesive of a single or double lap joint (peak against the mean F / (b L)), and for the single lap the
bending moment at the overlap end and an estimate of the peel stress.

### Method
- Volkersen shear lag, one bond line, force P per width [1, 3]: tau'' = lambda^2 tau,
  lambda^2 = (G_a / t_a) (1 / (E1 t1) + 1 / (E2 t2)), with tau'(0) = -(G_a / t_a) P / (E1 t1) and
  tau'(L) = (G_a / t_a) P / (E2 t2) (force P enters adherend 1 at x = 0 and leaves adherend 2 at x = L).
  Equal adherends: tau_max / tau_avg = (lambda L / 2) coth(lambda L / 2).
- Double lap: each of the two bond lines carries F / 2 between an outer adherend and half of the inner adherend.
- Goland-Reissner moment factor (single lap, equal adherends) [2]: k = cosh(u c) / (cosh(u c) + 2 sqrt(2) sinh(u c)),
  u = (1/t) sqrt(3 (1 - nu^2) sigma / (2E)), sigma = P / t, c = L / 2; end moment M0 = k P t / 2.
- Peel estimate (FEAB derivation): the two adherends are plates on the elastic adhesive (modulus E_a / t_a) loaded by the
  opposite end moments M0, long overlap: sigma_peel = 2 beta^2 M0, beta^4 = E_a / (2 D t_a), D = E t^3 / (12 (1 - nu^2)).
  This value is not verified against Goland-Reissner; use it as an upper estimate (a warning says so).
- tau(x) uses the exponential form A exp(-lambda x) + B exp(-lambda (L - x)). It does not overflow for a long overlap
  (lambda L of several hundred).

### Why this option
Volkersen's model gives the shear peak at the overlap ends in closed form and shows the effect of the overlap length and of
the adherend stiffness. The Goland-Reissner factor gives the eccentricity moment of a single lap. The peel stress of the
full Goland-Reissner solution was not available in a checked form; FEAB gives an estimate of the same order from the end
moment only and says so.

### Internal procedure
- `joint` = single or double. Adherend 2 takes the values of adherend 1 when empty. Double lap: `t2` = full thickness of
  the inner adherend.
- `Ea` empty = 2 (1 + 0.4) G_a.
- The distribution tau(x) is given at `points` positions.
- Not included: adherend bending in the shear (Goland-Reissner shear), the end shear force term of the peel, adhesive
  plasticity, the spew fillet, thermal mismatch.

### Checks
Self-check:
- Integral of tau over the overlap equals P (closed form of the exponential solution, 1e-10).
- tau_avg <= tau_max.
- Equal adherends: tau_max / tau_avg = (lambda L/2) coth(lambda L/2) (1e-10).
- Goland-Reissner k between 1 / (1 + 2 sqrt 2) and 1.

### Validation
`modules/feab-machine/tests/test_analytic_bonded.py`:
- Aluminium 1.6 mm, G_a = 1000 MPa, t_a = 0.2 mm, L = 12.5 mm, 5 kN on 25 mm: tau_avg = 16 MPa, tau_max = 31.34 MPa
  = 1.959 tau_avg by the coth formula (1e-12).
- Rigid adherends (E = 1e13 MPa): tau_max = F / (b L) (1e-4).
- Unequal adherends: the peak is at the end of the softer adherend; double lap with t_inner = 2 t_outer is balanced.
- Goland-Reissner k: 1 for a small load, 0.261 for a large load (1e-9).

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
A cantilever snap-fit hook of a plastic part: the root strain of the undercut deflection against the allowed strain,
the deflection force and the forces to mate and to release the hook.

### Method
- Allowed deflection of a rectangular arm (Bayer): constant section y = 2/3 eps L^2 / h; thickness tapering to h/2
  at the tip y = 1.09 eps L^2 / h. The calculator inverts it: eps = y h / (c L^2).
- Deflection force P = b h^2 E_s eps / (6 L), E_s = the secant modulus at that strain.
- Mating force W = P (mu + tan alpha) / (1 - mu tan alpha); the release force with the return angle (90 deg or
  mu tan alpha >= 1: self-locking).

### Why this option
The design formulas of the plastics industry; a quick sizing before a nonlinear FE check of the hook.

### Internal procedure
`feab_machine/elements.py`, `SnapFitCalc`; the allowed strain row when `eps_allow` is given.

### Checks
Self-check (constant section): P = 3 E I y / L^3 and eps = P L h / (2 E I) of beam theory to 1e-12.

### Validation
`modules/feab-machine/tests/test_analytic_machine.py::test_snap_fit_bayer`: strain, force and mating force by hand; the tapered hook strains
by the factor (2/3) / 1.09 less; a 90 deg return angle is self-locking; the utilization row.

### Sources
1. Bayer MaterialScience: Snap-Fit Joints for Plastics - A Design Guide. (not verified)

## friction

### Purpose
Coulomb friction of three machine cases: a weight on an inclined plane, a power screw, a belt on a pulley.

### Method
- Inclined plane: force along the plane F_up = G (sin a + mu cos a), F_down = G (mu cos a - sin a); self-locking when
  tan a <= mu.
- Power screw: T_raise = F d2 / 2 tan(phi + rho'), T_lower = F d2 / 2 tan(rho' - phi), phi = atan(lead / (pi d2)),
  rho' = atan(mu / cos(beta / 2)); efficiency tan phi / tan(phi + rho'); self-locking when phi <= rho'.
- Belt (Euler-Eytelwein): T1 / T2 = exp(mu' theta), mu' = mu / sin(gamma / 2) for a V-belt, F = T1 - T2.

### Why this option
Closed forms of the textbooks; the screw without the collar friction (for a bolt the VDI 2230 calculator has it).

### Internal procedure
`feab_machine/elements.py`, `FrictionCalc` (`case`).

### Checks
Self-checks: F_up = G sin(a + rho) / cos rho; efficiency = F lead / (2 pi T_raise); ln(T1 / T2) = mu' theta. Missing
fields of a case: error.

### Validation
`modules/feab-machine/tests/test_analytic_machine.py::test_friction_cases`: the three cases by hand (an M10 power screw, a flat and a V-belt).

### Sources
1. J. E. Shigley, C. R. Mischke: Mechanical Engineering Design. McGraw-Hill (power screws, belts).
2. H. Wittel et al.: Roloff/Matek Maschinenelemente. Springer Vieweg (screw friction angle rho').

## key_spline

### Purpose
A shaft-hub connection that transmits a torque by form: a parallel key, an involute spline or a straight-sided spline.
The calculator gives the bearing pressure on the shaft side and on the hub side, the key shear stress, the allowable
values and the required length.

### Method
- Peak torque T_max = K_A T.
- Parallel key, DIN 6892 method C [2]: p = 2 T_max K_lambda / (d h' l_tr n phi).
  - h' = t1 on the shaft side. On the hub side h' = min(h - t1, t2); for DIN 6885-1 keys t1 + t2 > h, so this is h - t1.
  - l_tr = l - b (form A), l - b/2 (form C), l (form B), and at most the hub length L_hub.
  - phi = 1 for one key, 0.75 for two keys at 180 deg.
  - Key shear tau = 2 T_max K_lambda / (d b l_tr n phi).
  - Key sizes b x h, t1, t2 come from DIN 6885-1 [1] by d (26 rows, d over 6 up to 500 mm) unless given.
- Involute spline, DIN 5480 [3], Roloff/Matek [5] Gl. (12.2): p = 2 T_max / (d_m h' L z phi), phi = 0.75 (75 % of the
  teeth bear; `phi` can be given, e.g. 0.5 that some Czech texts use for involute and fine splines).
  - d_m = the pitch diameter m z; h' = 0.5 (d_a1 - (d_a2 + 0.16 m)) with the tip diameters of DIN 5480 d_a1 = d_B - 0.2 m
    (shaft) and d_a2 = d_B - 2 m (hub), that is h' = 0.82 m (0.16 m for the tip chamfers).
  - Before 4. 12. 2026 FEAB used d_m = d_B - 1.1 m and h' = 0.9 m (no chamfer): about 10 % lower pressures.
- Straight-sided spline, ISO 14 / DIN 5462 [4], Roloff/Matek [5] Gl. (12.2): the same formula with d_m = (D + d) / 2 and
  h' = (D - d) / 2 - 2 g (the book: ~ 0.4 (D - d)).
- Both spline types accept a given d_m and h'.
- Allowable pressure p_zul = f_S Re / S_F, or a given p_allow.
  - Key: Re = min(Re_shaft, Re_key) on the shaft side and min(Re_hub, Re_key) on the hub side.
  - Spline: Re of the shaft and Re of the hub.
  - Allowable key shear: Re_key / (sqrt 3 S_F).
- Required length: the bearing length times the largest utilization; for a key, plus the rounded ends.

### Why this option
The mean bearing pressure is the design check of DIN 6892 and of the textbooks. It needs only the dimensions. The
non-uniform load along a long key enters through K_lambda.

### Internal procedure
- Code: `feab_machine/mech_joints.py`, `KeySplineCalc`. The table `KEYS` holds DIN 6885-1.
- Check rows: p_shaft, p_hub and, for a key, tau_key.
- Warnings:
  - a key with l > 1.3 d (the load along the key is uneven);
  - a spline with L > 1.5 d_m.
- Chamfers of the key and the groove are neglected.

### Checks
Self-check:
- p h' l_tr d n phi / (2 T_max K_lambda) = 1 (1e-12).
- At the reported required length, the largest utilization is exactly 1 (1e-12).
- Spline: p d_m h' L z phi / (2 T_max) = 1.

### Validation
`modules/feab-machine/tests/test_analytic_mech_joints.py`. The values are recomputed by hand with the formulas of the sources and
compared with the printed examples of [7] and [8].
- DIN 6885-1 rows for d = 30, 30.01 and 45; d = 600 is refused.
- d = 45, l = 56 form A, T = 500 N m:
  - l_tr = 42;
  - p_shaft = F_t / (5.5 x 42), p_hub = F_t / (3.5 x 42), tau = F_t / (14 x 42);
  - the allowables 295, 250 and 295 / sqrt 3 MPa;
  - the required length.
- Two keys of form B with K_A = 1.5.
- ISO 14 8 x 36 x 40 with g = 0.3 and DIN 5480 W 45 x 2 x 21 by hand (d_m = 42, h' = 1.64).
- Refusals: missing d or module, l_tr <= 0, t1 >= h, three keys.

`modules/feab-machine/tests/test_analytic_verification.py`:
- The whole DIN 6885-1 table against the published table [6] (26 rows, b, h, t1, t2).
- The worked example of [7]: d = 40 mm, T = 500 N m, key 12 x 8 x 80 form A, l_tr = 68 mm: p_shaft = 73.5 MPa (h' = t1),
  p_hub = 122.5 MPa (h' = h - t1), p_zul,hub = 0.9 R_e = 238.5 MPa (f_S = 0.9).
- DIN 5480 table TB 12-4b of [5] (W 20 x 1.25 x 14, 45 x 2 x 21, 55 x 3 x 17, 90 x 5 x 16): d = m z, d_a1 = d_B - 0.2 m,
  d_a2 = d_B - 2 m, and the d_m, h' of the calculator from them.
- Exercise 12.3 of [8] (spline DIN ISO 14 - 6 x 26 x 30, 12 kW at 1600 1/min, K_A = 2, d_m = 28, h' = 1.6 mm,
  p_zul ~ 65 MPa): printed L ~ 22 mm; here L_req = 21.9 mm and p = 64.6 MPa at L = 22 mm (phi = 0.75).
- The fine serration of [9] (d = 42, h = 2 mm, z = 38, l = 75 mm, M_k = 2 992 000 N mm, share 0.5): p = 49.99 MPa.

### Sources
1. DIN 6885-1:1968 Mitnehmerverbindungen ohne Anzug; Paßfedern, Nuten, hohe Form. (table checked against [6])
2. DIN 6892:2012-08 Mitnehmerverbindungen ohne Anzug - Passfedern - Berechnung und Gestaltung. Replaced by DIN 6892:2025-10.
   (standard not read: method C with h' = t1 in the shaft and h - t1 in the hub after [7] and de.wikipedia "Passfeder";
   f_S of the standard (eAssistant handbook, table B.1: key 1.1-1.4, shaft 1.3-1.7, hub of steel 1.5, of grey iron 2.0)
   is not applied by default, f_S = 1 is conservative.) A course exercise sheet ("WNV Aufgaben 1", Bildungsportal
   Sachsen) gives the same formula with K_lambda = 1 and phi = 0.75 for two keys.
3. DIN 5480-1:2006 Passverzahnungen mit Evolventenflanken und Bezugsdurchmesser. (standard not read; the tip diameters
   from table TB 12-4b of [5])
4. ISO 14:1982 Straight-sided splines for cylindrical shafts with internal centering. (standard not read; the formula
   after [5])
5. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21st edition, Springer Vieweg 2013 (read 4. 12. 2026), 12.2.2 (Gl. 12.2, splines), table TB 12-4b (DIN 5480 extract).
6. fasten.it: DIN 6885-1 (1968), table of the key and groove dimensions (read 4. 12. 2026); rows 10 ... 110 mm also on
   dswerk.de.
7. maschinenbaurechner.de: Passfeder DIN 6892, worked example (read 4. 12. 2026).
8. Roloff/Matek Maschinenelemente Aufgabensammlung, 12th ed. Vieweg 2003 (p. 222) and 15th ed. Vieweg+Teubner 2010,
   exercise 12.3 (results read 4. 12. 2026).
9. VUT Brno, bachelor thesis "Pásové vozidlo pro dopravu nákladu" (2024), section 5.2, pp. 48-49 (vut.cz).
The spline formulas and the DIN 5480 tip diameters are checked against the text and table of [5], the pressure against
[8] (straight-sided) and [9]; no printed DIN 5480 involute example (h' = 0.82 m) was found (Roloff/Matek, Decker,
Haberhauer, Niemann, KISSsoft and eAssistant material searched; the eAssistant handbook, chapter 18, lists the inputs of
a DIN ISO 14 example after Niemann but no results).

## pin

### Purpose
Pin joints of machine design:
- a clevis pin in a fork and an eye;
- a pin in single shear between two plates;
- a radial pin through a shaft and a hub under torque;
- a longitudinal pin in the joint line of a shaft and a hub.

The calculator gives the shear, bearing and bending stresses against the allowable stresses.

### Method
All formulas follow Roloff/Matek [1]. F_max = K_A F and T_max = K_A T.
- Clevis (double shear):
  - peak shear at the neutral axis tau_max = 4/3 F / (2 A) (Roloff/Matek Gl. 9.3; the mean F / (2 A) before
    4. 12. 2026);
  - bearing p_S = F / (d t_S) in the eye and p_G = F / (2 d t_G) in the fork;
  - bending sigma_b = M / (pi d^3 / 32), with M = F (t_S + 2 t_G) / 8 for a loose pin, F t_S / 8 for a pin fitted
    tight in the fork, and F t_G / 4 for a pin fitted tight in the eye.
- Single shear: tau_max = 4/3 F / A, p_i = F / (d t_i). The pin bending is not checked; the plates tilt.
- Radial pin:
  - two shear planes, each carrying T / D, so tau = T / (D A);
  - in the shaft the pressure grows linearly from the axis: p_W = 6 T / (d D^2);
  - in the hub the pressure is uniform: p_N = 4 T / (d (D_N^2 - D^2)).
- Longitudinal pin: F = 2 T / D, tau = F / (d l), p = F / (l d / 2).
- Allowable stresses are given, or estimated from Rm with FEAB factors:
  - tau_zul and sigma_b,zul from Rm of the pin: 0.2 and 0.3 (static), 0.15 and 0.2 (pulsating), 0.1 and 0.15 (alternating)
    as in [1] (to Gl. 9.1 and 9.3);
  - p_zul from the weaker of the pin and the part Rm_part: 0.35, 0.25 (as in [1]) or 0.15 Rm (alternating: FEAB);
  - the factors 0.7 (p) and 0.8 (tau) of [1] for grooved pins are not applied: give the allowables.
- sigma_b uses W = pi d^3 / 32 ([1] uses 0.1 d^3, 1.8 % lower stress).

### Why this option
These are the nominal-stress checks of the machine element books. They are used to size pins before any detailed analysis.

### Internal procedure
- Code: `feab_machine/mech_joints.py`, `PinCalc`.
- Check rows: tau, sigma_b (clevis only) and one bearing row per part.
- Warnings for a radial pin:
  - d / D outside 0.2 ... 0.3;
  - the cross hole is a notch in the shaft, which is not checked here.
- Without Rm, all three allowables must be given.

### Checks
Self-check:
- Clevis: the mid-span moment of the loose pin, integrated from the distributed loads (eye F / t_S, forks F / (2 t_G)),
  equals F (t_S + 2 t_G) / 8 (1e-12).
- Radial pin: the torque of the triangular shaft pressure (midpoint rule, 2000 strips) equals T (1e-6). The torque of the
  uniform hub pressure equals T (1e-12).
- Single shear and longitudinal pin: tau A = F (1e-12).

### Validation
`modules/feab-machine/tests/test_analytic_mech_joints.py`. The values are recomputed by hand with the formulas of [1].
- Clevis d = 20, F = 20 kN, t_S = 25, t_G = 12:
  - M = 122.5 N m, sigma_b, tau, p_S = 40 MPa, p_G;
  - the estimated allowables 120, 180 and 210 MPa at Rm = 600;
  - the fixed-fork and fixed-eye moments.
- Single shear: bearing and shear.
- Radial pin d = 8 through D = 32 in a hub of D_N = 50: tau, p_W, p_N, and p_zul from Rm_part.
- Longitudinal pin: tau, p = 2 tau, and the pulsating allowable.
- Refusals: missing thicknesses, D_N <= D, neither Rm nor all three allowables.

`modules/feab-machine/tests/test_analytic_verification.py`, the examples 9.1 to 9.4 of [1]:
- 9.1, pin fitted in the rod: F = 9 kN, K_A = 1.8, d = 16, fork bearing over 6.5 mm: tau_max = 54 MPa, p = 78 MPa, the
  allowables 60, 80 and 90 MPa (pulsating, Rm 400 / 360).
- 9.2, loose pin: F = 32 kN, K_A = 1.1, t_S = 50, t_G = 20, d = 40: M_b = 3.6e5 N mm, p = 18 MPa, sigma_b = 62 MPa with
  the 0.1 d^3 of the book (63.0 MPa here).
- 9.3, cross pin d = 5 in a shaft of 20 and a hub of 40 mm, T = 18 N m: p_N = 12, p_W = 54, tau = 46 MPa.
- 9.4, longitudinal pins d = 16, D = 210, l = 29, T = 1060 N m on two pins, K_A = 1.3: p = 28 MPa.

### Sources
1. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21st edition, Springer Vieweg 2013 (read 4. 12. 2026), 9.2 to 9.6 (Gl. 9.1 to 9.4, 9.15 to 9.17, examples 9.1 to 9.4, pp. 301-306).
2. The alternating bearing factor 0.15 Rm is a FEAB estimate. Give the allowables of your own standard for design.

## rivet

### Purpose
A riveted joint under a force along the joint:
- a lap joint, with one shear plane;
- a butt joint with two cover plates, with two shear planes.

The calculator checks rivet shear, bearing on the plate, the net section and the end and edge distances. Steel joints with
hot-driven rivets follow EN 1993-1-8:2005. Aluminium and sheet metal use allowable stresses. Blind rivets use the shear and
tension capacities from their maker.

### Method
Common to both methods:
- F_v,Ed = F / (n m), where m = 1 (lap) or 2 (butt), and n is the number of rivets on one side of the joint.
- F_b,Ed = F / n.
- Bearing thickness t = min(t1, t2) for a lap joint and min(t1, 2 t2) for a butt joint.
- A_net = (b - n / rows d0) t.

EN 1993-1-8 [1]:
- Table 3.4:
  - F_v,Rd = 0.6 f_ur A0 / gamma_M2, with A0 = pi d0^2 / 4;
  - F_t,Rd = 0.6 f_ur A0 / gamma_M2;
  - F_b,Rd = k1 alpha_b fu d0 t / gamma_M2, using the driven diameter d0. alpha_b and k1 are the smallest of the end and
    inner, and of the edge and inner rivets (`bolt_en1993.bearing_resistance`);
  - combined shear and tension: F_v / F_v,Rd + F_t / (1.4 F_t,Rd) <= 1.
- Clause 3.8: beta_Lf = 1 - (L_j - 15 d0) / (200 d0), kept within 0.75 ... 1, with L_j = (rows - 1) p1.
- Clause 6.2.3: net section 0.9 A_net fu / gamma_M2 and gross section A fy / gamma_M0.
- Table 3.3: minimum distances e1, e2 >= 1.2 d0, p1 >= 2.2 d0 and p2 >= 2.4 d0 (rows with demand = the minimum). Distances
  above the maxima 4 t + 40 and min(14 t, 200) give a warning.

Allowable stresses:
- tau = F_v / A0 <= tau_zul, or F_v <= F_v,rivet for a blind rivet;
- p = F_b / (d0 t) <= p_zul;
- sigma = F / A_net <= sigma_zul;
- blind rivets in tension: F_v / F_v,zul + F_t / F_t,zul <= 1.

Joint resistance F_Rd = F / (the largest utilization of shear, bearing and section).

### Why this option
EN 1993-1-8 is the current design code for riveted steel joints, which are found in old structures and repairs. The
allowable-stress check covers light-metal and sheet-metal joints, where the maker's data govern.

### Internal procedure
- Code: `feab_machine/mech_joints.py`, `RivetCalc`. It reuses `bolt_en1993` for bearing and the interaction formula.
- n must be divisible by rows.
- The distance rows count only with EN 1993-1-8; with allowable stresses they are informative.
- Allowable stresses refuse solid rivets in tension.
- The bending of the plates from the eccentricity of a lap joint is not included.

### Checks
Self-check:
- n m F_v,Ed = F (1e-12).
- At F = F_Rd, the largest utilization is exactly 1 (1e-12).

### Validation
`modules/feab-machine/tests/test_analytic_mech_joints.py`. The values are recomputed by hand from the clauses of [1].
- Lap joint, 4 rivets in 2 rows, d0 = 17, t = 10, e1 = 40, e2 = 30, p1 = p2 = 60, f_ur = 400, fu = 360:
  - F_v,Rd = 43.58 kN;
  - F_b,Rd = 2.5 x 0.784 x 360 x 17 x 10 / 1.25 = 96.0 kN;
  - N_u,Rd = 0.9 x 860 x 360 / 1.25;
  - the p2 minimum 2.4 d0;
  - F_Rd = 4 F_v,Rd, because shear governs.
- Butt joint with 4 rows at p1 = 100 (L_j = 300 > 15 d0): beta_Lf and F_v,Ed = F / 8.
- Blind rivets with tension, with allowable stresses: the interaction, bearing and net section.
- Solid aluminium rivets: F_Rd from bearing.
- Refusals: n not divisible by rows, missing EN strengths, solid rivets in tension, no net width.

`modules/feab-machine/tests/test_analytic_verification.py`: example 7.1 of [3], two aluminium rivets d = 8.4 mm, R_m,rivet = 300, plates
R_m = 310, t = 6 mm, e1 = 18, e2 = 20, p = 25 mm, N_Ed = 16 kN, with the formulas of table 3.4: F_v,Rd = 7.92 kN < 8 kN
(7.98 kN with pi d^2 / 4 = 55.4 instead of the printed 55 mm^2), alpha_b = 0.71, k1 = 2.47 (the book takes p2 = 25 mm),
F_b,Rd = 21.92 kN (22.02 kN from the unrounded factors), N_u,Rd = 52.9 kN (A_net = 237 mm^2) within 1 %. No worked
example of a steel riveted joint to EN 1993-1-8 was found (the paper of Gent and Ianakiev, "Assessing riveted
connections to Eurocode 3", ICE Engineering History and Heritage 170 (2), 2017, could not be downloaded; searched again
4. 12. 2026: the VUT Brno notes BO002 give the formulas without numbers, the TU Wien dissertation of Kronfuß (2009)
compares rivet diameters only, exercise 7.4 of the Roloff/Matek Aufgabensammlung uses DIN 18800, not EN 1993-1-8).

### Sources
1. EN 1993-1-8:2005 Eurocode 3: Design of steel structures - Part 1-8: Design of joints. Table 3.3 (distances), table 3.4
   (rivets: 0.6 f_ur A0 / gamma_M2; bearing), 3.8 (long joints), 2.2 (gamma_M2 = 1.25). Clause 6.2.3 of EN 1993-1-1:2005
   (net section).
2. The allowable stresses of the allowable-stress method come from the user (e.g. EN 1999-1-1, or the rivet maker's data).
3. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21st edition, Springer Vieweg 2013 (read 4. 12. 2026), 7.9, example 7.1 (pp. 219-220). Table 3.4 (rivet rows, A0 = the hole area) also quoted in
   Stahlbau-Kalender 2015 (Ungermann, Schneider: DIN EN 1993-1-8, sample chapter, wiley-vch.de); f_ur = 400 MPa "as
   driven" for S235 rivets after 3.6.1 (15). Bearing: table 3.4 writes d (the fastener); FEAB uses the driven diameter
   d0 like [3].

## flange

### Purpose
A bolted flange joint with a gasket under internal pressure: are the bolts enough to seat the gasket and to keep it
tight in operation, and are the flange ring and its hub stressed within the allowables? An integral weld neck flange
with a tapered hub, a loose ring flange without a hub, or a loose flange with a hub.

### Method
ASME BPVC Section VIII Division 1, Mandatory Appendix 2 (the Taylor-Forge method):
- Gasket (2-5): b0 = N/2 (flat facing, sketches 1a/1b, or given), b = b0 for b0 <= 6 mm, else b = 0.5 sqrt(25.4 b0);
  G = the mean contact diameter (b0 <= 6 mm) or the contact OD - 2 b. Factors m, y from table 2-5.1 or given.
- Bolt loads: H = pi/4 G^2 P, H_p = 2 b pi G m P, W_m1 = H + H_p, W_m2 = pi b G y, A_m = max(W_m1 / S_b, W_m2 / S_a)
  <= A_b (root area of the bolts, ISO metric coarse thread); seating design load W = (A_m + A_b) S_a / 2.
- Moments (2-3, table 2-6): H_D = pi/4 B^2 P, H_G = W_m1 - H, H_T = H - H_D; integral R = (C - B)/2 - g1,
  h_D = R + g1/2, h_T = (R + g1 + h_G)/2; loose h_D = (C - B)/2, h_T = (h_D + h_G)/2; h_G = (C - G)/2;
  M_o = H_D h_D + H_T h_T + H_G h_G, M_o' = W h_G.
- Stresses (table 2-7.1), K = A/B: integral S_H = f M / (L g1^2 B), S_R = (1.33 t e + 1) M / (L t^2 B),
  S_T = Y M / (t^2 B) - Z S_R, e = F / h0, d = U h0 g0^2 / V, L = (t e + 1)/T + t^3/d, h0 = sqrt(B g0); loose with a
  hub the same formulas with e = F_L / h0, d = U h0 g0^2 / V_L and f = 1; loose ring S_T = Y M / (t^2 B). T, U, Y, Z by
  the equations of figure 2-7.1, F, V, f and F_L, V_L (figures 2-7.4, 2-7.5) by the closed forms of the code table [8]
  (not read from the charts): F_L, V_L are the integral equations with C36 = C37 = 0, F_L = -[C18 (1/2 + A/6) +
  C21 (1/4 + 11 A/84) + C24 (1/70 + A/105) - (1/40 + A/72)] / ((C/2.73)^(1/4) (1 + A)^3 / C),
  V_L = [1/4 - C24/5 - 3 C21/2 - C18] / ((2.73/C)^(1/4) (1 + A)^3).
- Checks per case (operating with S_fo, seating with S_fa): S_H <= 1.5 S_f, S_R <= S_f, S_T <= S_f,
  (S_H + S_R)/2 <= S_f, (S_H + S_T)/2 <= S_f; rigidity (2-14) J = 52.14 V M / (L E g0^2 K_I h0) <= 1 (K_I = 0.3),
  loose with a hub J = 52.14 V_L M / (L E g0^2 K_L h0) <= 1 (K_L = 0.2), loose ring J = 109.4 M / (E t^3 K_L ln K) <= 1 (K_L = 0.2); informative N_min = A_b S_a / (2 y pi G) <= N.

### Why this option
The ASME route is the most widely used closed-form flange check (also the basis of many national codes) and needs only
the drawing dimensions; EN 1591-1 needs gasket data (Q_min, Q_smax, E_G) that are rarely available.

### Internal procedure
`feab_machine/flange.py`, `FlangeCalc`; `k_factors(K)`, `fvf_integral(g1/g0, h/h0)`, `fv_loose(g1/g0, h/h0)`.

Internal pressure only (no external moment or axial force), flat or raised face; the option B1 = B + g1 for B < 20 g1 is
not used (conservative); the S_H limit min(1.5 S_f, 2.5 S_n) is taken as 1.5 S_f. Loose flanges with a hub use the lever arms of
loose flanges other than lap joints (h_T = (h_D + h_G)/2); a lap joint (h_T = h_G, the lap contact diameter in h_G) and the
shear in the lap (<= 0.8 S_n) are not covered. The edition 2025 moves Appendix 2 into VIII-2 4.16 with curve fits of
F_L, V_L (within -1.8 ... +3.8 % of the closed forms) and its own welded slip-on factors [6]; the closed forms of the
editions up to 2023 are used here.

### Checks
Self-check: H_D + H_T + H_G = W_m1; A_m S_b >= W_m1 and A_m S_a >= W_m2; the stresses back to the moment.

### Validation
`modules/feab-machine/tests/test_analytic_flange.py`: T, U, Y, Z against table 2-7.1 (K = 1.5 and 2.0); F, V, f of a straight hub
(g1/g0 = 1) against the chart values F = 0.908920, V = 0.550103, f = 1 and the trends of the charts; a weld neck flange
recomputed by hand (gasket width, loads, areas, moments, S_H, S_R, S_T, J); a loose ring flange with a custom gasket;
refusals of inconsistent geometry, a missing hub, an unknown bolt size and a custom gasket without m, y.

`modules/feab-machine/tests/test_analytic_verification.py`:
- The worked example of [4] (integral flange, A = 22, B = 16, C = 20.25, t = 1.75, g0 = g1 = 0.75, h = 0.375 in,
  16 bolts, m = 3, y = 10 000 psi, P = 100 psi): b0, b, G, H, H_p, W_m1, W_m2, A_m, W, H_D, H_G, the lever arms, M_o,
  the seating moment, h0, F, V, f, K, T, U, Y, Z, d, e, L, S_H, S_R, S_T and J of seating and operation within 0.1 %
  (the sheets use 0.785 and 3.14 for pi; H_T = H - H_D within 0.5 %).
- T, U, Y, Z and F, V, f of a tapered hub (g1/g0 = 2.689, h/h0 = 0.238: F 0.884, V 0.299, f 4.381) of the PV Elite
  report [5]; T, U, Y, Z at K = 1.2625 and F, V, f of the Appendix 2 chain at g1/g0 = 2, h/h0 = 0.4725 (0.8318, 0.2352,
  1.3239) of [6].
- The loose ring flange without hub of [7] (A = 14.75, B = 10.875, C = 13, t = 1.375 in, ring gasket OD 12.125, N = 0.5 in,
  m = 1, y = 200 psi, P = 201 psi, 8 bolts with 0.302 in^2, S_a = S_b = 25 000, S_fa = 20 000, S_fo = 18 600 psi):
  b0, b, G, H, H_p, W_m1 = 25 004 lb, W_m2, A_b, H_D, H_T, h_D, h_G, h_T, K and Y = 6.5293 (6.5290 from the unrounded
  K) within 0.01 %. The report carries W_m1 = 41 173 lb (not explained in it) into A_m and H_G; with the gasket factor
  that gives that W_m1 (m = 5.405, a stand-in) A_m, W, H_G, M_o = 35 807, M_o' = 34 915 in lb, S_T = 11 371 / 11 088 psi
  (operating / seating) and J = 0.93 / 0.85 agree within 0.01 % (J to the printed digits).
- Loose flange with a hub, the Taylor Forge problem reproduced in the CAEPIPE tutorial [9] (A = 40.375, B = 33.25,
  C = 38.25, t = 2.125, g0 = 0.875, g1 = 1.125, h = 2.5 in, 44 bolts of 1 in, gasket 35.75 / 34.25 in, m = 2.75,
  y = 3700 psi, P = 400 psi): S_H, S_R, S_T of operation (CAEPIPE 21 153, 11 110, 13 826 psi) and seating (14 623,
  7681, 9558 psi) within 0.15 % (here F_L = 1.668, V_L = 1.403), the textbook values (chart readings: 20 800, 11 100,
  13 800 / 14 400, 7660, 9500 psi) within 2.5 %; F_L = 2.128, V_L = 2.324 at g1/g0 = 24/14, h/h0 = 0.371 of [6].
`modules/feab-machine/tests/test_analytic_flange.py` also: F_L, V_L tend to F, V of a straight hub for a long hub (h/h0 = 3) and rise for a
short hub; the loose hub flange by hand (f = 1, loose lever arms, K_L = 0.2).

### Sources
1. ASME BPVC Section VIII Division 1 (2021), Mandatory Appendix 2, 2-3, 2-5, 2-7 (table 2-7.1, figure 2-7.1,
   table 2-7.6), 2-14; table 2-5.1 (gasket factors).
2. ASME BPVC Section VIII Division 2 (2021), 4.16, tables 4.16.4 and 4.16.5 (the same closed forms).
3. Moss, D. R., Basic, M.: Pressure Vessel Design Manual, 4th ed., Butterworth-Heinemann 2013, chapter 2 (flange
   design). (not verified)
4. Pressure Vessel Engineering: Loads on Flanges (pveng.com, 2016), ASME VIII-1 Appendix 2 calculation sheets.
5. Pressure Vessel Engineering: PV Elite 2017 code calculations 11110c-1 (pveng.com, 2017), flange factors.
6. Kezar Engineering: ASME VIII-1 2025 flange design changes (kezareng.com), K factors and F, V, f check points.
7. Pressure Vessel Engineering: Sample5_APV.pdf (pveng.com, 2016), Advanced Pressure Vessel 10.0.2 report to ASME VIII-1
   2007, pages 19-21, 10" inlet flange F1 (loose ring flange).
8. Closed forms of F_L, V_L: CoDesign Engineering, Flange design per Appendix 2 (codesignengg.com, 2025, after VIII-1
   2023, table 2-7.1: V_L as printed, e = F_L / h0, d = U h0 g0^2 / V_L, f = 1, the loose hub rigidity with K_L = 0.2);
   F_L as implemented in the open source program pableeee/asp (GitHub, recipientes_presion/app/models/brida.py, after a
   VB6 program of table 2-7.1). The ASME text itself was not read.
9. SST Systems: Tutorial on flange qualification using CAEPIPE, problem 1 (sstcae.com, read 4. 12. 2026), after Taylor
   Forge, Modern Flange Design (1961).

## hardness

### Purpose
Conversion of one hardness or strength value of a steel to the other scales (HV, HBW, HRB, HRC, Rm), with the
informative estimates of the tensile strength and of the fatigue limit.

### Method
- ISO 18265:2013, annex A, table A.1 (unalloyed and low-alloy steels, cast steel; = the former DIN 50150): HV 80 ... 940
  with Rm and HBW to 650 HV, HRB 85 ... 250 HV, HRC from 240 HV. The given value is interpolated linearly in its column to
  HV (the columns are monotone), from HV to the others; outside a column there is no value (a warning).
- Estimates: Rm = 3.2 HV = 3.4 HB (slope of the table; Shigley 2.17), sigma_W = 0.45 Rm (FKM, steel,
  tension-compression), tau_W = 0.577 sigma_W.

### Why this option
The table of the standard rather than one formula: it holds over the whole range including the bend of HRC.

### Internal procedure
`feab_machine/hardness.py`, `HardnessCalc`; the table as data `TABLE`.

Unalloyed and low-alloy steels; not cold-worked, austenitic or case-hardened material. Conversions are approximate
(ISO 18265: an indication only; the tensile strength is the least reliable).

### Checks
Self-check: the round trip value -> HV -> value.

### Validation
`modules/feab-machine/tests/test_analytic_hardness.py`: rows of table A.1 (HV 200, 300, 400, 600) in both directions from every scale; an
interpolated HRC value; the range warnings above 650 HV; refusals of values outside the table.
`modules/feab-machine/tests/test_analytic_verification.py`: the whole table against the published copy of table A.1 [4] (97 rows: Rm, HV, HBW, HRB, HRC); this found and
fixed Rm at 120 HV (385, was 380). HRB 81.7 and 85.0 stand at 160 and 170 HV as in [5] ([4] shifts the two cells by one
row); HRC at 720 HV is 61.0 ([4] prints 61.5, out of the monotone column).

### Sources
1. ISO 18265:2013: Metallic materials - Conversion of hardness values, annex A, table A.1.
2. FKM guideline, 7th ed., VDMA 2020, 4.2 (f_W = 0.45 for steel).
3. Budynas, R. G., Nisbett, J. K.: Shigley's Mechanical Engineering Design, 10th ed., 2.8 (Rm = 3.4 HB).
4. ws-stahl.de: Härtevergleichstabelle, "entsprechen der Norm DIN EN ISO 18265, Tabelle A.1 (Ausgabe Februar 2014)".
5. Studer-Biennaform: Vergleichstabelle Zugfestigkeit - Härte, JAS-003 (2025).

## shaft

### Purpose
The strength of a solid or hollow round shaft at one cross-section after DIN 743 (2012) [1-3]: is the section safe against
fatigue (infinite life) and against yielding under the maximum load? The section carries a mean and an alternating axial
force, bending moment and torque, and one notch: a shoulder with a fillet, a groove, a transverse hole, a key seat, an
interference fit, a notch with a given form factor, or given notch factors.

### Method
The three components tension-compression (zd), bending (b) and torsion (t) are computed side by side [1, 2]:
- Nominal stresses: sigma_zd = F / A, sigma_b = M_b / W_b, tau_t = T / W_t, W_b = pi d^3 / 32 (1 - (d_i / d)^4), W_t = 2 W_b;
  mean and amplitude separately. At a transverse hole the net section [9]: A - d_0 (d - d_i), W_b and W_t each less
  d_0 (d^3 - d_i^3) / (6 d), so for a solid shaft W_b = pi d^3 / 32 - d_0 d^2 / 6.
- Size of the material: sigma_B(d) = K1(d_eff) R_m, sigma_S(d) = K1(d_eff) R_e, the fatigue strengths of the material
  sigma_W(d) = K1 sigma_W(d_B). K1 for quenched and tempered steel: 1 up to 16 mm, R_m 1 - 0.26 lg(d_eff / 16 mm), R_e
  1 - 0.34 lg(d_eff / 16 mm) (new in the 2012 edition [8]) up to 300 mm.
  Structural steel: R_m 1 up to 100 mm, then 1 - 0.23 lg(d_eff / 100 mm); R_e 1 up to 32 mm, then 1 - 0.26 lg(d_eff / 32 mm);
  constant above 300 mm. `material = none`: K1 = 1 (the strengths already hold for the part).
- Without given strengths: sigma_bW = 0.5 R_m, sigma_zdW = 0.4 R_m, tau_tW = 0.3 R_m (steel, [3]).
- Notch factor from the form factor: beta = alpha / n, support number n = 1 + sqrt(G' mm) 10^-(0.33 + sigma_S(d) / 712 MPa).
  - Shoulder (t = (D - d) / 2): alpha = 1 + 1 / sqrt(a r/t + b r/d (1 + 2 r/d)^2 + c (r/t)^k d/D) with (a, b, c, k) =
    tension (0.62, 7, 0, 0), bending (0.62, 11.6, 0.2, 3), torsion (3.4, 38, 1, 2).
  - Groove: tension (0.22, 2.74), bending (0.2, 5.5), torsion (0.7, 20.6), c = 0.
  - Relative stress gradient G' = 2.3 (1 + phi) / r (shoulder; groove 2.0), torsion 1.15 / r (groove 1.0),
    phi = 1 / (4 sqrt(t / r) + 2) for t / d <= 0.25 or D / d <= 1.5, else 0.
  - Transverse hole (r = d_0 / 2, u = d_0 / d up to 0.3) [9]: alpha = 3 - u in tension, 3 + 1.4 u - 2.8 sqrt(u) in bending,
    2.023 - 1.125 sqrt(u) in torsion, all for the stresses of the net section; G' = 2.3 / r and 1.15 / r.
  - Notch with a given alpha: G' = 2.3 / r and 1.15 / r.
- Key seat and interference fit: test values at d_BK = 40 mm [2]: key seat beta_sigma = 3 (sigma_B(d) / 1000 MPa)^0.38,
  beta_tau = 0.56 beta_sigma + 0.1; interference fit beta_sigma = 2.7 (sigma_B(d) / 1000 MPa)^0.43, beta_tau = 0.65
  beta_sigma; converted to d by beta(d) = beta(d_BK) K3(d_BK) / K3(d), K3(d) = 1 - 0.2 lg beta(d_BK) lg(d / 7.5 mm) / lg 20.
- Total influence factor K = (beta / K2(d) + 1 / K_F - 1) / K_V; K2(d) = 1 - 0.2 lg(d / 7.5 mm) / lg 20 (7.5 to 150 mm;
  tension K2 = 1); K_F,sigma = 1 - 0.22 lg(R_z / um) (lg(sigma_B(d) / 20 MPa) - 1), K_F,tau = 0.575 K_F,sigma + 0.425.
- Part: sigma_WK = sigma_W(d) / K, psi_K = sigma_WK / (2 sigma_B(d) - sigma_WK), yield strength of the part
  sigma_FK = K1 K2F gamma_F R_e (torsion / sqrt 3). K2F (DIN 743-1 tables 3 and 4): solid shaft 1.2 in bending
  and torsion, with a hard surface layer (K_V > 1) 1.1; hollow shaft 1.1 in bending, with a hard layer 1.0, in torsion 1.0;
  tension 1.0; gamma_F = 1, 1.05, 1.1, 1.15 for alpha <= 1.5, 2, 3, > 3
  (tension and bending, not hardened) [1].
- Equivalent mean stress sigma_mv = sqrt((sigma_zdm + sigma_bm)^2 + 3 tau_tm^2), tau_mv = sigma_mv / sqrt 3.
- Permissible amplitude (Haigh diagram of the part, limited by the yield line):
  - load case 1 (sigma_mv constant): sigma_ADK = min(sigma_WK - psi sigma_mv, sigma_FK - sigma_mv);
  - load case 2 (sigma_mv / sigma_a constant): sigma_ADK = min(sigma_WK / (1 + psi sigma_mv / sigma_a), sigma_FK / (1 + sigma_mv / sigma_a)).
  The numbering is that of DIN 743-1 (Fall 1, Fall 2); some web pages ([4]) swap the two numbers.
- Safety: S_D = 1 / sqrt((sigma_zda / sigma_zdADK + sigma_ba / sigma_bADK)^2 + (tau_ta / tau_tADK)^2); S_F the same with
  the maximum stresses |mean| + amplitude against sigma_FK.

### Why this option
DIN 743 is the standard method of shaft design in German and Czech practice (Roloff/Matek, Decker). It needs no FE
model; the notch factor from alpha and G' covers shoulders and grooves of any size.

### Internal procedure
- `feab_machine/shaft_din743.py`, `ShaftCalc`; the components are numpy arrays (zd, b, t).
- `alpha_sigma`, `alpha_zd`, `alpha_tau` override the formula values of a shoulder, groove or hole (a value from a chart or an
  FE analysis); the geometry then gives only G'.
- A mean stress beyond the yield line of the part (sigma_ADK <= 0) is refused.
- Rows: `fatigue` S_min <= S_D, `yield` S_min <= S_F (utilization S_min / S).
- Warnings: estimated fatigue strengths, K_V taken as given, test values of key seat and interference fit, D / d > 2 or
  r / d < 0.02 and d_0 / d > 0.3 (range of the alpha formulas).
- Not included: finite life (Zeitfestigkeit), notch superposition (shoulder with an undercut), case-hardened and nitrided
  steels' own K1 curves (give the strengths of the part and `material = none`), the d_eff of hollow blanks (give `d_eff`).

### Checks
Self-check: every permissible amplitude lies on the boundary of the Haigh diagram of the part:
min(sigma_WK - psi sigma_m, sigma_FK - sigma_m) - sigma_ADK = 0 at the limit mean stress of the load case (1e-9).

### Validation
`modules/feab-machine/tests/test_analytic_shaft.py`:
- The worked example of [4] (42CrMo4, shoulder d = 50, D = 60, r = 3 mm, alpha 1.65 / 1.32 given, Rz = 10 um,
  M_ba = 600 N m, T = 500 +- 150 N m, constant mean stress = load case 1; [4] calls it 2 and takes K1 of R_m also for
  R_e, the rule of the 2000 edition, so the strengths of the part are given): K1 0.871, K2 0.873, K_F 0.850 / 0.914, phi 0.140, G' 0.874 / 0.383,
  n 1.035 / 1.023, beta 1.59 / 1.29, K 2.00 / 1.57, sigma_bWK 239.4, tau_tWK 182.9, psi_tau 0.106, tau_tADK 180.8,
  sigma_bADK 234, S_D 4.73: all within half a printed digit.
- The ZN743 example [6] (36CrNiMo4, shoulder d = 40, D = 50, r = 3 mm, Rz = 5 um, all three components, load case 1):
  alpha 1.97 / 1.80 / 1.40, G', n, beta, K2, K_F, K, sigma_WK, psi, K2F, gamma_F, sigma_FK, sigma_zdADK, tau_tADK,
  sigma_mv, S_D 1.24, S_F 1.40 within half a printed digit; sigma_bADK 158.3 against the printed 157 (the manual uses
  the rounded psi 0.14; 1 %).
- DIN 743 Beiblatt 1 [7], example 4.1 (shoulder d = 42, D = 50, r = 5 mm): alpha 1.557 / 1.283, G' 0.542 / 0.23,
  n 1.036 / 1.024, beta 1.503 / 1.253, K2F, gamma_F, sigma_bFK 878.0, tau_tFK 482.7; example 4.3: K1(R_e) 0.849 of a
  structural steel at d_eff = 122 mm.
- Load case 2 by hand; the yield branch of load case 2 (torsion) and of load case 1; sigma_FK = K1(R_e) 1.2 1.05 R_e;
  S_F by hand.
- The shoulder formulas by hand; groove alpha > shoulder alpha, a larger fillet lowers alpha; G' of the hole.
- Transverse hole: the net section by hand (solid, hollow), the bending modulus against a numerical integration of the
  section, alpha at the ends of the chart of [9] (u = 0.3: 2.70 / 1.89 / 1.41).
- Key seat beta(d_BK) and its K3 conversion; plain shaft K = 1 / K2; K2F of the solid, hollow and hardened shaft
  (tables 3 and 4 of [1]: 1.2 / 1.1 / 1.1 bending, 1.2 / 1.0 / 1.1 torsion, hollow and hardened 1.0), gamma_F = 1 when hardened.
- Refusals: missing D, d_i >= d, R_e >= R_m, hole without d_0 or too large, beta without values, load case 3, mean stress above the yield.

### Sources
1. DIN 743-1:2012-12 Tragfähigkeitsberechnung von Wellen und Achsen - Teil 1: Grundlagen. Beuth, Berlin.
   (standard not read: the load cases (Fall 1 sigma_mv constant, Fall 2 sigma_mv / sigma_a constant), K2F (tables 3, 4)
   and gamma_F (table 2) from the text of the 2000 edition and [8]; the chain is reproduced by the examples [4], [6], [7])
2. DIN 743-2:2012-12 Teil 2: Formzahlen und Kerbwirkungszahlen. (standard not read: the alpha formulas of the shoulder
   are reproduced by [6] and [7]; phi, G', n, beta, K2 and K_F by [4], [6], [7]; K1 (clause 6.2) after [8]. Not verified:
   the alpha formulas of the groove and the key seat / interference fit test values, no published example at hand)
3. DIN 743-3:2012-12 Teil 3: Werkstoff-Festigkeitswerte. (not read; K1 of R_e of a structural steel reproduced by [7]
   example 4.3; K1 of R_m of a structural steel (1 - 0.23 lg(d_eff / 100 mm)) after [8] only: [7] example 4.3 prints 1 at
   d_eff = 122 mm where the formula gives 0.980, not verified)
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
The bending critical speed of a shaft: the speed at which the rotation excites the first bending mode. Three models:
a uniform shaft between bearings, a shaft with discs (masses at positions), and a given spring and mass. With the
operating speed the calculator checks the distance from resonance.

### Method
- Uniform shaft [1]: omega = lambda^2 / L^2 sqrt(E I / (rho A)), lambda = pi (simply supported), 4.73004 (clamped
  both ends), 1.87510 (overhung = cantilever); n_cr = 30 omega / pi.
- Beam model (the reference of the shaft and disc models): cubic Hermite beam elements (48 over the shaft plus the
  nodes at the discs and the bearing), consistent mass of the shaft, disc masses at their nodes, the bearings as rigid
  supports or radial springs k_b; the lowest two roots of K - omega^2 M (the generalised problem is solved as
  M v = (1 / omega^2) K v, so a massless shaft works).
- Dunkerley [2]: 1 / omega_D^2 = 1 / omega_shaft^2 + sum m_i a_ii, a_ii = flexibility at disc i (from K^-1, including the
  bearing springs), omega_shaft = the shaft alone. It is a lower bound of the beam model (Weyl's inequality).
- Rayleigh [2]: the static deflection y = K^-1 f under the weights f (discs, and the shaft when its mass is included),
  omega_R^2 = y^T f / (y^T M y). It is an upper bound (the Rayleigh quotient of the beam model).
- Spring and mass: omega = sqrt(k_eff / m), 1 / k_eff = 1 / k + 1 / k_b.
- Speed ratio q = n / n_cr (n_cr = the beam model). Row `resonance`: margin <= |q - 1| (default margin 0.3: keep q below
  0.7 or above 1.3).

### Why this option
Dunkerley and Rayleigh are the classic hand methods; together they bracket the critical speed, and the beam model
gives the value between them. One model covers overhangs and elastic bearings, where no closed formula exists.

### Internal procedure
- `feab_machine/critical_speed.py`, `CriticalSpeedCalc`, `beam_model`.
- `uniform`: no discs; with rigid bearings and no overhang also the closed form (`n_cr_shaft`). `discs`: at least one
  disc; positions from the left bearing (overhung: from the clamped end), up to L + overhang.
- `k_bearing` and `overhang` only for a simply supported shaft; a disc on a rigid bearing is refused (it does not move).
- The largest static deflection under gravity (g = 9810 mm/s^2) is given; a deflection that changes sign (overhang) gives
  a warning: Rayleigh is then a poor upper bound.
- Warnings: near resonance, supercritical operation (the shaft passes n_cr when starting).
- Not included: gyroscopic moments and the rotary inertia of the discs (they raise the forward critical speed of an
  overhung disc), shear deformation, damping, bearing cross-coupling, stepped shafts (give an equivalent I).

### Checks
Self-check:
- Uniform shaft with rigid bearings: the beam model of the shaft alone equals the Euler-Bernoulli value (1e-6).
- Dunkerley <= beam model <= Rayleigh (1e-9).

### Validation
`modules/feab-machine/tests/test_analytic_critical_speed.py`:
- Uniform shaft d = 50, L = 1000 mm (500 mm overhung): beam model = lambda^2 / L^2 sqrt(E I / mu) for the three supports
  (1e-6), Rayleigh above.
- Rayleigh with the self-weight deflection of a simply supported shaft = sqrt(3024 / 31) / pi^2 = 1.000715 x exact (1e-7).
- One disc at midspan, massless shaft: omega = sqrt(48 E I / (m L^3)) by all three methods (1e-9); with bearing springs
  the flexibility L^3 / (48 E I) + 1 / (2 k_b) (1e-9).
- Two discs: Dunkerley by hand with a(x, x) = x^2 (L - x)^2 / (3 E I L) (1e-8); n_D < n_cr < n_R < n_cr2; the resonance
  row and its warning at n = n_cr.
- Overhang with elastic bearings: the bounds and the sign warning; spring and mass in series.
- Refusals: missing d, no discs, discs on the uniform model, a disc beyond the shaft or on a rigid bearing, springs on a
  clamped shaft, a missing mass, margin > 1.
`modules/feab-machine/tests/test_analytic_verification.py`:
- The lambda values are the roots of sin(l) = 0 and cos(l) cosh(l) = +-1 (1e-9).
- Example 7-5 of [4]: simply supported steel shaft d = 1 in, span 31 in, gears of 35 lbf at 7 in and 55 lbf at 20 in,
  E = 30e6 psi, gamma = 0.282 lbf/in^3: Rayleigh 124.8 rad/s (1192 rev/min) and Dunkerley 120.3 rad/s (1149 rev/min)
  without the shaft mass, the shaft alone 520.4 rad/s (4970 rev/min) and Dunkerley with the shaft 117.3 rad/s
  (1120 rev/min) within the printed digits (Dunkerley 120.36 against 120.3: the example rounds omega_11 and omega_22);
  the beam model 124.7 rad/s lies between the bounds.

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
The rating life of a rolling bearing under a constant radial and axial load at a constant speed after ISO 281:2007 [1]:
the basic life L10, the modified life L_nm with the reliability factor a1 and the life modification factor a_ISO, and
the static safety s0 after ISO 76 [2].

### Method
- Equivalent dynamic load P = X F_r + Y F_a.
  - Single-row deep-groove ball bearing (`deep_groove_ball`, ISO 281 table 3, normal clearance): e and Y interpolated
    linearly in f0 F_a / C0 over the rows 0.172, 0.345, 0.689, 1.03, 1.38, 2.07, 3.45, 5.17, 6.89 (e = 0.19 ... 0.44,
    Y = 2.30 ... 1.00); F_a / F_r > e: X = 0.56, else X = 1, Y = 0.
  - Single-row angular contact ball bearing (`angular_contact_ball`, ISO 281 table 3 [1]), contact angle alpha:
    single bearing or tandem set F_a / F_r > e: (X, Y, e) = 20 deg (0.43, 1.00, 0.57), 25 (0.41, 0.87, 0.68),
    30 (0.39, 0.76, 0.80), 35 (0.37, 0.66, 0.95), 40 (0.35, 0.57, 1.14), 45 (0.33, 0.50, 1.34), else X = 1, Y = 0; a pair
    back-to-back / face-to-face is a double-row bearing (ISO 281 5.2.2, C and C0 of the pair): F_a / F_r <= e X = 1,
    Y1 = 1.09, 0.92, 0.78, 0.66, 0.55, 0.47, above e X2 = 0.70, 0.67, 0.63, 0.60, 0.57, 0.54, Y2 = 1.63, 1.41, 1.24,
    1.07, 0.93, 0.81. 15 deg: e, Y interpolated in f0 i F_a / C0 (0.178 ... 7.14: e 0.38 ... 0.56, single Y 1.47 ... 1.00
    with X = 0.44, pair Y1 1.65 ... 1.12 and Y2 2.39 ... 1.63 with X = 0.72).
  - Self-aligning ball (double row), spherical roller and a pair of tapered roller bearings from the catalogue e:
    cot alpha = 1.5 / e, self-aligning Y1 = 0.42, Y2 = 0.65 cot alpha with X2 = 0.65 (table 3), spherical / tapered pair
    Y1 = 0.45, Y2 = 0.67 cot alpha with X2 = 0.67 (table 8); P = F_r + Y1 F_a (F_a / F_r <= e), X2 F_r + Y2 F_a above;
    the catalogue Y1, Y2 are used when given (SKF lists these rounded values per bearing).
  - Single-row tapered roller (or tandem): e and Y of the catalogue, P = F_r (F_a / F_r <= e), 0.4 F_r + Y F_a above.
  - Cylindrical roller: P = F_r (ISO 281: alpha = 0); with an axial force on a locating bearing with flanges the SKF rule
    [7] P = 0.92 F_r + Y F_a for F_a / F_r > e (e = 0.2, Y = 0.6 for the series 10, 18, 19, 2, 3, 4; e = 0.3, Y = 0.4 for
    12, 20, 22, 23, 28, 29, 30, 39; given), F_a <= 0.5 F_r.
  - Thrust ball: P = F_a (alpha = 90 deg, no radial force). Spherical roller thrust (SKF [7]): P = F_a + X F_r,
    P0 = F_a + X0 F_r for F_r <= 0.55 F_a, X = 1.1, 1.2, 1.3 and X0 = 2.5, 2.7, 2.9 for the series 292, 293, 294 (the
    form of ISO 281 table 11 X = tan alpha, ISO 76 2.3 tan alpha at alpha about 50 deg; SKF allows 0.88 (F_a + X F_r)
    where run-out does not disturb the load distribution, not used: conservative).
  - Other bearings (`ball`, `roller`): X, Y given; with e given, F_a / F_r <= e gives X = 1, Y = 0.
- Basic life L10 = (C / P)^p [10^6 rev], p = 3 ball, 10/3 roller bearings; L10h = 10^6 L10 / (60 n).
- Modified life L_nm = a1 a_ISO L10; a1 from table 12 (90 % 1, 95 % 0.64, 96 % 0.55, 97 % 0.47, 98 % 0.37, 99 % 0.25,
  99.2 % 0.22, 99.4 % 0.19, 99.6 % 0.16, 99.8 % 0.12, 99.9 % 0.093, 99.92 % 0.087, 99.94 % 0.08, 99.95 % 0.077).
- a_ISO: given (default 1), or with C_u and e_C by the equations of ISO 281:2007 for radial bearings:
  a_ISO = 0.1 [1 - (c1 - c2 / kappa^x)^q (e_C C_u / P)^s]^-w <= 50,
  ball bearings c1 = 2.5671, q = 0.83, s = 1/3, w = 9.3; roller bearings c1 = 1.5859, q = 1, s = 0.4, w = 9.185;
  (c2, x) = ball (2.2649, 0.054381), (1.9987, 0.19087), (1.9987, 0.071739), roller (1.3993, 0.054381), (1.2348, 0.19087),
  (1.2348, 0.071739) for kappa in [0.1, 0.4), [0.4, 1), [1, 4].
  thrust ball bearings with e_C C_u / (3 P), thrust roller bearings with e_C C_u / (2.5 P) (equations (37)-(42));
  kappa = nu / nu1 given, or nu1 = 45000 n^-0.83 d_m^-0.5 (n < 1000 1/min), 4500 n^-0.5 d_m^-0.5 (n >= 1000) [mm^2/s].
- Static: P0 = max(X0 F_r + Y0 F_a, F_r) (X0 = 0.6, Y0 = 0.5 for ball bearings by default), s0 = C0 / P0.
  - X0, Y0 by the type (ISO 76 [2]; given X0, Y0 take precedence): angular contact single row X0 = 0.5,
    Y0 = 0.46, 0.42, 0.38, 0.33, 0.29, 0.26, 0.22 (15 ... 45 deg), a pair X0 = 1 and twice Y0; self-aligning ball,
    spherical roller, a tapered pair X0 = 1, Y0 = 0.44 cot alpha; single-row tapered X0 = 0.5, Y0 = 0.22 cot alpha
    (or the catalogue Y0); cylindrical roller P0 = F_r; thrust ball P0 = F_a; spherical roller thrust above.

### Why this option
ISO 281 is the common basis of every bearing catalogue; with the catalogue C, C0, f0 and C_u the results agree with the
manufacturers' tools that use a_ISO (SKF uses its own a_SKF, which differs).

### Internal procedure
- `feab_machine/bearing_iso281.py`, `RollingBearingCalc`, `a_iso`, `nu1`.
- Rows: `life` L_req <= L_nmh (when `L_req` is given), `static` s0_min <= s0.
- kappa < 0.1 is refused (a_ISO not defined); kappa > 4 is taken as 4 with a warning.
- Warnings: f0 F_a / C0 outside the table, F_a > 0.5 C0 (deep groove), P > 0.5 C, a1 above 99 % or a_ISO other than 1.
- Refusals: an angular contact bearing without alpha (or 15 deg with F_a and no f0), a tapered roller bearing without e
  and Y, spherical / self-aligning without e, a cylindrical roller bearing with F_a and no e, Y, a radial force on a
  thrust ball bearing, F_r > 0.55 F_a on a spherical roller thrust bearing.
- Not included: variable load and speed spectra, the induced axial forces of a pair of single bearings (angular contact,
  tapered roller: F_a is the force on the bearing, worked out by the user), the e_C table (e_C is an input), operating clearance, temperature factor.

### Checks
Self-check: P back from the life, C / L10^(1/p) = P (1e-9).

### Validation
`modules/feab-machine/tests/test_analytic_rolling_bearing.py`:
- 6309 (C = 55.3 kN, C0 = 31.5 kN), F_r = 10 kN, 3000 1/min: L10 = 5.53^3 = 169.1 * 10^6 rev, L10h = 939.5 h, s0 = 3.15.
- Table 3: the row f0 F_a / C0 = 1.03 (e = 0.28, Y = 1.55, X = 0.56) and P, P0 by hand; halfway between 1.03 and 1.38:
  e = 0.29, Y = 1.50; F_a / F_r <= e: X = 1.
- a1 = 0.25 at 99 %, L_nmh = a1 a_ISO L10h, the life row; a_ISO with nu1 from n and d_m by hand (ball equation).
- a_ISO: continuous at kappa = 0.4 and 1 (1e-3), the cap 50, rising with kappa and e_C C_u / P, the roller equation by hand.
- Roller bearing p = 10/3.
- The types by hand: angular contact 40 deg single and pair, 25 deg, 15 deg on a row of the table (single and pair
  with i = 2); spherical roller 22220 E with e = 0.26 (Y1 = 2.6 from e as in the SKF table) and with the catalogue Y's;
  self-aligning ball; tapered single row (Y0 given and from e); cylindrical roller with and without an axial force;
  thrust ball; spherical roller thrust 293, 294; a_ISO of the thrust bearings with 3 P and 2.5 P; the refusals.
- Refusals: F_a without f0, a reliability not in table 12, C_u without e_C or kappa, kappa < 0.1, no load, a roller
  bearing without X0, Y0.
`modules/feab-machine/tests/test_analytic_verification.py`:
- Table 3 and table 12 against the text of ISO 281:2007.
- The worked examples 2 and 3 of [4]: 6308, F_r = 3500 N, F_a = 1000 N, 800 1/min, nu = 20 mm^2/s, D_pw = 65 mm,
  e_C = 0.5, C_u = 1850 N, 96 %: f0 F_a / C0 = 0.550, e = 0.24, Y = 1.82, nu1 = 21.7, kappa = 0.92, e_C C_u / P = 0.24,
  a_ISO = 7.7 (7.67) within the printed digits; P = 3783 against 3780 N, L10h = 50 740 against 50 900 h and L4m =
  213 900 against 216 000 h (the example multiplies rounded values).
- Static safety: the 6206 example of [6] (C0 = 10.85 kN, F_r = 4 kN, F_a = 1.5 kN: 0.6 F_r + 0.5 F_a = 3.15 kN < F_r, so
  P0 = 4 kN, s0 = 2.7; F_r = 9 kN: s0 = 1.2), the X0, Y0 line for F_a / F_r > 0.8 [5], and example 5 of [3]
  (spherical roller bearing 24026, C0 = 815 kN, P0 = 500 kN: s0 = 1.63).
- Other types, the printed P and life of [7] example C.3 (pair of 7312 BECBP back-to-back, 40 deg, F_r = 1.45 kN,
  F_a = 11.5 kN, 3000 1/min: P = 0.57 F_r + 0.93 F_a = 11.52 kN, L10h = 17 400 h), [4] applied example 4 (tapered
  roller 30209 JR, e = 0.40, Y = 1.48, F_r = 6800 N, F_a = 3225 N: P = 7493 N, L10 = 3140 * 10^6 rev), [8] example 4
  (32908XU, Y = 2.07, e = 0.29, F_r = 4.18 kN, F_a = 1.45 kN: P = 4.67 kN) and [9] example 4 (spherical roller 23126CE4,
  F_r = 45 kN, F_a = 8 kN below e, Y = 2.4: P = 64 200 N). None of the catalogue examples prints P0 under F_r + F_a; P0
  of the types is checked by hand against the ISO 76 factors.

### Sources
1. ISO 281:2007 Rolling bearings - Dynamic load ratings and rating life. ISO, Geneva. (table 3, table 12, the a_ISO
   equations (31)-(36) and nu1 (28), (29) compared with the text; reproduced by [4]; nu1 also in the NTN catalogue)
2. ISO 76:2006 Rolling bearings - Static load ratings. (the 2006 text not read; X0, Y0 of the types read in the previews
   of ISO 76:1987 table 2 and ISO 76:1978 tables 1, 2 on standards.iteh.ai, P0 >= F_r after [5])
3. SKF: General Catalogue 5000 E (2003), example 5 (pp. 80-81, static safety); SKF Rolling bearings catalogue,
   section "Selecting bearing size" (6309 data; not re-checked).
4. JTEKT (Koyo): Bearing knowledge 5-7, life calculation examples 2 and 3 (jtekt.co.jp, read 4. 12. 2026).
5. Static equivalent load tables (read 4. 12. 2026): SKF Rolling bearings PUB BU/P1 17000/1 EN (2018), pp. 105-106, 254,
   398-400 (deep groove P0 = 0.6 F_r + 0.5 F_a, P0 < F_r -> P0 = F_r; angular contact 0.5 F_r + Y0 F_a; s0 tables 7, 8);
   NSK CAT. E728, table 2 (X0, Y0 by bearing type and contact angle); NTN CAT. 2203/E, A-41 and the deep-groove table
   header; Schaeffler TPI 165, p. 8 (P0 = F0r for F0a / F0r <= 0.8); JTEKT Bearing knowledge 5-5 (eq. 5-40, 5-41).
6. FULI Bearings: Static vs dynamic load rating (fuli-bearings.com blog, read 4. 12. 2026), the 6206 example (a bearing
   seller's page, no manufacturer example combining F_r and F_a was found).
7. SKF Rolling bearings PUB BU/P1 17000 EN (2018): angular contact p. 398-400 (table 10), tapered p. 680, cylindrical
   p. 509, self-aligning ball p. 445, spherical p. 784, thrust ball p. 469, spherical roller thrust p. 917, example C.3
   pp. 228-230 (read 4. 12. 2026). ISO 281:2007 tables 3, 8, 11 and equations (37)-(42) read in a copy of the standard.
8. NTN CAT. 2203/E, Bearing load calculation, p. A-44, example 4 (ntnglobal.com, read 4. 12. 2026).
9. NSK CAT. E1103, pp. A054-A055, examples 4 and 5 (read 4. 12. 2026).
