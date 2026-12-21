# Result post-processing

Results derived from solved analyses: load combinations and envelopes, results along a path and stress linearization,
section forces, the error estimate, submodels and the plasticity assessment. Code: `feab/post/combinations.py`,
`feab/post/path.py`, `feab/post/section.py`, `feab/post/error_estimate.py`, `feab/post/plasticity.py`,
`feab_plugins/submodel.py`, `feab/app/combine.py`, `feab/app/evaluate.py`.

## combinations

### Purpose
Combinations of the load cases of a linear static analysis (`static`, `shell_static`): user combinations (a factor per case) and the combinations of
EN 1990 generated from the action category of every case.

### Method
Superposition: for a combination with factors w_c, U = sum w_c U_c, S = sum w_c S_c (the stress tensor), dT = sum w_c dT_c,
the reactions sum the same way; von Mises from the combined tensor. The combinations are appended to the cases of the
result, so every tool that reads cases (fields, overview, hot spots, report, fatigue) takes them.

EN 1990 (`en1990_combinations`), the actions of a case: permanent G, variable Q (psi0, psi1, psi2 of Table A1.1 by its
class, or three numbers), accidental A; variable cases of one exclusive group never act together.
- ULS 6.10: gamma_G G + gamma_Q Q_1 + gamma_Q psi0,i Q_i, one combination per leading Q_1, all G with gamma_G,sup = 1.35 or all
  with gamma_G,inf = 1.0, and G alone; 6.10a: gamma_G G + gamma_Q psi0 sum Q; 6.10b: xi gamma_G,sup G + gamma_Q Q_1 + gamma_Q psi0 Q_i.
- Accidental 6.11b: G + A_d + psi1,1 (or psi2,1) Q_1 + psi2,i Q_i.
- SLS characteristic 6.14b: G + Q_1 + psi0 Q_i; frequent 6.15b: G + psi1 Q_1 + psi2 Q_i; quasi-permanent 6.16b: G + psi2 sum Q.

### Why this option
- The results of a linear analysis superpose exactly; solving a combination would cost a solution and give the same field.
- Every variable action is taken as unfavourable (present with its factor); the combinations without it exist too, because
  every variable action leads once and the set G alone is generated. Favourable permanent parts of one action (gamma_G,inf on
  some G, gamma_G,sup on others) are not generated: split such a case into two cases or add the combination yourself.

### Internal procedure
- Combinations belong to `Analysis.combinations` (name, factors, kind); generated ones carry their kind (ULS, ULS
  accidental, SLS characteristic, SLS frequent, SLS quasi-permanent) and `replace` drops only those.
- Factors equal to 0 are left out; equal combinations are generated once; at most 2000.
- Bolt forces and the clamp report of the cases are not combined (info keeps the cases).
- `shell_static` (own solver): the displacements are superposed first and the results are made of them, so the stresses of
  both faces, the ply failure of a layup, the member forces and the reaction moments of a combination are those of the
  combined loads.

### Checks
- A combination outside `static` and `shell_static`, of a `shell_static` with solver = calculix, with an unknown case, without a factor, or named like a case or another combination:
  `DiscretizationError` / `CommandError`.
- A psi class that is not in the table and not three numbers in 0 ... 1: `CombinationError`.

### Validation
- `tests/test_combinations.py::test_a_combination_is_the_superposition_of_its_cases`: U, S, von Mises and reactions.
- `tests/test_shell_own.py::test_a_combination_of_shell_cases_is_the_case_of_the_combined_loads`: a layup plate with a
  rib, the combination equals a case with the scaled loads (stresses 1e-8, first-ply reserve factor 1e-6).
- `test_en1990_uls_and_sls_factors`, `test_en1990_610ab_accidental_and_exclusive_groups`: the factors of the expressions.
- `test_session_generates_combinations_and_the_envelope_names_the_governing_case`.

### Sources
1. EN 1990:2002 + A1:2005 Eurocode - Basis of structural design, 6.4.3, 6.5.3, Table A1.1, A1.2(B). (not verified)

## envelope

### Purpose
The largest (or smallest) value of a nodal field over cases or combinations, and which case governs where.

### Method
Per node e = max_c v_c (or min); the governing case = argmax. Over: the combinations, the cases or all, optionally the
combinations of one kind.

### Why this option
- Per node envelopes of the field asked (von Mises, a component, |U|) are what a design check reads; an envelope of the
  tensor components would mix cases and is not a stress state.

### Internal procedure
- Returns the extreme, its node and point, the governing case and the cases that govern most nodes.

### Checks
- Not a static result, an unknown field, no case to envelope: `CommandError`.

### Validation
- `tests/test_combinations.py::test_session_generates_combinations_and_the_envelope_names_the_governing_case`.

### Sources
1. EN 1990:2002, 6.4.3 (the design value from the critical combination). (not verified)

## path_results

### Purpose
The nodal fields on a straight line through the model (a plot along a wall, a ligament) and, for a static stress result,
the linearization over the line: membrane, bending and peak stresses of a stress classification line (pressure vessels,
ASME VIII-2 Annex 5-A, EN 13445-3 Annex C).

### Method
n equally spaced points from A to B; each is located in its tet10 element and the nodal fields are interpolated with the
shape functions. Linearization of every tensor component sigma(s), s in [0, t]:
sigma_m = 1/t int sigma ds, sigma_b = 6/t^2 int sigma (t/2 - s) ds (at s = 0, - sigma_b at s = t),
sigma_p(s) = sigma(s) - sigma_m - sigma_b (1 - 2 s/t). Integrals by the composite Simpson rule (exact for a quadratic
stress). Equivalent stresses (von Mises and Tresca) of the membrane tensor, of membrane + bending, of the total and of the
peak part at both ends.

### Why this option
- Linearizing the components and taking the equivalent of the linearized tensor is the procedure of the codes; linearizing
  the equivalent stress would not be a tensor.
- The nodal stresses are the averaged recovery of FEAB; a line through few elements gives a coarse profile: use 3 or more
  elements over the thickness.

### Internal procedure
- Bending is computed for all six components; the codes leave out the through-thickness shear terms in some versions
  (read the component values when it matters).
- The stress components are in the FEAB order xx, yy, zz, xy, xz, yz (the field names Sxz and Syz follow it).

### Checks
- A point farther outside the mesh than the tolerance (5 % of the element size): `CommandError` with the point.
- Start equal to end, fewer than 3 points: `CommandError`.

### Validation
- `tests/test_path.py::test_simpson_and_the_linearization_of_known_fields`: a linear field has no peak, a quadratic one its
  exact mean and peak.
- `test_thick_tube_linearization_matches_lame`: the hoop membrane p a / (b - a) to 0.5 %, the bending of the Lame field to 2 %.
- `test_the_shear_fields_carry_the_kernel_order`.

### Sources
1. ASME Boiler and Pressure Vessel Code, Section VIII Division 2, Annex 5-A (Linearization of stress results). (not verified)
2. EN 13445-3:2021, Annex C (stress categorization). (not verified)

## crack_assessment

### Purpose
An engineering critical assessment of a crack at a location of a solved static model, the way BS 7910 and API 579-1
Part 9 do it on the stress through the wall: is the crack acceptable (failure assessment diagram), how large may it get
(critical size) and how many cycles until it does (Paris growth).

### Method
The stress classification line from `start` (the cracked surface) to `end` (the opposite surface) is linearized by
`path_results`; the opening stress is the normal component n.sigma.n of the membrane and bending tensors, n = the
largest principal direction across the path (or `normal`). The cracked body `geometry` (plate, cylinder, bar, hole) and
the crack `crack` pick one entry of the registry `feab.post.fracture_solutions.SOLUTIONS`: the geometry factors Y at the
two crack-front points, the reference stress, the validity limits and the limit size (table below). Stress intensity of
a plate (K = Y sigma sqrt(pi a), MPa sqrt(m)):
- surface crack (depth a, half length c): Newman-Raju 1981, K = (sigma_m + H sigma_b) sqrt(pi a / Q) F at the deepest
  point and at the surface point, finite width f_w = sqrt(sec(pi c / W sqrt(a/t)));
- through crack (2c): K = (sigma_m + sigma_b) sqrt(pi c) sqrt(sec(pi c / W));
- edge crack (a): Tada, F_t = r (0.752 + 2.02 x + 0.37 (1 - sin h)^3), F_b = r (0.923 + 0.199 (1 - sin h)^4),
  x = a/t, h = pi x / 2, r = sqrt(tan h / h) / cos h.
Plastic collapse of a plate: the BS 7910 Annex P reference stress (normal bending restraint), sigma_ref = (P_b +
sqrt(P_b^2 + 9 P_m^2 (1 - alpha)^2)) / (3 (1 - alpha)^2), alpha = (a/t) / (1 + t/c) (surface, W >= 2 (c + t), else
2 a c / (t W)), a/t (edge crack with `bending_restrained`, the surface flaw with c -> infinity); through crack sigma_ref = (P_b + sqrt(P_b^2 + 9 P_m^2))
/ (3 (1 - 2c/W)). The edge crack free to bend (default) uses the plastic hinge of the ligament with the eccentric
tension, (zeta P_m + P_b / 3 + sqrt((zeta P_m + P_b / 3)^2 + (1 - zeta)^2 P_m^2)) / (1 - zeta)^2, zeta = a/t ([10] L4,
[13] L4). Option 1 FAD of BS 7910:2019 (7.3.3, continuous yielding): K_r = max K / K_mat, L_r = sigma_ref / Re,
f(L_r) = (1 + L_r^2 / 2)^-0.5 (0.3 + 0.7 exp(-mu L_r^6)) for L_r <= 1, f(1) L_r^((N - 1) / (2 N)) above, 0 beyond
L_r,max = (Re + Rm) / (2 Re); mu = min(0.001 E / Re, 0.6), N = 0.3 (1 - Re / Rm), E = 210 000 MPa (steel). Load factor = the factor on all stresses that puts the point on the line
(bisection). Growth: da/dN = C dK_A^m at the deepest point and dc/dN = C dK_C^m at the surface point (no growth below
dK_th), the stress range = `case` - `case_min` or `range_factor` x `case`.

The tabulated solutions of [13] give K = sqrt(pi a) sum sigma_i f_i for the wall stress sigma(u) = sum sigma_i (u/t)^i
from the cracked surface; the linearized stress is sigma_0 = sigma_m + sigma_b, sigma_1 = -2 sigma_b, so Y_m = f_0 and
Y_b = f_0 - 2 (a/t) f_1 for a surface crack, f_0 - 2 f_1 for a through crack (K with sqrt(pi c)), (1 - 2d/t) f_0 -
2 (a/t) f_1 for an embedded crack. The tables are interpolated multilinearly in t/Ri, a/l and a/t (t/Ri = 0: the flat
plate tables K1, K2 for an axial crack, the row Ri/t = infinity of K15, K16 for a circumferential one); outside them the
command stops. Reference stresses of a cylinder are those of [13] appendix L for the membrane (global bending 0) plus the
bending part of the plate solution of the same crack (P_b of the wall).

| geometry / crack | input | K solution | reference stress | validity (else `CommandError`) |
|---|---|---|---|---|
| plate / surface | a, c, `width` | Newman-Raju [1], finite width; optional weld toe M_k [15] | Annex P [8] | 0 < a/c <= 2, a < 0.8 t |
| plate / embedded | a (half height), c, `d` (centre below `start`, 0 = mid-wall) | [13] K4, K5 | [13] L7 | a/c <= 1, 2a/t <= 0.5, a/d <= 0.9 to the nearer surface; grows with a/c kept, to min(0.25 t, 0.9 d) |
| plate / corner | a (along the path), c (along the surface) | Newman-Raju [14] eq. 37-52 | Annex P surface flaw | 0.2 <= a/c <= 2, a < 0.8 t, c/W < 0.5 |
| plate / through | c, `width` | sqrt(pi c) sqrt(sec(pi c / W)) | Annex P | c <= 0.4 W |
| plate / edge | a | Tada [4] | free to bend [13] L4 (default); `bending_restrained`: Annex P | a < 0.8 t |
| cylinder / surface, `orientation` axial | a, c, `Ri`, `location` | [13] K7, K8 (inside), K10, K11 (outside); optional M_k | [13] L13, L19 | Ri/t >= 4, 2 <= 2c/a <= 10, a < 0.8 t |
| cylinder / surface, circumferential | as above | [13] K15, K16 (inside), K18, K19 (outside); optional M_k | [13] L28-L29, L34-L35 | Ri/t >= 1 (inside), 5 (outside), 2 <= 2c/a <= 32, a < 0.8 t |
| cylinder / through, axial | c, `Ri`, `location` | [13] K13, K14 (shell bulging included) | [13] L25 (Folias-type factor) | 5 <= Ri/t <= 100, 1 <= 2c/t <= 50 |
| cylinder / through, circumferential | as above | [13] K21, K22 | [13] L40-L41 | 5 <= Ri/t <= 100, 2c/Rm <= 1 (and above the shortest tabulated length) |
| bar / surface | a, c, `D` (0 = path length) | Raju-Newman [16] table 3 | plastic net section of the round ligament | 0.6 <= a/c <= 1, 0.05 <= a/D <= 0.35 |
| bar / circumferential | a (all round) | Tada 27.1, 27.2 [4] (Benthem-Koiter) | [13] L49-L52 | a <= 0.4 D |
| hole / through | c from the bore, `hole_radius`, `cracks` 1 / 2, `width` | Bowie, Newman's fit [17] eq. 14, finite width | net section (2r + n c) / W | (2r + n c) / (W - 2c + n c) <= 0.8 |

The weld toe M_k (`weld_toe`, attachment footprint `weld_L`, toe to toe) of Bowness and Lee as printed in [15]
(A.80-A.83, T-butt / fillet weld, 45 deg, the 3D fits at the deepest and the surface point) multiplies a plate or
cylinder surface crack; validity 0.005 < a/t < 1, 0.05 <= a/2c <= 0.5, L/t >= 0.5 (L/t above 2.75 taken as 2.75), M_k
below 1 is 1. Not included: a corner crack at a hole (the Newman-Raju equation [14] eq. 62-94 is up to 54 % above the
finite element table of Raju and Newman (NASA TM-78728) at the bore for a/c >= 1 and the data it was fitted to were not
available), a straight-fronted crack in a bar (the equation printed in [15] A.88 is evidently misprinted).

### Why this option
- Option 1 needs only Re, Rm and K_mat and is conservative for all metals; the Newman-Raju fits are the standard surface
  crack solution (within about 5 % of their finite element data for a/t <= 0.8).
- The cylinder, embedded crack and bar tables of the Swedish handbook [13] are finite element data for a polynomial
  stress (the linearized stress fits exactly), more general than the equations of BS 7910 Annex M; they are one data
  file (feab/post/data/fracture_tables.json) read by one interpolation.
- The edge crack is free to bend by default: a strip loaded in tension whose ligament may rotate (the usual FE submodel
  case); the Annex P value with restrained bending is up to 2.4 x lower at a/t = 0.5 and is non-conservative there.
  (Changed: the earlier default was the restrained value.)
- The linearized stress of the line is what the solutions are made for (membrane + bending of a plate); the peak stress
  is not used (conservative only when it is small: a crack at a notch needs a weight function solution).
- Integrating a and c together keeps the crack shape evolving as the two K values dictate.

### Internal procedure
- All stresses primary: no secondary stress, no plasticity interaction rho, no residual stress.
- Paris integration: 200 RK4 steps equally spaced in ln(a) (ln(c) for a through crack) with the cycles and the other size
  as the state; the geometry factors are evaluated once per crack size for both points and both the range and the
  maximum stresses. Two-point solutions grow a from the deepest point and c from the surface point; one-point solutions
  the lead size (edge, circumferential bar crack: a; through cracks: c with the larger tip K; embedded: a with a/c kept,
  the larger tip K). It stops at the limit size of the geometry (a = 0.8 t of a surface crack, c = 0.4 W of a through
  crack in a plate, the table columns), at the end of the validity range (`end` = 'validity') or where the load factor at
  the maximum stresses drops to 1 (linear interpolation in the last step). R ratio and crack closure are not modelled (the full range).
- The critical size keeps the aspect ratio a/c (bisection on the scale of the crack); None = the limit size or the end
  of the validity range is reached first.
- Re and Rm default to the material of the part at `start`.
- Default Paris constants: BS 7910 simplified law for steel in air (A = 5.21e-13 N, mm = 1.65e-8 mm/cycle with MPa
  sqrt(m), m = 3, threshold 63 N/mm^1.5 = 2 MPa sqrt(m)).

### Checks
- Unknown geometry or crack of the geometry, K_mat, a, c, C or m not positive, no Ri of a cylinder, no hole radius, a
  weld toe without `weld_L` or not on a surface crack, a size outside the validity limits of the table above (a >= 0.8 t
  of a surface crack), no Re or Rm < Re: `CommandError` with the broken limit.
- Check rows: `fad` (K_r <= f(L_r)), `collapse` (L_r <= L_r,max), `load_factor` (informative) and `life` when
  `design_blocks` > 0; `pass` = all counting rows <= 1.
- A path outside the mesh: the errors of `path_results`.

### Validation
- `tests/test_fracture.py::test_newman_raju_against_hand_values_and_limits`: a/c = a/t = 0.2 F/sqrt(Q) = 1.1222 (hand
  evaluation); long shallow crack 1.122; shallow semicircle 0.66 at the deepest point and 1.1 x that at the surface.
- `test_through_and_edge_cracks`: the closed forms, Tada F(0.5) = 2.83 and the limit 1.122 of both edge crack factors.
- `test_fad_curve_and_reference_stress`: f(1) = 0.5586, net section and limit moment of the reference stress, the load
  factor lands on the FAD line.
- `test_paris_through_crack_against_the_closed_form`: life to 1e-6 of the integral of da / (C (dS sqrt(pi a))^m); the
  growth stopped by the FAD ends at the critical size (0.2 %).
- `test_command_on_a_plate_in_tension_and_bending`: a cantilever plate, the membrane 100 MPa and bending 150 MPa of the
  section from the FE path to 2 %, the K values and the history of the command.
- `test_newman_raju_against_the_finite_element_table_of_nasa_tp_1578`: the equation against the finite element table of
  [6] (a/c = 0.2 ... 2, a/t = 0.2 ... 0.8, c/b = 0.2, tension and bending, deepest and surface point): tension within 5 %
  for a/t <= 0.6 and 8 % at a/t = 0.8 (the equation is 7 % above at a/c = 0.2, a/t = 0.8), bending within 0.07.
- `test_option_1_fad_of_bs_7910_2019`: mu, N, the branch above L_r = 1 and its continuity, the cut-off, as quoted in [7].
- `test_reference_stress_of_bs_7910_annex_p`: the surface flaw for W >= 2 (c + t) and below, the through-thickness flaw
  (equations A.1, A.2 of [8]).
- `test_saq_handbook_example_reference_stress_and_k`: the worked example of [10] (plate t = 40, W = 500 mm, surface crack
  a = 9, 2c = 36 mm, primary membrane 100 MPa, R_p0.2 = 280 MPa): zeta = 0.0698 (= alpha), L_r = 0.384 reproduced; K at
  the deepest / surface point 15.07 / 12.41 MPa sqrt(m) of the handbook's own tables within 3.4 % / 0.8 % (Newman-Raju);
  the example assesses on the R6 Rev. 3 line (0.978 at L_r = 0.384), the Option 1 line gives 0.964.
- `test_paris_esdep_worked_example`: the edge crack of [9] (2 -> 10 mm, 100 MPa, C = 2e-13 N mm, m = 3, Y = 1.12:
  500 000 cycles) within 1 % (Tada's Y is 1.122 ... 1.125 instead of 1.12).
- `test_every_geometry_assesses_and_grows`: every entry of the registry gives a FAD point, a critical size and a growth
  history ending at the limit, the FAD line or the validity range; two-point solutions grow in a and c.
- `test_corner_crack_against_the_finite_elements_of_nasa_tm_89070`: [14] eq. 37-52 against the FE table of [18] (c/b =
  0.04, a/c 0.2 ... 2, a/t 0.2, 0.5): tension -3 ... +11 % (the equation above at the deepest point of a/c 0.2 ... 0.4,
  a/t = 0.5), bending -0.05 ... +0.11 of the normalized factor.
- `test_embedded_crack_tables_of_ssm_2018_18_against_newman_raju`: the tables K4, K5 of [13] (centred, membrane) within
  1 % of the embedded crack equation of [14] (eq. 3-11) for a/c 0.125 ... 1, 2a/t 0.1 ... 0.5.
- `test_edge_crack_reference_stress_free_to_bend`: [13] L4 = the plastic hinge of the ligament under eccentric tension
  (482.84 MPa at a/t = 0.5, sigma_m = 100), 1.28 x the restrained value at a/t = 0.2.
- `test_cylinder_tables_of_ssm_2018_18`: printed cells of [13] reproduced exactly (K7 Ri/t = 10, l/a = 5, a/t = 0.5:
  1.058; Ri/t = 4, l/a = 2, a/t = 0.2: 0.643; K13-1 Ri/t = 5, l/t = 10: 2.396, 0.987; K21-1 Ri/t = 10, lm/Rm = 0.4:
  1.583, 0.649); the start on the outside swaps the tips and the sign of the bending.
- `test_axial_through_crack_bulging_against_folias`: the mean tip factor of K13, K14 within -4.1 ... +3.5 % of the
  Folias factor sqrt(1 + 1.255 l^2 - 0.0135 l^4), l = c / sqrt(Rm t) (Erdogan and Kibler; Ri/t 5 ... 100, l 0.4 ... 2.1).
- `test_circumferential_outside_crack_against_raju_newman`: K18, K19 of [13] within -1 ... +7 % of the FE table 1 of
  [16] (R/t = 10, a/c 0.6 ... 1, a/t 0.2, 0.5).
- `test_bar_cracks`: table 3 of [16] reproduced (a/c = 0.8, a/D = 0.2: 1.131, 1.200 in tension, 0.830, 1.028 in
  bending); the circumferential crack (Tada) within 3 % in tension and 4 % in bending of [13] K26 (a/R 0.1 ... 0.8); the
  net section of a shallow crack: sigma_m and 16 / (3 pi) of the elastic bending.
- `test_through_cracks_at_a_hole_against_bowie`: the fit [17] 0 ... -3.6 % below the boundary collocation values of
  [19] table I (two cracks, a/R 1.02 ... 4); one crack: 3.39 for a short and 0.707 for a long crack.
- `test_weld_toe_mk`: M_k >= 1, 2.01 at the deepest point for a/B = 0.01, a/2c = 0.05, L/B = 2 (the 2D solution of
  [20] gives 2.56 there), 1 for a deep crack, the product with the plate solution. (Only these properties: no published
  table of the 3D fits was found.)

### Sources
1. J. C. Newman, I. S. Raju: An empirical stress-intensity factor equation for the surface crack. Eng. Fract. Mech. 15
   (1981) 185-192. (the equations checked term by term against NASA TM-85793 (1984), eq. 14-36, and compared with [6])
2. BS 7910:2019 Guide to methods for assessing the acceptability of flaws in metallic structures, Section 7 (FAD), Annex
   M (stress intensity), Annex P (reference stress). (not verified: the standard was not read and no published worked
   assessment on the Option 1 line was found (no example printing mu, N, f(L_r) or L_r > 1); the Option 1 line after
   [7], the plate reference stresses after [8] (the 2005 edition) and the surface flaw L_r of [10]. The edge flaw
   (extended surface flaw, BS 7910:2019 P.5.2 after the clause table of [11]) uses the c -> infinity limit of the normal
   restraint plate solution of [8] (alpha = a/t); its own equation was not read. [10] eq. L5-L6 (after Willoughby and
   Davey, ASTM STP 1020, 1989) give the long surface crack with negligible bending restraint, (zeta sigma_m + sigma_b / 3
   + sqrt((zeta sigma_m + sigma_b / 3)^2 + (1 - zeta)^2 sigma_m^2)) / (1 - zeta)^2 with zeta = a/t, which is larger
   (tension: 1.28 times at a/t = 0.2, 2.41 times at 0.5): the default of the edge crack, free to bend.)
3. API 579-1/ASME FFS-1 (2021), Part 9. (standard not read.) Its Level 2 line is K_r = (1 - 0.14 L_r^2)(0.3 +
   0.7 exp(-0.65 L_r^6)) (the R6 Rev. 3 Option 1 line) with the cut-off L_r,max = (1 + R_m / R_e) / 2, quoted in [12]:
   the same cut-off as BS 7910, a different line (no mu, no N branch above L_r = 1; 0.978 against 0.964 at L_r = 0.384,
   [10]). The plate reference stresses of API 579 Annex 9C were not read; no API 579-2 plate example was found (its
   Part 9 examples 9.5 and 9.6 are cylinders).
4. H. Tada, P. C. Paris, G. R. Irwin: The Stress Analysis of Cracks Handbook, 3rd ed., ASME 2000. (not verified)
5. T. L. Anderson: Fracture Mechanics, 4th ed., CRC 2017, chapters 2 and 10. (not verified)
6. J. C. Newman, I. S. Raju: Analyses of surface cracks in finite plates under tension or bending loads. NASA TP-1578,
   1979, table I.
7. ABS: Guidance Notes on Fracture Analysis for Marine and Offshore Structures, 2022, 6/4.1 (the Option 1 line of
   BS 7910 quoted).
8. TWI: PVP2011-57255, annex A (the BS 7910:2005 Annex P plate solutions reproduced).
9. ESDEP lecture 12.13 (Fatigue: fracture mechanics), worked example of crack growth.
10. B. Andersson et al.: A procedure for safety assessment of components with cracks - Handbook, 3rd revised ed.,
    SAQ/FoU-Report 96/08, SAQ Kontroll AB 1996 (osti.gov 529059), appendix X example (pp. 99-104), appendix L, eq. L3,
    L5, L6 (read 4. 12. 2026).
11. D. Kouzoumis, I. Hadley, M. Mostafavi: Validation of BS 7910 fracture assessment procedures: wide plates and
    cylinders. Int. J. Pres. Ves. Pip. (2021) 104309, table 1 (clause numbers of BS 7910:2019 Annex P).
12. Zhu et al.: PVP2025-154006 (osti.gov 2586429), eq. (12), (13) (the API 579-1 Level 2 line and cut-off quoted).
13. P. Dillstrom et al.: Procedure for safety assessment of components with defects - Handbook, ed. 5, SSM Research
    report 2018:18, Appendix K (tables K1-K26, geometry functions f0, f1 parsed from the PDF and spot-checked), Appendix L
    (limit loads L4, L7, L13, L19, L25, L28-L29, L34-L35, L40-L41, L49-L52).
14. J. C. Newman, I. S. Raju: Stress-intensity factor equations for cracks in three-dimensional finite bodies subjected
    to tension and bending loads. NASA TM-85793, 1984 (embedded eq. 3-11, surface eq. 14-36, corner eq. 37-52).
15. FITNET Fitness-for-Service Procedure MK7, Annex A (2006): weld toe M_k of Bowness and Lee (A.80-A.83), bar
    solutions (A.88, A.92, A.93; A.93 prints -0.313 for the x^3 term of the bending series, Tada and the table K26 of [13]
    need +0.3125 = 5/16, used here).
16. I. S. Raju, J. C. Newman: Stress-intensity factors for circumferential surface cracks in pipes and rods under
    tension and bending loads. NASA TM-87594, 1985, tables 1 and 3.
17. J. C. Newman: Predicting failure of specimens with either surface cracks or corner cracks at holes. NASA TN D-8244,
    1976, eq. 11, 13, 14.
18. I. S. Raju, J. C. Newman: Finite-element analysis of corner cracks in rectangular bars. NASA TM-89070, 1987, table 1.
19. J. C. Newman: An improved method of collocation for the stress analysis of cracked plates with various shaped
    boundaries. NASA TN D-6376, 1971, table I.
20. DNV for BOEMRE: Fatigue calculations for existing Gulf of Mexico fixed structures, TA&R 675, report
    EP034372-2011-01 rev. 1, 2012 (2D weld toe M_k of Bowness and Lee).

## section_force

### Purpose
The force and the moment transmitted through a cut of the model (a plane, or the interface of parts): the internal
forces of a shaft, a lug, a bolted flange, the load path of a structure; the check of a submodel cut.

### Method
Positive side E+ = the elements whose centroid lies on the normal side of the plane (within the given parts), or the
elements of the given parts. Cut nodes = the nodes E+ shares with the rest. The internal nodal forces of E+ alone
(thermal strain included) at the cut nodes are the force of the negative side on the positive one: T = sum f+,
M = sum (x - p) x f+. Normal force N = - T . n (tension positive), shear, torsion M . n, bending moment.

### Why this option
- The element nodal forces satisfy the equilibrium of the free body E+ exactly, whatever the mesh (a plane between element
  faces gives a jagged cut, still exact).
- Integrating the nodal stresses over the cut would carry the error of the stress recovery.

### Internal procedure
- Surface springs, rigid faces and FE bolts that cross the cut are not element forces and are not counted.
- A load or support on cut nodes is split between the sides as the element forces split it.

### Checks
- A cut with no element on one side or with no shared node: `CommandError`.

### Validation
- `tests/test_section.py`: a cantilever cut gives the shear P and the moment P (L - z) to 1e-9, the interface of two
  parts equals the plane cut, a heated bar between rollers carries - E alpha dT A to 1e-9.

### Sources
1. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014 (element nodal point forces). (not verified)

## error_estimate

### Purpose
An estimate of the discretization error of a linear static result in the energy norm, globally and per element: where to
refine, and a number for the report next to the GCI of the mesh convergence.

### Method
Zienkiewicz-Zhu: sigma_h = C (B u - alpha dT) at the 4 Gauss points, sigma* = the recovered nodal stresses interpolated
with the shape functions; ||e||_e^2 = int (sigma* - sigma_h)^T C^-1 (sigma* - sigma_h) dV, ||u||_e^2 = int sigma_h^T C^-1
sigma_h dV (the 4-point rule). eta = sqrt(sum ||e||^2 / (sum ||u||^2 + sum ||e||^2)); the indicator eta_e = ||e||_e /
sqrt(total / m) (1 = an even share).

### Why this option
- The recovery by extrapolation and nodal averaging is the original ZZ estimator; superconvergent patch recovery (SPR)
  would be sharper but needs patches per node.
- The energy norm is the norm the FE solution minimizes; local stress errors at singularities show as large eta_e that do
  not decrease with refinement.

### Internal procedure
- Elements in chunks of 20000 (vectorized, no matrix).
- Output: eta per case, the elements with the largest eta_e (centroid, part), the count above 2.

### Checks
- Not a static analysis, an unknown case: `CommandError`.

### Validation
- `tests/test_error_estimate.py`: the Gauss stresses equal the kernel recovery; uniform tension has eta < 1e-9; eta of a
  cantilever falls monotonically with three refinements; the command ranks the clamped end first.

### Sources
1. O. C. Zienkiewicz, J. Z. Zhu: A simple error estimator and adaptive procedure for practical engineering analysis.
   Int. J. Numer. Methods Eng. 24 (1987) 337-357. (not verified)

## submodel_boundary

### Purpose
A detailed model of a region (a fillet, a weld toe, a hole) driven by the displacements of a coarse global model on its
cut faces.

### Method
The submodel is an analysis on a named mesh: a finer mesh, a mesh of some parts (`MeshSettings.parts`) or of its own
geometry (`MeshSettings.geometry`). The session moves the global static result onto the submodel nodes with the tet10
shape functions of the global mesh (`feab.mesh.transfer`); the cut faces get those displacements (one value per node,
`Context.fix`). One submodel analysis follows one case or combination of the global analysis.

### Why this option
- Displacement-driven cut boundaries are the classical submodelling (cut-boundary interpolation); force-driven boundaries
  need an extra support against rigid motion.
- The prescribed values of FEAB are one set for all load cases, so a case per analysis keeps the solver unchanged.

### Internal procedure
- `parts`: the mesher meshes all parts and keeps the elements of the given ones; the former interfaces become outer faces.
- The loads inside the submodel (pressure, gravity, temperature) are given in its own load case.
- St. Venant: the cut must lie far from the detail; compare the reaction of the cut with `section_force` of the global model.

### Checks
- A source that is not a static result, an unknown case, results that do not match the nodes: `DiscretizationError`.
- A source with FE bolts or opened contacts on another mesh: refused by the transfer.

### Validation
- `tests/test_submodel.py::test_a_submodel_on_the_same_nodes_reproduces_the_global_solution`: U and S equal to the global
  solution, the cut reaction equals the global section force.
- `test_mesh_of_some_parts_only` (slow, Gmsh).

### Sources
1. A. K. Cormier, B. R. Smallwood, G. B. Sinclair, G. Meda: Aggressive submodelling of stress concentrations.
   Int. J. Numer. Methods Eng. 46 (1999) 889-909. (not verified)

## plasticity_assessment

### Purpose
The local elastic-plastic stress and strain at stress peaks of a linear result that exceed the yield (notches, fillets):
a quick check before a nonlinear analysis, and the strain for a strain limit.

### Method
Monotonic curve eps(s) = s / E + eps_p(s), eps_p piecewise linear: bilinear from Re and plastic_Et (H = E Et / (E - Et)),
or the table plastic_curve (the last slope continued). Elastic von Mises stress e:
Neuber s eps(s) = e^2 / E; Glinka s^2 / (2E) + int s d eps_p = e^2 / (2E). Solved by bisection (s <= e); on a perfectly
plastic plateau s = the plateau stress and the strain from the rule.

### Why this option
- The two rules bracket the local strain (Neuber above, Glinka below) for a local plastic zone; the uniaxial curve with
  the equivalent stress is the simplest multiaxial use (Hoffmann-Seeger without the stress ratio).
- The same material data as the nonlinear static analysis, so the two can be compared.

### Internal procedure
- The peaks above Re per case, at least `radius` apart (`pick_hotspots`); the material of the part of each node.
- A part whose share of nodes above Re exceeds `plastic_zone_limit` (5 %) gets a warning: not a local zone.
- `strain_limit` > 0 judges the Neuber strain; a local stress above Rm is flagged.

### Checks
- A material without Re and without plastic_curve, a curve that does not rise, Et >= E: reported per node.
- Not a static result: `CommandError`.

### Validation
- `tests/test_plasticity_assessment.py`: the bilinear closed forms of both rules to 1e-9, the perfectly plastic strains,
  a table equal to the bilinear curve, the command on a yielding cantilever.

### Sources
1. H. Neuber: Theory of stress concentration for shear-strained prismatical bodies with arbitrary nonlinear stress-strain
   law. J. Appl. Mech. 28 (1961) 544-550. (not verified)
2. K. Molski, G. Glinka: A method of elastic-plastic stress and strain calculation at a notch root. Mater. Sci. Eng. 50
   (1981) 93-100. (not verified)


## margins

### Purpose
The margin-of-safety table of a spacecraft structure in the form of ECSS-E-ST-32-10: per part and limit load case the
yield and ultimate margins with the factors of safety, the model, project and qualification factors, the governing case
of every part and the smallest margin; the quasi-static launch loads (axial and lateral g acting together) from three unit
cases.

### Method
- Design stress sigma_d = KM KP KQ sigma_vM(limit load); MoS_yield = Re / (FOSY sigma_d) - 1,
  MoS_ultimate = Rm / (FOSU sigma_d) - 1 at the largest von Mises stress of each part (Re, Rm of the material of the part).
  A margin >= 0 passes.
- Quasi-static loads: static cases of 1 g along +x, +y, +z (`unit_cases`); an acceleration (gx, gy, gz) [g] has the stress
  tensor gx S_x + gy S_y + gz S_z (superposition) and its von Mises stress. Generated vectors (`qsl_vectors`): axial +-a
  with the lateral l in `directions` directions of the lateral plane (default 36: a worst direction between two of them adds
  at most 0.4 %; 8 directions 7.6 %), axial +-a alone and lateral l alone.

### Why this option
- The factors of the project depend on the verification approach (qualification or protoflight model, test or analysis
  only) of ECSS-E-ST-32-10; they are inputs. The defaults FOSY 1.1 and FOSU 1.25 are the usual values of metallic
  structures verified by a qualification test.
- von Mises is the yield criterion of ductile metals; the ultimate margin with the same stress is the usual elastic
  analysis form. Composites, inserts, bolts and buckling need their own criteria (not here).
- Three unit cases and superposition give every direction of the lateral load without one static case per combination.

### Internal procedure
- `feab/post/margins.py` (numerics), session command `margins` in `feab/app/evaluate.py` (readonly).
- `exclude` = selections whose nodes, and the nodes within `exclude_radius` mm, do not count (stress singularities at
  supports and at point loads); `parts` limits the table.
- A part whose material has no Re or Rm gets no margin and a note.
- A node on the interface of two parts is assessed once per part, each time with the stresses and the strength of that part.

### Checks
- A factor below 1: `CommandError`. `unit_cases` without x, y and z, or without axial_g / lateral_g: `CommandError`.
- Not a static result with stresses: `CommandError`.

### Validation
- `tests/test_margins.py`: a bar on rollers in uniform tension (sigma = F / A exact): both margins to 1e-9 with
  FOSY 1.25, FOSU 1.4, KM 1.1; the same with KQ 1.25 fails; QSL 7.5 g axial with 3 g lateral from unit cases: the
  governing stress 7.5 sigma_1 and its margin to 1e-9, 26 load vectors; the exclusion of a loaded face; the QSL vectors
  and the governing row; aluminium on steel, heated: the largest stress and the margin of each part from its own elements,
  in both orders of the parts.

### Sources
1. ECSS-E-ST-32-10C Rev.2: Space engineering - Structural factors of safety for spaceflight hardware. ESA-ESTEC, 2019.
   (not verified)
2. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook. ESA-ESTEC, 2013. (not verified)


## sine_assessment

### Purpose
The sine vibration evaluation of a spacecraft or unit at a probe (where a unit sits, an interface): the resonance search
of a low-level sine run, the response against the qualification level of the unit or an allowable, and the primary
notching of the input that keeps the response at that limit.

### Method
- Response per unit input H(f) = |response(f)| / input(f) from the probe curves of a harmonic analysis with a sine base
  input (`input_g`); a vector quantity as one component or the magnitude of the resultant sqrt(sum |a_c|^2).
- Resonances: local maxima of H above `min_amplification`; Q = f0 / (f2 - f1) from the half-power points
  H = H(f0) / sqrt 2 on both sides (linear interpolation between the frequency points).
- Limit (a number or a table log-log interpolated): margin 20 log10(limit / response) dB; notching factor
  min(1, limit / response), notched input = input x factor (the response is linear in the input, so the notched response
  is min(response, limit)); the notch bands with their depth and the notched input level.

### Why this option
- The probe curves already hold the complex response at every frequency, so the evaluation needs no new solve.
- Primary notching on a response limit is the usual practice of sine tests (ECSS-E-HB-32-26): the notched input profile
  can be compared with the one of the test house and with the commercial solver.
- The magnitude of the resultant is an upper bound of every direction; a component gives the test-axis value.

### Internal procedure
- `feab/post/sine.py` (numerics, also the log-log table interpolation `loglog` of the excitations), session command
  `sine_assessment` in `feab/app/evaluate.py` (readonly).
- One case of the analysis (default the first); without `input_g` (a force excitation) the response itself is H.
- A peak at the end of the frequency range is flagged (`at_range_end`): the resonance is not resolved.

### Checks
- Not a harmonic result with probes, an unknown probe, quantity, component or case: `CommandError`; a negative limit:
  `CommandError`.

### Validation
- `tests/test_sine.py::test_resonance_search_on_the_single_dof_transmissibility`: the peak of the single-DOF
  transmissibility at its closed-form frequency (1e-3), amplification 1 / (2 zeta) (2e-3), Q = 1 / (2 zeta) (2 %).
- `test_notching_keeps_the_response_at_the_limit`: the notched response <= the limit, the depth = 20 log10(limit / peak),
  the input unchanged outside the band.
- `test_command_on_the_cantilever`: harmonic 0.5 g sine base of the cantilever of `test_response`: the first bending
  resonance (2e-3), Q = 1 / (2 zeta) (5 %), a limit of 1/4 of the peak gives the margin -12.04 dB, a band around the
  resonance with the factor 0.25 and the notched input 0.125 g at the peak; a stress limit table without a notch.

### Sources
1. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook. ESA-ESTEC, 2013 (sine test, notching). (not verified)
2. NASA-HDBK-7004C: Force limited vibration testing. NASA, 2012. (not verified)
3. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998 (half-power bandwidth).


## steel_check

### Purpose
Member checks of a steel frame in the form of EN 1993-1-1 from a solved `frame_static` analysis: section class,
cross-section resistance, flexural and lateral-torsional buckling and their interaction, per member and load case.

### Method
- Per member and case: N_Ed = the largest compression and the largest tension along the member, M_y,Ed and M_z,Ed = the largest
  |M|, V_y,Ed and V_z,Ed = the largest |V| of each direction; psi = the ratio of the end moments (the smaller over the larger with its sign; none when the largest moment
  lies in the span).
- Class (Table 5.2, eps = sqrt(235 / fy)): I sections (flange outstand 9 / 10 / 14 eps, web 72 / 83 / 124 eps in bending,
  33 / 38 / 42 eps under compression), RHS walls c = b - 3 t, CHS d / t <= 50 / 70 / 90 eps^2; other shapes class 3
  assumed; class 4: the effective section of I and RHS (EN 1993-1-5 4.4; I in weak axis bending: the outstand with the largest
  compression at its free edge, k = 0.57 - 0.21 psi + 0.07 psi^2), other shapes flagged.
- Resistances: N_Rk = A fy, M_Rk = W_pl fy (class 1, 2) or W_el fy (class 3), V_pl,Rd = A_v fy / (sqrt 3 gamma_M0); section
  check N / N_Rd + M_y / M_y,Rd + M_z / M_z,Rd <= 1 (6.2.1(7)) for compression and for tension (N_Rd = A fy / gamma_M0),
  V / V_pl,Rd <= 1 with the shear area of each direction; above V_pl,Rd / 2 the moment resistance x (1 - (2 V / V_pl,Rd - 1)^2)
  (6.2.8, taken for the whole section: on the safe side).
- Flexural buckling (6.3.1): chi of the curve of Table 6.2, L_cr = k L (k per member, default 1).
- Lateral-torsional buckling of I sections (6.3.2.2): M_cr = C1 pi^2 E I_z / (k L)^2 sqrt(I_w / I_z + (k L)^2 G I_t /
  (pi^2 E I_z)), C1 = 1.88 - 1.40 psi + 0.52 psi^2 <= 2.70 (1.0 with the largest moment in the span), curve of Table 6.4;
  closed and solid sections and restrained members chi_LT = 1.
- Interaction (6.3.3, Annex B): equations 6.61 and 6.62 with C_m = 0.6 + 0.4 psi >= 0.4 (1.0 with the largest moment in
  the span), k by Table B.1 (not susceptible to torsional deformation) or Table B.2.

### Why this option
- The frame results hold the member forces, the sections hold Wpl, Wel, Iw, It and the dimensions: the checks follow
  without another model, like the member design of the frame programs.
- The section check 6.2.1(7) is the conservative linear sum (the plastic interaction 6.2.9 would give more for class 1, 2).
- C1 by the end moments and C_m = 1 for span moments are the usual simplifications; they are on the safe side for loads in
  the span.

### Internal procedure
- `feab/post/steel_check.py` (numerics, `chi_buckling` of the column calculator), the session command `steel_check` in
  `feab/app/evaluate.py` (readonly): fy = Re of the material of the section, G = E / (2 (1 + nu)), gamma_M0 = gamma_M1 = 1.0
  (settable); `buckling` {member: {ky, kz, k_LT}}, `restrained` members without LTB; curved members are not checked.
- Not covered: class 4 of other shapes than I and RHS, the net section at holes in tension, the fy reduction of thick parts (t > 40 mm), torsion, local load introduction,
  mono-symmetric LTB (z_j), shear buckling of slender webs.

### Checks
- A material without Re: `CommandError`; not a frame result: `CommandError`.

### Validation
- `tests/test_steel_check.py::test_pinned_column_buckles_about_the_weak_axis`: IPE 200, L = 3 m, 100 kN: class 1, curves
  a / b, chi_z equal to the column calculator (1e-9), 6.62 = N / N_b,Rd (1e-6).
- `test_uniform_moment_beam_lateral_torsional_buckling`: IPE 200, L = 4 m, end moments 20 kNm: psi = 1, M_cr by hand
  (1e-6), chi_LT of curve a (1e-9); a restrained beam has chi_LT = 1 and a smaller 6.61.
- `test_section_classes_and_curves`: IPE 200 class 1, a slender welded I class 4 (web), a CHS 100 x 1.6 class 2 in S235 and
  class 4 in S355, the class 4 member is not ok.
- `test_tension_and_the_shear_of_the_weak_direction_count`: tension 0.8 with bending 0.5 gives 1.3; V_z against A_v,z, V_y against
  A_v,y; at V = 0.75 V_pl,Rd the moment resistance falls to 3/4. `test_slender_flange_in_weak_axis_bending`: k by hand.

### Sources
1. EN 1993-1-1:2005 Eurocode 3: Design of steel structures - General rules and rules for buildings (Tables 5.2, 6.1, 6.2,
   6.4, 6.3.1, 6.3.2.2, 6.3.3, Annex B). (not verified against the text: the Annex B factors are from the literature)
2. ECCS: Rules for Member Stability in EN 1993-1-1, Background documentation and design guidelines. ECCS No. 119, 2006.
   (not verified)
3. C1 approximation 1.88 - 1.40 psi + 0.52 psi^2: e.g. SN003 (Access Steel), NCCI: Elastic critical moment for LTB.
   (not verified)
