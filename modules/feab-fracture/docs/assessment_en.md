# crack_assessment

## Purpose
An engineering critical assessment of a crack at a location of a solved static model, the way BS 7910 and API 579-1
Part 9 do it on the stress through the wall: is the crack acceptable (failure assessment diagram), how large may it get
(critical size) and how many cycles until it does (Paris growth).

## Method
The stress classification line from `start` (the cracked surface) to `end` (the opposite surface) is linearized by
`path_results`; the opening stress is the normal component n.sigma.n of the membrane and bending tensors, n = the
largest principal direction across the path (or `normal`). The cracked body `geometry` (plate, cylinder, bar, hole) and
the crack `crack` pick one entry of the registry `feab_fracture.solutions.SOLUTIONS`: the geometry factors Y at the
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
dK_th; one of the two points above it is enough, the integration then follows that point), the stress range = `case` - `case_min` or `range_factor` x `case`.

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

## Why this option
- Option 1 needs only Re, Rm and K_mat and is conservative for all metals; the Newman-Raju fits are the standard surface
  crack solution (within about 5 % of their finite element data for a/t <= 0.8).
- The cylinder, embedded crack and bar tables of the Swedish handbook [13] are finite element data for a polynomial
  stress (the linearized stress fits exactly), more general than the equations of BS 7910 Annex M; they are one data
  file (`feab_fracture/fracture_tables.json`) read by one interpolation.
- The edge crack is free to bend by default: a strip loaded in tension whose ligament may rotate (the usual FE submodel
  case); the Annex P value with restrained bending is up to 2.4 x lower at a/t = 0.5 and is non-conservative there.
  (Changed: the earlier default was the restrained value.)
- The linearized stress of the line is what the solutions are made for (membrane + bending of a plate); the peak stress
  is not used (conservative only when it is small: a crack at a notch needs a weight function solution).
- Integrating a and c together keeps the crack shape evolving as the two K values dictate.

## Internal procedure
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

## Checks
- Unknown geometry or crack of the geometry, K_mat, a, c, C or m not positive, no Ri of a cylinder, no hole radius, a
  weld toe without `weld_L` or not on a surface crack, a size outside the validity limits of the table above (a >= 0.8 t
  of a surface crack), no Re or Rm < Re: `CommandError` with the broken limit.
- Check rows: `fad` (K_r <= f(L_r)), `collapse` (L_r <= L_r,max), `load_factor` (informative) and `life` when
  `design_blocks` > 0; `pass` = all counting rows <= 1.
- A path outside the mesh: the errors of `path_results`.

## Validation
- `tests/test_crack_assessment.py::test_newman_raju_against_hand_values_and_limits`: a/c = a/t = 0.2 F/sqrt(Q) = 1.1222 (hand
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

## Sources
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
