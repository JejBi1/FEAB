# crack_assessment

## Purpose
An engineering critical assessment of a crack at a location of a solved static model, in the way of BS 7910 and API 579-1 Part 9.
It works on the stress through the wall and answers three questions:
- is the crack acceptable (failure assessment diagram, FAD);
- how large may it get (critical size);
- how many cycles until it does (Paris growth).

Two tools for a crack; both need a solved `static` analysis with a tet10 mesh:

| | `crack_assessment` | [`stress_intensity`](en.md) |
|---|---|---|
| Crack | an input, not in the mesh | part of the mesh, a straight front |
| K | handbook solution of the table below | J-integral of the FE solution |
| Result | FAD, critical size, life | J, K_I, K_II, K_III along the front |
| Use it for | the shapes and limits of the table, a wall stress close to membrane + bending | another geometry, mixed mode, a steep stress (a notch) |

The input fields and their defaults: [tools of the module](tools_en.md#crack-assessment-bs-7910-fad-paris).

## Method
- Units: lengths in mm, stresses in MPa, K in MPa sqrt(m).
- Crack: a = depth, c = half length on the surface, l = 2c.
- Body: t = wall thickness, W = `width` (0 = wide), Ri = inner radius, D = bar diameter.

Stress: [path_results](../../../docs/methods/en/results.md#path_results) linearizes the line from `start` (the cracked surface) to
`end` (the opposite surface). The opening stress n.sigma.n of the membrane and bending tensors gives sigma_m and sigma_b. n is the
largest principal direction across the path, or `normal`.

The body `geometry` and the crack `crack` choose the solution (`feab_fracture/solutions.py`):

| geometry / crack | input | K solution | reference stress | validity (else an error) |
|---|---|---|---|---|
| plate / surface | a, c, `width` | Newman-Raju [1], finite width; optional weld toe M_k [15] | Annex P [8] | 0 < a/c <= 2, a < 0.8 t |
| plate / embedded | a (half height), c, `d` (centre below `start`, 0 = mid-wall) | [13] K4, K5 | [13] L7 | a/c <= 1, 2a/t <= 0.5, a/d <= 0.9 to the nearer surface |
| plate / corner | a (along the path), c (along the surface) | Newman-Raju [14] eq. 37-52 | Annex P surface flaw | 0.2 <= a/c <= 2, a < 0.8 t, c/W < 0.5 |
| plate / through | c, `width` | sqrt(pi c) sqrt(sec(pi c / W)) | Annex P | c <= 0.4 W |
| plate / edge | a | Tada [4] | free to bend [13] L4 (default); `bending_restrained`: Annex P | a < 0.8 t |
| cylinder / surface, `orientation` axial | a, c, `Ri`, `location` | [13] K7, K8 (inside), K10, K11 (outside); optional M_k | [13] L13, L19 | Ri/t >= 4, 2 <= 2c/a <= 10, a < 0.8 t |
| cylinder / surface, circumferential | as above | [13] K15, K16 (inside), K18, K19 (outside); optional M_k | [13] L28-L29, L34-L35 | Ri/t >= 1 (inside), 5 (outside), 2 <= 2c/a <= 32, a < 0.8 t |
| cylinder / through, axial | c, `Ri`, `location` | [13] K13, K14 (shell bulging included) | [13] L25 (Folias-type factor) | 5 <= Ri/t <= 100, 1 <= 2c/t <= 50 |
| cylinder / through, circumferential | as above | [13] K21, K22 | [13] L40-L41 | 5 <= Ri/t <= 100, 2c/Rm <= 1 and above the shortest tabulated length (Rm = mean radius) |
| bar / surface | a, c, `D` (0 = path length) | Raju-Newman [16] table 3 | plastic net section of the round ligament | 0.6 <= a/c <= 1, 0.05 <= a/D <= 0.35 |
| bar / circumferential | a (all round) | Tada 27.1, 27.2 [4] (Benthem-Koiter) | [13] L49-L52 | a <= 0.4 D |
| hole / through | c from the bore, `hole_radius` r, `cracks` n = 1 or 2, `width` | Bowie, Newman's fit [17] eq. 14, finite width | net section (2r + n c) / W | (2r + n c) / (W - 2c + n c) <= 0.8 |

Weld toe (`weld_toe`): the factor M_k of Bowness and Lee multiplies K of a surface crack in a plate or cylinder.
- The 3D fits as printed in [15] (A.80-A.83), at the deepest and the surface point; T-butt or fillet weld, 45 deg.
- L = `weld_L` is the footprint of the attachment from toe to toe.
- Validity: 0.005 < a/t < 1, 0.05 <= a/2c <= 0.5, L/t >= 0.5; L/t above 2.75 counts as 2.75.
- M_k below 1 is 1. The fit for bending at the deepest point ends at a/t = 0.5; above it this M_k is 1.

Not included:
- a corner crack at a hole: for a/c >= 1 the Newman-Raju equation [14] eq. 62-94 is up to 54 % above finite elements at the bore
  (table of Raju and Newman, NASA TM-78728). The data it was fitted to were not available;
- a straight-fronted crack in a bar: the equation printed in [15] A.88 is evidently misprinted.

Stress intensity of a plate, K = Y sigma sqrt(pi a) with the geometry factors Y at the two crack-front points:

```
surface [1]:  K = (sigma_m + H sigma_b) sqrt(pi a / Q) F      finite width in F: f_w = sqrt(sec(pi c / W sqrt(a/t)))
through:      K = (sigma_m + sigma_b) sqrt(pi c) sqrt(sec(pi c / W))
edge [4]:     F_t = r (0.752 + 2.02 x + 0.37 (1 - sin h)^3)   tension
              F_b = r (0.923 + 0.199 (1 - sin h)^4)           bending
              x = a/t,  h = pi x / 2,  r = sqrt(tan h / h) / cos h
```

Tabulated solutions [13]: the wall stress is a polynomial in the depth u and K = sqrt(pi a) sum sigma_i f_i. The linearized stress
gives the geometry factors Y_m (membrane) and Y_b (bending):

```
surface:   sigma(u) = sum sigma_i (u/a)^i,  u from the cracked surface
           sigma_0 = sigma_m + sigma_b,               sigma_1 = -2 (a/t) sigma_b
           Y_m = f_0,  Y_b = f_0 - 2 (a/t) f_1
embedded:  sigma(u) = sum sigma_i (u/a)^i,  u from the centre of the crack at the depth d
           sigma_0 = sigma_m + (1 - 2d/t) sigma_b,    sigma_1 = -2 (a/t) sigma_b
           Y_m = f_0,  Y_b = (1 - 2d/t) f_0 - 2 (a/t) f_1
through:   sigma(u) = sum sigma_i (u/t)^i,  u from the surface at `start`,  K with sqrt(pi c)
           sigma_0 = sigma_m + sigma_b,               sigma_1 = -2 sigma_b
           Y_m = f_0,  Y_b = f_0 - 2 f_1
```

The interpolation is multilinear, for a surface crack in a cylinder in t/Ri, a/l and a/t. The flat plate, t/Ri = 0, comes from the
tables K1, K2 for an axial crack and from the row Ri/t = infinity of K15, K16 for a circumferential one.

Reference stress of a plate for plastic collapse, P_m = |sigma_m|, P_b = |sigma_b|:

```
Annex P, normal bending restraint [8]:
  surface:   sigma_ref = (P_b + sqrt(P_b^2 + 9 P_m^2 (1 - alpha)^2)) / (3 (1 - alpha)^2)
             alpha = (a/t) / (1 + t/c)  for W >= 2 (c + t),  else 2 a c / (t W)
  edge, bending_restrained:  the same with alpha = a/t  (surface flaw with c -> infinity)
  through:   sigma_ref = (P_b + sqrt(P_b^2 + 9 P_m^2)) / (3 (1 - 2c/W))
edge, free to bend ([10] L4, [13] L4), zeta = a/t, q = zeta P_m + P_b / 3:
             sigma_ref = (q + sqrt(q^2 + (1 - zeta)^2 P_m^2)) / (1 - zeta)^2
```

- Free to bend = the plastic hinge of the ligament with the eccentric tension.
- Cylinder: the membrane solution of [13] appendix L (global bending 0) plus the bending part of the plate solution of the same
  crack.

Option 1 FAD of BS 7910:2019 (7.3.3, continuous yielding):

```
K_r = max K / K_mat            L_r = sigma_ref / Re          L_r,max = (Re + Rm) / (2 Re)
f(L_r) = (1 + L_r^2 / 2)^-0.5 (0.3 + 0.7 exp(-mu L_r^6))     for L_r <= 1
f(L_r) = f(1) L_r^((N - 1) / (2 N))                          for 1 < L_r <= L_r,max;  0 beyond
mu = min(0.001 E / Re, 0.6)    N = 0.3 (1 - Re / Rm)
```

E is the modulus of the part material (210 000 MPa, steel, when it has none). The load factor is the factor on all stresses that
puts the point on the line.

Growth (Paris), with the stress range `case` - `case_min`, or `range_factor` x `case`:

```
da/dN = C dK_A^m  at the deepest point        dc/dN = C dK_C^m  at the surface point
```

A point does not grow below `dK_th`. One of the two points above it is enough for growth.

## Why this option
- Option 1 needs only Re, Rm and K_mat and is conservative for all metals. The Newman-Raju fits are the standard surface crack
  solution (within about 5 % of their finite element data for a/t <= 0.8).
- The tables of the cylinder and the embedded crack [13] are finite element data for a polynomial stress, so the linearized stress
  fits exactly. They are more general than the equations of BS 7910 Annex M. With the bar table [16] they are one data file
  (`feab_fracture/fracture_tables.json`), read by one interpolation.
- The edge crack is free to bend by default: a strip in tension whose ligament may rotate, the usual FE submodel case. **The Annex
  P value with restrained bending is up to 2.4 x lower at a/t = 0.5, non-conservative there.**
- The solutions are made for the linearized stress (membrane + bending of a plate). The peak stress is not used. This is
  conservative only when it is small: a crack at a notch needs a weight function solution.
- Integrating a and c together lets the crack shape follow the two K values.

## Internal procedure
- All stresses are primary: no secondary stress, no plasticity interaction rho, no residual stress.
- `Re`, `Rm` 0 = those of the material of the part at `start`.
- Default Paris constants: the BS 7910 simplified law for steel in air. A = 5.21e-13 (N, mm) = 1.65e-8 mm/cycle with MPa sqrt(m),
  m = 3, threshold 63 N/mm^1.5 = 2 MPa sqrt(m).
- The critical size keeps the aspect ratio a/c. None = the limit size or the end of the validity range is reached first.
- R ratio and crack closure are not modelled: the full range counts.

Paris integration: 200 RK4 steps equally spaced in the logarithm of the leading size.

| Crack | Growing size | Limit size |
|---|---|---|
| surface, corner | a from the deepest point, c from the surface point | a = 0.8 t (bar 0.35 D) |
| edge; circumferential in a bar | a | 0.8 t; 0.4 D |
| through (plate, cylinder, hole) | c with the larger tip K | plate c = 0.4 W; cylinder, hole: the end of the validity |
| embedded | a with a/c kept, the larger tip K | min(0.25 t, 0.9 d) |

Where a surface crack grows much faster in c than in a, or only its surface point is above `dK_th`, the steps run in ln(c).

`end` says what stopped the growth:
- `limit`: the limit size;
- `validity`: the end of the validity range;
- `fad`: the load factor at the maximum stresses drops to 1 (linear interpolation in the last step);
- `threshold`: no point is above `dK_th`, the life is infinite.

## Checks
Refused, with the broken limit in the message:
- an unknown geometry, or a crack that the geometry does not have;
- K_mat, a, c, C or m not positive; a cylinder without `Ri`; a hole without `hole_radius`;
- a weld toe without `weld_L` or not on a surface crack in a plate or cylinder;
- a size outside the validity limits of the table;
- no Re, or Rm < Re.

A path outside the mesh gives the errors of `path_results`.

Check rows: `fad` (K_r <= f(L_r)), `collapse` (L_r <= L_r,max), `load_factor` (informative), `life` when `design_blocks` > 0.
`pass` = all counting rows <= 1.

## Validation
`modules/feab-fracture/tests/test_crack_assessment.py`.

Stress intensity:

| Case | Reference | Deviation at most |
|---|---|---|
| Newman-Raju, a/c = a/t = 0.2 | hand: F/sqrt(Q) = 1.1222; long shallow crack 1.122; shallow semicircle 0.66 at the deepest point, 1.1 x that at the surface | 0.02 %; 1 % |
| Newman-Raju, a/c 0.2 ... 2, a/t 0.2 ... 0.8, c/b = 0.2 | finite element table of [6] | tension 5 % for a/t <= 0.6, 8 % at 0.8 (7 % above at a/c = 0.2); bending 0.07 |
| Worked example of [10] (below) | 15.07 / 12.41 MPa sqrt(m), deepest / surface point | 3.4 % / 0.8 % |
| Edge crack | Tada F(0.5) = 2.83; limit 1.122 of both factors | 0.2 %; 0.1 % |
| Corner crack [14], c/b = 0.04, a/c 0.2 ... 2, a/t 0.2, 0.5 | finite element table of [18] | tension -3 ... +11 % (above at the deepest point for a/c 0.2 ... 0.4, a/t = 0.5); bending -0.05 ... +0.11 |
| Embedded crack, tables K4, K5 of [13], centred, membrane | equation of [14] eq. 3-11, a/c 0.125 ... 1, 2a/t 0.1 ... 0.5 | 1 % |
| Cylinder tables of [13] | printed cells: K7 (Ri/t = 10, l/a = 5, a/t = 0.5) 1.058; (4, 2, 0.2) 0.643; K13-1 (Ri/t = 5, l/t = 10) 2.396, 0.987; K21-1 (Ri/t = 10, lm/Rm = 0.4) 1.583, 0.649 | exact |
| Axial through crack, K13, K14, mean of the tips | Folias factor sqrt(1 + 1.255 l^2 - 0.0135 l^4), l = c / sqrt(Rm t) (Erdogan and Kibler), Ri/t 5 ... 100, l 0.4 ... 2.1 | -4.1 ... +3.5 % |
| Circumferential outside crack, K18, K19 | finite element table 1 of [16], R/t = 10, a/c 0.6 ... 1, a/t 0.2, 0.5 | -1 ... +7 % |
| Bar, surface crack, a/c = 0.8, a/D = 0.2 | table 3 of [16]: tension 1.131, 1.200, bending 0.830, 1.028 | exact |
| Bar, circumferential crack (Tada), a/R 0.1 ... 0.8 | [13] K26 | tension 3 %, bending 4 % |
| Two cracks at a hole, a/R 1.02 ... 4, fit [17] | boundary collocation of [19] table I | 0 ... -3.6 % |
| One crack at a hole | 3.39 short, 0.707 long | 1 % |
| Weld toe, a/B = 0.01, a/2c = 0.05, L/B = 2 | M_k 2.01 at the deepest point (the 2D solution of [20]: 2.56) | 0.02 |

- An outside `start` of a cylinder swaps the tips and the sign of the bending.
- Weld toe: also M_k >= 1, 1 for a deep crack, and the product with the plate solution. Only these properties are tested: no
  published table of the 3D fits was found.

FAD, reference stress and growth:

| Case | Reference | Deviation at most |
|---|---|---|
| Option 1 line | mu, N, the branch above L_r = 1, its continuity and the cut-off as quoted in [7]; f(1) = 0.5586 for mu = 0.6 | exact |
| Annex P: surface flaw, W above and below 2 (c + t); through flaw | equations A.1, A.2 of [8] | exact |
| Edge crack, free to bend | plastic hinge: 482.84 MPa at a/t = 0.5, sigma_m = 100; 1.28 x the restrained value at a/t = 0.2 | exact |
| Bar, shallow surface crack | plastic round section: sigma_m, and 3 pi / 16 of the elastic sigma_b | 0.1 % |
| Load factor | the scaled point lies on the FAD line | exact |
| Worked example of [10] | zeta = 0.0698 (= alpha), L_r = 0.384 | exact to the printed digits |
| Paris, through crack | integral of da / (C (dS sqrt(pi a))^m) | 1e-6 |
| Growth stopped by the FAD | ends at the critical size | 0.2 % |
| Edge crack of [9], 2 -> 10 mm, 100 MPa, C = 2e-13 (N, mm), m = 3, Y = 1.12 | 500 000 cycles | 1 % (Tada's Y is 1.122 ... 1.125) |
| Growth at the surface point only | step integration of both points | 5 % |
| Command on a cantilever plate | membrane 100 MPa, bending 150 MPa of the section from the FE path | 2 % |

- Worked example of [10]: plate t = 40, W = 500 mm, surface crack a = 9, 2c = 36 mm. Primary membrane 100 MPa, R_p0.2 = 280 MPa.
  Its K comes from the tables of the handbook. It assesses on the R6 Rev. 3 line (0.978 at L_r = 0.384); the Option 1 line gives
  0.964.
- Every solution gives a FAD point, a critical size and a growth history that ends at the limit, the FAD line or the validity
  range. Two-point solutions grow in a and c.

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
