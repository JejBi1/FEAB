# Calculators: sections, beams, columns

A calculator gives the closed-form result of one member in milliseconds, without a mesh. The command `calculator_kinds` lists
the calculators and their inputs, `calculate` runs one. Other calculators:
- bolts, bolt groups, welds, plates: [analytic_joints](analytic_joints.md);
- fatigue life: module [feab-fatigue](../../../modules/feab-fatigue/docs/fatigue_life_en.md);
- machine parts (`press_fit`, `helical_spring`, `bonded_lap`, `snap_fit`, `friction`, `key_spline`, `pin`, `rivet`, `flange`,
  `hardness`, `shaft`, `critical_speed`, `rolling_bearing`): module [feab-machine](../../../modules/feab-machine/docs/en.md).

Every result has the same form:

| Field | Content |
|---|---|
| `results`, `units` | values and their units |
| `method`, `validity` | formulas, assumptions, limits of the method |
| `warnings` | what is risky in this case |
| `checks` | rows with `key` (for programs), `title`, `demand`, `limit`, `utilization`; `counts` false = informative only |
| `self_check` | control calculations with `value`, `limit`, `ok` |
| `ok` | true only when every self-check passes; it says nothing about the utilization |

Units: mm, N, MPa, N mm. Signs of the straight beams: x to the right, loads and the deflection w positive downwards, M positive
for tension at the bottom (sagging), reactions positive upwards.

## section

### Purpose
Properties and mass per length of an EN profile or a parametric shape, in its principal axes: y strong, z weak, origin at the
centroid.

### Method
Give a `profile` ([profile_data](#profile_data)), or a `shape` (`rect`, `circle`, `tube`, `rhs`, `i`, `tee`, `channel`, `angle`,
or `sheet_channel` for a U bent from sheet) with its dimensions `dims`.

- Doubly symmetric shapes: closed formulas. U, L, T and the mono-symmetric welded I: integration of the outline by Green's
  theorem, exact for a polygon.
- Principal axes: alpha = 0.5 atan2(-2 I_yz, I_y0 - I_z0), Iy and Iz from the Mohr circle.
- Plastic modulus: W_pl = 2 integral_{z >= c} z dA, c the equal-area axis, the outline clipped at c [5].
- Warping constant I_w: t_f b^3 (h - t_f)^2 / 24 for the I section, thin-walled for U, L, T.
- Mass per length: A rho 1e6 [kg/m], `density` 7.85e-9 t/mm^3 (steel) by default.

| Section | Torsion constant I_t |
|---|---|
| rectangle | Saint-Venant series [4], 50 terms |
| rolled I | 2/3 (b - 0.63 t_f) t_f^3 + h_w t_w^3 / 3 + 2 alpha D^4 (junctions) [3] |
| L, U, T | strips by Roark [1] plus a junction term |
| `sheet_channel` | L t^3 / 3 (thin-walled) |
| RHS, SHS | t^3 h_p / 3 + 2 K A_h, annex of EN 10219-2 [6] |

Less exact: W_t of an open shape is nominal, I_t / t_max. Against FE, I_w of U is within +-8 %, the shear centre of U, L, T
within 3-7 %.

### Why this option
Closed formulas are exact and fast; the outline integration checks them. A finite element section solver would need its own
mesher, and the standard shapes do not need it.

### Internal procedure
- Rounded corners: 32 segments per quarter circle (area error below 1e-5). W_pl of a circle: a 1024-point polygon.
- The junction term of L, U, T is a cubic fit in rho = r / t for a table of tau = t_w / t_f. It is calibrated against FE of
  sectionproperties 3.10 [7] (tri6, mesh t^2/25; fit error below 1e-3 t^4).

### Checks
- Self-check: A, Iy, Iz, W_pl,y, W_pl,z by formula against the outline of the same shape (2e-4); Iz <= Iy; A_v <= A; all moduli
  positive.
- Refused: an unknown shape or dimension (the message lists the known ones); a mono-symmetric I with root radii.

### Validation
`tests/test_analytic_sections.py`, catalogue tables of ArcelorMittal and EN 10219-2 / 10210-2:

| Case | Limit |
|---|---|
| tables: A, Iy, Iz / I_t / mass | 1 % / 3 % / 1.2 % |
| tables: I_w, W_pl,y, W_pl,z, W_el,y, A_v,z | 1 % |
| closed formulas against the outline | 2e-4 |
| rectangle in torsion, Timoshenko and Goodier: J / W_t | 2e-3 / 4e-3 |
| outline of circles: A, I / W_pl | 1e-14 / 1e-4 |
| IPE 200: A / mass 22.36 kg/m (`tests/test_analytic_calculators.py`) | 1e-4 / 1e-3 |

### Sources
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, New York, 2012. ISBN 978-0-07-174247-4.
2. EN 1993-1-1:2005 Eurocode 3: Design of steel structures - Part 1-1, clause 6.2.6 (shear area).
3. I. A. El Darwish, B. G. Johnston: Torsion of structural shapes. Journal of the Structural Division, ASCE 91 (ST1), 203-227, 1965.
4. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, 1970. (book not read; the rectangle
   coefficients are confirmed in [8] and [9])
5. I. E. Sutherland, G. W. Hodgman: Reentrant polygon clipping. Communications of the ACM 17 (1), 32-42, 1974.
6. EN 10219-2:2019 Cold formed welded steel structural hollow sections - Part 2: Tolerances, dimensions and sectional properties.
7. sectionproperties (calibration of the junction terms), version 3.10. https://github.com/robbievanleeuwen/section-properties (not verified)
8. J. Leinveber, P. Vávra: Strojnické tabulky, 6th edition. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, p. 38: the coefficients alpha (W_t = alpha h b^2) and gamma (I_t = gamma h b^3)
   of the rectangle for h/b = 1 to 10. FEAB gives the same three digits (checked 29. 11. 2026).
9. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, pp. 450-451, table 5.5: I_t and W_t of the circle, the tube,
   the ellipse, the square (0.1406 a^4, 0.208 a^3), the rectangle approximation and thin open sections. They agree with FEAB.

## profile_data

### Purpose
The dimension tables of the EN rolled and hollow profiles, `feab/analytic/data/profiles_en.json`.

### Method
The file holds dimensions only; [section](#section) calculates all properties from them.

| Family | Rows | Standard |
|---|---|---|
| IPE | 18 | EN 10365:2017 |
| HEA, HEB, HEM | 24, 19, 19 | EN 10365:2017 (formerly Euronorm 53-62) |
| UPE | 14 | EN 10365:2017 (DIN 1026-2), parallel flanges |
| UPN | 16 | EN 10365:2017 (DIN 1026-1), inner flange slope 8 % (h <= 300) / 5 % (h > 300) |
| L equal, L unequal | 41, 27 | EN 10056-1:2017, r2 = r1 / 2 |
| CHS | 87 | EN 10219-2 / EN 10210-2 |
| SHS, RHS | 67, 41 | EN 10219-2:2019 cold-formed; hot-finished (suffix HF) by EN 10210-2:2019 from size 40 |

- Names: "IPE 200", "HE 200 B", "U 200" (= UPN), "L 50x5", "CHS 60.3x4", "SHS 100x5 HF". "×", "*", "Ø", a decimal comma and
  missing spaces are accepted.
- A CHS, SHS or RHS outside the series is calculated from its dimensions, with a note in `source`.
- An I, U or L section must be in the tables: its fillet radii are not known otherwise.

### Why this option
Dimensions are the data of the standards. Calculated properties agree with the catalogue to about 1 % and follow one method
for all families.

### Internal procedure
- Corner radii of cold-formed hollow sections: r_o = 2t (t <= 6), 2.5t (t <= 10), 3t above; r_i = r_o - t. Hot-finished:
  r_o = 1.5t, r_i = t.
- UPN: the flange thickness t_f is at b/2 (h <= 300) or at the middle of the outstand (h > 300), as DIN 1026-1.
- The radii of unequal angles are less certain (effect on A below 0.5 %).

### Checks
A test requires a standard for every family.

### Validation
`tests/test_analytic_sections.py`: the catalogue values as in [section](#section), and the areas of the whole series.

### Sources
1. EN 10365:2017 Hot rolled steel channels, I and H sections - Dimensions and masses.
2. EN 10056-1:2017 Structural steel equal and unequal leg angles - Part 1: Dimensions.
3. EN 10219-2:2019 Cold formed welded steel structural hollow sections - Part 2: Tolerances, dimensions and sectional properties.
4. EN 10210-2:2019 Hot finished steel structural hollow sections - Part 2: Tolerances, dimensions and sectional properties.
5. DIN 1026-1 and DIN 1026-2, hot rolled steel channels (sloped and parallel flanges). (editions not verified)
6. ArcelorMittal: Sections and Merchant Bars, product catalogue (reference values of the tests). (not verified)
7. J. Leinveber, P. Vávra: Strojnické tabulky, 6th edition. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, pp. 296-297 (ČSN 42 5553 IPE; ČSN 42 5570 U with a flange
   slope of 8 %): A, J_x, J_y, W_x and W_y of IPE 80, 200, 360 and U 80, 100, 200, 300 agree with the values that FEAB
   calculates from its dimensions within 0.6 % (the book gives 3 digits; checked 29. 11. 2026).

## shear_areas

### Purpose
A section has two different shear areas:
- A_v for the shear resistance (`Av_y`, `Av_z`);
- A_s for the shear stiffness, the Timoshenko deformation (`As_y`, `As_z`).

### Method
A_v by EN 1993-1-1:2005, 6.2.6(3), with eta = 1.0 (on the safe side) [1]:

| Shape | A_v along the depth z |
|---|---|
| rolled I | A - 2 b t_f + (t_w + 2r) t_f, at least eta h_w t_w |
| rolled U | A - 2 b t_f + (t_w + r) t_f |
| welded I, U bent from sheet | h_w t_w |
| rolled T; welded T | 0.9 (A - b t_f); (h - t_f) t_w |
| L | h t |
| RHS | A h / (b + h) |
| tube; solid | 2A / pi; A |

Along the width y: I and U A - h_w t_w, T b t_f, L b t, RHS A b / (b + h).

A_s is the elastic value where a closed form exists: rectangle 5/6 A, circle 0.9 A, tube k A by Cowper [2] with nu = 0.3 (not
the nu of the material):

```
k = 6 (1 + nu)(1 + m^2)^2 / ((7 + 6 nu)(1 + m^2)^2 + (20 + 12 nu) m^2)        m = d / D
```

The stiffness takes A_s, or A_v for the shapes without A_s:
- frames: 5/6 A when the value is zero; infinite with `shear` false (Euler-Bernoulli);
- `column`, `ring`: a given `A_s` first; 5/6 A when there is only an area;
- `beam`: a given `A_s` first; with `I` instead of a section `A_s` is required.

### Why this option
- A_v is a plastic resistance area, not a stiffness. For a thin round tube A_v = 0.637 A, but the elastic value is 0.53 A.
- For thin-walled I, U and RHS the web area A_v is the usual approximation of the shear stiffness.

### Internal procedure
Unsymmetric shapes in rotated principal axes take min(A_v,y, A_v,z) for both axes (an approximation).

### Checks
Self-check of `section`: A_v <= A.

### Validation
- `tests/test_analytic_sections.py`: RHS, circle and tube.
- `tests/test_frame_cases.py`: a cantilever and a simple beam with these shear areas in the reference (1e-9).

### Sources
1. EN 1993-1-1:2005 Eurocode 3: Design of steel structures - Part 1-1, clause 6.2.6(3).
2. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
3. ArcelorMittal: Resistance to transverse force tables (Blue Book). https://orangebook.arcelormittal.com/node/168

## torsion_section

### Purpose
Saint-Venant torsion of a section: torsion constant I_t, torsion modulus W_t, largest shear stress and its location, twist,
and the shear flows of closed thin-walled sections.

### Method
`T` is the torque; `G` and `length` give the twist theta = T / (G I_t), phi = theta L.

| Shape | I_t | Largest shear stress |
|---|---|---|
| `circle` [1] | pi d^4 / 32 | T / W_t, W_t = pi d^3 / 16 |
| `tube` [1] | pi (D^4 - d^4) / 32 | T / W_t, W_t = I_t / (D/2) |
| `ellipse`, semi-axes a >= b [1] | pi a^3 b^3 / (a^2 + b^2) | 2 T / (pi a b^2), at the ends of the minor axis |
| `open`, strips L x t | sum L t^3 / 3 | T t / I_t |
| `closed`, one cell | 4 A^2 / (integral ds / t) | q / t, q = T / (2 A) |

`rectangle` a >= b, n odd, the largest stress in the middle of the long sides [1]:

```
I_t = a b^3 / 3 [1 - 192 b / (pi^5 a) sum tanh(n pi a / 2b) / n^5]
tau_max = T b / I_t [1 - 8 / pi^2 sum 1 / (n^2 cosh(n pi a / 2b))]
```

An open strip has `free_ends` 0, 1 or 2 for the end correction of Roark [2] (0 = none).

`closed` with more cells (Bredt-Batho) [3]: give the areas inside the wall mid-lines, and for every wall its length, thickness
and the cells on both sides (0 = outside):

```
sum (q_i - q_j) s / t = 2 A_i G theta        for each cell i
T = sum 2 A_i q_i,   I_t = T / (G theta)
```

The stress of thin walls is the mean over the thickness. Not covered, and the result says so: stress peaks at re-entrant
corners and junctions, restrained warping.

### Why this option
The series and the closed forms are exact within Saint-Venant theory. The Bredt-Batho equations give the shear flow of each
wall of a multi-cell box.

### Internal procedure
The rectangle series has 200 odd terms by default (`terms`). The program compares it with twice as many.

### Checks
Self-check:
- circle: I_t = Iy + Iz (1e-14); ellipse and rectangle: I_t <= Iy + Iz;
- rectangle: n against 2n terms (I_t 1e-9, W_t 1e-8), and the approximation of Roark (5e-3);
- tube: Bredt / exact value = 1 / (1 + (t / 2 r_m)^2) (1e-12);
- open: the end correction only reduces I_t;
- closed: the cell equations, T = sum 2 A q, one cell I_t = 4 A^2 / integral ds/t (1e-12).

Warnings: a strip with L < 10 t; a tube with t / D >= 0.1 (I_t is exact, Bredt is only a comparison).

Refused: a wall of a tube >= D/2, a wrong cell number, a cell without walls, cells that do not close to the outside.

### Validation
`tests/test_analytic_torsion.py`:

| Case | Deviation or limit |
|---|---|
| rectangle, h/b = 1, 1.5, 2, 3, 5, 10, against Timoshenko & Goodier and Strojnické tabulky p. 38 (I_t is gamma there); square 0.208 / 0.1406 | 6e-4 |
| rectangle against `section` (50 terms) | 1.2e-7 |
| thin strip | limit 1 - 0.630 b/a |
| tube against `section` | 1e-12 |
| box 100 x 50, walls 4 / 2 | 4 A^2 / integral ds/t |
| square box against RHS of `section`, which adds t^3 h_p / 3 | -0.48 % |
| two equal cells | no flow in the middle web |

### Sources
1. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, 1970, chapter 10 (sections 104 to 109).
   (section numbers not verified)
2. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, 2012,
   table 10.7. (book not read; the same approximation is in [5], p. 451)
3. T. H. G. Megson: Aircraft Structures for Engineering Students, 4th edition. Elsevier, 2007, chapter 18 (torsion of
   closed multi-cell sections). (chapter number not verified)
4. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition, Albra, Úvaly 2017, ISBN 978-80-7361-111-8, page 38 (coefficients
   alpha, beta, gamma for torsion of rectangular sections; used for the cross-check only).
5. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, pp. 450-451, table 5.5: circle, tube, ellipse, square
   (0.1406 a^4, 0.208 a^3), rectangle a b^3 [1/3 - 0.21 b/a (1 - b^4 / (12 a^4))] (the same formula as the Roark check of
   FEAB), the box section (Bredt) and thin open sections (I_t = 1/3 sum t^3 b, W_t = sum t^3 b / (3 t_max)). All agree
   with FEAB (checked 29. 11. 2026).

## beam

### Purpose
One-span beam of constant EI: reactions, V, M, rotation and deflection with their extremes.

### Method
- Ends `left`, `right`: free (V = M = 0), pinned (w = M = 0, default), fixed (w = phi = 0), guided (phi = V = 0).
- `inner`: pinned supports inside the span. `settlement`: one value per support, from the left.
- Stiffness: `I`, or a `section` with `axis` (y = strong).
- Loads: `force`, `moment` (M jumps by +C), `distributed` (linear from the value at x to `value_end` at `end`; a part beyond the
  beam is cut).

Macaulay functions [2]: every load is a term m <x - a>^k / k! of M(x). A small linear system of the boundary conditions gives V,
M, phi, w at x = 0 and the reactions of the interior supports (Roark table 8.1 [1]).

`shear` true (default false) makes a Timoshenko beam [3] with the [shear area](#shear_areas) A_s and, unless `G` is given,
G = E / (2 (1 + nu)), nu 0.3:

```
EI phi' = -M,   w' = phi + V / (G A_s)
```

### Why this option
A closed form is exact for any combination of point forces, moments and linear distributed loads.

### Internal procedure
- Diagrams: 201 points, the load positions, and both limits at every jump of V or M.
- The extremes of M, phi and w are refined by 4 rounds of 33 points.

### Checks
- Self-check to 1e-9 of the load scale: force balance, moment balance about x = 0, w at every support = its settlement,
  phi = 0 at a clamp.
- Warning: EI / (G A_s L^2) above 0.1 (low slenderness, large shear term).
- Refused: a mechanism (rank tolerance 1e-10 of the largest entry), a load or interior support outside the beam, `end` <= x, a
  wrong number of settlements.

### Validation
`tests/test_analytic_beams.py`:

| Case | Limit |
|---|---|
| simple, cantilever, fixed, propped; point, uniform and triangular loads, against handbook formulas | 1e-12 |
| superposition | 1e-11 |
| Timoshenko beam against formulas / against an ODE solution | 1e-12 / 1e-7 |

### Sources
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, 2012 (table 8.1).
2. W. H. Macaulay: A note on the deflection of beams. Messenger of Mathematics 48, 129-130, 1919. (pages after 129 not verified)
3. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
4. J. Leinveber, P. Vávra: Strojnické tabulky, 6th edition. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, pp. 44-45: reactions, moments, end rotations and deflections
   of cantilevers and simple beams (point force, uniform load, end moment). FEAB agrees to 1e-15 (checked 29. 11. 2026).
   The book value y_max = 0.0642 M l^2 / EI at x = 0.422 l for an end moment is rounded (exact 1 / (9 sqrt 3) = 0.06415
   at 0.4226 l).
5. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, pp. 438-443, table 5.3: the same cases and the propped
   cantilever with an end moment (R = 1.5 M_0 / l, w_max = M_0 l^2 / (27 EJ), phi_A = M_0 l / (4 EJ)). FEAB agrees.

## continuous_beam

### Purpose
Beam over several spans, also with overhangs: support moments, reactions, diagrams.

### Method
1. The three-moment equation of Clapeyron [1] gives the support moments (`support_moments`): the rotation is continuous over
   every interior support and zero at a clamped end.
2. Each span is then a simple span with its two support moments, solved as in [beam](#beam).
3. An overhang is a cantilever at its support, moved by the settlement and the rotation of that support.

- `I` is one value, or one per span; an overhang takes that of the next span.
- x of the loads starts at the left end, including the overhang. A point force or moment exactly over a support goes into it.
- End supports: pinned or fixed; an overhang only with a pinned end.
- Shear deformation is not included (Euler-Bernoulli).

### Why this option
The equation is exact for Euler-Bernoulli beams, with only n + 1 unknown support moments for n spans.

### Internal procedure
101 points per segment.

### Checks
The self-check of [beam](#beam) (1e-9).

### Validation
`tests/test_analytic_beams.py`:

| Case | Limit |
|---|---|
| two and three spans, uniform load: -qL^2/8, -qL^2/10 | 1e-12 |
| against the Macaulay solution of `beam` | 1e-9 |
| EI per span: settlements / rotation of a clamp | 1e-9 / 1e-12 |

An overhang with a clamp: `tests/test_analytic_calculators.py`.

### Sources
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, 2012.
2. S. P. Timoshenko: Strength of Materials, Part I, 3rd edition. Van Nostrand, 1955 (three-moment equation). (book not
   read; the results are confirmed in [3])
3. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, pp. 442-443, table 5.3: two equal spans with a uniform load
   on both spans or on one span, and with a centre force in both spans or in one span. The reactions, the support moment
   and M_max agree with FEAB to all printed digits (for example R_B = 1.25 q l, M_B = -0.125 q l^2, checked 29. 11. 2026).
   The book deflections are 0 to 4 % below the FEAB maxima: for a uniform load on both spans the book gives the mid-span
   value 0.00520 q l^4 / EJ = q l^4 / (192 EJ); the maximum is 0.005416 q l^4 / EI at 0.4215 l from the end support.

## curved_beam

### Purpose
Stress in a bar curved in its plane under the moment M and the axial force N (Winkler-Bach).

### Method
Input: a section, the centroid radius `R` or the inner fibre radius `r_inner`, and `radial` (`+z`, `-z`, `+y`, `-y`; default
`+z`), the section axis that points away from the centre of curvature. N > 0 is tension, M > 0 increases the curvature [1, 2]:

```
sigma(r) = N / A + M (r - r_n) / (A e r)
r_n = A / integral dA / r,   e = R - r_n
```

The program calculates e in a form that stays exact also for R / h -> infinity:

```
Q = integral (r - R)^2 / r dA,   integral dA / r = A / R + Q / R^2,   e = R Q / (A R + Q)
```

Results: sigma_i and sigma_o at the inner and outer fibre, the values of a straight bar, and the factors K_i, K_o.

**Thin flanges or walls (I, U, T, L, tube, RHS) with R / h < 20: the result is not on the safe side.** The radial force bends the
flanges across the bar (Bleich), which Winkler-Bach does not have. The real stress can be several times higher. The program
warns; check the part by FE.

### Why this option
- Winkler-Bach is the standard result for thick curved bars. The formula of a straight bar underestimates the inner stress.
- The width comes from the whole outline with its holes. A tube taken as a solid circle would give +7 % at the inner and -6 %
  at the outer fibre.

### Internal procedure
The integrals use 16-point Gauss on strips no wider than r / 2, so 1/r is integrated to round-off.

### Checks
- Self-check by a midpoint quadrature with 20 000 points: area 1e-5, neutral axis 1e-5 of h, resultants N and M of the
  stress 1e-4 of the load scale.
- Warning: R / h > 10, the formula of a straight bar is sufficient.

### Validation
`tests/test_analytic_curved.py`, the tube in `tests/test_analytic_calculators.py`:

| Case | Value | Limit |
|---|---|---|
| rectangle, Roark | K_i = 1.52, K_o = 0.73 | 0.005 |
| r_n against closed forms | | 1e-12 |
| large radius: e = I / (A R) | | 1e-7 |
| tube 60 x 3, R = 100 | K_i = 1.2046, K_o = 0.8575 (solid circle 1.2885 / 0.8092) | 1e-4 |

### Sources
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, 2012 (chapter 9, curved beams).
2. A. P. Boresi, R. J. Schmidt: Advanced Mechanics of Materials, 6th edition. Wiley, 2003 (curved beams). (book not read;
   the factors K_i agree with the chart of [3])
3. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, pp. 446-447: sigma_max = k M e / J, eq. (47), with k from the
   chart of figure 5.24 (I sections, rectangles, circles and tubes against 2c/R). Read from the chart (29. 11. 2026):
   rectangle 2c/R = 1.0: k = 1.5, 2c/R = 1.5: k = 2.3; solid circle 2c/R = 1.0: k = 1.6. FEAB K_i: 1.523, 2.273, 1.616.
   The agreement is within the reading accuracy of the chart (about 0.05).

## beam_torsion

### Purpose
A beam or shaft in bending and torsion, for example between bearings with gears or pulleys: diagrams of M and T, stresses, the
governing section, deflection, twist, and a check against the yield strength.

There are no notch factors: for the fatigue of a shaft with shoulders, grooves or keyways use the `shaft` calculator (DIN 743).

### Method
Bending: the supports and loads of [beam](#beam), about the section `axis` (default y). Torsion: torques T_i at x_i, positive
about +x. `twist_held` is the end that holds the twist: left (default), right or both.

```
T(x) = -T_A - sum of T_i left of x
left:   T_A = -sum T_i          right: T_B = -sum T_i
both:   T_A = -sum T_i (L - x_i) / L        from phi(L) = 0, constant G I_t [1]
```

Stresses at x, and the twist from the held end:

```
sigma_b = |M| / W_el,   tau_t = |T| / W_t,   phi = integral T / (G I_t) dx
von Mises:  sigma_eq = sqrt(sigma_b^2 + 3 tau_t^2)    round shaft M_eq = sqrt(M^2 + 0.75 T^2)
Tresca:     sigma_eq = sqrt(sigma_b^2 + 4 tau_t^2)    round shaft M_eq = sqrt(M^2 + T^2)        [2]
```

- `criterion`: von_mises (default) or tresca. `E` is 210000 MPa by default.
- `Re` adds the check sigma_eq <= Re / `safety` (1.5) and the result `safety_factor`.
- In a section that is not round, the largest bending and torsional stresses act at different points. Their combination is on
  the safe side, and the result says so.
- The shear stress of V is left out (slender member).

### Why this option
Beam theory and Saint-Venant torsion are exact for a slender prismatic member. At the surface of a round section both stresses
act at the same point.

### Internal procedure
The stresses are evaluated at the points of the beam diagrams and on both sides of every torque.

### Checks
- Self-check: the equilibrium of the beam; T_A + T_B + sum T_i = 0 (1e-9); held at both ends, phi(L) = 0 (1e-6 of the largest
  twist).
- Warnings: a section that is not round; no torque.
- Refused: a torque outside the member.

### Validation
`tests/test_beam_torsion.py`, against hand values:
- round shaft with a force and a torque: M = F a b / L, tau = 16 T / (pi d^3), sigma_eq by von Mises and Tresca;
- both ends held: T_A = -T (L - a) / L;
- twist: T a / (G I_t).

### Sources
1. S. P. Timoshenko: Strength of Materials, Part I, 3rd edition. Van Nostrand, 1955, chapter IX (torsion, statically
   indeterminate shafts). (chapter number not verified)
2. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition, Albra, Úvaly 2017 (combined bending and torsion, equivalent
   stress by HMH and by the largest shear stress). (page not verified)

## column

### Purpose
Buckling of a column in compression:
- the elastic (Euler) force F_cr;
- the design resistance N_b,Rd of a steel member by EN 1993-1-1: give `curve` and `fy`;
- the critical stress by regime (Euler, Tetmajer, short column) as in the Czech handbooks [3, 4], for machine parts and
  materials without an EN curve: give `tetmajer`.

### Method
Euler with the effective length L_cr = beta L, and the shear correction of Engesser (option) [2]:

```
F_cr = pi^2 E I / (beta L)^2        with shear: F_cr / (1 + F_cr / (G A_s))
```

| `case` | fixed-free | pinned-pinned (default) | fixed-pinned | fixed-fixed |
|---|---|---|---|---|
| beta | 2 | 1 | pi / 4.4934 = 0.699 | 0.5 |

A given `beta` replaces the table. With a section and no axis, the weaker axis is taken.

EN 1993-1-1, 6.3.1.2 [1], `gamma_M1` 1.0 by default:

```
lambda_rel = sqrt(A f_y / F_cr)
Phi = 0.5 (1 + alpha (lambda_rel - 0.2) + lambda_rel^2)
chi = 1 / (Phi + sqrt(Phi^2 - lambda_rel^2)) <= 1        chi = 1 for lambda_rel <= 0.2
N_b,Rd = chi A f_y / gamma_M1
```

| `curve` (table 6.1) | a0 | a | b | c | d |
|---|---|---|---|---|---|
| alpha | 0.13 | 0.21 | 0.34 | 0.49 | 0.76 |

**Open sections (L, T, U) with a `curve`: torsional and torsional-flexural buckling (EN 1993-1-1, 6.3.1.4) are not checked, so
N_b,Rd of a short column can be too high.** The program warns.

Regimes [3, 4], with lambda = L_cr / i, F_k = sigma_k A, `safety` = F_k / N_Ed:

| Slenderness | Regime | sigma_k |
|---|---|---|
| lambda >= lambda_p | Euler | F_cr / A |
| lambda_0 <= lambda < lambda_p | Tetmajer | a - b lambda + c lambda^2; above f_y: short, f_y |
| lambda < lambda_0 | short | f_y |

Materials of Strojnické tabulky p. 37 [3] (a, b, c in MPa; lambda_p = upper end of the range; lambda_0 = "check on plain
compression for lambda below"; f_y default = lower end of the R_e range of the book):

| `tetmajer` | Row of the book | a | b | c | lambda_0 | lambda_p | f_y default |
|---|---|---|---|---|---|---|---|
| steel_11373 | Ocel 11 373 | 289 | 0.82 | 0 | 60 | 100 | 200 |
| steel_11500 | Ocel 11 500 | 335 | 0.62 | 0 | 60 | 100 | 260 |
| steel_class17 | Ocel tř. 17 | 589 | 3.82 | 0 | 22 | 86 | 380 |
| grey_cast_iron | Litina | 776 | 12 | 0.053 | 0 | 80 | - |
| softwood | Dřevo jehličnaté, along the grain | 29.3 | 0.194 | 0 | 0 | 100 | - |
| hardwood | Dřevo bukové a dubové, along the grain | 37.5 | 0.275 | 0 | 0 | 100 | - |

Other materials: `tetmajer` "custom" with tet_a, tet_b, tet_c, lambda_0, and lambda_p or sigma_p
(lambda_p = pi sqrt(E / sigma_p)).

### Why this option
Euler with effective lengths is the textbook result, and the chi curves are the design rule for steel members. Below the
proportional limit the Euler force is too large; there the handbooks [3, 4] use the Tetmajer line, a short empirical rule.

### Internal procedure
- The chi curves are for steel members only; `validity` says so.
- 4.493409457909064 is the first root of tan x = x.
- The regimes only add results; the Euler and EN results do not change. In the Euler regime F_k includes the correction of
  Engesser when it is on.
- Page 50 of [3] repeats the table with "776 - 12 lambda - 0.053 lambda^2" for cast iron, steel "11 423" for 11 373 and
  "legovaná ocel 22 to 86". FEAB uses p. 37: the sign + gives sigma_k(80) = 155.2 MPa = Euler with E = 100.6 GPa. The sign -
  gives a negative stress.

### Checks
- The rows N_Ed <= F_cr (without a curve) and N_Ed <= F_k are informative only (`counts` false): F_cr and F_k are not design
  resistances. The books take a safety of 1.5 to 4 for F_k.
- Self-check (1e-12): F_cr,Euler L_cr^2 / (pi^2 E I) = 1; chi^2 lambda_rel^2 - 2 Phi chi + 1 = 0.
- Warning: sigma_cr > f_y, the column yields before it buckles elastically.
- Warning: a jump between two regimes above 2 %:

```
jump_lambda_p = sigma_Tetmajer(lambda_p) / sigma_Euler(lambda_p) - 1
jump_lambda_0 = sigma_Tetmajer(lambda_0) / f_y - 1
```

Refused with `tetmajer`:
- no area; lambda_0 > 0 without f_y; the custom fields together with a material of the book;
- custom: a missing coefficient, both or none of lambda_p and sigma_p, lambda_0 >= lambda_p, a line that is not positive and
  decreasing between lambda_0 and lambda_p.

### Validation

| Case | Result | Limit |
|---|---|---|
| Euler force; beta of fixed-pinned 0.6992 | | 1e-14; 1e-4 |
| bar d 40, steel 11 373, lambda 80 / 50 / 120 | Tetmajer 223.4 / short 235 / Euler 143.93 MPa | 1e-12 |
| the same without `tetmajer` | Euler and EN results equal bit for bit | |
| cast iron, lambda 40 | 380.8 MPa | |

Tests: `tests/test_analytic_beams.py` (first row), `tests/test_analytic_calculators.py` (also HEB 200 about z, refusals). The
books have no worked example for the table.

Jumps with the coefficients of the book (at lambda_0 the line of the steels is above the yield range, f_y governs):

| Material | At lambda_p | At lambda_0, default f_y |
|---|---|---|
| 11 373, E = 210 GPa | -0.13 % | +19.9 % |
| 11 500 | +31.7 % (the line fits E = 277 GPa) | +14.5 % |
| class 17 | -7.1 % | +32.9 % |
| cast iron, E = 100 GPa | +0.64 % | |
| softwood; hardwood, E = 10 GPa | +0.31 %; +1.3 % | |

### Sources
1. EN 1993-1-1:2005 Eurocode 3: Design of steel structures - Part 1-1: General rules and rules for buildings, clause 6.3.1 and table 6.1.
2. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2nd edition. McGraw-Hill, 1961 (section 2.17).
3. J. Leinveber, P. Vávra: Strojnické tabulky, 6th edition. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, p. 36 (Euler table: l_0 = 2 l, l, l / sqrt 2, l / 2; validity
   sigma_kr < sigma_u), p. 37 (Tetmajer-Jasinski equations for the inelastic range: the coefficient table above) and p. 50
   (limit slenderness lambda_m, the same table repeated).
4. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, p. 455, eq. (56) to (59) and figure 5.29 (l_red = 2 l, l, 0.7 l,
   0.5 l; Tetmajer sigma_kr = a - b lambda for lambda < lambda_m).
   Book check (29. 11. 2026): beta = 2, 1 and 0.5 agree exactly. For fixed-pinned the books use the approximation 0.7 [4]
   or 1 / sqrt 2 [3] (F_kr = 2 pi^2 E I / l^2). FEAB uses the exact 0.6992; its F_cr is 2.3 % larger than 2 pi^2 E I / l^2.
   The books limit the Euler formula to sigma_cr below the proportional limit sigma_u and use Tetmajer below lambda_m.
   FEAB has the regimes as an option (`tetmajer`). Table 5.7 of [4] (printed pp. 456 to 457) is not in the available scan;
   the coefficients are from [3].

## ring

### Purpose
A closed thin ring pinched by two opposite forces F: diameter changes and bending moments.

### Method
Castigliano on a quarter; the moment at the force follows from zero rotation on the symmetry axis (Roark table 9.2, case 1 [1]).
F > 0 presses the ring together, M > 0 increases the curvature, dD < 0 is a shorter diameter. Bending only:

```
at the force:      M_load = -F R / pi              dD_load = -(pi/4 - 2/pi) F R^3 / EI
90 degrees away:   M_side = F R (1/2 - 1/pi)       dD_perp = (2/pi - 1/2) F R^3 / EI       N = -F/2
```

The options `axial` and `shear` add their energy. They need a section or `A`.

### Why this option
The statically indeterminate ring has a closed form. The energy method adds the axial and shear terms without new formulas.

### Internal procedure
64-point Gauss-Legendre quadrature over the quarter; the whole ring is four quarters.

### Checks
Self-check: M_side - M_load - F R / 2 = 0 (1e-12); without `axial` and `shear` also dD_load and M_load against the closed forms
(1e-10).

### Validation
`tests/test_analytic_curved.py`: the Roark coefficients 0.1488 / 0.1366 to 2e-4, the closed forms to 1e-12, a ring = two arcs to
1e-12.

### Sources
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, 2012 (table 9.2).
2. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, p. 448, table 5.4: M_A = -0.3183 F r and M_B = +0.1817 F r
   (the FEAB values -1/pi and 1/2 - 1/pi), radial displacements -0.0745 and +0.0685 F r^3 / EJ. FEAB gives -0.0744 and
   +0.0683 (half of dD). The general formula of the same table for n equal forces gives the FEAB values exactly with n = 2,
   so the two table numbers are rounded (checked 29. 11. 2026).

## natural_frequency

### Purpose
Fast natural frequencies of simple elements, for example to check a stiffness requirement of the launcher before the FE model
exists. You give the required frequency `f_required`: the program has no launcher data.

### Method

| `model` | Boundary conditions |
|---|---|
| `beam` (bending) | ends free, pinned, fixed, guided (default fixed - free) |
| `bar` (axial) | ends fixed or free |
| `circular_plate` | edge clamped (default) or simply supported |
| `rect_plate` | simply supported |
| `spring_mass`, `dunkerley` | mass on a spring; partial frequencies f_i |

- `modes` is 3 by default (1 to 50), nu 0.3.
- Tip mass M at the right end: beam with a free or guided end, bar with a free end. Rotary inertia J: beam with a free or
  pinned right end.

Beam (Euler-Bernoulli) [1], xi = x / L. The determinant of the 4 x 4 boundary matrix is zero at the eigenvalues lambda_i:

```
w = A cos(lambda xi) + B sin(lambda xi) + C e^(-lambda xi) + D e^(-lambda (1 - xi))
f_i = lambda_i^2 / (2 pi L^2) sqrt(E I / m)
tip mass: EI w''' = -M omega^2 w        rotary inertia: EI w'' = J omega^2 w'
```

Bar in axial vibration [1]:

```
u = A cos(beta xi) + B sin(beta xi),   f_i = beta_i / (2 pi L) sqrt(E A / m)
tip mass: EA u'(L) = M omega^2 u(L)
```

Plates [1, 2] and systems [1]:

```
circular plate:     f = l^2 / (2 pi a^2) sqrt(D / (rho t))
  clamped           J_n(l) I_n+1(l) + I_n(l) J_n+1(l) = 0
  simply supported  J_n+1/J_n + I_n+1/I_n = 2 l / (1 - nu)
rectangular plate:  f_mn = pi / 2 ((m/a)^2 + (n/b)^2) sqrt(D / (rho t))
mass on a spring:   f = sqrt(k / m) / (2 pi)
Dunkerley:          1 / f^2 = sum 1 / f_i^2        a lower bound
```

Effective mass for a translation of the base; for a circular plate only of the axisymmetric modes:

```
(integral m w dx + M w(L))^2 / generalised mass
rectangular plate: 64 / (m^2 n^2 pi^4) of the total mass, odd m and n
```

Check: f_required <= f_1, MS = f_1 / f_required - 1.

- Rigid-body modes (frequency 0) are not listed; the result gives a warning.
- Modes of a circular plate with n >= 1 nodal diameters are double; the list gives each once. `lambda` is then l^2.
- A tip mass on a member with a fixed left end adds the upper bound `f_rayleigh`, in bending also the lower bound `f_dunkerley`.

### Why this option
The exact solution of the beam and plate equations is cheap, and one determinant covers all end conditions and the tip mass.
The effective mass tells how much mass a mode moves, which a launcher requirement uses.

### Internal procedure
- Roots of the beam: a scan in steps of 0.01 from lambda = 0.05, then Brent's method (1e-14). For a heavy tip mass or inertia
  the scan starts below the lower bound of Dunkerley, so it does not miss the first root.
- The basis with e^(-lambda xi) and e^(-lambda (1 - xi)) stays bounded, so high modes do not lose precision.
- Circular plate: the families n = 0, 1, 2 ... are added until the lowest root of the next one is above the last listed mode,
  so the listed modes are the lowest ones.

### Checks
Self-check:
- beam: singular value ratio of the boundary matrix at the roots (1e-8), mass orthogonality of the modes with tip mass and
  inertia (1e-5), lambda_1 against Blevins (1e-8);
- cantilever with a tip mass: Dunkerley <= f_1 <= Rayleigh; bar with a tip mass: beta tan beta = m L / M;
- circular plate: clamped l^2 = 10.2158 (1e-5), simply supported edge moment M_r(a) = 0 (1e-9), effective masses <= total mass;
- rectangular plate: effective masses of all modes = total mass (1e-2);
- Dunkerley: f <= min f_i.

Warnings: L / i < 20 (shear and rotary inertia are not included); t / span > 0.1 (thick plate).

### Validation
`tests/test_analytic_frequencies.py`:

| Case | Limit |
|---|---|
| lambda_1..3 of eight end conditions, Blevins table 8-1 | 1e-8 |
| cantilever: effective masses 0.6131 and 0.1883 of m L | 2e-4 |
| tip mass M = m L: lambda_1 = 1.24792 | 2e-5 |
| very heavy tip mass: lambda_1 | 1e-8 |
| bar with a tip mass: beta = 0.86033 | |
| circular plate, clamped: l^2 = 10.2158, 21.260, 34.877, 39.771; simply supported (nu 0.3): 4.935, 13.898 | 2e-3 |
| circular plate: 150 axisymmetric modes carry 0.995 of the mass | |
| IPE 200 cantilever, L = 4 m, against `frame_modal`: 4.0439 and 4.0442 Hz | measured -7e-5 (the frame has rotary inertia) |

### Sources
1. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979 (reprint Krieger 2001),
   table 8-1 (beams), tables 8-8 and 8-16 (tip mass), table 11-4 (rectangular plates). (table numbers not verified)
2. A. W. Leissa: Vibration of Plates, NASA SP-160. NASA, 1969, chapter 2 (circular plates, eq. 2.8, 2.15, table 2.1).
   (equation and table numbers not verified)
3. S. Dunkerley: On the whirling and vibration of shafts. Philosophical Transactions of the Royal Society A, vol. 185, 1894.
   (paper not read; the formula is confirmed in [4])
4. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, p. 190, eq. (135) (omega^2 = k / m) and p. 623 (Dunkerley
   1 / n_kr^2 = sum 1 / n_kr,i^2 for a shaft with several discs). Checked 29. 11. 2026.

## damping

### Purpose
Conversion between the measures of damping: the response analyses take zeta, eta or Rayleigh damping, test reports give Q or the
bandwidth.

### Method
Give exactly one value, or the two Rayleigh points. The result has all measures, or alpha [1/s] and beta [s].

| Measure | Relation to the damping ratio zeta |
|---|---|
| loss factor eta | zeta = eta / 2 |
| amplification Q | zeta = 1 / (2 Q) |
| half-power bandwidth f1 to f2 at f_n | zeta = (f2 - f1) / (2 f_n), small damping |
| logarithmic decrement delta | delta = 2 pi zeta / sqrt(1 - zeta^2) |
| Rayleigh, through (f1, zeta1) and (f2, zeta2) | zeta(w) = alpha / (2 w) + beta w / 2 |

### Why this option
One place converts all measures. The response analyses need only three.

### Internal procedure
`feab/analytic/damping.py`.

### Checks
- Self-check: the logarithmic decrement back to zeta, both Rayleigh points (1e-12).
- Refused: no value or more than one, zeta >= 1, equal Rayleigh frequencies.

### Validation
`tests/test_analytic_damping.py`: all five inputs of zeta = 0.02 give Q = 25; the Rayleigh pair.

### Sources
1. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998.
