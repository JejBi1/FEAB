# Calculators: sections, beams, columns

One entry per calculator kind of `feab.analytic.registry` (session commands `calculator_kinds` and `calculate`),
plus the entries `profile_data`, `shear_areas` and `fastener_data`. Each calculator runs in milliseconds.
The calculator `fatigue_life` is in the module [feab-fatigue](../../../modules/feab-fatigue/docs/fatigue_life_en.md).
The calculators of machine parts (`press_fit`, `helical_spring`, `bonded_lap`, `snap_fit`, `friction`, `key_spline`, `pin`,
`rivet`, `flange`, `hardness`, `shaft`, `critical_speed`, `rolling_bearing`) are in the module
[feab-machine](../../../modules/feab-machine/docs/en.md).

Every result is a JSON object with `results`, `units`, `method` (formulas and assumptions), `validity`, `warnings`,
`checks` (demand against a limit) and `self_check` (entries with `ok`). The result `ok` is true only when every
self-check entry passes. A check row carries `key`, `title`, `demand`, `limit`, `utilization` and `counts`
(false = informative only); no program logic decides by the text of a row.

Sign conventions of the straight beams: x to the right, loads positive downwards, deflection w positive downwards,
M positive for tension at the bottom (sagging), reactions positive upwards. Units mm, N, MPa, N mm.

## section

### Purpose
Properties of an EN profile or a parametric shape in its principal axes (y strong, z weak, origin at the centroid) and the mass per length.

### Method
- Doubly symmetric shapes (I with root radii, rectangle, circle, tube, RHS / SHS) use closed formulas.
- U, L, T and the mono-symmetric welded I use the integration of the outline by Green's theorem: for a polygon,
  A, the first moments and the second moments are sums over the edges of the cross products of the vertices.
  A circle ring is exact. Holes are rings with the opposite orientation.
- Principal axes: alpha = 0.5 atan2(-2 I_yz, I_y0 - I_z0); Iy, Iz = m +- R (Mohr circle).
- Plastic modulus W_pl: 2 integral_{z >= c} z dA, with c the equal-area axis found by bisection (at most 60 steps) and the
  polygon clipped by Sutherland-Hodgman [5].
- Torsion constant J (I_t): rectangle by the Saint-Venant series [4] (50 terms); rolled I as
  2/3 (b - 0.63 t_f) t_f^3 + h_w t_w^3 / 3 plus 2 alpha D^4 for the junctions [3]; L, U, T as strips (Roark) [1] plus a junction term;
  RHS / SHS by the annex formula of EN 10219-2: I_t = t^3 h_p / 3 + 2 K A_h [6].
- Warping constant I_w: I section t_f b^3 (h - t_f)^2 / 24; U, L, T thin-walled.

### Why this option
- Closed formulas are exact and fast; the outline integration is exact for polygons and checks the formulas.
- A finite element section solver (sectionproperties) would need its own mesher and a monkey-patch in FEA Studio; FEAB does not need it for the standard shapes.

### Internal procedure
- Rounded corners: 32 segments per quarter circle (area error below 1e-5).
- W_pl of a circle uses a 1024-point polygon.
- The junction term of L, U, T is a cubic fit in rho = r / t for a table of tau = t_w / t_f, calibrated against FE of
  sectionproperties 3.10 (tri6, mesh t^2/25; fit error below 1e-3 t^4). The calibration scripts are not in the repository.
- I_w and the shear centre of U, L, T are thin-walled values: against FE, I_w of U is within +-8 %, the shear centre within 3-7 %.
- W_t of open shapes is nominal: I_t / t_max.
- Shear areas: see `shear_areas`. Unsymmetric shapes in rotated principal axes take the smaller of both values for both.
- Mass per length = A rho 1e6 [kg/m], default rho = 7.85e-9 t/mm^3 (steel).

### Checks
Self-check: A, Iy, Iz, W_pl,y, W_pl,z by formula against the outline integration of the same shape (2e-4); Iz <= Iy;
Av <= A; all moduli positive.

### Validation
- `tests/test_analytic_sections.py::test_against_tables`: A, Iy, Iz to 1 %, I_t to 3 %, mass to 1.2 % of the catalogue tables (ArcelorMittal, EN 10219-2 / 10210-2).
- `test_against_tables_more`: I_w, W_pl,y, W_pl,z, W_el,y, A_v,z to 1 %.
- `test_closed_form_matches_outline`: 2e-4. `test_rect_saint_venant`: J to 2e-3, W_t to 4e-3 (Timoshenko and Goodier).
- `test_outline_circles_are_exact`: A, I to 1e-14, W_pl to 1e-4.
- `tests/test_analytic_calculators.py::test_calculate_section_and_beam`: A of IPE 200 to 1e-4, mass 22.36 kg/m to 1e-3.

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
The dimension tables of the EN rolled and hollow profiles in `feab/analytic/data/profiles_en.json`.

### Method
The file holds dimensions only; all properties are calculated by `section` from the dimensions.
Families and standards (as named in the file):

| Family | Rows | Standard |
|---|---|---|
| IPE | 18 | EN 10365:2017 |
| HEA, HEB, HEM | 24, 19, 19 | EN 10365:2017 (formerly Euronorm 53-62) |
| UPE | 14 | EN 10365:2017 (DIN 1026-2), parallel flanges |
| UPN | 16 | EN 10365:2017 (DIN 1026-1), inner flange slope 8 % (h <= 300) / 5 % (h > 300) |
| L equal, L unequal | 41, 27 | EN 10056-1:2017, r2 = r1 / 2 |
| CHS | 87 | EN 10219-2 / EN 10210-2 |
| SHS, RHS | 67, 41 | EN 10219-2:2019 cold-formed; hot-finished variants (suffix HF) by EN 10210-2:2019 from size 40 |

### Why this option
Dimensions are the data of the standards; calculated properties agree with the catalogue to about 1 % and follow one method for all families.

### Internal procedure
- Name parser: "IPE 200", "HE 200 B", "U 200" (= UPN), "L 50x5", "CHS 60.3x4", "SHS 100x5 HF"; it accepts "×", "*", a decimal comma and missing spaces.
- Corner radii of hollow sections: cold-formed r_o = 2t (t <= 6), 2.5t (t <= 10), 3t, r_i = r_o - t; hot-finished r_o = 1.5t, r_i = t.
- Tubes and hollow sections outside the series are calculated from their dimensions, with a note in `source`.
  I, U and L sections must be in the tables because their fillet radii are not known otherwise.
- The radii of unequal angles are less certain (effect on A below 0.5 %).
- UPN: the flange thickness t_f is at b/2 (h <= 300) or at the middle of the outstand (h > 300), as DIN 1026-1.

### Checks
`tests/test_analytic_sections.py::test_every_family_names_its_standard` requires a standard for every family.

### Validation
See `section` (catalogue values to 1 %) and `test_series_areas` (areas of the whole series).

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
Two different shear areas: A_v for the shear resistance and A_s for the shear stiffness (Timoshenko deformation).

### Method
- A_v (`Av_y`, `Av_z`): EN 1993-1-1:2005, 6.2.6(3) with eta = 1.0 (on the safe side) [1]:
  rolled I A - 2 b t_f + (t_w + 2r) t_f, but not less than eta h_w t_w; rolled U A - 2 b t_f + (t_w + r) t_f;
  rolled T 0.9 (A - b t_f); RHS A h / (b + h) along the depth; tube 2A / pi; solid sections A.
- A_s (`As_y`, `As_z`): the elastic Timoshenko area where a closed form exists: rectangle 5/6 A,
  circle 0.9 A, tube by Cowper [2]: k = 6 (1 + nu)(1 + m^2)^2 / ((7 + 6 nu)(1 + m^2)^2 + (20 + 12 nu) m^2), m = d / D.
- `SectionProps.shear_area(axis)` returns A_s when it exists, else A_v.

### Why this option
- A_v is a plastic resistance area, not a stiffness. For a thin round tube A_v = 0.637 A, but the elastic value is about 0.5 A
  (error C9 of the old FEA Studio solver). The tube now uses Cowper.
- For thin-walled I, U and RHS the web area A_v is the usual approximation of the shear stiffness.

### Internal procedure
- The frame element uses `shear_area`, and 5/6 A when it is zero; `Frame.shear` false gives A_s = infinity (Euler-Bernoulli).
- The beam and column calculators use the given A_s, else `shear_area`, else kappa A with kappa = 5/6.
- The Cowper factor of the tube uses nu = 0.3, not the nu of the material.
- Unsymmetric shapes in rotated principal axes take min(A_v,y, A_v,z) for both axes (an approximation).

### Checks
Self-check of `section`: A_v <= A.

### Validation
`tests/test_analytic_sections.py::test_rhs_parametric_and_shear_area`, `test_circle_and_tube`;
`tests/test_frame_cases.py::test_f1_cantilever_one_element_is_exact` and `test_f2_simple_beam_uniform_load` use the shear areas in the references (1e-9).

### Sources
1. EN 1993-1-1:2005 Eurocode 3: Design of steel structures - Part 1-1, clause 6.2.6(3).
2. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
3. ArcelorMittal: Resistance to transverse force tables (Blue Book). https://orangebook.arcelormittal.com/node/168

## torsion_section

### Purpose
Saint-Venant torsion of a section: torsion constant I_t, torsion modulus W_t, maximum shear stress and its location, twist
rate and angle, shear flows of closed thin-walled sections.

### Method
- Circle: I_t = pi d^4 / 32, W_t = pi d^3 / 16. Tube: I_t = pi (D^4 - d^4) / 32, W_t = I_t / (D/2) [1].
- Ellipse with semi-axes a >= b: I_t = pi a^3 b^3 / (a^2 + b^2), tau_max = 2 T / (pi a b^2) at the ends of the minor axis [1].
- Rectangle a >= b: I_t = a b^3 / 3 [1 - 192 b / (pi^5 a) sum tanh(n pi a / 2b) / n^5], n odd;
  tau_max = T b / I_t [1 - 8 / pi^2 sum 1 / (n^2 cosh(n pi a / 2b))] at the middle of the long sides [1].
- Thin-walled open section: strips L x t, I_t = sum L t^3 / 3 with the optional end correction of Roark [2]; tau = T t / I_t.
- Thin-walled closed section, one or more cells (Bredt-Batho): for each cell sum (q_i - q_j) s / t = 2 A_i G theta,
  T = sum 2 A_i q_i, I_t = T / (G theta) [3]. One cell: I_t = 4 A^2 / (int ds / t), q = T / (2 A).
- Twist rate theta = T / (G I_t), angle phi = theta L.

### Why this option
The series and the closed forms are exact within Saint-Venant theory. The Bredt-Batho equations give the shear flow of each
wall of a multi-cell box, which a numeric constant alone does not give.

### Internal procedure
- The rectangle series uses 200 odd terms by default; the program compares with 400 terms.
- A closed section is described by the cell areas (enclosed by the wall mid-line) and the walls (length, thickness, the cells
  on both sides; 0 = outside).
- Thin-wall results are the mean stress over the thickness. Stress peaks at re-entrant corners and junctions and the effect of
  restrained warping are not included; the result says so.

### Checks
Self-check: circle I_t equals the polar moment Iy + Iz (1e-14); I_t <= polar moment for the ellipse and the rectangle;
series convergence of the rectangle (n against 2 n terms: 1e-9 for I_t, 1e-8 for W_t); rectangle against the approximation of
Roark (5e-3); tube: the Bredt value / the exact value = 1 / (1 + (t / 2 r_m)^2) (1e-12); open section: the end correction only
reduces I_t; closed section: compatibility residual of the cell equations (1e-12), T = sum 2 A q (1e-12), one cell
I_t = 4 A^2 / int ds/t (1e-12).

### Validation
`tests/test_analytic_torsion.py`: alpha and beta of the rectangle for h/b = 1, 1.5, 2, 3, 5, 10 against the table of
Timoshenko & Goodier and Strojnické tabulky p. 38, where the I_t coefficient is called gamma (6e-4; square 0.208 / 0.1406); the rectangle against `shapes.rect`
(1.2e-7, `shapes` sums 50 terms); thin strip limit 1 - 0.630 b/a; tube against `shapes.tube` (1e-12); box 100 x 50 with walls
4 / 2 against 4 A^2 / int ds/t; the square box against `shapes.rhs` (-0.48 %, `shapes.rhs` adds the open term t^3 h_p / 3);
two equal cells: no flow in the middle web.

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
Macaulay (singularity) functions [2]: every load is a term m <x - a>^k / k! of M(x). The unknown initial values
V0, M0, phi0, w0 at x = 0 and the reactions of interior supports come from the boundary conditions: a small linear system,
solved exactly (Roark table 8.1 [1]).
Supports: free (V = M = 0), pinned (w = M = 0), fixed (w = phi = 0), guided (phi = V = 0) at each end; interior pinned supports; settlements.
Timoshenko option: EI phi' = -M, w' = phi + V / (kappa G A) [3].

### Why this option
A closed form is exact for any combination of point forces, moments and linear distributed loads; there is no discretization error.

### Internal procedure
- Loads: `force`, `moment` (a jump of M by +C), `distributed` (linear from q at x to q_end at end).
- I from the input, or from a section (`axis` y = strong).
- Shear: G = E / (2 (1 + nu)) by default (nu 0.3); A_s = the given value, else the shear area of the section, else 5/6 A.
- Diagrams on 201 points plus the load positions; at every jump of V or M a pair of points (left and right limit).
- Extremes: from the grid, refined by 4 rounds of 33 points in the neighbourhood.
- A singular system (a mechanism) is refused (rank tolerance 1e-10 of the largest entry).

### Checks
Self-check to 1e-9 of the load scale: force balance, moment balance about x = 0, w at every support equal to its settlement,
phi = 0 at a clamp. Warning when the shear term is above 0.1 (low slenderness).

### Validation
`tests/test_analytic_beams.py`: simple, cantilever, fixed, propped, triangular and point loads against the handbook formulas to 1e-12;
superposition to 1e-11; Timoshenko to 1e-12 and against an ODE solution to 1e-7; the mechanism is refused.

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
Continuous beam over several spans: support moments, reactions, diagrams.

### Method
Three-moment equation of Clapeyron [1] with EI per span, support settlements and clamped ends:
the rotation is continuous over every interior support, and a clamped end has zero rotation.
The end rotations of the simple spans under their loads come from Macaulay.
Each span is then a simple span with its two support moments (Macaulay). An overhang is a cantilever clamped at its support,
moved by the settlement and the rotation of that support.

### Why this option
The three-moment equation gives a small tridiagonal system (n + 1 unknown support moments, solved densely) for any number of spans; it is exact for Euler-Bernoulli beams.

### Internal procedure
- Positions of the loads in the global x (0 = left end including the overhang).
- A point load exactly over a support goes into that support.
- End supports: pinned or fixed; an overhang only with a pinned end.
- Euler-Bernoulli only (no shear deformation).
- 101 points per segment.

### Checks
The same self-check as `beam` (1e-9).

### Validation
`tests/test_analytic_beams.py::test_continuous_two_three_spans` (-qL^2/8, -qL^2/10 to 1e-12), `test_continuous_vs_macaulay` (1e-9),
`test_continuous_variable_EI` (settlements to 1e-9, clamp rotation 1e-12).
`tests/test_analytic_calculators.py::test_calculate_continuous_beam_with_overhang_and_clamp`.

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
sigma(r) = N / A + M (r - r_n) / (A e r), r_n = A / integral dA / r, e = R - r_n [1, 2].
e is calculated stably: Q = integral (r - R)^2 / r dA, integral dA / r = A / R + Q / R^2, e = R Q / (A R + Q),
so the result stays correct also for R / h -> infinity.
The section is the whole outline (all rings, holes count): the signed width b(s) along the radial coordinate is the sum over
the edges of the oriented rings.

### Why this option
- A section with thin flanges or walls (I, U, T, L, tube) and R / h < 20: warning. The radial force bends the flanges across the
  bar (Bleich), which Winkler-Bach does not have; the real stress can be several times higher.
- Winkler-Bach is the standard result for thick curved bars; the straight-bar formula underestimates the inner stress.
- The width from all rings fixes the error C1 of the old FEA Studio code (a tube treated as a solid circle: inner fibre +7 %, outer fibre -6 %).

### Internal procedure
- Input: a section, the radial direction (`+z`, `-z`, `+y`, `-y`: the section axis pointing away from the centre of curvature),
  and either the inner fibre radius r_i or the centroid radius R.
- The integrals use 16-point Gauss on strips no wider than r / 2 (1/r is integrated to round-off).
- Signs: N > 0 tension; M > 0 increases the curvature.
- Results: sigma_i, sigma_o, the straight-bar values and the factors K_i, K_o.

### Checks
Self-check by an independent midpoint quadrature of b(s) with 20 000 points: area 1e-5, neutral axis 1e-5 of h,
resultants of sigma (N and M) 1e-4 of the load scale. Warning for R / h > 10 (the straight formula is sufficient).

### Validation
`tests/test_analytic_curved.py`: rectangle K_i = 1.52, K_o = 0.73 (+-0.005, Roark); closed forms of r_n to 1e-12;
large radius e = I / (A R) to 1e-7. `tests/test_analytic_calculators.py::test_curved_tube_counts_the_hole`: tube 60 x 3, R = 100:
K_i = 1.2046, K_o = 0.8575 (+-1e-4); solid circle 1.2885 / 0.8092.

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
A beam or shaft loaded at the same time in bending (forces, moments, distributed loads) and in torsion (torques along the
member): the diagrams of M and T, the bending stress, the torsional shear stress and the equivalent stress along the length,
the governing section, the deflection, the angle of twist and the optional check against the yield strength.

### Method
- Bending: the one-span beam of the `beam` entry (Macaulay singularity functions, the end supports free / pinned / fixed /
  guided), sigma_b(x) = |M(x)| / W_el about the chosen axis.
- Torsion: the internal torque T(x) = -T_A - sum of the applied torques T_i left of x (T_i positive about +x). The end that
  holds the twist takes the reaction: left T_A = -sum T_i, right T_B = -sum T_i; both ends (statically indeterminate,
  constant G I_t): phi(L) = 0 gives T_A = -sum T_i (L - x_i) / L [1].
- tau_t(x) = |T(x)| / W_t, the angle of twist phi(x) = int T / (G I_t) dx from the holding end.
- Equivalent stress of the outer fibre: von Mises sigma_eq = sqrt(sigma_b^2 + 3 tau_t^2), Tresca sqrt(sigma_b^2 + 4 tau_t^2)
  [2]; for a round shaft also the equivalent moment M_eq = sqrt(M^2 + 0.75 T^2) (Tresca: + T^2).

### Why this option
A shaft between bearings with gears or pulleys is the most common case of combined bending and torsion. The beam theory and
the Saint-Venant torsion are exact for a slender prismatic member; the equivalent stress at the outer surface of a round
section combines two stresses that act at the same point.

### Internal procedure
- The stresses are evaluated on the points of the beam calculator (both limits at its jumps) and on both limits of T at
  every torque; the governing section is the largest sigma_eq.
- For a section that is not round the largest bending and torsional stresses act at different points of the section: their
  combination is on the safe side, and the result says so. Shear from V is left out (slender member).
- No notch factors: for the fatigue of a shaft with shoulders, grooves or keyways use the `shaft` entry (DIN 743).

### Checks
Self-check: the checks of the beam (equilibrium of the reactions); the torque balance T_A + T_B + sum T_i = 0 (1e-9); with
both ends holding, phi(L) = 0 (1e-6 of the largest twist).

### Validation
`tests/test_beam_torsion.py`: a round shaft with a force and a torque against the hand values M = F a b / L,
tau = 16 T / (pi d^3), sigma_eq by von Mises and Tresca; both ends holding against T_A = -T (L - a) / L; the twist angle
against T a / (G I_t).

### Sources
1. S. P. Timoshenko: Strength of Materials, Part I, 3rd edition. Van Nostrand, 1955, chapter IX (torsion, statically
   indeterminate shafts). (chapter number not verified)
2. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition, Albra, Úvaly 2017 (combined bending and torsion, equivalent
   stress by HMH and by the largest shear stress). (page not verified)

## column

### Purpose
Elastic buckling force of a column and, for steel, the buckling resistance by EN 1993-1-1. Option: the critical stress by
regime (Euler, Tetmajer, short column) as in the Czech handbooks [3, 4].

### Method
- Euler: F_cr = pi^2 E I / (beta L)^2 with beta = 2 (fixed-free), 1 (pinned-pinned), pi / 4.4934 = 0.699 (fixed-pinned),
  0.5 (fixed-fixed), or a given beta [2].
- Engesser shear correction (option): F_cr / (1 + F_cr / (G A_s)) [2].
- EN 1993-1-1, 6.3.1.2 [1]: lambda_rel = sqrt(A f_y / F_cr), Phi = 0.5 (1 + alpha (lambda_rel - 0.2) + lambda_rel^2),
  chi = 1 / (Phi + sqrt(Phi^2 - lambda_rel^2)) <= 1, N_b,Rd = chi A f_y / gamma_M1. Imperfection factors (table 6.1):
  a0 0.13, a 0.21, b 0.34, c 0.49, d 0.76.
- Regimes (option `tetmajer`) [3, 4]: lambda = L_cr / i. lambda >= lambda_p: Euler, sigma_k = F_cr / A, F_k = F_cr.
  lambda_0 <= lambda < lambda_p: Tetmajer sigma_k = a - b lambda + c lambda^2, at most f_y. lambda < lambda_0: short column,
  sigma_k = f_y. F_k = sigma_k A, safety = F_k / N_Ed. lambda_p = pi sqrt(E / sigma_p) when sigma_p is given.
- Book materials, Strojnické tabulky p. 37 [3] (a, b, c in MPa; lambda_p = upper end of the range; lambda_0 = "check on plain
  compression for lambda below"; f_y default = lower end of the book's R_e range):

  | key | book row | a | b | c | lambda_0 | lambda_p | f_y default |
  |---|---|---|---|---|---|---|---|
  | steel_11373 | Ocel 11 373 | 289 | 0.82 | 0 | 60 | 100 | 200 |
  | steel_11500 | Ocel 11 500 | 335 | 0.62 | 0 | 60 | 100 | 260 |
  | steel_class17 | Ocel tř. 17 | 589 | 3.82 | 0 | 22 | 86 | 380 |
  | grey_cast_iron | Litina | 776 | 12 | 0.053 | 0 | 80 | - |
  | softwood | Dřevo jehličnaté, along the grain | 29.3 | 0.194 | 0 | 0 | 100 | - |
  | hardwood | Dřevo bukové a dubové, along the grain | 37.5 | 0.275 | 0 | 0 | 100 | - |

- Other materials: `tetmajer = "custom"` with tet_a, tet_b, tet_c, lambda_0 and lambda_p or sigma_p.

### Why this option
Euler with effective lengths is the textbook result; the chi curves are the design rule for steel members. The Euler force
is too large below the proportional limit; the handbooks [3, 4] use the Tetmajer line there. It is a short empirical rule
for machine parts and for materials other than steel, for which no EN curve applies.

### Internal procedure
- With a section and no axis, the weaker axis is taken.
- The chi curves are for steel members only; the result says so in `validity`.
- 4.493409457909064 is the first root of tan x = x.
- Without a buckling curve, N_Ed <= F_cr is an informative row only (`counts` false): F_cr is not a design resistance.
- The regime option only adds results (regime, sigma_k, F_k, lambda_p, lambda_0, jump_lambda_p, jump_lambda_0, safety) and the
  informative row N_Ed <= F_k. The Euler and EN 1993-1-1 results stay the same, bit for bit. In the Euler regime F_k = F_cr
  (with the Engesser correction when it is on).
- Strojnické tabulky p. 50 repeats the table with "776 - 12 lambda - 0.053 lambda^2" for cast iron, steel "11 423" for 11 373 and
  "legovaná ocel 22 to 86". FEAB uses p. 37: the sign + gives sigma_k(80) = 155.2 MPa = Euler with E = 100.6 GPa; the sign -
  gives a negative stress.

### Checks
Self-check: F_cr,Euler L_cr^2 / (pi^2 E I) - 1 = 0 (1e-12); chi satisfies chi^2 lambda^2 - 2 Phi chi + 1 = 0 (1e-12).
Warning when sigma_cr > f_y: the column yields before it buckles elastically.
Regimes: jump_lambda_p = sigma_Tetmajer(lambda_p) / sigma_Euler(lambda_p) - 1 and jump_lambda_0 = sigma_Tetmajer(lambda_0) / f_y - 1;
a warning above 2 %. Refusals: no area, custom coefficients missing, both or none of lambda_p and sigma_p, lambda_0 >= lambda_p,
a line that is not positive and decreasing on [lambda_0, lambda_p], lambda_0 > 0 without f_y, custom fields with a book material.

### Validation
`tests/test_analytic_beams.py::test_euler` (1e-14, beta of fixed-pinned 0.6992 +- 1e-4).
`tests/test_analytic_calculators.py::test_calculate_curved_beam_and_column` (axis z of HEB 200, 0 < chi < 1, the row utilization).
`tests/test_analytic_calculators.py::test_column_tetmajer_regimes`: bar d 40, steel 11 373, lambda 80 / 50 / 120 gives
tetmajer 223.4 MPa / short 235 MPa / Euler 143.93 MPa (1e-12); the Euler and EN results equal those without the option, bit for
bit; cast iron at lambda 40 = 380.8 MPa; refusals. The books have no worked example for this table.
Continuity at lambda_p (book coefficients): 11 373 with E = 210 GPa -0.13 %; 11 500 +31.7 % (the line fits E = 277 GPa);
class 17 -7.1 %; cast iron with E = 100 GPa +0.64 %; softwood and hardwood with E = 10 GPa +0.31 % and +1.3 %.
At lambda_0 against the default f_y: 11 373 +19.9 %, 11 500 +14.5 %, class 17 +32.9 % (the line is above the yield range there;
f_y governs).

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
Bending only: M_load = -F R / pi, M_side = F R (1/2 - 1/pi), dD_load = -(pi/4 - 2/pi) F R^3 / EI, dD_perp = (2/pi - 1/2) F R^3 / EI.
The options add the axial and shear energy.

### Why this option
The statically indeterminate ring has a closed form; the energy method adds the axial and shear terms without new formulas.

### Internal procedure
- F > 0 presses the ring together; M > 0 increases the curvature; dD < 0 means a shorter diameter.
- 64-point Gauss-Legendre quadrature over the quarter; the whole ring is four quarters.
- N at 90 degrees from the forces is -F/2.

### Checks
Self-check: without the axial and shear terms dD_load and M_load against the closed forms (1e-10);
M_side - M_load - F R / 2 = 0 (1e-12).

### Validation
`tests/test_analytic_curved.py::test_ring_pinch`: Roark coefficients 0.1488 / 0.1366 to 2e-4, closed forms to 1e-12;
`test_ring_vs_arc`: ring = two arcs to 1e-12.

### Sources
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, 2012 (table 9.2).
2. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, p. 448, table 5.4: M_A = -0.3183 F r and M_B = +0.1817 F r
   (the FEAB values -1/pi and 1/2 - 1/pi), radial displacements -0.0745 and +0.0685 F r^3 / EJ. FEAB gives -0.0744 and
   +0.0683 (half of dD). The general formula of the same table for n equal forces gives the FEAB values exactly with n = 2,
   so the two table numbers are rounded (checked 29. 11. 2026).

## natural_frequency

### Purpose
Fast natural frequencies of simple elements, for example to check a stiffness requirement of the launcher before the FE model
exists. The user gives the required minimum frequency as a number; the program has no launcher data.

### Method
- Beam in bending (Euler-Bernoulli): w = A cos(lambda xi) + B sin(lambda xi) + C e^(-lambda xi) + D e^(-lambda (1 - xi)),
  xi = x / L. The determinant of the 4 x 4 boundary matrix is zero at the eigenvalues; f_i = lambda_i^2 / (2 pi L^2) sqrt(E I / m)
  [1]. Ends: free, pinned, fixed, guided. At the right end a tip mass M (EI w''' = -M omega^2 w) and a rotary inertia J
  (EI w'' = J omega^2 w') are possible.
- Bar in axial vibration: u = A cos(beta xi) + B sin(beta xi), f_i = beta_i / (2 pi L) sqrt(E A / m); tip mass
  EA u'(L) = M omega^2 u(L) [1].
- Circular plate: J_n(l) I_n+1(l) + I_n(l) J_n+1(l) = 0 (clamped) and J_n+1/J_n + I_n+1/I_n = 2 l / (1 - nu) (simply supported);
  f = l^2 / (2 pi a^2) sqrt(D / (rho t)) [2].
- Rectangular plate, simply supported: f_mn = pi / 2 ((m/a)^2 + (n/b)^2) sqrt(D / (rho t)) [1].
- Mass on a spring: f = sqrt(k / m) / (2 pi). Dunkerley: 1 / f^2 = sum 1 / f_i^2 [1].
- Effective mass for a base translation: (int m w dx + M w(L))^2 / generalised mass. Plates: axisymmetric modes only;
  rectangular plate 64 / (m^2 n^2 pi^4) of the total mass for odd m, n.
- Requirement: row f_required <= f1, MS = f1 / f_required - 1.

### Why this option
The exact solution of the beam and plate equations is cheap. One determinant covers all end conditions and the tip mass.
Effective masses tell the user how much mass a mode moves, which a launcher requirement uses.

### Internal procedure
- Beam roots: the determinant scan starts at lambda = 0.05, or below half of the Rayleigh estimate lambda^4 = 3 / (r +
  0.2357) for a heavy tip mass r. Circular plate: the families n = 0, 1, 2 ... are added until the lowest root of the
  next family is above the last listed mode, so the listed modes are the lowest ones.
- The root search steps lambda by 0.01 and refines each sign change with Brent's method (relative tolerance 1e-14).
- The basis with e^(-lambda xi) and e^(-lambda (1 - xi)) stays bounded, so high modes do not lose precision.
- Rigid-body modes (frequency 0) are not listed; the result gives a warning.
- Modes of a circular plate with n >= 1 nodal diameters are double; the list gives each once.
- Warnings: L / i < 20 (shear and rotary inertia not included), t / span > 0.1 for plates (thick plate).

### Checks
Self-check: singular value ratio of the boundary matrix at the roots <= 1e-8; mass orthogonality of the beam modes
(incl. tip mass and inertia) <= 1e-5; lambda_1 against the table value of Blevins (1e-8); with a tip mass on a cantilever,
Dunkerley <= f1 <= Rayleigh; bar with tip mass beta tan beta = m L / M; circular plate: clamped lambda^2 = 10.2158,
simply supported edge moment M_r(a) = 0 directly (1e-9), the effective masses do not exceed the total mass; rectangular
plate: the effective masses of all modes sum to the total mass; Dunkerley f_D <= min f_i.

### Validation
`tests/test_analytic_frequencies.py`: lambda_1..3 of eight end conditions against Blevins table 8-1 (1e-8); cantilever effective
masses 0.6131 and 0.1883 of m L (2e-4); tip mass M = m L: lambda_1 = 1.24792 (2e-5); bar with tip mass beta = 0.86033;
circular plate, clamped lambda^2 = 10.2158, 21.260, 34.877, 39.771, simply supported (nu = 0.3) 4.935, 13.898 (2e-3);
150 axisymmetric modes carry 0.995 of the mass; IPE 200 cantilever L = 4 m against FEAB `frame_modal`: 4.0439 Hz against
4.0442 Hz (-7e-5, the FE model has rotary inertia).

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
Conversion of a damping value between the damping ratio zeta, the loss factor eta, the amplification Q, the
half-power bandwidth and the logarithmic decrement; the Rayleigh coefficients alpha, beta of two (frequency, zeta) points
(for the damping settings of the response analyses).

### Method
zeta = eta / 2 = 1 / (2 Q) = (f2 - f1) / (2 f_n) (small damping), delta = 2 pi zeta / sqrt(1 - zeta^2); Rayleigh
zeta(w) = alpha / (2 w) + beta w / 2, solved for alpha, beta through (w1, zeta1), (w2, zeta2).

### Why this option
The response analyses take zeta, eta or Rayleigh; test reports give Q or the bandwidth.

### Internal procedure
`feab/analytic/damping.py`, `DampingCalc`: exactly one input value, or the Rayleigh pair.

### Checks
Self-checks: the log decrement back to zeta, both Rayleigh points reproduced to 1e-12; two inputs or zeta >= 1: error.

### Validation
`tests/test_analytic_damping.py::test_damping_conversions_and_rayleigh`: all five inputs of zeta = 0.02 give Q = 25.

### Sources
1. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998.
