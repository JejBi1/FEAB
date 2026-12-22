# Analytic calculators

One entry per calculator kind of `feab.analytic.registry` (session commands `calculator_kinds` and `calculate`),
plus the entries `profile_data`, `shear_areas` and `fastener_data`. The calculators solve no matrix system; each runs in milliseconds.

Every result is a JSON object with `results`, `units`, `method` (formulas and assumptions), `validity`, `warnings`,
`checks` (demand against a limit) and `self_check` (entries with `ok`). The result `ok` is true only when every
self-check entry passes. A check row carries `key`, `title`, `demand`, `limit`, `utilization` and `counts`
(false = informative only); no program logic decides by the text of a row.

Sign conventions of the straight beams: x to the right, loads positive downwards, deflection w positive downwards,
M positive for tension at the bottom (sagging), reactions positive upwards. Units mm, N, MPa, N mm.

Owner decision: a weld is only a line with a throat thickness a (no weld bodies in the mesh).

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

## bolt_joint

### Purpose
One concentric bolted joint by VDI 2230 Part 1: compliances, load factor, assembly preload and tightening torque, embedding,
thermal preload change, residual clamp force, slip, working stress, fatigue, surface pressure and thread stripping.
Optionally the bolt resistances of EN 1993-1-8:2005.

### Method
VDI 2230 Part 1:2015 [1], concentric clamping and loading:
- Bolt compliance delta_S = sum of the pieces: head l_SK / (E A_N) with l_SK = 0.5 d (hexagon) or 0.4 d (socket),
  shank pieces L / (E A), free thread l / (E A_d3), engaged thread 0.5 d / (E A_d3), nut 0.4 d / (E_M A_N) or tapped thread 0.33 d / (E_M A_N).
- Clamped parts: the deformation cone with tan(phi) of the guideline:
  through-bolt joint (DSV) 0.362 + 0.032 ln(beta_L / 2) + 0.153 ln y, tapped joint (ESV) 0.348 + 0.013 ln beta_L + 0.193 ln y,
  beta_L = l_K / d_W, y = D_A / d_W with the real outside diameter D_A of the basic solid.
- Two cones start at the two bearing faces (each with its own bearing diameter and the same angle) and meet; where the cone
  reaches D_A it continues as a sleeve. delta_P is integrated exactly layer by layer, with the E of each layer.
- Load factor Phi_K = delta_P / (delta_S + delta_P); tapped joint Phi_K = (delta_P + delta_M) / (delta_S + delta_P).
  Phi_n = n Phi_K; F_SA = Phi_n F_A, F_PA = (1 - Phi_n) F_A.
- Assembly preload F_M,zul = A_0 nu R_p0.2 / sqrt(1 + 3 [3/2 d_2/d_0 (P / (pi d_2) + 1.155 mu_G)]^2);
  torque M_A = F_M (0.16 P + 0.58 d_2 mu_G + mu_K D_Km / 2), D_Km = (d_W + d_h) / 2.
- f_Z of the table by roughness: thread + bearing faces + inner interfaces; with a transverse load F_Q the larger values of
  the table (roughness 10 to 40 um: 3 + 2 x 4.5 + 2.5 um instead of 3 + 2 x 3 + 2). (values from memory, not verified in the standard)
- Embedding F_Z = f_Z / (delta_S + delta_P). Thermal preload change for every temperature case:
  dF_Vth = (alpha_S dT_S l_K - sum alpha_i t_i dT_P) / (delta_S + delta_P), positive = loss.
- Residual clamp force F_KR,min = F_M,max / alpha_A - F_PA - F_Z - dF_Vth (largest loss); F_S,max = F_M,max + F_SA + largest gain.
- Working stress sigma_red = sqrt(sigma_z^2 + 3 (k_tau tau)^2), k_tau = 0.5.
- Fatigue limit sigma_ASV = 0.85 (150 / d + 45) (thread rolled before heat treatment); rolled after heat treatment
  (2 - F_Sm / F_0.2min) sigma_ASV.
- Thread stripping by Alexander [2]: shear areas A_SGM, A_SGS, strength ratio R_S, factors C1 (nut dilation), C2, C3 (thread bending);
  m_ges,min = m_eff,min + m_zu with the allowance m_zu = 2 P (VDI 2230-1:2015, 5.5.5, eq. (213) [1]; the 2015 edition changed
  1.2 P to 2 P [10]) so that the bolt breaks before the thread strips. The breaking force of the bolt for
  m_eff,min is F_mS = R_m,max A_s with R_m,max = 1.2 R_m,min of the property class [10]; the shear strengths and R_S use R_m,min.
  The stripping forces F_mGM, F_mGS use the effective engaged length m_eff = m - 2 P of the given length m.
- Standard nut exemption: ISO 898-2 [13] designs a regular nut (style 1, ISO 4032) or a high nut (style 2, ISO 4033) so that
  it mates with bolts up to a property class. Nut class 5, 6, 8, 10, 12 mates with bolts up to 5.8, 6.8, 8.8, 10.9, 12.9
  (5.2.1, clause 6, table 2). A nut of a higher class can replace a nut of a lower class. ISO/TR 16224 [14] gives the design
  criteria so that stripping does not occur under static tensile overload. Thus the stripping and engagement-length rows
  are informative (they do not count) when all these conditions are true: a steel bolt of ISO 898-1, a regular or high nut,
  a coarse thread M5 ... M39, a nut class not below the bolt class, and no `m_engaged` and no `Rm_M`.
  Otherwise the rows count. Thin nuts (style 0, classes 04, 05) are not designed to prevent stripping (5.2.2), so
  the rows count for them too.
- EN 1993-1-8 option [3], table 3.4: shear alpha_v f_ub A / gamma_M2 (alpha_v 0.6 for 4.6, 5.6, 8.8 or the shank, else 0.5),
  tension k2 f_ub A_s / gamma_M2 (k2 0.9, countersunk 0.63), combined F_v / F_v,Rd + F_t / (1.4 F_t,Rd) <= 1,
  punching 0.6 pi d_m t_p f_u / gamma_M2, bearing k1 alpha_b f_u d t / gamma_M2 (a plate between two shear planes takes the
  force of both, 2 F_v,Ed); slip 3.9 with F_p,C = 0.7 f_ub A_s; gamma_M2 = gamma_M3 = 1.25.

#### Load introduction factor n
- What n is. The working load F_A does not enter the clamped parts at the head and at the nut. It enters at a point
  inside the clamped parts. n tells where this point is, as a fraction of the grip l_K. n = 1: the load enters
  directly under the head and under the nut. n = 0: the load enters at the interface (the joint plane).
  The load introduction height is n l_K.
- What n does. n scales the load factor: Phi_n = n Phi_K. The bolt gets the additional force F_SA = Phi_n F_A.
  The clamped parts lose the force F_PA = (1 - Phi_n) F_A.
- A large n gives a larger F_SA and a larger stress amplitude in the bolt (fatigue, working stress).
  A small n gives a larger F_PA, so the residual clamp force against opening and slip becomes smaller.
  Thus no single value of n is conservative for all checks. Do not use a guessed n = 0.5. Give n, or get n from table 2.
- Joint types of VDI 2230 picture 22 (words only, from mechCalc [7]; the picture of the standard was not available). The basic solid is the part of the
  clamped block that the preload compresses. The connecting solids are the parts that bring the working load into
  the basic solid.
  - SV1: the upper connecting solid is at the top face, the lower connecting solid is at the bottom face.
  - SV2: the upper connecting solid is a little below the top face, the lower one is at the bottom face.
  - SV3: the mirror of SV2: the upper one is below the top face, the lower one is above the bottom face.
  - SV4: the lower edge of the upper connecting solid is at half the plate height, the lower one is at the bottom face.
  - SV5: the upper position as in SV4, the lower connecting solid a little above the bottom face.
  - SV6: both connecting solids are near the interface, one just above it and one just below it.
- Quantities of the table (all in mm):
  - h: height between the head and the nut. Usually h = l_K. A tapped joint (ESV): h is the height of the upper plate only.
    With a countersunk thread, h starts at the start of the thread. A sleeve under the head or the nut is not part of h.
  - l_A: distance from the basic solid to the load introduction point in the connecting solid. Concentric load: l_A = 0.
  - a_k: distance from the edge of the preloading area to the load introduction point at the basic solid.
  - A tapped joint can only be SV1, SV2 or SV4 (the threaded part is the lower plate). The program refuses SV3, SV5, SV6 for it.
- Table 2 of VDI 2230 Part 1:2015, page 62 [6]: n for the ratios l_A/h and a_k/h. A group of four columns starts with **l_A/h = ...**; in the group the columns are a_k/h = 0, 0.1, 0.3, >= 0.5.
  The values come from the FVA Workbench 9.2 help [6], which quotes the table. They were not compared with the printed standard.

| SV \ a_k/h | **l_A/h = 0**: 0 | 0.1 | 0.3 | >= 0.5 | **l_A/h = 0.1**: 0 | 0.1 | 0.3 | >= 0.5 | **l_A/h = 0.2**: 0 | 0.1 | 0.3 | >= 0.5 | **l_A/h = >= 0.3**: 0 | 0.1 | 0.3 | >= 0.5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SV1 | 0.70 | 0.55 | 0.30 | 0.13 | 0.52 | 0.41 | 0.22 | 0.10 | 0.34 | 0.28 | 0.16 | 0.07 | 0.16 | 0.14 | 0.12 | 0.04 |
| SV2 | 0.57 | 0.46 | 0.30 | 0.13 | 0.44 | 0.36 | 0.21 | 0.10 | 0.30 | 0.25 | 0.16 | 0.07 | 0.16 | 0.14 | 0.12 | 0.04 |
| SV3 | 0.44 | 0.37 | 0.26 | 0.12 | 0.35 | 0.30 | 0.20 | 0.09 | 0.26 | 0.23 | 0.15 | 0.07 | 0.16 | 0.14 | 0.12 | 0.04 |
| SV4 | 0.42 | 0.34 | 0.25 | 0.12 | 0.33 | 0.27 | 0.16 | 0.08 | 0.23 | 0.19 | 0.12 | 0.06 | 0.14 | 0.13 | 0.12 | 0.03 |
| SV5 | 0.30 | 0.25 | 0.22 | 0.10 | 0.24 | 0.21 | 0.15 | 0.07 | 0.19 | 0.17 | 0.12 | 0.06 | 0.14 | 0.13 | 0.10 | 0.03 |
| SV6 | 0.15 | 0.14 | 0.14 | 0.07 | 0.13 | 0.12 | 0.10 | 0.06 | 0.11 | 0.11 | 0.11 | 0.06 | 0.10 | 0.10 | 0.08 | 0.03 |

- How to read the table. Calculate the ratios x = l_A/h and y = a_k/h. Find the row of the joint type. Interpolate
  linearly in x and in y (bilinear interpolation in the cell of the grid). A ratio above the last column (">= 0.3",
  ">= 0.5") takes the last column; the program does not extrapolate and gives a warning. Negative l_A or a_k, or h <= 0, are refused.
- Worked reading (kadkraft example [9], SV4, l_A = 0, a_k = 3.89 mm, h = l_K = 42 mm): x = 0, y = 3.89 / 42 = 0.0926.
  Between a_k/h = 0 (0.42) and 0.1 (0.34): n = 0.42 - 0.926 x 0.08 = 0.346. The printout gives n = 0.35 and the load
  application height 14.53 mm = 0.3459 x 42 mm.
- The classic method (`load_introduction = "classic"`): n = 1. The load acts at the head and at the nut, as in the Czech
  handbooks [11, 12] (F0 = F (psi + c1 / (c1 + c2))). The bolt then gets the largest additional force; the residual clamp
  force is the largest. Use it to compare with these handbooks, not as a conservative value for the clamp force.
- Warnings: n <= 0.2 (the joint can open; the simplified method of VDI 2230 can be outside its limits, 5.2.2.2);
  layers of different E with the table (the table is for a homogeneous block); a bending moment M_b (n and Phi_n are for
  concentric clamping and loading only).
- The bending moment M_b of the bolt goes with F_A, its range is M_b (1 - F_A,min / F_A). The fatigue row has it:
  sigma_a = |range of F_SA| / (2 A_s) + range of M_b / (2 W_s), W_s = pi d_s^3 / 32, d_s = sqrt(4 A_s / pi). The static bending
  row is informative.

### Why this option
- VDI 2230 is the established method for highly stressed bolted joints; it gives the preload chain (assembly, embedding,
  temperature, working load) that a resistance code alone does not give.
- EN 1993-1-8 gives the design resistances of steel structures; both views are in one result, and the rows keep them apart.
- The exact layer-wise cone integration covers parts of several materials and different bearing diameters.
  The old FEA Studio code used the mean of 1/E and stopped the cone iteration after 3 steps (port review C2, C3).

### Internal procedure
- Input is a plain joint description: the clamped layers (thickness, E, alpha) from the head side, d_W, d_h, D_A, shank pieces. No CAD positions.
- Defaults from the tables (see `fastener_data`): pitch ISO 261, d_W of the head / nut, d_h ISO 273 medium.
- D_A not given: y = D_A,Gr / d_W is solved as a self-consistent fixed point (wide plate). This is not a VDI rule; the result says so in `validity`.
- `d_W_nut` None with a tapped joint: the ESV cone goes into the threaded part (w = 2); a value makes the end face a bearing face, as in VDI annex B1.
- Embedding table (um): roughness < 10, 10-40, 40-160 gives thread 3, 3, 3; bearing face 2.5, 3, 4; interface 1.5, 2, 3.
- Load introduction factor n: give exactly one of `n` (0 ... 1), `load_introduction_table` (joint type SV1 ... SV6, h,
  l_A >= 0, a_k >= 0 in mm) or `load_introduction = "classic"` (n = 1). With none of them, the input is refused (no default).
  The result gives `n`, `n_origin` (input, table with the type, h, l_A/h, a_k/h, the clipping and the four corner values,
  or classic with the citation), `load_introduction_height` = n l_K and `Phi_n`.
- Engagement length: R_m,max = 1.2 R_m,min of the bolt class, or the given `Rm_max` (not below R_m,min).
  ISO 898-1 gives only R_m,min; the factor 1.2 is the VDI 2230 convention as HEXAGON computes it [4, 10].
  The result gives `Rm_max` and `Rm_max_source`. A custom bolt material gets a warning (give `Rm_max`).
- Length allowance m_zu = 2 P: the result gives `m_zu`, `m_zu_source`, `m_eff` (= m - 2 P), `m_eff_min` and `m_ges_min`.
  With this allowance and R_m,max a standard ISO 4032 nut can fail the engagement-length row (M10 8.8, m = 8.4 mm:
  m_ges,min = 8.63 mm). With a nut of the matching class this row is informative (standard nut exemption, see Method).
- Nut inputs: `nut_class` (04, 05, 5, 6, 8, 10, 12; None = the class that matches the bolt class: 8 for 8.8, 10 for 10.9,
  12 for 12.9) and `nut_style` (regular, high, thin). Classes 04 and 05 must have `nut_style = "thin"`, and a thin nut must
  have class 04 or 05. A thin nut needs `m_engaged` (the ISO 4035 heights are not in the table).
  A high nut uses the ISO 4032 height when it is checked (conservative; warning).
- Default Rm of the nut thread: R_m,min of the bolt for a nut class not below the bolt class (as before);
  100 x the nut class for a lower class; 100 x the second digit for a thin nut (approximate values).
  A nut class below the bolt class gives a warning.
- The result `stripping` gives `exempt` and `nut` (`class`, `style`, `Rm_M`, `Rm_M_source`, `exempt`, `reason`, `source`).
  An exempt row has the reason and the source in its `note`. `reason` of a checked nut names the failed conditions.
- p_G not given: no surface pressure row, with a warning.
- Several temperature cases: the largest loss reduces the residual clamp force, the largest gain raises F_S,max. E does not depend on the temperature.
- Rows: assembly preload (counts only for a given preload), clamp force, working stress, slip (with F_Q), fatigue (with a load range;
  counts only for steel classes of ISO 898-1), surface pressure, bending (informative: eccentric loading is not implemented),
  thread stripping and engagement length.
- Thread stripping of a tapped joint needs `m_engaged` and `Rm_M`; else it is not assessed (warning). tau_B / Rm of the bolt is an approximate table value.
- Bolt classes outside EN 1993-1-8 table 3.1 (9.8, 12.9, custom) make the EN rows informative with f_ub = Rm.
- Units: the tightening torque is in N mm (`M_A`) and also in N m (`M_A_Nm`).

### Checks
Self-check: F_SA + F_PA = F_A (1e-9); D_A,Gr = d_W + w l_K tan(phi) (1e-9); the fixed point y d_W = D_A,Gr (1e-9, without D_A);
for one material and equal bearing diameters the layer-wise delta_P equals the closed formula of the guideline (1e-12);
for a given torque M_A(F_M,max) equals the torque (1e-12).

### Validation
- `tests/test_analytic_bolts.py::test_vdi_2230_annex_b1`: VDI 2230-1:2015 annex B1 (piston on a piston rod, ISO 4762 M12 x 60, 10.9, tapped)
  as computed by HEXAGON SR1+ V19.8 [4]: all compliance pieces, delta_S, delta_P, Phi_K, F_Z, F_M,zul, M_A, F_SA, F_PA, F_KR,min,
  F_S,max, sigma_red, S_F, sigma_AS, S_D, p_B, D_A,Gr, phi agree to the printed digits.
  n = 0.35 is given directly, as in the HEXAGON screen. Table 2 with the B1 data (SV4, l_A = 0, a_k = 3.89, h = 42) gives
  0.3459, which rounds to 0.35.
- `test_vdi_2230_annex_b1_engagement_length`: R_m,max = 1248 MPa (1.2 x 1040) and R_S = 0.988 agree with the HEXAGON screen [4].
  The screen prints "m tr = h M - 2,0 P" = 14.5 mm (m_geo = 18 mm), "m eff min Rmmax VDI 2230" = 9.5 mm and the
  ratio m tr / m min = 1.52. So 9.5 mm is m_eff,min (without the allowance), and 14.5 mm is the available effective length.
  The program gives m_eff = 18 - 2 x 1.75 = 14.5 mm, which agrees (asserted).
  The program gives m_eff,min = 7.71 mm with R_m,max (6.43 mm with R_m,min); HEXAGON gives 9.5 mm. Thus m_ges,min = 7.71 + 3.5 = 11.21 mm;
  HEXAGON does not print m_ges,min (9.5 + 3.5 = 13.0 mm follows from its values). The ratio is 1.88, not 1.52.
  The difference in m_eff,min stays. Possible causes: the program uses nominal thread dimensions without the ISO 965 tolerances
  (Ruoss [10]: with tolerances R_S > 1), and the Alexander C2 / C3 polynomials are not confirmed against the guideline text.
  The test asserts 7.71 mm as a regression value, not 9.5 mm, and m_ges,min = m_eff,min + 2 P.
- `test_load_introduction_table_kadkraft_example`: SV4, a_k = 3.89, h = 42 gives n = 0.3459 (1e-4) and n l_K = 14.53 mm, as the printout [9].
- `test_load_introduction_table_values`: corner values (SV1 at a_k/h = 0: 0.70, 0.52, 0.34, 0.16; first column 0.70, 0.57, 0.44,
  0.42, 0.30, 0.15, as mechCalc [7]), the centre of a cell, clipping above the last column, refusal of negative values.
- `test_load_introduction_inputs_are_explicit`: no n and no table is refused; n and the table together are refused; SV3 for a tapped
  joint is refused; classic gives n = 1 with the citation. `test_load_introduction_warnings`: small n, different E, clipping, M_b.
- `test_cone_closed_forms_and_layers`: layer-wise = closed formulas (DSV, ESV, cone + sleeve) to 1e-12; the wide-plate fixed point converges (more than 3 steps).
- `test_thermal_preload_change`: dF_Vth to 1e-12, its effect on F_KR,min and F_S,max to 1e-12.
- `test_vdi_preload_and_torque`, `test_vdi_compliance_shank` (1e-12), `test_settlement_that_consumes_the_preload`, `test_vdi_assess_opening_and_slip`,
  `test_vdi_fatigue_limit`, `test_auto_preload_limited_by_pressure_is_a_row`.
- `test_thread_stripping_nut_hand` (F_mGM 84 009 N, F_mGS 71 154 N, m_eff,min 4.694 mm, m_ges,min 7.694 mm), `test_thread_stripping_tapped_aluminium` (R_S 0.45636, m_ges,min 9.967 mm): hand calculations with the same formulas.
- `test_vdi_assess_opening_and_slip`: the ISO 4032 nut M10 gives m_ges,min = 8.633 mm against m = 8.4 mm (the 2 P allowance).
  The row is informative (class 8 nut on an 8.8 bolt) and its note cites ISO 898-2.
- `test_standard_nut_of_the_bolt_class_is_exempt_from_stripping`: 8.8 / 8, 10.9 / 10, 12.9 / 12, a higher nut class and a
  high nut are exempt; the rows stay, informative; m_ges,min does not change.
- `test_stripping_still_checked_where_the_exemption_does_not_apply`: tapped hole, nut class below the bolt class (warning,
  Rm = 800 MPa for class 8), given `m_engaged` or `Rm_M`, thin nut, fine thread and a stainless bolt are checked;
  inconsistent nut inputs are refused.
- `test_en1993_resistances_s2`, `test_en1993_bearing_s3_and_spacing_warning`: EN 1993-1-8 resistances by hand.
- `test_bolt_joint_calculator_with_en1993`: all rows present; d_h = 11 (ISO 273 medium), d_W = 14.63 (ISO 4017).

### Sources
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015.
2. E. M. Alexander: Analysis and design of threaded assemblies. SAE Technical Paper 770420, 1977, doi:10.4271/770420. (content not verified: only the abstract was read)
3. EN 1993-1-8:2005 Eurocode 3: Design of steel structures - Part 1-8: Design of joints, table 3.4 and clause 3.9. (not verified)
4. HEXAGON Industriesoftware: VDI 2230 examples, screenshots with HEXAGON SR1+ V19.8 (example B1). https://hexagon.de/rs/vdibspe.htm (screen image878.gif read for n, Rm,max, R_S and m_eff,min)
5. ISO 898-1:2013 Mechanical properties of fasteners made of carbon steel and alloy steel - Part 1: Bolts, screws and studs. (gives R_m,min only)
6. FVA Workbench 9.2 help, attribute "Krafteinleitungsfaktor" (load introduction factor), PMID_19113. https://adoc.fva-service.de/help/9.2/de/attr/PMID_19113.htm
   It quotes VDI 2230 Blatt 1, VDI Verlag, Duesseldorf 2015, p. 62, table 2 (source of all 96 values; not compared with the printed standard).
7. mechCalc: VDI 2230-1 bolt calculation (section 5.2.2.2, picture 22, table 2, examples B1 and B4). https://mechcalc.net/calc/machine_elements/vdi2230-bolt-calculation
8. eAssistant handbook, chapter 14 "Bolted Joints according to VDI 2230". https://www.eassistant.eu/fileadmin/dokumente/eassistant/etc/HTMLHandbuch/en/eAssistantHandbch14.html
9. Bolted joint 01 Bolts (VDI 2230 Example 1), calculation printout (kadkraft). https://www.kadkraft.com/wp-content/uploads/2022/11/01-Bolts-VDI-2230-Example-1.pdf
10. F. Ruoss (HEXAGON): errata to VDI 2230-1:2014 / 2015, example B3, R11: R_m,max = 1.2 R_m,min; equation (213) of the 2015 edition: m_zu = 2 P (was 1.2 P). https://hexagon.de/rs/vdi2230e.pdf, https://www.hexagon.de/rs/vdi2230f.pdf
11. Černoch S.: Strojně technická příručka, 12th edition, SNTL, Prague 1968, volume 1, pp. 518-519: F_0 = F_p (psi +
    c_1 / (c_1 + c_2)) with the compliances c_1 (bolt) and c_2 (parts) (checked 29. 11. 2026). An earlier version of this
    list named the 13th edition (1977) by mistake; the pages are those of the 12th edition.
12. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition, Albra, Úvaly 2017, p. 403.
13. ISO 898-2:2022 Fasteners - Mechanical properties of fasteners made of carbon steel and alloy steel - Part 2: Nuts with specified property classes.
    5.2.1, 5.2.2, clause 6 and table 2 read in the official preview (https://standards.iteh.ai, sample of ISO 898-2:2022).
    The 2012 edition was not read; that it has the same rule is not verified.
14. ISO/TR 16224:2012 Technical aspects of nut design (abstract read: https://knowledge.bsigroup.com/products/technical-aspects-of-nut-design;
    text not read). VDI 2230-1:2015, 5.5.5 about standard nuts: no public quotation found, not verified.

## bolt_group

### Purpose
Forces of equal bolts under a rigid plate: in-plane shear and torsion, axial force and bending. Optional EN 1993-1-8 rows for the most loaded bolt.

### Method
Elastic method with a rigid plate [1]. The loads act at a point (default the centroid of the bolts) and move to the centroid.
- Shear: Q_i = V / n + M_x (e_x x r_i) / sum r^2, r_i from the centroid.
- Axial: F_i = a + b y_i + c z_i, with a, b, c from N = sum F, M_y = sum z F, M_z = -sum y F (least squares).

### Why this option
The elastic method is the standard distribution for a group of equal bolts; it is simple and conservative for shear.
FEA Studio showed that a bonded FE joint concentrates the shear at the ends of a lap; the group method is the assessment rule.

### Internal procedure
- Bolt positions (y, z) in the joint plane; x is normal to the plane (N > 0 tension).
- No plate contact and no prying: negative axial forces mean that the plate presses on the joint there (warning).
- The EN rows use max |Q| and max F, which can belong to two different bolts (warning).
- One bolt or coincident bolts cannot carry a torsion moment: error.

### Checks
Self-check: the bolt forces summed back equal every applied load component (1e-9 of the load scale, times the lever arm for moments).

### Validation
`tests/test_analytic_bolts.py::test_group_shear_s3_and_torsion`: two bolts share 20 kN (10 kN each); torsion of four bolts in a square;
N with M_y; back-summed loads to 1e-9. `test_bolt_group_calculator`: sum F = N, the EN rows exist.

### Sources
1. EN 1993-1-8:2005 Eurocode 3: Design of steel structures - Part 1-8: Design of joints. (not verified)

## weld

### Purpose
Fillet welds as lines with a throat thickness a in the joint plane under N, V and M: throat stresses, the directional method of
EN 1993-1-8, the simplified method as information, and S-N fatigue (EN 1993-1-9 or IIW).

### Method
- Weld group: straight lines in the joint plane (y, z); x is normal to the plane. The elastic method on the throat areas folded into the plane:
  the normal stress sigma_x = c0 + c1 y' + c2 z' carries N, M_y, M_z; the in-plane shear is V / A plus the torsion of a rigid plate
  M_x r / I_p about the centroid. The integrals along each line use Simpson's rule (exact for a quadratic integrand).
- The stress is resolved on the 45 degree throat of an equal-leg fillet: sigma_perp = (sigma_x + s tau_t) / sqrt 2,
  tau_perp = (sigma_x - s tau_t) / sqrt 2, tau_par = tau_l; s = side of the weld (+1 / -1; 0 = both sides, the worse governs).
- EN 1993-1-8, 4.5.3.2 [1]: sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) <= f_u / (beta_w gamma_M2) and sigma_perp <= 0.9 f_u / gamma_M2.
  beta_w (table 4.1) by f_y: S235 0.8, S275 0.85, S355 0.9, S420 / S460 1.0. Simplified method 4.5.3.3: f_vw,d = f_u / (sqrt 3 beta_w gamma_M2).
- Fatigue: Delta sigma_w = sqrt(Delta sigma_perp^2 + Delta tau_perp^2), Delta tau_w = Delta tau_par; Miner sum D_sigma + D_tau with gamma_Ff gamma_Mf.
  - EN 1993-1-9 [2]: normal stress m = 3 to 5e6 cycles (0.737 FAT), m = 5 to 1e8 (cut-off 0.405 FAT); shear m = 5 to 1e8 (cut-off 0.457 FAT). Damage limit 1.0.
  - IIW [3]: normal m = 3 to the knee at 1e7, shear m = 5 to the knee at 1e8 (section 3.2). Beyond the knee m = 22 applies
    only to constant amplitude with very high numbers of cycles (section 3.2, figure (3.2)-2).
    `amplitude = "variable"` (default): a Miner sum with m2 = 2 m1 - 1 beyond the knee (5 normal, 9 shear) and the damage
    limit D = 0.5 (section 4.3.1, table {4.3}-2). For a strongly varying mean stress, section 4.3.1 and table {4.3}-1 give D = 0.2:
    set `mean_stress = "varying"`.
  - IIW, `amplitude = "constant"`: one stress range with n cycles (one spectrum entry). Section 4.3: the resistance ranges
    Delta sigma_R,k(n) and Delta tau_R,k(n) at the required cycles come from the S-N curve of section 3.2 (m = 22 beyond the knee),
    Delta sigma_R,d = Delta sigma_R,k / gamma_Mf, Delta sigma_S,d = gamma_Ff Delta sigma_w. Criterion eq. (4.2):
    (Delta sigma_S,d / Delta sigma_R,d)^2 + (Delta tau_S,d / Delta tau_R,d)^2 <= CV = 1.0 (table {4.3}-1, proportional stresses).
    For one range this is the same as the damage n / N <= 1. No Miner sum and no D = 0.5 or 0.2.

### Why this option
- Owner decision: a weld is only a line with a throat a. The weld-body model of FEA Studio needed about 450 lines of mesh code;
  the line model works with the forces of a static result or with given loads.
- The directional method is the general method of EN 1993-1-8; the simplified method is shown for information only.
- The elastic method of a weld group is the usual hand method; the back-integration check proves that the stresses carry the loads.

### Internal procedure
- Default detail categories: FAT 36 for sigma_w (EN 1993-1-9 table 8.5, detail 36*) and FAT 80 for tau_w. The code uses the normal
  curve of FAT 36. Reason: EN 1993-1-9:2005, 7.1(3) NOTE 3, puts the starred details one category lower than their test data,
  so the normal curve of 36 is the standard assessment. The alternative of NOTE 3 (category 40 with the knee at 1e7, figure 7.3)
  is not used; figure 7.3 was not read. EN 1993-1-9:2025 replaces the 2005 edition; it was not read.
- Damage limit: `D_limit`, else 1.0 for EN 1993-1-9 and for an IIW variable amplitude 0.5 (`mean_stress = "steady"`) or 0.2 (`"varying"`).
  `mean_stress = "varying"` with the EN curve gives a warning and does not change the limit.
- IIW constant amplitude: rows `fatigue_sigma`, `fatigue_tau` (range against the resistance range) and `fatigue` (eq. (4.2), CV = 1.0).
  More than one spectrum entry is refused. `D_limit` and `mean_stress = "varying"` are not used (warnings).
  The load range scales all stress components together, so the stresses are proportional (CV = 1.0).
  The result gives the design ranges, the resistance ranges, CV, the cycles and the damages n / N (information).
  `amplitude = "constant"` with the EN curve gives a warning and does not change the EN check.
- gamma_Mf default 1.15, gamma_Ff 1.0, gamma_M2 1.25.
- A filler metal weaker than the base metal lowers f_u to the Rm of the filler (EN 1993-1-8, 4.2) with a warning; filler table see `fastener_data`.
- Base material "other" (for example aluminium): the rows become informative; aluminium welds need EN 1999-1-1 with the heat-affected zone.
- a < 3 mm: warning (EN 1993-1-8, 4.5.2).
- The stresses are evaluated at both ends of every line (the extremes of the linear field).
- The bending stiffness of the throat itself is neglected; the legs are equal.
- `welds.hot_spot` (IIW type "a", 1.67 s(0.4 t) - 0.67 s(1.0 t), coarse 1.5 s(0.5 t) - 0.5 s(1.5 t)) exists for FE results; the calculator does not use it.

### Checks
Self-check: the throat stresses integrated back (2-point Gauss per line, rebuilt from the resolved components) equal every load (1e-9);
with fatigue, 2e6 cycles at FAT give D = 1 (1e-12); for an IIW constant amplitude, the resistance range at 2e6 cycles equals FAT (1e-12)
and N(Delta sigma_R(n)) = n (1e-9), for normal and shear stress.

### Validation
`tests/test_analytic_welds.py`: two longitudinal welds tau_par = F / (2 a L) = 10 MPa; a transverse weld sigma_perp = tau_perp = 50 / sqrt 2;
bending sigma_x = M y / I; a rectangle all round: torsion tau = M_x r / I_p and back-integration to 1e-12; beta_w table;
S-N curves of EN 1993-1-9 and IIW (slopes, knees, cut-offs); hot-spot weights; the calculator (limit f_u / (0.8 x 1.25), simplified row informative,
the tau cut-off, aluminium rows informative, a < 3 mm warning). `test_iiw_damage_limit_for_a_varying_mean_stress`: IIW D = 0.5 and 0.2,
EN 1.0 with a warning; the validity text cites section 4.3.1. `test_sn_range_is_the_inverse_of_sn_cycles`: both curves and amplitudes,
m = 22 and m = 5 beyond the IIW knee, the EN cut-off. `test_iiw_constant_amplitude_compares_the_range_with_the_sn_curve`: a transverse weld,
Delta sigma_w = 16 MPa, 1e8 cycles: the resistance range by hand, CV = (16 / Delta sigma_R,d)^2, the damage n / N = ratio^22; the same
range as a variable amplitude gives the Miner sum with m2 = 5 and D = 0.5. `test_iiw_constant_amplitude_shear_and_input_rules`: normal and
shear ranges with gamma_Ff = 1.1 by hand, two spectrum entries refused, warnings for `D_limit`, `mean_stress` and the EN curve.

### Sources
1. EN 1993-1-8:2005 Eurocode 3: Design of steel structures - Part 1-8: Design of joints, clauses 4.2, 4.5.2, 4.5.3 and table 4.1. (not verified)
2. EN 1993-1-9:2005 Eurocode 3: Design of steel structures - Part 1-9: Fatigue, clause 7.1 (with NOTE 3 of 7.1(3)) and table 8.5 (detail 36* confirmed by a secondary source: New Steel Construction, June 2019, https://newsteelconstruction.com/wp/wp-content/uploads/digi/NSC_June2019_Digi/page_27.html).
3. A. Hobbacher: Recommendations for Fatigue Design of Welded Joints and Components. IIW document IIW-1823-07 (ex doc. XIII-2151r4-07 / XV-1254r4-07), December 2008,
   section 3.2 (knees 1e7 / 1e8, m = 22, figure (3.2)-2), section 4.3 (constant amplitude, eq. (4.2), table {4.3}-1: CV = 1.0) and section 4.3.1 (m2 = 2 m1 - 1, D = 0.5, D = 0.2). Freely available: https://svv.cz/files/IIW182307FatigueRecomm20121017.pdf
4. A. Hobbacher: Recommendations for Fatigue Design of Welded Joints and Components, 2nd edition. Springer (IIW Collection), Cham, 2016, doi:10.1007/978-3-319-23757-2.
5. EN 1999-1-1 Eurocode 9: Design of aluminium structures - Part 1-1 (named in a warning only). (not verified)
6. J. Leinveber, P. Vávra: Strojnické tabulky, 6th edition. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, pp. 711-712 (selection of ČSN 05 0120): two longitudinal
   fillet welds tau_par = N / (2 x 0.7 t l), bending of two fillet welds 3 M_o / (a l^2). The FEAB line model gives the same
   nominal throat stresses. ČSN 05 0120 compares the whole throat stress with an allowable stress; EN 1993-1-8 resolves it
   into sigma_perp, tau_perp and tau_par, as FEAB does (checked 29. 11. 2026).

## fastener_data

### Purpose
The tables of standard fasteners and weld filler metals in `feab/analytic/data/fasteners.json`, read by `feab/analytic/fasteners.py`.

### Method
- Metric ISO thread [1]: d2 = d - 0.649519 P, d3 = d - 1.226869 P, d1 = d - 1.082532 P, stress area A_s = pi/4 ((d2 + d3) / 2)^2.
- Tables, each with its standard as named in the file:

| Table | Sizes | Standard |
|---|---|---|
| pitch | M2 ... M42 | ISO 261 (coarse) |
| hex_head (s, k, d_w) | M2 ... M42 | ISO 4014 / ISO 4017, product grade A |
| socket_head (d_k, k, s, d_w) | M2 ... M36 | ISO 4762:1997 |
| nut (m) | M2 ... M42 | ISO 4032 (s and d_w as the hexagon head) |
| washer (d1, d2, h) | M2 ... M36 | ISO 7089 |
| clearance (fine, medium, coarse) | M2 ... M42 | ISO 273 |
| classes (Rm, Rp0.2, f_ub, f_yb, E, alpha, tau_B / Rm) | 4.6 ... 12.9, A2 / A4 -50 / -70 / -80 | ISO 898-1, ISO 3506-1, f_ub and f_yb of EN 1993-1-8 table 3.1 |
| fillers (Re, Rm) | 9 filler metals | ISO 14341-A, ISO 2560-A, ISO 14343-A, AWS A5.18 |

### Why this option
Data in one file with its standard per table can be checked and replaced without a code change.
A size that a table does not have is an error, never a silent estimate (the old FEA Studio tables estimated the M2 / M2.5 rows silently).

### Internal procedure
- The rows were taken from secondary web sources (manufacturer tables), not from the standards themselves.
- A check against a printed handbook [9] found agreement for M2 to M24 in these tables: ISO 273 clearance holes,
  ISO 4014/4017 heads (s, k, d_w of product grade A), ISO 4032 nut heights and ISO 7089 washers.
- The handbook [9] supplied three missing values: d_w of the hexagon head for M2 (3.07 mm) and M2.5 (4.07 mm), and the
  ISO 7089 washer of M2.5 (d1 2.7, d2 6.0, h 0.5 mm).
- The handbook lists ISO 4762 only from M3. M3 and M4 agree. The M2 and M2.5 socket-head rows stay unchecked.
- The nut uses d_w and s of the hexagon head table. The handbook gives the nut d_w separately (M2: 3.1 mm); the
  difference is below 0.05 mm.
  The program then refuses with "not sourced; give the value explicitly" instead of estimating.
- Class 8.8 has the higher minimum (Rm 830, Rp0.2 660) above d = 16 mm.
- alpha is typical (steel 11.5e-6, austenitic 16e-6 1/K); tau_B / Rm comes from the VDI 2230 literature and is approximate.
- A custom bolt material (A286, titanium, Inconel ...) takes the user's values and is not an EN 1993-1-8 class.
- The socket head row uses the 1997 edition of ISO 4762; the current edition is ISO 4762:2004 (rows not compared).

### Checks
`FastenerError` for an unknown size, class or a null value; a custom material needs 0 < Rp0.2 <= Rm, E > 0, 0 < tau_B / Rm <= 1.

### Validation
`tests/test_analytic_bolts.py::test_thread_tables` (A_s of M10 58.0, M8 36.6, M16 157, M20 245 mm^2 as ISO 898-1),
`test_small_sizes_and_clear_errors` (M2 / M2.5 values from the handbook [9]), `test_a_value_that_is_not_sourced_is_refused`, `test_custom_bolt_material`, `test_weld_filler_table`.

### Sources
1. ISO 261:1998 ISO general purpose metric screw threads - General plan; ISO 724 (basic dimensions) and ISO 965-1 (tolerances). (ISO 724 and ISO 965-1 not verified)
2. ISO 898-1:2013 Mechanical properties of fasteners made of carbon steel and alloy steel - Part 1: Bolts, screws and studs with specified property classes.
3. ISO 3506-1:2020 Fasteners - Mechanical properties of corrosion-resistant stainless steel fasteners - Part 1.
4. ISO 4762:2004 Hexagon socket head cap screws (the table is labelled ISO 4762:1997).
5. ISO 4014 / ISO 4017 Hexagon head bolts / screws, product grades A and B. (edition not verified)
6. ISO 4032:2012 Hexagon regular nuts (style 1). ISO 7089:2000 Plain washers - Normal series - Product grade A. ISO 273:1979 Fasteners - Clearance holes for bolts and screws.
7. EN 1993-1-8:2005, table 3.1 (nominal f_yb, f_ub). (not verified)
8. ISO 14341, ISO 2560, ISO 14343 and AWS A5.18 (filler metals; values as listed in the file). (not verified)
9. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition, Albra, Úvaly 2017, ISBN 978-80-7361-111-8 (standards valid on
   1 January 2017): pages 401 (ČSN EN 20273), 412 (ČSN EN ISO 4014/4017), 420 (ČSN EN ISO 4762), 432 (ČSN EN ISO 4032),
   446 (ČSN EN ISO 7089).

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

## plate

### Purpose
Bending of thin flat plates of constant thickness: circular and annular plates with any pair of edge conditions, and
rectangular plates that are simply supported or clamped on all four edges. The calculator gives w_max, the moments,
sigma_max and its place, the reactions and, if a density is given, the first natural frequency.

### Method
- Kirchhoff plate theory: D = E t^3 / (12 (1 - nu^2)), sigma = 6 M / t^2 at the surfaces [1].
- Circular and annular plates: the exact axisymmetric solution w = A + B rho^2 + C ln rho + K rho^2 ln rho + q a^4 rho^4 / (64 D)
  with rho = r / a, one set (A, B, C, K) per radial segment [1, chapter 3].
  - The segments end at the inner and outer edge, at the limits of the pressure band and at the ring loads.
  - At a segment end w, the slope and M_r are continuous. The total shear 2 pi r Q_r jumps by the ring force.
  - Edge conditions: clamped (w = 0, slope = 0), simply_supported (w = 0, M_r = 0), free (M_r = 0, shear = edge ring force),
    guided (slope = 0, shear = edge ring force). A solid plate has no ln rho term; a central point force P sets K = P a^2 / (8 pi D).
  - M_r = -D (w'' + nu w' / r), M_t = -D (w' / r + nu w'').
- A central force on a solid plate with a load radius r_o < 0.5 t: `sigma_centre_equivalent_radius` is the centre stress
  with the equivalent radius r'_o = sqrt(1.6 r_o^2 + t^2) - 0.675 t [2, chapter 11]. A point force (r_o = 0) uses this
  value as `sigma_max`. For 0 < r_o < 0.5 t, `sigma_max` is the larger of the two values. This is the thin-plate value on
  the real load circle (on the safe side; about 25 % above the r'_o value at r_o = 0.1 t).
- Rectangular plate, simply supported: the Navier double sine series [1, chapter 5]:
  w = sum W_mn sin(m pi x / a) sin(n pi y / b), W_mn = q_mn / (pi^4 D ((m/a)^2 + (n/b)^2)^2).
  Uniform pressure: q_mn = 16 q / (pi^2 m n) for odd m, n. A patch u x v with the force P at (x0, y0):
  q_mn = 4 P / (a b) sin(alpha x0) sinc(alpha u / 2) sin(beta y0) sinc(beta v / 2).
  The edge reaction is the Kirchhoff shear V = Q + dM_xy/ds; the corner forces are 2 M_xy.
- Rectangular plate, clamped, uniform pressure: the Ritz method. The functions are x^2 (a - x)^2 y^2 (b - y)^2 P_i P_j
  (even Legendre polynomials, 7 x 7 functions). The energy is D/2 int (Laplace w)^2 dA - q int w dA. The Gauss-curvature term
  integrates to zero for clamped edges [1].
- First natural frequency: f1 = lambda^2 / (2 pi a^2) sqrt(D / (rho t)).
  - Circular plate: lambda from the Bessel characteristic equation [3, chapter 2].
  - Simply supported rectangle: exact, lambda^2 = pi^2 (1 + (a / b)^2).
  - Clamped rectangle: the lowest eigenvalue of the Ritz stiffness and mass matrices.

### Why this option
- The segment solution is exact for every load mix that the calculator accepts. One solver replaces the many cases of the
  handbook tables, so the tables become independent checks.
- The Navier series is the standard exact solution of a simply supported rectangle. It works for any patch position.
- A clamped rectangle has no simple closed form. The Ritz method with clamped polynomial functions converges fast and is
  short. It is a calculation, not a copy of a table; the table values check it.

### Internal procedure
- The circular plate solves a dense 4n x 4n system (n = number of segments). The condition number is checked; above 1e12
  the calculator gives a warning.
- At least one edge must be clamped or simply_supported. Otherwise the plate can move as a rigid body; the calculator refuses.
- A ring load on a held edge goes directly into the reaction of that edge.
- The profile has `points` radii plus all segment ends. Under a point force the moments are singular at r = 0; the profile
  starts at r > 0 and w_max is taken at r = 0.
- The Navier series uses 200 x 200 terms. A small patch increases the number of terms up to 1000. The reactions use 2000
  terms because the Kirchhoff shear converges slowly.
- Point force on a rectangle (u = 0 or v = 0): only w is given. The stresses are singular; give a patch size.
- Warnings: w_max > t / 2 (membrane action is not small, the linear result is too large), t > span / 10 (thick plate, no
  shear deformation).
- f1 is given only for a solid circular plate (clamped or simply supported) and for the two rectangular cases.

### Checks
Self-check:
- The sum of the edge reactions equals the total load (circular 1e-9, rectangular with 2000 terms 1e-3).
- Element equilibrium d(r M_r)/dr - M_t = r Q_r by central differences at interior points, independent of the solve (1e-5).
- Solid circular plate with full uniform pressure or a point force: w(0), M(0) and the clamped edge moment against the closed
  forms of [1] (1e-9).
- Navier: the change of the governing moment between N and N/2 terms (5e-3).
- Rectangle with nu = 0.3 and b/a = 1, 1.5 or 2: w_max and M_max against table 8 of [1]. Square: the edge reaction at the
  middle (0.420 q a) and the corner force (0.065 q a^2).
- Clamped rectangle: the edge moment with 7 x 7 and with 5 x 5 functions (2e-3). Square: the values of [4] (5e-3 limit,
  1e-3 typical); b/a = 1.5 and 2: table 35 of [1] (three digits).
- Natural frequency: clamped circle lambda^2 = 10.2158 [3]; clamped square lambda^2 = 35.99 [3].

### Validation
`tests/test_analytic_plates.py`:
- Clamped circle q = 0.1 MPa, a = 100, t = 5: w = q a^4 / (64 D) = 0.0650 mm, edge stress 3 q a^2 / (4 t^2) = 30 MPa (to 1e-12).
  Simply supported: w = 0.265 mm, centre stress 49.5 MPa (1e-12).
- Point force 1000 N, clamped: w = P a^2 / (16 pi D) (1e-6). A load circle c = 10 mm, simply supported: M(0) and w(0) by the
  closed forms of [1], section 19 (1e-12).
- A free hole of radius 0.001 a: w equals the solid plate (1e-4); the hoop stress at the hole is twice the solid centre
  stress (1e-4).
- Annular plate, clamped outside, guided inside: Maxwell-Betti reciprocity of two ring loads (1e-10).
- Simply supported rectangle, b/a = 1, 1.5, 2: table 8 of [1] (alpha, beta) within 0.06 %. Square: edge reaction 0.09 %,
  corner force 0.05 %.
- Clamped rectangle: square w 8e-7, edge moment 1.6e-4, centre moment 4e-6 against [4]; b/a = 1.5 and 2 within 0.3 % of table 35.
- Frequencies: clamped circle lambda^2 = 10.21583 (2.6e-6 against 10.2158); simply supported circle 4.9351 against 4.935;
  clamped square 35.985 against 35.99 [3].

### Sources
1. S. Timoshenko, S. Woinowsky-Krieger: Theory of Plates and Shells, 2nd edition. McGraw-Hill, New York, 1959. Chapter 3
   (circular plates, sections 15 to 19), chapter 5 (Navier solution), table 8 (simply supported rectangle, nu = 0.3) and
   table 35 (clamped rectangle). (table numbers and values not verified against the book)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7th edition. McGraw-Hill, New York, 2002. Chapter 11
   (flat plates), equivalent radius r'_o for a concentrated load. (section not read; the point-load result is confirmed
   in [5])
3. A. W. Leissa: Vibration of Plates. NASA SP-160, Washington, 1969. Chapter 2 (circular plates), chapter 4 (rectangular
   plates). (lambda values not verified against the book)
4. R. L. Taylor, S. Govindjee: Solution of clamped rectangular plate problems. Communications in Numerical Methods in
   Engineering 20 (2004), 757-765. (values not verified)
5. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, pp. 461-462, table 5.9 (nu = 0.3; checked 29. 11. 2026).
   Circular plate, uniform pressure, simply supported / clamped: w_max = 0.7 / 0.17 p r^4 / (E t^3) (FEAB 0.6956 / 0.1706),
   sigma_max = 1.25 / 0.75 p (r/t)^2 (FEAB 1.2375 / 0.75; the book rounds 3 (3 + nu) / 8). Central force: w_max = 0.55 /
   0.215 F r^2 / (E t^3) (FEAB 0.5515 / 0.2172) and sigma_max = F / t^2 (0.63 lg (r/t) + 1.15), clamped + 0.675. The
   coefficient 0.63 = 3 (1 + nu) / (2 pi) belongs to the natural logarithm, so 'lg' in the book is ln. With ln the book
   gives the FEAB point-force value (r'_o at r_o = 0) to 0.2 % (r/t = 20: 3.037 / 3.035 and 2.562 / 2.557).
   Square plate: clamped w = 0.0138 p a^4 / (E t^3) and sigma = 0.308 p (a/t)^2 (FEAB 0.01382 / 0.3080); simply
   supported w = 0.0443 (FEAB 0.04436), but sigma = 0.278 p (a/t)^2 is 3.2 % below FEAB 0.2873 (= 6 x 0.0479, the moment
   coefficient of [1]); the book does not explain its value.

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
`tests/test_analytic_vessels.py`:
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
`tests/test_analytic_springs.py`:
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
`tests/test_analytic_bonded.py`:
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
`feab/analytic/machine.py`, `SnapFitCalc`; the allowed strain row when `eps_allow` is given.

### Checks
Self-check (constant section): P = 3 E I y / L^3 and eps = P L h / (2 E I) of beam theory to 1e-12.

### Validation
`tests/test_analytic_machine.py::test_snap_fit_bayer`: strain, force and mating force by hand; the tapered hook strains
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
`feab/analytic/machine.py`, `FrictionCalc` (`case`).

### Checks
Self-checks: F_up = G sin(a + rho) / cos rho; efficiency = F lead / (2 pi T_raise); ln(T1 / T2) = mu' theta. Missing
fields of a case: error.

### Validation
`tests/test_analytic_machine.py::test_friction_cases`: the three cases by hand (an M10 power screw, a flat and a V-belt).

### Sources
1. J. E. Shigley, C. R. Mischke: Mechanical Engineering Design. McGraw-Hill (power screws, belts).
2. H. Wittel et al.: Roloff/Matek Maschinenelemente. Springer Vieweg (screw friction angle rho').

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
`feab/analytic/machine.py`, `DampingCalc`: exactly one input value, or the Rayleigh pair.

### Checks
Self-checks: the log decrement back to zeta, both Rayleigh points reproduced to 1e-12; two inputs or zeta >= 1: error.

### Validation
`tests/test_analytic_machine.py::test_damping_conversions_and_rayleigh`: all five inputs of zeta = 0.02 give Q = 25.

### Sources
1. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998.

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
- Code: `feab/analytic/mech_joints.py`, `KeySplineCalc`. The table `KEYS` holds DIN 6885-1.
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
`tests/test_analytic_mech_joints.py`. The values are recomputed by hand with the formulas of the sources; no printed
worked example was at hand.
- DIN 6885-1 rows for d = 30, 30.01 and 45; d = 600 is refused.
- d = 45, l = 56 form A, T = 500 N m:
  - l_tr = 42;
  - p_shaft = F_t / (5.5 x 42), p_hub = F_t / (3.5 x 42), tau = F_t / (14 x 42);
  - the allowables 295, 250 and 295 / sqrt 3 MPa;
  - the required length.
- Two keys of form B with K_A = 1.5.
- ISO 14 8 x 36 x 40 with g = 0.3 and DIN 5480 W 45 x 2 x 21 by hand (d_m = 42, h' = 1.64).
- Refusals: missing d or module, l_tr <= 0, t1 >= h, three keys.

`tests/test_analytic_verification.py`:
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
- Code: `feab/analytic/mech_joints.py`, `PinCalc`.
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
`tests/test_analytic_mech_joints.py`. The values are recomputed by hand with the formulas of [1].
- Clevis d = 20, F = 20 kN, t_S = 25, t_G = 12:
  - M = 122.5 N m, sigma_b, tau, p_S = 40 MPa, p_G;
  - the estimated allowables 120, 180 and 210 MPa at Rm = 600;
  - the fixed-fork and fixed-eye moments.
- Single shear: bearing and shear.
- Radial pin d = 8 through D = 32 in a hub of D_N = 50: tau, p_W, p_N, and p_zul from Rm_part.
- Longitudinal pin: tau, p = 2 tau, and the pulsating allowable.
- Refusals: missing thicknesses, D_N <= D, neither Rm nor all three allowables.

`tests/test_analytic_verification.py`, the examples 9.1 to 9.4 of [1]:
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
- Code: `feab/analytic/mech_joints.py`, `RivetCalc`. It reuses `bolt_en1993` for bearing and the interaction formula.
- n must be divisible by rows.
- The distance rows count only with EN 1993-1-8; with allowable stresses they are informative.
- Allowable stresses refuse solid rivets in tension.
- The bending of the plates from the eccentricity of a lap joint is not included.

### Checks
Self-check:
- n m F_v,Ed = F (1e-12).
- At F = F_Rd, the largest utilization is exactly 1 (1e-12).

### Validation
`tests/test_analytic_mech_joints.py`. The values are recomputed by hand from the clauses of [1].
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

`tests/test_analytic_verification.py`: example 7.1 of [3], two aluminium rivets d = 8.4 mm, R_m,rivet = 300, plates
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
`feab/analytic/flange.py`, `FlangeCalc`; `k_factors(K)`, `fvf_integral(g1/g0, h/h0)`, `fv_loose(g1/g0, h/h0)`.

Internal pressure only (no external moment or axial force), flat or raised face; the option B1 = B + g1 for B < 20 g1 is
not used (conservative); the S_H limit min(1.5 S_f, 2.5 S_n) is taken as 1.5 S_f. Loose flanges with a hub use the lever arms of
loose flanges other than lap joints (h_T = (h_D + h_G)/2); a lap joint (h_T = h_G, the lap contact diameter in h_G) and the
shear in the lap (<= 0.8 S_n) are not covered. The edition 2025 moves Appendix 2 into VIII-2 4.16 with curve fits of
F_L, V_L (within -1.8 ... +3.8 % of the closed forms) and its own welded slip-on factors [6]; the closed forms of the
editions up to 2023 are used here.

### Checks
Self-check: H_D + H_T + H_G = W_m1; A_m S_b >= W_m1 and A_m S_a >= W_m2; the stresses back to the moment.

### Validation
`tests/test_analytic_flange.py`: T, U, Y, Z against table 2-7.1 (K = 1.5 and 2.0); F, V, f of a straight hub
(g1/g0 = 1) against the chart values F = 0.908920, V = 0.550103, f = 1 and the trends of the charts; a weld neck flange
recomputed by hand (gasket width, loads, areas, moments, S_H, S_R, S_T, J); a loose ring flange with a custom gasket;
refusals of inconsistent geometry, a missing hub, an unknown bolt size and a custom gasket without m, y.

`tests/test_analytic_verification.py`:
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
`tests/test_analytic_flange.py` also: F_L, V_L tend to F, V of a straight hub for a long hub (h/h0 = 3) and rise for a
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

## fatigue_life

### Purpose
Fatigue life of a part whose stress history at the critical point is known (from a hand calculation or a nominal
stress), without a mesh: damage sum, life in cycles and in repetitions of the load block, safety factor on the stress
amplitude.

### Method
- S-N curve in amplitudes (Basquin with a knee): N = N_D (S_D / S)^k for S >= S_D; below the knee by the Miner variant
  (Haibach 2006, 6.2): original = fatigue limit (no damage), elementary = slope k, Haibach = k2 = 2k - 1, custom k2.
- Component fatigue strength S_D = sigma_W C_s C_d C_R / K_f (or sigma_W / K_total); sigma_W given or estimated
  f_W Rm (FKM guideline 2020: f_W of the material `group`, steel 0.45, aluminium 0.30); C_R of Shigley table 6-5.
- Mean stress: equivalent fully reversed amplitude S_ar = S_a S_D / S_A(S_m) with Goodman 1 - S_m/Rm, Gerber
  1 - (S_m/Rm)^2, Soderberg 1 - S_m/Re (a compressive mean gives no benefit); FKM (4.4.2.3) M = a_M 1e-3 Rm + b_M
  of the `group` (steel 0.35, -0.10; cast steel 0.35, 0.05; ductile iron 0.35, 0.08; malleable iron 0.35, 0.13; grey iron 0, 0.5;
  wrought aluminium 1.0, -0.04; cast aluminium 1.0, 0.20; from memory of the guideline, not verified), S_ar = the S_W of the Haigh diagram through the point by regime: R > 1 S_a (1 - M), -inf < R <= 0 S_a + M S_m,
  0 < R < 0.5 (1 + M)(S_a + M S_m / 3)/(1 + M/3), R >= 0.5 S_a (1 + M)^2/(1 + M/3); SWT S_ar = sqrt((S_a + S_m) S_a).
- Load: a constant amplitude, a spectrum (amplitude, mean, cycles) or a time series counted by rainflow (ASTM E1049-85
  (2017) 5.4.4, three-point method; the residue as half cycles; a repeated block is first rotated to its largest
  absolute value so all cycles close).
- Palmgren-Miner: D = repetitions sum n_i / N_i <= D_limit; life = D_limit / D_1 repetitions; safety j = the factor on
  all amplitudes (means fixed) at which D = D_limit (Brent's method; for the original rule the smallest such factor).
- Curves: Haigh diagram {x = S_m, S_a} of the chosen criterion through S_D, S-N curve {x = N, S_a}.

### Why this option
The nominal or local stress approach of the FKM guideline and of Haibach, for the quick life estimate before (or
instead of) a fatigue run on a mesh.

### Internal procedure
`feab/analytic/fatigue_life.py`, `FatigueLifeCalc`; `rainflow(x, close)` (own compact counter: the analytic layer may not
import `feab.kernel.rainflow`).

Uniaxial stress, high-cycle fatigue (N > 1e4, elastic), linear damage accumulation without sequence effects; the
estimate from Rm has a large scatter (50 % survival).

### Checks
Self-check: the damage sum recomputed from S_ar; for an open history 2 sum(counts) = reversals - 1; D at 0.999999 j is
below and at 1.000001 j above D_limit.

### Validation
`tests/test_analytic_fatigue_life.py`: the rainflow example of ASTM E1049 figure 6 (ranges 3, 4, 6, 8, 9 with 0.5, 1.5,
0.5, 1.0, 0.5 cycles) and its closed block; constant amplitude by hand for the three Miner rules (N, D, life, safety);
the six mean stress criteria and the four FKM regimes by hand; a spectrum with notch, surface and reliability factors;
a history; refusals. `tests/test_analytic_verification.py`: the reliability factors equal k_e = 1 - 0.08 z_a of [4] (the formula behind table 6-5).

### Sources
1. ASTM E1049-85 (reapproved 2017): Standard Practices for Cycle Counting in Fatigue Analysis, 5.4.4.
2. FKM guideline: Analytical Strength Assessment of Components, 7th ed., VDMA 2020, 4.2, 4.4.2.3.
3. Haibach, E.: Betriebsfestigkeit, 3rd ed., Springer 2006, 6.2.
4. Budynas, R. G., Nisbett, J. K.: Shigley's Mechanical Engineering Design, 10th ed., McGraw-Hill 2015, 6.9-6.12, table 6-5.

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
`feab/analytic/hardness.py`, `HardnessCalc`; the table as data `TABLE`.

Unalloyed and low-alloy steels; not cold-worked, austenitic or case-hardened material. Conversions are approximate
(ISO 18265: an indication only; the tensile strength is the least reliable).

### Checks
Self-check: the round trip value -> HV -> value.

### Validation
`tests/test_analytic_hardness.py`: rows of table A.1 (HV 200, 300, 400, 600) in both directions from every scale; an
interpolated HRC value; the range warnings above 650 HV; refusals of values outside the table.
`tests/test_analytic_verification.py`: the whole table against the published copy of table A.1 [4] (97 rows: Rm, HV, HBW, HRB, HRC); this found and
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
  mean and amplitude separately.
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
  - Transverse hole and a notch with a given alpha: alpha given, G' = 2.3 / r and 1.15 / r (hole: r = d_0 / 2).
- Key seat and interference fit: test values at d_BK = 40 mm [2]: key seat beta_sigma = 3 (sigma_B(d) / 1000 MPa)^0.38,
  beta_tau = 0.56 beta_sigma + 0.1; interference fit beta_sigma = 2.7 (sigma_B(d) / 1000 MPa)^0.43, beta_tau = 0.65
  beta_sigma; converted to d by beta(d) = beta(d_BK) K3(d_BK) / K3(d), K3(d) = 1 - 0.2 lg beta(d_BK) lg(d / 7.5 mm) / lg 20.
- Total influence factor K = (beta / K2(d) + 1 / K_F - 1) / K_V; K2(d) = 1 - 0.2 lg(d / 7.5 mm) / lg 20 (7.5 to 150 mm;
  tension K2 = 1); K_F,sigma = 1 - 0.22 lg(R_z / um) (lg(sigma_B(d) / 20 MPa) - 1), K_F,tau = 0.575 K_F,sigma + 0.425.
- Part: sigma_WK = sigma_W(d) / K, psi_K = sigma_WK / (2 sigma_B(d) - sigma_WK), yield strength of the part
  sigma_FK = K1 K2F gamma_F R_e (torsion / sqrt 3). K2F (DIN 743-1 table) = 1.2 bending and torsion of a solid shaft, 1.1
  bending of a hollow shaft, 1.0 tension, a hard surface layer (K_V > 1) and hollow torsion; gamma_F = 1, 1.05, 1.1, 1.15 for alpha <= 1.5, 2, 3, > 3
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
- `feab/analytic/shaft_din743.py`, `ShaftCalc`; the components are numpy arrays (zd, b, t).
- `alpha_sigma`, `alpha_zd`, `alpha_tau` override the formula values of a shoulder or groove (a value from a chart or an
  FE analysis); the geometry then gives only G'.
- A mean stress beyond the yield line of the part (sigma_ADK <= 0) is refused.
- Rows: `fatigue` S_min <= S_D, `yield` S_min <= S_F (utilization S_min / S).
- Warnings: estimated fatigue strengths, K_V taken as given, test values of key seat and interference fit, D / d > 2 or
  r / d < 0.02 (range of the alpha formulas).
- Not included: finite life (Zeitfestigkeit), notch superposition (shoulder with an undercut), case-hardened and nitrided
  steels' own K1 curves (give the strengths of the part and `material = none`), the d_eff of hollow blanks (give `d_eff`).

### Checks
Self-check: every permissible amplitude lies on the boundary of the Haigh diagram of the part:
min(sigma_WK - psi sigma_m, sigma_FK - sigma_m) - sigma_ADK = 0 at the limit mean stress of the load case (1e-9).

### Validation
`tests/test_analytic_shaft.py`:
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
- Key seat beta(d_BK) and its K3 conversion; plain shaft K = 1 / K2; K2F of the solid, hollow and hardened shaft
  (tables 3 and 4 of [1]: 1.2 / 1.1 / 1.1 bending, 1.2 / 1.0 / 1.1 torsion, hollow and hardened 1.0), gamma_F = 1 when hardened.
- Refusals: missing D, d_i >= d, R_e >= R_m, hole without alpha, beta without values, load case 3, mean stress above the yield.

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
- `feab/analytic/critical_speed.py`, `CriticalSpeedCalc`, `beam_model`.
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
`tests/test_analytic_critical_speed.py`:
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
`tests/test_analytic_verification.py`:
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
- `feab/analytic/bearing_iso281.py`, `RollingBearingCalc`, `a_iso`, `nu1`.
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
`tests/test_analytic_rolling_bearing.py`:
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
`tests/test_analytic_verification.py`:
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
