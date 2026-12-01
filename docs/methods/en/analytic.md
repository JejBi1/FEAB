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

## arc

### Purpose
End displacements and the clamp moment of a circular arc cantilever under end loads.

### Method
Castigliano [1]: u_i = sum_j C_ij P_j with C_ij = integral (m_i m_j / EI + n_i n_j / EA + v_i v_j / (G A_s)) ds,
P = (F_r, F_t, M); m, n, v are the section forces of unit end loads.

### Why this option
The energy method gives the full 3 x 3 compliance of the arc with the optional axial and shear terms in closed form.

### Internal procedure
- The arc of radius R and angle theta is clamped at angle 0 (point (R, 0)) and runs anticlockwise.
  F_r points radially out, F_t towards increasing angle, M is anticlockwise.
- The integrals use 64-point Gauss-Legendre quadrature; for the smooth trigonometric integrand the error is at round-off level.
- Thin bar assumption: R much larger than the section height.
- The shear area defaults to the section shear area or 5/6 A.

### Checks
Self-check: symmetry of the compliance (Maxwell), max |C - C^T| / max |C| <= 1e-12.

### Validation
`tests/test_analytic_curved.py::test_arc_quarter_and_half`: closed forms of the quarter and half arc to 1e-12;
`test_arc_axial_shear_and_straight_limit`: the straight limit F L^3 / (3 EI) to 1e-4.
`tests/test_frame_cases.py::test_f4_quarter_arc_against_castigliano`: the frame element agrees to 2e-4.

### Sources
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, 2012 (chapter 9).
2. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968 (energy theorems).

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
  punching 0.6 pi d_m t_p f_u / gamma_M2, bearing k1 alpha_b f_u d t / gamma_M2; slip 3.9 with F_p,C = 0.7 f_ub A_s; gamma_M2 = gamma_M3 = 1.25.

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

## plate_buckling

### Purpose
Elastic buckling of a flat rectangular plate under in-plane compression, shear and their combination. Use it to check
panels, webs and skins before or next to a linear buckling FE analysis.

### Method
- Plate a (along x) x b (along y), thickness t. sigma_x acts on the edges of length b, sigma_y on the edges of length a.
  Compression is positive.
- Critical stress: sigma_cr = k pi^2 E / (12 (1 - nu^2)) (t / w)^2. w is the loaded width (b for sigma_x). For shear, w is
  the shorter side [1].
- All edges simply supported, uniform sigma_x: k = min over m of (m b / a + a / (m b))^2 (Bryan) [1]. The square plate
  gives k = 4.
- Simply supported, sigma_x and sigma_y together: the Navier series gives the exact load factor
  lambda = min over m, n of pi^2 D (m^2/a^2 + n^2/b^2)^2 / (t (sigma_x m^2/a^2 + sigma_y n^2/b^2)) [1].
- Simply supported, linear sigma_x across b with the stress ratio psi: k from EN 1993-1-5 table 4.1 (4.0, 8.2 / (1.05 + psi),
  7.81, 7.81 - 6.29 psi + 9.78 psi^2, 23.9, 5.98 (1 - psi)^2) [2].
- Shear: k_s = 5.34 + 4 (s/l)^2 for simply supported edges [2] and 8.98 + 5.6 (s/l)^2 for clamped edges [3]; s and l are
  the shorter and the longer side.
- Other edges for sigma_x: all clamped k = 6.97; loaded edges and one side simply supported, other side free
  k = 0.425 + (b/a)^2; one side clamped, other side free k = 1.277 [1, 3].
- Combination: R_n + R_s^2 = 1, R_n = 1 / lambda_n of the normal stresses, R_s = tau / tau_cr [3]. The load factor lambda solves
  lambda R_n + lambda^2 R_s^2 = 1. Margin of safety MS = lambda / FoS - 1.
- Plasticity (option): Ramberg-Osgood curve eps = sigma/E + 0.002 (sigma / sigma_02)^n. The reduction factor is
  eta = Es/E (1/2 + 1/2 sqrt(1/4 + 3/4 Et/Es)) for compression [4, 5] and eta = Es/E for pure shear (not verified). The
  program solves sigma = eta(sigma) sigma_el.

### Why this option
The Bryan and Navier series are exact for simply supported plates and cost nothing. Fixed coefficients cover the other
edge conditions. The parabolic interaction is the usual aerospace rule for compression plus shear.

### Internal procedure
- For clamped and free-edge cases, k is the minimum over the aspect ratio of a long plate. This is a lower bound, so the
  result is conservative for short plates. The result gives a warning.
- sigma_y is only available for simply supported edges. A stress ratio psi < 1 needs sigma_y = 0.
- Tension is not credited in the combination with shear (R_n >= 0). The result gives a warning.
- With plasticity, the program applies eta to the von Mises stress of the combination. This is an approximation; the
  result says so in `validity`.
- Without plasticity data, `validity` says that the result is valid only below the proportional limit.

### Checks
Self-check: sigma_cr_x / (k_x sigma_e) - 1 = 0 (1e-12); k_x >= 4 for simply supported edges; the double Navier series equals
the single Bryan series for sigma_x alone (1e-12); the interaction equation holds at lambda (1e-12); eta <= 1.
Check row: FoS x interaction index <= 1.

### Validation
`tests/test_analytic_plate_buckling.py`: square plate k = 4 (1e-14); k = 4.5 at a/b = sqrt(2), 4.1667 at sqrt(6), 6.25 at 0.5;
equal biaxial compression of a square plate k = 2 (1e-12); shear k_s = 9.34 (square), 5.34 + 4 (s/l)^2, 8.98 + 5.6;
psi = 0, -1, 0.5, -2 against table 4.1; R_n = R_s = 0.5 gives lambda = sqrt(5) - 1 (1e-12); the plasticity solution
satisfies sigma = eta sigma_el (1e-10).

### Sources
1. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2nd edition. McGraw-Hill, 1961, chapter 9 (sections 9.2,
   9.3, 9.7). (section numbers not verified)
2. EN 1993-1-5:2006 Eurocode 3: Design of steel structures - Part 1-5: Plated structural elements, table 4.1 and annex A.3.
   (not verified against the text of the standard)
3. E. F. Bruhn: Analysis and Design of Flight Vehicle Structures. Jacobs Publishing, 1973, chapter C5 (clamped and free-edge
   coefficients, interaction R_c + R_s^2 = 1). (not verified)
4. E. Z. Stowell: A Unified Theory of Plastic Buckling of Columns and Plates. NACA, 1947 (the reference [139] of source 5).
   (not verified)
5. M. W. Hilburger: Buckling of Thin-Walled Circular Cylinders, NASA/SP-8007-2020/REV 2, NASA Langley Research Center,
   November 2020, equation 30 (the plate plasticity factor quoted from source 4).

## shell_buckling

### Purpose
Buckling of a thin isotropic circular cylinder under axial force, bending moment and external pressure, and of a sphere or
spherical cap under external pressure. The result gives the classical value, the knock-down factor gamma, the design value and
the margin of safety.

### Method
Cylinder, NASA/SP-8007-2020/REV 2, section 4.1.1 [1]:
- Curvature parameter Z = L^2 / (r t) sqrt(1 - nu^2) (eq. 4). D = E t^3 / (12 (1 - nu^2)).
- Axial compression: N_x = k_x pi^2 D / L^2 (eq. 1), k_x = minimum over m and beta of eq. 2 with gamma Z. The minimum is
  k_x = 1 + 12 (gamma Z)^2 / pi^4 for gamma Z < 2.85 and 4 sqrt(3) gamma Z / pi^2 above. Above, the stress is
  sigma = gamma E t / (r sqrt(3 (1 - nu^2))) = 0.605 gamma E t / r (eq. 7, 8).
- gamma = 1 - 0.901 (1 - e^-phi), phi = sqrt(r/t) / 16 (eq. 9, 10).
- Bending: the same critical stress with gamma = 1 - 0.731 (1 - e^-phi) (eq. 13 to 15); M_cr = pi r^2 N_x.
- External pressure: k_y of eq. 20 (lateral) or k_p of eq. 22 (hydrostatic), minimum over beta; p = k pi^2 D / (r L^2)
  (eq. 19, 21). A long cylinder buckles into an oval: p = gamma E / (4 (1 - nu^2)) (t/r)^3 (eq. 27). The classical value is
  the larger of the two. The design value uses gamma = 0.5625 inside Z (eq. 28) or gamma = 0.90 for the oval mode (eq. 29).
- Interaction: R_c + R_b + R_p = 1 (eq. 41, 44). MS = 1 / (FoS x sum R) - 1.
- Plasticity (option, axial and bending): eta = sqrt(Es Et) / E (eq. 11) with Ramberg-Osgood moduli.

Sphere, NASA SP-8032 [2]:
- p_cl = 2 E / sqrt(3 (1 - nu^2)) (t / R)^2 (eq. 2, Zoelly).
- lambda = [12 (1 - nu^2)]^(1/4) sqrt(R/t) 2 sin(phi/2), phi = half angle of the cap (eq. 3).
- p_cr / p_cl = 0.14 + 3.2 / lambda^2 for lambda > 2 (eq. 4).

### Why this option
The NASA monographs are the reference design rules for thin shells of launch vehicles and spacecraft. Their knock-down factors
are lower bounds of many tests. The full minimum of eq. 2 and eq. 20 also covers short cylinders.

### Internal procedure
- The ends of the cylinder are simply supported (the theory of SP-8007).
- The user can override each knock-down factor (`gamma_axial`, `gamma_bending`, `gamma_pressure`).
- Warnings: r/t > 1500 (no test data), L/r > 5 (gamma not verified, check column buckling of the tube), r/t < 10 (not a thin
  shell), internal pressure (not credited), lambda <= 2 for a cap.
- Plasticity is not applied to pressure and to the sphere.

### Checks
Self-check: the classical stress equals E t / (r sqrt(3 (1 - nu^2))) for Z > 2.85 and is higher for shorter cylinders
(1e-12); every knock-down factor lies in (0, 1]; the classical pressure is not below the ring value 3 D / r^3; eta <= 1;
sphere: p_cl / (2 E (t/R)^2 / sqrt(3 (1 - nu^2))) - 1 = 0, and the membrane stress at p_cl equals the classical cylinder
stress (1e-12). Check row: FoS x sum of the load ratios <= 1.

### Validation
`tests/test_analytic_shell_buckling.py`: classical axial stress 0.6052 E t/r; gamma = 0.58127 at r/t = 100; the moderate
pressure minimum against eq. 24 (2e-3 at gamma Z = 7.6e5); the oval mode equals eq. 27 (1e-14) with gamma 0.90; hydrostatic
below lateral for a short cylinder; sphere p_cl = 1.2104 E (t/R)^2 and gamma = 0.14 + 3.2 / lambda^2.

### Sources
1. M. W. Hilburger: Buckling of Thin-Walled Circular Cylinders, NASA/SP-8007-2020/REV 2. NASA Langley Research Center,
   November 2020 (first edition September 1965, first revision August 1968), section 4.1.1, equations 1 to 29, 41 to 45.
2. NASA SP-8032: Buckling of Thin-Walled Doubly Curved Shells. NASA, August 1969, section 4.2.1.1, equations 1 to 4.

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

## pressure_cylinder

### Purpose
Stresses and displacements of a thick-walled cylinder or sphere under internal and external pressure (Lame). The calculator
also gives the thin-wall values for comparison.

### Method
- Cylinder [1, 2]: sigma_r = A - B / r^2, sigma_theta = A + B / r^2 with A = (p_i r_i^2 - p_o r_o^2) / (r_o^2 - r_i^2) and
  B = (p_i - p_o) r_i^2 r_o^2 / (r_o^2 - r_i^2).
- Axial stress by the end condition:
  - open: sigma_z = F / A (F = `axial_force`, default 0);
  - closed: sigma_z = (p_i pi r_i^2 - p_o pi r_o^2 + F) / A (the end caps carry the pressure);
  - plane_strain: eps_z = 0, sigma_z = 2 nu A - E alpha dT.
- Sphere [1, 2]: sigma_r = C - D / r^3, sigma_t = C + D / (2 r^3) with C = (p_i r_i^3 - p_o r_o^3) / (r_o^3 - r_i^3) and
  D = (p_i - p_o) r_i^3 r_o^3 / (r_o^3 - r_i^3).
- u_r = r eps_theta from Hooke's law, plus r alpha dT for a uniform temperature change.
- Von Mises and Tresca from the three principal stresses (sigma_r, sigma_theta, sigma_z).
- Thin wall with the mean radius r_m: sigma_theta = dp r_m / t (cylinder), sigma_z = dp r_m / (2 t) (closed cylinder),
  sigma = dp r_m / (2 t) (sphere).

### Why this option
Lame is the exact linear-elastic solution away from the end caps. The thin-wall formulas are given next to it, so the user
sees the error of the thin-wall model.

### Internal procedure
- The profile has `points` radii from r_i to r_o. The maximum von Mises stress and its radius come from this profile.
- `Re` adds a row "sigma_vM,max <= Re".
- Warning for t / r_i < 0.1 (thin wall).
- A uniform dT with open or closed ends gives no stress; only u_r changes (warning).
- The end zones near the caps are not included (Saint-Venant).

### Checks
Self-check (independent of the closed forms, by Gauss-Legendre integration and finite differences):
- Half-cylinder equilibrium: int sigma_theta dr = p_i r_i - p_o r_o (1e-10). Sphere: int sigma_theta 2 pi r dr = p_i pi r_i^2 - p_o pi r_o^2.
- Closed cylinder: int sigma_z 2 pi r dr = end-cap force (1e-10).
- Boundary conditions sigma_r(r_i) = -p_i, sigma_r(r_o) = -p_o.
- Compatibility: du_r/dr = eps_r by central differences (1e-6).

### Validation
`tests/test_analytic_vessels.py`:
- r_i = 50, r_o = 100, p_i = 100 MPa: sigma_theta(r_i) = 166.67 MPa, sigma_theta(r_o) = 66.67 MPa, closed-end sigma_z = 33.33 MPa,
  mean hoop stress p r_i / t (all 1e-12).
- External pressure, plane strain: sigma_theta(r_i) = -2 p_o r_o^2 / (r_o^2 - r_i^2) (1e-12).
- Thin-wall limit r / t = 1000: Lame agrees with the boiler formula within 1e-3 (cylinder hoop, axial and sphere).
- Sphere: sigma_t(r_i) = p (r_o^3 + 2 r_i^3) / (2 (r_o^3 - r_i^3)) = 71.43 MPa (1e-12).
- FEAB FE (static, tet10, a quarter of the ring mapped from the structured box mesh, 4 x 6 x 1 cells, open ends):
  u_r(r_i) -0.025 %, u_r(r_o) +0.002 %, nodal sigma_theta(r_i) -0.52 %, sigma_theta(r_o) +0.23 % against Lame.

### Sources
1. S. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, New York, 1970. Thick-walled cylinder and
   sphere (chapter 4 and chapter 14). (chapter numbers not verified)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7th edition. McGraw-Hill, New York, 2002. Chapter 13
   (thick-walled cylinders and spheres, table 13.5). (table number not verified)
3. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, pp. 458-459, eq. (68) to (71): the hoop and radial stresses at
   the bore and at the outer surface, the axial stress of a closed vessel (p_1 a^2 - p_2 b^2) / (b^2 - a^2), sigma_o = 0 for
   open ends and the changes of the radii. They are the FEAB cylinder formulas (checked 29. 11. 2026). The sphere is not on
   these pages (pp. 456-457 are not in the scan of the owner).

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
  - du_rot = free radial growth of the rotating hub bore minus that of the shaft surface (see `rotating_disc`).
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
  `pressure_cylinder` core, not the pressure formula.
- Equal materials, solid shaft: p = E U_eff (1 - Q_a^2) / (2 D_F) (1e-12).
- Equal alpha and equal temperature: the thermal change is zero.

### Validation
`tests/test_analytic_vessels.py`:
- Steel shaft and hub, D_F = 50, D_a = 100, U = 0.05 mm: p = 78.75 MPa, hub bore sigma_t = 131.25 MPa, torque by hand (1e-12).
- Aluminium hub on a steel shaft, both at 80 degC: dU = D_F (alpha_s - alpha_h) dT = -0.033 mm (1e-12).
- Smoothing 0.8 (4 + 6) um and the joining temperature by hand (1e-12).
- At the loss speed of `rotating_disc` the press_fit operating pressure is zero (1e-9); hollow shaft bore stress by hand (1e-12).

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

## rotating_disc

### Purpose
Stresses and radial displacement of a thin rotating disc of constant thickness, solid or with a bore, with optional pressures
at the bore and at the rim. Optional: the speed at which an interference fit on a shaft becomes loose.

### Method
- Plane stress, body force rho omega^2 r [1, 2]:
  sigma_r = A - B / r^2 - (3 + nu)/8 rho omega^2 r^2, sigma_theta = A + B / r^2 - (1 + 3 nu)/8 rho omega^2 r^2.
- A and B from sigma_r(r_i) = -p_i and sigma_r(r_o) = -p_o. A solid disc has B = 0.
- u_r = r (sigma_theta - nu sigma_r) / E.
- Loss speed of a fit: the free growth of the bore minus the free growth of the shaft surface equals U / 2. The fit pressure
  then falls as p(omega) = p_0 (1 - omega^2 / omega_lo^2) (linear superposition).

### Why this option
The closed solution is exact for a thin disc of constant thickness. The same constants A, B serve the Lame cylinder, so one core
gives the cylinder, the fit and the disc.

### Internal procedure
- Give exactly one of `omega` [rad/s] or `rpm`.
- The profile has `points` radii. The maximum of sigma_r of a disc with a bore and no edge pressure is at sqrt(r_i r_o); the
  calculator uses that exact place.
- `interference` needs a bore. The shaft takes the disc material if its fields are empty.
- `Re` adds a von Mises row.
- Not included: variable thickness, temperature gradients, blades (give them as a rim pressure p_o < 0).

### Checks
Self-check:
- Boundary conditions sigma_r(r_o) = -p_o and sigma_r(r_i) = -p_i (1e-12).
- Solid disc: sigma_r(0) = sigma_theta(0) = (3 + nu)/8 rho omega^2 r_o^2 (1e-12).
- Radial equilibrium d(r sigma_r)/dr - sigma_theta + rho omega^2 r^2 = 0 by central differences (1e-6).
- At the loss speed the differential growth equals U / 2 (1e-10).

### Validation
`tests/test_analytic_vessels.py`:
- Solid disc: centre stress (3 + nu)/8 rho omega^2 r_o^2 (1e-12).
- Bore radius 0.01 mm: sigma_theta at the bore = (3 + nu)/4 rho omega^2 r_o^2, twice the solid centre (1e-6).
- Bore 50 / 200 mm: sigma_r,max = (3 + nu)/8 rho omega^2 (r_o - r_i)^2 at r = 100 mm (1e-12).
- Thin ring 199.9 / 200 mm: sigma_theta = rho omega^2 r^2 (1e-3).

### Sources
1. S. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, New York, 1970. Rotating disc of uniform
   thickness (chapter 4). (chapter not read; the formulas are confirmed in [3])
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7th edition. McGraw-Hill, New York, 2002. Rotating
   discs (chapter 13). (section not read; the formulas are confirmed in [3])
3. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, p. 463, eq. (72) to (74): sigma_r = A - B / r^2 - (3 + mu) / 8
   omega^2 r^2 rho, sigma_t = A + B / r^2 - (1 + 3 mu) / 8 omega^2 r^2 rho, Delta r = r (sigma_t - mu sigma_r) / E and
   sigma = rho v^2 for a thin rim. They are the FEAB formulas (checked 29. 11. 2026).

## thermal_mismatch

### Purpose
Thermal stresses of restrained expansion in four cases: a bar between walls, an element held in one, two or three
directions, a layered strip (bimetal) and a plate with a linear temperature change through the thickness.

### Method
- `restrained_bar`: segments in series between two walls, with an optional gap g and a wall stiffness k.
  Free elongation d = sum alpha_i dT_i L_i. If d > g: N = -(d - g) / (sum L_i / (E_i A_i) + 1 / k), sigma_i = N / A_i.
  Cooling without a gap: the bar pulls on the walls (it must be fixed to them; warning).
- `restrained_element`: sigma = -E alpha dT (one held direction), -E alpha dT / (1 - nu) (two), -E alpha dT / (1 - 2 nu) (three) [1].
- `layered_strip`: beam theory of a free strip of perfectly bonded layers. eps(z) = eps0 + kappa z,
  sigma_i = E_i (eps - alpha_i dT_i), with int sigma dz = 0 and int sigma z dz = 0. For two layers this is the result of
  Timoshenko [2]: 1/rho = 6 (alpha_2 - alpha_1) dT (1 + m)^2 / (h (3 (1 + m)^2 + (1 + m n)(m^2 + 1 / (m n)))), m = t1 / t2,
  n = E1 / E2. `wide` uses E / (1 - nu) (equal curvature in both directions). Deflection over `length`: cantilever kappa L^2 / 2,
  simple span kappa L^2 / 8.
- `plate_gradient`: T(z) linear, dT_gradient = T_top - T_bottom [1].
  - free: kappa = alpha dT_gradient / t, no stress;
  - clamped (rotation held, in-plane free): sigma = -/+ E alpha dT_gradient / (2 (1 - nu)) at top / bottom;
  - held (rotation and in-plane held): plus -E alpha dT / (1 - nu) of the mean change dT.

### Why this option
These are the closed results of linear thermoelasticity for the most common restraint cases. The layered strip uses the
general two-equation form; Timoshenko's formula is the independent check and not the method, so more than two layers work.

### Internal procedure
- The `case` field selects the case; each case reads only its own fields.
- `layered_strip`: layers from the bottom up; each layer can have its own dT. The interface shear and peel stresses at the free
  ends are not computed (warning).
- `restrained_bar`: a compressive N can buckle the bar; check it with the `column` calculator. A segment without its own
  dT takes the top-level dT.
- Tension > 0; dT > 0 = heating.

### Checks
Self-check:
- Bar: the total elongation of the segments equals the room between the walls (gap plus wall movement) (1e-12). One segment,
  rigid walls: sigma = -E alpha dT (1e-12).
- Element: the strain in every held direction is zero by Hooke's law (1e-12).
- Strip: the force and the moment of the layer stresses are zero (exact integrals of the linear stress, 1e-12); two layers:
  kappa against Timoshenko [2] (1e-10); equal alpha dT gives zero stress.
- Plate: the stress integrated through the thickness gives the edge force and moment (Gauss, 1e-12); clamped and held: Hooke's
  law gives no curvature and (held) no in-plane strain.

### Validation
`tests/test_analytic_thermal_stress.py`:
- Steel bar, dT = 50 K, rigid walls: sigma = -126 MPa (1e-12); gap 0.2 mm and k = 1e5 N/mm: N by hand (1e-12); a gap of 1 mm:
  no force; steel and aluminium in series by hand (1e-12).
- Held element: the three factors (1e-12).
- Bimetal with equal layers (m = n = 1): kappa = 3 da dT / (2 h), layer stresses -E da dT / 4 and E da dT / 2 by hand (1e-12);
  m = 0.667, n = 0.725 against the Timoshenko formula (1e-12); equal alpha: no stress.
- Plate: free kappa = alpha dT / t, clamped sigma = E alpha dT / (2 (1 - nu)), held plus the mean term (1e-12).
- FEAB FE (static, tet10 box 10 x 10 x 100, u_z = 0 at both ends, free sideways, uniform_temperature +50 K): sigma_zz = -126 MPa
  at every node (1e-9), other components below 1e-8 MPa.

### Sources
1. S. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, New York, 1970. Chapter 13 (thermal stress;
   thin plate with a linear temperature gradient). (chapter not verified)
2. S. Timoshenko: Analysis of bi-metal thermostats. Journal of the Optical Society of America 11 (1925), 233-255.
3. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7th edition. McGraw-Hill, New York, 2002. Chapter 15
   (temperature stresses). (chapter not verified)
4. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, p. 429, eq. (18) to (21): a bar and a tube heated together;
   the elongation of each part is alpha Delta t l - F l / (E S). `restrained_bar` uses the same compatibility equation.
   The book has no case with walls, held elements, layered strips or plates (checked 29. 11. 2026).

## stress_concentration

### Purpose
Elastic stress concentration factor K_t at a notch, the notch sensitivity q, the fatigue notch factor K_f and the nominal,
peak and fatigue-effective stress. Geometries: a plate of finite width with a central circular hole in tension or in
out-of-plane bending, a round bar with a shoulder fillet (tension, bending, torsion), a round bar with a U-groove (tension,
bending, torsion), or a known K_t.

### Method
- Plate with a hole, net-section basis, x = d / H [1, 2]: K_tn = 3.000 - 3.140 x + 3.667 x^2 - 1.527 x^3,
  sigma_nom = F / ((H - d) t).
- Plate with a hole in simple out-of-plane bending (moment M about the axis across the width), net-section basis,
  y = d / t, x = d / H [1, 6, 7]: K_tn = (3 - 0.947 sqrt(y) + 0.192 y) (1 - 1.04 x + 1.22 x^2),
  sigma_nom = 6 M / ((H - d) t^2). The first factor is the infinite plate (Reissner plate theory, nu = 0.3, range
  0 <= y <= 7); the second factor is the finite width (range x <= 0.3).
- Round bar, h = (D - d) / 2 [1, 2]: K_t = C1 + C2 (2h/D) + C3 (2h/D)^2 + C4 (2h/D)^3 with
  C_i = c_i0 + c_i1 sqrt(h/r) + c_i2 h/r. The constants depend on the geometry, the load and the range of h/r (shoulder
  tension and bending: 0.1-2 and 2-20; shoulder torsion: 0.25-4; groove tension, bending and torsion: 0.25-2 and 2-50).
  The groove tension constants are those of [2]; the groove bending and torsion constants are from [1] (torsion after
  Rushton) as given in [6, 7]. Nominal stress on the
  small diameter d: 4F / (pi d^2), 32M / (pi d^3), 16T / (pi d^3).
- Notch sensitivity, steels [3, 4]:
  - Peterson: q = 1 / (1 + a / r), a = 0.0254 (2070 / R_m)^1.8 mm. Torsion: a_shear = 0.6 a (Peterson / Pilkey; not
    verified).
  - Neuber (Kuhn-Hardrath fit): q = 1 / (1 + sqrt(rho') / sqrt(r)),
    sqrt(rho') = 0.246 - 3.08e-3 S + 1.51e-5 S^2 - 2.67e-8 S^3 [sqrt(in)], S = R_m in kpsi (torsion:
    0.190 - 2.51e-3 S + 1.35e-5 S^2 - 2.67e-8 S^3).
- K_f = 1 + q (K_t - 1); sigma_peak = K_t sigma_nom; sigma_fatigue = K_f sigma_nom.

### Why this option
The curve fits of Peterson's charts give K_t for the common notches with a short formula and a known range. They are the
reference that engineers use for hand checks, so the FE peak stress at a notch can be compared with them directly. The
notch sensitivity rules are the usual way to go from K_t to K_f for steel parts.
For the plate in bending, the source [6] also gives a finite-width formula with the infinite-plate factor
1.793 + 0.131/y + 2.052/y^2 - 1.019/y^3 (y = d/t, 1..7). FEAB does not use that factor: at d/t = 1 it gives 2.96, the
infinite-plate fit of [6] gives 2.25 and FEAB FE gives 2.06. FEAB uses the infinite-plate fit times the width factor.

### Internal procedure
- `geometry` selects the case; each case reads only its own fields. `given` takes K_t from the field `Kt`.
- The fit range is checked. Outside the range the formula is extrapolated and a warning is given.
- `sensitivity`: `peterson` or `neuber` need `Rm` (steel, 345-1725 MPa, else a warning), `given` needs Peterson `a`,
  `none` gives K_t only. The notch radius `r` is the fillet or groove radius; for the plate the hole radius by default.
- `sigma_nom` overrides the nominal stress from F, M or T.
- Plate in bending needs `d`, `H`, `t` and `M`. d/H > 0.5 is refused. d/H > 0.3 gives a warning (the width factor is
  extrapolated). d/t > 7 gives a warning and the infinite-plate factor is taken at d/t = 7 (the fit is not extrapolated;
  the thin-plate limit is 1.79).
- Not included: plate with a hole in in-plane bending, plastic notch behaviour (Neuber's rule), size and surface factors.

### Checks
Self-check:
- Plate: the fit at d/H = 0 gives the infinite-plate value 3 (1e-12).
- Plate in bending: the infinite-plate fit gives 3 at d/t = 0 (Kirsch, the surface is in uniaxial tension; 1e-12). At
  d/t = 7 it is within 3 % of the thin-plate value (5 + 3 nu) / (3 + nu) = 1.788.
- Bar: at each boundary of two h/r ranges the two sets of constants give nearly the same K_t (largest relative jump over
  0 <= 2h/D <= 1 at most 0.05; it shows a typing error in the constant table). The published groove bending constants
  jump by 4.2 % at h/r = 2, the shoulder bending constants by 4.3 %.
Warning: a groove in tension always gets the warning that the fit can be up to about 5 % below the FE value (unsafe
side; see Validation). Owner decision 29. 11. 2026: a warning only, no margin is added to K_t.
- With q: (K_f - 1) / (K_t - 1) = q (1e-12).

### Validation
`tests/test_notch_kt_more.py`:
- Groove, D = 240, h = 25, r = 75: K_t = 1.419 (bending) and 1.224 (torsion), the same as the worked examples of a
  published implementation of the same fits [7] (3 digits).
- Groove against FEAB FE (tet10, 203 000 nodes, element 0.6 mm at the groove, pure moment or torque from a couple on the
  split end face), D = 30, d = 24, r = 3: bending FE 1.914, fit 1.921 (+0.4 %); torsion FE 1.452, fit 1.466 (+1.0 %).
  A slow test (`-m slow`) repeats the torsion case on a coarser mesh (48 000 nodes, element 0.7 mm): FE 1.453 (-0.9 %;
  limit 3 %).
- Plate in bending against FEAB FE (tet10, element 0.3-0.4 mm at the hole, pure moment from a couple on the split end
  face, nu = 0.3): d/t = 3.57, d/H = 0.234: FE 1.526, fit 1.561 (+2.3 %); d/t = 4, d/H = 0.25: FE 1.499, fit 1.530
  (+2.0 %); d/t = 1, d/H = 0.125: FE 1.848 (the same with 76 000 and 191 000 nodes), fit 1.996 (+8.0 %); d/t = 1,
  d/H = 0.05: FE 1.963, fit 2.135 (+8.8 %). The fit is on the safe side in all runs. The difference at d/t = 1 comes from
  the infinite-plate factor (plate theory against the 3D solid); the width factor agrees with FE to 0.6 %.
- Groove in tension against FEAB FE (tet10, element 0.1-0.3 mm at the groove root, uniform traction on the end face; a
  groove deeper than r has parallel flanks), D = 30: d = 27, r = 3 (h/r = 0.5): FE 2.090, fit 2.052 (-1.8 %);
  d = 24, r = 3 (h/r = 1): FE 2.240 (2.244 on a coarser mesh), fit 2.183 (-2.5 %); d = 20, r = 2 (h/r = 2.5): FE 2.595,
  fit 2.538 (-2.2 %); d = 24, r = 1 (h/r = 3): FE 3.425 with 911 000 nodes (3.537 with 80 000), fit 3.251 (-5 %). The
  fit is slightly low (on the unsafe side) in all four runs. A second published set of tension constants for the same
  form ([6]: C1 = 0.89 + 2.208 sqrt(h/r) - 0.094 h/r, ... with the ranges 0.1-2 and 2-50) gives 1.981, 2.061, 2.314 and
  3.119 at the same points (5-12 % low), so FEAB keeps the constants of [2].
- Groove fits fall with a larger radius, torsion < bending < tension, warning outside the h/r range; plate range rules.

`tests/test_analytic_notch.py`:
- Infinite plate K_t = 3 (1e-12); d/H = 0.2 gives K_tn = 2.5065 (the value used in the FEA Studio submodel case SM1).
- Shoulder in torsion, D/d = 1.5, r/d = 0.1: K_t = 1.41 against a chart reading of about 1.4 (5 %; chart reading, not
  verified to more digits).
- All bar fits fall with a larger radius and stay above 1.
- Neuber constant at R_m = 100 kpsi: 0.0623 sqrt(in) as in [3] (1e-4); K_f and sigma_fatigue by hand.

### Sources
1. W. D. Pilkey: Peterson's Stress Concentration Factors, 2nd edition. Wiley, New York, 1997. Chart 4.1 (plate with a
   central hole, tension), charts 2.19 and 3.x (grooved and stepped round bars), groove bending p. 122, groove torsion
   p. 128 (after K. R. Rushton, Aeronautical Quarterly 15, 1964), chart 4.82 (infinite plate with a hole in bending, after
   Goodier 1936 and Reissner 1945). (chart and page numbers taken from [7], not verified in the book)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7th edition. McGraw-Hill, New York, 2002. Table 17.1
   (stress concentration factors, the same polynomial fits). (case numbers not verified)
3. R. G. Budynas, J. K. Nisbett: Shigley's Mechanical Engineering Design, 9th edition. McGraw-Hill, New York, 2011.
   Section 6-10, equations 6-32 (K_f), 6-33 and 6-35a/b (Neuber constant). (equation numbers not verified)
4. R. E. Peterson: Stress Concentration Factors. Wiley, New York, 1974 (notch sensitivity a = 0.0254 (2070 / R_m)^1.8 mm).
   (not verified)
5. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8. Pages 51-52 (shape and notch factors, charts).
   Used only as an overview. (read 29. 11. 2026: the charts give no D/d and no plate width, so they cannot check the
   FEAB fits)
6. AmesWeb stress concentration calculators (citing W. D. Pilkey: Formulas for Stress, Strain, and Structural Matrices,
   2nd edition, Wiley, 2005): "U-shaped circumferential groove on a shaft" (groove constants; its tension set is not used, see Validation), "Single circular hole in an
   infinite plate" (3 - 0.947 sqrt(d/t) + 0.192 d/t), "Central circular hole in finite-width plate" (width factor
   1 - 1.04 x + 1.22 x^2). https://amesweb.info/stress-concentration-factor-calculator/ (read 29. 11. 2026; secondary
   source, the book itself not verified)
7. F-Chart Software: EES Mechanical Design library, stress concentration factors, functions for the rod with a U-groove
   in bending and torsion (worked examples 1.419 and 1.224). https://fchartsoftware.com/ees/mechanical_design/stress_concentration_factors/
   (read 29. 11. 2026; secondary source)
8. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, pp. 464-466, eq. (78) and figures 5.35 to 5.44 (checked
   29. 11. 2026). Plate with a central hole in tension: alpha = 2 + ((b - d) / b)^3 on the net section, eq. (78a). It agrees
   with the FEAB fit within 1.5 % for d/H <= 0.5 (d/H = 0.2: 2.512 / 2.506; d/H = 0.5: 2.125 / 2.156). Charts of round bars,
   read with an accuracy of about 0.05: groove in tension (figure 5.35), D/d = 1.1: r/d = 0.15 and 0.2 give 1.82 and 1.67,
   FEAB 1.84 and 1.70; for D/d >= 1.3 the chart is 5 to 8 % below FEAB (r/d = 0.2: chart 1.80 to 1.85, FEAB 1.90 to 2.01).
   Shoulder in bending (figure 5.36), D/d = 1.1 and 2: within 3 % of FEAB; D/d = 1.03, r/d = 0.1: chart about 1.5, FEAB
   1.36. The book does not name the source of its charts. FEAB keeps the Pilkey fits (FE checks in Validation).

## hertz_contact

### Purpose
Hertz contact of two elastic bodies: semi-axes a and b of the contact area, maximum pressure p_max, mean pressure,
approach delta, contact stiffness, maximum shear stress below the surface and its depth. Cases: sphere on sphere, sphere on
a plane, ball in a groove, crossed cylinders, general bodies with principal radii, parallel cylinders (line contact).

### Method
- 1 / E* = (1 - nu1^2) / E1 + (1 - nu2^2) / E2. Radius > 0 convex, < 0 concave, empty = flat.
- Gap h = A x^2 + B y^2, A <= B, from the principal curvatures of both bodies (principal planes aligned) [1, 2].
- Elliptical contact, e^2 = 1 - (b/a)^2, complete elliptic integrals K(e), E(e) [1, sec. 4.2]:
  - B / A = ((a/b)^2 E - K) / (K - E) gives b / a (root search);
  - a^3 = 3 F (K - E) / (2 pi E* A e^2), p0 = 3 F / (2 pi a b), delta = p0 b K / E*.
- Circular contact (A = B = 1 / 2R): a = (3 F R / (4 E*))^(1/3), delta = a^2 / R, p0 = 3 F / (2 pi a^2) [1, sec. 4.2].
- Subsurface stress on the axis: the Boussinesq solution of a point force [1, eq. 3.20] integrated over the Hertz pressure
  with Gauss quadrature; tau_max = max over the depth of (sigma_1 - sigma_3) / 2.
- Parallel cylinders, F' = F / L, 1/R = 1/R1 + 1/R2: b = sqrt(4 F' R / (pi E*)), p0 = 2 F' / (pi b); stresses on the axis
  in plane strain (McEwen) [1, sec. 4.2].

### Why this option
The Hertz solution is the standard check of a contact stress and of the contact stiffness. The elliptical form with the
elliptic integrals is exact within the Hertz assumptions; approximations (for example Hamrock-Brewe) are used only as a
check. The numerical integration of the subsurface stress works for every ellipticity with one formula.

### Internal procedure
- The ellipticity equation uses K - E and E / k^2 - K as integrals without cancellation (64-point Gauss-Legendre for
  m = 1 - k^2 < 0.1), so a nearly circular contact (B/A = 1.0001) is accurate.
- `case` selects the geometry. Groove: x along the groove (straight), y across (the groove radius, concave). Crossed
  cylinders: axes at 90 degrees.
- Body 2 takes the material of body 1 when its fields are empty. For dissimilar materials the subsurface stress uses nu1.
- The depth of tau_max is found on a grid of 40 depths and refined by golden-section search.
- Line contact: the approach depends on the body size and is not given.
- Not included: friction, misaligned principal planes, plasticity, edge effects of finite cylinders.

### Checks
Self-check:
- Integral of the pressure over the ellipse equals F (Gauss quadrature, 1e-6).
- F ~ delta^1.5: delta(2F) / delta(F) = 2^(2/3) (1e-9).
- The Boussinesq quadrature gives the closed-form tau_max on the axis of a circular contact with the same force [1, eq. 3.45]
  (2e-3).
- Line contact: pi b p0 / 2 = F' (1e-12); tau_max / p0 = 0.300 (5e-4).

### Validation
`tests/test_analytic_contact.py`:
- Steel ball R = 10 mm on a plane, F = 1 kN: a, delta, p0 by the closed form (1e-12); tau_max = 0.31 p0 at z = 0.48 a [1]
  (computed 0.310 p0 at 0.481 a).
- Sphere of radius 1e9 mm against a plane: same a and delta (1e-8).
- General body R_x = 40, R_y = 10 mm: a / b = 2.5006 against Hamrock-Brewe 1.0339 (B/A)^0.636 = 2.496 (0.2 %, the
  approximation is 1 %); delta(8F) / delta(F) = 4 (1e-9); equal crossed cylinders = sphere on a plane.
- Ball in a close groove: lower p_max than on a plane, a > b.
- Parallel cylinders: b and p0 by hand (1e-12); tau_max = 0.300 p0 at z = 0.786 b [1].

### Sources
1. K. L. Johnson: Contact Mechanics. Cambridge University Press, Cambridge, 1985. Chapter 3 (eq. 3.20 Boussinesq,
   eq. 3.45 stresses on the axis), chapter 4.2 (Hertz theory, elliptical contact). (equation numbers not verified)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7th edition. McGraw-Hill, New York, 2002.
   Chapter 14 (bearing and contact stress, table 14.1). (not verified)
3. B. J. Hamrock, D. E. Brewe: Simplified solution for stresses and deformations. Journal of Lubrication Technology 105
   (1983), 171-177 (ellipticity approximation, used only in the test).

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

## impact

### Purpose
A mass falls from a height (or hits with a speed) on an elastic target: a linear spring, a beam (stiffness at the impact
point) or a flat surface through a Hertz sphere. Results: static and peak deflection, peak force, dynamic factor, contact
duration and, for a beam, the peak moment and stress.

### Method
- Linear target with gravity, energy balance m g (h + delta) = k delta^2 / 2 [1, 2]:
  - delta_st = m g / k, delta_max = delta_st (1 + sqrt(1 + 2 h / delta_st)), F_max = k delta_max;
  - dynamic factor 1 + sqrt(1 + 2h / delta_st) (2 for a sudden load, h = 0);
  - contact time t = (pi + 2 arcsin(delta_st / A)) / omega, omega = sqrt(k/m), A = sqrt(delta_st^2 + (v0 / omega)^2).
- Without gravity (horizontal impact): delta_max = v0 sqrt(m/k), t = pi sqrt(m/k).
- Beam stiffness at the impact point: 48 EI / L^3 (simply supported, centre), 3 EI / L^3 (cantilever, tip),
  192 EI / L^3 (fixed-fixed, centre); M_max = F_max L / 4, F_max L, F_max L / 8.
- Hertz sphere on a flat [3, sec. 11.4]: delta_max = (15 m v^2 / (16 E* sqrt(R)))^(2/5),
  F_max = 4/3 E* sqrt(R) delta_max^1.5, t_c = 2 delta_max / v int_0^1 dx / sqrt(1 - x^(5/2)) = 2.94 delta_max / v.

### Why this option
The energy method is the standard first check of an impact load. It is conservative because it neglects the mass of the
target and all losses. The quasi-static Hertz impact gives the peak force and the duration of a hard contact.

### Internal procedure
- `target` selects the model. Give `h` or `v0` (h = v0^2 / 2g with g = 9810 mm/s^2).
- `gravity` = false for a horizontal impact. The Hertz model always neglects gravity during the contact.
- The beam stress uses the section modulus `W` when it is given.
- Not included: the target mass and its higher modes, damping, local plasticity, stress waves.

### Checks
Self-check:
- h = 0 gives the dynamic factor 2 (1e-12).
- Energy balance k delta_max^2 / 2 = m g (h + delta_max) (1e-12); without gravity k delta_max^2 / 2 = m v0^2 / 2.
- Hertz: 8/15 E* sqrt(R) delta_max^2.5 = m v^2 / 2 (1e-12); the time constant by Gauss quadrature is 2.9432 (1e-4).

### Validation
`tests/test_analytic_impact.py`:
- Sudden load: factor 2, contact time 2 pi / omega.
- m = 10 kg, k = 1000 N/mm, h = 100 mm: delta_max = 4.5286 mm by hand (1e-12), dynamic factor 46.16.
- Horizontal impact by hand; cantilever beam stiffness and moment by hand.
- Steel ball R = 10 mm, 1 g, 1 m/s on steel: delta_max by the formula of [3] (1e-12); t_c = 2.94 delta_max / v (2e-3).

### Sources
1. S. P. Timoshenko, J. M. Gere: Mechanics of Materials. Van Nostrand Reinhold, New York, 1972. Impact loading (chapter 11).
   (chapter not verified)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7th edition. McGraw-Hill, New York, 2002.
   Chapter 16 (dynamic and temperature stresses, impact). (not verified)
3. K. L. Johnson: Contact Mechanics. Cambridge University Press, Cambridge, 1985. Section 11.4 (impact of elastic bodies).
   (section not verified)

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

## drop

### Purpose
A packed or mounted mass dropped from a height: the impact velocity and energy, the shock pulse on a linear cushion
(half-sine) or over a stopping distance, the velocity change and the equivalent static load.

### Method
v = sqrt(2 g h); linear cushion k: the undamped impact of `impact` without gravity, a = v sqrt(k / m),
T = pi sqrt(m / k), delta_v = 2 v (elastic); stopping distance d: a = v^2 / (2 d), T = 2 d / v, delta_v = (1 + e) v;
F_equivalent = m a.

### Why this option
The design shock of the equipment (half-sine pulse) and the load on the mount; the structure's own response needs the
shock response spectrum (`response_spectrum`).

### Internal procedure
`feab/analytic/machine.py`, `DropCalc`; the cushion case calls `impact.linear_impact` (one model of the elastic
impact).

### Checks
Self-checks: the half-sine velocity change 2 a T / pi = 2 v; the energy m a d = m v^2 / 2.

### Validation
`tests/test_analytic_machine.py::test_drop_pulse_and_stopping_distance`: 2 kg from 1 m on 200 N/mm by hand; a / g = h / d.

### Sources
1. C. M. Harris, A. G. Piersol: Harris' Shock and Vibration Handbook. McGraw-Hill (half-sine pulse).

## convection

### Purpose
The film coefficient h [W/(m^2 K)] of standard cases for the `convection` condition of the heat analyses: a flat
plate or a cylinder in a flow, a pipe inside, a vertical plate or a horizontal cylinder in still fluid.

### Method
Properties at the film temperature (air at 1 atm from Incropera Table A.4, linear between 250 and 500 K, or given
k, nu, Pr, beta); Re = u L / nu, Ra = g beta dT L^3 / (nu alpha); Nu: laminar plate 0.664 Re^1/2 Pr^1/3, mixed plate
(0.037 Re^4/5 - 871) Pr^1/3, Churchill-Bernstein (cylinder), 3.66 / Dittus-Boelter 0.023 Re^4/5 Pr^n (pipe),
Churchill-Chu (vertical plate, horizontal cylinder); h = Nu k / L.

### Why this option
The correlations of the heat transfer textbooks with their ranges; the value goes straight into a convection
boundary condition.

### Internal procedure
`feab/analytic/convection.py`, `ConvectionCalc`; warnings outside the range of a correlation (transition in a pipe,
Re >= 1e7, Ra > 1e12).

### Checks
Self-check h L / k = Nu; a film temperature outside the air table, a forced case without a velocity: error.

### Validation
`tests/test_analytic_machine.py::test_convection_correlations`: the air table at 300 K, the laminar plate and
Dittus-Boelter by hand, a vertical plate of still air in the usual 3 ... 6 W/(m^2 K).

### Sources
1. F. P. Incropera, D. P. DeWitt et al.: Fundamentals of Heat and Mass Transfer, 6th edition. Wiley, 2007 (Table A.4,
eq. 7.30, 7.38, 7.54, 8.60, 9.26, 9.34).

## fdm_print

### Purpose
The equivalent material of an FDM printed part: stiffness in the layer plane and across the layers, strength and
density from the filament, the perimeters, the infill density and pattern; the result is an orthotropic material for the
FE model (axis 3 = the build direction).

### Method
phi = min(1, 2 walls w / T); E_xy = E (phi + (1 - phi) C_xy rho^n_xy); E_z = k_z E (phi + (1 - phi) C_z rho^n_z);
X = Rm (phi + (1 - phi) rho^n_xy), Z = k_zs Rm (phi + (1 - phi) rho^n_z); rho_eff = rho (phi + (1 - phi) rho_infill);
pattern factors (C, n) of the Gibson-Ashby form: rectilinear and grid (0.5, 1) in the plane, triangles (1/3, 1), gyroid
(1, 2), honeycomb (1.5, 3); along z (1, 1), gyroid (1, 2).

### Why this option
A smeared estimate is what a design of printed brackets needs: one orthotropic material per part, the weak direction
across the layers explicit; the factors are inputs to calibrate with tests.

### Internal procedure
`feab/analytic/printing.py`, `FdmPrintCalc`; `results.material` goes to `add_material(..., orientation=<csys with z =
the build direction>)`.

### Checks
Self-check: full rectilinear infill without walls and layer factor gives E_z = E (1e-12).

### Validation
`tests/test_analytic_machine.py::test_fdm_print_equivalent_material`: the mixing rule by hand, the walls filling a thin
wall give the filament modulus, the material made by add_material is orthotropic with E3 = E_z.

### Sources
1. L. J. Gibson, M. F. Ashby: Cellular Solids, 2nd edition. Cambridge University Press, 1997 (E* / E = C rho^n).
2. Pattern factors and the layer factors k_z, k_zs: typical values of the literature on FDM parts. (not verified)
