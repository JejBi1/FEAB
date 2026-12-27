# Verification: NAFEMS benchmarks and classical problems

FEAB solved ten NAFEMS benchmarks, the Scordelis-Lo roof and the buckling of a square plate by the whole path: geometry,
Gmsh mesh, session commands, solver, results. This document compares the results with the published targets
([Sources](#sources)) and with the public manuals of [commercial solvers](#comparison-with-commercial-solvers-public-verification-manuals).

## Conclusions

- **Targets:** linear statics, heat conduction, natural frequencies and von Mises plasticity converge to the NAFEMS targets
  to 0.6 % or better on fine meshes. T1 differs by 0.9 %, because its target belongs to an infinite plate.
- **Two solvers:** the own kernel and CalculiX agree on the same discrete model to the digits CalculiX prints (tet10
  statics and modes, 2D statics and modes). This checks the own element, assembly and recovery independently.
- **Shells:** the own shell converges to 0.5 % of the Scordelis-Lo target (91.62 against 91.2 mm). CalculiX S6 agrees with
  it to 0.6 %.
- **Two published values do not hold:** NAFEMS NL2 sigma_theta at r = 124.2 mm and 80 MPa (98.50, should be about 95.8), and
  the FV52 targets in general: a line support has no converged 3D answer.

## How to read the tables

- Each mesh is solved twice where both solvers exist: by the **own kernel** (tet10, tri6 for 2D, own shell) and by
  **CalculiX 2.23** on the same discrete model (C3D10, CPS6 / CAX6, S6). Only CalculiX solves `hex20` (C3D20R).
- The size is the element size in mm, the nodes are those of the FEAB mesh. Error = (FEAB - target) / target.
- FEAB uses free Gmsh meshes. So the target is compared with the converged value, and the mesh studies show how the error
  falls with refinement.
- To repeat them: the command `verification` solves one mesh of each case (functions `le10_model`, `le11_model` ... of
  `feab/app/verification.py`, test `tests/test_verification.py`). The mesh studies are in `tests/test_benchmarks_nafems.py`
  (slow), the projects in `examples/benchmarks/` (`make_benchmarks.py` writes them).

## Summary

| Benchmark | Quantity | Target | FEAB converged | Error |
|---|---|---|---|---|
| LE1 plane stress | sigma_yy at D [MPa] | 92.7 | 92.55 own tri6, 92.60 CPS6 | -0.16 %, -0.10 % |
| LE10 thick plate | sigma_yy at D [MPa] | -5.38 | -5.370 tet10, -5.400 hex20 | -0.18 %, +0.36 % |
| LE11 thermal | sigma_zz at A [MPa] | -105 | -104.40 tet10, -104.78 hex20 | -0.57 %, -0.21 % |
| T1 hot spot | sigma_yy at D [MPa] | 50.0 | 50.44 own, 50.44 CPS6 | +0.9 % (finite plate) |
| T3 transient | T at 0.08 m, 32 s [degC] | 36.60 | 36.602 (Crank-Nicolson); 36.103 (backward Euler, 1 s) | +0.01 % |
| T4 convection | T at E [degC] | 18.3 | 18.25 | -0.3 % (target rounded) |
| FV32 membrane | f1 ... f6 [Hz] | 44.623 ... 391.44 | 44.618 ... 391.406 | below 0.05 % |
| FV41 cylinder (axisym.) | f2 ... f6 [Hz] | 243.53 ... 405.28 | 243.496 ... 405.323 | below 0.03 % |
| FV52 thick plate | f4 [Hz] | 45.897 (R0015) | not convergent (line support); see below | - |
| NL2 plastic cylinder | sigma_r, sigma_theta [MPa] | NNB table | all within 0.4 % (tet10 5 mm) | one NAFEMS value misprinted |
| Scordelis-Lo roof | vertical displacement [mm] | 91.2 | 91.62 own shell | +0.46 % |
| Plate buckling | critical edge load | 90.38 (Kirchhoff) | 89.82 tet10 | -0.6 % |

The comparison also found two defects and four limits of FEAB. All are fixed ([Findings](#findings)).

## Comparison with commercial solvers (public verification manuals)

Only values that anyone can check are used here: the vendors' own verification manuals, published free of charge
without a login (retrieved 2026-12-13). Each vendor uses its own meshes and elements (named below as in the manual), so
the table shows how close each program comes to the same target. It is not a speed or quality ranking. Benchmarks that
are not in a manual are left out.

| Benchmark | Target | FEAB (converged) | Altair OptiStruct [7] | Autodesk Inventor Nastran 2024 [8] |
|---|---|---|---|---|
| LE1 sigma_yy at D [MPa] | 92.7 | 92.55 (tri6), 92.60 (CPS6) | 91.48 (Quad8 fine), 96.64 (Tria6 fine), 95.28 (Tetra10 fine) | 91.2 (CQUAD4, 200 elements) |
| LE10 sigma_yy at D [MPa] | -5.38 | -5.370 (tet10), -5.400 (hex20) | 5.58 (Hex20 fine), 5.029 (Tetra10 fine); the page gives the magnitude | - |
| LE11 sigma_zz at A [MPa] | -105 | -104.40 (tet10), -104.78 (hex20) | -99.12 (Hex20 fine), -103.7 (Penta15 fine), -98.68 (Tetra10 fine) | - |
| T1 sigma_yy at D [MPa] | 50.0 | 50.44 | 47.26 (Quad4) | - |
| T3 T at 0.08 m, 32 s [degC] | 36.60 | 36.602 | 35.19 (Quad8 fine), 34.58 (Quad4 fine) | - |
| T4 T at E [degC] | 18.3 | 18.25 | 17.77 (Quad4), 17.10 (Quad8), 10 x 6 mesh | - |
| FV32 f1 ... f6 [Hz] | 44.623 ... 391.44 | 44.618 ... 391.406 | - (the page gives ratios only) | 44.64 ... 392.94 (CQUADR, coupled mass) |
| FV41 f2 ... f6 [Hz] | 243.53 ... 405.28 | 243.496 ... 405.323 | 243.46 ... 400.97 (2nd order CTAXI, 16 x 3) | - |
| FV52 f4 [Hz], line support | 45.897 | 44.16 (tet10 2000 mm; no converged value) | - (the page gives ratios only) | 44.78 (16 parabolic bricks, coupled mass) |

Full rows:

- FV32, Nastran CQUADR coupled mass: 44.64, 130.32, 162.76, 247.24, 383.00, 392.94 Hz (CQUAD4 coupled: 44.65, 131.04,
  162.80, 250.35, 391.59, 393.10). FEAB tri6 125 mm: 44.618, 130.011, 162.690, 245.988, 379.719, 391.406.
- FV41, OptiStruct 2nd order CTAXI 16 x 3: 243.46, 377.15, 393.2, 394.6, 400.97 Hz. FEAB tri6 100 mm: 243.496, 377.385,
  394.212, 397.836, 405.323.
- FV52, Nastran 16 parabolic bricks, coupled mass, f4 ... f10: 44.78, 107.56, 107.56, 169.90, 192.74, 205.57, 205.57 Hz.
  FEAB tet10 2000 mm (1271 nodes): 44.163, 107.143, 107.278, 162.235, 193.614, 203.194, 203.761. A line support has
  no converged 3D answer (see FV52 below), so only coarse meshes can be compared.
- Scordelis-Lo, Nastran: theory 0.3019 ft (92.0 mm), Nastran 0.3152 ft (96.1 mm, +4.4 %), 1296 quadrilateral shells,
  but with nu = 0.17. FEAB and the classical problem use nu = 0, so this row is not directly comparable and is not in the
  table. OptiStruct gives the Scordelis-Lo results only as ratios.

## LE1: elliptic membrane, plane stress

Quarter of the elliptic membrane (inner ellipse 2 x 1 m, outer 3.25 x 2.75 m), E 210 GPa, nu 0.3, outward
pressure 10 MPa on the outer edge, symmetry on x = 0 and y = 0. `twod_static`, `plane_stress`, thickness 1 mm. The
pressure acts on a selection of the outer ellipse alone: its geometry curve (`edges`), whose segments an edge load of
a 2D section takes. D (2000, 0) lies inside an element of a free mesh: `probe_point` interpolates with the tri6 shape
functions of the element that holds it.

| Size | Nodes | Own tri6 | CalculiX CPS6 | Error own |
|---|---|---|---|---|
| 400 | 241 | 82.27 | 86.87 | -11.3 % |
| 200 | 804 | 89.93 | 91.98 | -3.0 % |
| 100 | 2833 | 90.57 | 91.25 | -2.3 % |
| 50 | 10561 | 92.14 | 92.36 | -0.6 % |
| 25 | 41067 | 92.55 | 92.60 | -0.16 % |

A free mesh needs many elements around the curved edge at D (radius of curvature 0.5 m). The own tri6 converges
monotonically; CPS6, which CalculiX expands into a C3D15 slab, dips once at 100 mm. On the finest mesh they meet at
0.05 %. The thin-solid tet10 version of the gate (`nafems_le1`, size 80) gives 92.32 (-0.4 %).

## LE10: thick plate under pressure

Quarter of the elliptic annulus 600 mm thick, E 210 GPa, nu 0.3, 1 MPa on the top face, ux = uy = 0 on the outer
curved face, uz = 0 on its mid-plane line, symmetry. sigma_yy at D (2000, 0, 300), at the node.

| Size | Nodes tet10 | Own tet10 | CalculiX C3D10 | Nodes hex20 | CalculiX C3D20R |
|---|---|---|---|---|---|
| 300 | 2359 | -5.528 (+2.7 %) | -5.528 | 1237 | -5.532 (+2.8 %) |
| 150 | 9904 | -5.435 (+1.0 %) | -5.435 | 7921 | -5.455 (+1.4 %) |
| 75 | 58360 | -5.370 (-0.18 %) | -5.370 | 55199 | -5.400 (+0.36 %) |

FEAB averages the corner values of all elements at a node. On a mesh where only one element touches D this averaging
can make a finer mesh look worse; on the FEAB meshes several elements meet at D and the value of the table converges monotonically. A free mesh still falls
differently for every size: between 135 and 165 mm the error scatters from -0.5 % to +1.6 %, from 130 mm down it stays
within 0.3 %.

## LE11: solid cylinder / taper / sphere, linear temperature

Axisymmetric body (inner sphere R 1 m to 45 degrees, inner cylinder r = 1 / sqrt 2 m, outer sphere R 1.4 m to
z = 0.7 m, taper to r = 1 m at z = 1.39 m, cylinder to z = 1.79 m) as a 90 degree sector. Its profile is split into
three four-sided regions so that hex20 can be structured. E 210 GPa, nu 0.3, alpha 2.3e-4, T = sqrt(x^2 + y^2) + z
(m, degC), T_ref = 0, uz = 0 on z = 0 and z = 1.79 m, symmetry. sigma_zz at A (1, 0, 0) m.

A steady heat analysis cannot produce T = r + z (its Laplacian is 1 / r, not zero): the load is a
`temperature_expression` "(r + z) / 1000" (the coordinates in mm), an ordinary project
(`examples/benchmarks/nafems_le11.feab.json`).

| Size | Nodes tet10 | Own tet10 | CalculiX C3D10 | Nodes hex20 | CalculiX C3D20R |
|---|---|---|---|---|---|
| 200 | 2136 | -100.43 (-4.4 %) | -100.43 | 1888 | -102.70 (-2.2 %) |
| 100 | 11086 | -103.29 (-1.6 %) | -103.29 | 12733 | -104.06 (-0.9 %) |
| 50 | 63191 | -104.40 (-0.57 %) | -104.40 | 83580 | -104.78 (-0.21 %) |

The 25 mm meshes exceed the memory plan of the own factorization (13.8 GB) and of CalculiX spooles.

## T1: membrane with a hot spot

Quarter of a 20 x 20 mm plate, hot spot of radius 1 mm with the thermal strain 1e-3 (alpha 1e-5, dT 100), E 100 GPa,
nu 0.3, plane stress. sigma_yy at D (1, 0) on the outside of the spot.

| Element size at D | Nodes | Own, plate part | Own, spot part | Own (continuity) | CalculiX CPS6 (continuity) | Own, plain nodal average | CalculiX, plain nodal average |
|---|---|---|---|---|---|---|---|
| 0.16 | 854 | 49.84 | -49.49 | 50.17 | 50.65 | 0.17 | 0.85 |
| 0.08 | 1317 | 50.37 | -49.55 | 50.41 | 50.34 | 0.41 | 0.73 |
| 0.04 | 2749 | 50.41 | -49.55 | 50.43 | 50.48 | 0.43 | 0.50 |
| 0.02 | 8231 | 50.44 | -49.55 | 50.44 | 50.44 | 0.44 | 0.44 |

D is a node of both parts, and the stress jumps there.

- **Own solver:** it averages the nodal stress per part, so the plate and the spot have their own values. `probe_point` with
  `part` reads either side. The value converges to 50.44: the target of 50 belongs to an infinite plate, and the finite
  20 x 20 mm plate adds about 1 %.
- **CalculiX:** it averages over all the elements at a node. The value outside the spot is therefore computed from the two
  quantities that are continuous across the interface: sigma_yy = E eps_yy + nu sigma_xx
  (`verification._stress_outside_2d`). It gives the same 50.44, also for the own solver.
- **The plain nodal average** at D mixes the hot and the cold side and is near 0.

## T3: one-dimensional transient heat transfer

Bar 0.1 m (here 100 x 10 x 10 mm, tet10), T = 0 at x = 0, T = 100 sin(pi t / 40) degC at x = 0.1 m (temperature
support with a `sine` curve of 1/80 Hz), k 35 W/mK, cp 440.5 J/kgK, rho 7200 kg/m^3, start 0 degC. T at x = 0.08 m,
t = 32 s.

| Size | Nodes | Time scheme | dt [s] | FEAB | Error |
|---|---|---|---|---|---|
| 10 | 441 | backward Euler (theta 1) | 1 | 36.107 | -1.35 % |
| 5 | 1009 | backward Euler (theta 1) | 1 | 36.103 | -1.36 % |
| 5 | 1009 | Crank-Nicolson (theta 0.5) | 1 | 36.580 | -0.05 % |
| 5 | 1009 | Crank-Nicolson | 0.25 | 36.595 | -0.01 % |
| 2.5 | 6845 | Crank-Nicolson | 0.25 | 36.602 | +0.01 % |

With backward Euler and a fixed step of 1 s, FEAB gives 36.103 (-1.4 %) on every mesh: this is the time error of
backward Euler, not a space error. Crank-Nicolson removes it.

## T4: two-dimensional heat transfer with convection

Section 0.6 x 1.0 m as a slab 100 mm thick (adiabatic faces z), k 52 W/mK, T = 100 degC on y = 0, convection
750 W/m^2K to 0 degC on x = 0.6 m and y = 1.0 m, x = 0 adiabatic. T at E (0.6, 0.2) m.

| Size | Nodes | FEAB | Error |
|---|---|---|---|
| 200 | 1032 | 18.19 | -0.6 % |
| 100 | 1194 | 18.32 | +0.1 % |
| 50 | 5039 | 18.245 | -0.30 % |
| 25 | 30187 | 18.253 | -0.26 % |

FEAB converges to 18.25. The NAFEMS target of 18.3 is given with three digits only.

## FV32: cantilevered tapered membrane

| Size | Nodes | f1 | f2 | f3 | f4 | f5 | f6 |
|---|---|---|---|---|---|---|---|
| NAFEMS | | 44.623 | 130.03 | 162.70 | 246.05 | 379.90 | 391.44 |
| 1000 | 201 | 44.632 | 130.109 | 162.711 | 246.409 | 380.957 | 391.498 |
| 500 | 659 | 44.622 | 130.030 | 162.696 | 246.041 | 379.851 | 391.429 |
| 250 | 2407 | 44.619 | 130.015 | 162.691 | 245.995 | 379.732 | 391.411 |
| 125 | 9337 | 44.618 | 130.011 | 162.690 | 245.988 | 379.719 | 391.406 |

Own tri6. CalculiX CPS6 gives the same values to 4e-4 or better (f5 of the 1000 mm mesh: 381.098). The converged values
lie at most 0.05 % below the NAFEMS values (f5).

## FV41: free cylinder, axisymmetric vibration

Cylinder r 1.8 ... 2.2 m, length 10 m, free; `twod_modal`, `axisymmetric`. Mode 1 = rigid axial motion (0 Hz).

| Size | Nodes | f2 | f3 | f4 | f5 | f6 |
|---|---|---|---|---|---|---|
| NAFEMS | | 243.53 | 377.41 | 394.11 | 397.72 | 405.28 |
| 400 | 253 | 243.496 | 377.387 | 394.216 | 397.842 | 405.378 |
| 200 | 517 | 243.496 | 377.385 | 394.212 | 397.837 | 405.329 |
| 100 | 2257 | 243.496 | 377.385 | 394.212 | 397.836 | 405.323 |

Own tri6 = CalculiX CAX6 to 1e-6. All within 0.03 % of NAFEMS.

## FV52: simply supported "solid" square plate

Plate 10 x 10 x 1 m, E 200 GPa, nu 0.3, rho 8000; uz = 0 along the four edges of the bottom plane z = -0.5 m;
in-plane free, so modes 1 ... 3 are rigid. Target: NAFEMS R0015 closed form, as quoted by Altair OptiStruct OS-V 0455:
45.897, 109.44, 109.44, 167.89, 193.59, 206.19, 206.19.

Support along the bottom edges (as NAFEMS):

| Mesh | Nodes | f4 | f5 | f6 | f7 | f8 | f9 | f10 |
|---|---|---|---|---|---|---|---|---|
| tet10 2000 own | 1271 | 44.163 | 107.143 | 107.278 | 162.235 | 193.614 | 203.194 | 203.761 |
| tet10 2000 CalculiX | 1271 | 44.165 | 107.164 | 107.303 | 162.311 | 193.618 | 203.336 | 203.930 |
| tet10 1000 own | 1858 | 43.966 | 106.443 | 106.522 | 160.656 | 193.603 | 201.226 | 201.531 |
| tet10 500 own | 8083 | 43.331 | 104.088 | 104.135 | 155.360 | 193.592 | 194.205 | 194.919 |
| hex20 2000 | 228 | 43.837 | 106.28 | 106.28 | 159.93 | 193.751 | 202.924 | 203.564 |
| hex20 1000 | 803 | 43.604 | 105.001 | 105.001 | 157.122 | 193.602 | 196.74 | 197.439 |
| hex20 500 | 4725 | 43.05 | 102.986 | 102.986 | 152.801 | 190.719 | 191.74 | 193.59 |

The problem as posed has no converged answer. A support along a line is singular in 3D elasticity, like a point load: it
becomes softer with every refinement and the bending frequencies keep falling (f4: 44.16 -> 43.33 Hz tet10; 43.84 -> 43.05 Hz
hex20). The in-plane mode f8 (193.6 Hz) does not depend on the support and stays. The quoted targets match plate theory, not
3D elasticity.

Support uz = 0 on the four whole side faces (it converges):

| Mesh | Nodes | f4 | f5 | f6 | f7 | f8 | f9 | f10 |
|---|---|---|---|---|---|---|---|---|
| tet10 2000 own | 1271 | 44.785 | 109.466 | 109.554 | 167.978 | 193.737 | 207.495 | 207.583 |
| tet10 1000 own | 1858 | 44.645 | 108.941 | 108.985 | 166.868 | 193.706 | 207.271 | 207.277 |
| tet10 500 own | 8083 | 44.262 | 107.561 | 107.575 | 163.698 | 193.665 | 203.975 | 204.323 |
| hex20 1000 | 803 | 44.438 | 108.232 | 108.232 | 165.062 | 193.652 | 206.135 | 206.450 |
| hex20 500 | 4725 | 44.192 | 107.374 | 107.374 | 163.224 | 193.649 | 203.461 | 203.814 |
| hex20 250 | 31529 | 44.179 | 107.324 | 107.324 | 163.119 | 193.645 | 203.303 | 203.657 |

The 3D solution of this well-posed variant (44.18, 107.3, 163.1, 193.65, 203.3) is 3.7 % below R0015's mode 4.

## NL2: axisymmetric thick cylinder, elastic-perfectly plastic

Cylinder a 100, b 200 mm, axial displacement held, E 207 GPa, nu 0.3, von Mises, Re 207.9 MPa without hardening,
internal pressure 80, 100, 120, 140, 160 MPa (one step each). Target: the NAFEMS NNB table of sigma_r and sigma_theta
at eight radii.

Elastic first load (80 MPa) as `twod_static` `axisymmetric` (100 x 20 mm section, symmetry at both ends), stresses
interpolated with the tri6 shape functions:

| Size | r 104.2: sigma_r / sigma_theta | r 146.3 | r 193.7 |
|---|---|---|---|
| NAFEMS | -71.55 / 124.9 | -23.16 / 76.49 | -1.769 / 55.10 |
| own 10 | -71.65 / 124.87 | -23.12 / 76.53 | -1.727 / 55.11 |
| own 5 | -71.46 / 124.96 | -23.18 / 76.50 | -1.766 / 55.10 |
| own 2.5 | -71.58 / 124.91 | -23.17 / 76.50 | -1.761 / 55.10 |
| CalculiX CAX6 2.5 | -71.55 / 124.88 | -23.16 / 76.49 | -1.755 / 55.09 |

Plastic, `nonlinear_static` (CalculiX, tet10, quarter of a 10 mm slice, uz = 0 on both faces = plane strain),
sigma_r and sigma_theta at the mid-plane of the face y = 0. Largest deviation from the table, relative to the
hoop stress at that point:

| Size | Nodes | 80 MPa | 100 MPa | 120 MPa | 140 MPa | 160 MPa |
|---|---|---|---|---|---|---|
| 10 | 4203 | 0.22 % | 0.73 % | 0.36 % | 0.92 % | 0.30 % |
| 5 | 18999 | 0.17 % | 0.37 % | 0.25 % | 0.20 % | 0.19 % |

At 160 MPa (size 5): sigma_theta 89.99, 115.17, 132.22, 153.59, 170.98, 195.95, 195.92, 177.02 against 89.92, 115.2,
132.1, 153.3, 170.9, 195.9, 195.9, 177.0.

One table value is wrong: sigma_theta at r = 124.2 mm, 80 MPa is printed as 98.50. The cylinder is still elastic at
80 MPa, and Lame gives 95.81; FEAB gives 95.94 (tet10) and 95.81 (axisymmetric). The tests use 95.81 there.

## Scordelis-Lo roof

Barrel vault, quarter: R 7620 mm, half length 7620 mm, 40 degrees, t 76.2 mm, E 20684 MPa, nu 0, self-weight
0.004309 MPa (90 lb/ft^2) as `shell_acceleration`. End diaphragm ux = uy = 0, `symmetry` on the apex line and at
mid-span. Vertical displacement of the middle of the free edge; target 91.2 mm (deep shell theory).

| Size | Nodes | Own shell | CalculiX S6 |
|---|---|---|---|
| 1905 | 209 | 92.35 | 90.10 |
| 950 | 295 | 91.67 | 90.95 |
| 475 | 1023 | 91.64 | 91.92 |
| 240 | 3531 | 91.62 | 92.17 |

The own shell converges to 91.62 mm (+0.46 %). CalculiX S6 reaches 92.17 mm on the 240 mm mesh (+0.6 % against the own shell)
and still rises slowly. Its mid-span nodes carry local axes (*TRANSFORM), and an in-plane displacement held in local axes
(uz there) holds only the two face nodes of the expanded element. `shell_static` warns about it
([shells](../methods/en/shells.md)).

## Square plate buckling

Simply supported plate 2 x 2 x 0.01 (consistent units), E 1e8, nu 0.3, uniform edge load in x (pressure 1 / t on the
edge face = N 1 per length), quarter with symmetry, uz = 0 on the edge faces. Own tet10 `buckling` with the base state
of a linked `static` analysis. Kirchhoff: N_cr = 4 pi^2 D / b^2 = 90.38.

| Size | Nodes | lambda_1 | Error |
|---|---|---|---|
| 0.2 | 1071 | 89.30 | -1.2 % |
| 0.1 | 1566 | 94.54 | +4.6 % |
| 0.05 | 5888 | 89.53 | -0.9 % |
| 0.025 | 22762 | 89.74 | -0.7 % |
| 0.0125 | 91497 | 89.82 | -0.6 % |

A solid with one tet10 layer through a plate of a / t = 200 converges from below to 89.8: 3D elasticity with uz held on the
whole edge face, 0.6 % below Kirchhoff. The 0.1 mesh is an outlier (+4.6 %); its cause was not investigated, the
neighbouring meshes are regular. For plates this thin a shell buckling analysis would be the right tool. FEAB has none (only
`shell_static` and `shell_modal`).

## Findings

The comparison found these problems of FEAB. They are fixed, and the named tests guard them (`tests/test_benchmarks_nafems.py`, the second one also in
`tests/test_modal.py`).

| Problem | Effect | Now | Test |
|---|---|---|---|
| CalculiX shell deck: two held rotations on a curved edge also held the drilling rotation | the Scordelis-Lo roof 8 to 11 times too stiff (11.1 instead of 91.6 mm) | the drilling rotation stays free (`ShellContext.free_drilling_of_rotation_pairs`) | `test_scordelis_lo_roof_calculix_shell` |
| own `modal`: the residual check refused a supported body with rigid modes | FV52 stopped with `EigenError` on some meshes; the frequencies were right | such a body is solved again with the shift of a free body, zero modes are checked by the backward error | `test_fv52_face_support_own_tet10_coarse`, `test_supported_body_with_rigid_motions_passes_on_any_placement` |
| no load as a function of position | LE11 was not an ordinary project | the load `temperature_expression` | `test_le11_thermal_stress` |
| `probe_point` on a 2D, shell, hex20 or wedge15 mesh took the nearest node | up to 2 MPa off in NL2 | it interpolates with the shape functions of the element | `test_nl2_elastic_axisymmetric` |
| a curved 2D edge could not be selected alone | LE1 could not load only the outer ellipse | a selection of geometry curves (`edges`) | `test_le1_plane_stress` |
| the plain average at a jump of the thermal strain mixed both sides | T1 gave 0.4 instead of 50 MPa | the own solvers average per part at shared nodes | `test_t1_hot_spot` |

One limit stays: CalculiX averages over all the elements at a node, so its results have no value per part (the result info
says so). The view colours shared nodes by the plain average, one value per node.

## Sources

1. NAFEMS: The Standard NAFEMS Benchmarks, TNSB Rev. 3, 1990 (LE1, LE10, LE11, T1, T3, T4, FV32, FV41, FV52).
2. NAFEMS: NAFEMS Non-Linear Benchmarks, NNB Rev. 1, 1989 (NL2).
3. NAFEMS R0015: Selected benchmarks for natural frequency analysis (FV52 closed-form values), as quoted by Altair
   OptiStruct Verification Manual OS-V 0455,
   https://help.altair.com/hwsolvers/os/topics/solvers/os/simply_supported_soid_square_plate_fv52_r.htm .
4. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2nd ed., McGraw-Hill 1961 (plate buckling k = 4).
5. A. C. Scordelis, K. S. Lo: Computer analysis of cylindrical shells, ACI Journal 61, 1964; D. G. Ashwell,
   R. H. Gallagher (eds.): Finite Elements for Thin Shells and Curved Members, Wiley 1976 (91.2 mm).
6. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23.
7. Altair OptiStruct Verification Problems (online help, version 2026): OS-V 0010 (LE1), 0060 (LE10), 0070 (LE11),
   0100 (T1), 0110 (T3), 0120 (T4), 0450 (FV41), https://help.altair.com/hwsolvers/os/topics/solvers/os/ ,
   pages nafems_test_problem_le1_r.htm, nafems_test_problem_le10_r.htm, nafems_test_problem_le11_r.htm,
   nafems_test_problem_t1_r.htm, nafems_test_problem_t3_r.htm, nafems_test_problem_t4_r.htm,
   nafems_test_problem_fv41_r.htm (retrieved 2026-12-13).
8. Autodesk Inventor Nastran 2024 Verification Manual, Autodesk 2023: sections 2.24 (Scordelis-Lo), 3.3.1 (LE1),
   5.2.12 (FV32), 5.3.1 (FV52),
   https://damassets.autodesk.net/content/dam/autodesk/external-assets/support-articles/autodesk-inventor-nastran-2024-offline-help/Autodesk-Inventor-Nastran-2024-Verification-Manual.pdf
   (retrieved 2026-12-13).

Altair and OptiStruct are trademarks of Altair Engineering, Inc. Autodesk and Inventor are trademarks of Autodesk, Inc.
NASTRAN is a registered trademark of NASA. Other names are trademarks of their owners. FEAB is not affiliated with, or
endorsed by, any of these companies. The values are quoted from the public documents above for comparison only.
