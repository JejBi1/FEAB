# Analyses: frames

The frame types need no mesh. What a default "required" means: [analyses: statics](analyses_statics.md).

## frame_static

### Purpose
Statics of frames and trusses without a mesh: node displacements, reactions, diagrams N, V, T, M and the extreme normal stress.

### Method
The exact spatial Timoshenko beam element [1] (local x = member axis, y and z = principal axes):
axial EA/L, torsion GJ/L (J = Saint-Venant constant), bending in the planes xy and xz independently with
phi = 12 EI / (G A_s L^2). One element per straight member is exact for nodal loads, linear distributed loads and temperature.
Equivalent loads of a linear q: integral N^T q dx with the Timoshenko shape functions (3 Gauss points, exact to degree 5).
Hinges (released end forces): static condensation K* = K_rr - K_rc K_cc^-1 K_cr.
Diagrams come analytically from the end forces (N, V quadratic, M cubic, displacements to degree 5), sampled uniformly plus at every V = 0.

### Why this option
- The exact element needs no subdivision, so the system is small and the diagrams are exact.
- Shear deformation is included by default (`Frame.shear`); A_s = infinity gives Euler-Bernoulli.

### Internal procedure
- Settings: `samples` 21 per member (fewer for frames above 150 or 600 members: 11 or 7).
- Shear areas: [analytic: shear_areas](analytic_members.md#shear_areas). Shear centre = centroid, no warping.
- Arcs: chords of at most `arc_angle` (default 2 degrees), at least 8 segments (error O(h^2)).
- The section axis z without a given `up` is the global Z; a member within 18 degrees of the vertical (|x_z| >= 0.95) takes the
  global X, so the section turns when a member passes this limit. Give `up` for inclined columns.
- A released torque at the end of an arc is condensed in the end element like a hinge (the torque changes along an arc with the
  bending). The end element is a chord, so the error falls with its length: a quarter circle in steps of 2 degrees has a largest
  torque off by 8 %, in steps of 0.5 degrees by 2 %.
- Straight members without torsion (truss, released torsion) get J = 0; their interior nodes get a spring along the member axis
  of the largest rotational stiffness, so the spin mode has stiffness (`_spin_penalty`). The solution does not change.
- Temperature: axial alpha dT and curvature alpha dT_g / h (h = depth of the section outline).
- One rslab factorization in float64 for all cases, refinement to 1e-14 (at most 5 steps).
- A mechanism is reported with its node: three inverse iterations on K + 1e-8 diag(K) find the largest free motion.

### Checks
- Global force and moment balance with the exactly integrated loads: imbalance above 1e-6 is an error. The scale has a floor of
  1e-9 max(EA) (the force of a strain 1e-9).
- The nodal residual of the free translations is reported (`node_residual`).
- A node not held at all, a load on a node that no member carries, released forces that exclude each other: error with the name.

### Validation
`tests/test_frame_cases.py`: F1 cantilever with shear and torsion to 1e-9; F2 simple beam to 1e-9; F3 portal frame (slope-deflection) to 1e-5;
F4 quarter arc against Castigliano 2e-4 (0.5 degree chords) and 2e-3 (2 degrees); F5 truss to 1e-10; F6 Gerber beam 1e-10;
F10 rotated section and rotational spring 1e-10; F11 spatial frame node equilibrium 1e-10; F14 temperature 1e-12.
`tests/test_frame.py`: stiffness = strain energy (rtol 1e-11), rigid-body null space, hinge condensation (3qL/8 to 1e-12), mechanism message.

### Sources
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, New York, 1968 (Dover reprint 1985).
2. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
3. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, 2012.

## frame_modal

### Purpose
Natural frequencies of a frame.

### Method
K phi = lambda M phi with the consistent Timoshenko mass: translation rho A, rotary inertia rho I, torsion rho (I_y + I_z),
integrated with 4 Gauss points (exact to degree 7). The mass is not exact on one element (error O(h^2)), so straight members
are divided into `segments` elements. The eigen driver is the one of `modal` ([solvers: arpack](solvers.md#arpack)).

### Why this option
The same driver as `modal` gives the Sturm-proved completeness also for frames (the older FEA Studio code used plain `eigsh`).

### Internal procedure
- Settings: `modes` 10, `segments` 8. Dense LAPACK up to 900 free DOFs.
- A held frame is factored first: a mechanism is reported with its node.
- A frame without supports and springs is a free body: 6 more modes, shift 1e-6 min(K_ii / M_ii), rigid when
  lambda < 1e-8 max(K_ii / M_ii) of the matrix without the spin penalty.
- Participation, effective masses and the total mass as in `modal` (free DOFs, rotations about the origin).

### Checks
Residual of every elastic pair, Sturm completeness, density of every section material.

### Validation
- `tests/test_frame_cases.py::test_f7_natural_frequencies_of_a_simple_beam`: 1e-4, 1e-3, 5e-3 for the first three bending modes; torsion 3e-3.
- `tests/test_frame_cases.py::test_f12_torsional_frequency_converges_with_order_two`: error ratio 4.0 +- 5 % between 8 and 16 elements.
- `tests/test_frame.py::test_modal_simply_supported_timoshenko_and_buckling_euler`: Timoshenko frequency to 2e-4.

### Sources
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968.
2. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.

## frame_buckling

### Purpose
Linear buckling of a frame: load factors of the one reference load case and the buckling shapes.

### Method
(K + lambda K_G) phi = 0. K_G = integral N(x) N_v'^T N_v' dx with the Timoshenko functions (3 Gauss points), N positive in tension.
A compressed member has a negative K_G, so the driver solves K phi = lambda B phi with B = -K_G as
B phi = nu K phi, lambda = 1/nu, largest nu first. The Sturm count reads the inertia of K + sigma K_G: its negative
pivots are the number of load factors in (0, sigma). The Timoshenko functions give the Engesser shear correction [2] automatically.

### Why this option
- The own geometric stiffness over the shared eigen driver gives a proved set of the lowest load factors.
- The older FEA Studio check with MYSTRAN did not converge for spatial frames with bending-torsion modes.

### Internal procedure
- Settings: `modes` 4, `segments` 8, `torsion` 0 (1 adds the term N (I_y + I_z) / (A L) of St. Venant torsion).
- Exactly one load case (the reference load); its statics run first.
- Only lambda > 0 are reported; lambda < 0 would reverse the load.
- Shapes are scaled to max |translation| = 1.
- Limits: linear (no imperfections, no plasticity), no warping, no lateral-torsional modes. Check the members by EN 1993-1-1, 6.3 as well.

### Checks
No member in compression (N < -1e-12 max |N|): error. No positive load factor: error. Residual of every pair.

### Validation
- `tests/test_frame_cases.py::test_f13_column_buckling`: Euler beta = 1, 2, 0.699 (20.19 EI/L^2) and Engesser, 1e-3 to 1e-4 by subdivision.
- `tests/test_frame_cases.py::test_f9_buckling_euler_with_engesser`: 2e-4.
- `tests/test_frame.py::test_buckling_without_compression_is_an_error`.

### Sources
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968 (geometric stiffness).
2. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2nd edition. McGraw-Hill, 1961 (section 2.17, effect of the shearing force on the critical load).
3. EN 1993-1-1:2005 Eurocode 3: Design of steel structures - Part 1-1: General rules and rules for buildings, clause 6.3.
