# 2D sections

A section drawn in CAD, solved as axisymmetric, plane stress or plane strain with six-node triangles.

| Setting `solver` | Solver | Elements |
|---|---|---|
| `feab` (default) | own solver, `feab/analyses/_twod_own.py` | own tri6 |
| `calculix` | CalculiX, for a comparison | CAX6, CPS6, CPE6 |

Both use the same mesh, supports and loads (`feab/analyses/_twod.py`, `feab_plugins/twod.py`).

## twod_static

### Purpose
Linear statics of a section; the model is much smaller than a tet10 model of the same body:
- axisymmetric: a body of revolution under axisymmetric loads (vessel, hub, disc, flange);
- plane stress: a thin plate loaded in its plane;
- plane strain: a long body with a constant section.

### Method
Geometry: planar faces without a solid in the global x-y plane (z = 0). Each face name is a part.

| `kind` (required) | Coordinates | Out of the plane | Load and reaction are totals over |
|---|---|---|---|
| `axisymmetric` | x = radius r >= 0, y = the axis of symmetry; draw the half-section on the right | the circumference | the whole circumference |
| `plane_stress` | x, y | free, `thickness` (default 1 mm) | the thickness |
| `plane_strain` | x, y | eps_z = 0, `thickness` | the thickness |

The nodes on the axis (x = 0) are held radially (support label `axis (r = 0)`).

Supports (`twod_support`), the held direction must be x or y:
- `fixed`: ux and uy;
- `symmetry`: the displacement normal to the plane rule of the selection;
- `roller`: the displacement along `direction`.

| Load | Meaning |
|---|---|
| `twod_pressure` | Uniform pressure on the boundary edges of a selection; positive pushes on the material. |
| `twod_force` | Total force spread uniformly over the edge area (length x thickness, or length x 2 pi r). |
| `twod_acceleration` | rho a, default gravity (0, -9810, 0) mm/s^2; axisymmetric: along y only. |
| `twod_rotation` | rho omega^2 r; axisymmetric about the y axis, plane about the z axis through the origin. |
| `twod_temperature` | Uniform dT of all parts, or of the named `parts` only (a hot spot: the thermal strain steps at their boundary). All temperature loads of an analysis heat the same parts. |

Own solver:
- stiffness, consistent mass and thermal forces with the 6-point rule of degree 4 [2], weight 2 pi r or the thickness;
- axisymmetric strains eps_r, eps_z, eps_theta = u_r / r, gamma_rz; on the axis eps_theta = du_r / dr;
- edge loads with 3-point Gauss on the quadratic edge;
- stresses at the nodes of every element, averaged over the elements of a node;
- reactions = K u - F.

Results (`StaticResults`): U (uz = 0), the reaction [Fx Fy 0] per support, and stresses in global axes:

| | xx | yy | zz | xy |
|---|---|---|---|---|
| axisymmetric | sigma_r | sigma_z (axial) | sigma_theta (hoop) | tau_rz |
| plane strain | sigma_x | sigma_y | nu (sigma_x + sigma_y) - E alpha dT | tau_xy |
| plane stress | sigma_x | sigma_y | 0 | tau_xy |

### Why this option
- The own solver needs no other program and gives sigma_z = 0 exactly in plane stress. CalculiX gives an independent check.
- The mesh is the tri6 surface mesh of the shells: no new mesher.
- 2D is a type of its own, because its elements, loads and DOFs differ from the tet10 solver.
- y as the axis of symmetry is the convention of CalculiX [1], so both solvers take the same geometry.
- The loads are nodal forces (`*CLOAD`), not `*DLOAD`: FEAB knows the load vector exactly, and the equilibrium check uses it.

### Internal procedure
- Mesh: tri6, fragmented, so touching faces share the nodes of their edge. Every element is turned counterclockwise.
- Selections: a plane through an edge picks that edge; `edges` and points pick the nodes of the geometry curves.
- An edge load acts on the boundary edges (edges of one element) whose three nodes are all in the selection. With a selection of
  curves only, the edge must also lie on one of the curves. So one curved edge can be loaded alone.
- Temperature-dependent materials: with `twod_temperature` the heated parts have E, nu and alpha at T_ref + dT, the others at
  T_ref (setting `T_ref`, default 20 degC). See [temperature_dependent_material](kernel.md#temperature_dependent_material).
- `info["mass_t"]` and `info["volume_mm3"]` are integrals of rho w and w over the section.
- Other settings: `equilibrium_tol` 1e-6; for CalculiX `threads` 0 (default of the program) and `keep_files` 0 (1 keeps the work folder).

What to know about `solver` calculix (measured with CalculiX 2.23):
- CalculiX expands a 2D element into a 3D wedge [1]. **Keep a plane stress section thin** against the in-plane features whose stresses
  matter: the wedges form a slab that is free through its thickness. A heated spot of radius 1 mm in a plate 1 mm thick moves its edge
  7 % more than plane stress and has szz -6 MPa inside. With 0.01 mm the edge agrees to 2e-4, szz is 0.01 MPa. At the hole of
  the plate test |szz| is 5 MPa against a peak of 327 MPa.
- CAX6: `*CLOAD` is the force over the whole circumference, but RF is the force of the expanded 2-degree segment. FEAB
  multiplies the axial RF by `SEGMENT` (180): 1884.9556 N against the exact 1884.956 N.
- The radial RF of CAX6 is not the residual of the axisymmetric equations: a free node of the Lame ring has -29 N. So
  FEAB checks only the axial DOFs of CalculiX. A radial ring force balances itself: neither solver reports it (Fx = 0).
- A held ring under a uniform dT gets u_r 1.53e-4 above the exact value, the same as 1 - cos(1 degree). The cause is
  probably the segment (not confirmed).
- Unheated parts get a copy of the material with `*EXPANSION` 0: a nodal temperature cannot step at shared nodes.

Not in this version: inclined supports, prescribed displacements, a temperature field, loads that are not axisymmetric,
orthotropic materials, contact, bolts and welds, solids or shells in the same model.

### Checks
Equilibrium, limit 1e-6 (`equilibrium_tol`); above it: error, no result. The imbalance is the larger of these, divided by
sum |F| + sum |R| (CalculiX: + sum E alpha |dT| V / L):
- the residual of the free DOFs;
- the global force and moment balance, moments about the centroid of the nodes divided by the model size. Axisymmetric: the
  axial force only.

FEAB refuses:
- geometry: solids, nodes with |z| > 1e-9 x the model size, an axisymmetric section at x < 0;
- settings: a missing or unknown `kind`, a plane kind without a thickness > 0;
- features: a structural or shell feature in a 2D analysis (and the reverse), an inclined support, no support;
- loads: a z component, a radial body force in an axisymmetric model;
- temperature: dT without alpha of a heated part, an unknown part, loads of one analysis that heat different parts.

### Validation
Closed forms, `tests/test_twod.py`, E 210 000 MPa, nu 0.3, with the own solver. The deviations below were measured with
CalculiX 2.23:

| Case | Deviation | Limit |
|---|---|---|
| Lame cylinder a 10, b 20 mm, p 10 MPa, axisymmetric, ends held, element 0.5 mm [3] | u_r 1.4e-6 to 9.9e-5; sigma_theta 2.2e-4 to 6.9e-4; sigma_r 0.015 MPa; sigma_z 0.0023 MPa; axial reaction 1e-8; weight 3e-8; mass 1e-15 | u 2e-4, sigma 2e-3, weight 1e-6 |
| The same cylinder, plane strain, quarter ring, element 0.6 mm | u_r 2.8e-6; sigma_theta 2e-4; reaction p a t 1e-7 | |
| Thick sphere a 10, b 20 mm, p 10 MPa, axisymmetric, element 0.4 mm [3] | u_r 5e-5; sigma_theta 1.1e-3; reaction p pi a^2 1e-5 | |
| Plate with a hole in tension, plane stress, half width 40, half length 80, radius 10, t 2 mm, element 0.25 mm at the hole | peak +1.2 % against K_tn sigma_net, K_tn = 2.42 [4] (infinite plate: 3 [3]) | 2 % |
| Rotating thin disc a 20, b 100 mm, 1000 rad/s, axisymmetric [3] | sigma_theta 2e-4; sigma_r 0.013 MPa | 5e-3 |
| Ring held axially, dT 100 K | sigma_z = -E alpha dT 1.2e-5; u_r 1.53e-4; axial reaction 7e-8 | |
| Strip in plane strain, dT 100 K | -E alpha dT / (1 - nu) 1.1e-5 | |
| Heated spot a 1 mm in a cold ring b 4 mm, plane stress 0.01 mm thick, dT 100 K | u(a) 0.43 %; u(b) 0.6 %; stress of the spot 0.9 % (mean 0.07 %) | |

Closed form of the heated spot (shrink fit of the free thermal strain eps = alpha dT):

```
p = E eps (b^2 - a^2) / (2 b^2)      stress of the spot = -p
u(a) = eps a - (1 - nu) p a / E      u(b) = eps a^2 / b
```

- Own solver against CalculiX on the same mesh (`tests/test_twod_own.py`; pressure, gravity and dT in the three kinds): U to
  2e-3 (measured 5e-8 to 1.4e-3), nodal stresses to 3 % of the peak off the axis, reactions 1e-5.
- NAFEMS T1 (hot spot) and FV32 (tapered membrane): the verification gate, `feab/app/verification.py`.
- The refusals above and the load on one curved edge: `tests/test_twod.py`.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (elements CAX6, CPS6, CPE6 and their expansion into 3D elements, *SOLID SECTION, *CLOAD, *BOUNDARY, *EXPANSION, *INITIAL CONDITIONS, *TEMPERATURE, *NODE PRINT, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. International Journal for Numerical Methods in Engineering 21 (1985) 1129-1148.
3. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, New York, 1970 (thick-walled cylinder; rotating disc of uniform thickness; plate with a circular hole in tension (Kirsch); thick-walled sphere). (section numbers not verified)
4. W. D. Pilkey: Peterson's Stress Concentration Factors, 2nd edition. Wiley, New York, 1997. Chart 4.1 (finite-width plate with a central circular hole in tension), the fit of `kt_plate_hole` of `tests/test_twod.py`.

## twod_modal

### Purpose
Natural frequencies and mode shapes of a section: the axisymmetric modes of a body of revolution, or the in-plane modes of
a plane section. With participation factors and effective masses.

### Method
- Geometry, mesh, elements, `kind`, `thickness` and supports are those of [twod_static](#twod_static). Loads are not used.
- `solver` feab: K phi = lambda M phi with the own matrices. `solver` calculix: `*FREQUENCY` [1].
- Without a support the model is a free body: 3 rigid modes (plane) or 1 (axisymmetric, the axial translation) at 0 Hz
  come before the `modes` elastic ones. The radial hold of the axis nodes is not a support for this rule.
- Results (`ModalResults`): frequencies [Hz], eigenvalues, shapes, participation factors, effective masses and their total.
  In an axisymmetric model only the y (axial) direction has a meaning.

### Why this option
The effective masses belong to the whole body, so they compare with those of a 3D analysis. The rest: see
[twod_static](#twod_static).

### Internal procedure
- Settings: `kind` (required), `thickness` 1, `modes` 10, `solver` feab, `material_temperature` (empty = the constants of the
  material; else all parts at this temperature), `threads` 0, `keep_files` 0.
- CalculiX normalizes an axisymmetric mode with the mass of the 2-degree segment. FEAB scales it to the whole body: shapes / sqrt(180),
  participation x sqrt(180), masses x 180.
- CalculiX: the rigid modes are those with |lambda| below 1e-6 times the largest |lambda|.
- Not in this version: modes that are not axisymmetric, prestress, response analyses on a 2D basis.

### Checks
- Every material needs a density. Fewer elastic modes from CalculiX than requested: error.
- The geometry and feature checks of `twod_static`.

### Validation
- `tests/test_twod.py`, solid rod R 5, L 100 mm, nu 0, axisymmetric, held axially at y = 0, element 1 mm. Axial modes
  (2n - 1) c / (4 L), c = sqrt(E / rho) [2]: f_1 12 931 Hz to 3.6e-7, f_2 to 1e-7. Effective mass of mode 1 against 8 / pi^2 of the
  rod mass: 8.8e-7. Limits 1e-3 and 2e-3.
- The same section as a free plane stress plate: 3 rigid modes at 0 Hz and the requested elastic modes.
- `tests/test_twod_own.py`: against CalculiX, frequencies of the rod and of the free plate to 1e-6, effective masses to 1e-5.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*FREQUENCY, elements CAX6, CPS6, CPE6, participation factors and effective modal mass in the .dat file). https://www.dhondt.de/ccx_2.23.pdf
2. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979 (reprint Krieger 2001) (longitudinal vibration of a uniform bar, fixed-free).
