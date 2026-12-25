# 2D sections

Axisymmetric, plane stress and plane strain models of a section drawn in CAD, solved with quadratic triangles by the
own solver of FEAB (setting `solver` feab, the default: `feab/analyses/_twod_own.py`) or by CalculiX (`solver` calculix:
CAX6, CPS6 and CPE6). Code: `feab/analyses/_twod.py`, `twod_static.py`, `twod_modal.py`, the deck
`feab/backends/calculix/twod.py`, the features `feab_plugins/twod.py`, the surface mesh `feab/mesh/worker.py`
(`shell_mesh`, the same mesh as the shells).

## twod_static

### Purpose
Linear statics of a 2D section. Use it for a body of revolution under axisymmetric loads (vessels, hubs, discs,
flanges), for a thin plate loaded in its plane (plane stress) and for a long body with a constant section (plane
strain). The model is much smaller than a tet10 model of the same body.

### Method
- Geometry: planar faces of the STEP file without a solid, in the global x-y plane (z = 0). Draw the section in CAD on
  the XY plane and export the faces (a sketch region or a face, not a solid). Each face name is a part.
- Setting `kind`: `axisymmetric` (CAX6), `plane_stress` (CPS6) or `plane_strain` (CPE6). There is no default.
- Setting `solver`: `feab` (default) = the own six-node triangles: stiffness, consistent mass and thermal forces by the
  6-point Dunavant rule (axisymmetric: strains r z theta rz, eps_theta = u_r / r, times 2 pi r; on the axis the limit
  du_r / dr), nodal stresses evaluated at the nodes of every element and averaged, reactions = K u - F (axisymmetric:
  the axial ones; a radial ring force balances itself, 0 as CalculiX); `calculix` = the CalculiX deck described below.
- Axisymmetric: x = the radius r (x >= 0), y = the axis of symmetry. Draw the r-z half-section on the right of the
  y axis. The nodes on the axis (x = 0) are held radially (support label `axis (r = 0)`).
- Plane stress and plane strain: the setting `thickness` (default 1 mm) is the size out of the plane. Plane stress
  (CPS6) is a slab of this thickness, free through it (see the internal procedure): keep it thin against the in-plane
  features whose stresses matter.
- Element: CalculiX expands every 2D element into a 3D wedge and solves the 3D model [1].
- Supports (`twod_support`): `fixed` = ux and uy, `symmetry` = the displacement normal to the plane rule of the
  selection, `roller` = the displacement along `direction`. The held direction must be x or y.
- Loads (totals: over the whole circumference for axisymmetric, over the whole thickness for plane):
  - `twod_pressure`: uniform pressure on the boundary edges of a selection, positive = pushes on the material;
  - `twod_force`: a total force spread uniformly over the edge area (length x thickness, or length x 2 pi r);
  - `twod_acceleration`: rho a (default gravity (0, -9810, 0) mm/s^2); axisymmetric: along y only;
  - `twod_rotation`: rho omega^2 r of a steady rotation, axisymmetric about the y axis, plane about the z axis through
    the origin;
  - `twod_temperature`: a uniform temperature change dT of all parts, or of the named `parts` only (thermal strain
    alpha dT in them, none in the others: the strain steps at their boundary, a hot spot). All the temperature loads of
    an analysis heat the same parts.
- All forces are consistent nodal forces (`*CLOAD`): 3-point Gauss on the quadratic edges, the 6-point rule of degree 4
  [2] on the tri6 area, with the weight 2 pi r or the thickness.
- Results (`StaticResults`): U (ux, uy; uz = 0), stresses xx yy zz xy xz yz in global axes. Axisymmetric: xx = sigma_r,
  yy = sigma_z (axial), zz = sigma_theta (hoop), xy = tau_rz. Plane strain: zz = sigma_z out of the plane. Reactions
  [Fx Fy 0] per support.

### Why this option
- The own solver is the default (the owner: CalculiX only for what FEAB cannot solve); CalculiX stays selectable for
  the comparison. Both use the same tri6 mesh, loads and supports.
- Quadratic triangles: the same Gmsh tri6 surface mesh as the shells, no new mesher.
- Separate types (not an option of `static`): a 2D model has other elements, other loads and other DOFs than the own
  tet10 solver.
- The section in the global x-y plane with y as the axis is the CalculiX convention [1]. The geometry needs no
  transformation, and the input is a plain sketch on the XY plane.
- Consistent nodal forces instead of `*DLOAD`: FEAB knows the load vector exactly, so the equilibrium check uses the same
  forces as CalculiX.

### Internal procedure
- The mesher meshes the faces in 2D with tri6 (`shell_mesh`, fragmented, so touching faces share their edge nodes).
- `_oriented` turns every element counterclockwise seen from +z (node order 0 2 1 5 4 3 where the corner area is
  negative). CalculiX stops with "nonpositive jacobian" otherwise.
- Selections: the nodes of a selection rule by rule, as for the shells. A plane through an edge of the section picks
  that edge. A selection of curves (`edges`) or points picks the nodes of those geometry curves (`shell_mesh` keeps
  them). An edge load acts on the boundary edges (edges of one element) whose three nodes are all in the selection;
  with a selection of curves (and no faces) the edge must also lie on one of the curves, so one curved edge such as
  the outer ellipse of LE1 can be loaded alone.
- Deck: `*NODE` (z = 0), one `*ELEMENT` + `*MATERIAL` + `*SOLID SECTION` per material (the thickness on the line after
  `*SOLID SECTION` for CPS6 and CPE6), `*BOUNDARY` DOF 1-2 in the model data, one `*STEP` / `*STATIC, SOLVER=SPOOLES`
  per load case with `*CLOAD, OP=NEW`, with a temperature change `*EXPANSION, ZERO=0`, `*INITIAL CONDITIONS` 0 and
  `*TEMPERATURE, OP=NEW` NALL dT. With heated `parts` the elements of the other parts get their own element set and a
  copy of the material with `*EXPANSION` 0: a nodal temperature cannot step at the shared nodes, the expansion of an
  element set can. Outputs: `*NODE PRINT` U, RF (.dat, 7 significant digits), `*EL FILE` S (.frd, 6
  significant digits, nodal values of the 2D nodes).
- CalculiX conventions found by trial (CalculiX 2.23, FEAB build `ccx_spooles`):
  - a `*CLOAD` of CAX6 is the force over the whole circumference; a `*CLOAD` of CPS6 / CPE6 is over the whole thickness;
  - RF of CPS6 / CPE6 in the .dat is over the whole thickness. RF of CAX6 in the .dat is the force of the expanded
    segment: the axial RF times `SEGMENT` (180) is the force over the whole circumference (1884.9556 N against the
    exact 1884.956 N; the .frd gives 1884.954 N);
  - the radial RF of CAX6 (in the .dat and in the .frd) is not the residual of the axisymmetric equations: a free
    interior node of the Lame ring has -29 N. FEAB therefore reports no radial reaction for axisymmetric models (Fx = 0)
    and checks the axial DOFs only;
  - CPS6 does not give szz = 0 exactly: at the hole of the plate test |szz| is 5 MPa against a peak of 327 MPa. The
    expanded wedges form a slab free through its thickness, so a thickness like the size of an in-plane feature is not
    plane stress: a heated spot of radius 1 mm in a plate 1 mm thick moves its edge 7 % more than plane stress and has
    szz -6 MPa inside; 0.01 mm thick: the edge to 2e-4, szz 0.01 MPa (measured);
  - a uniform temperature change of a held ring gives u_r 1.53e-4 above the exact value, the same as 1 - cos(1 degree)
    (probably the 2-degree segment; not confirmed). The Lame displacements agree to 1e-5.
- Mass (`info["mass_t"]`) and volume (`info["volume_mm3"]`) are integrals of rho w and w over the section.
- The CalculiX work folder is removed after the run (setting `keep_files` 1 keeps it). Setting `threads` (0 = default).
- Not in this version: inclined supports, prescribed displacements, a temperature field (only uniform dT), loads that
  are not axisymmetric (CAX6 only), orthotropic materials, contact, bolts and welds, solids or shells in the same model.

### Checks
- Equilibrium (limit `EQUILIBRIUM_TOL` 1e-6): the larger of the residual RF - F of the free DOFs and the global force
  and moment balance (moments about the centroid of the nodes, divided by the model size), divided by sum |F| + sum |R|
  + sum E alpha |dT| V / L. Axisymmetric: the axial DOFs and the axial force balance only (see the internal procedure).
  Above the limit: error, no result.
- Refused: a geometry with solids, nodes with z not 0 (|z| > 1e-9 x the model size: a shell geometry), an axisymmetric
  section at x < 0, a missing or unknown `kind`, a plane kind without a thickness > 0, a structural or shell feature in
  a 2D analysis (and a 2D feature in a shell analysis), an inclined support, a z component of a load, a radial body force
  in an axisymmetric model, a temperature change without alpha (of a heated part), temperature loads of one analysis
  that heat different parts, an unknown heated part, an analysis without a support.

### Validation
`tests/test_twod_own.py`: the own solver against CalculiX on the same mesh (quarter ring a 10, b 20 under inner
pressure, gravity and a temperature change in the three kinds): U to 2e-3 (measured 5e-8 ... 1.4e-3: the integration of
the curved elements), nodal stresses to 3 % of the peak off the axis (CalculiX extrapolates from its integration points),
reactions 1e-5; rod frequencies and effective masses 1e-6; a free plate: 3 rigid modes, the elastic ones equal.
`tests/test_twod.py` (the closed forms below, run by the own solver, the default; the values were measured with the
CalculiX 2.23 build of FEA Studio). E 210 000 MPa, nu 0.3:
- Lame thick cylinder a 10, b 20 mm, p 10 MPa, axisymmetric section 10 x 5 mm with both ends held axially (plane
  strain), element size 0.5 mm [3]: u_r at r = 10, 15, 20 mm 1.4e-6, 5.1e-5, 9.9e-5; sigma_theta 6.9e-4, 4.2e-4,
  2.2e-4; sigma_r within 0.015 MPa; sigma_z = 2 nu A within 0.0023 MPa; axial reaction 1e-8; weight under gravity 3e-8;
  mass 1e-15; equilibrium 4e-8. Limits 2e-4 (u), 2e-3 (sigma), 1e-6 (weight).
- The same cylinder in plane strain, quarter ring with two symmetry planes, element size 0.6 mm: u_r 2.8e-6 and 2.6e-7,
  sigma_theta 2e-4 and 5e-5 at a and b; reaction of a symmetry plane p a t to 1e-7; equilibrium 3e-8.
- Thick sphere a 10, b 20 mm, p 10 MPa, axisymmetric quarter ring, element size 0.4 mm [3]: u_r 1.1e-5 and 5e-5,
  sigma_theta 1.1e-3 and 2.3e-4 at a and b; equator reaction p pi a^2 to 1e-5.
- Plate with a central hole in tension, plane stress, quarter model half width 40 mm, half length 80 mm, hole radius
  10 mm, t 2 mm, 100 MPa, element size 2 mm with 0.25 mm inside 14 mm of the hole: peak sigma_y against K_tn sigma_net
  with K_tn = 2.42 of the finite-width fit [4] (Kirsch: 3 for the infinite plate [3]): +1.2 %. Limit 2 %.
- Rotating thin annular disc a 20, b 100 mm, half thickness 1 mm, omega 1000 rad/s, axisymmetric [3]: sigma_theta at
  r = 20, 60, 100 mm 2e-4, 6e-5, 1.4e-4 of the plane-stress solution; sigma_r within 0.013 MPa. Limit 5e-3.
- Ring held axially under dT = 100 K, alpha 1.2e-5: sigma_z = -E alpha dT to 1.2e-5, sigma_r = sigma_theta = 0 to
  2e-11 MPa, u_r = (1 + nu) alpha dT r to 1.53e-4 (see the internal procedure), axial reaction to 7e-8. The same strip in
  plane strain with a symmetry plane: sigma_y = sigma_z = -E alpha dT / (1 - nu) to 1.1e-5.
- Heated spot (`parts`): a disc a 1 mm heated by dT 100 K (alpha 1.2e-5) in a cold ring to b 4 mm, plane stress
  0.01 mm thick, quarter with two symmetry planes, element size 0.15 mm. Closed form of a shrink fit of the free thermal
  strain eps: p = E eps (b^2 - a^2) / (2 b^2), u(a) = eps a - (1 - nu) p a / E, u(b) = eps a^2 / b, the spot at
  sigma = -p: u(a) 0.43 %, u(b) below 0.6 %, the spot stresses 0.9 % (mean 0.07 %); the nodal dT only in the spot;
  refused: a second temperature load of all parts, an unknown part. NAFEMS T1 (membrane with a hot spot) and FV32
  (tapered membrane) are in the verification gate (`feab/app/verification.py`).
- Refusals: a box (solid), a tilted face, a missing `kind`, an unknown `kind`, an axisymmetric section at x < 0, a
  structural feature in a 2D analysis, a 2D feature in a shell analysis.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (elements CAX6, CPS6, CPE6 and their expansion into 3D elements, *SOLID SECTION, *CLOAD, *BOUNDARY, *EXPANSION, *INITIAL CONDITIONS, *TEMPERATURE, *NODE PRINT, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. International Journal for Numerical Methods in Engineering 21 (1985) 1129-1148.
3. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, New York, 1970 (thick-walled cylinder; rotating disc of uniform thickness; plate with a circular hole in tension (Kirsch); thick-walled sphere). (section numbers not verified)
4. W. D. Pilkey: Peterson's Stress Concentration Factors, 2nd edition. Wiley, New York, 1997. Chart 4.1 (finite-width plate with a central circular hole in tension), the fit of `kt_plate_hole` of `tests/test_twod.py`.

## twod_modal

### Purpose
Natural frequencies and mode shapes of a 2D section: the axisymmetric modes of a body of revolution, or the in-plane
modes of a plane stress or plane strain section, with the participation factors and the effective masses.

### Method
- The same geometry, mesh, elements, settings `kind` and `thickness` and supports as `twod_static`. Loads are not used.
- `solver` feab: K phi = lambda M phi with the own matrices. `solver` calculix: the expanded model (`*FREQUENCY`, the
  lowest `modes` modes) [1].
- Without a support the model is a free body: FEAB asks for `modes` + 3 modes (plane) or + 1 mode (axisymmetric, the
  axial translation). Modes with |lambda| below `RIGID_REL` (1e-6) times the largest |lambda| are rigid-body modes
  (frequency 0). The radial hold of the axis nodes is not a support for this rule.
- Results (`ModalResults`): frequencies [Hz], eigenvalues, mode shapes, participation factors, effective masses and the
  total effective mass. Axisymmetric: CalculiX normalizes with the mass of the 2-degree segment; FEAB scales to the whole
  body (shapes / sqrt(180), participation x sqrt(180), masses x 180). Only the y (axial) direction has a meaning there.

### Why this option
- The own solver is the default (setting `solver` feab); `solver` calculix solves the same model in CalculiX.
- A separate type for the same reasons as `twod_static`.
- The scaling to the whole body gives the effective masses in the same units as the 3D analyses (the mass of the body).

### Internal procedure
- Deck: the model data of `twod_static`, one `*STEP` / `*FREQUENCY, SOLVER=SPOOLES` with the number of modes, output
  `*NODE PRINT` U (.dat).
- Readers: the eigenvalue table, the participation factor, effective modal mass and total effective mass tables of the
  .dat (the shell readers).
- Settings: `kind` (required), `thickness` 1, `modes` 10, `threads` 0, `keep_files` 0.
- Not in this version: modes that are not axisymmetric (CAX6 has no circumferential wave number), prestress, response
  analyses on a 2D basis.

### Checks
- Every material needs a density. Fewer elastic modes from CalculiX than requested is an error.
- The geometry and feature checks of `twod_static`.

### Validation
`tests/test_twod.py`:
- Solid rod R 5, L 100 mm, nu 0, axisymmetric, held axially at y = 0, element size 1 mm: the axial modes
  (2n - 1) c / (4 L), c = sqrt(E / rho) [2]: f_1 12 931 Hz to 3.6e-7, f_2 to 1e-7; effective axial mass of mode 1
  against 8 / pi^2 of the rod mass: 8.8e-7 (this checks the scaling to the whole body). Limits 1e-3 and 2e-3.
- The same section as a free plane stress plate: 3 rigid-body modes at 0 Hz and the requested elastic modes.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*FREQUENCY, elements CAX6, CPS6, CPE6, participation factors and effective modal mass in the .dat file). https://www.dhondt.de/ccx_2.23.pdf
2. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979 (reprint Krieger 2001) (longitudinal vibration of a uniform bar, fixed-free).
