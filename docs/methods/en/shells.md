# Shells

Thin-walled parts (satellite panels, sheet metal brackets) as surface parts with a thickness, alone or with solids
(`mixed_model`) and with beams (`mixed_model_beams`), solved by CalculiX with
S6 shell elements or by the own solver of FEAB (`mixed_model_own`). Code: `feab/analyses/_shell.py`, `shell_static.py`, `shell_modal.py`, the deck and readers
`feab/backends/calculix/shell.py`, the features `feab_plugins/shell.py`, the surface mesh `feab/mesh/worker.py`
(`shell_mesh`).

## shell_static

### Purpose
Linear statics of surface parts with a thickness. Use it when the wall is thin (t much smaller than the other sizes)
and a tet10 mesh would need very many elements through the thickness. It gives the mid-surface displacements, the
rotations, the stresses on the top, mid and bottom surfaces and the support reactions with their moments.

### Method
- Geometry: the faces of the STEP file that are not faces of a solid. Each face is the mesh surface of a part. The
  command `set_shell_thickness(part, thickness, offset)` gives the thickness t (`Project.shell_thickness`) and the
  offset o (`Project.shell_offset`, default 0) of the part. The mid-surface is at x - o t n: o = 0 the mesh is the
  mid-surface, o = 0.5 the mesh is the top face (side of the surface normal n), o = -0.5 the bottom face. This is the
  OFFSET of `*SHELL SECTION` [1].
- Mesh: Gmsh meshes the surfaces in 2D with tri6 elements. The surfaces are fragmented together first, so surfaces that
  touch along an edge share the nodes of that edge (conforming mesh).
- Element: CalculiX S6 (quadratic triangle). CalculiX expands every S6 into a C3D15 wedge of thickness t about the
  mid-surface and solves the 3D model [1]. The shell node keeps 6 DOFs: ux uy uz and the rotations rx ry rz.
- Supports (`shell_support`): `fixed` = all 6 DOFs, `pinned` = ux uy uz, `symmetry` = the displacement normal to the
  plane of the selection and the rotations about the two axes in that plane, `roller` = the displacement along a
  `direction`. A plane normal or a direction that is not along a global axis is held in local node axes (`*TRANSFORM`)
  [1]. A held rotation about the shell normal (drilling) is left free unless all three rotations of the node are held:
  CalculiX cannot hold it alone [1]. Two held rotations whose plane contains the node normal (within 0.1, the normal
  made exact in that plane) would hold the drilling with them: after all supports the node gets the axes (n x w, n, w),
  w = the free rotation axis, and holds only the rotation about n x w (a `symmetry` z = const across a roof edge: rx,
  ry -> the rotation about the tangent of the edge). Holding both made the CalculiX Scordelis-Lo roof 8-11 x too
  stiff (11.1 mm instead of 91.6 mm); now 91.9 mm, the own solver 91.6 mm in both versions.
- Prescribed displacements (`shell_displacement`): the given components ux uy uz rx ry rz (global axes) of the nodes of
  a selection; an empty component stays free. They act in every load case.
- Loads: `shell_force` = a total force spread uniformly over the faces of a selection (by area), or along the element
  edges of a selection (by length, 3-point Gauss on the quadratic edges) when no face satisfies the selection;
  `shell_moment` = a total moment spread along the element edges of a selection by length, as nodal moments (DOF 4-6);
  `shell_pressure` = uniform pressure, positive against the surface normal; `shell_acceleration` = rho t a over the
  surface. All loads are consistent nodal forces and moments (`*CLOAD`), not `*DLOAD`. A nodal force acts on the
  mid-surface (CalculiX spreads it over the expanded nodes through the thickness).
- Results: U = the displacement of the mid-surface point of the node (with an offset this is not the mesh point).
  Stresses (global axes) at +t/2 (top = side of the element normal (x1 - x0) x (x2 - x0)) and at -t/2 (bottom) from
  the mid-surface, averaged over the elements at a node; mid = (top + bottom) / 2. `ShellStaticResults.surface_stress
  (direction)` gives sigma_11, sigma_22, sigma_12 on the three surfaces in a surface frame: e1 = the direction projected
  onto the tangent plane of the node, e2 = n x e1. Rotation = n x (u_top - u_bottom) / t (the in-plane rotation
  components; no drilling rotation). Reactions per support = [Fx Fy Fz Mx My Mz], moments about the origin.

### Why this option
- The own solver (`mixed_model_own`) is the default since 2 Dec 2026: the owner wants CalculiX only for what FEAB cannot
  solve itself. `solver` calculix keeps the CalculiX path described here (S6), for the comparison and for its
  transverse shear (thick walls).
- S6 (quadratic) rather than S3 (linear): the tri6 mesh uses the same Gmsh second-order meshing as the solids and
  bends without the shear locking of a linear triangle.
- Separate analysis types (not an option of `static` and `modal`): `static` and `modal` are the own tet10 solver of
  FEAB with 3 DOFs per node. A shell has 6 DOFs per node and is solved by CalculiX. Separate types keep the refusals
  local: a solid analysis on a shell mesh and a shell analysis on a solid mesh stop with a clear message, and a shell
  model never reaches the tet10 kernel.
- Selections by nodes: an edge of a shell is not a face, so a face selection cannot hold it. A support and a line force
  take the nodes that satisfy the selection rules one by one (a plane through the edge picks the edge).
- The offset is the CalculiX OFFSET: the mesh stays the CAD face (top or bottom of a panel, the face where a stiffener
  is bonded), and no own geometry operation moves it.
- Inclined supports use `*TRANSFORM`, not `*EQUATION`: a symmetry plane also holds rotations, and a constraint
  equation on the rotation DOFs of a shell node has no effect in CalculiX (found by trial in FEA Studio).
- The surface frame of the stresses is a projection of one direction: the same rule works on a flat and on a curved
  surface, and on a plate in the xy plane with direction x it gives sigma_11 = sigma_xx.

### Internal procedure
- The mesher refuses a geometry that has solids and loose faces together ("the geometry mixes solids and surface
  parts"). Gmsh imports all dimensions of the STEP for this check (`highestDimOnly=False`). One project meshes either
  solids or shells.
- Part names: one part per surface name of the STEP file (the STEP product name); an unnamed surface t gets 'Part<t>'.
- Selection rules: `faces` and `parts` restrict the candidate faces. For supports and line loads every node of those
  faces is then tested against `plane` (distance <= tol) and `box`. A pressure and a force over an area use the faces
  whose six nodes satisfy all rules (`feab.discrete.resolve_selection`).
- Local node axes (`frame_of`): x' = the plane normal or the roller direction m, y' = the node normal made normal to m,
  z' = x' x y'. Symmetry holds x', the rotation about y' (left free when y' is the shell normal: drilling) and the
  rotation about z'. A node keeps one frame. DOFs from another frame are taken when they do not depend on the frame
  (of the translations and of the rotations none or all three, value 0) or when every new DOF is along an axis of the
  present frame (it moves to that axis); otherwise the support is refused. A node whose held DOFs need no frame is
  written in global axes. One `*NSET` + `*TRANSFORM, TYPE=R` per distinct frame. CalculiX reads every `*BOUNDARY` and
  `*CLOAD` of such a node in its local axes [1], so the deck turns the loads of the node into those axes.
  `*NODE PRINT, GLOBAL=YES` prints U and RF in global axes [1]; the residual of the free DOFs is judged in the node axes.
- Deck: `*NODE`, `*ELEMENT, TYPE=S6` and one `*MATERIAL` + `*SHELL SECTION` (with `OFFSET` when o is not 0) per
  (material, thickness, density, offset) group, the frames, one `*BOUNDARY` in the model data (the prescribed values),
  one `*STEP` / `*STATIC, SOLVER=SPOOLES` per load case with `*CLOAD, OP=NEW` (DOF 1-6). Outputs: `*NODE PRINT` U, RF of
  the shell nodes (.dat, 7 significant digits); `*NODE FILE` U, RF and `*EL FILE` S of the expanded nodes (.frd, 6
  significant digits).
- The .frd element block gives the 15 expanded nodes of every element in the order [0:3] corners at -t/2, [3:6] corners
  at +t/2, [6:9] mid-sides at -t/2, [9:12] corners at the mid-surface, [12:15] mid-sides at +t/2 from the mid-surface
  (checked by trial; with o = 0.5 the top nodes are at the mesh, the mid-surface 0.5 t below it).
- Reaction moment of a held node = x x (RF - F) + the sum over its expanded nodes of a x RF_expanded - (-o t n) x F -
  M_applied, with a = (s t / 2 - o t) n, s = -1, 0, +1 for the bottom, mid and top node, and n the mean unit element
  normal at the node. The net force RF comes from the .dat, the expanded forces from the .frd. In the global balance a
  nodal force acts at x - o t n (o t = the mean over the elements at the node) and the nodal moments add directly.
- The CalculiX work folder is removed after the run (setting `keep_files` 1 keeps it). Setting `threads` (0 = default).
- Finding (CalculiX 2.23): at a node with a displacement held in the shell plane in inclined axes (`*TRANSFORM` or
  `*EQUATION`), CalculiX holds the two face nodes of the expanded element and leaves its mid-surface node free (seen in
  the .frd: u.m = 5.8e-5 mm at the mid node, 0 at the face nodes). Bending is not affected (the strip with inclined
  supports below: 4e-7). The membrane response near such a support is too soft: the in-plane tip deflection of the
  rotated strip with a tip force in its plane was +0.9 %, +2.4 %, +4.2 % with element sizes 5, 2.5, 1.25 mm (it does not
  converge). The analysis then writes a warning to `info["warnings"]`. In global axes the support holds all three
  expanded nodes.
- Not in this version: solids and shells in one model, bolts, welds, contact, temperature, orthotropic materials,
  prescribed displacements in local axes, membrane-exact inclined supports (see the finding), a moment balance below
  `MOMENT_TOL` (no higher precision source: a `*NODE PRINT` set cannot name the expanded nodes, CalculiX drops them with
  a warning because they do not exist when the input is read, and RM is "not applicable" for `*NODE PRINT`).

### Checks
- Equilibrium (limit `EQUILIBRIUM_TOL` 1e-6): the larger of (a) the residual RF - F of the free translations (in the
  node axes) and (b) the global force balance, both divided by sum |F| + sum |R| + (sum |M| + sum |M_R|) / t_mean (the
  nodal moments and reaction moments as couples over the mean thickness). Above the limit: error, no result.
- Global moment balance about the centroid of the nodes, divided by the sum of the moment magnitudes (limit `MOMENT_TOL`
  1e-4, set by the 6 digits of the .frd forces). Above the limit: error, no result. The values are in
  `info["balance"]`.
- Every part needs a thickness > 0 and a material with E > 0; a finite offset. A shell analysis needs at least one
  support and a load or a prescribed displacement.
- A roller needs a direction, and only a roller has one. A `shell_moment` with a component about the shell normal
  (drilling) is refused. A node held in two different axis systems that cannot be combined (see the internal procedure)
  is refused.
- A structural (tet10) feature in a shell analysis, or a shell feature in a solid analysis, is refused.

### Validation
`tests/test_shell.py` (CalculiX 2.23 build of FEA Studio, ccx tests are skipped without ccx):
- Cantilever strip L 200 x b 10 x t 2 mm, nu 0, E 210 000 MPa, tip edge force 10 N, element size 2.5 mm (1833 nodes).
  Reference: beam theory with shear, w = F L^3 / (3 E I) + F L / (kappa G A) = 19.0488 mm [2]. Measured: tip deflection
  -1.1e-5, end rotation -1e-6, bending stress at L/2 (150 MPa, top in tension) -0.46 %, no membrane stress, reaction
  Fz = 10 N, My = -F L (-2000 N mm), equilibrium 2.4e-7, moment balance 2.2e-7. Limit in the test: 1 %.
- Simply supported square plate a 100 mm, t 1 mm, nu 0.3, q 0.01 MPa, element size 5 mm, pinned edges. Reference [3,
  Table 8]: w_max = 0.00406 q a^4 / D, sigma_max = 0.2874 q a^2 / t^2 (6 beta, beta 0.0479). Measured: w +0.54 %, sigma
  +0.37 %. Half model with a symmetry support at x = a / 2: w +0.64 %, sigma +0.62 %. Equilibrium below 2e-8. Limit 2 %.
- Gravity on the plate: the sum of the reactions = the weight rho t A g to 1e-6; the mass rho t A to 1e-9.
- Offset: two strips L1 = L2 = 100 mm, b 10 mm, t1 2 mm and t2 4 mm in a row, both with the mesh on their common bottom
  face (o = -0.5), nu 0, clamped at x = 0, axial tip force F 100 N, element size 2 mm (2627 nodes). The force acts on the
  mid-surface of the thick strip, e = (t2 - t1) / 2 = 1 mm above the mid-surface of the thin strip, so the thin strip
  carries the constant moment F e (beam theory [2]): w_tip = kappa L1^2 / 2 + kappa L1 L2, kappa = F e / (E I1) =
  1.07143 mm. Measured: w +4e-7, stresses at L1 / 2 top 19.9999 MPa (F / A + F e / W = 20), bottom -10.0 MPa (-10), root
  moment My = -199.9995 N mm against -F t2 / 2 = -200 (the force line is z = 2 mm), moment balance 6.9e-7. Limits 1e-4
  and 1e-5.
- Inclined supports: the cantilever strip (element size 5 mm, 417 nodes) held at the root by a symmetry plane, a roller
  along the shell normal and a corner roller along the root edge, under a tip force 10 N and a pressure 0.005 MPa, once
  in global axes and once with the same mesh rotated by 30 degrees about z (5 nodes with `*TRANSFORM`). In the strip
  axes: U equal to 3.8e-7 of the largest displacement, reaction forces to 3e-6 N, reaction moments to 3.8e-4 N mm (of
  3000 N mm), surface-frame stresses to 3e-6 of the largest one two elements from the supports and to 4.7e-5 at the
  supports. Tip deflection against beam theory with shear [2]: -2e-5. On the unrotated plate sigma_11 with direction x =
  sigma_xx exactly. Limits 1e-6 for U and forces (7 digits of the .dat), 1e-5 for moments and stresses (6 digits of
  the .frd), 1e-4 at the supports.
- End moment and prescribed rotation: the cantilever strip (element size 2.5 mm) with an end moment M = 1000 N mm about
  y: tip deflection M L^2 / (2 E I) = 14.2857 mm and end rotation M L / (E I) = 0.142857 rad [2], measured -3e-7 and
  -1e-6, root reaction My = -999.9998 N mm, moment balance 1e-7. A prescribed end rotation 0.01 rad (translations free):
  w = theta L / 2 = 1 mm exact to the printed digits, reaction moments +-E I theta / L = +-70 N mm to 3e-7. A moment
  about the shell normal is refused. Limits 1e-4 and 1e-5.
- Refusals: solids with loose faces in one STEP (mesher), a `static` analysis on a shell mesh, a structural feature in
  a shell analysis, a part without thickness, a non-finite offset; an empty `shell_thickness` or `shell_offset` is not
  saved in the project file.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (shell element S6, expansion of shell elements into C3D15, *SHELL SECTION with the parameter OFFSET, *TRANSFORM, *BOUNDARY rotations of shell nodes, *CLOAD, *NODE PRINT with the parameter GLOBAL, *NODE FILE, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. S. P. Timoshenko, J. M. Gere: Mechanics of Materials. Van Nostrand Reinhold, 1972 (deflection of a cantilever; shear deflection; eccentric axial load). (not verified)
3. S. Timoshenko, S. Woinowsky-Krieger: Theory of Plates and Shells, 2nd edition. McGraw-Hill, New York, 1959 (chapter 5, simply supported rectangular plate under uniform load, Table 8).

## shell_modal

### Purpose
Natural frequencies and mode shapes of surface parts with a thickness (panels, brackets), with the participation
factors and the effective masses. It uses the same shell model as `shell_static`.

### Method
- The same geometry, mesh, S6 elements, offsets and supports as `shell_static` (see there). Loads are not used.
- CalculiX solves K phi = lambda M phi on the expanded C3D15 model (`*FREQUENCY`, the lowest `modes` modes) [1].
- Without a support the model is a free body: FEAB asks CalculiX for `modes` + 6 modes, and the modes with |lambda|
  below `RIGID_REL` (1e-6) times the largest |lambda| of the run are the rigid-body modes (frequency 0, `rigid` True).
- Results (`ModalResults`): frequencies [Hz], eigenvalues [(rad/s)^2], mass-normalized mode shapes (mid-surface
  translations of the shell nodes), participation factors and effective masses in x y z rx ry rz (rotations about the
  origin) and the total effective mass, all as CalculiX prints them in the .dat.

### Why this option
- CalculiX solves the shells (owner decision); the FEAB eigen driver works on the own tet10 matrices only.
- A separate type for the same reasons as `shell_static`: a shell model is not a tet10 model.
- The free body is solved by CalculiX without a shift: its eigenvalue table lists the six rigid-body modes (values about
  1e-3 against 2.8e6 for the first elastic mode of the test strip) and numbers the shapes and the participation rows in
  the same order, so no own shift and no other pairing is needed.

### Internal procedure
- Deck: the model data of `shell_static`, one `*STEP` / `*FREQUENCY, SOLVER=SPOOLES` with `modes` (+ 6 for a free
  body), outputs `*NODE PRINT` U (.dat, 7 significant digits) and `*NODE FILE` U.
- Readers: the eigenvalue table, the participation factor table, the effective modal mass table and the total effective
  mass row of the .dat. The total effective mass is the mass of the free DOFs (CalculiX).
- Settings: `modes` 10, `threads` 0, `keep_files` 0.
- Not in this version: prestress, the response analyses on a shell basis (refused: a basis must be a `modal` analysis).

### Checks
- Every material needs a density. Fewer elastic modes from CalculiX than requested is an error.
- The thickness and feature checks of `shell_static`.

### Validation
`tests/test_shell.py`:
- Cantilever strip L 200 x b 10 x t 2 mm, nu 0, clamped at x = 0: first frequency 41.7734 Hz against
  1.875104^2 / (2 pi L^2) sqrt(E I / (rho A)) = 41.7758 Hz [2] (-5.7e-5). Limit 1 %.
- Simply supported square plate a 100 mm, t 1 mm, nu 0.3: f_11 = (pi / 2) (2 / a^2) sqrt(D / (rho t)) = 491.71 Hz [3];
  measured -0.30 %; modes (1, 2) and (2, 1) at 2.5 f_11: -0.18 %. Effective mass of mode (1, 1) in z against 64 / pi^4 of
  the plate mass (from the mode sin(pi x / a) sin(pi y / a)): +0.04 %. Limits 2 % and 3 %.
- Free strip (the cantilever strip without a support, element size 2.5 mm): six rigid-body modes at 0 Hz, first
  elastic frequency 265.749 Hz against the free-free beam 4.730041^2 / (2 pi L^2) sqrt(E I / (rho A)) = 265.830 Hz [2]
  (-3.1e-4), total effective mass = rho L b t to rounding. Limits 1 % and 1e-5.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*FREQUENCY, shell element S6, participation factors and effective modal mass in the .dat). https://www.dhondt.de/ccx_2.23.pdf
2. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979 (reprint Krieger 2001) (cantilever beam, lambda_1 = 1.87510; free-free beam, lambda_1 = 4.73004).
3. A. W. Leissa: Vibration of Plates, NASA SP-160. NASA, Washington, 1969 (chapter 4, simply supported rectangular plate).


## shell_layup

### Purpose
Layered shells (the PCOMP of Nastran): CFRP face sheets, laminates, a satellite panel skin modelled ply by ply; the ply
stresses and the first-ply failure. Command `set_shell_layup(part, plies, reference)`: plies {material, thickness,
angle} from the bottom (opposite to the surface normal) to the top, the fibre angle about the normal from the
`reference` direction projected onto the part. The ply material is isotropic or orthotropic (E = E1 along the fibre,
E2, E3, nu = nu12, nu13, nu23, G12, G13, G23) with the ply strengths `ply_Xt`, `ply_Xc`, `ply_Yt`, `ply_Yc`, `ply_S`.

### Method
- Stiffness: CalculiX `*SHELL SECTION, COMPOSITE` (one line per ply: thickness, material, orientation); the material with
  `*ELASTIC, TYPE=ENGINEERING CONSTANTS`, one `*ORIENTATION` per ply (axis 1 = e1 turned by the angle about the normal,
  axis 2 in the plane). CalculiX expands every S6 into one C3D15 per ply.
- Ply results (`feab/kernel/laminate.py`, classical lamination theory): the in-plane strains of the bottom and top
  faces at the centroid of every element (tri6 gradient of the displacements of the expanded nodes of the first and the
  last ply, in the layup axes), linear through the thickness, the ply stresses Q T_eps eps(z) at the faces of every ply,
  the reserve factor R of the criterion (setting `failure_criterion`: tsai_wu, tsai_hill, max_stress) to the first-ply
  failure; FI = 1 / R. CLT: ABD = sum Qbar_k (z moments), Qbar = T_eps^T Q T_eps.

### Why this option
- CalculiX integrates the layers through the thickness itself (no smeared section), the same model the comparison
  needs. The ply stresses are taken from the strains, not from the nodal stresses of the expanded elements, which
  CalculiX extrapolates and averages across the plies.
- CLT is the standard of the first-ply failure analysis; the transverse shear stresses are not given (thin laminates).
- One kernel (`feab.kernel.laminate`) holds the laminate numerics for the shell analysis and its tests.

### Internal procedure
- `_shell.layup_info`: the part must be flat with one element normal (a curved part or flipped normals: refused); the
  thickness is the sum of the plies (it replaces `shell_thickness`), the areal mass sum rho_k t_k.
- `calculix.shell.layup_cards` writes the section; `calculix.shell._frd_elements` reads the expanded elements as
  (m, L, 15) (numbered after the shell elements, element by element, ply by ply), `faces` takes the bottom of the first
  and the top of the last ply.
- CalculiX 2.23 writes no forces of the expanded nodes of a composite element (measured: zero): the reaction moment of
  a single support comes from the global balance, of several supports it is not given (NaN), the moment balance is
  not checked (`moment_imbalance` None); the force balance is checked as for every shell.
- Results: info["laminate"] per case and part: the smallest R with its element, ply, face and ply stresses, and per
  ply the smallest R and the largest |sigma1|, |sigma2|, |tau12|.

### Checks
- No ply, a ply without thickness, an unknown material: `CommandError`; a curved part, flipped normals, a reference
  normal to the part, a ply material without E: `DiscretizationError`; an unknown criterion: `LaminateError`.

### Validation
- `tests/test_laminate.py::test_clt_closed_forms`: isotropic plies give A = Q t, B = 0, D = Q t^3 / 12 at any angle;
  Qbar(90) swaps the axes; a symmetric layup has B = 0, the B11 of [0/90] by hand; the strain rotation.
- `test_failure_criteria_by_hand`: max stress, Tsai-Hill and the Tsai-Wu quadratic by hand to 1e-12.
- `test_surface_strain_of_a_linear_field`: the tri6 strain of a linear displacement field exact.
- `test_cross_ply_strip_bends_with_the_laminate_stiffness`: [0/90/90/0] CFRP strip, tip load: w = F L^3 d11 / (3 b)
  within 3 %, sigma1 of the outer ply at the root within 10 %.
- `test_unsymmetric_strip_in_tension_follows_the_abd_inverse`: [0/90] held statically determinate under N: the
  mid-length strains of both faces = eps0 -+ t/2 kappa of ABD^-1 (eps_x 1e-4, eps_y 2e-3), the deflection kappa L^2 / 8
  to 1e-3 (the sign fixes the order of the plies), one C3D15 per ply.
- `test_layup_of_equal_isotropic_plies_equals_the_plain_shell`: two steel plies = the plain shell (deflection 3e-6,
  frequencies 1e-5).

### Sources
1. R. M. Jones: Mechanics of Composite Materials, 2nd edition. Taylor & Francis, 1999 (CLT, Tsai-Hill, Tsai-Wu).
2. S. W. Tsai, E. M. Wu: A general theory of strength for anisotropic materials. J. Compos. Mater. 5 (1971) 58-80.
3. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*SHELL SECTION, COMPOSITE; *ORIENTATION).


## mixed_model

### Purpose
Solids and shells in one model (a satellite: panels and brackets): `shell_static` and `shell_modal` take a mesh of
solid parts (tet10) and shell parts (faces without a solid) and solve it in CalculiX.

### Method
- Mesh (`feab/mesh/worker.py`, `fragment_mixed`): the volumes and the loose faces of the geometry are fragmented
  together, so a shell edge that lies on a solid face is imprinted into the face and the two share its nodes. The solids
  get tet10, the loose faces tri6; the shell parts follow the solid parts in `Mesh.part_names` and have no tet10
  (`tri_parts` = (shell part, -1)).
- Model (`_shell.build`): the shell elements are the faces of the shell parts (`_shell.shell_parts`); the faces of the
  solids only carry loads and supports (a pressure, a force, a support on a solid face). The solid elements keep their
  materials (`elasticity`, also orthotropic) and densities; `shell_acceleration` loads both (`ShellContext.nodal_mass`).
- A node of the solids alone has no rotation (C3D10): its rotational DOFs are never held, and a moment on it is refused.
- Deck (`calculix/shell.write_deck`): S6 elements 1 ... m, the solids C3D10 m + 1 ... with *SOLID SECTION per material
  group. At a shared node CalculiX ties the expanded shell (C3D15) to the solid elements.
- Results: the solid nodes take their stresses from the .frd (they keep their ids); top = bottom = the solid stress.

### Why this option
- Shared nodes are the simplest conforming joint and need no user input. The mesher fragments the geometry anyway for
  touching solids.
- One analysis type for shells with or without solids: the shell analyses already solve in CalculiX, a solid analysis
  (`static`, `modal`) stays the own tet10 kernel and refuses a mixed mesh with a clear message.

### Internal procedure
- The joint is a line: a shell edge on a solid face is a HINGE about that line (the solid nodes have no rotation). A
  model that relies on the joint for bending is a mechanism: the equilibrium check fails and the message says why; the
  modal analysis shows a zero frequency.
- CalculiX connects the expanded shell to the solid at the mid-surface node only: a local, mesh-dependent (weak,
  logarithmic) compliance of the joint. Measured on the axial plate below: the plate end moves 5.5 % (size 2.5) and
  9.7 % (size 1.25) more than F L / (E b t); the strain and stress away from the joint are exact.
- A rotation-stiff joint by *EQUATION (the rotations of the joint node = the least-squares rotation of the ring of solid
  nodes) was tried: CalculiX 2.23 does not apply equations on the rotations of a shell node (the model stays a
  mechanism), while a *BOUNDARY on them works (measured: the plate then bends as clamped, 0.2 % from beam theory). A
  bending joint therefore needs the shell held in rotation there or joined over an area.
- At a node shared by a shell and a solid CalculiX reports the force of the expanded shell as RF (measured): the
  residual check of the free DOFs leaves these nodes out; the global force and moment balance stay checks.

### Checks
- A static / modal (solid) analysis on a mixed mesh, a shell part without thickness, a moment on solid nodes:
  `DiscretizationError`. A mechanism: `EquilibriumError` with the hinge explanation.

### Validation
- `tests/test_shell_mixed.py`: a plate 20 x 30 x 2 standing on a block 20 x 20 x 10 (1000 x stiffer): the joint shares
  17 nodes (size 2.5); axial tip force: the membrane stress F / (b t) to 5e-3 and the strain away from the joint
  F / (E b t) to 1e-3, the reaction = F, the end displacement within 8 % of F L / (E b t) (joint compliance); gravity:
  the reaction = the weight of block and plate to 1e-6; modal: the hinge mode at zero frequency; a transverse tip force:
  the equilibrium error explains the hinge; a static solid analysis on the mixed mesh is refused.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (shell elements, expansion, connection to volume elements).


## mixed_model_beams

### Purpose
Beams in the mixed model (a satellite frame, rails and stiffeners on panels): the frame members of the project
(`set_frame`: nodes, sections, members) join `shell_static` and `shell_modal` with the setting `beams` 1 as CalculiX B32R
elements beside the shells and the solids (without it the frame stays out: it may serve the frame analyses only). Code: `feab/analyses/_beams.py`, `calculix/shell.beam_cards`.

### Method
- A frame node that lies on a node of the mesh (within 1e-6 x the model size) IS that node. On a shell node the joint is
  rigid in the rotations about the two axes in the shell plane (CalculiX ties the expanded beam and the expanded shell at
  the node, a knot) and a hinge about the shell normal: the three expanded shell nodes lie on the normal, so the knot has
  no stiffness about it (measured: a moment about the normal on a beam from one shell node is a mechanism; the equilibrium
  check stops it with this reason). A beam along a line of the shell (a stiffener) or on two or more shell nodes is not
  affected. On a solid node the joint is a ball joint (the solid nodes have no rotation). The other frame nodes are new
  nodes after the mesh nodes.
- A member that runs along shell nodes (a stiffener on a meshed line of a shell, straight or on its arc) takes those
  nodes as its element nodes in order (corner, mid-side, corner of the tri6 edges; an odd number from end to end), so
  stiffener and shell share every node. Otherwise the member gets `segments` quadratic elements (0 = ceil(L / max(mesh
  size, 2 x section depth)), at least 2; on an arc also at most 2 x `arc_angle` per element) on new nodes.
- Curved members (`through`): the element nodes, the middle ones too, lie on the circle start - through - end, so the
  B32R elements are curved. The member axes are per element along its chord (z = the arc normal for `arc_up` normal, the
  direction to the centre for radial, or `up`): one *ORIENTATION and *BEAM SECTION per element. The section forces are
  given in the axes of the tangent at each element end; s runs along the arc.
- Truss members (`kind` truss): one CalculiX SPRINGA (an axial spring k = E A / L between the end nodes, translations
  only, not expanded) and MASS elements of rho A L / 2 at the ends; any section (its area). A node of truss members alone
  has no rotation (as a solid node). N = k (u_end - u_start) . e, from the displacements.
- End releases: a released end is a new node at the frame node, tied to it in the three translations (*EQUATION): a
  spherical hinge, so a release is T, My and Mz together. Releasing T at both ends is refused (the member would spin).
- Sections: rect -> RECT (h along the section axis z = the CalculiX 1-direction, b along y), circle -> PIPE with the
  wall = the radius, tube -> PIPE, rhs -> BOX (the corner radii left out: A and I of the sharp box). The section axis z of
  FEAB (`up`, `roll`) is the 1-direction of CalculiX. I, U, L and T profiles are not B32R sections (see Why this option):
  in CalculiX they are refused, the own solver of the mixed model takes them.
- Material of a beam: E in every direction, nu = 0, the shear modulus G = E / (2 (1 + nu)) of the material, in the member
  axes (*ELASTIC, TYPE=ENGINEERING CONSTANTS with an *ORIENTATION). See the internal procedure.
- Loads and supports: `frame_support` (held components of a frame node; no springs) and `node_load` (force and moment at
  a frame node) act in the shell analyses; `shell_acceleration` loads the beams too (written as *DLOAD GRAV on their
  element sets, see below). A moment on a beam node that no shell shares is written in the member axes of the node
  (*TRANSFORM, see the internal procedure); such a node held only in some global directions (a roller) refuses a moment. The other shell features act on the mesh as before (a support on a selection holds a
  joined frame node with the mesh nodes).
- Results: the beam nodes follow the mesh nodes in U and in the reactions (the views cut the fields to the mesh nodes);
  `info["beams"]`: per member the section, the CalculiX section, the axes, the node ids from start to end (U of these
  rows), the joints and the mass. Section forces (`shell_static`): `ShellStaticResults.beam_forces[case][member]` =
  s (distance from the start node) and N Vy Vz T My Mz in the member axes at the start and the end of every element
  (FEAB sign: N tension, M_y = int z sigma dA, M_z = -int y sigma dA, as `frame_static`); the summary
  `info["beam_forces"]` gives per case and member the largest |value| of each and the end forces.

### Why this option
- CalculiX ties shells and beams in rotation only through its own expanded elements (B32R / S6 share the node, a knot).
  Measured: a *SPRING on a rotation of a shell node and an *EQUATION on it do not reach the shell (the node does not
  move), so FEAB's own beam (the FE bolt springs) cannot be joined rigidly to a shell.
- The U1 beam of CalculiX (a true 2-node beam with a general section A, I11, I12, I22, It: exact Euler-Bernoulli,
  measured) stops in a model with expanded elements ("first thickness ... is zero" in gen3delem), also with its elements
  first. A general section (I, U, L, T profiles) is therefore not in this version.
- RECT strands with offsets (an I or T as flanges and web on the same B32R nodes): bending right (T 60 x 4 + 56 x 4,
  cantilever: +1.7 % / +0.8 % with the shear), torsion about 100 x too stiff (measured: the strands stay tied at every
  node). No open profile in CalculiX for that reason.
- Shared nodes are the Nastran practice (CBAR / CBEAM on the grids of the plates), the comparison of the thesis.
- Truss = SPRINGA, not a T3D2: the truss elements of CalculiX are expanded like beams and a shared node would become a
  knot (the bar would carry moments). Measured on a shell node: the elongation F / k to 1e-7.
- A release as a tie of the translations: CalculiX takes no *EQUATION on a rotation of an expanded beam or shell
  (measured: a tie of rx carried no torque), so a partial release (My only, or My and Mz with T kept) cannot be made.

### Internal procedure
- Knot and Poisson: at a node shared with a shell CalculiX ties the cross-section of the expanded beam rigidly. A beam
  with nu > 0 is then held against its Poisson contraction: a stiffener sharing every node was 1.35 x too stiff in
  bending (= (1 - nu) / ((1 + nu) (1 - 2 nu)) at nu 0.3, measured). Beam theory has no lateral strain, so the beam
  material has nu = 0 and the true G in the member axes: the same stiffener then 0.05 % from beam theory, a free beam
  unchanged (an isotropic nu = 0 would make G = E / 2, 30 % too stiff in torsion and shear).
- Point loads: CalculiX spreads a force on a beam node over the expanded section, which deforms locally, more with
  shorter elements (measured on a free cantilever 50 mm, axial tip force: RECT 6 x 6 +5 % (2 elements) to +30 % (10
  elements) on the tip displacement, PIPE 12 x 1.5 +18 % to +470 % (an hourglass-like oscillation of the axial strain
  along the whole PIPE); the bending deflection is not affected). Hence the automatic element length of at least twice
  the section depth, and the acceleration of the beams as *DLOAD GRAV (axial self-weight exact to 1e-7; as nodal forces
  +25 % on the PIPE). FEAB keeps the consistent nodal forces rho A L (1/6, 2/3, 1/6) in its load vector for the
  reactions and the checks; the deck writes them as GRAV instead (a later step without acceleration gets
  `*DLOAD, OP=NEW`, a load of a step stays in CalculiX).
- Section accuracy (free cantilever 400 mm, own weight, against Euler-Bernoulli): RECT and BOX within 0.4 %, PIPE
  -0.5 % (thin wall) to -1 % (D 12, t 1.5), CIRC -2.3 % (so the circle is a PIPE with the wall = the radius: -0.7 %).
- Reaction moments of held beam nodes: from the forces of the expanded C3D20R nodes (frd type 4, assigned to the beam
  node of their element nearest along the axis), as for the shells. A joint node (beam on a mesh node) is left out of the
  residual check (CalculiX reports the force of one expanded element there, as at a shell-solid joint).
- Beam section forces: CalculiX writes them (*EL FILE, SECTION FORCES) only with OUTPUT=2D, which is a setting of the
  whole job and cannot go with the 3D output the shell results are read from (measured: "SECTION FORCES and OUTPUT=3D
  are mutually exclusive", also in a second step). FEAB makes them as CalculiX balances the expanded element: the deck
  prints the stresses of the beam elements at their integration points (`*EL PRINT, ELSET=EBALL`, S: in the member axes
  of the *ORIENTATION, measured), the .frd gives the 20 nodes of every expanded C3D20R (frd node order = the CalculiX
  order with nodes 13-16 and 17-20 swapped). The internal nodal forces f = sum B^T sigma w det J use the integration
  scheme of CalculiX 2.23 [3]: RECT = gauss3d13 (2 x 5 x 5: the 1D rule 0, +-1/sqrt 3, +-sqrt(6/7) with the weights
  28/45, 27/55, 98/495, the 8 Gauss points first), PIPE = 2 x 8 points on the circle of radius sqrt((1 + (r_i/r_o)^2) / 2)
  (natural units of the outer radius) with the weight pi/4 (1 - (r_i/r_o)^2) / 2, BOX = 2 x 16 points of beamintscheme
  (along the walls). The consistent body load of *DLOAD GRAV (sum N rho a w det J) is subtracted. The forces on the 8
  nodes of an end face, summed and taken about the beam node, are the end forces of the element; in the member axes
  (-) at the start face, (+) at the end face they are the section forces. The 7 digits of the .dat give equilibrium of
  every element to about 1e-6.
- SPRINGA in CalculiX: its force is evaluated on the deformed line also in a linear step (a second-order force along
  the bar at its ends: the RF of a truss node is no residual and no reaction in its free directions), and it is carried
  into the next step as a prestress (measured: the own weight after a case with 100 N in the bar deflected 5.5 % less).
  So a model with truss members runs one ccx job per load case, and the free directions of truss nodes are left out of
  the reactions and of the residual check.
- Torsion of the B32R sections (free cantilever, twist against T L / (G J) with the J of FEAB): PIPE 1.000 (tube and
  circle), RECT 0.85 (15 % too stiff: 6 x 4, 8 x 4, 6 x 6), BOX 0.79 - 0.81 (also the sharp corners against the J of the
  rounded rhs of FEAB, which has 8 - 15 % less A and I than the BOX).
- Moments on beam nodes: CalculiX applies a moment on a beam node that is not a knot through a mean-rotation MPC of the
  expanded section about the axis of each component (gen3dforc [3]). About a global axis that is no axis of the section
  the moment comes out wrong (measured on a free cantilever along (1, 1, 0), section forces against statics: 1000 N mm
  about x acted as (1000, 333, 0) on a PIPE, (1000, 153, 0) on a RECT, (1000, 111, 0) on a BOX; along a global axis
  exact). FEAB therefore gives a node with a moment the member axes as its local axes (*TRANSFORM): each component is
  then about an axis of the section (exact, measured 1.5e-5).

### Checks
- Refused (`DiscretizationError`): a beam section other than rect / circle / tube / rhs, an override of the section
  values, a release other than T My Mz, T released at both ends, a release of a truss member, a member along an even
  number of shell nodes (ends at a mid-side node), a frame feature without the setting `beams` 1 or without frame members, an unknown frame node, a spring in
  `frame_support`, a moment on a free beam node that is held only in some global directions.
- Nastran export (module feab-nastran): CBAR pairs per B32R element with PBAR of the FEAB section values, CROD for truss
  members, MPC ties for released ends (modules/feab-nastran/docs).
- Equilibrium error with the reason "turns freely about the shell normal": a beam on one shell node loaded about the
  normal (see the method).

### Validation
`tests/test_shell_beams.py` (E 210 000 MPa, nu 0.3, steel):
- Stiffener: strip 100 x 10 x 1 of two faces and a bar 4 x 8 along the meshed line y = 5 (40 elements on the shell
  nodes), clamped, tip force 10 N: deflection against Timoshenko with I = bar + plate strip -0.06 %; reactions F and
  F L to 1e-6 / 1e-5; weight of bar and plate to 1e-6; equilibrium 6e-11.
- The same strip, modal: in-plane bending (bar h b^3 / 12 + plate t w^3 / 12) -0.39 %, out-of-plane -0.42 % from
  Euler-Bernoulli with the mass of bar and plate.
- Beam from a shell node: strip 50 x 10 x 2 clamped, a tube 12 x 1.5 from the middle of its free edge, 10 elements:
  EI from the cubic term of the deflection on s <= 30 mm (the joint rotation and the shear are in the lower terms)
  -1.0 %; elongation under its own weight along the axis rho a L^2 / (2 E) 4e-6; weight of strip and tube 6e-7;
  equilibrium 4e-8.
- Section forces of the arm (the tube as a cantilever, 10 elements): tip force: Vz = F and My = F (L - s) to 3e-7;
  own weight along the axis: N = rho A a (L - s) to 1e-6; tip torque and tip moment about y: T and My to 1e-6; the end of
  one element equals the start of the next to 1e-6; RECT 4 x 8 and BOX 12 x 8 x 1: N, Vz, My of a tip force to 1e-6.
- A moment (1000, 0, 0) on the free end of a tube along (1, 1, 0) in the plane of the strip: T and My = the moment in the
  member axes to 1.5e-5, the reaction moment to 5e-5 (without the member axes CalculiX made it (1000, 333, 0)).
- A moment about the shell normal on the beam from one shell node: the equilibrium error with the reason.
- Truss member (tube 12 x 1.5 from the strip node, the far end held across): elongation F L / (E A) beyond the joint to
  1e-7, N = F to 1e-6; gravity: the reactions of the root and of the far end = the weight (7e-6: the second-order SPRINGA
  force), the far end takes half of the bar; modal: the mass with the bar.
- Released start (T My Mz) of the arm J - M - T, T pinned: My = 0 at the hinge, -F L / 4 at M to 1e-4 (simply supported),
  the reaction F / 2.
- Quarter circle R 40 (tube 8 x 1) from the strip node (clamped by a frame support), tip force: the section forces at
  every element end = the statics of the tip force to 2e-6; the tip displacement = the own frame of FEAB (chords of
  0.5 deg) to 1.0 %.
- Refusals: an I section, a release of My only, T released at both ends, a release of a truss member, an override, a
  stiffener ending at a mid-side node, a frame feature without a frame, an unknown frame node.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (B32R, *BEAM SECTION RECT / PIPE / BOX, *ORIENTATION,
   *ELASTIC TYPE=ENGINEERING CONSTANTS, knots of expanded elements, *DLOAD GRAV, *USER ELEMENT U1). https://www.dhondt.de/ccx_2.23.pdf
2. S. P. Timoshenko, J. M. Gere: Mechanics of Materials. Van Nostrand Reinhold, 1972 (cantilever deflection with shear;
   natural frequencies of a cantilever).
3. CalculiX 2.23 source code, G. Dhondt (GPL): src/gauss.f (gauss3d13, weight3d13), src/beamintscheme.f (PIPE, BOX),
   src/e_c3d.f (the integration of the expanded beam), src/gen3dforc.f (moments on beam nodes: knot or mean rotation).
   https://github.com/Dhondtguido/CalculiX

## shell_heat

### Purpose
Heat conduction in thin parts (`heat`, `transient_heat`) on the tri6 mesh of the surface parts, alone or with solids.

### Method
- One temperature through the thickness: K_ij = integral of k t grad N_i . grad N_j dA, capacity rho cp t N_i N_j. A layup
  gives the sum over the plies: along the fibre k, across it k2, turned by the ply angle.
- A shell and a solid that share nodes share their temperatures (the heat crosses the joint without a resistance).
- Two sides: `convection` and `radiation` have the field `side` (top = the side of the element normal, bottom, both),
  `cavity_radiation` and `solar_load` the list `sides`. Each side is a face of its own with the same nodes.
- The temperatures go to `shell_static` with `temperature_field`: the free strain alpha dT of every ply, uniform through
  its thickness, gives the thermal N and M (M of an offset or an unsymmetric layup).

### Why this option
A metal panel of 2 mm has Bi = h t / k below 0.001: the difference over the thickness is negligible. For a sandwich or
an insulation, where the two sides differ, use solids or two shells with `contact_conductance`.

### Internal procedure
`feab.kernel.heat.ShellHeat` makes the blocks; the assembly adds them to those of the tet10. The thermal forces of the
statics: `feab.kernel.shell.thermal_load`; the stresses take the free strain off (`_mixed._shell_stresses`).

### Checks
- A shell part without a thickness: refused. A temperature table of k or cp on a shell part: refused.
- In `shell_static` a temperature needs the own solver (`solver` feab), a non-zero alpha and no frame members.
- The heat balance as for solids ([kernel: equilibrium_checks](kernel.md#equilibrium_checks)).

### Validation
`tests/test_shell_heat.py`: a fin with convection on both sides against cosh; a skin on a block; the transient of a strip
against the same thin solid; a layup along and across the fibre; a radiation shield between two plates.
`tests/test_shell_thermal_stress.py`: hindered expansion -E alpha dT / (1 - nu), free expansion without stress, the
bimetal strip of Timoshenko, a skin on a solid.

### Sources
1. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6th edition. Wiley, 2007 (fins, radiation shields). (not verified)
2. S. P. Timoshenko: Analysis of bi-metal thermostats. J. Opt. Soc. Am. 11 (1925) 233-255. (not verified)

## shell_response

### Purpose
`harmonic`, `random_vibration` and `response_spectrum` of a shell or mixed model: the link `basis` points to a
`shell_modal` analysis of the own solver.

### Method
The equations are those of [analyses: harmonic](analyses.md#harmonic), [random_vibration](analyses.md#random_vibration) and
[response_spectrum](analyses.md#response_spectrum), with 6 DOFs per node: K and M of `mixed_model_own` (lumped shell mass),
the mode shapes with their rotations and the static correction of the truncated modes. The stresses are made at the top and
the bottom surface; the result keeps the larger von Mises value of the two at every node (random: the surface with the
larger RMS, with all its spectral moments).

### Why this option
The same superposition code serves solids and shells; only the unknowns and the stress recovery differ. The CalculiX modes
have no rotations of the nodes, so they cannot be the basis.

### Internal procedure
- `_response.build`: the settings `solver`, `joint`, `beams` and `material_temperature` come from the basis, the supports too.
- `_shell_space.ShellSpace`: K and M of the free DOFs in the node axes, the fields and the stresses of its vectors.
- Loads: `sine_base`, `random_base`, `shock_base`; in `harmonic` also the shell loads.
- A probe takes the nearest point of the shell; its stress is that of the TOP surface.

### Checks
- A basis of CalculiX, other supports than the basis, a load for solids: refused.
- `transient`, `buckling` and the nonlinear types do not take shells.

### Validation
`tests/test_shell_response.py`: modal = direct; 0.01 Hz = `shell_static`; a cantilever strip at resonance, under white noise
(Miles) and under a shock spectrum: the displacement within 1.2 % of the first mode of the beam.
`tests/test_shell_e2e.py`: sunlight, infrared, thermal stress and random vibration of one STEP model; a plate on a block
with a rigid joint and an inclined support, modal = direct within 1 %.

### Sources
See [analyses: harmonic](analyses.md#harmonic).

## mixed_model_own

### Purpose
The mixed model (shells, solids, frame members) solved by FEAB itself: setting `solver` feab of `shell_static` /
`shell_modal`. It takes what CalculiX cannot: I, U, L, T and any other frame section (also overrides), any end release,
a rotation-stiff joint of shells and beams to solids (setting `joint` rigid), a beam joined to one shell node without a
hinge about the normal. Code: `feab/analyses/_mixed.py`, the element `feab/kernel/shell.py`.

### Method
- One system of 6 DOFs per node (mesh nodes and the new nodes of the members). The DiscreteModel is the one of the
  CalculiX path (`_shell.build`: supports, loads, local node axes, layups, offsets); `_beams.build(own=True)` makes the
  members: the same chains (joints, stiffeners on shell nodes, arcs), any section, the member axes in the principal axes
  of the section, releases kept in the member (no tie nodes).
- Shells: the own tri6 element (`feab.kernel.shell`): the membrane of the six-node triangle on the plane of the element
  corners, DKT bending of its four flat facets, the drilling rotation tied to the membrane rotation by a penalty (gamma =
  G, Hughes and Brezzi; a share of 1e-4 at every facet corner removes two zero-energy patterns of regular meshes); section [A B; B D] about the mesh surface (plain: t C, t^3 / 12 C; layup: CLT; the offset by the
  shift of A B D); lumped mass.
- Solids: the tet10 of the FEAB kernel (stiffness and consistent mass) on the translations of their nodes.
- Members: every quadratic chain element = two exact Timoshenko elements (end - middle, middle - end) of the frame kernel
  with the FEAB section values; releases by static condensation (any set); truss members: both ends hinged, no torsion;
  consistent mass; the acceleration of the members as element loads (equivalent nodal forces and moments; the nodal share
  the features wrote is taken back), so the nodal solution of the frame part is exact.
- Node axes: the DOFs of a node held in local axes are turned into them (u = T u'); a node without rotation stiffness
  (of solids or trusses alone) has its rotations held at zero.
- Joint `hinge` (default): a node of a shell or a beam that is also a solid node shares the translations only (as in
  CalculiX). Joint `rigid`: its three rotations follow the solid there, theta = 1/2 curl u = the mean over the tet10 at
  the node of their shape-function gradients at it; one constraint per rotation, eliminated (slave DOFs); a rigid motion of
  the solid gives theta exactly, so the constraint adds no load. A node with a held rotation keeps its support.
- Solution: the reduced K (node axes, held DOFs at their values, slaves) by the factorization of the kernel; a mechanism is
  an EquilibriumError naming the hinge. Reactions = K u - F at the held DOFs (node axes back to global), per support
  [F, M about the origin]; checks: the residual of the free DOFs and the force and moment balance.
- Results as the CalculiX path: U; the rotations about the in-plane axes at shell nodes (full rotation at beam nodes);
  stresses at +t/2, mid and -t/2 of the shells (global axes, mean of the facet corners at the node; a layup with its top
  and bottom ply), the tet10 stresses at the nodes of the solids alone; section forces of the members at the ends of their
  elements (the element loads taken off; FEAB signs); ply stresses and first-ply failure of layups from the element
  strains. Modal: frequencies, mass-normalized shapes, participation and effective masses of the free DOFs (the eigen
  driver of the kernel, `_eigen.modal_modes`).

### Why this option
- CalculiX ties nothing to a shell rotation (no equation, no spring: measured), so neither a rotation-stiff shell-solid
  joint nor a partial release nor an open section (U1 does not run with shells) can be made there. The own system has all
  DOFs explicit.
- Membrane on the corner plane + DKT facets, after three variants measured on the Scordelis-Lo roof and the strip bent in
  its plane: a membrane on the curved tri6 locks (roof 0.25 / 0.51 / 0.79), Allman's facet membrane is 2 - 4 % stiff in
  in-plane bending; the chosen one: roof 1.031 / 1.001 / 0.995, strip 0.981 / 0.994 / 0.997.
- DKT: thin shells (no transverse shear); the satellite panels and sheet parts are thin. Lumped mass: positive, simple,
  the bending frequencies within 0.1 % of CalculiX.
- The curl of the solid: the rotation of the material at the joint, the usual shell-to-solid coupling; exact for rigid
  motions.

### Internal procedure
- Assembly (`_mixed.system`): the shell elements (36 x 36 per tri6, `shell.element_K`) and the members (12 x 12 per frame
  element, `frame.beam_k`, condensed by `frame.condensation`, to global by `frame.to_global`) as COO into a 6n matrix; the
  tet10 matrix of `assembly.assemble` (3 DOFs per node, upper CSR) made symmetric and put on the translations.
- Reduction (`_mixed.reduction`): Q = the block-diagonal node axes; the DOFs without stiffness (rotations of solid or truss
  nodes) are held; with joint rigid the rows theta = 1/2 curl u in global DOFs, turned into the node axes, give the slave
  rotations; u' = T u_r + u_p (u_p: the held values and their slave part); K_r = T^T Q^T K Q T, F_r = T^T Q^T (F - K u_p).
- K_r and M_r share one upper CSR pattern for the eigen driver (`_common_pattern`).
- Stresses of a facet corner: eps(z) = eps0 + z kappa at z = z_m + t/2, z_m, z_m - t/2 with C (plain) or the top / bottom
  ply Qbar (layup), as a tensor in the element axes turned to global.

### Checks
- A mechanism (a line joint with `joint` hinge under a moment about it, a member free to turn): EquilibriumError.
- `joint` rigid with `solver` calculix: refused (CalculiX takes no equation on a shell rotation).
- A free DOF without mass in `shell_modal`: refused.

### Validation
`tests/test_shell_own.py`:
- Element: DKT constant curvature exact; 6 rigid modes (a lone element has 2 more of the drilling rotations alone);
  constant membrane strain exact; square plate under uniform load 16 x 16: simply supported 0.9994, clamped 1.002 of
  Kirchhoff; strip in plane 20 x 2: 0.9965 of Timoshenko; Scordelis-Lo 8 x 8: 1.0008 of 0.3024.
- Cylindrical panel R 50, 60 deg, t 1, clamped along an edge, pressure and gravity: the largest |U| 0.3 % from CalculiX,
  the reaction forces 1e-5, the first four elastic modes of the free panel within 3 %; a [0 / 90 / 0] CFRP strip (bending
  and axial) within 3 %; a strip with its mesh on the bottom face (offset -0.5) under an axial force: 1 %, the reaction
  moment of the offset 1e-4 (the own solver applies a nodal force on the mid-surface as CalculiX: the moment
  -offset t n x F is added).
- Plate 20 x 30 x 2 on a stiff block (joint rigid): transverse tip force 1.0002 of F L^3 / 3 E I, axial 1.0001 of
  F L / E A, the first frequency -0.16 % from the cantilever; joint hinge: the mechanism error, a rigid first mode.
- Members J - M - T with My released at M, I / L (principal axes) / UPE 80, node force and moment and gravity: the
  displacements and end forces = frame_static to 1e-14.
- Truss member: elongation and N exact (1e-15), half the weight at each end.
- Against CalculiX on the same mesh: cantilever strip t 1 out of plane 0.17 % (S6 has transverse shear), in plane 1e-5,
  the first frequency 0.1 %, modes 2 - 4 within 3 %; the stiffened strip: Timoshenko + 0.01 % (CalculiX -0.06 %).

### Sources
1. J.-L. Batoz, K.-J. Bathe, L.-W. Ho: A study of three-node triangular plate bending elements. IJNME 15 (1980) 1771-1812.
2. T. J. R. Hughes, F. Brezzi: On drilling degrees of freedom. CMAME 72 (1989) 105-121.
3. A. C. Scordelis, K. S. Lo: Computer analysis of cylindrical shells. ACI Journal 61 (1964); R. H. MacNeal, R. L. Harder:
   A proposed standard set of problems to test finite element accuracy. FEAD 1 (1985) 3-20 (the roof, 0.3024).
