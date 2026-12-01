# Shells

Thin-walled parts (satellite panels, sheet metal brackets) as surface parts with a thickness, alone or with solids
(`mixed_model`), solved by CalculiX with
S6 shell elements. Code: `feab/analyses/_shell.py`, `shell_static.py`, `shell_modal.py`, the deck and readers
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
  CalculiX cannot hold it alone [1].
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
- The owner decided that CalculiX solves the shells. FEAB has no own shell element.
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
