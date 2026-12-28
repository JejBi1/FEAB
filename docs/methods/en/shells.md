# Shells

Thin-walled parts (satellite panels, sheet metal brackets) as surface parts with a thickness, alone, with solids or with beams.

| Task | Use | Entry |
|---|---|---|
| displacements, stresses, reactions | analysis `shell_static` | [shell_static](#shell_static) |
| natural frequencies, effective masses | analysis `shell_modal` | [shell_modal](#shell_modal) |
| laminates, ply stresses, first-ply failure | command `set_shell_layup` | [shell_layup](#shell_layup) |
| solids and shells in one model | the same two analyses on a mixed mesh | [mixed_model](#mixed_model) |
| stiffeners, rails, a frame beside the shells | setting `beams` 1 | [mixed_model_beams](#mixed_model_beams) |
| temperatures and thermal stress | `heat`, `transient_heat`, then `shell_static` | [shell_heat](#shell_heat) |
| sine, random and shock vibration | `harmonic`, `random_vibration`, `response_spectrum` | [shell_response](#shell_response) |

Two solvers take the same mesh, supports and loads (`feab/analyses/_shell.py`, `feab_plugins/shell.py`):

| | `solver` feab (default) | `solver` calculix |
|---|---|---|
| Solver | own, `feab/analyses/_mixed.py`: [mixed_model_own](#mixed_model_own) | CalculiX, `feab/backends/calculix/shell.py` |
| Elements | own tri6 shell, tet10, Timoshenko beam | S6, C3D10, B32R |
| Use it for | all thin walls | an independent comparison, thick walls |
| Transverse shear of the wall | no | yes |
| Supports in inclined axes | exact | membrane response near them too soft |
| Temperatures, load combinations | yes | refused |
| Joint of a shell edge to a solid | hinge or rigid (setting `joint`) | hinge |
| Beam sections; end releases | any; any | rect, circle, tube, rhs; T, My and Mz together |
| Modal basis of the response analyses | yes | no |

For a comparison copy the analysis (`duplicate_analysis`) and change `solver`: the command `cross_check` takes only `static` and
`modal`.

## shell_static

### Purpose
Linear statics of surface parts with a thickness. Use it when the wall is thin: t is much smaller than the other sizes, and a
tet10 mesh would need very many elements through the thickness. It gives displacements, rotations, the stresses on the top,
mid and bottom surfaces, and the support reactions with their moments.

### Method
Geometry: the faces of the STEP file that are not faces of a solid. The command `set_shell_thickness(part, thickness, offset)`
gives a part its thickness t and offset o. The mid-surface is at x - o t n, n = the normal of the surface:

| `offset` | The mesh is |
|---|---|
| 0 (default) | the mid-surface |
| 0.5 | the top face (the side of n) |
| -0.5 | the bottom face |

Mesh: Gmsh makes tri6 elements. It fragments the surfaces together first, so surfaces that touch along an edge share the nodes of
that edge. A node has 6 DOFs: ux uy uz and the rotations rx ry rz.

| Support | Holds |
|---|---|
| `shell_support` `fixed` | all 6 DOFs |
| `shell_support` `pinned` | ux uy uz |
| `shell_support` `symmetry` | the displacement normal to the plane of the selection and the rotations about the two axes in that plane |
| `shell_support` `roller` | the displacement along `direction` |
| `shell_displacement` | the given components ux uy uz rx ry rz (global axes) at their values, in every load case; an empty one is free |

- A plane normal or a direction that is not along a global axis is held in local node axes.
- The rotation about the shell normal (drilling) is held only when all three rotations of the node are held.
- Two held rotations whose plane contains the normal n (within 0.1) become one: the rotation about n x w, w = the free rotation
  axis. Example: `symmetry` z = const across a roof edge holds only the rotation about the tangent of the edge.

| Load | Meaning |
|---|---|
| `shell_force` | Total force spread uniformly over the faces of a selection (by area). When no face satisfies the selection: along its element edges (by length). |
| `shell_moment` | Total moment spread along the element edges of a selection by length. |
| `shell_pressure` | Uniform pressure, positive against the surface normal. |
| `shell_acceleration` | rho t a over the surface, default gravity (0, 0, -9810) mm/s^2. |
| `uniform_temperature`, `temperature_expression`, `temperature_field` | See [shell_heat](#shell_heat). |

The loads are consistent nodal forces and moments (edges: 3-point Gauss on the quadratic edge). A nodal force acts on the
mid-surface. Load combinations (`add_combination`) are superposed as further cases ([combinations](results.md#combinations)).

Results:

| | `solver` feab | `solver` calculix |
|---|---|---|
| U | of the mesh node | of the mid-surface point of the node |
| Rotation (no part about the normal) | the nodal rotation | n x (u_top - u_bottom) / t |
| Stresses in global axes | mean of the facet corners at the node | mean of the elements at the node |
| Reaction [Fx Fy Fz Mx My Mz], moments about the origin | K u - F | from the nodal forces of CalculiX |

- Top = +t/2 from the mid-surface on the side of the element normal (x1 - x0) x (x2 - x0), bottom = -t/2, mid = the
  mid-surface: (top + bottom) / 2 in a plain wall. The von Mises stress is the larger one of top and bottom.
- `ShellStaticResults.surface_stress(direction)` gives sigma_11, sigma_22, sigma_12 on the three surfaces in a surface frame.
  e1 = the direction projected onto the tangent plane of the node, e2 = n x e1.

### Why this option
- The own solver is the default: it needs no other program and it takes joints, sections, releases and temperatures that CalculiX
  cannot take. CalculiX gives an independent check and the transverse shear of thick walls.
- Quadratic triangles use the same second-order meshing as the solids. S6 bends without the shear locking of the linear S3.
- Shells are types of their own, not an option of `static` and `modal`: those have 3 DOFs per node, a shell has 6.
- Supports and line loads take nodes: an edge of a shell is not a face, so a selection of faces cannot hold it.
- With an offset the mesh stays the CAD face (the face where a stiffener is bonded). No geometry operation moves it.
- The surface frame projects one direction, so one rule works on flat and curved surfaces. On a plate in the xy plane
  direction x gives sigma_11 = sigma_xx.

### Internal procedure
- Parts: one part per surface name of the STEP file (the STEP product name); an unnamed surface t gets `Part<t>`.
- Selections: `faces` and `parts` restrict the candidate faces. Supports and line loads test every node of them against the
  rules (`plane`: distance <= tol, `box`), so a plane through an edge picks the edge. `edges` and points pick the nodes of the
  geometry curves. A pressure and a force over an area take the faces whose six nodes all satisfy the rules.
- Local node axes: x' = the plane normal or the roller direction m, y' = the node normal made normal to m, z' = x' x y'.
  `symmetry` holds x', the rotation about z' and the rotation about y' (free when y' is the shell normal).
- A node has one set of axes. A second support in other axes is accepted when its DOFs do not depend on the axes (of the
  translations and of the rotations none or all three, value 0). It is also accepted when each of its DOFs lies along an axis of
  the present set.

| Setting | Default | Meaning |
|---|---|---|
| `solver` | `feab` | `feab` or `calculix` |
| `joint` | `hinge` | joint to solids: `hinge` or `rigid` (own solver only), see [mixed_model](#mixed_model) |
| `beams` | 0 | 1 = the frame members join, see [mixed_model_beams](#mixed_model_beams) |
| `failure_criterion` | `tsai_wu` | for layups: `tsai_wu`, `tsai_hill`, `max_stress` |
| `material_temperature` | empty | E, nu of all parts at this temperature [degC], without thermal strain ([temperature_dependent_material](kernel.md#temperature_dependent_material)); plies and frame members keep their constants (warning) |
| `equilibrium_tol` | 1e-6 | largest imbalance |
| `threads`, `keep_files` | 0, 0 | CalculiX only: CPU threads (0 = half of the cores); 1 keeps the work folder |

What to know about `solver` calculix (measured with CalculiX 2.23):
- CalculiX expands every S6 into a C3D15 wedge of thickness t about the mid-surface and solves the 3D model [1]. The offset is
  the OFFSET of `*SHELL SECTION`. A nodal force is spread over the expanded nodes through the thickness.
- The loads are `*CLOAD`, not `*DLOAD`: FEAB and CalculiX see the same load vector. Every load case is one `*STATIC` step.
- Local node axes are `*TRANSFORM`: CalculiX reads every `*BOUNDARY` and `*CLOAD` of the node in them [1], so FEAB turns the
  loads. `*EQUATION` is no alternative: a symmetry plane also holds rotations, and an equation on the rotations of a shell
  node has no effect (found by trial).
- **A displacement held in the shell plane in inclined axes makes the membrane response near the support too soft.** The
  support holds the two face nodes of the expanded element, but its mid-surface node stays free (5.8e-5 mm there, 0 at the
  face nodes). In global axes all three nodes are held. A strip under a tip force in its plane deflected +0.9 %, +2.4 %,
  +4.2 % too far with elements of 5, 2.5, 1.25 mm: it does not converge. Bending is not affected (4e-7). The result has a warning
  (`info["warnings"]`).
- CalculiX cannot hold the drilling rotation alone [1]. A held pair of rotations with the normal in its plane made the
  Scordelis-Lo roof 8-11 times too stiff: 11.1 mm instead of 91.6 mm. With the rule of the method it gives 91.9 mm, the own solver
  91.6 mm.
- U and RF come from the .dat (7 significant digits), stresses and forces of the expanded nodes from the .frd (6 digits).
- Reaction moment of a held node, with the sum over its expanded nodes at a = (s t / 2 - o t) n, s = -1, 0, +1 (bottom, mid, top):

```
M = x x (RF - F) + sum a x RF_expanded - (-o t n) x F - M_applied      n = mean unit normal of the elements at the node
```

- The moment balance cannot be checked below 1e-4: `*NODE PRINT` cannot name the expanded nodes, because they do not exist
  when the input is read, and it does not give RM.

Not in this version: bolts, welds, contact, point masses and remote loads, orthotropic materials outside a layup, prescribed
displacements in local axes; with `solver` calculix also temperatures, load combinations and membrane-exact inclined supports.

### Checks
Above a limit: error, no result. The values are in `info["balance"]`.

| | `solver` feab | `solver` calculix |
|---|---|---|
| Free DOFs and global forces, limit `equilibrium_tol` | the larger of the residual and the force balance, divided by the sums of the loads and the reactions | the larger of the residual RF - F of the free translations (node axes) and the force balance, divided by sum \|F\| + sum \|R\| + (sum \|M\| + sum \|M_R\|) / t_mean |
| Global moments | reported only | about the centroid of the nodes, divided by the sum of the moment magnitudes; limit 1e-4 (the .frd has 6 digits) |

FEAB refuses:
- a part without a thickness > 0 or a material with E > 0, an offset that is not finite;
- no support; no load, temperature or prescribed displacement;
- a roller without a direction, a direction without a roller;
- a `shell_moment` with a component about the shell normal;
- a node held in two sets of axes that cannot be combined;
- a feature for solids in a shell analysis, a solid analysis on a shell mesh, and the reverse of both.

### Validation
Closed forms, `tests/test_shell.py` (skipped without ccx), with the own solver. The deviations below were measured with CalculiX
2.23. Strip: L 200 x b 10 x t 2 mm, nu 0, E 210 000 MPa.

| Case | Deviation | Limit |
|---|---|---|
| Strip as a cantilever, tip force 10 N, element 2.5 mm (1833 nodes) [2] | tip -1.1e-5; end rotation -1e-6; bending stress at L/2 (150 MPa, top in tension) -0.46 %; no membrane stress; Fz 10 N, My -2000 N mm; equilibrium 2.4e-7; moments 2.2e-7 | 1 % |
| Simply supported square plate a 100, t 1 mm, nu 0.3, q 0.01 MPa, element 5 mm [3, Table 8] | w +0.54 %; sigma +0.37 %; equilibrium below 2e-8 | 2 % |
| Its half with `symmetry` at x = a / 2 | w +0.64 %; sigma +0.62 % | 2 % |
| Gravity on the plate | reactions = rho t A g; mass = rho t A | 1e-6; 1e-9 |
| Offset: strips t1 2, t2 4 mm in a row, axial tip force 100 N, element 2 mm (2627 nodes) [2] | w +4e-7; top 19.9999, bottom -10.0 MPa; My -199.9995 N mm; moments 6.9e-7 | 1e-4; My 1e-5 |
| Strip with an end moment M 1000 N mm about y, element 2.5 mm [2] | tip (14.2857 mm) -3e-7; end rotation (0.142857 rad) -1e-6, own solver 9e-4; My -999.9998 N mm; moments 1e-7 | 1e-4; rotation 2e-3; My 1e-5 |
| Strip with an end rotation theta 0.01 rad [2] | w = theta L / 2 = 1 mm exact; moments +-E I theta / L = +-70 N mm to 3e-7 | 1e-4; 1e-5 |

```
cantilever   w = F L^3 / (3 E I) + F L / (kappa G A) = 19.0488 mm
plate        w = 0.00406 q a^4 / D       sigma = 0.2874 q a^2 / t^2  (6 beta, beta 0.0479)
offset       w = k L1^2 / 2 + k L1 L2 = 1.07143 mm      k = F e / (E I1)      e = (t2 - t1) / 2 = 1 mm
             stress at L1 / 2 = F / A +- F e / W = 20, -10 MPa      My = -F t2 / 2 = -200 N mm
end moment   w = M L^2 / (2 E I)         rotation = M L / (E I)
```

In the offset case both strips (L1 = L2 = 100, b 10 mm, nu 0) have the mesh on their common bottom face (o = -0.5). The force
acts on the mid-surface of the thick strip, e above that of the thin one.

Inclined supports: the strip (element 5 mm, 417 nodes) is held at the root by a symmetry plane, a roller along the shell
normal and a corner roller. It carries a tip force of 10 N and a pressure of 0.005 MPa, once in global axes and once turned by
30 degrees about z (5 nodes in local axes). In the axes of the strip:

| Quantity | Difference | Limit |
|---|---|---|
| U | 3.8e-7 of the largest displacement | 1e-6 |
| Reaction forces; moments | 3e-6 N; 3.8e-4 N mm of 3000 | 1e-6; 1e-5 |
| Surface-frame stresses two elements from the supports; at them | 3e-6; 4.7e-5 of the largest | 1e-5; 1e-4 |
| Tip deflection against beam theory with shear [2] | -2e-5 | 1 % |

- A load combination = the case of the combined loads to 1e-8 (`tests/test_shell_own.py`): both faces, plies, members, reactions.
- The own solver against CalculiX and closed forms: [mixed_model_own](#mixed_model_own). The Scordelis-Lo roof:
  [verification](../../verification/en.md#scordelis-lo-roof).

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (shell element S6, expansion of shell elements into C3D15, *SHELL SECTION with the parameter OFFSET, *TRANSFORM, *BOUNDARY rotations of shell nodes, *CLOAD, *NODE PRINT with the parameter GLOBAL, *NODE FILE, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. S. P. Timoshenko, J. M. Gere: Mechanics of Materials. Van Nostrand Reinhold, 1972 (deflection of a cantilever; shear deflection; eccentric axial load). (not verified)
3. S. Timoshenko, S. Woinowsky-Krieger: Theory of Plates and Shells, 2nd edition. McGraw-Hill, New York, 1959 (chapter 5, simply supported rectangular plate under uniform load, Table 8).

## shell_modal

### Purpose
Natural frequencies and mode shapes of surface parts with a thickness (panels, brackets), with participation factors and
effective masses.

### Method
- Geometry, mesh, offsets and supports are those of [shell_static](#shell_static). Loads are not used.
- Own solver: K phi = lambda M phi with the matrices of [mixed_model_own](#mixed_model_own) (lumped mass of the shells). The
  driver is that of [modal](analyses_dynamics.md#modal).
- CalculiX: `*FREQUENCY` on the expanded C3D15 model [1].
- Without a support the model is a free body: 6 rigid-body modes at 0 Hz (`rigid` True) come before the `modes` elastic ones.
- Results (`ModalResults`): frequencies [Hz], eigenvalues [(rad/s)^2], mass-normalized shapes, participation factors and effective
  masses in x y z rx ry rz (rotations about the origin) and their total. The total is the mass of the free DOFs. The own solver
  also gives the rotations of the shapes, which the [response analyses](#shell_response) need.

### Why this option
- A type of its own for the reasons of [shell_static](#shell_static).
- CalculiX solves the free body without a shift. Its eigenvalue table lists the six rigid-body modes (about 1e-3 against 2.8e6
  of the first elastic mode of the test strip). Shapes and participation rows have the same order, so no other pairing is
  needed.

### Internal procedure
- Settings: `modes` 10. `solver` feab, `joint` hinge, `beams` 0, `material_temperature` empty, `threads` 0 and `keep_files` 0
  are those of [shell_static](#shell_static).
- Own solver: a mode of a free body is rigid by its shape, see [modal](analyses_dynamics.md#modal).
- CalculiX: a mode is rigid when |lambda| is below 1e-6 times the largest |lambda| of the run. Frequencies, factors, masses and
  shapes come from the .dat (7 significant digits).
- Not in this version: prestress.

### Checks
- Every material needs a density. Fewer elastic modes from CalculiX than requested: error.
- Own solver: when a rigid-body mode of a free curved shell has more than 1 % of the first elastic frequency, a warning says
  that the mesh is too coarse.
- The thickness and feature checks of [shell_static](#shell_static).

### Validation
`tests/test_shell.py` (skipped without ccx) with the own solver; the deviations were measured with CalculiX 2.23:

| Case | Reference | Deviation | Limit |
|---|---|---|---|
| Strip L 200 x b 10 x t 2 mm, nu 0, clamped at x = 0 | f_1 = 41.7758 Hz [2] | 41.7734 Hz, -5.7e-5 | 1 % |
| Simply supported square plate a 100, t 1 mm, nu 0.3 | f_11 = 491.71 Hz [3] | -0.30 % | 2 % |
| Its modes (1, 2) and (2, 1) | 2.5 f_11 | -0.18 % | 3 % |
| Its effective mass of mode (1, 1) in z | 64 / pi^4 of the plate mass | +0.04 % | 3 % |
| The strip without a support, element 2.5 mm | 6 modes at 0 Hz; f = 265.830 Hz [2] | 265.749 Hz, -3.1e-4 | 1 % |
| Its total effective mass | rho L b t | rounding | 1e-5 |

```
beam    f = beta^2 / (2 pi L^2) sqrt(E I / (rho A))      beta = 1.875104 clamped, 4.730041 free
plate   f_11 = (pi / 2) (2 / a^2) sqrt(D / (rho t))      shape sin(pi x / a) sin(pi y / a)
```

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*FREQUENCY, shell element S6, participation factors and effective modal mass in the .dat). https://www.dhondt.de/ccx_2.23.pdf
2. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979 (reprint Krieger 2001) (cantilever beam, lambda_1 = 1.87510; free-free beam, lambda_1 = 4.73004).
3. A. W. Leissa: Vibration of Plates, NASA SP-160. NASA, Washington, 1969 (chapter 4, simply supported rectangular plate).

## shell_layup

### Purpose
Layered shells (the PCOMP of Nastran): CFRP face sheets, laminates, a panel skin ply by ply. The result has the ply stresses
and the first-ply failure.

### Method
Command `set_shell_layup(part, plies, reference)`:
- `plies`: {material, thickness, angle} from the bottom (opposite to the surface normal) to the top;
- `angle`: from the `reference` direction, projected onto the part, to the fibre, about the normal;
- the material of a ply is isotropic, or orthotropic with E = E1 along the fibre, E2, E3, nu = nu12, nu13, nu23, G12, G13, G23;
- the strengths of a ply: `ply_Xt`, `ply_Xc`, `ply_Yt`, `ply_Yc`, `ply_S`.

Stiffness of the own solver, by the classical lamination theory (CLT) [1], z from the middle of the laminate:

```
A = sum Qbar_k (z_k+1 - z_k)      B = 1/2 sum Qbar_k (z_k+1^2 - z_k^2)      D = 1/3 sum Qbar_k (z_k+1^3 - z_k^3)
Qbar = T_eps^T Q T_eps            ply stresses = Q T_eps eps(z)
```

Ply results: the strains of the bottom and top faces of an element are linear through the thickness. They give the stresses at
both faces of every ply. The reserve factor R is the load factor to the first-ply failure by `failure_criterion` (`tsai_wu`,
`tsai_hill`, `max_stress`); FI = 1 / R.

`info["laminate"]` has per case and part the smallest R with its element, ply, face and ply stresses. Per ply it has the
smallest R and the largest |sigma1|, |sigma2|, |tau12|. In the window it is the tab Plies of the Results panel; the stresses at
the top and bottom face of a shell are fields of their own (`Sxx top [MPa]`, `Sxx bottom [MPa]`), `Sxx [MPa]` is the stress of
the middle surface.

### Why this option
- CLT is the standard of the first-ply failure analysis. The transverse shear stresses are not given (thin laminates).
- The ply stresses come from the strains, not from the nodal stresses of CalculiX, which extrapolates and averages them across
  the plies.

### Internal procedure
- The part must be flat with one element normal. The thickness is the sum of the plies and replaces that of
  `set_shell_thickness`; the mass per area is sum rho_k t_k.
- Own solver: the strains are the mean over the facet corners of the element.
- The numerics are in `feab/kernel/laminate.py` for both solvers.

What to know about `solver` calculix:
- The section is `*SHELL SECTION, COMPOSITE` with one `*ORIENTATION` per ply and `*ELASTIC, TYPE=ENGINEERING CONSTANTS` [3].
  CalculiX expands every S6 into one C3D15 per ply and integrates the plies itself, without a smeared section.
- The strains are those at the centroid of the element, from the expanded nodes of the first and the last ply.
- CalculiX 2.23 writes no forces of the expanded nodes of a composite element (measured: zero). So the reaction moment of a
  single support comes from the global balance, and with several supports it is not given (NaN). The moment balance is not checked
  (`moment_imbalance` None). The force balance is checked.

### Checks
FEAB refuses: no ply, a ply without a thickness, an unknown material, a ply material without E, a curved part, flipped normals, a
reference normal to the part, an unknown criterion.

### Validation
`tests/test_laminate.py`:

| Case | Result |
|---|---|
| Isotropic plies at any angle | A = Q t, B = 0, D = Q t^3 / 12 |
| Qbar(90); symmetric layup; [0/90] | swapped axes; B = 0; B11 by hand |
| Maximum stress, Tsai-Hill, Tsai-Wu [2] by hand | 1e-12 |
| tri6 strain of a linear displacement field | exact |
| [0/90/90/0] CFRP strip, tip load, CalculiX | w = F L^3 d11 / (3 b) within 3 %; sigma1 of the outer ply at the root within 10 % |
| [0/90] held statically determinate under N, CalculiX | strains of both faces = eps0 -+ t/2 kappa of ABD^-1 (eps_x 1e-4, eps_y 2e-3); deflection kappa L^2 / 8 to 1e-3 |
| Two steel plies against the plain steel shell, measured with CalculiX | deflection 3e-6, frequencies 1e-5 |

The sign of the deflection of [0/90] fixes the order of the plies. Own solver against CalculiX, [0/90/0]:
[mixed_model_own](#mixed_model_own).

### Sources
1. R. M. Jones: Mechanics of Composite Materials, 2nd edition. Taylor & Francis, 1999 (CLT, Tsai-Hill, Tsai-Wu).
2. S. W. Tsai, E. M. Wu: A general theory of strength for anisotropic materials. J. Compos. Mater. 5 (1971) 58-80.
3. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*SHELL SECTION, COMPOSITE; *ORIENTATION).

## mixed_model

### Purpose
Solids and shells in one model (a satellite: panels and brackets). `shell_static` and `shell_modal` take a mesh of solid parts
(tet10) and shell parts (faces without a solid).

### Method
- Mesh: the solids and the loose faces are fragmented together. A shell edge that lies on a solid face is imprinted into the
  face, and the two share its nodes. The shell parts follow the solid parts; an unnamed face t gets the name `Shell<t>`.
- The faces of the solids only carry loads and supports. The solids keep their materials (also orthotropic) and densities.
  `shell_acceleration` loads solids and shells.
- A node of the solids alone has no rotation: its rotations are never held.
- At the nodes of the solids alone top = mid = bottom = the stress of the solid.

**The joint is a line.** The solid nodes have no rotation, so a shell edge on a solid face is a hinge about that line. Choose
the joint:

| `joint` | The shared node | Use |
|---|---|---|
| `hinge` (default) | shares the translations only | the shell is held elsewhere against turning, or it carries only membrane forces |
| `rigid` (own solver) | its rotations also follow the solid | the joint carries bending (a welded or bonded plate) |

A model that needs the hinge for bending is a mechanism: `shell_static` stops with the reason, `shell_modal` shows a zero
frequency.

### Why this option
- Shared nodes are the simplest conforming joint and need no user input. The mesher fragments touching solids anyway.
- One analysis type serves shells with and without solids. `static` and `modal` stay the tet10 kernel and refuse a mixed mesh.

### Internal procedure
Mesh: `feab/mesh/worker.py`. The rigid joint: [mixed_model_own](#mixed_model_own).

What to know about `solver` calculix (measured with CalculiX 2.23):
- CalculiX connects the expanded shell to the solid at the mid-surface node only. This gives the joint a local compliance that
  depends on the mesh (weak, logarithmic). The end of the plate below moves 5.5 % (size 2.5) and 9.7 % (size 1.25) more than
  F L / (E b t). The strain and stress away from the joint are exact.
- A rigid joint is not possible: CalculiX does not apply an `*EQUATION` on the rotations of a shell node (tried with the
  least-squares rotation of the ring of solid nodes: the model stays a mechanism). A `*BOUNDARY` on them works: the plate then
  bends as clamped, 0.2 % from beam theory. So hold the shell in rotation there or join it over an area.
- At a shared node RF is the force of the expanded shell. The residual check leaves these nodes out; the global balances stay.

### Checks
FEAB refuses: `static` or `modal` on a mixed mesh, a hex20 mesh with shell parts, a shell part without a thickness, a moment
on solid nodes, `joint` rigid with `solver` calculix. A mechanism is an error that names the hinge.

### Validation
`tests/test_shell_mixed.py`, `solver` calculix: a plate 20 x 30 x 2 stands on a block 20 x 20 x 10 (1000 times stiffer). The
joint shares 17 nodes (size 2.5).

| Case | Result |
|---|---|
| Axial tip force | membrane stress F / (b t) to 5e-3; strain away from the joint F / (E b t) to 1e-3; end displacement within 8 % of F L / (E b t); reaction = F |
| Gravity | reaction = the weight of block and plate to 1e-6 |
| Modal | the hinge mode at zero frequency |
| Transverse tip force | the error explains the hinge |
| `static` on the mixed mesh | refused |

The same plate with the rigid joint of the own solver: [mixed_model_own](#mixed_model_own).

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (shell elements, expansion, connection to volume elements).

## mixed_model_beams

### Purpose
Beams beside the shells and the solids: a satellite frame, rails, stiffeners on panels. With the setting `beams` 1 the frame
members of the project (`set_frame`) join `shell_static` and `shell_modal`. Without it the frame stays out, so it can serve
the frame analyses only. Code: `feab/analyses/_beams.py`.

### Method
A frame node that lies on a mesh node (within 1e-6 x the model size) is that node. The other frame nodes are new nodes.

| Frame node on | `solver` feab | `solver` calculix |
|---|---|---|
| a shell node | rigid in all rotations | rigid about the two axes in the shell plane, **a hinge about the shell normal** |
| a solid node | ball joint; with `joint` rigid the rotations follow the solid | ball joint |

Members:
- A member along shell nodes (a stiffener on a meshed line, straight or on its arc) takes these nodes in order as its element
  nodes. There must be an odd number of them from end to end (corner, mid-side, corner of the tri6 edges).
- Another member gets `segments` quadratic elements on new nodes. 0 = ceil(L / max(mesh size, 2 x section depth)), at least 2;
  on an arc also at most 2 x `arc_angle` per element.
- Curved members (`through`): all element nodes lie on the circle start - through - end. The element axis x is the chord;
  z is the arc normal (`arc_up` normal), the direction to the centre (`arc_up` radial) or `up`.
- Truss members (`kind` truss): only the axial force N, any section, half of the mass at each end in statics. A node of
  trusses alone has no rotation.
- Sections (their axis z from `up` and `roll`) and releases (`release_start`, `release_end`): any with the own solver. CalculiX
  takes rect, circle, tube, rhs and T, My, Mz released together.

Loads and supports: `frame_support` (held components, no springs), `node_load` (force and moment at a frame node) and
`shell_acceleration` (loads the members too). A support on a selection also holds a joined frame node. The other frame
features are refused.

Results:
- The beam nodes follow the mesh nodes in U and in the reactions (the views cut the fields to the mesh nodes).
- `info["beams"]`: per member the section, the axes, the node ids from start to end, the joints and the mass.
- `ShellStaticResults.beam_forces[case][member]` (`shell_static`): s = the distance from the start node (on an arc along it)
  and N Vy Vz T My Mz at the start and the end of every element. Signs as [frame_static](analyses_frames.md#frame_static): N
  tension, M_y = int z sigma dA, M_z = -int y sigma dA.
- `info["beam_forces"]`: per case and member the largest |value| of each and the end forces.

### Why this option
- Shared nodes are the practice of Nastran (CBAR / CBEAM on the grids of the plates), with which FEAB is compared.
- The own beam is exact for nodal loads and takes every section. CalculiX ties shells and beams in rotation only through its
  expanded elements.

### Internal procedure
Own solver: two Timoshenko elements per quadratic element, see [mixed_model_own](#mixed_model_own).

What to know about `solver` calculix (all measured with CalculiX 2.23). A beam is a B32R that CalculiX expands into C3D20R. At
a node shared with a shell the expanded beam and shell form a rigid "knot".

Sections, a free cantilever:

| Section | B32R | Bending, 400 mm, own weight | Twist / (T L / (G J)) | Axial tip force, 50 mm, 2 to 10 elements | Moment (1000, 0, 0) on a member along (1, 1, 0) acts as |
|---|---|---|---|---|---|
| rect | RECT, h along the section axis z (direction 1), b along y | within 0.4 % | 0.85 (6 x 4, 8 x 4, 6 x 6) | +5 % to +30 % (6 x 6) | (1000, 153, 0) |
| tube | PIPE | -0.5 % (thin wall) to -1 % (12 x 1.5) | 1.000 | +18 % to +470 % (12 x 1.5) | (1000, 333, 0) |
| circle | PIPE with the wall = the radius | -0.7 % (CIRC: -2.3 %) | 1.000 | | |
| rhs | BOX with sharp corners | within 0.4 % | 0.79 - 0.81 | | (1000, 111, 0) |

- The twist of the BOX is compared with the J of the rounded rhs of FEAB. That section has 8 - 15 % less A and I than the BOX.
- Point forces: CalculiX spreads a force over the expanded section, which deforms locally, more with shorter elements (on a
  PIPE the axial strain oscillates along the whole member). The bending deflection is not affected. Hence the automatic
  element length of at least twice the section depth.
- Acceleration: `*DLOAD GRAV` on the members (axial self-weight exact to 1e-7; as nodal forces +25 % on the PIPE). For the
  reactions and checks FEAB keeps the nodal forces rho A L (1/6, 2/3, 1/6).
- Moments: CalculiX applies a moment on a node without a knot through a mean rotation of the section (gen3dforc [3]). It is right
  only about the axes of the section. FEAB gives such a node the member axes (`*TRANSFORM`), then it is exact (1.5e-5).
- Hinge about the shell normal: the three expanded shell nodes lie on the normal, so the knot has no stiffness about it. A
  moment about the normal on a beam from one shell node is a mechanism, and the equilibrium check stops it with this reason. A
  stiffener, or a beam on two or more shell nodes, is not affected.
- Poisson: a knot holds the section rigidly. With nu 0.3 a stiffener sharing every node was 1.35 times too stiff in bending, =
  (1 - nu) / ((1 + nu) (1 - 2 nu)). So the beam material has E in every direction, nu = 0 and G = E / (2 (1 + nu)) with the
  true nu, in the member axes. The same stiffener is then 0.05 % from beam theory; a free beam does not change. An isotropic
  nu = 0 would make G = E / 2: 30 % too stiff in torsion and shear.
- Joining the own beam of FEAB rigidly to a shell of CalculiX is not possible: a `*SPRING` or an `*EQUATION` on a rotation of a
  shell node does not reach the shell.
- Releases: the released end is a new node tied to the frame node in the three translations (`*EQUATION`), a ball joint. An
  equation on a rotation of an expanded beam carries no torque, so a partial release (My alone) is not possible.

Open sections (I, U, L, T) are not possible in CalculiX:
- The general section of the U1 beam is exact, but U1 stops in a model with expanded elements ("first thickness ... is zero").
- RECT strands with offsets on the same nodes bend right (T 60 x 4 + 56 x 4, cantilever: +1.7 %, with the shear +0.8 %). In
  torsion they are about 100 times too stiff: the strands stay tied at every node.

Truss members are SPRINGA (k = E A / L, translations only) with masses rho A L / 2 at the ends; N = k (u_end - u_start) . e:
- Not T3D2: CalculiX expands it like a beam, and a shared node would be a knot, so the bar would carry moments. Measured on a
  shell node: the elongation F / k to 1e-7.
- The force of a SPRINGA is evaluated on the deformed line also in a linear step, and it goes into the next step as a
  prestress. After a case with 100 N in the bar the own weight deflected 5.5 % less. So a model with trusses runs one CalculiX
  job per load case.
- The free directions of truss nodes are left out of the reactions and of the residual check, and so are the joint nodes of beams.

Section forces: CalculiX writes them only with OUTPUT=2D, which excludes the 3D output of the shells ("SECTION FORCES and
OUTPUT=3D are mutually exclusive"). FEAB makes them from the stresses at the integration points (`*EL PRINT`) and the 20 nodes of
every C3D20R (.frd):

```
f = sum B^T sigma w det J - sum N rho a w det J        (the second term: the body load of *DLOAD GRAV)
```

The forces on the 8 nodes of an end face, summed and taken about the beam node, are the end forces: (-) at the start, (+) at
the end. On an arc they are in the axes of the tangent. The 7 digits of the .dat give the equilibrium of an element to about
1e-6. The scheme is that of CalculiX [3]:

| Section | Points | Positions and weights |
|---|---|---|
| RECT (gauss3d13) | 2 x 5 x 5, the 8 Gauss points first | 1D rule 0, +-1/sqrt 3, +-sqrt(6/7); weights 28/45, 27/55, 98/495 |
| PIPE | 2 x 8 on a circle | radius sqrt((1 + (r_i/r_o)^2) / 2) in units of r_o; weight pi/4 (1 - (r_i/r_o)^2) / 2 |
| BOX (beamintscheme) | 2 x 16 along the walls | |

Export to Nastran: CBAR pairs per member element with the PBAR of the FEAB section values, CROD for trusses, MPC for released ends
([feab-nastran](../../../modules/feab-nastran/docs/en.md)).

Not in this version: distributed member loads and temperatures of members.

### Checks
FEAB refuses with both solvers:
- a member along an even number of shell nodes (it ends at a mid-side node), a release of a truss member;
- a frame feature without `beams` 1 or without members, an unknown frame node, a spring in `frame_support`;
- a moment on a node of trusses or solids alone, a temperature load (set `beams` 0).

With `solver` calculix also:
- a section other than rect, circle, tube, rhs, an override of the section values;
- a release other than T, My and Mz together, T released at both ends (the member would spin);
- a moment on a free beam node that is held only in some global directions.

### Validation
`tests/test_shell_beams.py` (E 210 000 MPa, nu 0.3), measured with CalculiX 2.23. Arm = a tube 12 x 1.5, 50 mm long, 10
elements, from the middle of the free edge of a clamped strip 50 x 10 x 2.

| Case | Deviation |
|---|---|
| Stiffener: clamped strip 100 x 10 x 1 with a bar 4 x 8 on the line y = 5 (40 elements), tip force 10 N, Timoshenko with I = bar + plate strip | deflection -0.06 %; reactions 1e-6, moment 1e-5; weight 1e-6; equilibrium 6e-11 |
| The same, modal, Euler-Bernoulli | in plane (bar h b^3 / 12 + plate t w^3 / 12) -0.39 %; out of plane -0.42 % |
| Arm, tip force | EI from the cubic term of the deflection on s <= 30 mm -1.0 %; Vz = F, My = F (L - s) 3e-7 |
| Arm, own weight along its axis | elongation rho a L^2 / (2 E) 4e-6; N = rho A a (L - s) 1e-6; weight 6e-7; equilibrium 4e-8 |
| Arm, tip torque and tip moment about y | T and My 1e-6; the end of an element = the start of the next 1e-6 |
| RECT 4 x 8 and BOX 12 x 8 x 1, tip force | N, Vz, My 1e-6 |
| Moment (1000, 0, 0) on a tube along (1, 1, 0) in the plane of the strip | T and My 1.5e-5; reaction moment 5e-5 |
| Truss (the test uses the own solver), the far end held across | elongation F L / (E A) 1e-7; N 1e-6; reactions = the weight 7e-6 (second-order force of SPRINGA), half of the bar at the far end; the bar in the modal mass |
| Arm J - M - T, start released, T pinned, force at M | My = 0 at the hinge, -F L / 4 at M to 1e-4; reaction F / 2 |
| Quarter circle R 40, tube 8 x 1, tip force | section forces = statics 2e-6; tip = the own frame with chords of 0.5 deg to 1.0 % |

- A moment about the shell normal on a beam from one shell node gives the equilibrium error with its reason.
- The own solver: [mixed_model_own](#mixed_model_own).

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
Heat conduction in thin parts (`heat`, `transient_heat`) on the tri6 mesh of the surface parts, alone or with solids, and the
thermal stress from it.

### Method
One temperature through the thickness:

```
K_ij = integral k t grad N_i . grad N_j dA        C_ij = integral rho cp t N_i N_j dA
```

- A layup gives the sum over the plies: k along the fibre, k2 across it, turned by the ply angle.
- A shell and a solid that share nodes share their temperatures: the heat crosses the joint without a resistance.
- A shell has two sides: top (the side of the element normal) and bottom. `convection` and `radiation` have the field `side`
  (`top`, `bottom`, `both`; default `top`), `cavity_radiation` and `solar_load` the list `sides` (one per selection, empty =
  top). **A panel in space usually needs `both`.**
- Thermal stress: `shell_static` with `temperature_field`, `uniform_temperature` or `temperature_expression`. The free strain
  alpha dT of every ply, uniform through its thickness, gives the thermal N and M (M of an offset or an unsymmetric layup).

### Why this option
A metal panel of 2 mm has Bi = h t / k below 0.001: the difference over the thickness is negligible. For a sandwich or an
insulation, where the two sides differ, use solids or two shells with [contact_conductance](kernel.md#contact_conductance).

### Internal procedure
The shell blocks (`feab/kernel/heat.py`) are added to those of the tet10. Each side is a face of its own with the same nodes. The
stresses of `shell_static` take the free strain off.

### Checks
- Refused: a shell part without a thickness, a temperature table of k or cp on a shell part.
- A temperature in `shell_static` needs the own solver (`solver` feab), a non-zero alpha (an orthotropic ply may have 0) and
  `beams` 0.
- The heat balance as for solids ([equilibrium_checks](kernel.md#equilibrium_checks)).

### Validation
`tests/test_shell_heat.py` (heat) and `tests/test_shell_thermal_stress.py` (stress):

| Case | Limit |
|---|---|
| Fin with convection on both sides against cosh [1] | T 0.01 K; heat flow at the root 5e-3 |
| Skin on a block; layup along and across the fibre | 1e-9 |
| Transient of a strip against the same thin solid, rise 100 K | 0.25 K |
| Radiation shield between two plates [1] | T 0.05 K; heat 3 % |
| Hindered expansion -E alpha dT / (1 - nu) | 1e-9 |
| Free expansion: no stress; skin on a solid: no stress | 1e-5 MPa; 1e-4 MPa |
| Bimetal strip of Timoshenko [2]: deflection, ply stress | 5e-3 |

### Sources
1. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6th edition. Wiley, 2007 (fins, radiation shields). (not verified)
2. S. P. Timoshenko: Analysis of bi-metal thermostats. J. Opt. Soc. Am. 11 (1925) 233-255. (not verified)

## shell_response

### Purpose
`harmonic`, `random_vibration` and `response_spectrum` of a shell or mixed model. The link `basis` points to a `shell_modal`
analysis of the own solver.

### Method
- The equations are those of [harmonic](analyses_dynamics.md#harmonic),
  [random_vibration](analyses_dynamics.md#random_vibration) and [response_spectrum](analyses_dynamics.md#response_spectrum),
  with 6 DOFs per node.
- K and M are those of [mixed_model_own](#mixed_model_own) (lumped shell mass). The mode shapes have their rotations, and the
  truncated modes have the static correction.
- The stresses are made at the top and the bottom surface. The result keeps the larger von Mises stress of the two at every node.
  Random vibration keeps the surface with the larger RMS, with all its spectral moments.
- Loads: `sine_base`, `random_base`, `shock_base`; in `harmonic` also the shell loads.
- **A probe shows the stress of the top surface only.** It takes the nearest point of the shell.

### Why this option
The same superposition serves solids and shells; only the unknowns and the stress recovery differ. The CalculiX modes have no
rotations of the nodes, so they cannot be the basis.

### Internal procedure
The settings `solver`, `joint`, `beams` and `material_temperature` come from the basis, and the supports too. Code:
`feab/analyses/_response.py`, `_shell_space.py`.

### Checks
- Refused: a basis of CalculiX, other supports than those of the basis, a load for solids, a probe that is not on the shell,
  the link `base_state` (a shell model has no bolts).
- `transient`, `buckling` and the nonlinear types do not take shells.

### Validation
`tests/test_shell_response.py`:
- modal = direct; 0.01 Hz = `shell_static`;
- a cantilever strip at resonance, under white noise (Miles) and under a shock spectrum: displacement within 1.2 % of the
  first mode of the beam.

`tests/test_shell_e2e.py`:
- sunlight, infrared, thermal stress and random vibration of one STEP model;
- a plate on a block with a rigid joint and an inclined support: modal = direct within 1 %.

### Sources
See [analyses: harmonic](analyses_dynamics.md#harmonic).

## mixed_model_own

### Purpose
The own solver of `shell_static` and `shell_modal` (`solver` feab, the default) for shells, solids and frame members in one
system. It takes what CalculiX cannot:
- a rotation-stiff joint of shells and beams to solids (`joint` rigid);
- any frame section (I, U, L, T, overrides) and any end release;
- a beam on one shell node without a hinge about the normal.

Code: `feab/analyses/_mixed.py`, the element `feab/kernel/shell.py`.

### Method
One system has 6 DOFs per node. Shell element on the tri6 mesh:
- Membrane: the six-node plane stress triangle on the plane of the element corners.
- Bending: DKT [1] on each of the four flat facets of the tri6. No transverse shear.
- Drilling: a penalty ties the rotation about the normal to the rotation of the membrane (gamma = G [2]). A share of 1e-4 at
  every facet corner removes two zero-energy patterns of regular meshes.
- Lumped mass.

Section about the mesh surface, C = plane stress stiffness, z_m = -o t = the mid-surface:

```
[N; M] = [A B; B D] [eps0; kappa]       plain wall: A = t C, B = 0, D = t^3 / 12 C       layup: CLT
offset: B' = B + z_m A,  D' = D + 2 z_m B + z_m^2 A
stress at z = z_m + t/2, z_m, z_m - t/2:  eps(z) = eps0 + z kappa, with C or Qbar of the top / bottom ply
```

Solids and members:
- Solids: the tet10 of FEAB (stiffness and consistent mass) on the translations of their nodes.
- Members: every quadratic element is two exact Timoshenko elements of [frame_static](analyses_frames.md#frame_static) with
  the section values and principal axes of FEAB, and a consistent mass.
- Releases: static condensation, any set. Truss members: both ends hinged, no torsion.
- The acceleration of the members acts as element loads (equivalent forces and moments), so the nodal solution of the frame is
  exact.

Joint to a solid (`joint`), at a node of a shell or a beam that is also a solid node:
- `hinge` (default): it shares the translations only, as in CalculiX.
- `rigid`: its three rotations follow the solid, theta = 1/2 curl u, the mean over the tet10 at the node. A rigid motion of
  the solid gives theta exactly, so the constraint adds no load. A node with a held rotation keeps its support.

Results are those of [shell_static](#shell_static) and [shell_modal](#shell_modal). A beam node off the shells has its full
rotation. The section forces of the members are at the ends of their elements.

### Why this option
- CalculiX ties nothing to a shell rotation (no equation, no spring: measured), and its general beam U1 does not run with
  shells. The own system has all DOFs explicit.
- DKT: the satellite panels and sheet parts are thin. The lumped mass is positive and simple, and the first bending frequency
  is within 0.1 % of CalculiX.
- The curl of the solid is the rotation of the material at the joint, the usual shell-to-solid coupling.
- The membrane is the best of three variants (measured, 1 = the reference):

| Membrane | Scordelis-Lo roof, 4 / 8 / 16 elements | Strip bent in its plane |
|---|---|---|
| on the corner plane (chosen) | 1.031 / 1.001 / 0.995 | 0.981 / 0.994 / 0.997 |
| on the curved tri6 | 0.25 / 0.51 / 0.79 (locks) | |
| facets of Allman | | 2 - 4 % too stiff |

### Internal procedure
The unknowns u_r are the free DOFs in the node axes:

```
u = Q u'                    Q = the node axes (inclined supports)
u' = T u_r + u_p            T = the free DOFs and the rotations of the rigid joints, u_p = the held values
K_r = T^T Q^T K Q T         F_r = T^T Q^T (F - K u_p)          reactions = K u - F at the held DOFs
```

- Rotations without stiffness (nodes of solids or trusses alone) are held at zero.
- A nodal force of a shell with an offset gets the moment -o t n x F, so it acts on the mid-surface as in CalculiX.
- The direct solver and the eigen driver are those of the kernel.

### Checks
- A mechanism is an error with its likely cause: a line joint with `joint` hinge under a moment about it, a member free to turn.
- The residual and the global force balance have the limit `equilibrium_tol` ([shell_static](#shell_static)).
- Refused: `joint` rigid with `solver` calculix, a free DOF without mass in `shell_modal`.

### Validation
`tests/test_shell_own.py`. Element:

| Case | Result |
|---|---|
| Constant curvature (DKT), constant membrane strain | exact |
| Rigid modes of an element | 6 (a lone element has 2 more, of the drilling rotations alone) |
| Square plate under uniform load, 16 x 16, Kirchhoff | simply supported 0.9994, clamped 1.002 |
| Strip bent in its plane, 20 x 2, Timoshenko | 0.9965 |
| Scordelis-Lo roof, 8 x 8 [3] | 1.0008 of 0.3024 |

Models against closed forms and `frame_static`:

| Case | Result |
|---|---|
| Plate 20 x 30 x 2 on a stiff block, `joint` rigid | transverse 1.0002 of F L^3 / (3 E I); axial 1.0001 of F L / (E A); first frequency -0.16 % from the cantilever |
| The same, `joint` hinge | the mechanism error; the first mode is rigid |
| Members J - M - T, My released at M, I / L / UPE 80, node force and moment, gravity | = `frame_static` to 1e-14 |
| Truss member | elongation and N exact (1e-15); half of the weight at each end |
| Stiffened strip, Timoshenko | +0.01 % (CalculiX -0.06 %) |

Against CalculiX on the same mesh:

| Case | Difference |
|---|---|
| Cantilever strip t 1 | out of plane 0.17 % (S6 has transverse shear); in plane 1e-5; first frequency 0.1 %; modes 2 - 4 within 3 % |
| Cylindrical panel R 50, 60 deg, t 1, clamped along an edge, pressure and gravity | largest \|U\| 0.3 %; reaction forces 1e-5 |
| The free panel, first four elastic modes | within 3 % |
| [0 / 90 / 0] CFRP strip, bending and axial | within 3 % |
| Strip with the mesh on the bottom face (o = -0.5), axial force | 1 %; reaction moment of the offset 1e-4 |

### Sources
1. J.-L. Batoz, K.-J. Bathe, L.-W. Ho: A study of three-node triangular plate bending elements. IJNME 15 (1980) 1771-1812.
2. T. J. R. Hughes, F. Brezzi: On drilling degrees of freedom. CMAME 72 (1989) 105-121.
3. A. C. Scordelis, K. S. Lo: Computer analysis of cylindrical shells. ACI Journal 61 (1964); R. H. MacNeal, R. L. Harder:
   A proposed standard set of problems to test finite element accuracy. FEAD 1 (1985) 3-20 (the roof, 0.3024).
