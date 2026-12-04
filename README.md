# FEAB

Finite element program built from one model, linked analyses and features as plugins (working name).
Specification: `docs/projekt/FEAB_zadani.md` of the FEA Studio repository (to be moved here when the folder is separated).

This folder is self-contained: it imports nothing of FEA Studio (`tests/test_layers.py` checks it) and can be moved
into its own repository as it is.

## State

Works end to end: geometry (STEP or boxes) -> Gmsh tet10 in a child process -> discrete model -> assembly with the
constraints eliminated element by element -> one rslab factorization for all load cases (memory plan before it) ->
stresses and internal forces -> reactions and the equilibrium check, all through the session commands.

Analysis types:

| Type | Method |
|---|---|
| `static` | linear statics, one factorization for all load cases |
| `heat` | steady conduction with convection, contact conductance between parts meshed apart (non-matching meshes), heat flux / flow / generation, radiation to the ambient and between faces (`cavity_radiation`: view factors with shadowing, radiosity, open to space; Newton with GMRES) |
| `transient_heat` | implicit theta method (theta 0.5 ... 1, one factorization) or explicit forward Euler (theta 0, lumped capacity, no factorization) |
| `transient` | implicit structural dynamics HHT-alpha / Newmark, one factorization for all steps and cases |
| `explicit_dynamics` | explicit central differences, lumped (HRZ) mass, no factorization, automatic sub-steps below the stable step |
| `modal` | natural frequencies: shift-invert Lanczos (ARPACK) over one rslab factor, completeness proved by the Sturm count (negative pivots of K - sigma M), dense LAPACK for small models; participation factors, effective masses, rigid modes of a free body |
| `harmonic` | steady sine response to forces or a sine base excitation: mode superposition + static correction (`method` modal) or the complex symmetric system per frequency (`direct`, rslab complex LDL^T, one symbolic analysis per sweep) - the two check each other |
| `random_vibration` | RMS (1-sigma, 3-sigma in the summary) to a base PSD: transfer functions over a grid dense around every mode, Segalman von Mises RMS, absolute acceleration in g |
| `response_spectrum` | shock: modal peaks from an SRS, SRSS or CQC, missing mass by the static correction times the ZPA |
| `frame_static` | frames and trusses (no mesh): exact Timoshenko element (one element per member is exact), hinges by condensation, springs, node / member / temperature / acceleration loads, one rslab factorization for all cases; diagrams N V T M and displacements analytic from the end forces; force + moment balance and nodal residual checked, a mechanism reported with its node |
| `frame_modal` | natural frequencies of a frame: consistent Timoshenko mass on `segments` elements per member, the same eigen driver as `modal` (dense LAPACK or ARPACK over rslab, Sturm-proved completeness) |
| `frame_buckling` | linear buckling (K + lambda K_G) phi = 0 of the one load case: load factors > 0, Sturm count of K + sigma K_G, Engesser shear correction; "no compression" is an error |
| `buckling` | linear buckling of solids (K + lambda K_G) phi = 0: tet10 geometric stiffness at the 4 Gauss points from one case of a linked `static` analysis (link `base_state`, setting `base_case`, thermal strain included), load factors > 0, Sturm count of K + sigma K_G; "no compression" is an error. The same link on `modal` gives prestressed natural frequencies (K + K_G) phi = lambda M phi (stress stiffening) |
| `arc_length` | geometrically nonlinear statics past limit points on the own kernel: total Lagrangian tet10 (St. Venant-Kirchhoff), Crisfield arc length with an indefinite tangent; the load-factor path, limit points, states with U, PK2 stress, reactions (docs `docs/methods/en/analyses.md#arc_length`) |
| `topology` | topology optimization of solid parts (SIMP, sensitivity filter, optimality criteria) on the own kernel: the stiffest layout of a volume fraction under the supports and load cases; density field in the viewer (docs `docs/methods/en/analyses.md#topology`) |
| `nonlinear_static` | nonlinear statics solved by CalculiX (one ccx job): von Mises plasticity with isotropic hardening (material `Re` + `plastic_Et` bilinear, or a `plastic_curve` table) or linear kinematic / combined hardening (`plastic_hardening`; these run with NLGEOM), optional NLGEOM, load-controlled step sequence `Case*factor, ...` (load, unload, reload), increment control; surface-to-surface penalty contact pairs (connection `contact`: K = 10 x min E per mm, Coulomb friction mu, stick slope K / 100); FE bolts with preload and the other constraint equations (`*EQUATION`, bolt beam as mode springs, locked elongation after the preload step: separation of bolted joints); results U, S, PEEQ, contact pressure / opening / slip / status per step end, pair forces from CF, equilibrium of RF vs the applied loads |
| `shell_static`, `shell_modal` | thin-walled surface parts (faces of the STEP without a solid, thickness and offset per part `shell_thickness` / `shell_offset`, command `set_shell_thickness`; layered sections PCOMP of flat parts by `set_shell_layup`: CalculiX COMPOSITE, ply stresses and first-ply failure Tsai-Wu / Tsai-Hill / max stress by `feab/kernel/laminate.py`) solved by CalculiX with S6 elements (expanded to C3D15): Gmsh tri6 mesh conforming on shared edges; supports `shell_support` fixed / pinned / symmetry / roller on the nodes of a selection (inclined ones in local node axes, `*TRANSFORM`), prescribed displacements and rotations `shell_displacement`, loads `shell_force` (area or edge), `shell_moment` (edge), `shell_pressure`, `shell_acceleration`; U, in-plane rotations, stresses top / mid / bottom (global axes or a surface frame), reactions with moments, equilibrium 1e-6 and moment balance 1e-4; modal: frequencies, shapes, participation, effective masses from ccx, free body with 6 rigid modes. With solids (a mixed mesh: faces without a solid beside solids, joint by shared nodes, C3D10 + S6 in one deck; a line joint is a hinge) the same types solve the whole model; with the setting `beams` 1 the frame members of the project join it as CalculiX B32R beams (rect / circle / tube / rhs sections, straight or curved; joints on shell nodes, a hinge about the shell normal, and stiffeners sharing the shell nodes; truss members as SPRINGA; an end release as a spherical hinge; section forces N V T M from the integration-point stresses; `frame_support`, `node_load`, `shell_acceleration`); setting `solver`: feab (the default) = the own solver of the mixed model (own tri6 shell element: LST membrane + DKT facets; tet10; exact frame elements of any section, I / U / L / T, any release; `joint` rigid ties shell and beam rotations to the solid), calculix = the S6 / B32R path above (docs `docs/methods/en/shells.md`, `mixed_model`, `mixed_model_beams`, `mixed_model_own`) |
| `twod_static`, `twod_modal` | 2D sections solved by the own six-node triangles (default; setting `solver` calculix = CAX6 / CPS6 / CPE6 of CalculiX, compared in `tests/test_twod_own.py`; setting `kind` axisymmetric / plane_stress / plane_strain, `thickness` for the plane kinds): planar faces of the STEP in the x-y plane (axisymmetric: x = r >= 0, y = the axis; axis nodes held radially), Gmsh tri6; supports `twod_support` fixed / symmetry / roller (x or y), loads `twod_pressure` and `twod_force` on edges, `twod_acceleration`, `twod_rotation` (centrifugal), `twod_temperature` (uniform dT); U, stresses (axisymmetric sigma_r, sigma_z, sigma_theta, tau_rz), reactions as totals over the circumference or thickness, equilibrium 1e-6 (axisymmetric: axial DOFs); modal: frequencies, shapes and effective masses of the whole body. Solids, shells and 2D sections are not mixed (docs `docs/methods/en/twod.md`) |
| `model_check` | NASA-STD-5002B 4.9.3.1 model checks in one table: mass properties (CG, inertia), free-free rigid modes < 1e-4 Hz (or the float64 rounding floor of the mesh, then a warning), unit rigid-motion strain energy, grid point singularities, unit 1 g reactions = weight, and (link `basis`, optional) effective mass vs the 90 % goal and the modes vs 1.5 x `cutoff_Hz` |
| `fatigue` | high-cycle fatigue per node, post-processing of a linked analysis (link `source`): from a `static` one = load history (`load_history` channels: factors of the static cases over time, superposition), signed von Mises or max principal, rainflow ASTM E1049, Goodman / Gerber, S-N of the material (`fatigue_SD`, `fatigue_ND`, `fatigue_k`, `fatigue_k2`, or an ESTIMATE from Rm for steels), Miner damage, life in blocks, safety on the stress; from a `random_vibration` one = spectral fatigue over `exposure_s` by Dirlik with the narrow band as a comparison, from the spectral moments of the equivalent von Mises stress process, 3-sigma information; load history options: multiaxial critical plane (`equivalent` critical_plane: Findley or normal stress, plane search over a hemisphere with refinement, shear projected onto directions of the plane, critical plane normal per node) and strain-life (`life_model` strain_life: Coffin-Manson-Basquin with SWT or Morrow, Neuber or Glinka notch rule on the cyclic Ramberg-Osgood curve, material fields `en_*` or an ESTIMATE by the uniform material law) |

The three response types take a modal basis through a link (`link_analysis(analysis, "basis", "Modal")`) and use its
supports; base excitations are the plugins `sine_base`, `random_base`, `shock_base` (tables in Hz, g or g^2/Hz,
log-log interpolated). They warn when the basis carries less than 90 % of the mass in an excited direction.

Probes (command `add_probe`, list `probes` of an analysis): the response at a point (interpolated with the tet10 shape
functions, or the nearest node) or the mean over a selection, for the response analyses and the two structural time
integrations: complex response and transmissibility (harmonic), response PSDs with RMS, 3-sigma and a Miles line
(random vibration), peak values (response spectrum), the history at every time step (transient, explicit dynamics).
Only the probe curves are kept; the peaks are in the summary, the curves come from `probe_curves(analysis, probe)`.
Code `feab/post/probes.py`, feature `feab_plugins/probes.py`, docs `docs/methods/en/analyses.md#probes`.

The frame model (`Project.frame`: nodes, sections = EN profile or shape + material, members straight or arcs, beam or
truss, releases, orientation) is set by the command `set_frame`; its supports and loads are the plugins of
`feab_plugins/frame.py` (`frame_support`, `node_load`, `member_load`, `member_temperature`, `frame_acceleration`, physics
"frame"). Frame analyses are solved in the main process; their cache key holds the frame model instead of the mesh.

Explicit = no matrix factorization and no factor memory, but a step below the stability limit (estimated by power
iteration, capped by the Gershgorin bound); implicit = any step, chosen for accuracy. Dynamics: loads from rest, as a step or over time
(load curves, base acceleration history), Rayleigh damping. Analyses are linked by their features: a
`temperature_field` load of a static case takes the temperatures of a heat analysis (at a time for a transient one);
the session solves the sources first and the cache key of an analysis includes the keys of its sources, so a change of
the heat analysis makes the static one out of date. Heat balance is checked like the equilibrium.

Meshes: the project mesh is the mesh `default`; further named meshes (`add_mesh`) let analyses use different meshes of the
same geometry (for example coarse heat, fine stress). A change of one mesh makes only its analyses out of date. A
`temperature_field` or the `base_state` of `modal` / `buckling` on another mesh is interpolated with the tet10 shape
functions of the source mesh (the base state as displacements; the stresses and K_G are computed again on the target
elements); a modal `basis`, a fatigue `source` and states with bolts are refused across meshes. Docs:
`docs/methods/en/links.md#mesh_transfer`, `solvers.md#local_refinement`, `kernel.md#mesh_convergence`.

| Part | Where |
|---|---|
| Schemas (validation, JSON, description for forms / MCP) | `feab/model/schema.py` |
| Project: model + analyses + links | `feab/model/project.py` |
| Coordinate systems (rectangular, cylindrical; command `add_coordinate_system`) and orthotropic materials (E1 E2 E3, nu, G in the axes of a coordinate system; CalculiX `*ELASTIC, TYPE=ANISO`, Nastran MAT9) | `feab/model/project.py`, `feab/kernel/csys.py`, `feab/kernel/elements.py` (`ortho_C`, `rotate_C`), `feab.discrete.elasticity` |
| Mesh (Gmsh child process); named meshes (`Project.meshes`, `Analysis.mesh`, commands `add_mesh`, `set_mesh`, `set_analysis_mesh`, `list_meshes`, `remove_mesh`); local refinement (spheres, face sizes on selections: Gmsh fields Ball / Distance + Threshold / Min; `refine_hot_spots` from a static result); imprints (a circle or rectangle embedded in a face, selected by a `sphere` / `box` rule: a load patch without CAD); geometry replacement that keeps the set-up (`replace_geometry`: face numbers of selections and imprints follow the faces by centroid, normal and area); parts hidden in the viewer or ignored (not meshed, not solved) without editing the STEP (`set_part_state`, `Project.hidden_parts` / `ignored_parts`, tree menu of a part); mesh-to-mesh field transfer with the tet10 shape functions (`transfer.py`) | `feab/mesh/` |
| Mesh convergence: Richardson extrapolation, observed order, GCI (Celik et al. 2008), singularity warnings; commands `convergence`, `refine_hot_spots` | `feab/post/convergence.py` (numerics), `feab/app/refine.py` (commands) |
| Reference elements, assembly, recovery, loads, solver | `feab/kernel/` |
| Discrete model and the plugin context | `feab/discrete/` |
| Analysis types (static, heat, transient_heat), compute worker process | `feab/analyses/` |
| Results, reactions, equilibrium | `feab/post/` |
| Analytic calculators: sections (EN profiles in `data/profiles_en.json`, parametric shapes), beams (Macaulay, continuous), curved bars (Winkler-Bach), rings (Castigliano), column buckling; bolted joints (VDI 2230-1:2015 + EN 1993-1-8:2005, fastener tables in `data/fasteners.json`), bolt groups, fillet weld lines / groups (EN 1993-1-8 directional method, EN 1993-1-9 / IIW fatigue); plates, press fit (with the press-in force), natural frequencies, torsion, springs, bonded joints; snap-fit hook, friction (plane, screw, belt), damping conversions and Rayleigh | `feab/analytic/` (commands `calculator_kinds`, `calculate`) |
| Frame element, assembly, loads, diagrams | `feab/analytic/frame.py`; model `feab/model/frame.py`; eigen driver shared with `modal` `feab/analyses/_eigen.py` |
| Session commands (shared by window, MCP, CLI): the core (project file, geometry, materials, analyses, features, cache of meshes and results, solve, the verification and export commands) | `feab/app/session.py` |
| Commands that edit the model (`new_project`, `remove_*`, `update_feature`, `rename`, `duplicate_analysis`, `add_library_material`) and find what refers to an object | `feab/app/edit.py` |
| Commands of the named meshes (`add_mesh`, `set_mesh`, `remove_mesh`, `list_meshes`, `set_analysis_mesh`), the lists of what exists (`analysis_types`, `feature_kinds`, `calculator_kinds`, `calculate`, `list_materials`), the setup check (`check_setup`), the geometry preview, `cancel` | `feab/app/meshes.py`, `catalog.py`, `checks.py`, `preview.py`, `runctl.py` |
| Load combinations (EN 1990 generator, user combinations appended as cases of a static result) and envelopes; results along a path with the stress linearization (ASME VIII-2 5-A); section force through a plane or a part interface; Zienkiewicz-Zhu error estimate; submodel (`submodel_boundary` on a named mesh with its own geometry or parts); Neuber / Glinka plasticity assessment; margins of safety of ECSS-E-ST-32-10 with quasi-static g loads from unit cases; sine assessment at a probe (resonances with Q, margin to a limit, primary notching); EN 1993-1-1 member checks of frames (`steel_check`: class, section, buckling, LTB, interaction) (docs `docs/methods/en/results.md`) | `feab/post/combinations.py`, `path.py`, `section.py`, `error_estimate.py`, `plasticity.py`, `margins.py`, `sine.py`, `steel_check.py`, `feab/app/combine.py`, `feab/app/evaluate.py`, `feab_plugins/submodel.py` |
| Result access of the window and MCP: fields, `result_overview` (extremes, reactions, equilibrium, safety against Re / Rm, modes: the one place that computes them), `probe_point`, `hotspots`, `export_results`, probe and bolt curves | `feab/app/results_api.py` |
| Calculation report (HTML, PDF through Qt; command `report`, loaded by `feab/app/extensions.py`) | `feab/report/` (`command.py`, `data.py`, `html.py`, `pdf.py`, `images.py`) |
| Desktop window (optional extra `feab[ui]`: PySide6 + VTK viewer, face, edge and point picking, model tree with states, inspector with schema forms, result tables, plots, animation; English or Czech texts: `feab ui --lang cs`, FEAB_LANG or View > Language, one catalog in `feab/ui/i18n.py`; see "Desktop window" below) | `feab/ui/` |
| MCP server: one tool per session command, generated from the `@command` registry | `feab/mcp/` (docs `docs/mcp/en.md`, `docs/mcp/cs.md`) |
| Supports and loads; remote force and moment (distributing or rigid), remote support / displacement (rigid face + reference point), cylindrical support and displacement in a coordinate system (constraint equations per node, `Context.fix_local`); elastic support (surface springs), compression-only support (contact with a generated rigid ground, CalculiX), point mass (CONM2 on RBE2 / RBE3) and surface mass as stiffness and mass blocks outside the mesh (`feab/kernel/blocks.py`, `Context.add_block`, `Space`); rotation (centrifugal, angular acceleration), linearly varying, hydrostatic and bearing loads (docs `docs/methods/en/loads.md`) | `feab_plugins/structural.py`, `feab_plugins/remote.py`, `feab_plugins/masses.py`, `feab_plugins/loads.py`, `feab_plugins/thermal.py`, `feab_plugins/frame.py` |
| CalculiX backend: deck from the DiscreteModel, ccx as a separate process (FEAB_CCX, else the FEA Studio build `tools/calculix/**/ccx_spooles`, else PATH), .dat / .frd readers; session command `cross_check(analysis)` compares the own `static` / `modal` results with ccx on the same model; `nonlinear.py` = the nonlinear static deck (plasticity, steps, contact) and its readers | `feab/backends/calculix/` |
| Optional modules (separate packages in `modules/`, installed only when needed: `pip install -e modules/<name>`; FEAB loads them through the entry point group `feab.modules`, `feab.app.extensions`). `feab-nastran`: the Nastran cross-check for NX / Simcenter Nastran, MSC Nastran, MYSTRAN - `export_bdf(analysis, path)` (SOL 101 / 103, the same consistent nodal forces; reference points, MPC, FE bolts, springs and point masses as exact mode cards), `compare_op2(analysis, path)` (pyNastran: displacements, reactions, frequencies, MAC; another mesh by interpolation to its grids; `path` "" = run MYSTRAN). Docs `modules/feab-nastran/docs/en.md` (Czech `cs.md`) | `modules/feab-nastran/` |
| FE bolt with preload (a connection: `Analysis.connections`, command `add_connection`; rigid bearing faces + Timoshenko beam, VDI 2230 stiffness, thermal elongation alpha L dT with expanding rigid faces, head / nut / washer masses on the faces; margins of ECSS-E-HB-32-23 by `bolt_margins`: separation, yield, ultimate, slip, `feab/post/bolt_ecss.py`); tied (bonded) contact of non-matching meshes (`feab_plugins/tied.py`, node-to-surface equations); constraint equations between nodes (master-slave elimination T^T K T, extra nodes) | `feab_plugins/bolt.py`, `feab/kernel/constraints.py`, `feab/analyses/_space.py` (the one reduced space of every structural analysis, free or bolted: static with temperature and acceleration loads in `static.py`; modal, buckling, model_check: T^T M T with the bolt mass, T^T K_G T + N K_G of the bolt; response analyses and time integrations: the reduced system, mode shapes back to the reduced unknowns, bolt section forces as response quantities with the preload as the static state or the start state; command `bolt_curves`) |
| FE weld (a connection: a line with a throat a on the contact of two conforming parts, no weld body; open root by default = the contact is bonded only in a strip along each line, the other contact nodes of the attached part are copied in the discrete model (`feab/mesh/split.py`); fillet or butt; session command `assess_welds`: line forces per segment from the internal nodal forces of the attached part, throat stresses, EN 1993-1-8 4.5.3.2 / 4.7.1, optional EN 1993-1-9 / IIW fatigue per case or from pairs of cases, IIW structural hot-spot stress at the toes of fillet welds) | `feab_plugins/weld.py`, `feab/post/weld_assessment.py` |

Not yet: sequence memory of the hysteresis loops in strain-life, contact pressure on an open weld root, and arc-length control of the CalculiX `nonlinear_static` (plasticity, contact; the own `arc_length` analysis is elastic).

## Google Colab

`examples/colab/FEAB_Colab.ipynb` (made by `examples/colab/make_notebook.py`): open it in Colab and run all cells. It
takes FEAB from the package ZIP of `installer/package.py` (uploaded, or on Google Drive) or from a git URL, installs
CalculiX of Ubuntu (`calculix-ccx`, FEAB_CCX = /usr/bin/ccx) and FEAB (`pip install -e`), then runs the solid cantilever
of `examples/` and a stiffened strip in CalculiX and in the own solver of the mixed model, with pictures (matplotlib) and
the HTML report to download. No window (PySide6 / VTK) in Colab.

## Install (Windows)

`Install FEAB.bat` (double click, no admin rights) finds Python 3.11+ (the py launcher, python on PATH, also the
Microsoft Store Python, or the usual user folders; without one it offers Python 3.12 for this user through winget) and runs
`installer/install.py`: a virtual environment `.venv` in the FEAB folder, FEAB with the window and the MCP server
(`--extras ui,mcp`), optional modules (`--modules nastran` = the Nastran cross-check of `modules/feab-nastran`), the
launchers `FEAB.bat` (window), `FEAB MCP.bat` (MCP server, stdio) and `FEAB shell.bat`, Start menu shortcuts, and a check
of the found CalculiX and MYSTRAN executables (FEAB_CCX / FEAB_MYSTRAN, `tools/`, an installed FEA Studio, PATH).
`python installer/install.py --dry-run` prints the plan. `Uninstall FEAB.bat` removes the environment, the launchers and
the shortcuts (not the FEAB files or projects).

A package to hand over: `installer/Package FEAB.bat` (or `python installer/package.py`) writes
`dist/FEAB-<version>-<commit>.zip` of the files git tracks (no `.venv`, `.scratch`, `tools/`, reference books); unpack it
and run `Install FEAB.bat`. CalculiX is not in the package: an installed FEA Studio is found, otherwise set FEAB_CCX or put
`ccx` into `tools/calculix`.

## Use

```
python -m feab run examples/cantilever.feab.json
python -m feab run examples/heated_plate.feab.json   # transient heat -> thermal stress
python -m feab ui [project.feab.json]               # desktop window (= python -m feab.ui; needs the extra feab[ui])
python -m feab commands        # the command set (what MCP will expose)
python -m feab features        # feature schemas
python -m feab mcp             # MCP server over stdio (= python -m feab.mcp; needs the extra feab[mcp])
```

### Desktop window

`python -m feab ui [project.feab.json]` (extra `feab[ui]`). Everything the window does goes through the session commands, so it
shows what MCP and the CLI would do.

- **Project**: New / Open / Save / Open Recent (asks before unsaved changes are lost, `*` in the title), Import STEP (the faces
  are shown and can be picked right after the import, before meshing).
- **Model tree** (left dock): geometry, parts, materials, selections, meshes, analyses with supports, loads (per case),
  connections, probes, links and results; kind and state columns (solved / stale / error); a context menu and the keys F2 /
  Delete rename, duplicate and delete (an item that others use is refused with the list of its users, then forced on request).
- **Inspector** (right dock): the form of the selected item, generated from the schemas (selections, materials and cases are
  offered as choices, errors show under the field); Apply runs `update_feature` / `add_*` / `set_*`. **Add** menu: material
  (dialog with the material library), selection from the picked items (Shift adds), mesh, analysis, support, load, load case,
  connection, probe. The pick mode under the view chooses faces, geometry edges (curves) or geometry points: a click takes the
  one drawn nearest within 8 px that no face hides, the picked ones are marked, and they go into the open selection form
  (`faces`, `edges`, `points`; also before meshing, from the geometry preview).
- **View**: Fit / Iso / X / Y / Z, edges, colouring by part / face / result, supports, loads and connections drawn on the model
  (**Setup**; hidden over a result unless switched on), the probe mode (click a point: values of the shown case in the view, the
  history over time in the plots), screenshot. A mesh or result that went out of date after an edit stays on screen with an
  OUT OF DATE badge (it is not cleared; probe and export are off until the analysis is solved again).
- **Run**: Mesh / Mesh all, Check (errors, warnings and notes about the setup; the same check runs before every solve), Solve,
  Report (self-contained HTML, PDF through Qt). Meshing and solving run in the background with progress and Cancel; the tree,
  the inspector and the file commands are locked meanwhile.
- **Ribbon** (under the phase bar, `feab/ui/ribbon.py`): the actions of the phase in groups. In the result phase the
  evaluations (hot spots, path, section force; error estimate, refinement, convergence; margins, plasticity, EN 1990,
  envelope, bolts, welds, steel, sine; report, PNG, animation, CSV, VTU) open their command dialog. A command declares the
  result kinds it takes (`@command(results=...)`, listed by `Session.commands()`); a button that the shown result cannot
  use is greyed with the reason.
- **Result display** (dock beside the view, `feab/ui/display_panel.py`): field, case / mode / state, the axes of the
  components (global or a coordinate system of the project: `results_api.with_csys`, cylindrical r t z), deformation scale
  and undeformed outline, the colour scale (automatic or fixed range, symmetric about 0, range and min / max of the
  surface only, bands, colour map rainbow / jet / turbo / viridis / blue-white-red / grey: `feab/ui/colormaps.py`), the
  legend card (right, left, hidden) with min / max markers, a value filter (only the surface that reaches into a range is
  drawn) and Reset. Static results also have the principal stresses S1, S2, S3 and Tresca.
- **Compare** (button over the view, `feab/ui/compare.py`): a second view beside the main one with another analysis or case,
  the same camera and, with an automatic range, one colour range for both.
- **Results** (bottom dock): tables of the extremes, reactions with the equilibrium check, safety against Re / Rm per part,
  modes with the effective masses, the load path of an arc-length or nonlinear static analysis (load factor, largest |u|,
  convergence, limit points; a row shows that state), solver warnings; curve plots (probes, FE bolts, history of a point);
  the raw JSON summary. Static, modal / buckling, time, load-path and response results animate
  (`feab/ui/animation.py`): play, step buttons (first, back, forward, last) and the step slider for output times and
  load-path states with the step in the view, repeat on / off, speed.
- **Export**: PNG of the view, the animation (one cycle) as an animated GIF or PNG frames (`feab/ui/movie.py`, Pillow),
  results as CSV or VTU (ParaView, with the displacement vector). **Tools**: the analytic calculators.
- **Icons**: an own outline set on a 24 x 24 grid in `feab/ui/theme.py` (`_ICONS`), drawn in the colour of the theme and
  sharp on high-DPI screens; every name a button asks for must be in the set (`tests/test_ui_animation.py`).
  The application icon (windows, taskbar with its own AppUserModelID, Start menu shortcuts) is the picture of FEA Studio,
  copied to `feab/ui/data/app.ico` / `app.png` (`theme.app_icon`).
- **Language**: English or Czech (`--lang cs`, FEAB_LANG, View > Language): the window texts in `feab/ui/i18n.py`, the help
  texts of every form (features, analysis types and settings, materials, calculators) in `feab/ui/data/cs.json`; a test
  fails when a new help text has no Czech text. Messages of the engine stay in English.
- `python -m feab ui --check-view [project]` opens the window on the desktop, shows the project (meshed and solved) and
  compares the screen pixels of the 3D view with what VTK drew there: `visible`, `not visible` (a drawn view, a black area on
  the screen: graphics driver or remote desktop), `covered` (another window or a locked desktop) (`feab/ui/viewcheck.py`). Checked on the development computer (Windows 11, 2 Dec 2026): `visible`, correlation 1.0 of the
  screen and the render of the solved cantilever.

MCP server: every session command is a tool `feab_<command>` (the server makes the tools from the `@command` registry,
so a new command is a new tool). Commands with free fields take them as one object (`fields`, `props`, `rules`,
`settings`); `feab_feature_kinds`, `feab_analysis_types`, `feab_calculator_kinds` and `feab_schema` give their schemas.
HTTP: `python -m feab.mcp --transport streamable-http --port 8767`; a host that is not loopback needs `--token`
(or `FEAB_MCP_TOKEN`). Client configuration (stdio, `mcpServers` format):

```json
{"mcpServers": {"feab": {"command": "<path to the Python of the FEAB environment>", "args": ["-m", "feab.mcp"]}}}
```

Details, security and the workflow: `docs/mcp/en.md` (Czech: `docs/mcp/cs.md`).

Needs Python 3.11+, numpy, scipy, numba, gmsh; rslab for the direct solver (without it SciPy SuperLU is used - slow);
pyNastran only for reading Nastran OP2 files (optional).

## Tests

```
python -m pytest              # fast: schemas, exact patch tests, gravity, cantilever, heat (exact 1D, Fourier), links, layers
python -m pytest -m ""        # also the whole chain with Gmsh and the compute worker
```


Verification gate (for a report or the thesis): `python -c "from feab.app import Session; print(Session(in_process=True).run('verification'))"`
or the session command `verification` (MCP, window): closed-form and NAFEMS LE1 / LE10 / T1 / FV32 benchmarks solved end to end, the
reference, the FEAB value and the deviation per quantity (CSV with `csv_path`, a report section with
`report(verification=true)`). Every report ends with a reproducibility block (`reproducibility`: versions, project SHA-256,
mesh settings); `parametric_study` tabulates watched results over design points.
## Architecture rules

Tests keep these (`tests/test_layers.py`, `tests/test_architecture.py`); a change that breaks one fails the fast suite.

- **Layers.** `model` -> `analytic` -> `mesh` -> `kernel` -> `discrete` -> `post` -> `backends` -> `analyses` -> `app` -> `mcp` -> `ui` -> `report` -> `cli`:
  an import goes to the same or a lower layer, the lazy ones inside functions and `importlib.import_module("...")` included. Plugins
  (`feab_plugins`) stay above `post` and below `analyses`. FEAB never imports FEA Studio. Every package of `feab/` has its place in the order.
- **The application does not import upwards.** A command that needs a higher layer (`report` draws with the scene of the window) lives
  there (`feab/report/command.py`) and is named in `feab/app/extensions.py`; `import feab.app` registers it, so a window, the MCP
  server, the command line and a test all have the same commands. A module listed there must be above `app`.
- **The window and the report use the session through its public API only.** `feab/ui` and `feab/report` call `Session.run(...)` and the
  documented read methods (`project_data()` = a copy of the project, `state`, `failure`, `results`, `cached_mesh`, `path`, `base`,
  `workdir`, ...; the list is `SESSION_API` in the test). Every change of the project is a command. The live `session.project`, the
  caches and every `_private` attribute are off limits; a front end that needs more gets a documented method on `Session`.
- **No `_private` name is imported across packages.** The name is public or the caller does not use it.
- **One source of numbers.** Safety factors, reactions, the equilibrium verdict, modes and warnings of a result come from `result_overview`
  (`feab/app/results_api.py`): the result panel, the MCP tool and the report show the same rows. The feature fields that name a selection,
  a load case, an analysis, a material or a part are listed once, in `feab/model/refs.py`.
- **Commands.** A module of `feab/app` that defines `@command` is imported by `feab/app/__init__.py`; a command defined twice is an error.
- **No dead names.** `vulture --min-confidence 80` finds no unused import, variable or argument (the test runs it when vulture is installed).

## Plugin

```python
@feature("pressure", "load", "Pressure")
class Pressure(Feature):
    selection: str = field(help="Selection of faces")
    value: float = field(unit="MPa", help="Positive = into the body")

    def discretize(self, ctx):
        ctx.add_load(integrate.pressure(ctx.mesh.nodes, ctx.faces(self.selection), self.value))
```

A module in `feab_plugins/` is found automatically. `@feature(..., physics="thermal")` for heat analyses; a feature that
reads another analysis returns its name from `sources()`. Units: mm, N, t, s, MPa; heat in degC, W, W/m^2, W/(m K), J/(kg K).

## Licence

GPL-3.0-or-later.
