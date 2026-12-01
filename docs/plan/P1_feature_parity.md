# P1 – FEAB beyond FEA Studio (plan, 1. 12. 2026)

Goal: what FEA Studio does and FEAB does not, for everyday analyses and for a thesis. Google Colab is a separate step (not
here). Order = value for the effort; every item ends with tests, docs and a commit. `[x]` = done (commit in brackets).

## 0. Leftovers of the clean-up
- [x] one evaluation of the selection rules (`feab.discrete.point_rules`, `selection_tris`, `selection_face_ids`); the three
      callers keep their behaviour (triangles / whole preview faces / single shell nodes) as explicit options
- [x] architecture test: `getattr(session, "_x")`, parameters of any name given the session, helpers of `feab.app` given the
      session (`SESSION_HELPERS`)
- [x] pytest crash at exit (exit 139 after a green run): Qt widgets in reference cycles freed after the QApplication;
      `tests/conftest.py` frees them at the end of the session

## 1. Model input (what blocks real parts today)
- [x] coordinate systems (rectangular, cylindrical) in the project, referenced by supports, loads and materials
- [x] orthotropic materials (E1 E2 E3, nu12 nu13 nu23, G12 G13 G23) oriented by a coordinate system (CalculiX ANISO,
      Nastran MAT9; expansion stays isotropic)
- [x] remote force and moment (distributing, RBE3-like) on a face selection
- [x] supports in local axes: cylindrical support (radial / tangential / axial), displacement in a coordinate system
      (constraint equations with offsets)
- [x] remote support / remote displacement (rigid face + reference point with prescribed components); rigid remote force
- [x] elastic support (surface springs: normal and tangential stiffness per area)
- [x] loads: rotation (centrifugal), hydrostatic and linearly varying pressure, bearing load
- [x] point mass and surface (non-structural) mass
- [x] edge and point selections (curves and points of the mesh; supports and forces; picking them in the viewer is still open)

## 2. Results
- [x] load combinations (factors over cases, EN 1990 sets) and envelopes
- [x] results along a path and stress linearization (membrane, bending, peak)
- [x] section force (force and moment through a cut / an interface)
- [x] stress error estimate (Zienkiewicz–Zhu) per element and global
- [x] submodel (cut-boundary displacements from a coarse analysis)
- [x] plasticity assessment (Neuber / Glinka on linear results, allowable checks)

## 3. Thesis support
- [ ] verification gate: benchmark cases (NAFEMS LE1, LE10, FV32, T1 ..., analytic) with the reference, the FEAB value and
      the deviation, one table for the report
- [ ] parametric study: parameters = fields of the schema, watched values = results, a table of design points, CSV
- [ ] reproducibility block in the report (versions of FEAB, numpy, gmsh, rslab, ccx; project hash; mesh settings)
- [ ] Word report (.docx) next to HTML / PDF

## 4. Nonlinear and special (CalculiX module)
- [x] nonlinear buckling with an imperfection (scaled buckling mode) and the limit load (last converged increment, load path)
- [x] arc-length (Riks) control (not in CalculiX 2.23): own solver, analysis type `arc_length` (total Lagrangian tet10, St. Venant-Kirchhoff, Crisfield)
- [x] compression-only support (contact with a generated rigid ground, foundation modulus, gap, friction)
- [x] contact of bolted parts (separation): FE bolts and constraint equations in the CalculiX deck, preload step + locked elongation
- [x] interference fit (contact `interference`, CalculiX *CLEARANCE)
- [x] thermal contact conductance between parts (own heat kernel, non-matching meshes, steady and transient)
- [x] cyclic symmetry (own kernel, nodal diameter 0; projection onto tri6 faces, non-matching cuts)

## 5. Modules
- [x] EN 1993-1-1 member checks (frames): `steel_check` (class, 6.2, 6.3.1, 6.3.2 with C1, 6.3.3 Annex B; not class 4)
- [x] margins of safety (ECSS-E-ST-32-10) table over parts and cases (command `margins`, S7)
- [x] topology optimization (SIMP on the own kernel): analysis type `topology`
- [x] 3D printing (FDM wall / infill model): calculator `fdm_print` -> orthotropic material
- [x] geometry replacement that keeps the set-up (faces matched by position, normal and area: `replace_geometry`)
- [x] Czech user interface (window texts: menus, toolbars, docks, tree, dialogs; `feab/ui/i18n.py`; the method docs exist in cs)
- [x] installer (Windows): `Install FEAB.bat` + `installer/install.py` (venv, extras, modules, launchers, Start menu, doctor)

## 6. Stand-alone calculators (no mesh, `calculate`)
- [x] snap-fit (cantilever hook: deflection, strain, mating and release force)
- [x] press fit as a calculator check of the FE interference fit (exists as `press_fit`; add the assembly force, temperature)
- [x] friction (inclined plane, wedge, screw, belt: Euler-Eytelwein)
- [x] convection (film coefficient of plates, cylinders and channels: Nusselt correlations)
- [x] damping (loss factor, Q, half-power bandwidth, Rayleigh alpha / beta from two frequencies)
- [x] drop (drop height -> impact velocity, energy, the equivalent static load and the half-sine shock)

## 7. Geometry handling
- [x] imprints (a circle / rectangle embedded in a face, `MeshSettings.imprints`, selection rule `sphere`)
- [x] hide and ignore parts (shown / not meshed / not solved, without editing the STEP): `set_part_state`

## S. Thesis: a small satellite, FEAB vs a commercial solver (Nastran)
Priority over sections 4-7. A satellite is panels, PCBs, a frame, bolted joints and units modelled as masses; the comparison
needs the same model in both programs and the evaluation of ECSS.
- [x] S1 point mass on a reference point carried by RBE3 / RBE2 (CONM2: mass, inertia tensor, offset) and non-structural mass
      per area
- [~] S2 mixed model: done = solids (tet10 / C3D10) and shells (tri6 / S6) in one mesh and one CalculiX analysis
      (shell_static / shell_modal), joint by shared nodes (a hinge about a line joint); open = beams in the mixed model,
      a rotation-stiff shell-solid coupling, the mixed model in the own kernel
- [x] S3 tied (bonded) contact of non-conforming meshes (node-to-surface equations, the gap tolerance)
- [x] S4 layered shells (PCOMP: plies, first-ply failure; flat parts; a sandwich core = an isotropic or orthotropic ply)
- [x] S5 Nastran export: done = reference points, MPC, FE bolts, springs and masses (exact mode cards, MYSTRAN round
      trip), shells (CTRIA6, PSHELL / PCOMP + MAT8, ZOFFS, local axes CD; comparison in the grid axes), SOL 111 / 108 harmonic
      (FREQ = the FEAB points, base as the FEAB inertia load, RLOAD1 / TABLED1, damping cards; OP2 curves and envelopes);
      random (one subcase per random_base, RANDPS / TABRND1; RMS integrated from the OP2 transfer functions as FEAB)
- [x] S6 comparison on own meshes of both programs: displacements and MAC on the mapped grids, mass / CG / inertia
      (GRDPNT MO against R^T M R), section and interface forces (GPFORCE of the same mesh, sign read from the file). Plan: (whole-procedure verification: mass, CG, frequencies by MAC on mapped
      points, interface forces, peak stresses away from singularities)
- [x] S7 margins of safety ECSS-E-ST-32-10 (FOSY, FOSU, model factor, KQ; quasi-static g loads in three axes and their
      combinations; MoS table over parts and cases)
- [x] S8 model checks ECSS-E-ST-32-03 next to NASA-STD-5002B (unit temperature test, free-free, effective mass >= 90 %)
- [x] S9 sine analysis: resonance search, probe curves against the qualification level, notching
- [x] S10 bolted joints of the satellite: separation of the clamped parts (ECSS-E-HB-32-23)
