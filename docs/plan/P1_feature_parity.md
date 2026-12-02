# P1 – FEAB beyond FEA Studio (plan, 1. 12. 2026)

Goal: what FEA Studio does and FEAB does not, for everyday analyses and for a thesis. Google Colab: done as a separate
step (examples/colab/FEAB_Colab.ipynb). Order = value for the effort; every item ends with tests, docs and a commit. `[x]` = done (commit in brackets).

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
- [x] edge and point selections (curves and points of the mesh; supports and forces; picked in the viewer: pick mode
      faces / edges / points, also on the geometry preview)

## 2. Results
- [x] load combinations (factors over cases, EN 1990 sets) and envelopes
- [x] results along a path and stress linearization (membrane, bending, peak)
- [x] section force (force and moment through a cut / an interface)
- [x] stress error estimate (Zienkiewicz–Zhu) per element and global
- [x] submodel (cut-boundary displacements from a coarse analysis)
- [x] plasticity assessment (Neuber / Glinka on linear results, allowable checks)

## 3. Thesis support
- [x] verification gate: command `verification` (`feab/app/verification.py`): cantilever (Timoshenko), free and
      restrained thermal expansion, cantilever frequency, Euler column, heat slab, NAFEMS LE10 (0.26 %) and LE1 (0.42 %),
      end to end from the geometry; table + CSV, `report(verification=true)`; NAFEMS T1 (hot spot, 2D plane stress with
      `twod_temperature(parts=...)`, sigma_yy outside from the tangential strain and the normal stress: 0.97 %) and FV32
      (tapered membrane, six frequencies within 0.04 %)
- [x] parametric study: parameters = paths into the project JSON, watched values = paths into the result summaries, grid / zip / explicit design points, table + CSV (command `parametric_study`, `feab/app/study.py`)
- [x] reproducibility block in the report (versions of FEAB + git commit, Python, numpy, gmsh, rslab, ccx; project SHA-256; mesh settings): command `reproducibility`, `feab/app/environment.py`
- [x] Word report (.docx) next to HTML / PDF: `report(docx=true)`, `feab/report/docx.py` (standard library only; opened by Word 16: pages, tables, pictures)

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
- [x] Czech user interface (window texts: menus, toolbars, docks, tree, dialogs, status messages; the help texts of every
      form in `feab/ui/data/cs.json`, checked by a test; `feab/ui/i18n.py`; the method docs exist in cs)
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
- [x] S2 mixed model: done = solids (tet10 / C3D10) and shells (tri6 / S6) in one mesh and one CalculiX analysis
      (shell_static / shell_modal), joint by shared nodes (a hinge about a line joint); beams = the frame members as
      CalculiX B32R (rect / circle / tube / rhs; rigid on shell nodes, stiffeners on shell lines; nu = 0 + true G against
      the knot stiffening; accelerations as *DLOAD GRAV); beam section forces from the integration-point stresses of the
      expanded C3D20R with the CalculiX schemes, moments on beam nodes in the member axes; curved members (B32R on the
      arc), truss members (SPRINGA, one ccx job per case), end releases as spherical hinges; I / U / L / T
      profiles and partial releases (not possible in CalculiX) in the own solver of the mixed model (setting solver
      feab: own tri6 shell element = LST membrane + DKT facets, tet10, exact frame elements of any section and release;
      joint rigid = shell / beam rotations tied to the solid by 1/2 curl u); Nastran export of the beams: CBAR pairs + PBAR (FEAB section values), CROD, MPC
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
