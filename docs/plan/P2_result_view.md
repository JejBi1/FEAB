# P2 – Result view and window (plan, 4. 12. 2026)

Ideas taken from a look at a browser FE program (results, animation, icons); own designs only. CFD is out of scope.
Order = value for the effort; every item ends with tests, docs and a commit. `[x]` = done.

Architecture rules that every item keeps (`tests/test_layers.py`, `tests/test_architecture.py`):
- what a result holds is decided in `feab.app.results_api` (`describe` -> `ResultView`, `result_overview` -> the tables);
  the window only shows it and reaches the session through `Session.run` and `SESSION_API`;
- numerics of the view without Qt / VTK (colour maps, legend range, phases of an animation) are plain functions with tests;
- texts of the window go through `i18n.tr` with a Czech text in `feab/ui/i18n.py`.

## A. Results and animation
- [x] own icon set (24 x 24 outline, theme colour, high-DPI); test: every icon a button asks for exists
- [x] colour maps of the legend (rainbow, jet, turbo, viridis, blue-white-red, grey) and a scale symmetric about 0
      (`feab/ui/colormaps.py`, `scene.legend_range(symmetric=)`); the legend options in one **Legend** popup
- [x] load path of arc-length and nonlinear static results: `results_api.load_path_rows` -> `ResultView.path`,
      `result_overview["path"]`, the tab Load path (a row shows that state)
- [x] sequence animation of a load path (the states = the cases), step buttons, repeat on / off, the step in the view
- [x] export of the animation (one cycle): animated GIF (Pillow) or PNG frames (`feab/ui/movie.py`)

## B. Layout of the window
- [x] ribbon under the phase bar grouped by purpose (tools, refine, assess, output in the result phase); a command declares
      the result kinds it takes (`@command(results=...)`), the ribbon greys the others with the reason
- [x] dock "Result display" with every view option in one place and Reset (the result toolbar is gone)
- [x] principal stresses S1 S2 S3 and Tresca of static results; components in the axes of a coordinate system
      (`results_api.with_csys`)
- [x] value filter (only the surface that reaches into a range); range and min / max of the surface only
- [x] legend as a card (background, frame) placed right / left / hidden
- [x] compare: a second view with another analysis or case, the same camera, one colour range

## C. Examples
- [ ] start page: new / open / import STEP, recent projects, a gallery of solved examples that open in one click (bolted
      joint VDI 2230, weld, fatigue, EN checks, modal, arc length)

## K. Calculators (choice of the owner: `docs/plan/calculators_checklist.md`)
- [ ] calculator window as a ribbon (groups, icon over the full label, scrolls when narrow) with the 18 chosen calculators;
      the other 12 hidden from the ribbon (still in `calculate`)
- [ ] new: key and spline (DIN 6892), pins, rivets, flange (EN 1591 simplified), critical speed of a shaft, shaft
      (DIN 743), rolling bearings (ISO 281), fatigue without a mesh (S-N, Goodman / Haigh, Miner), hardness conversion

## L. Leftovers of P1 (README "Not yet")
- [ ] sequence memory of the hysteresis loops in strain-life
- [ ] contact pressure on an open weld root
- [ ] arc-length control of the CalculiX nonlinear_static (plasticity, contact)

## D. Analysis features
- [ ] mesh import (.inp, .bdf, .msh) and geometry IGES / STL
- [ ] hex20 / wedge15 elements (CalculiX)
- [ ] hyperelastic materials and creep (CalculiX)
- [ ] fracture mechanics (K_I, J integral, Paris)
- [ ] adaptive refinement driven by the Zienkiewicz-Zhu estimate
