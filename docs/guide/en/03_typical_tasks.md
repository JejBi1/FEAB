# 3. Typical tasks

[Guide contents](../README.md) · Previous: [2. First analysis](02_first_analysis.md) · Next: [4. Calculators and materials](04_calculators_materials.md)

Every task starts like the [first analysis](02_first_analysis.md): geometry, material, selections. This chapter tells only
what is different. The words in `this type` are the names in the commands and in the project file; the window shows plain
names and gives these in the tooltip ([Forms](09_window.md#forms)).

## Which analysis

Choose it in the field **Type** of the **Analysis** form. To change its settings, click the analysis in the tree.

| I want to know | Type in the window | Key | Section |
|---|---|---|---|
| stress and deflection under a constant load | Statics | `static` | [chapter 2](02_first_analysis.md) |
| temperatures, steady or over time | Steady heat conduction, Transient heat conduction | `heat`, `transient_heat` | [Thermal stress](#thermal-stress-heat--statics) |
| natural frequencies and mode shapes | Natural frequencies | `modal` | [Modal analysis](#modal-analysis) |
| whether the model is sound: mass, free motions, strain energy, 1 g | Model check | `model_check` | [theory](../../methods/en/analyses_dynamics.md#model_check) |
| response to a sine | Harmonic response | `harmonic` | [Responses](#responses-harmonic-random-vibration-shock) |
| response to random vibration | Random vibration | `random_vibration` | [Responses](#responses-harmonic-random-vibration-shock) |
| response to a shock spectrum | Response spectrum | `response_spectrum` | [Responses](#responses-harmonic-random-vibration-shock) |
| motion over time: a pulse, an impact, a drop | Transient, Explicit or Nonlinear dynamics | `transient`, `explicit_dynamics`, `nonlinear_dynamic` | [Dynamics over time](#dynamics-over-time) |
| the load at which the part buckles | Buckling | `buckling` | [Buckling](#buckling) |
| plasticity, contact, preloaded bolts | Nonlinear statics | `nonlinear_static` | [Nonlinear statics](#nonlinear-statics-plasticity-contact-preloaded-bolts-calculix) |
| an elastic limit point, snap-through | Arc length (large deformation) | `arc_length` | [Nonlinear statics](#nonlinear-statics-plasticity-contact-preloaded-bolts-calculix) |
| life under a repeated load | Fatigue | `fatigue` | [Fatigue](#fatigue) |
| thin sheet structures | Shell statics, Shell natural frequencies | `shell_static`, `shell_modal` | [Shells](#shells) |
| frames and trusses without a mesh | Frame statics, natural frequencies, buckling | `frame_static`, `frame_modal`, `frame_buckling` | [Frames and trusses](#frames-and-trusses) |
| a section or a rotational part | 2D statics, 2D natural frequencies | `twod_static`, `twod_modal` | [2D sections](#2d-sections-and-axisymmetry) |
| where to leave material | Topology optimization | `topology` | [Topology optimization](#topology-optimization) |

The assessments work on a solved analysis: [welds and bolts](#welds-and-bolts-assessments), [cracks](#cracks-crack_assessment).
The theory of each type is in [docs/methods](../../methods/README.md).

## The model and the analyses in the schematic

![Model and analysis cards in the schematic](../images/en/window_schematic.png)

In the **Analysis Schematic** phase the card **Model** on the left has the geometry, the materials and one row per mesh.

1. Prepare the model. Click **Geometry**, **Materials** or a mesh to open its settings. When the geometry or the material is
   missing, the click offers the STEP import or a new material.
2. Right-click the row of a mesh > **Add analysis on the mesh ...**. A dashed line joins each analysis with its mesh.
3. To change the mesh of an analysis, drag the row of the mesh onto its card (or right-click the card > **Use the mesh**).

The menu of the card also has **Add mesh...** and **Mesh all**.

## Linked analyses

Some analyses take the result of another analysis. Make the link in the **Analysis Schematic** phase:

1. Drag the card of the source analysis onto the card of the target analysis, or
2. right-click the target card > **Link from** > the source (role).

| Role | Source | Target |
|---|---|---|
| `base_state` (prestress) | `static` | `modal`, `buckling`, the responses |
| `basis` (modal basis) | `modal` or `shell_modal` | `harmonic`, `random_vibration`, `response_spectrum`; optional for `model_check` |
| `source` | `static` or `random_vibration` | `fatigue` |
| `imperfection` | `buckling` or `modal` | `nonlinear_static` |

A solve of the target first solves the sources that are not up to date. The temperature of a `heat` analysis does not go
through the schematic: it is the load `temperature_field` (see below).

## Thermal stress (heat → statics)

![Thermal to static coupling diagram](../images/en/sketch_thermal_coupling.png)

1. Analysis `heat` (steady) or `transient_heat` (over time; `end_time` and `dt` are required, also `theta`, `frames`,
   `initial_temperature`).
2. Thermal boundary conditions (in the Supports group): `temperature`, `convection` (`h` in W/(m² K), `ambient`), `radiation`.
   Loads: `heat_flux`, `heat_flow`, `heat_generation`.
3. The material needs `k` (and for `transient_heat` also `rho` and `cp`).
4. Analysis `static` of the same parts. Load `temperature_field`: `source` = the heat analysis, `time` (transient; empty =
   the end), `T_ref` = the temperature without thermal strain (20 °C).
5. Supports of the statics. The material needs `alpha`.
6. Solve the statics. The heat analysis is solved first by itself.

Uniform heating without a heat analysis: the load `uniform_temperature` (`T`, `T_ref`, `parts`).

**Sunlight and infrared (two bands)**

- Sunlight: the load `solar_load` (`selections`, `absorptivity`, `direction` in which the light travels, `flux`), with
  shadows and optional `reflections`.
- Infrared: the supports `radiation` or `cavity_radiation` with their own `emissivity`.
- Hot case and cold case: two load cases or two analyses.

**A spacecraft on an orbit** (optional module `feab-space`)

- The load `orbit_load` gives the Sun with the eclipse, the albedo and the infrared of the planet on the outer faces
  (`selections`, `absorptivity`, `emissivity`, the table `points` in the axes of the model, `period`).
- `transient_heat` follows the orbit, `heat` takes the mean of a revolution.
- Add the support `radiation` with an ambient of -270 °C.
- The table can come from a report of GMAT: **Tools > Model Setup > Import GMAT Orbit**.

**Temperature-dependent material**

- In the material dialog fill in **Temperature dependence** > **Temperature table**: rows of T and any of E, nu, alpha, k,
  cp, Re, Rm. The values are linear between the rows and constant beyond the ends.
- Where an analysis type does not use the table, the setup check and the result warn (`temperature_table`). Coverage per
  type: [kernel.md](../../methods/en/kernel.md#temperature_dependent_material).

Example: **Heated plate** on the start page.

Typical mistakes:

- No `alpha` in the material → error `material_property`.
- No way for the heat to leave → error `no_support`. A thermal problem needs a temperature, convection or radiation.
- Statics held more than needed: the restraint causes stresses that are not there. Support the part statically determinate.

## Modal analysis

1. Analysis `modal`, setting `modes` (default 10). The material needs a density.
2. Supports as the real fixing. No supports = a free body: the first 6 modes are rigid (0 Hz); the check reports it as the
   note `free_free`.
3. Results: the **Modes** table (frequency, effective mass per axis, cumulative sum), the animated mode shape.
4. Prestressed structure: link a `static` as `base_state`, setting `base_case` = the load case.

Check: the cumulative effective mass in the excited direction should reach at least 90 %. Else raise `modes`.

## Responses: harmonic, random vibration, shock

All three need a modal basis: link a `modal` as `basis`. They use the supports of the modal analysis.

| Type | Excitation (load) | Main settings |
|---|---|---|
| `harmonic` | `sine_base` (`direction`, `g` or `table` [Hz, g]) or forces | `f_min`, `f_max` (required), `points`, `damping` (0.01), `method` `modal` / `direct` |
| `random_vibration` | `random_base` (`direction`, `psd` [Hz, g²/Hz]) | `damping`, `f_min`, `f_max`, `points` |
| `response_spectrum` | `shock_base` (`direction`, `srs` [Hz, g]) | `combination` `srss` / `cqc`, `damping` (0.05) |

The tables are interpolated log-log. A **Probe** (Setup phase > **Probe**) gives the response at a point or the mean over
a selection: transmissibility (harmonic), response PSDs with RMS and 3-sigma (random), peaks (shock). The curves are in
**Plots**. Only the analyses that record probes have them (harmonic, random vibration, response spectrum and the ones in time); in a static analysis read
the values with the **Probe** button over the view. Sine assessment (resonances, Q, margin to a limit): Results phase > **Sine**.

Typical mistake: a basis with too few modes. The analysis warns when the basis carries less than 90 % of the mass in an
excited direction.

## Buckling

1. A `static` with a compressive load.
2. Analysis `buckling`, link the `static` as `base_state`, settings `base_case` (which case), `modes` (4).
3. Result: the load factors (critical multiples of the load) in the **Modes** table and the buckling shapes.

A factor of 3 means buckling at three times the load. Linear buckling knows no imperfection and no plasticity: for slender
thin-walled parts use `nonlinear_static` with an imperfection (link `imperfection`, settings `imperfection_mode`,
`imperfection_amplitude`). Without compression the analysis stops with the error "no compression".

## Nonlinear statics: plasticity, contact, preloaded bolts (CalculiX)

Analysis `nonlinear_static` (needs CalculiX).

- **Plasticity**: a material with `Re` and `plastic_Et` (bilinear) or a `plastic_curve` table; setting `plasticity` = 1.
  Results U, S, PEEQ (plastic strain).
- **Large deformation**: `nlgeom` = 1.
- **Sequence of steps**: `sequence` = `Case*factor, ...` (for example load, unload, reload).
- **Contact**: **Assembly** phase > **Connection** > `contact`: `slave` and `master` (face selections; slave = the finer
  mesh) or `parts`, friction `mu`, `interference` (> 0 press fit, < 0 clearance). Results: contact pressure, opening, slip.
- **Compression-only support**: `compression_only_support` (a base that does not pull).
- **Preloaded bolt**: **Connection** > `bolt`: `head` and `nut` (selections of the bearing faces), `d`, `bolt_class`
  (8.8 ...), `preload` = F_V in N. The analysis adds the preload case (`preload_case`, default `Bolt preload`).
- Increment control: `initial_increment`, `min_increment`, `max_increment`, `max_increments`.

Results: the **Load path** table (load factor, largest |u|, convergence), playing the states, equilibrium of RF against
the loads.

Typical mistakes:

- A material without `Re` stays elastic (warning `material_property`).
- A first increment that is too large does not converge. Lower `initial_increment`.
- Contact without a support in the tangential direction is a mechanism until the contact closes. Add a little friction or a
  support in that direction (not `elastic_support`: the nonlinear analyses refuse it).

CalculiX has no arc-length method. An elastic limit point is solved by the type `arc_length` (example **Limit point** on the
start page).

## Welds and bolts (assessments)

![Preloaded bolt and fillet weld sketch](../images/en/sketch_bolt_weld.png)

**Bolts** (a `static` with a `bolt` connection):

1. **Assembly** phase > **Connection** > `bolt` (see above), solve the `static`.
2. **Results** phase > **Bolts** = the assessment by VDI 2230 (thread, class, preload of the model, forces from the mesh).
3. Margins by ECSS-E-HB-32-23 (module `feab-space`): **Tools > Assessments > Bolt Margins (ECSS)** (separation, slip, yield,
   ultimate).

**Welds** (a `static` with a `weld` connection):

1. Two parts that touch on a common face.
2. **Connection** > `weld`: `parts` = (attached part A, base part B), `a` = the throat (butt weld: the thickness),
   `lines` (a polyline [[x, y, z], ...]) or `edges` (the common edge of two face selections), `type` `fillet` / butt.
3. Solve the `static`, then **Results** > **Welds** (EN 1993-1-8 directional method, optional EN 1993-1-9 / IIW fatigue and
   the IIW structural hot-spot stress).

The weld root is open by default (`open_root`): the parts are bonded only in a strip along the weld.
An analytic check without FE: the calculators **Bolted joint**, **Bolt group**, **Welds** ([chapter 4](04_calculators_materials.md)).

## Fatigue

The analysis type `fatigue` and the load `load_history` come with the optional module `feab-fatigue`.

1. A `static` with load cases (for example unit forces).
2. Analysis `fatigue`, link the `static` as `source`.
3. Loads `load_history` = one channel per case of the statics: `load_case`, `shape` `table` (points (time, factor)) or
   `sine` (`amplitude`, `mean`, `cycles`). The channels add up.
4. Material: the S-N curve `fatigue_SD`, `fatigue_ND`, `fatigue_k` (group **Fatigue S-N curve**); for steels without it
   FEAB uses an ESTIMATE from Rm.
5. Settings: `blocks` (required number of blocks), `equivalent` (`signed_von_mises`, `max_principal`, `critical_plane`),
   `mean_stress` (`goodman`, `gerber`, `none`), `life_model` (`stress_life`, `strain_life`).
6. Results per node: damage, life in blocks, safety on the stress.

Spectral fatigue: source `random_vibration`, setting `exposure_s` (exposure time), method `dirlik`.
Example: **Fatigue of a cantilever**.

Typical mistake: fatigue from a singular peak (a fixed edge, a sharp corner). Assess places away from singularities
([chapter 5](05_checking_results.md#singularities)).

## Cracks (`crack_assessment`)

Crack assessment in the style of BS 7910 Option 1 FAD with Paris growth (optional module `feab-fracture`). On a solved `static`, tet10 mesh.

1. **Results** phase > **Crack** (dialog **Crack Assessment (BS 7910 FAD, Paris)**).
2. `start` = the point on the surface where the crack starts, `end` = the point on the opposite surface (the stress
   classification line through the wall).
3. `K_mat` = fracture toughness in MPa√m, `a` = depth, `c` = half length (mm).
4. `geometry` (`plate`, `cylinder`, `bar`, `hole`) and `crack` (`surface`, `embedded`, `corner`, `through`, `edge`,
   `circumferential`). For a cylinder `Ri`, `location`, `orientation`.
5. Growth: `C`, `m`, `dK_th`, `cycles_per_block`, `design_blocks`, the range from `case` and `case_min` or `range_factor`.
6. **Run**. Result: K_r, L_r, the load factor to the FAD line, the critical size, the growth in a and c.

Re and Rm come from the material of the part when you do not give them. The solutions have validity limits; the result
lists them.

## Shells

1. A STEP with surface parts (faces without a solid).
2. Tree **Parts** > the part > `shell_thickness` (mm; 0 = not a shell), `shell_offset` (0 mid, 0.5 top, -0.5 bottom). **Apply**.
3. Analysis `shell_static` or `shell_modal`. Setting `solver`: `feab` (default, own element) or `calculix` (S6).
4. Supports `shell_support` (`type` `fixed`, `pinned`, `symmetry`, `roller`), loads `shell_pressure` (positive against the
   surface normal), `shell_force`, `shell_moment`, `shell_acceleration`.
5. Layered (composite) plates: **Tools > Model Setup > Shell Layup (PCOMP)...**; failure criterion `failure_criterion`
   (`tsai_wu`, `tsai_hill`, `max_stress`).

**Temperatures and vibration of shells**

6. Heat: `heat` and `transient_heat` take the same surface parts (material `k`). `convection` and `radiation` have `side`:
   `top` (the side of the normal), `bottom` or `both`. A panel in space usually needs `both`.
7. Thermal stress: in `shell_static` add the load `temperature_field` (`source` = the heat analysis).
8. Vibration: solve `shell_modal`, add `harmonic`, `random_vibration` or `response_spectrum` and link it to `shell_modal`
   (role `basis`). The von Mises stress is the larger one of the two surfaces. A probe shows the stress of the top surface.

Shells with solids in one model: surface parts beside solids, joined by shared nodes. Beams join with the setting `beams` = 1.

Typical mistakes: thickness 0 (the part is no shell; `shell_thickness` in the check); a pressure with the opposite sign
because of the face normal.

## Frames and trusses

A frame model needs no geometry and no mesh.

1. **Tools > Model Setup > Frame Editor (Nodes & Members)...**: **Nodes**, **Sections** (**EN Profile** or **Shape** with
   dimensions; **Choose...** or a double click opens the section picker with sketches), **Members** (**Start**, **End**).
   A curved member: **Add arc...** (start, end, rise of the middle, radius or a semicircle and the side it bulges to), or a
   point of the arc between the ends in the column **Arc through x, y, z**.
2. Analysis `frame_static` (`frame_modal`, `frame_buckling`).
3. Supports `frame_support` (`node`, `fixed` = held components ux uy uz rx ry rz, `springs`), loads `node_load`,
   `member_load` (`q`, `axes` `global` / `local`), `member_temperature`, `frame_acceleration`.
4. Results: diagrams N, V, T, M and displacements.
5. EN 1993-1-1 member checks: **Results** phase > **Steel** (= **Tools > Assessments > Steel Check (EN 1993-1-1)**).

Example: **Portal frame**. Typical mistake: a frame without a rotational support is a mechanism; FEAB names the node.

## 2D sections and axisymmetry

1. A STEP with planar faces in the x-y plane. Axisymmetric: x = r ≥ 0, the y axis = the axis of rotation.
2. Analysis `twod_static` or `twod_modal`, setting `kind` (required): `axisymmetric`, `plane_stress`, `plane_strain`;
   `thickness` for the plane kinds.
3. Supports `twod_support` (`type` `fixed`, `symmetry`, `roller`), loads `twod_pressure`, `twod_force` (on edges),
   `twod_acceleration`, `twod_rotation`, `twod_temperature`.
4. Results: displacements, stresses (axisymmetric: sigma_r, sigma_z, sigma_theta, tau_rz), reactions as totals over the
   circumference or the thickness.

Typical mistakes: geometry outside the x-y plane; an axisymmetric model with negative x. Solids, shells and 2D are not mixed.

## Hexahedral hex20 mesh

**When**: parts that can be meshed structured (blocks, extrusions), thin walls in bending: fewer nodes and smoother
stresses than tet10.

1. Tree **Meshes** > the mesh > `element` = `hex20`. Every volume must be a block of 6 faces (hexahedra) or 5 faces
   (wedges). Otherwise meshing names the volume and stops with an error.
2. Analysis `static`, `modal`, `nonlinear_static` or `nonlinear_dynamic`. CalculiX solves all of them.

**Limits**

- No connections (bolts, welds, contacts, tied faces), refinement spheres, face sizes or imprints. Never mixed with tet10.
- These need a tet10 mesh and say so: heat, responses, buckling, topology and the other types of the own kernel; the error
  estimate, refinement, convergence, paths, section forces; the crack, bolt and weld assessments; the cross-check.
- The mesh quality check (Jacobian ratio) is for tet10 only.

## Topology optimization

1. A solid, supports and loads as for statics.
2. Analysis `topology`. Settings: `volume_fraction` (the kept volume fraction, 0.4), `penalty` (3), `filter_radius`
   (0 = automatic), `iterations` (60), `keep_boundary` (1 = elements at supports and loads stay solid).
3. Result: the field `density [-]`. To see the layout use **Value filter** > **Show only from** 0.5.

The result is a proposed material layout, not a finished part. Model the new shape in CAD and check it with statics.
Typical mistake: a coarse mesh gives a checkerboard; use a finer mesh or a larger `filter_radius`.

## Dynamics over time

| Type | Key | Use it for | Solver |
|---|---|---|---|
| Transient dynamics | `transient` | slow events, a load that changes over time | own, implicit, linear |
| Explicit dynamics | `explicit_dynamics` | short events: a pulse, a shock, wave travel | own, explicit, linear |
| Nonlinear dynamics | `nonlinear_dynamic` | a drop or an impact with plasticity, large deformation or contact | CalculiX |

1. The material needs a density.
2. Set the end of the time `end_time` and the step: `dt`, or `time_step` in `nonlinear_dynamic`. Explicit dynamics splits
   `dt` by itself below its stable limit.
3. Add the loads. Without a time curve a load acts at full value from t = 0. With **Time curve** (`curve`: table, ramp, sine,
   half sine) it follows the curve.
4. Excite the base with `base_acceleration_history` (`transient`, `explicit_dynamics`), or give a part a velocity at t = 0
   with `initial_velocity` (`nonlinear_dynamic`).
5. Play the result with the bar below the view. A **Probe** draws the history of a point in **Plots**.

The load `load_history` does not belong here: it is a channel of a [fatigue](#fatigue) analysis.

## Other supports, loads and connections

| Window label | Key | When to use |
|---|---|---|
| Prescribed displacement | `displacement` | Imposed displacement `ux`, `uy`, `uz` on a selection (optionally in a local `csys`). |
| Cylindrical support | `cylindrical_support` | Cylindrical faces: holds `radial`, `tangential` or `axial` direction via `csys`. |
| Remote support (rigid) | `remote_support` | Rigidly couples a face selection to a remote `point` with held components `ux..rz`. |
| Remote displacement in a load case | `remote_displacement` | The value of held components of a `remote_support` (same selection and point) in the steps of one `nonlinear_static` case: a lift 0 → 5.5 mm. |
| Prescribed displacement in a load case | `case_displacement` | The value of components held by a `displacement` support in the steps of one `nonlinear_static` case. |
| Shell prescribed displacement | `shell_displacement` | Imposed translations and rotations `ux..rz` on shells. |
| Elastic support (surface springs) | `elastic_support` | Springs under a face (`k_normal`, `k_tangential` in N/mm³): a foundation, a rubber pad, a neighbouring structure. |
| Remote force and moment | `remote_force` | A force `F` and a moment `M` at a remote `point`, carried to a face selection. |
| Rotation (centrifugal) | `rotation` | Centrifugal load of parts turning about an axis (`speed` in rpm, `axis`, `axis_point`). |
| Hydrostatic pressure | `hydrostatic_pressure` | Fluid pressure increasing with depth (`fluid_density`, `surface_point`, `gravity`). |
| Bearing load | `bearing_load` | Radial force `F` distributed as a cosine over the loaded half of a cylindrical bore. |
| Surface (non-structural) mass | `surface_mass` | Added mass on a face (`per_area` or total `mass`) for modal and dynamic analyses. |
| Point mass | `point_mass` | Concentrated mass `m` and inertia at a point coupled to a face selection. |
| Base acceleration history | `base_acceleration_history` | Time-history base excitation (`direction`, `table` [s, g]) for `transient` and `explicit_dynamics`. |
| Initial velocity | `initial_velocity` | Velocity `v` of parts or of a selection at t = 0, only for `nonlinear_dynamic`. |
| Temperature as a function of position | `temperature_expression` | Spatially varying temperature given by a formula `expression` (e.g. `20 + 0.5*z`). |
| Thermal contact conductance | `contact_conductance` | Heat transfer across a contact pair `slave`–`master` with conductance `h`. |
| Radiation between faces (cavity) | `cavity_radiation` | View-factor radiation inside a closed or open cavity (`selections`, `emissivity`). |
| Sunlight (solar band) | `solar_load` | Absorbed sunlight with shadows and reflections (`selections`, `absorptivity`, `direction`, `flux`). |
| Orbital heating | `orbit_load` | The Sun with the eclipse, albedo and infrared of the planet (`selections`, `absorptivity`, `emissivity`, `points`, `period`). |
| Tied (bonded) contact | `tied` | Bonds two faces with non-conforming meshes (`slave`, `master`, `tolerance`). |
| Cyclic symmetry | `cyclic_symmetry` | Solves one sector of a rotationally periodic structure (`low`, `high`, `sectors`). |
| Submodel boundary | `submodel_boundary` | Maps displacements from a global analysis (`source`, `case`) onto cut faces of a submodel. |
