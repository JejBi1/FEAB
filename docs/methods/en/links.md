# Links between analyses

An analysis can take the results of other analyses. There are two kinds of links:
- a feature reads another analysis: its `sources()` returns the name (`temperature_field`);
- an analysis type declares an input role in `INPUTS`, set by the command `link_analysis` (`basis`).

The session solves the sources first (`Session.solve_order`, dependencies first) and refuses a circle at once.
The cache key of an analysis includes the keys of its sources, so a change of a source makes the linked analysis out of date.

## temperature_field

### Purpose
A static (or transient structural) load case takes the nodal temperatures of a heat analysis and gets the thermal strain alpha (T - T_ref).

### Method
dT = T_source(case, time) - T_ref at every node; the thermal forces and stresses follow [kernel: thermal_strain](kernel.md#thermal_strain).
For a transient heat source, T at a time is linear between the two neighbouring output frames.

### Why this option
- The same mesh for heat and stress needs no mapping: the nodal values pass directly.
- A link (not a copied field) keeps the two analyses consistent: the cache key notices every change of the heat analysis.

### Internal procedure
- Fields of the feature: `source` (the heat analysis), `case` (empty = the only one), `time` (empty = the end), `T_ref` 20 degC.
- The session solves the heat analysis first; `Context.input` gives its results to the feature.
- The discrete model carries the nodal dT, so the compute worker needs no access to the heat results.
- A time outside the computed range is an error; a time of a steady analysis is ignored (one frame).
- Time integrations (`transient`, `explicit_dynamics`): `curve` = the change a(t) dT, or `follow_source_time` = the
  temperature of a transient heat source at every structural time (all its frames in the discrete model; memory and
  cost: [transient](analyses_dynamics.md#transient)). A steady source with `follow_source_time` is an error.

### Checks
- The source results must belong to the same mesh, or to another named mesh: then they are interpolated
  ([mesh_transfer](#mesh_transfer)) and the result info records it.
- Unknown case, missing results, a circle of links: error.
- Every material needs alpha.

### Validation
- `tests/test_heat.py::test_heat_to_static_link_through_the_session`: the linked dT equals T - 20 bit for bit; imbalance below 1e-9;
  uniform 120 degC gives u = alpha 100 x to 1e-12 and stress below 1e-6 MPa; a change of the heat analysis makes the static one out of date.
- `tests/test_heat.py::test_transient_link_takes_the_temperature_at_a_time`.
- `tests/test_heat.py::test_circular_links_are_refused`.
- `tests/test_thermal_curves.py::test_a_heat_result_maps_onto_the_nodes_of_an_opened_weld_root`: a heat result of the unsplit
  mesh on a T-joint with opened weld roots; an extra node gets the temperature of its original node (`Context.on_mesh`);
  a uniform 120 degC through the link = `uniform_temperature` to 1e-9.
- `tests/test_thermal_curves.py::test_follow_source_time_maps_every_frame_onto_an_opened_weld_root`.
- `tests/test_session.py::test_heat_to_static_in_worker` (slow, Gmsh and the worker process).

### Sources
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004 (sequential thermomechanical analysis).

## basis

### Purpose
A response analysis (`harmonic`, `random_vibration`, `response_spectrum`) takes the modes of a `modal` analysis as its basis.

### Method
The response analysis copies the elastic modes (phi, lambda, Gamma) of the basis into its discrete model (`_response.attach`).
Rigid modes of a free body are left out. The static correction uses one factor of K with the supports of the basis.

### Why this option
One modal analysis serves several response analyses. A change of the modal analysis (modes, mesh, material) makes the responses out of date through the cache key.

### Internal procedure
- Role `basis`, type `modal` or `shell_modal` (`INPUTS = {"basis": "modal | shell_modal"}`; [shells: shell_response](shells.md#shell_response)); command `link_analysis(analysis, "basis", source)`.
- The info of the result records the number of modes, f_max and the effective masses of the basis.
- The basis must belong to the same mesh; another named mesh is refused ([mesh_transfer](#mesh_transfer)).

### Checks
- The link must point to a `modal` or `shell_modal` analysis. Every link is checked against the type that its
  input names (`INPUTS`), at `link_analysis` and again before the solve (a project file can hold any link).
- The basis must have no displacement on the DOFs that the response analysis holds (the same supports).
- Warning below 90 % of the mass in an excited direction.

### Validation
`tests/test_response.py::test_links_are_checked` (a missing link "needs a link basis", an unknown role "no input");
`test_project_graph_for_the_window` (the link Modal -> H with role basis in the project graph);
`tests/test_session.py::test_a_link_needs_a_source_of_the_named_type` (a static and a twod_modal source are refused).

### Sources
1. R. E. Cornwell, R. R. Craig, C. P. Johnson: On the application of the mode-acceleration method to structural engineering problems. Earthquake Engineering and Structural Dynamics 11 (5), 679-688, 1983.

## supports_inheritance

### Purpose
A response analysis without its own supports uses the supports of its basis.

### Method
When the type declares `INHERIT_SUPPORTS = "basis"` and the analysis has no support, the session discretizes the analysis
with the supports of the linked modal analysis (`Session._solve_discrete`).

### Why this option
The modes are valid only with the supports they were calculated with. A copy by the session removes a source of input errors.

### Internal procedure
- The inherited supports are used for the discretization only; they are not written into the project.
- When the response analysis has its own supports, they are used; `attach` then checks that they are the same as those of the basis.
- The base excitation moves all supported DOFs together (a rigid table).

### Checks
Different supports from the basis: error "the modal basis has other supports than this analysis".

### Validation
All tests of `tests/test_response.py` use inherited supports: the response analyses there have no support of their own.

### Sources
1. R. W. Clough, J. Penzien: Dynamics of Structures, 2nd edition. McGraw-Hill, 1993 (support excitation, relative motion). (not verified)

## base_state

### Purpose
A `buckling` analysis, or a `modal` analysis with stress stiffening, takes the stress state of one load case of a `static` analysis.

### Method
`attach` copies the displacements U of the chosen case (and its nodal temperature change dT with the expansion coefficients, when the
case has one) into the discrete model. The analysis computes K_G from them ([analyses: buckling](analyses_nonlinear.md#buckling)).

### Why this option
- One static analysis serves several stability and frequency analyses. A change of the static analysis makes them out of date through the cache key.
- The displacements (not the averaged nodal stresses) are passed: the stress at the Gauss points is computed again exactly.

### Internal procedure
- Role `base_state`, type `static` (`INPUTS = {"base_state": "static"}`); required for `buckling`, optional for `modal` (`OPTIONAL_INPUTS`).
- Setting `base_case`: the name of the load case; empty = the only case. A text setting (`TEXT_SETTINGS`).
- Supports: `INHERIT_SUPPORTS = "base_state"`: an analysis without supports uses those of the static analysis.
- A static analysis with a temperature change keeps dT in its results and alpha in its info.

### Checks
- The link must point to a static analysis of the same materials, on the same mesh or on another named mesh (the displacements are
  interpolated, [mesh_transfer](#mesh_transfer); refused with bolts, welds or copied contact nodes).
- Several cases without `base_case`, or an unknown case: error with the list of cases.

### Validation
`tests/test_buckling.py::test_base_case_is_chosen_by_name` (lambda linear in the reference load, 1e-9);
`test_session_links_static_to_buckling_and_prestressed_modal` (inherited supports, a missing link, a changed source makes the modal analysis out of date);
`tests/test_prestress.py::test_prestress_of_the_chosen_case`.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23, keywords *STEP (parameter PERTURBATION), *BUCKLE and *FREQUENCY (a linear perturbation step about a static base state).

## named_meshes

### Purpose
A project has more than one mesh of the same geometry. Each analysis names the mesh it uses.

### Method
- `Project.mesh` is the mesh `default`. `Project.meshes` holds the other named meshes (name -> mesh settings).
- `Analysis.mesh` names the mesh of the analysis. The default is `default`.
- The session keeps one generated mesh per name. The key of a mesh is a SHA-256 of the geometry, the settings of that
  mesh and the rules of the selections of its face refinements.
- The cache key of an analysis includes the key of its own mesh only.

### Why this option
- A heat analysis can use a coarse mesh and the stress analysis a fine mesh of the same part.
- A mesh convergence study changes one mesh and keeps the results of the analyses on the other meshes.
- One list of named settings is simpler than a copy of the project for each mesh.

### Internal procedure
- Commands: `add_mesh(name, copy_from, **settings)`, `set_mesh(mesh, **settings)`, `remove_mesh(name)`, `list_meshes`,
  `set_analysis_mesh(analysis, mesh)`; `add_analysis` takes the setting `mesh`.
- A change of one mesh makes out of date only the analyses on that mesh and the analyses that take their results.
- The saved file writes `meshes`, `Analysis.mesh` and the refinement keys only when they are used. A project without them
  is written as before, and an older file loads without a change.
- `Session._mesh` stays as the default mesh for the callers that know one mesh only.

### Checks
- The name `default` cannot be in `meshes`. An analysis with an unknown mesh name: error when the file loads.
- `remove_mesh` refuses the default mesh and a mesh that an analysis uses.
- `add_mesh` refuses a name that is used.

### Validation
- `tests/test_meshes.py::test_a_project_without_named_meshes_is_saved_as_before_and_old_files_load`.
- `tests/test_meshes.py::test_mesh_commands` (states, refusals, the project graph).
- `tests/test_meshes.py::test_heat_to_static_on_two_meshes_equals_the_chain_on_one_mesh`: a change of the default mesh makes the
  two analyses on it out of date; the two analyses on the other mesh stay up to date.

### Sources
1. Gmsh reference manual. https://gmsh.info/doc/texinfo/gmsh.html

## mesh_transfer

### Purpose
A link between two analyses on different meshes moves a nodal field of the source mesh onto the nodes of the target mesh.

### Method
- Every target node is located in a source element. Its local coordinates (r, s, t) come from Newton iterations on the
  isoparametric map x(r, s, t) = sum N_j x_j, started at the linear solution of the corner tetrahedron [1].
- The value at the node is sum N_j(r, s, t) v_j with the 10 tet10 shape functions of the source element.
- The tet10 shape functions reproduce every quadratic polynomial of (r, s, t). On an element with straight edges the map is
  linear, so a linear or quadratic field in x is transferred exactly.

### Why this option
- The interpolation with the shape functions of the source is the field that the source analysis computed. A nearest-node
  copy or an inverse-distance mean is less accurate and is not exact for a linear field.
- Decision per link type:
  - `temperature_field` (heat -> structural): interpolate. A temperature is a continuous nodal field.
  - `base_state` of `modal` and `buckling`: interpolate the DISPLACEMENTS U (and the temperature change dT). The target
    analysis computes the strains, the stresses and K_G again at its own Gauss points. Interpolated nodal stresses are not
    used: they are averaged and not consistent with the target elements. This choice is validated: a static state with an
    exact linear displacement field gives the same frequencies as the same state on the target mesh.
  - `basis` (harmonic, random_vibration, response_spectrum, model_check): refused. Interpolated mode shapes are not
    eigenvectors of the target model; mass and stiffness orthogonality is lost.
  - `source` of `fatigue`: refused. Fatigue evaluates the nodal stresses of its source; the fatigue analysis must use the mesh of its source.
  - `base_state` of the response analyses (the bolt state): refused. It belongs to the discrete model of the basis.
  - A `base_state` with FE bolts, welds or copied nodes of an opened contact: refused. The state belongs to one discrete model.

### Internal procedure
- `feab.mesh.transfer.locate`: a KD-tree on the element centroids gives 8 candidates, then 32, 128 and 512 for the nodes not found.
- A node is inside when its smallest barycentric coordinate is at least -1e-9 (`INSIDE_TOL`).
- A node that no candidate contains is outside the source mesh. It takes the value at the nearest point of the nearest
  candidate element (the nearest point of its corner tetrahedron: vertices, edges, faces). The report counts these nodes
  (`outside_nodes`, `max_outside_distance_mm`) when the distance is above 1e-9 of the mesh size, and the result gets a warning.
- The session keeps one location table per pair of mesh keys (`Session._transfers`).
- `feab.post.mesh_transfer.transfer_results` makes a copy of the heat result (T of all frames, q) or of the static result
  (U, dT; S and vm for information) on the target nodes.
- The result of the target analysis has `info.mesh_transfer` per source: source and target mesh, node counts, outside nodes.
- A source on the same mesh passes without a change (bit for bit as before).

### Checks
- A node farther than 0.5 times the size of its nearest element: error (the meshes do not describe the same geometry).
- A refused link type: error that names the link and tells the user to use the same mesh (`set_analysis_mesh`).
- A heat result or a static result with more rows than its mesh nodes: refused.

### Validation
- `tests/test_meshes.py::test_linear_and_quadratic_fields_are_transferred_exactly`: two different structured tet10 meshes, both
  directions, maximum error below 1e-12 of the field (measured 2.4e-16).
- `tests/test_meshes.py::test_newton_inverse_map_on_a_curved_element`: 200 points of a curved tet10; shape functions to 1e-12.
- `tests/test_meshes.py::test_points_outside_are_projected_with_a_count_and_far_points_refused`: the outside distance is exact (2e-3 mm).
- `tests/test_meshes.py::test_heat_to_static_on_two_meshes_equals_the_chain_on_one_mesh`: heat on a coarse mesh, static on a fine
  mesh, against the same chain on the fine mesh (linear temperature of a bar heated on two faces): U differs by 1.1e-14, S by 1.9e-14.
- `tests/test_meshes.py::test_prestress_from_another_mesh_equals_the_same_mesh`: a bar in tension (exact linear U) as the base
  state of a prestressed modal analysis on another mesh: frequencies equal to 6.5e-16; the prestress changes them by 2.1e-4.
- `tests/test_meshes.py::test_links_that_need_one_discrete_model_are_refused_across_meshes` (basis, fatigue source).

### Sources
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7th edition. Butterworth-Heinemann, 2013 (isoparametric elements). (chapter not verified)
2. C. Ericson: Real-Time Collision Detection. Morgan Kaufmann, 2005 (closest point on a triangle and a tetrahedron). (not verified)
