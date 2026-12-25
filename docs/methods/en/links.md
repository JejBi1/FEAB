# Links between analyses

An analysis can take the results of another analysis. The link is a field `source` of a load or a support, or a role
that the command `link_analysis(analysis, role, source)` sets. An empty `source` removes the role.

| Link | From | To | What is passed | Source on another mesh |
|---|---|---|---|---|
| load `temperature_field` | `heat`, `transient_heat` | structural analyses with load cases | nodal temperatures of a case at a time | interpolated |
| support `submodel_boundary` ([results](results.md#submodel_boundary)) | `static` | the submodel | displacements of a case on the cut faces | interpolated |
| role `basis` | `modal`, `shell_modal` | `harmonic`, `random_vibration`, `response_spectrum` (required) | modes | refused |
| role `basis` | `modal` | `model_check` (optional) | effective masses, highest frequency | refused |
| role `base_state` | `static` | `buckling` (required), `modal` (optional) | displacements and temperature change of a case | interpolated, not with bolts, welds or opened contacts |
| role `base_state` | `static` | `harmonic`, `random_vibration`, `response_spectrum` (optional) | static state of the FE bolts | refused |
| role `imperfection` | `buckling`, `modal` | `nonlinear_static` (optional) | shape of a mode | refused |
| role `source` | `static`, `random_vibration` | `fatigue` (module feab-fatigue) | nodal stresses, spectral moments | refused |

For every link:
- The session solves the sources first.
- A change of a source makes the linked analysis out of date.
- A circle of links is refused at once.
- The type of the source is checked by `link_analysis` and again before the solve, because a project file can hold any link.
- How a field moves to another mesh: [mesh_transfer](#mesh_transfer).

## temperature_field

### Purpose
A structural load case takes the nodal temperatures of a heat analysis and gets the thermal strain alpha (T - T_ref).

### Method
In every node

```
dT = T_source(case, time) - T_ref
```

The thermal forces and stresses follow [kernel: thermal_strain](kernel.md#thermal_strain).

| Field | Meaning |
|---|---|
| `source` | the heat analysis |
| `case` | its load case; empty = the only one |
| `time` | time of a transient source; empty = the end; linear between two output frames |
| `T_ref` | temperature without thermal strain, default 20 degC |
| `curve` | the change acts as a(t) dT |
| `follow_source_time` | the temperature of the source at every structural time; after its end the last frame holds |

The last two are for `transient` and `explicit_dynamics` ([memory and cost](analyses_dynamics.md#transient)).
`follow_source_time` excludes `curve` and `time`.

### Why this option
A link, not a copied field, keeps the two analyses consistent. On one mesh the nodal values pass directly.

### Internal procedure
The discrete model of the structural analysis carries the nodal dT, with `follow_source_time` all frames of the source.
The compute worker therefore does not need the heat results.

### Checks
- Every material needs alpha.
- A `time` of a steady source is ignored: it has one frame.
- Refused: an unknown case, missing results, a time outside the computed range, `follow_source_time` with a steady source.
- `topology` and `arc_length` refuse a temperature change. `nonlinear_dynamic` refuses one that changes over time.

### Validation

| Case | Deviation or result |
|---|---|
| linked dT against T - 20 | equal bit for bit |
| uniform 120 degC: imbalance | below 1e-9 |
| uniform 120 degC: u = alpha 100 x | 1e-12 |
| uniform 120 degC: stress | below 1e-6 MPa |
| T-joint with opened weld roots, heat on the mesh without the split: uniform 120 degC against `uniform_temperature` | 1e-9 |

- The first four rows, the temperature at a time, the out-of-date state and a circle of links: `tests/test_heat.py`.
- The weld roots, also with every frame of `follow_source_time`: `tests/test_thermal_curves.py`. An extra node of an opened
  root takes the temperature of its original node.
- The chain with Gmsh and the compute worker: `tests/test_session.py` (slow).

### Sources
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004 (sequential thermomechanical analysis).

## basis

### Purpose
A response analysis (`harmonic`, `random_vibration`, `response_spectrum`) takes the modes of a `modal` or `shell_modal`
analysis as its basis ([shells: shell_response](shells.md#shell_response)).

### Method
The response analysis takes the elastic modes of the basis (phi, lambda, Gamma) into its discrete model.
Rigid modes of a free body are left out. The static correction uses one factor of K with the supports of the basis.

### Why this option
One modal analysis serves several response analyses.

### Internal procedure
The info of the result records the number of modes, the highest frequency f_max and the effective masses of the basis.
Code: `feab/analyses/_response.py`.

### Checks
- The basis must have no displacement on the DOFs that the response analysis holds (the same supports).
- A warning when the basis has less than 90 % of the mass in an excited direction.

### Validation
- `tests/test_response.py`: a missing link ("needs a link basis"), an unknown role ("no input"), the link in the project graph.
- `tests/test_session.py`: a `static` and a `twod_modal` source are refused.

### Sources
1. R. E. Cornwell, R. R. Craig, C. P. Johnson: On the application of the mode-acceleration method to structural engineering problems. Earthquake Engineering and Structural Dynamics 11 (5), 679-688, 1983.

## supports_inheritance

### Purpose
A linked analysis without supports of its own uses the supports of its source, so they are entered once.

### Method
- `harmonic`, `random_vibration` and `response_spectrum` take the supports of their `basis`.
- `modal` and `buckling` take the supports of their `base_state`.
- With the supports come the connections of the source (bolts ...), when the analysis has none of its own.

### Why this option
Modes are valid only with the supports they were calculated with. The copy by the session removes a source of input errors.

### Internal procedure
- The inherited supports are used for the discretization only. They are not written into the project.
- An analysis with supports of its own uses them. A response analysis then checks that they are those of the basis.
- The base excitation moves all supported DOFs together (a rigid table).

### Checks
Other supports than those of the basis: error "the modal basis has other supports than this analysis".

### Validation
The response analyses in `tests/test_response.py` have no supports of their own; `tests/test_buckling.py` covers `base_state`.

### Sources
1. R. W. Clough, J. Penzien: Dynamics of Structures, 2nd edition. McGraw-Hill, 1993 (support excitation, relative motion). (not verified)

## base_state

### Purpose
A `buckling` analysis, or a `modal` analysis with stress stiffening, takes the stress state of one load case of a `static`
analysis. A response analysis takes from it the static state of the FE bolts ([harmonic](analyses_dynamics.md#harmonic)).

### Method
The analysis takes the displacements U of the chosen case and, when the case has one, its temperature change dT with the
expansion coefficients. It computes the geometric stiffness K_G from them ([buckling](analyses_nonlinear.md#buckling)).

- `base_case`: the load case of the static analysis; empty (default) = the only case beside the bolt preload.
- `include_preload`: 1 (default) adds the preload case of the FE bolts to that case.

### Why this option
- One static analysis serves several stability and frequency analyses.
- Displacements are passed, not averaged nodal stresses: the stress at the Gauss points is then computed exactly again.

### Internal procedure
The static result keeps dT, and its info keeps alpha.

### Checks
- The static analysis must have the same materials and the same FE bolts.
- Several cases without `base_case`, or an unknown case: error with the list of the cases.

### Validation
- `tests/test_buckling.py`: the base case chosen by its name, lambda linear in the reference load (1e-9); inherited
  supports, a missing link, a changed source makes the modal analysis out of date.
- `tests/test_prestress.py`: the prestress of the chosen case.

### Sources
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23, keywords *STEP (parameter PERTURBATION), *BUCKLE and *FREQUENCY (a linear perturbation step about a static base state).

## named_meshes

### Purpose
A project can have more than one mesh. Each analysis names the mesh it uses:
- a coarse mesh for heat and a fine mesh for the stress of the same part;
- a mesh convergence study that keeps the results of the analyses on the other meshes;
- a mesh of some parts only, or of its own geometry, for a submodel.

### Method
- `add_mesh(name, copy_from, **settings)`: a new mesh with the changed settings of `copy_from` (default: `default`).
- `set_mesh(mesh, **settings)`: change the settings of a mesh.
- `set_analysis_mesh(analysis, mesh)`: the mesh of an analysis; also the setting `mesh` of `add_analysis`.
- `list_meshes`: settings, state, size and the analyses of every mesh.
- `remove_mesh(name)`.

The first mesh of a project is `default`; an analysis that names no other mesh uses it.
The mesh settings `parts` and `geometry` limit a mesh to some parts or give it its own geometry.

A change of a mesh makes out of date only the analyses on it and the analyses that take their results.

### Why this option
One list of named settings is simpler than a copy of the project for each mesh.

### Internal procedure
- The session keeps one generated mesh per name.
- The key of a mesh is a SHA-256 of the geometry, the mesh settings and the selection rules of its face refinements.
- The project file holds the named meshes only when the project uses them.

### Checks
- `add_mesh` refuses a name that is used, also `default`.
- `remove_mesh` refuses the default mesh and a mesh that an analysis uses.
- An analysis with an unknown mesh name: error when the file loads.

### Validation
`tests/test_meshes.py`:
- a project without named meshes: its file has no key of them, and a file without them loads;
- the commands: states, refusals, the project graph;
- a change of the default mesh makes the two analyses on it out of date; the two analyses on the other mesh stay up to date.

### Sources
1. Gmsh reference manual. https://gmsh.info/doc/texinfo/gmsh.html

## mesh_transfer

### Purpose
A link between two analyses on different meshes moves a nodal field of the source mesh onto the nodes of the target mesh.

### Method
Every target node is located in a source element. The value there is the interpolation with the 10 tet10 shape functions:

```
v = sum N_j(r, s, t) v_j
```

The local coordinates (r, s, t) come from Newton iterations on the map x(r, s, t) = sum N_j x_j [1]. They start at the
linear solution of the corner tetrahedron.
On an element with straight edges the map is linear. A linear or quadratic field in x is then transferred exactly.

The table at the top says which links are interpolated. For `base_state` of `modal` and `buckling` these are U and dT:
the target computes strains, stresses and K_G again at its own Gauss points.

Refused, use the mesh of the source:
- `basis`: interpolated modes are not eigenvectors of the target model, the orthogonality to mass and stiffness is lost;
- `base_state` with FE bolts, welds or copied nodes of an opened contact, and that of a response analysis: the state
  belongs to one discrete model;
- `imperfection`, and `source` of `fatigue`: they use the nodal values of the source.

### Why this option
- The shape functions of the source give the field that the source analysis computed. A copy of the nearest node or an
  inverse-distance mean is less accurate, and is not exact for a linear field.
- Interpolated nodal stresses are not used for a base state: they are averaged and not consistent with the target elements.

### Internal procedure
- `feab/mesh/transfer.py`: a KD-tree on the element centroids gives 8 candidates, then 32, 128 and 512 for the nodes not found.
- A node is inside when its smallest barycentric coordinate is at least -1e-9.
- A node outside takes the value at the nearest point of the nearest candidate element (its corner tetrahedron) [2].
- A source on the same mesh passes without a change, bit for bit.
- `info.mesh_transfer` of the target result holds for every source: both meshes, the node counts, `outside_nodes` and
  `max_outside_distance_mm`. S and von Mises of a moved static result are for information only.

### Checks
- Warning: nodes outside the source mesh by more than 1e-9 of the mesh size.
- Error: a node farther than 0.5 times the size of its nearest element (the meshes do not describe the same geometry).
- Error: a refused link. The message names the link and says to use the same mesh (`set_analysis_mesh`).
- Error: a heat or static result with more rows than its mesh has nodes.

### Validation
`tests/test_meshes.py`:

| Case | Deviation | Limit |
|---|---|---|
| linear and quadratic field, two structured tet10 meshes, both directions | 2.4e-16 | 1e-12 |
| shape functions at 200 points of a curved tet10 | | 1e-12 |
| distance of points 2e-3 mm outside | exact | |
| heat on a coarse, static on a fine mesh, against both on the fine one (bar heated on two faces) | U 1.1e-14, S 1.9e-14 | |
| prestressed modal analysis of a bar in tension, base state from another mesh (the prestress changes f by 2.1e-4) | f 6.5e-16 | |

Refused links across meshes: `basis`, the source of `fatigue`.

### Sources
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7th edition. Butterworth-Heinemann, 2013 (isoparametric elements). (chapter not verified)
2. C. Ericson: Real-Time Collision Detection. Morgan Kaufmann, 2005 (closest point on a triangle and a tetrahedron). (not verified)
