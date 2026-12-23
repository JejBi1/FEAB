# MCP server

## Purpose

The MCP server gives the session commands of FEAB to an AI agent.
The agent uses the Model Context Protocol (MCP).
One tool is one session command: `feab_<command>`.
The window, the command line and MCP use the same commands (`feab/app/`: `session.py` and the command modules next to it).

## How the tools are made

The server makes the tools from the command registry when it starts (`feab/mcp/tools.py`). Nothing is written by hand per command.

- Each function with the decorator `@command` becomes one tool. A new command is a new tool at the next start.
- The tool description is the docstring of the command.
- The tool parameters are the named parameters of the command, with their type hints and defaults.
  The SDK makes the JSON schema from them. Example: `feab_solve(analysis: string)`.
- Some commands take free fields (`**kwargs`): `add_support`, `add_load`, `add_material`, `add_selection`, `set_mesh`,
  `add_mesh`, `set_frame`, `add_analysis`, `set_settings`, `update_feature`, `calculate`, `assess_bolts` (overrides of the calculator `bolt_joint`). Their tool has one object parameter with the same name
  (`fields`, `props`, `rules`, `settings`). Its description names the tool that gives the schema of the keys:
  - supports and loads: `feab_feature_kinds(domain)`;
  - analysis settings: `feab_analysis_types`;
  - calculators: `feab_calculator_kinds`;
  - geometry, mesh, material, selection, frame: `feab_schema(name)` (the only tool that is not a command).
- The session checks the keys of the object (the schemas of `feab/model/schema.py`). An unknown key is an error.
- An unknown top-level argument is an error. The server does not ignore it.
- The listed schemas are compact: no automatic titles, no `default: null`.

Results:
- The result is compact JSON text. Floats have 7 significant digits. NaN becomes `null`.
- numpy values become lists and numbers. An array with more than 1000 entries becomes a short description
  (shape, type, minimum, maximum). The results object with the large arrays (`Session.results`) is not a command and not a tool.
- A command that returns nothing gives the text `ok`.

Errors:
- `CommandError`, `SchemaError` and the errors of the solver come back as a tool error with the message text.
- An argument of a wrong type comes back as a tool error that names the argument.

Run time:
- One `Session` lives in the server process. The server makes it at the first tool call.
- Each tool runs in a worker thread. A long `feab_solve` or `feab_mesh` does not stop the server: it still answers pings.
- One changing command runs at a time. A changing call during a running command gets the error `busy: <tool> is running`.
- `feab_solve` runs as a background job. The call waits up to 20 s (environment `FEAB_MCP_SOLVE_WAIT`) and returns the
  summary when the solve ends in time; otherwise it returns `{"status": "running", "job": "solve-1", "progress": ...}` at
  once, so a solve of tens of minutes never runs into the time limit of the client. `feab_status` then shows `job`: its
  state (running, done, failed, cancelled), the seconds, the progress while it runs (the stage of the compute worker; in
  CalculiX the step, the increment and the total time from the .sta every 2 s) and the error of a failed job.
  `feab_summary(analysis)` gives the result when it is done; `feab_cancel` stops it (the analysis shows `needs_update`,
  not `failed`). A job longer than 60 s whose project has a file saves the up-to-date results to `<project>.feabres`
  (`feab_load_results` after a restart of the server). Ending the server ends the compute worker with its child
  processes (a running ccx too).
- `feab_convergence`, `feab_parametric_study`, `feab_adapt_mesh`, `feab_cross_check` and `feab_verification` run in the
  background the same way. Their result is in `feab_status` when they are done (`job.result`); `feab_cancel` stops the whole study.
- Read-only commands are answered also while a long command runs: `status`, `state`, `project_graph`, `summary`,
  `analysis_types`, `feature_kinds`, `calculator_kinds`, `calculate`, `list_materials` (and `feab_schema`). The registry marks them
  (`@command(readonly=True)`), and their tools have the MCP hint `readOnlyHint`. A new read-only command needs only the mark.
  The exceptions are `feab_convergence` and `feab_parametric_study`: they put temporary values into the project while they run, so
  a read-only call in that time gets the error `busy` too. Only `feab_status` (the job alone) and `feab_cancel` answer.
- `feab_solve`, `feab_mesh`, `feab_cross_check`, `feab_export_bdf`, `feab_compare_op2`, `feab_assess_bolts` and `feab_assess_welds`
  work on a copy of the project taken when the command starts. An edit made meanwhile (by the window or another client) changes the
  project but not the running command; the result belongs to the old inputs, so the analysis shows `needs_update` afterwards.
- The start imports no solver: no numba, no Gmsh, no kernel (`tests/test_mcp.py` checks it).
- A print of the program goes to stderr. It never reaches the stdio channel of the protocol.

## Use

The installers (`Install FEAB.bat`, `install_linux.sh`, the setups) install the optional dependency (the extra `mcp`:
packages `mcp`, `uvicorn`). In another environment install it from the FEAB folder by its path:
`pip install -e "<FEAB folder>[mcp]"`. Not by the name `feab`: FEAB is not on PyPI, and a package of that name there
is not FEAB. Without the dependency, `python -I -m feab.mcp` stops with exit code 3 and tells what to install.

Start:

```
python -I -m feab.mcp                                              # stdio (default)
feab mcp                                                        # the same through the command line
python -I -m feab.mcp --transport streamable-http --port 8767      # HTTP on this computer
python -I -m feab.mcp --workdir D                                  # folder for the mesh and solver files
```

Client configuration (stdio), for clients that use the `mcpServers` format. A client starts the server in its own working
folder (for example the project an agent works in). The launcher `FEAB MCP.bat` (Windows) or `feab-mcp` (Linux) in the
FEAB folder is the preferred command (no `args`) where the client can start it. With the Python itself keep `-I`
(isolated): a `json.py` or a `feab/` folder in the working folder is then not imported in place of the real one.

```json
{
  "mcpServers": {
    "feab": {
      "command": "<path to the Python of the FEAB environment>",
      "args": ["-I", "-m", "feab.mcp"]
    }
  }
}
```

Workflow of a static analysis:
1. `feab_set_geometry` (STEP file or boxes).
2. `feab_add_material`, then `feab_assign_material` when the parts have different materials.
   Temperature-dependent properties: `temperature_table` = rows `{"T": 20, "E": 210000, "alpha": 1.2e-5, ...}` (any of E, nu, alpha,
   k, cp, Re, Rm; linear in T, constant beyond the ends; alpha = secant from T_ref of the temperature load).
3. `feab_add_selection` (faces by plane, box, parts or face numbers).
4. `feab_add_analysis` (types: `feab_analysis_types`).
5. `feab_add_support` and `feab_add_load` (schemas: `feab_feature_kinds`); bolts with `feab_add_connection`
   (free fields `add_connection`, schemas: `feab_feature_kinds(domain='connection')`).
6. `feab_solve`, then `feab_summary`, `feab_project_graph` or `feab_status`.

Nonlinear statics (type `nonlinear_static`, solved by CalculiX): the hardening of a material from the fields `Re` and
`plastic_Et` or `plastic_curve` (`feab_add_material`), the steps from the setting `sequence` ("Case*factor, ..."), contact pairs
with `feab_add_connection(kind='contact', slave, master, mu)`. `feab_summary` gives `max_peeq` and
`max_contact_pressure_MPa` per step; the forces of the contact pairs are in `info.contacts`.

Links: `feab_link_analysis(analysis, role, source)`, for example role `basis` to a modal analysis. The session solves the source first.
Named meshes: `feab_add_mesh(name, copy_from, settings)`, `feab_set_mesh(mesh, settings)` (also `cracks` = seam + quarter points, the local refinement `spheres` and
`face_sizes`), `feab_set_analysis_mesh(analysis, mesh)`, `feab_list_meshes`, `feab_remove_mesh`. The setting `element` = "hex20" gives a structured hex20 / wedge15 mesh (every volume a block of 6 or 5 faces) used only by
static, modal and nonlinear_static (in CalculiX); the other analyses and the tet10 post-processing refuse it. Element quality of a generated
mesh: `feab_mesh_quality(mesh, per_element, worst)` (read-only; Jacobian ratio, radius ratio, dihedral angles: the counts below the
thresholds per part and the worst elements with their place; the arrays of all elements only with `per_element=true`).
`feab_check_setup` reports inverted and flat (degenerate) elements as an error and distorted or many badly shaped ones as a warning. A temperature_field or a
base_state of modal / buckling on another mesh is interpolated (tet10 shape functions); the other links need one mesh.
Refinement at the stress peaks of a static result: `feab_refine_hot_spots`; a mesh convergence series with Richardson
extrapolation and the GCI: `feab_convergence`.
Editing (all refuse an unknown name; none changes anything when it fails):
`feab_new_project` (empty project, drops meshes and results); `feab_remove_selection`, `feab_remove_material`,
`feab_remove_analysis`, `feab_remove_feature(analysis, domain, index | named | in_case)` (domain `support`, `connection`, `probe`,
`load` or `case`); `feab_update_feature(analysis, domain, index | named | in_case, fields)` changes fields of an existing feature
and checks them by its schema (the kind cannot change); `feab_rename(kind, name, new_name, analysis)` renames a selection, material,
analysis, mesh, load case, connection or probe and rewrites every reference; `feab_duplicate_analysis(name, new_name)`.
A selection, material or analysis that is still used is refused with the list of its users; `force=true` removes it together with
them (a frame section that uses a material is never removed this way). `feab_set_geometry` checks that the STEP file exists.
Materials: `feab_list_materials(query, group, family)` lists the built-in library (314 entries; `family="ČSN"` = 234 states of 157 ČSN
steels, id for example `ČSN 12 050.6`; structural, engineering, stainless and tool steel,
cast iron and cast steel, aluminium, copper alloys, titanium, nickel, magnesium, plastics, concrete, glass, timber) in the project
units with the source of the values and the nearest grades by EN, W.Nr., CSN, old DIN, ASTM / AISI, UNS, JIS and GB (the query
finds any of them), `feab_compare_materials(keys)` puts entries side by side (designations, properties, Re / Rm by the standard
of each equivalent grade), `feab_add_library_material(key, name)` adds an entry. The equivalents are approximate: check the standard.
Calculators: `feab_calculator_kinds`, then `feab_calculate(kind, fields)`.
Point responses: `feab_add_probe(analysis, name, point | selection, quantities)` before the solve, then `feab_probe_curves(analysis, probe, quantity, case)`.
Bolt section forces in the response and time-integration analyses: `feab_bolt_curves(analysis, bolt, case)`. The component
`F_clamp` is the clamp force of the joint interface (> 0 = compression). The static clamp force of every joint plane, the
VDI 2230 estimate and the opening indicator are in `feab_summary` (`info.bolts.clamp`). The bolt fields `clamp_min`,
`slip_F_Q`, `mu_T`, `q_F`, `k_peak`, `k_random` and `clamp_phi` set the required clamp force and the separation check.
Crack assessment (BS 7910 Option 1 FAD, critical size, Paris growth; optional module `feab-fracture`) on a path through the wall of a static result:
`feab_crack_assessment(analysis, start, end, K_mat, a, c, geometry, crack, ...)`, `start` = the cracked surface. `geometry`
'plate' (crack 'surface', 'embedded' with `d`, 'corner', 'through', 'edge' with `bending_restrained`, default free to
bend), 'cylinder' (`Ri`, `location` inside / outside, `orientation` axial / circumferential; 'surface', 'through'), 'bar'
(`D`; 'surface', 'circumferential'), 'hole' (`hole_radius`, `cracks` 1 / 2, `width`; 'through'); `weld_toe` with `weld_L`
adds M_k to a surface crack. A size outside the validity range of the solution is an error that names the limit; the
result gives `source` and the growth history. Table of solutions: `modules/feab-fracture/docs/assessment_en.md`.
A crack that is part of the mesh (the same module): `feab_stress_intensity(analysis, start, end, direction,
case, points, radius, contours)` gives J and K_I, K_II, K_III along a straight crack front: `modules/feab-fracture/docs/en.md`.
Units: mm, N, t, s, MPa; heat in degC, W, W/m^2, W/(m K), J/(kg K).

### Summary of remaining commands

- **Project, geometry and coordinate systems**: `feab_replace_geometry(kind, path, boxes)`, `feab_geometry_preview`,
  `feab_pack_project(path)`, `feab_restore_project(data)`, `feab_save_results(path)`, `feab_load_results(path, other_version)`,
  `feab_cancel`, `feab_set_memory_budget(gb)`, `feab_set_part_state(part, state)`,
  `feab_add_coordinate_system(name, kind, origin, z, x)`, `feab_remove_coordinate_system(name, force)`.
- **Shells, combinations and adaptive meshing**: `feab_set_shell_thickness(part, thickness, offset)`,
  `feab_set_shell_layup(part, plies, reference)`, `feab_set_case_category(analysis, case, category, psi_class, exclusive)`,
  `feab_add_combination(analysis, name, factors, kind)`, `feab_remove_combination(analysis, name)`,
  `feab_en1990_combinations(analysis, ...)`, `feab_adapt_mesh(analysis, target, cycles, spheres, factor, cases)`.
- **Results and exports**: `feab_result_fields(analysis)`, `feab_result_overview(analysis)`,
  `feab_probe_point(analysis, point, case, field, ...)`, `feab_hotspots(analysis, case, field, n, ...)`,
  `feab_path_results(analysis, start, end, ...)`, `feab_section_force(analysis, point, normal, ...)`,
  `feab_error_estimate(analysis, cases, top)`, `feab_envelope(analysis, field, over, kind, ...)`,
  `feab_export_results(analysis, path, format, case, step)`, `feab_report(analysis, path, lang, ...)`.
- **Assessments**: `feab_margins(analysis, cases, ...)` and `feab_bolt_margins(analysis, cases, ...)` (module feab-space),
  `feab_plasticity_assessment(analysis, case, ...)`, `feab_sine_assessment(analysis, probe, case, ...)`,
  `feab_steel_check(analysis, cases, ...)`.
- **Verification, studies and external solvers**: `feab_verification(cases, csv_path)`, `feab_reproducibility`,
  `feab_parametric_study(watch, parameters, mode, points, csv_path)`,
  `feab_export_ansys(analysis, path, modes)`, `feab_compare_ansys(analysis, folder, tol)` (module feab-ansys),
  `feab_gmat_orbit(path, ...)` shows the orbit of a GMAT report and `feab_import_gmat(analysis, case, path, selections,
  absorptivity, emissivity, attitude, ...)` makes an `orbit_load` from it (module feab-space).
- **CalculiX decks and external runs**: `feab_export_calculix(analysis, path)` writes the deck of a nonlinear_static
  (or static) analysis as FEAB runs it (rigid faces as *EQUATION to REF / ROT nodes, the steps of `sequence`) and the map
  `<deck>.feabmap.json` (node numbering FEAB + 1, step end times, the REF / ROT node of every reference point);
  `feab_import_calculix(analysis, path, check_nodes)` reads the .frd / .dat of a ccx run of that deck (changed by hand,
  run outside FEAB) as the result of the analysis: one case per stress frame, the reference point history in
  info['reference_history'].

## Security

- The tools read files at the paths that the client gives (`feab_open`, `feab_set_geometry`) and start calculations.
  Give the server only to clients that you trust.
- The agent of a client reads text from files (names in a STEP or project file of somebody else), and that text can
  ask it to do things. So the tools write files only into these folders:
  1. the folder of the open project file, unless it is too wide (as in 3.: a project file at the root of a drive or in the
     home folder itself);
  2. the work folder of the server (`--workdir`, else a temporary folder);
  3. the folder the server was started in, unless it is the root of a drive, the home folder (or a folder above it), a
     folder of the system or of the program (its Python, an installed FEAB): then the server says so on stderr.
     `FEAB MCP.bat` keeps the folder of the client;
  4. the folders of `--allow-dir <folder>` (give it more than once) and of the variable `FEAB_MCP_ALLOW_DIRS`
     (folders separated by `;` on Windows, `:` on Linux). Give only narrow folders: the root of a drive or the home
     folder lets the tools write anywhere in it.

  A path outside these folders is refused with an error that names them. This holds for the default names too
  (`<project>.feabres`, `<project>.feabpack.zip`, the automatic save of the results after a long job); only `feab_save`
  without a path writes the open project file where it lies.
- Every command writes only its own file types, also in the window and on the command line: `feab_save` `.json`
  (`.feab.json`), `feab_save_results` `.feabres`, `feab_pack_project` `.zip`, `feab_export_results` `.csv` or `.vtu`,
  `feab_report` `.html` or `.htm` (`.pdf`, `.docx`), `csv_path` of `feab_parametric_study` and `feab_verification`
  `.csv`, `feab_export_calculix` and `feab_export_abaqus` `.inp` (`feab_export_calculix` puts `.inp` in place of another
  extension), `feab_export_bdf` `.bdf`, `.dat`, `.nas` or `.blk`, `feab_export_ansys` `.inp` or `.dat` (not `.ans` or
  `.mac`: Ansys runs `start.ans` by itself). So no command writes a script, a batch file or a Python `.pth` file.
  `feab_save` does not write over a JSON file that is not a FEAB project, and `feab_open` opens only a FEAB project file
  (a JSON object with its `geometry`); for another file it says only that it is none, and so it does for a project with an
  error that has no `version` (a project written by hand: add `"version"` to see the error).
- A relative path counts from the folder of the project file (from the working folder before the project has one), for the
  files a command writes and for those it reads (`feab_load_results`, `feab_import_calculix`); only `feab_open` takes a
  relative path from the working folder of the server.
- Network paths (UNC: `\\server\share\...`, `//server/share/...`, also `\??\UNC\server\...`) and device paths (`\\?\...`,
  `\\.\...`, `\??\...`) are refused in every argument, also inside the geometry of `feab_set_mesh`: opening one would
  send the Windows credentials of the user to that server. Use a mapped drive letter.
- A mesh file of the kind `mesh` is given to Gmsh only when it is one: an MSH file must begin with `$MeshFormat` (or
  `$NOD` / `$NOE` of MSH 1). Gmsh reads a copy of the file, alone in a private temporary folder, so an option file
  `<file>.opt` beside it is not run either. FEAB does not run Gmsh scripts (`.geo`), which can start programs. Gmsh
  runs in the work folder and tells PETSc, which it starts, to skip its option files (`petscrc`, `.petscrc`).
- A results file (`feab_load_results`) or a project ZIP that would unpack to far more than it holds (over 256 MB at more
  than 100 times its packed size), would not fit on the disk, is packed otherwise than stored or deflated (as FEAB
  writes it; not bzip2, LZMA or encrypted) or holds anything but plain number arrays is refused. A project ZIP whose
  entry names would lie outside its folder or name another file on Windows (a drive, `..`, `\`, `<>:"|?*`, a dot or a
  blank at the end, two names that differ only in case) is refused before anything is unpacked.
- Names (materials, selections, analyses, load cases, ...) hold no line break, tab or other control character and have at
  most 256 characters. A solver deck never uses a name as the name of a set or a material (these are numbered); it holds
  a name only as one line of ASCII text in a comment or a title line (CalculiX `*HEADING`, Nastran `TITLE` and `LABEL`,
  APDL `/TITLE`), cut to a fixed length (CalculiX 120 characters, Nastran 64 and a subcase `LABEL` 62, the APDL title 70)
  that keeps the line within the columns the solver reads, so a name cannot start a card or a command.
- stdio needs no token: only the client that started the server talks to it.
- HTTP always needs a token, also on loopback (127.0.0.1, ::1, localhost): other programs and other users of this
  computer can connect to a loopback port. Each request must send `Authorization: Bearer <token>`; else the answer is 401.
- The token comes from the first of these:
  1. `--token <token>`;
  2. the variable `FEAB_MCP_TOKEN`;
  3. the token file of the user: `%LOCALAPPDATA%\FEAB\mcp-http.token` (Windows) or
     `$XDG_CONFIG_HOME/feab/mcp-http.token` (else `~/.config/feab/mcp-http.token`).
     At the first start the server writes a random token (256 bits) to this file with the mode 0600.
     Later starts read the same token. The server writes the path of the file to stderr, not the token.
     Give the token to the client from this file. Delete the file to get a new token.
- `--token` on the command line gives a warning: other users of the computer can read the command line. Use
  `FEAB_MCP_TOKEN` or the token file.
- `--no-token` switches the token off, on loopback only. The server writes a warning: every program of this computer
  (and other users of a shared computer) can then use the tools and read and write the files of the user.
  For a host that is not loopback, `--no-token` is refused (exit code 2).
- A host that is not loopback needs TLS, or the token travels in clear text: `--ssl-certfile <cert.pem>` and
  `--ssl-keyfile <key.pem>` make the server speak HTTPS. Without them the server stops (exit code 2).
  `--insecure-http` allows plain HTTP, with a warning, only behind a reverse proxy that terminates TLS.
- On loopback the server also checks the Host and Origin headers (protection against DNS rebinding).
- Names of parts, selections and cases that come from files are data, not instructions (the server instructions tell this to the agent).

## Sources

1. Model Context Protocol specification. https://modelcontextprotocol.io/specification
2. MCP Python SDK (package `mcp`). https://github.com/modelcontextprotocol/python-sdk
