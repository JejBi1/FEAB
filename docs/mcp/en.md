# MCP server

## Purpose

The MCP server gives the commands of FEAB to an AI assistant by the Model Context Protocol (MCP). The assistant builds a
model, solves it and reads the results. One tool is one command: `feab_<command>`. The window and the command line use the
same commands.

## Use

### Client configuration

A client starts the server itself (stdio). Use one of these:

- **The launcher** (preferred): the command `FEAB MCP.bat` (Windows) or `feab-mcp` (Linux) in the FEAB folder, without
  `args`.
- **The Python of the FEAB environment**, in clients with the `mcpServers` format:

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

  Keep `-I` (isolated). The client starts the server in its own working folder. Without `-I`, Python would import a
  `json.py` or a `feab/` folder from there in place of the real one.

### Start by hand

```
python -I -m feab.mcp                                              # stdio (default)
python -I -m feab.mcp --workdir D                                  # folder for the mesh and solver files
python -I -m feab.mcp --transport streamable-http --port 8767      # HTTP on this computer, see Security
```

The installers add the packages the server needs (the extra `mcp`: `mcp`, `uvicorn`). Without them the server stops with
exit code 3 and says what to install. In another environment install FEAB by its path:
`pip install -e "<FEAB folder>[mcp]"`. FEAB is not on PyPI; a package named `feab` there is not FEAB.

### Workflow of a static analysis

1. `feab_set_geometry`: a STEP file or boxes.
2. `feab_add_material` or `feab_add_library_material`. When the parts have different materials: `feab_assign_material`.
3. `feab_add_selection`: faces by plane, box, parts or face numbers.
4. `feab_add_analysis`; the types are in `feab_analysis_types`.
5. `feab_add_support` and `feab_add_load`; bolts, welds and contacts with `feab_add_connection`. The kinds and their fields
   are in `feab_feature_kinds`.
6. `feab_check_setup`, then `feab_solve`.
7. `feab_result_overview` or `feab_summary`. `feab_project_graph` shows the state of all analyses.

Units: mm, N, t, s, MPa; heat in °C, W, W/m², W/(m K), J/(kg K).

### Commands by topic

Each tool describes its parameters. The table shows what exists.

| Topic | Commands (`feab_...`) |
|---|---|
| Project | `new_project`, `open`, `save`, `pack_project`, `restore_project`, `save_results`, `load_results`, `state`, `status`, `project_graph`, `reproducibility` |
| Geometry and parts | `set_geometry`, `replace_geometry`, `geometry_preview`, `set_part_state`, `add_coordinate_system`, `remove_coordinate_system` |
| Selections | `add_selection`, `remove_selection` |
| Materials | `list_materials`, `compare_materials`, `add_library_material`, `add_material`, `assign_material`, `remove_material` |
| Mesh | `set_mesh`, `add_mesh`, `list_meshes`, `remove_mesh`, `set_analysis_mesh`, `mesh`, `mesh_presets`, `mesh_quality`, `refine_hot_spots`, `adapt_mesh`, `convergence` |
| Shells and frames | `set_shell_thickness`, `set_shell_layup`, `set_frame` |
| Analyses | `analysis_types`, `add_analysis`, `duplicate_analysis`, `remove_analysis`, `set_settings`, `link_analysis`, `check_setup`, `solve`, `cancel`, `set_memory_budget` |
| Supports, loads, connections | `feature_kinds`, `add_support`, `add_load`, `add_connection`, `add_probe`, `update_feature`, `remove_feature`, `rename` |
| Load combinations | `set_case_category`, `add_combination`, `remove_combination`, `en1990_combinations` |
| Results | `result_overview`, `summary`, `result_fields`, `probe_point`, `probe_curves`, `bolt_curves`, `hotspots`, `path_results`, `section_force`, `envelope`, `error_estimate` |
| Assessments | `assess_bolts`, `assess_welds`, `steel_check`, `plasticity_assessment`, `sine_assessment` |
| Calculators | `calculator_kinds`, `calculate` |
| Studies and checks | `parametric_study`, `cross_check`, `verification` |
| Output | `report`, `export_results`, `export_calculix`, `import_calculix` |
| Module `feab-space` | `margins`, `bolt_margins`, `gmat_orbit`, `import_gmat` |
| Module `feab-fracture` | `crack_assessment`, `stress_intensity` |
| Modules `feab-nastran`, `feab-ansys` | `export_bdf`, `compare_op2`, `export_ansys`, `compare_ansys` |

### Notes on some commands

- **Links:** `feab_link_analysis(analysis, role, source)`, for example the role `basis` to a modal analysis. FEAB solves the
  source first. A `temperature_field` and a `base_state` of modal or buckling may lie on another mesh: FEAB interpolates
  them. The other links need one mesh.
- **Editing:** an unknown name is an error, and a failed command changes nothing. `feab_update_feature` cannot change the
  kind of a feature. `feab_rename` rewrites every reference. A selection, material or analysis in use is refused with the
  list of its users; `force=true` removes it together with them (never a frame section that uses a material).
- **Material by temperature:** the field `temperature_table` with rows `{"T": 20, "E": 210000, "alpha": 1.2e-5, ...}`: any
  of E, nu, alpha, k, cp, Re, Rm. The values are linear in T and constant beyond the ends; alpha is the secant value from
  `T_ref` of the temperature load.
- **Material library:** 314 entries; `family="ČSN"` gives 234 states of 157 ČSN steels (id for example `ČSN 12 050.6`). The
  query finds a designation by EN, W.Nr., ČSN, old DIN, ASTM / AISI, UNS, JIS or GB. The equivalents are approximate:
  check the standard.
- **Mesh:** the settings `spheres` and `face_sizes` refine one place, `cracks` makes a seam with quarter points.
  `element` = `hex20` makes a structured mesh for `static`, `modal`, `nonlinear_static` and `nonlinear_dynamic` only; every
  volume must be a block of 6 or 5 faces.
- **Mesh settings for a quality:** `feab_mesh_presets` returns `size`, `min_size` and `curvature_elements` for the qualities
  `coarse`, `medium`, `fine` and `very_fine` by the walls and the round shapes of the model, and the rough number of
  elements. It changes nothing; pass the values to `feab_set_mesh`.
- **Mesh quality:** `feab_mesh_quality` counts the elements below the limits (Jacobian ratio, radius ratio, dihedral
  angles) per part and lists the worst ones. `feab_check_setup` reports inverted and flat elements as an error, distorted
  ones as a warning.
- **Nonlinear statics:** the hardening comes from `Re` with `plastic_Et`, or from `plastic_curve`; the steps from the
  setting `sequence` (`Case*factor, ...`). `feab_summary` gives `max_peeq` and `max_contact_pressure_MPa` per step and the
  contact forces in `info.contacts`.
- **Probes:** add the probe before the solve, then read `feab_probe_curves`.
- **Bolt forces over time or frequency:** `feab_bolt_curves`. `F_clamp` is the clamp force of the joint (> 0 =
  compression). The static clamp force, the VDI 2230 estimate and the opening indicator are in `feab_summary`
  (`info.bolts.clamp`). The bolt fields `clamp_min`, `slip_F_Q`, `mu_T`, `q_F`, `k_peak`, `k_random` and `clamp_phi` set the
  required clamp force and the separation check.
- **Cracks:** the solutions and their fields are in the
  [table of the module](../../modules/feab-fracture/docs/assessment_en.md). A size outside the range of a solution is an error
  that names the limit. For a crack in the mesh see [stress intensity](../../modules/feab-fracture/docs/en.md).
- **CalculiX by hand:** `feab_export_calculix` writes the deck of a `nonlinear_static` or `static` analysis as FEAB runs it,
  with the map `<deck>.feabmap.json` (node numbers, step times, reference nodes). Change it, run ccx yourself, then
  `feab_import_calculix` reads the .frd and .dat as the result: one case per stress frame, the reference points in
  `info['reference_history']`.

## How the tools behave

### Parameters

- The tools come from the commands of the program when the server starts. An unknown argument or a wrong type is an error
  that names it.
- Some commands take free fields. Their tool has one object parameter for them. An unknown key is an error.

| Commands | Object parameter | Its keys are in |
|---|---|---|
| `add_support`, `add_load`, `add_connection`, `update_feature` | `fields` | `feab_feature_kinds(domain)` |
| `add_analysis`, `set_settings` | `settings` | `feab_analysis_types` |
| `set_mesh`, `add_mesh` | `settings` | `feab_schema('mesh')` |
| `add_material` | `props` | `feab_schema('material')` |
| `add_selection` | `rules` | `feab_schema('selection')` |
| `set_frame` | `fields` | `feab_schema('frame')` |
| `calculate` | `fields` | `feab_calculator_kinds` |
| `assess_bolts` | `overrides` | `feab_calculator_kinds` (`bolt_joint`) |

`feab_schema` is the only tool that is not a command.

### Results

- The result is compact JSON. Numbers have 7 significant digits, NaN is `null`. A command without a result gives `ok`.
- An array with more than 1000 entries comes as a short description: shape, type, minimum, maximum.
- An error of the model or of the solver comes back as a tool error with its message.

### Long commands

`feab_solve`, `feab_convergence`, `feab_parametric_study`, `feab_adapt_mesh`, `feab_cross_check` and `feab_verification` run in
the background.

| When | What the client gets |
|---|---|
| it ends within 20 s (`FEAB_MCP_SOLVE_WAIT`) | the result at once |
| it takes longer | `{"status": "running", "job": "solve-1", "progress": ...}` at once, so the call never meets the time limit of the client |
| `feab_status` during the run | the job: running, done, failed or cancelled; seconds; progress (in CalculiX the step, increment and time every 2 s); the error |
| `feab_status` after the end | the result of a study in `job.result`; the result of a solve is in `feab_summary` |
| `feab_cancel` | the job stops, a study as a whole; the analysis shows `needs_update` |

A job longer than 60 s saves the up-to-date results to `<project>.feabres` when the project has a file. After a restart of
the server read them with `feab_load_results`. The end of the server also ends its compute worker and a running ccx.

### Commands during a run

- **Changing commands:** one at a time. A second one gets the error `busy: <tool> is running`.
- **Read-only commands** answer also during a run, for example `state`, `summary`, `check_setup`, `calculate`. They have the
  MCP hint `readOnlyHint`.
- **Exception:** `feab_convergence` and `feab_parametric_study` put temporary values into the project. During them only
  `feab_status` (the job alone) and `feab_cancel` answer.
- **A copy of the project:** `feab_solve`, `feab_mesh`, `feab_cross_check`, `feab_export_bdf`, `feab_compare_op2`,
  `feab_assess_bolts` and `feab_assess_welds` work on a copy taken at their start. An edit made meanwhile does not change the
  running command; its analysis then shows `needs_update`.

## Security

The tools read files at the paths the client gives and start calculations. **Give the server only to clients that you
trust.** Text in a file of somebody else (names in a STEP or project file) can ask the assistant to do things. The rules
below limit what such text can cause.

### Where the tools write

The tools write files only into these folders:

1. the folder of the open project file;
2. the work folder of the server (`--workdir`, else a temporary folder);
3. the folder the server was started in. `FEAB MCP.bat` keeps the folder of the client;
4. the folders of `--allow-dir <folder>` (give it more than once) and of the variable `FEAB_MCP_ALLOW_DIRS` (separated by
   `;` on Windows, `:` on Linux). Give only narrow folders.

Folders 1 and 3 do not count when they are too wide: the root of a drive, the home folder or a folder above it, a folder of
the system or of the program (its Python, an installed FEAB). The server then says so on stderr.

The server itself also keeps the pictures of the models and the meshes in the cache folder of the user, as the window does:
[Opening again](../guide/en/09_window.md#opening-again). A client chooses neither the folder nor the names there.

A path outside these folders is refused with an error that names them. This holds for the default names too
(`<project>.feabres`, `<project>.feabpack.zip`, the automatic save after a long job). Only `feab_save` without a path writes
the open project file where it lies.

### What the tools write

Every command writes only its own file types, also in the window and on the command line. So no command writes a script, a
batch file or a Python `.pth` file.

| Command | File types |
|---|---|
| `feab_save` | `.json` (`.feab.json`); never over a JSON file that is not a FEAB project |
| `feab_save_results` | `.feabres` |
| `feab_pack_project` | `.zip` |
| `feab_export_results` | `.csv`, `.vtu` |
| `feab_report` | `.html`, `.htm` (`.pdf`, `.docx`) |
| `feab_parametric_study`, `feab_verification` (`csv_path`) | `.csv` |
| `feab_export_calculix` | `.inp` (in place of another extension) |
| `feab_export_bdf` | `.bdf`, `.dat`, `.nas`, `.blk` |
| `feab_export_ansys` | `.inp`, `.dat`; not `.ans` or `.mac`, because Ansys runs `start.ans` by itself |

### What the tools read

- **Paths:** a relative path counts from the folder of the project file, or from the working folder before the project has
  one. Only `feab_open` always takes it from the working folder of the server.
- **Network and device paths** (`\\server\share\...`, `//server/share/...`, `\??\UNC\server\...`, `\\?\...`, `\\.\...`,
  `\??\...`) are refused in every argument, also inside the geometry of `feab_set_mesh`. Opening one would send the Windows
  credentials of the user to that server. Use a mapped drive letter.
- **Project files:** `feab_open` opens only a FEAB project (a JSON object with its `geometry`). About another file it says
  only that it is none. It says the same about a project with an error and without `version`: in a project written by hand
  add `"version"` to see the error.
- **Mesh files:** an MSH file must begin with `$MeshFormat` (or `$NOD` / `$NOE` of MSH 1). Gmsh reads a copy of the file,
  alone in a private temporary folder, so an option file `<file>.opt` beside it does not run. FEAB does not run Gmsh scripts
  (`.geo`), which can start programs. Gmsh runs in the work folder and tells PETSc to skip its option files (`petscrc`,
  `.petscrc`).
- **Results files and project ZIPs** are refused when they
  - would unpack to over 256 MB at more than 100 times their packed size, or would not fit on the disk;
  - are packed otherwise than stored or deflated (bzip2, LZMA, encrypted);
  - hold anything but plain number arrays (results);
  - have an entry name that leads outside the folder or names another file on Windows: a drive, `..`, `\`, `<>:"|?*`, a dot
    or a blank at the end, two names that differ only in case (project ZIP). FEAB checks this before it unpacks anything.

### Names

- Names of parts, selections and cases that come from files are data, not instructions. The server tells this to the
  assistant.
- A name holds no line break, tab or other control character and has at most 256 characters.
- A solver deck never uses a name as the name of a set or a material: these are numbered. A name stands there only as one
  line of ASCII text in a comment or a title, cut to a fixed length: CalculiX `*HEADING` 120 characters, Nastran `TITLE` 64
  and a subcase `LABEL` 62, APDL `/TITLE` 70. So a name cannot start a card or a command.

### HTTP: token and TLS

stdio needs no token: only the client that started the server talks to it. HTTP always needs one, also on this computer,
because other programs and other users can connect to a local port. Each request must send `Authorization: Bearer <token>`;
else the answer is 401.

The token comes from the first of these:

1. `--token <token>`. The server warns: other users of the computer can read the command line.
2. The variable `FEAB_MCP_TOKEN`.
3. The token file of the user: `%LOCALAPPDATA%\FEAB\mcp-http.token` on Windows, `$XDG_CONFIG_HOME/feab/mcp-http.token` or
   `~/.config/feab/mcp-http.token` on Linux. The first start writes a random token (256 bits, mode 0600) there; later starts
   read it. The server writes the path of the file to stderr, not the token. To get a new token, delete the file.

| Address | Without a token (`--no-token`) | Without TLS |
|---|---|---|
| this computer (127.0.0.1, ::1, localhost) | allowed with a warning: every program and user of the computer can then use the tools and the files of the user | allowed; the server checks the Host and Origin headers (DNS rebinding) |
| any other | refused (exit code 2) | refused (exit code 2) |

For TLS give `--ssl-certfile <cert.pem>` and `--ssl-keyfile <key.pem>`. `--insecure-http` allows plain HTTP with a warning.
Use it only behind a reverse proxy that terminates TLS.

## Sources

1. Model Context Protocol specification. https://modelcontextprotocol.io/specification
2. MCP Python SDK (package `mcp`). https://github.com/modelcontextprotocol/python-sdk
