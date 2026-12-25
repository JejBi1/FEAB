# FEAB

[![tests](https://github.com/JejBi1/FEAB/actions/workflows/tests.yml/badge.svg)](https://github.com/JejBi1/FEAB/actions/workflows/tests.yml)

FEAB is a finite element analysis program in Python. One project model connects geometry, meshes, materials, linked analyses, and engineering checks. You can run FEAB from the desktop window, the command line, or the Model Context Protocol (MCP) server.

![FEAB window: a mode shape of an L-bracket](docs/images/window_results.png)

*The third natural vibration mode of the example L-bracket. The deformation is scaled.*

**Contents:** [Screenshots](#screenshots) · [Workflow](#workflow) · [Analysis types](#analysis-types) · [Installation](#installation) · [Usage](#usage) · [Architecture](#architecture) · [Tests](#tests-and-verification) · [Plugin example](#plugin-example)

- Step-by-step user guide (English and Czech): [docs/guide/README.md](docs/guide/README.md)
- Method reference (English and Czech): [docs/methods/README.md](docs/methods/README.md)
- Benchmark verification: [docs/verification/en.md](docs/verification/en.md)
- MCP server guide: [docs/mcp/en.md](docs/mcp/en.md)

## Screenshots

| Analysis Schematic: linked analyses on one model | Setup: supports and loads on the mesh |
|---|---|
| [![Analysis Schematic](docs/images/window_schematic.png)](docs/images/window_schematic.png) | [![Setup](docs/images/window_setup.png)](docs/images/window_setup.png) |
| The temperatures of the transient heat analysis A load the static analysis B. | Each support and load has its colour and symbol in the view. |
| **Results in the dark theme** | **Calculators with a live schematic** |
| [![Results in the dark theme](docs/images/window_results_dark.png)](docs/images/window_results_dark.png) | [![Shaft calculator](docs/images/window_calculator.png)](docs/images/window_calculator.png) |
| Extremes, reactions and safety factors are in the table below the view. | Shaft strength and fatigue after DIN 743: the drawing follows the input. |

## Workflow

FEAB processes each analysis in clear steps:

1. Import CAD geometry (`STEP`, `IGES`, `BREP`) or surface and volume meshes (`STL`, `MSH`, `BDF`, `UNV`, `VTK`, `INP`).
2. Generate `tet10`, `tri6`, or `hex20` meshes with Gmsh in a worker process.
3. Build the discrete model and eliminate constraint equations element by element.
4. Solve all load cases, frequencies, or time steps.
5. Recover stresses, internal forces, support reactions, and equilibrium checks.

## Analysis Types

| Type | Description |
|---|---|
| `static` | Solves linear statics with one matrix factorization for all load cases. Supports temperature-dependent materials. |
| `heat` | Solves steady heat conduction with convection, contact conductance, heat generation, and surface or cavity radiation. |
| `transient_heat` | Solves time-dependent heat transfer with implicit theta integration or explicit forward Euler steps. |
| `transient` | Solves implicit structural dynamics with HHT-alpha or Newmark integration. |
| `explicit_dynamics` | Solves explicit structural dynamics with central differences, HRZ lumped mass, and automatic stable time steps. |
| `modal` | Computes natural frequencies, mode shapes, and effective masses with Lanczos or dense solvers and Sturm sequence checks. |
| `harmonic` | Computes steady sine response from modal superposition or direct complex factorization. |
| `random_vibration` | Computes RMS displacements, stresses, and accelerations for base PSD excitation. |
| `response_spectrum` | Computes peak modal responses from shock response spectra with SRSS or CQC combination. |
| `buckling` | Computes linear buckling load factors from a linked static stress state. |
| `arc_length` | Solves geometrically nonlinear `tet10` statics past limit points with the Crisfield arc-length method. |
| `topology` | Optimizes solid part material layout with SIMP interpolation and sensitivity filtering. |
| `nonlinear_static` | Solves nonlinear statics in CalculiX with plasticity, hyperelasticity, Norton creep, penalty contact, and preloaded bolts. |
| `nonlinear_dynamic` | Solves implicit nonlinear dynamics in CalculiX with contact, plasticity, time curves, and initial velocities. |
| `frame_static` | Solves 3D frames and trusses with exact Timoshenko beam elements, end releases, and analytic N-V-T-M diagrams. |
| `frame_modal` | Computes natural frequencies and mode shapes of 3D frames. |
| `frame_buckling` | Computes linear buckling load factors of 3D frames with shear correction. |
| `shell_static`, `shell_modal` | Solves thin shells, layered composites (`PCOMP`), and mixed shell-solid-beam models in the internal solver or CalculiX. |
| `twod_static`, `twod_modal` | Solves 2D plane stress, plane strain, and axisymmetric models with `tri6` elements. |
| `model_check` | Verifies mass properties, free-free rigid modes, strain energy, unit gravity reactions, and unit thermal expansion. |
| `fatigue` | Evaluates high-cycle S-N, critical-plane, strain-life, and Dirlik spectral fatigue from linked results (optional module `feab-fatigue`). |

### Linked Analyses and Post-Processing

- **Analysis links:** Static analyses can read temperature fields from `heat` or `transient_heat`. Dynamic response analyses (`harmonic`, `random_vibration`, `response_spectrum`) link to a `modal` basis.
- **Named meshes:** A project can hold multiple meshes of the same geometry. FEAB transfers temperatures and base displacements across `tet10` meshes automatically.
- **Engineering checks:** Built-in commands evaluate EN 1990 combinations, ASME stress linearization paths, section forces, Zienkiewicz-Zhu error estimates, adaptive mesh refinement, Neuber/Glinka plasticity, ECSS safety margins, VDI 2230 / ECSS bolts, EN 1993-1-8 welds, EN 1993-1-1 / 1-5 steel members, and BS 7910 fracture mechanics.
- **Analytic calculators:** FEAB includes standalone calculators with live schematics for sections, beams, combined bending and torsion, columns, plates, shafts (DIN 743), bearings (ISO 281), keys, splines, pins, rivets, bolts, welds, flanges, press fits, snap fits, springs, and fatigue. The calculators of machine parts come with the optional module `feab-machine`, fatigue with `feab-fatigue`.

### Current Limits

- `hex20` and `wedge15` meshes run in CalculiX (`static`, `modal`, `nonlinear_static`, `nonlinear_dynamic`) without connections, local refinement fields, or `tet10`-specific post-processing.
- CalculiX `nonlinear_static` uses load control. Use `arc_length` for elastic snap-through and limit points.

## Installation

FEAB requires Python 3.11 or newer, `numpy`, `scipy`, `numba`, and `gmsh`. Install `rslab` for fast multi-threaded direct factorization (otherwise FEAB falls back to SciPy SuperLU). Install CalculiX (`ccx`) for nonlinear and `hex20` analyses.

### Windows

- **Offline setup:** run `FEAB-Setup-<version>-<commit>.exe` from [Releases](https://github.com/JejBi1/FEAB/releases). It holds its own Python and all libraries, and needs no internet and no administrator rights.
- **From the source:** keep the FEAB folder in your user folder (for example `%LOCALAPPDATA%\Programs\FEAB`; other users can change a new folder in the root of a drive) and double-click `Install FEAB.bat`. The script finds Python 3.11+, creates `.venv`, installs FEAB with the `ui`, `mcp`, and `direct` extras in the tested versions (`.github/constraints.txt`), and creates desktop and Start menu shortcuts. `Uninstall FEAB.bat` removes them.

### Linux

```bash
bash installer/install_linux.sh
```

The installer creates `.venv`, installs launchers (`feab-cli`, `feab-ui`, `feab-mcp`), and checks system libraries for Gmsh and CalculiX.
An offline setup for Linux (`sh FEAB-Setup-<version>-<commit>-linux-x86_64.run` from [Releases](https://github.com/JejBi1/FEAB/releases), glibc 2.34 or newer) installs for the current user without internet, Python or administrator rights; it can also be built from the source.

### Build the Setups

```bash
python installer/build_exe.py      # Windows .exe (needs Inno Setup 6)
python installer/build_linux.py    # Linux .run (on Windows through WSL)
python installer/package.py        # ZIP with the source
```

All three pack only the files git tracks; `--include-untracked` adds new files that git does not ignore (for example a module before its commit).

### Optional Modules

| Module | Adds | Installed by default |
|---|---|---|
| `feab-fracture` | J and K along a meshed crack, crack assessment (BS 7910, Paris) | yes |
| `feab-fatigue` | Fatigue of an FE result, calculator of the fatigue life | yes |
| `feab-machine` | Calculators of machine parts: shaft, bearing, key, spring, flange and others | yes |
| `feab-space` | Spacecraft: orbital heating, the orbit from GMAT, ECSS margins of safety | yes |
| `feab-nastran` | Cross-check with Nastran: bulk data export, OP2 comparison | no |
| `feab-ansys` | Cross-check with Ansys: Mechanical APDL input, comparison of the results | no |

The setups and install scripts install the default modules; `--modules nastran,ansys` of the scripts adds others. With `pip`, install a module from
its folder, for example `pip install -e modules/feab-nastran`.

The menu **Tools > Optional modules** lists the installed modules and switches them off. A project that uses a missing module
still opens; what belongs to the module stays in the file, inactive.

## Usage

### Command Line

```bash
python -I -m feab run examples/cantilever.feab.json
python -I -m feab run examples/heated_plate.feab.json
python -I -m feab ui [project.feab.json]
python -I -m feab mcp
python -I -m feab commands
python -I -m feab features
```

You can also pack a project with its CAD files into one ZIP archive (`feab pack`), solve it on a remote machine or cluster (`examples/remote/`), and load the results file (`.feabres`) back into the desktop window.

### Desktop Window

Run `python -I -m feab ui` (requires the `ui` extra). Every UI action calls the public session commands.

- **Start page and schematic:** Open recent files, launch solved gallery examples, or manage geometry, meshes, and linked analyses on the Analysis Schematic.
- **Model tree and inspector:** Add and edit materials (library of 314 entries: 80 international ones and 157 Czech steel grades in their heat treatment states), coordinate systems, face/edge/point selections, meshes, supports, loads, connections, and probes.
- **3D viewer and results:** Inspect deformed shapes, principal stresses, coordinate-system components, section planes, 12-band adjustable legends, value filters, side-by-side comparisons, time or load-path animations, and curve plots.
- **Names and tooltips:** Forms, tables, and results show plain names, symbols, and units in the language of the window. A tooltip explains each field and gives its name in the commands and in the project file.
- **Calculators and editors:** Use visual editors for 3D frames (including curved members and EN section sketches) and composite layups, or open the calculator window (`Tools > Calculators`).
- **Reports and export:** Generate self-contained HTML, PDF, or Word (`DOCX`) calculation reports, and export PNG, animated GIF, CSV, or ParaView `VTU` files.
- **Language:** Switch between English and Czech (`--lang cs`, `FEAB_LANG`, or `View > Language`).

### MCP Server

Every session command is exposed as an MCP tool `feab_<command>`.

Standard I/O client configuration. The launcher `FEAB MCP.bat` (Windows) or `feab-mcp` (Linux) in the FEAB folder is the preferred command. With the Python itself keep `-I` (isolated): the client starts the server in its own working folder, and without `-I` a `json.py` or `feab/` there would be imported first.

```json
{
  "mcpServers": {
    "feab": {
      "command": "<path-to-venv-python>",
      "args": ["-I", "-m", "feab.mcp"]
    }
  }
}
```

For HTTP transport, run `python -I -m feab.mcp --transport streamable-http --port 8767`. HTTP always requires a token (`FEAB_MCP_TOKEN` or the token file); non-loopback hosts also require TLS (`--ssl-certfile`, `--ssl-keyfile`, or `--insecure-http` behind a TLS reverse proxy).

The tools write files only into the project folder, the work folder, the folder the server was started in (not when it is the root of a drive, the home folder or a folder of the system), and folders given by `--allow-dir` or `FEAB_MCP_ALLOW_DIRS`; each command writes only its own file types, and network (UNC) paths are refused. See [docs/mcp/en.md](docs/mcp/en.md#security).

## Architecture

### Overview

The desktop window, the MCP server, the command line and Python scripts are four ways to one `Session`. It holds the project,
knows what is out of date, and runs the same commands for all of them.

```mermaid
flowchart TB
    UI["Desktop window<br/>feab.ui"] --> SES
    MCP["MCP server<br/>feab.mcp"] --> SES
    CLI["Command line<br/>feab.cli"] --> SES
    PY["Python scripts"] --> SES
    MOD["Optional modules<br/>modules/feab-*"] -.->|extend| SES
    SES["<b>Session</b>: commands, cache, states<br/>feab.app"]
    SES --> PRJ["Project and plugins<br/>feab.model, feab_plugins"]
    SES --> CAL["Calculators<br/>feab.analytic"]
    SES --> MSH["Mesh worker: Gmsh<br/>feab.mesh"]
    SES --> WRK["Compute worker<br/>feab.analyses, feab.kernel"]
    SES --> REP["Reports<br/>feab.report"]
    WRK --> CCX["CalculiX<br/>feab.backends"]
    classDef process fill:#fff3e0,stroke:#d97706,color:#1f2937
    classDef core fill:#dbeafe,stroke:#2b6cb0,color:#1f2937
    class MSH,WRK,CCX process
    class SES core
```

The orange boxes run in their own processes. When one of them fails, runs out of memory or is cancelled, the
window and the open project stay.

### From the Project to the Results

```mermaid
flowchart TB
    CAD["Geometry<br/>STEP, IGES, BREP"] --> MESH["Mesh<br/>tet10, tri6, hex20"]
    MESH --> DM["Discrete model"]
    SET["Materials, supports,<br/>loads, connections"] --> DM
    DM -->|"linear, thermal, dynamic"| INT["Built-in kernel<br/>Numba, rslab"]
    DM -->|"plasticity, contact, hex20"| CCX["CalculiX"]
    INT --> RES["Results<br/>stress, reactions, equilibrium"]
    CCX --> RES
    RES -.->|"linked analysis:<br/>temperatures, modes, stresses"| DM
    RES --> CHECK["Checks<br/>bolts, welds, steel, fatigue, cracks"]
    RES --> OUT["Window, report, export"]
    CHECK --> OUT
```

Every analysis starts from the same discrete model. The cache keeps meshes and results under a hash of their input, so a change
marks only the affected analyses as out of date. Frame analyses need no mesh and go from the project straight to their solver.

### Layers

A package imports only from its own layer or from a layer below it. `tests/test_layers.py` checks this.

```mermaid
flowchart TB
    A["<b>Access</b><br/>cli → report → ui → mcp"] --> B["<b>Session</b><br/>app"]
    B --> C["<b>Analyses</b><br/>analyses → backends"]
    C --> D["<b>Results</b><br/>post"]
    P["<b>Plugins</b><br/>feab_plugins"] --> D
    D --> E["<b>Numerics</b><br/>discrete → kernel → mesh"]
    E --> F["<b>Data and formulas</b><br/>analytic → model"]
```

### Package Layout

| Package | Purpose |
|---|---|
| `feab/model/` | Schemas, project data model, frame model, units, and object references. |
| `feab/analytic/` | Standalone engineering calculators, EN profile tables, fastener data, and exact 3D frame solver. |
| `feab/mesh/` | Gmsh worker, CAD and mesh import, face preview, imprints, mesh quality, and field transfer. |
| `feab/kernel/` | Finite elements (`tet10`, `tri6` shell, `tri6` 2D), parallel assembly, constraints, laminates, and direct solver wrapper. |
| `feab/discrete/` | Discrete FE model, selection evaluation, elasticity tensors, and plugin context. |
| `feab/post/` | Stress recovery, reactions, convergence, probes, combinations, fracture, bolts, welds, and steel. |
| `feab/backends/` | External solver drivers and file readers/writers (CalculiX `.inp`, `.frd`, `.dat`). |
| `feab/analyses/` | Analysis drivers and background compute worker. |
| `feab/app/` | Session state, `@command` registry, setup checks, result overview API, parametric studies, and verification suite. |
| `feab/mcp/` | MCP server generated from the session command registry. |
| `feab/ui/` | PySide6 + VTK desktop window, ribbon, schematic, dialogs, calculator window, themes, and Czech localization. |
| `feab/report/` | HTML, PDF, and DOCX calculation report generators. |
| `feab_plugins/` | Built-in load, support, mass, contact, bolt, weld, probe, and submodel feature plugins. |
| `modules/` | Optional plugin packages (`feab-nastran`, `feab-ansys`, `feab-space`, `feab-fracture`, `feab-fatigue`, `feab-machine`). |

### Architecture Rules

Automated tests (`tests/test_layers.py`, `tests/test_architecture.py`) enforce these rules:

- **Strict layer order:** `model` -> `analytic` -> `mesh` -> `kernel` -> `discrete` -> `post` -> `backends` -> `analyses` -> `app` -> `mcp` -> `ui` -> `report` -> `cli`. A module can only import from its own layer or a lower layer. `feab_plugins` sits above `post` and below `analyses`.
- **No upward imports in `app`:** Commands that require higher layers (such as `report`) register through `feab/app/extensions.py`.
- **Public session API only:** `feab/ui` and `feab/report` access the session only through `Session.run(...)` and documented read methods.
- **No cross-package private imports:** Modules never import `_private` names from other packages.
- **Optional modules:** a package in `modules/` describes itself by one `MODULE` object (`feab/modules.py`). The core names no module, a module imports only the names listed in `tests/test_module_interface.py` and never another module.
- **Single source of result summaries:** UI panels, MCP tools, and reports read extremes, reactions, safety factors, and modes from `result_overview`.
- **No duplicate commands or dead code:** Duplicate `@command` names fail on import, and `vulture` checks for unused code.

## Tests and Verification

```bash
python -m pytest          # Run fast unit, patch, schema, and architecture tests
python -m pytest -m ""    # Run full test suite including Gmsh and solver worker tests
```

Run the built-in benchmark verification suite (closed-form solutions and NAFEMS `LE1`, `LE10`, `T1`, `FV32`):

```bash
python -I -c "from feab.app import Session; print(Session(in_process=True).run('verification'))"
```

The mesh studies and the comparison with public verification manuals of commercial solvers are in
[`docs/verification/en.md`](docs/verification/en.md) (Czech: [`docs/verification/cs.md`](docs/verification/cs.md)).

## Plugin Example

Drop a module into `feab_plugins/` to register a new feature automatically (an update of a setup installation
replaces `feab_plugins/`: keep a copy of your own plugins):

```python
@feature("pressure", "load", "Pressure")
class Pressure(Feature):
    selection: str = field(help="Selection of faces")
    value: float = field(unit="MPa", help="Positive acts into the body")

    def discretize(self, ctx):
        ctx.add_load(integrate.pressure(ctx.mesh.nodes, ctx.faces(self.selection), self.value))
```

Use `@feature(..., physics="thermal")` for heat features. Override `sources()` when a feature reads results from another analysis. Model units are `mm`, `N`, `t`, `s`, `MPa`, `degC`, `W`, `W/m^2`, `W/(m K)`, and `J/(kg K)`.

## License

GPL-3.0-or-later.

## Trademarks

Abaqus and SIMULIA are trademarks of Dassault Systemes or its subsidiaries. NASTRAN is a registered trademark of NASA.
MSC Nastran is a trademark of Hexagon AB. Altair and OptiStruct are trademarks of Altair Engineering, Inc. Autodesk and
Inventor are trademarks of Autodesk, Inc. ANSYS is a trademark of ANSYS, Inc. Other names are trademarks of their
owners. FEAB is an independent project. It is not affiliated with, endorsed by, or sponsored by any of these companies.
These names are used only to identify file formats, interoperability, and published reference values.

The optional module `feab-space` only reads report files of GMAT (General Mission Analysis Tool, NASA).

The optional modules `feab-nastran` and `feab-ansys` only write and read files of these programs. They do not contain
any part of them. To run a commercial solver, you need your own valid license for it.
