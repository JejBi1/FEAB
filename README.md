# FEAB

[![tests](https://github.com/JejBi1/FEAB/actions/workflows/tests.yml/badge.svg)](https://github.com/JejBi1/FEAB/actions/workflows/tests.yml)

FEAB is a finite element analysis program in Python. One project connects the geometry, meshes, materials, linked analyses, and engineering checks. Work in the desktop window, on the command line, in Python, or with an AI assistant through the Model Context Protocol (MCP).

![FEAB window: a mode shape of an L-bracket](docs/images/window_results.png)

*The third natural vibration mode of the example L-bracket. The deformation is scaled.*

| I want to | Read |
|---|---|
| install FEAB and solve the first model | [User guide](docs/guide/README.md) (English and Czech) |
| know how a method works and where its limits are | [Methods](docs/methods/README.md) (English and Czech) |
| see how the results compare with benchmarks | [Verification](docs/verification/en.md) |
| connect an AI assistant | [MCP server](docs/mcp/en.md) |
| change the code or write a plugin | [Architecture](docs/architecture.md) |

## Screenshots

| Analysis Schematic: linked analyses on one model | Setup: supports and loads on the mesh |
|---|---|
| [![Analysis Schematic](docs/images/window_schematic.png)](docs/images/window_schematic.png) | [![Setup](docs/images/window_setup.png)](docs/images/window_setup.png) |
| The temperatures of the transient heat analysis A load the static analysis B. | Each support and load has its colour and symbol in the view. |
| **Results in the dark theme** | **Calculators with a live schematic** |
| [![Results in the dark theme](docs/images/window_results_dark.png)](docs/images/window_results_dark.png) | [![Shaft calculator](docs/images/window_calculator.png)](docs/images/window_calculator.png) |
| Extremes, reactions and safety factors are in the table below the view. | Shaft strength and fatigue after DIN 743: the drawing follows the input. |

## What FEAB Solves

| Area | Analysis types |
|---|---|
| Statics | `static`: linear, one factorization for all load cases, temperature-dependent materials |
| Heat | `heat`, `transient_heat`: conduction, convection, contact conductance, surface and cavity radiation |
| Dynamics | `modal`, `harmonic`, `random_vibration`, `response_spectrum`, `transient`, `explicit_dynamics` |
| Stability | `buckling`; `arc_length` past a limit point |
| Nonlinear (CalculiX) | `nonlinear_static`, `nonlinear_dynamic`: plasticity, hyperelasticity, creep, contact, preloaded bolts |
| Frames | `frame_static`, `frame_modal`, `frame_buckling`: exact Timoshenko beams, no mesh |
| Shells and 2D | `shell_static`, `shell_modal`: also layered, and joined with solids and beams; `twod_static`, `twod_modal`: plane and axisymmetric |
| Other | `topology` optimization (SIMP); `model_check` (mass, rigid modes, unit loads); `fatigue` (module `feab-fatigue`) |

- **Linked analyses:** a static analysis reads the temperatures of a heat analysis; a response analysis uses the modes of a modal analysis. FEAB solves the source first.
- **Meshes:** `tet10`, `tri6`, and `hex20` from Gmsh. A project can hold several meshes of one geometry.
- **Input files:** STEP, IGES, BREP; meshes STL, MSH, BDF, UNV, VTK, INP.
- **Checks:** EN 1990 combinations, stress linearization (ASME), error estimate and adaptive mesh, bolts (VDI 2230), welds (EN 1993-1-8), steel members (EN 1993-1-1), fracture (BS 7910), and ECSS margins.
- **Calculators:** 28 calculators with a live schematic, for beams, plates, joints, and machine parts ([list](docs/guide/en/04_calculators_materials.md)).
- **Material library:** 314 entries. Of these, 234 are Czech steels: 157 grades in their heat treatment states.
- **Reports:** HTML, PDF, and Word; exports PNG, GIF, CSV, and VTU (ParaView).

**Limits:** `hex20` meshes run in CalculiX only, without connections and local refinement. `nonlinear_static` uses load control; for elastic snap-through use `arc_length`.

## Installation

Download the setup from [Releases](https://github.com/JejBi1/FEAB/releases). It holds its own Python and all libraries. It needs no internet and no administrator rights.

- **Windows 10 or 11:** run `FEAB-Setup-<version>-<commit>.exe`.
- **Linux (x86-64, glibc 2.34 or newer):** run `sh FEAB-Setup-<version>-<commit>-linux-x86_64.run`.

From the source, with Python 3.11 or newer:

- **Windows:** keep the FEAB folder in your user folder and double-click `Install FEAB.bat`.
- **Linux:** run `bash installer/install_linux.sh`.

Nonlinear and `hex20` analyses need CalculiX (`ccx`), which FEAB does not contain. The setup for Windows can download it. The [installation chapter](docs/guide/en/01_install.md) has the details, updates, and removal.

### Optional Modules

| Module | Adds | Installed by default |
|---|---|---|
| `feab-fracture` | J and K along a meshed crack, crack assessment (BS 7910, Paris) | yes |
| `feab-fatigue` | Fatigue of an FE result, calculator of the fatigue life | yes |
| `feab-machine` | Calculators of machine parts: shaft, bearing, key, spring, flange and others | yes |
| `feab-space` | Spacecraft: orbital heating, the orbit from GMAT, ECSS margins of safety | yes |
| `feab-nastran` | Cross-check with Nastran: bulk data export, OP2 comparison | no |
| `feab-ansys` | Cross-check with Ansys: Mechanical APDL input, comparison of the results | no |

Add a module with `--modules nastran,ansys` of the install script, or with `pip install -e modules/feab-nastran`. **Tools > Optional modules** switches a module off. A project that uses a missing module still opens; its data stays in the file, inactive.

## Usage

### Desktop Window

Start FEAB from its shortcut, or run `python -I -m feab ui`. The start page has solved examples. The window is in English or Czech (**View > Language**). A tooltip explains each field and gives its name in the commands and in the project file.

### Command Line

```bash
python -I -m feab run examples/cantilever.feab.json    # solve every analysis of a project
python -I -m feab pack project.feab.json               # project and geometry in one ZIP for another computer
python -I -m feab commands                             # list the commands
python -I -m feab features                             # list the supports, loads and connections
```

A stronger computer or a cluster can solve the packed project. The window then opens its results file (`.feabres`). See [Solving on another computer](docs/guide/en/07_remote.md).

### MCP Server

Each command of the program is a tool `feab_<command>` for an AI assistant. Use the launcher `FEAB MCP.bat` (Windows) or `feab-mcp` (Linux), or this configuration:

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

Keep `-I`: without it, Python would run a `json.py` or `feab/` from the folder of the client. The tools write only into the project folder, the work folder, the start folder, and folders that you allow. [Security](docs/mcp/en.md#security) describes the limits, HTTP, and the token.

## Architecture

The window, the MCP server, the command line, and Python scripts use one `Session`. It holds the project, knows what is out of date, and runs the same commands for all of them.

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

The orange boxes run in their own processes. When one fails or runs out of memory, the window and the open project stay. More in [Architecture](docs/architecture.md): the layers, the packages, the rules, a plugin example, and how to build the setups.

## Tests

```bash
python -m pytest          # fast tests
python -m pytest -m ""    # all tests, with Gmsh and the solvers
```

**Tools > Verification & Study > Verification Gate (NAFEMS)** solves closed-form cases and the NAFEMS benchmarks LE1, LE10, T1, and FV32 on your computer. The [verification report](docs/verification/en.md) has the mesh studies and the comparison with the manuals of commercial solvers.

To report a security problem, see [SECURITY.md](SECURITY.md).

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
