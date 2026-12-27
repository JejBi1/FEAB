# Architecture

For developers: how FEAB is built, which rules the tests enforce, how to add a feature, and how to build the setups.
The [README](../README.md#architecture) has the overview.

## From the Project to the Results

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
marks only the affected analyses as out of date. The window and the MCP server also keep the meshes and the pictures of the geometry
between the runs, on the disk under the same hash (`feab/mesh/store.py`); without this store everything is made again. Frame analyses need no mesh and go from the project straight to their solver.

## Layers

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

## Package Layout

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

### The Largest Parts

| Module | What it does |
|---|---|
| `feab/app/session.py` | The project, the commands of the core, the cache of meshes and results, the solve. |
| `feab/app/paths.py` | Where a command may write; the folders that are too wide for the MCP server. |
| `feab/mesh/worker.py` | The meshing process: import, joining of the parts, sizes, retries, output. It runs outside the session. |
| `feab/mesh/preview.py`, `sizing.py`, `attach.py` | The picture before the first mesh, the element size from the shape of the model, axes from picked faces. |
| `feab/mesh/store.py`, `fill.py` | Pictures and meshes kept between the runs of the program; triangles of a flat face with many holes. |
| `feab/kernel/precompile.py` | The list of the compiled functions; after an installation the window compiles them in processes of low priority. |
| `feab/ui/warmup.py` | The start: what runs in a thread beside the imports, what must be ready when the window shows, what comes after it. |
| `feab/ui/window.py` | Puts the window together: menus, panels, jobs, what is drawn. |
| `feab/ui/history.py`, `picks.py`, `model_preview.py` | The state of the window without Qt: Undo, the picked items, the preview that belongs to the project. |
| `feab/ui/panels.py` | The docks and their sizes for the next start. |
| `feab/ui/forms.py` | A form from a schema. The editors of one value are in `field_editors.py`, the tables in `form_table.py`, the order of the fields in `form_layout.py`. |
| `feab/ui/i18n.py`, `data/*.json` | Czech texts: labels, help, warnings (`cs.json`), errors (`cs_errors.json`). |

## Architecture Rules

Automated tests (`tests/test_layers.py`, `tests/test_architecture.py`) enforce these rules:

- **Strict layer order:** `model` -> `analytic` -> `mesh` -> `kernel` -> `discrete` -> `post` -> `backends` -> `analyses` -> `app` -> `mcp` -> `ui` -> `report` -> `cli`. A module can only import from its own layer or a lower layer. `feab_plugins` sits above `post` and below `analyses`.
- **No upward imports in `app`:** Commands that require higher layers (such as `report`) register through `feab/app/extensions.py`.
- **Public session API only:** `feab/ui` and `feab/report` access the session only through `Session.run(...)` and documented read methods.
- **No cross-package private imports:** Modules never import `_private` names from other packages.
- **Optional modules:** a package in `modules/` describes itself by one `MODULE` object (`feab/modules.py`). The core names no module, a module imports only the names listed in `tests/test_module_interface.py` and never another module.
- **Single source of result summaries:** UI panels, MCP tools, and reports read extremes, reactions, safety factors, and modes from `result_overview`.
- **No duplicate commands or dead code:** Duplicate `@command` names fail on import, and `vulture` checks for unused code.
- **Texts in Czech:** `tests/test_ui_i18n.py` reads the form texts, the messages of the setup check and the warnings from the code; a new one without a Czech text fails, and so does a translation of an error that the code no longer raises.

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

## Build the Setups

```bash
python installer/build_exe.py      # Windows .exe (needs Inno Setup 6)
python installer/build_linux.py    # Linux .run (on Windows through WSL)
python installer/package.py        # ZIP with the source
```

- The files go to `dist/`. Their names carry the version and the commit.
- All three pack only the files git tracks. Commit first, or add new files with `--include-untracked`.
- The libraries of the setup have the versions of the development `.venv`.
- The setups install the modules `feab-fracture`, `feab-fatigue`, `feab-machine`, and `feab-space`. For the Windows setup,
  `--modules` chooses others.
