# 0. How to use FEAB

[Guide contents](../README.md) · Next: [1. Install and start](01_install.md)

A practical overview of how to work in FEAB from opening a model to a verified result and report.

## Core workflow and units

FEAB combines finite element analysis (FEA) for structural and thermal problems with 28 analytic engineering calculators and a material library (EN and ČSN).

- **Units throughout the program:** length `mm`, force `N`, stress `MPa`, mass `t` (tonne), time `s`, density `t/mm³` (steel `7.85e-9`), gravity `9810 mm/s²`.
- **Thermal quantities:** temperature `°C`, power `W`, heat flux `W/m²`, thermal conductivity `W/(m·K)`, specific heat `J/(kg·K)`.

## Five workflow phases in the top bar

![Five workflow phases in FEAB](../images/en/sketch_workflow.png)

Work moves from left to right across the tabs below the menu bar:

| Phase | What you do here |
|---|---|
| **1. Analysis Schematic** | Project overview as cards (Model, meshes, analyses). Drag cards onto each other to link analyses (e.g. statics → modal or buckling). |
| **2. Model** | Import CAD geometry (`STEP`, `IGES`, `BREP`), assign materials (EN/ČSN library), create face/edge/point selections, coordinate systems and generate the mesh. |
| **3. Assembly** | Define connections between parts: contacts (with friction or interference), preloaded bolts, welds and tied non-conforming meshes. |
| **4. Setup** | Choose the analysis type, add supports, loads, thermal boundary conditions, probes and run **Check** before solving. |
| **5. Results** | Inspect result fields (`von Mises`, displacements `|U|`, reactions), deformation scale, section plane, side-by-side comparison, code assessments (bolts, welds, steel, fatigue, cracks) and generate reports. |

Two buttons stay available on the right of the phase bar: **Calculators** (analytic checks without a mesh) and **Solve** (runs the active analysis).

## 3D view controls and shortcuts

| Control / shortcut | Action |
|---|---|
| Mouse drag (rotate / pan / wheel) | Orbit the model, pan the view, zoom in and out |
| Click a face / edge / point | Pick an entity according to the viewport mode (**Faces / Edges / Points**) |
| `Shift + click` | Add or remove another face/edge/point in the current pick |
| `F` | Fit the whole model into the view (**Fit**) |
| `Ctrl+0` | Isometric view (**Iso**) |
| `Ctrl+1` / `Ctrl+2` / `Ctrl+3` | View along X / Y / Z axis |
| `Ctrl+Z` / `Ctrl+Y` | **Undo** / **Redo** |
| `Ctrl+N` / `Ctrl+O` / `Ctrl+S` | New project / Open / Save |

## Step-by-step workflow

![FEAB start page](../images/en/window_start.png)

1. **Open a project or an example.** On the start page, click **Import STEP...** or open an example.
2. **Assign a material.** Open **Materials > Material library...**, find an EN or ČSN grade (for example `S355J2` or `12 050.6`), and click **Add to project**.
3. **Create selections.** In **Faces** mode, select faces (`Shift + click` adds more). Click **Selection from the picked**, enter a name, and click **Apply**.
4. **Mesh the model.** In the **Model** phase, click **Mesh** (default is `tet10`).
5. **Set up the analysis.** In the **Setup** phase, add an analysis (for example `static`), supports (`fixed`), and loads (`force`, `pressure`).
6. **Check and solve.** Click **Check** and then click **Solve**.
7. **Verify the result.** Check the **Reactions** table, the deformed shape, and the stress distribution.
8. **Assess and export.** Use **Probe**, **Measure**, **Section**, **Compare**, or code checks, then export a report (PDF, DOCX, HTML) or data (CSV, VTU, PNG, GIF).

## When to use calculators and where to find help

- **Quick sizing and sanity checks:** before building a 3D mesh—or to verify an FEA result—open **Calculators** (28 engineering calculators for beams, joints, shafts, springs, bearings, fatigue and plates). Every calculator has an **Example** button with a worked input.
- **Built-in dialog help:** every tool dialog shows a summary at the top and a **Help** button that expands full instructions and field descriptions.
- **Help menu:** provides **Tools...**, this **User guide**, **Material library (ČSN, EN ...)** and **Methods and theory**.
