# 0. How to use FEAB

[Guide contents](../README.md) · Next: [1. Install and start](01_install.md)

FEAB calculates the stress, vibration, stability and temperature of parts and assemblies with the finite element method.
28 calculators give quick answers without a mesh.

## The five phases

![Five workflow phases in FEAB](../images/en/sketch_workflow.png)

Work from left to right through the tabs at the top of the window:

| Phase | What you do there |
|---|---|
| **1. Analysis Schematic** | See the project as cards. Link analyses, for example statics → buckling. |
| **2. Model** | Import the CAD geometry, assign materials, select faces, make the mesh. |
| **3. Assembly** | Connect parts: contact, bolts, welds, bonded faces. |
| **4. Setup** | Add the analysis, supports and loads. Then **Check** and **Solve**. |
| **5. Results** | View the results, assess them and write the report. |

**Calculators** and **Solve** are always on the right of these tabs.

## Where to start

| You want to | Read |
|---|---|
| install FEAB and open an example | [1. Install and start](01_install.md) |
| calculate your first part, click by click | [2. First analysis](02_first_analysis.md) |
| calculate heat, vibration, buckling, contact, a frame ... | [3. Typical tasks](03_typical_tasks.md) |
| estimate a beam, a bolt or a shaft without a model | [4. Calculators and materials](04_calculators_materials.md) |
| know if you can trust a result | [5. How to spot a wrong result](05_checking_results.md) |
| know what a button or a panel does | [9. Program window](09_window.md) |

## Units

FEAB uses the same units everywhere:

- length mm, force N, stress MPa, mass t (tonne), time s,
- density t/mm³ (steel 7.85e-9), gravity 9810 mm/s²,
- temperature °C, power W, heat flux W/m², conductivity W/(m K), specific heat J/(kg K).

## Shortcuts

| Key or mouse | Action |
|---|---|
| Drag, wheel | Rotate or pan the model, zoom |
| Click, `Shift` + click | Pick a face, edge or point; add or remove another one |
| `F` | **Fit**: show the whole model |
| `Ctrl+0` | **Iso** view |
| `Ctrl+1`, `Ctrl+2`, `Ctrl+3` | View along X, Y, Z |
| `Ctrl+Z`, `Ctrl+Y` | **Undo**, **Redo** |
| `Ctrl+N`, `Ctrl+O`, `Ctrl+S` | New project, open, save |

## Help in the program

- Point at the name of a field: a tooltip explains it.
- Click **Help** in a tool: it shows the procedure and all the fields.
- The menu **Help** opens the help of all tools, this guide, the chapter on materials, and the methods.
