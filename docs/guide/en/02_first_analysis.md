# 2. First analysis step by step

[Guide contents](../README.md) · Previous: [1. Install](01_install.md) · Next: [3. Typical tasks](03_typical_tasks.md)

Example: a steel part from a STEP file, fixed on one face, loaded by a force on another face. Linear statics.

Units of the program: **mm, N, MPa, t (tonne), s**. Density is in t/mm³ (steel 7.85e-9), gravity 9810 mm/s².
Heat: °C, W, W/m², W/(m K), J/(kg K).

## Step 1: Import the geometry

1. **File > Import STEP...** (or **Import STEP...** on the start page, or **STEP** in the ribbon of the **Model** phase).
2. Choose the file. CAD formats: STEP, IGES, BREP. Mesh formats: STL, MSH, BDF, UNV, VTK, INP (the boundary of the mesh
   becomes the solid). An MSH file must be a Gmsh mesh (first line `$MeshFormat`, or `$NOD` of MSH 1): FEAB does not run Gmsh scripts.
   A network path (`\\server\share`) is not read: use a mapped drive letter.
3. FEAB shows the faces right after the import, before meshing. You can pick faces now.

Check: the tree **Model > Geometry** and **Parts** show every part of the assembly.
To leave a part out, right-click it: **Ignore (do not mesh or solve)**. **Hide** only stops drawing it; it is still solved.

## Step 2: Material from the library

1. **Materials > Material library...**
2. Type a name or a number into the search field: `S355`, `1.0577`, `11 523`, `A36`, `6061` ...
3. Select the row. On the **Details** tab check E, ν, density, Re, Rm.
4. **Add to project**.

One material in the project applies to every part. For more materials, assign one per part:
tree **Parts** > click the part > in the **Inspector** the field `material` > **Apply**.

Own material: **Materials > New material...** (a form in groups Elastic, Density, Thermal, Strength, Fatigue ...;
the **Library:** list with **Use values** fills the values from the library).

## Step 3: Face selections

Supports and loads refer to named selections.

1. In the view header set the pick mode **Faces** (others: **Edges**, **Points**).
2. Click a face. **Shift + click** adds another face.
3. Click **Selection from the picked** (or **Add > Selection (from the picked faces)**, or **Selection** in the ribbon of the
   Model phase).
4. In the **Inspector** fill in **Name** (for example `Fixed`). The field `faces` is filled already.
5. **Apply**.
6. Repeat for the loaded face (for example `Load`).

Instead of faces, a selection can use the rules `parts`, `plane` (a plane with a tolerance) and `box`. Every given rule
must hold.

## Step 4: Save

**File > Save** (Ctrl+S). A project is a file `*.feab.json`. A `*` in the window title = unsaved changes.
Keep the STEP file with the project: a relative STEP path is read from the folder of the project.

**Edit > Undo** (Ctrl+Z) and **Redo** (Ctrl+Y) undo and redo changes of the model.

## Step 5: Analysis, support, load

![Cantilever boundary conditions sketch](../images/en/sketch_cantilever_bc.png)

![Setup phase with support and load symbols](../images/en/window_setup.png)

1. Go to the **Setup** phase.
2. Click **Analysis** in the ribbon. In the form: **Name**, `type` = `static`, `mesh` = `default`. **Apply**.
3. **Support**: in the kind list choose `fixed - Fixed support`, in the field `selection` the selection `Fixed`. **Apply**.
4. **Load**:
   - `case`: the load case (an existing one or a new name, for example `LC1`),
   - kind `force - Force`: `selection` = `Load`, `F` = the total force (Fx, Fy, Fz) in N,
   - or kind `pressure - Pressure`: `value` in MPa, a positive pressure acts into the body.
   - **Apply**.
5. Own weight: the load `acceleration - Acceleration (gravity)`. The material needs a density.

The help of every field is in the tool tip of its name. Fields with `*` are required. A wrong field is marked, the error
shows under it.

Check: the ticked **Setup** box in the view header draws the supports and loads on the model. The arrows must point where
you expect.

## Step 6: Mesh

1. In the tree **Meshes** click `default`.
2. In the **Inspector** set `size` = the largest element size in mm (default 5). For a first run, 1/3 to 1/2 of the
   thinnest wall is enough.
3. Optional: `min_size`, `part_sizes` (size per part), `curvature_elements` (refinement by curvature), `spheres` and
   `face_sizes` (local refinement). **Apply**.
4. **Model** phase > **Mesh**. The mesh `default` is a tet10 mesh (quadratic tetrahedra).
5. Quality check: switch the colouring in the view header to **Mesh quality**. The colour is the smallest Jacobian ratio of
   the elements at each surface node (1 = ideal, below 0.1 = distorted, 0 or less = inverted).

You do not have to mesh by hand: **Solve** meshes first when the mesh is missing.

## Step 7: Check the setup

1. **Setup** phase > **Check**.
2. The window **Check of the setup** lists rows with **Level** (error / warning / info), **Item**, **Message**.
3. Fix every error. Read the warnings. Notes (info) are information.

The same check runs before every solve. An error stops the solve. A warning asks: **Solve anyway**.
The meaning of frequent items is in [chapter 5](05_checking_results.md#warnings-of-the-setup-check).

## Step 8: Solve

1. Select the analysis in the tree (the selected analysis is solved).
2. **Setup** phase > **Solve**.
3. The progress is in the status bar. You can cancel.
4. When it ends, the window shows the result. The state of the analysis in the tree: `solved`, `stale`, `error`.

After a change of the model the old result stays on screen with an **OUT OF DATE** badge. Probe and export are off until
you solve the analysis again.

## Step 9: Results

![Von Mises stress results view](../images/en/window_results.png)

**Results** phase. The panel **Result display**:

- **Result**: **Field** (`von Mises [MPa]`, `|U| [mm]`, `Ux`..., `Sxx`..., `S1 S2 S3`, `Tresca`), **Case** (load case, mode,
  combination), **Axes** (global or a coordinate system of the project).
- **Deformation**: the scale `deform x` (multiple of the automatic one, 0 = undeformed), the **Undeformed** outline.
- **Colour scale**:
  - **Auto range** or the fixed limits `min` / `max`,
  - the sliders **Max** and **Min** within the data range (pull **Max** down to see past a peak),
  - **Peaks**: **Cut 0.1 % ... 5 % peaks** = the range without the highest values; singular peaks turn grey
    (**Grey outside**),
  - `±0` = a scale symmetric about zero (stress components, mode shapes), **Surface only** = the range of the visible nodes,
  - the number of `bands` (0 = smooth), the colour map, **Reverse**,
  - **Legend**: **Right / Left / Hidden**, **Min/Max** = markers of the extremes.
- **Value filter**: **Show only from** ... **to** draws only the surface in the range.
- **Reset** restores the default display.

The **Results** panel at the bottom:

- **Extremes**: min / max of every field and the node of the maximum.
- **Reactions**: the sums of the reactions and the **Imbalance**. See [the equilibrium check](05_checking_results.md#equilibrium).
- **Safety**: max von Mises and the safety against Re and Rm per part and case.
- **Warnings** of the solver.

More tools:

- **Probe** (view header or ribbon): click a point of the model, the value shows in the view. The history of the point is
  in **Plots**.
- **Measure**: two points = distance and dx, dy, dz in the status bar.
- **Section**: section plane **X / Y / Z**, a slider, **Flip**.
- **Compare**: a second view beside the main one with another analysis or case, the same camera and colours.
- **Animation**: modes, time and load steps play (**Play**, step forward / back, **Repeat**, speed).
- Ribbon group **TOOLS**: **Hot spots** (the largest local extremes), **Path** (values along a line, stress linearization),
  **Section force**.

## Step 10: Report and export

1. **Results** phase > **Report**.
2. In the window **Calculation report** tick the analyses, the fields for the pictures, **Pictures of the setup and of the
   results**, **Also write a PDF**, **Open the report when it is written**, the language and the title.
3. **Write report**. The report is HTML (and PDF) and ends with a reproducibility block (versions, project SHA-256, mesh).

Export: the ribbon group **OUTPUT** or the **File** menu: **PNG** (screenshot of the view), **Animation** (GIF or PNG frames),
**CSV**, **VTU** (ParaView).

## Typical mistakes

- **A support in one direction only, or symmetry only** → the model is a mechanism. The check reports `no_support` or
  `mechanism`.
- **A force into a point instead of a face**: `force` is the total force spread over the selection. A force into one point
  or edge gives a singularity (the stress grows with mesh refinement).
- **Pressure with the wrong sign**: a positive `value` pushes into the body.
- **Density in kg/m³**: FEAB takes the density in t/mm³ (7850 kg/m³ = 7.85e-9).
- **A selection points elsewhere after a STEP change**: use **File > Replace Geometry (STEP)...**, not a new import.
  Replacement moves the face numbers of the selections by centroid, normal and area.
- **No analysis selected in the tree** → **Solve** says "Add or select an analysis first".
