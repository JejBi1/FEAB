# 2. First analysis step by step

[Guide contents](../README.md) · Previous: [1. Install](01_install.md) · Next: [3. Typical tasks](03_typical_tasks.md)

Example: a steel part from a STEP file, fixed on one face, loaded by a force on another face. Linear statics.
All values are in mm, N, MPa, t and s ([units](00_how_to_use.md#units)).

## Step 1: Import the geometry

1. **File > Import STEP...** (or **Import STEP...** on the start page, or **STEP** in the ribbon of the **Model** phase).
2. Choose the file. FEAB shows its faces before meshing (a part in a few seconds, an assembly of thousands of faces in about half a
   minute). A model of boxes is drawn at once too.
3. Check in the tree under **Geometry** and **Parts** that every part of the assembly is there.
4. The **Inspector** opens the page **Geometry** (later click **Geometry** in the tree). Settings of the import:
   - **Quality of the picture** (**Coarse** to **Very fine**): how smooth the model is drawn before meshing. It does not change the
     mesh and the results. FEAB remembers it for the next import.
   - **Remove shapes smaller than**: FEAB removes edges and faces below this size in mm when it reads the file. Use it when tiny
     shapes stop the meshing or make the mesh needlessly fine. 0 = the shape stays as it is in the file. FEAB refuses a repair
     that changes the number of parts, or the volume by more than 0.5 %.

To leave a part out, right-click it > **Ignore (do not mesh or solve)**. **Hide** only stops drawing it; it is still solved.

| Files you can import | Formats |
|---|---|
| CAD | STEP, IGES, BREP |
| Mesh (its boundary becomes the solid) | STL, MSH, BDF, UNV, VTK, INP |

- An MSH file must be a Gmsh mesh (first line `$MeshFormat`, or `$NOD` of MSH 1). FEAB does not run Gmsh scripts.
- FEAB does not read a network path (`\\server\share`). Use a mapped drive letter.

## Step 2: Material from the library

1. **Materials > Material library...**
2. Type a name or a number into the search field: `S355`, `1.0577`, `11 523`, `A36`, `6061` ...
3. Select the row. On the **Details** tab check E, ν, density, Re, Rm.
4. **Add to project**.

One material in the project applies to every part. For more materials, assign one per part:
tree **Parts** > click the part > in the **Inspector** the field **Material** > **Apply**.

Own material: **Materials > New material...** The form has groups (Elastic, Density, Thermal, Strength, Fatigue ...).
The **Library:** list with **Use values** fills them from the library.

## Step 3: Face selections

Supports and loads refer to named selections.

1. In the view header set the pick mode **Faces** (others: **Edges**, **Points**).
2. Click a face. **Shift + click** adds another face.
3. Click **Selection from the picked** (or **Add > Selection (from the picked faces)**, or **Selection** in the ribbon of the
   Model phase).
4. In the **Inspector** fill in **Name** (for example `Fixed`). The field **Faces** is filled already.
5. **Apply**.
6. Repeat for the loaded face (for example `Load`).

You can also make the selection in the form of a support or load: click a face in the model, then click **Use the picked**.

Instead of faces, a selection can use the rules **Parts**, **Plane** (with a tolerance) and **Box**. Every given rule must
hold.

## Step 4: Save

**File > Save** (Ctrl+S). A project is a file `*.feab.json`. A `*` in the window title = unsaved changes.
Keep the STEP file in the folder of the project.

**Edit > Undo** (Ctrl+Z) and **Redo** (Ctrl+Y) undo and redo changes of the model, also an import and a new geometry.

## Step 5: Analysis, support, load

![Cantilever boundary conditions sketch](../images/en/sketch_cantilever_bc.png)

![Setup phase with support and load symbols](../images/en/window_setup.png)

1. Go to the **Setup** phase.
2. Click **Analysis** in the ribbon. In the form: **Name**, **Type** = Statics, **Mesh** = `default`. **Apply**.
3. Click **Support**. Choose the kind **Fixed support** and in **Selection** the selection `Fixed`. **Apply**.
4. Click **Load**. In **Load case** choose a load case or write a new name, for example `LC1`. Then the kind:
   - **Force**: **Selection** = `Load`, **Force F** = the total force (Fx, Fy, Fz) in N, or
   - **Pressure**: **Pressure p** in MPa; a positive pressure acts into the body.

   **Apply**.
5. For the own weight add the load **Acceleration (gravity)**. The material needs a density.
6. Check the picture: tick **Setup** in the view header. The arrows must point where you expect.

The tooltip of a field name explains the field ([Forms](09_window.md#forms)).

## Step 6: Mesh

After an import FEAB fills the values of the quality **Medium** by itself, as long as you have not changed the settings of the mesh.

1. In the tree **Meshes** click `default`.
2. In the **Inspector** choose **Quality (fineness)**: **Coarse**, **Medium**, **Fine** or **Very fine**. FEAB fills the element size,
   the smallest element and the elements per circle by the walls and the round shapes of the model, and says the rough number of
   elements. It is right within about a factor of two; a part full of tiny shapes can have more. **Coarse** or **Medium** is
   enough for a first run.

   You can change the values: **Element size** = the largest element size in mm (default 5), 1/3 to 1/2 of the thinnest wall is
   a good one.
3. Refine where you need it (optional), then **Apply**:
   - curved faces: **Elements per full circle**,
   - one place: open **Advanced settings** and in it **Finer mesh in places**. It has the tables **Sizes on faces**,
     **Refinement spheres** and **Sizes per part** and the field **Smallest element**. Pick the faces in the model and click
     **Use the picked**.

   The other groups of the advanced settings are for special tasks.
4. **Model** phase > **Mesh**. The mesh `default` is a tet10 mesh (quadratic tetrahedra).
5. Check the quality: switch the colouring in the view header to **Mesh quality**. The colour is the smallest Jacobian
   ratio of the elements at each surface node (1 = ideal, below 0.1 = distorted, 0 or less = inverted).

You do not have to mesh by hand: **Solve** meshes first when the mesh is missing.

When the elements are too large for a thin wall or a small rounding, FEAB meshes again and makes the elements on those faces
smaller by itself. The status bar and the tooltip of the mesh in the tree say which faces. When there is still no mesh, the
message names the part, the face and the place, for example a gap in the surface of the part. Elements on small roundings
that would fold with curved edges get straight edges.

## Step 7: Check the setup

1. **Setup** phase > **Check**.
2. The window **Check of the setup** lists rows with **Level** (error / warning / note), **Item**, **Message**.
3. Fix every error and read the warnings.

The same check runs before every solve. An error stops the solve. At a warning the window asks: **Solve anyway**.
The meaning of frequent items is in [chapter 5](05_checking_results.md#warnings-of-the-setup-check).

## Step 8: Solve

1. Select the analysis in the tree (the selected analysis is solved).
2. **Setup** phase > **Solve**.
3. The progress is in the status bar. You can cancel.
4. When it ends, the window shows the result. The state of the analysis in the tree: `solved`, `stale`, `error`.

After a change of the model the old result stays on screen with an **OUT OF DATE** badge. Probe and export are off until
you solve the analysis again. A new selection or material that nothing uses yet leaves the result up to date.

## Step 9: Results

![Von Mises stress results view](../images/en/window_results.png)

In the **Results** phase:

1. In the panel **Result display** choose the **Field** (von Mises stress, displacement ...) and the **Case**.
2. Look at the deformed shape. The part must move where the load pushes it.
3. Look at the place of the maximum. A single peak at a fixed edge or a sharp corner is often a
   [singularity](05_checking_results.md#singularities). To see the stress around it, pull the slider **Max** down or use
   **Peaks**.
4. In the panel **Results** at the bottom open **Reactions**. The imbalance must be close to zero
   ([equilibrium](05_checking_results.md#equilibrium)).
5. Open **Safety**: the largest von Mises stress and the safety against Re and Rm for each part. Read the **Warnings**.

The ribbon group **TOOLS** has **Hot spots** (the largest local extremes), **Path** (values along a line, stress
linearization) and **Section force**. All controls of the display: [9. Program window](09_window.md#results-display).

## Step 10: Report and export

1. **Results** phase > **Report**.
2. In the window **Calculation report** choose the analyses, the fields for the pictures, the language and the title. Tick
   **Also write a PDF** when you need one.
3. **Write report**. The report is HTML (and PDF). At its end is a reproducibility block: versions, SHA-256 of the project,
   mesh.

Export: the ribbon group **OUTPUT** or the **File** menu: **PNG** (screenshot of the view), **Animation** (GIF or PNG frames),
**CSV**, **VTU** (ParaView).

## Typical mistakes

- **A support in one direction only, or symmetry only** → the model is a mechanism. The check reports `no_support` or
  `mechanism`.
- **A force into a point or an edge instead of a face** → a singularity: the stress grows with mesh refinement. On a face
  the total force is spread over the selection.
- **Pressure with the wrong sign**: a positive pressure pushes into the body.
- **Density in kg/m³**: FEAB takes t/mm³ (7850 kg/m³ = 7.85e-9).
- **A selection points elsewhere after a STEP change**: use **File > Replace Geometry (STEP)...**, not a new import. It
  finds the faces of the selections again by centroid, normal and area.
- **No analysis selected in the tree** → **Solve** says "Add or select an analysis first".
- **A STEP file away from the project**: a relative STEP path is read from the folder of the project, so keep both
  in one folder.
