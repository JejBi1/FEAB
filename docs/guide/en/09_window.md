# 9. Program window

[Guide contents](../README.md) · Previous: [8. Tools: help for each window](08_tools.md)

An overview of every part of the main window, the menus, the 3D view controls, section plane, result comparison and help.

## Window layout

![Main window in the Model phase](../images/en/window_model.png)

The window has six areas:

1. **Menu bar** at the top: **File**, **Edit**, **Add**, **Materials**, **View**, **Tools**, **Help**.
2. **Phase bar**: switches the workflow steps (**Analysis Schematic**, **Model**, **Assembly**, **Setup**, **Results**). On the
   right are the **Calculators** and **Solve** buttons.
3. **Ribbon** below the phase bar: changes with the active phase and holds the relevant commands.
4. **Central area**: shows either the 3D view, the analysis schematic, or the start page.
5. **Side and bottom docks**: on the right **Model** (project tree), **Inspector** (form of the selected item) and **Result
   Display**; at the bottom **Results** (tables of extremes, reactions, safety, **Charts**, **JSON**). Each dock can be
   detached into its own window or hidden and restored from the **View** menu.
6. **Status bar** at the bottom: messages, job status and a **Cancel** button while meshing or solving.

**Typing numbers:** a decimal comma works like a decimal point (`2,5` = `2.5`). In a list of numbers separate values with a
comma by semicolons (`0,5; 1,5`); a text with two meanings is refused. A value out of the allowed range is not changed, it is
marked in red.

**Edits without Apply:** when you change a form in the panel **Inspector** and select another item, the changes are not lost.
They wait with their item and the status bar says so. A solve does not use them and warns about them before it starts.

**While a job runs** the tree, the schematic, the menus that change the project and the open tool windows are locked. Long
tools (convergence, adaptive refinement, parametric study, verification, cross-check) run in the background; the progress and
**Cancel** are in the status bar.

**The default material** of all parts is set after a click on the group **Parts** of the tree. An empty material of a part takes
its own assignment away. Delete a **link** between analyses in the tree with `Delete` or from the context menu.

## Analysis schematic

![Analysis schematic](../images/en/window_schematic.png)

In the **Analysis Schematic** phase the project is shown as cards:

- On the left is the **Model** card (geometry, materials, meshes). Click an item to open its action or settings.
- On the right are the analysis cards with their state (green = solved, orange = needs update, red = error).
- **Linking analyses**: drag a source card onto a target card (or right-click the target card > **Link from**).
- **Assigning a mesh**: drag a mesh row onto an analysis card or use the card's context menu.

## 3D view, picking and camera

Above the 3D view is the viewport toolbar:

- **Pick mode** (**Faces**, **Edges**, **Points**): chooses what a click in the view selects (`Shift + click` adds more).
  **Selection from the picked** saves the picked faces/edges/points as a named selection in the tree.
- **Colour mode** (**Part**, **Face**, **Result**, **Mesh quality**): switches how the 3D scene is coloured.
- **Edges**: shows or hides mesh/geometry edges.
- **Setup**: shows or hides the support, load and connection symbols on the model.
- **Fit** (`F`): fits the whole model into the view.
- **Probe**: click a point on the model to read the result value there.
- **Measure**: click two points on the model to measure the distance in mm.
- **Section**: toggles a section plane through the 3D model.
- **Compare**: opens a second synchronized view beside the main one.

### Camera

Menu **View > Camera** (with keyboard shortcuts):

- **Fit** (`F`)
- **Iso** (`Ctrl+0`)
- **View along X** (`Ctrl+1`), **View along Y** (`Ctrl+2`), **View along Z** (`Ctrl+3`)

## Result display, legend and value filter

![Window in the Results phase](../images/en/window_results.png)

In the **Results** phase the **Result Display** dock and the bottom **Results** dock are active:

- **Result**: choose the **Field** (e.g. `von Mises [MPa]`, `|U| [mm]`), **Case** and coordinate **Axes**.
- **Deformation**: deformation scale factor and **Undeformed** overlay.
- **Colour scale**: **Auto range**, **±0** (symmetric around zero), **Surface only**, **Peaks** clipping, manual **min / max**
  spinners and sliders, number of bands, colour map (**Rainbow** ...), **Reverse**, **Grey outside**, **Legend** placement
  and **Min/Max** markers.
- **Value filter**: check **Show only from** ... **to** to display only elements inside the chosen range (especially useful
  for topology optimization with density from 0.5).
- **Reset defaults**: restores the colour scale and filter defaults.
- **Animation**: the bar below the 3D view (**Play**, loop, **speed**) plays time steps, mode shapes or nonlinear load paths.

## Section plane and comparing two results

![Section plane and result comparison](../images/en/window_section_compare.png)

- **Section**: opens the **Section plane** bar below the viewport header with axis choice (**X**, **Y**, **Z**), **Flip**
  and a position slider.
- **Compare**: splits the 3D area into two views side by side. In the second view you choose another analysis or load case
  (**Compare with**); both views share the camera and the colour scale. With time results the second
  view shows the nearest output time.
- **Probe** reads the values at the time on screen. At the interface of two materials the probe gives the stress of one part,
  the picture the mean of both; the label of the probe says so there.

## File, Edit, View and Help menus

- **File**: **New** (`Ctrl+N`), **Open...** (`Ctrl+O`), **Open Recent**, **Save** (`Ctrl+S`), **Save As...** (`Ctrl+Shift+S`),
  **Import STEP...**, **Replace Geometry (STEP)...**, **Pack for Another Computer...**, **Save Results...**, **Load Results...**,
  **Start page** and exports (the project file holds no results; the window asks before it closes with unsaved results that took
  more than 30 s to compute):
  - **Screenshot (PNG)...** – saves the 3D view with legend and labels,
  - **Animation (GIF)...** – saves an animation to GIF or numbered PNG frames,
  - **Results (CSV)...** – exports result tables to CSV,
  - **Results (VTU, ParaView)...** – exports the volume mesh with result fields for ParaView.
- **Edit**: **Undo** (`Ctrl+Z`) and **Redo** (`Ctrl+Y`).
- **View**: toggle docks (**Model**, **Inspector**, **Results**), **Camera**, **Theme** (Light / Dark), **Icon size**
  (Small / Medium / Large) and **Language** (applies from the next start).
- **Help**:
  - **Tools...** – opens the help dialog with description, procedure and fields of every tool,
  - **User guide** – opens this guide,
  - **Material library (ČSN, EN ...)** – opens the chapter on materials and ČSN steels,
  - **Methods and theory** – opens the technical documentation of solvers and standards.

![Tools help dialog](../images/en/window_help_tools.png)

![Material library with ČSN steel](../images/en/window_material_csn.png)
