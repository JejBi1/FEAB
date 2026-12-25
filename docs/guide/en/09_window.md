# 9. Program window

[Guide contents](../README.md) · Previous: [8. Tools: help for each window](08_tools.md)

What each part of the main window does.

## Layout

![Main window in the Model phase](../images/en/window_model.png)

| Part | Where | Use |
|---|---|---|
| Menu | top | **File**, **Edit**, **Add**, **Materials**, **View**, **Tools**, **Help** |
| Phase bar | under the menu | the five phases; on the right **Calculators** and **Solve** |
| Ribbon | under the phase bar | the buttons of the phase in groups, for example ANALYSIS or ASSESS |
| View bar | above the 3D view | picking, colours, probe, section, comparison |
| Panel **Model** | right | the tree of the project; right-click an item for its menu |
| Panel **Inspector** | right | the form of the selected item |
| Panel **Result display** | right, in the Results phase | field, load case, deformation, colours |
| Panel **Results** | bottom | the tables, **Plots** and **Raw JSON** |
| Status bar | bottom | messages, the progress of a job and **Cancel** |

You can detach or close each panel with the buttons in its header. The menu **View** brings it back.

## Forms

- **Names:** a form shows plain names. The tooltip of a name explains the field and gives its name in the commands and in
  the project file, for example `size` for **Element size**. This guide writes those names in `this type`.
- **Required fields** have a `*`. A wrong value is marked in red and the error is under the field.
- **Numbers:** a decimal comma works like a decimal point. In a list separate values with a decimal comma by semicolons:
  `0,5; 1,5`.
- **Apply:** a change counts after **Apply**. When you select another item first, the change waits with its item and the
  status bar says so. A solve does not use it and warns you.
- **During a job** the tree, the forms and the commands that change the project are locked. The job runs in the background.

## Analysis schematic

![Analysis schematic](../images/en/window_schematic.png)

On the left is the card **Model** with the geometry, the materials and the meshes. On the right each analysis has a card:
green = solved, orange = out of date, red = error.

- **Link two analyses:** drag the source card onto the target card, or right-click the target > **Link from**.
- **Change the mesh of an analysis:** drag the row of the mesh onto its card.
- **Open settings:** click a row or a card.
- **Delete a link:** select it in the tree and press `Delete`.

## View bar

| Control | Use |
|---|---|
| **Faces**, **Edges**, **Points** | what a click picks; `Shift` + click adds another one |
| **Selection from the picked** | saves the picked items as a named selection |
| **Part**, **Face**, **Result**, **Mesh quality** | what the colours show |
| **Edges**, **Setup** | draws the mesh edges; draws the supports, loads and connections |
| **Fit** | shows the whole model |
| **Probe** | click a point to read the result there |
| **Measure** | click two points to measure the distance |
| **Section** | cuts the model with a plane: axis **X**, **Y** or **Z**, **Flip**, a slider |
| **Compare** | shows a second result beside the first one |

**View > Camera** has the views along the axes and their keys.

## Results: display

![Window in the Results phase](../images/en/window_results.png)

- **Result:** the **Field** (stress, displacement, temperature ...), the **Case** (load case, mode, combination) and the
  **Axes** (global or a coordinate system of the project).
- **Deformation:** `deform x` multiplies the automatic scale; 0 = undeformed. **Undeformed** adds the original outline.
- **Colour scale:**
  - **Auto range**, or your own `min` and `max`. The sliders **Max** and **Min** do the same: pull **Max** down to see the
    stress below a peak.
  - **Peaks** leaves the highest values out of the range, for example **Cut 0.5 % peaks**. They turn grey
    (**Grey outside**).
  - **±0** makes the range symmetric about zero. **Surface only** takes the range from the visible nodes.
  - The number of `bands` (0 = smooth), the colour map, **Reverse**, the place of the **Legend**, markers **Min/Max**.
- **Value filter:** **Show only from** ... **to** draws only the elements in the range. Use it for the density of a topology
  optimization.
- **Reset** brings the default display back.

The bar below the view plays modes, time steps and load steps: **Play**, repeat, speed.

## Results: tables

- **Extremes:** min and max of each field and the node of the maximum.
- **Reactions:** the sums per support and the imbalance. See [the equilibrium check](05_checking_results.md#equilibrium).
- **Safety:** the largest von Mises stress and the safety against Re and Rm for each part and case.
- **Modes:** the frequencies and effective masses, or the load factors of buckling.
- **Warnings** of the solver.

## Comparison and probe

![Section plane and result comparison](../images/en/window_section_compare.png)

- **Compare:** choose the second analysis or load case in **Compare with**. Both views share the camera and the colours. With
  time results the second view shows the nearest output time.
- **Probe:** it reads the values at the time on the screen. Where two materials meet, it gives the stress of one part, but
  the picture shows the mean of both. The label then says so.

## Menus

- **File:** new, open and save the project; **Import STEP...** and **Replace Geometry (STEP)...**;
  **Pack for Another Computer...**; **Save Results...** and **Load Results...**. Exports: **Screenshot (PNG)...**,
  **Animation (GIF)...**, **Results (CSV)...** and **Results (VTU, ParaView)...**.
- **View:** the panels, **Camera**, **Theme** (light, dark), **Icon size** and **Language** (from the next start).
- **Help:** the help of the tools, this guide, the chapter on materials, and the methods.

A project file holds no results. When you close unsaved results that took more than 30 s to compute, the window asks first.

The tree has the material of all parts in the group **Parts**. A part without a material of its own uses this one.

![Tools help dialog](../images/en/window_help_tools.png)
