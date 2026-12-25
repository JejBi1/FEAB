# 5. How to spot a wrong result

[Guide contents](../README.md) · Previous: [4. Calculators and materials](04_calculators_materials.md) · Next: [6. Automation](06_automation.md)

A solve without an error message is not yet a correct result. Go through this list before every report.

## Checklist

1. The setup check has no errors and you read the warnings.
2. The deformation looks physical (switch on the **Undeformed** outline; the displacement follows the load).
3. Equilibrium: the sum of the reactions = the load, a small **Imbalance**.
4. The stress maximum is not at a singularity, or you do not assess it there.
5. The mesh is fine enough: convergence or the error estimate.
6. Mesh quality without inverted and distorted elements.
7. An order-of-magnitude check with a calculator ([chapter 4](04_calculators_materials.md)).

## Singularities

![Sharp corner singularity versus a rounded fillet](../images/en/sketch_singularity.png)

The stress at a sharp inner corner, at a fixed edge, under a point force and at the edge of a support grows without limit
when the mesh is refined. Such a peak is not a real stress.

How to find them and what to do:

- **Hot spots** (Results phase): the list of the largest local extremes. A peak at the corner of a support or at a point
  force = a singularity.
- **Peaks** > **Cut 0.5 % peaks** in the **Result display** panel: the singular places turn grey, the rest gets the whole scale.
- Pull the **Max** slider down: you see the distribution below the peak.
- **Path** (path and stress linearization): membrane and bending stress through the wall by ASME VIII-2 5-A instead of the
  peak.
- **Plasticity** (Neuber / Glinka): a local elastic-plastic estimate of a peak above the yield.
- Give inner corners a real radius in the geometry. Spread a point force over a face (an imprint in the mesh or a
  `remote_force`).

The **Results** panel reminds you: "Peak stresses at supports, sharp inner corners and point loads are singularities ...".

## Equilibrium

Tab **Reactions**:

- the sums of the reactions `Sum Fx / Q`, `Sum Fy`, `Sum Fz` per support and case,
- **Imbalance** = the imbalance of the free degrees of freedom. Above 1e-4 the panel shows a red `CHECK` (else `ok`) and the
  summary says **EQUILIBRIUM CHECK FAILED**.

Compare the sum of the reactions with the applied load (force, pressure × area, mass × g). A difference means loads on
other faces than you want, or a load that goes straight into a support (warning `load_on_support`).
For heat the same holds for the heat flows.

## Mesh convergence

One mesh cannot tell whether it is fine enough.

- **Convergence** (Results phase, group REFINE; command `convergence`): solves the analysis on `levels` meshes, each `ratio`
  times finer. Result: Richardson extrapolation, observed order, GCI. The watched `quantity` in a part, selection or point.
  It warns when the value grows without limit with refinement (a singularity).
- **Error** (Zienkiewicz-Zhu error estimate): the relative error in the energy norm per case and the worst elements.
- **Refine** (refine hot spots): adds refinement spheres at the von Mises peaks. Then mesh and solve again.
- **Adaptive** (adaptive ZZ refinement): repeats solve, estimate and refinement down to the target error `target`.

Rule: when the assessed value changes by more than a few per cent between two meshes, the mesh is not good enough.

These tools work on tet10 meshes only.

## Mesh quality

- Colouring **Mesh quality** in the view header: the smallest Jacobian ratio of the elements at a surface node.
- The setup check: `mesh_inverted` (an inverted element, error, the solve does not start), `mesh_distorted` (Jacobian ratio
  below 0.1, warning), `mesh_poor_shape` (a poor shape in 1 % of the elements or more, warning). The message names the
  worst element and its position.
- Fix: a finer mesh or local refinement, `curvature_elements`, `high_order_optimize`, `second_order_linear` = true
  (straight element edges), removing small faces and edges in CAD.

Limits and sources: [kernel.md#mesh_quality](../../methods/en/kernel.md#mesh_quality).

## Warnings of the setup check

The code is in the output of the command `check_setup`; the window shows the item and the message.

| Code | Level | Meaning | What to do |
|---|---|---|---|
| `no_material`, `part_no_material`, `no_default_material` | error | a part without a material; several materials without an assignment | assign a material to the part |
| `material_property` | error / warning | E, density, k, cp, alpha or Re is missing for this analysis type | add the property |
| `material_strength` | info | without Re and Rm there is no safety table | add Re, Rm |
| `no_support` | error | no supports (heat: no heat outlet) = a singular problem | add a support |
| `mechanism` | warning | the supports hold some directions only: rigid motion | add a support in the free direction |
| `free_free` | info | modal analysis without supports: 6 rigid modes at 0 Hz | fine when intended |
| `no_load`, `empty_case` | warning | no load / an empty case: the result is zero | add a load |
| `no_excitation` | error | a response without excitation (`sine_base`, `random_base`, `shock_base`; `harmonic` also takes forces) | add the excitation |
| `selection_empty` | error / warning | the selection has no face on the mesh or the geometry | fix the selection; mesh again after a STEP change |
| `selection_faces` | warning | the selection lists face numbers that the geometry does not have | choose the faces again |
| `geometry_changed` | warning | the geometry file was written over after the faces were chosen; the numbers may belong to other faces | replace the geometry with the same file (`replace_geometry`) |
| `selection_unused` | info | nothing uses the selection | delete or use it |
| `load_on_support` | warning | a load on faces that a support holds: it goes straight into the reaction | move the load |
| `support_overlap` | warning | two supports hold the same faces: over-constrained | keep one |
| `duplicate_load` | warning | two equal loads on the same selection add up | delete one |
| `temperature_table` | warning | the temperature table of a material is not evaluated in this type | expect the constants |
| `source_unsolved` | info | the source analysis is solved first | nothing |
| `mesh_inverted`, `mesh_distorted`, `mesh_poor_shape` | see above | mesh quality | see above |

## Verification commands

**Tools > Verification & Study**:

- **Verification Gate (NAFEMS)** (`verification`): closed-form cases and NAFEMS LE1, LE10, T1, FV32 solved end to end;
  reference, FEAB value, deviation. Run it after the installation or an update. The result can go into the report.
- **Cross-check (CalculiX)** (`cross_check`): the same discrete model of a `static` or `modal` solved in CalculiX and
  compared with the own solver. A large difference = an error of the setup or the model, not of the mesh.
- **Mesh Convergence** (`convergence`), **Refine Hot Spots**, **Adaptive Refinement (ZZ)**: see above.
- **Reproducibility Info** (`reproducibility`): the versions of FEAB, the libraries and the solvers.
- **Parametric Study** (`parametric_study`): a table of watched results over design points.
- With the Nastran module: **Export Nastran BDF...** and **Compare Nastran OP2...**.

## Typical mistakes

- Assessing the von Mises maximum at a fixed edge (a singularity).
- Mass in kg instead of t (point mass, density in kg/mm³): the mass is 1000 times too large, the frequencies come out
  ~31 times too low (√1000).
- Modal analysis without density: error `material_property`.
- A result with the **OUT OF DATE** badge in a report: the model changed after the solve; solve again.
- Linear statics far above Re: the result is only an elastic estimate (tab **Safety**, summary "stress above Re").
  Use **Plasticity** or `nonlinear_static`.
