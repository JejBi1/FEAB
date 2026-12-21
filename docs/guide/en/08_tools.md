# 8. Tools: help for each window

[Guide contents](../README.md) · Previous: [7. Solving on another computer](07_remote.md) · Next: [9. Program window](09_window.md)

![Tools help dialog](../images/en/window_help_tools.png)

This chapter is made from the help of the program (`feab/ui/tool_help.py`, `python -m feab.ui.tool_help`). The button **Help** of each tool window and the menu **Help > Tools** show the same text.

## Tools: overview

The tools work on a solved result or prepare the model. Open them from the menu **Tools** or from the ribbon of
the phase **Results**. Each tool window has a short summary at the top and the button **Help** that shows the full
instructions on the right. The description of each field is in the tool tip of its name.

Common use:

1. Select the **Analysis**. Most tools need a solved analysis that is up to date.
2. Fill in the fields (the fields with * are required). Units: mm, N, MPa.
3. **Run**. The result is in the tab **Table**, curves in the tab **Plot**, all data in the tab **Raw JSON**.
   An error message shows in the tab **Raw JSON**.

The same tools are commands of MCP and of the command line (the command name is in the tool tip of a field and in the
heading of each part).

**Model Setup**: Set Case Category, Add Combination, Remove Combination, Solver Memory Budget

**Post-processing**: Hot Spots, Path & Stress Linearization, Section Force, Error Estimate (Zienkiewicz-Zhu), Plasticity (Neuber / Glinka), Load Combinations (EN 1990), Envelope

**Assessments**: ECSS Margins of Safety, Bolt Assessment (VDI 2230), Bolt Margins (ECSS), Weld Assessment (EN 1993), Steel Check (EN 1993-1-1), Crack Assessment (BS 7910 FAD, Paris), Sine Assessment

**Verification & Study**: Cross-check (CalculiX), Verification Gate (NAFEMS), Reproducibility Info, Mesh Convergence, Refine Hot Spots, Adaptive Refinement (ZZ), Parametric Study

## Model Setup

### Set Case Category

Command: `set_case_category`

*Sets the EN 1990 action of a load case (permanent, variable, accidental) and the class of the psi factors.*

#### Purpose
Preparation for **Load Combinations (EN 1990)**: the combinations are made from the categories.

#### Fields
- **Action (EN 1990)**: permanent G (self weight, fixed parts), variable Q (imposed, snow, wind, temperature),
  accidental A; empty = the case is not in the generated combinations.
- **Class (psi factors)**: the category of imposed load of Table A1.1 (A residential, B office ...), snow, wind,
  temperature. It gives psi0, psi1, psi2.
- **Exclusive group**: variable cases with the same group name do not act together (for example wind from four
  directions).

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load case * (`case`) | The load case to evaluate. |  |
| Action (EN 1990) * (`category`) | permanent = G (self weight, fixed parts); variable = Q (use, snow, wind, temperature); accidental = A; empty = not in the generated combinations. (`permanent` = Permanent (G), `variable` = Variable (Q), `accidental` = Accidental (A)) | `permanent` |
| Class (psi factors) (`psi_class`) | Variable action: the class of EN 1990 Table A1.1 that gives psi0, psi1, psi2. (`A` = A - domestic, residential, `B` = B - office, `C` = C - congregation areas, `D` = D - shopping, `E` = E - storage, `F` = F - traffic, vehicle <= 30 kN, `G` = G - traffic, 30 to 160 kN, `H` = H - roofs, `snow` = Snow (altitude <= 1000 m), `snow_high` = Snow (altitude > 1000 m), `wind` = Wind, `temperature` = Temperature (non-fire)) | `A` |
| Exclusive group (`exclusive`) | Variable cases with the same group name never act together (for example the wind directions). Empty = no group. |  |

### Add Combination

Command: `add_combination`

*Adds your own combination of load cases: the sum of factor × case (linear superposition).*

#### Purpose
Your own combinations out of EN 1990 (for example 1.0 × weight + 1.5 × service force) without a new solve: the
results are added.

#### Fields
- **Name**: not the name of a load case; the same name replaces a combination.
- **Factors (JSON)**: `{"case": factor, ...}`, for example `{"Dead": 1.35, "Snow": 1.5}`. The cases must be in the
  analysis (the first two are filled in).
- **Kind**: ULS / SLS ... (for the filter of **Envelope**), empty = user.

#### Caution
Linear statics only (superposition does not apply to nonlinear tasks).

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Name * (`name`) | Name of the new combination (not the name of a load case). The same name replaces a combination. | `ULS_1` |
| Factors (JSON) * (`factors_json`) | Load case and its factor, for example {"Dead": 1.35, "Snow": 1.5}. The names must be load cases of the analysis. | `{"Load": 1.35}` |
| Kind (`kind`) | What the combination checks. The envelope can show one kind only. (`ULS`, `ULS accidental`, `SLS characteristic`, `SLS frequent`, `SLS quasi-permanent`) |  |

### Remove Combination

Command: `remove_combination`

*Removes a load combination from the analysis (or all of them).*

#### Fields
**Combination**: the name of the combination, empty = all combinations of the analysis.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Combination (`name`) | The combination to remove (empty = all combinations of the analysis). |  |

### Solver Memory Budget

Command: `set_memory_budget`

*Sets how much memory the solver can use. 0 = automatic (80 % of the free memory).*

#### Purpose
A large model can fill the memory of the computer. The budget prevents a slow or stopped system; when the memory is not
sufficient, the solver uses a smaller precision (float32) or gives an error before the memory is full.

#### Fields
**Memory budget** in GB; 0 = 80 % of the free memory. It applies to this session (until the program closes).

#### Result
The budget that is set (`memory_budget_gb`).

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Memory budget (`gb`) | The largest memory that the solver can use. 0 = automatic (80 % of the free memory). | 4.0 GB |

## Post-processing

### Hot Spots

Command: `hotspots`

*Finds the places with the largest (or smallest) values of a result: local extremes, not only the global one.*

#### Purpose
A quick view of where the model has the highest load. It lists local extremes of a field (von Mises, displacement ...)
with position, part and the share of the global extreme.

#### Needs
A solved analysis that is up to date, with nodal results.

#### Steps
1. Select the **Analysis**. Keep **Load case** empty: the case with the global extreme is used.
2. **Number of spots** = how many extremes. **Smallest distance** prevents that all spots are in one notch
   (0 = 5 % of the model size).
3. **Largest values** off = minima (for example the most negative principal stress).
4. Optionally **Only parts** (names separated by commas) and **Leave out near** (selections, for example the interface
   with a rigid part or a support) with a **Band width**: no spots on these faces and in the band around them.
5. **Run**.

#### Result
Table: rank, coordinates x, y, z [mm], value, share of the extreme and part.

#### Caution
Stress maxima at supports, sharp corners and point loads are **singularities**: they increase with each mesh refinement.
Check them with **Mesh Convergence** (a point at the extreme), or leave them out with **Leave out near**. The
membrane and bending stress through the thickness come from **Path & Stress Linearization**.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load case (`case`) | The load case to evaluate (empty = the case with the extreme value). |  |
| Number of spots (`n`) | How many local extremes are listed. | 5 |
| Smallest distance (`radius`) | Two spots are at least this far apart. 0 = 5 % of the model size. | 0.0 mm |
| Largest values (`largest`) | On: the largest values (maxima). Off: the smallest values (minima). | True |
| Only parts (`parts`) | Names of parts separated by commas: only their nodes are searched (empty = all parts). |  |
| Leave out near (`exclude`) | Selections separated by commas: their faces and the band around them are left out (an interface or a support with singular peaks). |  |
| Band width (`exclude_distance`) | Width of the band left out around the selections. 0 = the smallest distance. | 0.0 mm |

### Path & Stress Linearization

Command: `path_results`

*Results along a straight path between two points, and stress linearization (membrane, bending, peak by ASME VIII-2).*

#### Purpose
- the stress or displacement through a wall, along an edge, across a notch (plot),
- **stress linearization** for pressure vessels and welds: the stress on the path is split into membrane (mean),
  bending (linear) and peak (the rest).

#### Needs
A solved analysis with a solid (tet10) mesh.

#### Steps
1. **Start point** and **End point** in mm. Read the coordinates with **Probe** or **Measure** in the view.
   For linearization, put the points on the two surfaces of the wall, the path normal to the wall.
2. **Points** = number of points on the path (odd: Simpson rule; 21 to 41 is sufficient).
3. **Run**. The tab **Plot** shows the fields along the length s [mm].

#### Result
The field values at the path points; for statics also membrane, bending and peak stress with the von Mises and Tresca
equivalents at the two ends.

#### Caution
A point outside the mesh (more than 5 % of the element size) is an error. Do not put the path through a singularity.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Start point * (`start`) | Start of the path (x, y, z). Linearization: a point on the surface of the wall. | [0.0, 0.0, 0.0] mm |
| End point * (`end`) | End of the path (x, y, z). Linearization: the point on the opposite surface of the wall. | [100.0, 0.0, 0.0] mm |
| Points (`points`) | Number of equally spaced points on the path (odd: Simpson rule). | 21 |
| Load case (`case`) | The load case to evaluate (empty = the case with the extreme value). |  |

### Section Force

Command: `section_force`

*Force and moment through a cut of the model (a plane by a point and a normal): internal forces as for a beam.*

#### Purpose
A check of the equilibrium, the design of a joint, internal forces for a hand calculation (normal force, shear,
bending and torsion moment in the cut).

#### Needs
A solved static analysis.

#### Steps
1. **Point of the cut** = a point of the cut plane; the moments are about it.
2. **Normal of the cut** = the direction normal to the plane. The positive side is on the side of the normal.
3. **Load cases**: empty = all.
4. **Run**.

#### Result
Per case the force and moment of the negative side on the positive side, normal force N (> 0 tension), shear, torsion
and bending moment.

#### Caution
Springs, rigid faces and bolts across the cut are not counted (their forces are not element forces).

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Point of the cut * (`point`) | A point of the cut plane. The moments are about it. | [0.0, 0.0, 0.0] mm |
| Normal of the cut * (`normal`) | The normal of the cut plane. The result is the force of the negative side on the positive (normal) side. | [1.0, 0.0, 0.0] |
| Load cases (`cases`) | Names of load cases or combinations, separated by commas (empty = all). |  |

### Error Estimate (Zienkiewicz-Zhu)

Command: `error_estimate`

*Estimate of the discretization error (Zienkiewicz-Zhu): how much the result depends on the mesh, and where to refine.*

#### Purpose
One solve tells you if the mesh is fine enough, and where the error is largest.

#### Needs
A solved static analysis.

#### Result
- **eta** = global relative error in the energy norm (below 5 % good, above 10 % refine),
- the elements with the largest indicator **eta_e** (1 = an average share of the error; refine where eta_e >> 1),
  their centroid and part.

#### Caution
A local peak at a singularity (re-entrant corner, point load, support edge) does not go away with refinement. For an
automatic refinement use **Adaptive Refinement (ZZ)**.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load cases (`cases`) | Names of load cases or combinations, separated by commas (empty = all). |  |
| Elements in the list (`top`) | Number of elements with the largest error that the table shows. | 10 |

### Plasticity (Neuber / Glinka)

Command: `plasticity_assessment`

*Local elastic-plastic stress and strain at the peaks of a linear result (Neuber and Glinka).*

#### Purpose
A linear result shows a stress above the yield in a notch. This tool estimates the real (plastic) stress and strain
without a nonlinear solve.

#### Needs
A solved linear static analysis. The material of the part must have **Re** (and optionally **plastic_Et** or
**plastic_curve**).

#### Steps
1. **Load case**: empty = all.
2. **Number of peaks** per case.
3. **Allowed strain**: for example 0.05 = 5 %; 0 = no check.

#### Result
Per peak the elastic stress, the stress and strain by Neuber (upper estimate) and by Glinka (lower estimate).

#### Caution
The rules apply to a **small plastic zone** only. A part with a large zone above the yield is marked in the result:
solve a nonlinear static analysis there.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load case (`case`) | The load case to evaluate (empty = all cases). |  |
| Number of peaks (`n`) | How many stress peaks are evaluated per case. | 5 |
| Allowed strain (`strain_limit`) | The allowed total strain (for example 0.05 = 5 %). 0 = no check. | 0.0 |

### Load Combinations (EN 1990)

Command: `en1990_combinations`

*Makes the load combinations of EN 1990 (ULS 6.10, SLS characteristic, frequent, quasi-permanent) from the categories of the load cases.*

#### Purpose
Automatic combinations for structures, in place of entering them by hand.

#### Needs
A static analysis whose load cases have a category: **Tools > Model Setup > Set Case Category...** (permanent G,
variable Q with a psi class, accidental A).

#### Steps
1. Set the category of each case.
2. Select the **ULS expression**: 6.10, or 6.10ab (the less favourable of 6.10a and 6.10b).
3. The **gamma** factors of your national annex (recommended: gamma_G = 1.35, gamma_Q = 1.5).
4. **Run**. The new combinations replace the combinations made before (your own combinations stay).

#### Result
The list of combinations with their factors. After the solve the combinations are more cases of the result;
**Envelope** gives the overview.

#### Caution
Each variable action is taken as unfavourable. The permanent actions are all with gamma_G,sup or all with gamma_G,inf.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| ULS expression (`expression`) | 6.10 = one expression; 6.10ab = the less favourable of 6.10a and 6.10b. (`6.10`, `6.10ab`) | `6.10` |
| gamma_G,sup (`gamma_G_sup`) | Partial factor of the permanent actions, unfavourable. | 1.35 |
| gamma_G,inf (`gamma_G_inf`) | Partial factor of the permanent actions, favourable. | 1.0 |
| gamma_Q (`gamma_Q`) | Partial factor of the variable actions. | 1.5 |

### Envelope

Command: `envelope`

*Envelope of a result over the combinations or cases: in each node the largest (smallest) value and the governing case.*

#### Purpose
After you make combinations, find the governing combination and the largest value over all of them.

#### Needs
A solved static analysis with combinations or more load cases.

#### Steps
1. **Over**: combinations, load cases or both.
2. **Kind**: only ULS, only SLS ... (empty = all).
3. **Largest values** off = minima.
4. **Run**.

#### Result
The extreme, its node and governing case, the governing cases with the number of nodes they govern, and the range.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Over (`over`) | Which cases the envelope covers. (`combinations` = Combinations, `cases` = Load cases, `all` = Cases and combinations) | `combinations` |
| Kind (`kind`) | Only the combinations of this kind (empty = all). (`ULS`, `ULS accidental`, `SLS characteristic`, `SLS frequent`, `SLS quasi-permanent`) |  |
| Largest values (`largest`) | On: the largest value of each node. Off: the smallest value. | True |
| Governing cases (`top`) | How many governing cases are listed. | 5 |

## Assessments

### ECSS Margins of Safety

Command: `margins` (only with the optional module `feab-space`)

*Margins of safety by ECSS-E-ST-32-10 (space): MoS on yield and ultimate for each part.*

#### Purpose
The assessment of parts by the European space standard. For each part and load case:

- MoS_yield = Re / (FOSY · KM · KP · KQ · σ_vM) − 1
- MoS_ultimate = Rm / (FOSU · KM · KP · KQ · σ_vM) − 1

A positive margin = pass, a negative margin = fail.

#### Needs
A solved static analysis. The material of each part must have **Re** and **Rm** (a library material has them).

#### Fields
- **FOSY**, **FOSU** = factors of safety on yield and ultimate (ECSS flight hardware 1.1 and 1.25; test articles and
  other fields as specified).
- **KM** model, **KP** project, **KQ** qualification: more uncertainty factors, 1 = none.
- **Load cases**: empty = all cases and combinations.

#### Result
Table of the parts: governing case, largest von Mises, MoS on yield and ultimate and the smallest margin.

#### Caution
The margin uses the largest stress of the part, also a singularity at a support. Check the place of the maximum
(**Hot Spots**). Temperature-dependent materials use Re(T), Rm(T) in each node.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load cases (`cases`) | Names of load cases or combinations, separated by commas (empty = all). |  |
| FOSY (`FOSY`) | Factor of safety on yield (ECSS-E-ST-32-10: 1.1 for flight hardware). | 1.1 |
| FOSU (`FOSU`) | Factor of safety on ultimate (ECSS-E-ST-32-10: 1.25 for flight hardware). | 1.25 |
| KM (`KM`) | Model factor (uncertainty of the model; 1 = none). | 1.0 |
| KP (`KP`) | Project factor (a margin that the project asks for; 1 = none). | 1.0 |
| KQ (`KQ`) | Qualification factor (1 = none). | 1.0 |

### Bolt Assessment (VDI 2230)

Command: `assess_bolts`

*Assessment of each bolt of the model by VDI 2230 with the forces from the FE result (axial, shear, bending).*

#### Purpose
A full assessment of a bolted joint (bolt stress, surface pressure, slip, separation, fatigue) with the force split
from the FE model.

#### Needs
A static analysis with a **bolt** connection (Add > Connection > bolt) with preload, solved.

#### Result
Per bolt and case the table of the VDI 2230 checks with utilization, the governing check and the worst case.

#### Caution
The FE preload is the preload after embedding. For another meaning and more options use the command `assess_bolts`
of MCP / the command line.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load cases (`cases`) | Names of load cases or combinations, separated by commas (empty = all). |  |

### Bolt Margins (ECSS)

Command: `bolt_margins` (only with the optional module `feab-space`)

*Bolt margins by ECSS-E-HB-32-23: joint separation, bolt yield and ultimate, slip.*

#### Purpose
A space-style assessment of the bolts with preload scatter and factors of safety.

#### Needs
A static analysis with bolts (as **Bolt Assessment**).

#### Fields
- **Preload scatter**: accuracy of the tightening (0.25 = ±25 % torque wrench; 0.1 angle-controlled).
- **FOSY**, **FOSU**, **FOS separation**, **FOS slip**: factors of safety.
- **Friction coefficient**: > 0 adds the slip check.

#### Result
Per bolt and case the margins (MoS) and the governing one, the smallest margin of each bolt and pass / fail.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load cases (`cases`) | Names of load cases or combinations, separated by commas (empty = all). |  |
| Preload scatter (`scatter`) | Scatter of the preload of the tightening method (0.25 = +-25 %, torque wrench). | 0.25 |
| FOSY (`FOSY`) | Factor of safety on yield (ECSS-E-ST-32-10: 1.1 for flight hardware). | 1.1 |
| FOSU (`FOSU`) | Factor of safety on ultimate (ECSS-E-ST-32-10: 1.25 for flight hardware). | 1.25 |
| FOS separation (`FOS_sep`) | Factor of safety on joint separation (gapping). | 1.2 |
| FOS slip (`FOS_slip`) | Factor of safety on slip. | 1.1 |
| Friction coefficient (`mu`) | Friction in the joint plane for the slip margin. 0 = no slip check. | 0.0 |

### Weld Assessment (EN 1993)

Command: `assess_welds`

*Assessment of the welds of the model by EN 1993-1-8 (directional method) from the line forces of the weld contact, optional fatigue.*

#### Purpose
The check of fillet and butt welds with FE stresses: σ⊥, τ⊥, τ∥ in the throat, utilization per weld segment.

#### Needs
A static analysis with a **weld** connection (Add > Connection > weld), solved.

#### Result
Per weld and case the segment table (line forces f_n, f_o, f_l [N/mm], throat stresses, utilization) and the
governing segment; with fatigue also the hot-spot stress at the toe (IIW).

#### Caution
By default the weld root is open (bonded only in the weld strips); see `limitation` in the result.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load cases (`cases`) | Names of load cases or combinations, separated by commas (empty = all). |  |

### Steel Check (EN 1993-1-1)

Command: `steel_check`

*Check of the steel members of a frame by EN 1993-1-1: section class, section resistance, buckling, lateral-torsional buckling, interaction.*

#### Purpose
The member check of frames and trusses as in structural programs.

#### Needs
A solved **frame_static** analysis. The yield strength fy = Re of the section material.

#### Fields
- **gamma_M0**, **gamma_M1**: partial factors (recommended 1.0).
- **Load cases**: empty = all.

#### Result
Per member the governing check (6.2 section, 6.3.1 buckling, 6.3.2 LTB, 6.3.3 interaction) and the largest utilization.

#### Caution
The buckling lengths are the member lengths (factor 1). Other factors and restrained members: the command
`steel_check` (MCP, command line).

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load cases (`cases`) | Names of load cases or combinations, separated by commas (empty = all). |  |
| gamma_M0 (`gamma_M0`) | Partial factor of the cross-section resistance (EN 1993-1-1, 6.1; national annex). | 1.0 |
| gamma_M1 (`gamma_M1`) | Partial factor of the member resistance to buckling (EN 1993-1-1, 6.1; national annex). | 1.0 |

### Crack Assessment (BS 7910 FAD, Paris)

Command: `crack_assessment`

*Crack assessment by BS 7910 (FAD, option 1) and Paris crack growth: the critical size and the life.*

#### Purpose
Find if a given crack is acceptable, its critical size and the number of cycles to failure.

#### Needs
A solved static analysis with a tet10 mesh. The stress is taken on a path through the wall (as **Path & Stress
Linearization**).

#### Steps
1. **Start point** = point on the surface where the crack starts; **End point** = point on the opposite surface.
2. **Cracked body** and **Crack shape** (plate: surface, embedded, corner, through, edge; cylinder; bar; hole).
3. The crack size **a** (depth) and **c** (half length).
4. Material: **Toughness K_mat** [MPa√m], Re and Rm (0 = from the material), Paris law **C**, **m**, threshold **dK_th**.
5. The cycle: **Load case** and **Case of the minimum** (or **Range factor**).
6. **Required life** in blocks (0 = no check).

#### Result
K_r, L_r and the point in the FAD, the load factor to the FAD line, the critical size, the life in cycles and blocks
and the growth history of a, c.

#### Caution
All stresses are primary. The default C and m (1.65e-8, 3) are those of BS 7910 for steel in air; for another
environment use the values of the standard.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Start point * (`start`) | Point on the surface where the crack starts. | [0.0, 0.0, 0.0] mm |
| End point * (`end`) | Point on the opposite surface of the wall. | [0.0, 0.0, 10.0] mm |
| Cracked body (`geometry`) | plate, cylinder (pipe, vessel), solid round bar or plate with a hole. (`plate` = Plate, `cylinder` = Cylinder (pipe, vessel), `bar` = Round bar, `hole` = Plate with a hole) | `plate` |
| Crack shape (`crack`) | Plate: surface, embedded, corner, through, edge; cylinder: surface, through; bar: surface, circumferential; hole: through. (`surface` = Surface (semi-elliptical), `embedded` = Embedded, `corner` = Corner, `through` = Through the wall, `edge` = Edge, `circumferential` = Circumferential (all round)) | `surface` |
| Crack depth a (`a`) | Crack depth a (embedded crack: half height). | 2.0 mm |
| Half length c (`c`) | Half length c of the crack along the surface. | 10.0 mm |
| Plate width (`width`) | Plate width (0 = wide plate). | 0.0 mm |
| Cracked surface (`location`) | Cylinder: the surface at the start point. (`inside` = Inside, `outside` = Outside) | `inside` |
| Orientation (`orientation`) | Cylinder: crack along the axis (hoop stress) or around it (axial stress). (`axial` = Axial, `circumferential` = Circumferential) | `axial` |
| Inner radius Ri (`Ri`) | Cylinder: inner radius. | 0.0 mm |
| Bar diameter D (`D`) | Bar diameter (0 = the length of the path). | 0.0 mm |
| Hole radius (`hole_radius`) | Plate with a hole: hole radius. | 0.0 mm |
| Cracks at the hole (`cracks`) | Hole: a crack on one side or on both sides. (`1`, `2`) | 1 |
| Depth of the centre d (`d`) | Embedded crack: depth of its centre below the start surface (0 = mid-wall). | 0.0 mm |
| Bending restrained (`bending_restrained`) | Edge crack: the bending of the section is restrained (default: free to bend). | False |
| At a weld toe (`weld_toe`) | Surface crack at a weld toe: M_k factor of Bowness and Lee. | False |
| Attachment length L (`weld_L`) | Weld toe: attachment footprint L, toe to toe. | 0.0 mm |
| Load case (`case`) | The load case to evaluate. |  |
| Case of the minimum (`case_min`) | Case of the minimum stress of the cycle (empty = range factor x case). |  |
| Range factor (`range_factor`) | Stress range / stress of the case. | 1.0 |
| Toughness K_mat * (`K_mat`) | Fracture toughness of the material. | 100.0 MPa sqrt(m) |
| Re (`Re`) | Yield strength (0 = from the material). | 0.0 MPa |
| Rm (`Rm`) | Tensile strength (0 = from the material). | 0.0 MPa |
| Paris C (`C`) | Paris law coefficient C (da/dN in mm/cycle, dK in MPa sqrt(m)). | 1.65e-08 |
| Paris m (`m`) | Paris law exponent m. | 3.0 |
| Threshold dK_th (`dK_th`) | Threshold of the stress intensity range: no growth below it. | 2.0 MPa sqrt(m) |
| Cycles per block (`cycles_per_block`) | Cycles of the load in one block (for example one flight, one day). | 1.0 |
| Required life (`design_blocks`) | Required life in blocks (0 = not checked). | 0.0 |

### Sine Assessment

Command: `sine_assessment`

*Sine vibration at a probe: resonances, amplification Q and the margin to a limit in dB, with notching of the input.*

#### Purpose
For a sine vibration test, find the resonances of the equipment and where the input must be reduced (notching) so that
the limit at the unit is not exceeded.

#### Needs
A solved **harmonic** analysis with base excitation and a **probe** at the unit (Add > Probe).

#### Steps
1. Select the **Probe** and the **Quantity** (acceleration in g, displacement, stress).
2. **Limit** = the allowed response (for example the qualification level of the unit in g).
3. **Run**.

#### Result
The resonances (frequency, amplification, Q from the half-power points), the margin 20·log10(limit / response) dB and
the notched input profile with the notch bands.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Probe * (`probe`) | The probe (a point of the model) whose response is evaluated. |  |
| Quantity (`key`) | The response at the probe that is evaluated. (`acc_g` = Acceleration [g], `u_mm` = Displacement [mm], `von_mises_MPa` = von Mises stress [MPa]) | `acc_g` |
| Limit (`limit`) | The allowed response at the probe in the unit of the quantity (for example the qualification level of the unit). It gives the margin in dB and the notching. | 20.0 |

## Verification & Study

### Cross-check (CalculiX)

Command: `cross_check`

*Solves the same model in CalculiX and compares the displacements, stresses, reactions or frequencies with the FEAB result.*

#### Purpose
An independent check of the result with a second solver (for the report and quality control).

#### Needs
A static or modal analysis and CalculiX installed (the installer can download it).

#### Result
The largest relative differences of displacement, von Mises stress, reactions or frequencies and the MAC of the mode
shapes. A difference of 1 to 2 % is usual (another stress smoothing).

#### Caution
The solve runs as a separate process and takes as long as a second solve. **Keep the CalculiX files** keeps the input
and the result files for a check.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Keep the CalculiX files (`keep_files`) | Keep the input and the result files of CalculiX for a check. | False |

### Verification Gate (NAFEMS)

Command: `verification`

*Runs the verification benchmarks (NAFEMS and closed-form solutions) and compares FEAB with the reference: a check of the installation.*

#### Purpose
Evidence that the program calculates correctly on this computer (for QA and the report).

#### Needs
Nothing: each benchmark is a separate model in a temporary folder; the open project does not change.

#### Result
Per quantity the reference, the FEAB value, the deviation, the tolerance and passed.

#### Caution
The run takes some minutes.

#### Fields of the form

No parameters.

### Reproducibility Info

Command: `reproducibility`

*Lists the versions of the program, the libraries and the solver, the operating system and the SHA-256 of the project: for the report and reproducibility.*

#### Purpose
So that the calculation can be repeated with the same result: the report must give the versions that made the result.

#### Result
Versions of FEAB (and the git commit), Python, the libraries (numpy, scipy, gmsh ...) and CalculiX, the OS, the SHA-256
of the project and the mesh settings.

#### Fields of the form

No parameters.

### Mesh Convergence

Command: `convergence`

*Mesh convergence: solves the task on more and more refined meshes and gives the extrapolated value and the error (GCI).*

#### Purpose
Evidence that the result does not depend on the mesh (most standards and customers ask for it in the report).

#### Steps
1. **Quantity**: largest von Mises in the **Load case** (an analysis with more than one case needs it), or frequency
   of a mode (**Mode**).
2. **Number of meshes**: 3 or more gives the GCI. **Refinement ratio** 1.3 to 2.
3. **Refinement**: global (whole mesh) or local (only refinement spheres and face sizes: faster).
4. **Run**. The project and its results are restored afterwards.

#### Result
The value on each mesh, the Richardson extrapolation, the observed order p, the GCI and warnings.

#### Caution
If the value increases and does not settle, the maximum is at a **singularity** (corner, support, point load): do not
assess the stress there. The run takes some solves.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Quantity (`quantity`) | The result that is tracked on the finer meshes. (`max_von_mises` = Largest von Mises stress, `frequency` = Frequency of a mode) | `max_von_mises` |
| Number of meshes (`levels`) | How many meshes are solved (the first is the current mesh). 3 or more gives the GCI. | 3 |
| Refinement ratio (`ratio`) | Each mesh is this many times finer than the one before (1.3 to 2). | 1.5 |
| Refinement (`refine`) | global = every element size of the mesh; local = only the refinement spheres and face sizes. (`global` = Global (whole mesh), `local` = Local (spheres, face sizes)) | `global` |
| Load case (`case`) | Quantity von Mises: the load case whose largest stress is tracked (an analysis with more than one case needs it). |  |
| Mode (`mode`) | Quantity frequency: the number of the elastic mode. | 1 |

### Refine Hot Spots

Command: `refine_hot_spots`

*Adds refinement spheres to the mesh at the places of the largest stress. Then mesh and solve again.*

#### Purpose
A quick local refinement where it is necessary, without entering the spheres by hand.

#### Fields
- **Number of spheres**: how many peaks get a sphere.
- **Sphere radius**: 0 = 2 × the global element size. **Element size in the sphere**: 0 = global / 4.
- **Replace old spheres**: removes the spheres of the mesh before.

#### Caution
Peaks at singularities (support edge, point load, sharp re-entrant corner) are **not** excluded. Check them with
**Mesh Convergence**.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Number of spheres (`count`) | How many stress peaks get a refinement sphere. | 3 |
| Sphere radius (`radius`) | Radius of the spheres (0 = 2 x the global element size). | 0.0 mm |
| Element size in the sphere (`size`) | Element size in the spheres (0 = global size / 4). | 0.0 mm |
| Replace old spheres (`replace`) | Remove the refinement spheres of the mesh before. | False |

### Adaptive Refinement (ZZ)

Command: `adapt_mesh`

*Adaptive refinement: solves, estimates the error (ZZ) and refines the mesh until the error is below the target.*

#### Purpose
An automatically sufficient mesh without tuning by hand.

#### Fields
- **Target error**: 0.05 = 5 % in the energy norm.
- **Cycles**: the largest number of refine and solve cycles.
- **Spheres per cycle** and **Size factor** (new / old element size in a sphere).

#### Result
A row per cycle: nodes, elements, error eta, largest von Mises, and if the target was reached. The refined mesh stays
in the project.

#### Caution
A singularity keeps its error: the cycles end and the target is not reached. Then increase the target, or remove the
singularity (a fillet, a distributed support).

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Target error (`target`) | Relative error (energy norm) to reach, for example 0.05 = 5 %. | 0.05 |
| Cycles (`cycles`) | The largest number of refine and solve cycles. | 4 |
| Spheres per cycle (`spheres`) | Refinement spheres per cycle at the largest element errors. | 20 |
| Size factor (`factor`) | New element size / old element size in a sphere. | 0.5 |

### Parametric Study

Command: `parametric_study`

*Parametric study: solves the project for more values of parameters (mesh, material, size ...) and lists the watched results in a table.*

#### Purpose
Sensitivity studies and design variants without changing the project by hand.

#### Fields
- **Parameters (JSON)**: a path in the project and its values, for example
  `{"mesh.size": [8, 5, 3]}` or `{"materials[Steel].E": [200000, 210000]}`. More paths = a grid of all combinations.
- **Watched results (JSON)**: list of `"analysis:path in its summary"`, for example
  `["Static:cases.Load.max_von_mises_MPa", "Static:cases.Load.max_displacement_mm"]`.
  The case names and paths are in the tab **Raw JSON** of the results after the solve.

#### Result
A row per point: parameter values, watched values and an error if the point failed. The project does not change.

#### Caution
Each point is one meshing and one solve: the number of points = the product of the numbers of values.

#### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Parameters (JSON) * (`parameters_json`) | Path in the project and its values, for example {"mesh.size": [8, 5]} or {"materials[Steel].E": [200000, 210000]}. More paths make a grid of all combinations. | `{"mesh.size": [8.0, 5.0]}` |
| Watched results (JSON) * (`watch_json`) | List of "analysis:path in its summary", for example ["Static:cases.Load.max_von_mises_MPa", "Static:cases.Load.max_displacement_mm"]. | `["Static:cases.Load.max_von_mises_MPa"]` |
