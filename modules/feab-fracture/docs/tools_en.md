# Tools of the module feab-fracture

Made from the help of the module (`python -m feab.ui.tool_help`). The button **Help** of the tool window shows the same text.

## Crack Assessment (BS 7910 FAD, Paris)

Command: `crack_assessment` (optional module `feab-fracture`)

*Crack assessment by BS 7910 (FAD, option 1) and Paris crack growth: the critical size and the life.*

### Purpose
Find if a given crack is acceptable, its critical size and the number of cycles to failure.

### Needs
A solved static analysis with a tet10 mesh. The stress is taken on a path through the wall (as **Path & Stress
Linearization**).

### Steps
1. **Start point** = point on the surface where the crack starts; **End point** = point on the opposite surface.
2. **Cracked body** and **Crack shape** (plate: surface, embedded, corner, through, edge; cylinder; bar; hole).
3. The crack size **a** (depth) and **c** (half length).
4. Material: **Toughness K_mat** [MPa√m], Re and Rm (0 = from the material), Paris law **C**, **m**, threshold **dK_th**.
5. The cycle: **Load case** and **Case of the minimum** (or **Range factor**).
6. **Required life** in blocks (0 = no check).

### Result
K_r, L_r and the point in the FAD, the load factor to the FAD line, the critical size, the life in cycles and blocks
and the growth history of a, c.

### Caution
All stresses are primary. The default C and m (1.65e-8, 3) are those of BS 7910 for steel in air; for another
environment use the values of the standard.

### Fields of the form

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
| Inner radius R_i (`Ri`) | Cylinder: inner radius. | 0.0 mm |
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
| Toughness K_mat * (`K_mat`) | Fracture toughness of the material. | 100.0 MPa √m |
| Yield strength Re (`Re`) | Yield strength (0 = from the material). | 0.0 MPa |
| Tensile strength Rm (`Rm`) | Tensile strength (0 = from the material). | 0.0 MPa |
| Paris constant C (`C`) | Paris law coefficient C (da/dN in mm/cycle, dK in MPa sqrt(m)). | 1.65e-08 |
| Paris exponent m (`m`) | Paris law exponent m. | 3.0 |
| Threshold dK_th (`dK_th`) | Threshold of the stress intensity range: no growth below it. | 2.0 MPa √m |
| Cycles per block (`cycles_per_block`) | Cycles of the load in one block (for example one flight, one day). | 1.0 |
| Required life (`design_blocks`) | Required life in blocks (0 = not checked). | 0.0 |
