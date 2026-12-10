# 4. Calculators and the material library

[Guide contents](../README.md) · Previous: [3. Typical tasks](03_typical_tasks.md) · Next: [5. How to spot a wrong result](05_checking_results.md)

## Calculators

Analytic calculations without a mesh: a quick estimate before FE and a check of an FE result.

### Open

**Tools > Calculators...** or the button **Calculators** on the right of the phase bar. Window **Analytic Calculator**.

### Ribbon groups

| Group | Calculators |
|---|---|
| Sections and beams | Section, Beam, Continuous beam, Curved bar, Ring, Torsion, Bending + torsion |
| Stability | Column |
| Joints | Bolted joint, Bolt group, Welds, Bonded joint, Press fit, Snap-fit, Key, spline, Pin, Rivets, Flange |
| Plates | Plate |
| Dynamics | Frequencies, Damping, Critical speed |
| Machine parts | Friction, Springs, Shaft, Bearings, Fatigue life |
| Materials | Hardness |

Methods and standards of each calculator: [docs/methods/en/analytic.md](../../methods/en/analytic.md).

### Procedure

1. Click a calculator in the ribbon. The title, the description and the schematic are at the top.
2. **Example** fills the form with a worked example. Start with it: you see what the fields mean and what result to expect.
3. Change the values. The help of a field is in the tool tip of its name. A section is chosen with the buttons that show a
   sketch of its type (I, U, L, T, rectangle, circle, tube, hollow rectangle, bent C), then an EN profile of the tables (IPE,
   HEA, HEB, HEM, UPE, UPN, L, CHS, SHS, RHS) and its size, or **Own dimensions**; A, I_y, I_z and I_t are shown under it.
4. **Calculate**.
5. The result is on the right:
   - state: **Calculated**, **Calculated, but the self-check failed** or **Not calculated**,
   - the table **Quantity / Value / Unit**,
   - **Checks** with **Utilization** bars (**Demand** against **Limit**), the highest utilization on top,
   - **Curves** (for example M(x), deflection), **Notes** (validity limits, assumptions).

### Live schematic

- The schematic writes the entered values beside the symbols and draws the dimensions in the proportions of the input.
- It redraws 250 ms after the last change of the form.
- After **Calculate** it shows the governing value, coloured by the worst utilization. A change of the form removes the
  result from the schematic.

### Typical mistakes

- Units: lengths in mm, forces in N, stresses in MPa, as everywhere in FEAB.
- Do not use a result whose self-check failed. Read the **Notes**.
- A calculator is valid within its model (slenderness, thin wall, range of the tables). The limits are in the **Notes**.

## Material library

68 grades in 9 groups (structural steel, engineering steel, stainless steel, cast iron and cast steel, aluminium, copper
alloys, titanium / nickel / magnesium, plastics, other) with the equivalents by EN, W.Nr., CSN, old DIN, ASTM / AISI,
UNS, JIS and GB.

### Search and add

1. **Materials > Material library...**
2. The field **Search: name, W.Nr., ASTM, ČSN, JIS ...**: type any designation (`1.4301`, `17 240`, `304`, `SUS304`).
   The list beside it limits the group (**All groups**).
3. A click on a column header sorts the table.
4. Tab **Details**: **Designation by standard**, **Properties**, **Re / Rm by the standard of the grade**, **Source**.
5. **Add to project**. The material is named by its library id.

### Temperature-dependent materials

Entries with the suffix **-T** (e.g. `S355J2-T`, `1.4301-T`, `6082-T6-T`, and the pressure-vessel steels `P265GH`,
`P355GH`) carry a table of properties by temperature (EN 1993-1-2, EN 10088-2, EN 1999-1-2, EN 10028-2). Use them for
parts at temperature. An analysis without a temperature state warns for them and uses the values at the reference
temperature; for ordinary room-temperature work choose the entry without the suffix.

### Compare standards

1. **Materials > Compare standards...** (the library opens on the **Compare** tab).
2. **Ctrl** or **Shift + click** chooses more materials.
3. The **Compare** tab shows them side by side: designations by standard, properties, Re / Rm by the standard of each
   equivalent grade.

### Take care

- The values are typical for a first design. The equivalent grades are approximate: check the standard
  (the note at the bottom of the window; the whole note in its tool tip).
- Re and Rm depend on the product thickness. For an assessment use the value for your thickness.
- Not every grade has fatigue and temperature data. Add the missing ones in the material dialog: right-click the material
  in the tree > **Edit...**.
