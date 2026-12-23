# 4. Calculators and the material library

[Guide contents](../README.md) · Previous: [3. Typical tasks](03_typical_tasks.md) · Next: [5. How to spot a wrong result](05_checking_results.md)

## Calculators

![Analytic calculator window with live schematic](../images/en/window_calculator.png)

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

### When to use which calculator

| Calculator | Key | When to use |
|---|---|---|
| Section properties | `section` | Area A, second moments I_y, I_z, section modulus W and core of a section. |
| Beam | `beam` | Single-span beam (cantilever, simply supported, clamped): reactions, shear, moment and deflection. |
| Continuous beam | `continuous_beam` | Multi-span beam (three-moment equation): support reactions, hogging moments and deflections. |
| Curved bar | `curved_beam` | Bending of a strongly curved bar (hooks, eyes, frames) by Winkler-Bach. |
| Column buckling | `column` | Critical load and slenderness of a compressed strut (Euler, Tetmajer, EN 1993-1-1). |
| Ring | `ring` | Thin-walled ring pinched by two opposite forces (Castigliano). |
| Torsion of sections | `torsion_section` | Torsional constant I_t and shear stress (Saint-Venant, Bredt-Batho). |
| Beam in bending and torsion | `beam_torsion` | Combined bending, torsion and axial load on a shaft. |
| Bolted joint | `bolt_joint` | Preload, tightening torque, operating loads and bolt safety (VDI 2230, EN 1993-1-8). |
| Bolt group | `bolt_group` | Distribution of forces and moment over a planar bolt group (elastic method). |
| Fillet weld | `weld` | Weld line or weld group under forces and moments (EN 1993-1-8, fatigue). |
| Bonded lap joint | `bonded_lap` | Shear and peel stress distribution in an adhesive lap joint (Volkersen, Goland-Reissner). |
| Interference fit | `press_fit` | Contact pressure, transmitted torque and hoop stress of a shrink/press fit (Lamé, DIN 7190-1). |
| Snap-fit hook | `snap_fit` | Assembly force, strain and stress of a plastic snap-fit cantilever (Bayer). |
| Parallel key and spline | `key_spline` | Bearing and shear check of keys and splines (DIN 6892, DIN 5480, ISO 14). |
| Pin and clevis pin | `pin` | Bending, shear and bearing of a pin or clevis joint (Roloff/Matek). |
| Riveted joint | `rivet` | Shear, bearing and tension of a riveted joint (EN 1993-1-8, allowable stresses). |
| Bolted flange with gasket | `flange` | Design and check of a bolted gasketed flange (ASME VIII-1 Appendix 2). |
| Plate bending | `plate` | Deflection and stress of circular, annular and rectangular plates under pressure or force. |
| Natural frequencies | `natural_frequency` | First natural frequencies of beams, bars, plates and spring-mass systems (Dunkerley). |
| Damping | `damping` | Conversion between damping ratio, loss factor, Q factor, bandwidth and Rayleigh damping. |
| Critical speed of a shaft | `critical_speed` | First critical speed of a rotating shaft with discs (Dunkerley, Rayleigh). |
| Friction | `friction` | Inclined plane, self-locking power screw and belt drive friction. |
| Helical and disc springs | `helical_spring` | Helical compression/extension springs and Belleville disc springs. |
| Shaft strength and fatigue | `shaft` | Static and fatigue check of a stepped shaft with notches (DIN 743). |
| Rolling bearing life | `rolling_bearing` | Basic and modified rating life in hours and revolutions (ISO 281). |
| Fatigue life | `fatigue_life` | Miner damage, S-N curve and rainflow counting from a history or spectrum (module `feab-fatigue`). |
| Hardness conversion | `hardness` | Conversion between HV, HB, HRC, HRB and estimated tensile strength Rm (ISO 18265). |

Methods and standards of each calculator: [docs/methods/en/analytic.md](../../methods/en/analytic.md). The calculators of machine
parts (`press_fit`, `bonded_lap`, `snap_fit`, `key_spline`, `pin`, `rivet`, `flange`, `shaft`, `rolling_bearing`, `critical_speed`,
`helical_spring`, `friction`, `hardness`) come with the optional module `feab-machine`: methods in [modules/feab-machine/docs/en.md](../../../modules/feab-machine/docs/en.md).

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

![Material library with ČSN steel selection](../images/en/window_material_csn.png)

314 entries in 10 groups (structural steel, engineering steel, stainless steel, tool steel, cast iron and cast
steel, aluminium, copper alloys, titanium / nickel / magnesium, plastics, other) with the equivalents by EN, W.Nr., CSN,
old DIN, ASTM / AISI, UNS, JIS and GB. Of these, 234 entries are Czech ČSN steels (157 grades), one for each
state of heat treatment (see [ČSN steels and their states](#čsn-steels-and-their-states)).

### Search and add

1. **Materials > Material library...**
2. The field **Search: name, W.Nr., ASTM, ČSN, JIS ...**: type any designation (`1.4301`, `17 240`, `304`, `SUS304`).
   The search ignores spaces and diacritics: `12050`, `12 050.6` and `csn 12050` find ČSN 12 050.6.
   The lists beside it limit the group (**All groups**) and the standard (**All standards**, **EN and others**,
   **ČSN (Czech steels with states)**).
3. A click on a column header sorts the table.
4. Tab **Details**: **Designation by standard**, **Properties**, **Re / Rm by the standard of the grade**, **Source**.
5. **Add to project**. The material is named by its library id.

### ČSN steels and their states

Each ČSN 41 xxxxx steel (castings ČSN 42 xxxx) is in the library once for each state that has sourced strengths. The
state is the supplementary number after the dot (Strojnické tabulky):

| Number | State |
|---|---|
| `.0` | not heat treated (as hot formed) |
| `.1` | normalized (EN +N) |
| `.2` | annealed (stress relief or to a hardness range) |
| `.3` | soft annealed (EN +A) |
| `.4` | hardened, or hardened and tempered at a low temperature; austenitic steels: solution annealed (EN +AT) |
| `.5` | normalized and tempered (EN +NT) |
| `.6` | quenched and tempered to the lower strength (EN +QT) |
| `.7` | quenched and tempered to the medium strength (EN +QT) |
| `.8` | quenched and tempered to the upper strength (EN +QT) |
| `.9` | other state (for example quenched and tempered to values other than those of ČSN) |

Example: **ČSN 12 050.1** = C45 normalized, **ČSN 12 050.6** = C45 quenched and tempered to the lower strength.

- The tab **Details** of a ČSN steel shows the state, the use, the weldability and the table **States of the steel
  (supplementary number of ČSN)** with all states of the steel, their R<sub>e</sub>, R<sub>m</sub> and size. A click on
  a state selects it. The link **Nearest EN grade in the library** opens the EN steel.
- A state in brackets, for example **ČSN 12 050 [+QT (EN)]**, has no values from a ČSN material sheet: they are the
  minimum values of the equivalent EN grade (EN 10025, EN 10083, EN 10088 ...) for the stated size.
- Many ČSN values apply to forgings of large sections (d ≤ 150 to 800 mm), so they are lower than for small bars. The
  size is in the table of states and in the source.
- E, ν, ρ, α, λ, c<sub>p</sub> are the values of the same kind of steel of the library; manganese (Hadfield), ferritic chromium
  cast and duplex steels have their own values (the source says which).
- The values come from public sources (previews of the ČSN 42 material sheets, extracts of Strojnické tabulky, sheets of
  producers and suppliers, course material of VUT, ČVUT, ŽU). For an assessment, check them in the material sheet or
  the certificate of the supplier.
- Grades without a sourced guaranteed minimum (typical values only, or only a maximum after soft annealing, for example
  most tool steels 19 xxx) are not in the library. Enter them by hand: **Materials > New material...**.
- MCP / command line: `list_materials` with `family="ČSN"`, `add_library_material` with `key="12 050.6"`.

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
