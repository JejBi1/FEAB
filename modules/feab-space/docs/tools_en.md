# Tools of the module feab-space

Made from the help of the module (`python -m feab.ui.tool_help`). The button **Help** of the tool window shows the same text.

## ECSS Margins of Safety

Command: `margins` (optional module `feab-space`)

*Margins of safety by ECSS-E-ST-32-10 (space): MoS on yield and ultimate for each part.*

### Purpose
The assessment of parts by the European space standard. For each part and load case:

- MoS_yield = Re / (FOSY · KM · KP · KQ · σ_vM) − 1
- MoS_ultimate = Rm / (FOSU · KM · KP · KQ · σ_vM) − 1

A positive margin = pass, a negative margin = fail.

### Needs
A solved static analysis. The material of each part must have **Re** and **Rm** (a library material has them).

### Fields
- **FOSY**, **FOSU** = factors of safety on yield and ultimate (ECSS flight hardware 1.1 and 1.25; test articles and
  other fields as specified).
- **KM** model, **KP** project, **KQ** qualification: more uncertainty factors, 1 = none.
- **Load cases**: empty = all cases and combinations.

### Result
Table of the parts: governing case, largest von Mises, MoS on yield and ultimate and the smallest margin.

### Caution
The margin uses the largest stress of the part, also a singularity at a support. Check the place of the maximum
(**Hot Spots**). Temperature-dependent materials use Re(T), Rm(T) in each node.

### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load cases (`cases`) | Names of load cases or combinations, separated by commas (empty = all). |  |
| Factor of safety on yield FOSY (`FOSY`) | Factor of safety on yield (ECSS-E-ST-32-10: 1.1 for flight hardware). | 1.1 |
| Factor of safety on ultimate FOSU (`FOSU`) | Factor of safety on ultimate (ECSS-E-ST-32-10: 1.25 for flight hardware). | 1.25 |
| Model factor KM (`KM`) | Model factor (uncertainty of the model; 1 = none). | 1.0 |
| Project factor KP (`KP`) | Project factor (a margin that the project asks for; 1 = none). | 1.0 |
| Qualification factor KQ (`KQ`) | Qualification factor (1 = none). | 1.0 |

## Bolt Margins (ECSS)

Command: `bolt_margins` (optional module `feab-space`)

*Bolt margins by ECSS-E-HB-32-23: joint separation, bolt yield and ultimate, slip.*

### Purpose
A space-style assessment of the bolts with preload scatter and factors of safety.

### Needs
A static analysis with bolts (as **Bolt Assessment**).

### Fields
- **Preload scatter**: accuracy of the tightening (0.25 = ±25 % torque wrench; 0.1 angle-controlled).
- **FOSY**, **FOSU**, **FOS_sep** (separation), **FOS_slip** (slip): factors of safety.
- **Friction coefficient**: > 0 adds the slip check.

### Result
Per bolt and case the margins (MoS) and the governing one, the smallest margin of each bolt and pass / fail.

### Fields of the form

| Field | Meaning | Default |
|---|---|---|
| Analysis * (`analysis`) | The analysis to evaluate. It must be solved and its result up to date. |  |
| Load cases (`cases`) | Names of load cases or combinations, separated by commas (empty = all). |  |
| Preload scatter (`scatter`) | Scatter of the preload of the tightening method (0.25 = +-25 %, torque wrench). | 0.25 |
| Factor of safety on yield FOSY (`FOSY`) | Factor of safety on yield (ECSS-E-ST-32-10: 1.1 for flight hardware). | 1.1 |
| Factor of safety on ultimate FOSU (`FOSU`) | Factor of safety on ultimate (ECSS-E-ST-32-10: 1.25 for flight hardware). | 1.25 |
| Factor of safety on separation FOS_sep (`FOS_sep`) | Factor of safety on joint separation (gapping). | 1.2 |
| Factor of safety on slip FOS_slip (`FOS_slip`) | Factor of safety on slip. | 1.1 |
| Friction coefficient (`mu`) | Friction in the joint plane for the slip margin. 0 = no slip check. | 0.0 |
