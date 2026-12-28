"""The tools of the fracture module in the window: menu, ribbon, forms and help (no Qt here)."""

from __future__ import annotations

import json
from pathlib import Path

from feab.modules import Tool, ToolContext, prop, vector


def _crack_assessment(c: ToolContext) -> dict:
    return {
        "properties": {
            "analysis": c.analysis,
            "start": vector([0.0, 0.0, 0.0], "Start point", "Point on the surface where the crack starts."),
            "end": vector([0.0, 0.0, 10.0], "End point", "Point on the opposite surface of the wall."),
            "geometry": prop(
                "string",
                "plate",
                "Cracked body",
                "plate, cylinder (pipe, vessel), solid round bar or plate with a hole.",
                enum=["plate", "cylinder", "bar", "hole"],
                **{
                    "x-labels": {
                        "plate": "Plate",
                        "cylinder": "Cylinder (pipe, vessel)",
                        "bar": "Round bar",
                        "hole": "Plate with a hole",
                    }
                },
            ),
            "crack": prop(
                "string",
                "surface",
                "Crack shape",
                "Plate: surface, embedded, corner, through, edge; "
                "cylinder: surface, through; bar: surface, circumferential; hole: through.",
                enum=["surface", "embedded", "corner", "through", "edge", "circumferential"],
                **{
                    "x-labels": {
                        "surface": "Surface (semi-elliptical)",
                        "embedded": "Embedded",
                        "corner": "Corner",
                        "through": "Through the wall",
                        "edge": "Edge",
                        "circumferential": "Circumferential (all round)",
                    }
                },
            ),
            "a": prop("number", 2.0, "Crack depth a", "Crack depth a (embedded crack: half height).", minimum=0.0, unit="mm"),
            "c": prop("number", 10.0, "Half length c", "Half length c of the crack along the surface.", minimum=0.0, unit="mm"),
            "width": prop("number", 0.0, "Plate width", "Plate width (0 = wide plate).", minimum=0.0, unit="mm"),
            "location": prop(
                "string",
                "inside",
                "Cracked surface",
                "Cylinder: the surface at the start point.",
                enum=["inside", "outside"],
                **{"x-labels": {"inside": "Inside", "outside": "Outside"}},
            ),
            "orientation": prop(
                "string",
                "axial",
                "Orientation",
                "Cylinder: crack along the axis (hoop stress) or around it (axial stress).",
                enum=["axial", "circumferential"],
                **{"x-labels": {"axial": "Axial", "circumferential": "Circumferential"}},
            ),
            "Ri": prop("number", 0.0, "Inner radius R_i", "Cylinder: inner radius.", minimum=0.0, unit="mm"),
            "D": prop("number", 0.0, "Bar diameter D", "Bar diameter (0 = the length of the path).", minimum=0.0, unit="mm"),
            "hole_radius": prop("number", 0.0, "Hole radius", "Plate with a hole: hole radius.", minimum=0.0, unit="mm"),
            "cracks": prop("integer", 1, "Cracks at the hole", "Hole: a crack on one side or on both sides.", enum=[1, 2]),
            "d": prop(
                "number",
                0.0,
                "Depth of the centre d",
                "Embedded crack: depth of its centre below the start surface (0 = mid-wall).",
                minimum=0.0,
                unit="mm",
            ),
            "bending_restrained": prop(
                "boolean",
                False,
                "Bending restrained",
                "Edge crack: the bending of the section is restrained (default: free to bend).",
            ),
            "weld_toe": prop("boolean", False, "At a weld toe", "Surface crack at a weld toe: M_k factor of Bowness and Lee."),
            "weld_L": prop(
                "number", 0.0, "Attachment length L", "Weld toe: attachment footprint L, toe to toe.", minimum=0.0, unit="mm"
            ),
            "case": c.case,
            "case_min": prop(
                "string",
                "",
                "Case of the minimum",
                "Case of the minimum stress of the cycle (empty = range factor x case).",
                enum=["", *c.case_names],
                **{"x-names": True, "x-labels": {"": "(range factor)"}},
            ),
            "range_factor": prop("number", 1.0, "Range factor", "Stress range / stress of the case."),
            "K_mat": prop(
                "number", 100.0, "Toughness K_mat", "Fracture toughness of the material.", minimum=0.0, unit="MPa sqrt(m)"
            ),
            "Re": prop("number", 0.0, "Yield strength Re", "Yield strength (0 = from the material).", minimum=0.0, unit="MPa"),
            "Rm": prop("number", 0.0, "Tensile strength Rm", "Tensile strength (0 = from the material).", minimum=0.0, unit="MPa"),
            "C": prop(
                "number", 1.65e-8, "Paris constant C", "Paris law coefficient C (da/dN in mm/cycle, dK in MPa sqrt(m)).", minimum=0.0
            ),
            "m": prop("number", 3.0, "Paris exponent m", "Paris law exponent m.", minimum=0.0),
            "dK_th": prop(
                "number",
                2.0,
                "Threshold dK_th",
                "Threshold of the stress intensity range: no growth below it.",
                minimum=0.0,
                unit="MPa sqrt(m)",
            ),
            "cycles_per_block": prop(
                "number",
                1.0,
                "Cycles per block",
                "Cycles of the load in one block (for example one flight, one day).",
                minimum=0.0,
            ),
            "design_blocks": prop("number", 0.0, "Required life", "Required life in blocks (0 = not checked).", minimum=0.0),
        },
        "required": ["analysis", "start", "end", "K_mat"],
    }


def _stress_intensity(c: ToolContext) -> dict:
    return {
        "properties": {
            "analysis": c.analysis,
            "start": vector([0.0, 0.0, 0.0], "Front start", "One end of the crack front (an edge of the geometry)."),
            "end": vector([0.0, 0.0, 10.0], "Front end", "The other end of the crack front."),
            "direction": vector([1.0, 0.0, 0.0], "Growth direction", "Direction in which the crack grows (a vector).", unit=""),
            "case": c.case,
            "points": prop("integer", 11, "Positions", "Number of positions along the front.", minimum=2, maximum=201),
            "radius": prop(
                "number",
                0.0,
                "Contour radius",
                "Radius of the outermost contour (0 = 5 element lengths at the front).",
                minimum=0.0,
                unit="mm",
            ),
            "contours": prop("integer", 5, "Contours", "Contours between half the radius and the radius.", minimum=1, maximum=20),
        },
        "required": ["analysis", "start", "end", "direction"],
    }


HELP: dict[str, dict[str, tuple[str, str]]] = {
    "crack_assessment": {
        "cs": (
            "Posouzení trhliny podle BS 7910 (diagram FAD, úroveň 1) a růst trhliny podle Parise – kritická velikost a životnost.",
            """### K čemu
Zjistíte, zda daná trhlina vyhoví, jaká je kritická velikost a kolik cyklů zbývá do porušení.

### Co potřebuje
Vyřešenou statiku se sítí tet10. Napětí se vezme na dráze přes stěnu (jako **Dráha a linearizace napětí**).

### Postup
1. **Počáteční bod** = bod na povrchu, kde trhlina začíná; **Koncový bod** = bod na protějším povrchu stěny.
2. **Těleso s trhlinou** a **Tvar trhliny** (deska: povrchová, vnitřní, rohová, průchozí, okrajová; válec; tyč; díra).
3. Rozměry trhliny **a** (hloubka) a **c** (polovina délky).
4. Materiál: **Lomová houževnatost K_mat** [MPa√m], Re a Rm (0 = z materiálu), Parisův zákon **C**, **m**, práh **dK_th**.
5. Cyklus: **Zatěžovací stav** a **Stav minima** (nebo **Součinitel rozkmitu**).
6. **Požadovaná životnost** v blocích (0 = bez kontroly).

### Výsledek
K_r, L_r a bod v diagramu FAD, součinitel zatížení k čáře FAD, kritická velikost, životnost v cyklech a blocích a
průběh růstu a, c.

### Pozor
Všechna napětí se berou jako primární. Výchozí C a m (1,65e-8, 3) jsou z BS 7910 pro ocel na vzduchu; pro jiné
prostředí volte podle normy.""",
        ),
        "en": (
            "Crack assessment by BS 7910 (FAD, option 1) and Paris crack growth: the critical size and the life.",
            """### Purpose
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
environment use the values of the standard.""",
        ),
    },
}

TOOLS = (
    Tool(
        "crack_assessment",
        "Crack Assessment (BS 7910 FAD, Paris)",
        "Assessments",
        _crack_assessment,
        ribbon=("Crack", "crack"),
        help=HELP["crack_assessment"],
    ),
    Tool("stress_intensity", "Stress Intensity (J, K) of a Meshed Crack", "Assessments", _stress_intensity),
)
CATALOGS = {"cs": json.loads((Path(__file__).parent / "window_cs.json").read_text(encoding="utf-8"))}

# the fields that wait under "Advanced settings" (`feab.ui.form_layout`)
ADVANCED = {
    "tool.crack_assessment": (
        ("Details of the crack", ("cracks", "d", "bending_restrained", "weld_toe", "weld_L")),
        ("Growth of the crack", ("case_min", "range_factor", "C", "m", "dK_th", "cycles_per_block", "design_blocks"))),
    "tool.stress_intensity": ("points", "radius", "contours"),
}


COLUMNS = {                                    # of the results of the tools: (English, Czech)
    "column.J": ("J integral [N/mm]", "J integrál [N/mm]"),
    "column.J_spread": ("Spread of J between the contours", "Rozptyl J mezi konturami"),
    "column.K_I": ("K_I [MPa√m]", "K_I [MPa√m]"),
    "column.K_II": ("K_II [MPa√m]", "K_II [MPa√m]"),
    "column.K_III": ("K_III [MPa√m]", "K_III [MPa√m]"),
    "column.K_J": ("K_J [MPa√m]", "K_J [MPa√m]"),
    "column.K_deepest": ("K at the deepest point [MPa√m]", "K v nejhlubším bodě [MPa√m]"),
    "column.K_surface": ("K at the surface [MPa√m]", "K na povrchu [MPa√m]"),
    "column.sigma_m": ("Membrane stress σ_m [MPa]", "Membránové napětí σ_m [MPa]"),
    "column.sigma_b": ("Bending stress σ_b [MPa]", "Ohybové napětí σ_b [MPa]"),
    "column.load_factor": ("Load factor to the FAD line", "Násobek zatížení na čáru FAD"),
    "column.life_cycles": ("Life [cycles]", "Životnost [cyklů]"),
}
FIELDS = {lang: {k: v[i] for k, v in COLUMNS.items()} for i, lang in enumerate(("en", "cs"))}
