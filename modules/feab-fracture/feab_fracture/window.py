"""The tools of the fracture module in the window: menu, ribbon, forms and help (no Qt here)."""

from __future__ import annotations

import json
from pathlib import Path

from feab.modules import Tool, ToolContext, prop, vector


def _stress_intensity(c: ToolContext) -> dict:
    return {
        "properties": {
            "analysis": c.analysis,
            "start": vector([0.0, 0.0, 0.0], "Front start", "One end of the crack front (an edge of the geometry)."),
            "end": vector([0.0, 0.0, 10.0], "Front end", "The other end of the crack front."),
            "direction": prop(
                "array",
                [1.0, 0.0, 0.0],
                "Growth direction",
                "Direction in which the crack grows (a vector).",
                items={"type": "number"},
                minItems=3,
                maxItems=3,
            ),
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


TOOLS = (Tool("stress_intensity", "Stress Intensity (J, K) of a Meshed Crack", "Assessments", _stress_intensity),)
CATALOGS = {"cs": json.loads((Path(__file__).parent / "window_cs.json").read_text(encoding="utf-8"))}
