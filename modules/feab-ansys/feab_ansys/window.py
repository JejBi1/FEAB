"""The tools of the Ansys cross-check in the window (no Qt here)."""

from __future__ import annotations

import json
from pathlib import Path

from feab.modules import Tool, ToolContext, prop


def _export_ansys(c: ToolContext) -> dict:
    return {
        "properties": {
            "analysis": c.analysis,
            "path": prop(
                "string",
                "ansys/model.inp",
                "File",
                "The input file of Ansys Mechanical APDL to write (relative = the folder of the project).",
            ),
            "modes": prop("integer", 0, "Number of modes", "Number of modes of a modal analysis (0 = as in the analysis).", minimum=0),
        },
        "required": ["analysis", "path"],
    }


def _compare_ansys(c: ToolContext) -> dict:
    return {
        "properties": {
            "analysis": c.analysis,
            "folder": prop("string", "ansys", "Folder", "The folder where Ansys wrote the files feab_*.txt."),
        },
        "required": ["analysis", "folder"],
    }


TOOLS = (
    Tool("export_ansys", "Export Ansys APDL...", "Verification & Study", _export_ansys),
    Tool("compare_ansys", "Compare Ansys Results...", "Verification & Study", _compare_ansys, long=True),
)
CATALOGS = {"cs": json.loads((Path(__file__).parent / "window_cs.json").read_text(encoding="utf-8"))}
