"""The tools of the Nastran cross-check in the window (no Qt here)."""

from __future__ import annotations

import json
from pathlib import Path

from feab.modules import Tool, ToolContext, prop


def _export_bdf(c: ToolContext) -> dict:
    return {
        "properties": {
            "analysis": c.analysis,
            "path": prop(
                "string", "export.bdf", "File", "The Nastran input file to write (relative = the folder of the project)."
            ),
            "modes": prop("integer", 0, "Modes", "Number of modes of a modal analysis (0 = as in the analysis).", minimum=0),
        },
        "required": ["analysis", "path"],
    }


def _compare_op2(c: ToolContext) -> dict:
    return {
        "properties": {
            "analysis": c.analysis,
            "path": prop("string", "", "File", "The Nastran OP2 result file to compare with."),
        },
        "required": ["analysis"],
    }


TOOLS = (
    Tool("export_bdf", "Export Nastran BDF...", "Verification & Study", _export_bdf),
    Tool("compare_op2", "Compare Nastran OP2...", "Verification & Study", _compare_op2, long=True),
)
CATALOGS = {"cs": json.loads((Path(__file__).parent / "window_cs.json").read_text(encoding="utf-8"))}
