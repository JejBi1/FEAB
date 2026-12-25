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
            "modes": prop("integer", 0, "Number of modes", "Number of modes of a modal analysis (0 = as in the analysis).", minimum=0),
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

COLUMNS = {                                    # of the results of the tools: (English, Czech)
    "column.subcase": ("Subcase", "Subcase"),
    "column.pid": ("Property number PID", "Číslo vlastnosti PID"),
    "column.mid": ("Material number MID", "Číslo materiálu MID"),
    "column.zoffs": ("Offset ZOFFS", "Odsazení ZOFFS"),
    "column.load_sid": ("Load set SID", "Sada zatížení SID"),
    "column.temp_sid": ("Temperature set SID", "Sada teplot SID"),
    "column.dload": ("Dynamic load DLOAD", "Dynamické zatížení DLOAD"),
    "column.random": ("Random load RANDPS", "Náhodné zatížení RANDPS"),
    "column.layup": ("Layup", "Skladba vrstev"),
    "column.reaction_resultant": ("Resultant of the reactions", "Výslednice reakcí"),
    "column.reactions_nastran": ("Reactions in Nastran", "Reakce v Nastranu"),
    "column.label": ("Label", "Popis"),
    "column.nastran_mode": ("Mode in Nastran", "Tvar v Nastranu"),
    "column.feab": ("FEAB", "FEAB"),
    "column.nastran": ("Nastran", "Nastran"),
    "column.rel": ("Relative difference", "Poměrný rozdíl"),
    "column.frequency_rel": ("Relative difference of the frequency", "Poměrný rozdíl frekvence"),
    "column.mac": ("Shape agreement MAC", "Shoda tvaru MAC"),
    "column.cluster": ("Modes with the same frequency", "Tvary se stejnou frekvencí"),
    "column.frequencies": ("Frequencies", "Frekvence"),
    "column.U": ("Relative difference of the displacement", "Poměrný rozdíl posuvu"),
    "column.max_U": ("Largest displacement", "Největší posuv"),
    "column.reactions": ("Relative difference of the reactions", "Poměrný rozdíl reakcí"),
    "column.reaction_scale": ("Size of the reactions", "Velikost reakcí"),
    "column.curve_u": ("Difference of the displacement curve", "Rozdíl křivky posuvu"),
    "column.curve_acc": ("Difference of the acceleration curve", "Rozdíl křivky zrychlení"),
    "column.envelope_u": ("Difference of the displacement envelope", "Rozdíl obálky posuvu"),
    "column.envelope_acc": ("Difference of the acceleration envelope", "Rozdíl obálky zrychlení"),
    "column.peak_u": ("Peak displacement", "Špičkový posuv"),
    "column.peak_acc": ("Peak acceleration", "Špičkové zrychlení"),
    "column.u_rms": ("Displacement RMS", "Efektivní posuv"),
    "column.acc_rms": ("Acceleration RMS", "Efektivní zrychlení"),
    "column.max_feab": ("Largest in FEAB", "Největší ve FEAB"),
    "column.stress_informative": ("Stress difference (informative)", "Rozdíl napětí (informativně)"),
    "column.tensor": ("Stress tensor", "Tenzor napětí"),
}
FIELDS = {lang: {k: v[i] for k, v in COLUMNS.items()} for i, lang in enumerate(("en", "cs"))}
