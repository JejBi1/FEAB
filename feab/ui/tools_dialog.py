"""Dialog for running session post-processing, assessment, verification, and study commands from the GUI."""
from __future__ import annotations

import json
from typing import Any

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from feab.app.session import CommandError, Session
from feab.model import SchemaError, dump
from feab.ui import i18n
from feab.ui.forms import FormContext, SchemaForm
from feab.ui.plots import CurvePlot


def _analysis_schema(cmd: str, analyses: list[str], active: str, cases: list[str], probes: list[str],
                     parts: list[str], frame_data: dict | None) -> dict:
    """Build a JSON schema for the parameters of `cmd`."""
    an_prop = {"type": "string", "enum": analyses, "default": active if active in analyses else (analyses[0] if analyses else "")}
    probe_prop: dict[str, Any] = ({"type": "string", "enum": probes, "default": probes[0]}
                                   if probes else {"type": "string", "default": ""})
    part_prop: dict[str, Any] = ({"type": "string", "enum": parts, "default": parts[0]}
                                  if parts else {"type": "string", "default": ""})
    case_prop: dict[str, Any] = ({"type": "string", "enum": cases, "default": cases[0]}
                                  if cases else {"type": "string", "default": ""})
    watch_default = json.dumps([f"{active or analyses[0]}:max_vm"]) if (active or analyses) else "[]"
    frame_default = json.dumps(frame_data or {
        "nodes": [{"name": "A", "xyz": [0.0, 0.0, 0.0]}, {"name": "B", "xyz": [1000.0, 0.0, 0.0]}],
        "members": [{"name": "M1", "start": "A", "end": "B", "section": {"kind": "rect", "b": 40.0, "h": 80.0, "material": "Steel"}}],
    }, indent=2)
    specs: dict[str, dict[str, Any]] = {
        "cross_check": {"properties": {"analysis": an_prop}, "required": ["analysis"]},
        "verification": {"properties": {}, "required": []},
        "reproducibility": {"properties": {}, "required": []},
        "set_memory_budget": {"properties": {"gb": {"type": "number", "default": 4.0, "minimum": 0.0}}, "required": []},
        "error_estimate": {"properties": {"analysis": an_prop}, "required": ["analysis"]},
        "convergence": {"properties": {"analysis": an_prop}, "required": ["analysis"]},
        "hotspots": {"properties": {"analysis": an_prop,
                                    "n": {"type": "integer", "default": 5, "minimum": 1, "maximum": 100},
                                    "radius": {"type": "number", "default": 0.0, "minimum": 0.0},
                                    "largest": {"type": "boolean", "default": True}},
                     "required": ["analysis"]},
        "assess_bolts": {"properties": {"analysis": an_prop}, "required": ["analysis"]},
        "bolt_margins": {"properties": {"analysis": an_prop}, "required": ["analysis"]},
        "assess_welds": {"properties": {"analysis": an_prop}, "required": ["analysis"]},
        "steel_check": {"properties": {"analysis": an_prop}, "required": ["analysis"]},
        "margins": {"properties": {"analysis": an_prop,
                                   "FOSY": {"type": "number", "default": 1.1, "minimum": 0.1},
                                   "FOSU": {"type": "number", "default": 1.25, "minimum": 0.1}},
                    "required": ["analysis"]},
        "plasticity_assessment": {"properties": {"analysis": an_prop, "case": case_prop}, "required": ["analysis"]},
        "sine_assessment": {"properties": {"analysis": an_prop,
                                           "probe": probe_prop,
                                           "limit": {"type": "number", "default": 20.0, "minimum": 0.0}},
                            "required": ["analysis", "probe"]},
        "en1990_combinations": {"properties": {"analysis": an_prop}, "required": ["analysis"]},
        "add_combination": {"properties": {"analysis": an_prop,
                                           "name": {"type": "string", "default": "ULS_1"},
                                           "factors_json": {"type": "string", "default": '{"Load": 1.35}'},
                                           "kind": {"type": "string", "enum": ["", "ULS", "SLS"], "default": ""}},
                            "required": ["analysis", "name", "factors_json"]},
        "remove_combination": {"properties": {"analysis": an_prop, "name": {"type": "string", "default": ""}},
                               "required": ["analysis"]},
        "set_case_category": {"properties": {"analysis": an_prop,
                                             "case": case_prop,
                                             "category": {"type": "string", "enum": ["G", "Q", "T", "W", "S", "A"], "default": "G"},
                                             "psi_class": {"type": "string", "enum": ["A", "B", "C", "D", "E", "F", "G", "H"], "default": "A"}},
                              "required": ["analysis", "case", "category"]},
        "set_shell_layup": {"properties": {"part": part_prop,
                                           "plies_json": {"type": "string",
                                                          "default": '[{"material": "Steel", "thickness": 1.0, "angle": 0.0}]'},
                                           "reference": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3,
                                                         "default": [1.0, 0.0, 0.0]}},
                            "required": ["part", "plies_json"]},
        "set_frame": {"properties": {"frame_json": {"type": "string", "default": frame_default}},
                      "required": ["frame_json"]},
        "export_bdf": {"properties": {"analysis": an_prop, "path": {"type": "string", "default": "export.bdf"},
                                      "modes": {"type": "integer", "default": 0, "minimum": 0}},
                       "required": ["analysis", "path"]},
        "compare_op2": {"properties": {"analysis": an_prop, "path": {"type": "string", "default": ""}},
                        "required": ["analysis"]},
        "envelope": {"properties": {"analysis": an_prop}, "required": ["analysis"]},
        "path_results": {
            "properties": {
                "analysis": an_prop,
                "start": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3, "default": [0.0, 0.0, 0.0]},
                "end": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3, "default": [100.0, 0.0, 0.0]},
                "points": {"type": "integer", "default": 21, "minimum": 2, "maximum": 500},
            },
            "required": ["analysis", "start", "end"],
        },
        "section_force": {
            "properties": {
                "analysis": an_prop,
                "point": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3, "default": [0.0, 0.0, 0.0]},
                "normal": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3, "default": [1.0, 0.0, 0.0]},
            },
            "required": ["analysis", "point", "normal"],
        },
        "crack_assessment": {
            "properties": {
                "analysis": an_prop,
                "start": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3, "default": [0.0, 0.0, 0.0],
                          "description": "point on the surface where the crack starts (mm)"},
                "end": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3, "default": [0.0, 0.0, 10.0],
                        "description": "point on the opposite surface of the wall (mm)"},
                "geometry": {"type": "string", "enum": ["plate", "cylinder", "bar", "hole"], "default": "plate",
                             "description": "cracked body: plate, cylinder (pipe, vessel), solid round bar or plate with a hole"},
                "crack": {"type": "string", "enum": ["surface", "embedded", "corner", "through", "edge", "circumferential"],
                          "default": "surface",
                          "description": "crack shape; plate: surface, embedded, corner, through, edge; cylinder: surface, "
                                         "through; bar: surface, circumferential; hole: through"},
                "a": {"type": "number", "default": 2.0, "minimum": 0.0,
                      "description": "crack depth a (mm; embedded crack: half height)"},
                "c": {"type": "number", "default": 10.0, "minimum": 0.0, "description": "crack half length c (mm)"},
                "width": {"type": "number", "default": 0.0, "minimum": 0.0, "description": "plate width (mm, 0 = wide plate)"},
                "location": {"type": "string", "enum": ["inside", "outside"], "default": "inside",
                             "description": "cylinder: the cracked surface at the start of the path"},
                "orientation": {"type": "string", "enum": ["axial", "circumferential"], "default": "axial",
                                "description": "cylinder: crack along the axis (hoop stress) or around it (axial stress)"},
                "Ri": {"type": "number", "default": 0.0, "minimum": 0.0, "description": "cylinder inner radius Ri (mm)"},
                "D": {"type": "number", "default": 0.0, "minimum": 0.0,
                      "description": "bar diameter D (mm, 0 = length of the path)"},
                "hole_radius": {"type": "number", "default": 0.0, "minimum": 0.0, "description": "hole radius (mm)"},
                "cracks": {"type": "integer", "enum": [1, 2], "default": 1,
                           "description": "hole: crack on one side or on both sides"},
                "d": {"type": "number", "default": 0.0, "minimum": 0.0,
                      "description": "embedded crack: depth of its centre below the start surface (mm, 0 = mid-wall)"},
                "bending_restrained": {"type": "boolean", "default": False,
                                       "description": "edge crack: bending of the section restrained (default free to bend)"},
                "weld_toe": {"type": "boolean", "default": False,
                             "description": "surface crack at a weld toe: M_k factor of Bowness and Lee"},
                "weld_L": {"type": "number", "default": 0.0, "minimum": 0.0,
                           "description": "weld toe: attachment footprint L, toe to toe (mm)"},
                "case": case_prop,
                "case_min": {"type": "string", "enum": ["", *cases], "default": "",
                             "description": "case of the minimum stress of the cycle (empty = range factor x case)"},
                "range_factor": {"type": "number", "default": 1.0, "description": "stress range / stress of the case"},
                "K_mat": {"type": "number", "default": 100.0, "minimum": 0.0, "description": "fracture toughness (MPa sqrt(m))"},
                "Re": {"type": "number", "default": 0.0, "minimum": 0.0, "description": "yield strength (MPa, 0 = material)"},
                "Rm": {"type": "number", "default": 0.0, "minimum": 0.0, "description": "tensile strength (MPa, 0 = material)"},
                "C": {"type": "number", "default": 1.65e-8, "minimum": 0.0, "description": "Paris C (mm/cycle, MPa sqrt(m))"},
                "m": {"type": "number", "default": 3.0, "minimum": 0.0, "description": "Paris exponent m"},
                "dK_th": {"type": "number", "default": 2.0, "minimum": 0.0, "description": "threshold dK_th (MPa sqrt(m))"},
                "cycles_per_block": {"type": "number", "default": 1.0, "minimum": 0.0},
                "design_blocks": {"type": "number", "default": 0.0, "minimum": 0.0,
                                  "description": "required life in blocks (0 = not checked)"},
            },
            "required": ["analysis", "start", "end", "K_mat"],
        },
        "refine_hot_spots": {
            "properties": {
                "analysis": an_prop,
                "count": {"type": "integer", "default": 3, "minimum": 1, "maximum": 50},
                "radius": {"type": "number", "default": 0.0, "minimum": 0.0},
                "size": {"type": "number", "default": 0.0, "minimum": 0.0},
                "replace": {"type": "boolean", "default": False},
            },
            "required": ["analysis"],
        },
        "adapt_mesh": {
            "properties": {
                "analysis": an_prop,
                "target": {"type": "number", "default": 0.05, "minimum": 0.001, "maximum": 0.9,
                           "description": "relative error (energy norm) to reach"},
                "cycles": {"type": "integer", "default": 4, "minimum": 1, "maximum": 10},
                "spheres": {"type": "integer", "default": 20, "minimum": 1, "maximum": 200,
                            "description": "refinement spheres per cycle at the largest element errors"},
                "factor": {"type": "number", "default": 0.5, "minimum": 0.1, "maximum": 0.9,
                           "description": "new element size / old element size in a sphere"},
            },
            "required": ["analysis"],
        },
        "parametric_study": {
            "properties": {
                "parameters_json": {"type": "string", "default": '{"mesh.size": [8.0, 5.0]}'},
                "watch_json": {"type": "string", "default": watch_default},
            },
            "required": ["parameters_json"],
        },
    }
    return specs.get(cmd, {"properties": {"analysis": an_prop}, "required": ["analysis"]})


TOOL_TITLES: dict[str, str] = {
    "path_results": "Path & Stress Linearization",
    "section_force": "Section Force",
    "error_estimate": "Error Estimate (Zienkiewicz-Zhu)",
    "plasticity_assessment": "Plasticity (Neuber / Glinka)",
    "en1990_combinations": "Load Combinations (EN 1990)",
    "add_combination": "Add Combination...",
    "remove_combination": "Remove Combination...",
    "set_case_category": "Set Case Category...",
    "set_shell_layup": "Shell Layup (PCOMP)...",
    "set_frame": "Frame Editor (Nodes & Members)...",
    "hotspots": "Hot Spots",
    "reproducibility": "Reproducibility Info",
    "set_memory_budget": "Solver Memory Budget...",
    "export_bdf": "Export Nastran BDF...",
    "compare_op2": "Compare Nastran OP2...",
    "envelope": "Envelope",
    "margins": "ECSS Margins of Safety",
    "assess_bolts": "Bolt Assessment (VDI 2230)",
    "bolt_margins": "Bolt Margins (ECSS)",
    "assess_welds": "Weld Assessment (EN 1993)",
    "steel_check": "Steel Check (EN 1993-1-1)",
    "sine_assessment": "Sine Assessment",
    "cross_check": "Cross-check (CalculiX)",
    "verification": "Verification Gate (NAFEMS)",
    "convergence": "Mesh Convergence",
    "refine_hot_spots": "Refine Hot Spots",
    "crack_assessment": "Crack Assessment (BS 7910 FAD, Paris)",
    "adapt_mesh": "Adaptive Refinement (ZZ)",
    "parametric_study": "Parametric Study",
}


def _extract_rows(out: Any) -> list[dict]:
    """Find the primary list of dict rows in a command output for table display."""
    if isinstance(out, list) and all(isinstance(x, dict) for x in out):
        return out
    if isinstance(out, dict):
        for k in ("rows", "parts", "benchmarks", "levels", "added", "governing_cases", "resonances",
                  "results", "items", "combinations", "cases", "points", "members", "welds", "bolts"):
            v = out.get(k)
            if isinstance(v, list) and v and all(isinstance(x, dict) for x in v):
                return v
            if isinstance(v, dict) and v:
                flat = [{"case": kk, **r} for kk, lst in v.items() if isinstance(lst, list)
                        for r in lst if isinstance(r, dict)]
                if flat:
                    return flat
                return [{"item": kk, **(vv if isinstance(vv, dict) else {"value": vv})} for kk, vv in v.items()]
    return []


class CommandRunnerDialog(QDialog):
    """Run a session command with a schema form and show its table, curve plot, and JSON output."""

    executed = Signal(str)

    def __init__(self, session: Session, cmd: str, active_analysis: str = "", parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.session = session
        self.cmd = cmd
        self.setWindowTitle(i18n.tr(TOOL_TITLES.get(cmd, cmd)))
        self.resize(780, 620)

        p = session.project_data()
        analyses = [a.name for a in p.analyses]
        an = active_analysis if active_analysis in analyses else (analyses[0] if analyses else "")
        cases = [c.name for c in p.analysis(an).cases] if an else []
        probes = [getattr(pr, "name", "") for pr in p.analysis(an).probes if getattr(pr, "name", "")] if an else []
        parts = next((m.part_names for m in (session.cached_mesh(n) for n in p.mesh_names()) if m is not None), [])
        selections = [s.name for s in p.selections]

        lay = QVBoxLayout(self)
        sc = _analysis_schema(cmd, analyses, an, cases, probes, list(parts), dump(p.frame) if p.frame is not None else None)
        if sc.get("properties"):
            ctx = FormContext(selections=selections, materials=[m.name for m in p.materials], cases=cases, analyses=analyses, parts=list(parts))
            self.form: SchemaForm | None = SchemaForm(sc, context=ctx)
            scroll = QScrollArea(self)
            scroll.setWidgetResizable(True)
            scroll.setWidget(self.form)
            scroll.setMaximumHeight(210)
            lay.addWidget(scroll)
        else:
            self.form = None
            lay.addWidget(QLabel(i18n.tr("No parameters required — click Run."), self))

        row = QHBoxLayout()
        self.btn_run = QPushButton(i18n.tr("Run"), self)
        self.btn_run.setObjectName("primaryAction")
        self.btn_run.clicked.connect(lambda _=False: self.run_command())
        row.addWidget(self.btn_run)
        row.addStretch(1)
        lay.addLayout(row)

        self.tabs = QTabWidget(self)
        self.table = QTableWidget(self)
        self.plot = CurvePlot(self)
        self.txt = QPlainTextEdit(self)
        self.txt.setReadOnly(True)
        self.tabs.addTab(self.table, i18n.tr("Table"))
        self.tabs.addTab(self.plot, i18n.tr("Plot"))
        self.tabs.addTab(self.txt, i18n.tr("Raw JSON"))
        lay.addWidget(self.tabs, 1)

        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close, self)
        box.rejected.connect(self.reject)
        lay.addWidget(box)

    def run_command(self) -> Any:
        try:
            kw = self.form.values() if self.form is not None else {}
            if self.cmd == "parametric_study":
                try:
                    kw = {"parameters": json.loads(kw.get("parameters_json", "{}")),
                          "watch": json.loads(kw.get("watch_json", "[]"))}
                except json.JSONDecodeError as e:
                    QMessageBox.warning(self, "FEAB", str(e))
                    return None
            elif self.cmd == "add_combination":
                kw = {**kw, "factors": json.loads(kw.pop("factors_json", "{}"))}
            elif self.cmd == "set_shell_layup":
                kw = {**kw, "plies": json.loads(kw.pop("plies_json", "[]"))}
            elif self.cmd == "set_frame":
                kw = json.loads(kw.get("frame_json", "{}"))
            elif self.cmd == "set_memory_budget" and kw.get("gb") == 0:
                kw = {"gb": None}
            out = self.session.run(self.cmd, **kw)
        except (CommandError, SchemaError, ValueError, KeyError, json.JSONDecodeError) as e:
            self.txt.setPlainText(str(e))
            self.tabs.setCurrentWidget(self.txt)
            return None

        self.txt.setPlainText(json.dumps(out, indent=2, default=str))
        rows = _extract_rows(out)
        self.table.clear()
        if rows:
            cols = list(dict.fromkeys(k for r in rows for k in r))
            self.table.setRowCount(len(rows))
            self.table.setColumnCount(len(cols))
            self.table.setHorizontalHeaderLabels(cols)
            for i, r in enumerate(rows):
                for j, c in enumerate(cols):
                    v = r.get(c, "")
                    txt = f"{v:.5g}" if isinstance(v, float) else str(v)
                    it = QTableWidgetItem(txt)
                    it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsEditable)
                    self.table.setItem(i, j, it)
            self.table.resizeColumnsToContents()
            self.tabs.setCurrentWidget(self.table)
        else:
            self.table.setRowCount(0)
            self.table.setColumnCount(0)
            self.tabs.setCurrentWidget(self.txt)

        # Plot path_results if present (s_mm + values dict)
        self.plot.clear()
        if isinstance(out, dict) and isinstance(out.get("s_mm"), list) and len(out["s_mm"]) >= 2 and isinstance(out.get("values"), dict):
            series = {k: v for k, v in out["values"].items() if isinstance(v, list) and len(v) == len(out["s_mm"])
                      and all(isinstance(x, (int, float)) for x in v)}
            if series:
                self.plot.set_series(out["s_mm"], series, xlabel="s [mm]", ylabel="value", title=self.cmd)
                self.tabs.setTabVisible(1, True)
        self.executed.emit(self.cmd)
        return out
