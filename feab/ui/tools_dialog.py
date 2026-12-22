"""Dialog for running session post-processing, assessment, verification, and study commands from the GUI.

Every field of a tool has a readable title and a description (English here, Czech in `feab/ui/data/cs.json`), every tool
has a help text (`feab.ui.tool_help`): the short summary at the top of the dialog, the whole text behind the button Help.
"""
from __future__ import annotations

import json
from typing import Any, Callable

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
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QTextBrowser,
    QVBoxLayout,
    QWidget,
)

from shiboken6 import isValid

from feab.app.session import CommandError, Session
from feab.model import SchemaError, dump
from feab.ui import i18n, tool_help
from feab.ui.forms import FormContext, SchemaForm
from feab.ui.plots import CurvePlot

# commands that work without an analysis of the project
# commands that solve or mesh several times: they run in the background when the window gives a runner
LONG = {"cross_check", "verification", "convergence", "adapt_mesh", "parametric_study", "compare_op2", "compare_ansys", "compare_abaqus"}
NO_ANALYSIS = {"gmat_orbit", "verification", "reproducibility", "set_memory_budget", "parametric_study", "set_frame", "set_shell_layup"}


def _p(tp: str, default: Any, title: str, description: str = "", **kw: Any) -> dict[str, Any]:
    """One field of a tool form: type, default, readable title and description (English; Czech in cs.json)."""
    out: dict[str, Any] = {"type": tp, "default": default, "title": title}
    if description:
        out["description"] = description
    out.update(kw)
    return out


def _vec(default: list[float], title: str, description: str) -> dict[str, Any]:
    return _p("array", default, title, description, items={"type": "number"}, minItems=3, maxItems=3, unit="mm")


def _analysis_schema(cmd: str, analyses: list[str], active: str, cases: list[str], probes: list[str],
                     parts: list[str], frame_data: dict | None, combinations: list[str] | None = None) -> dict:
    """Build a JSON schema for the parameters of `cmd`."""
    first = active if active in analyses else (analyses[0] if analyses else "")
    an_prop = _p("string", first, "Analysis", "The analysis to evaluate. It must be solved and its result up to date.",
                 **({"enum": analyses} if analyses else {}))
    probe_prop = _p("string", probes[0] if probes else "", "Probe", "The probe (a point of the model) whose response is evaluated.",
                    **({"enum": probes} if probes else {}))
    part_prop = _p("string", parts[0] if parts else "", "Part", "The shell part that gets the layup.",
                   **({"enum": parts} if parts else {}))
    case_prop = _p("string", cases[0] if cases else "", "Load case", "The load case to evaluate.",
                   **({"enum": cases} if cases else {}))
    any_case = _p("string", "", "Load case", "The load case to evaluate (empty = the case with the extreme value).",
                  **({"enum": ["", *cases]} if cases else {}), **{"x-labels": {"": "(automatic)"}})
    cases_prop = _p("string", "", "Load cases", "Names of load cases or combinations, separated by commas (empty = all).")
    combos = list(combinations or [])
    watch_default = json.dumps([f"{first}:cases.{cases[0]}.max_von_mises_MPa"] if first and cases else [])
    factors_default = json.dumps({c: 1.35 if i == 0 else 1.5 for i, c in enumerate(cases[:2])} if cases else {"Load": 1.35})
    frame_default = json.dumps(frame_data or {
        "nodes": [{"name": "A", "xyz": [0.0, 0.0, 0.0]}, {"name": "B", "xyz": [1000.0, 0.0, 0.0]}],
        "members": [{"name": "M1", "start": "A", "end": "B", "section": {"kind": "rect", "b": 40.0, "h": 80.0, "material": "Steel"}}],
    }, indent=2)
    fos = {"FOSY": _p("number", 1.1, "FOSY", "Factor of safety on yield (ECSS-E-ST-32-10: 1.1 for flight hardware).",
                      minimum=0.1),
           "FOSU": _p("number", 1.25, "FOSU", "Factor of safety on ultimate (ECSS-E-ST-32-10: 1.25 for flight hardware).",
                      minimum=0.1),
           "KM": _p("number", 1.0, "KM", "Model factor (uncertainty of the model; 1 = none).", minimum=0.1),
           "KP": _p("number", 1.0, "KP", "Project factor (a margin that the project asks for; 1 = none).", minimum=0.1),
           "KQ": _p("number", 1.0, "KQ", "Qualification factor (1 = none).", minimum=0.1)}
    gmat = {"path": _p("string", "", "Report file", "The text file of a GMAT ReportFile (relative = the folder of the project)."),
            "spacecraft": _p("string", "", "Spacecraft", "Name of the spacecraft in the report (empty = the only one)."),
            "planet": _p("string", "Earth", "Planet", "The central body.", enum=["Earth", "Moon"]),
            "start": _p("number", 0.0, "Start", "Start of the window from the first row of the report.", minimum=0.0, unit="s"),
            "duration": _p("number", 0.0, "Duration", "Length of the window (0 = one revolution, repeated).", minimum=0.0, unit="s")}
    specs: dict[str, dict[str, Any]] = {
        "cross_check": {"properties": {"analysis": an_prop,
                                       "keep_files": _p("boolean", False, "Keep the CalculiX files",
                                                        "Keep the input and the result files of CalculiX for a check.")},
                        "required": ["analysis"]},
        "verification": {"properties": {}, "required": []},
        "reproducibility": {"properties": {}, "required": []},
        "set_memory_budget": {"properties": {"gb": _p("number", 4.0, "Memory budget", "The largest memory that the solver "
                                                      "can use. 0 = automatic (80 % of the free memory).", minimum=0.0,
                                                      unit="GB")},
                              "required": []},
        "error_estimate": {"properties": {"analysis": an_prop, "cases": cases_prop,
                                          "top": _p("integer", 10, "Elements in the list",
                                                    "Number of elements with the largest error that the table shows.",
                                                    minimum=1, maximum=200)},
                           "required": ["analysis"]},
        "convergence": {"properties": {"analysis": an_prop,
                                       "quantity": _p("string", "max_von_mises", "Quantity", "The result that is tracked on "
                                                      "the finer meshes.", enum=["max_von_mises", "frequency"],
                                                      **{"x-labels": {"max_von_mises": "Largest von Mises stress",
                                                                      "frequency": "Frequency of a mode"}}),
                                       "levels": _p("integer", 3, "Number of meshes", "How many meshes are solved (the "
                                                    "first is the current mesh). 3 or more gives the GCI.", minimum=2,
                                                    maximum=6),
                                       "ratio": _p("number", 1.5, "Refinement ratio", "Each mesh is this many times finer "
                                                   "than the one before (1.3 to 2).", minimum=1.1, maximum=3.0),
                                       "refine": _p("string", "global", "Refinement", "global = every element size of the "
                                                    "mesh; local = only the refinement spheres and face sizes.",
                                                    enum=["global", "local"],
                                                    **{"x-labels": {"global": "Global (whole mesh)",
                                                                    "local": "Local (spheres, face sizes)"}}),
                                       "case": _p("string", cases[0] if cases else "", "Load case",
                                                  "Quantity von Mises: the load case whose largest stress is tracked "
                                                  "(an analysis with more than one case needs it).",
                                                  **({"enum": cases} if cases else {})),
                                       "mode": _p("integer", 1, "Mode", "Quantity frequency: the number of the elastic mode.",
                                                  minimum=1)},
                        "required": ["analysis"]},
        "hotspots": {"properties": {"analysis": an_prop, "case": any_case,
                                    "n": _p("integer", 5, "Number of spots", "How many local extremes are listed.",
                                            minimum=1, maximum=100),
                                    "radius": _p("number", 0.0, "Smallest distance", "Two spots are at least this far "
                                                 "apart. 0 = 5 % of the model size.", minimum=0.0, unit="mm"),
                                    "largest": _p("boolean", True, "Largest values",
                                                  "On: the largest values (maxima). Off: the smallest values (minima)."),
                                    "parts": _p("string", "", "Only parts", "Names of parts separated by commas: only "
                                                "their nodes are searched (empty = all parts)."),
                                    "exclude": _p("string", "", "Leave out near", "Selections separated by commas: their "
                                                  "faces and the band around them are left out (an interface or a support "
                                                  "with singular peaks)."),
                                    "exclude_distance": _p("number", 0.0, "Band width", "Width of the band left out around "
                                                           "the selections. 0 = the smallest distance.", minimum=0.0,
                                                           unit="mm")},
                     "required": ["analysis"]},
        "assess_bolts": {"properties": {"analysis": an_prop, "cases": cases_prop}, "required": ["analysis"]},
        "bolt_margins": {"properties": {"analysis": an_prop, "cases": cases_prop,
                                        "scatter": _p("number", 0.25, "Preload scatter", "Scatter of the preload of the "
                                                      "tightening method (0.25 = +-25 %, torque wrench).", minimum=0.0,
                                                      maximum=0.9),
                                        "FOSY": fos["FOSY"], "FOSU": fos["FOSU"],
                                        "FOS_sep": _p("number", 1.2, "FOS separation", "Factor of safety on joint "
                                                      "separation (gapping).", minimum=0.1),
                                        "FOS_slip": _p("number", 1.1, "FOS slip", "Factor of safety on slip.", minimum=0.1),
                                        "mu": _p("number", 0.0, "Friction coefficient", "Friction in the joint plane for "
                                                 "the slip margin. 0 = no slip check.", minimum=0.0, maximum=1.0)},
                         "required": ["analysis"]},
        "assess_welds": {"properties": {"analysis": an_prop, "cases": cases_prop}, "required": ["analysis"]},
        "steel_check": {"properties": {"analysis": an_prop, "cases": cases_prop,
                                       "gamma_M0": _p("number", 1.0, "gamma_M0", "Partial factor of the cross-section "
                                                      "resistance (EN 1993-1-1, 6.1; national annex).", minimum=0.5),
                                       "gamma_M1": _p("number", 1.0, "gamma_M1", "Partial factor of the member resistance "
                                                      "to buckling (EN 1993-1-1, 6.1; national annex).", minimum=0.5)},
                        "required": ["analysis"]},
        "margins": {"properties": {"analysis": an_prop, "cases": cases_prop, **fos},
                    "required": ["analysis"]},
        "plasticity_assessment": {"properties": {"analysis": an_prop,
                                                 "case": _p("string", "", "Load case", "The load case to evaluate (empty "
                                                            "= all cases).", **({"enum": ["", *cases]} if cases else {}),
                                                            **{"x-labels": {"": "(all)"}}),
                                                 "n": _p("integer", 5, "Number of peaks", "How many stress peaks are "
                                                         "evaluated per case.", minimum=1, maximum=50),
                                                 "strain_limit": _p("number", 0.0, "Allowed strain", "The allowed total "
                                                                    "strain (for example 0.05 = 5 %). 0 = no check.",
                                                                    minimum=0.0)},
                                  "required": ["analysis"]},
        "sine_assessment": {"properties": {"analysis": an_prop, "probe": probe_prop,
                                           "key": _p("string", "acc_g", "Quantity", "The response at the probe that is "
                                                     "evaluated.", enum=["acc_g", "u_mm", "von_mises_MPa"],
                                                     **{"x-labels": {"acc_g": "Acceleration [g]",
                                                                     "u_mm": "Displacement [mm]",
                                                                     "von_mises_MPa": "von Mises stress [MPa]"}}),
                                           "limit": _p("number", 20.0, "Limit", "The allowed response at the probe in the "
                                                       "unit of the quantity (for example the qualification level of the "
                                                       "unit). It gives the margin in dB and the notching.", minimum=0.0)},
                            "required": ["analysis", "probe"]},
        "en1990_combinations": {"properties": {"analysis": an_prop,
                                               "expression": _p("string", "6.10", "ULS expression", "6.10 = one "
                                                                "expression; 6.10ab = the less favourable of 6.10a and "
                                                                "6.10b.", enum=["6.10", "6.10ab"]),
                                               "gamma_G_sup": _p("number", 1.35, "gamma_G,sup", "Partial factor of the "
                                                                 "permanent actions, unfavourable.", minimum=0.0),
                                               "gamma_G_inf": _p("number", 1.0, "gamma_G,inf", "Partial factor of the "
                                                                 "permanent actions, favourable.", minimum=0.0),
                                               "gamma_Q": _p("number", 1.5, "gamma_Q", "Partial factor of the variable "
                                                             "actions.", minimum=0.0)},
                                "required": ["analysis"]},
        "add_combination": {"properties": {"analysis": an_prop,
                                           "name": _p("string", "ULS_1", "Name", "Name of the new combination (not the "
                                                      "name of a load case). The same name replaces a combination."),
                                           "factors_json": _p("string", factors_default, "Factors (JSON)",
                                                              'Load case and its factor, for example {"Dead": 1.35, '
                                                              '"Snow": 1.5}. The names must be load cases of the analysis.'),
                                           "kind": _p("string", "", "Kind", "What the combination checks. The envelope "
                                                      "can show one kind only.",
                                                      enum=["", "ULS", "ULS accidental", "SLS characteristic",
                                                            "SLS frequent", "SLS quasi-permanent"],
                                                      **{"x-labels": {"": "(user)"}})},
                            "required": ["analysis", "name", "factors_json"]},
        "remove_combination": {"properties": {"analysis": an_prop,
                                              "name": _p("string", "", "Combination", "The combination to remove "
                                                         "(empty = all combinations of the analysis).",
                                                         **({"enum": ["", *combos]} if combos else {}),
                                                         **{"x-labels": {"": "(all)"}})},
                               "required": ["analysis"]},
        "set_case_category": {"properties": {"analysis": an_prop, "case": case_prop,
                                             "category": _p("string", "permanent", "Action (EN 1990)", "permanent = G "
                                                            "(self weight, fixed parts); variable = Q (use, snow, wind, "
                                                            "temperature); accidental = A; empty = not in the generated "
                                                            "combinations.", enum=["permanent", "variable", "accidental", ""],
                                                            **{"x-labels": {"permanent": "Permanent (G)",
                                                                            "variable": "Variable (Q)",
                                                                            "accidental": "Accidental (A)",
                                                                            "": "(not combined)"}}),
                                             "psi_class": _p("string", "A", "Class (psi factors)", "Variable action: the "
                                                             "class of EN 1990 Table A1.1 that gives psi0, psi1, psi2.",
                                                             enum=["A", "B", "C", "D", "E", "F", "G", "H", "snow",
                                                                   "snow_high", "wind", "temperature"],
                                                             **{"x-labels": {
                                                                 "A": "A - domestic, residential", "B": "B - office",
                                                                 "C": "C - congregation areas", "D": "D - shopping",
                                                                 "E": "E - storage", "F": "F - traffic, vehicle <= 30 kN",
                                                                 "G": "G - traffic, 30 to 160 kN", "H": "H - roofs",
                                                                 "snow": "Snow (altitude <= 1000 m)",
                                                                 "snow_high": "Snow (altitude > 1000 m)", "wind": "Wind",
                                                                 "temperature": "Temperature (non-fire)"}}),
                                             "exclusive": _p("string", "", "Exclusive group", "Variable cases with the "
                                                             "same group name never act together (for example the wind "
                                                             "directions). Empty = no group.")},
                              "required": ["analysis", "case", "category"]},
        "set_shell_layup": {"properties": {"part": part_prop,
                                           "plies_json": _p("string", '[{"material": "Steel", "thickness": 1.0, "angle": 0.0}]',
                                                            "Plies (JSON)", "Plies from the bottom: material, thickness "
                                                            "[mm], angle [deg] to the reference direction."),
                                           "reference": _vec([1.0, 0.0, 0.0], "Reference direction",
                                                             "The direction of the angle 0 of the plies.")},
                            "required": ["part", "plies_json"]},
        "set_frame": {"properties": {"frame_json": _p("string", frame_default, "Frame (JSON)",
                                                      "Nodes and members of the frame.")},
                      "required": ["frame_json"]},
        "export_bdf": {"properties": {"analysis": an_prop,
                                      "path": _p("string", "export.bdf", "File", "The Nastran input file to write "
                                                 "(relative = the folder of the project)."),
                                      "modes": _p("integer", 0, "Modes", "Number of modes of a modal analysis "
                                                  "(0 = as in the analysis).", minimum=0)},
                       "required": ["analysis", "path"]},
        "compare_op2": {"properties": {"analysis": an_prop,
                                       "path": _p("string", "", "File", "The Nastran OP2 result file to compare with.")},
                        "required": ["analysis"]},
        "export_calculix": {"properties": {"analysis": an_prop,
                                           "path": _p("string", "calculix/model.inp", "File", "The CalculiX input file to write "
                                                      "(relative = the folder of the project).")},
                            "required": ["analysis", "path"]},
        "import_calculix": {"properties": {"analysis": an_prop,
                                           "path": _p("string", "calculix/model.frd", "File", "The CalculiX result file (.frd, the "
                                                      ".dat beside it). It replaces the result of the analysis."),
                                           "check_nodes": _p("boolean", True, "Check the nodes", "Compare the coordinates of the "
                                                             "file with the mesh of the analysis.")},
                            "required": ["analysis", "path"]},
        "export_ansys": {"properties": {"analysis": an_prop,
                                        "path": _p("string", "ansys/model.inp", "File", "The input file of Ansys Mechanical APDL to "
                                                   "write (relative = the folder of the project)."),
                                        "modes": _p("integer", 0, "Modes", "Number of modes of a modal analysis "
                                                    "(0 = as in the analysis).", minimum=0)},
                         "required": ["analysis", "path"]},
        "compare_ansys": {"properties": {"analysis": an_prop,
                                         "folder": _p("string", "ansys", "Folder", "The folder where Ansys wrote the files "
                                                      "feab_*.txt.")},
                          "required": ["analysis", "folder"]},
        "gmat_orbit": {"properties": gmat, "required": ["path"]},
        "import_gmat": {"properties": {
            "analysis": _p("string", first, "Analysis", "The heat or transient_heat analysis that gets the load.",
                           **({"enum": analyses} if analyses else {})),
            "case": _p("string", cases[0] if cases else "Orbit", "Load case", "The load case that gets the load (made when it is missing)."),
            **gmat,
            "selections": _p("array", [], "Outer faces", "Selections of the faces that the Sun and the planet can see.",
                             items={"type": "string"}),
            "absorptivity": _p("array", [0.3], "Solar absorptivity", "One value, or one per selection.", items={"type": "number"}),
            "emissivity": _p("array", [0.8], "Infrared emissivity", "One value, or one per selection.", items={"type": "number"}),
            "attitude": _p("string", "file", "Attitude", "How the model is turned on the orbit.", enum=["file", "nadir", "sun"],
                           **{"x-labels": {"file": "From the report (Q1 ... Q4)", "nadir": "An axis to the planet",
                                           "sun": "An axis to the Sun"}}),
            "pointing_axis": _vec([0.0, 0.0, -1.0], "Pointing axis", "Axis of the model that looks at the planet or the Sun."),
            "velocity_axis": _vec([1.0, 0.0, 0.0], "Velocity axis", "Axis of the model that is kept near the flight direction."),
            "samples": _p("integer", 36, "Steps", "Equal steps of the table; the edges of the eclipse are added.", minimum=4, maximum=360),
            "replace": _p("boolean", False, "Replace", "On: the new load replaces the orbit loads of the case.")},
            "required": ["analysis", "case", "path", "selections", "absorptivity", "emissivity"]},
        "stress_intensity": {"properties": {
            "analysis": an_prop,
            "start": _vec([0.0, 0.0, 0.0], "Front start", "One end of the crack front (an edge of the geometry)."),
            "end": _vec([0.0, 0.0, 10.0], "Front end", "The other end of the crack front."),
            "direction": _p("array", [1.0, 0.0, 0.0], "Growth direction", "Direction in which the crack grows (a vector).",
                            items={"type": "number"}, minItems=3, maxItems=3),
            "case": case_prop,
            "points": _p("integer", 11, "Positions", "Number of positions along the front.", minimum=2, maximum=201),
            "radius": _p("number", 0.0, "Contour radius", "Radius of the outermost contour (0 = 5 element lengths at the front).",
                         minimum=0.0, unit="mm"),
            "contours": _p("integer", 5, "Contours", "Contours between half the radius and the radius.", minimum=1, maximum=20)},
            "required": ["analysis", "start", "end", "direction"]},
        "envelope": {"properties": {"analysis": an_prop,
                                    "over": _p("string", "combinations", "Over", "Which cases the envelope covers.",
                                               enum=["combinations", "cases", "all"],
                                               **{"x-labels": {"combinations": "Combinations", "cases": "Load cases",
                                                               "all": "Cases and combinations"}}),
                                    "kind": _p("string", "", "Kind", "Only the combinations of this kind (empty = all).",
                                               enum=["", "ULS", "ULS accidental", "SLS characteristic", "SLS frequent",
                                                     "SLS quasi-permanent"], **{"x-labels": {"": "(all)"}}),
                                    "largest": _p("boolean", True, "Largest values",
                                                  "On: the largest value of each node. Off: the smallest value."),
                                    "top": _p("integer", 5, "Governing cases", "How many governing cases are listed.",
                                              minimum=1, maximum=50)},
                     "required": ["analysis"]},
        "path_results": {
            "properties": {
                "analysis": an_prop,
                "start": _vec([0.0, 0.0, 0.0], "Start point", "Start of the path (x, y, z). Linearization: a point on "
                              "the surface of the wall."),
                "end": _vec([100.0, 0.0, 0.0], "End point", "End of the path (x, y, z). Linearization: the point on the "
                            "opposite surface of the wall."),
                "points": _p("integer", 21, "Points", "Number of equally spaced points on the path (odd: Simpson rule).",
                             minimum=2, maximum=500),
                "case": any_case,
            },
            "required": ["analysis", "start", "end"],
        },
        "section_force": {
            "properties": {
                "analysis": an_prop,
                "point": _vec([0.0, 0.0, 0.0], "Point of the cut", "A point of the cut plane. The moments are about it."),
                "normal": _p("array", [1.0, 0.0, 0.0], "Normal of the cut", "The normal of the cut plane. The result is "
                             "the force of the negative side on the positive (normal) side.", items={"type": "number"},
                             minItems=3, maxItems=3),
                "cases": cases_prop,
            },
            "required": ["analysis", "point", "normal"],
        },
        "crack_assessment": {
            "properties": {
                "analysis": an_prop,
                "start": _vec([0.0, 0.0, 0.0], "Start point", "Point on the surface where the crack starts."),
                "end": _vec([0.0, 0.0, 10.0], "End point", "Point on the opposite surface of the wall."),
                "geometry": _p("string", "plate", "Cracked body", "plate, cylinder (pipe, vessel), solid round bar or "
                               "plate with a hole.", enum=["plate", "cylinder", "bar", "hole"],
                               **{"x-labels": {"plate": "Plate", "cylinder": "Cylinder (pipe, vessel)",
                                               "bar": "Round bar", "hole": "Plate with a hole"}}),
                "crack": _p("string", "surface", "Crack shape", "Plate: surface, embedded, corner, through, edge; "
                            "cylinder: surface, through; bar: surface, circumferential; hole: through.",
                            enum=["surface", "embedded", "corner", "through", "edge", "circumferential"],
                            **{"x-labels": {"surface": "Surface (semi-elliptical)", "embedded": "Embedded",
                                            "corner": "Corner", "through": "Through the wall", "edge": "Edge",
                                            "circumferential": "Circumferential (all round)"}}),
                "a": _p("number", 2.0, "Crack depth a", "Crack depth a (embedded crack: half height).", minimum=0.0,
                        unit="mm"),
                "c": _p("number", 10.0, "Half length c", "Half length c of the crack along the surface.", minimum=0.0,
                        unit="mm"),
                "width": _p("number", 0.0, "Plate width", "Plate width (0 = wide plate).", minimum=0.0, unit="mm"),
                "location": _p("string", "inside", "Cracked surface", "Cylinder: the surface at the start point.",
                               enum=["inside", "outside"], **{"x-labels": {"inside": "Inside", "outside": "Outside"}}),
                "orientation": _p("string", "axial", "Orientation", "Cylinder: crack along the axis (hoop stress) or "
                                  "around it (axial stress).", enum=["axial", "circumferential"],
                                  **{"x-labels": {"axial": "Axial", "circumferential": "Circumferential"}}),
                "Ri": _p("number", 0.0, "Inner radius Ri", "Cylinder: inner radius.", minimum=0.0, unit="mm"),
                "D": _p("number", 0.0, "Bar diameter D", "Bar diameter (0 = the length of the path).", minimum=0.0,
                        unit="mm"),
                "hole_radius": _p("number", 0.0, "Hole radius", "Plate with a hole: hole radius.", minimum=0.0, unit="mm"),
                "cracks": _p("integer", 1, "Cracks at the hole", "Hole: a crack on one side or on both sides.",
                             enum=[1, 2]),
                "d": _p("number", 0.0, "Depth of the centre d", "Embedded crack: depth of its centre below the start "
                        "surface (0 = mid-wall).", minimum=0.0, unit="mm"),
                "bending_restrained": _p("boolean", False, "Bending restrained",
                                         "Edge crack: the bending of the section is restrained (default: free to bend)."),
                "weld_toe": _p("boolean", False, "At a weld toe", "Surface crack at a weld toe: M_k factor of Bowness "
                               "and Lee."),
                "weld_L": _p("number", 0.0, "Attachment length L", "Weld toe: attachment footprint L, toe to toe.",
                             minimum=0.0, unit="mm"),
                "case": case_prop,
                "case_min": _p("string", "", "Case of the minimum", "Case of the minimum stress of the cycle (empty = "
                               "range factor x case).", enum=["", *cases], **{"x-labels": {"": "(range factor)"}}),
                "range_factor": _p("number", 1.0, "Range factor", "Stress range / stress of the case."),
                "K_mat": _p("number", 100.0, "Toughness K_mat", "Fracture toughness of the material.", minimum=0.0,
                            unit="MPa sqrt(m)"),
                "Re": _p("number", 0.0, "Re", "Yield strength (0 = from the material).", minimum=0.0, unit="MPa"),
                "Rm": _p("number", 0.0, "Rm", "Tensile strength (0 = from the material).", minimum=0.0, unit="MPa"),
                "C": _p("number", 1.65e-8, "Paris C", "Paris law coefficient C (da/dN in mm/cycle, dK in MPa sqrt(m)).",
                        minimum=0.0),
                "m": _p("number", 3.0, "Paris m", "Paris law exponent m.", minimum=0.0),
                "dK_th": _p("number", 2.0, "Threshold dK_th", "Threshold of the stress intensity range: no growth "
                            "below it.", minimum=0.0, unit="MPa sqrt(m)"),
                "cycles_per_block": _p("number", 1.0, "Cycles per block", "Cycles of the load in one block (for "
                                       "example one flight, one day).", minimum=0.0),
                "design_blocks": _p("number", 0.0, "Required life", "Required life in blocks (0 = not checked).",
                                    minimum=0.0),
            },
            "required": ["analysis", "start", "end", "K_mat"],
        },
        "refine_hot_spots": {
            "properties": {
                "analysis": an_prop,
                "count": _p("integer", 3, "Number of spheres", "How many stress peaks get a refinement sphere.",
                            minimum=1, maximum=50),
                "radius": _p("number", 0.0, "Sphere radius", "Radius of the spheres (0 = 2 x the global element size).",
                             minimum=0.0, unit="mm"),
                "size": _p("number", 0.0, "Element size in the sphere", "Element size in the spheres (0 = global "
                           "size / 4).", minimum=0.0, unit="mm"),
                "replace": _p("boolean", False, "Replace old spheres", "Remove the refinement spheres of the mesh "
                              "before."),
            },
            "required": ["analysis"],
        },
        "adapt_mesh": {
            "properties": {
                "analysis": an_prop,
                "target": _p("number", 0.05, "Target error", "Relative error (energy norm) to reach, for example "
                             "0.05 = 5 %.", minimum=0.001, maximum=0.9),
                "cycles": _p("integer", 4, "Cycles", "The largest number of refine and solve cycles.", minimum=1,
                             maximum=10),
                "spheres": _p("integer", 20, "Spheres per cycle", "Refinement spheres per cycle at the largest element "
                              "errors.", minimum=1, maximum=200),
                "factor": _p("number", 0.5, "Size factor", "New element size / old element size in a sphere.",
                             minimum=0.1, maximum=0.9),
            },
            "required": ["analysis"],
        },
        "parametric_study": {
            "properties": {
                "parameters_json": _p("string", '{"mesh.size": [8.0, 5.0]}', "Parameters (JSON)",
                                      'Path in the project and its values, for example {"mesh.size": [8, 5]} or '
                                      '{"materials[Steel].E": [200000, 210000]}. More paths make a grid of all '
                                      'combinations.'),
                "watch_json": _p("string", watch_default, "Watched results (JSON)",
                                 'List of "analysis:path in its summary", for example '
                                 '["Static:cases.Load.max_von_mises_MPa", "Static:cases.Load.max_displacement_mm"].'),
            },
            "required": ["parameters_json", "watch_json"],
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
    "export_calculix": "Export CalculiX input...",
    "import_calculix": "Import CalculiX result...",
    "export_ansys": "Export Ansys APDL...",
    "compare_ansys": "Compare Ansys Results...",
    "gmat_orbit": "GMAT Orbit: Overview...",
    "import_gmat": "Import GMAT Orbit...",
    "stress_intensity": "Stress Intensity (J, K) of a Meshed Crack",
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


# readable headers of the common columns of the results (Czech in the catalog of feab.ui.i18n)
COLUMNS = {"rank": "Rank", "node": "Node", "xyz": "x, y, z [mm]", "value": "Value", "share_of_extreme": "Share of the extreme",
           "part": "Part", "case": "Case", "item": "Item", "name": "Name", "governing_case": "Governing case",
           "utilization": "Utilization", "passed": "Passed", "error": "Error", "point": "Point"}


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
        for v in out.values():                          # any other list of rows (spots, peaks, ...)
            if isinstance(v, list) and v and all(isinstance(x, dict) for x in v):
                return v
        scalars = {k: v for k, v in out.items() if isinstance(v, (int, float, str, bool)) or v is None}
        if scalars:                                     # a flat result (memory budget, reproducibility): one row per value
            return [{"item": k, "value": v} for k, v in scalars.items()]
    return []


class HelpBrowser(QTextBrowser):
    """The help text of a tool (Markdown) in the language of the window; links open in the system browser."""

    def __init__(self, cmd: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setOpenExternalLinks(True)
        self.setMarkdown(tool_help.help_markdown(cmd, i18n.language()))


class CommandRunnerDialog(QDialog):
    """Run a session command with a schema form and show its table, curve plot, and JSON output."""

    executed = Signal(str)

    def __init__(self, session: Session, cmd: str, active_analysis: str = "", parent: QWidget | None = None,
                 runner: Callable[[str, dict, Callable[[Any, str], None]], bool] | None = None) -> None:
        """`runner(command, arguments, done(result, error))` runs a LONG command in the background (False = busy)."""
        super().__init__(parent)
        self.session = session
        self.cmd = cmd
        self._runner = runner
        self.setWindowTitle(i18n.tr(TOOL_TITLES.get(cmd, cmd)))
        self.resize(900, 680)

        p = session.project_data()
        analyses = [a.name for a in p.analyses]
        an = active_analysis if active_analysis in analyses else (analyses[0] if analyses else "")

        lay = QVBoxLayout(self)
        summary = QLabel(tool_help.summary(cmd, i18n.language()), self)
        summary.setWordWrap(True)
        summary.setTextFormat(Qt.TextFormat.RichText)
        summary.setObjectName("hint")
        self.btn_help = QPushButton(i18n.tr("Help"), self)
        self.btn_help.setCheckable(True)
        self.btn_help.setToolTip(i18n.tr("Show or hide the help of this tool: what it does, the fields, how to read the result"))
        head = QHBoxLayout()
        head.addWidget(summary, 1)
        head.addWidget(self.btn_help, 0, Qt.AlignmentFlag.AlignTop)
        lay.addLayout(head)

        self.lbl_missing = QLabel(i18n.tr("The project has no analysis yet. Add and solve an analysis first."), self)
        self.lbl_missing.setWordWrap(True)
        self.lbl_missing.setStyleSheet("color: #b00020; font-weight: bold;")
        self.missing_analysis = not analyses and cmd not in NO_ANALYSIS
        self.lbl_missing.setVisible(self.missing_analysis)
        lay.addWidget(self.lbl_missing)

        self._analysis = an
        sc, ctx = self._schema(an)
        top = QWidget(self)
        tl = QVBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        if sc.get("properties"):
            self.form: SchemaForm | None = SchemaForm(sc, context=ctx)
            self.form.changed.connect(self._follow_analysis)
            self._scroll = scroll = QScrollArea(self)
            scroll.setWidgetResizable(True)
            scroll.setWidget(self.form)
            scroll.setMinimumHeight(min(90 + 34 * len(sc["properties"]), 260))
            tl.addWidget(scroll, 1)
        else:
            self.form = None
            tl.addWidget(QLabel(i18n.tr("No parameters required — click Run."), self))

        row = QHBoxLayout()
        self.btn_run = QPushButton(i18n.tr("Run"), self)
        self.btn_run.setObjectName("primaryAction")
        self.btn_run.clicked.connect(lambda _=False: self.run_command())
        self.btn_run.setEnabled(not self.missing_analysis)
        row.addWidget(self.btn_run)
        row.addStretch(1)
        tl.addLayout(row)

        self.tabs = QTabWidget(self)
        self.table = QTableWidget(self)
        self.plot = CurvePlot(self)
        self.txt = QPlainTextEdit(self)
        self.txt.setReadOnly(True)
        self.tabs.addTab(self.table, i18n.tr("Table"))
        self.tabs.addTab(self.plot, i18n.tr("Plot"))
        self.tabs.addTab(self.txt, i18n.tr("Raw JSON"))

        left = QSplitter(Qt.Orientation.Vertical, self)
        left.addWidget(top)
        left.addWidget(self.tabs)
        left.setStretchFactor(1, 1)
        self.help = HelpBrowser(cmd, self)
        self.help.setMinimumWidth(320)
        self.split = QSplitter(Qt.Orientation.Horizontal, self)
        self.split.addWidget(left)
        self.split.addWidget(self.help)
        self.split.setSizes([560, 380])
        self.help.hide()
        self.btn_help.toggled.connect(self._show_help)
        lay.addWidget(self.split, 1)

        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close, self)
        box.button(QDialogButtonBox.StandardButton.Close).setText(i18n.tr("Close"))
        box.rejected.connect(self.reject)
        lay.addWidget(box)

    def _show_help(self, on: bool) -> None:
        self.help.setVisible(on)
        if on and self.width() < 1100:
            self.resize(1200, max(self.height(), 680))

    def _schema(self, an: str) -> tuple[dict, FormContext]:
        """The fields of the tool with the load cases, combinations and probes of the analysis `an`, and the names they offer."""
        p = self.session.project_data()
        a = p.analysis(an) if an else None
        cases = [c.name for c in a.cases] if a else []
        combos = [c.name for c in getattr(a, "combinations", [])] if a else []
        probes = [pr.name for pr in a.probes if getattr(pr, "name", "")] if a else []
        parts = list(next((m.part_names for m in (self.session.cached_mesh(n) for n in p.mesh_names()) if m is not None), []))
        analyses = [x.name for x in p.analyses]
        ctx = FormContext(selections=[s.name for s in p.selections], materials=[m.name for m in p.materials], cases=cases,
                          analyses=analyses, parts=parts)
        return _analysis_schema(self.cmd, analyses, an, cases, probes, parts, dump(p.frame) if p.frame is not None else None,
                                combos), ctx

    def _follow_analysis(self) -> None:
        """Another analysis was chosen: the form offers its cases, combinations and probes. A value that was typed stays when
        the new fields allow it."""
        old = self.form.quiet_values()
        an = old.get("analysis", self._analysis)
        if an == self._analysis or an not in [a.name for a in self.session.project_data().analyses]:
            return
        before, _ = self._schema(self._analysis)
        self._analysis = an
        sc, ctx = self._schema(an)
        new = sc["properties"]
        typed = {k: v for k, v in old.items() if k in new and v != before["properties"].get(k, {}).get("default")
                 and v in new[k].get("enum", [v])}
        self.form = SchemaForm(sc, context=ctx)
        self.form.set_values({**typed, "analysis": an})
        self.form.changed.connect(self._follow_analysis)
        was = self._scroll.takeWidget()                  # its signal is being handled: deleted later
        self._scroll.setWidget(self.form)
        was.deleteLater()

    def _ran(self, out: Any, error: str) -> None:
        """The end of a command that ran in the background."""
        if not isValid(self):                            # the window was closed meanwhile
            return
        if error:
            self._show_error(error)
        else:
            self._show_output(out)

    def _show_error(self, text: str) -> None:
        self.txt.setPlainText(text)
        self.tabs.setCurrentWidget(self.txt)

    def run_command(self) -> Any:
        """Run the tool with the values of the form: its result, or None after an error and while it runs in the background."""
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
            elif self.cmd == "convergence":
                kw.pop("mode" if kw.get("quantity") != "frequency" else "case", None)
                if not kw.get("case"):
                    kw.pop("case", None)
            if self._runner is not None and self.cmd in LONG:
                self._show_error(i18n.tr("Running. The progress and the button Cancel are at the bottom of the main window."))
                if not self._runner(self.cmd, kw, self._ran):
                    self._show_error(i18n.tr("Another job is running, wait for its end."))
                return None
            out = self.session.run(self.cmd, **kw)
        except (CommandError, SchemaError, ValueError, KeyError, json.JSONDecodeError) as e:
            self._show_error(str(e))
            return None
        return self._show_output(out)

    def _show_output(self, out: Any) -> Any:
        self.txt.setPlainText(json.dumps(out, indent=2, default=str))
        rows = _extract_rows(out)
        self.table.clear()
        if rows:
            cols = list(dict.fromkeys(k for r in rows for k in r))
            self.table.setRowCount(len(rows))
            self.table.setColumnCount(len(cols))
            self.table.setHorizontalHeaderLabels([i18n.tr(COLUMNS.get(c, c)) for c in cols])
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


class ToolHelpDialog(QDialog):
    """The help of every tool in one window (menu Help): the list of the tools on the left, the text on the right."""

    def __init__(self, parent: QWidget | None = None, cmd: str = "") -> None:
        from PySide6.QtWidgets import QListWidget, QListWidgetItem
        super().__init__(parent)
        self.setWindowTitle(i18n.tr("Help: tools"))
        self.resize(1050, 720)
        lang = i18n.language()
        self.list = QListWidget(self)
        self.text = QTextBrowser(self)
        self.text.setOpenExternalLinks(True)
        intro = QListWidgetItem(i18n.tr("Overview"))
        intro.setData(Qt.ItemDataRole.UserRole, "")
        self.list.addItem(intro)
        for group, cmds in tool_help.GROUPS:
            head = QListWidgetItem(i18n.tr(group))
            head.setFlags(Qt.ItemFlag.NoItemFlags)
            f = head.font()
            f.setBold(True)
            head.setFont(f)
            self.list.addItem(head)
            for c in cmds:
                it = QListWidgetItem("   " + i18n.tr(TOOL_TITLES.get(c, c)))
                it.setData(Qt.ItemDataRole.UserRole, c)
                self.list.addItem(it)
        self.list.currentItemChanged.connect(
            lambda it, _prev: it is not None and self.text.setMarkdown(
                tool_help.help_markdown(it.data(Qt.ItemDataRole.UserRole), lang) if it.data(Qt.ItemDataRole.UserRole)
                else tool_help.intro_markdown(lang)))
        split = QSplitter(Qt.Orientation.Horizontal, self)
        split.addWidget(self.list)
        split.addWidget(self.text)
        split.setSizes([300, 750])
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close, self)
        box.button(QDialogButtonBox.StandardButton.Close).setText(i18n.tr("Close"))
        box.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addWidget(split, 1)
        lay.addWidget(box)
        self.show_tool(cmd)

    def show_tool(self, cmd: str) -> None:
        for i in range(self.list.count()):
            if self.list.item(i).data(Qt.ItemDataRole.UserRole) == cmd and self.list.item(i).flags() != Qt.ItemFlag.NoItemFlags:
                self.list.setCurrentRow(i)
                return
