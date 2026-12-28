"""The tools of the menu Tools: titles, the schema of the form of each, which of them take long or need no analysis."""
from __future__ import annotations

import json
from typing import Any

from feab import modules
from feab.modules import ToolContext, prop, vector

# commands that solve or mesh several times: they run in the background when the window gives a runner
LONG = {"cross_check", "verification", "convergence", "adapt_mesh", "parametric_study"}
# commands that work without an analysis of the project
NO_ANALYSIS = {"verification", "reproducibility", "set_memory_budget", "parametric_study"}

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
    "export_calculix": "Export CalculiX input...",
    "import_calculix": "Import CalculiX result...",
    "envelope": "Envelope",
    "assess_bolts": "Bolt Assessment (VDI 2230)",
    "assess_welds": "Weld Assessment (EN 1993)",
    "steel_check": "Steel Check (EN 1993-1-1)",
    "sine_assessment": "Sine Assessment",
    "cross_check": "Cross-check (CalculiX)",
    "verification": "Verification Gate (NAFEMS)",
    "convergence": "Mesh Convergence",
    "refine_hot_spots": "Refine Hot Spots",
    "adapt_mesh": "Adaptive Refinement (ZZ)",
    "parametric_study": "Parametric Study",
}


def tool_title(cmd: str) -> str:
    """The English title of a tool: an own one or that of an optional module."""
    tool = modules.tools().get(cmd)
    return tool.title if tool is not None else TOOL_TITLES.get(cmd, cmd)


# the main value in the summary of an analysis type for a parametric study; not listed: the largest von Mises stress of the first case
WATCH = {"fatigue": "cases{case}.min_safety", "heat": "cases{case}.max_T_C", "transient_heat": "cases{case}.max_T_C",
         "frame_static": "cases{case}.max_displacement_mm", "harmonic": "cases{case}.von_mises_MPa.max",
         "response_spectrum": "cases{case}.von_mises_MPa.max", "random_vibration": "cases{case}.von_mises_rms_MPa.max",
         "arc_length": "arc_length.max_load_factor", "model_check": "",
         **dict.fromkeys(("modal", "shell_modal", "twod_modal", "frame_modal"), "modes[0].frequency_Hz"),
         **dict.fromkeys(("buckling", "frame_buckling"), "modes[0].load_factor")}


def is_long(cmd: str) -> bool:
    tool = modules.tools().get(cmd)
    return tool.long if tool is not None else cmd in LONG


def needs_analysis(cmd: str) -> bool:
    tool = modules.tools().get(cmd)
    return tool.needs_analysis if tool is not None else cmd not in NO_ANALYSIS


def _names(names: list[str]) -> dict[str, Any]:
    """The part of a field that offers names of the project ({} = none yet, the field is a text): never translated."""
    return {"enum": names, "x-names": True} if any(names) else {}


def watched(kind: str, analysis: str, case: str) -> list[str]:
    """The result a parametric study offers to watch: the main value in the summary of an analysis of this type."""
    path = WATCH.get(kind, "cases{case}.max_von_mises_MPa")
    if not analysis or not path or "{case}" in path and not case:
        return []
    if kind == "nonlinear_static" and not case.startswith("Step "):            # its results are named by the steps
        case = f"Step 1: {case} x1"
    return [f"{analysis}:" + path.replace("{case}", f"[{case}]" if set(case) & set(".[") else f".{case}")]


def analysis_schema(cmd: str, analyses: list[str], active: str, cases: list[str], probes: list[str],
                     combinations: list[str] | None = None, kind: str = "") -> dict:
    """Build a JSON schema for the parameters of `cmd`; `kind` = the type of the active analysis."""
    first = active if active in analyses else (analyses[0] if analyses else "")
    an_prop = prop("string", first, "Analysis", "The analysis to evaluate. It must be solved and its result up to date.",
                 **_names(analyses))
    probe_prop = prop("string", probes[0] if probes else "", "Probe", "The probe (a point of the model) whose response is evaluated.",
                    **_names(probes))
    case_prop = prop("string", cases[0] if cases else "", "Load case", "The load case to evaluate.",
                   **_names(cases))
    any_case = prop("string", "", "Load case", "The load case to evaluate (empty = the case with the extreme value).",
                  **_names(["", *cases]), **{"x-labels": {"": "(automatic)"}})
    cases_prop = prop("string", "", "Load cases", "Names of load cases or combinations, separated by commas (empty = all).")
    tool = modules.tools().get(cmd)
    if tool is not None:
        return tool.form(ToolContext(tuple(analyses), first, tuple(cases), an_prop, case_prop, cases_prop))
    combos = list(combinations or [])
    watch_default = json.dumps(watched(kind, first, cases[0] if cases else ""), ensure_ascii=False)
    factors_default = json.dumps({c: 1.35 if i == 0 else 1.5 for i, c in enumerate(cases[:2])} if cases else {"Load": 1.35},
                                 ensure_ascii=False)
    specs: dict[str, dict[str, Any]] = {
        "cross_check": {"properties": {"analysis": an_prop,
                                       "keep_files": prop("boolean", False, "Keep the CalculiX files",
                                                        "Keep the input and the result files of CalculiX for a check.")},
                        "required": ["analysis"]},
        "verification": {"properties": {}, "required": []},
        "reproducibility": {"properties": {}, "required": []},
        "set_memory_budget": {"properties": {"gb": prop("number", 4.0, "Memory budget", "The largest memory that the solver "
                                                      "can use. 0 = automatic (80 % of the free memory).", minimum=0.0,
                                                      unit="GB")},
                              "required": []},
        "error_estimate": {"properties": {"analysis": an_prop, "cases": cases_prop,
                                          "top": prop("integer", 10, "Elements in the list",
                                                    "Number of elements with the largest error that the table shows.",
                                                    minimum=1, maximum=200)},
                           "required": ["analysis"]},
        "convergence": {"properties": {"analysis": an_prop,
                                       "quantity": prop("string", "max_von_mises", "Quantity", "The result that is tracked on "
                                                      "the finer meshes.", enum=["max_von_mises", "frequency"],
                                                      **{"x-labels": {"max_von_mises": "Largest von Mises stress",
                                                                      "frequency": "Frequency of a mode"}}),
                                       "levels": prop("integer", 3, "Number of meshes", "How many meshes are solved (the "
                                                    "first is the current mesh). 3 or more gives the GCI.", minimum=2,
                                                    maximum=6),
                                       "ratio": prop("number", 1.5, "Refinement ratio", "Each mesh is this many times finer "
                                                   "than the one before (1.3 to 2).", minimum=1.1, maximum=3.0),
                                       "refine": prop("string", "global", "Refinement", "global = every element size of the "
                                                    "mesh; local = only the refinement spheres and face sizes.",
                                                    enum=["global", "local"],
                                                    **{"x-labels": {"global": "Global (whole mesh)",
                                                                    "local": "Local (spheres, face sizes)"}}),
                                       "case": prop("string", cases[0] if cases else "", "Load case",
                                                  "Quantity von Mises: the load case whose largest stress is tracked "
                                                  "(an analysis with more than one case needs it).",
                                                  **_names(cases)),
                                       "mode": prop("integer", 1, "Mode", "Quantity frequency: the number of the elastic mode.",
                                                  minimum=1)},
                        "required": ["analysis"]},
        "hotspots": {"properties": {"analysis": an_prop, "case": any_case,
                                    "n": prop("integer", 5, "Number of spots", "How many local extremes are listed.",
                                            minimum=1, maximum=100),
                                    "radius": prop("number", 0.0, "Smallest distance", "Two spots are at least this far "
                                                 "apart. 0 = 5 % of the model size.", minimum=0.0, unit="mm"),
                                    "largest": prop("boolean", True, "Largest values",
                                                  "On: the largest values (maxima). Off: the smallest values (minima)."),
                                    "parts": prop("string", "", "Only parts", "Names of parts separated by commas: only "
                                                "their nodes are searched (empty = all parts)."),
                                    "exclude": prop("string", "", "Leave out near", "Selections separated by commas: their "
                                                  "faces and the band around them are left out (an interface or a support "
                                                  "with singular peaks)."),
                                    "exclude_distance": prop("number", 0.0, "Band width", "Width of the band left out around "
                                                           "the selections. 0 = the smallest distance.", minimum=0.0,
                                                           unit="mm")},
                     "required": ["analysis"]},
        "assess_bolts": {"properties": {"analysis": an_prop, "cases": cases_prop}, "required": ["analysis"]},
        "assess_welds": {"properties": {"analysis": an_prop, "cases": cases_prop}, "required": ["analysis"]},
        "steel_check": {"properties": {"analysis": an_prop, "cases": cases_prop,
                                       "gamma_M0": prop("number", 1.0, "Partial factor of the cross-section gamma_M0",
                                                      "Partial factor of the cross-section resistance (EN 1993-1-1, 6.1; national annex).",
                                                      minimum=0.5),
                                       "gamma_M1": prop("number", 1.0, "Partial factor of the buckling gamma_M1",
                                                      "Partial factor of the member resistance to buckling (EN 1993-1-1, 6.1; "
                                                      "national annex).",
                                                      minimum=0.5)},
                        "required": ["analysis"]},
        "plasticity_assessment": {"properties": {"analysis": an_prop,
                                                 "case": prop("string", "", "Load case", "The load case to evaluate (empty "
                                                            "= all cases).", **_names(["", *cases]),
                                                            **{"x-labels": {"": "(all)"}}),
                                                 "n": prop("integer", 5, "Number of peaks", "How many stress peaks are "
                                                         "evaluated per case.", minimum=1, maximum=50),
                                                 "strain_limit": prop("number", 0.0, "Allowed strain", "The allowed total "
                                                                    "strain (for example 0.05 = 5 %). 0 = no check.",
                                                                    minimum=0.0)},
                                  "required": ["analysis"]},
        "sine_assessment": {"properties": {"analysis": an_prop, "probe": probe_prop,
                                           "key": prop("string", "acc_g", "Quantity", "The response at the probe that is "
                                                     "evaluated.", enum=["acc_g", "u_mm", "von_mises_MPa"],
                                                     **{"x-labels": {"acc_g": "Acceleration [g]",
                                                                     "u_mm": "Displacement [mm]",
                                                                     "von_mises_MPa": "von Mises stress [MPa]"}}),
                                           "limit": prop("number", 20.0, "Limit", "The allowed response at the probe in the "
                                                       "unit of the quantity (for example the qualification level of the "
                                                       "unit). It gives the margin in dB and the notching.", minimum=0.0)},
                            "required": ["analysis", "probe"]},
        "en1990_combinations": {"properties": {"analysis": an_prop,
                                               "expression": prop("string", "6.10", "ULS expression", "6.10 = one "
                                                                "expression; 6.10ab = the less favourable of 6.10a and "
                                                                "6.10b.", enum=["6.10", "6.10ab"]),
                                               "gamma_G_sup": prop("number", 1.35, "Factor of the permanent actions gamma_G,sup",
                                                                 "Partial factor of the permanent actions, unfavourable.", minimum=0.0),
                                               "gamma_G_inf": prop("number", 1.0, "Factor of the favourable permanent actions gamma_G,inf",
                                                                 "Partial factor of the permanent actions, favourable.", minimum=0.0),
                                               "gamma_Q": prop("number", 1.5, "Factor of the variable actions gamma_Q",
                                                             "Partial factor of the variable actions.", minimum=0.0)},
                                "required": ["analysis"]},
        "add_combination": {"properties": {"analysis": an_prop,
                                           "name": prop("string", "ULS_1", "Name", "Name of the new combination (not the "
                                                      "name of a load case). The same name replaces a combination."),
                                           "factors_json": prop("string", factors_default, "Factors (JSON)",
                                                              'Load case and its factor, for example {"Dead": 1.35, '
                                                              '"Snow": 1.5}. The names must be load cases of the analysis.'),
                                           "kind": prop("string", "", "Kind", "What the combination checks. The envelope "
                                                      "can show one kind only.",
                                                      enum=["", "ULS", "ULS accidental", "SLS characteristic",
                                                            "SLS frequent", "SLS quasi-permanent"],
                                                      **{"x-labels": {"": "(user)"}})},
                            "required": ["analysis", "name", "factors_json"]},
        "remove_combination": {"properties": {"analysis": an_prop,
                                              "name": prop("string", "", "Combination", "The combination to remove "
                                                         "(empty = all combinations of the analysis).",
                                                         **_names(["", *combos]),
                                                         **{"x-labels": {"": "(all)"}})},
                               "required": ["analysis"]},
        "set_case_category": {"properties": {"analysis": an_prop, "case": case_prop,
                                             "category": prop("string", "permanent", "Action (EN 1990)", "permanent = G "
                                                            "(self weight, fixed parts); variable = Q (use, snow, wind, "
                                                            "temperature); accidental = A; empty = not in the generated "
                                                            "combinations.", enum=["permanent", "variable", "accidental", ""],
                                                            **{"x-labels": {"permanent": "Permanent (G)",
                                                                            "variable": "Variable (Q)",
                                                                            "accidental": "Accidental (A)",
                                                                            "": "(not combined)"}}),
                                             "psi_class": prop("string", "A", "Class (psi factors)", "Variable action: the "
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
                                             "exclusive": prop("string", "", "Exclusive group", "Variable cases with the "
                                                             "same group name never act together (for example the wind "
                                                             "directions). Empty = no group.")},
                              "required": ["analysis", "case", "category"]},
        "export_calculix": {"properties": {"analysis": an_prop,
                                           "path": prop("string", "calculix/model.inp", "File", "The CalculiX input file to write "
                                                      "(relative = the folder of the project).")},
                            "required": ["analysis", "path"]},
        "import_calculix": {"properties": {"analysis": an_prop,
                                           "path": prop("string", "calculix/model.frd", "File", "The CalculiX result file (.frd, the "
                                                      ".dat beside it). It replaces the result of the analysis."),
                                           "check_nodes": prop("boolean", True, "Check the nodes", "Compare the coordinates of the "
                                                             "file with the mesh of the analysis.")},
                            "required": ["analysis", "path"]},
        "envelope": {"properties": {"analysis": an_prop,
                                    "over": prop("string", "combinations", "Over", "Which cases the envelope covers.",
                                               enum=["combinations", "cases", "all"],
                                               **{"x-labels": {"combinations": "Combinations", "cases": "Load cases",
                                                               "all": "Cases and combinations"}}),
                                    "kind": prop("string", "", "Kind", "Only the combinations of this kind (empty = all).",
                                               enum=["", "ULS", "ULS accidental", "SLS characteristic", "SLS frequent",
                                                     "SLS quasi-permanent"], **{"x-labels": {"": "(all)"}}),
                                    "largest": prop("boolean", True, "Largest values",
                                                  "On: the largest value of each node. Off: the smallest value."),
                                    "top": prop("integer", 5, "Governing cases", "How many governing cases are listed.",
                                              minimum=1, maximum=50)},
                     "required": ["analysis"]},
        "path_results": {
            "properties": {
                "analysis": an_prop,
                "start": vector([0.0, 0.0, 0.0], "Start point", "Start of the path (x, y, z). Linearization: a point on "
                              "the surface of the wall."),
                "end": vector([100.0, 0.0, 0.0], "End point", "End of the path (x, y, z). Linearization: the point on the "
                            "opposite surface of the wall."),
                "points": prop("integer", 21, "Number of points", "Number of equally spaced points on the path (odd: Simpson rule).",
                             minimum=2, maximum=500),
                "case": any_case,
            },
            "required": ["analysis", "start", "end"],
        },
        "section_force": {
            "properties": {
                "analysis": an_prop,
                "point": vector([0.0, 0.0, 0.0], "Point of the cut", "A point of the cut plane. The moments are about it."),
                "normal": prop("array", [1.0, 0.0, 0.0], "Normal of the cut", "The normal of the cut plane. The result is "
                             "the force of the negative side on the positive (normal) side.", items={"type": "number"},
                             minItems=3, maxItems=3),
                "cases": cases_prop,
            },
            "required": ["analysis", "point", "normal"],
        },
        "refine_hot_spots": {
            "properties": {
                "analysis": an_prop,
                "count": prop("integer", 3, "Number of spheres", "How many stress peaks get a refinement sphere.",
                            minimum=1, maximum=50),
                "radius": prop("number", 0.0, "Sphere radius", "Radius of the spheres (0 = 2 x the global element size).",
                             minimum=0.0, unit="mm"),
                "size": prop("number", 0.0, "Element size in the sphere", "Element size in the spheres (0 = global "
                           "size / 4).", minimum=0.0, unit="mm"),
                "replace": prop("boolean", False, "Replace old spheres", "Remove the refinement spheres of the mesh "
                              "before."),
            },
            "required": ["analysis"],
        },
        "adapt_mesh": {
            "properties": {
                "analysis": an_prop,
                "target": prop("number", 0.05, "Target error", "Relative error (energy norm) to reach, for example "
                             "0.05 = 5 %.", minimum=0.001, maximum=0.9),
                "cycles": prop("integer", 4, "Cycles", "The largest number of refine and solve cycles.", minimum=1,
                             maximum=10),
                "spheres": prop("integer", 20, "Spheres per cycle", "Refinement spheres per cycle at the largest element "
                              "errors.", minimum=1, maximum=200),
                "factor": prop("number", 0.5, "Size factor", "New element size / old element size in a sphere.",
                             minimum=0.1, maximum=0.9),
            },
            "required": ["analysis"],
        },
        "parametric_study": {
            "properties": {
                "parameters_json": prop("string", '{"mesh.size": [8.0, 5.0]}', "Parameters (JSON)",
                                      'Path in the project and its values, for example {"mesh.size": [8, 5]} or '
                                      '{"materials[Steel].E": [200000, 210000]}. More paths make a grid of all '
                                      'combinations.'),
                "watch_json": prop("string", watch_default, "Watched results (JSON)",
                                 'List of "analysis:path in its summary", for example '
                                 '["Static:cases.Load.max_von_mises_MPa", "Static:cases.Load.max_displacement_mm"].'),
            },
            "required": ["parameters_json", "watch_json"],
        },
    }
    return specs.get(cmd, {"properties": {"analysis": an_prop}, "required": ["analysis"]})
