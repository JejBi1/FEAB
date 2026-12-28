"""The tool dialogs (feab/ui/tools_dialog.py) and their help (feab/ui/tool_help.py): every field has a title and a
description in English and Czech, every tool has a help text in both languages, the fields are parameters of the
commands, the user guide chapter 8 is made from the same texts."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication

from feab.app import Session
from feab.ui import i18n, tool_help
from feab.ui.tool_schemas import TOOL_TITLES, analysis_schema
from feab.ui.tools_dialog import CommandRunnerDialog, _extract_rows

app = QApplication.instance() or QApplication([])
MENU_TOOLS = [c for _g, cmds in tool_help.GROUPS for c in cmds]
JSON_FIELDS = {"factors_json": "factors", "plies_json": "plies", "parameters_json": "parameters", "watch_json": "watch"}


def _schema(cmd):
    return analysis_schema(cmd, ["Static"], "Static", ["Load", "Wind"], ["P1"], ["C1"])


def test_every_menu_tool_has_a_title_and_help_in_both_languages():
    assert set(MENU_TOOLS) <= set(TOOL_TITLES)
    for cmd in MENU_TOOLS:
        for lang in tool_help.LANGS:
            s, body = tool_help.HELP[cmd][lang]
            assert s.strip() and body.strip(), (cmd, lang)
            md = tool_help.help_markdown(cmd, lang)
            assert f"`{cmd}`" in md


@pytest.mark.parametrize("cmd", MENU_TOOLS)
def test_every_field_has_a_title_a_description_and_a_czech_text(cmd):
    cat = {**i18n.help_catalog("cs"), **i18n.CS}
    for name, spec in _schema(cmd)["properties"].items():
        assert spec.get("title") and spec.get("description"), (cmd, name)
        for text in (spec["title"], spec["description"], *(spec.get("x-labels") or {}).values()):
            assert text in cat, (cmd, name, text)


@pytest.mark.parametrize("cmd", MENU_TOOLS)
def test_the_fields_are_parameters_of_the_command(cmd):
    s = Session(in_process=True)
    meta = s.commands()
    s.close()
    if cmd not in meta:
        pytest.skip(f"{cmd} is not available")
    params = meta[cmd]["params"]
    for name in _schema(cmd)["properties"]:
        assert JSON_FIELDS.get(name, name) in params, (cmd, name)
    for name, spec in _schema(cmd)["properties"].items():
        dv = spec.get("default")
        if spec.get("enum") and name not in ("analysis", "case", "probe", "part"):
            assert dv in spec["enum"], (cmd, name)


def test_the_user_guide_chapter_is_up_to_date():
    """Chapter 8 of the guide is made from the help texts: run `python -m feab.ui.tool_help` after a change."""
    for lang in tool_help.LANGS:
        text = tool_help.guide_path(lang).read_text(encoding="utf-8").replace("\r\n", "\n")
        assert text == tool_help.guide_markdown(lang), f"run python -m feab.ui.tool_help ({lang})"


def test_czech_dialog_with_help_and_correct_defaults(tmp_path):
    i18n.install(app, "cs")
    try:
        s = Session(in_process=True)
        dlg = CommandRunnerDialog(s, "hotspots")
        assert not dlg.lbl_missing.isHidden() and not dlg.btn_run.isEnabled()   # no analysis: a clear message
        assert dlg.btn_help.text() == "Nápověda"
        assert dlg.form.rows["n"].label.text() == "Počet míst"
        assert "Horká místa" in dlg.help.toPlainText()
        dlg.close()
        s.close()
    finally:
        i18n.install(app, "en")
    sc = _schema("set_case_category")["properties"]
    assert sc["category"]["enum"][:3] == ["permanent", "variable", "accidental"]   # the values of the command
    watch = _schema("parametric_study")["properties"]["watch_json"]["default"]
    assert watch == '["Static:cases.Load.max_von_mises_MPa"]'


def test_the_study_offers_a_value_that_the_analysis_has():
    """The main value of the summary of every type of analysis; the name of a case with a dot is in brackets."""
    from feab.analyses import TYPES
    from feab.ui.summary_names import path_title
    from feab.ui.tool_schemas import WATCH, watched
    assert set(WATCH) - {"fatigue"} <= set(TYPES)                                       # fatigue is of a module
    assert watched("fatigue", "Life", "Block") == ["Life:cases.Block.min_safety"] and watched("modal", "Modes", "") == ["Modes:modes[0].frequency_Hz"]
    assert watched("static", "Static", "Tip 1.5 kN") == ["Static:cases[Tip 1.5 kN].max_von_mises_MPa"] and watched("static", "Static", "") == []
    assert watched("nonlinear_static", "NL", "Tip") == ["NL:cases.Step 1: Tip x1.max_von_mises_MPa"]
    for kind in {*TYPES, "fatigue"} - {"model_check"}:
        path, = watched(kind, "A", "Case")
        assert path_title(path) != path, kind


def test_rows_of_a_result():
    assert _extract_rows({"spots": [{"rank": 1}], "case": "A"}) == [{"rank": 1}]
    assert _extract_rows({"cases": {"A": [], "B": []}}) == [{"case": "A", "result": "nothing found"}, {"case": "B", "result": "nothing found"}]
    assert _extract_rows({"memory_budget_gb": 4.0}) == [{"item": "memory_budget_gb", "value": 4.0}]


def test_path_crack_and_convergence_have_rows_summary_and_plots():
    from feab import modules
    from feab.ui.plots import tool_plots
    from feab.ui.result_columns import cell_text, column_title, summary_rows

    end = {"membrane_plus_bending_von_mises": 7.0, "peak_von_mises": 3.0, "total_von_mises": 10.0}
    path = {"analysis": "A", "case": "L", "start": [0, 0, 0], "end": [1, 0, 0], "s_mm": [0.0, 1.0],
            "values": {"von Mises [MPa]": [10.0, 9.0], "S1 [MPa]": [8.0, 7.0], "Sxx [MPa]": [1.0, 2.0], "|U| [mm]": [0.1, 0.2], "T [degC]": [20.0, 30.0]},
            "linearization": {"thickness_mm": 1.0, "membrane_von_mises": 5.0, "start": end, "end": end}}
    rows = _extract_rows(path)
    assert [r["location"] for r in rows] == ["Start of the path", "End of the path"] and rows[0]["membrane_MPa"] == 5.0 and rows[0]["total_MPa"] == 10.0
    plots = tool_plots(path)                                                    # stresses and displacements never share an axis
    assert [d["title"] for d in plots] == ["Stress", "Stress components", "Displacement", "Temperature T [°C]"]
    assert plots[0]["ylabel"] == "Stress [MPa]" and len(plots[0]["series"]) == 2

    crack = {"analysis": "A", "K_mat": 100.0, "life_cycles": 1e6, "pass": True, "checks": [{"title": "x"}], "growth": {"x": [0, 1e6], "a": [2.0, 9.0], "c": [10.0, 20.0]}}
    life = ["life_cycles"] if "column.life_cycles" in modules.fields("en") else []      # the name is of the module feab-fracture
    assert [r["item"] for r in summary_rows(crack, {"K_mat": 100.0})] == [*life, "pass"]
    assert tool_plots(crack)[0]["series"]["Depth a"] == [2.0, 9.0]
    env = {"analysis": "A", "extreme": 5.0, "node": 3, "governing": "Wind", "governing_cases": [{"case": "Wind", "nodes": 4}]}
    assert [r["item"] for r in summary_rows(env, {})] == ["extreme", "node", "governing_case"]
    assert summary_rows({"memory_budget_gb": 4.0}, {}) == []                    # a flat result is in the table already

    study = {"quantity": "max_von_mises", "levels": [{"nodes": 10, "value": 1.0}, {"nodes": 20, "value": 1.5}], "extrapolated": 1.7}
    d = tool_plots(study)[0]
    assert d["x"] == [10, 20] and d["series"]["Extrapolated"] == [1.7, 1.7]
    assert tool_plots({"rows": [1]}) == [] and cell_text("category", "variable") == "Variable (Q)" and column_title("radius_mm") == "Radius [mm]"


def test_convergence_dialog_chooses_the_case_of_an_analysis_with_two_cases(tmp_path):
    """The cantilever has two load cases: the form offers them (the first is preset), so the run does not stop at
    'choose one with case'."""
    import json
    import shutil
    from pathlib import Path

    src = Path(__file__).resolve().parents[1] / "examples" / "cantilever.feab.json"
    dst = tmp_path / "cantilever.feab.json"
    shutil.copy(src, dst)
    d = json.loads(dst.read_text(encoding="utf-8"))
    d["mesh"] = {"size": 10.0}
    dst.write_text(json.dumps(d), encoding="utf-8")
    s = Session(workdir=tmp_path / "work", in_process=True)
    try:
        s.run("open", path=str(dst))
        name = s.project_data().analyses[0].name
        cases = [c.name for c in s.project_data().analysis(name).cases]
        assert len(cases) == 2
        s.run("solve", analysis=name)
        dlg = CommandRunnerDialog(s, "convergence", name)
        sc = dlg.form.values()
        assert sc["case"] == cases[0]
        dlg.form.set_values({"levels": 2, "case": cases[1]})
        out = dlg.run_command()
        assert out is not None, dlg.txt.toPlainText()
        assert len(out["levels"]) == 2
        assert out["extrapolated"] < 1.0           # the peak of the second case (gravity, ~0.46 MPa), not the tip force (~15)
        dlg.close()
    finally:
        s.close()
