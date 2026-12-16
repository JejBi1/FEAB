"""The tool dialogs (feab/ui/tools_dialog.py) and their help (feab/ui/tool_help.py): every field has a title and a
description in English and Czech, every tool has a help text in both languages, the fields are parameters of the
commands, the user guide chapter 8 is made from the same texts."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from feab.app import Session  # noqa: E402
from feab.ui import i18n, tool_help  # noqa: E402
from feab.ui.tools_dialog import TOOL_TITLES, CommandRunnerDialog, _analysis_schema, _extract_rows  # noqa: E402

app = QApplication.instance() or QApplication([])
MENU_TOOLS = [c for _g, cmds in tool_help.GROUPS for c in cmds]
JSON_FIELDS = {"factors_json": "factors", "plies_json": "plies", "parameters_json": "parameters", "watch_json": "watch"}


def _schema(cmd):
    return _analysis_schema(cmd, ["Static"], "Static", ["Load", "Wind"], ["P1"], ["Part1"], None, ["C1"])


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


def test_rows_of_a_result():
    assert _extract_rows({"spots": [{"rank": 1}], "case": "A"}) == [{"rank": 1}]
    assert _extract_rows({"memory_budget_gb": 4.0}) == [{"item": "memory_budget_gb", "value": 4.0}]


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
