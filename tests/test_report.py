"""The calculation report: content of the HTML in Czech and English, pictures, unsolved analyses, the modal and the thermal
examples, the PDF where Qt can write one."""
from __future__ import annotations

import os
import re
from pathlib import Path

import numpy as np
import pytest
pytestmark = pytest.mark.slow

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")      # a Qt application made here must not open windows on a screen

from feab.app import CommandError, Session
from feab.report import data, images, make_report

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def solved(tmp_path_factory):
    """The cantilever of the examples, solved (statics) and with a modal analysis; in process, a coarse mesh."""
    wd = tmp_path_factory.mktemp("rep")
    s = Session(workdir=wd / "work", in_process=True)
    s.run("open", path=str(ROOT / "examples" / "cantilever.feab.json"))
    s.run("set_mesh", size=10.0)
    s.run("solve", analysis="Static")
    s.run("add_analysis", name="Modes", type="modal", modes=3)
    s.run("solve", analysis="Modes")
    s.out = wd
    yield s
    s.close()


def text(path) -> str:
    return Path(path).read_text(encoding="utf-8")


def test_czech_report_has_every_section_and_embedded_pictures(solved):
    out = solved.run("report", analysis="Static", path=str(solved.out / "cs.html"))
    assert out["analyses"] == ["Static"] and out["pdf"] == "" and out["problems"] == []
    h = text(out["html"])
    assert h.startswith("<!doctype html>") and 'lang="cs"' in h and "Zpráva o výpočtu FEAB" in h
    for label in ("Geometrie", "Díly", "Materiály", "Výběry", "Nastavení sítě", "Statistika sítě", "Zadání: Static", "Podpory",
                  "Zatížení", "Extrémní hodnoty podle stavů", "Reakce a rovnováha", "v rovnováze", "Bezpečnosti",
                  "Varování a poznámky", "Reprodukovatelnost", "SHA-256 projektu", "numpy"):
        assert label in h, label
    rep = solved.run("reproducibility")
    assert rep["project_sha256"] in h and len(rep["project_sha256"]) == 64 and rep["packages"]["numpy"] in h
    assert 'src="http' not in h and 'href="http' not in h                          # self-contained
    assert len(re.findall(r'src="data:image/png;base64,', h)) == out["images"] >= 5
    s = solved.run("summary", analysis="Static")["cases"]["Tip force"]
    assert data.fmt(s["max_displacement_mm"]) in h and data.fmt(s["max_von_mises_MPa"]) in h
    assert "S235" in h and "Root" in h and "Tip force" in h and "Gravity" in h
    assert data.fmt(235.0 / s["max_von_mises_MPa"]) in h                           # safety against Re = 235 MPa


def test_the_names_in_the_report_are_those_of_the_window(solved):
    """No code of a kind, of a setting or of a value in the tables, in either language; the language of the window stays."""
    from feab.ui import i18n
    before = i18n.language()
    for lang, names in (("cs", ("Vetknutí", "Největší posuv [mm]", "Velikost prvku", "Tolerance rovnováhy", "rovina n=", "Volné stupně volnosti")),
                        ("en", ("Fixed support", "Largest displacement [mm]", "Element size", "Equilibrium tolerance", "plane n=", "Free degrees of freedom"))):
        h = text(solved.run("report", analysis="Static", path=str(solved.out / f"names_{lang}.html"), lang=lang, images=False)["html"])
        for name in names:
            assert name in h, (lang, name)
        for code in ("equilibrium_tol", "max displacement", "curvature_elements", ">fixed<", ">size<"):
            assert code not in h, (lang, code)
    assert i18n.language() == before


def test_english_report_and_the_choice_of_pictures(solved):
    all_ = solved.run("report", analysis="Static", path=str(solved.out / "en.html"), lang="en")
    assert 'lang="en"' in text(all_["html"]) and "FEAB calculation report" in text(all_["html"])
    few = solved.run("report", analysis="Static", path=str(solved.out / "few.html"), lang="en", fields=["von Mises"],
                     cases=["Gravity"])
    assert 0 < few["images"] < all_["images"]
    h = text(few["html"])
    assert "von Mises stress [MPa], case Gravity" in h and "case Tip force" not in h.split("Results: Static")[1]
    none = solved.run("report", analysis="Static", path=str(solved.out / "none.html"), images=False)
    assert none["images"] == 0 and "data:image" not in text(none["html"])


def test_unsolved_analysis_is_reported_by_its_setup_only(solved, tmp_path):
    solved.run("add_analysis", name="Later", type="static")
    solved.run("add_support", analysis="Later", kind="fixed", selection="Root")
    solved.run("add_load", analysis="Later", case="P", kind="force", selection="Tip", F=[0, 10, 0])
    out = solved.run("report", analysis="Later", path=str(tmp_path / "later.html"), lang="en")
    h = text(out["html"])
    assert "This analysis is not solved" in h and "Extreme values per case" not in h
    assert "Supports" in h and "Fixed support" in h and "Force" in h
    solved.project.analyses = [a for a in solved.project.analyses if a.name != "Later"]


def test_modes_and_all_solved_analyses(solved):
    out = solved.run("report", path=str(solved.out / "all.html"), lang="en")           # "" = every solved analysis
    assert out["analyses"] == ["Static", "Modes"]
    h = text(out["html"])
    assert "Natural frequencies" in h and "rigid body" in h
    f1 = next(m["frequency_Hz"] for m in solved.run("summary", analysis="Modes")["modes"] if not m["rigid"])
    assert data.fmt(f1) in h


def test_thermal_chain_of_the_heated_plate(tmp_path):
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("open", path=str(ROOT / "examples" / "heated_plate.feab.json"))
    s.run("set_mesh", size=10.0)
    s.run("solve", analysis="Thermal stress")                                          # solves the heat analysis first
    out = s.run("report", path=str(tmp_path / "heat.html"), lang="cs")
    assert out["analyses"] == ["Warm-up", "Thermal stress"] and out["problems"] == []
    h = text(out["html"])
    assert "Hot end" in h and "Heater" in h and "Nejvyšší teplota [°C]" in h and "max T" not in h
    assert "Teplota z tepelné analýzy" in h                                                    # the link to the heat analysis in the loads
    s.close()


def test_errors_of_the_command(solved, tmp_path):
    with pytest.raises(CommandError, match="unknown analysis"):
        solved.run("report", analysis="Nope", path=str(tmp_path / "x.html"))
    with pytest.raises(CommandError, match="unknown language"):
        solved.run("report", analysis="Static", path=str(tmp_path / "x.html"), lang="de")
    empty = Session(in_process=True, workdir=tmp_path / "e")
    with pytest.raises(CommandError, match="no solved analysis"):
        empty.run("report", path=str(tmp_path / "y.html"))
    empty.close()


def test_default_path_is_next_to_the_project(solved, tmp_path):
    keep = solved.path
    solved.path = tmp_path / "proj.feab.json"
    out = solved.run("report", analysis="Static", images=False)
    solved.path = keep
    assert Path(out["html"]) == tmp_path / "proj_report.html" and Path(out["html"]).is_file()


def test_the_check_of_the_setup_is_in_the_report(solved, tmp_path):
    solved.run("add_selection", name="Spare", faces=[3])
    out = solved.run("report", analysis="Static", path=str(tmp_path / "chk.html"), lang="en", images=False)
    solved.project.selections = [s for s in solved.project.selections if s.name != "Spare"]      # (it makes the results stale)
    assert "Spare" in text(out["html"]) and "not used" in text(out["html"])


def test_value_formats():
    assert data.fmt(79999.99999999997) == "80000" and data.fmt(210000.0) == "210000" and data.fmt(0.0954321) == "0.09543"
    assert data.fmt(1.5e-9) == "1.500e-09" and data.fmt(None) == "-" and data.fmt([1.0, 2.5]) == "(1; 2.5)"
    assert data.pretty_key("max_von_mises_MPa") == "max von Mises [MPa]" and data.pretty_key("heat_W_m2") == "heat [W/m2]"
    assert data.pretty_key("time_s") == "time [s]" and data.pretty_key("balance") == "balance"
    assert data.fmt(float("inf")) == "∞" and data.fmt(float("nan")) == "-"


def test_a_frame_has_tables_of_its_reactions_and_of_its_members(tmp_path):
    """No dict in a cell: a row per support and per member (the most stressed ones), the buckling without the columns of a modal analysis."""
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("open", path=str(ROOT / "examples" / "gallery" / "portal_frame.feab.json"))
    name = s.project.analyses[0].name
    s.run("solve", analysis=name)
    h = text(s.run("report", analysis=name, path=str(tmp_path / "f.html"), lang="cs", images=False)["html"])
    res = s.results(name)
    member = max(res.diagrams[0], key=lambda m: float(np.abs(res.diagrams[0][m]["sigma"]).max()))
    assert "Vnitřní síly prutů" in h and "My [N mm]" in h and member in h and data.fmt(float(np.abs(res.diagrams[0][member]["sigma"]).max())) in h
    for code in ("s_mm", "value:", "node_residual", "Poměrný rozdíl reakcí", "members"):
        assert code not in h, code
    s.close()


def test_the_values_of_every_kind_of_a_result_have_names():
    """The tables of a response to a vibration, of a fatigue and of a buckling: names, one row per quantity, no number of a node."""
    from feab.ui import i18n
    def tables(summary, ov):
        with i18n.speaking("cs"):
            doc = data.Doc("cs")
            data._result_tables(doc, summary, ov)
        return [b for b in doc.blocks if b["t"] == "table"], doc.blocks
    (t,), _ = tables({"cases": {"Sinus": {"acc_g": {"max": 2.5, "at_node": 7}, "max_acc_g": {"peak": 2.5, "at_Hz": 80.0}}}}, {})
    assert t["head"] == ["Stav", "Veličina", "Maximum", "Při frekvenci [Hz]"]
    assert t["rows"] == [["Sinus", "Zrychlení [g]", "2.5", "-"], ["Sinus", "Největší zrychlení [g]", "2.5", "80"]]
    (t,), blocks = tables({"kind": "history", "cases": {"Provoz": {"max_damage": 0.0, "at_node": 3, "min_life_blocks": float("inf"), "min_safety": 1.28,
                                                                  "at_node_safety": 5, "worst_nodes": []}}}, {})
    assert t["head"][1:] == ["Největší poškození za blok", "Nejkratší životnost [bloky]", "Nejmenší součinitel bezpečnosti"]
    assert t["rows"] == [["Provoz", "0", "∞", "1.28"]] and len(blocks) == 1
    (t,), blocks = tables({"base_case": "Tlak"}, {"modes": [{"mode": 1, "load_factor": 7.8}]})
    assert t["head"] == ["Tvar", "Součinitel zatížení [-]"] and blocks[-1]["rows"] == [("Zatěžovací stav", "Tlak")]


def test_pdf_where_qt_can_write_one(solved, tmp_path):
    pytest.importorskip("PySide6.QtWidgets")
    from PySide6.QtWidgets import QApplication            # not a bare QGuiApplication: the window tests that follow need widgets
    app = QApplication.instance() or QApplication(["feab"])                            # noqa: F841
    out = solved.run("report", analysis="Static", path=str(tmp_path / "r.html"), lang="cs", pdf=True)
    assert out["pdf"].endswith("r.pdf") and Path(out["pdf"]).read_bytes()[:5] == b"%PDF-" and out["problems"] == []
    assert Path(out["pdf"]).stat().st_size > 20_000


def test_without_3d_rendering_the_report_still_comes(solved, tmp_path, monkeypatch):
    monkeypatch.setattr(images, "_scene_cls", None)
    monkeypatch.setattr(images, "_why", "no OpenGL here")
    out = make_report(solved, ["Static"], tmp_path / "nopic.html", lang="en")
    assert out["images"] == 0 and any("Pictures are not available" in p for p in out["problems"])
    assert "Reactions and equilibrium" in text(out["html"])


def test_report_shows_the_numbers_of_result_overview(solved, tmp_path):
    """Safety factors, reactions and the equilibrium verdict of the report are the rows of `result_overview` (one implementation
    for the result panel, the MCP tool and the report)."""
    ov = solved.run("result_overview", analysis="Static")
    h = text(solved.run("report", analysis="Static", path=str(tmp_path / "ov.html"), lang="en", images=False)["html"])
    for r in ov["safety"]:
        assert data.fmt(r["max_von_mises_MPa"]) in h and data.fmt(r["safety_Re"]) in h and data.fmt(r["safety_Rm"]) in h
    for r in ov["reactions"]:
        assert all(data.fmt(v) in h for v in r["values"])
    for b in ov["balance"]:
        assert data.fmt(b["imbalance"]) in h and b["ok"] is True
    assert "equilibrium" in h.lower()
    modes = text(solved.run("report", analysis="Modes", path=str(tmp_path / "modes.html"), lang="en", images=False)["html"])
    for m in solved.run("result_overview", analysis="Modes")["modes"]:
        assert data.fmt(m["frequency_Hz"]) in modes


def test_word_document(solved):
    """The .docx: a valid Office Open XML package (well-formed parts, the relationships of every picture), the headings
    numbered as in the HTML, the tables and the texts of the report."""
    import zipfile
    import xml.etree.ElementTree as ET
    out = solved.run("report", analysis="Static", path=str(solved.out / "word.html"), docx=True, fields=["von Mises"])
    assert out["docx"].endswith(".docx")
    with zipfile.ZipFile(out["docx"]) as z:
        names = set(z.namelist())
        assert {"[Content_Types].xml", "_rels/.rels", "word/document.xml", "word/styles.xml", "word/_rels/document.xml.rels"} <= names
        for n in names - {f for f in names if f.endswith(".png")}:
            ET.fromstring(z.read(n))                                   # well-formed
        doc = z.read("word/document.xml").decode("utf-8")
        rels = z.read("word/_rels/document.xml.rels").decode("utf-8")
        pngs = [n for n in names if n.startswith("word/media/")]
    assert len(pngs) == out["images"] > 0 and all(f'Target="media/image{i + 1}.png"' in rels for i in range(len(pngs)))
    assert doc.count("<w:drawing>") == len(pngs) and 'w:val="Heading1"' in doc and "<w:tbl>" in doc
    for label in ("Zpráva o výpočtu FEAB", "1  ", "Reakce a rovnováha", "S235", "Reprodukovatelnost"):
        assert label in doc, label


def test_the_report_of_a_shell_has_its_reactions_and_unknowns(tmp_path):
    """Six unknowns per node and the reactions with moments; an equilibrium nobody checked is not called balanced or not."""
    from tests.test_shell_beams import session
    s = session(tmp_path, "occ.addRectangle(0, 0, 0, 40, 10)", 5.0, 1.0)
    s.run("add_analysis", name="A", type="shell_static")
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_load", analysis="A", case="G", kind="shell_acceleration")
    s.run("solve", analysis="A")
    h = text(s.run("report", analysis="A", path=str(tmp_path / "r.html"), lang="en", images=False)["html"])
    r = s.results("A").reactions["G"]["Root"]
    assert "My [N mm]" in h and data.fmt(r[2]) in h and data.fmt(r[4]) in h and "balanced" in h
    n = s.mesh_object().n_nodes
    assert f"{6 * n}" in h and f">{3 * n}<" not in h
    s.results("A").equilibrium = {"G": None}
    h = text(s.run("report", analysis="A", path=str(tmp_path / "r2.html"), lang="en", images=False)["html"])
    assert "not checked" in h and "NOT balanced" not in h
    s.close()
