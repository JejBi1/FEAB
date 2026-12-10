"""Make the gallery of examples (the start page of the window): project files built through the session commands, solved
once for the picture `<name>.png`, and `index.json` (title, text, tags in English and Czech).

    python examples/gallery/make_gallery.py            # all; or name the examples to make again

Every example is a short, realistic task that solves in seconds; `tests/test_gallery.py` opens and solves them all."""
from __future__ import annotations

import json
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))

from feab.app import Session  # noqa: E402

STEEL = {"name": "S235", "E": 210000.0, "nu": 0.3, "rho": 7.85e-9, "Re": 235.0, "Rm": 360.0}


def cantilever(s: Session) -> None:
    s.run("open", path=str(ROOT / "examples" / "cantilever.feab.json"))


def heated_plate(s: Session) -> None:
    s.run("open", path=str(ROOT / "examples" / "heated_plate.feab.json"))


def bracket(s: Session) -> None:
    """An L-bracket bolted at its base: static load at the arm and the natural frequencies."""
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 120, 60, 10], [0, 0, 10, 10, 60, 100]])
    s.run("set_mesh", size=5.0)
    s.run("add_material", **STEEL)
    s.run("add_selection", name="Base", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    s.run("add_selection", name="Top", plane={"point": [0, 0, 110], "normal": [0, 0, 1]})
    s.run("add_analysis", name="Static", type="static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Base")
    s.run("add_load", analysis="Static", case="Side load", kind="force", selection="Top", F=[2000.0, 0, 0])
    s.run("add_analysis", name="Modes", type="modal", modes=6)
    s.run("add_support", analysis="Modes", kind="fixed", selection="Base")


def portal_frame(s: Session) -> None:
    """A steel portal frame (HEA columns, IPE beam) under roof load and wind, EN 1993-1-1 member checks."""
    s.run("add_material", **STEEL)
    s.run("set_frame", nodes=[{"name": "A", "xyz": [0, 0, 0]}, {"name": "B", "xyz": [0, 0, 5000.0]},
                              {"name": "C", "xyz": [8000.0, 0, 5000.0]}, {"name": "D", "xyz": [8000.0, 0, 0]}],
          sections=[{"name": "Column", "material": "S235", "profile": "HEA 200"},
                    {"name": "Beam", "material": "S235", "profile": "IPE 300"}],
          members=[{"name": "c1", "start": "A", "end": "B", "section": "Column"},
                   {"name": "b", "start": "B", "end": "C", "section": "Beam"},
                   {"name": "c2", "start": "C", "end": "D", "section": "Column"}])
    s.run("add_analysis", name="Frame", type="frame_static")
    for n in ("A", "D"):
        s.run("add_support", analysis="Frame", kind="frame_support", node=n)
    s.run("add_load", analysis="Frame", case="Roof", kind="member_load", member="b", q=[0, 0, -15.0])
    s.run("add_load", analysis="Frame", case="Wind", kind="member_load", member="c1", q=[3.0, 0, 0])


def snap_through(s: Session) -> None:
    """A bar of a soft St. Venant-Kirchhoff material pressed past its limit point (arc length)."""
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 40]])
    s.run("set_mesh", size=5.0)
    s.run("add_material", name="Soft", E=1000.0, nu=0.0, rho=1e-9)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    s.run("add_analysis", name="Path", type="arc_length", max_displacement=30.0)
    s.run("add_support", analysis="Path", kind="displacement", selection="F5", uz=0.0)
    s.run("add_support", analysis="Path", kind="displacement", selection="F1", ux=0.0)
    s.run("add_support", analysis="Path", kind="displacement", selection="F3", uy=0.0)
    s.run("add_load", analysis="Path", case="P", kind="force", selection="F6", F=[0, 0, -20000.0])


def fatigue_beam(s: Session) -> None:
    """A cantilever under a fluctuating tip force: high-cycle fatigue from the static case and a load history."""
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 20, 200]])
    s.run("set_mesh", size=5.0)
    s.run("add_material", **STEEL, fatigue_SD=120.0, fatigue_ND=1e6, fatigue_k=5.0)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    s.run("add_selection", name="Tip", plane={"point": [0, 0, 200], "normal": [0, 0, 1]})
    s.run("add_analysis", name="Static", type="static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Root")
    s.run("add_load", analysis="Static", case="Tip force", kind="force", selection="Tip", F=[0, -1000.0, 0])
    s.run("add_analysis", name="Fatigue", type="fatigue", blocks=1e5)
    s.run("link_analysis", analysis="Fatigue", role="source", source="Static")
    s.run("add_load", analysis="Fatigue", case="Fluctuating", kind="load_history", load_case="Tip force",
          points=[[0, 0.2], [1, 1.0], [2, 0.2]])


EXAMPLES = {
    "cantilever": (cantilever, "Static", "Cantilever: stress and deflection", "Konzola: napětí a průhyb",
                   "A clamped steel bar under a tip force and its own weight: von Mises stress, reactions, equilibrium.",
                   "Vetknutý ocelový prut pod silou na konci a vlastní tíhou: von Misesovo napětí, reakce, rovnováha.",
                   ["static"]),
    "heated_plate": (heated_plate, "", "Heated plate: transient heat and thermal stress",
                     "Ohřívaná deska: nestacionární vedení tepla a teplotní napětí",
                     "An aluminium plate heated on one side: temperatures over time, then the stresses they cause.",
                     "Hliníková deska ohřívaná z jedné strany: teploty v čase a napětí, která vyvolají.", ["heat", "static"]),
    "bracket": (bracket, "Static", "L-bracket: static load and natural frequencies", "Úhelník: statika a vlastní frekvence",
                "A welded L-bracket fixed at its base: stress under a side load and the first six mode shapes.",
                "Svařovaný úhelník vetknutý v patce: napětí od boční síly a prvních šest vlastních tvarů.", ["static", "modal"]),
    "portal_frame": (portal_frame, "Frame", "Portal frame: EN 1993-1-1 member checks", "Rámová konstrukce: posudek prutů EN 1993-1-1",
                     "A steel portal frame with HEA columns and an IPE beam under roof load and wind; internal forces and "
                     "the member checks (Tools > Assessments > Steel).",
                     "Ocelový rám se sloupy HEA a příčlí IPE pod zatížením střechy a větrem; vnitřní síly a posudek prutů "
                     "(Nástroje > Posudky > Ocel).", ["frame", "steel"]),
    "snap_through": (snap_through, "Path", "Limit point: arc-length method", "Mezní bod: metoda délky oblouku",
                     "A bar of a soft material pressed past its limit load: the load path, the limit point and the falling "
                     "branch (Load path tab, play the states).",
                     "Prut z měkkého materiálu stlačený za mezní zatížení: zatěžovací dráha, mezní bod a sestupná větev "
                     "(záložka Zatěžovací dráha, přehrání stavů).", ["nonlinear"]),
    "fatigue_beam": (fatigue_beam, "Fatigue", "Fatigue of a cantilever", "Únava konzoly",
                     "A tip force fluctuating between 20 % and 100 %: rainflow counting, S-N curve, Miner damage and the "
                     "safety factor at every node.",
                     "Síla na konci kolísající mezi 20 % a 100 %: metoda rainflow, Wöhlerova křivka, poškození podle Minera "
                     "a bezpečnost v každém uzlu.", ["fatigue"]),
}


def picture(s: Session, analysis: str, path: Path) -> None:
    """The solved result coloured by its default field (a frame: its lines) from the iso view, 400 x 250 px, no legend."""
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication
    from feab.app.results_api import describe
    from feab.ui.scene import frame_lines, surface_triangles
    from feab.ui.viewer import VtkScene
    QApplication.instance() or QApplication([])
    sc = VtkScene()
    sc.set_theme("light")
    sc.set_legend(place="hidden")                               # a card picture: the model only
    p = s.project_data()
    res = s.results(analysis)
    a = p.analysis(analysis)
    mesh = s.cached_mesh(a.mesh)
    if mesh is not None and describe(res).kind != "none":
        sc.set_surface(surface_triangles(mesh))
        view = describe(res, mesh.n_nodes)
        sc.show_result(view, len(view.cases) - 1 if view.path else 0, "", -1, 1.0)     # a load path: its last state
    else:
        sc.set_frame(frame_lines(p.frame, res, 0, 1.0))
    sc.set_view("iso")
    sc.scale_actor.SetVisibility(False)
    sc.save_png(path, None, (400, 250))


def make(names: list[str]) -> None:
    index = json.loads((HERE / "index.json").read_text(encoding="utf-8")) if (HERE / "index.json").is_file() else []
    index = [e for e in index if e["name"] not in names]
    for name in names:
        build, shown, title, title_cs, text, text_cs, tags = EXAMPLES[name]
        work = Path(tempfile.mkdtemp(prefix="feab_gallery_"))
        s = Session(workdir=work, in_process=True)
        try:
            build(s)
            target = HERE / f"{name}.feab.json"
            s.run("save", path=str(target))
            if shown:
                s.run("solve", analysis=shown)
            else:
                for a in s.project_data().analyses:
                    s.run("solve", analysis=a.name)
                shown = s.project_data().analyses[-1].name
            picture(s, shown, HERE / f"{name}.png")
        finally:
            s.close()
            shutil.rmtree(work, ignore_errors=True)
        index.append({"name": name, "file": f"{name}.feab.json", "image": f"{name}.png", "analysis": shown, "title": title,
                      "title_cs": title_cs, "text": text, "text_cs": text_cs, "tags": tags})
        print("made", name)
    order = list(EXAMPLES)
    index.sort(key=lambda e: order.index(e["name"]) if e["name"] in order else len(order))
    (HERE / "index.json").write_text(json.dumps(index, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    make(sys.argv[1:] or list(EXAMPLES))
