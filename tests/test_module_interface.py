"""The interface of the optional modules (`feab.modules`): what a module may import, that the core names no module, what a module
brings to every program, and what happens with a project when the module is missing. A module `feab-demo` is made here in a
temporary folder with its own entry point, so these tests need no installed module; the last ones check the installed modules."""
from __future__ import annotations

import ast
import importlib
import importlib.util
import json
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

from feab import modules
from feab.app.session import NODAL_RESULTS

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
ROOT = Path(__file__).resolve().parents[1]
CORE = ("feab", "feab_plugins")

# The names of FEAB that a module may import. A change of one of them can break a module, so a new name is a decision: add it
# here, not only in the module. `feab.modules` is free.
ALLOWED = {
    "feab.analyses": "harmonic random_vibration",
    "feab.analyses.harmonic": "base_load_vector max_over_phase_norm",
    "feab.analyses.model_check": "mass_properties",
    "feab.analyses.random_vibration": "trapezoid_weights",
    "feab.analyses.shell_static": "offset_moments",
    "feab.analytic": "bolt_en1993 fasteners",
    "feab.analytic.checks": "NeedsFields Row check_item governing",
    "feab.analytic.registry": "add_texts calculator",
    "feab.app.evaluate": "path_results",
    "feab.app.results_api": "PartNodes STRESS_3D case_index node_temperatures view_and_mesh",
    "feab.app.session": "CommandError STATIC_RESULTS Session command on_snapshot",
    "feab.backends": "EXE NO_WINDOW cluster_mac elastic_constants elastic_modes find_tool groups is_isotropic reaction_scale",
    "feab.backends.calculix": "constraints deck",
    "feab.backends.calculix.check": "CcxModal compare_modal compare_static prepare",
    "feab.backends.calculix.deck": "DeckError REAL fmt lines text",
    "feab.backends.calculix.shell": "groups",
    "feab.discrete": "Context DiscreteModel SIGMA_SB W W_M2 resolve_selection",
    "feab.kernel": "integrate solar temperature",
    "feab.kernel.blocks": "BlockError BlockSet eigen_modes",
    "feab.kernel.constraints": "Constraints",
    "feab.kernel.elements": "TET_DN4 TET_EDGES TET_N4 TET_W4 TRI_DN6 TRI_N6 TRI_W6 iso_C",
    "feab.kernel.recovery": "von_mises",
    "feab.kernel.temperature": "property_at result_temperatures",
    "feab.mesh.split": "model_mesh",
    "feab.mesh.transfer": "Locator",
    "feab.model.frame": "END_FORCES",
    "feab.model.schema": "Feature SchemaError Vec3 dump feature field",
    "feab.model.units": "G",
    "feab.post": "FatigueResults StaticResults reactions_and_balance support_reactions",
    "feab.post.bolt_assessment": "BoltAssessmentError assess",
    "feab.post.path": "VOIGT",
    "feab.post.section": "cut resultant section_forces",
    "feab.post.sine": "loglog",
    "feab.ui.calc_draw": "DUR NSS Pen Pt annulus arc_arrow arrow arrow_head axes circle circle_path dim_h dim_v dim_v_out double_arrow "
        "env fmt ground_line grow hatch_rect line move path pin_support points polygon ramp rect roller_support "
        "scale_from smooth spaced spring_path text turn wall_line",
    "feab_plugins.common": "Curve curve_json",
    "feab_plugins.thermal": "SIDES_HELP absorbing_faces check_sides",
}


def _module_files():
    for f in sorted((ROOT / "modules").glob("*/feab_*/**/*.py")):
        yield f, f.relative_to(ROOT).parts[2]


def _imports(path: Path):
    """(module, name) of every import, also the lazy ones; name '' = `import module`."""
    for n in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(n, ast.ImportFrom) and n.level == 0 and n.module:
            yield from ((n.module, a.name) for a in n.names)
        elif isinstance(n, ast.Import):
            yield from ((a.name, "") for a in n.names)


def test_modules_import_only_the_listed_names():
    bad = []
    for f, own in _module_files():
        for mod, name in _imports(f):
            top = mod.partition(".")[0]
            where = f"{f.relative_to(ROOT)}: {mod} {name}"
            if top in CORE and mod != "feab.modules" and name not in ALLOWED.get(mod, "").split():
                bad.append(where + " (not in ALLOWED)")
            elif top.startswith("feab_") and top not in (*CORE, own):
                bad.append(where + " (another optional module)")
            elif mod.startswith("feab.app") and f.name != "commands.py":
                bad.append(where + " (the application belongs to commands.py)")
    assert not bad, "\n".join(bad)


def test_the_listed_names_exist():
    for mod, names in ALLOWED.items():
        m = importlib.import_module(mod)
        for name in names.split():
            assert hasattr(m, name) or importlib.util.find_spec(f"{mod}.{name}"), f"{mod}.{name}"


def test_the_core_names_no_module():
    """No package of a module is named in the core (the docs of `feab.modules` show an example), no command or analysis type of
    a module in the application and what is above it."""
    words = {p.name for p in (ROOT / "modules").iterdir() if p.is_dir()}
    words |= {w.replace("-", "_") for w in words}
    parts = {w for m in modules.active() for w in (*modules.tools_of(m), *m.analyses)} - set(NODAL_RESULTS)       # a kind of result: core
    bad = []
    for f in (f for top in CORE for f in (ROOT / top).rglob("*")):
        if f.suffix not in (".py", ".json") or f == ROOT / "feab" / "modules.py" or "__pycache__" in f.parts:
            continue
        text, upper = f.read_text(encoding="utf-8"), f.relative_to(ROOT).parts[1] in ("app", "mcp", "ui", "report")
        consts = {str(n.value) for n in ast.walk(ast.parse(text)) if isinstance(n, ast.Constant)} if f.suffix == ".py" else set()
        bad += [f"{f.relative_to(ROOT)}: {w}" for w in sorted({w for w in words if w in text} | (parts & consts if upper else set()))]
    assert not bad, "\n".join(bad)


# ------------------------------------------------------------------------------------------------ a module of its own

DEMO = {
    "feab_demo/__init__.py": """
        from feab.modules import Module
        MODULE = Module(name="feab-demo", title="Demonstration", commands=("feab_demo.commands",), features=("feab_demo.load",),
                        analyses={"demo_static": "feab_demo.analysis"}, calculators=("feab_demo.calc",), window="feab_demo.window")
        """,
    "feab_demo/commands.py": """
        from feab.app.session import Session, command
        @command
        def demo_command(self: Session, analysis: str) -> dict:
            "Name of the analysis."
            return {"analysis": analysis}
        """,
    "feab_demo/load.py": """
        from feab.model.schema import Feature, feature, field
        from feab.kernel import integrate
        @feature("demo_pressure", "load", "Demo pressure")
        class DemoPressure(Feature):
            ON_FACES = True
            selection: str = field(help="Selection of faces")
            value: float = field(unit="MPa", help="Pressure")
            def discretize(self, ctx):
                ctx.add_load(integrate.pressure(ctx.mesh.nodes, ctx.faces(self.selection), self.value))
        """,
    "feab_demo/analysis.py": """
        from feab.analyses import static
        globals().update({k: v for k, v in vars(static).items() if not k.startswith("__")})
        GROUP = ("demo", "Demo analyses")
        """,
    "feab_demo/calc.py": """
        from feab.analytic.registry import calculator
        from feab.model.schema import field
        @calculator("demo_sum", "Demo sum")
        class DemoSum:
            "Sum of two numbers."
            a: float = field(1.0, help="First")
            b: float = field(2.0, help="Second")
            def run(self):
                return {"results": {"sum": self.a + self.b}, "units": {"sum": "-"}, "method": ["a + b"], "validity": {}}
        """,
    "feab_demo/window.py": """
        from feab.modules import Tool
        TOOLS = (Tool("demo_command", "Demo tool...", "Assessments",
                      lambda c: {"properties": {"analysis": c.analysis}, "required": ["analysis"]}, ribbon=("Demo", "margin"),
                      help={"en": ("What the demo does.", "Text."), "cs": ("Co ukázka dělá.", "Text.")}, long=True),)
        STYLES = {"demo_pressure": ("Demo pressure", (0.1, 0.2, 0.3))}
        CATALOGS = {"cs": {"Demo tool...": "Ukázka...", "Demo analyses": "Ukázkové analýzy"}}
        ENUMS = {"cs": {"demo_static": "Ukázková statika"}}
        """,
    "feab_demo-1.0.dist-info/METADATA": "Metadata-Version: 2.1\nName: feab-demo\nVersion: 1.0\n",
    "feab_demo-1.0.dist-info/entry_points.txt": "[feab.modules]\ndemo = feab_demo:MODULE\n",
}
HELD = [{"kind": "fixed", "selection": "Root"}]
FORCE = [{"name": "C", "loads": [{"kind": "force", "selection": "Tip", "F": [0, 0, -800.0]}]}]
PRESSURE = [{"name": "C", "loads": [{"kind": "demo_pressure", "selection": "Tip", "value": 2.0}]}]         # 800 N on 20 x 20 mm
PROJECT = {
    "geometry": {"kind": "boxes", "boxes": [[0, 0, 0, 20, 20, 60]]}, "mesh": {"size": 10.0}, "default_material": "S",
    "materials": [{"name": "S", "E": 210000, "nu": 0.3, "rho": 7.85e-9, "Re": 235, "Rm": 360}],
    "selections": [{"name": "Root", "plane": {"point": [0, 0, 0], "normal": [0, 0, 1]}},
                   {"name": "Tip", "plane": {"point": [0, 0, 60], "normal": [0, 0, 1]}}],
    "analyses": [{"name": "Load", "type": "static", "supports": HELD, "cases": PRESSURE},
                 {"name": "Type", "type": "demo_static", "supports": HELD, "cases": FORCE},
                 {"name": "Plain", "type": "static", "supports": HELD, "cases": FORCE}]}
START = """
import json, sys
from pathlib import Path
import pytest
from feab import modules
from feab.app import Session
from feab.app.session import CommandError
folder = Path(sys.argv[1])
s = Session(workdir=folder / "work")

def errors(a):
    return [r for r in s.run("check_setup", analysis=a) if r["level"] == "error"]

def solve(a):
    s.run("solve", analysis=a)
    return s.run("summary", analysis=a)["cases"]["C"]

def keys():
    return {a: s._result_key(s.project.analysis(a)) for a in ("Load", "Type", "Plain")}

"""


@pytest.fixture
def demo(tmp_path):
    for name, text in DEMO.items():
        p = tmp_path / "site" / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(textwrap.dedent(text).lstrip(), encoding="utf-8")
    (tmp_path / "p.feab.json").write_text(json.dumps(PROJECT), encoding="utf-8")
    return tmp_path


def _python(code: str, off: str, path: list[Path], *args: str) -> None:
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(map(str, path)), "QT_QPA_PLATFORM": "offscreen", "PYTHONUTF8": "1",
           modules.DISABLED_ENV: off}
    r = subprocess.run([sys.executable, "-c", code, *args], capture_output=True, text=True, encoding="utf-8", env=env, cwd=ROOT)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-4000:]


def run(demo: Path, code: str, with_demo: bool = True) -> None:
    """Run code in a new process; the demo module is installed there, the other modules are switched off."""
    off = [m.name for m in modules.installed()] + ([] if with_demo else ["feab-demo"])
    _python(START + textwrap.dedent(code), ",".join(off), [demo / "site", ROOT], str(demo))


def test_a_module_brings_its_parts_and_its_absence_keeps_the_project(demo):
    """With the module: command, load, analysis type and calculator work in the session and in the compute worker. Without it:
    the same file opens, is saved back unchanged, says what is missing, and only the plain analysis is solved."""
    run(demo, """
        assert "demo_command" in s.commands() and "demo_sum" in s.run("calculator_kinds") and "demo_pressure" in s.run("feature_kinds")
        assert s.run("calculate", kind="demo_sum", a=3)["results"]["sum"] == 5
        s.run("open", path=str(folder / "p.feab.json"))
        assert "demo_static" in s.run("analysis_types")["types"]
        assert not errors("Load") and not errors("Type")
        want = solve("Plain")["max_von_mises_MPa"]
        assert want > 1 and solve("Load")["max_von_mises_MPa"] == pytest.approx(want, rel=1e-6)
        assert solve("Type")["max_von_mises_MPa"] == pytest.approx(want, rel=1e-9)
        s.run("save", path=str(folder / "saved.feab.json"))
        d = json.loads((folder / "saved.feab.json").read_text(encoding="utf-8"))
        assert d["modules"] == {"demo_pressure": "feab-demo", "demo_static": "feab-demo"}
        (folder / "keys.json").write_text(json.dumps(keys()))
        s.close()
        """)
    run(demo, """
        assert "demo_command" not in s.commands() and "demo_sum" not in s.run("calculator_kinds")
        text = json.dumps(s.run("open", path=str(folder / "saved.feab.json")))
        assert "demo_pressure" in text and "feab-demo" in text and "switched off" in text, text
        s.run("save", path=str(folder / "again.feab.json"))
        assert (folder / "again.feab.json").read_text(encoding="utf-8") == (folder / "saved.feab.json").read_text(encoding="utf-8")
        for a, word in (("Load", "demo_pressure"), ("Type", "demo_static")):
            assert any(word in json.dumps(r) and "feab-demo" in json.dumps(r) for r in errors(a)), errors(a)
            with pytest.raises(CommandError, match=word):
                s.run("solve", analysis=a)
        solve("Plain")
        assert keys()["Plain"] == json.loads((folder / "keys.json").read_text())["Plain"]        # no module had a hand in it
        with pytest.raises(CommandError, match="cannot rewrite.*inactive"):
            s.run("rename", kind="selection", name="Tip", new_name="End")
        with pytest.raises(CommandError, match="inactive"):
            s.run("remove_selection", name="Tip")
        s.run("remove_feature", analysis="Load", domain="load", index=0, in_case="C")
        s.run("rename", kind="selection", name="Tip", new_name="End")
        s.close()
        """, with_demo=False)


def test_a_changed_module_makes_only_its_results_old(demo):
    code = """
        s.run("open", path=str(folder / "p.feab.json"))
        old, k = folder / "k1.json", keys()
        if old.is_file():
            o = json.loads(old.read_text())
            assert k["Plain"] == o["Plain"] and k["Load"] != o["Load"] and k["Type"] != o["Type"]
        else:
            old.write_text(json.dumps(k))
        s.close()
        """
    run(demo, code)
    f = demo / "site" / "feab_demo" / "load.py"
    f.write_text(f.read_text(encoding="utf-8") + "# changed\n", encoding="utf-8")
    run(demo, code)


@pytest.mark.parametrize("there", [True, False])
def test_the_window_shows_the_tools_of_a_module_and_hides_them_without_it(demo, there):
    run(demo, f"there = {there}" + textwrap.dedent("""
        from PySide6.QtWidgets import QApplication
        from feab.ui import i18n, tool_help
        app = QApplication([])
        i18n.install(app, "cs")
        from feab.ui.window import MainWindow
        from PySide6.QtCore import QSettings
        w = MainWindow(s, settings=QSettings(str(folder / "settings.ini"), QSettings.Format.IniFormat))
        s.run("open", path=str(folder / "p.feab.json"))
        w.tree.refresh()
        app.processEvents()
        texts = [a.text() for m in w.menuBar().actions() if m.menu() for g in m.menu().actions() if g.menu() for a in g.menu().actions()]
        assert ("Ukázka..." in texts) == there, texts
        w._populate_rail("results")
        assert ("demo_command" in w.ribbon.buttons) == there
        assert ("demo_command" in [c for _, cmds in tool_help.groups() for c in cmds]) == there
        w.maybe_save = lambda: True                                       # no question at the end
        w.close()
        s.close()
        """), with_demo=there)


class _Entry:
    name, value = "x", "feab_x:MODULE"

    def __init__(self, obj):
        self.obj = obj

    def load(self):
        if isinstance(self.obj, Exception):
            raise self.obj
        return self.obj


@pytest.mark.parametrize("obj, why", [(ImportError("no numpy"), "no numpy"), (object(), "install it again"),
                                      (modules.Module("feab-x", "X", api=99), "interface 99"), (modules.Module("feab-y", "Y"), "feab_y")])
def test_a_broken_or_foreign_module_is_left_out(monkeypatch, obj, why):
    monkeypatch.setattr(modules, "entry_points", lambda group: [_Entry(obj)])
    with pytest.warns(UserWarning, match=why):
        assert modules.installed.__wrapped__() == ()


def test_the_choice_of_the_modules_is_saved_by_the_dialog(monkeypatch, tmp_path):
    from PySide6.QtWidgets import QApplication

    from feab.ui.modules_dialog import ModulesDialog
    app = QApplication.instance() or QApplication([])
    file = tmp_path / "FEAB" / "modules.json"
    monkeypatch.delenv(modules.DISABLED_ENV, raising=False)
    monkeypatch.setattr(modules, "_settings_file", lambda: file)
    monkeypatch.setattr(modules, "installed", lambda: (modules.Module("feab-a", "A"), modules.Module("feab-b", "B")))
    modules.set_disabled(["feab-gone"])
    dlg = ModulesDialog()
    assert all(b.isChecked() and b.isEnabled() for b in dlg.boxes.values())
    dlg.boxes["feab-b"].setChecked(False)
    dlg.accept()
    assert modules.disabled() == {"feab-b", "feab-gone"}                  # a module that is not installed now keeps its choice
    dlg = ModulesDialog()
    assert not dlg.boxes["feab-b"].isChecked()
    monkeypatch.setenv(modules.DISABLED_ENV, "all")                       # the environment goes first: the switches are fixed
    dlg = ModulesDialog()
    assert not any(b.isChecked() or b.isEnabled() for b in dlg.boxes.values())
    dlg.accept()
    assert json.loads(file.read_text(encoding="utf-8")) == {"disabled": ["feab-b", "feab-gone"]}
    app.processEvents()


# ------------------------------------------------------------------------------------------------ the installed modules

def test_every_active_module_describes_itself():
    """The names in MODULE are Python modules of the package; the tools are commands of the session, their fields parameters."""
    from feab.app import Session
    s = Session(in_process=True)
    meta = s.commands()
    s.close()
    for m in modules.active():
        for name in (*m.commands, *m.features, *m.analyses.values(), *m.calculators, *filter(None, [m.window])):
            assert name.partition(".")[0] == m.package and importlib.import_module(name), (m.name, name)
        assert m.title and m.titles.get("cs"), m.name
        for cmd in modules.tools_of(m):
            t = modules.tools()[cmd]
            assert t.menu in modules.MENUS and cmd in meta, (m.name, cmd)
            sc = t.form(modules.ToolContext(("A",), "A", ("C",), {"type": "string"}, {"type": "string"}, {"type": "array"}))
            assert set(sc["properties"]) <= set(meta[cmd]["params"]), (m.name, cmd)
            assert set(sc.get("required", ())) <= set(sc["properties"]), (m.name, cmd)
            assert not t.help or set(t.help) == {"cs", "en"}, (m.name, cmd)


CZECH = """
from feab import modules
from feab.app import Session
from feab.ui import i18n
from feab.ui.tools_dialog import _analysis_schema
[m] = modules.active()
cat = {**i18n.help_catalog("cs"), **i18n.CS}
texts = {}

def walk(v):
    if isinstance(v, dict):
        texts.update(dict.fromkeys(v[k] for k in ("description", "title", "help") if isinstance(v.get(k), str) and v[k].strip()))
    for x in v.values() if isinstance(v, dict) else v if isinstance(v, list) else ():
        walk(x)

s = Session(in_process=True)
for cmd in ("feature_kinds", "analysis_types", "calculator_kinds"):
    walk(s.run(cmd))
for cmd in modules.tools_of(m):
    t = modules.tools()[cmd]
    texts.update(dict.fromkeys([t.title, *(t.ribbon or ())[:1]]))
    for spec in _analysis_schema(cmd, ["A"], "A", ["C"], ["P"], ["B"], None, [])["properties"].values():
        texts.update(dict.fromkeys([spec["title"], spec["description"], *(spec.get("x-labels") or {}).values()]))
texts.update(dict.fromkeys(label for label, _ in modules.styles().values()))
missing = [t for t in texts if t not in cat]
assert not missing, missing
"""


@pytest.mark.parametrize("name", [m.name for m in modules.active()])
def test_a_module_alone_has_all_its_czech_texts(name):
    """Without the other modules, so no text is borrowed from one that may not be installed."""
    _python(CZECH, ",".join(m.name for m in modules.installed() if m.name != name), [ROOT])


def test_the_docs_of_the_module_tools_are_up_to_date():
    from feab.ui import tool_help
    for m in modules.active():
        for lang, p in tool_help.module_paths(m).items():
            assert p.is_file() and p.read_text(encoding="utf-8") == tool_help.module_markdown(m, lang), \
                f"run python -m feab.ui.tool_help ({m.name}, {lang})"
