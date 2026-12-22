"""Findings of the review of 2026-12-21 in the FE analyses, the session, the files, the CLI and the MCP server
(revize/REVIZE_FEAB_2026-12-21_2.md)."""
import json
import os
import subprocess
import sys
import threading
import time
import zipfile
from pathlib import Path

import numpy as np
import pytest

from feab.analyses import static, topology
from feab.app import CommandError, Session
from feab.app import results_file as rf
from feab.discrete import DiscretizationError, build
from feab.mesh import Mesh
from feab.model import Analysis, LoadCase, Plane, Project, Selection, load_feature
from feab.post import weld_assessment as wa
from tests.helpers import box_mesh
from tests.test_replace_geometry import face_at
from tests.test_results_file import project as beam_project

ROOT = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------------------------------- welds
def two_part_bar() -> Mesh:
    """A bar 100 x 40 x 10 in one mesh, parts Root (x < 50) and Tip."""
    from feab.mesh.transfer import FACES6
    from feab.mesh.worker import TET_FACES, orient
    m = box_mesh((100.0, 40.0, 10.0), (20, 8, 4))
    part = (m.nodes[m.tets[:, :4]].mean(axis=1)[:, 0] > 50).astype(np.int32)
    f6 = np.array([[a, b, c, *FACES6[k, 3:]] for k, (a, b, c) in enumerate(TET_FACES)])
    tf = m.tets[:, f6].reshape(-1, 6)
    _, inv, cnt = np.unique(np.sort(tf[:, :3], axis=1), axis=0, return_inverse=True, return_counts=True)
    tris, tp = orient(m.nodes, m.tets, part, tf[cnt[inv.ravel()] == 1])
    out = Mesh(m.nodes, m.tets, part, ["Root", "Tip"], tris, np.ones(len(tris), np.int32), tp, key="bar")
    out.check()
    return out


def test_a_butt_weld_carries_the_moment_about_its_own_axis():
    """N2: one line of a butt weld 40 x 10 at x = 50 of a cantilever: M = F 50 mm, sigma = M / (b a^2 / 6) = 187.5 MPa; the sum
    of the nodal forces alone gave no stress."""
    p = Project.from_json('{"materials":[{"name":"S235","E":210000.0,"nu":0.3,"Re":235.0,"Rm":360.0}]}')
    p.selections = [Selection("A", plane=Plane((0, 0, 0), (1, 0, 0))), Selection("B", plane=Plane((100, 0, 0), (1, 0, 0)))]
    weld = {"kind": "weld", "name": "W", "parts": ["Tip", "Root"], "a": 10.0, "lines": [[[50.0, 0, 10.0], [50.0, 40.0, 10.0]]],
            "type": "butt", "segments": 4}
    loads = {"Tension": [60000.0, 0, 0], "Bend": [0, 0, -2500.0]}
    a = Analysis("S", supports=[load_feature({"kind": "fixed", "selection": "A"})], connections=[load_feature(weld)],
                 cases=[LoadCase(k, [load_feature({"kind": "force", "selection": "B", "F": F})]) for k, F in loads.items()])
    p.analyses = [a]
    m = two_part_bar()
    dm = build(p, m, a)
    c = wa.assess(p, m, a, dm, static.solve(dm))["welds"]["W"]["cases"]
    assert c["Bend"]["governing"]["sigma_eq"] == pytest.approx(187.5, rel=0.05)
    assert c["Tension"]["governing"]["sigma_eq"] == pytest.approx(150.0, rel=0.05)


# ---------------------------------------------------------------------------------------------------- analyses
def test_topology_refuses_loads_of_the_mass():
    """S4: gravity would act on the full body whatever the layout."""
    p = Project.from_json('{"materials": [{"name": "Steel", "E": 210000.0, "nu": 0.3, "rho": 7.85e-9}]}')
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    a = Analysis(name="T", type="topology", supports=[load_feature({"kind": "fixed", "selection": "F1"})],
                 cases=[LoadCase("G", [load_feature({"kind": "acceleration", "a": [0, 0, -9810.0]})])], settings={"iterations": 2.0})
    p.analyses = [a]
    with pytest.raises(DiscretizationError, match="mass"):
        topology.solve(build(p, box_mesh((60.0, 10.0, 20.0), (6, 1, 2)), a, "structural", None,
                             {**topology.SETTINGS, **a.settings}))


def test_dynamic_reactions_hold_the_loads_on_the_held_nodes():
    """S3: pressure on a side face that touches the held face: the settled reaction is the whole load, not only the part on
    the free nodes."""
    from tests.test_nonlinear_dynamic import CCX, model, nld
    if CCX is None:
        pytest.skip("CalculiX (ccx) not found: set FEAB_CCX")
    dm = model("nonlinear_dynamic", box_mesh((10.0, 10.0, 20.0), (1, 1, 2)), [{"kind": "fixed", "selection": "F5"}],
               {"c": [{"kind": "pressure", "selection": "F1", "value": 1.0}]}, end_time=2e-3, time_step=1e-4,
               output_interval=5e-4, rayleigh_b=1e-4, alpha=-0.3)
    total = dm.F.reshape(-1, 3).sum(axis=0)
    r = nld.solve(dm).info["reactions_N"]["c"]["F5"][-1]
    assert abs(total[0]) == pytest.approx(200) and r[0] == pytest.approx(-total[0], rel=0.02)


def test_fatigue_takes_the_stress_of_each_material_at_an_interface(tmp_path):
    """N6: aluminium against steel, heated: the damage comes from the own stress of the aluminium, not from the mean of both."""
    from feab.kernel.recovery import von_mises
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 10, 10], [20, 0, 0, 20, 10, 10]])
    s.run("set_mesh", size=5.0)
    s.run("add_material", name="Alu", E=70000.0, nu=0.33, alpha=23e-6, Rm=320.0, fatigue_SD=60.0, fatigue_ND=1e6, fatigue_k=6.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, alpha=12e-6, Rm=1200.0, fatigue_SD=500.0, fatigue_ND=1e6, fatigue_k=6.0)
    parts = s.run("mesh")["parts"]
    s.run("assign_material", part=parts[0], material="Alu")
    s.run("assign_material", part=parts[1], material="Steel")
    s.run("add_analysis", name="A")
    for i, n in enumerate("xyz"):
        s.run("add_selection", name=n, plane={"point": [0, 0, 0], "normal": [float(i == j) for j in range(3)], "tol": 1e-6})
        s.run("add_support", analysis="A", kind="displacement", selection=n, **{"u" + n: 0.0})
    s.run("add_load", analysis="A", case="T", kind="uniform_temperature", T=80.0, T_ref=20.0)
    s.run("add_analysis", name="F", type="fatigue", equivalent="signed_von_mises", mean_stress="none")
    s.run("link_analysis", analysis="F", role="source", source="A")
    s.run("add_load", analysis="F", case="C", kind="load_history", load_case="T", shape="sine", amplitude=1.0, mean=0.0, cycles=10,
          duration=1.0)
    s.run("solve", analysis="F")
    m, res = s.mesh_object(), s.results("A")
    alu = np.unique(m.tets[m.tet_part == 0])
    own = von_mises(res.part_stress(0)[alu]).max()
    assert own > 1.05 * res.vm[alu, 0].max()                                     # the interface governs, the mean is lower
    assert s.results("F").summary()["cases"]["C"]["min_safety"] == pytest.approx(60.0 / own, rel=0.02)
    s.close()


# ---------------------------------------------------------------------------------------------------- session: faces, checks
def test_replace_geometry_after_a_second_set_geometry(tmp_path):
    """D1: the faces were chosen on the second geometry; replacing it by the same one keeps them."""
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
    s.run("add_selection", name="Old", faces=[face_at(s.run("geometry_preview"), [5, 5, 10])])
    two = [[30, 0, 0, 10, 10, 10], [0, 0, 0, 10, 10, 10]]
    s.run("set_geometry", kind="boxes", boxes=two)
    top = face_at(s.run("geometry_preview"), [35, 5, 10])
    s.run("add_selection", name="Top", faces=[top])
    s.run("replace_geometry", kind="boxes", boxes=two)
    assert s.project_data().selection("Top").faces == [top]
    s.run("replace_geometry", kind="boxes", boxes=[two[1], [30, 0, 0, 10, 10, 10.2]])            # the other order
    now = s.project_data().selection("Top").faces
    assert now == [face_at(s.run("geometry_preview"), [35, 5, 10.2])] and now != [top]
    s.close()


def test_the_check_wants_faces_where_a_shell_load_acts_on_faces(tmp_path):
    """S10: a pressure on the nodes of an edge passed the check and the solve refused it; a force on them is a line load."""
    from tests.test_shell_own import session
    s = session(tmp_path, "occ.addRectangle(0,0,0,60,20)", 6.0, 1.0)
    s.run("mesh")
    s.run("add_selection", name="Edge60", plane={"point": [60, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
    s.run("add_analysis", name="P", type="shell_static")
    s.run("add_support", analysis="P", kind="shell_support", selection="Root", type="fixed")

    def errors():
        return [i["message"] for i in s.run("check_setup", analysis="P") if i["level"] == "error"]
    s.run("add_load", analysis="P", case="C", kind="shell_force", selection="Edge60", F=[0, 0, -1.0])
    assert errors() == []
    s.run("add_load", analysis="P", case="C", kind="shell_pressure", selection="Edge60", value=1.0)
    assert len(errors()) == 1 and "acts on faces" in errors()[0]
    s.close()


def test_a_cancel_stops_the_session_between_its_steps(tmp_path, monkeypatch):
    """A cancel while no worker runs (the discretization, the pause between two solves of a study) ends the command."""
    s = beam_project(tmp_path)
    built = Session._built

    def slow(self, *a, **k):
        out = built(self, *a, **k)
        self.run("cancel")
        return out
    monkeypatch.setattr(Session, "_built", slow)
    with pytest.raises(CommandError, match="cancel"):
        s.run("solve", analysis="Static")
    monkeypatch.setattr(Session, "_built", built)
    assert s.run("solve", analysis="Static")["cases"]                              # the flag does not outlive the command
    s.close()


def test_the_frame_does_not_touch_the_results_of_a_solid(tmp_path):
    """S14: a changed member of the frame model made the results of the mesh analyses out of date."""
    s = beam_project(tmp_path)
    s.run("solve", analysis="Static")
    s.run("set_frame", nodes=[{"name": "A", "xyz": [0, 0, 0]}, {"name": "B", "xyz": [100.0, 0, 0]}],
          sections=[{"name": "S", "material": "Steel", "profile": "IPE 120"}],
          members=[{"name": "M", "start": "A", "end": "B", "section": "S"}])
    assert s.state("Static") == "up_to_date"
    s.close()


# ---------------------------------------------------------------------------------------------------- files, CLI, MCP
def test_unpacking_never_writes_over_a_changed_project(tmp_path):
    """D8: another version of the project in the folder stays, the ZIP goes beside it; the same content is no conflict."""
    pack = tmp_path / "beam.feabpack.zip"

    def write(text):
        with zipfile.ZipFile(pack, "w") as z:
            z.writestr("beam.feab.json", text)
            z.writestr("geometry/a.step", "solid")
    write("one")
    first = rf.unpack_project(pack)
    assert first == tmp_path / "beam" / "beam.feab.json" and rf.unpack_project(pack) == first
    first.write_text("edited")
    second = rf.unpack_project(pack)
    assert first.read_text() == "edited" and second == tmp_path / "beam_2" / "beam.feab.json" and second.read_text() == "one"
    with pytest.raises(CommandError, match="other versions"):
        rf.unpack_project(pack, tmp_path / "beam")
    assert first.read_text() == "edited"


def test_cli_messages_and_valid_json(tmp_path, capsys):
    from feab import cli
    (tmp_path / "bad.feab.json").write_text("{not json")
    for args in (["run", str(tmp_path / "bad.feab.json")], ["run", str(tmp_path / "missing.feab.json")],
                 ["pack", str(tmp_path / "bad.feab.json")]):
        assert cli.main(args) == 2
        out = capsys.readouterr()
        assert out.out == "" and out.err.startswith(f"feab {args[0]}: ") and "Traceback" not in out.err
    text = cli._dumps({"a": float("inf"), "b": [float("nan"), 1.5], "c": {"d": -float("inf")}})
    assert json.loads(text, parse_constant=lambda x: pytest.fail(x)) == {"a": None, "b": [None, 1.5], "c": {"d": None}}


def test_the_autosave_of_mcp_keeps_the_results_it_does_not_have(tmp_path):
    """D3: <project>.feabres holds Static and Modal; a session that has only Static must not write over it."""
    pytest.importorskip("mcp")
    from feab.mcp import server
    s = beam_project(tmp_path)
    s.run("solve", analysis="Static")
    s.run("solve", analysis="Modal")
    kept = Path(s.run("save_results")["path"])
    s.close()
    host = server.Host(session=Session(workdir=tmp_path / "w2", in_process=True))
    host.session.run("open", path=str(tmp_path / "beam.feab.json"))
    host.session.run("solve", analysis="Static")
    other = host._autosave_path(host.session)
    assert other != kept and other.name == "beam.autosave.feabres"
    host.session.run("solve", analysis="Modal")
    assert host._autosave_path(host.session) == kept
    host.session.close()


def test_the_report_of_a_buckling_analysis_and_odd_names(tmp_path):
    """S6: the factors of a buckling analysis are no frequencies; a control character in a name must not break the .docx; a path
    that ends with .docx gets its HTML beside it."""
    import xml.etree.ElementTree as ET
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 100, 10, 10]])
    s.run("set_mesh", size=10.0)
    s.run("add_material", name='A\x0bB "x"', E=210000.0, nu=0.3)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [1, 0, 0]})
    s.run("add_selection", name="Tip", plane={"point": [100, 0, 0], "normal": [1, 0, 0]})
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Root")
    s.run("add_load", analysis="Static", case="P", kind="force", selection="Tip", F=[-100.0, 0, 0])
    s.run("add_analysis", name="Buck", type="buckling", modes=2)
    s.run("link_analysis", analysis="Buck", role="base_state", source="Static")
    s.run("solve", analysis="Buck")
    out = s.run("report", analysis="Buck", path=str(tmp_path / "r.docx"), docx=True, images=False, lang="cs")
    assert out["html"].endswith("r.html") and out["docx"].endswith("r.docx")
    html = Path(out["html"]).read_text(encoding="utf-8")
    assert "Frekvence" not in html and "oučinitel" in html
    with zipfile.ZipFile(out["docx"]) as z:
        ET.fromstring(z.read("word/document.xml"))
    s.close()


def test_the_package_leaves_the_reviews_out():
    r = subprocess.run([sys.executable, "-c", "import sys; sys.path.insert(0, 'installer'); import package; "
                        "print(package.excluded('revize/x.md'), package.excluded('feab/cli.py'))"], cwd=ROOT, capture_output=True,
                       text=True, env=dict(os.environ))
    assert r.stdout.split() == ["True", "False"], r.stderr


def test_stop_flag_is_seen_by_another_thread(tmp_path):
    """`cancel` comes from another thread of the server or the window."""
    s = beam_project(tmp_path)
    seen = []

    def work():
        try:
            s.run("convergence", analysis="Static", levels=6)
        except Exception as e:                      # noqa: BLE001 - CommandError between the steps, MeshError of a killed mesher
            seen.append(str(e))
    t = threading.Thread(target=work)
    t.start()
    end = time.monotonic() + 60
    while t.is_alive() and time.monotonic() < end:
        s.run("cancel")
        time.sleep(0.05)
    t.join(60)
    assert not t.is_alive() and seen and "cancel" in seen[0]
    s.close()
