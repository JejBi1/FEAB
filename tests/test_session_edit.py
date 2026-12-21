"""The edit commands of the session: new project, remove, update, rename, duplicate, the material library, the snapshot of a solve."""
import threading

import pytest

from feab.app import CommandError, Session
from feab.app import session as session_mod
from feab.model import SchemaError


def model(tmp_path=None) -> Session:
    s = Session(in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 20, 100]])
    s.run("add_material", name="Steel", E=210000.0)
    s.run("add_material", name="Alu", E=70000.0, nu=0.33)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    s.run("add_selection", name="Tip", plane={"point": [0, 0, 100], "normal": [0, 0, 1]})
    s.run("add_selection", name="Spare", faces=[1])
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Root")
    s.run("add_load", analysis="Static", case="Down", kind="force", selection="Tip", F=[0, -100, 0])
    s.run("add_load", analysis="Static", case="Side", kind="force", selection="Tip", F=[100, 0, 0])
    s.run("add_load", analysis="Static", case="Side", kind="pressure", selection="Tip", value=0.5)
    return s


def test_new_project_drops_everything():
    s = model()
    s.run("set_mesh", size=10.0)
    s.path = None
    s2 = Session(in_process=True)
    s2.run("add_analysis", name="A")
    s2.run("new_project")
    st = s2.run("status")
    assert st["analyses"] == {} and st["materials"] == [] and st["file"] is None
    assert s2.project.geometry.kind == "boxes" and not s2._meshes and not s2._results
    with pytest.raises(CommandError, match="no path"):
        s2.run("save")


def test_set_geometry_checks_the_file(tmp_path):
    s = Session(in_process=True, path=tmp_path / "p.feab.json")
    with pytest.raises(CommandError, match="does not exist"):
        s.run("set_geometry", kind="step", path="missing.step")
    with pytest.raises(CommandError, match="path"):
        s.run("set_geometry", kind="step", path="")
    assert s.project.geometry.kind == "boxes"                      # unchanged
    (tmp_path / "ok.step").write_text("x")
    s.run("set_geometry", kind="step", path="ok.step")             # relative to the project file
    assert s.project.geometry.path == "ok.step"


# ------------------------------------------------------------------------------------------------ remove

def test_remove_selection_lists_the_users_and_force_cascades():
    s = model()
    s.run("add_mesh", name="fine", size=4.0, face_sizes=[{"selection": "Tip", "size": 2.0}])
    with pytest.raises(CommandError) as e:
        s.run("remove_selection", name="Tip")
    msg = str(e.value)
    assert "Tip" in msg and "force" in msg and "case 'Down'" in msg and "case 'Side'" in msg and "mesh 'fine'" in msg
    assert [x.name for x in s.project.selections] == ["Root", "Tip", "Spare"]              # nothing changed
    out = s.run("remove_selection", name="Spare")                                          # unused: removed at once
    assert out == {"removed": "Spare", "removed_users": []}
    out = s.run("remove_selection", name="Tip", force=True)
    assert len(out["removed_users"]) == 4
    a = s.project.analysis("Static")
    assert [c.name for c in a.cases] == ["Down", "Side"] and all(not c.loads for c in a.cases)
    assert [f.KIND for f in a.supports] == ["fixed"] and not s.project.meshes["fine"].face_sizes
    with pytest.raises(CommandError, match="unknown selection"):
        s.run("remove_selection", name="Tip")


def test_remove_material_references():
    s = model()
    s.run("assign_material", part="Part 1", material="Alu")
    with pytest.raises(CommandError, match="part 'Part 1'"):
        s.run("remove_material", name="Alu")
    with pytest.raises(CommandError, match="default material"):
        s.run("remove_material", name="Steel")                  # the first material is the default
    s.run("remove_material", name="Alu", force=True)
    assert "Part 1" not in s.project.assignment and [m.name for m in s.project.materials] == ["Steel"]
    s.run("add_material", name="Cu", E=120000.0)
    s.run("remove_material", name="Cu")                         # unused
    assert [m.name for m in s.project.materials] == ["Steel"]
    s.run("set_frame", nodes=[{"name": "N1", "xyz": [0, 0, 0]}, {"name": "N2", "xyz": [1000, 0, 0]}],
          sections=[{"name": "S1", "material": "Steel", "shape": "rect", "dims": {"b": 20, "h": 30}}],
          members=[{"name": "M1", "start": "N1", "end": "N2", "section": "S1"}])
    with pytest.raises(CommandError, match="frame section 'S1'"):
        s.run("remove_material", name="Steel", force=True)      # a frame section is never cascaded


def test_remove_analysis_and_links():
    s = model()
    s.run("add_analysis", name="Modes", type="modal")
    s.run("add_analysis", name="Pre", type="modal")
    s.run("link_analysis", analysis="Pre", role="base_state", source="Static")
    s._results["Static"] = ("k", object())
    with pytest.raises(CommandError, match="link base_state"):
        s.run("remove_analysis", name="Static")
    s.run("remove_analysis", name="Static", force=True)
    assert [a.name for a in s.project.analyses] == ["Modes", "Pre"] and not s.project.analysis("Pre").links
    assert "Static" not in s._results
    with pytest.raises(CommandError, match="unknown analysis"):
        s.run("remove_analysis", name="Static")


def test_remove_analysis_that_a_feature_reads():
    s = model()
    s.run("add_analysis", name="Heat", type="heat")
    s.run("add_load", analysis="Static", case="Down", kind="temperature_field", source="Heat")
    with pytest.raises(CommandError, match="temperature_field"):
        s.run("remove_analysis", name="Heat")
    s.run("remove_analysis", name="Heat", force=True)
    assert [f.KIND for f in s.project.analysis("Static").cases[0].loads] == ["force"]


def test_remove_feature_by_index_name_and_case():
    s = model()
    s.run("add_analysis", name="Harm", type="harmonic")
    s.run("add_probe", analysis="Harm", name="P1", point=[1, 1, 1])
    s.run("add_probe", analysis="Harm", name="P2", point=[2, 2, 2])
    s.run("add_connection", analysis="Static", kind="contact", slave="Root", master="Tip", name="C1")
    assert s.run("remove_feature", analysis="Harm", domain="probe", named="P1")["removed"]["name"] == "P1"
    assert [p.name for p in s.project.analysis("Harm").probes] == ["P2"]
    assert s.run("remove_feature", analysis="Static", domain="connection", index=-1)["index"] == 0
    assert s.run("remove_feature", analysis="Static", domain="load", in_case="Side", index=1)["removed"]["kind"] == "pressure"
    assert s.run("remove_feature", analysis="Static", domain="support", index=0)["removed"]["selection"] == "Root"
    for bad, msg in ((dict(domain="support", index=0), "outside the 0"), (dict(domain="support"), "give the `index`"),
                     (dict(domain="load", index=0), "in_case"), (dict(domain="load", in_case="X", index=0), "no load case"),
                     (dict(domain="probe", named="Z"), "0 features"), (dict(domain="nonsense", index=0), "unknown domain")):
        with pytest.raises(CommandError, match=msg):
            s.run("remove_feature", analysis="Static", **bad)
    assert s.run("remove_feature", analysis="Static", domain="case", in_case="Side")["removed"] == {"case": "Side", "loads": 1}
    assert [c.name for c in s.project.analysis("Static").cases] == ["Down"]


def test_remove_case_that_is_named_elsewhere():
    s = model()
    s.run("add_analysis", name="Hist", type="fatigue")
    s.run("link_analysis", analysis="Hist", role="source", source="Static")
    s.run("add_load", analysis="Hist", case="Hist", kind="load_history", load_case="Down", points=[[0, 0], [1, 1]])
    with pytest.raises(CommandError, match="analysis 'Hist': load load_history.*field load_case"):
        s.run("remove_feature", analysis="Static", domain="case", in_case="Down")
    s.run("add_analysis", name="NL", type="nonlinear_static", sequence="Down*0.5, Side*1")
    s.run("add_load", analysis="NL", case="Down", kind="force", selection="Tip", F=[0, -1, 0])
    s.run("add_load", analysis="NL", case="Side", kind="force", selection="Tip", F=[1, 0, 0])
    with pytest.raises(CommandError, match="sequence"):
        s.run("remove_feature", analysis="NL", domain="case", in_case="Side")
    s.run("remove_feature", analysis="NL", domain="case", in_case="Side", force=True)
    assert s.project.analysis("NL").settings["sequence"] == "Down*0.5"
    s.run("rename", kind="case", analysis="NL", name="Down", new_name="Dn")
    assert s.project.analysis("NL").settings["sequence"] == "Dn*0.5"


# ------------------------------------------------------------------------------------------------ update

def test_update_feature_keeps_the_rest_and_validates():
    s = model()
    out = s.run("update_feature", analysis="Static", domain="load", in_case="Down", index=0, F=[0, -250, 0])
    assert out["F"] == [0, -250, 0] and out["selection"] == "Tip" and out["kind"] == "force"
    assert s.project.analysis("Static").cases[0].loads[0].F == (0, -250, 0)
    with pytest.raises(CommandError, match="F"):
        s.run("update_feature", analysis="Static", domain="load", in_case="Down", index=0, F=[1, 2])
    with pytest.raises(CommandError, match="unknown key"):
        s.run("update_feature", analysis="Static", domain="load", in_case="Down", index=0, nonsense=1)
    with pytest.raises(CommandError, match="kind of a feature cannot change"):
        s.run("update_feature", analysis="Static", domain="load", in_case="Down", index=0, kind="pressure")
    assert s.project.analysis("Static").cases[0].loads[0].F == (0, -250, 0)                  # unchanged by the refused calls
    s.run("update_feature", analysis="Static", domain="support", index=0, selection="Tip")
    assert s.project.analysis("Static").supports[0].selection == "Tip"
    s.run("add_analysis", name="Harm", type="harmonic")
    s.run("add_probe", analysis="Harm", name="P1", point=[1, 1, 1])
    s.run("add_probe", analysis="Harm", name="P2", point=[2, 2, 2])
    s.run("update_feature", analysis="Harm", domain="probe", named="P2", point=None, selection="Tip")
    assert s.project.analysis("Harm").probes[1].point is None
    with pytest.raises(CommandError, match="probe 'P1' already"):
        s.run("update_feature", analysis="Harm", domain="probe", named="P2", name="P1")


def test_update_feature_changes_the_result_key():
    s = model()
    a = s.project.analysis("Static")
    def key():
        return s._result_key(a)
    s.run("set_mesh", size=10.0)
    before = key()
    s.run("update_feature", analysis="Static", domain="load", in_case="Down", index=0, F=[0, -1, 0])
    assert key() != before


# ------------------------------------------------------------------------------------------------ rename

def test_rename_selection_updates_features_and_meshes():
    s = model()
    s.run("add_mesh", name="fine", size=4.0, face_sizes=[{"selection": "Tip", "size": 2.0}])
    out = s.run("rename", kind="selection", name="Tip", new_name="Top")
    assert len(out["references"]) == 4
    a = s.project.analysis("Static")
    assert {ld.selection for c in a.cases for ld in c.loads} == {"Top"}
    assert s.project.meshes["fine"].face_sizes[0].selection == "Top"
    assert [x.name for x in s.project.selections] == ["Root", "Top", "Spare"]
    # the whole project still hangs together: the mesh job finds the selection of the face refinement
    assert s._mesh_job("fine")["face_sizes"][0]["rule"]["name"] == "Top"
    for kw, msg in ((dict(name="Top", new_name="Root"), "is used"), (dict(name="Nope", new_name="X"), "unknown selection"),
                    (dict(name="Top", new_name="  "), "must not be empty"), (dict(name="Top", new_name="Top"), "already has")):
        with pytest.raises(CommandError, match=msg):
            s.run("rename", kind="selection", **kw)


def test_rename_material_and_analysis_and_mesh():
    s = model()
    s.run("assign_material", part="Part 1", material="Alu")
    s.run("rename", kind="material", name="Alu", new_name="Al6082")
    assert s.project.assignment == {"Part 1": "Al6082"} and s.project.material("Al6082").E == 70000.0
    s.run("rename", kind="material", name="Steel", new_name="S355")
    assert s.project.default_material == "S355"
    s.run("add_analysis", name="Heat", type="heat")
    s.run("add_load", analysis="Static", case="Down", kind="temperature_field", source="Heat")
    s.run("add_analysis", name="Pre", type="modal")
    s.run("link_analysis", analysis="Pre", role="base_state", source="Static")
    s._results["Static"] = ("k", object())
    out = s.run("rename", kind="analysis", name="Heat", new_name="Thermal")
    assert s.project.analysis("Static").cases[0].loads[-1].source == "Thermal" and len(out["references"]) == 1
    s.run("rename", kind="analysis", name="Static", new_name="Stat")
    assert s.project.analysis("Pre").links == {"base_state": "Stat"} and "Static" not in s._results
    assert s.run("status")["analyses"]["Pre"]["inputs"] == ["Stat"]
    s.run("add_mesh", name="fine", size=3.0)
    s.run("set_analysis_mesh", analysis="Stat", mesh="fine")
    with pytest.raises(CommandError, match="default mesh"):
        s.run("rename", kind="mesh", name="default", new_name="x")
    s.run("rename", kind="mesh", name="fine", new_name="coarse")
    assert s.project.analysis("Stat").mesh == "coarse" and "coarse" in s.project.meshes and "fine" not in s.project.meshes


def test_rename_connection_probe_and_case():
    s = model()
    s.run("add_connection", analysis="Static", kind="contact", slave="Root", master="Tip", name="C1")
    s.run("rename", kind="connection", analysis="Static", name="C1", new_name="Seat")
    assert s.project.analysis("Static").connections[0].name == "Seat"
    with pytest.raises(CommandError, match="0 connection"):
        s.run("rename", kind="connection", analysis="Static", name="C1", new_name="X")
    s.run("rename", kind="feature", analysis="Static", name="Seat", new_name="Seat2")
    s.run("add_analysis", name="Hist", type="fatigue")
    s.run("link_analysis", analysis="Hist", role="source", source="Static")
    s.run("add_load", analysis="Hist", case="Hist", kind="load_history", load_case="Down", points=[[0, 0], [1, 1]])
    out = s.run("rename", kind="case", analysis="Static", name="Down", new_name="Gravity")
    assert s.project.analysis("Hist").cases[0].loads[0].load_case == "Gravity" and len(out["references"]) == 1
    assert [c.name for c in s.project.analysis("Static").cases] == ["Gravity", "Side"]
    with pytest.raises(CommandError, match="is used"):
        s.run("rename", kind="case", analysis="Static", name="Side", new_name="Gravity")
    with pytest.raises(CommandError, match="unknown kind"):
        s.run("rename", kind="part", name="a", new_name="b")


# ------------------------------------------------------------------------------------------------ duplicate, library

def test_duplicate_analysis_is_independent():
    s = model()
    out = s.run("duplicate_analysis", name="Static")
    assert out["name"] == "Static copy" and [a.name for a in s.project.analyses] == ["Static", "Static copy"]
    s.run("update_feature", analysis="Static copy", domain="load", in_case="Down", index=0, F=[0, -1, 0])
    assert s.project.analysis("Static").cases[0].loads[0].F == (0, -100, 0)
    assert s.run("duplicate_analysis", name="Static")["name"] == "Static copy 2"
    assert s.run("duplicate_analysis", name="Static", new_name="Variant")["name"] == "Variant"
    with pytest.raises(CommandError, match="is used"):
        s.run("duplicate_analysis", name="Static", new_name="Variant")
    assert s.run("state", analysis="Variant") in ("needs_update", "input_missing")


def test_material_library_commands():
    s = Session(in_process=True)
    out = s.run("list_materials")
    ids = [m["id"] for m in out["materials"]]
    assert {"S235JR", "S355J2", "42CrMo4", "1.4301", "6061-T6", "6082-T6", "5754-H22", "Ti-6Al-4V", "Cu-ETP", "POM-C", "PA6"} <= set(ids)
    assert "MPa" in out["note"] and "Aluminium" in out["groups"]
    assert [m["id"] for m in s.run("list_materials", query="6082")["materials"]] == ["6082-T6", "6082-T6-T"]   # -T: with a temperature table
    cast = s.run("list_materials", group="cast iron and cast steel")["materials"]
    assert cast and all(m["group"] == "Cast iron and cast steel" for m in cast)
    assert "1.4301" in [m["id"] for m in s.run("list_materials", query="SUS304")["materials"]]      # a JIS designation
    cmp = s.run("compare_materials", keys=["S235JR", "1.4301"])
    rows = {(r["section"], r["label"]): r["values"] for r in cmp["rows"]}
    assert cmp["materials"][0] == "S235JR" and "1.4301" in cmp["materials"][1] and rows[("designation", "JIS")] == ["SS400", "SUS304"]
    assert rows[("property", "Re")][0] == 235 and any(k[0] == "standard" for k in rows)
    with pytest.raises(CommandError, match="unknown library material"):
        s.run("compare_materials", keys=["nope"])
    m = s.run("add_library_material", key="s355j2", name="Plate")
    assert m["name"] == "Plate" and m["Re"] == 355 and s.project.default_material == "Plate"
    with pytest.raises(CommandError, match="unknown library material"):
        s.run("add_library_material", key="nope")
    assert session_mod.is_readonly("list_materials") and not session_mod.is_readonly("add_library_material")


def test_library_entries_are_valid_materials_in_project_units():
    from feab.model.library import library_materials, library_to_material
    for e in library_materials():
        m = library_to_material(e["id"])
        assert e["source"] and e["group"]
        plastic = e["group"] == "Plastics"                       # soft and nearly incompressible (PTFE, PE-HD)
        assert (300 if plastic else 1e3) <= m.E <= 5e5 and 1e-10 < m.rho < 2e-8                   # MPa, t/mm^3
        assert 0.2 <= m.nu <= (0.49 if plastic else 0.45)
        assert 1e-6 < m.alpha < 3e-4 and 0.1 < m.k < 500 and 300 < m.cp < 2000                    # 1/K, W/(m K), J/(kg K)
        assert m.Rm == 0 or m.Rm >= m.Re


# ------------------------------------------------------------------------------------------------ flags, snapshot

def test_readonly_flags_of_the_new_commands():
    for name in ("new_project", "remove_selection", "remove_material", "remove_analysis", "remove_feature", "update_feature",
                 "rename", "duplicate_analysis", "add_library_material"):
        assert name in session_mod._COMMANDS and not session_mod.is_readonly(name), name
    # the commands with the snapshot keep their registration and signature
    assert Session.commands()["solve"]["params"]["analysis"]["required"]


def test_solve_works_on_a_snapshot_of_the_project(monkeypatch):
    s = model()
    seen: dict = {}
    entered, release = threading.Event(), threading.Event()

    def fake(self, a, mod, settings, inputs):
        seen["selections_before"] = [x.name for x in self.project.selections]
        seen["analysis_before"] = self.project.analysis("Static")
        entered.set()
        assert release.wait(20)
        seen["selections_after"] = [x.name for x in self.project.selections]
        seen["load_after"] = self.project.analysis("Static").cases[0].loads[0].F
        seen["same_object"] = self.project.analysis("Static") is seen["analysis_before"]
        raise RuntimeError("stop here")                       # the numerics are not the point

    monkeypatch.setattr(Session, "_solve_discrete", fake)
    s.run("set_mesh", size=10.0)
    monkeypatch.setattr(Session, "_mesh_for", lambda self, name="default": type("M", (), {"tets": [1], "key": "k"})())
    err: list = []

    def work():
        try:
            s.run("solve", analysis="Static")
        except RuntimeError as e:
            err.append(str(e))
    t = threading.Thread(target=work)
    t.start()
    assert entered.wait(20)
    live_project = s.project
    s.run("remove_selection", name="Spare")                                   # edits while the solve runs
    s.run("update_feature", analysis="Static", domain="load", in_case="Down", index=0, F=[0, -999, 0])
    s.run("rename", kind="selection", name="Root", new_name="Fixed")
    assert [x.name for x in s.project.selections] == ["Fixed", "Tip"]         # this thread sees the live project
    release.set()
    t.join(20)
    assert err == ["stop here"]
    assert seen["selections_before"] == seen["selections_after"] == ["Root", "Tip", "Spare"]
    assert seen["load_after"] == (0, -100, 0) and seen["same_object"]
    assert s.project is live_project and s.project.analysis("Static").supports[0].selection == "Fixed"
    assert getattr(s._tls, "project", None) is None


def test_the_snapshot_is_per_thread_and_nested_calls_keep_the_first(monkeypatch):
    s = model()
    with s._frozen():
        first = s.project
        assert first is not s._project
        with s._frozen():
            assert s.project is first
        s.run("add_selection", name="InSnapshot", faces=[2])                    # a command of this thread edits the copy
    assert s.project is s._project and not any(x.name == "InSnapshot" for x in s.project.selections)
    assert isinstance(SchemaError("x"), ValueError)


def test_welds_and_layups_follow_a_rename():
    """The pairs of selections of a weld and the materials of the plies are references too."""
    s = Session(in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
    for m in ("Ply", "Core"):
        s.run("add_material", name=m, E=70000.0, nu=0.3)
    for n in ("A", "B"):
        s.run("add_selection", name=n, faces=[1])
    s.run("add_analysis", name="St")
    s.run("add_connection", analysis="St", kind="weld", name="W", parts=["P", "Q"], edges=[["A", "B"]], a=3.0)
    s.run("set_shell_layup", part="P", plies=[{"material": "Ply", "thickness": 0.5}, {"material": "Core", "thickness": 5.0}])
    s.run("rename", kind="selection", name="A", new_name="A2")
    s.run("rename", kind="material", name="Ply", new_name="Skin")
    p = s.project_data()
    assert [list(e) for e in p.analysis("St").connections[0].edges] == [["A2", "B"]]
    assert [x.material for x in p.shell_layups["P"].plies] == ["Skin", "Core"]
    with pytest.raises(CommandError, match="connection weld"):
        s.run("remove_selection", name="B")
    with pytest.raises(CommandError, match="layup of the part"):
        s.run("remove_material", name="Core", force=True)
    s.run("remove_selection", name="B", force=True)
    assert not s.project_data().analysis("St").connections
