"""The whole chain through the session: Gmsh child process, compute worker process, cache states."""
import pytest

from feab.app import CommandError, Session


def cantilever(tmp_path, in_process=False) -> Session:
    s = Session(workdir=tmp_path / "work", in_process=in_process)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 20, 200]])
    s.run("set_mesh", size=5.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    s.run("add_selection", name="Tip", plane={"point": [0, 0, 200], "normal": [0, 0, 1]})
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Root")
    s.run("add_load", analysis="Static", case="Down", kind="force", selection="Tip", F=[0, -100, 0])
    s.run("add_load", analysis="Static", case="Side", kind="force", selection="Tip", F=[100, 0, 0])
    return s


@pytest.mark.slow
def test_cantilever_in_worker(tmp_path):
    s = cantilever(tmp_path)
    assert s.run("state", analysis="Static") == "needs_update"
    out = s.run("solve", analysis="Static")
    assert s.run("state", analysis="Static") == "up_to_date"
    E, nu, L, b = 210000.0, 0.3, 200.0, 20.0
    I = b ** 4 / 12
    exact = 100 * L ** 3 / (3 * E * I) + 100 * L / (5 / 6 * E / (2 * (1 + nu)) * b * b)
    for case in ("Down", "Side"):
        c = out["cases"][case]
        assert c["max_displacement_mm"] == pytest.approx(exact, rel=0.02)
        assert c["equilibrium"] < 1e-8
    assert out["cases"]["Down"]["reactions_N"]["Root"][1] == pytest.approx(100, rel=1e-9)
    # a change of a load makes the analysis out of date, the mesh stays
    key = s._mesh.key
    s.run("add_load", analysis="Static", case="Down", kind="pressure", selection="Tip", value=0.1)
    assert s.run("state", analysis="Static") == "needs_update"
    s.run("solve", analysis="Static")
    assert s._mesh.key == key
    # saving and opening keeps everything
    p = tmp_path / "beam.feab.json"
    s.run("save", path=str(p))
    s2 = Session(workdir=tmp_path / "w2", in_process=True)
    s2.run("open", path=str(p))
    assert s2.run("status")["analyses"]["Static"]["state"] == "needs_update"


def test_commands_are_described():
    c = Session.commands()
    assert {"solve", "add_load", "add_support", "state", "set_memory_budget"} <= set(c)
    assert c["solve"]["params"]["analysis"]["required"]


def test_bad_arguments(tmp_path):
    s = Session(workdir=tmp_path)
    with pytest.raises(CommandError, match="unexpected keyword|got an unexpected|no setting"):
        s.run("add_analysis", name="A", typo=1)
    with pytest.raises(CommandError, match="unknown analysis type"):
        s.run("add_analysis", name="A", type="nonsense")


@pytest.mark.slow
def test_heat_to_static_in_worker(tmp_path):
    """Gmsh mesh, both analyses in the compute worker, thermal results carried into the static discrete model."""
    s = Session(workdir=tmp_path / "work")
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 40]])
    s.run("set_mesh", size=4.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, k=50.0, alpha=12e-6)
    for name, z in (("Bottom", 0), ("Top", 40)):
        s.run("add_selection", name=name, plane={"point": [0, 0, z], "normal": [0, 0, 1]})
    s.run("add_analysis", name="Heat", type="heat")
    s.run("add_support", analysis="Heat", kind="temperature", selection="Bottom", value=120)
    s.run("add_support", analysis="Heat", kind="temperature", selection="Top", value=120)
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Bottom")
    s.run("add_load", analysis="Static", case="Hot", kind="temperature_field", source="Heat")
    out = s.run("solve", analysis="Static")
    heat = s.run("summary", analysis="Heat")["cases"]["(no load)"]
    assert heat["min_T_C"] == pytest.approx(120) and heat["max_T_C"] == pytest.approx(120)
    c = out["cases"]["Hot"]
    assert c["equilibrium"] < 1e-8
    top = s.results("Static").U[s._mesh.nodes[:, 2] > 40 - 1e-9, 2, 0]
    assert top.mean() == pytest.approx(12e-6 * 100 * 40, rel=0.05)   # +3 %: the clamped base blocks the lateral strain (Poisson)


@pytest.mark.slow
def test_one_worker_shares_the_stiffness_between_analyses(tmp_path):
    """Static and modal on the same model in the session's worker: the modal job reuses K and the symbolic analysis,
    its frequencies equal the in-process ones bit for bit; a killed worker is started again."""
    s = cantilever(tmp_path)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9)
    s.run("add_analysis", name="Modal", type="modal")
    s.run("add_support", analysis="Modal", kind="fixed", selection="Root")
    s.run("set_settings", analysis="Modal", modes=4)
    s.run("solve", analysis="Static")
    s.run("solve", analysis="Modal")
    modal = s.results("Modal")
    assert {"K", "analysis"} <= set(modal.info["reused"])
    ref = cantilever(tmp_path / "ref", in_process=True)
    ref.project = s.project
    ref.run("solve", analysis="Modal")
    assert (ref.results("Modal").frequencies == modal.frequencies).all()
    s._worker.kill()
    s._worker.wait()
    s.run("add_load", analysis="Static", case="Down", kind="pressure", selection="Tip", value=0.1)
    assert s.run("solve", analysis="Static")["cases"]["Down"]["equilibrium"] < 1e-8


def test_a_link_needs_a_source_of_the_named_type():
    """A response analysis takes its basis only from a `modal` or `shell_modal` analysis (not from a twod_modal or a static one)."""
    from feab.app.session import CommandError
    s = Session()
    s.run("add_analysis", name="S", type="static")
    s.run("add_analysis", name="SM", type="twod_modal", kind="plane_stress")
    s.run("add_analysis", name="H", type="harmonic")
    for src in ("S", "SM"):
        with pytest.raises(CommandError, match="needs a modal \\| shell_modal analysis"):
            s.run("link_analysis", analysis="H", role="basis", source=src)
    s.run("add_analysis", name="M", type="modal")
    s.run("link_analysis", analysis="H", role="basis", source="M")


def test_close_removes_the_temporary_folder_but_never_a_given_one(tmp_path):
    s = Session(in_process=True)                   # no workdir: the session makes (and owns) a temporary folder
    own = s.workdir
    assert own.is_dir() and own.name.startswith("feab_")
    s.close()
    assert not own.exists()
    s.close()                                      # harmless the second time
    given = tmp_path / "given"
    with Session(workdir=given, in_process=True) as t:
        assert t.workdir == given
        (given / "result.txt").write_text("keep", encoding="utf-8")
    assert (given / "result.txt").read_text(encoding="utf-8") == "keep"


def test_close_stops_the_compute_worker(tmp_path):
    s = Session()
    w = s._start_worker()
    assert w.poll() is None and (s.workdir / "worker.log").is_file()
    s.close()
    assert w.poll() is not None and s._worker is None and not s.workdir.exists()
    keep = Session(workdir=tmp_path / "w")         # a folder of the caller stays, the worker still ends
    w = keep._start_worker()
    keep.close()
    assert w.poll() is not None and (tmp_path / "w" / "worker.log").is_file()


def test_the_command_line_leaves_no_temporary_folder(tmp_path, monkeypatch, capsys):
    import tempfile
    from feab.cli import main
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    assert main(["features"]) == 0 and "fixed" in capsys.readouterr().out
    assert not list(tmp_path.glob("feab_*"))


def test_read_access_of_the_front_ends(tmp_path):
    """What the window and the report read (see tests/test_architecture.py): a copy of the project, the plan of a solve, the
    objects of the cache for the progress of a job; none of it changes the session."""
    s = cantilever(tmp_path, in_process=True)
    s.run("add_analysis", name="Frame", type="frame_static")
    s.run("add_analysis", name="Heat", type="heat")
    p = s.project_data()
    assert p is not s.project and [a.name for a in p.analyses] == [a.name for a in s.project.analyses]
    p.analyses.clear()
    p.materials.clear()
    assert len(s.project.analyses) == 3 and len(s.project.materials) == 1             # editing the copy changed nothing
    assert s.solve_order("Static") == ["Static"]
    assert s.solves_project(s.project.analysis("Frame")) and not s.solves_project(s.project.analysis("Static"))
    assert s.stored("mesh", "default") is None and s.stored("result", "Static") is None
    with pytest.raises(ValueError, match="kind"):
        s.stored("cache", "x")
    s._failed["Static"] = ("key", "boom")
    s.clear_failure("Static")
    s.clear_failure("Static")                                                             # nothing left: harmless
    assert "Static" not in s._failed
    s.stop_worker()
    s.stop_worker()                                                                       # no worker: harmless
    s.close()


def _box_session(tmp_path, monkeypatch) -> Session:
    """A 10 x 10 x 40 box solved in this process; the mesher is replaced by `box_mesh` (elements of about the mesh size)."""
    import feab.app.session as session_module
    from feab.mesh import mesh_key
    from tests.helpers import box_mesh

    def fake_generate(geometry, settings, base, _workdir):
        n = max(1, round(10.0 / settings["size"]))
        m = box_mesh((10.0, 10.0, 40.0), (n, n, 4 * n))
        m.key = mesh_key(geometry, settings, base)
        return m
    monkeypatch.setattr(session_module, "generate", fake_generate)
    s = Session(workdir=tmp_path / "work", in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 40]])
    s.run("set_mesh", size=10.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, k=50.0, alpha=12e-6)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    return s


def test_the_cached_discrete_model_never_keeps_a_replaced_mesh(tmp_path, monkeypatch):
    import gc
    import json
    import weakref
    s = _box_session(tmp_path, monkeypatch)
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="F5")
    s.run("add_load", analysis="Static", case="Pull", kind="force", selection="F6", F=[0, 100, 0])
    s.run("solve", analysis="Static")
    assert s._dm_cache is not None
    old = weakref.ref(s._dm_cache[1])
    s.run("set_mesh", size=5.0)
    s.run("mesh")                                                    # a new mesh: the model of the old one goes
    gc.collect()
    assert s._dm_cache is None and old() is None
    s.run("solve", analysis="Static")
    assert s._dm_cache is not None
    s.run("convergence", analysis="Static", levels=2, ratio=2.0)     # its finest level is no model of the session
    assert s._dm_cache is None
    assert s.run("state", analysis="Static") == "up_to_date"
    s._discrete(s.project.analysis("Static"))
    s.run("restore_project", data=json.loads(s.project.to_json()))
    assert s._dm_cache is None                                       # a new project object (undo, a design point)
    s.close()


def test_the_cached_discrete_model_follows_the_stored_results_of_its_sources(tmp_path, monkeypatch):
    """A model built while a source held an old result is not reused once the source is solved again (the key of the
    analysis is the same, the result that `_inputs` takes is not)."""
    s = _box_session(tmp_path, monkeypatch)
    s.run("add_analysis", name="Heat", type="heat")
    s.run("add_support", analysis="Heat", kind="temperature", selection="F5", value=120)
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="F5")
    s.run("add_load", analysis="Static", case="Hot", kind="temperature_field", source="Heat")
    s.run("solve", analysis="Static")
    static = s.project.analysis("Static")
    assert s._discrete(static).arrays["dT"].max() == pytest.approx(100.0)
    s.run("update_feature", analysis="Heat", domain="support", index=0, value=220)
    assert s._discrete(static).arrays["dT"].max() == pytest.approx(100.0)    # the stored (old) result of Heat
    kept = s._dm_cache
    s.run("solve", analysis="Heat")
    s._dm_cache = kept              # as if Heat had been solved without a model of its own (a result put back, a frame)
    assert s._discrete(static).arrays["dT"].max() == pytest.approx(200.0)
    s.close()


def test_every_field_of_the_project_that_changes_the_result_is_in_its_key():
    """A turned coordinate system, another layup or offset must not leave the results of the old model marked as valid."""
    import dataclasses as dc
    from feab.app.session import KEYED_FIELDS, VIEW_ONLY_FIELDS
    from feab.model import Project
    names = {f.name for f in dc.fields(Project)}
    assert KEYED_FIELDS | VIEW_ONLY_FIELDS <= names
    with Session(in_process=True) as s:
        s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
        s.run("add_material", name="Steel", E=210000.0, nu=0.3)
        s.run("add_selection", name="A", faces=[1])
        s.run("add_coordinate_system", name="CS", kind="rectangular", z=[0, 0, 1], x=[1, 0, 0])
        s.run("add_analysis", name="St", type="static")
        s.run("add_support", analysis="St", kind="displacement", selection="A", ux=0.0, csys="CS")
        s.run("add_analysis", name="Sh", type="shell_static")
        s.run("set_shell_layup", part="P1", plies=[{"material": "Steel", "thickness": 0.5, "angle": 0.0}])

        def keys():
            return [s._result_key(a) for a in s.project.analyses]
        k = [keys()]
        s.run("add_coordinate_system", name="CS", kind="rectangular", z=[0, 0, 1], x=[0, 1, 0])
        k.append(keys())
        s.run("set_shell_layup", part="P1", plies=[{"material": "Steel", "thickness": 5.0, "angle": 90.0}])
        k.append(keys())
        s.project.hidden_parts = ["P1"]
        k.append(keys())
        assert k[0][0] != k[1][0] and k[1][1] != k[2][1] and k[2] == k[3]
        s.run("add_coordinate_system", name="View", kind="cylindrical")          # nothing refers to it: only shown components
        assert keys() == k[3]


def test_save_in_another_folder_keeps_the_way_to_the_geometry(tmp_path):
    (tmp_path / "a" / "cad").mkdir(parents=True)
    f = tmp_path / "a" / "cad" / "part.step"
    f.write_text("ISO-10303-21;")
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("save", path=str(tmp_path / "a" / "p.feab.json"))
    s.run("set_geometry", kind="step", path="cad/part.step")
    s.run("save", path=str(tmp_path / "b" / "c" / "p.feab.json") if (tmp_path / "b" / "c").mkdir(parents=True) is None else "")
    g = s.project.geometry
    assert g.path == "../../a/cad/part.step" and (s.base / g.path).resolve() == f.resolve()
    s.run("save", path=str(tmp_path / "a" / "p2.feab.json"))
    assert s.project.geometry.path == "cad/part.step"
    s.close()


def test_pack_takes_geometry_files_only(tmp_path):
    from feab.app.session import CommandError
    secret = tmp_path / "secret.txt"
    secret.write_text("x")
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("save", path=str(tmp_path / "p.feab.json"))
    s.project.geometry.kind, s.project.geometry.path = "step", str(secret)       # as in a project file from elsewhere
    with pytest.raises(CommandError, match="no geometry file"):
        s.run("pack_project")
    s.close()


def test_a_curve_times_the_ambient_temperature_is_doubtful_at_zero(tmp_path):
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
    s.run("add_selection", name="Top", plane={"point": [0, 0, 10], "normal": [0, 0, 1]})
    s.run("add_analysis", name="H", type="transient_heat")

    def codes(**fields):
        s.project.analysis("H").supports.clear()
        s.run("add_support", analysis="H", kind="radiation", selection="Top", emissivity=0.8, **fields)
        return [i["code"] for i in s.run("check_setup", analysis="H")]
    ramp, table = {"shape": "ramp", "duration": 5.0}, {"shape": "table", "points": [[0, 0.5], [9, 1.0]]}
    assert "ambient_curve" in codes(ambient=-270.0, curve=ramp)
    assert "ambient_curve" not in codes(ambient=-270.0, curve=table)
    assert "ambient_curve" not in codes(ambient=1.0, curve={"shape": "table", "points": [[0, 0.0], [9, -200.0]]})
    s.close()
