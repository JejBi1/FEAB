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
    """A response analysis takes its basis only from a `modal` analysis (not from a shell_modal or a static one)."""
    from feab.app.session import CommandError
    s = Session()
    s.run("add_analysis", name="S", type="static")
    s.run("add_analysis", name="SM", type="shell_modal")
    s.run("add_analysis", name="H", type="harmonic")
    for src in ("S", "SM"):
        with pytest.raises(CommandError, match="needs a modal analysis"):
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
