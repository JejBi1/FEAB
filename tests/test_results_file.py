"""Results file (feab/app/results_file.py): solve on one computer, open the results on another without solving again;
refused for another FEAB version, results of another state of the project are not taken."""
import json
import zipfile

import numpy as np
import pytest

from feab.app import CommandError, Session
from feab.app import results_file as rf


def project(tmp_path):
    s = Session(workdir=tmp_path / "w1", in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 20, 200]])
    s.run("set_mesh", size=10.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    s.run("add_selection", name="Tip", plane={"point": [0, 0, 200], "normal": [0, 0, 1]})
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Root")
    s.run("add_load", analysis="Static", case="Down", kind="force", selection="Tip", F=[0, -100, 0])
    s.run("add_analysis", name="Modal", type="modal")
    s.run("add_support", analysis="Modal", kind="fixed", selection="Root")
    s.run("set_settings", analysis="Modal", modes=3)
    s.run("save", path=str(tmp_path / "beam.feab.json"))
    return s


def _rewrite_manifest(path, **changes):
    with zipfile.ZipFile(path) as z:
        files = {n: z.read(n) for n in z.namelist()}
    man = json.loads(files["manifest.json"])
    man.update(changes)
    files["manifest.json"] = json.dumps(man).encode()
    with zipfile.ZipFile(path, "w") as z:
        for n, b in files.items():
            z.writestr(n, b)


def test_code_digest_ignores_line_ends_and_the_window(tmp_path):
    for d, eol in (("a", b"\n"), ("b", b"\r\n")):
        for sub in ("feab/kernel", "feab/ui", "feab_plugins"):
            (tmp_path / d / sub).mkdir(parents=True)
        (tmp_path / d / "feab/kernel/k.py").write_bytes(b"x = 1" + eol + b"y = 2" + eol)
        (tmp_path / d / "feab_plugins/p.py").write_bytes(b"z = 3" + eol)
        (tmp_path / d / "feab/ui/w.py").write_bytes(b"window" + eol * (2 if d == "b" else 1))
    a, b = rf.code_digest(tmp_path / "a"), rf.code_digest(tmp_path / "b")
    assert a == b and len(a) == 20
    (tmp_path / "b/feab/kernel/k.py").write_bytes(b"x = 2\n")
    rf.code_digest.cache_clear()
    assert rf.code_digest(tmp_path / "b") != a
    assert rf.code_digest() == rf.code_digest(rf._ROOT)


def test_results_go_to_another_session_without_solving(tmp_path):
    s = project(tmp_path)
    with pytest.raises(CommandError, match="no analysis is up to date"):
        s.run("save_results")
    static = s.run("solve", analysis="Static")
    out = s.run("save_results")
    assert out["path"] == str(tmp_path / "beam.feabres") and out["analyses"] == ["Static"]
    assert out["skipped"] == ["Modal"] and out["meshes"] == ["default"]
    s.run("solve", analysis="Modal")
    assert s.run("save_results")["analyses"] == ["Static", "Modal"]
    s.close()

    t = Session(workdir=tmp_path / "w2", in_process=True)
    t.run("open", path=str(tmp_path / "beam.feab.json"))
    t.run("set_memory_budget", gb=3.0)                 # another budget here: the results are still those of the project
    got = t.run("load_results")
    assert got["analyses"] == ["Static", "Modal"] and got["stale"] == [] and got["warnings"] == []
    assert t.run("state", analysis="Static") == "up_to_date" and t.run("state", analysis="Modal") == "up_to_date"
    assert t.run("summary", analysis="Static") == static
    assert np.array_equal(t.results("Static").U, s.results("Static").U)
    assert t.mesh_object().key == s.mesh_object().key
    t.run("result_overview", analysis="Static")        # the post-processing works on the loaded mesh
    t.close()

    u = Session(workdir=tmp_path / "w3", in_process=True)  # the project changed after the solve: that result is not taken
    u.run("open", path=str(tmp_path / "beam.feab.json"))
    u.run("add_load", analysis="Static", case="Down", kind="force", selection="Tip", F=[0, -200, 0])
    got = u.run("load_results")
    assert got["analyses"] == ["Modal"] and got["stale"] == ["Static"]
    assert u.run("state", analysis="Static") == "needs_update"
    u.run("remove_analysis", name="Modal")
    assert u.run("load_results")["missing"] == ["Modal"]
    u.run("set_mesh", size=8.0)                         # another mesh: nothing of the file fits
    got = u.run("load_results")
    assert got["analyses"] == [] and got["stale_meshes"] == ["default"] and got["stale"] == ["Static"]
    u.close()


def test_another_version_is_refused(tmp_path):
    s = project(tmp_path)
    s.run("solve", analysis="Static")
    f = tmp_path / "other.feabres"
    s.run("save_results", path=str(f))
    _rewrite_manifest(f, code_digest="0" * 20)
    with pytest.raises(CommandError, match="same version"):
        s.run("load_results", path=str(f))
    got = s.run("load_results", path=str(f), other_version=True)
    assert got["analyses"] == ["Static"] and "loaded although" in got["warnings"][0]
    _rewrite_manifest(f, format=99)
    with pytest.raises(CommandError, match="format 99"):
        s.run("load_results", path=str(f), other_version=True)
    (tmp_path / "junk.feabres").write_text("no zip")
    with pytest.raises(CommandError, match="not a readable results file"):
        s.run("load_results", path=str(tmp_path / "junk.feabres"))
    with pytest.raises(CommandError, match="does not exist"):
        s.run("load_results", path=str(tmp_path / "none.feabres"))
    s.close()


def test_command_line_saves_the_results_also_after_a_failure(tmp_path, capsys):
    from feab.cli import main
    s = project(tmp_path)
    s.run("add_analysis", name="Broken")             # no support: fails
    s.run("add_load", analysis="Broken", case="C", kind="force", selection="Tip", F=[1, 0, 0])
    s.run("save")
    s.close()
    rc = main(["run", str(tmp_path / "beam.feab.json"), "--in-process", "--save-results"])
    out = json.loads(capsys.readouterr().out)
    assert rc == 1 and "error" in out["analyses"]["Broken"] and "cases" in out["analyses"]["Static"]
    assert out["results_file"]["analyses"] == ["Static", "Modal"] and out["results_file"]["skipped"] == ["Broken"]
    assert (tmp_path / "beam.feabres").is_file()


def test_a_packed_project_solves_elsewhere_and_its_results_fit_at_home(tmp_path, capsys):
    """pack_project -> `feab run <zip> --save-results` in another folder -> load_results beside the project at home: the
    STEP file lies in another place there, the keys of the mesh and of the results are the same."""
    from feab.cli import main
    home = tmp_path / "home"
    (home / "cad").mkdir(parents=True)
    (home / "proj").mkdir()
    step = rf._ROOT / "examples" / "benchmarks" / "nafems_le10.step"
    (home / "cad" / "plate.step").write_bytes(step.read_bytes())
    s = Session(workdir=tmp_path / "w1", in_process=True)
    s.run("save", path=str(home / "proj" / "plate.feab.json"))
    s.run("set_geometry", kind="step", path=str(home / "cad" / "plate.step"))   # an absolute path, outside the project
    s.run("set_mesh", size=120.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    s.run("add_analysis", name="Modal", type="modal")
    s.run("set_settings", analysis="Modal", modes=2)
    detail = rf._ROOT / "examples" / "benchmarks" / "nafems_le11.step"         # a named mesh with its own geometry
    (home / "cad" / "detail.step").write_bytes(detail.read_bytes())
    s.run("add_mesh", name="detail", size=100.0, geometry={"kind": "step", "path": str(home / "cad" / "detail.step")})
    s.run("add_analysis", name="ModalD", type="modal", mesh="detail")
    s.run("set_settings", analysis="ModalD", modes=2)
    s.run("save")
    packed = s.run("pack_project")
    assert packed["path"] == str(home / "proj" / "plate.feabpack.zip")
    assert packed["files"] == ["geometry/plate.step", "geometry/detail.step"]
    assert s.project.geometry.path == str(home / "cad" / "plate.step")            # the project here is unchanged

    server = tmp_path / "server"
    server.mkdir()
    zp = server / "plate.feabpack.zip"
    zp.write_bytes((home / "proj" / "plate.feabpack.zip").read_bytes())
    assert main(["run", str(zp), "--in-process", "--save-results", "--memory-gb", "4"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["results_file"]["path"] == str(server / "plate" / "plate.feabres")
    (home / "proj" / "plate.feabres").write_bytes((server / "plate" / "plate.feabres").read_bytes())

    got = s.run("load_results")
    assert got["analyses"] == ["Modal", "ModalD"] and got["stale"] == [] and got["stale_meshes"] == []
    assert s.run("state", analysis="ModalD") == "up_to_date" and sorted(got["meshes"]) == ["default", "detail"]
    s.close()


def test_a_replaced_mesh_drops_the_results_solved_here_on_the_old_one(tmp_path):
    s = project(tmp_path)
    s.run("solve", analysis="Static")
    s.run("save_results")                                  # the file holds Static only
    s.close()
    t = Session(workdir=tmp_path / "w2", in_process=True)
    t.run("open", path=str(tmp_path / "beam.feab.json"))
    t.run("solve", analysis="Modal")                       # solved here on this session's mesh
    same = t.mesh_object()
    got = t.run("load_results")                            # the same Gmsh here: the same mesh, nothing replaced
    assert got["analyses"] == ["Static"] and got["meshes"] == [] and got["dropped"] == []
    assert t.mesh_object() is same and t.run("state", analysis="Modal") == "up_to_date"
    same.nodes = same.nodes.copy()                         # as if Gmsh of another computer had numbered it otherwise
    same.nodes[[0, 1]] = same.nodes[[1, 0]]
    got = t.run("load_results")
    assert got["meshes"] == ["default"] and got["dropped"] == ["Modal"] and t.mesh_object() is not same
    assert t.run("state", analysis="Modal") == "needs_update" and t.run("state", analysis="Static") == "up_to_date"
    t.close()


def test_a_damaged_results_file_is_a_command_error(tmp_path):
    s = project(tmp_path)
    s.run("solve", analysis="Static")
    f = s.run("save_results")["path"]
    with zipfile.ZipFile(f) as z:
        man = json.loads(z.read("manifest.json"))
    with zipfile.ZipFile(f, "w") as z:                      # the manifest names a result file the ZIP does not hold
        z.writestr("manifest.json", json.dumps(man))
    with pytest.raises(CommandError, match="not a readable results file"):
        s.run("load_results")
    with zipfile.ZipFile(f, "w") as z:                      # valid JSON of another layout
        z.writestr("manifest.json", "[]")
    with pytest.raises(CommandError, match="not that of a results file"):
        s.run("load_results")
    s.close()


def test_the_arrays_of_all_members_count_together(tmp_path, monkeypatch):
    s = project(tmp_path)
    s.run("solve", analysis="Static")
    f = s.run("save_results")["path"]
    sizes = []
    real = rf._check_npz
    monkeypatch.setattr(rf, "_check_npz", lambda *a: sizes.append(real(*a)) or sizes[-1])
    s.run("load_results")                                  # as saved: fine
    assert len(sizes) == 2                                 # the mesh and the result
    monkeypatch.setattr(rf, "_check_members", lambda *a: None)
    monkeypatch.setattr(rf, "MAX_RATIO", 0)
    monkeypatch.setattr(rf, "BIG", max(sizes))             # each member within, together over
    with pytest.raises(CommandError, match="GB of arrays"):
        s.run("load_results", path=f)
    monkeypatch.undo()
    from feab.mesh import Mesh

    def broken(path):
        raise MemoryError
    monkeypatch.setattr(Mesh, "load", broken)
    with pytest.raises(CommandError, match="not a readable results file .MemoryError"):
        s.run("load_results")
    s.close()


def test_unpacking_refuses_entries_outside_the_folder(tmp_path):
    bad = tmp_path / "bad.feabpack.zip"
    with zipfile.ZipFile(bad, "w") as z:
        z.writestr("p.feab.json", "{}")
        z.writestr("/".join(["..", "evil.txt"]), "x")
    with pytest.raises(CommandError, match="outside the folder"):
        rf.unpack_project(bad)
    assert not (tmp_path / "evil.txt").exists()
    two = tmp_path / "two.zip"
    with zipfile.ZipFile(two, "w") as z:
        z.writestr("a.feab.json", "{}")
        z.writestr("b.feab.json", "{}")
    with pytest.raises(CommandError, match="found 2"):
        rf.unpack_project(two)
    assert rf.project_stem(bad) == "bad" and rf.project_stem(tmp_path / "x.feab.json") == "x"


def test_the_mesh_key_follows_the_file_content_not_its_place(tmp_path):
    from feab.mesh import mesh_key
    step = (rf._ROOT / "examples" / "benchmarks" / "nafems_le10.step").read_bytes()
    (tmp_path / "a").mkdir()
    (tmp_path / "a" / "x.step").write_bytes(step)
    (tmp_path / "y.step").write_bytes(step)
    k1 = mesh_key({"kind": "step", "path": "a/x.step"}, {"size": 5}, tmp_path)
    assert k1 == mesh_key({"kind": "step", "path": str(tmp_path / "y.step")}, {"size": 5}, tmp_path)
    (tmp_path / "y.step").write_bytes(step + b"\n")
    assert k1 != mesh_key({"kind": "step", "path": "y.step"}, {"size": 5}, tmp_path)
