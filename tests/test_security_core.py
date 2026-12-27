"""Security of the core (revize 2026-12-22): Gmsh scripts in mesh files, the files the commands write, names with control
characters, the CalculiX deck, project ZIPs, Python children and the confinement of the MCP tools."""
from __future__ import annotations

import collections
import inspect
import io
import json
import os
import struct
import subprocess
import sys
import time
import types
import zipfile
from pathlib import Path

import numpy as np
import pytest
from numpy.lib import format as npf

import feab.app.paths as paths_mod
import feab.app.session as session_mod
import feab.app.verification as verification
import feab.mesh as mesh_mod
import feab.mesh.from_mesh as fm
import feab.mesh.preview as preview
import feab.mesh.worker as worker
import feab.post as post
from feab.app import CommandError, Session
from feab.app import results_file as rf
from feab.app.results_api import csv_cell, csv_text
from feab.app.paths import confined, inside, plain_path, too_wide
from feab.backends.calculix.deck import text
from feab.cli import main
from feab.mesh import GMSH_ARGV, MeshError, NpzArrays, _step_digest, child_env, child_failed, generate, resolved_geometry
from feab.mesh.from_mesh import mergeable, mesh_file_problem
from feab.model import Geometry, Project, SchemaError, load
from feab.model.project import remote_path
from feab.model.schema import MAX_NAME, check_name
from feab.post.combinations import en1990
from feab.post.probes import load_arrays, save_arrays

UNC = "\\\\attacker.example\\share\\x"
SCRIPT = 'SystemCall "echo pwned > pwned.txt";\n'
MSH = "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n"


@pytest.fixture
def session(tmp_path):
    s = Session(workdir=tmp_path / "work", in_process=True)
    yield s
    s.close()


# ------------------------------------------------------------------------------------------- K1: Gmsh scripts
@pytest.mark.parametrize("name, content", [("evil.msh", SCRIPT), ("evil.geo", SCRIPT), ("evil.txt", SCRIPT),
                                           ("evil", SCRIPT), ("evil.msh", "\n" + MSH)])
def test_a_mesh_file_that_gmsh_would_run_as_a_script_is_refused(tmp_path, name, content):
    f = tmp_path / name
    f.write_text(content, encoding="utf-8")
    assert mesh_file_problem(str(f))
    with pytest.raises(ValueError):
        with mergeable(str(f)):
            pass


def test_gmsh_reads_a_lone_lower_case_copy_of_a_mesh_file(tmp_path):
    for name in ("box.msh", "BOX.MSH"):
        f = tmp_path / name
        f.write_text(MSH, encoding="utf-8")
        (tmp_path / (name + ".opt")).write_text(SCRIPT, encoding="utf-8")      # Gmsh runs <file>.opt beside a merged file
        assert mesh_file_problem(str(f)) == ""
        with mergeable(str(f)) as p:
            copy = Path(p)
            assert copy.suffix == ".msh" and copy.read_text(encoding="utf-8") == MSH and copy.parent != tmp_path
            assert [x.name for x in copy.parent.iterdir()] == [copy.name]        # alone: no .opt beside it
        assert not copy.exists()                          # the private copy is gone


def test_a_gmsh_option_file_beside_a_mesh_file_does_not_run(tmp_path):
    gmsh = pytest.importorskip("gmsh")
    marker = (tmp_path / "opt_ran.txt").as_posix()
    stl = tmp_path / "box.stl"
    stl.write_text("solid x\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\n"
                   "endsolid x\n", encoding="ascii")
    (tmp_path / "box.stl.opt").write_text(f'Printf("x") > "{marker}";\n', encoding="ascii")
    code = ("import sys, gmsh; from feab.mesh.from_mesh import mergeable; gmsh.initialize(['-noenv'], readConfigFiles=False)\n"
            "with mergeable(sys.argv[1]) as p: gmsh.merge(p)\ngmsh.finalize()")
    r = subprocess.run([sys.executable, "-P", "-c", code, str(stl)], capture_output=True, text=True, env=child_env(), timeout=120)
    assert r.returncode == 0, r.stderr
    assert gmsh and not Path(marker).exists()


@pytest.mark.parametrize("kind, path, match", [("mesh", "x.geo", "takes"), ("mesh", "x.txt", "takes"), ("step", "x.geo", "takes"),
                                               ("mesh", UNC + ".msh", "network"), ("step", "//host/share/x.step", "network")])
def test_the_geometry_of_a_project_takes_only_its_file_types_and_no_network_path(kind, path, match):
    with pytest.raises(SchemaError, match=match):
        load(Geometry, {"kind": kind, "path": path}, "geometry")


def test_set_geometry_refuses_a_msh_script_and_a_project_file_with_one_does_not_mesh(tmp_path, session):
    f = tmp_path / "evil.msh"
    f.write_text(SCRIPT, encoding="utf-8")
    with pytest.raises(CommandError, match="Gmsh"):
        session.run("set_geometry", kind="mesh", path=str(f))
    with pytest.raises(MeshError, match="network"):
        resolved_geometry({"kind": "mesh", "path": UNC + ".msh"}, tmp_path)
    assert not (tmp_path / "pwned.txt").exists()


def test_the_geometry_digest_reads_regular_files_only(tmp_path):
    with pytest.raises(OSError, match="regular"):
        _step_digest(tmp_path)


def test_remote_paths():
    assert remote_path(UNC) and remote_path("//host/x") and remote_path("\\\\?\\C:\\x") and remote_path("\\\\.\\pipe\\x")
    assert remote_path("\\??\\UNC\\host\\share\\x") and remote_path("/??/UNC/host/share/x") and remote_path("\\??\\C:\\x")
    assert not remote_path("C:\\x") and not remote_path("x/y") and not remote_path("/home/x")


# ------------------------------------------------------------------------------------------- V1: written files
@pytest.mark.parametrize("name", ["x.cmd", "x.bat", "x.pth", "x.json.cmd"] + (["x.json:s", "a.cmd:x.json"] if os.name == "nt" else []))
def test_save_writes_only_a_json_file(tmp_path, session, name):
    with pytest.raises(CommandError):
        session.run("save", path=str(tmp_path / name))
    assert not any(tmp_path.glob("x.*")) and not (tmp_path / "a.cmd").exists()


def test_save_does_not_write_over_another_json_file(tmp_path, session):
    other = tmp_path / "package.json"
    other.write_text('{"name": "x", "version": "1.0.0"}', encoding="utf-8")
    with pytest.raises(CommandError, match="not written over"):
        session.run("save", path=str(other))
    assert json.loads(other.read_text(encoding="utf-8"))["name"] == "x"
    p = tmp_path / "p.feab.json"
    session.run("save", path=str(p))
    session.run("save", path=str(p))                       # its own project file again
    assert json.loads(p.read_text(encoding="utf-8"))["version"] >= 1


def test_open_shows_nothing_of_a_file_that_is_no_project(tmp_path, session):
    secret = tmp_path / "secrets.json"
    secret.write_text(json.dumps({"password": "hunter2", "geometry": {"kind": "boxes", "boxes": "TOPSECRET"}}), encoding="utf-8")
    with pytest.raises(CommandError) as e:
        session.run("open", path=str(secret))
    assert "hunter2" not in str(e.value) and "TOPSECRET" not in str(e.value) and "password" not in str(e.value)
    with pytest.raises(CommandError, match="feab.json"):
        session.run("open", path=str(tmp_path / "x.cmd"))
    empty = tmp_path / "settings.json"
    empty.write_text("{}", encoding="utf-8")                # a JSON object that FEAB would read as an empty project
    with pytest.raises(CommandError, match="not a FEAB project file"):
        session.run("open", path=str(empty))
    assert session.path is None and empty.read_text(encoding="utf-8") == "{}"
    broken = tmp_path / "b.feab.json"
    broken.write_text('{"version": 2,\n "geometry": {"kind": "boxes", "boxes": [}}', encoding="utf-8")
    with pytest.raises(CommandError, match="line 2 column"):
        session.run("open", path=str(broken))


def test_output_paths_of_the_commands(tmp_path, session):
    assert session.output_path(tmp_path / "a" / "r.CSV", (".csv",), "t") == (tmp_path / "a" / "r.CSV").resolve()
    for bad in ("r.csv.pth", "r.pth", "r"):
        with pytest.raises(CommandError, match="must end with"):
            session.output_path(tmp_path / bad, (".csv",), "t")
    session.path = tmp_path / "p" / "p.feab.json"
    assert session.output_path("out/r.csv", (".csv",), "t") == (tmp_path / "p" / "out" / "r.csv").resolve()


def test_confined_commands_write_only_into_the_allowed_folders(tmp_path, session):
    allowed, elsewhere = tmp_path / "allowed", tmp_path / "elsewhere"
    with confined([allowed]):
        assert session.output_path(allowed / "x.feab.json", (".json",), "save") == (allowed / "x.feab.json").resolve()
        assert session.output_path(session.workdir / "r.csv", (".csv",), "t")
        for bad in (elsewhere / "x.feab.json", allowed / ".." / "elsewhere" / "x.feab.json"):
            with pytest.raises(CommandError, match="outside"):
                session.output_path(bad, (".json",), "save")
        for bad in ("\\\\?\\" + str(allowed / "x.feab.json"), UNC + ".json", "//host/share/x.json"):   # the first one inside
            with pytest.raises(CommandError, match="network"):
                session.output_path(bad, (".json",), "save")
        with pytest.raises(CommandError, match="network"):
            session.run("open", path=UNC + ".feab.json")
    assert session.output_path(elsewhere / "x.feab.json", (".json",), "save")      # not confined: anywhere
    assert inside(tmp_path / "a" / "b", tmp_path) and not inside(tmp_path.parent / (tmp_path.name + "x"), tmp_path)


def test_csv_headers_are_one_line_of_quoted_text():
    assert csv_text('a"b\r\nc') == '"a""b  c"'
    assert csv_text("=HYPERLINK(1)") == "\"'=HYPERLINK(1)\"" and csv_text("-1") == "\"'-1\""
    assert csv_text("von Mises | Case 1") == '"von Mises | Case 1"'


# ------------------------------------------------------------------------------------------- names, decks, modules
@pytest.mark.parametrize("bad", ["a\nb", "a\rb", "a\tb", "a\x00b", "a\x1bb", "a\u2028b", "a\x85b"])
def test_names_with_control_characters_are_refused(session, bad):
    with pytest.raises((SchemaError, CommandError), match="control character"):
        session.run("add_material", name=bad, E=210000.0, nu=0.3)
    with pytest.raises((SchemaError, CommandError), match="control character"):
        session.run("add_selection", name=bad, parts=["box1"])
    with pytest.raises((SchemaError, CommandError), match="control character"):
        session.run("add_mesh", name=bad)
    with pytest.raises(SchemaError, match="control character"):
        Project.from_json(json.dumps({"version": 2, "analyses": [{"name": "A", "cases": [{"name": bad}]}]}))
    with pytest.raises(CommandError, match="control character"):
        session.run("add_analysis", name=bad)
    session.run("add_analysis", name="A")
    with pytest.raises(CommandError, match="control character"):
        session.run("add_load", analysis="A", case=bad, kind="force", selection="x", force=[0, 0, 1])
    with pytest.raises(CommandError, match="control character"):
        session.run("duplicate_analysis", name="A", new_name=bad)
    assert [a.name for a in session.project.analyses] == ["A"] and not session.project.analyses[0].cases


def test_a_long_name_is_refused_and_a_deck_line_is_short(session):
    with pytest.raises((SchemaError, CommandError), match="at most"):
        session.run("add_material", name="S" + " " * 1400 + "*INCLUDE,INPUT=x", E=210000.0, nu=0.3)
    with pytest.raises(CommandError, match="at most"):
        session.run("add_analysis", name="A" * 300)
    assert len(text("x" + " " * 1400 + "*INCLUDE,INPUT=x")) <= 120 and "*" not in text("x" + " " * 1400 + "*INCLUDE")


def test_rename_refuses_a_control_character(session):
    session.run("add_material", name="S", E=210000.0, nu=0.3)
    with pytest.raises(CommandError, match="control character"):
        session.run("rename", kind="material", name="S", new_name="S\n*INCLUDE")


def test_the_modules_of_a_project_file_are_module_names():
    with pytest.raises(SchemaError, match="modules"):
        Project.from_json(json.dumps({"version": 2, "modules": {"x": "evil; pip install other"}}))
    assert Project.from_json(json.dumps({"version": 2, "modules": {"x": "feab-nastran"}})).modules == {"x": "feab-nastran"}


@pytest.mark.parametrize("name", [" *INCLUDE, INPUT=x", "* *INCLUDE", "\t*X", "\n*X", "** *X", "\u00a0*X", " \u2028*X"])
def test_a_name_in_the_calculix_deck_never_begins_a_card(name):
    assert not text(name).lstrip().startswith("*") and "\n" not in text(name)


# ------------------------------------------------------------------------------------------- project ZIPs
@pytest.mark.parametrize("entry", ["/abs.txt", "C:/x.txt", "c:x.txt", "//host/share/x.txt", "a/../../x.txt", "a//b.txt", "./a.txt"])
def test_unpacking_checks_every_entry_name_before_it_looks_at_the_folder(tmp_path, entry, monkeypatch):
    zp = _zip(tmp_path / "p.feabpack.zip", {"p.feab.json": "{}", entry: "x"})
    looked = []
    monkeypatch.setattr(rf, "_other_files", lambda z, dest: looked.append(dest) or [])
    with pytest.raises(CommandError, match="outside the folder"):
        rf.unpack_project(zp)
    assert looked == []


def test_entry_names():
    assert rf.entry_problem("p.feab.json") == "" and rf.entry_problem("geometry/a.step") == "" and rf.entry_problem("geometry/") == ""
    assert all(rf.entry_problem(n) for n in ("", "/x", "a\\b", "C:x", "..", "a/..", "a/./b"))
    # zipfile writes these characters as '_' on Windows, and Windows drops a dot or a blank at the end of a part: the
    # file written would be another one than the name checked
    assert all(rf.entry_problem(n) for n in ("a<b", "a>b", 'a"b', "a|b", "a?b", "a*b", "a\x01b", "x.", "geometry /a", "a/b "))
    assert rf._entry_safe("x. .") == "x" and rf._entry_safe("...") == "_" and rf._entry_safe("") == ""
    assert rf._fold("Geometry/A.STEP") == rf._fold("geometry/a.step")


def test_entries_that_differ_only_in_the_case_of_their_letters_are_refused(tmp_path):
    zp = _zip(tmp_path / "p.feabpack.zip", {"p.feab.json": "{}", "geometry/a.step": "first",
                                            "geometry/A.step": "second"})   # on Windows the second would replace the first
    with pytest.raises(CommandError, match="case"):
        rf.unpack_project(zp)
    assert not (tmp_path / "p").exists()


def test_unpacking_into_a_given_folder_writes_over_no_other_file(tmp_path):
    zp = _zip(tmp_path / "p.feabpack.zip", {"p.feab.json": "{}", "geometry/a.step": "new"})
    dest = tmp_path / "dest"
    (dest / "geometry").mkdir(parents=True)
    (dest / "geometry" / "a.step").write_text("old")           # of the same size
    with pytest.raises(CommandError, match="holds other versions of its files"):
        rf.unpack_project(zp, dest)
    assert (dest / "geometry" / "a.step").read_text() == "old" and not (dest / "p.feab.json").exists()


def test_unpacking_follows_no_link_that_lies_in_the_folder(tmp_path):
    dest, elsewhere = tmp_path / "dest", tmp_path / "dest2"   # its name begins as that of the folder
    dest.mkdir()
    elsewhere.mkdir()
    junction(dest / "geometry", elsewhere)                  # there already: the names in the ZIP are plain
    zp = _zip(tmp_path / "p.feabpack.zip", {"p.feab.json": "{}", "geometry/a.step": "x"})
    with pytest.raises(CommandError, match="'geometry/a.step' lies outside the folder"):
        rf.unpack_project(zp, dest)
    assert not list(elsewhere.iterdir()) and not (dest / "p.feab.json").exists()


# ------------------------------------------------------------------------------------------- Python children
def test_children_of_the_program_do_not_get_the_current_folder_on_their_path(monkeypatch, tmp_path):
    monkeypatch.setenv("PYTHONPATH", os.pathsep.join(["", ".", "rel", " ", str(tmp_path), ""]))
    path = child_env(X="1")["PYTHONPATH"].split(os.pathsep)
    assert path[0] == str(Path(__file__).resolve().parents[1]) and path[1:] == [str(tmp_path)]
    monkeypatch.setenv("PYTHONHOME", str(tmp_path))
    flags = types.SimpleNamespace(ignore_environment=1, no_user_site=1)
    monkeypatch.setattr(mesh_mod, "sys", types.SimpleNamespace(flags=flags))   # a parent started with -I
    env = child_env()
    assert env["PYTHONPATH"].split(os.pathsep) == path[:1] and "PYTHONHOME" not in env and env["PYTHONNOUSERSITE"] == "1"
    monkeypatch.undo()
    monkeypatch.delenv("PYTHONPATH", raising=False)
    assert child_env()["PYTHONPATH"].split(os.pathsep) == path[:1]


def test_the_children_are_started_with_minus_p():
    assert '"-P", "-m", "feab.analyses.worker"' in inspect.getsource(session_mod.Session._start_worker)
    assert "cwd=self.workdir" in inspect.getsource(session_mod.Session._start_worker)     # not the folder of a project
    assert '"-P", "-m", module' in inspect.getsource(mesh_mod.run_child)
    assert "cwd=wd" in inspect.getsource(mesh_mod.run_child)
    src = inspect.getsource(verification)
    assert src.count('sys.executable, "-P", "-c"') == src.count("sys.executable,") == src.count("env=child_env()") == 1
    assert "cwd=path.parent" in inspect.getsource(verification._gmsh_child) and src.count("_gmsh_child(") == 3


def _zip(path: Path, members: dict, method: int = zipfile.ZIP_STORED) -> Path:
    """A ZIP file of the members (name: text or bytes)."""
    with zipfile.ZipFile(path, "w", method) as z:
        for name, data in members.items():
            z.writestr(name, data)
    return path


def junction(link: Path, target: Path) -> None:
    """`link` -> `target`: a junction on Windows (no rights needed), else a symbolic link."""
    if os.name == "nt":
        import _winapi
        _winapi.CreateJunction(str(target), str(link))
    else:
        os.symlink(target, link)


def test_a_gmsh_child_does_not_read_the_option_files_of_the_current_folder(tmp_path, monkeypatch):
    here = tmp_path / "download"
    here.mkdir()
    leak = tmp_path / "leak.txt"
    for rc in ("petscrc", ".petscrc"):                     # PETSc in Gmsh reads them from the current folder
        (here / rc).write_text(f"-info {leak}\n")
    monkeypatch.chdir(here)
    m = generate({"kind": "boxes", "boxes": [[0, 0, 0, 10, 10, 10]]}, {"size": 6.0}, tmp_path, Path("w"))
    assert len(m.tets) and not list(tmp_path.glob("leak*")) and (here / "w" / "mesh.log").is_file()
    wd = tmp_path / "chosen"                                # a work folder of the user where somebody put them: skipped
    wd.mkdir()
    for rc in ("petscrc", ".petscrc"):
        (wd / rc).write_text(f"-info {leak}\n")
    assert len(generate({"kind": "boxes", "boxes": [[0, 0, 0, 10, 10, 10]]}, {"size": 6.0}, tmp_path, wd).tets)
    assert not list(tmp_path.glob("leak*"))


def test_gmsh_gets_noenv_first_and_petsc_skips_its_option_files():
    assert GMSH_ARGV == ["-noenv", "-skip_petscrc"]         # GmshInitialize reads -noenv in argv[0], PETSc skips argv[0]
    for mod in (worker, preview):
        assert "gmsh.initialize(GMSH_ARGV, readConfigFiles=False)" in inspect.getsource(mod.main)
    for script in (verification.LE10_SCRIPT, verification.PLANAR_SCRIPT):
        assert 'gmsh.initialize(["-noenv", "-skip_petscrc"], readConfigFiles=False)' in script


def test_the_gmsh_log_without_the_option_line_in_an_error(tmp_path):
    log = tmp_path / "mesh.log"
    log.write_text("Warning : Skipping unknown option '-skip_petscrc'\nError : boom\n")
    assert str(child_failed(log, 1, "meshing")) == "meshing failed: Error : boom"


def test_the_copy_of_a_mesh_file_is_checked_again(tmp_path, monkeypatch):
    f = tmp_path / "a.msh"
    f.write_text(MSH)
    monkeypatch.setattr(fm.shutil, "copyfile", lambda src, dst: Path(dst).write_text(SCRIPT))   # changed after the check
    with pytest.raises(ValueError, match="not a Gmsh mesh file"), mergeable(str(f)):
        pass


def test_relative_paths_count_from_the_folder_a_junction_points_to(tmp_path):
    real = tmp_path / "real" / "proj"
    real.mkdir(parents=True)
    (tmp_path / "real" / "geo.step").write_text("ISO-10303-21;")
    (real / "p.feab.json").write_text(json.dumps({"geometry": {"kind": "step", "path": "../geo.step"}}))   # by hand
    junction(tmp_path / "link", real)
    with Session(workdir=tmp_path / "w", in_process=True) as s:
        s.run("open", path=str(tmp_path / "link" / "p.feab.json"))
        assert s.path == tmp_path / "link" / "p.feab.json" and s.base == real.resolve()
        assert s.run("save").endswith("p.feab.json")             # in place, through the junction
        (tmp_path / "other").mkdir()
        s.run("save", path=str(tmp_path / "other" / "p.feab.json"))
        assert json.loads((tmp_path / "other" / "p.feab.json").read_text())["geometry"]["path"] == "../real/geo.step"


@pytest.mark.skipif(os.name == "nt", reason="a POSIX link of a folder, then '..'")
def test_a_link_of_a_folder_and_dot_dot_keep_the_project_where_it_lies(tmp_path):
    real, out = tmp_path / "real", tmp_path / "out"
    (real / "sub").mkdir(parents=True)
    out.mkdir()
    (real / "p.feab.json").write_text(json.dumps({"geometry": {"kind": "boxes", "boxes": [[0, 0, 0, 1, 1, 1]]}}))
    os.symlink(real / "sub", out / "S")
    (out / "p.feab.json").write_text('{"important": "user data"}')
    with Session(workdir=tmp_path / "w", in_process=True) as s:
        s.run("open", path=str(out / "S" / ".." / "p.feab.json"))      # the system takes '..' after the link: real/
        assert s.path == (real / "p.feab.json").resolve() and s.base == real.resolve()
        with confined([]):
            s.run("save")
            assert real.resolve() in s.write_roots() and out.resolve() not in s.write_roots()
    assert json.loads((out / "p.feab.json").read_text()) == {"important": "user data"}


def test_a_link_of_the_project_file_keeps_the_project_where_it_lies(tmp_path):
    real, out = tmp_path / "real", tmp_path / "out"
    real.mkdir()
    out.mkdir()
    (real / "geo.step").write_text("ISO-10303-21;")
    (real / "p.feab.json").write_text(json.dumps({"geometry": {"kind": "step", "path": "geo.step"}}))
    try:
        os.symlink(real / "p.feab.json", out / "l.feab.json")
    except OSError:
        pytest.skip("no right to make a link of a file")
    with Session(workdir=tmp_path / "w", in_process=True) as s:
        s.run("open", path=str(out / "l.feab.json"))
        assert s.path == (real / "p.feab.json").resolve() and (s.base / "geo.step").is_file()
        s.run("save")
    assert (out / "l.feab.json").is_symlink() and json.loads((real / "p.feab.json").read_text()).get("version")


def test_files_of_the_default_names_and_the_autosave_obey_the_write_folders(tmp_path, monkeypatch):
    with Session(workdir=tmp_path / "w", in_process=True) as s:
        s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
        s.run("save", path=str(tmp_path / "p.feab.json"))
        monkeypatch.setattr(session_mod, "too_wide", lambda f: "the home folder or a folder above it" if f == tmp_path.resolve() else "")
        with confined([]):
            for cmd in ("save_results", "pack_project"):
                with pytest.raises(CommandError, match="outside"):
                    s.run(cmd)
            s.run("save")                                   # the open project where it lies
        assert not list(tmp_path.glob("p.feab*.zip")) and not list(tmp_path.glob("*.feabres"))
        pytest.importorskip("mcp")
        from feab.mcp.server import Host
        host = Host(session=s, allow_dirs=[])
        job: dict = {}
        host._autosave(job)
        assert "outside" in job.get("save_error", "") and not list(tmp_path.glob("*.feabres"))


def test_wide_folders_of_users_and_of_var(tmp_path):
    if os.name == "nt":
        drive = os.environ.get("SystemDrive", "C:")
        assert too_wide(Path(drive + "\\Users\\somebody")) and too_wide(Path(drive + "\\Users"))
        assert not too_wide(Path(drive + "\\Users\\somebody\\projects"))
    else:
        assert too_wide(Path("/home/somebody")) and too_wide(Path("/var/lib/x")) and too_wide(Path("/var/log"))
        assert not too_wide(Path("/var/home/somebody/projects")) and not too_wide(Path("/var/scratch/somebody/job"))


def test_a_project_file_nested_too_deeply_is_no_project(tmp_path, session):
    f = tmp_path / "deep.feab.json"
    f.write_text('{"geometry": ' + "[" * 100_000 + "]" * 100_000 + "}")
    with pytest.raises(CommandError, match="nested too deeply|not a FEAB project"):
        session.run("open", path=str(f))


def test_a_project_folder_that_is_too_wide_is_no_write_folder(tmp_path, monkeypatch):
    assert too_wide(Path(sys.prefix)) and not too_wide(tmp_path)
    with Session(workdir=tmp_path / "w", in_process=True) as s:
        s.path = tmp_path / "p.feab.json"
        assert tmp_path.resolve() in s.write_roots()
        monkeypatch.setattr(session_mod, "too_wide", lambda f: "the home folder or a folder above it")
        assert tmp_path.resolve() not in s.write_roots() and (tmp_path / "w").resolve() in s.write_roots()
    monkeypatch.undo()
    if os.name == "nt":                                     # a client that gives few variables
        drive = os.environ.get("SystemDrive", "C:")
        for v in ("ProgramFiles", "ProgramW6432", "ProgramFiles(x86)", "ProgramData"):
            monkeypatch.delenv(v, raising=False)
        assert too_wide(Path(drive + "\\Program Files\\x")) and too_wide(Path(drive + "\\ProgramData"))


def test_relative_paths_of_the_files_a_command_reads_count_from_the_project_folder(tmp_path, monkeypatch):
    (tmp_path / "proj").mkdir()
    monkeypatch.chdir(tmp_path)
    with Session(workdir=tmp_path / "w", in_process=True) as s:
        s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
        s.run("save", path=str(tmp_path / "proj" / "p.feab.json"))
        with pytest.raises(CommandError) as e:
            s.run("load_results", path="r.feabres")
        assert str(tmp_path / "proj" / "r.feabres") in str(e.value)


def test_generated_combination_names_fit_a_project_file():
    cases = [types.SimpleNamespace(name="G" * 200, category="permanent", psi_class="A", exclusive="")]
    cases += [types.SimpleNamespace(name=f"{i}" + "Q" * 200, category="variable", psi_class="A", exclusive="") for i in range(3)]
    out = en1990(cases, ["uls"])
    names = [c["name"] for c in out]
    assert len(set(names)) == len(names) and max(map(len, names)) <= MAX_NAME
    for n in names:
        check_name(n, "combination")


# ------------------------------------------------------------------------------------------- MCP
def test_mcp_tools_refuse_network_paths_and_write_only_into_allowed_folders(tmp_path, monkeypatch):
    pytest.importorskip("mcp")
    from mcp.server.mcpserver.exceptions import ToolError
    from feab.mcp import tools
    from feab.mcp.server import Host, remote_argument
    monkeypatch.chdir(tmp_path)
    (tmp_path / "work").mkdir()
    allowed = tmp_path / "allowed"
    allowed.mkdir()
    with Session(workdir=tmp_path / "work", in_process=True) as session:
        host = Host(session=session, allow_dirs=[allowed])
        specs = {s.command: s for s in tools.tool_specs()}
        outside = tmp_path.parent / f"{tmp_path.name}_outside" / "x.feab.json"
        with pytest.raises(ToolError, match="outside"):
            host.call(specs["save"], {"path": str(outside)})
        assert not outside.exists()
        with pytest.raises(ToolError, match="network"):
            host.call(specs["save"], {"path": UNC + ".feab.json"})
        for nt in ("\\??\\UNC\\attacker.example\\share\\p.feab.json", "\\??\\" + str(tmp_path / "p.feab.json")):
            with pytest.raises(ToolError, match=r"network \(UNC\) or device path"):   # the tmp folder holds "network"
                host.call(specs["open"], {"path": nt})
        with pytest.raises(ToolError, match="network"):
            host.call(specs["set_mesh"], {"settings": {"geometry": {"kind": "mesh", "path": "//host/share/x.msh"}}})
        with pytest.raises(ToolError, match="must end with"):
            host.call(specs["save"], {"path": str(allowed / "x.cmd")})
        assert json.loads(host.call(specs["save"], {"path": str(allowed / "x.feab.json")})).endswith("x.feab.json")
        assert json.loads(host.call(specs["save"], {"path": str(tmp_path / "cwd.feab.json")})).endswith("cwd.feab.json")  # start folder
        assert (allowed / "x.feab.json").is_file()
    seen: list = []                                         # refused by the server before any command sees them
    host = Host(session=types.SimpleNamespace(run=lambda command, **kw: seen.append(command)), allow_dirs=[allowed])
    for command, args in (("save", {"path": UNC + ".feab.json"}),
                          ("set_mesh", {"settings": {"geometry": {"kind": "mesh", "path": "//host/share/x.msh"}}})):
        with pytest.raises(ToolError, match="network.*not used by this server"):
            host.call(specs[command], args)
    assert seen == []
    assert remote_argument({"name": "//not a path"}) == "" and remote_argument({"name": UNC}) == UNC
    assert remote_argument({"rules": [{"csv_path": "//h/s/x.csv"}]}) == "//h/s/x.csv"
    assert remote_argument({"name": "\\??\\UNC\\h\\s"}) == "\\??\\UNC\\h\\s"


def test_a_wide_start_folder_is_no_write_folder(tmp_path, monkeypatch, capsys):
    pytest.importorskip("mcp")
    from feab.mcp import server
    assert too_wide(Path(Path.home().anchor)) and too_wide(Path.home()) and not too_wide(tmp_path)
    monkeypatch.chdir(Path.home())
    monkeypatch.delenv("FEAB_MCP_ALLOW_DIRS", raising=False)
    assert server.allowed_dirs([tmp_path]) == [tmp_path] and "--allow-dir" in capsys.readouterr().err


def test_the_allowed_folders_come_from_the_command_line_and_the_environment(tmp_path, monkeypatch):
    pytest.importorskip("mcp")
    from feab.mcp import __main__ as m
    from feab.mcp import server
    seen = {}

    class Stub:                                            # a server that only notes how it was made
        feab_host = type("H", (), {"close": lambda self: None})()

        def run(self, transport):
            pass

    monkeypatch.setattr(server, "build_server", lambda workdir=None, allow_dirs=(): seen.update(allow_dirs=allow_dirs) or Stub())
    assert m.main(["--allow-dir", str(tmp_path / "a"), "--allow-dir", str(tmp_path / "b")]) == 0
    assert seen["allow_dirs"] == [str(tmp_path / "a"), str(tmp_path / "b")]
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("FEAB_MCP_ALLOW_DIRS", os.pathsep.join([str(tmp_path / "c"), "", " "]))
    assert server.allowed_dirs([tmp_path / "a"]) == [tmp_path, tmp_path / "a", tmp_path / "c"]


def test_mcp_tools_that_write_files_are_marked_destructive(tmp_path):
    pytest.importorskip("mcp")
    from feab.mcp import tools
    from feab.mcp.server import _annotations
    specs = {s.command: s for s in tools.tool_specs()}
    assert _annotations(specs["save"]).destructive_hint is True and _annotations(specs["status"]).read_only_hint is True


# ------------------------------------------------------------------------------------------- CSV of studies, results files, CLI
def test_study_csv_cells_are_no_formulas_and_its_path_is_checked_first(session):
    assert csv_cell("=1+2") == "'=1+2" and csv_cell("@SUM(1)") == "'@SUM(1)" and csv_cell("a\nb") == "a b" and csv_cell(-3.5) == -3.5
    session.run("add_analysis", name="A")
    solved = []
    session.solve = lambda name: solved.append(name)         # nothing may be solved before the CSV path is checked
    with pytest.raises(CommandError, match="must end with .csv"):
        session.run("parametric_study", watch=["A:cases"], parameters={"mesh.size": [5.0]}, csv_path="study")
    assert solved == []


def test_a_results_file_that_does_not_fit_on_the_disk_is_not_unpacked(tmp_path, monkeypatch):
    zp = _zip(tmp_path / "r.feabres", {"m.npz": b"\0" * 100_000}, zipfile.ZIP_DEFLATED)
    usage = collections.namedtuple("usage", "total used free")
    monkeypatch.setattr(rf.shutil, "disk_usage", lambda p: usage(10 ** 6, 10 ** 6, 110_000))   # a tenth stays free
    with zipfile.ZipFile(zp) as z, pytest.raises(CommandError, match="free"):
        rf._check_members(z, zp, ["m.npz"], tmp_path)
    pp = _zip(tmp_path / "p.feabpack.zip", {"p.feab.json": "{}", "zeros.bin": b"\0" * 100_000}, zipfile.ZIP_DEFLATED)
    with pytest.raises(CommandError, match="GB are free in"):      # a project ZIP alike, before its folder is made
        rf.unpack_project(pp)
    assert not (tmp_path / "p").exists()
    monkeypatch.undo()
    with zipfile.ZipFile(zp) as z:
        rf._check_members(z, zp, ["m.npz"], tmp_path)             # 100 kB: fine


def test_a_results_file_is_read_only_as_far_as_it_holds_plain_arrays(tmp_path, monkeypatch):
    _one_array(tmp_path / "ok.npz", np.arange(10.0))
    rf._check_npz(tmp_path / "ok.npz", tmp_path, 100)
    _one_array(tmp_path / "big.npz", header={"descr": "<f8", "fortran_order": False, "shape": (10 ** 9,)}, tail=bytes(64))
    with pytest.raises(CommandError, match="not one of FEAB"):      # a header that declares far more data than follows
        rf._check_npz(tmp_path / "big.npz", tmp_path, 100)
    for shape, tail in (((8,), b""), ((2,), bytes(17))):    # 64 bytes declared, none behind the header of 128 (the size
        _one_array(tmp_path / "size.npz", header={"descr": "<f8", "fortran_order": False, "shape": shape}, tail=tail)
        with pytest.raises(CommandError, match=r"not one of FEAB \(size\)"):     # counts the header); one byte more than
            rf._check_npz(tmp_path / "size.npz", tmp_path, 100)                # declared
    _one_array(tmp_path / "obj.npz", np.array([{"a": 1}], dtype=object))
    with pytest.raises(CommandError, match="not one of FEAB"):
        rf._check_npz(tmp_path / "obj.npz", tmp_path, 100)
    _one_array(tmp_path / "neg.npz", header={"descr": "<f8", "fortran_order": False, "shape": (-2 ** 40,)}, tail=bytes(64))
    with pytest.raises(CommandError, match="not one of FEAB"):      # a negative size would cancel the sum of the others
        rf._check_npz(tmp_path / "neg.npz", tmp_path, 100)
    buf = io.BytesIO()                                     # a header of format 2.0 (FEAB writes 1.0)
    npf.write_array(buf, np.arange(3.0), version=(2, 0))
    _zip(tmp_path / "v2.npz", {"a.npy": buf.getvalue()})
    with pytest.raises(CommandError, match="format"):
        rf._check_npz(tmp_path / "v2.npz", tmp_path, 100)
    one = io.BytesIO()                                     # one .npy array with a ZIP end record behind it: np.load would
    npf.write_array_header_1_0(one, {"descr": "<f8", "fortran_order": False, "shape": (2 ** 37,)})   # read the array
    (tmp_path / "poly.npz").write_bytes(one.getvalue() + b"PK\x05\x06" + b"\0" * 18)
    with pytest.raises(CommandError, match="not a ZIP of arrays"):
        rf._check_npz(tmp_path / "poly.npz", tmp_path, 100)
    _zip(tmp_path / "bz.npz", {"a.npy": (tmp_path / "ok.npz").read_bytes()}, zipfile.ZIP_BZIP2)
    with pytest.raises(CommandError, match="method"):
        rf._check_npz(tmp_path / "bz.npz", tmp_path, 100)
    monkeypatch.setattr(rf, "MAX_ARRAYS", 0)
    with pytest.raises(CommandError, match="1 arrays"):
        rf._check_npz(tmp_path / "ok.npz", tmp_path, 100)
    monkeypatch.undo()
    zp = _zip(tmp_path / "r.feabres", {"manifest.json": json.dumps({"meshes": {}, "results": {}, "pad": " " * 5000})},
              zipfile.ZIP_DEFLATED)
    monkeypatch.setattr(rf, "MAX_MANIFEST", 4000)
    with zipfile.ZipFile(zp) as z, pytest.raises(CommandError, match="manifest of"):
        rf._manifest(z, zp)

    class Uncut(zipfile.ZipFile):                           # a reader that hands more than the member declares (the
        def open(self, name, *args, **kwargs):              # zipfile of Python cuts a member to its declared size)
            return io.BytesIO(b'{"meshes": {}, "results": {}}' + b" " * 5000)
    _zip(zp, {"manifest.json": "{}"}, zipfile.ZIP_DEFLATED)
    with Uncut(zp) as z, pytest.raises(CommandError, match=r"manifest cannot be read \(ValueError\)"):
        rf._manifest(z, zp)
    for method in (zipfile.ZIP_BZIP2, zipfile.ZIP_LZMA):   # unpacked in whole chunks before the declared size counts
        _zip(zp, {"manifest.json": json.dumps({"meshes": {}, "results": {}})}, method)
        with zipfile.ZipFile(zp) as z, pytest.raises(CommandError, match="method"):
            rf._manifest(z, zp)
        assert rf.stored_analyses(zp) is None
    monkeypatch.undo()
    _zip(zp, {"manifest.json": "[" * 100_000}, zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(zp) as z, pytest.raises(CommandError, match="cannot be read"):
        rf._manifest(z, zp)
    assert rf.stored_analyses(zp) is None


def _one_array(path, arr=None, header=None, tail=b""):
    """A .npz of one member: the array `arr`, or a header that declares the array with the bytes `tail` behind it."""
    buf = io.BytesIO()
    if header is None:
        np.save(buf, arr)
    else:
        npf.write_array_header_1_0(buf, header)
        buf.write(tail)
    return _zip(path, {"a.npy": buf.getvalue()})


def test_only_arrays_of_the_kinds_feab_writes_are_read(tmp_path, monkeypatch):
    bad = [np.array([b"ab"]), np.zeros(3, ">f8"), np.zeros(2, [("a", "<f8")]), np.array(["2026-01-01"], "datetime64[D]"),
           np.zeros(1, "V4"), np.array(["1", "2"])]               # text only as one string (the meta)
    for i, arr in enumerate(bad):
        with pytest.raises(CommandError, match="not one of FEAB"):
            rf._check_npz(_one_array(tmp_path / f"b{i}.npz", arr), tmp_path, 100)
    empty = _one_array(tmp_path / "u0.npz", header={"descr": "<U0", "fortran_order": False, "shape": (10 ** 12,)})
    with pytest.raises(CommandError, match="not one of FEAB"):   # items of no bytes: any shape, no data
        rf._check_npz(empty, tmp_path, 100)
    # counted as loaded: the loaders make int64 / float64 of narrower numbers, the JSON of the text Python objects; and
    # each array itself
    assert rf._check_npz(_one_array(tmp_path / "i1.npz", np.zeros(10, np.int8)), tmp_path, 100) == 80 + 128
    assert rf._check_npz(_one_array(tmp_path / "b1.npz", np.zeros(10, bool)), tmp_path, 100) == 80 + 128
    assert rf._check_npz(_one_array(tmp_path / "c.npz", np.zeros(2, np.complex128)), tmp_path, 100) == 32 + 128
    assert rf._check_npz(_one_array(tmp_path / "u.npz", np.array("abc")), tmp_path, 100) == 3 * 24 + 128
    assert rf._check_npz(_one_array(tmp_path / "f.npz", np.asfortranarray(np.zeros((3, 2)))), tmp_path, 100) == 48 + 128

    def broken(fh, name):                                   # whatever the header parser raises
        raise MemoryError
    monkeypatch.setattr(rf, "_npy_header", broken)
    with pytest.raises(CommandError, match="MemoryError"):
        rf._check_npz(tmp_path / "i1.npz", tmp_path, 100)


def _raw_array(path, header: bytes, data: bytes = b""):
    """A .npz of one member of format 1.0 with the header text `header` as it stands."""
    return _zip(path, {"a.npy": b"\x93NUMPY\x01\x00" + len(header).to_bytes(2, "little") + header + data})


def test_the_header_of_an_array_is_read_by_feab(tmp_path):
    ok = _raw_array(tmp_path / "ok.npz", b"{'descr': '<f8', 'fortran_order': False, 'shape': (2,), }\n", bytes(16))
    assert rf._check_npz(ok, tmp_path, 100) == 16 + 128
    # numpy would read the header of a Python 2 array (0L) through its slow filter: thousands of them took hours
    py2 = b"{'descr': '<f8', 'fortran_order': False, 'shape': (" + b"0L, " * 2400 + b"), }"
    t0 = time.perf_counter()
    with pytest.raises(CommandError, match=r"not one of FEAB \(header\)"):     # longer than MAX_HEADER, never parsed
        rf._check_npz(_raw_array(tmp_path / "long.npz", py2), tmp_path, 100)
    with pytest.raises(CommandError, match="SyntaxError"):
        rf._check_npz(_raw_array(tmp_path / "l.npz", b"{'descr': '<f8', 'fortran_order': False, 'shape': (0L,), }"), tmp_path, 100)
    assert time.perf_counter() - t0 < 5
    for header in (b"{'descr': '<f8', 'fortran_order': False, 'shape': (0,) * 40, }",          # no expression
                   b"{'descr': '<f8', 'fortran_order': False, 'shape': (" + b"0, " * 40 + b"), }",   # over MAX_DIMS
                   b"{'descr': [('a', '<f8')], 'fortran_order': False, 'shape': (0,), }",     # a structured array
                   b"{'descr': '<f8', 'fortran_order': 0, 'shape': (0,), }",
                   b"{'descr': '<f8', 'fortran_order': False, 'shape': (0,), 'x': 1}",
                   b"{'descr': '<f8', 'fortran_order': False, 'shape': (True,), }",
                   b"{'descr': '<f8', 'fortran_order': False, 'shape': (0, -1), }",   # a negative dimension (no data)
                   b"[1, 2]", b"(((((((((((((((((((((((((((((((((((((((((((((((((((("):
        with pytest.raises(CommandError):
            rf._check_npz(_raw_array(tmp_path / "bad.npz", header), tmp_path, 100)


def _directory_bomb(path, copies: int):
    """A ZIP of one entry whose central directory repeats that entry `copies` times (zipfile makes an object of each)."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("a.npy", b"x")
    data = buf.getvalue()
    end = data.rindex(b"PK\x05\x06")
    size, offset = struct.unpack("<II", data[end + 12:end + 20])
    directory = data[offset:offset + size] * copies
    n = min(copies, 0xFFFF)
    path.write_bytes(data[:offset] + directory + data[end:end + 8] + struct.pack("<HHII", n, n, len(directory), offset)
                     + data[end + 20:])
    return path


def test_the_directory_of_a_zip_is_counted_before_zipfile_reads_it(tmp_path, monkeypatch):
    bomb = _directory_bomb(tmp_path / "bomb.npz", 1000)
    with pytest.raises(ValueError, match="1000 arrays"):
        rf._open_zip(bomb, 10, "arrays")
    monkeypatch.setattr(rf, "MAX_ARRAYS", 10)
    with pytest.raises(CommandError, match="1000 arrays"):
        rf._check_npz(bomb, tmp_path, 100)
    with rf._open_zip(_directory_bomb(tmp_path / "one.zip", 1), 10, "entries") as z:
        assert z.namelist() == ["a.npy"]
    monkeypatch.setattr(rf, "MAX_DIRECTORY", 100)
    with pytest.raises(ValueError, match="a directory of"):
        rf._open_zip(bomb, 10 ** 6, "arrays")
    monkeypatch.undo()
    monkeypatch.setattr(rf, "MAX_ENTRIES", 10)
    zp = _zip(tmp_path / "p.feabpack.zip", {"p.feab.json": "{}", **{f"geometry/g{i}.step": "x" for i in range(20)}})
    with pytest.raises(CommandError, match="20 entries|21 entries"):
        rf.unpack_project(zp)
    (tmp_path / "r.feabres").write_bytes(zp.read_bytes())
    assert rf.stored_analyses(tmp_path / "r.feabres") is None
    mp = _zip(tmp_path / "m.feabres", {"manifest.json": json.dumps({"meshes": {}, "results": {}}),
                                       **{f"r{i}.npz": "x" for i in range(10)}})
    with zipfile.ZipFile(mp) as z, pytest.raises(CommandError, match="11 entries is not a results file"):
        rf._manifest(z, mp)                                 # one too many, also when the ZIP was opened without _open_zip


def test_members_are_unpacked_under_names_of_their_own(tmp_path):
    first, second = _one_array(tmp_path / "1.npz", np.zeros(2)), _one_array(tmp_path / "2.npz", np.zeros(5))
    zp = _zip(tmp_path / "r.feabres", {"r.npz": first.read_bytes(),          # zipfile.extract writes both to r.npz
                                       "./r.npz": second.read_bytes()})
    tmp = tmp_path / "tmp"
    tmp.mkdir()
    budget = [0, 0, 0, 0]
    with zipfile.ZipFile(zp) as z:
        a, b = rf._extract(z, "r.npz", tmp, zp, budget), rf._extract(z, "./r.npz", tmp, zp, budget)
    assert a != b and a.read_bytes() == first.read_bytes() and b.read_bytes() == second.read_bytes()
    assert budget[0] == 16 + 128 + 40 + 128 and budget[2] == 2 and budget[3] == 2


def test_the_arrays_of_one_load_are_counted_together(tmp_path, monkeypatch):
    three = tmp_path / "3.npz"
    np.savez(three, a=np.zeros(1), b=np.zeros(1), c=np.zeros(1))
    zp = _zip(tmp_path / "r.feabres", {"m1.npz": three.read_bytes(), "m2.npz": three.read_bytes()})
    monkeypatch.setattr(rf, "MAX_ARRAYS", 5)
    (tmp_path / "tmp").mkdir()
    budget = [0, 0, 0, 0]
    with zipfile.ZipFile(zp) as z:
        rf._extract(z, "m1.npz", tmp_path / "tmp", zp, budget)
        with pytest.raises(CommandError, match="3 arrays"):         # 3 more than the 2 that are left
            rf._extract(z, "m2.npz", tmp_path / "tmp", zp, budget)


def test_the_arrays_of_a_file_are_found_by_name_at_once(tmp_path):
    np.savez(tmp_path / "a.npz", meta=np.array('{"a": 1}'), U=np.arange(6.0).reshape(2, 3), **{f"f_{i}": np.zeros(1) for i in range(20_000)})
    with np.load(tmp_path / "a.npz", allow_pickle=False) as ref, NpzArrays(tmp_path / "a.npz") as z:
        assert z.files == ref.files and "U" in z and "x" not in z and str(z["meta"]) == '{"a": 1}'
        assert np.array_equal(z["U"], ref["U"])
        t0 = time.perf_counter()
        n = sum(len(z[k]) for k in z.files if k.startswith("f_"))  # numpy 1.x: a list lookup each, square time
        assert n == 20_000 and time.perf_counter() - t0 < 30


def test_odd_zip_files_are_command_errors(tmp_path):
    end = struct.pack("<4sLQL", b"PK\x06\x07", 0, 0, 1) + struct.pack("<4s4H2LH", b"PK\x05\x06", 0, 0, 0, 0, 0, 0, 0)
    (tmp_path / "end.zip").write_bytes(end)                 # a ZIP64 locator and an end record: nothing else
    with pytest.raises(CommandError, match="not a project ZIP"):
        rf.unpack_project(tmp_path / "end.zip")
    zp = _zip(tmp_path / "v64.zip", {"p.feab.json": "{}"})
    data = bytearray(zp.read_bytes())
    data[data.index(b"PK\x01\x02") + 6] = 64               # version 6.4 needed: zipfile raises NotImplementedError
    zp.write_bytes(bytes(data))
    with pytest.raises(CommandError, match="not a project ZIP"):
        rf.unpack_project(zp)
    (tmp_path / "v64.feabres").write_bytes(bytes(data))
    with Session(workdir=tmp_path / "w", in_process=True) as s:
        with pytest.raises(CommandError, match="not a readable results file"):
            s.run("load_results", path=str(tmp_path / "v64.feabres"))


def test_the_fields_of_the_manifest_of_a_results_file(tmp_path):
    zp = tmp_path / "r.feabres"

    def manifest(result=None, **top):
        r = {"key": "k", "type": "static", "file": "a.npz", **(result or {})}
        _zip(zp, {"manifest.json": json.dumps({"meshes": {}, "results": {"A": r}, **top})}, zipfile.ZIP_DEFLATED)
        with zipfile.ZipFile(zp) as z:
            return rf._manifest(z, zp)

    assert manifest({"mesh": "default"}, memory_budget_gb=2.5)["memory_budget_gb"] == 2.5
    assert manifest({"mesh": None}, memory_budget_gb=None) and manifest(memory_budget_gb=4)
    for gb in (0, -1.0, 10 ** 400):                         # any number FEAB may have written (only a key of the results)
        assert manifest(memory_budget_gb=gb)["memory_budget_gb"] == gb
    for result, top in (({"mesh": 5}, {}), ({"mesh": ["a"]}, {}), ({}, {"memory_budget_gb": "8"}),
                        ({}, {"memory_budget_gb": True}), ({}, {"memory_budget_gb": float("nan")}),
                        ({}, {"memory_budget_gb": float("inf")})):
        with pytest.raises(CommandError, match="not that of a results file"):
            manifest(result, **top)


def test_the_lists_of_a_saved_result_must_fit_its_arrays(tmp_path, monkeypatch):
    arrays, meta = save_arrays({"P1": {"t": np.arange(3.0)}})
    np.savez(tmp_path / "p.npz", **arrays)
    with np.load(tmp_path / "p.npz") as z:
        assert list(load_arrays(z, meta)["P1"]) == ["t"]
        for bad in ([["P1", ["t"] * 1000]], [["P1", ["missing"]]], [[1, ["t"]]], [["P1", "t"]], ["P1"], [["P1", [1]]]):
            with pytest.raises(ValueError, match="does not fit"):   # a list that would read one array again and again
                load_arrays(z, bad)

    def frame(path, members, off, ef=None, dtype=np.int64):
        meta = {"cases": ["c"], "nodes": [], "members": members, "reactions": {}, "equilibrium": {}, "info": {}}
        cols = {f"d0_{k}": np.zeros(int(off[-1])) for k in post.DIAGRAM_KEYS}
        np.savez(path, U=np.zeros((0, 6, 1)), end_forces=np.zeros(ef or (len(members), 12, 1)),
                 meta=np.array(json.dumps(meta)), d0_off=np.array(off, dtype=dtype), **cols)
        return path

    r = post.FrameResults.load(frame(tmp_path / "ok.npz", ["a", "b"], [0, 2, 5]))
    assert len(r.member("b", 0)["s"]) == 3
    cases = ((["a", "b"], [0, 5, 3], None, np.int64), (["a", "b"], [0, 5, 3], None, np.uint64),
             (["a", "b"], [1, 2, 5], None, np.int64), (["a", "b"], [0, 2, 5], (3, 12, 1), np.int64),
             (["a", "b"], [0.0, 2.0, 5.0], None, np.float64), (["a", "b", "c"], [0, 2, 5], None, np.int64))
    for i, (members, off, ef, dtype) in enumerate(cases):
        with pytest.raises(ValueError, match="do not fit"):
            post.FrameResults.load(frame(tmp_path / f"f{i}.npz", members, off, ef, dtype))
    monkeypatch.setattr(post, "MAX_FRAME_PAIRS", 1)             # members x cases: one dict of diagrams each
    with pytest.raises(ValueError, match="do not fit"):
        post.FrameResults.load(tmp_path / "ok.npz")


def test_windows_drives_in_wsl_mounted_disks_and_a_network_home_are_wide(tmp_path, monkeypatch):
    drive = "Q:\\" if os.name == "nt" else "/mnt/q"         # a Windows drive (in WSL: its drvfs mount)
    monkeypatch.setattr(paths_mod, "_windows_drives", lambda: [drive])
    d = Path(drive)
    assert too_wide(d) and too_wide(d / "Users") and too_wide(d / "Users" / "somebody")
    assert too_wide(d / "Windows" / "System32") and too_wide(d / "Program Files" / "x") and too_wide(d / "ProgramData")
    assert not too_wide(d / "Users" / "somebody" / "projects") and not too_wide(d / "work")
    mount = tmp_path / "mnt" / "q"                          # a drive mounted in a folder (WSL): not the root of its path
    mount.mkdir(parents=True)
    monkeypatch.setattr(paths_mod, "_windows_drives", lambda: [str(mount)])
    assert too_wide(mount) == "the root of a drive" and not too_wide(mount / "work")
    monkeypatch.setattr(paths_mod, "_windows_drives", lambda: [])
    assert too_wide(Path(Path.home().anchor)) == "the root of a drive"   # in no list, not only as a folder above the home
    if os.name != "nt":
        assert too_wide(Path("/mnt")) and too_wide(Path("/media/somebody")) and too_wide(Path("/run/media/somebody"))
        assert not too_wide(Path("/media/somebody/disk/projects"))
        assert not too_wide(Path("/run/media/somebody/disk/projects")) and too_wide(Path("/run/user/1000/x"))
        return
    home = tmp_path / "net" / "home"                       # a network home folder (HOMESHARE)
    home.mkdir(parents=True)
    monkeypatch.setenv("HOMESHARE", str(home))
    paths_mod._network_home.cache_clear()
    try:
        assert too_wide(home) and too_wide(home.parent) and not too_wide(home / "projects")
    finally:
        monkeypatch.undo()
        paths_mod._network_home.cache_clear()


@pytest.mark.skipif(not Path("/mnt/c/Users").is_dir() or os.name == "nt", reason="WSL with the Windows drive C:")
def test_wide_folders_on_a_disk_that_ignores_the_case_of_the_letters():
    for p in ("/mnt/c/users", "/mnt/c/USERS", "/mnt/c/windows/system32", "/mnt/c/program files", "/mnt/c/programdata"):
        assert too_wide(Path(p)), p
    for short in ("/mnt/c/PROGRA~1", "/mnt/c/PROGRA~3"):
        if Path(short).is_dir():
            assert too_wide(Path(short)), short
    users = [u for u in Path("/mnt/c/Users").iterdir() if u.is_dir()][:1]
    for u in users:
        assert too_wide(Path(str(u).upper().replace("/MNT/C", "/mnt/c")))


def test_a_project_file_with_nul_is_no_project(tmp_path, session):
    session.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
    session.run("save", path=str(tmp_path / "p.feab.json"))
    data = json.loads((tmp_path / "p.feab.json").read_text(encoding="utf-8"))
    data["geometry"] = {"kind": "step", "path": "part\x00.step"}
    (tmp_path / "n.feab.json").write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(CommandError, match="NUL"):
        session.run("open", path=str(tmp_path / "n.feab.json"))
    assert session.path == (tmp_path / "p.feab.json")          # the open project stays


def test_children_get_the_path_variables_as_absolute_paths(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("FEAB_CCX", "tools/ccx.exe")
    monkeypatch.setenv("NUMBA_CACHE_DIR", str(tmp_path / "abs"))
    env = child_env()                                       # the worker and the Gmsh children work in the work folder
    assert env["FEAB_CCX"] == str(tmp_path / "tools" / "ccx.exe") and env["NUMBA_CACHE_DIR"] == str(tmp_path / "abs")


def test_a_memory_budget_of_zero_is_automatic(session):
    assert session.run("set_memory_budget", gb=0) == {"memory_budget_gb": None}
    assert session.run("set_memory_budget", gb=-2) == {"memory_budget_gb": None}
    with pytest.raises(CommandError, match="finite"):
        session.run("set_memory_budget", gb=float("inf"))


@pytest.mark.skipif(os.name != "nt", reason="verbatim paths of Windows")
def test_a_wide_folder_in_its_verbatim_form_is_wide(tmp_path):
    assert plain_path(Path("\\\\?\\C:\\x")) == Path("C:\\x") and plain_path(Path("\\\\?\\UNC\\h\\s\\x")) == Path("\\\\h\\s\\x")
    home = Path.home()
    for p in (home, home.parent, Path(os.environ.get("SystemRoot", "C:\\Windows"))):
        assert too_wide(Path("\\\\?\\" + str(p))), p
    assert not too_wide(Path("\\\\?\\" + str(tmp_path)))
    (tmp_path / "part.step").write_text("ISO-10303-21;")       # opened by its verbatim path, saved in place: the
    (tmp_path / "p.feab.json").write_text(json.dumps({"geometry": {"kind": "step", "path": "part.step"}}))   # geometry
    with Session(workdir=tmp_path / "w", in_process=True) as s:                                             # stays relative
        s.run("open", path="\\\\?\\" + str(tmp_path / "p.feab.json"))
        assert s.path == tmp_path / "p.feab.json"
        s.run("save")
    assert json.loads((tmp_path / "p.feab.json").read_text())["geometry"]["path"] == "part.step"


def test_the_network_home_is_compared_without_asking_its_server(tmp_path, monkeypatch):
    net = tmp_path / "server" / "home"
    net.mkdir(parents=True)
    monkeypatch.setattr(paths_mod, "_network_home", lambda: net)
    touched = []
    real = os.stat
    monkeypatch.setattr(paths_mod.os, "stat", lambda p, *a, **k: touched.append(Path(p)) or real(p, *a, **k))
    assert paths_mod.too_wide(net) and paths_mod.too_wide(net.parent)
    touched.clear()                                         # the check of any other folder (each confined write)
    assert not paths_mod.too_wide(tmp_path / "x") and not [p for p in touched if p in (net, net.parent)]


def test_a_path_with_nul_is_a_command_error(session, tmp_path):
    for cmd, args in (("save", {"path": "x\x00.json"}), ("open", {"path": "x\x00.feab.json"}),
                      ("load_results", {"path": "r\x00.feabres"}),
                      ("set_geometry", {"kind": "step", "path": "a\x00.step"})):
        with pytest.raises(CommandError, match="control character"):
            session.run(cmd, **args)


@pytest.mark.skipif(os.name != "nt", reason="a file system that ignores the case of the letters")
def test_the_project_file_keeps_its_real_name(tmp_path):
    f = tmp_path / "Bracket.feab.json"
    with Session(workdir=tmp_path / "w", in_process=True) as s:
        s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
        s.run("save", path=str(f))
    with Session(workdir=tmp_path / "w2", in_process=True) as s:
        s.run("open", path=str(tmp_path / "BRACKET.FEAB.JSON"))
        assert s.path.name == "Bracket.feab.json" and rf.default_path(s).name == "Bracket.feabres"


def test_a_saved_project_keeps_the_form_of_its_path(tmp_path):
    real = tmp_path / "real"
    real.mkdir()
    junction(tmp_path / "link", real)                       # as a mapped drive letter: another name of the same folder
    with Session(workdir=tmp_path / "w", in_process=True) as s:
        s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
        assert s.run("save", path=str(tmp_path / "link" / "p.feab.json")) == str(tmp_path / "link" / "p.feab.json")
        assert s.path == tmp_path / "link" / "p.feab.json" and (real / "p.feab.json").is_file()


def test_a_project_zip_that_unpacks_a_thousand_times_is_refused(tmp_path, monkeypatch):
    zp = _zip(tmp_path / "p.feabpack.zip", {"p.feab.json": "{}", "zeros.bin": b"\0" * 1_000_000}, zipfile.ZIP_DEFLATED)
    monkeypatch.setattr(rf, "BIG", 100_000)
    with pytest.raises(CommandError, match="not a project ZIP"):
        rf.unpack_project(zp)
    assert not (tmp_path / "p").exists()
    _zip(zp, {"p.feab.json": "{}"}, zipfile.ZIP_BZIP2)
    with pytest.raises(CommandError, match="method"):
        rf.unpack_project(zp)
    assert rf._entry_safe("bracket_2026-12-22T10:30") == "bracket_2026-12-22T10_30" and rf._entry_safe('a<b>"|?*\\c') == "a_b______c"
    assert not rf.entry_problem("geometry/" + rf._entry_safe("x:y.step"))


def test_a_relative_output_of_the_command_line_counts_from_the_working_folder(tmp_path, monkeypatch):
    (tmp_path / "sub").mkdir()
    with Session(workdir=tmp_path / "w", in_process=True) as s:
        s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
        s.run("save", path=str(tmp_path / "sub" / "p.feab.json"))
    monkeypatch.chdir(tmp_path)
    assert main(["pack", "sub/p.feab.json", "-o", "job.feabpack.zip"]) == 0
    assert (tmp_path / "job.feabpack.zip").is_file() and not (tmp_path / "sub" / "job.feabpack.zip").exists()
