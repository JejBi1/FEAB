"""Pictures of geometries and meshes kept between the runs (feab.mesh.store): used without a child process, never needed."""
from __future__ import annotations

import dataclasses
import os
import time
from pathlib import Path

import numpy as np
import pytest

from feab.app import Session
from feab.app import session as session_mod
from feab.mesh import preview as pv_mod
from feab.mesh import store as store_mod
from feab.mesh.store import Store
from feab.model import DEFAULT_MESH

BOX = [0, 0, 0, 20, 10, 5]


def _session(tmp_path: Path, name: str, store: Store | None) -> Session:
    """A program started anew: nothing in the memory, a work folder of its own."""
    pv_mod._MEMORY.clear()
    s = Session(workdir=tmp_path / name, store=store)
    s.run("set_geometry", kind="boxes", boxes=[BOX])
    s.run("set_mesh", size=5.0)
    return s


def _no_child(*_a, **_k):
    raise AssertionError("a child process was started")


@pytest.fixture
def store(tmp_path):
    return Store(tmp_path / "models")


@pytest.fixture
def filled(tmp_path, store):
    """A store with the picture and the mesh of a box, and what the first program got."""
    with _session(tmp_path, "first", store) as s:
        faces = s.run("geometry_preview")["faces"]
        s.run("mesh")
        mesh = s.stored("mesh", DEFAULT_MESH)
    return faces, mesh


def test_the_next_program_reads_the_picture_and_the_mesh(tmp_path, store, filled, monkeypatch):
    faces, mesh = filled
    assert sorted(p.name.split("_")[0] for p in store.folder.iterdir()) == ["mesh", "preview"]
    monkeypatch.setattr(pv_mod, "run_child", _no_child)
    monkeypatch.setattr(session_mod, "generate", _no_child)
    with _session(tmp_path, "second", store) as s:
        assert s.run("geometry_preview")["faces"] == faces
        row = s.run("list_meshes")[DEFAULT_MESH]
        assert row["state"] == "up_to_date" and row["summary"] == mesh.summary()          # the window shows it at once
        s.run("mesh")
        same = s.stored("mesh", DEFAULT_MESH)
        assert same is not mesh and same.key == mesh.key and same.info == mesh.info
        for a in ("nodes", "tets", "tris", "tri_face", "edges", "edge_id", "vertex_node", "vertex_id"):
            assert np.array_equal(getattr(same, a), getattr(mesh, a)), a


def test_other_settings_are_another_mesh(tmp_path, store, filled):
    with _session(tmp_path, "second", store) as s:
        s.run("set_mesh", size=4.0)
        assert s.run("list_meshes")[DEFAULT_MESH]["state"] == "needs_update"
        s.run("mesh")
    assert len(list(store.folder.glob("mesh_*.npz"))) == 2


def test_a_damaged_entry_is_made_again(tmp_path, store, filled):
    _, mesh = filled
    for f in store.folder.iterdir():
        f.write_bytes(f.read_bytes()[:200])
    with _session(tmp_path, "second", store) as s:
        s.run("geometry_preview")
        s.run("mesh")
        assert len(s.stored("mesh", DEFAULT_MESH).nodes) == len(mesh.nodes)
    assert all(f.stat().st_size > 1000 for f in store.folder.iterdir())


def test_another_version_of_the_code_does_not_use_it(store, filled, monkeypatch):
    f = next(store.folder.glob("mesh_*.npz"))
    key = f.stem.split("_")[1]
    assert store.load("mesh", key, lambda p: p) == f
    monkeypatch.setattr(store_mod, "code_version", lambda: "0" * 12)
    assert store.load("mesh", key, lambda p: p) is None and f.is_file()


def test_the_entries_used_the_longest_time_ago_go(tmp_path):
    st, now = Store(tmp_path / "s", limit=2500), time.time()
    for i in range(3):
        st.save("mesh", f"k{i}", lambda p: p.write_bytes(b"x" * 1000))
        if (f := st._file("mesh", f"k{i}")).is_file():
            os.utime(f, (now - 100 + i, now - 100 + i))
        if i == 1:
            assert st.load("mesh", "k0", lambda p: 1) == 1                    # used: now k1 is the oldest
    assert [st._file("mesh", k).is_file() for k in ("k0", "k1", "k2")] == [True, False, True]


def test_what_a_killed_program_left_goes_after_an_hour(tmp_path):
    st = Store(tmp_path / "s")
    st.folder.mkdir()
    old, new = st.folder / "feab_new_old.npz", st.folder / "feab_new_new.npz"
    for f in (old, new):
        f.write_bytes(b"x")
    os.utime(old, (time.time() - 4000,) * 2)
    st.save("mesh", "k", lambda p: p.write_bytes(b"x"))
    assert not old.exists() and new.exists() and st._file("mesh", "k").is_file()


def test_the_files_of_the_user_are_not_touched(tmp_path):
    """FEAB_MODEL_CACHE can name a folder with other data."""
    st = Store(tmp_path / "s", limit=10)
    st.folder.mkdir()
    foreign = [st.folder / n for n in ("measured.npz", "new_results.npz", "mesh_1.npz")]
    for f in foreign:
        f.write_bytes(b"x" * 100)
        os.utime(f, (1, 1))
    st.save("mesh", "k", lambda p: p.write_bytes(b"x" * 100))
    assert all(f.is_file() for f in foreign) and not st._file("mesh", "k").is_file()


def test_a_key_of_a_project_file_is_no_path(tmp_path, store):
    with _session(tmp_path, "work", store) as s:
        s.run("add_selection", name="F", faces=[1])
        victim = store._file("preview", "x/../../outside/y")
        victim.parent.resolve().mkdir(parents=True)
        victim.parent.resolve().joinpath(victim.name).write_bytes(b"of the user")
        (store.folder / "preview_x").mkdir(parents=True)
        s.project.faces_key = "2:x/../../outside/y"
        s.run("replace_geometry", kind="boxes", boxes=[[*BOX[:5], 6]])
        assert victim.parent.resolve().joinpath(victim.name).read_bytes() == b"of the user"


def test_the_mesh_of_a_results_file_goes_before_the_store(tmp_path, store, filled):
    """Gmsh of another computer numbers a mesh of the same key differently, and the results hold on their own mesh only."""
    _, mesh = filled
    f = tmp_path / "p.feab.json"
    with _session(tmp_path, "second", store) as s:
        s.run("save", path=str(f))
        theirs = dataclasses.replace(mesh, nodes=mesh.nodes[::-1].copy())
        s._meshes[DEFAULT_MESH] = theirs                                                      # as `load_results` does
        s._loaded[theirs.key] = theirs
        s.run("set_mesh", size=4.0)
        s.run("mesh")
        s.run("set_mesh", size=5.0)
        assert s.cached_mesh() is theirs
        s.run("open", path=str(f))
        assert s.cached_mesh() is not theirs and np.array_equal(s.cached_mesh().nodes, mesh.nodes)


def test_a_store_that_cannot_be_written_changes_nothing(tmp_path):
    (tmp_path / "file").write_text("no folder")
    with _session(tmp_path, "work", Store(tmp_path / "file")) as s:
        assert len(s.run("geometry_preview")["faces"]) == 6


def test_a_failed_write_leaves_no_file(tmp_path):
    st = Store(tmp_path / "s")

    def full_disk(p: Path) -> None:
        p.write_bytes(b"part")
        raise OSError("no space")
    st.save("mesh", "k", full_disk)
    assert not list(st.folder.iterdir())


def test_the_folder_of_the_user(tmp_path, monkeypatch):
    monkeypatch.setenv("FEAB_MODEL_CACHE", "off")
    assert Store.of_user() is None
    monkeypatch.setenv("FEAB_MODEL_CACHE", str(tmp_path / "other"))
    assert Store.of_user().folder == tmp_path / "other"
    monkeypatch.delenv("FEAB_MODEL_CACHE")
    monkeypatch.setenv("LOCALAPPDATA" if os.name == "nt" else "XDG_CACHE_HOME", str(tmp_path))
    assert Store.of_user().folder == tmp_path / "FEAB" / "models"
    assert not (tmp_path / "FEAB").exists()                                  # made when something is kept
