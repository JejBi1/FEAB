"""Geometry preview: the faces of a STEP file without a volume mesh; the face ids are those of the later mesh."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from feab.app import CommandError, Session
from feab.mesh import MeshError
from feab.mesh import preview as pv_mod
from feab.model import Geometry, describe


def _step(path: Path, build) -> Path:
    import gmsh
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("t")
        build(gmsh.model.occ)
        gmsh.model.occ.synchronize()
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    return path


def _bracket(occ):
    base = occ.addBox(0, 0, 0, 80, 40, 10)
    hole = occ.addCylinder(20, 20, -1, 0, 0, 12, 6)
    b2, _ = occ.cut([(3, base)], [(3, hole)])
    rib = occ.addBox(0, 0, 10, 10, 40, 30)
    occ.fuse(b2, [(3, rib)])


def _three_boxes(occ):          # two touching boxes (a shared interface) and a separate one
    occ.addBox(0, 0, 0, 10, 10, 10)
    occ.addBox(10, 0, 0, 10, 10, 10)
    occ.addBox(30, 0, 0, 5, 5, 5)


@pytest.fixture(scope="module")
def bracket(tmp_path_factory):
    return _step(tmp_path_factory.mktemp("step") / "bracket.step", _bracket)


@pytest.fixture
def session(tmp_path):
    pv_mod._MEMORY.clear()
    s = Session(workdir=tmp_path / "work")
    yield s
    s.close()


def test_face_table_of_a_bracket(session, bracket):
    session.run("set_geometry", kind="step", path=str(bracket))
    out = session.run("geometry_preview")
    assert len(out["faces"]) == 9 and out["bbox"] == [[0, 0, 0], [80, 40, 40]]
    faces = {f["id"]: f for f in out["faces"]}
    assert sum(f["type"] == "Cylinder" for f in faces.values()) == 1
    cyl = next(f for f in faces.values() if f["type"] == "Cylinder")
    assert cyl["area"] == pytest.approx(2 * np.pi * 6 * 10, rel=1e-6) and cyl["centroid"][:2] == pytest.approx([20, 20])
    # the plane x = 0 (the rib end) and x = 80 have the outward normals -x and +x and the areas of their rectangles
    left = next(f for f in faces.values() if f["type"] == "Plane" and f["centroid"][0] == pytest.approx(0))
    right = next(f for f in faces.values() if f["type"] == "Plane" and f["centroid"][0] == pytest.approx(80))
    assert left["normal"] == pytest.approx([-1, 0, 0]) and left["area"] == pytest.approx(40 * 40)
    assert right["normal"] == pytest.approx([1, 0, 0]) and right["area"] == pytest.approx(40 * 10)
    assert all(f["outer"] for f in faces.values())
    # base 80 x 40 x 10 with a hole of radius 6 and a rib 10 x 40 x 30: the faces add up to the area of this solid
    expect = 1600 + 2 * 1100 + (3200 - 36 * np.pi) + 400 + (3200 - 400 - 36 * np.pi) + 400 + 120 * np.pi + 1200
    assert sum(f["area"] for f in faces.values()) == pytest.approx(expect, rel=1e-9)


def test_triangles_and_surface_layout(session, bracket):
    session.run("set_geometry", kind="step", path=str(bracket))
    from feab.app.preview import preview_of
    pv = preview_of(session)
    s = pv.surface()
    assert set(s) == {"nodes", "triangles", "edges", "face_id", "part_id", "part_names", "curve_segments", "curve_id",
                      "vertex_node", "vertex_id"}
    assert len(s["curve_id"]) == len(s["curve_segments"]) == len(s["edges"]) and len(set(s["curve_id"].tolist())) > 10
    assert len(s["vertex_id"]) == len(s["vertex_node"]) > 8 and s["vertex_node"].max() < len(s["nodes"])
    assert len(s["triangles"]) == len(s["face_id"]) == len(s["part_id"]) > 100
    assert s["triangles"].max() < len(s["nodes"]) and s["edges"].shape[1] == 2 and len(s["edges"]) > 0
    # the triangles of a planar face cover its area
    for f in pv.faces:
        if f["type"] == "Plane":
            t = pv.tris[pv.tri_face == f["id"]]
            a = 0.5 * np.linalg.norm(np.cross(pv.nodes[t[:, 1]] - pv.nodes[t[:, 0]], pv.nodes[t[:, 2]] - pv.nodes[t[:, 0]]), axis=1).sum()
            assert a == pytest.approx(f["area"], rel=5e-3)         # a hole is a polygon here


def test_face_ids_equal_the_ids_of_the_mesh_with_touching_parts(session, tmp_path):
    step = _step(tmp_path / "three.step", _three_boxes)
    session.run("set_geometry", kind="step", path=str(step))
    out = session.run("geometry_preview")
    assert len(out["parts"]) == 3 and len(out["faces"]) == 17
    interface = [f for f in out["faces"] if not f["outer"]]
    assert len(interface) == 1 and len(interface[0]["parts"]) == 2
    m = session.mesh_object()
    assert m.part_names == out["parts"]
    assert sorted(set(m.tri_face.tolist())) == sorted(f["id"] for f in out["faces"])
    for f in out["faces"]:
        sel = m.tri_face == f["id"]
        x = m.nodes[m.tris[sel][:, :3]]                                          # corner nodes of the mesh triangles
        area = 0.5 * np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1)
        cen = (x.mean(axis=1) * area[:, None]).sum(axis=0) / area.sum()
        assert cen == pytest.approx(f["centroid"], abs=1e-6)                     # the same face, the same place
        assert area.sum() == pytest.approx(f["area"], rel=1e-9)
        owners = {m.part_names[i] for i in set(m.tri_parts[sel].ravel().tolist()) if i >= 0}
        assert owners == set(f["parts"])


def test_boxes_geometry_and_a_surface_part(session, tmp_path):
    session.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 2, 3, 4]])
    out = session.run("geometry_preview")
    assert len(out["faces"]) == 6 and sum(f["area"] for f in out["faces"]) == pytest.approx(2 * (6 + 8 + 12))
    sheet = _step(tmp_path / "sheet.step", lambda occ: occ.addRectangle(0, 0, 0, 30, 20))
    session.run("set_geometry", kind="step", path=str(sheet))
    out = session.run("geometry_preview")
    assert len(out["faces"]) == 1 and out["faces"][0]["area"] == pytest.approx(600) and out["faces"][0]["outer"]


def test_cached_by_the_hash_of_the_step_file(session, bracket, tmp_path, monkeypatch):
    session.run("set_geometry", kind="step", path=str(bracket))
    first = session.run("geometry_preview")
    calls = []
    monkeypatch.setattr(pv_mod, "run_child", lambda *a, **k: calls.append(a) or 1)
    assert session.run("geometry_preview") == first and not calls                    # memory
    pv_mod._MEMORY.clear()
    assert session.run("geometry_preview") == first and not calls                    # the work folder
    copy = tmp_path / "copy_of_bracket.step"                                          # the same content under another name
    copy.write_bytes(bracket.read_bytes())
    session.run("set_geometry", kind="step", path=str(copy))
    assert session.run("geometry_preview") == first and not calls                    # the key is the content, not the place
    copy.write_bytes(bracket.read_bytes() + b"\n")
    with pytest.raises(CommandError):                                                 # another content: a new run (refused here)
        session.run("geometry_preview")
    assert calls


def test_errors_and_cancel(session, bracket, tmp_path):
    with pytest.raises(CommandError, match="does not exist"):                       # set_geometry checks the file
        session.run("set_geometry", kind="step", path=str(tmp_path / "missing.step"))
    session.project.geometry = Geometry(kind="step", path=str(tmp_path / "missing.step"))        # the file vanished later
    with pytest.raises(CommandError, match="STEP file not found|No such file"):
        session.run("geometry_preview")
    bad = tmp_path / "bad.step"
    bad.write_text("this is not a STEP file", encoding="utf-8")
    session.run("set_geometry", kind="step", path=str(bad))
    with pytest.raises(CommandError, match="preview failed"):
        session.run("geometry_preview")
    session.run("set_geometry", kind="step", path=str(bracket))
    fresh = tmp_path / "fresh.step"                       # its own key: no preview of it is in any cache (set_geometry above
    fresh.write_bytes(bracket.read_bytes() + b"/* not previewed */\n")    # may have previewed the bracket itself)
    pv_mod._MEMORY.clear()
    with pytest.raises(MeshError, match="cancelled"):
        pv_mod.make_preview({"kind": "step", "path": str(fresh), "boxes": []}, tmp_path, tmp_path / "w2", cancel=lambda: True)


def test_solids_with_shells_have_the_numbers_and_names_of_the_mesh(session, tmp_path):
    def build(occ):                                                  # a sheet standing on a block (its edge cuts the top face)
        occ.addBox(0, 0, 0, 20, 20, 5)
        s = occ.addRectangle(0, 0, 0, 20, 10)
        occ.rotate([(2, s)], 0, 0, 0, 1, 0, 0, np.pi / 2)
        occ.translate([(2, s)], 0, 10, 5)
    step = _step(tmp_path / "mixed.step", build)
    session.run("set_geometry", kind="step", path=str(step))
    out = session.run("geometry_preview")
    m = session.mesh_object()
    assert len(out["parts"]) == 2 and m.part_names == out["parts"]
    assert sorted(set(m.tri_face.tolist())) == sorted(f["id"] for f in out["faces"])
    sheet = [f for f in out["faces"] if f["parts"] == [out["parts"][1]]]
    assert len(sheet) == 1 and sheet[0]["area"] == pytest.approx(200)


def test_the_two_numberings_of_touching_parts_give_the_same_model(session, tmp_path):
    """Numbering 2 leaves the untouched faces their numbers of the file; 1 is that of the projects made before."""
    from feab.mesh.preview import make_preview
    step = _step(tmp_path / "three.step", _three_boxes)
    old, new = (make_preview({"kind": "step", "path": str(step), "numbering": n}, tmp_path, tmp_path / "work") for n in (1, 2))
    place = lambda f: (*(round(x, 6) + 0.0 for x in f["centroid"]), round(f["area"], 6), f["outer"], tuple(f["parts"]))
    assert {place(f) for f in old.faces} == {place(f) for f in new.faces} and len(old.faces) == len(new.faces) == 17
    assert old.key != new.key and old.part_names == new.part_names
    alone = _step(tmp_path / "one.step", lambda occ: occ.addBox(0, 0, 0, 10, 10, 10))
    one = [make_preview({"kind": "step", "path": str(alone), "numbering": n}, tmp_path, tmp_path / "work").faces for n in (1, 2)]
    assert one[0] == one[1]                                                      # a single part: nothing is joined


def test_a_project_keeps_the_numbering_its_selections_were_chosen_in(session, tmp_path):
    _step(tmp_path / "three.step", _three_boxes)
    f = tmp_path / "old.feab.json"
    f.write_text(json.dumps({"version": 1, "geometry": {"kind": "step", "path": "three.step"},
                             "selections": [{"name": "Top", "faces": [6]}]}), encoding="utf-8")
    session.run("open", path=str(f))
    g = lambda: session.project.geometry
    before = session.run("geometry_preview")["faces"]
    assert g().numbering == 1
    session.run("set_geometry", path="three.step", display_quality="fine")       # the same file: the numbers of Top stay valid
    assert g().numbering == 1 and [x["id"] for x in session.run("geometry_preview")["faces"]] == [x["id"] for x in before]
    session.run("add_mesh", name="detail", geometry={"kind": "step", "path": "three.step"})
    assert session.project.meshes["detail"].geometry.numbering == 1              # one selection means the same faces in both meshes
    session.run("save")
    assert "numbering" not in json.loads(f.read_text(encoding="utf-8"))["geometry"]
    session.run("remove_selection", name="Top")
    session.run("add_selection", name="Edge", edges=[3])                         # numbers of edges and the order of the parts as well
    session.run("set_geometry", path="three.step", display_quality="coarse")
    assert g().numbering == 1
    _step(tmp_path / "other.step", _three_boxes)
    session.run("set_geometry", path="other.step")                               # another file: nothing of it has a number yet
    assert g().numbering == 2
    session.run("save")
    assert json.loads(f.read_text(encoding="utf-8"))["geometry"]["numbering"] == 2
    assert "numbering" not in describe(Geometry)["properties"]                    # no form and no tool offers it


def test_a_replaced_file_keeps_the_numbering(session, tmp_path):
    step = _step(tmp_path / "three.step", _three_boxes)
    (tmp_path / "again.step").write_bytes(step.read_bytes())
    session.project.geometry = Geometry(kind="step", path=str(step))             # as an older project has it
    faces = {f["id"]: f for f in session.run("geometry_preview")["faces"]}
    top = max((i for i, f in faces.items() if f["outer"]), key=lambda i: faces[i]["centroid"])
    session.run("add_selection", name="Far", faces=[top])
    session.run("replace_geometry", path=str(tmp_path / "again.step"))
    now = {f["id"]: f for f in session.run("geometry_preview")["faces"]}
    assert session.project.geometry.numbering == 1                                # its edges, points and parts are in the same order
    assert now[session.project.selection("Far").faces[0]]["centroid"] == pytest.approx(faces[top]["centroid"])


def test_a_sheet_of_faces_with_many_edges_is_drawn(session, tmp_path):
    def sheet(occ):
        occ.cut([(2, occ.addRectangle(0, 0, 0, 120, 80))], [(2, occ.addDisk(6 * i + 3, 6 * j + 3, 0, 1, 1)) for i in range(20) for j in range(13)])
    session.run("set_geometry", path=str(_step(tmp_path / "sheet.step", sheet)))
    out = session.run("geometry_preview")
    assert len(out["faces"]) == 1 and out["faces"][0]["area"] == pytest.approx(120 * 80 - 260 * np.pi)


def test_a_picture_that_is_just_being_written_is_no_picture(session, monkeypatch):
    from feab.app.preview import cached_preview_of
    session.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 20, 30]])
    seen = []

    def half(_module, job, folder, *_a):
        out = Path(json.loads(job.read_text(encoding="utf-8"))["out"])
        out.write_bytes(b"PK half of it")
        seen.append(cached_preview_of(session))                                       # the window asks at every redraw
        return 1
    with monkeypatch.context() as m, pytest.raises(CommandError):
        m.setattr(pv_mod, "run_child", half)
        session.run("geometry_preview")
    assert seen == [None]
    (made := next(session.workdir.glob("preview_*")) / "preview.npz").write_bytes(b"PK cut off")
    assert cached_preview_of(session) is None and len(session.run("geometry_preview")["faces"]) == 6 and made.stat().st_size > 1000


def test_the_solid_of_a_mesh_file_has_a_volume(session, tmp_path):
    import gmsh
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.occ.addBox(5, 5, 5, 20, 30, 40)
        gmsh.model.occ.synchronize()
        gmsh.model.mesh.generate(2)
        gmsh.write(str(tmp_path / "box.stl"))
    finally:
        gmsh.finalize()
    from feab.app.preview import preview_of
    session.run("set_geometry", kind="mesh", path=str(tmp_path / "box.stl"))
    assert preview_of(session).volumes == pytest.approx([24000])                      # the presets take the size from it


def test_every_part_beside_a_shell_keeps_its_name(session, tmp_path):
    import gmsh

    def build(occ):
        parts = [(3, occ.addBox(0, 0, 0, 40, 40, 10)), (3, occ.addBox(100, 0, 0, 30, 30, 20)), (2, occ.addRectangle(0, 0, 10, 40, 20))]
        occ.rotate(parts[2:], 0, 0, 10, 1, 0, 0, np.pi / 2)
        occ.synchronize()
        for e, name in zip(parts, ("Base", "Block", "Rib")):
            gmsh.model.setEntityName(*e, name)
    f = _step(tmp_path / "mixed.step", build)
    session.run("set_geometry", path=str(f))
    names = session.run("geometry_preview")["parts"]
    assert len({*names}) == 3 and "Part2" not in names
    session.project.geometry.numbering = 1                                            # a project of an older FEAB has the old name
    assert session.run("geometry_preview")["parts"][1] == "Part2"
