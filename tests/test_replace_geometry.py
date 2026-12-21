"""replace_geometry: a new geometry keeps the set-up; the face numbers of the selections and imprints follow the faces by
position, normal and area (feab.mesh.preview.match_faces)."""
from feab.app import Session
from feab.mesh.preview import match_faces


def face_at(pv, centroid):
    import numpy as np
    return min(pv["faces"], key=lambda f: np.linalg.norm(np.subtract(f["centroid"], centroid)))["id"]


def test_selections_follow_the_faces_of_the_new_geometry(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
    pv = s.run("geometry_preview")
    top = face_at(pv, [5, 5, 10])
    s.run("add_selection", name="Top", faces=[top])
    s.run("set_mesh", imprints=[{"face": top, "shape": "circle", "center": [5, 5, 10], "radius": 2.0}])
    # a second box first in the list and the old box a little taller: its faces get other numbers
    out = s.run("replace_geometry", kind="boxes", boxes=[[30, 0, 0, 10, 10, 10], [0, 0, 0, 10, 10, 10.4]])
    pv2 = s.run("geometry_preview")
    new_top = face_at(pv2, [5, 5, 10.4])
    assert s.project_data().selection("Top").faces == [new_top]
    assert s.project_data().mesh.imprints[0].face == new_top
    assert out["unmatched_faces"] == [] and out["faces_new"] == 12
    # a face that is gone (the box much smaller): no match, the selection is emptied and reported
    out = s.run("replace_geometry", kind="boxes", boxes=[[0, 0, 0, 2, 2, 2]])
    assert "Top" in out["selections_without_faces"] and out["unmatched_faces"]


def test_match_faces_prefers_the_nearest_and_checks_the_normal():
    old = [{"id": 1, "centroid": [0, 0, 0], "normal": [0, 0, 1], "area": 10.0, "outer": True}]
    new = [{"id": 7, "centroid": [0, 0, 0.1], "normal": [0, 0, -1], "area": 10.0, "outer": True},   # flipped normal
           {"id": 8, "centroid": [0, 0, 0.3], "normal": [0, 0, 1], "area": 12.0, "outer": True},
           {"id": 9, "centroid": [0, 0, 0.2], "normal": [0, 0, 1], "area": 50.0, "outer": True}]   # area x5
    assert match_faces(old, new, 100.0) == ({1: 8}, [])


def test_a_step_file_changed_in_place_is_compared_with_its_former_content(tmp_path):
    """The usual way of work: the CAD program writes the new version over the old file."""
    import shutil

    import pytest
    gmsh = pytest.importorskip("gmsh")

    def step(path, boxes):
        gmsh.initialize(interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            for b in boxes:
                gmsh.model.occ.addBox(*b)
            gmsh.model.occ.synchronize()
            gmsh.write(str(path))
        finally:
            gmsh.finalize()
    f, new = tmp_path / "part.step", tmp_path / "new.step"
    step(f, [(0, 0, 0, 10, 10, 10)])
    step(new, [(30, 0, 0, 10, 10, 10), (0, 0, 0, 10, 10, 10.4)])
    s = Session(workdir=tmp_path / "wd", in_process=True)
    s.run("set_geometry", kind="step", path=str(f))
    top = face_at(s.run("geometry_preview"), [5, 5, 10])
    s.run("add_selection", name="Top", faces=[top])
    s.run("add_analysis", name="A")
    codes = lambda: [i["code"] for i in s.run("check_setup", analysis="A")]  # noqa: E731
    assert "geometry_changed" not in codes()
    shutil.copyfile(new, f)
    s.run("geometry_preview")                                            # the window draws the new content first
    assert "geometry_changed" in codes()
    out = s.run("replace_geometry", kind="step", path=str(f))
    assert out["changed_selections"] == ["Top"] and out["faces_old"] == 6 and out["faces_new"] == 12
    assert s.project_data().selection("Top").faces == [face_at(s.run("geometry_preview"), [5, 5, 10.4])]
    assert "geometry_changed" not in codes()


def test_a_selection_that_lost_every_face_selects_nothing(tmp_path):
    """An empty list of faces means all outer faces: the load of a lost face went onto the whole part."""
    from feab.discrete import selection_tris
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
    s.run("add_selection", name="Top", faces=[face_at(s.run("geometry_preview"), [5, 5, 10])])
    out = s.run("replace_geometry", kind="boxes", boxes=[[0, 0, 0, 2, 2, 2]])
    sel = s.project_data().selection("Top")
    assert sel.faces == [0] and "choose their faces again" in out["warning"]
    s.run("mesh")
    assert not selection_tris(sel, s.mesh_object()).any()
    again = s.run("replace_geometry", kind="boxes", boxes=[[0, 0, 0, 3, 3, 3]])
    assert s.project_data().selection("Top").faces == [0] and again["selections_without_faces"] == ["Top"]
