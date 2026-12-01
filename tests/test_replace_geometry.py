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
