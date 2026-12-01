"""Imprints (MeshSettings.imprints): a circle or a rectangle embedded in a face; the mesh follows the curve, the face keeps
its number, and a selection with a `sphere` or `box` rule takes the patch exactly: the load on it is p x the patch area."""
import math

import numpy as np
import pytest

from feab.app import Session
from feab.discrete import resolve_selection
from feab.kernel import integrate
from feab.model import SchemaError, load
from feab.model.project import Imprint


def cube(tmp_path, imprints):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 20, 20]])
    s.run("set_mesh", size=4.0, imprints=imprints)
    s.run("mesh")
    m = s._mesh_for()
    top = int(np.unique(m.tri_face[np.isclose(m.nodes[m.tris].reshape(-1, 6, 3)[:, :, 2], 20.0).all(axis=1)])[0])
    return s, m, top


def patch_area(s, m, name):
    tris = m.tris[resolve_selection(s.project_data().selection(name), m)]
    return float(integrate.face_scalar(m.nodes, tris, 1.0).sum())


def test_circle_imprint_gives_the_exact_patch(tmp_path):
    s0, m0, top = cube(tmp_path / "a", [])
    s, m, top2 = cube(tmp_path / "b", [{"face": top, "shape": "circle", "center": [10, 10, 20], "radius": 5.0}])
    assert top2 == top                                                    # the face keeps its number
    on = np.abs(np.linalg.norm(m.nodes[:, :2] - [10, 10], axis=1) - 5.0) < 1e-6 * 5
    assert on.sum() >= 12 and np.allclose(m.nodes[on, 2], 20.0)           # mesh nodes on the circle
    for ss, mm in ((s0, m0), (s, m)):
        ss.run("add_selection", name="Patch", faces=[top], sphere={"center": [10, 10, 20], "radius": 5.0})
    exact = math.pi * 25.0
    assert patch_area(s, m, "Patch") == pytest.approx(exact, rel=1e-3)   # curved tri6 edges on the circle
    assert abs(patch_area(s0, m0, "Patch") / exact - 1) > 0.05             # without the imprint: jagged


def test_rectangle_imprint_and_validation(tmp_path):
    _, _, top = cube(tmp_path / "a", [])
    s, m, _ = cube(tmp_path / "b", [{"face": top, "shape": "rectangle", "lo": [3.3, 4.1, 20], "hi": [11.7, 15.2, 20]}])
    s.run("add_selection", name="Patch", faces=[top], box={"lo": [3.3 - 1e-6, 4.1 - 1e-6, 19], "hi": [11.7 + 1e-6, 15.2 + 1e-6, 21]})
    assert patch_area(s, m, "Patch") == pytest.approx((11.7 - 3.3) * (15.2 - 4.1), rel=1e-9)
    with pytest.raises(SchemaError, match="radius"):
        load(Imprint, {"face": 1, "shape": "circle"})
    with pytest.raises(SchemaError, match="two coordinates"):
        load(Imprint, {"face": 1, "shape": "rectangle", "lo": [0, 0, 0], "hi": [1, 1, 1]})
