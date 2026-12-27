"""Triangles of flat faces with many holes (feab.mesh.fill) and the picture of such a plate."""
from __future__ import annotations

import numpy as np
import pytest

from feab.app import Session
from feab.mesh import preview as pv_mod
from feab.mesh.fill import fill_plane


def _ring(x, y, r, n):
    a = np.arange(n) * 2 * np.pi / n
    return np.column_stack([x + r * np.cos(a), y + r * np.sin(a)])


def _outline(loops):
    """The points of closed loops and the segments along them."""
    first = np.cumsum([0, *[len(p) for p in loops]])
    seg = [np.column_stack([np.arange(len(p)), (np.arange(len(p)) + 1) % len(p)]) + k for p, k in zip(loops, first)]
    return np.concatenate(loops), np.concatenate(seg)


def _polygon(p):
    x, y = np.asarray(p, float).T
    return abs((x * np.roll(y, -1) - y * np.roll(x, -1)).sum()) / 2


def _rectangle(w, h):
    return np.array([[0, 0], [w, 0], [w, h], [0, h]], float)


SHAPES = {
    "holes": [_rectangle(200, 100), *[_ring(10 * i + 5, 10 * j + 5, 4.9, 24) for i in range(20) for j in range(10)]],
    "rings in rings": [_ring(0, 0, 10, 40), _ring(0, 0, 8, 30), _ring(0, 0, 6, 12), _ring(0.5, 0, 2, 9)],
    "C": [np.array([[0, 0], [100, 0], [100, 10], [10, 10], [10, 90], [100, 90], [100, 100], [0, 100]], float)],
    "holes far apart": [_rectangle(2000, 30), _ring(100, 15, 14.9, 24), _ring(1900, 15, 14.9, 24)],
    "saw": [np.array([[0, 0], [100, 0], *[p for i in range(99, 0, -4) for p in ([i + .5, 40], [i - 1, 10])], [0, 40]], float)],
}


@pytest.mark.parametrize("name", SHAPES)
def test_the_triangles_cover_the_area_without_the_holes(name):
    loops = SHAPES[name]
    xy, seg = _outline(loops)
    q, tri = fill_plane(xy, seg)
    assert np.array_equal(q[:len(xy)], xy)                                    # new points only after the given ones
    a, b = q[tri[:, 1]] - q[tri[:, 0]], q[tri[:, 2]] - q[tri[:, 0]]
    twice = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
    assert (twice > 0).all()                                                  # counter-clockwise
    want = sum(_polygon(p) * (-1) ** i for i, p in enumerate(loops)) if name.startswith("rings") \
        else _polygon(loops[0]) - sum(map(_polygon, loops[1:]))
    assert twice.sum() / 2 == pytest.approx(want, rel=1e-9)
    sides = np.sort(tri[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    _, count = np.unique(sides, axis=0, return_counts=True)
    assert count.max() == 2 and (count == 1).sum() == len(seg) + len(q) - len(xy)      # open only along the outline


def test_more_points_than_an_int32_can_pair():
    """The number of a side is point x points + point: beyond 46 341 points it does not fit an int32 (the int of Windows)."""
    loops = [_rectangle(500, 400), *[_ring(2 * i + 1, 2 * j + 1, 0.9, 4) for i in range(120) for j in range(110)]]
    xy, seg = _outline(loops)
    assert len(xy) > 46341
    q, tri = fill_plane(xy, seg)
    a, b = q[tri[:, 1]] - q[tri[:, 0]], q[tri[:, 2]] - q[tri[:, 0]]
    assert (a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]).sum() / 2 == pytest.approx(500 * 400 - 120 * 110 * 2 * 0.81, rel=1e-9)


def test_no_area_no_triangles():
    line = np.column_stack([np.arange(5.0), np.zeros(5)])
    assert fill_plane(line, np.array([[0, 1], [1, 2], [2, 3], [3, 4]])) is None             # on one line
    assert fill_plane(line[:2], np.array([[0, 1], [1, 0]])) is None                         # one segment, twice
    comb = [np.array([[0, 0], [100, 0], *[p for i in range(99, 0, -2) for p in ([i + .5, 90], [i, .01])], [0, 100]], float)]
    assert fill_plane(*_outline(comb)) is None              # tips 0.01 from the side of 100: too many points would be needed


@pytest.fixture(scope="module")
def perforated(tmp_path_factory):
    """A plate 120 x 80 x 4 with 15 x 15 holes of 2 mm: two faces with 229 edges."""
    import gmsh
    path = tmp_path_factory.mktemp("step") / "perforated.step"
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("plate")
        occ = gmsh.model.occ
        plate = occ.addBox(0, 0, 0, 120, 80, 4)
        occ.cut([(3, plate)], [(3, occ.addCylinder(8 * i + 4, 5 * j + 5, -1, 0, 0, 6, 1)) for i in range(15) for j in range(15)])
        occ.synchronize()
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    return path


def test_the_picture_of_a_perforated_plate(tmp_path, perforated):
    pv_mod._MEMORY.clear()
    with Session(workdir=tmp_path / "work") as s:
        s.run("set_geometry", kind="step", path=str(perforated))
        faces = s.run("geometry_preview")["faces"]
        pv = next(iter(pv_mod._MEMORY.values()))
        log = "".join(p.read_text(encoding="utf-8", errors="replace") for p in (tmp_path / "work").rglob("preview.log"))
    assert "left to the CAD kernel" not in log and "stage: drawing the faces" in log
    assert len(faces) == 6 + 225
    big = [f for f in faces if f["area"] > 5000]
    assert len(big) == 2 and all(f["area"] == pytest.approx(120 * 80 - 225 * np.pi, rel=1e-3) for f in big)
    assert sorted(round(f["normal"][2]) for f in big) == [-1, 1]
    # closed like the plate: every side of a triangle has one neighbour, also between a filled face and the holes
    sides = np.sort(pv.tris[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    assert set(np.unique(sides, axis=0, return_counts=True)[1]) == {2}
    p = pv.nodes[pv.tris]
    volume = np.einsum("ij,ij->i", p[:, 0], np.cross(p[:, 1], p[:, 2])).sum() / 6              # outward triangles
    assert volume == pytest.approx(4 * (120 * 80 - 225 * np.pi), rel=2e-3)
