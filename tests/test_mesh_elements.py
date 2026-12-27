"""Single elements of a mesh by their numbers (`feab.mesh.elements`): the faces of every type with the right mid-side nodes, the
elements at a node, the element behind a face, the description, the direction out of the body."""
import numpy as np
import pytest

from feab.mesh import Mesh
from feab.mesh.elements import (corners, describe, element_faces, element_type, element_with, elements_at, elements_of, node_normal,
                                worst_shaped)
from feab.mesh.quality import MID_SIDE
from feab.ui.scene import sub_triangles

HEX = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], float) * [4.0, 3.0, 2.0]
HEX_EDGES = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]     # nodes 8 to 19, C3D20
WEDGE = np.array([[0, 0, 0], [4, 0, 0], [0, 3, 0], [0, 0, 2], [4, 0, 2], [0, 3, 2]], float) + [10.0, 0, 0]
WEDGE_EDGES = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]                            # nodes 6 to 14, C3D15
NONE6, NONE2 = np.zeros((0, 6), np.int64), np.zeros((0, 2), np.int32)


def _with_middles(x, edges):
    return np.vstack([x, [(x[a] + x[b]) / 2 for a, b in edges]])


def _hex_mesh():
    """A hexahedron 4 x 3 x 2 of the part A and a wedge of the part B beside it."""
    h, w = _with_middles(HEX, HEX_EDGES), _with_middles(WEDGE, WEDGE_EDGES)
    cells = np.array([np.arange(20), np.r_[np.arange(20, 35), [-1] * 5]])
    return Mesh(nodes=np.vstack([h, w]), tets=np.zeros((0, 10), np.int64), tet_part=np.zeros(0, np.int32), part_names=["A", "B"],
                tris=NONE6, tri_face=np.zeros(0, np.int32), tri_parts=NONE2, cells=cells, cell_part=np.array([0, 1]))


def _tet_mesh():
    """Two tets on both sides of the plane x = 0 (parts A and B), the second one flat; their outer faces."""
    c = np.array([[0, 0, 0], [0, 1, 0], [0, 0, 1], [-1, 0, 0], [0.02, 0.3, 0.3]], float) * 10
    tets, nodes, key = [], list(c), {}
    for t in ((0, 2, 1, 3), (0, 1, 2, 4)):
        for a, b in MID_SIDE:
            k = tuple(sorted((t[a], t[b])))
            if k not in key:
                key[k] = len(nodes)
                nodes.append((c[k[0]] + c[k[1]]) / 2)
        tets.append([*t, *(key[tuple(sorted((t[a], t[b])))] for a, b in MID_SIDE)])
    nodes, tets = np.array(nodes), np.array(tets)
    m = Mesh(nodes=nodes, tets=tets, tet_part=np.array([0, 1]), part_names=["A", "B"], tris=NONE6, tri_face=np.zeros(0, np.int32), tri_parts=NONE2)
    tris, parts = [], []
    for e in (0, 1):
        for f in element_faces(m, [e]):
            inner = set(f[:3]) == {0, 1, 2}
            x = nodes[f[:3]]
            out = np.cross(x[1] - x[0], x[2] - x[0]) @ (x.mean(axis=0) - nodes[tets[e, :4]].mean(axis=0)) > 0
            tris.append(f if out else f[[0, 2, 1, 5, 4, 3]])
            parts.append((0, 1) if inner else (e, -1))
    m.tris, m.tri_face, m.tri_parts = np.array(tris), np.arange(len(tris), dtype=np.int32), np.array(parts, np.int32)
    return m


def _volume(mesh, element):
    """The volume inside the drawn triangles of the faces, about the middle of the element: right only when the faces close it."""
    tri, _, _ = sub_triangles(element_faces(mesh, [element]))
    x = mesh.nodes[tri] - mesh.nodes[corners(mesh, element)].mean(axis=0)
    return np.abs(np.einsum("ij,ij->i", x[:, 0], np.cross(x[:, 1], x[:, 2]))).sum() / 6


@pytest.mark.parametrize("mesh, element, kind, faces, volume", [
    (_hex_mesh(), 0, "hex20", 6, 24.0), (_hex_mesh(), 1, "wedge15", 5, 12.0), (_tet_mesh(), 0, "tet10", 4, 1000 / 6), (_tet_mesh(), 1, "tet10", 4, 20 / 6)])
def test_the_faces_close_the_element_and_have_their_middles_between_the_corners(mesh, element, kind, faces, volume):
    assert element_type(mesh, element) == kind
    f = element_faces(mesh, [element])
    assert len(f) == faces and set(f[f >= 0]) == set(int(i) for i in elements_of(mesh)[0][element] if i >= 0)
    for row in f:
        n = 4 if len(row) == 8 and row[7] >= 0 else 3
        c, mid = mesh.nodes[row[:n]], mesh.nodes[row[n:2 * n]]
        assert np.allclose(mid, (c + np.roll(c, -1, axis=0)) / 2)
    assert _volume(mesh, element) == pytest.approx(volume)


def test_faces_of_several_elements_of_both_kinds():
    m = _hex_mesh()
    f = element_faces(m, [0, 1])
    assert f.shape == (11, 8) and (f[:6] >= 0).all() and (f[6:8, 6:] == -1).all() and (f[8:] >= 0).all()
    assert element_faces(m, []).shape == (0, 8)


def test_elements_at_a_corner_and_at_a_mid_side_node():
    m = _tet_mesh()
    assert elements_at(m, 0).tolist() == [0, 1] and elements_at(m, 3).tolist() == [0] and elements_at(m, 4).tolist() == [1]
    shared = set(m.tets[0]) & set(m.tets[1])
    assert len(shared) == 6 and all(elements_at(m, n).tolist() == [0, 1] for n in shared)
    assert elements_at(m, -1).tolist() == [] and elements_at(_hex_mesh(), -1).tolist() == []          # not the padding of a wedge


def test_the_element_behind_a_face():
    m = _tet_mesh()
    assert element_with(m, (0, 1, 2), 0) == 0 and element_with(m, (0, 1, 2), 1) == 1                    # the interface: by the part
    assert element_with(m, (0, 1, 4), 0) == 1 and element_with(m, (3, 4, 0)) == -1


def test_shells_are_their_triangles():
    m = _tet_mesh()
    m.tets, m.tet_part = np.zeros((0, 10), np.int64), np.zeros(0, np.int32)
    e = int(elements_at(m, 3)[0])
    assert element_type(m, e) == "tri6" and element_faces(m, [e]).tolist() == [m.tris[e].tolist()]
    d = describe(m, e)
    assert d["type"] == "tri6" and d["part"] == "A" and "jacobian_ratio" not in d and len(worst_shaped(m)) == 0


def test_description():
    d = describe(_hex_mesh(), 0)
    assert d["part"] == "A" and d["centroid"] == pytest.approx([2, 1.5, 1]) and d["size"] == pytest.approx(3.0) and len(d["nodes"]) == 20
    w = describe(_hex_mesh(), 1)
    assert w["part"] == "B" and len(w["nodes"]) == 15 and w["size"] == pytest.approx((2 * (4 + 3 + 5) + 3 * 2) / 9)
    m = _tet_mesh()
    t = describe(m, 1)
    assert t["jacobian_ratio"] == pytest.approx(1.0) and t["radius_ratio"] < 0.1 < describe(m, 0)["radius_ratio"]
    assert worst_shaped(m).tolist() == [1, 0]


def test_the_direction_out_of_the_body():
    m = _tet_mesh()
    assert node_normal(m, 3) @ [-1, 0, 0] > 0.5 and node_normal(m, 4) @ [1, 0, 0] > 0.9
    assert node_normal(_hex_mesh(), 0) is None                                                            # a mesh without a surface
