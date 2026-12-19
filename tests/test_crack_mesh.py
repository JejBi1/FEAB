"""Mesh setting `cracks`: the seam (doubled nodes, both faces outer, the front closed) and the quarter points at the front."""
import json

import numpy as np
import pytest

from feab.mesh import MeshError
from feab.mesh.crack import open_crack, open_cracks
from feab.mesh.quality import mesh_quality_of, tet10_quality
from feab.model import Project, dump
from tests.helpers import box_mesh

CRACK = {"start": [4, 4, 0], "end": [4, 4, 2], "direction": [1, 0, 0], "length": 4.0, "midside": 0.25}


def test_the_seam_opens_the_crack_and_closes_the_front():
    m = box_mesh((8, 8, 2), (8, 8, 2))
    c = open_crack(m, CRACK)
    n = len(m.nodes)
    copies = c.nodes[n:]
    on = np.isclose(m.nodes[:, 1], 4) & (m.nodes[:, 0] < 4 - 1e-9)
    assert len(copies) == on.sum() and np.allclose(copies[:, 1], 4) and copies[:, 0].max() < 4
    y = c.nodes[c.tets[:, :4], 1].mean(axis=1)
    assert np.unique(c.tets[y > 4]).max() >= n and np.unique(c.tets[y < 4]).max() < n        # each side has its own nodes
    shared = np.intersect1d(c.tets[y > 4], c.tets[y < 4])
    assert c.nodes[shared, 0].min() == pytest.approx(4.0)                                     # joined at the front and ahead of it
    new = c.tris[len(m.tris):]
    p = c.nodes[new[:, :3]]
    area = 0.5 * np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    low = new.max(axis=1) < n
    assert area[low].sum(axis=0) == pytest.approx([0, 8, 0]) and area[~low].sum(axis=0) == pytest.approx([0, -8, 0])   # outward
    assert (c.tri_parts[len(m.tris):] == [0, -1]).all()
    closed = np.cross(*(c.nodes[c.tris[:, k]] - c.nodes[c.tris[:, 0]] for k in (1, 2))).sum(axis=0)
    assert closed == pytest.approx([0, 0, 0], abs=1e-9) and c.info["cracks"][0]["nodes_doubled"] == len(copies)


def test_quarter_points_give_the_square_root():
    """On an edge from the front the node sits at a quarter, so the quadratic shape functions reproduce sqrt(r) exactly."""
    c = open_crack(box_mesh((8, 8, 2), (8, 8, 2)), CRACK)
    r = np.hypot(c.nodes[:, 0] - 4, c.nodes[:, 1] - 4)
    k = 0
    for t in c.tets:
        for q, (i, j) in enumerate([(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]):
            a, b = sorted((r[t[i]], r[t[j]]))
            if a < 1e-9 < b:
                assert r[t[4 + q]] == pytest.approx(0.25 * b)
                k += 1
    assert k > 20
    mid = open_crack(box_mesh((8, 8, 2), (8, 8, 2)), {**CRACK, "midside": 0.5})
    assert np.allclose(mid.nodes[: 3], box_mesh((8, 8, 2), (8, 8, 2)).nodes[: 3])


def test_the_quality_check_accepts_quarter_points_but_not_folded_elements():
    c = open_crack(box_mesh((8, 8, 2), (8, 8, 2)), CRACK)
    q = mesh_quality_of(c)
    assert tet10_quality(c.nodes, c.tets).invalid.any()                                       # without a crack they are an error
    assert not q.invalid.any() and 0 < q.jacobian_ratio.min() < 0.5
    e = int(np.argmin(q.jacobian_ratio))
    c.nodes[c.tets[e, 4:]] += 3 * (c.nodes[c.tets[e, 0]] - c.nodes[c.tets[e, 4:]])
    assert tet10_quality(c.nodes, c.tets[[e]], quarter_points=True).invalid.all()


def test_refusals():
    m = box_mesh((8, 8, 2), (8, 8, 2))
    for change, text in (({"start": [4, 4.3, 0], "end": [4, 4.3, 2]}, "no element face"), ({"length": 2.0}, "ends inside"),
                         ({"start": [8, 4, 0], "end": [8, 4, 2], "length": 8.0}, "cuts the body through"),
                         ({"end": [4, 4, 0]}, "same point"), ({"direction": [0, 0, 1]}, "along the front"),
                         ({"start": [4, 0, 0], "end": [4, 0, 2]}, "one side only")):
        with pytest.raises(MeshError, match=text):
            open_crack(m, {**CRACK, **change})
    assert open_cracks(m, []) is m


def test_the_setting_is_saved_only_when_it_is_used():
    assert "cracks" not in json.loads(Project().to_json())["mesh"]
    q = Project.from_json('{"mesh": {"size": 2.0, "cracks": [{"start": [4,4,0], "end": [4,4,2], "direction": [1,0,0], "length": 4.0}]}}')
    assert dump(q.mesh)["cracks"][0]["midside"] == 0.25
