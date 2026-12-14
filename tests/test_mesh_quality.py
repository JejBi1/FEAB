"""Mesh quality (`feab.mesh.quality`, command `mesh_quality`, the items of `check_setup`, the window colouring Mesh quality):
single tet10 elements with known values, structured box meshes (no Gmsh) made bad on purpose."""
from __future__ import annotations

import numpy as np
import pytest

from feab.app import Session
from feab.app.session import CommandError, is_readonly
from feab.mesh import quality as mq
from tests.helpers import box_mesh
from tests.test_checks import ROOT, meshed, rows

# a regular tetrahedron, positively oriented (C3D10: corners 0-3, mid-sides 01 12 20 03 13 23)
_C = np.array([[1, 1, 1], [-1, 1, -1], [1, -1, -1], [-1, -1, 1]], float)
_E = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
_T = np.arange(10)[None]


def tet10(corners: np.ndarray) -> np.ndarray:
    return np.vstack([corners, [(corners[i] + corners[j]) / 2 for i, j in _E]])


def q1(x: np.ndarray) -> dict:
    q = mq.tet10_quality(x, _T)
    return {k: float(getattr(q, k)[0]) for k in mq.MEASURES}


def test_regular_tet10_is_perfect():
    x = tet10(_C)
    assert np.dot(np.cross(_C[1] - _C[0], _C[2] - _C[0]), _C[3] - _C[0]) > 0
    q = q1(x)
    assert q["jacobian_ratio"] == pytest.approx(1.0)
    assert q["radius_ratio"] == pytest.approx(1.0)
    assert q["min_dihedral"] == pytest.approx(np.degrees(np.arccos(1 / 3))) == pytest.approx(q["max_dihedral"])
    # scale, rotation and translation do not matter
    R = np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))[0]
    R *= np.sign(np.linalg.det(R))
    assert q1(17.0 * x @ R.T + [3, -4, 5]) == pytest.approx(q)


@pytest.mark.parametrize("alpha", [0.4, 0.3, 0.28])
def test_shifted_mid_side_node_gives_the_exact_jacobian_ratio(alpha):
    """The mid-side node of edge 01 at alpha x the edge from corner 0: det J = det J0 (1 + 4 (alpha - 1/2)(u - r)), so at
    corner 0 it is (4 alpha - 1) det J0 and at corner 1 (3 - 4 alpha) det J0: ratio (4 alpha - 1) / (3 - 4 alpha)."""
    x = tet10(_C)
    x[4] = _C[0] + alpha * (_C[1] - _C[0])
    q = q1(x)
    assert q["jacobian_ratio"] == pytest.approx((4 * alpha - 1) / (3 - 4 * alpha))
    assert q["radius_ratio"] == pytest.approx(1.0)                      # the corner tet is still regular
    assert (q["jacobian_ratio"] < mq.JACOBIAN_POOR) == (alpha < 0.29)


def test_curved_mid_side_node_lowers_the_ratio():
    x = tet10(_C)
    e = _C[1] - _C[0]
    x[4] += 0.35 * np.linalg.norm(e) * np.cross(e, _C[2] - _C[0]) / np.linalg.norm(np.cross(e, _C[2] - _C[0]))
    assert 0.0 < q1(x)["jacobian_ratio"] < 0.9


def test_inverted_and_folded_elements_are_invalid():
    x = tet10(_C)
    flipped = x[[0, 2, 1, 3, 6, 5, 4, 7, 9, 8]]                        # corners 1, 2 swapped with their mid-sides
    assert q1(flipped)["jacobian_ratio"] == pytest.approx(-1.0)
    quarter = x.copy()
    quarter[4] = _C[0] + 0.25 * (_C[1] - _C[0])                          # the quarter-point node: det J = 0 at corner 0
    assert q1(quarter)["jacobian_ratio"] == pytest.approx(0.0, abs=1e-12)
    folded = x.copy()
    folded[4] = _C[0] + 0.1 * (_C[1] - _C[0])                            # past the quarter point: det J < 0 there
    q = mq.tet10_quality(np.vstack([x, folded, flipped]), np.arange(30).reshape(3, 10))
    assert q.jacobian_ratio[1] < 0 and list(q.invalid) == [False, True, True]
    assert not q.poor[1:].any()                                          # invalid is counted apart from poor


def test_sliver_has_a_poor_shape_but_a_perfect_jacobian():
    h = 0.02
    q = q1(tet10(np.array([[1, 0, 0], [-1, 0, 0], [0, 1, h], [0, -1, h]], float)))
    q = q1(tet10(np.array([[1, 0, 0], [-1, 0, 0], [0, -1, h], [0, 1, h]], float))) if q["jacobian_ratio"] < 0 else q
    assert q["jacobian_ratio"] == pytest.approx(1.0)                    # straight edges: the Jacobian sees nothing
    assert q["radius_ratio"] < mq.RADIUS_RATIO_POOR
    assert q["min_dihedral"] < mq.DIHEDRAL_MIN_POOR and q["max_dihedral"] > mq.DIHEDRAL_MAX_POOR


def test_degenerate_and_empty():
    flat = tet10(np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], float))
    q = q1(flat)
    assert q["jacobian_ratio"] == 0.0 and q["radius_ratio"] == 0.0 and q["min_dihedral"] == 0.0 and q["max_dihedral"] == 180.0
    e = mq.tet10_quality(np.zeros((0, 3)), np.zeros((0, 10), np.int64))
    assert e.n == 0 and mq.summary(e, np.zeros(0, np.int32), [])["elements"] == 0


def test_chunks_give_the_same_values(monkeypatch):
    m = box_mesh((3.0, 2.0, 9.0), (2, 2, 3))
    rng = np.random.default_rng(0)
    nodes = m.nodes + rng.normal(scale=0.05, size=m.nodes.shape)
    whole = mq.tet10_quality(nodes, m.tets)
    monkeypatch.setattr(mq, "CHUNK", 7)
    parts = mq.tet10_quality(nodes, m.tets)
    for k in (*mq.MEASURES, "centroid"):
        assert np.allclose(getattr(whole, k), getattr(parts, k))


def test_node_minimum():
    tets = np.array([[0, 1, 2, 3], [1, 2, 3, 4]])
    assert list(mq.node_minimum(np.array([0.5, 0.2]), tets, 6, fill=1.0)) == [0.5, 0.2, 0.2, 0.2, 0.2, 1.0]


# ------------------------------------------------------------------------------------------------ distorted box meshes
def _move_mid_node(s: Session, alpha: float) -> int:
    """Move the mid-side node of an inner edge of the cached box mesh to alpha x the edge; returns how many elements share it."""
    m = s.cached_mesh()
    on_surface = np.zeros(m.n_nodes, bool)
    on_surface[m.tris] = True
    for e, t in enumerate(m.tets):
        for k, (i, j) in enumerate(_E):
            mid = t[4 + k]
            if not on_surface[mid]:
                m.nodes[mid] = m.nodes[t[i]] + alpha * (m.nodes[t[j]] - m.nodes[t[i]])
                return int((m.tets[:, 4:] == mid).any(axis=1).sum())
    raise AssertionError("no inner edge")


def test_command_on_a_meshed_box(tmp_path):
    s = meshed(tmp_path)
    assert is_readonly("mesh_quality")
    out = s.run("mesh_quality")
    n = len(s.cached_mesh().tets)
    assert out["mesh"] == "default" and out["elements"] == n and out["invalid"] == 0 and out["poor"] == 0
    assert set(out["parts"]) == {"Box"} and out["parts"]["Box"]["elements"] == n
    assert out["stats"]["jacobian_ratio"]["min"] == pytest.approx(1.0)
    assert len(out["worst"]["radius_ratio"]) == 5 and {"element", "part", "value", "centroid"} <= set(out["worst"]["radius_ratio"][0])
    assert "per_element" not in out and out["thresholds"]["jacobian_poor"] == mq.JACOBIAN_POOR
    full = s.run("mesh_quality", per_element=True, worst=0)
    assert full["worst"] == {} and len(full["per_element"]["jacobian_ratio"]) == n
    with pytest.raises(CommandError, match="unknown mesh|mesh"):
        s.run("mesh_quality", mesh="nope")
    s2 = Session(workdir=tmp_path / "w2", in_process=True)
    s2.run("open", path=str(ROOT / "examples" / "cantilever.feab.json"))
    with pytest.raises(CommandError, match="not generated"):
        s2.run("mesh_quality")


def test_command_reports_the_worst_element_and_its_place(tmp_path):
    s = meshed(tmp_path)
    shared = _move_mid_node(s, 0.1)
    s.cached_mesh().__dict__.pop("_quality", None)
    out = s.run("mesh_quality")
    assert out["invalid"] == shared and out["parts"]["Box"]["invalid"] == shared
    worst = out["worst"]["jacobian_ratio"][0]
    m = s.cached_mesh()
    assert worst["value"] < 0 and np.allclose(worst["centroid"], m.nodes[m.tets[worst["element"], :4]].mean(axis=0))


def test_check_setup_errors_on_inverted_and_warns_on_distorted_elements(tmp_path):
    s = meshed(tmp_path)
    assert s.run("check_setup", analysis="Static") == []                # a good mesh: nothing
    _move_mid_node(s, 0.1)
    s.cached_mesh().__dict__.pop("_quality", None)
    r = rows(s)
    assert r["mesh_inverted"][0]["level"] == "error" and "curvature_elements" in r["mesh_inverted"][0]["message"]

    s = meshed(tmp_path)
    _move_mid_node(s, 0.27)
    r = rows(s)
    assert "mesh_inverted" not in r and r["mesh_distorted"][0]["level"] == "warning"


def test_check_setup_warns_on_many_slivers(tmp_path):
    s = meshed(tmp_path, L=(400.0, 400.0, 2.0), n=(1, 1, 1))             # Kuhn tets of a flat brick: needles and slivers
    r = rows(s)
    assert r["mesh_poor_shape"][0]["level"] == "warning" and "6 of 6" in r["mesh_poor_shape"][0]["message"]


def test_check_setup_errors_on_flat_elements(tmp_path):
    """A flat tet (radius ratio ~1e-12, a dihedral of 180 deg: an edge of one body in a face of another) is an error, not
    a harmless note: it makes the stiffness near-singular and the equilibrium check fail."""
    s = meshed(tmp_path)
    m = s.cached_mesh()
    q = mq.mesh_quality_of(m)
    q.radius_ratio[[3, 7]] = 4e-12
    q.max_dihedral[[3, 7]] = 180.0
    r = rows(s)
    row = r["mesh_degenerate"][0]
    assert row["level"] == "error" and "2 of" in row["message"] and "'Box' (2)" in row["message"]
    assert "worst element 3" in row["message"] or "worst element 7" in row["message"]
    assert "mesh_poor_shape" not in r                                   # counted once, as the error


def test_quality_is_computed_once_per_mesh(tmp_path, monkeypatch):
    calls = []
    real = mq.tet10_quality
    monkeypatch.setattr(mq, "tet10_quality", lambda *a: calls.append(1) or real(*a))
    s = meshed(tmp_path)
    for _ in range(3):
        s.run("check_setup", analysis="Static")
    s.run("mesh_quality")
    assert len(calls) == 1
    mesh = box_mesh((20.0, 20.0, 200.0), (2, 2, 4))                      # a new mesh (another key) is computed again
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("check_setup", analysis="Static")
    s.run("mesh_quality")
    assert len(calls) == 2


def test_hex_mesh_has_no_tets_to_check():
    m = box_mesh((1.0, 1.0, 1.0), (1, 1, 1))
    q = mq.tet10_quality(m.nodes, m.tets[:0])
    assert q.n == 0 and mq.summary(q, m.tet_part[:0], m.part_names)["parts"] == {}


# ------------------------------------------------------------------------------------------------ window
def test_window_colours_the_surface_by_mesh_quality(tmp_path):
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("vtkmodules.vtkRenderingCore")
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication
    from feab.ui.window import MainWindow
    app = QApplication.instance() or QApplication([])
    s = meshed(tmp_path)
    _move_mid_node(s, 0.27)
    w = MainWindow(s, settings=QSettings(str(tmp_path / "ui.ini"), QSettings.Format.IniFormat))
    try:
        w.resize(1000, 700)
        w.show()
        app.processEvents()
        w.cmb_color.setCurrentIndex(w.cmb_color.findData("Mesh quality"))
        app.processEvents()
        sc = w.viewer.scene
        m = s.cached_mesh()
        q = s.run("mesh_quality", per_element=True)
        expect = mq.node_minimum(q["per_element"]["jacobian_ratio"], m.tets, m.n_nodes, fill=1.0)
        assert sc._surf_values is not None and np.allclose(sc._surf_values, expect)
        assert sc.scalar_bar.GetVisibility() and sc.data_range[0] < mq.JACOBIAN_POOR
        assert not w.chk_setup.isChecked()
        w.cmb_color.setCurrentIndex(w.cmb_color.findData("Part"))
        app.processEvents()
        assert sc._surf_values is None
    finally:
        w.close()
        w.deleteLater()
        s.close()
