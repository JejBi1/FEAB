"""The numerics of the mesh convergence check (feab.post.convergence) without a mesher: peaks, case choice, settings of a
refinement level, the element size and the warnings of a series."""
import types

import numpy as np
import pytest

from feab.post import convergence as conv
from tests.helpers import box_mesh


def test_pick_peaks_are_the_highest_values_at_least_a_radius_apart():
    X = np.array([[0.0, 0, 0], [1.0, 0, 0], [5.0, 0, 0], [5.5, 0, 0], [20.0, 0, 0]])
    v = np.array([4.0, 5.0, 3.0, 2.9, 1.0])
    assert conv.pick_peaks(v, X, 3, 2.0) == [1, 2, 4]          # node 0 is 1 from node 1; node 3 is 0.5 from node 2
    assert conv.pick_peaks(v, X, 2, 0.0) == [1, 0]
    assert conv.pick_peaks(v, X, 9, 2.0) == [1, 2, 4]


def test_case_index_and_result_points():
    res = types.SimpleNamespace(case_names=["a", "b"])
    assert conv.case_index(res, "b") == 1
    with pytest.raises(conv.ConvergenceError, match="no load case 'c' .cases: a, b."):
        conv.case_index(res, "c")
    with pytest.raises(conv.ConvergenceError, match="2 load cases: choose one with case"):
        conv.case_index(res, "")
    assert conv.case_index(types.SimpleNamespace(case_names=["only"]), "") == 0
    m = box_mesh((1, 1, 1), (1, 1, 1))
    n = len(m.nodes)
    assert conv.result_points(types.SimpleNamespace(vm=np.zeros((n, 1)), info={}), m) is m.nodes
    res = types.SimpleNamespace(vm=np.zeros((n + 2, 1)), info={"open_root": {"original_of_extra": [3, 0]}})
    assert np.array_equal(conv.result_points(res, m), np.concatenate([m.nodes, m.nodes[[3, 0]]]))
    with pytest.raises(conv.ConvergenceError, match="no record of the copied nodes"):
        conv.result_points(types.SimpleNamespace(vm=np.zeros((n + 2, 1)), info={}), m)


def test_scale_mesh_settings_global_and_local():
    d = {"size": 6.0, "min_size": 3.0, "part_sizes": {"A": 4.0}, "spheres": [{"size": 1.0}], "face_sizes": [{"size": 2.0}]}
    g = conv.scale_mesh_settings({**d, "spheres": [{"size": 1.0}], "face_sizes": [{"size": 2.0}]}, 2.0, "global")
    assert g == {"size": 3.0, "min_size": 1.5, "part_sizes": {"A": 2.0}, "spheres": [{"size": 0.5}], "face_sizes": [{"size": 1.0}]}
    loc = conv.scale_mesh_settings({**d, "spheres": [{"size": 1.0}], "face_sizes": [{"size": 2.0}]}, 2.0, "local")
    assert loc["size"] == 6.0 and loc["spheres"] == [{"size": 0.5}] and loc["face_sizes"] == [{"size": 1.0}]


def test_element_size_of_a_box_mesh():
    m = box_mesh((2.0, 3.0, 4.0), (2, 2, 2))
    assert conv.element_size(m) == pytest.approx((24.0 / len(m.tets)) ** (1 / 3), rel=1e-12)


def test_assess_warns_about_a_moving_maximum_and_a_maximum_at_a_support():
    h = [1.0, 1.5, 2.25]
    rows = [{"level": i, "h": hh, "value": 100.0 + 5.0 * hh ** 2, "location": [10.0 * i, 0, 0]} for i, hh in enumerate(h)]
    rows[-1]["at_support"] = "Root"
    out = conv.assess(rows, "max_von_mises", 2.0)
    assert rows[1]["moved_mm"] == pytest.approx(10.0) and rows[2]["moved_mm"] == pytest.approx(10.0)
    assert any("level 1: the maximum moved" in w for w in out["warnings"]) and any("at the support 'Root'" in w for w in out["warnings"])
    assert out["extrapolated"] == pytest.approx(100.0, rel=1e-9) and out["p"] == pytest.approx(2.0, rel=1e-6)
    rows = [{"level": i, "h": hh, "value": 1.0, "location": None} for i, hh in enumerate([1.0, 1.0])]
    with pytest.raises(conv.ConvergenceError, match="same representative element size"):
        conv.assess(rows, "frequency", 4.0)
