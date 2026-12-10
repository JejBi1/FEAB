"""Derived result fields of `feab.app.results_api`: principal stresses and Tresca of a static result, displacements and
stresses in the axes of a coordinate system (`with_csys`)."""
from __future__ import annotations

import numpy as np
import pytest

from feab.app.results_api import ResultView, STRESS_3D, describe, principal_stresses, with_csys
from feab.kernel.recovery import von_mises
from feab.model.project import CoordinateSystem
from feab.post import StaticResults


def test_principal_stresses_of_known_states():
    S = np.array([[100.0, 0, 0, 0, 0, 0],                # uniaxial
                  [0, 0, 0, 50.0, 0, 0],                 # pure shear in x-y: +-50
                  [10.0, 20.0, 30.0, 4.0, 5.0, 6.0]])
    P = principal_stresses(S)
    assert P[0] == pytest.approx([100.0, 0.0, 0.0], abs=1e-12) and P[1] == pytest.approx([50.0, 0.0, -50.0], abs=1e-12)
    assert P[2].sum() == pytest.approx(60.0) and np.all(np.diff(P, axis=1) <= 0)


def test_closed_form_principal_stresses_match_lapack_also_for_double_values():
    """The closed form of the cubic, LAPACK where two principal stresses are (nearly) equal: to 1e-12 of the stress
    everywhere, ordered, float64."""
    rng = np.random.default_rng(7)
    rows = [rng.standard_normal((2000, 6)) * 100, rng.standard_normal((200, 6)) + 1e4,
            np.array([[5.0, 5, 5, 0, 0, 0], [0.0] * 6, [0, 0, 0, 3.0, 3, 3], [1.0, 1, 0, 0, 0, 0], [1e-300, 0, 0, 0, 0, 0],
                      [2.0, 2, 1, 0, 0, 1e-9]])]
    for _ in range(600):                                     # rotated tensors with two equal or nearly equal values
        lam = rng.standard_normal(3) * 100
        lam[1] = lam[0 if rng.random() < 0.5 else 2] * (1 + 10.0 ** rng.uniform(-16, -1))
        Q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
        T = Q @ np.diag(lam) @ Q.T + (1e3 if rng.random() < 0.3 else 0.0) * np.eye(3)
        rows.append(np.array([[T[0, 0], T[1, 1], T[2, 2], T[0, 1], T[0, 2], T[1, 2]]]))
    S = np.vstack(rows)
    P = principal_stresses(S)
    T = np.zeros((len(S), 3, 3))
    for c, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))):
        T[:, i, j] = T[:, j, i] = S[:, c]
    ref = np.linalg.eigvalsh(T)[:, ::-1]
    scale = np.maximum(np.abs(S).max(axis=1), 1e-300)
    assert P.dtype == np.float64 and (np.abs(P - ref).max(axis=1) / scale).max() < 1e-12
    assert np.all(np.diff(P, axis=1) <= 0)


def test_static_view_has_principal_fields():
    n = 4
    S = np.zeros((n, 6, 1))
    S[:, 0, 0], S[:, 3, 0] = 30.0, 40.0                 # Sxx = 30, Sxy = 40: 15 +- 42.72
    res = StaticResults(["c"], np.zeros((n, 3, 1)), S, von_mises(S), {}, {}, {})
    v = describe(res)
    r = np.hypot(15.0, 40.0)
    assert v.field("S1 [MPa]")[0] == pytest.approx(15.0 + r) and v.field("S3 [MPa]")[0] == pytest.approx(15.0 - r)
    assert v.field("Tresca [MPa]") == pytest.approx(np.full(n, 2 * r)) and v.field("S2 [MPa]") == pytest.approx(np.zeros(n))


def test_cylindrical_components():
    nodes = np.array([[2.0, 0, 1], [0, 3.0, 1], [-1.0, 0, 5]])
    radial = nodes * [1, 1, 0] / np.linalg.norm(nodes * [1, 1, 0], axis=1)[:, None]
    U = 2.0 * radial + [0, 0, 0.5]
    S6 = np.zeros((3, 6))
    S6[:, 0] = 1.0                                       # sigma = e_x e_x everywhere
    fields = {nm: (lambda k, j, c=c: S6[:, c]) for c, nm in enumerate(STRESS_3D)}
    v = ResultView("static", ["c"], fields, lambda k, j: U, STRESS_3D[0])
    cyl = with_csys(v, nodes, CoordinateSystem("cyl", kind="cylindrical"))
    assert cyl.field("Ur [mm] (cyl)") == pytest.approx([2.0] * 3) and cyl.field("Ut [mm] (cyl)") == pytest.approx([0.0] * 3, abs=1e-12)
    assert cyl.field("Uz [mm] (cyl)") == pytest.approx([0.5] * 3)
    assert cyl.field("Srr [MPa] (cyl)") == pytest.approx([1.0, 0.0, 1.0], abs=1e-12)
    assert cyl.field("Stt [MPa] (cyl)") == pytest.approx([0.0, 1.0, 0.0], abs=1e-12)
    assert STRESS_3D[0] in cyl.fields and "Srr [MPa] (cyl)" not in v.fields          # the global fields stay, v is unchanged
    rect = with_csys(v, nodes, CoordinateSystem("r", z=(0, 0, 1), x=(0, 1, 0)))       # x' = global y
    assert rect.field("U1 [mm] (r)")[1] == pytest.approx(2.0) and rect.field("S22 [MPa] (r)") == pytest.approx([1.0] * 3)
