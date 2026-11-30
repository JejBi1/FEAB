"""Prestressed natural frequencies (stress stiffening): (K + K_G) phi = lambda M phi.

Pinned-pinned column (half model, symmetry plane at mid-length): its bending modes are sines, so stress stiffening gives
f^2 = f0^2 (1 + N / N_cr) with N > 0 in tension (Timoshenko & Gere); the FE buckling load of the same model is N_cr."""
import numpy as np
import pytest

from feab.analyses import modal
from feab.analyses._eigen import EigenError
from tests.helpers import box_mesh
from tests.test_buckling import A_, B_, E, I_, PIN, RHO, project, run, static_of

L = 400.0


@pytest.fixture(scope="module")
def column():
    m = box_mesh((B_, B_, L / 2), (2, 2, 20))
    unit = project(PIN, {"P": [{"kind": "pressure", "selection": "F5", "value": 1.0}]})
    lam = run(unit, m, modes=2).load_factors                     # critical pressures [MPa] of the x / y pair of this mesh
    plain = run(unit, m, "modal", base=False, modes=2)
    return m, lam, plain


def prestressed(m, p_MPa, **kw):
    """Modal analysis with the static state of an end pressure p (positive = compression) as its base state."""
    p = project(PIN, {"P": [{"kind": "pressure", "selection": "F5", "value": float(p_MPa)}]})
    return run(p, m, "modal", **{"modes": 2, **kw})


def test_plain_frequency_against_beam_theory(column):
    _, _, plain = column
    f0 = (np.pi / L) ** 2 * np.sqrt(E * I_ / (RHO * A_)) / (2 * np.pi)
    assert plain.frequencies[0] == pytest.approx(f0, rel=0.01)                     # measured -0.1 %
    assert "prestress" not in plain.info


def test_zero_prestress_is_the_plain_analysis_exactly(column):
    m, _, plain = column
    r = prestressed(m, 0.0)
    assert np.array_equal(r.eigenvalues, plain.eigenvalues) and np.array_equal(r.shapes, plain.shapes)
    assert r.info["prestress"]["max_principal_MPa"] == 0.0


@pytest.mark.parametrize("frac", [-0.5, 0.5, 0.9])            # N / N_cr: tension -0.5, compression 0.5 and 0.9
def test_stress_stiffening_follows_the_axial_force(column, frac):
    m, lam, plain = column
    r = prestressed(m, frac * lam[0])
    ratio = (r.frequencies[:2] / plain.frequencies[:2]) ** 2
    # each mode of the x / y pair against its own critical load (the pair differs by 1.4e-4 on this mesh); measured <= 1e-4
    assert ratio == pytest.approx(1 - frac * lam[0] / lam, rel=5e-4)
    assert r.info["sturm"]["complete"]


def test_frequency_goes_to_zero_at_the_critical_load(column):
    m, lam, plain = column
    r = prestressed(m, 0.98 * lam[0])                             # near-singular K + K_G: the larger shift keeps the count
    assert r.info["sturm"]["complete"]
    assert (r.frequencies[0] / plain.frequencies[0]) ** 2 == pytest.approx(0.02, rel=1e-2)
    with pytest.raises(EigenError, match="above the critical load"):
        prestressed(m, 1.5 * lam[0])


def test_dense_path_above_the_critical_load_is_an_error(monkeypatch):
    m = box_mesh((B_, B_, 100.0), (1, 1, 5))
    p = project(PIN, {"P": [{"kind": "pressure", "selection": "F5", "value": 1.0}]})
    lam = run(p, m, modes=1).load_factors[0]
    monkeypatch.setattr(modal, "DENSE_LIMIT", 10 ** 6)
    ok = prestressed(m, 0.5 * lam)
    assert ok.info["method"].startswith("dense") and ok.frequencies[0] > 0
    with pytest.raises(EigenError, match="above the critical load"):
        prestressed(m, 1.5 * lam)


def test_prestress_of_the_chosen_case():
    m = box_mesh((B_, B_, 100.0), (1, 1, 5))
    p = project(PIN, {"T": [{"kind": "pressure", "selection": "F5", "value": -20.0}],
                      "C": [{"kind": "pressure", "selection": "F5", "value": 20.0}]})
    base = static_of(p, m)
    up = run(p, m, "modal", base=base, modes=1, base_case="T").frequencies[0]
    down = run(p, m, "modal", base=base, modes=1, base_case="C").frequencies[0]
    plain = run(p, m, "modal", base=False, modes=1).frequencies[0]
    assert down < plain < up
    assert up ** 2 + down ** 2 == pytest.approx(2 * plain ** 2, rel=1e-6)   # lambda linear in K_G: symmetric about plain
