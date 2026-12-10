"""Hyperelastic materials and Norton creep in the CalculiX `nonlinear_static`.

Independent references: the exact nominal stress of incompressible uniaxial tension, P = dW/dlambda with
I1 = lambda^2 + 2 / lambda (neo-Hooke, Mooney-Rivlin, Yeoh, Ogden N = 1), and the closed-form creep strain of the Norton
law at constant stress, eps_cr = A sigma^n (t1^(m+1) - t0^(m+1)) / (m + 1). The ccx tests are skipped without ccx.
"""
import numpy as np
import pytest

from feab.analyses import nonlinear_static as nls
from feab.app.results_api import describe
from feab.backends.calculix import nonlinear as ccxnl
from feab.backends.calculix.deck import DeckError
from feab.model import Project, SchemaError
from feab.model.project import hyper_initial
from tests.test_nonlinear_static import bar, needs_ccx

pytestmark = pytest.mark.slow
D1 = 0.002                                     # K0 = 1000 MPa against mu0 = 1 MPa: almost incompressible


def nominal(kind: str, c: dict, lam: float) -> float:
    """Nominal (first Piola-Kirchhoff) stress of incompressible uniaxial tension."""
    i1 = lam ** 2 + 2 / lam - 3
    if kind == "ogden":
        mu, a = c["hyper_mu"], c["hyper_alpha"]
        return 2 * mu / a * (lam ** (a - 1) - lam ** (-a / 2 - 1))
    dW = (c.get("hyper_C10", 0) + 2 * c.get("hyper_C20", 0) * i1 + 3 * c.get("hyper_C30", 0) * i1 ** 2
          + c.get("hyper_C01", 0) / lam)
    return 2 * (lam - lam ** -2) * dW


def hyper(kind: str, **c) -> dict:
    m = {"hyperelastic": kind, "hyper_D1": D1, **c}
    _, _, E0, nu0 = hyper_initial(m)
    return {**m, "E": E0, "nu": min(nu0, 0.4999)}


@needs_ccx
@pytest.mark.parametrize("kind, consts", [("neo_hooke", {"hyper_C10": 0.5}),
                                          ("mooney_rivlin", {"hyper_C10": 0.3, "hyper_C01": 0.2}),
                                          ("yeoh", {"hyper_C10": 0.5, "hyper_C20": -0.02, "hyper_C30": 0.005}),
                                          ("ogden", {"hyper_mu": 1.0, "hyper_alpha": 3.0})])
def test_uniaxial_tension_of_a_rubber_bar_follows_the_exact_nominal_stress(kind, consts):
    P = 1.0                                                      # MPa on the 10 x 10 mm end face (force 100 N)
    p, dm = bar(P, hyper(kind, **consts), initial_increment=0.1, max_increment=0.25)
    r = nls.solve(dm)
    assert r.info["nlgeom"] and "hyperelastic" in r.info["nlgeom_forced"]
    assert not any("differ from the small-strain" in w for w in r.info.get("warnings", []))
    top = np.isclose(dm.nodes[:, 2], 100.0)
    lam = 1 + r.U[top, 2, 0].mean() / 100.0
    assert np.ptp(r.U[top, 2, 0]) < 1e-6 * lam * 100                # a uniform stretch
    assert lam > 1.35                                            # a large strain
    assert nominal(kind, consts, lam) == pytest.approx(P, rel=0.01)
    assert r.S[:, 2, 0].mean() == pytest.approx(lam * P, rel=0.01)   # Cauchy = lambda P (volume kept)
    assert r.info["hyperelastic"] == {"Steel": kind}


@needs_ccx
def test_norton_creep_of_a_bar_under_constant_stress_in_two_steps():
    A, n, s, T = 1e-12, 3.0, 100.0, 1000.0
    p, dm = bar(s, {"creep_A": A, "creep_n": n}, sequence="Pull*1, Pull*0.5", creep_time=T, creep_max_increment=0.1,
                threads=1)
    r = nls.solve(dm)
    e1 = A * s ** n * T                                          # m = 0: steady creep, 1e-3
    e2 = e1 + A * (s / 2) ** n * T
    assert r.peeq is None and r.ceeq is not None
    assert [st["time_s"] for st in r.info["steps"]] == pytest.approx([1 + T, 2 + 2 * T])
    assert r.ceeq[:, 0].mean() == pytest.approx(e1, rel=0.01) and r.ceeq[:, 1].mean() == pytest.approx(e2, rel=0.01)
    top = np.isclose(dm.nodes[:, 2], 100.0)
    assert r.U[top, 2, 0].mean() / 100 == pytest.approx(s / 210000.0 + e1, rel=0.01)
    assert r.U[top, 2, 1].mean() / 100 == pytest.approx(s / 2 / 210000.0 + e2, rel=0.01)
    assert "CEEQ [-]" in describe(r).fields and "PEEQ [-]" not in describe(r).fields
    assert r.summary()["cases"]["Step 2: Pull x0.5"]["max_ceeq"] == pytest.approx(e2, rel=0.01)
    assert r.info["creep"] == {"Steel": {"A": A, "n": n, "m": 0.0}}


@needs_ccx
def test_time_hardening_creep_uses_the_total_time():
    """eps_cr' = A sigma^n t^m with t = the total time of CalculiX: the hold runs from t0 = 1 s (the load step) to 1 + T."""
    A, n, m, s, T = 1e-12, 3.0, -0.2, 100.0, 1000.0
    p, dm = bar(s, {"creep_A": A, "creep_n": n, "creep_m": m}, creep_time=T, threads=1)
    r = nls.solve(dm)
    exact = A * s ** n * ((1 + T) ** (m + 1) - 1) / (m + 1)
    assert r.ceeq[:, 0].mean() == pytest.approx(exact, rel=0.02)


# ------------------------------------------------------------------------------------------------ without ccx
def test_cards_and_steps_of_the_deck(tmp_path):
    p, dm = bar(1.0, hyper("yeoh", hyper_C10=0.5, hyper_C20=-0.02, hyper_C30=0.005))
    extras = [ccxnl.material_cards(dm.info["material_data"]["Steel"])]
    with pytest.raises(DeckError, match="needs NLGEOM"):
        ccxnl.write_nonlinear_deck(dm, tmp_path / "a.inp", [(0, 1.0)], [None], extras=extras)
    ccxnl.write_nonlinear_deck(dm, tmp_path / "a.inp", [(0, 1.0)], [None], extras=extras, nlgeom=True)
    txt = (tmp_path / "a.inp").read_text()
    assert "*HYPERELASTIC, YEOH\n5.000000000000e-01, -2.000000000000e-02, 5.000000000000e-03, 2.000000000000e-03, " in txt
    assert "*ELASTIC" not in txt and "*VISCO" not in txt
    assert ccxnl.material_cards({"hyperelastic": "ogden", "hyper_mu": 1, "hyper_alpha": 3, "hyper_D1": D1})[0].startswith(
        "*HYPERELASTIC, OGDEN, N=1\n1.0")
    p, dm = bar(100.0, {"creep_A": 1e-12, "creep_n": 3, "creep_m": -0.2})
    extras = [ccxnl.material_cards(dm.info["material_data"]["Steel"])]
    w = ccxnl.write_nonlinear_deck(dm, tmp_path / "b.inp", [(0, 1.0), (0, 0.5)], [None], extras=extras, creep_time=50.0)
    txt = (tmp_path / "b.inp").read_text()
    assert "*ELASTIC\n" in txt and "*CREEP, LAW=NORTON\n1.000000000000e-12, 3.0" in txt
    assert txt.count("*VISCO, CETOL=1.000000000000e-05\n") == 2 and txt.count("*STATIC\n") == 2
    assert w["step_end_times"] == [51.0, 102.0] and "S, PEEQ" in txt
    assert ccxnl._by_step([0.5, 1.0, 51.0, 51.0000001, 60.0, 102.0], 2, float, w["step_end_times"]) == [51.0000001, 102.0]


def test_initial_moduli_and_schema_refusals():
    mu, K, E0, nu0 = hyper_initial({"hyperelastic": "mooney_rivlin", "hyper_C10": 0.3, "hyper_C01": 0.2, "hyper_D1": 0.01})
    assert (mu, K) == pytest.approx((1.0, 200.0)) and E0 == pytest.approx(9 * 200 / 601) and nu0 == pytest.approx(598 / 1202)
    assert hyper_initial({"hyperelastic": "ogden", "hyper_mu": 2.0, "hyper_C10": 9.0, "hyper_D1": 0.01})[0] == 2.0

    def load(**m):
        return Project.from_json('{"materials": [%s]}' % __import__("json").dumps({"name": "R", "E": 5.0, "nu": 0.49, **m}))

    for bad, msg in (({"hyperelastic": "neo_hooke", "hyper_C10": 0.5}, "D1 > 0"),
                     ({"hyperelastic": "mooney_rivlin", "hyper_C10": 0.5, "hyper_D1": D1}, "hyper_C01"),
                     ({"hyperelastic": "ogden", "hyper_mu": 1.0, "hyper_alpha": -2.0, "hyper_D1": D1}, "mu alpha > 0"),
                     ({"hyperelastic": "neo_hooke", "hyper_C10": -0.5, "hyper_D1": D1}, "positive initial shear"),
                     ({"hyperelastic": "neo_hooke", "hyper_C10": 0.5, "hyper_D1": D1, "creep_A": 1e-9}, "creep together"),
                     ({"hyperelastic": "neo_hooke", "hyper_C10": 0.5, "hyper_D1": D1, "model": "orthotropic", "E2": 1, "E3": 1,
                       "G12": 1, "G13": 1, "G23": 1}, "isotropic"),
                     ({"hyperelastic": "arruda_boyce"}, "arruda_boyce"),
                     ({"hyperelastic": "neo_hooke", "hyper_C10": 0.5, "hyper_D1": -1.0}, "hyper_D1"),
                     ({"creep_A": 1e-9, "creep_m": -1.0}, "m must be > -1")):
        with pytest.raises(SchemaError, match=msg):
            load(**bad)
    from feab.model.schema import dump
    from feab.model.project import compact
    saved = compact({"materials": [dump(load().materials[0])]})["materials"][0]
    assert not any(k.startswith(("hyper", "creep")) for k in saved)       # unused: not written (older files stay equal)


def test_creep_refusals_of_the_analysis():
    p, dm = bar(100.0, {"creep_A": 1e-12, "creep_n": 3, "Re": 250.0, "plastic_Et": 2100.0, "plastic_hardening": "kinematic"},
                creep_time=10.0)
    with pytest.raises(DeckError, match="isotropic hardening only"):
        nls.solve(dm)
    p, dm = bar(100.0, {"creep_A": 1e-12, "creep_n": 3}, creep_time=10.0, limit_load=1.0)
    with pytest.raises(DeckError, match="limit load"):
        nls.solve(dm)


def test_ceeq_survives_save_and_load(tmp_path):
    n = 4
    r = nls.NonlinearResults(["S1"], np.zeros((n, 3, 1)), np.zeros((n, 6, 1)), np.zeros((n, 1)), {}, {}, {}, None, None,
                             None, np.full((n, 1), 2e-3))
    r.save(tmp_path / "r.npz")
    back = nls.NonlinearResults.load(tmp_path / "r.npz")
    assert back.peeq is None and np.array_equal(back.ceeq, r.ceeq)
