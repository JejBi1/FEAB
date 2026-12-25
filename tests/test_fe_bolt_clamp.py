"""Clamp force of the joint interface of FE bolts (feab/post/bolt_clamp.py): statics and the dynamic responses.

No Gmsh: the structured two-plate assembly of tests/test_fe_bolt.py (M10 8.8, F_V = 10 kN, P1 on P2, bonded interface
z = 10). References: the internal forces of the P1 elements at the interface (tests/test_fe_bolt.interface_force), the
equilibrium of the head-side plate N = F_A + F_K, VDI 2230 F_K = F_V - (1 - Phi) F_A, the static clamp force of the
same model (quasi-static harmonic limit, settled step load), the integral of the PSD (random RMS).
"""
import dataclasses as dc

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import harmonic, random_vibration, response_spectrum, static, transient
from feab.analyses._space import Space
from feab.discrete import build
from feab.model import Analysis, Box, LoadCase, Selection, load_feature
from feab.post.bolt_dynamics import COMPONENTS
from feab.post.probes import _trapz
from tests.test_fe_bolt import bolted_project, interface_force, two_plates
from tests import test_fe_bolt_dynamics as _dyn
from tests.test_fe_bolt_dynamics import PULL, SIDE, T1, dm_of, response, static_forces

model, basis, basis4 = _dyn.model, _dyn.basis, _dyn.basis4          # the module fixtures of the dynamics tests
F_V = 10000.0
KC = COMPONENTS.index("F_clamp")


def solve_static(F_A=4000.0, n=(8, 8, 4), **bolt):
    m = two_plates(n=n)
    p = bolted_project(F_A, F_V)
    for k, v in bolt.items():
        setattr(p.analyses[0].connections[0], k, v)
    dm = build(p, m, p.analyses[0])
    return m, dm, static.solve(dm)


# ------------------------------------------------------------------------------------------------ statics
def test_static_clamp_force_is_the_interface_force_and_satisfies_the_equilibrium():
    F_A = 4000.0
    m, dm, r = solve_static(F_A)
    reg = dm.info["constraints"]["clamp"]["interfaces"]
    assert len(reg) == 1 and reg[0]["upper"] == "P1" and reg[0]["lower"] == "P2" and reg[0]["dynamic"]
    assert reg[0]["area_mm2"] == pytest.approx(1600.0, rel=1e-12)    # one bolt: the whole interface 40 x 40
    f = r.info["bolts"]["forces"]["M10"]
    assert f["Bolt preload"]["F_clamp"] == pytest.approx(F_V, rel=1e-9)            # preload alone: F_K = F_V
    assert f["Tension"]["F_clamp"] == pytest.approx(interface_force(m, dm, r, 0), rel=1e-12)
    pl = r.info["bolts"]["clamp"]["M10"]["planes"][0]
    c = pl["cases"]["Tension"]
    assert c["F_A"] == pytest.approx(F_A, rel=1e-9)                  # the whole load goes through the plane
    assert c["F_axial_state"] == pytest.approx(c["F_A"] + c["F_K"], rel=1e-12)     # N = F_A + F_K
    phi = c["Phi_FE"]
    assert 0 < phi < 1 and phi == pytest.approx(f["Tension"]["F_axial"] / F_A, rel=1e-9)
    assert c["F_K"] == pytest.approx(F_V - (1 - phi) * F_A, rel=1e-9)               # VDI 2230 (R1), Phi of the FE
    assert abs(c["F_K_FE_minus_VDI"]) < 1e-8 * F_V
    assert pl["preload_F_K"] == pytest.approx(F_V, rel=1e-9) and abs(pl["preload_F_A"]) < 1e-8 * F_V
    op = c["opening"]
    assert op["area_mm2"] == pytest.approx(1600.0, rel=1e-12) and 0 < op["tension_area_mm2"] < op["area_mm2"]
    # int sigma_nn dA of the averaged nodal stresses: the clamp force to a few per cent (measured 2.4 %)
    assert op["F_compression"] - op["F_tension"] == pytest.approx(c["F_K"], rel=0.05)
    assert any("carries tension" in w for w in r.info["warnings"])   # the bonded interface does not open


def test_a_given_phi_gives_a_second_vdi_estimate_and_the_requirements_warn():
    _, _, r = solve_static(4000.0, n=(8, 8, 2), clamp_phi=0.2, clamp_min=7000.0)
    c = r.info["bolts"]["clamp"]["M10"]["planes"][0]["cases"]["Tension"]
    assert c["F_K_VDI_input_Phi"] == pytest.approx(F_V - 0.8 * c["F_A"], rel=1e-12)
    assert c["F_K_req"] == 7000.0 and c["margin"] < 0
    assert any("required F_K,req" in w for w in r.info["warnings"])
    _, _, r = solve_static(4000.0, n=(8, 8, 2), slip_F_Q=1000.0, mu_T=0.1)          # F_K,req = 1000 / 0.1 = 10 kN
    assert r.info["bolts"]["clamp"]["M10"]["F_K_req"]["F_K_req"] == pytest.approx(10000.0)
    assert any("slip" in w for w in r.info["warnings"])
    _, _, r = solve_static(2.0e6, n=(8, 8, 2))                       # a large pull: F_K < 0
    assert r.info["bolts"]["clamp"]["M10"]["planes"][0]["cases"]["Tension"]["F_K"] < 0
    assert any("the joint separates" in w for w in r.info["warnings"])


def test_two_bolts_split_the_interface_into_cells():
    m = two_plates(n=(8, 8, 2))
    p = bolted_project(1000.0, F_V)
    p.selections += [Selection("Head2", faces=[6], box=Box((25.0, 15.0, 19.9), (30.0, 25.0, 20.1))),
                     Selection("Nut2", faces=[5], box=Box((25.0, 15.0, -0.1), (30.0, 25.0, 0.1))),
                     Selection("Head1", faces=[6], box=Box((10.0, 15.0, 19.9), (15.0, 25.0, 20.1))),
                     Selection("Nut1", faces=[5], box=Box((10.0, 15.0, -0.1), (15.0, 25.0, 0.1)))]
    b = {"kind": "bolt", "d": 10.0, "bolt_class": "8.8", "preload": F_V}
    a = p.analyses[0]
    p.analyses = [dc.replace(a, connections=[load_feature({**b, "head": "Head1", "nut": "Nut1", "name": "A"}),
                                             load_feature({**b, "head": "Head2", "nut": "Nut2", "name": "B"})])]
    r = static.solve(build(p, m, p.analyses[0]))
    f = r.info["bolts"]["forces"]
    assert f["A"]["Bolt preload"]["F_clamp"] + f["B"]["Bolt preload"]["F_clamp"] == pytest.approx(2 * F_V, rel=1e-9)
    # mirror cells; the Kuhn tetrahedra of the box mesh are not mirror symmetric (measured 1.6e-4); the boundary
    # nodes x = 20 count one half in each cell (with the nearest-axis rule alone: 5.8e-2)
    assert f["A"]["Bolt preload"]["F_clamp"] == pytest.approx(F_V, rel=1e-3)
    planes = [r.info["bolts"]["clamp"][n]["planes"][0] for n in ("A", "B")]
    assert sum(q["area_mm2"] for q in planes) == pytest.approx(1600.0, rel=1e-12)


# ------------------------------------------------------------------------------------------------ dynamic responses
def test_the_clamp_component_is_linear_in_the_unknowns(model):
    st = static_forces(model, {"Pull": PULL["Pull"]})
    dm = dm_of(model, "harmonic", harmonic, PULL, f_min=1.0, f_max=2.0)
    sp_ = Space(dm, np.zeros_like(dm.g))
    assert sp_.clamp_weights() is not None and len(COMPONENTS) == 9
    import scipy.sparse as sps
    import scipy.sparse.linalg as spl
    up = sps.csr_matrix((sp_.dK, sp_.indices, sp_.indptr), shape=(sp_.n, sp_.n))
    K = up + sps.triu(up, 1).T
    X = spl.spsolve(K.tocsc(), sp_.reduce(dm.F))[:, None]
    assert sp_.bolt_components(X)[0, KC, 0] == pytest.approx(st["Pull"]["F_clamp"], rel=1e-8)


def test_harmonic_quasi_static_clamp_is_the_static_one(model, basis):
    st = static_forces(model, {"Pull": PULL["Pull"], "Side": SIDE["Side"]})
    r = response(model, harmonic, basis, {"Pull": PULL["Pull"], "Side": SIDE["Side"]}, f_min=0.5, f_max=1.0, points=3,
                 damping=0.01, eta=0.0)
    B = r.bolts["M10"]["forces"][0]
    for k, case in enumerate(("Pull", "Side")):
        assert abs(B[KC, k]) == pytest.approx(abs(st[case]["F_clamp"]), rel=1e-6), case
    pk = r.info["bolts"]["peaks"]["M10"]["Pull"]
    assert pk["static_F_clamp"] == F_V and pk["k"] == 1.0
    assert pk["F_clamp_min"] == pytest.approx(F_V - pk["F_clamp_amplitude"], rel=1e-14)
    assert r.bolt_curves("M10")["components"][KC] == "F_clamp"


def test_the_factors_of_the_separation_check_may_be_zero():
    """k 0 = the static clamp force alone; without the entry 1 and 3."""
    from feab.post.bolt_clamp import required
    assert (required({})["k_peak"], required({})["k_random"]) == (1.0, 3.0)
    r = required({"k_peak": 0.0, "k_random": 0.0, "clamp_min": 5.0})
    assert (r["k_peak"], r["k_random"], r["F_K_req"]) == (0.0, 0.0, 5.0)


def test_random_clamp_rms_is_the_integral_of_its_psd(model, basis):
    W = 0.02
    rr = response(model, random_vibration, basis,
                  {"R": [{"kind": "random_base", "direction": [0, 0, 1], "psd": [[1000.0, W], [50000.0, W]]}]},
                  f_min=2000.0, f_max=40000.0, points=60, damping=0.03, eta=0.0)
    psd = rr.bolts["M10"]["psd"][:, KC, 0]
    pk = rr.info["bolts"]["peaks"]["M10"]["R"]
    assert pk["F_clamp_rms"] > 0
    assert pk["F_clamp_rms"] == pytest.approx(np.sqrt(_trapz(psd, rr.frequencies)), rel=1e-12)
    assert pk["F_clamp_k_sigma"] == pytest.approx(3 * pk["F_clamp_rms"], rel=1e-14)
    assert pk["F_clamp_min"] == pytest.approx(F_V - 3 * pk["F_clamp_rms"], rel=1e-14)


def test_srs_clamp_peak_and_the_separation_check(model, basis4):
    m, p = model
    p2 = dc.replace(p, analyses=[dc.replace(p.analyses[0], connections=[dc.replace(p.analyses[0].connections[0],
                                                                                   k_peak=2.0, clamp_min=F_V)])])
    a = Analysis("X", type="response_spectrum", supports=list(p.analyses[0].supports), connections=list(p2.analyses[0].connections),
                 settings={"combination": "srss"},
                 cases=[LoadCase("Shock", [load_feature({"kind": "shock_base", "direction": [0, 0, 1],
                                                        "srs": [[5000.0, 20.0], [100000.0, 40.0]]})])])
    dm = build(p2, m, a, "structural", None, {**response_spectrum.SETTINGS, **a.settings}, False)
    response_spectrum.attach(dm, {"basis": basis4})
    r = response_spectrum.solve(dm)
    pk = r.info["bolts"]["peaks"]["M10"]["Shock"]
    assert pk["F_clamp_peak"] == pytest.approx(r.bolts["M10"]["peak"][0, KC, 0]) and pk["F_clamp_peak"] > 0
    assert pk["k"] == 2.0 and pk["F_clamp_min"] == pytest.approx(F_V - 2 * pk["F_clamp_peak"], rel=1e-14)
    assert any("required F_K,req" in w for w in r.info["warnings"])  # F_K,req = F_V: any dynamic part warns


def test_transient_clamp_history_starts_at_the_preload_and_settles(model):
    st = static_forces(model, {"Pull": PULL["Pull"]})
    w1 = 2 * np.pi / T1
    dm = dm_of(model, "transient", transient, {"Pull": PULL["Pull"], "Rest": []}, end_time=400 * T1 / 20, dt=T1 / 20,
               frames=4, rayleigh_a=w1, rayleigh_b=0.4 / w1)
    r = transient.solve(dm)
    K = r.bolts["M10"]["forces"][:, KC]
    assert np.abs(K[:, 1] - F_V).max() < 1e-6 * F_V                 # preload only: F_K = F_V at every step
    assert K[-1, 0] == pytest.approx(F_V + st["Pull"]["F_clamp"], rel=1e-6)
    pk = r.summary()["bolts"]["M10"]["Pull"]
    assert pk["F_clamp_start"] == pytest.approx(F_V, rel=1e-9) and pk["F_clamp_min"] == pytest.approx(K[:, 0].min())
