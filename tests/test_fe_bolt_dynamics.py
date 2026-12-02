"""FE bolt in the response analyses (harmonic, random vibration, response spectrum) and in the structural time
integrations (transient, explicit dynamics).

No Gmsh: the structured two-plate assembly of tests/test_fe_bolt.py (M10 8.8, F_V = 10 kN, supports on two strips of
the bottom face). References: the static bolt forces of the same model (quasi-static limit, settled step load, the
preload state), the direct complex solution (harmonic), the harmonic transfer function (random PSD), a hand mode
combination with the static 1 g bolt force (response spectrum), and the implicit integration (explicit).
"""
import dataclasses as dc
import json

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import (_dynamics, explicit_dynamics, harmonic, modal, random_vibration, response_spectrum, static,
                           transient)
from feab.analyses._response import ResponseError
from feab.analyses._space import Space
from feab.app.session import Session
from feab.discrete import build
from feab.kernel.solver import Upper
from feab.model import Analysis, LoadCase, load_feature
from feab.post import ResponseResults, TransientResults
from feab.post.probes import _trapz
from tests.test_fe_bolt import bolted_project, two_plates

RHO, G = 7.85e-9, 9810.0
F_V = 10000.0
PULL = {"Pull": [{"kind": "force", "selection": "Top", "F": [0.0, 0.0, 1000.0]}]}
SIDE = {"Side": [{"kind": "force", "selection": "Top", "F": [500.0, 0.0, 0.0]}]}


@pytest.fixture(scope="module")
def model():
    m = two_plates(n=(8, 8, 2))
    p = bolted_project(F_A=1000.0, F_V=F_V)
    p.materials[0].rho = RHO
    return m, p


def dm_of(model, type_, mod, cases=None, connections=True, **settings):
    m, p = model
    a = Analysis("X", type=type_, supports=list(p.analyses[0].supports),
                 connections=list(p.analyses[0].connections) if connections else [], settings=settings,
                 cases=[LoadCase(k, [load_feature(x) for x in v]) for k, v in (cases or {}).items()])
    return build(p, m, a, "structural", None, {**mod.SETTINGS, **a.settings}, False)


@pytest.fixture(scope="module")
def basis(model):
    return modal.solve(dm_of(model, "modal", modal, modes=10.0))


@pytest.fixture(scope="module")
def basis4(model):
    return modal.solve(dm_of(model, "modal", modal, modes=4.0))


def static_forces(model, cases):
    m, p = model
    p = dc.replace(p, analyses=[dc.replace(p.analyses[0], cases=[LoadCase(k, [load_feature(x) for x in v])
                                                                   for k, v in cases.items()])])
    return static.solve(build(p, m, p.analyses[0])).info["bolts"]["forces"]["M10"]


def response(model, mod, basis, cases, **settings):
    dm = dm_of(model, mod.__name__.rsplit(".", 1)[-1], mod, cases, **settings)
    mod.attach(dm, {"basis": basis})
    return mod.solve(dm)


# ------------------------------------------------------------------------------------------------ the reduced space
def test_the_mode_shapes_are_recovered_in_the_reduced_unknowns(model, basis):
    dm = dm_of(model, "harmonic", harmonic, PULL, f_min=1.0, f_max=2.0)
    harmonic.attach(dm, {"basis": basis})
    sp_ = Space(dm, np.zeros_like(dm.g))
    phi = sp_.from_mesh(dm.arrays["phi"])
    K, M = Upper(sp_.n, sp_.indptr, sp_.indices, sp_.dK), Upper(sp_.n, sp_.indptr, sp_.indices, sp_.consistent_mass())
    lam = dm.arrays["lam"]
    res = np.linalg.norm(K @ phi - (M @ phi) * lam, axis=0) / np.linalg.norm(K @ phi, axis=0)
    assert res.max() < 1e-7                                          # the extra nodes fit the rigid faces exactly
    assert np.allclose(np.einsum("ij,ij->j", phi, M @ phi), 1.0, rtol=1e-9)
    assert np.abs(sp_.expand(phi, offsets=False) - dm.arrays["phi"]).max() < 1e-12 * np.abs(phi).max()


def test_a_basis_without_the_bolts_is_refused(model):
    plain = modal.solve(dm_of(model, "modal", modal, connections=False, modes=2.0))
    dm = dm_of(model, "harmonic", harmonic, PULL, f_min=1.0, f_max=2.0)
    with pytest.raises(ResponseError, match="bolts"):
        harmonic.attach(dm, {"basis": plain})


# ------------------------------------------------------------------------------------------------ harmonic
def test_harmonic_bolt_force_modal_equals_direct(model):
    # the bolt force is carried mostly by the static correction (the high modes): 30 modes and f < 0.3 f1 keep the
    # truncation error (omega / omega_31)^2 small; measured: N 6e-4 (10 modes: 3.6e-3), Vy and the head moments 2e-5
    b30 = modal.solve(dm_of(model, "modal", modal, modes=30.0))
    out = {}
    for meth in ("modal", "direct"):
        out[meth] = response(model, harmonic, b30, {"Shake": PULL["Pull"] + SIDE["Side"]}, f_min=100.0, f_max=6000.0,
                             points=12, method=meth, damping=0.0, eta=0.02).bolts["M10"]["forces"][:, :, 0]
    a, b = out["modal"], out["direct"]
    assert np.abs(a[:, 0] - b[:, 0]).max() < 1e-3 * np.abs(b[:, 0]).max()
    for c in (1, 2, 4, 6):                                           # Vy, Vz and the bending moments
        assert np.abs(a[:, c] - b[:, c]).max() < 1e-4 * np.abs(b[:, c]).max(), c
    assert np.abs(a[0] - b[0]).max() < 1e-5 * np.abs(b[0]).max()     # 100 Hz: quasi-static, both exact


def test_harmonic_low_frequency_bolt_force_is_the_static_one(model, basis):
    st = static_forces(model, {"Pull": PULL["Pull"], "Side": SIDE["Side"]})
    r = response(model, harmonic, basis, {"Pull": PULL["Pull"], "Side": SIDE["Side"]}, f_min=0.5, f_max=1.0, points=3,
                 damping=0.01, eta=0.0)
    B = r.bolts["M10"]["forces"][0]                                  # (8, nc) at 0.5 Hz (f1 = 20.7 kHz)
    mag = _space_magnitudes(B.real)
    for k, case in enumerate(("Pull", "Side")):
        for q in ("F_axial", "F_shear", "M_bending"):
            assert mag[q][k] == pytest.approx(abs(st[case][q]), rel=1e-6), (case, q)
        assert np.abs(B[:, k].imag).max() < 1e-6 * np.abs(B[:, k].real).max()
    pk = r.info["bolts"]["peaks"]["M10"]["Pull"]
    assert pk["static_F_axial"] == F_V and pk["F_axial_max"] == pytest.approx(F_V + pk["F_axial_amplitude"])
    assert r.info["bolt_preload"]["source"] == "F_V of the bolt feature" and r.info["bolt_kind"] == "harmonic"


def _bolt_magnitudes(B):
    """Real components (..., 8, ...) on axis -2 -> F_axial, F_shear = |V|, M_bending = the larger end |M|, M_torsion."""
    Bm = np.moveaxis(B, -2, 0)
    return {"F_axial": Bm[0], "F_shear": np.hypot(Bm[1], Bm[2]),
            "M_bending": np.maximum(np.hypot(Bm[4], Bm[5]), np.hypot(Bm[6], Bm[7])), "M_torsion": Bm[3]}


def _space_magnitudes(B):
    return _bolt_magnitudes(np.abs(B))


def test_harmonic_bolt_curves_survive_the_result_file(model, basis, tmp_path):
    r = response(model, harmonic, basis, PULL, f_min=100.0, f_max=5000.0, points=5)
    r.save(tmp_path / "h.npz")
    r2 = ResponseResults.load(tmp_path / "h.npz")
    assert np.array_equal(r2.bolts["M10"]["forces"], r.bolts["M10"]["forces"])
    cur = r2.bolt_curves("M10")
    assert cur["components"][0] == "N" and len(cur["values"]) == len(r.frequencies)
    json.dumps(cur, allow_nan=False)
    assert r2.summary()["bolts"]["M10"]["Pull"]["F_axial_amplitude"] > 0
    with pytest.raises(KeyError, match="no bolt"):
        r2.bolt_curves("M12")


# ------------------------------------------------------------------------------------------------ random vibration
def test_random_bolt_psd_is_the_harmonic_transfer_and_its_rms_the_integral(model, basis):
    W, zeta = 0.02, 0.03
    grid = {"f_min": 2000.0, "f_max": 40000.0, "points": 60, "damping": zeta, "eta": 0.0}
    rr = response(model, random_vibration, basis,
                  {"R": [{"kind": "random_base", "direction": [0, 0, 1], "psd": [[1000.0, W], [50000.0, W]]}]}, **grid)
    rh = response(model, harmonic, basis, {"H": [{"kind": "sine_base", "direction": [0, 0, 1], "g": 1.0}]}, **grid)
    f, fh = rr.frequencies, rh.frequencies
    common, i, j = np.intersect1d(f, fh, return_indices=True)
    assert len(common) >= 50
    Pr = rr.bolts["M10"]["psd"][i, :, 0]                             # (nf, 8) N^2/Hz
    Ph = np.abs(rh.bolts["M10"]["forces"][j, :, 0]) ** 2 * W         # |N per g|^2 x W
    for c in (0, 1, 4):
        assert np.allclose(Pr[:, c], Ph[:, c], rtol=1e-9, atol=1e-12 * Ph[:, c].max()), c
    pk = rr.info["bolts"]["peaks"]["M10"]["R"]
    psd = rr.bolts["M10"]["psd"][:, :, 0]
    assert pk["F_axial_rms"] == pytest.approx(np.sqrt(_trapz(psd[:, 0], f)), rel=1e-12)
    assert pk["F_shear_rms"] == pytest.approx(np.sqrt(_trapz(psd[:, 1] + psd[:, 2], f)), rel=1e-12)
    assert pk["F_axial_3sigma"] == pytest.approx(3 * pk["F_axial_rms"], rel=1e-14)
    assert pk["F_axial_min"] == pytest.approx(F_V - pk["F_axial_3sigma"]) and rr.info["bolt_kind"] == "random"


# ------------------------------------------------------------------------------------------------ response spectrum
def test_srs_bolt_peak_is_the_hand_mode_combination(model, basis4):
    tb = [[5000.0, 20.0], [100000.0, 40.0]]
    r = response(model, response_spectrum, basis4, {"Shock": [{"kind": "shock_base", "direction": [0, 0, 1], "srs": tb}]},
                 combination="srss")
    peak = r.bolts["M10"]["peak"][0, :, 0]
    # hand: modal bolt forces of the reduced mode shapes and the missing mass from a direct static solve K^-1 (-M r)
    import scipy.sparse as sps
    import scipy.sparse.linalg as spl
    dm = dm_of(model, "response_spectrum", response_spectrum, {"Shock": []})
    response_spectrum.attach(dm, {"basis": basis4})
    sp_ = Space(dm, np.zeros_like(dm.g))
    up = sps.csr_matrix((sp_.dK, sp_.indices, sp_.indptr), shape=(sp_.n, sp_.n))
    mu = sps.csr_matrix((sp_.consistent_mass(), sp_.indices, sp_.indptr), shape=(sp_.n, sp_.n))
    K, M = up + sps.triu(up, 1).T, mu + sps.triu(mu, 1).T
    L = -(M @ sp_.translation([0.0, 0.0, 1.0]))                      # unit base acceleration in +z
    phi = sp_.from_mesh(dm.arrays["phi"])
    Nj = sp_.bolt_components(phi)[0]                                 # (8, k)
    lam = dm.arrays["lam"]
    p = phi.T @ L
    assert np.allclose(p, -dm.arrays["gamma"][:, 2], rtol=1e-9)      # = -Gamma_z of the basis
    Nst = sp_.bolt_components(spl.spsolve(K.tocsc(), L)[:, None])[0, 0, 0]
    fj = np.sqrt(lam) / (2 * np.pi)
    sa = G * np.exp(np.interp(np.log(fj), np.log([5000.0, 100000.0]), np.log([20.0, 40.0])))
    q = np.abs(p) * sa / lam
    NR = Nst - Nj[0] @ (p / lam)                                     # bolt force of the static correction per mm/s^2
    hand = np.sqrt(((Nj[0] * np.sign(p) * q) ** 2).sum() + (NR * G * 40.0) ** 2)
    assert peak[0] == pytest.approx(hand, rel=1e-6)
    assert r.info["bolts"]["peaks"]["M10"]["Shock"]["F_axial_peak"] == pytest.approx(peak[0])
    assert r.info["bolt_kind"] == "spectrum" and r.bolt_curves("M10")["key"] == "peak"


# ------------------------------------------------------------------------------------------------ time integration
T1 = 1.0 / 20733.0                                                   # period of the first mode [s]


def test_transient_with_the_preload_only_stays_at_rest(model):
    dm = dm_of(model, "transient", transient, {"Rest": []}, end_time=40 * T1 / 20, dt=T1 / 20, frames=4)
    r = transient.solve(dm)
    N = r.bolts["M10"]["forces"][:, 0, 0]
    assert np.abs(N - F_V).max() < 1e-6 * F_V
    sr = static.solve(build(model[1], model[0], model[1].analyses[0]))
    u0 = sr.U[:, :, sr.case_names.index("Bolt preload")]
    assert np.abs(r.U[:, :, -1, 0] - u0).max() < 1e-8 * np.abs(u0).max()   # the start state is the static preload state
    assert np.ptp(r.umax[:, 0]) < 1e-9 * r.umax[0, 0]
    assert r.info["bolts"]["start_state"].startswith("preload") and r.info["bolt_preload_N"]["M10"] == F_V
    re = explicit_dynamics.solve(dm_of(model, "explicit_dynamics", explicit_dynamics, {"Rest": []}, end_time=10 * T1 / 20,
                                       dt=T1 / 20, frames=2))
    assert np.abs(re.bolts["M10"]["forces"][:, 0, 0] - F_V).max() < 1e-6 * F_V


def test_transient_step_load_settles_to_the_static_bolt_force(model):
    st = static_forces(model, {"Pull": PULL["Pull"], "Side": SIDE["Side"]})
    w1 = 2 * np.pi / T1
    dm = dm_of(model, "transient", transient, {"Pull": PULL["Pull"], "Side": SIDE["Side"], "Rest": []},
               end_time=400 * T1 / 20, dt=T1 / 20, frames=4, rayleigh_a=w1, rayleigh_b=0.4 / w1)
    r = transient.solve(dm)
    B = r.bolts["M10"]["forces"]
    assert np.abs(B[:, 0, 2] - F_V).max() < 1e-6 * F_V                 # the case without a load stays at the preload
    for k, case in enumerate(("Pull", "Side")):
        mag = _bolt_magnitudes((B[-1, :, k] - B[-1, :, 2])[:, None])    # the total minus the preload state
        for q in ("F_axial", "F_shear", "M_bending"):
            assert abs(mag[q][0]) == pytest.approx(abs(st[case][q]), rel=1e-4), (case, q)
    pk = r.summary()["bolts"]["M10"]["Pull"]
    assert pk["F_axial_max"] > F_V + st["Pull"]["F_axial"] and pk["F_axial_min"] >= F_V - 1e-6 * F_V
    assert pk["F_axial_final"] == pytest.approx(F_V + st["Pull"]["F_axial"], rel=1e-8)
    r2 = TransientResults.load(_save(r))
    assert np.array_equal(r2.bolts["M10"]["forces"], B) and r2.bolt_curves("M10", "Pull")["axis"] == "time_s"


def _save(r):
    import tempfile
    from pathlib import Path
    path = Path(tempfile.mkdtemp()) / "t.npz"
    r.save(path)
    return path


def test_explicit_agrees_with_implicit_for_the_bolt_force(model):
    # a ramp over 2 T1 (a step excites the high modes, where the lumped and the consistent mass differ most)
    st = {"end_time": 4 * T1, "dt": T1 / 80, "frames": 4}
    cases = {"Pull": [{**PULL["Pull"][0], "curve": {"shape": "ramp", "start": 0.0, "duration": 2 * T1}}]}
    ri = transient.solve(dm_of(model, "transient", transient, cases, **st))
    re = explicit_dynamics.solve(dm_of(model, "explicit_dynamics", explicit_dynamics, cases, **st))
    assert re.info["substeps"] >= 1 and re.info["step_s"] < re.info["critical_step_s"]
    Ni, Ne = ri.bolts["M10"]["forces"][:, 0, 0] - F_V, re.bolts["M10"]["forces"][:, 0, 0] - F_V
    assert np.abs(Ne - Ni).max() < 0.05 * np.abs(Ni).max()          # measured 1.4 ... 2.8 % (lumped against consistent)
    assert np.abs(re.umax[:, 0] - ri.umax[:, 0]).max() < 0.01 * ri.umax[:, 0].max()


def test_the_explicit_lumped_mass_keeps_the_mass_of_the_bolts(model):
    from feab.kernel import mass as mk
    dm = dm_of(model, "explicit_dynamics", explicit_dynamics, PULL, end_time=T1, dt=T1 / 4)
    sp_ = Space(dm)
    ML, Minv, Mih = sp_.lumped_mass()
    t = sp_.translation([0.0, 0.0, 1.0])
    ml = mk.lumped(dm.nodes, dm.tets, dm.density)
    free_z = ~np.asarray(dm.fixed).reshape(-1, 3)[:, 2]
    bolt = dm.info["constraints"]["beams"][0]["mass_t"]
    assert t @ (ML @ t) == pytest.approx(ml[free_z].sum() + bolt, rel=1e-12)   # the supported strips carry no mass
    x = np.random.default_rng(1).standard_normal(sp_.n)
    assert np.abs(Minv @ (ML @ x) - x).max() < 1e-9 * np.abs(x).max()
    assert np.abs(Mih @ (Mih @ (ML @ x)) - x).max() < 1e-9 * np.abs(x).max()


def test_a_temperature_change_with_bolts_is_refused_in_the_time_integrations(model):
    m, p = model
    p = dc.replace(p, materials=[dc.replace(p.materials[0], alpha=11.5e-6)])
    for mod in (transient, explicit_dynamics):
        dm = dm_of((m, p), mod.__name__.rsplit(".", 1)[-1], mod, {"Hot": [{"kind": "uniform_temperature", "T": 70.0}]},
                   end_time=T1, dt=T1 / 4)
        with pytest.raises(_dynamics.SettingsError, match="temperature change with FE bolts"):
            mod.solve(dm)


# ------------------------------------------------------------------------------------------------ session: links
@pytest.fixture(scope="module")
def session(model, tmp_path_factory):
    m, p = model
    s = Session(dc.replace(p), workdir=tmp_path_factory.mktemp("bdyn"), in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 40, 40, 20]])
    m = dc.replace(m)
    m.key = s._mesh_key()
    s._mesh = m
    s.run("add_analysis", name="Modal", type="modal", modes=6)
    for sup in ("Base1", "Base2"):
        s.run("add_support", analysis="Modal", kind="fixed", selection=sup)
    s.run("add_connection", analysis="Modal", kind="bolt", head="Head", nut="Nut", d=10.0, preload=F_V, name="M10")
    return s


def test_base_state_gives_the_static_state_and_a_separation_warning(session):
    s = session
    s.run("add_analysis", name="H", type="harmonic", f_min=100.0, f_max=2000.0, points=4, base_case="Tension")
    s.run("link_analysis", analysis="H", role="basis", source="Modal")
    s.run("link_analysis", analysis="H", role="base_state", source="S")
    s.run("add_load", analysis="H", case="Big", kind="force", selection="Top", F=[0.0, 0.0, 2.0e6])
    s.run("solve", analysis="H")
    r = s.results("H")
    sf = s.results("S").info["bolts"]["forces"]["M10"]
    pk = r.info["bolts"]["peaks"]["M10"]["Big"]
    assert pk["static_F_axial"] == pytest.approx(sf["Bolt preload"]["F_axial"] + sf["Tension"]["F_axial"], rel=1e-12)
    assert "Tension" in r.info["bolt_preload"]["source"]
    assert pk["F_axial_amplitude"] > pk["static_F_axial"] and pk["F_axial_min"] < 0
    assert any("can separate" in w for w in r.info["warnings"])
    cur = s.run("bolt_curves", analysis="H", bolt="M10", case="Big")
    assert cur["kind"] == "harmonic" and len(cur["cases"]["Big"]["magnitude"]) == len(r.frequencies)
