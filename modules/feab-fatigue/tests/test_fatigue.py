"""Fatigue: rainflow (ASTM E1049), Miner against N(S), Goodman / Gerber, superposition of cases, safety factor, the S-N
estimate from Rm, spectral fatigue (narrow band closed form, Dirlik against FLife and against the narrow-band limit)."""
import math
from collections import Counter

import numpy as np
import pytest

from feab_fatigue import sn as _sn
from feab.app import CommandError, Session
from feab_fatigue import rainflow as rf
from tests.helpers import box_mesh

E, NU = 210000.0, 0.3
SN = {"fatigue_SD": 80.0, "fatigue_ND": 1e6, "fatigue_k": 5.0, "Rm": 400.0}


def n_cycles(s, SD=80.0, ND=1e6, k=5.0):
    return ND * (SD / s) ** k


def tension_session(tmp_path, **material) -> Session:
    """Uniform stress: case Z sigma_zz = 100 MPa, case X sigma_xx = 50 MPa (symmetry supports, exact on any mesh)."""
    s = Session(workdir=tmp_path, in_process=True)
    L = (10.0, 20.0, 50.0)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *L]])
    s.run("add_material", name="Steel", E=E, nu=NU, **{**SN, **material})
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    m = box_mesh(L, (2, 2, 4))
    m.key = s._mesh_key()
    s._mesh = m
    s.run("add_analysis", name="S", type="static")
    for sel, d in (("F1", "ux"), ("F3", "uy"), ("F5", "uz")):
        s.run("add_support", analysis="S", kind="displacement", selection=sel, **{d: 0})
    s.run("add_load", analysis="S", case="Z", kind="pressure", selection="F6", value=-100.0)
    s.run("add_load", analysis="S", case="X", kind="pressure", selection="F2", value=-50.0)
    return s


def fatigue(s, name="F", **settings):
    s.run("add_analysis", name=name, type="fatigue", **settings)
    s.run("link_analysis", analysis=name, role="source", source="S")
    return name


def channel(s, a, case, load_case, points, **kw):
    s.run("add_load", analysis=a, case=case, kind="load_history", load_case=load_case, points=points, **kw)


# ------------------------------------------------------------------------------------------------ rainflow

def test_rainflow_astm_e1049_example():
    """ASTM E1049-85 (2017), Fig. 6 / Table 4 (the values also printed by the documentation of the `rainflow` package):
    ranges 3 (0.5), 4 (1.5), 6 (0.5), 8 (1.0), 9 (0.5)."""
    c = Counter()
    for r, _, n in rf.count([-2, 1, -3, 5, -1, 3, -4, 4, -2]):
        c[float(r)] += n
    assert dict(c) == {3.0: 0.5, 4.0: 1.5, 6.0: 0.5, 8.0: 1.0, 9.0: 0.5}
    assert rf.count([0.0, 1.0]).tolist() == [[1.0, 0.5, 0.5]]           # a 2-point history = one half cycle
    closed = rf.count([-1.0, 1.0], closed=True)                          # repeated: one full cycle (two halves)
    assert set(closed[:, 0]) == {2.0} and closed[:, 2].sum() == 1.0


def test_rainflow_equals_the_rainflow_package():
    rainflow = pytest.importorskip("rainflow")
    rs = np.random.default_rng(3)
    for _ in range(200):
        y = rs.normal(size=rs.integers(3, 80)).cumsum()
        if rs.random() < 0.3:
            y = np.round(y)                                          # plateaus and repeated values
        a = sorted(map(tuple, np.round(rf.count(y), 9)))
        b = sorted((round(r, 9), round(m, 9), n) for r, m, n, _, _ in rainflow.extract_cycles(y))
        assert a == b


# ------------------------------------------------------------------------------------------------ stress life

def test_constant_amplitude_damage_is_one_over_n(tmp_path):
    s = tension_session(tmp_path)
    fatigue(s, "closed", blocks=1e3)
    channel(s, "closed", "CA", "Z", [[0, -1], [1, 1]])
    fatigue(s, "open", closed_blocks=0.0)
    channel(s, "open", "CA", "Z", [[0, -1], [1, 1]])
    out = s.run("solve", analysis="closed")
    r = s.results("closed")
    N = n_cycles(100.0)
    assert np.allclose(r.fields["damage"][:, 0] * N, 1.0, rtol=1e-12)          # one full cycle +-100 MPa per block
    assert np.allclose(r.fields["life_blocks"][:, 0], N, rtol=1e-12)
    assert np.allclose(r.fields["amplitude_MPa"][:, 0], 100.0, rtol=1e-9)
    # safety: lam 100 = S_D (N_D / blocks)^(1/k) -> 1000 blocks to failure
    assert np.allclose(r.fields["safety"][:, 0], 0.8 * (1e6 / 1e3) ** 0.2, rtol=1e-9)
    assert out["cases"]["CA"]["min_safety"] == pytest.approx(0.8 * 1e3 ** 0.2, rel=1e-9)
    assert out["sn_curves"]["Steel"]["SD"] == 80.0 and len(out["cases"]["CA"]["worst_nodes"]) == 10
    s.run("solve", analysis="open")
    assert np.allclose(s.results("open").fields["damage"][:, 0] * N, 0.5, rtol=1e-12)   # not repeated: a half cycle


@pytest.mark.parametrize("method, factor", [("goodman", 1 / (1 - 50 / 400)), ("gerber", 1 / (1 - (50 / 400) ** 2)),
                                            ("none", 1.0)])
def test_mean_stress_correction_by_hand(tmp_path, method, factor):
    """Pulsating 0 -> 100 MPa: amplitude 50, mean 50, Rm 400. Goodman 50 / (1 - 50/400) = 57.14 MPa."""
    s = tension_session(tmp_path, fatigue_SD=40.0)
    fatigue(s, mean_stress=method)
    channel(s, "F", "P", "Z", [[0, 0], [1, 1]])
    s.run("solve", analysis="F")
    d = s.results("F").fields["damage"][:, 0]
    assert np.allclose(d, 1 / n_cycles(50 * factor, SD=40.0), rtol=1e-12)


def test_superposition_of_two_cases_against_a_reference(tmp_path):
    """sigma(t) = f_Z(t) S_Z + f_X(t) S_X (non-proportional): the damage equals a reference made here with numpy
    (eigvalsh for the sign, the counted cycles, Miner), and two channels on one case add."""
    s = tension_session(tmp_path, Rm=500.0)
    fz, fx = [[0, 0], [1, 1], [2, -0.5], [3, 1.2], [4, 0]], [[0, 0], [1, 0], [2, 1], [3, -1], [4, 0.3]]
    fatigue(s, refine=4.0)
    channel(s, "F", "B", "Z", fz)
    channel(s, "F", "B", "X", fx)
    half = [[t, 0.5 * f] for t, f in fz]
    fatigue(s, "split")
    channel(s, "split", "B", "Z", half)
    channel(s, "split", "B", "Z", half)
    fatigue(s, "single")
    channel(s, "single", "B", "Z", fz)
    s.run("solve", analysis="F")
    st = s.results("S")
    t = np.linspace(0, 4, 17)
    f = np.stack([np.interp(t, *np.asarray(fz).T), np.interp(t, *np.asarray(fx).T)], 1)
    Ssum = f[:, 0, None] * st.S[0, :, st.case("Z")] + f[:, 1, None] * st.S[0, :, st.case("X")]
    x = []
    for v in Ssum:
        sx, sy, sz, txy, txz, tyz = v
        e = np.linalg.eigvalsh([[sx, txy, txz], [txy, sy, tyz], [txz, tyz, sz]])
        vm = math.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3 * (txy ** 2 + txz ** 2 + tyz ** 2))
        x.append(vm if abs(e[-1]) >= abs(e[0]) else -vm)
    D = 0.0
    for rng, mean, cnt in rf.count(np.array(x), closed=True):
        a, m = 0.5 * rng, mean
        if m > 0:
            a = a / (1 - m / 500.0)
        D += cnt / n_cycles(a) if a >= 80.0 else 0.0
    assert s.results("F").fields["damage"][0, 0] == pytest.approx(D, rel=1e-9)
    s.run("solve", analysis="split")
    s.run("solve", analysis="single")
    d1 = s.results("single").fields["damage"]
    assert d1.max() > 0 and np.allclose(s.results("split").fields["damage"], d1, rtol=1e-12)   # two channels on one case add


def test_sine_channel_and_max_principal(tmp_path):
    """A sine channel of 5 cycles +-1 counts 5 full cycles; uniaxial: max principal = signed von Mises."""
    s = tension_session(tmp_path)
    fatigue(s, "vm")
    s.run("add_load", analysis="vm", case="Sine", kind="load_history", load_case="Z", shape="sine", amplitude=1.0, cycles=5.0)
    fatigue(s, "p1", equivalent="max_principal")
    s.run("add_load", analysis="p1", case="Sine", kind="load_history", load_case="Z", shape="sine", amplitude=1.0, cycles=5.0)
    s.run("solve", analysis="vm")
    s.run("solve", analysis="p1")
    assert np.allclose(s.results("vm").fields["damage"][:, 0], 5 / n_cycles(100.0), rtol=1e-9)
    assert np.allclose(s.results("p1").fields["damage"], s.results("vm").fields["damage"], rtol=1e-9)


def test_sn_estimate_from_rm_and_errors(tmp_path):
    c = _sn.sn_of({"name": "S355", "E": E, "Rm": 600.0})
    assert (c.SD, c.ND, c.k2) == (300.0, 1e6, 0.0)
    assert rf.cycles_to_failure(0.9 * 600.0, c.SD, c.ND, c.k, c.k2) == pytest.approx(1e3, rel=1e-12) and "ESTIMATE" in c.source
    assert _sn.sn_of({"name": "x", "E": E, "Rm": 2000.0}).SD == 700.0
    cm = _sn.sn_of({"name": "x", "E": E, "Rm": 600.0}, marin=0.8)
    assert cm.SD == pytest.approx(240.0)
    assert rf.cycles_to_failure(540.0, cm.SD, cm.ND, cm.k, cm.k2) == pytest.approx(1e3, rel=1e-12)   # 0.9 Rm at 1e3 stays
    with pytest.raises(_sn.SNError, match="steels only"):
        _sn.sn_of({"name": "Al", "E": 70000.0, "Rm": 300.0})
    with pytest.raises(_sn.SNError, match="no Rm"):
        _sn.sn_of({"name": "x", "E": E})
    s = tension_session(tmp_path, Rm=600.0, fatigue_SD=0.0, fatigue_k=0.0)
    fatigue(s)
    channel(s, "F", "CA", "Z", [[0, -2], [1, 2]])
    out = s.run("solve", analysis="F")
    assert any("ESTIMATE" in w for w in out["info"]["warnings"])
    assert out["cases"]["CA"]["max_damage"] == pytest.approx(1 / rf.cycles_to_failure(200.0, c.SD, c.ND, c.k, c.k2), rel=1e-12)
    fatigue(s, "G")
    channel(s, "G", "CA", "nope", [[0, 0], [1, 1]])
    with pytest.raises((CommandError, ValueError), match="no load case"):
        s.run("solve", analysis="G")
    with pytest.raises(CommandError, match="not used by this analysis type"):
        s.run("add_load", analysis="S", case="Z", kind="load_history", load_case="Z", points=[[0, 1]])


# ------------------------------------------------------------------------------------------------ spectral

FLIFE_MOMENTS = np.array([[1652.6999999999998, 233997.5, 56658627.74999999, 6298190878749.994]])


def test_spectral_against_flife():
    """Bimodal PSD (25 MPa^2/Hz on 50-100 Hz, 4 MPa^2/Hz on 300-400 Hz), S-N N s^4 = 1e12. FLife 2.2.2 (J. Slavic et al.,
    an independent implementation) gives the lives 247.16441624786 s (narrow band) and 359.19154486470 s (Dirlik)
    from these moments (its own integration of the PSD, converted from rad/s to Hz)."""
    for method, life in (("narrow_band", 247.16441624786003), ("dirlik", 359.1915448646956)):
        assert 1 / _sn.damage_rate(FLIFE_MOMENTS, 1.0, 1e12, 4.0, 4.0, method)[0] == pytest.approx(life, rel=1e-9)
    flife = _flife()
    if flife is None:
        return
    f = np.linspace(0, 500, 5001)
    G = np.where((f >= 50) & (f <= 100), 25.0, 0.0) + np.where((f >= 300) & (f <= 400), 4.0, 0.0)
    sd = flife.SpectralData(input={"PSD": G, "f": f})
    assert flife.Dirlik(sd).get_life(C=1e12, k=4.0) == pytest.approx(359.1915448646956, rel=1e-12)


def _flife():
    """FLife (needs no GUI: tkinter and pyvista are stubbed when missing), or None."""
    import importlib.util
    import sys
    import types
    if importlib.util.find_spec("FLife") is None or importlib.util.find_spec("fatpack") is None:
        return None
    for name in ("pyvista", "pyvistaqt"):
        if importlib.util.find_spec(name) is None:
            sys.modules.setdefault(name, types.ModuleType(name))
    try:
        import tkinter.filedialog  # noqa: F401
    except ImportError:
        tk, fd = types.ModuleType("tkinter"), types.ModuleType("tkinter.filedialog")
        fd.asksaveasfilename = None
        tk.filedialog = fd
        bt = types.ModuleType("matplotlib.backends.backend_tkagg")
        bt.FigureCanvasTkAgg = bt.NavigationToolbar2Tk = None
        sys.modules.setdefault("tkinter", tk)
        sys.modules.setdefault("tkinter.filedialog", fd)
        sys.modules.setdefault("matplotlib.backends.backend_tkagg", bt)
    try:
        import FLife
    except Exception:
        return None
    return FLife


def sdof_moments(fn=100.0, zeta=0.01, sigma_in=1.0):
    """Moments of the response PSD of an oscillator to white noise in the band 0.5 ... 1.5 fn (band-limited: the m4 of
    the full oscillator response is infinite)."""
    f = np.unique(np.concatenate([np.linspace(0.5 * fn, 1.5 * fn, 200001), fn * (1 + zeta * np.linspace(-20, 20, 4001))]))
    f = f[(f >= 0.5 * fn) & (f <= 1.5 * fn)]
    r = f / fn
    G = sigma_in / ((1 - r * r) ** 2 + (2 * zeta * r) ** 2)
    w = np.zeros_like(f)
    w[1:] += 0.5 * np.diff(f)
    w[:-1] += 0.5 * np.diff(f)
    return np.array([[(w * f ** p * G).sum() for p in (0, 1, 2, 4)]])


def test_narrow_band_closed_form_and_dirlik_limit():
    m = sdof_moments()
    k, C, T = 5.0, 1e14, 3600.0
    sig, nu0 = math.sqrt(m[0, 0]), math.sqrt(m[0, 2] / m[0, 0])
    exact = nu0 * T / C * (math.sqrt(2) * sig) ** k * math.gamma(1 + k / 2)
    assert T * _sn.damage_rate(m, 1.0, C, k, k, "narrow_band")[0] == pytest.approx(exact, rel=1e-12)
    p = _sn.process_parameters(m)
    assert p["gamma"][0] > 0.98                                                       # a narrow-band process
    dd = T * _sn.damage_rate(m, 1.0, C, k, k, "dirlik")[0]
    assert dd / exact == pytest.approx(1.0, abs=0.01)                                 # Dirlik -> narrow band (0.994)
    lam = _sn.spectral_safety(m, T, 1.0, C, k, k, "dirlik")[0]
    assert lam == pytest.approx(dd ** (-1 / k), rel=1e-9)                             # no knee: D ~ lam^k


@pytest.mark.parametrize("method", ["dirlik", "narrow_band"])
def test_spectral_safety_solves_the_damage_equation_with_and_without_a_knee(method):
    """lam from the search makes the damage over T exactly 1 (S-N with a knee, a fatigue limit and the two-slope case), the
    processes that do not reach damage 1 at lam = 1e6 are inf, and a zero process stays inf."""
    rng = np.random.default_rng(5)
    base = np.vstack([sdof_moments(fn, z, s_) for fn, z, s_ in ((60.0, 0.02, 4.0), (300.0, 0.005, 25.0), (1200.0, 0.05, 1.0))])
    m = np.vstack([base * 10.0 ** rng.uniform(-2, 2, (len(base), 1)) for _ in range(40)] + [np.zeros((1, 4))])
    n = len(m)
    SD, ND, k = rng.uniform(5.0, 80.0, n), 1e6, rng.uniform(3.0, 9.0, n)
    k2 = np.where(rng.random(n) < 0.5, 0.0, 2 * k - 1)
    T = 8 * 3600.0
    lam = _sn.spectral_safety(m, T, SD, ND, k, k2, method)
    fin = np.isfinite(lam)
    assert 0.5 * n < fin.sum() < n and not fin[-1]
    assert (lam[fin] > 1e-6).all() and (lam[fin] < 1e6).all()
    D = T * _sn.damage_rate(m, SD, ND, k, k2, method, np.where(fin, lam, 1.0))
    assert D[fin] == pytest.approx(1.0, rel=1e-9)
    assert (T * _sn.damage_rate(m, SD, ND, k, k2, method, 1e6)[~fin] < 1.0).all()


def test_spectral_fatigue_of_a_random_vibration(tmp_path):
    """Cantilever on a shaker (as tests/test_response.py): moments m0 = von Mises variance, narrow-band damage = the
    closed form from the stored moments at every node; the stress at the worst node is broad-band (irregularity 0.31:
    the flat PSD up to 5 kHz excites the higher modes), Dirlik gives 0.79 of the narrow-band damage there."""
    from tests.test_response import add, session
    s = session(tmp_path)
    k, C, T = 6.0, 1e16, 600.0
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9, fatigue_SD=1.0, fatigue_ND=C, fatigue_k=k,
          fatigue_k2=k, Re=355.0)
    add(s, "R", "random_vibration", "psd", damping=0.02, points=150)
    s.run("add_load", analysis="R", case="Random", kind="random_base", direction=[0, 1, 0], psd=[[20, 0.01], [5000, 0.01]])
    s.run("add_analysis", name="F", type="fatigue", exposure_s=T)
    s.run("link_analysis", analysis="F", role="source", source="R")
    out = s.run("solve", analysis="F")
    r, fr = s.results("R"), s.results("F")
    m = r.moments["vm_eq"][:, :, 0]
    assert np.allclose(np.sqrt(m[:, 0]), r.fields["von_mises_rms_MPa"][:, 0], rtol=1e-12)
    sig, nu0 = np.sqrt(m[:, 0]), np.sqrt(m[:, 2] / m[:, 0])
    exact = nu0 * T / C * (np.sqrt(2) * sig) ** k * math.gamma(1 + k / 2)
    assert np.allclose(fr.fields["damage_narrow_band"][:, 0], exact, rtol=1e-10)
    i = int(np.argmax(exact))
    ratio = fr.fields["damage_dirlik"][i, 0] / exact[i]
    assert 0.6 < ratio < 1.0, ratio                     # the narrow-band formula is the conservative one
    c = out["cases"]["Random"]
    assert c["max_damage"] == pytest.approx(fr.fields["damage_dirlik"][:, 0].max())
    assert c["three_sigma"]["vm_3sigma_MPa"] == pytest.approx(3 * sig.max()) and c["three_sigma"]["Re_MPa"] == 355.0
    assert fr.fields["life_s"][i, 0] == pytest.approx(T / fr.fields["damage"][i, 0])
    with pytest.raises((CommandError, ValueError), match="exposure_s"):
        s.run("set_settings", analysis="F", exposure_s=0.0)
        s.run("solve", analysis="F")
