"""Critical-plane fatigue (Findley, normal stress): uniaxial = max principal, pure torsion = s tau_a, 90 deg out-of-phase
tension + torsion against an analytic ellipse reference made here with numpy, and the FE path through the session."""
import math

import numpy as np
import pytest

from feab_fatigue.analysis import block_factors
from feab_fatigue import critical_plane as cpk
from feab_fatigue import rainflow as rf
from test_fatigue import channel, fatigue, n_cycles, tension_session

S3 = math.sqrt(3.0)


def run(F, S, crit=cpk.CRIT_FINDLEY, s=S3, SD=80.0, ND=1e6, k=5.0, k2=5.0, blocks=1e6, planes=100, mean=rf.MEAN_NONE,
        Rm=400.0):
    """The kernel on synthetic nodes: F (T, K) factors, S (n, 6, K) stresses."""
    kf = cpk.findley_k(s) if crit == cpk.CRIT_FINDLEY else 0.0
    n = S.shape[0]
    D, sf, amp, nrm = np.zeros(n), np.zeros(n), np.zeros(n), np.zeros((n, 3))
    one = np.ones(n)
    cpk.critical_plane_nodes(np.ascontiguousarray(F, float), np.ascontiguousarray(S, float), np.arange(n),
                             cpk.hemisphere(planes), 3, math.sqrt(2 * math.pi / planes), crit, kf, cpk.findley_lambda(kf),
                             mean, SD * one, ND * one, k * one, k2 * one, Rm * one, blocks, True, 18, D, sf, amp, nrm)
    return D, sf, amp, nrm


def stress(**c):
    S = np.zeros((1, 6, 1))
    for key, v in c.items():
        S[0, ["xx", "yy", "zz", "xy", "xz", "yz"].index(key), 0] = v
    return S


REV = np.array([[-1.0], [1.0]])           # fully reversed, one cycle per (closed) block


def test_findley_k_and_lambda():
    """k = (2 - s) / (2 sqrt(s - 1)): s = 2 gives k = 0 (Tresca-like), s = sqrt(3) gives 0.1566; lambda (k=0) = 1/2."""
    assert cpk.findley_k(2.0) == 0.0 and cpk.findley_lambda(0.0) == 0.5
    k = cpk.findley_k(S3)
    assert k == pytest.approx((2 - S3) / (2 * math.sqrt(S3 - 1)), rel=1e-15)
    r = math.sqrt(1 + k * k)                                      # torsion f = r tau, tension f = 2 lambda sigma
    assert r / cpk.findley_lambda(k) == pytest.approx(S3, rel=1e-14)
    with pytest.raises(ValueError):
        cpk.findley_k(1.0)
    h = cpk.hemisphere(100)
    assert h.shape == (100, 3) and np.allclose(np.linalg.norm(h, axis=1), 1.0) and (h[:, 2] >= 0).all()


@pytest.mark.parametrize("direction", ["xx", "zz"])
def test_uniaxial_findley_gives_sigma_a_and_normal_gives_max_principal(direction):
    """Uniaxial +-100 MPa: Findley f / lambda = sigma_a, the normal criterion = the max principal stress."""
    S = stress(**{direction: 100.0})
    D, sf, amp, _ = run(REV, S)
    assert amp[0] == pytest.approx(100.0, rel=1e-8)                    # f / lambda = sigma_a
    assert D[0] == pytest.approx(1 / n_cycles(100.0), rel=1e-7)
    Dn, _, ampn, nn = run(REV, S, crit=cpk.CRIT_NORMAL)
    assert ampn[0] == pytest.approx(100.0, rel=1e-12) and Dn[0] == pytest.approx(1 / n_cycles(100.0), rel=1e-12)
    e = np.zeros(3)
    e[["xx", "yy", "zz"].index(direction)] = 1.0
    assert abs(nn[0] @ e) == pytest.approx(1.0, abs=1e-12)            # the plane normal to the principal direction


def test_pure_torsion_findley_is_s_tau_a():
    """tau_xz = +-60 MPa: Findley equivalent = s tau_a for s = sqrt(3) and s = 1.5; the plane is tilted by
    phi = atan(k) / 2 from the shear plane."""
    for s in (S3, 1.5):
        D, _, amp, nrm = run(REV, stress(xz=60.0), s=s)
        assert amp[0] == pytest.approx(s * 60.0, rel=1e-8)
        assert D[0] == pytest.approx(1 / n_cycles(s * 60.0), rel=1e-7)
        phi = 0.5 * math.atan(cpk.findley_k(s))
        tilt = math.acos(min(1.0, max(abs(nrm[0, 0]), abs(nrm[0, 2]))))
        assert tilt == pytest.approx(phi, abs=2e-4)
    _, _, ampn, _ = run(REV, stress(xz=60.0), crit=cpk.CRIT_NORMAL)
    assert ampn[0] == pytest.approx(60.0, rel=1e-8)                    # normal criterion: sigma_n,a = tau_a at 45 deg


def _ellipse_reference(Sc, Ss, k):
    """Findley f / lambda for sigma(t) = Sc cos + Ss sin (tensors 3x3): on every plane sigma_n is harmonic (amplitude
    = sigma_n,max for a zero mean) and the shear vector runs on an ellipse whose major semi-axis is the shear amplitude.
    Dense grid of normals, then a local optimisation (scipy)."""
    from scipy.optimize import minimize

    def f(n):
        n = n / np.linalg.norm(n)
        tc, ts = Sc @ n, Ss @ n
        snc, sns = n @ tc, n @ ts
        tc, ts = tc - snc * n, ts - sns * n
        G = np.array([[tc @ tc, tc @ ts], [tc @ ts, ts @ ts]])
        return math.sqrt(max(np.linalg.eigvalsh(G)[-1], 0.0)) + k * math.hypot(snc, sns)

    th, ph = np.meshgrid(np.linspace(0, math.pi / 2, 181), np.linspace(0, 2 * math.pi, 721), indexing="ij")
    N = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], -1).reshape(-1, 3)
    vals = np.array([f(n) for n in N])
    best = max((minimize(lambda v: -f(v), N[i], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-12})
                for i in np.argsort(-vals)[:5]), key=lambda r: -r.fun)
    return -best.fun / cpk.findley_lambda(k)


@pytest.mark.parametrize("sigma, tau", [(100.0, 60.0), (100.0, 100.0), (40.0, 90.0)])
def test_out_of_phase_tension_torsion_against_the_ellipse(sigma, tau):
    """sigma_zz = sigma sin(wt), tau_xz = tau cos(wt) (90 deg out of phase). Sampling (refine 4, 96 points per cycle)
    and 18 shear directions + golden refinement: within 1e-3 of the analytic reference."""
    chans = [{"shape": "sine", "load_case": "A", "amplitude": 1.0, "mean": 0.0, "cycles": 1.0, "phase_deg": 0.0, "duration": 1.0},
             {"shape": "sine", "load_case": "B", "amplitude": 1.0, "mean": 0.0, "cycles": 1.0, "phase_deg": 90.0, "duration": 1.0}]
    _, F = block_factors(chans, ["A", "B"], 4)
    S = np.zeros((1, 6, 2))
    S[0, 2, 0], S[0, 4, 1] = sigma, tau
    _, _, amp, _ = run(F, S)
    Ss, Sc = np.zeros((3, 3)), np.zeros((3, 3))
    Ss[2, 2] = sigma
    Sc[0, 2] = Sc[2, 0] = tau
    ref = _ellipse_reference(Sc, Ss, cpk.findley_k(S3))
    assert amp[0] == pytest.approx(ref, rel=1e-3)
    assert amp[0] <= ref * (1 + 1e-9)                                  # sampling only misses a part of the amplitude


def test_safety_on_the_critical_plane():
    """Constant amplitude, no knee: D ~ lam^k, safety = (1 / (blocks D))^(1 / k)."""
    D, sf, _, _ = run(REV, stress(xz=60.0), blocks=1e3)
    assert sf[0] == pytest.approx((1 / (1e3 * D[0])) ** (1 / 5.0), rel=1e-9)


# ------------------------------------------------------------------------------------------------ FE path

def test_fe_critical_plane_uniaxial_equals_max_principal(tmp_path):
    """Uniform sigma_zz = 100 MPa (box, symmetry supports): critical plane (normal) = max principal at every node,
    Findley = sigma_a; plane normal = z."""
    s = tension_session(tmp_path)
    fatigue(s, "p1", equivalent="max_principal", mean_stress="none")
    channel(s, "p1", "CA", "Z", [[0, -1], [1, 1]])
    fatigue(s, "cpn", equivalent="critical_plane", cp_criterion="normal", mean_stress="none")
    channel(s, "cpn", "CA", "Z", [[0, -1], [1, 1]])
    fatigue(s, "cpf", equivalent="critical_plane")
    channel(s, "cpf", "CA", "Z", [[0, -1], [1, 1]])
    for a in ("p1", "cpn", "cpf"):
        s.run("solve", analysis=a)
    d1 = s.results("p1").fields["damage"][:, 0]
    rn, rf_ = s.results("cpn"), s.results("cpf")
    assert np.allclose(rn.fields["damage"][:, 0], d1, rtol=1e-9)
    assert np.allclose(np.abs(rn.fields["plane_nz"][:, 0]), 1.0, atol=1e-9)
    assert np.allclose(rf_.fields["amplitude_MPa"][:, 0], 100.0, rtol=1e-7)
    assert np.allclose(rf_.fields["damage"][:, 0], 1 / n_cycles(100.0), rtol=1e-6)
    out = s.run("solve", analysis="cpf")
    m = out["info"]["method"]
    assert m["equivalent"] == "critical_plane" and m["critical_plane"]["criterion"] == "findley"
    assert "plane_nx" in out["cases"]["CA"]["worst_nodes"][0]


def test_fe_critical_plane_errors(tmp_path):
    s = tension_session(tmp_path)
    fatigue(s, "F", equivalent="critical_plane", cp_ratio=2.5)
    channel(s, "F", "CA", "Z", [[0, -1], [1, 1]])
    with pytest.raises(Exception, match="cp_ratio|ratio"):
        s.run("solve", analysis="F")
    s.run("set_settings", analysis="F", cp_ratio=S3, life_model="strain_life")
    with pytest.raises(Exception, match="critical plane"):
        s.run("solve", analysis="F")
