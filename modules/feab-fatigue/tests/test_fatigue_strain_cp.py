"""Strain-based critical-plane fatigue (Fatemi-Socie, Brown-Miller): uniaxial Brown-Miller = the Coffin-Manson-Basquin
inversion (compatible curves) and its own closed form (any curves and nu), pure torsion against the hand formulas
(shear strain-life equation of Fatemi-Socie, Brown-Miller with eps_n = 0), 90 deg out-of-phase tension + torsion
against a numpy brute-force plane search made here, the safety, and the FE path through the session."""
import math

import numpy as np
import pytest
from scipy.optimize import brentq, minimize, minimize_scalar

from feab_fatigue import en as _en
from feab_fatigue.analysis import block_factors
from feab_fatigue import critical_plane as cpk
from feab_fatigue import strain_critical_plane as eck
from feab_fatigue import strain_life as enk
from test_fatigue import channel, fatigue, tension_session

E, NU = 210000.0, 0.3
SF, B, EF, C = 1000.0, -0.1, 0.5, -0.6
NP = B / C
KP = SF / EF ** NP                                    # compatible cyclic curve
S3 = math.sqrt(3.0)
REV = np.array([[-1.0], [1.0]])


def ro_p(s, K=KP, n=NP):
    return (s / K) ** (1 / n)


def run(F, S, crit, notch=enk.NOTCH_NEUBER, nu=NU, K=KP, n=NP, tauf=SF / S3, b0=B, gf=S3 * EF, c0=C, kfs=1.0, sy=500.0,
        Sbm=0.5, morrow=True, blocks=1e6, planes=100):
    m = S.shape[0]
    one = np.ones(m)
    D, sf, amp, nrm = np.zeros(m), np.zeros(m), np.zeros(m), np.zeros((m, 3))
    eck.strain_plane_nodes(np.ascontiguousarray(F, float), np.ascontiguousarray(S, float), np.arange(m),
                           cpk.hemisphere(planes), 3, math.sqrt(2 * math.pi / planes), 18, crit, E * one, nu * one,
                           K * one, n * one, notch, SF * one, B * one, EF * one, C * one, tauf * one, b0 * one, gf * one,
                           c0 * one, kfs * one, sy * one, Sbm * one, morrow, blocks, True, D, sf, amp, nrm)
    return D, sf, amp, nrm


def stress(**c):
    S = np.zeros((1, 6, 1))
    for key, v in c.items():
        S[0, ["xx", "yy", "zz", "xy", "xz", "yz"].index(key), 0] = v
    return S


def two_term(a1, b, a2, c, P):
    """2N of a1 (2N)^b + a2 (2N)^c = P by brentq on log10(2N)."""
    return 10 ** brentq(lambda x: a1 * 10 ** (b * x) + a2 * 10 ** (c * x) - P, -2, 30, xtol=1e-14, rtol=1e-15)


# ------------------------------------------------------------------------------------------------ uniaxial

@pytest.mark.parametrize("e", [300.0, 600.0, 1200.0])
@pytest.mark.parametrize("notch", [enk.NOTCH_NEUBER, enk.NOTCH_GLINKA, enk.NOTCH_NONE])
def test_uniaxial_brown_miller_equals_strain_life_with_compatible_curves(e, notch):
    """+-e in z, nu = 0.3, S = 0.5 (A = 1.65, B = 1.75): with compatible K', n' the elastic and the plastic terms of
    Coffin-Manson-Basquin match one by one, so Brown-Miller gives the 2N of the uniaxial strain-life inversion."""
    D, _, amp, nrm = run(REV, stress(zz=e), eck.CRIT_BROWN_MILLER, notch=notch)
    s = enk.local_stress(e, E, KP, NP, notch)
    ea = enk.ro_strain(s, E, KP, NP)
    rev = enk.reversals_to_failure(ea, 0.0, s, E, SF, B, EF, C, enk.EN_NONE)
    assert D[0] == pytest.approx(2.0 / rev, rel=1e-8)
    assert amp[0] == pytest.approx((1 + NU) * s / E + 1.5 * ro_p(s), rel=1e-9)      # gamma_a on the 45 deg plane
    assert abs(nrm[0, 2]) == pytest.approx(math.sqrt(0.5), abs=1e-6)


@pytest.mark.parametrize("nu, K, n, Sbm", [(0.25, 1200.0, 0.12, 0.5), (0.33, 900.0, 0.2, 1.0), (0.3, 1500.0, 0.1, 0.3)])
def test_uniaxial_brown_miller_closed_form(nu, K, n, Sbm):
    """Any curve and nu: on the 45 deg plane gamma_a + S d_eps_n = A s / E + B ep (A = (1 + nu) + (1 - nu) S,
    B = 1.5 + 0.5 S), so A s / E + B ep = A sigma'_f / E (2N)^b + B eps'_f (2N)^c (brentq)."""
    e = 700.0
    D, _, _, _ = run(REV, stress(xx=e), eck.CRIT_BROWN_MILLER, nu=nu, K=K, n=n, Sbm=Sbm)
    s = enk.local_stress(e, E, K, n, enk.NOTCH_NEUBER)
    A, Bc = (1 + nu) + (1 - nu) * Sbm, 1.5 + 0.5 * Sbm
    rev = two_term(A * SF / E, B, Bc * EF, C, A * s / E + Bc * ro_p(s, K, n))
    assert D[0] == pytest.approx(2.0 / rev, rel=1e-8)
    assert 1.3 + 0.7 * 0.5 == pytest.approx((1 + 0.3) + (1 - 0.3) * 0.5)             # A for nu = 0.3, S = 0.5: 1.65


def test_uniaxial_fatemi_socie_closed_form():
    """+-e in z: 45 deg plane, gamma_a = (1 + nu) s / E + 1.5 ep, sigma_n,max = s / 2."""
    e, sy, kfs, tauf, gf = 650.0, 450.0, 0.8, 620.0, 0.9
    D, _, amp, _ = run(REV, stress(zz=e), eck.CRIT_FATEMI_SOCIE, sy=sy, kfs=kfs, tauf=tauf, gf=gf, b0=-0.09, c0=-0.55)
    s = enk.local_stress(e, E, KP, NP, enk.NOTCH_NEUBER)
    ga = (1 + NU) * s / E + 1.5 * ro_p(s)
    G = E / (2 * (1 + NU))
    rev = two_term(tauf / G, -0.09, gf, -0.55, ga * (1 + kfs * 0.5 * s / sy))
    assert amp[0] == pytest.approx(ga, rel=1e-9) and D[0] == pytest.approx(2.0 / rev, rel=1e-8)


# ------------------------------------------------------------------------------------------------ torsion

@pytest.mark.parametrize("tau", [150.0, 350.0, 700.0])
def test_pure_torsion_fatemi_socie_is_the_shear_strain_life_equation(tau):
    """tau_xz = +-tau: equivalent amplitude sqrt(3) tau, local s by Neuber, tau_l = s / sqrt(3),
    gamma_a = tau_l / G + sqrt(3) ep; sigma_n = 0 on the shear planes: gamma_a = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0."""
    tauf, b0, gf, c0 = 640.0, -0.11, 0.7, -0.52
    D, _, amp, nrm = run(REV, stress(xz=tau), eck.CRIT_FATEMI_SOCIE, tauf=tauf, b0=b0, gf=gf, c0=c0, kfs=1.3)
    s = enk.local_stress(S3 * tau, E, KP, NP, enk.NOTCH_NEUBER)
    G = E / (2 * (1 + NU))
    ga = s / S3 / G + S3 * ro_p(s)
    rev = two_term(tauf / G, b0, gf, c0, ga)
    assert amp[0] == pytest.approx(ga, rel=1e-9)
    assert D[0] == pytest.approx(2.0 / rev, rel=1e-8)
    assert max(abs(nrm[0, 0]), abs(nrm[0, 2])) == pytest.approx(1.0, abs=1e-9)       # the x or the z plane


@pytest.mark.parametrize("tau", [200.0, 500.0])
def test_pure_torsion_brown_miller_by_hand(tau):
    """eps_n = 0 and sigma_n = 0 on the shear planes: gamma_a = A sigma'_f / E (2N)^b + B eps'_f (2N)^c."""
    D, _, amp, _ = run(REV, stress(xz=tau), eck.CRIT_BROWN_MILLER)
    s = enk.local_stress(S3 * tau, E, KP, NP, enk.NOTCH_NEUBER)
    ga = s / S3 / (E / (2 * (1 + NU))) + S3 * ro_p(s)
    rev = two_term(1.65 * SF / E, B, 1.75 * EF, C, ga)
    assert amp[0] == pytest.approx(ga, rel=1e-9) and D[0] == pytest.approx(2.0 / rev, rel=1e-8)


def test_safety_and_morrow_term():
    """Safety: the stress multiple gives blocks D = 1 (the kernel run again on the scaled history). Brown-Miller with a
    tensile mean normal stress on the plane is more damaging with the Morrow term than without."""
    S = stress(xz=300.0)
    D, sf, _, _ = run(REV, S, eck.CRIT_FATEMI_SOCIE, blocks=1e4)
    D2, _, _, _ = run(REV, S * sf[0], eck.CRIT_FATEMI_SOCIE, blocks=1e4)
    assert 1e4 * D2[0] == pytest.approx(1.0, rel=1e-8) and abs(sf[0] - 1.0) > 0.01
    pulse = np.array([[0.0], [1.0]])
    Dm = run(pulse, stress(zz=900.0), eck.CRIT_BROWN_MILLER, morrow=True)[0][0]
    Dn = run(pulse, stress(zz=900.0), eck.CRIT_BROWN_MILLER, morrow=False)[0][0]
    assert Dm > Dn > 0


# ------------------------------------------------------------------------------------------------ non-proportional

THS = np.linspace(0, math.pi, 721)
DIRS = np.stack([np.cos(THS), np.sin(THS)], 1)


def _brute_force(H, crit, K, n, Sbm=0.5, sy=500.0, kfs=1.0, tauf=SF / S3, gf=S3 * EF):
    """Independent reference (numpy + scipy, notch none): equivalent amplitude by all pairs, J2 plastic strain, dense
    plane grid with an inner search of the shear direction, Nelder-Mead refinement; life by brentq."""
    d = H[:, None, :] - H[None, :, :]
    vm = np.sqrt(0.5 * ((d[..., 0] - d[..., 1]) ** 2 + (d[..., 1] - d[..., 2]) ** 2 + (d[..., 2] - d[..., 0]) ** 2)
                 + 3 * (d[..., 3] ** 2 + d[..., 4] ** 2 + d[..., 5] ** 2))
    e = 0.5 * vm.max()
    p = (e / K) ** (1 / n) / e
    T = H.shape[0]
    sig = np.zeros((T, 3, 3))
    for c, (i, j) in enumerate([(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]):
        sig[:, i, j] = sig[:, j, i] = H[:, c]
    tr = np.trace(sig, axis1=1, axis2=2)
    dev = sig - tr[:, None, None] / 3 * np.eye(3)
    eps = (1 + NU) / E * sig - NU / E * tr[:, None, None] * np.eye(3) + 1.5 * p * dev

    def gam(nv, mode=2):
        nv = nv / np.linalg.norm(nv)
        a = np.array([1.0, 0, 0]) if abs(nv[0]) < 0.9 else np.array([0, 1.0, 0])
        u = a - (a @ nv) * nv
        u /= np.linalg.norm(u)
        v = np.cross(nv, u)
        w = eps @ nv
        g = np.stack([w @ u, w @ v], 1)

        def amp(th):
            x = 2 * (g @ [math.cos(th), math.sin(th)])
            return 0.5 * (x.max() - x.min())
        X = 2 * g @ DIRS.T                                  # (T, directions)
        a0 = 0.5 * (X.max(0) - X.min(0))
        t0 = THS[a0.argmax()]
        if mode == 0:
            return a0.max()
        r = minimize_scalar(lambda t: -amp(t), bounds=(t0 - math.pi / 720, t0 + math.pi / 720), method="bounded",
                            options={"xatol": 1e-12})
        return (-r.fun, r.x, nv) if mode == 2 else -r.fun

    th, ph = np.meshgrid(np.linspace(0, math.pi / 2, 46), np.linspace(0, 2 * math.pi, 181), indexing="ij")
    N = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], -1).reshape(-1, 3)
    vals = np.array([gam(nv, 0) for nv in N])
    best = max((minimize(lambda v: -gam(v, 1), N[i], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-15})
                for i in np.argsort(-vals)[:4]), key=lambda r: -r.fun)
    gmax = -best.fun

    def damage(nv):
        ga, _, nv = gam(nv)
        sn = np.einsum("i,tij,j->t", nv, sig, nv)
        en = np.einsum("i,tij,j->t", nv, eps, nv)
        if crit == eck.CRIT_FATEMI_SOCIE:
            G = E / (2 * (1 + NU))
            rev = two_term(tauf / G, B, gf, C, ga * (1 + kfs * sn.max() / sy))
        else:
            A, Bc = (1 + NU) + (1 - NU) * Sbm, 1.5 + 0.5 * Sbm
            rev = two_term(A * (SF - (sn.max() + sn.min())) / E, B, Bc * EF, C, ga + Sbm * (en.max() - en.min()))
        return ga, 2.0 / rev                              # one cycle per block (a single harmonic period)

    # tie planes: the largest shear of all sample pairs of the strain (eigenvalues of every difference)
    w, V = np.linalg.eigh(eps[:, None] - eps[None, :])
    i, j = np.unravel_index(np.argmax(w[..., 2] - w[..., 0]), w.shape[:2])
    w, V = w[i, j], V[i, j]
    assert 0.5 * (w[2] - w[0]) == pytest.approx(gmax, rel=1e-9)     # the plane search found the largest amplitude
    planes = [(V[:, 0] + V[:, 2]) / math.sqrt(2), (V[:, 0] - V[:, 2]) / math.sqrt(2)]
    cones = []
    if w[1] - w[0] <= 1e-6 * (w[2] - w[0]):
        cones.append((V[:, 0], V[:, 1], V[:, 2]))
    if w[2] - w[1] <= 1e-6 * (w[2] - w[0]):
        cones.append((V[:, 1], V[:, 2], V[:, 0]))

    def cone(c, phi):
        return (math.cos(phi) * c[0] + math.sin(phi) * c[1] + c[2]) / math.sqrt(2)

    def dmg_or_low(nv):
        ga, D = damage(nv)
        return D if ga >= gmax * (1 - 1e-7) else -1.0

    for c in cones:
        phis = np.linspace(0, 2 * math.pi, 721)[:-1]
        vals = np.array([dmg_or_low(cone(c, f)) for f in phis])
        f0 = phis[vals.argmax()]
        r = minimize_scalar(lambda f: -dmg_or_low(cone(c, f)), bounds=(f0 - math.pi / 360, f0 + math.pi / 360),
                            method="bounded", options={"xatol": 1e-12})
        planes.append(cone(c, r.x))
    return max((damage(nv) for nv in planes), key=lambda q: q[1]), len(cones)


CHANS = [{"shape": "sine", "load_case": "A", "amplitude": 1.0, "mean": 0.0, "cycles": 1.0, "phase_deg": 0.0, "duration": 1.0},
         {"shape": "sine", "load_case": "B", "amplitude": 1.0, "mean": 1.0 / 6.0, "cycles": 1.0, "phase_deg": 90.0,
          "duration": 1.0}]


@pytest.mark.parametrize("crit", [eck.CRIT_FATEMI_SOCIE, eck.CRIT_BROWN_MILLER])
@pytest.mark.parametrize("szz, syy, txz, cone", [(500.0, 0.0, 300.0, 0), (600.0, 0.0, 250.0, 1), (600.0, 250.0, 250.0, 0)])
def test_out_of_phase_tension_torsion_against_brute_force(crit, szz, syy, txz, cone):
    """sigma_zz = szz sin(wt), sigma_yy = syy sin(wt), tau_xz = txz (cos(wt) + 1/6) (90 deg out of phase, a shear mean),
    notch none, K' = 1100, n' = 0.14 (plastic): the kernel on the sampled block = a brute-force search on the same
    samples (dense plane grid + Nelder-Mead for the largest amplitude, all sample pairs for the tie planes, a dense cone
    grid for the largest damage among them). Case 1: the shear decides (plane z); case 2: the tension decides with a
    uniaxial strain range (a cone of tie planes); case 3: biaxial tension, no cone."""
    _, F = block_factors(CHANS, ["A", "B"], 4)
    S = np.zeros((1, 6, 2))
    S[0, 2, 0], S[0, 1, 0], S[0, 4, 1] = szz, syy, txz
    K, n = 1100.0, 0.14
    D, _, amp, _ = run(F, S, crit, notch=enk.NOTCH_NONE, K=K, n=n)
    (ga, Dref), ncone = _brute_force(F @ S[0].T, crit, K, n)
    assert ncone == cone
    assert amp[0] == pytest.approx(ga, rel=1e-8)
    assert D[0] == pytest.approx(Dref, rel=1e-6)


# ------------------------------------------------------------------------------------------------ parameters, FE path

def test_multiaxial_parameters_and_estimates():
    p = _en.en_of({"name": "x", "E": E, "en_sigma_f": SF, "en_b": B, "en_eps_f": EF, "en_c": C})
    m = _en.multiaxial_of({"name": "x", "E": E, "nu": NU}, p)
    assert (m.tau_f, m.b0, m.gamma_f, m.c0, m.k_fs, m.S) == pytest.approx((SF / S3, B, S3 * EF, C, 1.0, 0.5))
    assert m.sigma_y == pytest.approx(KP * 0.002 ** NP) and len(m.estimates) == 4 and "ESTIMATE" in m.source
    m = _en.multiaxial_of({"name": "x", "E": E, "nu": NU, "Re": 400.0, "en_tau_f": 600.0, "en_b0": -0.09,
                           "en_gamma_f": 0.8, "en_c0": -0.5, "en_k_fs": 0.7, "en_bm_s": 1.0}, p)
    assert (m.tau_f, m.b0, m.gamma_f, m.c0, m.k_fs, m.sigma_y, m.S, m.estimates) == (600.0, -0.09, 0.8, -0.5, 0.7, 400.0, 1.0, [])


EN = {"en_sigma_f": SF, "en_b": B, "en_eps_f": EF, "en_c": C}


def test_fe_brown_miller_uniaxial_equals_strain_life(tmp_path):
    """FE box in uniform sigma_zz (+-600 MPa elastic, Neuber): Brown-Miller = the uniaxial strain-life analysis at every
    node (compatible curves), plane at 45 deg to z; Fatemi-Socie gives a result with the estimate warning."""
    s = tension_session(tmp_path, **EN)
    fatigue(s, "en", life_model="strain_life", en_mean_stress="none")
    channel(s, "en", "CA", "Z", [[0, -6.0], [1, 6.0]])
    fatigue(s, "bm", life_model="strain_life", equivalent="critical_plane", cp_criterion="brown_miller", en_mean_stress="morrow")
    channel(s, "bm", "CA", "Z", [[0, -6.0], [1, 6.0]])
    fatigue(s, "fs", life_model="strain_life", equivalent="critical_plane", cp_criterion="fatemi_socie")
    channel(s, "fs", "CA", "Z", [[0, -6.0], [1, 6.0]])
    for a in ("en", "bm", "fs"):
        out = s.run("solve", analysis=a)
    r_en, r_bm = s.results("en"), s.results("bm")
    assert np.allclose(r_bm.fields["damage"][:, 0], r_en.fields["damage"][:, 0], rtol=1e-8)
    assert np.allclose(np.abs(r_bm.fields["plane_nz"][:, 0]), math.sqrt(0.5), atol=1e-6)
    assert any("ESTIMATE" in w for w in out["info"]["warnings"]) and out["cases"]["CA"]["max_damage"] > 0
    m = out["info"]["method"]
    assert m["critical_plane"]["criterion"] == "fatemi_socie" and "Fatemi-Socie" in m["strain_life"]["equation"]


def test_fe_strain_criteria_need_strain_life(tmp_path):
    s = tension_session(tmp_path, **EN)
    fatigue(s, "F", equivalent="critical_plane", cp_criterion="brown_miller")
    channel(s, "F", "CA", "Z", [[0, -1], [1, 1]])
    with pytest.raises(Exception, match="strain-life criteria"):
        s.run("solve", analysis="F")
