"""Verification cases F1-F7, F9-F14 of the FEA Studio frame solver, rebuilt for FEAB with the same references and
tolerances: cantilever and simple beam (one element exact), portal frame (slope-deflection), quarter arc (Castigliano),
truss pair, Gerber beam, natural frequencies (Timoshenko, torsion, convergence order), buckling (Euler, Engesser),
one-element exactness with a rotated section and a rotational spring, a spatial frame (node equilibrium), temperature."""
import math

import numpy as np
import pytest

from feab.analytic import curved, profiles
from feab.analytic import frame as F
from tests.helpers import FRAME_ALPHA as ALPHA, FRAME_E as E, FRAME_NU as NU, FRAME_RHO as RHO, frame_project, frame_solve
from tests.test_frame import tim_ss_freq

G = E / (2 * (1 + NU))
PIN, ROLLER = ["ux", "uy", "uz", "rx"], ["uy", "uz"]


def rel(a, b):
    return abs(a - b) / abs(b)


def member(name, a, b, sec, **kw):
    return {"name": name, "start": a, "end": b, "section": sec, **kw}


def node_load(node, force=(0, 0, 0), moment=(0, 0, 0)):
    return {"kind": "node_load", "node": node, "force": list(force), "moment": list(moment)}


def cantilever(sec="IPE 200", L=2000.0, **kw):
    return frame_project({"A": [0, 0, 0], "B": [L, 0, 0]}, {"S": {"profile": sec}}, [member("m1", "A", "B", "S", **kw)])


def test_f1_cantilever_one_element_is_exact():
    sec, L = profiles.get("IPE 200"), 2000.0
    k = sec.Av_z / sec.A
    r = frame_solve(cantilever(), "frame_static", [{"node": "A"}],
                    {"F": [node_load("B", (0, 0, -1000.0))], "T": [node_load("B", moment=(1e5, 0, 0))],
                     "q": [{"kind": "member_load", "member": "m1", "q": [0, 0, -1.0]}]})
    m0, m2 = r.member("m1", "F"), r.member("m1", "q")
    assert rel(-r.node("B", "F")[2], 1000 * L ** 3 / (3 * E * sec.Iy) + 1000 * L / (k * G * sec.A)) < 1e-9
    assert rel(m0["My"][0], 1000 * L) < 1e-10 and rel(-m0["Vz"][0], 1000.0) < 1e-10
    assert rel(r.reactions["F"]["A"][2], 1000.0) < 1e-10
    assert rel(r.node("B", "T")[3], 1e5 * L / (G * sec.J)) < 1e-9 and rel(r.member("m1", "T")["T"][0], 1e5) < 1e-10
    assert rel(-r.node("B", "q")[2], L ** 4 / (8 * E * sec.Iy) + L ** 2 / (2 * k * G * sec.A)) < 1e-9
    assert rel(m2["My"][0], L * L / 2) < 1e-10
    assert rel(m2["u"][-1][2], r.node("B", "q")[2]) < 1e-9          # displacement of the diagram end = node


def test_f2_simple_beam_uniform_load():
    sec, L, q = profiles.get("HEB 200"), 4000.0, 10.0
    p = frame_project({"A": [0, 0, 0], "B": [L, 0, 0]}, {"S": {"profile": "HEB 200"}}, [member("m1", "A", "B", "S")])
    r = frame_solve(p, "frame_static", [{"node": "A", "fixed": PIN}, {"node": "B", "fixed": ROLLER}],
                    {"q": [{"kind": "member_load", "member": "m1", "q": [0, 0, -q]}]})
    m = r.member("m1")
    i = int(np.argmin(np.abs(m["s"] - L / 2)))
    assert rel(-m["u"][i, 2], 5 * q * L ** 4 / (384 * E * sec.Iy) + q * L ** 2 / (8 * sec.Av_z * G)) < 1e-9
    assert rel(-m["My"][i], q * L * L / 8) < 1e-10 and rel(float(np.abs(m["My"]).max()), q * L * L / 8) < 1e-10
    assert rel(r.reactions["q"]["A"][2], q * L / 2) < 1e-10 and rel(r.reactions["q"]["B"][2], q * L / 2) < 1e-10


def test_f3_portal_frame_slope_deflection():
    H, L, h = 10000.0, 6000.0, 4000.0
    s3, s4 = profiles.get("IPE 300"), profiles.get("IPE 400")
    p = frame_project({"A": [0, 0, 0], "B": [0, 0, h], "C": [L, 0, h], "D": [L, 0, 0]},
                      {"IPE300": {"profile": "IPE 300", "override": {"A": s3.A * 1e6}},      # axially rigid members
                       "IPE400": {"profile": "IPE 400", "override": {"A": s4.A * 1e6}}},
                      [member("c1", "A", "B", "IPE300", up=[1, 0, 0]), member("b", "B", "C", "IPE400", up=[0, 0, 1]),
                       member("c2", "D", "C", "IPE300", up=[1, 0, 0])], shear=False)
    r = frame_solve(p, "frame_static", [{"node": "A"}, {"node": "D"}], {"H": [node_load("B", (H, 0, 0))]})
    k = s4.Iy * h / (s3.Iy * L)
    Mb, Mt = H * h / 2 * (3 * k + 1) / (6 * k + 1), H * h / 2 * 3 * k / (6 * k + 1)
    m1, m2 = r.member("c1"), r.member("c2")
    assert rel(abs(m1["My"][0]), Mb) < 1e-5 and rel(abs(m1["My"][-1]), Mt) < 1e-5 and rel(abs(m2["My"][0]), Mb) < 1e-5
    assert rel(-(r.reactions["H"]["A"][0] + r.reactions["H"]["D"][0]), H) < 1e-7
    assert r.equilibrium["H"]["node_residual"] < 1e-8


@pytest.mark.parametrize("arc_angle, tol", [(0.5, 2e-4), (2.0, 2e-3)])
def test_f4_quarter_arc_against_castigliano(arc_angle, tol):
    R, sec = 500.0, profiles.get("CHS 60.3x4")
    c = math.cos(math.pi / 4) * R
    p = frame_project({"A": [R, 0, 0], "B": [0, R, 0]}, {"CHS": {"profile": "CHS 60.3x4"}},
                      [member("arc", "A", "B", "CHS", through=[c, c, 0])], arc_angle=arc_angle)
    # at the end (90 deg) the tangent towards increasing angle = -x, radially out = +y
    r = frame_solve(p, "frame_static", [{"node": "A"}], {"Ft": [node_load("B", (-100.0, 0, 0))], "Fr": [node_load("B", (0, 100.0, 0))]})
    for case, kw in (("Ft", {"Ft": 100.0}), ("Fr", {"Fr": 100.0})):
        a = curved.arc_cantilever(R, math.pi / 2, E=E, I=sec.Iz, A=sec.A, A_s=sec.shear_area("z"), nu=NU, axial=True, shear=True, **kw)
        u = r.node("B", case)
        assert rel(u[1], a.uy) < tol
        if arc_angle < 1:
            assert rel(u[0], a.ux) < tol


def test_f5_truss_pair_axial_forces():
    p = frame_project({"A": [0, 0, 0], "B": [2000, 0, 0], "C": [1000, 0, 1500]}, {"T": {"shape": "circle", "dims": {"d": 20.0}}},
                      [member("AC", "A", "C", "T", kind="truss"), member("BC", "B", "C", "T", kind="truss")])
    t3 = ["ux", "uy", "uz"]
    r = frame_solve(p, "frame_static", [{"node": "A", "fixed": t3}, {"node": "B", "fixed": t3}, {"node": "C", "fixed": ["uy"]}],
                    {"P": [node_load("C", (0, 0, -10000.0))]})
    th, L, A = math.atan2(1500, 1000), math.hypot(1000, 1500), math.pi * 20.0 ** 2 / 4
    N = -10000.0 / (2 * math.sin(th))
    assert rel(r.member("AC")["N"][0], N) < 1e-10 and rel(r.member("BC")["N"][0], N) < 1e-10
    assert float(np.abs(r.member("AC")["My"]).max()) < 1e-6
    assert rel(r.node("C")[2], N * L / (E * A) / math.sin(th)) < 1e-9


def test_f6_gerber_beam_with_a_hinge():
    p = frame_project({"A": [0, 0, 0], "C": [2000, 0, 0], "D": [3000, 0, 0], "B": [4000, 0, 0]}, {"S": {"profile": "IPE 200"}},
                      [member("AC", "A", "C", "S", release_end=["My"]), member("CD", "C", "D", "S"), member("DB", "D", "B", "S")])
    r = frame_solve(p, "frame_static", [{"node": "A"}, {"node": "B", "fixed": ["uy", "uz", "rx"]}], {"P": [node_load("D", (0, 0, -1000.0))]})
    m = r.member("AC")
    assert rel(m["My"][0], 500.0 * 2000) < 1e-10 and abs(m["My"][-1]) < 1e-6
    assert rel(r.reactions["P"]["B"][2], 500.0) < 1e-10 and rel(r.reactions["P"]["A"][2], 500.0) < 1e-10


def torsional(m):
    """Frequencies of the modes without translational effective mass (torsion)."""
    return [f for f, em in zip(m.values, m.effective_mass) if em[:3].sum() < 1e-6 * m.total_mass[:3].max()]


def near(vals, ref):
    return min(vals, key=lambda v: abs(v - ref))


def test_f7_natural_frequencies_of_a_simple_beam():
    sec, L = profiles.get("IPE 200"), 4000.0
    p = frame_project({"A": [0, 0, 0], "B": [L, 0, 0]}, {"S": {"profile": "IPE 200"}}, [member("m1", "A", "B", "S")])
    m = frame_solve(p, "frame_modal", [{"node": "A", "fixed": PIN}, {"node": "B", "fixed": ROLLER}], modes=12)
    f = m.values
    w = [tim_ss_freq(n, L, sec.A, sec.Av_y, sec.Iz) for n in (1, 2, 3)]          # weak axis
    s = tim_ss_freq(1, L, sec.A, sec.Av_z, sec.Iy)                              # strong axis
    assert rel(near(f, w[0]), w[0]) < 1e-4 and rel(near(f, w[1]), w[1]) < 1e-3 and rel(near(f, w[2]), w[2]) < 5e-3
    assert rel(near(f, s), s) < 5e-4
    ft = 1 / (4 * L) * math.sqrt(G * sec.J / (RHO * (sec.Iy + sec.Iz)))         # rx held at A only
    assert rel(torsional(m)[0], ft) < 3e-3


def test_f9_buckling_euler_with_engesser():
    s1, s2 = profiles.get("IPE 200"), profiles.get("HEA 200")
    p = frame_project({"A": [0, 0, 0], "B": [2000, 0, 0], "C": [0, 1000, 0], "D": [5000, 1000, 0]},
                      {"IPE": {"profile": "IPE 200"}, "HEA": {"profile": "HEA 200"}},
                      [member("cant", "A", "B", "IPE"), member("col", "C", "D", "HEA")])
    P = {"P": [node_load("B", (-1000.0, 0, 0)), node_load("D", (-1000.0, 0, 0))]}
    sup = [{"node": "A"}, {"node": "C", "fixed": PIN}, {"node": "D", "fixed": ROLLER}]
    b = frame_solve(p, "frame_buckling", sup, P, modes=4)
    for sec, L, beta in ((s1, 2000.0, 2.0), (s2, 5000.0, 1.0)):
        pe = math.pi ** 2 * E * sec.Iz / (beta * L) ** 2
        lam = pe / (1 + pe / (G * sec.Av_y)) / 1000
        assert rel(near(b.values, lam), lam) < 2e-4
    assert rel(-frame_solve(p, "frame_static", sup, P).reactions["P"]["A"][0], -1000.0) < 1e-10


def cant_defl(Fv, L, I, As):
    return Fv * L ** 3 / (3 * E * I) + Fv * L / (G * As)


def test_f10_one_element_rotated_section_spring_subdivision():
    sec, L = profiles.get("IPE 200"), 2000.0
    cases = {"Fz": [node_load("B", (0, 0, -1000.0))], "Fy": [node_load("B", (0, 1000.0, 0))],
             "g": [{"kind": "frame_acceleration", "a": [0, 0, -9810.0]}]}
    r = frame_solve(cantilever(), "frame_static", [{"node": "A"}], cases)
    uz, uy = r.node("B", "Fz"), r.node("B", "Fy")
    assert rel(-uz[2], cant_defl(1000, L, sec.Iy, sec.Av_z)) < 1e-10
    assert rel(uz[4], 1000 * L * L / (2 * E * sec.Iy)) < 1e-10
    assert rel(uy[1], cant_defl(1000, L, sec.Iz, sec.Av_y)) < 1e-10
    q = RHO * sec.A * 9810.0
    assert rel(-r.node("B", "g")[2], q * L ** 4 / (8 * E * sec.Iy) + q * L ** 2 / (2 * G * sec.Av_z)) < 1e-10
    for n in (4, 16):
        rn = frame_solve(cantilever(segments=n), "frame_static", [{"node": "A"}], {"Fz": cases["Fz"]})
        assert rel(rn.node("B")[2], uz[2]) < 1e-10 and rel(rn.member("m1")["My"][0], 1000 * L) < 1e-10
    ro = math.radians(30.0)
    ub = frame_solve(cantilever(roll=30.0), "frame_static", [{"node": "A"}], {"Fz": cases["Fz"]}).node("B")
    ey, ez = np.array([0, math.cos(ro), math.sin(ro)]), np.array([0, -math.sin(ro), math.cos(ro)])
    Fv = np.array([0, 0, -1000.0])
    pred = cant_defl(Fv @ ez, L, sec.Iy, sec.Av_z) * ez + cant_defl(Fv @ ey, L, sec.Iz, sec.Av_y) * ey
    assert rel(ub[1], pred[1]) < 1e-10 and rel(ub[2], pred[2]) < 1e-10
    kth = 5e9
    rs = frame_solve(cantilever(), "frame_static", [{"node": "A", "fixed": ["ux", "uy", "uz", "rx", "rz"], "springs": {"ry": kth}}],
                     {"Fz": cases["Fz"]})
    assert rel(-rs.node("B")[2], cant_defl(1000, L, sec.Iy, sec.Av_z) + 1000 * L / kth * L) < 1e-9
    assert rel(abs(rs.reactions["Fz"]["A"][4]), 1000 * L) < 1e-9


def f11_project():
    nodes = {"A": [0, 0, 0], "B": [0, 0, 3000], "C": [4000, 0, 3500], "D": [4000, 2500, 3000], "E": [4000, 2500, 0],
             "F": [2000, 1200, 3300]}
    secs = {"IPE": {"profile": "IPE 200"}, "HEA": {"profile": "HEA 160"}, "R": {"shape": "rect", "dims": {"b": 30.0, "h": 60.0}},
            "T": {"profile": "CHS 48.3x3.2"}}
    mem = [member("col1", "A", "B", "HEA", up=[1, 0, 0]), member("beam", "B", "C", "IPE", roll=15.0, release_end=["My"]),
           member("arm", "C", "D", "R", up=[0, 0, 1]), member("col2", "E", "D", "HEA", up=[1, 0, 0], release_end=["T"]),
           member("diag", "B", "F", "T", kind="truss"), member("diag2", "F", "D", "T", kind="truss"),
           member("diag3", "F", "A", "T", kind="truss")]
    return frame_project(nodes, secs, mem)


def test_f11_spatial_frame_node_equilibrium():
    k = 0.02
    cases = {"mix": [node_load("C", (3000 * k, -2000 * k, -8000 * k), (1e6 * k, 2e6 * k, -3e6 * k)),
                     {"kind": "member_load", "member": "beam", "q": [0.2 * k, 0, -5.0 * k], "q_end": [0, 0.1 * k, -9.0 * k]},
                     {"kind": "member_load", "member": "arm", "q": [0, 0, -3.0 * k], "axes": "local"},
                     node_load("F", (0, 500 * k, 0))],
             "g": [{"kind": "frame_acceleration"}]}
    p = f11_project()
    sup = [{"node": "A"}, {"node": "E", "fixed": ["ux", "uy", "uz"], "springs": {"rz": 5e9}}]
    r = frame_solve(p, "frame_static", sup, cases)
    fm = F.discretize(p.frame, p.material)
    X = {n.name: np.array(n.xyz) for n in p.frame.nodes}
    for case, loads in cases.items():
        bal = {n: np.zeros(6) for n in X}
        for mm in p.frame.members:
            d, segs = r.member(mm.name, case), fm.member_segs[mm.name]
            for which, key, sg in ((0, mm.start, segs[0]), (-1, mm.end, segs[-1])):
                Rm = fm.el.R[sg]
                sign = -1.0 if which == 0 else 1.0
                bal[key][:3] -= sign * (Rm.T @ np.array([d[c][which] for c in ("N", "Vy", "Vz")]))
                bal[key][3:] -= sign * (Rm.T @ np.array([d[c][which] for c in ("T", "My", "Mz")]))
        scale = 1e-30
        for ld in loads:
            if ld["kind"] == "node_load":
                bal[ld["node"]][:3] += ld["force"]
                bal[ld["node"]][3:] += ld["moment"]
                scale = max(scale, float(np.abs(ld["force"]).max()), float(np.abs(ld["moment"]).max()) / 3000.0)
        for n, rr in r.reactions[case].items():
            bal[n] += rr
            scale = max(scale, float(np.abs(rr[:3]).max()), float(np.abs(rr[3:]).max()) / 3000.0)
        assert max(float(np.abs(v[:3]).max()) for v in bal.values()) / scale < 1e-10
        assert max(float(np.abs(v[3:]).max()) for v in bal.values()) / 3000.0 / scale < 1e-10
        assert abs(r.member("beam", case)["My"][-1]) / (scale * 3000.0) < 1e-10      # hinge My
        assert abs(r.member("col2", case)["T"][-1]) / (scale * 3000.0) < 1e-10       # released torsion
        du = max(max(float(np.abs(r.member(mm.name, case)["u"][0] - r.node(mm.start, case)[:3]).max()),
                     float(np.abs(r.member(mm.name, case)["u"][-1] - r.node(mm.end, case)[:3]).max())) for mm in p.frame.members)
        umax = max(float(np.abs(r.node(n, case)[:3]).max()) for n in X)
        assert du / umax < 1e-9 and r.equilibrium[case]["imbalance"] < 1e-10


def test_f12_torsional_frequency_converges_with_order_two():
    sec, L = profiles.get("CHS 60.3x4"), 1000.0
    p = frame_project({"A": [0, 0, 0], "B": [L, 0, 0]}, {"CHS": {"profile": "CHS 60.3x4"}}, [member("m", "A", "B", "CHS")])
    ft = 1 / (4 * L) * math.sqrt(G * sec.J / (RHO * (sec.Iy + sec.Iz)))
    errs = {n: torsional(frame_solve(p, "frame_modal", [{"node": "A"}], modes=6, segments=n))[0] / ft - 1 for n in (4, 8, 16)}
    assert abs(errs[4]) < 8e-3 and abs(errs[8]) < 2.2e-3 and abs(errs[16]) < 6e-4
    assert errs[8] / errs[16] == pytest.approx(4.0, rel=0.05)
    eb = 1.8751040687 ** 2 / (2 * math.pi * L * L) * math.sqrt(E * sec.Iy / (RHO * sec.A))
    f8 = near(frame_solve(p, "frame_modal", [{"node": "A"}], modes=6).values, eb)
    f64 = near(frame_solve(p, "frame_modal", [{"node": "A"}], modes=6, segments=64).values, eb)
    assert rel(f8, f64) < 1e-4 and rel(f64, eb) < 8e-3


@pytest.mark.parametrize("support, nseg, shear, beta, tol", [
    ("pin", 4, False, 1.0, 1e-3), ("pin", 8, False, 1.0, 1e-4), ("cant", 2, False, 2.0, 1e-3), ("cant", 4, False, 2.0, 1e-4),
    ("pf", 8, False, None, 5e-4), ("pin", 8, True, 1.0, 2e-4), ("cant", 8, True, 2.0, 2e-4)])
def test_f13_column_buckling(support, nseg, shear, beta, tol):
    sec, L = profiles.get("IPE 200"), 3000.0
    p = frame_project({"A": [0, 0, 0], "B": [L, 0, 0]}, {"S": {"profile": "IPE 200"}}, [member("m", "A", "B", "S")], shear=shear)
    sup = {"pin": [{"node": "A", "fixed": PIN}, {"node": "B", "fixed": ROLLER}], "cant": [{"node": "A"}],
           "pf": [{"node": "A"}, {"node": "B", "fixed": ROLLER}]}[support]
    lam = frame_solve(p, "frame_buckling", sup, {"P": [node_load("B", (-1000.0, 0, 0))]}, modes=3, segments=nseg).values[0]
    EI = E * sec.Iz
    ref = 20.190729 * EI / L ** 2 if beta is None else math.pi ** 2 * EI / (beta * L) ** 2
    if shear:
        ref = ref / (1 + ref / (G * sec.Av_y))
    assert rel(lam, ref / 1000) < tol


def test_f14_temperature():
    sec, L, dT, g = profiles.get("IPE 200"), 2000.0, 50.0, 30.0
    hz = F.depth(sec)[1]
    ea = E * sec.A * ALPHA * dT
    cases = {"dT": [{"kind": "member_temperature", "dT": dT}], "grad": [{"kind": "member_temperature", "members": ["m1"], "grad_z": g}]}
    r = frame_solve(cantilever(), "frame_static", [{"node": "A"}, {"node": "B"}], cases)
    assert rel(r.member("m1", "dT")["N"][0], -ea) < 1e-12 and rel(r.reactions["dT"]["A"][0], ea) < 1e-12
    assert abs(r.node("B", "dT")[0]) < 1e-12
    assert rel(r.member("m1", "grad")["My"][0], -E * sec.Iy * ALPHA * g / hz) < 1e-12
    free = frame_solve(cantilever(), "frame_static", [{"node": "A"}, {"node": "B", "fixed": ["uy", "uz", "rx", "ry", "rz"]}], cases)
    assert rel(free.node("B", "dT")[0], ALPHA * dT * L) < 1e-12 and abs(free.member("m1", "dT")["N"][0]) < 1e-8
    ss = frame_solve(cantilever(segments=4), "frame_static", [{"node": "A", "fixed": PIN}, {"node": "B", "fixed": ROLLER}], cases)
    m = ss.member("m1", "grad")
    i = int(np.argmin(np.abs(m["s"] - L / 2)))
    assert rel(m["u"][i, 2], ALPHA * g / hz * L * L / 8) < 1e-9 and float(np.abs(m["My"]).max()) < 1e-6
