"""Frame element and solver (feab.analytic.frame, analyses frame_*): stiffness, mass, K_G, equivalent loads, hinges,
mechanisms, temperature, modal and buckling of a simple beam, a large frame, truss members, results on disk."""
import math
import time

import numpy as np
import pytest

from feab.analytic import frame as F
from feab.analytic import profiles
from feab.post import FrameResults
from tests.helpers import FRAME_E as E, FRAME_NU as NU, FRAME_RHO as RHO, frame_project, frame_solve

G = E / (2 * (1 + NU))
PIN = ["ux", "uy", "uz", "rx"]
ROLLER = ["uy", "uz"]


def beam(length=2000.0, shear=True, **member):
    return frame_project({"A": [0, 0, 0], "B": [length, 0, 0]}, {"S": {"profile": "IPE 200"}},
                         [{"name": "m", "start": "A", "end": "B", "section": "S", **member}], shear=shear)


def elements(shear=True, n=None, **member):
    p = beam(shear=shear, **member)
    return F.discretize(p.frame, p.material, n).el


def tim_ss_freq(n: int, L: float, A: float, As: float, I: float) -> float:
    """Exact n-th bending frequency [Hz] of a simply supported Timoshenko beam (Han, Benaroya, Wei 1999), lower root."""
    lam, kG = n * math.pi / L, G * As / A
    a, b, c = RHO ** 2 * I / kG, -(RHO * A + RHO * I * (1 + E / kG) * (n * math.pi / L) ** 2), E * I * lam ** 4
    return math.sqrt((-b - math.sqrt(b * b - 4 * a * c)) / (2 * a)) / (2 * math.pi)


def consistent(qa, qb, L):
    """Euler-Bernoulli consistent nodal forces (12,) of a linear q in local axes = global (the legacy formula)."""
    x = np.array([1.0, 0, 0])
    qa_ax, qb_ax = (qa @ x) * x, (qb @ x) * x
    qa_t, qb_t = qa - qa_ax, qb - qb_ax
    f = np.zeros(12)
    f[0:3] = L * (2 * qa_ax + qb_ax) / 6 + L * (7 * qa_t + 3 * qb_t) / 20
    f[6:9] = L * (qa_ax + 2 * qb_ax) / 6 + L * (3 * qa_t + 7 * qb_t) / 20
    f[3:6] = L * L / 60 * np.cross(x, 3 * qa_t + 2 * qb_t)
    f[9:12] = -L * L / 60 * np.cross(x, 2 * qa_t + 3 * qb_t)
    return f


def k_of(el):
    return F.beam_k(el.L, el.E, el.G, el.A, el.Iy, el.Iz, el.J, el.Asy, el.Asz)


def test_stiffness_equals_strain_energy_of_shape_functions():
    """K from the shape functions (int EI theta'^2 + G A_s (v' - theta)^2 dx) = the closed matrix."""
    el = elements()
    K = k_of(el)[0]
    xi, w = F.GAUSS3
    for (idx, phi, I, sgn), As in zip(el.planes(), (el.Asy, el.Asz)):
        Nv, dNv, Nth = F.shapes_tim(xi, phi, el.L)
        L, p = el.L[0], phi[0]
        dNth = np.array([6 * (2 * xi - 1) / (L * L * (1 + p)), (6 * xi - (4 + p)) / (L * (1 + p)),
                         -6 * (2 * xi - 1) / (L * L * (1 + p)), (6 * xi - (2 - p)) / (L * (1 + p))])
        gam = dNv[0] - Nth[0]
        ke = (L * ((dNth * w) @ dNth.T) * E * I[0] + L * ((gam * w) @ gam.T) * G * As[0]) * np.outer(sgn, sgn)
        assert np.allclose(K[np.ix_(idx, idx)], ke, rtol=1e-11, atol=1e-6 * np.abs(ke).max())


def test_stiffness_rigid_body_null_space():
    el = elements()
    K = k_of(el)[0]
    for v in range(3):
        rb = np.zeros(12)
        rb[v] = rb[6 + v] = 1.0
        assert np.abs(K @ rb).max() < 1e-6
    rot = np.zeros(12)                                       # rigid rotation about z: v = theta x
    rot[5] = rot[11] = 1.0
    rot[7] = el.L[0]
    assert np.abs(K @ rot).max() < 1e-6 * np.abs(K).max()


@pytest.mark.parametrize("shear", [False, True])
def test_mass_rigid_motions(shear):
    el = elements(shear)
    M, L, A = F.beam_m(el)[0], el.L[0], el.A[0]
    rb = np.zeros(12)
    rb[1] = rb[7] = 1.0
    assert rb @ M @ rb == pytest.approx(RHO * A * L, rel=1e-12)
    rot = np.zeros(12)
    rot[5] = rot[11] = 1.0
    rot[7] = L
    assert rot @ M @ rot == pytest.approx(RHO * A * L ** 3 / 3 + RHO * el.Iz[0] * L, rel=1e-12)
    tors = np.zeros(12)
    tors[3] = tors[9] = 1.0
    assert tors @ M @ tors == pytest.approx(RHO * (el.Iy[0] + el.Iz[0]) * L, rel=1e-12)


def test_geometric_stiffness_matches_classic_euler():
    el = elements(False)
    L, N = el.L[0], -1000.0
    kg = F.beam_kg(el, np.full((1, 3), N))[0]
    ref = N / (30 * L) * np.array([[36, 3 * L, -36, 3 * L], [3 * L, 4 * L * L, -3 * L, -L * L],
                                   [-36, -3 * L, 36, -3 * L], [3 * L, -L * L, -3 * L, 4 * L * L]])
    assert np.allclose(kg[np.ix_(F.IDX_XY, F.IDX_XY)], ref, rtol=1e-12)
    assert np.allclose(kg[np.ix_(F.IDX_XZ, F.IDX_XZ)], ref * np.outer(F.SGN_XZ, F.SGN_XZ), rtol=1e-12)


def test_equivalent_loads_reduce_to_the_legacy_formula_and_keep_the_resultant():
    qa, qb, z = np.array([[0.2, 1.0, -2.0]]), np.array([[-0.1, -3.0, 4.0]]), np.zeros(1)
    el = elements(False)
    f = F.equivalent_loads(el, qa, qb, z, z, z)[0]
    assert np.allclose(f, consistent(qa[0], qb[0], el.L[0]), rtol=1e-12, atol=1e-9)
    el = elements(True)                                      # with shear another distribution, the same resultant and moment
    f, L = F.equivalent_loads(el, qa, qb, z, z, z)[0], el.L[0]
    assert f[1] + f[7] == pytest.approx(L * (qa[0, 1] + qb[0, 1]) / 2, rel=1e-12)
    assert f[5] + f[11] + L * f[7] == pytest.approx(L * L * (qa[0, 1] + 2 * qb[0, 1]) / 6, rel=1e-12)


def test_hinge_condensation_propped_cantilever():
    """Clamp - hinge (Euler-Bernoulli, uniform q): M_A = qL^2/8, R_B = 3qL/8, M = 0 at the hinge."""
    L, q = 2000.0, 5.0
    p = beam(shear=False, release_end=["My"])
    r = frame_solve(p, "frame_static", [{"node": "A"}, {"node": "B", "fixed": ["uy", "uz", "rx"]}],
                    {"q": [{"kind": "member_load", "member": "m", "q": [0, 0, -q]}]})
    assert r.reactions["q"]["B"][2] == pytest.approx(3 * q * L / 8, rel=1e-12)
    m = r.member("m")
    assert m["My"][0] == pytest.approx(q * L * L / 8, rel=1e-12) and abs(m["My"][-1]) < 1e-6
    assert r.equilibrium["q"]["imbalance"] < 1e-12


def test_mechanism_is_reported_with_its_node():
    load = {"F": [{"kind": "node_load", "node": "B", "force": [0, 0, -10.0]}]}
    with pytest.raises(F.FrameError, match="'B'"):
        frame_solve(beam(kind="truss"), "frame_static", [{"node": "A", "fixed": ["ux", "uy", "uz"]}], load)
    with pytest.raises(F.FrameError, match="unstable.*node 'B'"):          # rotations about A free
        frame_solve(beam(), "frame_static", [{"node": "A", "fixed": ["ux", "uy", "uz"]}], load)


def test_temperature_loads():
    sec = profiles.get("IPE 200")
    hy, hz = F.depth(sec)
    r = frame_solve(beam(), "frame_static", [{"node": "A"}, {"node": "B"}],
                    {"dT": [{"kind": "member_temperature", "dT": 40.0}],
                     "g": [{"kind": "member_temperature", "members": ["m"], "grad_z": 25.0, "grad_y": 10.0}]})
    assert hz == pytest.approx(200.0) and hy == pytest.approx(100.0)
    assert r.member("m", "dT")["N"][0] == pytest.approx(-E * sec.A * 12e-6 * 40, rel=1e-12)
    m1 = r.member("m", "g")
    assert m1["My"][0] == pytest.approx(-E * sec.Iy * 12e-6 * 25 / hz, rel=1e-12)
    assert m1["Mz"][0] == pytest.approx(+E * sec.Iz * 12e-6 * 10 / hy, rel=1e-12)


def test_modal_simply_supported_timoshenko_and_buckling_euler():
    L, sec = 4000.0, profiles.get("IPE 200")
    sup = [{"node": "A", "fixed": PIN}, {"node": "B", "fixed": ROLLER}]
    p = beam(L, shear=False)
    m = frame_solve(p, "frame_modal", sup, modes=4)
    f_ref = 1 / (2 * math.pi) * (math.pi / L) ** 2 * math.sqrt(E * sec.Iz / (RHO * sec.A))   # E-B without rotary inertia
    assert m.values[0] == pytest.approx(f_ref, rel=2e-4)
    b = frame_solve(p, "frame_buckling", sup, {"P": [{"kind": "node_load", "node": "B", "force": [-1000.0, 0, 0]}]}, modes=2)
    assert b.values[0] == pytest.approx(math.pi ** 2 * E * sec.Iz / L ** 2 / 1000, rel=1e-4)
    assert m.shapes.shape == (len(m.xyz), 6, len(m.values)) and m.node_names[:2] == ["A", "B"]
    # all modes (dense): the effective masses sum to the total mass of the free DOFs (completeness, FEAB convention)
    a = frame_solve(p, "frame_modal", sup, modes=10 ** 4)
    assert np.allclose(a.effective_mass.sum(axis=0)[:3], a.total_mass[:3], rtol=1e-9)
    assert a.total_mass[0] < RHO * sec.A * L                     # the mass at the held nodes does not move
    t = frame_solve(beam(L), "frame_modal", sup, modes=4)        # exact Timoshenko: shear + rotary inertia
    assert t.values[0] == pytest.approx(tim_ss_freq(1, L, sec.A, sec.Av_y, sec.Iz), rel=1e-4)


def test_big_frame_is_fast_and_exact():
    """Spatial frame of ~800 members: assembly + solution + diagrams within seconds, equilibrium exact."""
    nx = ny = nz = 6
    nodes = {f"n{i}_{j}_{k}": [i * 5000.0, j * 5000.0, k * 3500.0]
             for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)}
    members = []
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                if k < nz:
                    members.append({"name": f"c{len(members)}", "start": f"n{i}_{j}_{k}", "end": f"n{i}_{j}_{k + 1}",
                                    "section": "HEA", "up": [1, 0, 0]})
                if k > 0 and i < nx:
                    members.append({"name": f"x{len(members)}", "start": f"n{i}_{j}_{k}", "end": f"n{i + 1}_{j}_{k}", "section": "IPE"})
                if k > 0 and j < ny:
                    members.append({"name": f"y{len(members)}", "start": f"n{i}_{j}_{k}", "end": f"n{i}_{j + 1}_{k}", "section": "IPE"})
    p = frame_project(nodes, {"IPE": {"profile": "IPE 200"}, "HEA": {"profile": "HEA 200"}}, members)
    loads = [{"kind": "member_load", "member": m["name"], "q": [0, 0, -10.0]} for m in members if m["name"][0] in "xy"]
    loads += [{"kind": "node_load", "node": f"n{i}_{j}_{nz}", "force": [2000.0, 500.0, 0]} for j in range(ny + 1) for i in range(nx + 1)]
    assert len(members) > 700
    t0 = time.perf_counter()
    r = frame_solve(p, "frame_static", [{"node": f"n{i}_{j}_0"} for j in range(ny + 1) for i in range(nx + 1)], {"a": loads})
    dt = time.perf_counter() - t0
    assert dt < 10.0, f"{len(members)} members: {dt:.2f} s"
    eq = r.equilibrium["a"]
    assert eq["node_residual"] < 1e-9 and eq["imbalance"] < 1e-9


def test_results_round_trip(tmp_path):
    r = frame_solve(beam(), "frame_static", [{"node": "A"}], {"F": [{"kind": "node_load", "node": "B", "force": [0, 0, -1000.0]}]})
    r.save(tmp_path / "r.npz")
    r2 = FrameResults.load(tmp_path / "r.npz")
    m = r2.member("m")
    assert set(m) == {"s", "N", "Vy", "Vz", "T", "My", "Mz", "x", "u", "sigma"} and len(m["s"]) == len(m["x"]) == len(m["u"])
    assert r2.reactions["F"]["A"][2] == pytest.approx(1000.0, rel=1e-12)
    assert np.array_equal(r2.U, r.U) and np.array_equal(r2.end_forces, r.end_forces)
    s = r2.summary()["cases"]["F"]
    assert s["at_node"] == "B" and s["members"]["m"]["My"]["value"] == pytest.approx(2e6, rel=1e-12)
    sec = profiles.get("IPE 200")
    assert s["members"]["m"]["sigma"]["value"] == pytest.approx(2e6 / sec.Wel_y, rel=1e-9)     # extreme fibre z = h/2


def test_truss_member_multi_segment_buckling_and_modal():
    """A truss member (hinges at both ends, J = 0) as a pinned column on the subdivision: no singular free torsion of the
    chain of elements; buckling = Euler, statics purely axial."""
    L, sec = 3000.0, profiles.get("IPE 200")
    p = beam(L, shear=False, kind="truss")
    sup = [{"node": "A", "fixed": ["ux", "uy", "uz"]}, {"node": "B", "fixed": ROLLER}]
    P = {"P": [{"kind": "node_load", "node": "B", "force": [-1000.0, 0, 0]}]}
    b = frame_solve(p, "frame_buckling", sup, P)
    assert b.values[0] == pytest.approx(math.pi ** 2 * E * sec.Iz / L ** 2 / 1000, rel=1e-4)
    m = frame_solve(p, "frame_static", sup, P).member("m")
    assert m["N"][0] == pytest.approx(-1000.0, rel=1e-12) and np.abs(m["My"]).max() < 1e-6
    assert frame_solve(p, "frame_modal", sup, modes=3).values[0] > 0


def test_buckling_without_compression_is_an_error():
    with pytest.raises(F.FrameError, match="no member is in compression"):
        frame_solve(beam(), "frame_buckling", [{"node": "A"}], {"T": [{"kind": "node_load", "node": "B", "force": [1000.0, 0, 0]}]})


def test_extreme_fibre_stress_on_the_hull_equals_all_fibres():
    """The extreme |N/A + My z/Iy - Mz y/Iz| is taken on the convex hull of the outline points; for any load state it is
    the value of all the points (bit for bit)."""
    rng = np.random.default_rng(5)
    for name in ("IPE 200", "HEA 200", "UPN 200", "L 100x100x10", "L 100x50x6", "CHS 88.9x4", "RHS 100x60x5", "HEB 300"):
        sec = profiles.get(name)
        P = F.fibres(sec)
        H = F.hull_fibres(P)
        assert len(H) <= len(P) and {tuple(r) for r in H} <= {tuple(r) for r in P}
        N, My, Mz = (rng.normal(size=4000) * 10.0 ** rng.integers(0, 9, 4000) for _ in range(3))
        N[:200], My[:400], Mz[200:600] = 0.0, 0.0, 0.0                   # axial only, no bending about y, none about z
        for Q in (P, H):
            s = N[:, None] / sec.A + My[:, None] * Q[None, :, 1] / sec.Iy - Mz[:, None] * Q[None, :, 0] / sec.Iz
            if Q is P:
                full = np.abs(s).max(axis=1)
            else:
                assert np.abs(s).max(axis=1).tobytes() == full.tobytes(), name
    assert len(F.hull_fibres(F.fibres(profiles.get("IPE 200")))) <= 12 and len(F.hull_fibres(np.zeros((1, 2)))) == 1
