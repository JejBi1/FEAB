"""Weld fatigue from pairs of load cases and the IIW structural hot-spot stress at the toe of a fillet weld
(feab/post/weld_assessment.py, Weld.fatigue.pairs / hot_spot, session command assess_welds(pairs=)).

No Gmsh: structured tet10 meshes. (1) The T-joint of tests/test_fe_weld.py for the pairs. (2) A box with a synthetic
linear stress field: the hot-spot pipeline (toe, ray thickness, point location, tet10 interpolation) gives the IIW
formula exactly. (3) A plate 200 x 40 x 10 under axial tension with a transverse attachment 10 x 40 x 30 bonded on top
and two fillet welds a = 5 (a non-load-carrying cruciform-like detail): the hot-spot stress at the plate toe against
the nominal stress.
"""
import math

import numpy as np
import pytest

from feab.analyses import static
from feab.analytic import welds
from feab.discrete import build
from feab.mesh import Mesh
from feab.mesh.transfer import FACES6
from feab.mesh.worker import TET_FACES, orient
from feab.model import Analysis, LoadCase, Plane, Project, Selection, load_feature
from feab.post import weld_assessment as wa
from tests.helpers import box_mesh
from tests.test_fe_weld import DOUBLE, project, t_joint


def _carve(m: Mesh, keep, part_of, names, key) -> Mesh:
    tets = m.tets[keep]
    used = np.unique(tets)
    new = np.full(len(m.nodes), -1, np.int64)
    new[used] = np.arange(len(used))
    nodes, tets = m.nodes[used], new[tets]
    part = part_of(nodes[tets[:, :4]].mean(axis=1)).astype(np.int32)
    f6 = np.array([[a, b, c, *FACES6[k, 3:]] for k, (a, b, c) in enumerate(TET_FACES)])
    tf = tets[:, f6].reshape(-1, 6)
    _, inv, cnt = np.unique(np.sort(tf[:, :3], axis=1), axis=0, return_inverse=True, return_counts=True)
    tris = tf[cnt[inv.ravel()] == 1]
    tris, tri_parts = orient(nodes, tets, part, tris)
    mesh = Mesh(nodes, tets, part, names, tris, np.ones(len(tris), np.int32), tri_parts, key=key)
    mesh.check()
    return mesh


def solve_assess(p, m, cases=None, pairs=None):
    a = p.analyses[0]
    dm = build(p, m, a)
    r = static.solve(dm)
    return wa.assess(p, m, a, dm, r, cases, pairs)


# ------------------------------------------------------------------------------------------------ pairs of cases
@pytest.fixture(scope="module")
def tj():
    return t_joint()


def test_pairs_are_the_miner_sum_of_the_stress_differences(tj):
    fat = {"pairs": [["Tension", "Shear", 2e5], ["Tension", "", 1e6]], "curve": "EN 1993-1-9"}
    out = solve_assess(project([dict(w, fatigue=fat) for w in DOUBLE]), tj)
    w = out["welds"]["W1"]
    fp = w["fatigue_pairs"]
    rt = {r["segment"]: r for r in w["cases"]["Tension"]["segments"]}
    rs = {r["segment"]: r for r in w["cases"]["Shear"]["segments"]}
    for seg in fp["segments"]:
        T, S = rt[seg["segment"]], rs[seg["segment"]]
        d1 = [T[k] - S[k] for k in ("sigma_perp", "tau_perp", "tau_par")]
        d2 = [T[k] for k in ("sigma_perp", "tau_perp", "tau_par")]
        D = (welds.damage([math.hypot(d1[0], d1[1]), math.hypot(d2[0], d2[1])], [2e5, 1e6], 36.0, False, "EN 1993-1-9", 1.15)
             + welds.damage([abs(d1[2]), abs(d2[2])], [2e5, 1e6], 80.0, True, "EN 1993-1-9", 1.15))
        assert seg["root"]["D"] == pytest.approx(D, rel=1e-12) and seg["root"]["deltas"][0] == pytest.approx(d1, rel=1e-12)
    assert fp["utilization"] == max(s["utilization"] for s in fp["segments"]) > 0
    assert any(t["case"] == "fatigue pairs" for t in out["table"] if t["weld"] == "W1")
    # no spectrum: the cases carry no fatigue row
    assert all("fatigue" not in {c["key"] for c in r["checks"]} for r in w["cases"]["Tension"]["segments"])


def test_command_pairs_replace_the_weld_pairs_and_a_single_pair_is_case_minus_zero(tj):
    fat = {"spectrum": [[1.0, 1e6]], "pairs": [["Shear", "", 5.0]]}
    p = project([dict(w, fatigue=fat) for w in DOUBLE])
    out = solve_assess(p, tj, pairs=[["Tension", "", 1e6]])
    w = out["welds"]["W1"]
    assert w["fatigue_pairs"]["pairs"] == [{"case_a": "Tension", "case_b": None, "cycles": 1e6}]
    # the pair Tension - zero with 1e6 cycles = the spectrum row of the case Tension (1.0 x the range, 1e6 cycles)
    for seg, row in zip(w["fatigue_pairs"]["segments"], w["cases"]["Tension"]["segments"]):
        assert seg["root"]["D"] == pytest.approx(row["fatigue"]["D"], rel=1e-12)


def test_pair_inputs_are_checked(tj):
    with pytest.raises(wa.WeldError, match="not assessed"):
        solve_assess(project([dict(w, fatigue={"spectrum": [[1.0, 1e6]]}) for w in DOUBLE]), tj, pairs=[["Wind", "", 1.0]])
    with pytest.raises(wa.WeldError, match="spectrum"):
        solve_assess(project([dict(w, fatigue={"curve": "IIW"}) for w in DOUBLE]), tj)
    from feab.model import SchemaError
    with pytest.raises(SchemaError, match="positive"):
        load_feature({"kind": "weld", **DOUBLE[0], "fatigue": {"pairs": [["Shear", "", 0.0]]}})


# ------------------------------------------------------------------------------------------------ the hot-spot formula
def test_thickness_correction_factor():
    assert wa.thickness_factor(20.0, 0.3) == 1.0 and wa.thickness_factor(25.0, 0.3) == 1.0
    assert wa.thickness_factor(50.0, 0.3) == pytest.approx(0.5 ** 0.3, rel=1e-15)
    assert wa.thickness_factor(40.0, 0.2) == pytest.approx((25 / 40) ** 0.2, rel=1e-15)
    assert wa.HS_FAT == {"load_carrying": 90.0, "non_load_carrying": 100.0}


@pytest.mark.parametrize("points, x1, x2, w1, w2", [("fine", 0.4, 1.0, 1.67, -0.67), ("coarse", 0.5, 1.5, 1.5, -0.5)])
def test_extrapolation_is_exact_on_a_linear_field(points, x1, x2, w1, w2):
    """sigma_xx = 30 + 2 x on a box 60 x 20 x 10: the toe at x = 10 on the top face, u = +x, inward = -z. The ray gives
    t = 10, the points lie at x = 10 + x1 t and 10 + x2 t, and sigma_hs = w1 sigma(x1 t) + w2 sigma(x2 t) to round-off."""
    m = box_mesh((60.0, 20.0, 10.0), (6, 2, 2))
    S = np.zeros((len(m.nodes), 6, 1))
    S[:, 0, 0] = 30.0 + 2.0 * m.nodes[:, 0]
    S[:, 2, 0] = 7.0                                            # sigma_zz is not along u: it must not enter
    loc = wa.PartLocator(m, 0)
    rec = wa.toe_geometry(loc, wa.part_boundary(m, 0), np.array([4.0, 10.0, 10.0]), np.array([1.0, 0, 0]),
                          np.array([0, 0, -1.0]), 6.0, None, points)
    assert rec["ok"] and rec["t"] == pytest.approx(10.0, rel=1e-9) and rec["scheme"] == points
    assert np.allclose(rec["toe"], [10.0, 10.0, 10.0])
    hs, sig = wa.hot_spot_values(rec, S, m.tets)
    s1, s2 = 30 + 2 * (10 + x1 * 10), 30 + 2 * (10 + x2 * 10)
    assert sig[0][0] == pytest.approx(s1, rel=1e-12) and sig[1][0] == pytest.approx(s2, rel=1e-12)
    assert hs[0] == pytest.approx(w1 * s1 + w2 * s2, rel=1e-12)
    # the linear field at the toe: exact for the coarse weights, within the rounding of 1.67 / 0.67 for the fine ones
    assert hs[0] == pytest.approx(50.0, abs=2.0 * 10 * abs(w1 * x1 + w2 * x2) + 1e-9)
    assert welds.hot_spot(s1, s2, points) == pytest.approx(hs[0], rel=1e-15)


# ------------------------------------------------------------------------------------------------ plate with attachment
F_AX, T = 20000.0, 10.0
SIGMA_NOM = F_AX / (40.0 * T)                                  # 50 MPa


def plate_attachment() -> Mesh:
    m = box_mesh((200.0, 40.0, 40.0), (40, 4, 8))
    c = m.nodes[m.tets[:, :4]].mean(axis=1)
    keep = (c[:, 2] < T) | ((c[:, 0] > 95.0) & (c[:, 0] < 105.0))
    return _carve(m, keep, lambda cc: cc[:, 2] > T, ["Plate", "Att"], "plate_attachment")


def plate_project(hot_spot: dict) -> Project:
    p = Project.from_json('{"materials": [{"name": "S355", "E": 210000.0, "nu": 0.3, "Re": 355.0, "Rm": 490.0}]}')
    p.selections = [Selection("End0", parts=["Plate"], plane=Plane((0, 0, 0), (1, 0, 0))),
                    Selection("End1", parts=["Plate"], plane=Plane((200, 0, 0), (1, 0, 0)))]
    fat = {"spectrum": [[1.0, 2e6]], "curve": "IIW", "hot_spot": hot_spot}
    lines = ([[95.0, 0.0, T], [95.0, 40.0, T]], [[105.0, 0.0, T], [105.0, 40.0, T]])
    w = [load_feature({"kind": "weld", "name": f"W{i + 1}", "parts": ["Att", "Plate"], "a": 5.0, "lines": [ln],
                       "segments": 4, "fatigue": fat}) for i, ln in enumerate(lines)]
    a = Analysis("S", supports=[load_feature({"kind": "fixed", "selection": "End0"})], connections=w,
                 cases=[LoadCase("Axial", [load_feature({"kind": "force", "selection": "End1", "F": [F_AX, 0.0, 0.0]})])])
    p.analyses = [a]
    return p


@pytest.fixture(scope="module")
def plate():
    m = plate_attachment()
    return solve_assess(plate_project({"detail": "non_load_carrying"}), m), m


def test_hot_spot_of_a_transverse_attachment_against_the_nominal_stress(plate):
    out, _ = plate
    w = out["welds"]["W1"]
    hs = w["hot_spot"]
    assert hs["fat"] == 100.0 and hs["leg_mm"] == pytest.approx(5.0 * math.sqrt(2), rel=1e-15) and "IIW-1823-07" in hs["source"]
    base = [t for t in hs["toes"] if t["plate"] == "base"]
    assert base and all(t["ok"] and t["t"] == pytest.approx(T, rel=1e-6) for t in base)
    assert all(t["toe"][0] == pytest.approx(95.0 - 5.0 * math.sqrt(2), rel=1e-12) for t in base)    # toe on the plate
    segs = w["cases"]["Axial"]["segments"]
    scf = []
    for r in segs:
        b = next(x for x in r["hot_spot"] if x["plate"] == "base")
        scf.append(b["sigma_hs"] / SIGMA_NOM)
        w1, w2 = welds.HOTSPOT[b["scheme"]][2:]
        assert b["sigma_hs"] == pytest.approx(w1 * b["sigma_points"][0] + w2 * b["sigma_points"][1], rel=1e-12)
        D = welds.damage([abs(b["sigma_hs"])], [2e6], 100.0, False, "IIW", 1.15)
        assert b["D"] == pytest.approx(D, rel=1e-12)
        assert "hot_spot_fatigue" in {c["key"] for c in r["checks"]}
    # plausible structural SCF of a non-load-carrying attachment: 0.98 ... 1.3. Without a weld body (FEAB: the weld is a
    # line) the attachment stiffens the plate only through the bonded contact; the axial load adds no bending, so the
    # structural stress at the toe is close to the nominal stress (measured 0.995 ... 1.003, also on a mesh of half
    # the size and with an attachment 40 mm long: 0.994 ... 1.006)
    assert 0.98 < min(scf) and max(scf) < 1.3, scf
    att = [t for t in hs["toes"] if t["plate"] == "attached"]
    assert att and all(t["ok"] and t["t"] == pytest.approx(10.0, rel=1e-6) for t in att)       # the attachment thickness


def test_given_thickness_and_fat_with_the_thickness_correction(plate):
    _, m = plate
    out = solve_assess(plate_project({"detail": "load_carrying", "plates": "base", "t_base": 40.0, "points": "fine"}), m)
    hs = out["welds"]["W1"]["hot_spot"]
    assert hs["fat"] == 90.0 and hs["thickness_exponent"] == 0.3
    for t in hs["toes"]:
        assert t["plate"] == "base" and t["t"] == 40.0 and t["t_source"] == "given"
        assert t["fat"] == pytest.approx(90.0 * (25 / 40) ** 0.3, rel=1e-15)
        # 0.4 t = 16 mm and 1.0 t = 40 mm from the toe, inside the plate
        assert t["points"][1][0] == pytest.approx(t["toe"][0] - 40.0, rel=1e-12)
