"""Heat conduction in shell parts (alone and with solids), the sides of a shell in convection and radiation, and the solar
band (`solar_load`: beam, shadows, diffuse reflections) against closed forms. Synthetic meshes, no Gmsh."""
import dataclasses as dc
import math

import numpy as np
import pytest

from feab.analyses import heat, transient_heat
from feab.discrete import DiscretizationError, build, shared_faces
from feab.kernel import solar
from feab.mesh import Mesh
from feab.model import Analysis, LoadCase, Material, Project, SchemaError, Selection, load_feature
from feab.model.project import Ply, ShellLayup
from tests.helpers import box_mesh
from tests.test_cavity_radiation import Surf, disc, parallel_rects, rect, sphere
from tests.test_shell_own import tri6_rect

SB, K0 = 5.670374419e-8, 273.15                  # W/(m^2 K^4)
KSTEEL, RHO, CP = 50.0, 7.85e-9, 460.0
FLIP = [0, 2, 1, 5, 4, 3]


def plates(*items):
    """A mesh of flat plates (a, b, nx, ny, origin): part and face number i + 1, normal +z."""
    nodes, tris, part, n0 = [], [], [], 0
    for i, (a, b, nx, ny, o) in enumerate(items):
        X, t = tri6_rect(a, b, nx, ny)
        nodes.append(X + np.asarray(o, float))
        tris.append(t + n0)
        part.append(np.full(len(t), i))
        n0 += len(X)
    part = np.concatenate(part)
    return Mesh(np.vstack(nodes), np.zeros((0, 10), np.int64), np.zeros(0, np.int32), [f"P{i + 1}" for i in range(len(items))],
                np.vstack(tris), (part + 1).astype(np.int32), np.column_stack([part, np.full(len(part), -1)]).astype(np.int32),
                key=f"plates{items}")


def project(type_, supports, loads=(), t=2.0, settings=None, names=("P1", "P2", "P3", "Box", "Skin"), **mat):
    p = Project(materials=[Material("Steel", 210000.0, 0.3, RHO, 12e-6, **{"k": KSTEEL, "cp": CP, **mat})])
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 9)]
    for ax, n in enumerate("xyz"):
        p.selections.append(_plane(f"{n}0", ax, 0.0))
    p.shell_thickness = {n: t for n in names}
    p.analyses = [Analysis(name="A", type=type_, supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(name="C", loads=[load_feature(x) for x in loads])], settings=settings or {})]
    return p


def _plane(name, axis, at):
    from feab.model import load
    return load(Selection, {"name": name, "plane": {"point": [at if i == axis else 0.0 for i in range(3)],
                                                     "normal": [1.0 if i == axis else 0.0 for i in range(3)], "tol": 1e-6}}, "sel")


def solve(p, mesh):
    mod = {"heat": heat, "transient_heat": transient_heat}[p.analyses[0].type]
    return mod.solve(build(p, mesh, p.analyses[0], mod.PHYSICS, None, {**mod.SETTINGS, **p.analyses[0].settings}))


# ------------------------------------------------------------------------------------------------ conduction in a shell
def test_fin_with_convection_on_both_sides_against_the_closed_form():
    """Strip 100 x 10 x 2, 100 degC at x = 0, h on both sides, 20 degC around: cosh(m (L - x)) / cosh(m L), m^2 = 2 h/(k t)."""
    L, b, t, h = 100.0, 10.0, 2.0, 100.0
    mesh = plates((L, b, 20, 2, (0, 0, 0)))
    p = project("heat", [{"kind": "temperature", "selection": "x0", "value": 100.0},
                         {"kind": "convection", "selection": "F1", "h": h, "ambient": 20.0, "side": "both"}], t=t)
    r = solve(p, mesh)
    m = math.sqrt(2 * h / (KSTEEL * t * 1e-3)) * 1e-3                     # 1/mm
    x = mesh.nodes[:, 0]
    err = np.abs(r.T[:, 0, 0] - (20 + 80 * np.cosh(m * (L - x)) / math.cosh(m * L))).max()
    fine = plates((L, b, 40, 2, (0, 0, 0)))
    err2 = np.abs(solve(p, fine).T[:, 0, 0] - (20 + 80 * np.cosh(m * (L - fine.nodes[:, 0])) / math.cosh(m * L))).max()
    assert err < 0.01 and err2 < err / 4                                  # better than second order
    q0 = KSTEEL * 80 * m * 1e3 * math.tanh(m * L)                         # W/m^2 in the section at the root
    root = np.isclose(x, 0)
    assert r.q[root, 0, 0].mean() == pytest.approx(q0, rel=5e-3)
    assert r.heat["C"]["x0"] == pytest.approx(q0 * b * t * 1e-6, rel=1e-4)
    assert r.balance["C"] < 1e-9 and r.info["shells"]["thickness_mm"] == {"P1": 2.0}
    one = solve(project("heat", [{"kind": "temperature", "selection": "x0", "value": 100.0},
                                 {"kind": "convection", "selection": "F1", "h": 2 * h, "ambient": 20.0}], t=t), mesh)
    assert np.allclose(one.T, r.T, atol=1e-10)                            # 2 h on one side = h on both


def test_a_skin_on_a_block_conducts_in_parallel():
    """A shell on the top face of a box (shared nodes): the temperature is linear and the two sections add up."""
    L, b, h, t = 40.0, 10.0, 5.0, 2.0
    box = box_mesh((L, b, h), (8, 2, 1))
    top = box.tris[box.tri_face == 6]
    mesh = dc.replace(box, tris=np.vstack([box.tris, top]), tri_face=np.concatenate([box.tri_face, np.full(len(top), 7)]),
                      tri_parts=np.vstack([box.tri_parts, np.tile([1, -1], (len(top), 1))]).astype(np.int32),
                      part_names=["Box", "Skin"], key="skin")
    p = project("heat", [{"kind": "temperature", "selection": "x0", "value": 100.0},
                         {"kind": "temperature", "selection": "F2", "value": 0.0}], t=t)
    p.materials.append(Material("Cu", 1.0, 0.3, 8.9e-9, 0.0, k=400.0, cp=385.0))
    p.assignment = {"Box": "Steel", "Skin": "Cu"}
    p.default_material = "Steel"
    r = solve(p, mesh)
    assert np.allclose(r.T[:, 0, 0], 100 * (1 - mesh.nodes[:, 0] / L), atol=1e-9)
    assert r.heat["C"]["x0"] == pytest.approx((KSTEEL * b * h + 400.0 * b * t) * 100 / L * 1e-3, rel=1e-9)
    # generation by the volume of both
    p.analyses[0].cases[0].loads = [load_feature({"kind": "heat_generation", "P": 7.0, "parts": ["Skin"]})]
    r = solve(p, mesh)
    assert r.heat["C"]["generation Skin"] == pytest.approx(7.0, rel=1e-12) and r.balance["C"] < 1e-9


@pytest.mark.parametrize("theta", [1.0, 0.0])
def test_transient_heating_of_an_insulated_plate(theta):
    """Uniform power into a plate with a very weak film: T rises by P t / (rho cp V), implicit and explicit."""
    mesh = plates((20.0, 10.0, 4, 2, (0, 0, 0)))
    p = project("transient_heat", [{"kind": "convection", "selection": "F1", "h": 1e-9, "ambient": 20.0}],
                [{"kind": "heat_generation", "P": 3.0}], settings={"end_time": 5.0, "dt": 0.5, "theta": theta})
    r = solve(p, mesh)
    rise = 3.0 * 5.0 / (RHO * 1e12 * CP * 20 * 10 * 2 * 1e-9)
    if theta:
        assert r.T[:, -1, 0] == pytest.approx(20.0 + rise, rel=1e-8)
    else:                                          # lumped capacity: the stored heat is exact, the nodes differ a little
        C = heat.lumped(build(p, mesh, p.analyses[0], "thermal", None, {}), np.zeros(0))
        assert C @ (r.T[:, -1, 0] - 20.0) == pytest.approx(3.0 * 5.0 * 1e3, rel=1e-8)
        assert r.T[:, -1, 0] == pytest.approx(20.0 + rise, abs=0.02 * rise)


@pytest.mark.parametrize("theta", [1.0, 0.5, 0.0])
def test_transient_of_a_strip_equals_the_thin_solid(theta):
    """A prescribed temperature with a time curve on one edge (the coupling terms of the prescribed nodes) against the tet10
    model of the same strip; the temperature does not vary over the thickness."""
    L, b, t = 20.0, 4.0, 1.0
    curve = {"shape": "table", "points": [[0.0, 20.0], [1.0, 120.0], [10.0, 120.0]]}
    st = {"end_time": 2.0, "dt": 0.05, "theta": theta}
    sup = [{"kind": "temperature", "selection": "x0", "value": 1.0, "curve": curve}]
    rs = solve(project("transient_heat", sup, t=t, settings=st), plates((L, b, 10, 2, (0, 0, 0))))
    solid = box_mesh((L, b, t), (10, 2, 1))
    rb = solve(project("transient_heat", sup, settings=st), solid)
    ms = plates((L, b, 10, 2, (0, 0, 0)))
    for x in (5.0, 10.0, 20.0):
        a = rs.T[np.isclose(ms.nodes[:, 0], x), -1, 0].mean()
        c = rb.T[np.isclose(solid.nodes[:, 0], x), -1, 0].mean()
        assert a == pytest.approx(c, abs=0.25)                            # of a rise of 100 K; different elements


def test_layup_conducts_along_and_across_the_fibre():
    mesh = plates((50.0, 10.0, 5, 1, (0, 0, 0)))
    p = project("heat", [{"kind": "temperature", "selection": "x0", "value": 100.0},
                         {"kind": "temperature", "selection": "xL", "value": 0.0}])
    p.selections.append(_plane("xL", 0, 50.0))
    p.materials.append(Material("CFRP", 130000.0, 0.3, 1.6e-9, 0.0, k=40.0, k2=1.0, cp=900.0, model="orthotropic", E2=9000.0,
                                E3=9000.0, nu13=0.3, nu23=0.4, G12=5000.0, G13=5000.0, G23=3000.0))
    p.default_material = "Steel"
    p.shell_layups = {"P1": ShellLayup([Ply("CFRP", 0.5, 0.0), Ply("CFRP", 0.25, 90.0), Ply("CFRP", 0.5, 45.0)])}
    k_t = 40.0 * 0.5 + 1.0 * 0.25                                         # W/(m K) mm of the 0 and 90 deg plies
    p.shell_layups["P1"].plies = p.shell_layups["P1"].plies[:2]
    r = solve(p, mesh)
    assert r.heat["C"]["x0"] == pytest.approx(k_t * 10.0 * 100 / 50 * 1e-3, rel=1e-9)


def test_refusals():
    mesh = plates((10.0, 10.0, 2, 2, (0, 0, 0)))
    conv = {"kind": "convection", "selection": "F1", "h": 1.0, "ambient": 20.0}
    p = project("heat", [conv])
    p.shell_thickness = {}
    with pytest.raises(DiscretizationError, match="no shell thickness"):
        solve(p, mesh)
    with pytest.raises(DiscretizationError, match="only faces of solids"):
        solve(project("heat", [{**conv, "side": "bottom"}]), box_mesh((10.0, 10.0, 2.0), (1, 1, 1)))
    p = project("heat", [conv], temperature_table=[{"T": 20.0, "k": 50.0}, {"T": 100.0, "k": 40.0}])
    from feab.model import load
    p.materials[0] = load(Material, {"name": "Steel", "E": 1.0, "nu": 0.3, "k": 50.0,
                                     "temperature_table": [{"T": 20.0, "k": 50.0}, {"T": 100.0, "k": 40.0}]}, "m")
    with pytest.raises(DiscretizationError, match="not supported on the shell part"):
        solve(p, mesh)
    with pytest.raises(SchemaError, match="unknown side"):
        load_feature({"kind": "solar_load", "selections": ["F1"], "absorptivity": [1.0], "direction": [0, 0, -1], "sides": ["up"]})
    a = mesh.tris[:1]
    assert not shared_faces(a, a[:, FLIP]) and shared_faces(a, a[:, [1, 2, 0, 4, 5, 3]])


# ------------------------------------------------------------------------------------------------ radiation of a shell
def test_a_panel_in_the_sun_radiates_from_both_sides():
    """alpha S = 2 eps sigma T^4 of a plate normal to the Sun that radiates to space from both sides; alpha differs from eps:
    the two bands. On the bottom side the light from below gives the same."""
    alpha, eps, S = 0.9, 0.3, 1361.0
    mesh = plates((100.0, 100.0, 2, 2, (0, 0, 0)))
    ref = (alpha * S / (2 * eps * SB) + 3.0 ** 4) ** 0.25 - K0
    for d, side in ((-1.0, "top"), (1.0, "bottom")):
        p = project("heat", [{"kind": "radiation", "selection": "F1", "emissivity": eps, "ambient": -270.15, "side": "both"}],
                    [{"kind": "solar_load", "selections": ["F1"], "absorptivity": [alpha], "direction": [0, 0, d], "sides": [side]}])
        r = solve(p, mesh)
        assert r.T[:, 0, 0] == pytest.approx(ref, abs=1e-6)
        assert r.info["solar"][0]["incident_W"] == pytest.approx(S * 0.01, rel=1e-12)
        assert r.heat["C"]["solar F1"] == pytest.approx(alpha * S * 0.01, rel=1e-12) and r.balance["C"] < 1e-9
    p.analyses[0].cases[0].loads[0].sides = []                            # the light from below does not reach the top side
    assert any("does not reach" in w for w in solve(p, mesh).info["warnings"])


def test_radiation_shield_between_two_plates():
    """Plates at T1 and T2 with a thin shield that radiates from both sides: T_s^4 = (T1^4 + T2^4) / 2 for equal
    emissivities (large plates, the edge gap sees the mean black-body radiation)."""
    L, gap, T1, T2, eps = 1000.0, 2.0, 200.0, 0.0, 0.5
    mesh = plates((L, L, 2, 2, (0, 0, 0)), (L, L, 2, 2, (0, 0, gap)), (L, L, 2, 2, (0, 0, 2 * gap)))
    mean = ((T1 + K0) ** 4 + (T2 + K0) ** 4) / 2
    sup = [{"kind": "temperature", "selection": "F1", "value": T1}, {"kind": "temperature", "selection": "F3", "value": T2},
           {"kind": "cavity_radiation", "selections": ["F1", "F2", "F3"], "emissivity": [eps], "sides": ["top", "both", "bottom"],
            "patch_size": 2 * L, "space_temperature": mean ** 0.25 - K0}]
    r = solve(project("heat", sup), mesh)
    s = np.isclose(mesh.nodes[:, 2], gap)
    assert r.T[s, 0, 0] == pytest.approx(mean ** 0.25 - K0, abs=0.05)
    F = parallel_rects(L, L, gap)
    assert F > 0.99
    q = SB * ((T1 + K0) ** 4 - mean) / (2 / eps - 1) * 1.0                # W over 1 m^2, plate 1 to the shield
    assert r.heat["C"]["F1"] == pytest.approx(q, rel=0.03)
    assert r.heat["C"]["F1 (radiation)"] == pytest.approx(-r.heat["C"]["F1"], rel=1e-9)
    assert r.info["cavity_radiation"][0]["patches"] == 4                  # the two sides of the shield are two patches


# ------------------------------------------------------------------------------------------------ the solar band
def surface(*groups):
    s = Surf()
    for g, P in enumerate(groups):
        s.add(P, g)
    return s.arrays()


def test_projected_area_of_a_sphere_and_a_disc_shadow():
    """A sphere takes S pi r^2; a disc over a plate shades its own area (seen along an oblique beam too)."""
    r = 5.0
    nodes, tris, _ = surface(sphere(r, 2))
    d = np.array([0.3, -0.5, 0.8]) / math.sqrt(0.98)
    _, E = solar.direct(nodes, tris, d, tris)
    assert E.sum() == pytest.approx(math.pi * r * r, rel=2e-3)
    fe, E0 = solar.direct(nodes, tris, d, None)
    assert np.allclose(E0, E, atol=1e-2 * E0.max()) and fe.sum() == pytest.approx(E0.sum(), rel=1e-12)
    plate, roof = rect((-20, -20, 0), (40, 0, 0), (0, 40, 0), 24, 24), disc(4.0, 6.0, 32)
    nodes, tris, g = surface(plate, roof)
    A = 0.5 * 32 * 16.0 * math.sin(2 * math.pi / 32)                      # the polygon of the disc
    for sun in ((0, 0, 1.0), (0.6, 0, 0.8)):
        _, E = solar.direct(nodes, tris, np.array(sun, float), tris, divisions=3)
        assert E[g == 1].sum() == pytest.approx(A * sun[2], rel=1e-9)     # the roof is lit
        assert E[g == 0].sum() == pytest.approx((1600.0 - A) * sun[2], rel=2e-3)
        assert (E[g == 0] == 0).any()


def test_reflections_in_a_spherical_cavity():
    """Diffuse reflections inside a hemisphere (open at the top): in a spherical cavity every element sees every other with
    dF = dA / (4 pi r^2), so the absorbed power is alpha S pi r^2 / (1 - (1 - alpha) / 2) for any beam."""
    r, alpha = 5.0, 0.4
    P = sphere(r, 3, inward=True)
    P = P[P[:, :3, 2].mean(axis=1) < 0]
    nodes, tris, g = surface(P)
    fe, E = solar.direct(nodes, tris, np.array([0, 0, 1.0]), tris)
    refl = solar.Reflections(nodes, tris, g, np.full(len(tris), alpha), patch_size=0.0, max_patches=4000, rays=0)
    H, lost = refl.solve(E)
    A = solar.face_weights(nodes, tris).sum(axis=1)
    f = A.sum() / (4 * math.pi * r * r)                                   # the zigzag rim: not exactly 1/2
    absorbed = alpha * (E.sum() + H @ A)
    assert absorbed == pytest.approx(alpha * E.sum() / (1 - (1 - alpha) * f), rel=5e-3)
    assert absorbed + lost == pytest.approx(E.sum(), rel=1e-9)            # nothing is lost but to space


def test_solar_load_with_reflections_in_the_heat_analysis():
    """Two facing plates, the light through the upper one is blocked: the lower plate is dark with shadows and lit
    without; the reflected light of a lit plate reaches the bottom side of a second one."""
    mesh = plates((20.0, 20.0, 4, 4, (0, 0, 0)), (20.0, 20.0, 4, 4, (30.0, 0, 5.0)))
    rad = [{"kind": "radiation", "selection": s, "emissivity": 0.8, "ambient": -270.15, "side": "both"} for s in ("F1", "F2")]
    load = {"kind": "solar_load", "selections": ["F1", "F2"], "absorptivity": [0.2, 0.9], "direction": [0, 0, -1],
            "sides": ["top", "bottom"], "reflections": True}
    r = solve(project("heat", rad, [load]), mesh)
    row = r.info["solar"][0]
    assert row["incident_W"] == pytest.approx(1361.0 * 4e-4, rel=1e-9)
    assert r.heat["C"]["solar F2"] > 0 and r.balance["C"] < 1e-9
    total = row["absorbed_direct_W"] + row["absorbed_reflected_W"] + row["reflected_to_space_W"]
    assert total == pytest.approx(row["incident_W"], rel=1e-9)
    over = plates((20.0, 20.0, 4, 4, (0, 0, 0)), (20.0, 20.0, 4, 4, (0, 0, 5.0)))
    dark = {**load, "selections": ["F1"], "absorptivity": [0.2], "sides": [], "reflections": False}
    assert solve(project("heat", rad, [dark]), over).info["solar"][0]["incident_W"] == 0.0
    assert solve(project("heat", rad, [{**dark, "shadows": False}]), over).info["solar"][0]["incident_W"] > 0
