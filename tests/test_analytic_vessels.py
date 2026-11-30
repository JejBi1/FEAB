"""Lame cylinders and spheres, interference fits and rotating discs against textbook formulas; one FE cross-check of a
thick cylinder (structured tet10 sector mapped to polar coordinates, no Gmsh)."""
import math

import numpy as np
import pytest

from feab.analytic import registry
from feab.model import SchemaError

E, NU = 210000.0, 0.3


def calc(kind, **f):
    r = registry.calculate(kind, f)
    assert r["ok"], [c for c in r["self_check"] if not c["ok"]]
    return r


def test_thick_cylinder_lame_textbook():
    """r_i = 50, r_o = 100, p_i = 100: sigma_theta(r_i) = p (r_o^2 + r_i^2) / (r_o^2 - r_i^2) = 166.67, sigma_theta(r_o) = 66.67,
    closed ends sigma_z = p r_i^2 / (r_o^2 - r_i^2) = 33.33; mean hoop stress = p r_i / t (equilibrium)."""
    r = calc("pressure_cylinder", r_i=50, r_o=100, E=E, p_i=100, ends="closed")["results"]
    assert r["sigma_theta_inner"] == pytest.approx(100 * (1e4 + 2500) / 7500, rel=1e-12)
    assert r["sigma_theta_outer"] == pytest.approx(200 * 2500 / 7500, rel=1e-12)
    assert r["sigma_z"][0] == pytest.approx(100 * 2500 / 7500, rel=1e-12)
    assert r["sigma_theta_mean"] == pytest.approx(100 * 50 / 50, rel=1e-12)
    # u_r(r_i) = r_i / E (sigma_t - nu (sigma_r + sigma_z)) with sigma_r = -p
    assert r["u_r_inner"] == pytest.approx(50 / E * (166.6666667 - NU * (-100 + 33.3333333)), rel=1e-8)
    assert r["r_vm_max"] == 50.0


def test_external_pressure_and_plane_strain():
    r = calc("pressure_cylinder", r_i=50, r_o=100, E=E, p_o=10, ends="plane_strain")["results"]
    assert r["sigma_theta_inner"] == pytest.approx(-2 * 10 * 1e4 / 7500, rel=1e-12)       # -2 p_o r_o^2 / (r_o^2 - r_i^2)
    assert r["eps_z"] == 0.0 and r["sigma_z"][0] == pytest.approx(NU * (r["sigma_r"][0] + r["sigma_theta"][0]), rel=1e-12)


def test_thin_wall_limit_of_lame():
    """r / t = 1000: the Lame hoop stress tends to the boiler formula p r_m / t (difference ~ t / (2 r))."""
    r = calc("pressure_cylinder", r_i=1000, r_o=1001, E=E, p_i=1.0)["results"]
    assert r["sigma_theta_inner"] == pytest.approx(r["sigma_theta_thin"], rel=1e-3)
    assert r["sigma_z"][0] == pytest.approx(r["sigma_z_thin"], rel=1e-3)
    s = calc("pressure_cylinder", r_i=1000, r_o=1001, E=E, p_i=1.0, shape="sphere")["results"]
    assert s["sigma_theta_inner"] == pytest.approx(1000.5 / 2, rel=1e-3)


def test_thick_sphere():
    """sigma_t(r_i) = p (r_o^3 + 2 r_i^3) / (2 (r_o^3 - r_i^3)) (Timoshenko & Goodier)."""
    r = calc("pressure_cylinder", r_i=50, r_o=100, E=E, p_i=100, shape="sphere")["results"]
    assert r["sigma_theta_inner"] == pytest.approx(100 * (1e6 + 2 * 125000) / (2 * 875000), rel=1e-12)


def test_press_fit_equal_materials_and_temperature():
    """Solid shaft, equal steel: p = E U (1 - Q^2) / (2 D_F) = 78.75 MPa; hub bore sigma_t = p (1 + Q^2) / (1 - Q^2)."""
    st = {"E": E, "alpha": 1.2e-5}
    r = calc("press_fit", D_F=50, D_a=100, L=50, U_max=0.05, shaft=st, hub=st, mu=0.15, torque=1e5)
    s = r["results"]
    assert s["p_max"] == pytest.approx(78.75, rel=1e-12)
    assert s["states"]["assembly_max"]["hub_sigma_theta_bore"] == pytest.approx(78.75 * 1.25 / 0.75, rel=1e-12)
    assert s["torque_transmissible"] == pytest.approx(0.15 * 78.75 * math.pi * 50 ** 2 * 50 / 2, rel=1e-12)
    assert r["checks"][0]["key"] == "slip" and r["checks"][0]["utilization"] < 1
    # equal alpha, equal temperature: no change; an aluminium hub heated with the shaft loosens by D (a_s - a_h) dT
    s2 = calc("press_fit", D_F=50, D_a=100, L=50, U_max=0.05, shaft=st, hub={"E": 70000, "nu": 0.33, "alpha": 2.3e-5},
              T_shaft=80.0)["results"]
    assert s2["dU_thermal"] == pytest.approx(50 * (1.2e-5 - 2.3e-5) * 60, rel=1e-12)
    assert s2["states"]["operation_min"]["U_eff"] == pytest.approx(0.05 + s2["dU_thermal"], rel=1e-12)
    # smoothing 0.8 (Rz_i + Rz_a) and the joining temperature of the hub
    s3 = calc("press_fit", D_F=50, D_a=100, L=50, U_max=0.05, shaft=st, hub=st, Rz_shaft=0.004, Rz_hub=0.006)["results"]
    assert s3["states"]["assembly_max"]["U_eff"] == pytest.approx(0.05 - 0.008, rel=1e-12)
    assert s3["T_joining_hub"] == pytest.approx(20 + (0.05 + 0.05) / (1.2e-5 * 50), rel=1e-12)


def test_press_fit_hollow_shaft_and_loss_speed():
    """At the loss speed the operating pressure is zero (rotating_disc and press_fit agree)."""
    st = {"E": E, "alpha": 0.0}
    d = calc("rotating_disc", r_o=100, r_i=25, E=E, rpm=1000, interference=0.04)["results"]
    f = calc("press_fit", D_F=50, D_a=200, L=40, U_max=0.04, shaft=st, hub=st, speed_rpm=d["loss_speed_rpm"])["results"]
    assert f["loss_speed_rpm"] == pytest.approx(d["loss_speed_rpm"], rel=1e-12)
    assert f["states"]["operation_max"]["p"] == pytest.approx(0.0, abs=1e-9)
    h = calc("press_fit", D_F=50, D_a=100, D_i=20, L=50, U_max=0.05, shaft=st, hub=st)["results"]["states"]["assembly_max"]
    Qi = 0.4
    assert h["shaft_sigma_theta_bore"] == pytest.approx(-2 * h["p"] / (1 - Qi ** 2), rel=1e-12)
    with pytest.raises(SchemaError):
        registry.calculate("press_fit", {"D_F": 50, "D_a": 40, "L": 5, "U_max": 0.01, "shaft": st, "hub": st})


def test_rotating_disc_textbook():
    """Solid disc: centre sigma_r = sigma_t = (3 + nu)/8 rho w^2 r_o^2; small bore: sigma_t(r_i) -> (3 + nu)/4 rho w^2 r_o^2
    (twice the solid centre); bore: sigma_r,max = (3 + nu)/8 rho w^2 (r_o - r_i)^2 at sqrt(r_i r_o) (Timoshenko & Goodier)."""
    rho, om = 7.85e-9, 1000.0
    w = rho * om ** 2
    s = calc("rotating_disc", r_o=200, E=E, rho=rho, omega=om)["results"]
    assert s["sigma_r"][0] == pytest.approx((3 + NU) / 8 * w * 200 ** 2, rel=1e-12)
    small = calc("rotating_disc", r_o=200, r_i=0.01, E=E, rho=rho, omega=om)["results"]
    assert small["sigma_theta_max"] == pytest.approx((3 + NU) / 4 * w * 200 ** 2, rel=1e-6)
    b = calc("rotating_disc", r_o=200, r_i=50, E=E, rho=rho, omega=om)["results"]
    assert b["sigma_r_max"] == pytest.approx((3 + NU) / 8 * w * 150 ** 2, rel=1e-12) and b["r_sigma_r_max"] == pytest.approx(100.0)
    ring = calc("rotating_disc", r_o=200, r_i=199.9, E=E, rho=rho, omega=om)["results"]
    assert ring["sigma_theta_max"] == pytest.approx(w * 200 ** 2, rel=1e-3)                  # thin ring: rho w^2 r^2


def _ring_sector(r_i, r_o, h, n=(4, 6, 1)):
    """Quarter of a thick ring: the structured box mesh mapped to (r, theta, z); faces 1 inner, 2 outer, 3 theta = 0
    (plane y = 0), 4 theta = 90 deg (plane x = 0), 5 z = 0, 6 z = h."""
    from feab.mesh import Mesh
    from tests.helpers import box_mesh
    m = box_mesh((1.0, 1.0, h), n)
    x = m.nodes
    r, th = r_i + (r_o - r_i) * x[:, 0], 0.5 * math.pi * x[:, 1]
    nodes = np.stack([r * np.cos(th), r * np.sin(th), x[:, 2]], axis=1)
    out = Mesh(nodes, m.tets, m.tet_part, m.part_names, m.tris, m.tri_face, m.tri_parts, key=f"ring{r_i}-{r_o}-{n}")
    out.check()
    return out


def test_fe_thick_cylinder_matches_lame():
    """Open-ended cylinder r_i = 50, r_o = 100 under p_i = 100: FEAB static (tet10, 4 x 6 elements) against Lame."""
    from feab.analyses import static
    from feab.discrete import build
    from feab.model import Analysis, LoadCase, Project, Selection, load_feature
    m = _ring_sector(50.0, 100.0, 10.0)
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r}]}' % (E, NU))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    sup = [{"kind": "displacement", "selection": "F3", "uy": 0}, {"kind": "displacement", "selection": "F4", "ux": 0},
           {"kind": "displacement", "selection": "F5", "uz": 0}]
    p.analyses = [Analysis(name="S", supports=[load_feature(s) for s in sup],
                           cases=[LoadCase("P", [load_feature({"kind": "pressure", "selection": "F1", "value": 100.0})])])]
    res = static.solve(build(p, m, p.analyses[0]))
    lame = calc("pressure_cylinder", r_i=50, r_o=100, E=E, p_i=100, ends="open")["results"]
    x = m.nodes
    r = np.hypot(x[:, 0], x[:, 1])
    U = res.U[:, :, 0]
    ur = (U[:, 0] * x[:, 0] + U[:, 1] * x[:, 1]) / r
    inner, outer = np.isclose(r, 50.0), np.isclose(r, 100.0)
    assert ur[inner].mean() == pytest.approx(lame["u_r_inner"], rel=2e-3)
    assert ur[outer].mean() == pytest.approx(lame["u_r_outer"], rel=2e-3)
    S = res.S[:, :, 0]
    c, s = x[:, 0] / r, x[:, 1] / r
    st = S[:, 0] * s ** 2 + S[:, 1] * c ** 2 - 2 * S[:, 3] * s * c                        # sigma_theta from xx yy xy
    assert st[inner].mean() == pytest.approx(lame["sigma_theta_inner"], rel=2e-2)
    assert st[outer].mean() == pytest.approx(lame["sigma_theta_outer"], rel=2e-2)
