"""Temperatures in shell_static (own solver): hindered and free expansion of plates, an offset, the bimetal strip, a skin on
a solid and the temperatures of a heat analysis on the same shell mesh, against closed forms. Synthetic meshes, no Gmsh."""
import dataclasses as dc

import numpy as np
import pytest

from feab.analyses import _shell, heat, shell_static
from feab.discrete import DiscretizationError, build
from feab.model import Analysis, LoadCase, Material, Project, Selection, load, load_feature
from feab.model.project import Ply, ShellLayup
from tests.helpers import box_mesh
from tests.test_shell_heat import plates

E, NU, AL, T = 210000.0, 0.3, 12e-6, 2.0


def sel(name, **rule):
    return load(Selection, {"name": name, **rule}, "sel")


def ball(name, p):
    return sel(name, sphere={"center": list(p), "radius": 1e-3})


HOLD = [{"kind": "shell_displacement", "selection": "O", "ux": 0.0, "uy": 0.0, "uz": 0.0},       # statically determinate
        {"kind": "shell_displacement", "selection": "X", "uy": 0.0, "uz": 0.0},
        {"kind": "shell_displacement", "selection": "Y", "uz": 0.0}]


def project(supports, loads, a=20.0, b=10.0, **kw):
    p = Project(materials=[Material("Steel", E, NU, 7.85e-9, AL, k=50.0, cp=460.0)])
    p.selections = [ball("O", (0, 0, 0)), ball("X", (a, 0, 0)), ball("Y", (0, b, 0)), Selection(name="F1", faces=[1]),
                    *(sel(n, plane={"point": [x, y, 0], "normal": m, "tol": 1e-6}) for n, x, y, m in
                      (("x0", 0, 0, [1, 0, 0]), ("x1", a, 0, [1, 0, 0]), ("y0", 0, 0, [0, 1, 0]), ("y1", 0, b, [0, 1, 0])))]
    p.shell_thickness = {"P1": T, "Skin": T}
    p.analyses = [Analysis(name="A", type="shell_static", supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(name="C", loads=[load_feature(x) for x in loads])], settings=kw)]
    return p


def solve(p, mesh, inputs=None):
    dm = _shell.build(p, mesh, p.analyses[0], "shell", inputs, {**shell_static.SETTINGS, **p.analyses[0].settings})
    return shell_static.solve(dm)


def test_hindered_expansion():
    """All edges held in the plane: sigma = -E alpha dT / (1 - nu) everywhere, no displacement."""
    mesh = plates((20.0, 10.0, 4, 2, (0, 0, 0)))
    r = solve(project([{"kind": "shell_support", "selection": s, "type": "fixed"} for s in ("x0", "x1", "y0", "y1")],
                      [{"kind": "uniform_temperature", "T": 120.0}]), mesh)
    s = -E * AL * 100 / (1 - NU)
    for S in (r.S_top, r.S, r.S_bot):
        assert S[:, :2, 0] == pytest.approx(s, rel=1e-9) and np.abs(S[:, 2:, 0]).max() < 1e-6
    assert r.vm[:, 0] == pytest.approx(-s, rel=1e-9) and np.abs(r.U).max() < 1e-12
    assert r.reactions["C"]["x0"][0] == pytest.approx(-s * 10.0 * T, rel=1e-9)


@pytest.mark.parametrize("offset", [0.0, 0.5])
def test_free_expansion_has_no_stress(offset):
    """A plate held statically determinate: u = alpha dT x, no stress - for a uniform and a linear temperature, with the mesh
    on the mid-surface and on the top face."""
    mesh = plates((20.0, 10.0, 4, 2, (0, 0, 0)))
    p = project(HOLD, [{"kind": "uniform_temperature", "T": 120.0}])
    p.shell_offset = {"P1": offset}
    r = solve(p, mesh)
    assert np.allclose(r.U[:, 0, 0], AL * 100 * mesh.nodes[:, 0], atol=1e-10) and np.abs(r.U[:, 2]).max() < 1e-9
    assert max(np.abs(r.S_top).max(), np.abs(r.S_bot).max()) < 1e-5
    p.analyses[0].cases[0].loads = [load_feature({"kind": "temperature_expression", "expression": "20 + 5*x", "T_ref": 20.0})]
    r = solve(p, mesh)
    assert max(np.abs(r.S_top).max(), np.abs(r.S_bot).max()) < 1e-5     # linear T: compatible strains
    tip = np.isclose(mesh.nodes[:, 0], 20.0) & np.isclose(mesh.nodes[:, 1], 0.0)
    assert r.U[tip, 0, 0] == pytest.approx(AL * 5 * 20.0 ** 2 / 2, rel=1e-9)


def test_bimetal_strip_bends_as_timoshenko():
    """Two equal plies with alpha 10e-6 (bottom) and 20e-6 (top): curvature 1.5 d_alpha dT / h; ply stresses balance."""
    mesh = plates((40.0, 5.0, 10, 1, (0, 0, 0)))
    p = project(HOLD, [{"kind": "uniform_temperature", "T": 120.0}], a=40.0, b=5.0)
    p.materials += [Material("A", E, NU, 7.85e-9, 10e-6), Material("B", E, NU, 7.85e-9, 20e-6)]
    p.default_material = "Steel"
    p.shell_layups = {"P1": ShellLayup([Ply("A", 1.0), Ply("B", 1.0)])}
    r = solve(p, mesh)
    kappa = 1.5 * 10e-6 * 100 / 2.0
    x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
    w = kappa / 2 * (x * (40.0 - x) + y * (5.0 - y))                      # held at three corners; the hot side is outside
    w -= 0.0
    assert np.abs(r.U[:, 2, 0] - w).max() < 5e-3 * w.max()
    ply = r.info["laminate"]["cases"]["C"]["parts"]["P1"]["plies"]
    # face stresses E' (kappa z + e0 - alpha dT), E' = E / (1 - nu): 0.5 d_alpha dT E' at the interface, half of it outside
    assert ply[0]["max_abs_stress_MPa"][0] == pytest.approx(0.5 * 10e-6 * 100 * E / (1 - NU), rel=5e-3)


def test_skin_on_a_solid_and_a_heat_analysis():
    """A skin of the same material on a block expands with it without stress; the temperatures of a heat analysis of a shell
    act in shell_static on the same mesh."""
    box = box_mesh((20.0, 10.0, 5.0), (4, 2, 1))
    top = box.tris[box.tri_face == 5]
    mesh = dc.replace(box, tris=np.vstack([box.tris, top]), tri_face=np.concatenate([box.tri_face, np.full(len(top), 7)]),
                      tri_parts=np.vstack([box.tri_parts, np.tile([1, -1], (len(top), 1))]).astype(np.int32),
                      part_names=["Box", "Skin"], key="skin")
    p = project(HOLD, [{"kind": "uniform_temperature", "T": 120.0}])
    r = solve(p, mesh)
    assert np.allclose(r.U[:, 0, 0], AL * 100 * mesh.nodes[:, 0], atol=1e-9)
    assert max(np.abs(r.S_top).max(), np.abs(r.S_bot).max()) < 1e-4
    mesh = plates((20.0, 10.0, 4, 2, (0, 0, 0)))
    p = project(HOLD, [{"kind": "temperature_field", "source": "H", "T_ref": 0.0}])
    p.analyses.append(Analysis(name="H", type="heat", supports=[load_feature({"kind": "temperature", "selection": s, "value": v})
                                                                for s, v in (("x0", 0.0), ("x1", 80.0))], cases=[LoadCase(name="C")]))
    rh = heat.solve(build(p, mesh, p.analyses[1], "thermal"))
    r = solve(p, mesh, {"H": rh})
    assert np.abs(r.S_top).max() < 1e-5
    tip = np.isclose(mesh.nodes[:, 0], 20.0) & np.isclose(mesh.nodes[:, 1], 0.0)
    assert r.U[tip, 0, 0] == pytest.approx(AL * 80 / 2 * 20.0, rel=1e-9)


def test_refusals():
    mesh = plates((20.0, 10.0, 2, 2, (0, 0, 0)))
    hot = [{"kind": "uniform_temperature", "T": 120.0}]
    with pytest.raises(DiscretizationError, match="own solver"):
        solve(project(HOLD, hot, solver="calculix"), mesh)
    p = project(HOLD, hot)
    p.materials[0].alpha = 0.0
    with pytest.raises(DiscretizationError, match="thermal expansion"):
        solve(p, mesh)


def test_exports_refuse_the_temperatures(tmp_path):
    """No deck is written without the temperatures of the model."""
    from feab.backends.calculix import shell as ccs
    p = project(HOLD, [{"kind": "uniform_temperature", "T": 120.0}])
    dm = _shell.build(p, plates((20.0, 10.0, 4, 2, (0, 0, 0))), p.analyses[0], "shell", None, dict(shell_static.SETTINGS))
    with pytest.raises(ccs.DeckError, match="temperatures"):
        ccs.write_deck(dm, tmp_path / "a.inp", "static")
    nastran = pytest.importorskip("feab_nastran")
    with pytest.raises(nastran.BdfError, match="temperatures"):
        nastran.write_bdf(dm, tmp_path / "a.bdf", "static")
