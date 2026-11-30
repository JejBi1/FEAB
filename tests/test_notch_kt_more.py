"""stress_concentration: U-groove in bending and torsion, plate with a hole in out-of-plane bending (Pilkey fits).

Reference values: the worked examples of a published implementation of the same Pilkey fits (EES, F-Chart Software,
stress concentration library: D = 240, t = 25, r = 75 gives 1.419 in bending and 1.224 in torsion) and FEAB FE runs (tet10,
mesh refined at the notch; the slow test repeats one of them)."""
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from feab.analytic import notch, registry
from feab.model.schema import SchemaError

ROOT = Path(__file__).resolve().parents[1]


def calc(**kw):
    return registry.calculate("stress_concentration", {"sensitivity": "none", **kw})


@pytest.mark.parametrize("load,kt", [("bending", 1.419), ("torsion", 1.224)])
def test_groove_against_published_implementation(load, kt):
    """D = 240, h = 25, r = 75 (h/r = 1/3, 2h/D = 0.208): EES worked examples of the Pilkey fits (3 digits)."""
    out = calc(geometry="groove", load=load, D=240, d=190, r=75)
    assert out["ok"] and out["results"]["Kt"] == pytest.approx(kt, abs=6e-4)


@pytest.mark.parametrize("load,kt_fe", [("bending", 1.9137), ("torsion", 1.4518)])
def test_groove_against_feab_fe(load, kt_fe):
    """D = 30, d = 24, r = 3 (h/r = 1, 2h/D = 0.2). FEAB FE (tet10, 203 k nodes, element 0.6 mm at the groove, pure moment
    or torque from a couple on the split end face): bending 1.914 (fit 1.921, +0.4 %), torsion 1.452 (fit 1.466, +1.0 %)."""
    out = calc(geometry="groove", load=load, D=30, d=24, r=3, M=1e5, T=1e5)
    r = out["results"]
    assert out["ok"] and r["Kt"] == pytest.approx(kt_fe, rel=0.02)
    nom = (32 if load == "bending" else 16) * 1e5 / (math.pi * 24 ** 3)
    assert r["sigma_nom"] == pytest.approx(nom) and r["sigma_peak"] == pytest.approx(r["Kt"] * nom)


@pytest.mark.parametrize("load", ["bending", "torsion"])
def test_groove_fits_fall_with_the_radius_and_join_at_the_range_limit(load):
    ks = [notch.kt_bar("groove", load, 30.0, 20.0, r)[0] for r in (0.2, 0.5, 1.0, 2.0, 4.0, 20.0)]
    assert all(a > b > 1.0 for a, b in zip(ks, ks[1:]))
    for D, d, r in ((30, 20, 2.5), (30, 24, 1.5), (100, 50, 12.5)):       # h/r = 2 and nearby, both sides of the limit
        out = calc(geometry="groove", load=load, D=D, d=d, r=r)
        assert out["ok"] and all(i["ok"] for i in out["self_check"])
    # torsion < bending < tension for the same groove (Peterson charts)
    kt = {lo: notch.kt_bar("groove", lo, 30.0, 24.0, 3.0)[0] for lo in ("tension", "bending", "torsion")}
    assert kt["torsion"] < kt["bending"] < kt["tension"]


@pytest.mark.parametrize("D,d,r,kt_fe,tol", [(30, 27, 3, 2.0896, 0.03), (30, 24, 3, 2.2398, 0.03), (30, 20, 2, 2.5945, 0.03),
                                             (30, 24, 1, 3.4248, 0.06)])
def test_groove_tension_against_feab_fe(D, d, r, kt_fe, tol):
    """Groove in tension, FEAB FE (tet10, element 0.1-0.3 mm at the groove root, uniform traction on the end face; a groove
    deeper than r has parallel flanks): h/r = 0.5, 1, 2.5, 3. The existing (Roark table 17.1) constants are 1.8-2.5 % low
    at h/r <= 2.5 and 5 % low at h/r = 3 (3.537 on a coarser mesh). The other published set of Pilkey constants (AmesWeb:
    C1 = 0.89 + 2.208 sqrt(h/r) - 0.094 h/r ...) is 5-12 % low at the same points, so the existing constants stay."""
    out = calc(geometry="groove", load="tension", D=D, d=d, r=r, F=1000.0)
    r_ = out["results"]
    assert out["ok"] and r_["Kt"] == pytest.approx(kt_fe, rel=tol) and r_["Kt"] < kt_fe
    assert r_["sigma_nom"] == pytest.approx(4000.0 / (math.pi * d * d))


def test_groove_outside_the_range_warns():
    out = calc(geometry="groove", load="torsion", D=30, d=29.9, r=3)        # h/r = 0.017 < 0.25
    assert out["ok"] and any("outside the range" in w for w in out["warnings"])


def test_plate_hole_bending_values_and_nominal_stress():
    """Infinite plate: 3 at d/t = 0 (Kirsch, surface in uniaxial tension); d/t = 1, d/H = 0.125 by hand; net-section
    nominal stress 6 M / ((H - d) t^2)."""
    assert notch.kt_inf_plate_bending(0.0) == pytest.approx(3.0, abs=1e-12)
    out = calc(geometry="plate_hole", load="bending", d=10, H=80, t=10, M=5000.0)
    r = out["results"]
    hand = (3 - 0.947 + 0.192) * (1 - 1.04 * 0.125 + 1.22 * 0.125 ** 2)
    assert out["ok"] and r["Kt"] == pytest.approx(hand, rel=1e-12) and r["d_over_t"] == 1.0
    assert r["sigma_nom"] == pytest.approx(6 * 5000 / (70 * 100)) and r["sigma_peak"] == pytest.approx(r["Kt"] * r["sigma_nom"])
    assert all(i["ok"] for i in out["self_check"])


@pytest.mark.parametrize("d,H,t,kt_fe,tol", [(18.75, 80, 5.25, 1.5258, 0.04), (20, 80, 5, 1.4992, 0.04), (10, 80, 10, 1.848, 0.10),
                                                (10, 200, 10, 1.9632, 0.10)])
def test_plate_hole_bending_against_feab_fe(d, H, t, kt_fe, tol):
    """FEAB FE (tet10, element 0.3-0.4 mm at the hole, pure moment from a couple on the split end face; the d/t = 1 case
    converged: 1.8484 / 1.8481 with 76 k / 191 k nodes). The fit is 2 % high at d/t = 3.6-4 and 8-9 % high at d/t = 1
    (plate theory against the 3D solid; the width factor agrees: FE ratio H = 80 / H = 200 is 0.941, the fit 0.935)."""
    out = calc(geometry="plate_hole", load="bending", d=d, H=H, t=t, M=1.0)
    assert out["ok"] and out["results"]["Kt"] == pytest.approx(kt_fe, rel=tol)
    assert out["results"]["Kt"] >= kt_fe                                   # the fit is on the safe side in these runs


def test_plate_hole_bending_range():
    out = calc(geometry="plate_hole", load="bending", d=40, H=100, t=4, M=1.0)   # d/t = 10, d/H = 0.4
    assert out["ok"]
    assert any("d/t" in w for w in out["warnings"]) and any("d/H" in w for w in out["warnings"])
    assert out["results"]["Kt"] == pytest.approx(notch.kt_inf_plate_bending(7.0) * (1 - 0.416 + 1.22 * 0.16), rel=1e-12)
    with pytest.raises(SchemaError):
        notch.kt_plate_hole_bending(60, 100, 5)                               # d/H > 0.5
    with pytest.raises(SchemaError):
        calc(geometry="plate_hole", load="torsion", d=10, H=80, t=10)
    with pytest.raises(SchemaError):
        calc(geometry="plate_hole", load="bending", d=10, H=80, M=1.0)       # no t


# ------------------------------------------------------------------------------------------------ FE cross-check (slow)
_MESHER = r'''
import json, sys
import numpy as np
import gmsh
from feab.mesh.worker import GMSH_TO_CCX, orient
D, d, r, L, h_far, h_notch, out = json.loads(sys.argv[1])
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setNumber("General.NumThreads", 1)
occ = gmsh.model.occ
R = D / 2
body, _ = occ.cut([(3, occ.addCylinder(0, 0, 0, 0, 0, L, R))], [(3, occ.addTorus(0, 0, L / 2, d / 2 + r, r))])
other = occ.copy(body)
h1, _ = occ.intersect(body, [(3, occ.addBox(-2 * R, 0, -1, 4 * R, 2 * R, L + 2))])
h2, _ = occ.intersect(other, [(3, occ.addBox(-2 * R, -2 * R, -1, 4 * R, 2 * R, L + 2))])
occ.fragment(h1, h2)
occ.synchronize()
faces, notch = {"start": [], "end_pos": [], "end_neg": []}, []
for _, s in gmsh.model.getEntities(2):
    c = occ.getCenterOfMass(2, s)
    if abs(c[2]) < 1e-6:
        faces["start"].append(s)
    elif abs(c[2] - L) < 1e-6:
        faces["end_pos" if c[1] > 0 else "end_neg"].append(s)
    if gmsh.model.getType(2, s) == "Torus":
        notch.append(s)
f = gmsh.model.mesh.field
f1 = f.add("Distance"); f.setNumbers(f1, "SurfacesList", notch); f.setNumber(f1, "Sampling", 60)
f2 = f.add("Threshold"); f.setNumber(f2, "InField", f1)
for k, v in (("SizeMin", h_notch), ("SizeMax", h_far), ("DistMin", 0.5 * h_notch), ("DistMax", 5.0)):
    f.setNumber(f2, k, v)
f.setAsBackgroundMesh(f2)
for k, v in (("MeshSizeExtendFromBoundary", 0), ("MeshSizeFromPoints", 0), ("MeshSizeFromCurvature", 0), ("ElementOrder", 2),
             ("SecondOrderLinear", 0), ("HighOrderOptimize", 0), ("Algorithm3D", 10)):
    gmsh.option.setNumber("Mesh." + k, v)
gmsh.model.mesh.generate(3)
tags, xyz, _ = gmsh.model.mesh.getNodes()
xyz = xyz.reshape(-1, 3)
tets, tp = [], []
vols = gmsh.model.getEntities(3)
for i, (_, v) in enumerate(vols):
    for ty, cc in zip(*gmsh.model.mesh.getElements(3, v)[::2]):
        tets.append(cc.reshape(-1, 10)); tp.append(np.full(len(tets[-1]), i, np.int32))
tets, tp = np.concatenate(tets)[:, GMSH_TO_CCX], np.concatenate(tp)
tris, tf = [], []
for _, s in gmsh.model.getEntities(2):
    for ty, cc in zip(*gmsh.model.mesh.getElements(2, s)[::2]):
        if ty == 9:
            tris.append(cc.reshape(-1, 6)); tf.append(np.full(len(tris[-1]), s, np.int32))
tris, tf = np.concatenate(tris), np.concatenate(tf)
used = np.unique(tets)
lut = np.full(int(tags.max()) + 1, -1, np.int64); lut[tags.astype(np.int64)] = np.arange(len(tags))
new = np.full(int(tags.max()) + 1, -1, np.int64); new[used] = np.arange(len(used))
coord, tets, tris = xyz[lut[used]], new[tets], new[tris]
tris, tri_parts = orient(coord, tets, tp, tris)
np.savez(out, nodes=coord, tets=tets.astype(np.int32), tet_part=tp, tris=tris.astype(np.int32), tri_face=tf, tri_parts=tri_parts,
         meta=np.array(json.dumps({"parts": [f"P{i}" for i in range(len(vols))]})))
print(json.dumps(faces))
gmsh.finalize()
'''


@pytest.mark.slow
def test_fe_groove_torsion_matches_the_fit(tmp_path):
    """Grooved bar D = 30, d = 24, r = 3 in torsion, FEAB static (tet10): K_t = tau_max / (16 T / (pi d^3)) at the groove
    within 3 % of the Pilkey fit (1.466). The torque is a couple of opposite shear forces on the two halves of the end face."""
    from feab.analyses import static
    from feab.discrete import build
    from feab.mesh import Mesh
    from feab.model import Analysis, LoadCase, Project, Selection, load_feature
    D, d, r, L = 30.0, 24.0, 3.0, 150.0
    out = tmp_path / "groove.npz"
    env = dict(os.environ, PYTHONPATH=str(ROOT) + os.pathsep + os.environ.get("PYTHONPATH", ""))
    run = subprocess.run([sys.executable, "-c", _MESHER, json.dumps([D, d, r, L, 3.0, 0.7, str(out)])], env=env,
                         capture_output=True, text=True, timeout=600)
    assert run.returncode == 0, run.stderr[-2000:]
    faces = json.loads(run.stdout.strip().splitlines()[-1])
    m = Mesh.load(out)
    p = Project.from_json('{"materials": [{"name": "Steel", "E": 210000.0, "nu": 0.3}]}')
    p.selections = [Selection(name=k, faces=v) for k, v in faces.items()]
    F = 1000.0
    p.analyses = [Analysis(name="S", supports=[load_feature({"kind": "fixed", "selection": "start"})],
                           cases=[LoadCase("T", [load_feature({"kind": "force", "selection": "end_pos", "F": [-F, 0, 0]}),
                                                 load_feature({"kind": "force", "selection": "end_neg", "F": [F, 0, 0]})])])]
    res = static.solve(build(p, m, p.analyses[0]))
    S = res.S[:, :, 0]
    T = np.zeros((len(S), 3, 3))
    for k, (i, j) in enumerate([(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]):
        T[:, i, j] = T[:, j, i] = S[:, k]
    ev = np.linalg.eigvalsh(T)
    near = np.abs(m.nodes[:, 2] - L / 2) < 3 * r
    tau = ((ev[:, 2] - ev[:, 0]) / 2)[near].max()
    torque = 2 * F * 4 * (D / 2) / (3 * math.pi)            # two half-discs, resultants at 4R / (3 pi) from the axis
    kt_fe = tau / (16 * torque / (math.pi * d ** 3))
    kt = notch.kt_bar("groove", "torsion", D, d, r)[0]
    assert kt_fe == pytest.approx(kt, rel=0.03)


def test_groove_tension_warns_about_the_unsafe_side():
    """Owner decision 29. 11. 2026: a groove in tension warns that the fit can be ~5 % below FE; no margin."""
    from feab.analytic import notch
    kt, _, w = notch.kt_bar("groove", "tension", 30.0, 24.0, 3.0)
    assert any("unsafe side" in s for s in w)
    assert kt == pytest.approx(2.183, abs=1e-3)
    _, _, wb = notch.kt_bar("groove", "bending", 30.0, 24.0, 3.0)
    assert not any("unsafe side" in s for s in wb)
