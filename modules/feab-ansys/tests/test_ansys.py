"""The Ansys module without Ansys: the APDL input is read back by a small reader (nodes, elements, materials, sections, node
axes, loads) and the shell model is solved again from the file, so the file must hold the whole model; the result files are
made up from the own results in the format of the input. Ansys itself does not run here."""
import dataclasses as dc

import numpy as np
import pytest

from feab.analyses import _mixed, heat, shell_modal, shell_static, static
from feab.discrete import build
from feab.kernel.solver import Factorization
from feab.model import Analysis, LoadCase, Material, Project, Selection, load, load_feature
from feab.model.project import Ply, ShellLayup
from feab_ansys import apdl
from feab_ansys import comparison as C
from tests.helpers import box_mesh
from tests.test_shell_heat import plates

LABELS = {3: ("FX", "FY", "FZ"), 6: ("FX", "FY", "FZ", "MX", "MY", "MZ")}
DOFS = ("UX", "UY", "UZ", "ROTX", "ROTY", "ROTZ")


def plane(name, p, n):
    return load(Selection, {"name": name, "plane": {"point": list(p), "normal": list(n), "tol": 1e-6}}, "sel")


def project(type_, supports, loads):
    p = Project(materials=[Material("Steel", 210000.0, 0.3, 7.85e-9, 12e-6, k=50.0, cp=460.0)])
    p.selections = [plane("x0", [0, 0, 0], [1, 0, 0]), plane("x1", [20, 0, 0], [1, 0, 0]), plane("z1", [0, 0, 4], [0, 0, 1]),
                    Selection(name="F1", faces=[1])]
    p.shell_thickness = {"P1": 2.0}
    cases = [LoadCase(name=f"C{i + 1}", loads=[load_feature(x) for x in ls]) for i, ls in enumerate(loads)]
    p.analyses = [Analysis(name="A", type=type_, supports=[load_feature(s) for s in supports], cases=cases)]
    return p


def discrete(p, mesh, mod):
    return getattr(mod, "build", build)(p, mesh, p.analyses[0], mod.PHYSICS, None, dict(mod.SETTINGS))


def read(path):
    """The model of an input: nodes, elements (type, material, section, nodes, element axes), the loads of every SOLVE."""
    d = {"cards": path.read_text(encoding="ascii").splitlines(), "N": {}, "E": {}, "NMODIF": {}, "D": {}, "MP": {}, "SEC": {}, "SFE": {},
         "LOCAL": {}, "solve": []}
    now, last, sec, loads = {}, 0, {}, ({}, {}, {})
    for line in d["cards"]:
        c = line.split(",")
        num = [float(x) if x else 0.0 for x in c[1:]] if c[0] in ("N", "NMODIF", "LOCAL", "SECDATA") else []
        if c[0] == "N":
            d["N"][int(c[1])] = num[1:4]
        elif c[0] in ("TYPE", "MAT", "SECNUM", "ESYS"):
            now[c[0]] = int(c[1])
        elif c[0] == "EN":
            last = int(c[1])
            d["E"][last] = (now["TYPE"], now["MAT"], now.get("SECNUM"), [int(x) for x in c[2:]], now.get("ESYS", 0))
        elif c[0] == "EMORE":
            d["E"][last][3].extend(int(x) for x in c[1:])
        elif c[0] == "NMODIF":
            d["NMODIF"][int(c[1])] = num[4:7]
        elif c[0] == "LOCAL":
            d["LOCAL"][int(c[1])] = num[5:8]
        elif c[0] == "D":
            d["D"][int(c[1]), c[2]] = float(c[3])
        elif c[0] == "MP":
            d["MP"][c[1], int(c[2])] = float(c[3])
        elif c[0] == "SECTYPE":
            sec = d["SEC"][int(c[1])] = {"layers": []}
        elif c[0] == "SECDATA":
            sec["layers"].append((num[0], int(num[1]), num[2]))
        elif c[0] == "SECOFFSET":
            sec["offset"] = c[1]
        elif c[0] == "SFE":
            d["SFE"][int(c[1]), int(c[4])] = float(c[5])
        elif c[0] == "FDELE":
            loads = ({}, {}, {})
        elif c[0] == "F":
            loads[0][int(c[1]), c[2]] = float(c[3])
        elif c[0] == "BF":
            loads[1][int(c[1])] = float(c[3])
        elif c[0] == "BFE":
            loads[2][int(c[1]), int(c[3])] = [float(x) for x in c[4:]]
        elif c[0] == "SOLVE":
            d["solve"].append(loads)
    return d


def rotation(a):
    """Rz Rx Ry of the angles of LOCAL / NMODIF."""
    c, s = np.cos(np.radians(a)), np.sin(np.radians(a))
    Rz = np.array([[c[0], -s[0], 0], [s[0], c[0], 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, c[1], -s[1]], [0, s[1], c[1]]])
    Ry = np.array([[c[2], 0, s[2]], [0, 1, 0], [-s[2], 0, c[2]]])
    return Rz @ Rx @ Ry


def nodal(cards, n, labels):
    out = np.zeros((n, len(labels)))
    for (i, lab), v in cards.items():
        out[i - 1, labels.index(lab)] = v
    return out


def test_angles_of_any_axes():
    rng = np.random.default_rng(1)
    axes = [np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], float), np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]], float)]
    for _ in range(50):
        Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        axes.append(Q * np.sign(np.linalg.det(Q)))
    for Q in axes:
        assert np.allclose(rotation(apdl.angles(Q)), Q, atol=1e-7)


def test_solid_statics_holds_the_whole_model(tmp_path):
    p = project("static", [{"kind": "fixed", "selection": "x0"}, {"kind": "displacement", "selection": "x1", "uz": 0.1}],
                [[{"kind": "pressure", "selection": "z1", "value": 2.0}, {"kind": "acceleration", "a": [0, 0, -9810]}],
                 [{"kind": "uniform_temperature", "T": 80.0}]])
    dm = discrete(p, box_mesh((20.0, 6.0, 4.0), (4, 2, 1)), static)
    info = apdl.write_static(dm, tmp_path / "a.inp", "Ü, title\n/EXIT")
    d, n = read(tmp_path / "a.inp"), len(dm.nodes)
    assert "/EXIT" not in d["cards"]
    assert np.allclose([d["N"][i + 1] for i in range(n)], dm.nodes, rtol=1e-13) and len(d["E"]) == len(dm.tets) == info["elements"]
    assert np.array_equal(np.array([d["E"][e + 1][3] for e in range(len(dm.tets))]) - 1, dm.tets)
    assert d["MP"]["EX", 1] == pytest.approx(210000.0) and d["MP"]["PRXY", 1] == pytest.approx(0.3) and d["MP"]["ALPX", 1] == 12e-6
    held = np.zeros((n, 3), bool)
    for (i, lab), v in d["D"].items():
        held[i - 1, DOFS.index(lab)] = True
        assert v == pytest.approx(dm.g[3 * (i - 1) + DOFS.index(lab)])
    assert np.array_equal(held.ravel(), dm.fixed) and len(d["solve"]) == 2 and "TREF,0" in d["cards"]
    for k, (F, BF, _) in enumerate(d["solve"]):
        assert np.allclose(nodal(F, n, LABELS[3]).ravel(), np.where(dm.fixed, 0, dm.F[:, k]), atol=1e-11 * np.abs(dm.F).max())
        assert np.allclose([BF[i + 1] for i in range(n)], dm.arrays["dT"][:, k])


def shell_model(offset=0.5, layup=False):
    c, s = np.cos(np.radians(30.0)), np.sin(np.radians(30.0))
    R = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])                     # a panel turned in its plane: rollers in local axes
    mesh = plates((20.0, 10.0, 4, 2, (0, 0, 0)))
    mesh.nodes[:] = mesh.nodes @ R.T
    p = project("shell_static", [{"kind": "shell_support", "selection": "side", "type": "fixed"},
                                 {"kind": "shell_support", "selection": "root", "type": "roller", "direction": R[:, 0].tolist()}],
                [[{"kind": "shell_pressure", "selection": "F1", "value": 0.01}, {"kind": "uniform_temperature", "T": 70.0}],
                 [{"kind": "shell_force", "selection": "tip", "F": [3.0, -2.0, 1.0]}]])
    p.selections += [plane("root", [0, 0, 0], R[:, 0]), plane("side", [0, 0, 0], R[:, 1]), plane("tip", 20.0 * R[:, 0], R[:, 0])]
    p.shell_offset = {"P1": offset}
    if layup:
        p.materials.append(Material("Ply", 130000.0, 0.3, 1.6e-9, 1e-6, model="orthotropic", E2=9000.0, E3=9000.0, nu13=0.3, nu23=0.4,
                                    G12=5000.0, G13=5000.0, G23=3200.0))
        p.default_material = "Steel"
        p.shell_layups = {"P1": ShellLayup([Ply("Ply", 0.5, 0.0), Ply("Ply", 0.5, 90.0), Ply("Steel", 1.0, 0.0)], tuple(R[:, 0]))}
    return p, mesh


@pytest.mark.parametrize("layup", [False, True])
def test_shell_statics_read_back_and_solved_again(tmp_path, layup):
    """The connectivity, sections, node axes, supports, forces with the offset moments and temperatures of the file, put on
    the own stiffness, give the own displacements."""
    p, mesh = shell_model(layup=layup)
    dm = discrete(p, mesh, shell_static)
    own = shell_static.solve(dm)
    apdl.write_static(dm, tmp_path / "a.inp")
    d, n = read(tmp_path / "a.inp"), len(dm.nodes)
    conn = np.array([d["E"][e][3] for e in sorted(d["E"])]) - 1
    assert (conn[:, 2] == conn[:, 3]).all() and (conn[:, 2] == conn[:, 6]).all()
    tris = conn[:, [0, 1, 2, 4, 5, 7]]
    assert np.array_equal(tris, dm.arrays["shell_tris"]) and d["SEC"][1]["offset"] == "TOP"
    layers = d["SEC"][1]["layers"]
    if layup:
        assert [x[0] for x in layers] == [0.5, 0.5, 1.0] and [x[2] for x in layers] == [0.0, 90.0, 0.0]
        axes = rotation(d["LOCAL"][d["E"][1][4]])
        assert np.allclose(axes[:, 0], p.shell_layups["P1"].reference) and np.allclose(axes[:, 2], [0, 0, 1])
        assert d["MP"]["EY", layers[0][1]] == 9000.0 and d["MP"]["ALPX", layers[0][1]] == 1e-6
    else:
        assert layers == [(2.0, 1, 0.0)] and d["MP"]["DENS", 1] == pytest.approx(7.85e-9)
    T = np.tile(np.eye(3), (n, 1, 1))
    for i, a in d["NMODIF"].items():
        T[i - 1] = rotation(a)
    assert np.allclose(T, dm.arrays["shell_frames"], atol=1e-12) and d["NMODIF"]
    s, Q = _mixed.system(dm), _mixed._frames(dm)
    K = (Q.T @ s["K"] @ Q).tocsr()
    free = np.ones(6 * n, bool)
    free[[6 * (i - 1) + DOFS.index(lab) for i, lab in d["D"]]] = False
    U = _mixed._upper(K[free][:, free])
    fac = Factorization(int(free.sum()), U.indptr, U.indices, U.data)
    corner = np.unique(tris[:, :3])
    for k, (F, _, BFE) in enumerate(d["solve"]):
        dT = np.zeros(n)
        for (e, _), v in BFE.items():
            dT[tris[e - 1, :3]] = v[:3]
        assert np.allclose(dT[corner], dm.arrays["dT"][corner, k]) and max(at for _, at in BFE) == 1 + 4 * len(layers)
        f = nodal(F, n, LABELS[6]).ravel() + (Q.T @ _mixed._thermal_loads(dm, s))[:, k]
        x, _ = fac.solve(np.ascontiguousarray(f[free][:, None]))
        u = np.zeros((6 * n, 1))
        u[free] = x
        assert np.allclose((Q @ u).reshape(n, 6)[:, :3], own.U[:, :, k], atol=1e-8 * np.abs(own.U).max())


def write_files(folder, dm, kind, count, **fields):
    """Result files as the input makes Ansys write them; fields: name -> list over the cases of (n, c)."""
    folder.mkdir(exist_ok=True)
    (folder / "feab_run.txt").write_text("".join(f"{x:13d}." for x in (apdl.model_id(dm, kind), len(dm.nodes), count)) + "\n")
    for key, cases in fields.items():
        for k, a in enumerate(cases, 1):
            (folder / apdl.FILES[key].format(k=k)).write_text("".join("".join(f"{x:23.13E}" for x in v) + "\n" for v in a))


def corners_only(dm, S):
    """Ansys has no stress at mid-side nodes."""
    out = np.zeros_like(S)
    at = C.stress_nodes(dm)
    out[at] = S[at]
    return out


@pytest.mark.parametrize("change", [1.0, 1.2])
def test_static_comparison(tmp_path, change):
    p = project("static", [{"kind": "fixed", "selection": "x0"}], [[{"kind": "force", "selection": "x1", "F": [0, 0, -100.0]},
                                                                    {"kind": "acceleration", "a": [0, 0, -9.81e6]}]])
    dm = discrete(p, box_mesh((20.0, 6.0, 4.0), (6, 2, 2)), static)
    own = static.solve(dm)
    F, held = dm.F[:, 0].reshape(-1, 3), np.unique(np.nonzero(dm.fixed)[0] // 3)
    RF = np.zeros_like(F)                                    # Ansys: the balance of the loads on the free nodes alone
    RF[held[0]] = -np.delete(F, held, axis=0).sum(axis=0)
    assert np.abs(F[held]).sum() > 0.01 * np.abs(F).sum()
    write_files(tmp_path / "r", dm, "static", 1, u=[change * own.U[:, :, 0]], s=[corners_only(dm, own.S[:, :, 0])], rf=[RF])
    out = C.compare_static(own, dm, tmp_path / "r")
    assert out["agrees"] is (change == 1.0) and out["worst"]["reactions"] < 1e-6 and out["worst"]["von_mises"] < 1e-10
    assert out["worst"]["U"] == pytest.approx(change - 1.0, abs=1e-10)


def test_shell_comparison(tmp_path):
    """The larger stress of the two surfaces, the reactions of a support in local axes; missing and foreign results."""
    p, mesh = shell_model()
    dm = discrete(p, mesh, shell_static)
    own = shell_static.solve(dm)
    n, nc, T, rf = len(dm.nodes), 2, dm.arrays["shell_frames"], []
    held, F = dm.fixed.reshape(n, 6)[:, :3], apdl.nodal_loads(dm)
    for k, name in enumerate(dm.case_names):
        R, seen = np.zeros((n, 3)), set()
        for lab, dofs in dm.support_dofs.items():
            mine = [i for i in np.unique(dofs // 6) if i not in seen]
            seen.update(mine)
            R[mine[-1]] = T[mine[-1]].T @ np.asarray(own.reactions[name][lab][:3])
        assert np.abs(R[~held]).max() < 1e-9 * np.abs(R).max()           # a roller: only along its direction
        rf.append(np.where(held, R + F[:, :3, k], 0.0))
    write_files(tmp_path / "r", dm, "static", nc, u=[own.U[:, :, k] for k in range(nc)], rf=rf,
                s=[corners_only(dm, own.S_top[:, :, k]) for k in range(nc)], sb=[corners_only(dm, own.S_bot[:, :, k]) for k in range(nc)])
    out = C.compare_static(own, dm, tmp_path / "r")
    assert out["agrees"] and max(out["worst"].values()) < 1e-6, out["worst"]
    (tmp_path / "r" / "feab_sb_1.txt").unlink()
    with pytest.raises(C.ResultError, match="feab_sb_1.txt"):
        C.compare_static(own, dm, tmp_path / "r")
    dm.F[0] += 1.0
    with pytest.raises(C.ResultError, match="another model"):
        C.compare_static(own, dm, tmp_path / "r")


def test_mixed_model(tmp_path):
    """A skin on a block with plate and solid elements of one node set: the element numbers of both, the temperatures of the
    shell elements (numbered first) and of the solid nodes; the shared nodes are not in the stress comparison."""
    box = box_mesh((20.0, 6.0, 4.0), (3, 1, 1))
    top = box.tris[box.tri_face == 6]
    mesh = dc.replace(box, tris=np.vstack([box.tris, top]), tri_face=np.concatenate([box.tri_face, np.full(len(top), 7)]),
                      tri_parts=np.vstack([box.tri_parts, np.tile([1, -1], (len(top), 1))]).astype(np.int32),
                      part_names=["Box", "Skin"], key="skin")
    p = project("shell_static", [{"kind": "shell_support", "selection": "x0", "type": "fixed"}], [[{"kind": "uniform_temperature", "T": 70.0}]])
    p.shell_thickness = {"Skin": 1.0}
    dm = discrete(p, mesh, shell_static)
    info = apdl.write_static(dm, tmp_path / "a.inp")
    d, ns, nt = read(tmp_path / "a.inp"), len(top), len(dm.tets)
    assert [d["E"][e][0] for e in range(1, info["elements"] + 1)] == [apdl.SHELL] * ns + [apdl.SOLID] * nt
    assert np.array_equal(np.array([d["E"][ns + 1 + e][3] for e in range(nt)]) - 1, dm.tets)
    _, BF, BFE = d["solve"][0]
    assert {e for e, _ in BFE} == set(range(1, ns + 1)) and {i - 1 for i in BF} == set(np.unique(dm.tets))
    at = C.stress_nodes(dm)
    assert len(at) and not np.isin(at, dm.arrays["shell_tris"]).any()


def test_modal_input_and_comparison(tmp_path):
    p, mesh = shell_model()
    p.analyses[0].type, p.analyses[0].cases = "shell_modal", []
    dm = discrete(p, mesh, shell_modal)
    own = shell_modal.solve(dm)
    m = len(own.frequencies)
    apdl.write_modal(dm, tmp_path / "m.inp", m)
    text = (tmp_path / "m.inp").read_text()
    assert f"MODOPT,LANB,{m}" in text and text.count("*GET,FBF(") == m and "\nF," not in text
    write_files(tmp_path / "r", dm, "modal", m, u=[-3.0 * own.shapes[:, :, k] for k in range(m)])
    (tmp_path / "r" / "feab_freq.txt").write_text("".join(f"{1.01 * f:23.13E}\n" for f in own.frequencies))
    out = C.compare_modal(own, dm, tmp_path / "r")
    assert out["agrees"], out
    assert not C.compare_modal(own, dm, tmp_path / "r", {"frequency": 0.005})["agrees"]
    with pytest.raises(C.ResultError, match="unknown tolerance"):
        C.compare_modal(own, dm, tmp_path / "r", {"freq": 1.0})


def test_heat_input_and_comparison(tmp_path):
    """A shell with a film, radiation and a heat flux: SHELL132 and SURF152 with their values; no film part in HEAT."""
    p = project("heat", [{"kind": "convection", "selection": "F1", "h": 10.0, "ambient": 40.0},
                         {"kind": "radiation", "selection": "F1", "emissivity": 0.8, "ambient": -270.0}],
                [[{"kind": "heat_flux", "selection": "F1", "q": 1000.0}]])
    dm = discrete(p, plates((20.0, 10.0, 4, 2, (0, 0, 0))), heat)
    info = apdl.write_heat(dm, tmp_path / "h.inp")
    d, m, n = read(tmp_path / "h.inp"), len(dm.arrays["hshell_tris"]), len(dm.nodes)
    types = [e[0] for e in d["E"].values()]
    assert [types.count(t) for t in (2, 3, 4)] == [m, m, m] and info["radiating_faces"] == m == info["films"]
    assert d["SEC"][1]["layers"] == [(2.0, 1, 0.0)] and d["MP"]["KXX", 1] == pytest.approx(50.0)       # mW/(mm K)
    film = {w: {v for (_, at), v in d["SFE"].items() if at == w} for w in (1, 2)}
    assert film == {1: {0.01}, 2: {40.0}}                                                              # mW/(mm^2 K)
    rad = [e for e in d["E"].values() if e[0] == 4]
    assert all(len(e[3]) == 9 and e[3][8] == n + 1 for e in rad) and d["D"] == {(n + 1, "TEMP"): -270.0}
    assert d["MP"]["EMIS", rad[0][1]] == 0.8 and "R,1,1,5.670374419e-11" in d["cards"] and "TOFFST,273.15" in d["cards"]
    assert sum(d["solve"][0][0].values()) == pytest.approx(200.0)                                      # 1 mW/mm^2 x 200 mm^2
    own = heat.solve(dm)
    write_files(tmp_path / "r", dm, "heat", 1, t=[own.T.reshape(n, 1) + 0.01])
    out = C.compare_heat(own, dm, tmp_path / "r")
    assert out["agrees"] and out["cases"]["C1"]["largest_difference_K"] == pytest.approx(0.01, rel=1e-6)


def test_refusals_and_number_format(tmp_path):
    p, mesh = shell_model(offset=0.3)
    with pytest.raises(apdl.ApdlError, match="offset"):
        apdl.write_static(discrete(p, mesh, shell_static), tmp_path / "a.inp")
    p = project("static", [{"kind": "fixed", "selection": "x0"}],
                [[{"kind": "remote_force", "selection": "x1", "point": [30, 3, 2], "F": [0, 0, 1.0], "behavior": "rigid"}]])
    with pytest.raises(apdl.ApdlError, match="constraint equations"):
        apdl.write_static(discrete(p, box_mesh((20.0, 6.0, 4.0), (2, 1, 1)), static), tmp_path / "a.inp")
    assert not (tmp_path / "a.inp").exists()
    (tmp_path / "x.txt").write_text("  1.5000000000000E+00 -2.5000000000000-101\n")
    assert C.read_table(tmp_path, "x.txt", 2).tolist() == [[1.5, -2.5e-101]]
    (tmp_path / "x.txt").write_text(" 1.0 ********\n")
    with pytest.raises(C.ResultError, match="2 numbers"):
        C.read_table(tmp_path, "x.txt", 2)


def test_session_commands(tmp_path):
    from feab.app import CommandError, Session
    s = Session(workdir=tmp_path, in_process=True)
    if "export_ansys" not in s.commands():
        pytest.skip("feab-ansys is not installed in this environment")
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 6, 4]])
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9)
    s.run("set_mesh", size=4.0)
    s.run("add_selection", name="x0", plane={"point": [0, 0, 0], "normal": [1, 0, 0]})
    s.run("add_analysis", name="M", type="modal", modes=3)
    s.run("add_support", analysis="M", kind="fixed", selection="x0")
    out = s.run("export_ansys", analysis="M", path=str(tmp_path / "ansys" / "m.inp"))
    assert out["modes"] == 3 and "ET,1,SOLID187" in (tmp_path / "ansys" / "m.inp").read_text().splitlines()
    with pytest.raises(CommandError, match="feab_run.txt"):
        s.run("compare_ansys", analysis="M", folder=str(tmp_path / "ansys"))
