"""Meshed crack: the Williams fields, the domain integral on a given field in mixed mode, and the command on an edge crack in
tension against Tada's solution (half model in plane strain) with its refusals."""
import math

import numpy as np
import pytest

from feab.app import Session
from feab.app.session import CommandError
from feab.kernel.elements import iso_C
from feab.mesh import Mesh
from feab.mesh.crack import open_crack
from feab_fracture import domain, williams
from tests.helpers import box_mesh

E, NU = 210000.0, 0.3
MU = E / (2 * (1 + NU))


def test_williams_gradient_is_the_derivative_and_the_faces_are_free():
    x = np.array([[0.3, 0.2, 0.0], [-0.4, 0.1, 1.0], [-0.2, -0.7, 2.0]])
    H, h = williams.gradient(x, MU, NU), 1e-6
    for i in range(3):
        d = np.eye(3)[i] * h
        num = (williams.displacement(x + d, MU, NU) - williams.displacement(x - d, MU, NU)) / (2 * h)
        assert H[..., i] == pytest.approx(num, abs=1e-5 * np.abs(H).max())
    lam = E * NU / ((1 + NU) * (1 - 2 * NU))
    for th, t in ((math.pi, 1.0), (-math.pi, -1.0)):                               # traction on both crack faces = 0
        H = williams.gradient(np.array([[-2.0, t * 1e-13, 0.0]]), MU, NU)[:, 0]
        S = MU * (H + np.swapaxes(H, 1, 2)) + lam * np.trace(H, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        assert np.abs(S[:, 1]).max() < 1e-9 * np.abs(S).max() + 1e-9, th
    # on the ligament K = 1 gives sigma_22 (I), sigma_12 (II), sigma_23 (III) = 1 / sqrt(2 pi r)
    H = williams.gradient(np.array([[2.0, 0.0, 0.0]]), MU, NU)[:, 0]
    S = MU * (H + np.swapaxes(H, 1, 2)) + lam * np.trace(H, axis1=1, axis2=2)[:, None, None] * np.eye(3)
    assert [S[0, 1, 1], S[1, 0, 1], S[2, 1, 2]] == pytest.approx([1 / math.sqrt(4 * math.pi)] * 3, rel=1e-12)


def slit_mesh(L, n, a):
    """A box with a closed crack in the plane y = L[1] / 2 from x = 0 to x = a: the nodes of the faces are doubled."""
    m = box_mesh(L, n)
    yc = L[1] / 2
    face = np.nonzero(np.isclose(m.nodes[:, 1], yc) & (m.nodes[:, 0] < a - 1e-9))[0]
    new = np.arange(len(m.nodes))
    new[face] = len(m.nodes) + np.arange(len(face))
    tets = m.tets.copy()
    up = m.nodes[tets[:, :4], 1].mean(axis=1) > yc
    tets[up] = new[tets[up]]
    return Mesh(np.concatenate([m.nodes, m.nodes[face]]), tets, m.tet_part, m.part_names, m.tris[:0], m.tri_face[:0], m.tri_parts[:0]), up


@pytest.mark.parametrize("K", [(100.0, 0.0, 0.0), (0.0, 80.0, 0.0), (0.0, 0.0, 60.0), (100.0, -40.0, 30.0)])
def test_mixed_mode_of_a_given_field(K):
    """The nodal values of K_I u_I + K_II u_II + K_III u_III on a mesh with a slit give these K back, and J is their energy
    release rate, on every contour. Only inside the thickness: the plane strain field loads the end faces, a real body is free."""
    m, up = slit_mesh((8.0, 8.0, 2.0), (16, 16, 4), 4.0)
    f = domain.find_front(m, [4, 4, 0], [4, 4, 2], [1, 0, 0])
    assert f.axes == pytest.approx(np.eye(3)) and f.size == pytest.approx(0.5)
    x = f.local(m.nodes)
    side = np.zeros(len(x))
    side[np.unique(m.tets[~up])] = -1.0
    side[np.unique(m.tets[up])] = np.where(side[np.unique(m.tets[up])] < 0, 0.0, 1.0)     # 0 = the ligament plane
    x[:, 1] += 1e-12 * side                                                               # the branch theta = +- pi of the faces
    U = np.einsum("m,mkj->kj", K, williams.displacement(x, MU, NU))
    v = domain.integrate(f, m, U, np.zeros(len(m.tets), int), iso_C(E, NU)[None], 3.0, np.linspace(0, 2, 5), 4)
    assert not v["half_model"]
    assert v["K"][:, 1:-1].reshape(-1, 3) == pytest.approx(np.tile(K, (12, 1)), abs=0.03 * np.linalg.norm(K))
    J = (K[0] ** 2 + K[1] ** 2) * (1 - NU ** 2) / E + K[2] ** 2 / (2 * MU)
    assert v["J"][:, 1:-1].ravel() == pytest.approx([J] * 12, rel=0.06)


W, A, B, SIG = 20.0, 10.0, 1.0, 100.0


@pytest.fixture(scope="module")
def edge_crack(tmp_path_factory):
    """Half of a plate with an edge crack a / W = 0.5 in tension, plane strain (u_z = 0): symmetry plane y = 0."""
    s = Session(workdir=tmp_path_factory.mktemp("edge"), in_process=True)
    L, n = (W, 30.0, B), (20, 30, 1)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *L]])
    s.run("add_material", name="Steel", E=E, nu=NU, alpha=1.2e-5)
    s.run("add_selection", name="ligament", faces=[3], box={"lo": [A - 0.01, -1, -1], "hi": [W + 1, 1, B + 1]})
    for name, f in (("top", 4), ("z0", 5), ("z1", 6), ("crack", 3)):
        s.run("add_selection", name=name, faces=[f], **({"box": {"lo": [-1, -1, -1], "hi": [A + 0.01, 1, B + 1]}} if f == 3 else {}))
    s.run("add_selection", name="back", edges=[], points=[2])                              # (W, 0, 0): holds u_x
    m = box_mesh(L, n)
    m.key = s._mesh_key("default")
    s._meshes["default"] = m
    s.run("add_analysis", name="S", type="static")
    s.run("add_support", analysis="S", kind="displacement", selection="ligament", uy=0.0)
    s.run("add_support", analysis="S", kind="displacement", selection="z0", uz=0.0)
    s.run("add_support", analysis="S", kind="displacement", selection="z1", uz=0.0)
    s.run("add_support", analysis="S", kind="displacement", selection="back", ux=0.0)
    s.run("add_load", analysis="S", case="pull", kind="force", selection="top", F=[0, SIG * W * B, 0])
    s.run("add_load", analysis="S", case="pressure", kind="pressure", selection="crack", value=SIG)
    s.run("add_load", analysis="S", case="hot", kind="uniform_temperature", T=120.0, T_ref=20.0)
    s.run("solve", analysis="S")
    yield s
    s.close()


FRONT = {"analysis": "S", "start": [A, 0, 0], "end": [A, 0, B], "direction": [1, 0, 0], "points": 2}


def test_edge_crack_in_tension_against_tada(edge_crack):
    """Tada: K_I = 2.83 sigma sqrt(pi a) for a / W = 0.5 and a long plate. Elements of a / 10 give it 2.4 to 3.2 %
    low (a / 20: 1.3 to 1.7 %, first order in the size at the singular front); K_J = K_I."""
    r = edge_crack.run("stress_intensity", case="pull", **FRONT)
    ref = 2.83 * SIG * math.sqrt(math.pi * A / 1000)
    assert r["half_model"] and r["warnings"] == [] and len(r["front"]) == 2
    for row in r["front"]:
        assert row["K_I"] == pytest.approx(ref, rel=0.035) and row["K_J"] == pytest.approx(row["K_I"], rel=0.01)
        assert row["K_II"] == row["K_III"] == 0.0 and row["J_spread"] < 0.02
    assert r["J_max_N_mm"] == pytest.approx(ref ** 2 * 1000 * (1 - NU ** 2) / E, rel=0.06)


def test_what_the_integral_does_not_contain_is_said(edge_crack):
    run = edge_crack.run
    assert any("load acts inside" in w for w in run("stress_intensity", case="pressure", **FRONT)["warnings"])
    with pytest.raises(CommandError, match="thermal"):
        run("stress_intensity", case="hot", **FRONT)
    for change, text in (({"start": [A + 0.3, 0, 0], "end": [A + 0.3, 0, B]}, "must be an edge of the geometry"),
                         ({"direction": [0, 0, 1]}, "along the front"), ({"points": 5}, "at most 2 points"),
                         ({"radius": 10.5}, "reaches another surface"), ({"radius": -1.0}, "radius must be"),
                         ({"points": 1}, "points must be"), ({"end": [A, 0, 0]}, "same point"), ({"case": "x"}, "no case")):
        with pytest.raises(CommandError, match=text):
            run("stress_intensity", **{"case": "pull", **FRONT, **change})


def test_the_command_is_found_through_the_entry_point():
    c = Session.commands()["stress_intensity"]
    assert c["results"] == ["static"] and c["params"]["points"]["default"] == 11


@pytest.fixture(scope="module")
def seam_plate(tmp_path_factory):
    """The whole plate of the edge crack with the crack as a seam of the mesh; K for each position of the mid-side nodes."""
    K = {}
    L, n = (W, 60.0, B), (10, 30, 1)
    for mid in (0.5, 0.25):
        s = Session(workdir=tmp_path_factory.mktemp("seam"), in_process=True)
        s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *L]])
        s.run("add_material", name="Steel", E=E, nu=NU)
        for name, f in (("bottom", 3), ("top", 4), ("z0", 5), ("z1", 6)):
            s.run("add_selection", name=name, faces=[f])
        s.run("add_selection", name="corner", edges=[], points=[2])
        s.run("add_selection", name="other", edges=[], points=[1])
        m = open_crack(box_mesh(L, n), {"start": [A, 30, 0], "end": [A, 30, B], "direction": [1, 0, 0], "length": A, "midside": mid})
        m.key = s._mesh_key("default")
        s._meshes["default"] = m
        s.run("add_analysis", name="S", type="static")
        s.run("add_support", analysis="S", kind="displacement", selection="corner", ux=0.0, uy=0.0)          # statically determinate
        s.run("add_support", analysis="S", kind="displacement", selection="other", uy=0.0)
        s.run("add_support", analysis="S", kind="displacement", selection="z0", uz=0.0)
        s.run("add_support", analysis="S", kind="displacement", selection="z1", uz=0.0)
        s.run("add_load", analysis="S", case="pull", kind="force", selection="top", F=[0, SIG * W * B, 0])
        s.run("add_load", analysis="S", case="pull", kind="force", selection="bottom", F=[0, -SIG * W * B, 0])
        s.run("solve", analysis="S")
        K[mid] = s.run("stress_intensity", analysis="S", case="pull", start=[A, 30, 0], end=[A, 30, B], direction=[1, 0, 0], points=2)
        s.close()
    return K


def test_seam_with_quarter_points_against_tada(seam_plate):
    ref = 2.83 * SIG * math.sqrt(math.pi * A / 1000)
    err = {mid: max(abs(row["K_I"] / ref - 1) for row in r["front"]) for mid, r in seam_plate.items()}
    print(err, seam_plate[0.25]["front"])
    assert not seam_plate[0.25]["half_model"] and abs(seam_plate[0.25]["front"][0]["K_II"]) < 0.01 * ref
    assert err[0.25] < 0.02 and err[0.25] < 0.5 * err[0.5]
