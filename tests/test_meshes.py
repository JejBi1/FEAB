"""Named meshes, mesh-to-mesh field transfer, local refinement and the mesh convergence check.

Independent references: polynomial fields that tet10 reproduces exactly, the exact linear temperature of a bar heated on
two faces, the exact uniform stress of a bar in tension, and the exact first frequency of a block on sliding supports
(a longitudinal standing wave). The Gmsh tests run the mesher (small boxes, one thread)."""
import json

import numpy as np
import pytest

from feab.app.session import CommandError, Session
from feab.mesh.transfer import TransferError, locate, shape
from feab.model import Project
from feab.post.convergence import gci, observed_order
from tests.helpers import box_mesh

E, NU, RHO, K, ALPHA = 210000.0, 0.3, 7.85e-9, 50.0, 12e-6
L = (10.0, 8.0, 6.0)


def quad(X):
    x, y, z = X[:, 0], X[:, 1], X[:, 2]
    return np.stack([1.0 + 2 * x - 3 * y + 0.5 * z, 0.3 * x * x - 0.7 * x * y + 0.2 * y * z + z * z - 4 * x + 7], axis=1)


# ------------------------------------------------------------------------------------------------ interpolation

def test_linear_and_quadratic_fields_are_transferred_exactly():
    a, b = box_mesh(L, (2, 2, 2)), box_mesh(L, (3, 4, 5))
    for src, dst in ((a, b), (b, a)):
        tr = locate(src.nodes, src.tets, dst.nodes)
        got = tr.apply(quad(src.nodes))
        ref = quad(dst.nodes)
        assert np.abs(got - ref).max() <= 1e-12 * np.abs(ref).max()
        assert tr.info["outside_nodes"] == 0
        assert tr.apply(np.stack([quad(src.nodes)] * 2, axis=2)).shape == (len(dst.nodes), 2, 2)


def test_newton_inverse_map_on_a_curved_element():
    m = box_mesh((1.0, 1.0, 1.0), (1, 1, 1))
    X = m.nodes[m.tets[0]].copy()
    X[4:] += np.random.default_rng(1).normal(scale=0.03, size=(6, 3))        # curved mid-side nodes
    nodes, tets = X, np.arange(10)[None, :]
    rng = np.random.default_rng(2)
    b = rng.dirichlet(np.ones(4), size=200) * 0.98 + 0.005
    xi = b[:, 1:]
    pts = shape(xi) @ X
    tr = locate(nodes, tets, pts)
    assert np.abs(tr.N - shape(xi)).max() < 1e-12
    assert tr.info["outside_nodes"] == 0


def test_points_outside_are_projected_with_a_count_and_far_points_refused():
    m = box_mesh(L, (2, 2, 2))
    pts = np.array([[5.0, 4.0, 3.0], [10.0 + 1e-3, 4.0, 3.0], [-2e-3, 1.0, 1.0]])
    tr = locate(m.nodes, m.tets, pts)
    assert tr.info["outside_nodes"] == 2 and "warning" in tr.info
    assert tr.info["max_outside_distance_mm"] == pytest.approx(2e-3, rel=1e-6)
    v = tr.apply(quad(m.nodes))
    assert v[1] == pytest.approx(quad(np.array([[10.0, 4.0, 3.0]]))[0], rel=1e-12)
    with pytest.raises(TransferError, match="far outside"):
        locate(m.nodes, m.tets, np.array([[30.0, 4.0, 3.0]]))


def test_locator_restricted_to_a_part_and_without_projection():
    from feab.mesh.transfer import Locator
    m = box_mesh(L, (2, 2, 2))
    part = (m.nodes[m.tets[:, :4]].mean(axis=1)[:, 2] > 3.0)                 # the upper half of the box
    pts = np.array([[5.0, 4.0, 5.0], [5.0, 4.0, 1.0], [5.0, 4.0, 3.0 + 1e-9], [20.0, 4.0, 5.0]])
    tr = locate(m.nodes, m.tets, pts, part_mask=part, far=None)
    assert part[tr.elem].all()                                              # elements of the part only, original numbering
    assert list(tr.inside) == [True, False, True, False]                    # the point in the lower half: not in this part
    assert tr.distance[1] == pytest.approx(2.0, rel=1e-9) and tr.distance[3] == pytest.approx(10.0, rel=1e-9)
    got = np.einsum("kj,kjd->kd", tr.N, m.nodes[m.tets[tr.elem]])
    assert np.allclose(got[[0, 2]], pts[[0, 2]], atol=1e-8)
    with pytest.raises(TransferError, match="far outside"):
        locate(m.nodes, m.tets, pts, part_mask=part)
    tr = Locator(m.nodes, m.tets).locate(pts, project=False)
    assert list(tr.inside) == [True, True, True, False] and tr.elem[3] == -1


def test_interface_faces_of_two_parts_are_found_from_the_element_faces():
    from tests.test_fe_bolt import two_plates
    m = two_plates(n=(2, 2, 2))                                             # P1 above P2, interface z = 10 (not in m.tris)
    up, down = m.interface_faces(0, 1), m.interface_faces(1, 0)
    assert len(up) == len(down) == 2 * 2 * 2 and not len(m.interface_tri_ids(0, 1))
    assert np.allclose(m.nodes[up][:, :, 2], 10.0)
    assert sorted(map(tuple, np.sort(up[:, :3], axis=1))) == sorted(map(tuple, np.sort(down[:, :3], axis=1)))
    for tris, sign in ((up, -1.0), (down, 1.0)):                            # the normal points out of the first part
        x = m.nodes[tris[:, :3]]
        nz = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])[:, 2]
        assert (np.sign(nz) == sign).all() and nz.sum() / 2 == pytest.approx(sign * 40.0 * 40.0, rel=1e-12)


# ------------------------------------------------------------------------------------------------ project file

def test_a_project_without_named_meshes_is_saved_as_before_and_old_files_load():
    p = Project()
    d = json.loads(p.to_json())
    assert "meshes" not in d and "spheres" not in d["mesh"] and "face_sizes" not in d["mesh"]
    old = {"version": 2, "geometry": {"kind": "boxes", "path": "", "boxes": [[0, 0, 0, 1, 1, 1]]},
           "mesh": {"size": 2.0, "min_size": 0.0, "part_sizes": {}, "algorithm": 10},
           "analyses": [{"name": "S", "type": "static"}]}
    q = Project.from_json(json.dumps(old))
    assert q.analyses[0].mesh == "default" and q.mesh.size == 2.0 and q.meshes == {}
    assert "mesh" not in json.loads(q.to_json())["analyses"][0]
    q.meshes["fine"] = type(q.mesh)(size=1.0)
    q.analyses[0].mesh = "fine"
    r = Project.from_json(q.to_json())
    assert r.analyses[0].mesh == "fine" and r.meshes["fine"].size == 1.0
    bad = json.loads(q.to_json())
    bad["analyses"][0]["mesh"] = "nonsense"
    with pytest.raises(Exception, match="unknown mesh"):
        Project.from_json(json.dumps(bad))


# ------------------------------------------------------------------------------------------------ session

def _session(tmp_path, meshes: dict) -> Session:
    """Box 10 x 10 x 40, faces F1..F6; structured meshes injected by name instead of Gmsh."""
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 40]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO, k=K, alpha=ALPHA)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    for name, n in meshes.items():
        if name != "default":
            s.run("add_mesh", name=name, size=float(n[2]))
        m = box_mesh((10, 10, 40), n)
        m.key = s._mesh_key(name)
        s._meshes[name] = m
    return s


def _rollers(s, analysis):
    for sel, c in (("F1", "ux"), ("F3", "uy"), ("F5", "uz")):
        s.run("add_support", analysis=analysis, kind="displacement", selection=sel, **{c: 0})


def _heat_static(s, heat, static, mesh):
    s.run("add_analysis", name=heat, type="heat", mesh=mesh if heat.endswith("B") else "default")
    s.run("add_support", analysis=heat, kind="temperature", selection="F5", value=20)
    s.run("add_support", analysis=heat, kind="temperature", selection="F6", value=120)
    s.run("add_analysis", name=static, mesh=mesh)
    _rollers(s, static)
    s.run("add_support", analysis=static, kind="displacement", selection="F6", uz=0)
    s.run("add_load", analysis=static, case="Thermal", kind="temperature_field", source=heat)


def test_heat_to_static_on_two_meshes_equals_the_chain_on_one_mesh(tmp_path):
    s = _session(tmp_path, {"default": (2, 2, 4), "fine": (3, 3, 7)})
    _heat_static(s, "HeatA", "StaticA", "fine")            # heat on the coarse default mesh, static on the fine one
    _heat_static(s, "HeatB", "StaticB", "fine")            # the whole chain on the fine mesh
    s.run("solve", analysis="StaticA")
    s.run("solve", analysis="StaticB")
    ra, rb = s.results("StaticA"), s.results("StaticB")
    X = s._meshes["fine"].nodes
    assert np.allclose(s.results("HeatB").temperature(), 20 + 2.5 * X[:, 2], atol=1e-10)
    assert np.abs(ra.U - rb.U).max() <= 1e-9 * np.abs(rb.U).max()
    assert np.abs(ra.S - rb.S).max() <= 1e-8 * np.abs(rb.S).max()
    mt = ra.info["mesh_transfer"]["HeatA"]
    assert mt["source_mesh"] == "default" and mt["target_mesh"] == "fine" and mt["outside_nodes"] == 0
    assert "mesh_transfer" not in rb.info
    # changing the default mesh makes the analyses that use it (and their dependents) out of date, not the others
    s.run("set_mesh", size=4.0)
    assert s.run("state", analysis="HeatA") == "needs_update" and s.run("state", analysis="StaticA") == "needs_update"
    assert s.run("state", analysis="HeatB") == "up_to_date" and s.run("state", analysis="StaticB") == "up_to_date"


def test_mesh_commands(tmp_path):
    s = _session(tmp_path, {"default": (1, 1, 2)})
    s.run("add_mesh", name="fine", size=1.0, spheres=[{"center": [5, 5, 20], "radius": 2.0, "size": 0.5}])
    with pytest.raises(CommandError, match="used"):
        s.run("add_mesh", name="fine")
    s.run("add_analysis", name="S", mesh="fine")
    lm = s.run("list_meshes")
    assert lm["fine"]["analyses"] == ["S"] and lm["fine"]["state"] == "needs_update" and lm["default"]["state"] == "up_to_date"
    assert lm["fine"]["settings"]["spheres"][0]["size"] == 0.5
    with pytest.raises(CommandError, match="used by the analyses S"):
        s.run("remove_mesh", name="fine")
    with pytest.raises(CommandError, match="default mesh"):
        s.run("remove_mesh", name="default")
    s.run("set_analysis_mesh", analysis="S", mesh="default")
    assert s.run("remove_mesh", name="fine") == ["default"]
    with pytest.raises(CommandError, match="unknown mesh"):
        s.run("set_analysis_mesh", analysis="S", mesh="fine")
    g = s.run("project_graph")
    assert g["model"]["meshes"] == {"default": "up_to_date"} and g["analyses"][0]["mesh"] == "default"


def _tension(s, name, mesh):
    s.run("add_analysis", name=name, mesh=mesh)
    _rollers(s, name)
    s.run("add_load", analysis=name, case="Pull", kind="pressure", selection="F6", value=-50.0)


def test_prestress_from_another_mesh_equals_the_same_mesh(tmp_path):
    s = _session(tmp_path, {"default": (2, 2, 5), "fine": (2, 3, 8)})
    _tension(s, "StaticA", "default")
    _tension(s, "StaticB", "fine")
    for name, src in (("ModalA", "StaticA"), ("ModalB", "StaticB")):
        s.run("add_analysis", name=name, type="modal", mesh="fine", modes=4)
        s.run("link_analysis", analysis=name, role="base_state", source=src)
    s.run("add_analysis", name="Plain", type="modal", mesh="fine", modes=4)
    _rollers(s, "Plain")
    for n in ("ModalA", "ModalB", "Plain"):
        s.run("solve", analysis=n)
    fa, fb, f0 = (s.results(n).frequencies for n in ("ModalA", "ModalB", "Plain"))
    assert np.abs(fa - fb).max() <= 1e-9 * fb.max()
    assert np.abs(fb - f0).max() > 1e-6 * fb.max()          # the prestress changes the frequencies (the test is not empty)
    assert s.results("ModalA").info["mesh_transfer"]["StaticA"]["target_mesh"] == "fine"


def test_links_that_need_one_discrete_model_are_refused_across_meshes(tmp_path):
    s = _session(tmp_path, {"default": (1, 1, 3), "fine": (2, 2, 4)})
    s.run("add_analysis", name="Modal", type="modal", modes=3)
    _rollers(s, "Modal")
    s.run("add_analysis", name="H", type="harmonic", mesh="fine", f_min=10.0, f_max=100.0)
    s.run("link_analysis", analysis="H", role="basis", source="Modal")
    with pytest.raises(CommandError, match="eigenvectors"):
        s.run("solve", analysis="H")
    _tension(s, "Static", "default")
    s.run("add_analysis", name="Fat", type="fatigue", mesh="fine")
    s.run("link_analysis", analysis="Fat", role="source", source="Static")
    with pytest.raises(CommandError, match="mesh of its source"):
        s.run("solve", analysis="Fat")


# ------------------------------------------------------------------------------------------------ GCI arithmetic

def test_gci_of_an_exact_power_law():
    exact, c, p = 2.0, 0.3, 2.0
    h = [1.0, 1.5, 2.25]
    phi = [exact + c * x ** p for x in h]
    out = gci(h, phi, 2.0)
    assert out["p"] == pytest.approx(2.0, rel=1e-10) and out["extrapolated"] == pytest.approx(exact, rel=1e-12)
    assert out["asymptotic"] and out["safety_factor"] == 1.25
    lo, hi = out["band"]
    assert lo <= exact <= hi
    two = gci(h[:2], phi[:2], 2.0)
    assert two["p_assumed"] and two["safety_factor"] == 3.0 and two["extrapolated"] == pytest.approx(exact, rel=1e-12)
    assert observed_order((1.0, 1.5, 2.25), (3.0, 2.0, 1.5))["class"] == "monotone_divergence"
    sing = gci(h, [10.0 / x ** 0.3 for x in h], 2.0)
    assert sing["singular"] and any("singularity" in w for w in sing["warnings"])


# ------------------------------------------------------------------------------------------------ Gmsh: refinement, convergence

def _gmsh_session(tmp_path, box=(40.0, 20.0, 20.0), size=5.0) -> Session:
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *box]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO)
    for i, (ax, v) in enumerate([(0, 0), (0, box[0]), (1, 0), (1, box[1]), (2, 0), (2, box[2])], start=1):
        n = [0, 0, 0]
        n[ax] = 1
        pt = [0, 0, 0]
        pt[ax] = v
        s.run("add_selection", name=f"F{i}", plane={"point": pt, "normal": n, "tol": 1e-6})
    s.run("set_mesh", size=size)
    return s


def _edges(mesh):
    X = mesh.nodes[mesh.tets[:, :4]]
    cen = X.mean(axis=1)
    h = np.linalg.norm(X[:, :, None] - X[:, None, :], axis=-1).sum(axis=(1, 2)) / 12     # mean edge length
    return cen, h


def test_refinement_sphere_and_face_size_reduce_the_elements(tmp_path):
    s = _gmsh_session(tmp_path)
    base = s.run("mesh")
    s.run("add_mesh", name="ref", spheres=[{"center": [20, 10, 10], "radius": 4.0, "size": 1.0}],
          face_sizes=[{"selection": "F2", "size": 1.5}])
    ref = s.run("mesh", name="ref")
    assert ref["elements"] > 3 * base["elements"]
    assert ref["refinement"]["face_sizes"][0]["surfaces"] and ref["refinement"]["spheres"] == 1
    cen, h = _edges(s._meshes["ref"])
    inside = np.linalg.norm(cen - [20, 10, 10], axis=1) < 3.0
    at_face = cen[:, 0] > 39.0
    far = (np.linalg.norm(cen - [20, 10, 10], axis=1) > 20) & (cen[:, 0] < 25)
    # median of the mean edge length (measured: sphere 1.40, face 1.84, far 4.13, default mesh 5.28 mm)
    assert np.median(h[inside]) < 1.5 * 1.0 and np.median(h[at_face]) < 1.5 * 1.5 and np.median(h[far]) > 0.75 * 5.0
    cen0, h0 = _edges(s._meshes["default"])
    assert np.median(h0[np.linalg.norm(cen0 - [20, 10, 10], axis=1) < 3.0]) > 0.8 * 5.0 and np.median(h0) > 0.8 * 5.0
    again = s._mesh_for("ref").nodes
    s._meshes.pop("ref")
    assert np.array_equal(s._mesh_for("ref").nodes, again)          # one thread: the same mesh every time


def test_convergence_of_an_exact_frequency(tmp_path):
    Lx = 40.0
    s = _gmsh_session(tmp_path, box=(Lx, 10.0, 10.0), size=4.0)
    s.run("add_analysis", name="M", type="modal", modes=1)
    for sel, c in (("F1", "ux"), ("F2", "ux"), ("F3", "uy"), ("F4", "uy"), ("F5", "uz"), ("F6", "uz")):
        s.run("add_support", analysis="M", kind="displacement", selection=sel, **{c: 0})
    lam_2mu = E * (1 - NU) / ((1 + NU) * (1 - 2 * NU))
    exact = np.sqrt(lam_2mu / RHO) / (2 * Lx)                        # longitudinal standing wave, half a wave in x
    out = s.run("convergence", analysis="M", quantity="frequency", levels=3, ratio=1.5)
    print(json.dumps({k: v for k, v in out.items() if k != "levels"}, default=str), [r["value"] for r in out["levels"]], exact)
    assert out["convergence"] == "monotone_convergence"
    assert out["p"] == pytest.approx(4.0, abs=1.0)
    lo, hi = out["band"]
    assert lo <= exact <= hi
    assert abs(out["extrapolated"] - exact) < abs(out["levels"][-1]["value"] - exact)
    assert s.run("state", analysis="M") == "up_to_date" and s.project.mesh.size == 4.0


def test_convergence_flags_the_clamped_edge_and_hot_spot_refinement(tmp_path):
    s = _gmsh_session(tmp_path, box=(40.0, 10.0, 10.0), size=4.0)
    s.run("add_analysis", name="S")
    s.run("add_support", analysis="S", kind="fixed", selection="F1")
    s.run("add_load", analysis="S", case="Tip", kind="force", selection="F2", F=[0, 0, -1000.0])
    out = s.run("convergence", analysis="S", quantity="max_von_mises", levels=3, ratio=1.5)
    print(json.dumps({k: v for k, v in out.items() if k != "levels"}, default=str), [r["value"] for r in out["levels"]])
    assert out.get("singular") or not out["asymptotic"]
    assert any("support" in w for w in out["warnings"])
    s.run("solve", analysis="S")
    hs = s.run("refine_hot_spots", analysis="S", count=2)
    assert len(hs["added"]) == 2 and all(sp["center"][0] <= 4.0 for sp in hs["added"])   # the peaks lie at the clamp
    assert s.run("state", analysis="S") == "needs_update"
    n0 = len(s._meshes["default"].tets)
    assert s.run("mesh")["elements"] > 1.5 * n0


@pytest.mark.slow
def test_part_size_holds_for_every_volume_of_a_part_that_the_fragmentation_cuts(tmp_path):
    """Two overlapping boxes: the overlap cuts the first box into two volumes, named Part1 and Part1_2. The size of 'Part1'
    holds for both volumes, as if both were named (Gmsh child process, the mesh is the same every time)."""
    from feab.mesh import generate
    geo = {"kind": "boxes", "path": "", "boxes": [[0, 0, 0, 10, 10, 10], [5, 0, 0, 10, 10, 10]]}

    def counts(part_sizes: dict, name: str) -> dict:
        m = generate(geo, {"size": 6.0, "min_size": 0.0, "part_sizes": part_sizes, "algorithm": 10}, tmp_path, tmp_path / name)
        return {n: int((m.tet_part == i).sum()) for i, n in enumerate(m.part_names)}

    plain = counts({}, "plain")
    one = counts({"Part1": 1.5}, "one")
    both = counts({"Part1": 1.5, "Part1_2": 1.5}, "both")
    assert set(plain) == {"Part1", "Part1_2", "Part2"}
    assert one == both                                         # without the fix only the first volume was refined
    assert one["Part1_2"] > 2 * plain["Part1_2"]


def test_a_face_refinement_takes_a_sphere_rule(tmp_path):
    """The faces inside a sphere are found on the surface mesh, like those of a plane or a box."""
    s = _gmsh_session(tmp_path)
    s.run("add_selection", name="Ball", sphere={"center": [40, 10, 10], "radius": 15.0})                 # holds the end x = 40 only
    s.run("add_mesh", name="ref", face_sizes=[{"selection": "Ball", "size": 1.5}])
    ref = s.run("mesh", name="ref")
    assert len(ref["refinement"]["face_sizes"][0]["surfaces"]) == 1
    cen, h = _edges(s._meshes["ref"])
    assert h[cen[:, 0] > 39.0].mean() < 0.6 * h[cen[:, 0] < 10.0].mean()
