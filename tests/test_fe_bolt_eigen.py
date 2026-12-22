"""FE bolt in the eigen analyses: natural frequencies, linear buckling, prestressed modes and the model checks.

No Gmsh: the structured two-plate assembly of tests/test_fe_bolt.py and a two-part column. Dense references: the
reduced K, M, K_G of the analyses against T^T K T, T^T M T, T^T K_G T + N K_G,b built from the explicit dense T, and the
frequencies against scipy.linalg.eigh of the same reduced pencil.
"""
import dataclasses as dc

import numpy as np
import pytest
pytestmark = pytest.mark.slow
import scipy.linalg as la

from feab.analyses import buckling, model_check, modal, static
from feab.analyses._space import Space
from feab.analyses.buckling import BucklingError
from feab.analyses.modal import rigid_motions
from feab.discrete import DiscreteModel, DiscretizationError, build
from feab.kernel import mass as mk
from feab.kernel.constraints import Constraints, all_dof_pattern
from feab.kernel.geometric import geometric
from feab.mesh.worker import orient
from feab.model import Analysis, Box, LoadCase, Project, Selection, load_feature
from feab_plugins.bolt import STEEL_DENSITY, beam_mass_and_kg
from tests.helpers import box_mesh
from tests.test_fe_bolt import bolted_project, dense_K, dense_T, two_plates

E, NU, RHO = 210000.0, 0.3, 7.85e-9


def upper_to_dense(n, indptr, indices, data):
    A = np.zeros((n, n))
    for r in range(n):
        A[r, indices[indptr[r]:indptr[r + 1]]] = data[indptr[r]:indptr[r + 1]]
    return A + np.triu(A, 1).T


def mesh_matrix(m, data_fn):
    """Dense symmetric (3n, 3n) of an assembly on the pattern of all mesh DOFs."""
    free, ip, ix = all_dof_pattern(len(m.nodes), m.tets)
    return upper_to_dense(3 * len(m.nodes), ip, ix, data_fn(free, ip, ix))


def dense_reduced(dm, blocks_K, blocks_M, Kmesh, Mmesh):
    """T^T K T and T^T M T of the explicit dense elimination (beam blocks on the extra DOFs)."""
    con = Constraints.from_arrays(dm.arrays, len(dm.nodes))
    n3, n = 3 * len(dm.nodes), con.n_dof
    K, M = np.zeros((n, n)), np.zeros((n, n))
    K[:n3, :n3], M[:n3, :n3] = Kmesh, Mmesh
    for d, kb, mb in zip(con.beam_dofs, blocks_K, blocks_M):
        K[np.ix_(d, d)] += kb
        M[np.ix_(d, d)] += mb
    T, _ = dense_T(con, dm.fixed)
    return T.T @ K @ T, T.T @ M @ T, T, con


def model(p):
    """(supports, connections) of the static analysis."""
    return p.analyses[0].supports, p.analyses[0].connections


def steel(p):
    p.materials[0].rho = RHO
    return p


def modal_dm(p, m, supports, connections=(), **settings):
    a = Analysis("M", type="modal", supports=list(supports), connections=list(connections), settings={"modes": 6.0, **settings})
    return build(p, m, a, "structural", None, {**modal.SETTINGS, **a.settings}, False)


# ------------------------------------------------------------------------------------------------ the bolt beam mass
def test_the_bolt_beam_mass_is_the_real_shank():
    L, A_eq, A_m = 20.0, 40.0, 58.0
    M, KG = beam_mass_and_kg(L, E, E / 2.6, A_eq, A_m, RHO)
    assert np.abs(M - M.T).max() < 1e-12 * np.abs(M).max() and np.linalg.eigvalsh(M).min() > 0
    for d in np.eye(3):                                                    # rigid translation: rho A_m L
        t = np.concatenate([d, np.zeros(3), d, np.zeros(3)])
        assert t @ M @ t == pytest.approx(RHO * A_m * L, rel=1e-12)
    tw = np.concatenate([np.zeros(3), [1.0, 0, 0], np.zeros(3), [1.0, 0, 0]])    # rotation about the axis: rho J_m L
    assert tw @ M @ tw == pytest.approx(RHO * 2 * A_m ** 2 / (4 * np.pi) * L, rel=1e-12)
    # geometric stiffness of 1 N: a rigid rotation theta about y gives the energy N L theta^2 (tension: positive)
    th = np.array([0, 0, 0, 0, 1.0, 0, 0, 0, -L, 0, 1.0, 0])
    assert th @ KG @ th == pytest.approx(L, rel=1e-12)
    for d in np.eye(3):
        t = np.concatenate([d, np.zeros(3), d, np.zeros(3)])
        assert np.abs(KG @ t).max() < 1e-12


# ------------------------------------------------------------------------------------------------ modal
@pytest.fixture(scope="module")
def plates():
    return two_plates(n=(8, 8, 2)), steel(bolted_project())


def test_modal_with_a_bolt_equals_the_dense_reduced_pencil(plates):
    m, p = plates
    dm = modal_dm(p, m, *model(p), modes=8.0)
    r = modal.solve(dm)
    st = Space.homogeneous(dm)
    Kmesh = dense_K(m.nodes, m.tets, dm.Ctab, dm.mat_of)
    Mmesh = mesh_matrix(m, lambda f, ip, ix: mk.consistent(m.nodes, m.tets, dm.density, 3, f, ip, ix))
    con = Constraints.from_arrays(dm.arrays, len(dm.nodes))
    Kr, Mr, T, _ = dense_reduced(dm, con.beam_k, con.beam_m, Kmesh, Mmesh)
    assert np.abs(upper_to_dense(st.n, st.indptr, st.indices, st.dK) - Kr).max() < 1e-12 * np.abs(Kr).max()
    assert np.abs(upper_to_dense(st.n, st.indptr, st.indices, st.consistent_mass()) - Mr).max() < 1e-12 * np.abs(Mr).max()
    lam = la.eigh(Kr, Mr, eigvals_only=True, subset_by_index=[0, 7])
    assert "Lanczos" in r.info["method"] and r.info["sturm"]["complete"]
    assert np.allclose(r.eigenvalues, lam, rtol=1e-8, atol=0)
    # the bolted plates are bonded anyway: the bolt adds a little stiffness and its mass (shank, head and nut: 12 % of
    # the 0.25 kg plates; measured -5.1 %, -0.26 % with the shank alone)
    plain = modal.solve(modal_dm(p, m, p.analyses[0].supports, modes=1.0))
    assert r.frequencies[0] == pytest.approx(plain.frequencies[0], rel=0.1) and r.frequencies[0] < plain.frequencies[0]
    # participation with the reduction: the mode shapes are the T-images, Gamma = phi^T M r with T r = rigid motion
    n3 = 3 * len(m.nodes)
    R = rigid_motions(m.nodes)
    R[dm.fixed] = 0.0                                                     # the supports hold their DOFs
    w = np.linalg.lstsq(T[:n3], R, rcond=None)[0]                         # the reduced motion whose T-image is R
    assert np.abs(T[:n3] @ w - R).max() < 1e-10 * np.abs(R).max()
    phi = np.linalg.lstsq(T[:n3], r.shapes.reshape(n3, -1), rcond=None)[0]
    G = phi.T @ Mr @ w
    assert np.abs(G - r.gamma).max() < 1e-8 * np.abs(G).max()
    assert np.allclose(np.einsum("ij,ij->j", w, Mr @ w), r.total_mass, rtol=1e-10)


def test_constrained_assembly_and_mass_are_shared_in_the_worker_and_equal_the_projection(plates):
    """The reduced K and T^T M T are memoized (read-only, one per worker); the mass is added element by element on the reduced
    pattern and equals the old route: the mass of all the mesh DOFs projected by T^T A T."""
    from feab.kernel import cache
    m, p = plates
    dm = modal_dm(p, m, *model(p))
    cache.enabled = True
    try:
        st = Space.homogeneous(dm)
        st2 = Space.homogeneous(dm)
        assert st2.dK is st.dK and st2.indices is st.indices and not st.dK.flags.writeable and "Kc" in cache.hits
        d = st.consistent_mass()
        f0, p0, i0 = all_dof_pattern(len(m.nodes), m.tets)
        ref = st.sysm.project(p0, i0, mk.consistent(m.nodes, m.tets, dm.density, 3, f0, p0, i0))
        st.sysm.add_beams(st.sysm.con.beam_m, ref)
        assert np.abs(d - ref).max() <= 1e-13 * np.abs(ref).max()
        assert "Mc" in cache._store
    finally:
        cache.enabled = False
        cache._store.clear()
        cache.end_job()


def test_free_bolted_assembly_total_mass_and_rigid_modes(plates):
    m, p = plates
    dm = modal_dm(p, m, (), p.analyses[0].connections)                   # the bolt only: a free body
    r = modal.solve(dm)
    bolt = dm.info["constraints"]["beams"][0]
    m_mesh = RHO * 40 * 40 * 20
    m_shank = STEEL_DENSITY * bolt["A_s_mm2"] * bolt["L_mm"]              # no shank pieces: the stress area over the grip
    assert bolt["A_mass_mm2"] == pytest.approx(bolt["A_s_mm2"], rel=1e-14)
    assert bolt["shank_mass_t"] == pytest.approx(m_shank, rel=1e-14)
    m_bolt = m_shank + bolt["head_mass_t"] + bolt["nut_mass_t"]
    assert bolt["mass_t"] == pytest.approx(m_bolt, rel=1e-14) and bolt["head_mass_t"] > 0 and bolt["nut_mass_t"] > 0
    assert r.info["bolt_mass_t"] == pytest.approx(m_bolt, rel=1e-14)
    assert np.allclose(r.total_mass[:3], m_mesh + m_bolt, rtol=1e-12)
    assert r.rigid.sum() == 6 and np.all(r.frequencies[:6] == 0) and r.frequencies[6] > 1000
    assert np.allclose(r.effective_mass[:6, :3].sum(axis=0), m_mesh + m_bolt, rtol=1e-9)


def test_the_worker_file_keeps_the_bolt_mass(plates, tmp_path):
    m, p = plates
    dm = modal_dm(p, m, *model(p), modes=2.0)
    dm.save(tmp_path / "dm.npz")
    r1, r2 = modal.solve(dm), modal.solve(DiscreteModel.load(tmp_path / "dm.npz"))
    assert np.array_equal(r1.eigenvalues, r2.eigenvalues)
    old = {k: v for k, v in dm.arrays.items() if k not in ("con_beam_m", "con_beam_kg")}    # a file of an older version
    con = Constraints.from_arrays(old, len(dm.nodes))
    assert not con.beam_m.any() and con.beam_m.shape == (1, 12, 12)


# ------------------------------------------------------------------------------------------------ prestress
def static_dm(p, m):
    return build(p, m, p.analyses[0], "structural", None, {})


def prestressed(p, m, base, **settings):
    dm = modal_dm(p, m, *model(p), modes=4.0, **settings)
    modal.attach(dm, {"base_state": base})
    return modal.solve(dm), dm


def test_prestress_with_and_without_the_preload(plates):
    m, p = plates
    base = static.solve(static_dm(p, m))                                  # case "Tension" with F_A = 0 + the preload case
    plain = modal.solve(modal_dm(p, m, *model(p), modes=4.0))
    off, _ = prestressed(p, m, base, include_preload=0.0)
    assert np.array_equal(off.eigenvalues, plain.eigenvalues)             # a zero load case: the plain analysis bit for bit
    on, dm = prestressed(p, m, base)
    assert dm.info["base_state"]["preload_case"] == "Bolt preload"
    assert dm.info["base_state"]["bolt_axial_N"]["M10"] == pytest.approx(10000.0, rel=1e-9)
    rel = np.abs(on.frequencies / plain.frequencies - 1)
    assert 1e-7 < rel.max() < 1e-2                                       # stress stiffening of the joint: slight
    alone, _ = prestressed(p, m, base, base_case="Bolt preload", include_preload=0.0)
    assert np.allclose(alone.eigenvalues, on.eigenvalues, rtol=1e-12)     # the preload case chosen directly = the same state


def test_the_prestress_needs_the_same_bolts(plates):
    m, p = plates
    base = static.solve(static_dm(p, m))
    a = Analysis("M", type="modal", supports=list(p.analyses[0].supports), settings={"modes": 2.0})
    dm = build(p, m, a, "structural", None, {**modal.SETTINGS, **a.settings}, False)
    with pytest.raises(modal.ModalError, match="same model") as e:
        modal.attach(dm, {"base_state": base})
    assert not isinstance(e.value, BucklingError)                         # a modal analysis does not raise buckling errors


def test_the_response_analyses_and_the_time_integrations_take_the_bolts(plates):
    m, p = plates
    for kind in ("harmonic", "random_vibration", "response_spectrum", "transient", "explicit_dynamics"):
        a = Analysis("R", type=kind, supports=list(p.analyses[0].supports), connections=list(p.analyses[0].connections))
        dm = build(p, m, a, "structural", None, {}, False)
        assert "con_dep" in dm.arrays and dm.info["constraints"]["beams"][0]["name"] == "M10"
    a = Analysis("R", type="arc_length", supports=list(p.analyses[0].supports), connections=list(p.analyses[0].connections))
    with pytest.raises(DiscretizationError, match="cannot take constraint equations"):
        build(p, m, a, "structural", None, {}, False)


# ------------------------------------------------------------------------------------------------ buckling
def column(bolt=True, F_V=5000.0, z=(100.0, 105.0), n=(2, 1, 40)):
    """Cantilever 20 x 10 x 200 of two parts (x < 10, x > 10; one conforming mesh = bonded); a bolt along x at mid-height,
    head on x = 0, nut on x = 20; clamped at z = 0, end pressure on z = 200."""
    m = box_mesh((20.0, 10.0, 200.0), n)
    xc = m.nodes[m.tets[:, :4]].mean(axis=1)[:, 0]
    tet_part = (xc > 10).astype(np.int32)
    tris, tri_parts = orient(m.nodes, m.tets, tet_part, m.tris)
    m = dc.replace(m, tet_part=tet_part, part_names=["A", "B"], tris=tris, tri_parts=tri_parts, key="column")
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r, "rho": %r}]}' % (E, NU, RHO))
    p.selections = [Selection("Head", faces=[1], box=Box((-0.1, -0.1, z[0] - 0.1), (0.1, 10.1, z[1] + 0.1))),
                    Selection("Nut", faces=[2], box=Box((19.9, -0.1, z[0] - 0.1), (20.1, 10.1, z[1] + 0.1))),
                    Selection("Base", faces=[5]), Selection("Top", faces=[6])]
    sup = [{"kind": "fixed", "selection": "Base"}]
    con = [{"kind": "bolt", "head": "Head", "nut": "Nut", "d": 8.0, "preload": F_V, "name": "M8"}] if bolt else []
    p.analyses = [Analysis("S", supports=[load_feature(s) for s in sup], connections=[load_feature(c) for c in con],
                           cases=[LoadCase("P", [load_feature({"kind": "pressure", "selection": "Top", "value": 1.0})])])]
    return p, m


def buckle(p, m, **settings):
    base = static.solve(static_dm(p, m))
    a = Analysis("B", type="buckling", supports=list(p.analyses[0].supports), connections=list(p.analyses[0].connections),
                 settings={"modes": 2.0, **settings})
    dm = build(p, m, a, "structural", None, {**buckling.SETTINGS, **a.settings})
    buckling.attach(dm, {"base_state": base})
    return buckling.solve(dm), dm, base


def test_bolted_column_buckles_like_the_bonded_one_and_the_dense_reference():
    pb, m = column(False)
    bonded = buckle(pb, m)[0].load_factors
    p, m = column(True)
    r0, dm, base = buckle(p, m, include_preload=0.0)
    r1, dm1, _ = buckle(p, m)
    lam0, lam1 = r0.load_factors, r1.load_factors
    # the bolt across a bonded joint changes the slender column little: measured +1.6 %. That is the rigid bearing faces:
    # they carry a part of the axial force over their 5 mm length without geometric stiffness (as an RBE2)
    assert lam0[0] == pytest.approx(bonded[0], rel=3e-2) and lam0[0] > bonded[0]
    # the preload is a constant part of the state (K + K_G,preload + lambda K_G,load): measured -0.16 %
    assert lam1[0] == pytest.approx(lam0[0], rel=1e-2) and lam1[0] != lam0[0]
    assert r1.info["prestress"]["preload"]["bolt_axial_N"][0] == pytest.approx(5000.0, rel=1e-9)
    assert r1.info["prestress"]["bolt_axial_N"][0] == pytest.approx(base.info["bolts"]["forces"]["M8"]["P"]["F_axial"], rel=1e-12)
    # dense reference: K_G,x = T^T K_G,solid(U_x) T + N_x K_G,b of the load case and of the preload case
    st = Space.homogeneous(dm1)
    con = Constraints.from_arrays(dm1.arrays, len(m.nodes))
    Kmesh = dense_K(m.nodes, m.tets, dm1.Ctab, dm1.mat_of)
    red = {}
    for part, U, N in (("load", dm1.arrays["base_U"], dm1.arrays["base_beam_N"]),
                       ("preload", dm1.arrays["base_U0"], dm1.arrays["base_beam_N0"])):
        KGm = mesh_matrix(m, lambda f, ip, ix: geometric(m.nodes, m.tets, dm1.mat_of, dm1.Ctab, U, f, ip, ix)[0])
        Kr, red[part], _, _ = dense_reduced(dm1, con.beam_k, con.beam_kg * N[:, None, None], Kmesh, KGm)
        dG = buckling.prestress(dm1, st, part)[0]
        assert np.abs(upper_to_dense(st.n, st.indptr, st.indices, dG) - red[part]).max() < 1e-12 * np.abs(red[part]).max()
    nu = la.eigh(-red["load"], Kr + red["preload"], eigvals_only=True)
    ref = np.sort(1.0 / nu[nu > 1e-14 * nu.max()])[:2]
    assert np.allclose(lam1, ref, rtol=1e-8)


# ------------------------------------------------------------------------------------------------ model checks
def test_model_check_passes_on_the_bolted_assembly(plates):
    m, p = plates
    a = Analysis("C", type="model_check", supports=list(p.analyses[0].supports), connections=list(p.analyses[0].connections))
    dm = build(p, m, a, "structural", None, dict(model_check.SETTINGS), False)
    r = model_check.solve(dm)
    mp = r.mass_properties
    bolt = dm.info["constraints"]["beams"][0]
    m_bolt, m_mesh = bolt["mass_t"], RHO * 40 * 40 * 20                 # shank + hexagon head + nut
    assert mp["mass_t"] == pytest.approx(m_mesh + m_bolt, rel=1e-12) and mp["bolt_mass_t"] == m_bolt
    cg = (m_mesh * np.array([20.0, 20.0, 10.0]) + m_bolt * np.asarray(bolt["cg_mm"])) / (m_mesh + m_bolt)
    assert np.allclose(mp["cg_mm"], cg, rtol=1e-12) and bolt["cg_mm"][2] != 10.0   # head and nut differ: CG off centre
    assert r.check("mass")["status"] == "pass"
    se = r.check("strain_energy")
    assert se["status"] == "pass" and max(se["force_ratio"].values()) < 1e-12
    ff = r.check("free_free")
    assert ff["status"] in ("pass", "warning"), ff["explanation"]          # 6 rigid modes (a warning = the rounding floor)
    assert len(ff["value"]["rigid_Hz"]) == 6 and ff["value"]["first_elastic_Hz"] > 1000
    assert r.check("singularities")["status"] == "pass"
    g = r.check("gravity")
    assert g["status"] == "pass" and g["value"]["weight_N"] == pytest.approx(mp["mass_t"] * 9810.0, rel=1e-12)


def test_unit_temperature_of_the_bolted_assembly_is_stress_free(plates):
    """Plates and bolt of one alpha (the 8.8 class: 11.5e-6): the bearing faces expand with the plates and the bolt
    elongates freely, so the unit temperature check of model_check passes."""
    from feab.model.schema import dump
    m, p = plates
    for mat in p.materials:
        mat.alpha = 11.5e-6
    a = Analysis("C", type="model_check", supports=list(p.analyses[0].supports), connections=list(p.analyses[0].connections))
    dm = build(p, m, a, "structural", None, dict(model_check.SETTINGS), False)
    dm.info["material_data"] = {mat.name: dump(mat) for mat in p.materials}
    row = model_check.solve(dm).check("unit_temperature")
    assert row["status"] == "pass", row["explanation"]
