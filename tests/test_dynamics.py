"""Implicit and explicit time integration on structured meshes: energy, step load, explicit = implicit, damping, heat."""
import numpy as np
import pytest

from feab.analyses import explicit_dynamics, static, transient, transient_heat
from feab.discrete import build
from feab.kernel import mass as mk
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from tests.helpers import box_mesh

E, RHO = 210000.0, 7.85e-9
SYM = [{"kind": "displacement", "selection": "F1", "ux": 0}, {"kind": "displacement", "selection": "F3", "uy": 0},
       {"kind": "displacement", "selection": "F5", "uz": 0}]
PULL = {"Pull": [{"kind": "force", "selection": "F6", "F": [0, 0, 400]}]}


def project(type_, supports, cases, settings=None):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": 0.3, "rho": %r, "k": 50, "cp": 460}]}' % (E, RHO))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    p.analyses = [Analysis(name="A", type=type_, supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in cases.items()],
                           settings=settings or {})]
    return p


def run(mod, p, mesh):
    dm = build(p, mesh, p.analyses[0], mod.PHYSICS, None, {**mod.SETTINGS, **p.analyses[0].settings})
    return mod.solve(dm)


@pytest.fixture(scope="module")
def bar():
    return box_mesh((2, 2, 100), (1, 1, 20))


def test_lumped_mass_is_positive_and_exact(bar):
    m = mk.lumped(bar.nodes, bar.tets, np.full(len(bar.tets), RHO))
    assert m.min() > 0
    assert m.sum() == pytest.approx(RHO * 400, rel=1e-12)


def test_newmark_keeps_the_energy_and_doubles_the_static_tip(bar):
    T = 4 * 100 / np.sqrt(E / RHO)                                      # period of the axial wave, ~77 us
    p = project("transient", SYM, PULL, {"end_time": 2 * T, "dt": T / 200, "frames": 20})
    r = run(transient, p, bar)
    u_st = run(static, project("static", SYM, PULL), bar).U[:, 2, 0].max()
    work = 400 * 2 * u_st                                                       # scale: work of the load at the peak
    assert np.ptp(r.energy[:, 0]) < 1e-9 * work                                 # average acceleration: exact energy (0 from rest)
    assert r.umax[:, 0].max() == pytest.approx(2 * u_st, rel=0.03)              # dynamic load factor of a step = 2
    assert r.summary()["cases"]["Pull"]["max_displacement_mm"] == r.umax[:, 0].max()


def test_explicit_agrees_with_implicit(bar):
    T = 4 * 100 / np.sqrt(E / RHO)
    st = {"end_time": T, "dt": T / 400, "frames": 8}
    ri = run(transient, project("transient", SYM, PULL, st), bar)
    re = run(explicit_dynamics, project("explicit_dynamics", SYM, PULL, st), bar)
    assert re.info["substeps"] >= 1 and re.info["step_s"] < re.info["critical_step_s"]
    peak = ri.umax[:, 0].max()
    assert np.abs(re.umax[:, 0] - ri.umax[:, 0]).max() < 0.03 * peak
    assert np.ptp(re.energy[1:, 0]) < 1e-4 * 400 * peak                         # second order: energy almost kept


def test_explicit_agrees_with_implicit_with_both_rayleigh_terms_and_hht(bar):
    """a M + b K damping (about 5 % and 2 % of critical on the first axial mode): the products with M and K are summed
    before the multiplication in both schemes; the damped explicit and HHT-alpha results stay together and the energy
    the load puts in is dissipated."""
    T = 4 * 100 / np.sqrt(E / RHO)
    w1 = 2 * np.pi / T
    st = {"end_time": 3 * T, "dt": T / 400, "frames": 12, "rayleigh_a": 2 * 0.05 * w1, "rayleigh_b": 2 * 0.02 / w1}
    ri = run(transient, project("transient", SYM, PULL, {**st, "alpha": -0.05}), bar)
    re = run(explicit_dynamics, project("explicit_dynamics", SYM, PULL, st), bar)
    peak = ri.umax[:, 0].max()
    assert np.abs(re.umax[:, 0] - ri.umax[:, 0]).max() < 0.03 * peak
    undamped = run(explicit_dynamics, project("explicit_dynamics", SYM, PULL, {**st, "rayleigh_a": 0.0, "rayleigh_b": 0.0}), bar)
    assert re.umax[-1, 0] < 0.98 * undamped.umax[-1, 0] or re.energy[-1, 0] < undamped.energy[-1, 0]
    assert ri.energy[-1, 0] < ri.energy[1:5, 0].max() + 1e-12


def test_damped_response_settles_on_the_static_solution(bar):
    T = 4 * 100 / np.sqrt(E / RHO)
    u_st = run(static, project("static", SYM, PULL), bar).U[:, :, 0]
    zeta_a = 2 * 0.5 * 2 * np.pi / T                                            # ~50 % of critical on the first mode
    # mass-proportional damping: every mode decays at a/2 in time, but with dt >> period of the high (lateral) modes the
    # average-acceleration rule hardly damps them, so the implicit run uses HHT-alpha for those
    for mod, extra in ((transient, {"alpha": -0.3}), (explicit_dynamics, {})):
        r = run(mod, project(mod.__name__.split(".")[-1], SYM, PULL, {"end_time": 6 * T, "dt": T / 40, "frames": 4,
                                                                       "rayleigh_a": zeta_a, **extra}), bar)
        assert np.abs(r.U[:, :, -1, 0] - u_st).max() < 1e-3 * np.abs(u_st).max(), mod.__name__


def test_hht_damps_and_stays_stable(bar):
    T = 4 * 100 / np.sqrt(E / RHO)
    r = run(transient, project("transient", SYM, PULL, {"end_time": T, "dt": T / 50, "alpha": -0.1}), bar)
    assert np.isfinite(r.U).all()
    assert r.energy[-1, 0] < r.energy[1, 0]


def test_explicit_heat_against_the_fourier_series():
    from tests.test_heat import _slab
    L = 20.0
    m = box_mesh((2, 2, L), (1, 1, 40))
    sup = [{"kind": "temperature", "selection": "F5", "value": 120}]
    re = run(transient_heat, project("transient_heat", sup, {"J": []},
                                     {"end_time": 5.0, "dt": 0.1, "frames": 5, "initial_temperature": 20, "theta": 0.0}), m)
    assert re.info["substeps"] > 1 and "explicit" in re.info["method"]
    a = 50.0 / (RHO * 460 * 1e6)
    for j, t in enumerate(re.times[1:], 1):
        assert np.abs(re.T[:, j, 0] - (20 + 100 * _slab(m.nodes[:, 2], t, L, a))).max() < 1.0, t   # lumped capacity


def test_explicit_refuses_too_many_substeps():
    m = box_mesh((2, 2, 20), (1, 1, 10))
    p = project("transient_heat", [{"kind": "temperature", "selection": "F5", "value": 120}], {"J": []},
                {"end_time": 100.0, "dt": 100.0, "theta": 0.0, "max_substeps": 10})
    with pytest.raises(Exception, match="sub-steps"):
        run(transient_heat, p, m)


def test_the_initial_acceleration_by_cg_equals_the_factor_of_the_mass(bar):
    """a0 = M^-1 R by Jacobi CG (no factorization of M) agrees with the direct solve; a zero column stays zero."""
    from feab.kernel import assembly as asm
    from feab.kernel.solver import Factorization, Upper
    fixed = np.repeat(bar.nodes[:, 2] < 1e-9, 3)
    free, indptr, indices, _, rhs = asm.assemble(bar.nodes, bar.tets, np.zeros(len(bar.tets), np.int32),
                                                 np.eye(6)[None] * E, fixed, np.zeros(fixed.size))
    dM = mk.consistent(bar.nodes, bar.tets, np.full(len(bar.tets), RHO), 3, free, indptr, indices)
    M = Upper(len(rhs), indptr, indices, dM)
    R = np.random.default_rng(0).standard_normal((len(rhs), 3))
    R[:, 1] = 0.0
    A = transient.initial_acceleration(M, R)
    ref, _ = Factorization(len(rhs), indptr, indices, dM).solve(R)
    assert np.abs(A - ref).max() <= 1e-9 * np.abs(ref).max() and not A[:, 1].any()
    assert transient.initial_acceleration(M, np.zeros_like(R)).shape == R.shape
