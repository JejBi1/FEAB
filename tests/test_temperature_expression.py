"""temperature_expression: a nodal temperature given as an expression of x, y, z, r (feab/kernel/expression.py, the load in
feab_plugins/thermal.py); the evaluator runs no code, the load acts like uniform_temperature in the own kernel and in
CalculiX."""
import numpy as np
import pytest

from feab.analyses import static
from feab.backends import calculix
from feab.discrete import build
from feab.kernel.expression import ExpressionError, compile_expression, node_field
from feab.model import Analysis, LoadCase, Project, SchemaError, Selection, load_feature
from tests.helpers import box_mesh

E, NU, ALPHA = 210000.0, 0.3, 1.2e-5
needs_ccx = pytest.mark.skipif(calculix.find_ccx() is None, reason="CalculiX (ccx) not found: set FEAB_CCX")


def test_expression_values():
    X = np.array([[3.0, 4.0, 1.0], [0.0, 0.0, -2.0]])
    assert node_field("r + z", X) == pytest.approx([6.0, -2.0])
    assert node_field("100 + 2*x", X) == pytest.approx([106.0, 100.0])
    assert node_field("where(x > 1, sqrt(x**2 + y**2), -1) + max(z, 0) * pi", X) == pytest.approx([5 + np.pi, -1.0])
    assert node_field("-(-x) % 2 + atan2(y, x) * 0 + 7", X) == pytest.approx([8.0, 7.0])
    assert node_field("50", X) == pytest.approx([50.0, 50.0])          # a constant fills every node


@pytest.mark.parametrize("text", ["__import__('os').system('echo x')", "x.__class__", "(lambda: 1)()", "open('f')",
                                  "[x][0]", "x if y else z", "np.sqrt(x)", "sqrt(x=1)", "'a'", "True + x", "q + 1",
                                  "x < y < z", "sqrt(x, y)", "", "x +", "a" * 2000, "x and y"])
def test_expression_refuses_anything_else(text):
    with pytest.raises(ExpressionError):
        compile_expression(text)


def test_not_finite_is_refused():
    with pytest.raises(ExpressionError, match="not finite"):
        node_field("1 / x", np.array([[0.0, 1.0, 1.0]]))
    with pytest.raises(ExpressionError, match="not finite"):
        node_field("10.0 ** 400 * x", np.array([[1.0, 1.0, 1.0]]))


def test_bad_expression_is_a_schema_error():
    with pytest.raises(SchemaError, match="temperature_expression"):
        load_feature({"kind": "temperature_expression", "expression": "os.system('x')"})


def project(loads, supports):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r, "rho": 7.85e-9, "alpha": %r}]}' % (E, NU, ALPHA))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    p.analyses = [Analysis(name="A", type="static", supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in loads.items()])]
    return p


def solve(p, m):
    return static.solve(build(p, m, p.analyses[0]))


def test_constant_expression_equals_uniform_temperature():
    m = box_mesh((10, 20, 60), (1, 1, 3))
    sup = [{"kind": "fixed", "selection": "F5"}]
    a = solve(project({"T": [{"kind": "uniform_temperature", "T": 120.0, "T_ref": 20.0}]}, sup), m)
    b = solve(project({"T": [{"kind": "temperature_expression", "expression": "120", "T_ref": 20.0}]}, sup), m)
    assert np.allclose(a.U, b.U, rtol=1e-12, atol=1e-15) and np.allclose(a.S, b.S, rtol=1e-12, atol=1e-9)


def test_linear_field_in_a_free_body_gives_no_stress(tmp_path):
    """T = 100 + 2 x held only against the rigid motions (uy = 0 on y = 0, uz = 0 on z = 0, the corner point at the
    origin): the strain alpha (T - T_ref) is linear, so compatible, and the stress vanishes;
    ux = alpha (80 x + x^2 - y^2 - z^2)."""
    from feab.app import Session
    L = 60.0
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, L, 10, 10]])
    s.run("set_mesh", size=5.0)
    s.run("add_material", name="Steel", E=E, nu=NU, alpha=ALPHA)
    s.run("add_selection", name="Y0", plane={"point": [0, 0, 0], "normal": [0, 1, 0], "tol": 1e-6})
    s.run("add_selection", name="Z0", plane={"point": [0, 0, 0], "normal": [0, 0, 1], "tol": 1e-6})
    s.run("add_selection", name="O", points=list(range(1, 9)), box={"lo": [-1, -1, -1], "hi": [1, 1, 1]})
    s.run("add_analysis", name="A")
    s.run("add_support", analysis="A", kind="displacement", selection="Y0", uy=0.0)
    s.run("add_support", analysis="A", kind="displacement", selection="Z0", uz=0.0)
    s.run("add_support", analysis="A", kind="displacement", selection="O", ux=0.0)
    s.run("add_load", analysis="A", case="T", kind="temperature_expression", expression="100 + 2*x", T_ref=20.0)
    s.run("solve", analysis="A")
    r, X = s.results("A"), s._mesh_for().nodes
    assert np.abs(r.S).max() < 1e-6 * E * ALPHA * 200
    want = ALPHA * (80 * X[:, 0] + X[:, 0] ** 2 - X[:, 1] ** 2 - X[:, 2] ** 2)
    assert np.allclose(r.U[:, 0, 0], want, rtol=0, atol=1e-9 * np.abs(want).max())


@needs_ccx
def test_expression_own_vs_calculix(tmp_path):
    p = project({"Grad": [{"kind": "temperature_expression", "expression": "20 + 3*z - 0.5*r", "T_ref": 20.0}]},
                [{"kind": "fixed", "selection": "F5"}])
    dm = build(p, box_mesh((10, 20, 60), (2, 2, 6)), p.analyses[0])
    own = static.solve(dm)
    r = calculix.cross_check(dm, own, "static", tmp_path / "ccx", threads=2)
    assert r["agrees"], r["worst"]
    assert all(c["U"] < 1e-5 and c["von_mises"] < 1e-4 for c in r["cases"].values())
