"""The closed-form inverses and solves of many small matrices (feab.mesh.small) equal numpy.linalg."""
import numpy as np

from feab.mesh.small import inv2, inv3, solve_small


def test_inverses_and_solves_equal_numpy():
    rng = np.random.default_rng(3)
    A3 = rng.standard_normal((200, 4, 3, 3)) + 3 * np.eye(3)
    A2 = rng.standard_normal((200, 2, 2)) + 2 * np.eye(2)
    i3, d3 = inv3(A3)
    i2, d2 = inv2(A2)
    assert np.allclose(i3, np.linalg.inv(A3), atol=1e-12) and np.allclose(d3, np.linalg.det(A3))
    assert np.allclose(i2, np.linalg.inv(A2), atol=1e-12) and np.allclose(d2, np.linalg.det(A2))
    b = rng.standard_normal((200, 3))
    B = rng.standard_normal((200, 2, 6))
    assert np.allclose(solve_small(A3[:, 0], b), np.linalg.solve(A3[:, 0], b[..., None])[..., 0])
    assert np.allclose(solve_small(A2, B), np.linalg.solve(A2, B))


def test_a_singular_matrix_gives_a_zero_determinant_and_no_warning():
    i, d = inv3(np.zeros((2, 3, 3)))
    assert np.all(d == 0) and not np.isfinite(i).any()
