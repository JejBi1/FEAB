"""Temperature-dependent material properties: the table of a material (`Material.temperature_table`) evaluated at temperatures.

A table is a list of rows {T, E, nu, alpha, k, cp, Re, Rm} (dicts or objects with these attributes); a property that a row
leaves empty (None) is not given at that temperature. Each property has its own points: the rows where it is given,
linear between them, constant beyond the first and the last one (the convention of CalculiX and Abaqus). A property
given in no row is the constant of the material. `alpha` is the secant coefficient from the strain-free reference
temperature T_ref of the load: thermal strain = alpha(T) (T - T_ref) (CalculiX *EXPANSION, ZERO = T_ref).

Evaluation per element: at the volume mean of its nodal temperatures (`element_mean`, exact for a straight tet10:
int N_corner dV = -V/20, int N_mid dV = V/5). Plain NumPy, no model objects.
"""
from __future__ import annotations

import numpy as np

PROPS = ("E", "nu", "alpha", "k", "cp", "Re", "Rm")
MEAN_W10 = np.array([-0.05] * 4 + [0.2] * 6)       # volume mean of a straight tet10 field from its 10 nodal values


def _get(row, name):
    return row.get(name) if isinstance(row, dict) else getattr(row, name, None)


def points(table, name: str) -> tuple[np.ndarray, np.ndarray]:
    """(temperatures, values) of the rows of `table` that give property `name` (both empty when none does)."""
    pts = [(float(_get(r, "T")), float(v)) for r in table or () if (v := _get(r, name)) is not None]
    if not pts:
        return np.zeros(0), np.zeros(0)
    t, v = np.array(pts).T
    return t, v


def given(table, name: str) -> bool:
    """True when some row of the table gives property `name`."""
    return any(_get(r, name) is not None for r in table or ())


def property_at(table, name: str, constant: float, T):
    """Property `name` at the temperature(s) T [degC]: linear between its points, constant beyond the ends, `constant`
    when the table does not give it. Vectorised: T scalar -> float, T array -> array of the same shape."""
    t, v = points(table, name)
    if not len(t):
        return float(constant) if np.ndim(T) == 0 else np.full(np.shape(T), float(constant))
    out = np.interp(T, t, v)
    return float(out) if np.ndim(T) == 0 else out


def enthalpy(table, constant_cp: float, T):
    """int cp dT' [J/kg] from the first point of the cp column (from 0 degC without one) to T, exact for the piecewise linear
    cp(T) (constant beyond the ends); only differences have a meaning (the stored heat of a change)."""
    t, v = points(table, "cp")
    T = np.asarray(T, float)
    if not len(t):
        return constant_cp * T
    Hk = np.concatenate([[0.0], np.cumsum(0.5 * (v[1:] + v[:-1]) * np.diff(t))])
    i = np.clip(np.searchsorted(t, T, side="right") - 1, 0, len(t) - 1)
    return Hk[i] + 0.5 * (v[i] + np.interp(T, t, v)) * (T - t[i])


def secant_cp(table, constant_cp: float, T0, T1):
    """(H(T1) - H(T0)) / (T1 - T0): the capacity that stores exactly the enthalpy change of a step (cp(T) where T1 = T0)."""
    T0, T1 = np.asarray(T0, float), np.asarray(T1, float)
    d = T1 - T0
    small = np.abs(d) < 1e-9
    mid = property_at(table, "cp", constant_cp, 0.5 * (T0 + T1))
    with np.errstate(invalid="ignore", divide="ignore"):
        sec = (enthalpy(table, constant_cp, T1) - enthalpy(table, constant_cp, T0)) / np.where(small, 1.0, d)
    return np.where(small, mid, sec)


def element_mean(tets: np.ndarray, T: np.ndarray) -> np.ndarray:
    """Volume mean temperature of every tet10 element from the nodal temperatures T (n,) or (n, nc) -> (m,) or (m, nc)."""
    return np.einsum("mi...,i->m...", T[tets], MEAN_W10)


def iso_C(E: np.ndarray, nu: np.ndarray) -> np.ndarray:
    """(m, 6, 6) isotropic elasticity (Voigt xx yy zz xy xz yz, engineering shear) of the moduli E (m,) and ratios nu (m,)."""
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    C = np.zeros((len(E), 6, 6))
    C[:, :3, :3] = lam[:, None, None]
    for i in range(3):
        C[:, i, i] += 2 * mu
        C[:, i + 3, i + 3] = mu
    return C


def element_elasticity(Ctab: np.ndarray, mat_of: np.ndarray, alpha: np.ndarray, tables: list, consts: list[dict], Te: np.ndarray):
    """Per element (Ctab_e (m, 6, 6), alpha_e (m,)) at the element temperatures Te (m,): the elasticity from E(T), nu(T)
    of an isotropic material with a table (an orthotropic one keeps its Ctab: its table gives no E, nu), the secant
    alpha(T); the elements of a material without a table keep its constants."""
    C = Ctab[mat_of].copy()
    a = np.asarray(alpha, float)[mat_of].copy()
    for mi, tab in enumerate(tables):
        if not tab:
            continue
        sel = np.nonzero(mat_of == mi)[0]
        c = consts[mi]
        if given(tab, "E") or given(tab, "nu"):
            C[sel] = iso_C(property_at(tab, "E", c["E"], Te[sel]), property_at(tab, "nu", c["nu"], Te[sel]))
        if given(tab, "alpha"):
            a[sel] = property_at(tab, "alpha", c["alpha"], Te[sel])
    return C, a


def element_conductivity(Ctab: np.ndarray, mat_of: np.ndarray, tables: list, consts: list[dict], Te: np.ndarray) -> np.ndarray:
    """(m, 3, 3) conductivity per element at Te (m,): the tensor of the material scaled by k(T) / k (isotropic: k(T) I)."""
    K = Ctab[mat_of].copy()
    for mi, tab in enumerate(tables):
        if tab and given(tab, "k"):
            sel = np.nonzero(mat_of == mi)[0]
            K[sel] *= (property_at(tab, "k", consts[mi]["k"], Te[sel]) / consts[mi]["k"])[:, None, None]
    return K


def uniform_elasticity(Ctab: np.ndarray, alpha, tables: list, consts: list[dict], T: float):
    """(Ctab (k, 6, 6), alpha (k,)) of the k materials all at one temperature T: `element_elasticity` with one 'element' per
    material, so the material indices (and every deck and kernel that reads them) stay; alpha None stays None."""
    k = len(Ctab)
    a = np.zeros(k) if alpha is None else np.asarray(alpha, float)
    C, al = element_elasticity(np.asarray(Ctab), np.arange(k), a, tables, consts, np.full(k, float(T)))
    return C, (None if alpha is None else al)


def max_ratio(table, name: str, constant: float) -> float:
    """The largest value of property `name` over its points (and the constant: no temperature is beyond the table) / the
    constant; 1 without a column (the bound of `property_at` for a stability limit)."""
    v = points(table, name)[1]
    return float(max(v.max(initial=constant), constant) / constant) if len(v) and constant > 0 else 1.0


def min_ratio(table, name: str, constant: float) -> float:
    """The smallest value of property `name` over its points / the constant (1 without a column)."""
    v = points(table, name)[1]
    return float(min(v.min(initial=constant), constant) / constant) if len(v) and constant > 0 else 1.0


def result_temperatures(info: dict | None, dT, n: int, nc: int) -> np.ndarray | None:
    """(n, nc) nodal temperatures of a result with temperature-dependent materials (info["temperature_dependent"]): T_ref + dT
    of the cases, or the uniform material temperature of the analysis ("T_uniform"); None when the result knows none."""
    td = (info or {}).get("temperature_dependent")
    if not td:
        return None
    if td.get("T_uniform") is not None:
        return np.full((n, nc), float(td["T_uniform"]))
    return None if dT is None or "T_ref" not in td else td["T_ref"] + np.asarray(dT)


WARNING_MARK = "have a temperature table"


def table_warning(names: list[str], tables: list, where: str, why: str, T_ref: float | None = None) -> str:
    """The one wording of the warning that a computation does not evaluate the temperature tables of its materials: which
    materials, what it uses instead (the constants, or the values at T_ref) and why."""
    mats = ", ".join(repr(n) for n, t in zip(names, tables) if t)
    use = f"their values at T_ref = {T_ref:g} degC" if T_ref is not None else "the constant values"
    return f"material(s) {mats} {WARNING_MARK}; {where} uses {use} ({why})"


def result_elasticity(info: dict | None, dT, tets: np.ndarray, Ctab: np.ndarray, mat_of: np.ndarray, alpha):
    """(mat_of, Ctab, alpha) with which a static result was solved: the constants, or - temperature-dependent materials
    (info["temperature_dependent"] with T_ref and the tables) - one C and alpha per element at the temperature T_ref + dT
    (n,) of a case (the stresses and nodal forces recovered from U are then those of the solution)."""
    info = info or {}
    td = info.get("temperature_dependent") or {}
    if "T_ref" not in td or "temperature_tables" not in info:
        return mat_of, Ctab, alpha
    a = np.asarray(info.get("alpha", [c["alpha"] for c in info["material_constants"]]), float)
    Te = element_mean(tets, td["T_ref"] + (np.zeros(tets.max() + 1) if dT is None else np.asarray(dT, float)))
    C, al = element_elasticity(Ctab, mat_of, a, info["temperature_tables"], info["material_constants"], Te)
    return np.arange(len(tets), dtype=np.int32), C, al
