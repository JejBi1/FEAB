"""Temperature state of the structural analyses for temperature-dependent materials (`Material.temperature_table`).

`feab.discrete.build` puts the tables into the info of every structural model with a table (`temperature_tables`,
`material_constants`) and the warning `constants` when the model has no temperature state of its own. An analysis that
gets a state later applies it here and drops that warning:
- `at_nodes`: nodal temperatures (n,) of a linked result (the base state of modal / buckling, the modal basis of the
  response analyses): E(T), nu(T) and the secant alpha(T) per element at its mean temperature (`feab.kernel.temperature`);
- `uniform`: one temperature of all parts (the setting `material_temperature` of modal, shells and 2D): Ctab and alpha
  per material, so every kernel and CalculiX deck that reads the materials keeps working.
Plain functions on the DiscreteModel, in place (the attach step of the session).
"""
from __future__ import annotations

import numpy as np

from feab.kernel import temperature as kt

SETTING = "material_temperature"


def tables(dm) -> tuple[list, list] | None:
    """(tables, constants) of the materials when some material of the model has a table, else None."""
    tabs = dm.info.get("temperature_tables")
    return (tabs, dm.info["material_constants"]) if tabs and any(tabs) else None


def _drop_warning(dm) -> None:
    w = [x for x in dm.info.get("warnings", []) if kt.WARNING_MARK not in x]
    if w:
        dm.info["warnings"] = w
    else:
        dm.info.pop("warnings", None)


def setting(dm, error: type[Exception] = ValueError) -> float | None:
    """The setting `material_temperature` [degC] (empty = none) as a number."""
    v = str(dm.info.get("settings", {}).get(SETTING, "") or "").strip()
    if not v:
        return None
    try:
        return float(v)
    except ValueError:
        raise error(f"setting {SETTING}: a temperature in degC or empty, got {v!r}") from None


def uniform(dm, T: float, source: str) -> None:
    """All parts at the temperature T: Ctab and the alpha of the materials evaluated at T (in place)."""
    tc = tables(dm)
    if tc is None:
        return
    tabs, consts = tc
    alpha = dm.arrays.get("alpha")
    dm.Ctab, al = kt.uniform_elasticity(dm.Ctab, alpha, tabs, consts, T)
    if al is not None:
        dm.arrays["alpha"] = al
    _drop_warning(dm)
    dm.info["temperature_dependent"] = {"T_uniform": float(T), "source": source,
                                        "rule": "E, nu (and alpha) of every material at this temperature, no thermal strain"}


def at_nodes(dm, T: np.ndarray, source: str) -> None:
    """E(T), nu(T) and the secant alpha(T) of every element at its mean temperature of the nodal temperatures T (n,), in
    place: one C per element (`mat_of` = the element index), `alpha` / `base_alpha` per element."""
    tc = tables(dm)
    if tc is None:
        return
    tabs, consts = tc
    Te = kt.element_mean(dm.tets, np.asarray(T, float))
    nm = len(dm.Ctab)
    alpha = np.asarray(dm.arrays.get("base_alpha", dm.arrays.get("alpha", [c["alpha"] for c in consts])), float)
    C, al = kt.element_elasticity(dm.Ctab, dm.mat_of, alpha[:nm], tabs, consts, Te)
    dm.Ctab, dm.mat_of = C, np.arange(len(dm.tets), dtype=np.int32)
    for key in ("alpha", "base_alpha"):
        if key in dm.arrays:
            dm.arrays[key] = al
    _drop_warning(dm)
    dm.info["temperature_dependent"] = {"source": source, "element_T_range": [float(Te.min()), float(Te.max())],
                                        "rule": "E, nu, secant alpha at the element mean temperature"}


def put_tables(mats: list, info: dict) -> bool:
    """The tables and constants of the materials (the rows of Ctab) into the info, as `feab.discrete.build` does; False
    when no material has a table (nothing is added)."""
    if not any(m.temperature_table for m in mats):
        return False
    from feab.model import dump
    info["temperature_tables"] = [[{k: v for k, v in dump(r).items() if v is not None} for r in m.temperature_table] for m in mats]
    info["material_constants"] = [{k: float(getattr(m, k)) for k in ("E", "nu", "alpha", "k", "cp", "rho", "Re", "Rm")} for m in mats]
    return True


def warn(dm, names: list[str], tabs: list, why: str, T_ref: float | None = None) -> None:
    w = kt.table_warning(names, tabs, f"analysis {dm.info.get('type')!r}", why, T_ref)
    dm.info["warnings"] = [*dm.info.get("warnings", []), w]


def settle(dm, mats: list, others: list | None = None) -> None:
    """Shell and 2D models (their own build): the tables of `mats` (the rows of dm.Ctab) into the info, then all parts at the
    setting material_temperature (`uniform`) or the warning of the constants; `others` = materials with a table that the
    analysis keeps constant (plies of layups, frame members): a warning of their own."""
    from feab.discrete import DiscretizationError
    if put_tables(mats, dm.info):
        T = setting(dm, DiscretizationError)
        if T is not None:
            uniform(dm, T, "setting material_temperature")
        else:
            warn(dm, [m.name for m in mats], dm.info["temperature_tables"], "no temperature state: set material_temperature")
    others = [m for m in others or [] if m.temperature_table]
    if others:
        warn(dm, [m.name for m in others], [m.temperature_table for m in others],
             "plies of layups and frame members are not evaluated at a temperature")


THERMAL_STRAIN = ("uniform_temperature", "temperature_expression", "temperature_field", "twod_temperature")


def coverage(project, a, seen: tuple = ()) -> str | None:
    """None when analysis `a` evaluates temperature-dependent materials at a known temperature, else why it does not (the
    text of the check_setup warning; the result warnings come from the solve). Plain rules on the project, no solve."""
    from feab.analyses import TYPES
    mod = TYPES.get(a.type)
    kinds = {f.KIND for _, _, _, f in a.feature_slots()}
    thermal = bool(kinds & set(THERMAL_STRAIN))
    setting_T = str(a.settings.get(SETTING, "") or "").strip()
    linked = lambda role: (project.analysis(a.links[role]) if role in a.links and a.links[role] not in seen  # noqa: E731
                           and a.links[role] in {x.name for x in project.analyses} else None)
    if getattr(mod, "PHYSICS", "") == "thermal":
        if a.type == "transient_heat" and float(a.settings.get("theta", 1.0)) == 0.0 and kinds & {"radiation", "cavity_radiation"}:
            return "the explicit scheme with radiation refuses k(T), cp(T): use theta >= 0.5"
        return None
    if getattr(mod, "TEMPERATURE_OWN", False):
        return None
    if getattr(mod, "TEMPERATURE_FIELD", False) or a.type == "twod_static":
        return None if thermal else "no temperature load: the constant values"
    if a.type in ("transient", "explicit_dynamics"):
        return ("the temperature field is not evaluated in the time integration: the values at T_ref of the temperature load"
                if thermal else "no temperature load: the constant values")
    if SETTING in getattr(mod, "SETTINGS", {}) and setting_T:
        return None
    for role in ("base_state", "basis"):
        src = linked(role)
        if src is not None and role in getattr(mod, "INPUTS", {}):
            why = coverage(project, src, (*seen, a.name))
            return None if why is None else f"its {role} {src.name!r} has no temperature state ({why})"
    if SETTING in getattr(mod, "SETTINGS", {}):
        return "no temperature state: set material_temperature or link a temperature-dependent base state"
    return "this analysis type takes no temperature: the constant values"
