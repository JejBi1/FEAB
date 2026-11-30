"""Tool specifications generated from the session commands (no MCP SDK here, so the tests and the CLI can use it).

Every `@command` of `feab.app.session` becomes one tool `feab_<command>`:
- description = the docstring of the command (plus a pointer to the schema tool when the command takes free fields);
- parameters = the named parameters of the signature with their type hints and defaults;
- a `**kwargs` parameter (fields of a feature, material properties, analysis settings ...) becomes ONE object parameter
  with the same name; its keys are checked by the session (the schemas of `feab.model.schema`), not by the MCP client;
- `@command(readonly=True)` makes a read-only tool (answered while another command runs, MCP hint readOnlyHint).

Nothing is written per command: a new `@command` is a new tool at the next start of the server.
"""
from __future__ import annotations

import dataclasses as dc
import inspect
import json
import math
import typing
from pathlib import Path
from typing import Any

PREFIX = "feab_"
FLOAT_DIGITS = 7                 # significant digits of the floats in a tool result (compact text, enough for engineering)
MAX_ARRAY = 1000                 # a numpy array with more entries is returned as a short description, never as values
MAX_LIST = 5000                  # a longer list is cut (with a note)

# Where the keys of a free-field parameter are described. A command without an entry gets the generic text.
VAR_HINTS: dict[str, str] = {
    "add_support": "Fields of the support feature `kind` (for example selection). Schema: feab_feature_kinds(domain='support').",
    "add_load": "Fields of the load feature `kind` (for example selection, F, value). Schema: feab_feature_kinds(domain='load').",
    "add_material": "Material properties: E, nu, rho, alpha, k, cp, Re, Rm. Schema with units: feab_schema('material').",
    "add_selection": "Rules of the face selection: faces, parts, plane {point, normal, tol}, box {lo, hi}. Schema: feab_schema('selection').",
    "set_mesh": "Mesh settings to change: size, min_size, part_sizes, algorithm, spheres, face_sizes. Schema: feab_schema('mesh').",
    "add_mesh": "Settings of the new mesh that differ from copy_from: size, min_size, part_sizes, algorithm, spheres, face_sizes. "
                "Schema: feab_schema('mesh').",
    "set_frame": "Frame model keys: nodes, sections, members, shear, arc_angle. Schema: feab_schema('frame').",
    "add_analysis": "Settings of the analysis type. Names, defaults and choices: feab_analysis_types().",
    "set_settings": "Settings to change. Names, defaults and choices: feab_analysis_types().",
    "calculate": "Input fields of the calculator `kind`. Schema: feab_calculator_kinds().",
    "add_connection": "Fields of the connection feature `kind` (bolt: head, nut, d, bolt_class, preload ...). Schema: feab_feature_kinds(domain='connection').",
}
GENERIC_HINT = "Further fields of the command as one object (keys as in the command description)."


@dc.dataclass
class Param:
    name: str
    annotation: Any
    default: Any = inspect.Parameter.empty
    description: str = ""

    @property
    def required(self) -> bool:
        return self.default is inspect.Parameter.empty


@dc.dataclass
class ToolSpec:
    name: str                    # tool name: feab_<command>
    command: str                 # session command
    description: str
    params: list[Param]
    var: str | None = None       # name of the object parameter that carries the **kwargs of the command
    readonly: bool = False       # the command only reads the session (`@command(readonly=True)`)

    def split(self, args: dict) -> dict:
        """Tool arguments -> keyword arguments of `Session.run` (the object parameter is spread out)."""
        kw = {k: v for k, v in args.items() if k != self.var}
        extra = args.get(self.var) if self.var else None
        if extra:
            clash = sorted(set(extra) & set(kw))
            if clash:
                raise ValueError(f"{self.var}: key(s) {', '.join(clash)} are parameters of the tool, pass them directly")
            kw.update(extra)
        return kw


def _commands() -> dict:
    from feab.app.session import command_functions
    return command_functions()


def _hints(fn) -> dict:
    try:
        return typing.get_type_hints(fn)
    except Exception:            # noqa: BLE001 - an unresolvable hint is "any value"; the session still checks it
        return {}


def spec_of(name: str, fn) -> ToolSpec:
    sig = inspect.signature(fn)
    hints = _hints(fn)
    params: list[Param] = []
    var = None
    for p in list(sig.parameters.values())[1:]:          # without self
        if p.kind == p.VAR_KEYWORD:
            var = p.name
            continue
        if p.kind == p.VAR_POSITIONAL:
            continue
        params.append(Param(p.name, hints.get(p.name, Any), p.default))
    doc = " ".join((inspect.getdoc(fn) or name).split())
    if var is not None:
        if var in {p.name for p in params}:
            var = "fields" if "fields" not in {p.name for p in params} else "extra_fields"
        hint = VAR_HINTS.get(name, GENERIC_HINT)
        params.append(Param(var, dict[str, Any] | None, None, hint))
        doc = f"{doc} `{var}`: {hint}"
    return ToolSpec(PREFIX + name, name, doc, params, var, bool(getattr(fn, "readonly", False)))


def tool_specs() -> list[ToolSpec]:
    """One specification per registered session command, in the order of registration."""
    return [spec_of(n, fn) for n, fn in _commands().items()]


# ------------------------------------------------------------------------------------------------ schema tool

def schema_names() -> list[str]:
    return ["geometry", "mesh", "material", "selection", "frame"]


def schema_of(name: str) -> dict:
    """JSON schema (with units) of a model object that a command takes as free fields."""
    from feab.model import Frame, Material, Selection
    from feab.model.project import Geometry, MeshSettings
    from feab.model.schema import describe
    classes = {"geometry": Geometry, "mesh": MeshSettings, "material": Material, "selection": Selection, "frame": Frame}
    if name not in classes:
        raise ValueError(f"unknown schema {name!r} (known: {', '.join(schema_names())}; features: feab_feature_kinds, "
                         f"calculators: feab_calculator_kinds, analysis settings: feab_analysis_types)")
    return describe(classes[name])


# ------------------------------------------------------------------------------------------------ results

def _float(x: float):
    if math.isnan(x) or math.isinf(x):
        return None if math.isnan(x) else ("inf" if x > 0 else "-inf")
    return float(f"{x:.{FLOAT_DIGITS}g}")


def jsonable(v: Any) -> Any:
    """A JSON-safe and compact copy: numpy -> lists / numbers, floats to FLOAT_DIGITS significant digits, NaN -> null,
    large arrays -> a short description (shape, min, max), paths -> text, dataclasses -> dicts."""
    try:
        import numpy as np
    except ImportError:          # pragma: no cover - numpy is a dependency of FEAB
        np = None
    if isinstance(v, bool) or v is None or isinstance(v, str):
        return v
    if isinstance(v, int):
        return v
    if isinstance(v, float):
        return _float(v)
    if np is not None:
        if isinstance(v, np.ndarray):
            if v.size > MAX_ARRAY:
                d: dict = {"array": list(v.shape), "dtype": str(v.dtype)}
                if v.dtype.kind in "fiu" and v.size:
                    d.update(min=_float(float(np.nanmin(v))), max=_float(float(np.nanmax(v))))
                return d
            return jsonable(v.tolist())
        if isinstance(v, np.generic):
            return jsonable(v.item())
    if isinstance(v, dict):
        return {str(k): jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, set, frozenset)):
        items = list(v)
        out = [jsonable(x) for x in items[:MAX_LIST]]
        if len(items) > MAX_LIST:
            out.append(f"... {len(items) - MAX_LIST} more items not shown")
        return out
    if isinstance(v, Path):
        return str(v)
    if dc.is_dataclass(v) and not isinstance(v, type):
        return {f.name: jsonable(getattr(v, f.name)) for f in dc.fields(v)}
    if isinstance(v, complex):
        return {"re": _float(v.real), "im": _float(v.imag)}
    return str(v)


def to_text(v: Any) -> str:
    """Tool result text: compact JSON ("ok" for a command that returns nothing)."""
    if v is None:
        return "ok"
    return json.dumps(jsonable(v), ensure_ascii=False, separators=(",", ":"))
