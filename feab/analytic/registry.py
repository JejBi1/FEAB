"""Registry of the calculators: stateless analytic calculations described by a schema dataclass.

`@calculator(kind, title)` makes the class a dataclass and registers it; its `run()` returns a JSON-able dict with
`results`, `units`, `method` (formulas and assumptions), `validity` and, where it has any, `warnings`, `checks` (rows, `Row` or
dict) and `self_check` (entries with `ok`); `calculate` adds the missing ones as empty lists. The schema (`describe`) gives the forms and the MCP tools.
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.analytic.checks import Row
from feab.model.schema import SchemaError, describe, load

CALCULATORS: dict[str, type] = {}


def calculator(kind: str, title: str):
    def wrap(cls):
        cls = dc.dataclass(cls)
        cls.KIND, cls.TITLE = kind, title
        old = CALCULATORS.get(kind)
        if old is not None and old.__qualname__ != cls.__qualname__:
            raise ValueError(f"calculator kind {kind!r} registered twice ({old.__module__}, {cls.__module__})")
        CALCULATORS[kind] = cls
        return cls
    return wrap


def _known() -> dict[str, type]:
    from feab.analytic import calculators  # noqa: F401  (registers the built-in calculators)
    return CALCULATORS


def kinds() -> dict[str, dict]:
    """{kind: schema with title and description}."""
    out = {}
    for k, cls in _known().items():
        d = describe(cls)
        d["title"], d["x-kind"] = cls.TITLE, k
        if cls.__doc__:
            d["description"] = " ".join(cls.__doc__.split())
        out[k] = d
    return out


def calculate(kind: str, fields: dict) -> dict:
    """Validate the fields by the schema of `kind` and run it."""
    cls = _known().get(kind)
    if cls is None:
        raise SchemaError(f"unknown calculator {kind!r} (known: {', '.join(sorted(CALCULATORS))})")
    out = jsonable({"warnings": [], "checks": [], "self_check": [], **load(cls, fields, kind).run()})
    out["kind"] = kind
    out["ok"] = all(c["ok"] for c in out.get("self_check", []))
    return out


def jsonable(v):
    if isinstance(v, Row):
        v = v.to_dict()
    if isinstance(v, dict):
        return {k: jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [jsonable(x) for x in v]
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, np.generic):
        return v.item()
    return v
