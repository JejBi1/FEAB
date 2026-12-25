"""Registry of the calculators: stateless analytic calculations described by a schema dataclass.

`@calculator(kind, title)` makes the class a dataclass and registers it; its `run()` returns a JSON-able dict with
`results`, `units`, `method` (formulas and assumptions), `validity` and, where it has any, `warnings`, `checks` (rows, `Row` or
dict) and `self_check` (entries with `ok`); `calculate` adds the missing ones as empty lists. The schema (`describe`) gives the forms and the MCP tools.
"""
from __future__ import annotations

import dataclasses as dc
import functools
import json
from pathlib import Path

import numpy as np

from feab.analytic.checks import Row
from feab.analytic.titles import FIELD_TITLES, help_text, title
from feab.model.schema import SchemaError, describe, load

CALCULATORS: dict[str, type] = {}
_ADDED_EXAMPLES: dict[str, dict] = {}                      # of the calculators of optional modules (`add_texts`)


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
    from feab import modules
    from feab.analytic import (  # noqa: F401  (each registers its calculators, in the order of the lists)
        calculators, joint_calculators, damping, frequencies, plates, torsion, beam_torsion)
    modules.load("calculators")
    return CALCULATORS


def kinds() -> dict[str, dict]:
    """{kind: schema with title and description; every field with a readable "title" when `titles` has one, the example
    input as "x-example"}."""
    out = {}
    for k, cls in _known().items():
        d = describe(cls)
        d["title"], d["x-kind"] = cls.TITLE, k
        if cls.__doc__:
            d["description"] = " ".join(cls.__doc__.split())
        _put_titles(k, d.get("properties") or {}, "")
        if k in examples():
            d["x-example"] = examples()[k]
        out[k] = d
    return out


@functools.lru_cache(maxsize=1)
def _own_examples() -> dict[str, dict]:
    return json.loads((Path(__file__).parent / "data" / "examples.json").read_text(encoding="utf-8"))


def examples() -> dict[str, dict]:
    """Worked example inputs of the calculators (`data/examples.json` and those of the optional modules; each one calculates
    without errors: a test)."""
    return {**_own_examples(), **_ADDED_EXAMPLES}


def add_texts(file: Path) -> None:
    """The texts of the calculators of an optional module: a JSON file {kind: {"titles": {field path: English name}, "example":
    {field: value}}}; the paths as in `feab.analytic.titles`."""
    for kind, d in json.loads(file.read_text(encoding="utf-8")).items():
        FIELD_TITLES.update({f"{kind}.{path}": text for path, text in d["titles"].items()})
        _ADDED_EXAMPLES[kind] = d["example"]


def _put_titles(kind: str, props: dict, prefix: str) -> None:
    for name, spec in props.items():
        path = prefix + name
        t = title(kind, path)
        if t and "title" not in spec:
            spec["title"] = t
        if "description" not in spec and (h := help_text(kind, path)):
            spec["description"] = h
        if spec.get("type") == "object":
            _put_titles(kind, spec.get("properties") or {}, path + ".")
        elif spec.get("type") == "array" and isinstance(spec.get("items"), dict):
            _put_titles(kind, spec["items"].get("properties") or {}, path + "[].")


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
