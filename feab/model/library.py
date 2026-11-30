"""The built-in material library (`data/materials.json`): typical values in the units of `Material` (MPa, t/mm^3, ...).

Data only: the entries are checked against the `Material` schema by the tests, and the sources are in the file.
"""
from __future__ import annotations

import functools
import json
from pathlib import Path
from typing import Any

from feab.model.project import Material
from feab.model.schema import SchemaError, load

_FILE = Path(__file__).with_name("data") / "materials.json"


@functools.lru_cache(maxsize=1)
def _data() -> dict:
    return json.loads(_FILE.read_text(encoding="utf-8"))


def library_note() -> str:
    """The units and the limits of the values (one text for the dialog and the command)."""
    d = _data()
    return f"{d['note']} Units: {d['units']}."


def library_materials(query: str = "", group: str = "") -> list[dict[str, Any]]:
    """The entries (id, name, group, designation, source, props); `query` = a part of the id, name, designation or
    group, `group` = the group name (both case-insensitive, empty = all)."""
    q, g = query.strip().lower(), group.strip().lower()
    out = []
    for m in _data()["materials"]:
        if g and m["group"].lower() != g:
            continue
        if q and q not in " ".join((m["id"], m["name"], m["designation"], m["group"])).lower():
            continue
        out.append({**m, "props": dict(m["props"])})
    return out


def library_groups() -> list[str]:
    """The group names in the order of the file."""
    return list(dict.fromkeys(m["group"] for m in _data()["materials"]))


def library_material(key: str) -> dict[str, Any]:
    """One entry by its id (case-insensitive); KeyError names the known ids."""
    for m in _data()["materials"]:
        if m["id"].lower() == key.strip().lower():
            return {**m, "props": dict(m["props"])}
    raise KeyError(f"unknown library material {key!r} (known: {', '.join(m['id'] for m in _data()['materials'])})")


def library_to_material(key: str, name: str = "") -> Material:
    """The `Material` of an entry (named `name`, default the id)."""
    m = library_material(key)
    try:
        return load(Material, {"name": name or m["id"], **m["props"]}, f"material {m['id']}")
    except SchemaError as e:                      # a broken file entry: the tests catch it
        raise SchemaError(f"library material {m['id']}: {e}") from None
