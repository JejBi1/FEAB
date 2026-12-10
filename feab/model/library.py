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
STANDARDS = ("EN", "W.Nr.", "ČSN", "DIN (old)", "ASTM / AISI", "UNS", "JIS", "GB")   # keys of an entry's "standards"
PROPERTIES = ("E", "nu", "rho", "alpha", "k", "cp", "Re", "Rm")                     # the properties a comparison lists


@functools.lru_cache(maxsize=1)
def _data() -> dict:
    return json.loads(_FILE.read_text(encoding="utf-8"))


def library_note() -> str:
    """The units and the limits of the values (one text for the dialog and the command)."""
    d = _data()
    return f"{d['note']} Units: {d['units']}."


def library_materials(query: str = "", group: str = "") -> list[dict[str, Any]]:
    """The entries (id, name, group, designation, source, props, standards, standard_values); `query` = a part of the
    id, name, designation, group or a designation by another standard, `group` = the group name (both case-insensitive, empty = all)."""
    q, g = query.strip().lower(), group.strip().lower()
    out = []
    for m in _data()["materials"]:
        if g and m["group"].lower() != g:
            continue
        if q and q not in " ".join((m["id"], m["name"], m["designation"], m["group"], *m.get("standards", {}).values())).lower():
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


def compare_materials(keys: list[str]) -> dict[str, Any]:
    """Library entries side by side: {"materials": [names], "rows": [{"section", "label", "values"}]} with the sections
    "designation" (the nearest grade by each standard of `STANDARDS` that one of them has), "property" (`PROPERTIES` in
    the units of `Material`, None = not given) and "standard" (Re / Rm of the equivalent grade by its own standard)."""
    ms = [library_material(k) for k in keys]
    rows = [{"section": "designation", "label": st, "values": [m.get("standards", {}).get(st, "") for m in ms]}
            for st in STANDARDS if any(st in m.get("standards", {}) for m in ms)]
    rows += [{"section": "property", "label": p, "values": [m["props"].get(p) for m in ms]}
             for p in PROPERTIES if any(p in m["props"] for m in ms)]
    named = list(dict.fromkeys(v["standard"] for m in ms for v in m.get("standard_values", [])))
    rows += [{"section": "standard", "label": st,
              "values": [next((f"Re {v['Re']:g} / Rm {v['Rm']:g}" for v in m.get("standard_values", []) if v["standard"] == st), "")
                         for m in ms]} for st in named]
    return {"materials": [m["name"] for m in ms], "rows": rows}
