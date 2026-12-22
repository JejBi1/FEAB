"""The built-in material library (`data/materials.json`): typical values in the units of `Material` (MPa, t/mm^3, ...).

Data only: the entries are checked against the `Material` schema by the tests, and the sources are in the file.

The Czech steels (`data/materials_csn.json`): one grade of ČSN 41 xxxxx (for example 12 050) with its states, the
supplementary number after the dot (.1 normalized, .3 soft annealed, .6 quenched and tempered ...). Each state is one
entry "ČSN 12 050.6" with the minimum Re, Rm of that state; E, nu, rho, alpha, k, cp are those of a library entry of the
same kind of steel (`physical`), or a set of the file (`physical_sets`: manganese, ferritic cast, duplex steel). A search ignores the spaces and the diacritics: "12050.6", "csn 12 050" find it.
"""
from __future__ import annotations

import functools
import json
import unicodedata
from pathlib import Path
from typing import Any

from feab.model.project import Material
from feab.model.schema import SchemaError, load

_FILE = Path(__file__).with_name("data") / "materials.json"
_CSN_FILE = Path(__file__).with_name("data") / "materials_csn.json"
STANDARDS = ("EN", "W.Nr.", "ČSN", "DIN (old)", "ASTM / AISI", "UNS", "JIS", "GB")   # keys of an entry's "standards"
PROPERTIES = ("E", "nu", "rho", "alpha", "k", "cp", "Re", "Rm")                     # the properties a comparison lists


@functools.lru_cache(maxsize=1)
def _base() -> dict:
    return json.loads(_FILE.read_text(encoding="utf-8"))


@functools.lru_cache(maxsize=1)
def csn_data() -> dict:
    """The file of the Czech steels ({} without it)."""
    return json.loads(_CSN_FILE.read_text(encoding="utf-8")) if _CSN_FILE.is_file() else {}


def search_key(text: str) -> str:
    """A text for the search: lower case, no spaces, no diacritics (ČSN 12 050.6 -> csn12050.6)."""
    t = unicodedata.normalize("NFKD", str(text).lower())
    return "".join(c for c in t if not unicodedata.combining(c) and not c.isspace())


def _csn_entries(base: list[dict]) -> list[dict]:
    """The entries of the Czech steels: one per grade and state (see the module text)."""
    d = csn_data()
    if not d:
        return []
    by_id = {m["id"]: m for m in base}
    codes = d.get("state_codes", {})
    out = []
    for grade in d["grades"]:
        name = grade["physical"]
        phys = d.get("physical_sets", {}).get(name) or by_id[name]
        origin = (f"as the library entry {name} (the same kind of steel)" if name in by_id else phys["source"])
        stds = grade["standards"]
        ids = [f"ČSN {grade['csn']}{st['code']}" for st in grade["states"]]
        for st, key in zip(grade["states"], ids):
            num = f"{grade['csn']}{st['code']}"
            en = stds.get("EN", "")
            std = {**stds, "ČSN": num}
            std = {k: std[k] for k in STANDARDS if std.get(k)}
            props = {p: phys["props"][p] for p in ("E", "nu", "rho", "alpha", "k", "cp")}
            props.update(Re=st["Re"], Rm=st["Rm"])
            size = st.get("size") or "smallest size of the standard"
            out.append({
                "id": key, "name": f"ČSN {num}" + (f" ({en})" if en else ""), "group": grade["group"],
                "designation": stds.get("W.Nr.") or en or f"ČSN {grade['csn']}",
                "source": f"{st['source']} ({size}); E, nu, rho, alpha, k, cp: {origin}",
                "props": props, "standards": std,
                "standard_values": st.get("values") or [{"standard": f"ČSN {num}", "Re": st["Re"], "Rm": st["Rm"], "note": size}],
                "family": "ČSN",
                "csn": {"grade": grade["csn"], "state": st["code"], "state_text": st.get("state") or codes.get(st["code"], {}),
                        "use": grade.get("use", {}), "weldability": grade.get("weldability", {}), "variants": ids,
                        "related": grade.get("related", ""), "HB_max": st.get("HB_max")},
            })
    return out


@functools.lru_cache(maxsize=1)
def _data() -> dict:
    """The whole library: the entries of materials.json and of the Czech steels, together by group."""
    base = _base()
    csn = _csn_entries(base["materials"])
    order = list(dict.fromkeys(m["group"] for m in base["materials"]))
    for new_group, after in csn_data().get("groups_after", {}).items():     # a new group (tool steels) after its neighbour
        order.insert(order.index(after) + 1, new_group)
    rank = {name: i for i, name in enumerate(order)}
    entries = sorted(base["materials"] + csn, key=lambda m: rank[m["group"]])        # stable: the order of each file
    return {**base, "materials": entries}


def library_note() -> str:
    """The units and the limits of the values (one text for the dialog and the command)."""
    d = _base()
    extra = f" {csn_data()['note']}" if csn_data().get("note") else ""
    return f"{d['note']}{extra} Units: {d['units']}."


def search_text(m: dict) -> str:
    """What a search looks in: id, name, designation, group, the designations by other standards, the use (normalized)."""
    csn = m.get("csn") or {}
    return search_key(" ".join((m["id"], m["name"], m["designation"], m["group"], *m.get("standards", {}).values(),
                           *(csn.get("use") or {}).values(), *(csn.get("state_text") or {}).values())))


def library_materials(query: str = "", group: str = "", family: str = "") -> list[dict[str, Any]]:
    """The entries (id, name, group, designation, source, props, standards, standard_values; a Czech steel also family
    'ČSN' and csn = grade, state, its text, use, weldability, the ids of the other states); `query` = a part of the id,
    name, designation, group or a designation by another standard (spaces and diacritics ignored), `group` = the group
    name, `family` = 'ČSN' (only the Czech steels with their states) or 'EN' (the others); empty = all."""
    q, grp, fam = search_key(query), group.strip().lower(), search_key(family)
    out = []
    for m in _data()["materials"]:
        if grp and m["group"].lower() != grp:
            continue
        if fam and search_key(m.get("family", "EN")) != fam:
            continue
        if q and q not in search_text(m):
            continue
        out.append({**m, "props": dict(m["props"])})
    return out


def library_groups() -> list[str]:
    """The group names in the order of the file."""
    return list(dict.fromkeys(m["group"] for m in _data()["materials"]))


def library_material(key: str) -> dict[str, Any]:
    """One entry by its id (case-insensitive); KeyError names the known ids."""
    k = search_key(key)
    for m in _data()["materials"]:
        if search_key(m["id"]) == k or (m.get("family") == "ČSN" and search_key(m["id"]) == "csn" + k):   # "12 050.6" too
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
