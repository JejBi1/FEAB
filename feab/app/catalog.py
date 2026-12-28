"""Commands that list what exists: analysis types, features, calculators, the material library. They read no project and change
nothing (`readonly`). Registered from this module (`@command` free functions: the first parameter is the session, named `self` like a
method)."""
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

from feab.analytic import registry
from feab.app.session import CommandError, Session, command
from feab.model import SchemaError
from feab.model.schema import describe, features


@command(readonly=True)
def analysis_types(self: Session) -> dict:
    """Analysis types with their group, physics, settings (default; null = required), choices, the text settings, the switches
    (1 = on, 0 = off), link inputs, the base excitation features they use and whether they need a mesh - everything the
    "add analysis" picker of a window or an MCP client needs."""
    return cached_analysis_types()


_TYPES_MEMO: dict = {}


def _types_cache_file() -> Path | None:
    """The cache file of `analysis_types` for these sources: the key hashes the path, size and time of every module of the feab
    package (about 50 ms) and the code of the active optional modules, so any change of the code makes a new file. None when no
    cache folder can be made."""
    import feab
    from feab import modules
    pkg = Path(feab.__file__).resolve().parent
    h = hashlib.sha256(f"{sys.version_info[:2]}|{pkg}".encode())
    for p in sorted(pkg.rglob("*.py")):
        try:
            st = p.stat()
        except OSError:
            continue
        h.update(f"{p.relative_to(pkg).as_posix()}|{st.st_size}|{st.st_mtime_ns};".encode())
    for m in modules.active():
        h.update(f"{m.name}|{modules.digest(m.name)};".encode())
    root = modules.cache_root()                           # the user's own cache folder, never a shared one
    if root is None:
        return None
    folder = root / "FEAB" / "catalog"
    try:
        folder.mkdir(parents=True, exist_ok=True)
    except OSError:
        return None
    return folder / f"analysis_types-{h.hexdigest()[:20]}.json"


def cached_analysis_types() -> dict:
    """`analysis_types` without importing the analysis modules when the result is in the cache: importing them loads SciPy and
    Numba (about 2 s), which froze the window the first time its analysis schematic opened. The result is the same either way
    (it goes through JSON in both cases)."""
    if _TYPES_MEMO:
        return json.loads(json.dumps(_TYPES_MEMO["value"]))
    path = _types_cache_file()
    value = None
    if path is not None and path.is_file():
        try:
            value = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            value = None
    if not isinstance(value, dict) or "types" not in value:
        value = json.loads(json.dumps(_analysis_types_now()))
        if path is not None:
            from feab import modules
            try:
                modules.write_atomic(path, json.dumps(value))     # a random temporary name: no planted link is followed
            except OSError:
                pass
    _TYPES_MEMO["value"] = value
    return json.loads(json.dumps(value))


def _analysis_types_now() -> dict:
    """`analysis_types` from the analysis modules (imports them)."""
    from feab.analyses import GROUPS, TYPES, group_of, settings_texts, switches_of
    types = {k: {"group": group_of(k), "physics": m.PHYSICS, "settings": dict(m.SETTINGS),
                 "choices": {a: list(b) for a, b in getattr(m, "CHOICES", {}).items()}, "text": list(getattr(m, "TEXT_SETTINGS", ())),
                 "switches": switches_of(m), "inputs": dict(getattr(m, "INPUTS", {})),
                 **dict(zip(("settings_help", "settings_units"), settings_texts(k))),
                 "needs_mesh": not getattr(m, "SOLVES_PROJECT", False), "excitations": sorted(getattr(m, "EXCITATIONS", ())),
                 "extra_features": list(getattr(m, "EXTRA_FEATURES", ())), "probes": bool(getattr(m, "PROBES", False)),
                 **({"shell_basis": m.SHELL_BASIS} if getattr(m, "SHELL_BASIS", "") else {}),
                 "help": _first_sentence(m.__doc__)}
             for k, m in TYPES.items()}
    return {"groups": {g: {"title": t, "types": list(kinds)} for g, (t, kinds) in GROUPS.items()}, "types": types}


def _first_sentence(doc: str | None) -> str:
    """The first sentence of the first paragraph of a docstring, on one line."""
    para = " ".join((doc or "").strip().split("\n\n")[0].split())
    m = re.search(r"\.(\s|$)", para)
    return para[:m.start() + 1] if m else para


@command(readonly=True)
def calculator_kinds(self: Session) -> dict:
    """Schemas of the analytic calculators (section, beam, continuous_beam, curved_beam, column, arc, ring)."""
    return registry.kinds()


@command(readonly=True)
def calculate(self: Session, kind: str, **fields) -> dict:
    """Run an analytic calculator (see `calculator_kinds`); returns results, units, method, validity, self-check."""
    try:
        return registry.calculate(kind, fields)
    except (SchemaError, ValueError) as e:
        raise CommandError(f"calculate {kind}: {e}") from None
    except (ZeroDivisionError, OverflowError):
        raise CommandError(f"calculate {kind}: an input is zero (or far too large) where the formula divides by it; check the "
                           "dimensions, the forces and the coefficients") from None


@command(readonly=True)
def feature_kinds(self: Session, domain: str = "") -> dict:
    """Schemas of the registered features (optionally of one domain: support, load, connection, tool)."""
    return {k: describe(c) for k, c in features(domain or None).items()}


@command(readonly=True)
def list_materials(self: Session, query: str = "", group: str = "", family: str = "") -> dict:
    """The built-in material library (steels, stainless steel, tool steels, cast iron, aluminium, copper alloys, titanium,
    nickel, magnesium, plastics, concrete, glass, timber) in the project units (MPa, t/mm^3, W/(m K), J/(kg K)): per entry
    id, name, group, designation, the source of the values, the properties, the designations by other standards and
    Re / Rm by them. The Czech steels (family 'ČSN') are one entry per grade and state of heat treatment, id 'ČSN 12 050.6'
    (.1 normalized, .3 soft annealed, .6 quenched and tempered ...; `csn` gives the state, the use and the other states).
    `query` = a part of the id, name, group or of a designation by any standard (spaces and diacritics ignored: '12050'),
    `group` = a group name, `family` = 'ČSN' or 'EN' (empty = all). Add an entry to the project with
    add_library_material (or add_material with its properties)."""
    from feab.model.library import library_groups, library_materials, library_note
    return {"note": library_note(), "groups": library_groups(), "materials": library_materials(query, group, family)}


@command(readonly=True)
def compare_materials(self: Session, keys: list[str]) -> dict:
    """Library materials side by side (ids: list_materials): the designations of the nearest grade by EN, W.Nr., CSN, old DIN,
    ASTM / AISI, UNS, JIS and GB, the properties in the project units, and Re / Rm of the equivalent grades by their own
    standards. The equivalents are approximate (nearest grade): check the standard."""
    from feab.model.library import compare_materials as compare
    try:
        return compare(list(keys))
    except KeyError as e:
        raise CommandError(str(e.args[0])) from None
