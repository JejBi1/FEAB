"""Standard fasteners: metric thread, heads, nuts, washers, clearance holes, strength classes, weld filler metals.

Tables in `data/fasteners.json` (each with its standard). A size or value that is not in a table is an error
(`FastenerError`), never a silent estimate. Units mm, MPa, 1/K.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from functools import cache
from pathlib import Path

DATA = Path(__file__).with_name("data") / "fasteners.json"


class FastenerError(ValueError):
    """A fastener size, class or dimension that the tables do not have."""


@cache
def tables() -> dict:
    return json.loads(DATA.read_text(encoding="utf-8"))


def size_key(d: float) -> str:
    return f"{float(d):g}"


def _row(table: str, d: float, what: str) -> dict:
    t = tables()[table]
    row = t["rows"].get(size_key(d))
    if row is None:
        have = ", ".join(f"M{k}" for k, v in t["rows"].items() if v is not None)
        raise FastenerError(f"M{d:g}: no {what} in the table of {t['standard']} (sizes: {have}); give the value explicitly")
    return dict(zip(t["columns"], row))


def _value(row: dict, key: str, d: float, what: str) -> float:
    if row.get(key) is None:
        raise FastenerError(f"M{d:g}: {what} '{key}' is not sourced in the table; give the value explicitly")
    return float(row[key])


@dataclass(frozen=True)
class Thread:
    """Metric ISO thread: d nominal, P pitch; d2 pitch diameter, d3 minor (bolt), d1 minor (nut), ds = (d2 + d3) / 2."""
    d: float
    P: float

    @property
    def d2(self) -> float:
        return self.d - 0.649519 * self.P

    @property
    def d3(self) -> float:
        return self.d - 1.226869 * self.P

    @property
    def d1(self) -> float:
        return self.d - 1.082532 * self.P

    @property
    def ds(self) -> float:
        return 0.5 * (self.d2 + self.d3)

    @property
    def As(self) -> float:
        return math.pi / 4 * self.ds ** 2

    @property
    def Ad3(self) -> float:
        return math.pi / 4 * self.d3 ** 2

    @property
    def AN(self) -> float:
        return math.pi / 4 * self.d ** 2


def thread(d: float, P: float | None = None) -> Thread:
    """Thread M d (coarse pitch from ISO 261 unless P is given)."""
    if d <= 0 or (P is not None and P <= 0):
        raise FastenerError(f"thread M{d:g}: d and P must be positive")
    if P is None:
        P = tables()["pitch"]["rows"].get(size_key(d))
        if P is None:
            raise FastenerError(f"M{d:g} is not in the coarse thread table (ISO 261); give the pitch P")
    return Thread(float(d), float(P))


def head(d: float, kind: str = "hex") -> dict:
    """Head dimensions {dw, k, s[, dk], l_SK}; l_SK = substitute head length for the bolt compliance (VDI 2230:
    0.5 d hexagon, 0.4 d socket)."""
    if kind == "socket":
        r = _row("socket_head", d, "socket head (ISO 4762)")
        return {**r, "dw": _value(r, "dw", d, "ISO 4762"), "l_SK": 0.4 * d}
    if kind == "hex":
        r = _row("hex_head", d, "hexagon head (ISO 4014/4017)")
        return {**r, "dw": _value(r, "dw", d, "ISO 4017"), "l_SK": 0.5 * d}
    raise FastenerError(f"unknown head {kind!r} (hex, socket)")


def nut(d: float) -> dict:
    """Hexagon nut ISO 4032: {m, s, dw}."""
    m = _value(_row("nut", d, "nut (ISO 4032)"), "m", d, "ISO 4032")
    h = _row("hex_head", d, "nut width across flats")
    return {"m": m, "s": _value(h, "s", d, "ISO 4032"), "dw": _value(h, "dw", d, "ISO 4032")}


def washer(d: float) -> dict:
    return _row("washer", d, "washer (ISO 7089)")


def clearance(d: float, fit: str = "medium") -> float:
    """Clearance hole ISO 273 (fine, medium, coarse)."""
    r = _row("clearance", d, "clearance hole (ISO 273)")
    if fit not in r:
        raise FastenerError(f"unknown clearance fit {fit!r} (fine, medium, coarse)")
    return float(r[fit])


def clearance_class(d: float, hole: float, tol: float = 0.02) -> str:
    """ISO 273 class of a hole: fine, medium, coarse, or 'smaller than fine' / 'larger than coarse'."""
    r = _row("clearance", d, "clearance hole (ISO 273)")
    if hole < r["fine"] - tol:
        return "smaller than fine"
    for k in ("fine", "medium", "coarse"):
        if hole <= r[k] + tol:
            return k
    return "larger than coarse"


@dataclass(frozen=True)
class BoltMaterial:
    """Bolt material: minimum Rm and Rp0.2 [MPa], E [MPa], alpha [1/K], tau_B / Rm; fub, fyb of EN 1993-1-8 (None =
    not a class of EN 1993-1-8 table 3.1)."""
    name: str
    Rm: float
    Rp02: float
    E: float
    alpha: float
    tau_ratio: float
    fub: float | None = None
    fyb: float | None = None
    standard: str = "user"

    @property
    def is_class(self) -> bool:
        return self.standard.startswith("ISO")

    @property
    def stainless(self) -> bool:
        return self.standard == "ISO 3506-1"


def strength_class(name: str, d: float = 10.0) -> BoltMaterial:
    """ISO 898-1 / ISO 3506-1 class; 8.8 has a higher minimum above d = 16 mm."""
    n = name.strip().upper().replace(",", ".")
    t = tables()["classes"]
    key = "8.8@d>16" if n == "8.8" and d > 16 else n
    if key not in t["rows"]:
        known = ", ".join(k for k in t["rows"] if "@" not in k)
        raise FastenerError(f"unknown strength class {name!r} (known: {known}); give a custom bolt material instead")
    r = dict(zip(t["columns"], t["rows"][key]))
    return BoltMaterial(n, r["Rm"], r["Rp02"], r["E"], r["alpha"], r["tau_ratio"], r["fub"], r["fyb"], r["standard"])


def custom_material(Rm: float, Rp02: float, E: float, alpha: float, tau_ratio: float = 0.6, name: str = "custom") -> BoltMaterial:
    """A bolt material outside ISO 898-1 / 3506-1 (A286, titanium, Inconel ...): the values are the user's."""
    if min(Rm, Rp02, E) <= 0 or Rp02 > Rm or not 0 < tau_ratio <= 1:
        raise FastenerError(f"custom bolt material {name!r}: need 0 < Rp0.2 <= Rm, E > 0, 0 < tau_B/Rm <= 1")
    return BoltMaterial(name, float(Rm), float(Rp02), float(E), float(alpha), float(tau_ratio))


def filler(name: str) -> tuple[float, float, str] | None:
    """Weld filler metal (Re, Rm, source) by name or a unique part of it ("G 42", "ER70S-6", "316LSi"); None = unknown."""
    rows = tables()["fillers"]["rows"]
    key = name.strip().upper().replace(" ", "")
    if not key:
        return None
    hits = [v for k, v in rows.items() if key in k.upper().replace(" ", "")]
    return tuple(hits[0]) if len(hits) == 1 else None
