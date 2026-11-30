"""EN rolled and hollow profiles: dimension tables in `data/profiles_en.json` (each family with its standard), name parser.

Canonical names use a decimal point and "x": "IPE 200", "HEB 300", "UPN 200", "L 50x5", "L 100x50x6", "CHS 60.3x4",
"SHS 100x5", "RHS 120x60x4", "SHS 100x5 HF" (hot-finished, EN 10210-2). The parser also accepts "×", "*", a decimal
comma, missing spaces, "HE 200 B", "U 200" (= UPN), "Ø" and the suffixes "EN 10210" / "EN 10219" / "CF".
Tubes outside the series are computed from their dimensions (with a note in `source`); I, U and L sections must be in
the tables (their fillet radii are not known otherwise).
"""
from __future__ import annotations

import copy
import json
import re
from functools import lru_cache
from pathlib import Path

from feab.analytic import shapes
from feab.analytic.section import SectionError, SectionProps, num

DATA = Path(__file__).with_name("data") / "profiles_en.json"
_NUM = r"(\d+(?:\.\d+)?)"


@lru_cache(maxsize=1)
def _tables() -> dict:
    """{family: (info, {key tuple: dims tuple})}, hot-finished variants of SHS / RHS added."""
    fams = json.loads(DATA.read_text(encoding="utf-8"))["families"]
    out = {}
    for name, f in fams.items():
        k = len(f["key"])
        rows = {tuple(float(v) for v in r[:k]): tuple(float(v) for v in r[k:]) for r in f["rows"]}
        out[name] = (f, rows)
        hot = f.get("hot_finished")
        if hot:
            sub = {key: d for key, d in rows.items() if min(key[:-1]) >= hot["min_size"]}
            out[f"{name} HF"] = ({**f, "title": f["title"].replace("EN 10219, cold-formed", "EN 10210, hot-finished"),
                                  "standard": hot["standard"]}, sub)
    return out


def _name(fam: str, key: tuple) -> str:
    base = fam.removesuffix(" HF")
    if base in ("L", "LU"):
        return "L " + "x".join(num(v) for v in key)
    if len(key) == 1:
        return f"{fam} {num(key[0])}"
    return f"{base} " + "x".join(num(v) for v in key) + (" HF" if fam.endswith(" HF") else "")


def families() -> dict[str, list[str]]:
    """{family title: [profile names]}."""
    return {f["title"]: [_name(fam, k) for k in rows] for fam, (f, rows) in _tables().items()}


def _parse(text: str) -> tuple[str, tuple]:
    """Text -> (family, key). SectionError when the notation is not understood."""
    s = re.sub(r"\s+", "", str(text).upper().replace(",", ".").replace("×", "X").replace("*", "X").replace("Ø", ""))
    hot = False
    for pat, is_hot in ((r"(EN)?10210(-2)?|HF$|\(HF\)", True), (r"(EN)?10219(-2)?|CF$|\(CF\)", False)):
        m = re.search(pat, s)
        if m:
            hot = hot or is_hot
            s = s[:m.start()] + s[m.end():]
    s = s.strip("-/()")
    if m := re.fullmatch(r"(IPE|HEA|HEB|HEM|UPE|UPN|U)" + _NUM, s):
        return ("UPN" if m[1] == "U" else m[1]), (float(m[2]),)
    if m := re.fullmatch(r"HE" + _NUM + r"(A|B|M)", s):
        return "HE" + m[2], (float(m[1]),)
    if m := re.fullmatch(r"L" + _NUM + "X" + _NUM + "(?:X" + _NUM + ")?", s):
        a, b = float(m[1]), float(m[2])
        if m[3] is None:
            return "L", (a, b)
        t = float(m[3])
        return ("L", (a, t)) if a == b else ("LU", (max(a, b), min(a, b), t))
    if m := re.fullmatch(r"CHS" + _NUM + "X" + _NUM, s):
        return "CHS", (float(m[1]), float(m[2]))
    if m := re.fullmatch(r"(SHS|RHS)" + _NUM + "X" + _NUM + "(?:X" + _NUM + ")?", s):
        a, b = float(m[2]), float(m[3])
        key = (a, b) if m[4] is None else (max(a, b), min(a, b), float(m[4]))
        if len(key) == 3 and key[0] == key[1]:
            key = (key[0], key[2])
        return ("SHS" if len(key) == 2 else "RHS") + (" HF" if hot else ""), key
    raise SectionError(f"unknown section {text!r}")


def _build(fam: str, key: tuple) -> SectionProps:
    info, rows = _tables()[fam]
    name, src = _name(fam, key), info["standard"]
    dims = rows.get(key)
    if fam in ("CHS", "SHS", "RHS", "SHS HF", "RHS HF"):
        if dims is None:
            src += "; dimension outside the series of the standard, computed from the dimensions"
        if fam == "CHS":
            return shapes.tube(*key, name=name, source=src, fab="hot/cold")
        h, b, t = (key[0], key[0], key[1]) if len(key) == 2 else key
        return shapes.rhs(h, t, b, fab="hot" if fam.endswith("HF") else "cold", name=name, source=src)
    if dims is None:
        sizes = [_name(fam, k) for k in rows]
        raise SectionError(f"{name} is not in the {info['title']} table ({sizes[0]} ... {sizes[-1]}); "
                           "give the shape parameters instead")
    if fam in ("L", "LU"):
        a, b, t = (key[0], key[0], key[1]) if fam == "L" else key
        return shapes.angle(a, t, b, dims[0], dims[0] / 2, name=name, source=src, fab="rolled")
    if fam == "UPE":
        return shapes.channel(*dims, name=name, source=src, fab="rolled")
    if fam == "UPN":
        h, b, tw, tf, r1, r2 = dims
        slope, tf_y = (0.08, b / 2) if h <= 300 else (0.05, tw + (b - tw) / 2)     # DIN 1026-1
        return shapes.channel(h, b, tw, tf, r1, slope=slope, r2=r2, tf_y=tf_y, name=name, source=src, fab="rolled")
    return shapes.i_section(*dims, name=name, source=src, fab="rolled")


@lru_cache(maxsize=1024)
def _cached(fam: str, key: tuple) -> SectionProps:
    return _build(fam, key)


def get(name: str) -> SectionProps:
    """Section by profile name (a copy)."""
    return copy.deepcopy(_cached(*_parse(name)))


def canonical(name: str) -> str:
    """Canonical profile name ("ipe200" -> "IPE 200", "CHS 60,3×4" -> "CHS 60.3x4")."""
    return _name(*_parse(name))
