"""Reader of the text files of a GMAT ReportFile (header line with the parameter names, one row per time).

Columns: time `<sat>.ElapsedSecs | ElapsedDays | <system>ModJulian | <system>Gregorian`, position and velocity
`<sat>.<frame>.X ... VZ` [km, km/s] (without a frame: the default of GMAT, EarthMJ2000Eq), quaternion `<sat>.Q1 ... Q4`.
Position relative to the Sun (optional): the same columns in a coordinate system whose name starts with `Sun`.
GMAT counts modified Julian dates from JD 2430000.0 (JD_JAN_5_1941 in GmatConstants.hpp)."""
from __future__ import annotations

import csv
import dataclasses as dc
import math
import re
from datetime import datetime
from pathlib import Path

import numpy as np

JD_OFFSET = 2430000.0
J2000 = datetime(2000, 1, 1, 12)
MONTHS = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")     # not of the system language
_DATE = re.compile(r"(\d{1,2}) ([A-Z][a-z]{2}) (\d{4}) (\d{2}):(\d{2}):(\d{2}(?:[.]\d*)?)")
MAX_ROWS = 2_000_000
SYSTEMS = ("UTC", "A1", "TAI", "TT", "TDB")
VECTOR = {"X": 0, "Y": 1, "Z": 2, "VX": 3, "VY": 4, "VZ": 5}
DEFAULT_FRAME = "EarthMJ2000Eq"


class GmatError(ValueError):
    """The report cannot be read or does not hold what the load needs."""


@dc.dataclass
class Report:
    """The columns of one spacecraft."""

    spacecraft: str
    time: np.ndarray                          # (n,) [s] from the first row
    jd: float | None                          # Julian date of the first row (None: only elapsed times in the file)
    states: dict[str, np.ndarray]             # frame -> (n, 3 or 6) position [km] (and velocity [km/s])
    quaternion: np.ndarray | None             # (n, 4) Q1 ... Q4, Q4 = the scalar part

    @property
    def sun_frame(self) -> str:
        return next((f for f in self.states if f.lower().startswith("sun")), "")


def _jd(text: str) -> float:
    m = _DATE.fullmatch(" ".join(text.split()))
    try:
        d, mon, y, hh, mm, ss = m.groups()                   # seconds as a number: a leap second is 60
        day = datetime(int(y), MONTHS.index(mon) + 1, int(d))
    except (AttributeError, ValueError):
        raise GmatError(f"{text!r} is not a Gregorian date of GMAT (01 Jan 2000 11:59:28.000)") from None
    return 2451545.0 + (day - J2000).total_seconds() / 86400.0 + (int(hh) * 3600 + int(mm) * 60 + float(ss)) / 86400.0


def _table(path: Path) -> tuple[list[str], list[list[str]]]:
    try:
        lines = [x for x in path.read_text(encoding="utf-8-sig", errors="replace").splitlines() if x.strip()]
    except OSError as e:
        raise GmatError(f"the report cannot be read: {e}") from None
    if len(lines) > MAX_ROWS:
        raise GmatError(f"the report has {len(lines)} rows, more than {MAX_ROWS}: use a longer step in GMAT")
    if not lines or not re.search(r"[A-Za-z_]\w*[.]\w+", lines[0]):
        raise GmatError(f"{path.name} does not start with a header of parameter names (ReportFile: WriteHeaders = On)")
    delim = next((d for d in ",;\t" if d in lines[0]), None)
    if delim:
        rows = [[c.strip() for c in row] for row in csv.reader(lines, delimiter=delim)]
        return rows[0], rows[1:]
    head = lines[0].split()                                  # fixed width or spaces: only a Gregorian date holds spaces
    width = [4 if h.endswith("Gregorian") else 1 for h in head]
    rows = []
    for line in lines[1:]:
        tok, row, i = line.split(), [], 0
        for w in width:
            row.append(" ".join(tok[i:i + w]))
            i += w
        rows.append(row if i == len(tok) else tok)
    return head, rows


def read_report(path: str | Path, spacecraft: str = "") -> Report:
    path = Path(path)
    head, rows = _table(path)
    n = len(head)
    rows = [r for r in rows if r != head]                    # the header again: a report that was appended
    bad = next((i for i, r in enumerate(rows, 2) if len(r) != n), None)
    if bad:
        raise GmatError(f"{path.name}: row {bad} has another number of columns than the header ({n})")
    if len(rows) < 2:
        raise GmatError(f"{path.name} has fewer than two rows")
    crafts = list(dict.fromkeys(h.split(".")[0] for h in head if "." in h))
    if not spacecraft and len(crafts) > 1:
        raise GmatError(f"the report holds several objects ({', '.join(crafts)}): give the spacecraft")
    sat = spacecraft or crafts[0]
    if sat not in crafts:
        raise GmatError(f"the report has no columns of {sat!r} (it has {', '.join(crafts)})")
    text = {h.split(".", 1)[1]: [r[i] for r in rows] for i, h in enumerate(head) if h.split(".")[0] == sat and "." in h}

    def numbers(name: str) -> np.ndarray:
        try:
            v = np.array([float(x) for x in text[name]])
        except ValueError:
            raise GmatError(f"{path.name}: the column {sat}.{name} holds a value that is not a number") from None
        if not np.isfinite(v).all():
            raise GmatError(f"{path.name}: the column {sat}.{name} holds a value that is not finite")
        return v

    jd = None
    for s in SYSTEMS:                                        # the scales differ by about a minute: nothing for the Sun
        if f"{s}ModJulian" in text:
            jd = numbers(f"{s}ModJulian") + JD_OFFSET
        elif f"{s}Gregorian" in text:
            jd = np.array([_jd(x) for x in text[f"{s}Gregorian"]])
        if jd is not None:
            break
    if "ElapsedSecs" in text:
        time = numbers("ElapsedSecs")
    elif "ElapsedDays" in text:
        time = numbers("ElapsedDays") * 86400.0
    elif jd is not None:
        time = (jd - jd[0]) * 86400.0
    else:
        raise GmatError(f"the report has no time of {sat}: add {sat}.ElapsedSecs and {sat}.UTCGregorian")
    keep = np.r_[True, np.diff(np.maximum.accumulate(time)) > 1e-4]       # GMAT repeats the time at events
    if (np.diff(time) < -1e-3).any():
        raise GmatError("the times of the report go back: report one propagation per file")
    states: dict[str, dict[int, np.ndarray]] = {}
    for name in text:
        frame, _, comp = name.rpartition(".")
        if comp in VECTOR and "." not in frame:
            states.setdefault(frame or DEFAULT_FRAME, {})[VECTOR[comp]] = numbers(name)[keep]
    full = {f: np.column_stack([c[i] for i in range(6 if set(c) >= set(range(6)) else 3)]) for f, c in states.items() if set(c) >= {0, 1, 2}}
    q = np.column_stack([numbers(f"Q{i}") for i in (1, 2, 3, 4)])[keep] if all(f"Q{i}" in text for i in (1, 2, 3, 4)) else None
    if q is not None and (np.linalg.norm(q, axis=1) < 0.5).any():
        raise GmatError("a quaternion of the report is zero")
    t = time[keep]
    if len(t) < 2 or not math.isfinite(t[-1]):
        raise GmatError(f"{path.name} has fewer than two different times")
    return Report(sat, t - t[0], None if jd is None else float(jd[0]), full, q)
