"""Readers of the CalculiX output: .frd (ASCII result blocks) and .dat (printed node values, eigenvalue table).

.frd: a result block is a header ' 100C' (NUMSTP = mode number for *FREQUENCY), a line ' -4  NAME  ncomp', component
lines ' -5', value lines ' -1' (+ ' -2' continuations) and ' -3' at the end. The values are FIXED columns of 12
characters (E12.5 = 6 significant digits; neighbouring numbers can touch, '1.2E+02-4.5E+01'), so they are cut by
position, never split at spaces. The width of the node number follows from the line length.

.dat: *NODE PRINT writes blocks ' displacements (vx,vy,vz) for set NALL and time ...' / ' forces (fx,fy,fz) ...'
with 7 significant digits (better than the .frd); the eigenvalue table of *FREQUENCY lists the mode number, the
eigenvalue and the frequency (rad/time and cycles/time).
"""
from __future__ import annotations

import dataclasses as dc
import re
from pathlib import Path

import numpy as np

from feab.backends.calculix.deck import DeckError

W = 12                                           # width of a value in the .frd


@dc.dataclass
class Block:
    name: str                                    # DISP, STRESS, FORC, ...
    components: list[str]
    numstp: int                                  # mode number (*FREQUENCY) or increment
    time: float
    node_ids: np.ndarray                         # (k,) 1-based
    values: np.ndarray                           # (k, ncomp)


def _numbers(rows: list[str], start: int, nval: int) -> np.ndarray:
    """Fixed columns of width W from `start` -> (len(rows), nval) float."""
    out = np.empty((len(rows), nval))
    if rows and all(len(r) == len(rows[0]) for r in rows) and len(rows[0]) >= start + W * nval:
        raw = np.frombuffer("".join(rows).encode("latin-1"), dtype=np.uint8).reshape(len(rows), len(rows[0]))
        return _columns(raw, start, nval)
    for i, r in enumerate(rows):
        out[i] = [float(r[start + W * j:start + W * (j + 1)]) for j in range(nval)]
    return out


_POW10 = 10.0 ** np.arange(23)                   # exact doubles
_MANT = np.array([100000, 10000, 1000, 100, 10, 1], np.int64)
_MANT_AT = [1, 3, 4, 5, 6, 7]                    # d.ddddd of ' d.dddddE+ee'


def _e125(c: np.ndarray) -> np.ndarray:
    """(rows, 12) characters of E12.5 numbers (' 1.23456E+02') -> float64, equal to float() of the text: the mantissa as
    an integer (< 2**53) times or over an exact power of ten is one correctly rounded operation. Anything else (another
    layout, exponents beyond +-22) is converted by the text route."""
    d = c[:, _MANT_AT].astype(np.int64) - 48
    e = c[:, 10:12].astype(np.int64) - 48
    ok = ((d >= 0) & (d <= 9)).all(axis=1) & ((e >= 0) & (e <= 9)).all(axis=1)
    ok &= (c[:, 2] == 46) & (c[:, 8] == 69) & ((c[:, 0] == 32) | (c[:, 0] == 45))
    ok &= (c[:, 9] == 43) | (c[:, 9] == 45)
    k = (e[:, 0] * 10 + e[:, 1]) * np.where(c[:, 9] == 45, -1, 1) - 5
    ok &= np.abs(k) <= 22
    m = (d @ _MANT).astype(np.float64)
    p = _POW10[np.minimum(np.abs(k), 22)]
    v = np.where(k >= 0, m * p, m / p)
    v = np.where(c[:, 0] == 45, -v, v)
    if not ok.all():
        bad = ~ok
        v[bad] = c[bad].copy().view(f"S{W}").ravel().astype(np.float64)
    return v


def _columns(raw: np.ndarray, start: int, nval: int) -> np.ndarray:
    """(rows, line length) characters -> the `nval` fixed columns of width W from `start` as floats."""
    out = np.empty((len(raw), nval))
    for j in range(nval):
        a = start + W * j
        out[:, j] = _e125(raw[:, a:a + W])
    return out


def _integers(c: np.ndarray) -> np.ndarray:
    """(rows, width) characters of right-aligned integers -> int64 (as int() of the text)."""
    wid = c.shape[1]
    sp = c == 32
    dg = c - 48
    if ((c >= 48) & (c <= 57) | sp).all() and not sp[:, -1].any() and (np.diff(sp.view(np.int8), axis=1) <= 0).all():
        return np.where(sp, 0, dg).astype(np.int64) @ (10 ** np.arange(wid - 1, -1, -1, dtype=np.int64))
    return c.copy().view(f"S{wid}").ravel().astype(np.int64)


def _block_values(lines: list[str], nval: int) -> tuple[np.ndarray, np.ndarray]:
    """' -1' (and ' -2') lines -> node ids, values. The node width = line length - 3 - 12 x values on the line."""
    first = [ln for ln in lines if ln.startswith(" -1")]
    if not first:
        return np.zeros(0, np.int64), np.zeros((0, nval))
    n1 = min(nval, 6)
    wid = len(first[0]) - 3 - W * n1
    if wid < 1:
        raise ValueError(f"unexpected .frd value line {first[0]!r}")
    if len(first) == len(lines):                 # no continuation lines (<= 6 components)
        ids = np.array([int(ln[3:3 + wid]) for ln in first], np.int64)
        return ids, _numbers(first, 3 + wid, n1)
    ids, rows = [], []
    for ln in lines:
        if ln.startswith(" -1"):
            ids.append(int(ln[3:3 + wid]))
            k = min(nval, (len(ln) - 3 - wid) // W)
            rows.append([float(ln[3 + wid + W * j:3 + wid + W * (j + 1)]) for j in range(k)])
        elif ln.startswith(" -2") and rows:
            k = min(nval - len(rows[-1]), (len(ln) - 3 - wid) // W)
            rows[-1].extend(float(ln[3 + wid + W * j:3 + wid + W * (j + 1)]) for j in range(k))
    vals = np.array([r + [0.0] * (nval - len(r)) for r in rows], np.float64)
    return np.array(ids, np.int64), vals


def uniform_lines(body: str) -> np.ndarray | None:
    """The lines of `body` as a (lines, length + 1) character array when they all have one length and end in a newline,
    else None (the caller then reads line by line)."""
    k = body.find("\n")
    if k < 0:
        return None
    rows = len(body) // (k + 1)
    if rows * (k + 1) != len(body) or body.count("\n") != rows:
        return None
    raw = np.frombuffer(body.encode("latin-1"), dtype=np.uint8).reshape(rows, k + 1)
    return raw if (raw[:, k] == 10).all() else None


def _fast_values(body: str, nval: int) -> tuple[np.ndarray, np.ndarray] | None:
    """The values of a result block of ' -1' lines only (<= 6 components) in one piece, or None for anything else."""
    raw = uniform_lines(body)
    if raw is None or body.count("\n -1") != len(raw) - 1 or not body.startswith(" -1"):
        return None
    L = raw.shape[1] - 1
    n1 = min(nval, 6)
    wid = L - 3 - W * n1
    if wid < 1 or n1 < nval:
        return None
    return _integers(raw[:, 3:3 + wid]), _columns(raw, 3 + wid, n1)


_BLOCK = re.compile(r"^ *(2C|3C|100C)", re.M)


def read_text(path: str | Path) -> str:
    return Path(path).read_text(encoding="latin-1")


def iter_blocks(txt: str):
    """(kind, header line, body) of every node ('2C'), element ('3C') and result ('100C') block of the text of an .frd;
    the body = the lines between the header and the ' -3' line that ends the block (without it)."""
    n, pos = len(txt), 0
    while True:
        m = _BLOCK.search(txt, pos)
        if m is None:
            return
        eol = txt.find("\n", m.end())
        if eol < 0:
            eol = n
        b0 = min(eol + 1, n)
        if txt.startswith(" -3", b0):
            b1 = b0
        else:
            k = txt.find("\n -3", b0)
            b1 = n if k < 0 else k + 1
        e = txt.find("\n", b1)
        pos = n if e < 0 else e + 1
        yield m.group(1), txt[m.start():eol], txt[b0:b1]


def parse_frd(txt: str, names=None, label: str = "") -> list[Block]:
    """The nodal result blocks of the text of an ASCII .frd in file order (only those named in `names` when it is given)."""
    out: list[Block] = []
    for kind, ln, body in iter_blocks(txt):
        if kind != "100C":
            continue
        try:
            time = float(ln[12:24])
        except ValueError:
            time = 0.0
        try:
            numstp = int(ln[58:63])
        except ValueError:
            numstp = 0
        p, end = 0, len(body)
        k = body.find("\n")
        head = body[:k if k >= 0 else None].split()
        if not head or head[0] != "-4":
            raise ValueError(f"{label}: no ' -4' line after a result header")
        name, ncomp = head[1], int(head[2])
        p = end if k < 0 else k + 1
        comps = []
        while body.startswith(" -5", p):
            k = body.find("\n", p)
            comps.append(body[p:k if k >= 0 else None].split()[1])
            p = end if k < 0 else k + 1
        if names is not None and name not in names:
            continue
        rest = body[p:]
        nval = sum(1 for c in comps if c != "ALL") or ncomp
        fast = _fast_values(rest, nval) if "\n -5" not in rest else None
        if fast is None:
            data = []
            for line in rest.splitlines():
                if line.startswith(" -5"):
                    comps.append(line.split()[1])
                elif line.startswith((" -1", " -2")):
                    data.append(line)
            nval = sum(1 for c in comps if c != "ALL") or ncomp
            fast = _block_values(data, nval)
        out.append(Block(name, comps[:nval], numstp, time, *fast))
    return out


def read_frd(path: str | Path, names=None) -> list[Block]:
    """All nodal result blocks of an ASCII .frd in file order (only those named in `names` when it is given)."""
    return parse_frd(read_text(path), names, str(path))


def blocks(path: str | Path, name: str) -> list[Block]:
    return read_frd(path, (name,))


def nodal(block, n: int, ncomp: int | None = None) -> np.ndarray:
    """A .frd Block or a .dat block of `read_dat_nodes` as a full (n, ncomp) array of the nodes 1..n (missing nodes zero)."""
    ids, vals = (block.node_ids, block.values) if hasattr(block, "node_ids") else block[1:]
    ncomp = vals.shape[1] if ncomp is None else ncomp
    out = np.zeros((n, ncomp))
    ok = (ids >= 1) & (ids <= n)
    out[ids[ok] - 1] = vals[ok, :ncomp]
    return out


_HEAD = re.compile(r"^[ \t]*(displacements|forces)[ \t]*\(.*?\)[ \t]*for set[ \t]+(\S+)[ \t]+and time[ \t]+(\S+)", re.I | re.M)
_BLANK = re.compile(r"\n[ \t]*(?:\n|\Z)")
_WHITE = re.compile(r"\s*")


def _dat_rows(region: str) -> tuple[np.ndarray, np.ndarray, int]:
    """The lines 'node x y z' of a printed block (up to its blank line) -> ids, (k, 3) values and the number of characters
    read: a line of fewer than 4 numbers, or of text, ends the block."""
    if not region:
        return np.zeros(0, np.int64), np.zeros((0, 3)), 0
    try:
        arr = np.array(region.replace("D", "E").split(), dtype=np.float64)
        if arr.size == 4 * (region.count("\n") + 1):
            arr = arr.reshape(-1, 4)
            ids = arr[:, 0].astype(np.int64)
            if (ids == arr[:, 0]).all():
                return ids, arr[:, 1:].copy(), len(region)
    except ValueError:
        pass
    ids, rows, used = [], [], 0
    for ln in region.splitlines(keepends=True):
        p = ln.split()
        if len(p) < 4:
            break
        try:
            row = [float(x.replace("D", "E")) for x in p[1:4]]
            ids.append(int(p[0]))
        except ValueError:
            break
        rows.append(row)
        used += len(ln)
    return np.array(ids, np.int64), np.array(rows, np.float64).reshape(-1, 3), used


def parse_dat_nodes(txt: str, kinds=("displacements", "forces")) -> dict[str, list[tuple[float, np.ndarray, np.ndarray]]]:
    """The *NODE PRINT blocks of the text of a .dat, by kind, each in file order: [(time, node ids, (k, 3) values)]."""
    out: dict[str, list] = {k: [] for k in kinds}
    n, pos = len(txt), 0
    while True:
        m = _HEAD.search(txt, pos)
        if m is None:
            return out
        pos = m.end()
        kind = m.group(1).lower()
        if kind not in out:
            continue
        eol = txt.find("\n", pos)
        q = _WHITE.match(txt, n if eol < 0 else eol + 1).end()
        e = _BLANK.search(txt, q)
        region = txt[q:n if e is None else e.start()]
        ids, vals, used = _dat_rows(region)
        pos = q + used
        out[kind].append((float(m.group(3).replace("D", "E")), ids, vals))


_EL_HEAD = re.compile(r"^[ \t]*stresses[ \t]*\(elem, integ\.pnt\.[^)]*\)[ \t]*for set[ \t]+(\S+)[ \t]+and time[ \t]+(\S+)",
                      re.I | re.M)


def read_dat_element_stresses(path: str | Path) -> list[dict[int, np.ndarray]]:
    """The *EL PRINT blocks of the stresses (S) of a .dat in file order (one per step): {element id: (k, 6) xx yy zz xy xz yz
    at its integration points in the printed order}."""
    txt = read_text(path)
    out, pos, n = [], 0, len(txt)
    while True:
        m = _EL_HEAD.search(txt, pos)
        if m is None:
            return out
        eol = txt.find("\n", m.end())
        q = _WHITE.match(txt, n if eol < 0 else eol + 1).end()
        e = _BLANK.search(txt, q)
        region = txt[q:n if e is None else e.start()]
        pos = q + len(region)
        rows = [ln.split()[:8] for ln in region.splitlines() if ln.strip()]
        a = np.array([[float(v.replace("D", "E")) for v in r] for r in rows if len(r) == 8]).reshape(-1, 8)
        el = a[:, 0].astype(np.int64)
        order = np.lexsort((a[:, 1], el))
        el, a = el[order], a[order]
        cut = np.nonzero(np.diff(el))[0] + 1
        out.append({int(g[0, 0]): g[:, 2:8].copy() for g in np.split(a, cut) if len(g)})


def read_dat_blocks(path: str | Path, kinds=("displacements", "forces")) -> dict[str, list[tuple[float, np.ndarray, np.ndarray]]]:
    """*NODE PRINT blocks of the kinds ('displacements', 'forces') of a .dat, read once: {kind: [(time, node ids, (k, 3) values)]}."""
    return parse_dat_nodes(read_text(path), tuple(kinds))


def read_dat_nodes(path: str | Path, what: str) -> list[tuple[float, np.ndarray, np.ndarray]]:
    """*NODE PRINT blocks of `what` ('displacements' | 'forces') in file order: [(time, node ids, (k, 3) values)]."""
    return read_dat_blocks(path, (what,))[what]


_NUM = r"[-+]?\d+\.?\d*(?:[EeDd][-+]?\d+)?"


def _after(txt: str, k: int):
    """The lines of `txt` after the line that holds the position k, one by one (no list of all the lines)."""
    n = len(txt)
    e = txt.find("\n", k)
    while e >= 0:
        s = e + 1
        if s >= n:
            return
        e = txt.find("\n", s)
        yield txt[s:n if e < 0 else e]


def read_eigenvalues(path: str | Path) -> list[tuple[int, float, float]]:
    """Rows of the last eigenvalue table: (mode number, eigenvalue [(rad/s)^2], frequency [Hz]).

    CalculiX leaves the modes with a negative eigenvalue out of this table (rigid modes of a free body) while it numbers
    the .frd mode blocks consecutively; the r-th .frd block belongs to the r-th row of this table."""
    txt = read_text(path)
    k = txt.rfind("E I G E N V A L U E   O U T P U T")
    if k < 0:
        raise ValueError(f"{path}: no eigenvalue table")
    rows = []
    started = False
    for ln in _after(txt, k):
        nums = re.findall(_NUM, ln)
        if len(nums) >= 4 and re.match(r"^\s*\d+\s", ln):
            started = True
            v = [float(x.replace("D", "E")) for x in nums[:4]]
            rows.append((int(v[0]), v[1], v[3]))
        elif started and ln.strip():
            break
    return rows


def mode_table(path: str | Path, title: str) -> np.ndarray:
    """Rows (mode, 6 values) of a *FREQUENCY table of the .dat ('P A R T I C I P A T I O N   F A C T O R S', 'E F F E C T I V E
    M O D A L   M A S S'), or the one row of 'T O T A L   E F F E C T I V E   M A S S' -> (k, 6)."""
    txt = read_text(path)
    k = txt.rfind(title)
    if k < 0:
        raise DeckError(f"{path}: no table {title.replace('  ', '_').replace(' ', '')}")
    rows = []
    for ln in _after(txt, k):
        nums = [float(x.replace("D", "E")) for x in re.findall(_NUM, ln)]
        if len(nums) == 7 and re.match(r"^\s*\d+\s", ln):
            rows.append(nums[1:])
        elif len(nums) == 6 and title.startswith("T O T A L"):
            return np.array([nums])
        elif rows and not ln.strip():
            break
    return np.array(rows).reshape(-1, 6)


def read_dat_all(path: str | Path, n: int, count: int, kinds=("displacements", "forces")) -> list[np.ndarray]:
    """One (n, 3, count) array per kind: the *NODE PRINT blocks of `kinds` ('displacements' | 'forces') of the nodes, the
    .dat read once."""
    blocks = read_dat_blocks(path, kinds)
    out = []
    for what in kinds:
        if len(blocks[what]) < count:
            raise DeckError(f"{path}: {len(blocks[what])} {what} block(s), {count} expected")
        out.append(np.stack([nodal(b, n) for b in blocks[what][:count]], axis=-1))
    return out


def read_dat(path: str | Path, what: str, n: int, count: int) -> np.ndarray:
    """(n, 3, count) of the *NODE PRINT blocks `what` ('displacements' | 'forces') of the nodes."""
    return read_dat_all(path, n, count, (what,))[0]
