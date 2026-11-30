"""Reuse of assembled matrices between the analyses that one compute worker solves (`feab.analyses.worker`).

`memo(kind, inputs, make)` returns the value made earlier from the same inputs (a content digest of the arrays), else
`make()`. One entry per kind: a miss drops the old entry BEFORE the new one is made, so a changed model never holds two
matrices. An entry stays until its kind gets other inputs or the cache outgrows its memory limit (`limit_bytes`: half of
the memory that is free for the worker plus the cache; the entries that the last job did not use go first, the least
recently used first), so a post-processing job in between (fatigue, response spectrum) does not cost the stiffness, the mass
and the symbolic analysis of the factor. A stored value is read-only (`flags.writeable = False` on its arrays): a caller
that wants to change it makes a copy, writing into it is an error, so a hit needs no check of the value. Off (no store)
outside the worker, so the main process never holds a matrix.
"""
from __future__ import annotations

import dataclasses as dc
import hashlib
import weakref

import numpy as np
import scipy.sparse as sp

enabled = False
MAX_FRACTION = 0.5                                     # of the memory that is free for the worker (free + cached)
_store: dict[str, tuple[str, object]] = {}             # kind -> (key of the inputs, value); the order is the use order (oldest first)
_used: set[str] = set()
hits: list[str] = []                                   # kinds reused in this job
_frozen: dict[int, list] = {}                          # id of a stored (read-only) array -> [weak reference, its digest or None]


def _array_digest(p) -> bytes:
    """Content digest of one array. That of a stored array is made once (it is read-only, so it cannot change): the pattern
    and the matrix of a hit are inputs of the next kinds (the mass) and need no second pass over their bytes."""
    ent = None
    if isinstance(p, np.ndarray) and not p.flags.writeable:
        ent = _frozen.get(id(p))
        if ent is not None and ent[0]() is not p:
            ent = None
        if ent is not None and ent[1] is not None:
            return ent[1]
    a = np.ascontiguousarray(p)
    h = hashlib.sha256()
    h.update(f"{a.dtype}{a.shape}".encode())
    h.update(a.view(np.uint8).ravel())
    d = h.digest()
    if ent is not None:
        ent[1] = d
    return d


def _digest(*parts) -> str:
    h = hashlib.sha256()
    for p in parts:
        if isinstance(p, (tuple, list)):
            h.update(_digest(*p).encode())
        elif isinstance(p, np.ndarray) or np.isscalar(p):
            h.update(_array_digest(p))
    return h.hexdigest()


def _freeze(v) -> None:
    """Make the arrays inside a value read-only (an array, its tuples, lists, dicts and dataclass fields)."""
    if isinstance(v, np.ndarray):
        v.flags.writeable = False
        _frozen[id(v)] = [weakref.ref(v), None]
    elif sp.issparse(v):
        for name in ("data", "indices", "indptr", "row", "col"):
            if isinstance(getattr(v, name, None), np.ndarray):
                _freeze(getattr(v, name))
    elif isinstance(v, (tuple, list)):
        for x in v:
            _freeze(x)
    elif isinstance(v, dict):
        for x in v.values():
            _freeze(x)
    elif dc.is_dataclass(v) and not isinstance(v, type):
        for f in dc.fields(v):
            _freeze(getattr(v, f.name))


def nbytes(v) -> int:
    """Memory of the arrays inside a value (and `heap_bytes` of an object that reports it, e.g. a symbolic analysis)."""
    if isinstance(v, np.ndarray):
        return int(v.nbytes)
    if sp.issparse(v):
        return sum(nbytes(getattr(v, name)) for name in ("data", "indices", "indptr", "row", "col") if hasattr(v, name))
    if isinstance(v, (tuple, list)):
        return sum(nbytes(x) for x in v)
    if isinstance(v, dict):
        return sum(nbytes(x) for x in v.values())
    if dc.is_dataclass(v) and not isinstance(v, type):
        return sum(nbytes(getattr(v, f.name)) for f in dc.fields(v))
    h = getattr(v, "heap_bytes", 0)
    return int(h) if isinstance(h, (int, np.integer)) else 0


def size() -> int:
    """Bytes held by the cache."""
    return sum(nbytes(v) for _, v in _store.values())


def limit_bytes() -> int | None:
    """The most the cache may hold: MAX_FRACTION of the available memory plus what the cache holds itself (None: unknown)."""
    try:
        import psutil
        return int(MAX_FRACTION * (psutil.virtual_memory().available + size()))
    except Exception:
        return None


def trim() -> None:
    """Drop entries while the cache is over its limit: the kinds not used in this job first, the least recently used first."""
    lim = limit_bytes()
    if lim is None:
        return
    for kinds in ([k for k in _store if k not in _used], [k for k in _store if k in _used]):
        for k in kinds:
            if size() <= lim:
                return
            del _store[k]


def release(keep: tuple[str, ...] = ()) -> None:
    """Drop every entry (except the kinds `keep`): the planning of a factorization that does not fit the free memory
    uses it before it settles for a lower precision."""
    for k in [k for k in _store if k not in keep]:
        del _store[k]


def memo(kind: str, inputs: tuple, make):
    if not enabled:
        return make()
    key = _digest(*inputs)
    _used.add(kind)
    old = _store.pop(kind, None)
    if old is not None and old[0] == key:
        _store[kind] = old                             # re-inserted: the most recently used
        hits.append(kind)
        return old[1]
    del old
    trim()
    value = make()
    _freeze(value)
    _store[kind] = (key, value)
    return value


def end_job() -> None:
    trim()
    for i in [i for i, ent in _frozen.items() if ent[0]() is None]:      # arrays that were dropped
        del _frozen[i]
    _used.clear()
    hits.clear()
