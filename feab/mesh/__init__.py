"""Mesh: tet10 volume elements and the tri6 faces of the geometry surfaces.

Node order of the tet10 = CalculiX C3D10 (corners 0-3, mid-sides 01 12 20 03 13 23); tri6 = corners 0-2, mid-sides
01 12 20, oriented with the normal out of the element that owns the face. Meshing runs in a child process
(`feab.mesh.worker`) - Gmsh never lives in the session or in the window.
"""
from __future__ import annotations

import dataclasses as dc
import hashlib
import json
import os
import subprocess
import sys
import threading
from pathlib import Path

import numpy as np


class MeshError(RuntimeError):
    pass


@dc.dataclass
class Mesh:
    nodes: np.ndarray            # (n, 3) float64
    tets: np.ndarray             # (m, 10) int64
    tet_part: np.ndarray         # (m,) int32 index into part_names
    part_names: list[str]
    tris: np.ndarray             # (k, 6) int64, outward
    tri_face: np.ndarray         # (k,) int32 geometry face number
    tri_parts: np.ndarray        # (k, 2) int32 part on each side (-1 = outside)
    key: str = ""
    info: dict = dc.field(default_factory=dict)    # report of the mesher (local refinement: surfaces found per selection)

    @property
    def n_nodes(self) -> int:
        return len(self.nodes)

    def save(self, path: str | Path) -> None:
        np.savez(path, nodes=self.nodes, tets=self.tets.astype(np.int32), tet_part=self.tet_part, tris=self.tris.astype(np.int32),
                 tri_face=self.tri_face, tri_parts=self.tri_parts, meta=np.array(json.dumps({"parts": self.part_names, "key": self.key, **self.info})))

    @classmethod
    def load(cls, path: str | Path) -> "Mesh":
        with np.load(path, allow_pickle=False) as z:
            meta = json.loads(str(z["meta"]))
            m = cls(nodes=z["nodes"].astype(np.float64), tets=z["tets"].astype(np.int64), tet_part=z["tet_part"].astype(np.int32),
                    part_names=list(meta["parts"]), tris=z["tris"].astype(np.int64), tri_face=z["tri_face"].astype(np.int32),
                    tri_parts=z["tri_parts"].astype(np.int32), key=meta.get("key", ""),
                    info={k: v for k, v in meta.items() if k not in ("parts", "key")})
        m.check()
        return m

    def check(self) -> None:
        n = len(self.nodes)
        if self.nodes.ndim != 2 or self.nodes.shape[1] != 3 or not np.isfinite(self.nodes).all():
            raise MeshError("mesh: bad node coordinates")
        for name, a, w in (("tets", self.tets, 10), ("tris", self.tris, 6)):
            if a.ndim != 2 or a.shape[1] != w or (a.size and (a.min() < 0 or a.max() >= n)):
                raise MeshError(f"mesh: bad {name}")
        if len(self.tet_part) != len(self.tets) or (len(self.tet_part) and self.tet_part.max() >= len(self.part_names)):
            raise MeshError("mesh: bad part numbers")

    def part_index(self, name: str) -> int:
        try:
            return self.part_names.index(name)
        except ValueError:
            raise MeshError(f"unknown part {name!r} (parts: {', '.join(self.part_names)})") from None

    def summary(self) -> dict:
        out = {"nodes": int(len(self.nodes)), "elements": int(len(self.tets)), "parts": list(self.part_names),
               "faces": int(len(np.unique(self.tri_face))) if len(self.tri_face) else 0}
        if not len(self.tets):                             # surface parts: the tri6 faces are the shell elements
            out["shell_elements"] = int(len(self.tris))
        ref = self.info.get("refinement") or {}
        if ref.get("spheres") or ref.get("face_sizes"):
            out["refinement"] = ref
        return out

    def interface_faces(self, ia: int, ib: int) -> np.ndarray:
        """(k, 6) tri6 faces shared by an element of part ia and an element of part ib, the normal out of ia. Found from the
        element faces, so the interface need not be among the geometry surfaces `tris` (`interface_tri_ids` is)."""
        from feab.mesh.transfer import FACES6, TET_FACES, TET_OPPOSITE, face_keys
        n = len(self.nodes)
        TA, TB = self.tets[self.tet_part == ia], self.tets[self.tet_part == ib]
        if not len(TA) or not len(TB):
            return np.zeros((0, 6), np.int64)
        on = np.zeros(n, bool)                                   # elements at the common nodes only: the faces are theirs
        on[TA] = True
        common = np.zeros(n, bool)
        common[TB[on[TB].any(axis=1)]] = True
        common &= on
        TA, TB = TA[common[TA].any(axis=1)], TB[common[TB].any(axis=1)]
        fa = TA[:, FACES6].reshape(-1, 6)
        hit = np.isin(face_keys(fa, n), face_keys(TB[:, TET_FACES].reshape(-1, 3), n))
        tris, opp = fa[hit], TA[:, TET_OPPOSITE].reshape(-1)[hit]
        x = self.nodes
        nrm = np.cross(x[tris[:, 1]] - x[tris[:, 0]], x[tris[:, 2]] - x[tris[:, 0]])
        flip = np.einsum("ij,ij->i", nrm, x[opp] - x[tris[:, 0]]) > 0
        tris[flip] = tris[flip][:, [0, 2, 1, 5, 4, 3]]
        return tris

    def interface_tri_ids(self, ia: int, ib: int) -> np.ndarray:
        """Indices into `tris` of the geometry surfaces between parts ia and ib (one tri per interface face)."""
        tp = self.tri_parts
        return np.nonzero(((tp[:, 0] == ia) & (tp[:, 1] == ib)) | ((tp[:, 0] == ib) & (tp[:, 1] == ia)))[0]


_STEP_DIGESTS: dict[str, tuple[int, int, bytes]] = {}      # path -> (mtime_ns, size, sha256 of the file)


def _step_digest(path: Path) -> bytes:
    """SHA-256 of a STEP file, read again only when its modification time or size changed."""
    st = path.stat()
    hit = _STEP_DIGESTS.get(str(path))
    if hit is not None and hit[:2] == (st.st_mtime_ns, st.st_size):
        return hit[2]
    d = hashlib.sha256(path.read_bytes()).digest()
    _STEP_DIGESTS[str(path)] = (st.st_mtime_ns, st.st_size, d)
    return d


def mesh_key(geometry: dict, settings: dict, base: Path) -> str:
    h = hashlib.sha256(json.dumps({"g": geometry, "s": settings}, sort_keys=True).encode())
    if geometry.get("kind") == "step":
        h.update(_step_digest(base / geometry["path"]))
    return h.hexdigest()[:20]


_RUNNING: dict[subprocess.Popen, Path] = {}             # mesher children now running -> their work folder
_RUNNING_LOCK = threading.Lock()
_KILLED: set[int] = set()                               # pids of children that `cancel_meshing` ended


def cancel_meshing(under: str | Path | None = None) -> int:
    """Kill the mesher children that run now (only those with a work folder inside `under`, when given): the `generate`
    call of each ends with MeshError "meshing cancelled". Returns how many were killed. Safe to call from any thread."""
    root = Path(under).resolve() if under is not None else None
    with _RUNNING_LOCK:
        hit = [p for p, wd in _RUNNING.items() if root is None or root == wd or root in wd.parents]
        _KILLED.update(p.pid for p in hit)
    for p in hit:
        try:
            p.kill()
        except OSError:
            pass
    return len(hit)


def run_child(module: str, job: Path, workdir: Path, log: Path, cancel=None, cancelled: str = "meshing cancelled") -> int:
    """Run `python -m module job` with its output in `log` and return the exit code. A `cancel` callable that returns True,
    or `cancel_meshing` from another thread, ends it with MeshError(`cancelled`)."""
    root = str(Path(__file__).resolve().parents[2])
    env = dict(os.environ, PYTHONPATH=root + os.pathsep + os.environ.get("PYTHONPATH", ""))
    flags = 0x08000000 if os.name == "nt" else 0            # CREATE_NO_WINDOW
    with open(log, "w", encoding="utf-8") as lf:
        p = subprocess.Popen([sys.executable, "-m", module, str(job)], stdout=lf, stderr=subprocess.STDOUT, env=env,
                             creationflags=flags)
        with _RUNNING_LOCK:
            _RUNNING[p] = workdir.resolve()
        try:
            while True:
                try:
                    rc = p.wait(timeout=0.2)
                    break
                except subprocess.TimeoutExpired:
                    if cancel is not None and cancel():
                        p.kill()
                        p.wait()
                        raise MeshError(cancelled) from None
        finally:
            with _RUNNING_LOCK:
                _RUNNING.pop(p, None)
                killed = p.pid in _KILLED
                _KILLED.discard(p.pid)
    if killed:
        raise MeshError(cancelled)
    return rc


def generate(geometry: dict, settings: dict, base: Path, workdir: Path, cancel=None) -> Mesh:
    """Mesh in a child process; `base` = folder of the project file (relative STEP paths). `cancel` = a callable that
    returns True to stop; `cancel_meshing` stops it from another thread."""
    workdir.mkdir(parents=True, exist_ok=True)
    g = dict(geometry)
    if g.get("kind") == "step":
        p = (base / g["path"]).resolve()
        if not p.is_file():
            raise MeshError(f"STEP file not found: {p}")
        g["path"] = str(p)
    job = workdir / "mesh_job.json"
    out = workdir / "mesh.npz"
    log = workdir / "mesh.log"
    out.unlink(missing_ok=True)
    job.write_text(json.dumps({"geometry": g, "settings": settings, "out": str(out)}), encoding="utf-8")
    rc = run_child("feab.mesh.worker", job, workdir, log, cancel)
    if rc != 0 or not out.is_file():
        tail = log.read_text(encoding="utf-8", errors="replace").strip().splitlines()[-5:]
        raise MeshError("meshing failed: " + (" | ".join(tail) or f"exit code {rc}"))
    m = Mesh.load(out)
    m.key = mesh_key(geometry, settings, base)
    return m
