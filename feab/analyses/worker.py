"""Compute worker process: `python -m feab.analyses.worker`, kept by the session for all its solves.

Reads one job folder per line on stdin (discrete.npz + job.json), assembles, factorizes and recovers in ONE memory,
writes results.npz (or error.json) and answers the line "done" on stdout. A separate process because the direct solver
ends the process when memory runs out, and a cancel is a kill of the process tree: the session and the window survive
both (the next solve starts a new worker). The matrix never leaves this process. The analyses of one session on the
same model share the stiffness, the mass and the symbolic analysis of the factor (`feab.kernel.cache`).
"""
from __future__ import annotations

import json
import os
import sys
import traceback
from pathlib import Path


def run(d: Path) -> None:
    from feab.kernel import cache
    job = json.loads((d / "job.json").read_text(encoding="utf-8"))
    try:
        from feab.analyses import TYPES
        from feab.discrete import DiscreteModel
        print(f"stage: load the model ({job.get('type', '')})", flush=True)         # the window shows the last "stage:" line
        dm = DiscreteModel.load(d / "discrete.npz")
        print(f"stage: solve {dm.info['type']} ({len(dm.nodes)} nodes, {dm.ncomp * len(dm.nodes)} DOF)", flush=True)
        res = TYPES[dm.info["type"]].solve(dm, budget_gb=job.get("budget_gb"), precision=job.get("precision", "auto"),
                                       threads=int(job.get("threads", 0)))
        if cache.hits and isinstance(getattr(res, "info", None), dict):
            res.info["reused"] = sorted(set(cache.hits))
        print("stage: save the results", flush=True)
        res.save(d / "results.npz")
    except Exception as e:
        (d / "error.json").write_text(json.dumps({"type": type(e).__name__, "message": str(e), "trace": traceback.format_exc()}),
                                      encoding="utf-8")
    finally:
        cache.end_job()


def _warmup() -> None:
    """Load cached Numba kernels before the first job arrives (overlaps with meshing in the UI)."""
    import numpy as np
    from feab.kernel.assembly import assemble
    from feab.kernel.recovery import recover
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1],
                      [0.5, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0], [0, 0, 0.5], [0.5, 0, 0.5], [0, 0.5, 0.5]], float)
    tets = np.arange(10, dtype=np.int64).reshape(1, 10)
    mat_of = np.zeros(1, dtype=np.int64)
    Ctab = np.eye(6)[None, :, :]
    free = np.ones(30, bool)
    free[:3] = False
    assemble(nodes, tets, mat_of, Ctab, free, np.zeros(30))
    recover(nodes, tets, mat_of, Ctab, np.zeros((30, 1)))


def main() -> int:
    from feab.kernel import cache
    cache.enabled = True
    reply = os.fdopen(os.dup(1), "w", encoding="utf-8")     # the answers; any other output (also native) goes to stderr
    os.dup2(2, 1)
    sys.stdout = sys.stderr
    import feab.analyses  # noqa: F401  (imported before the first job: started at the first mesh, this overlaps it)
    _warmup()
    for line in sys.stdin:
        run(Path(line.strip()))
        print("done", file=reply, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
