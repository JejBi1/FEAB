"""Session commands of the Nastran cross-check: `export_bdf` and `compare_op2`. FEAB loads this module through the entry
point group `feab.modules` (`feab.app.extensions`) when the package feab-nastran is installed; every front end (window,
MCP server, command line) then has the commands. The cross-check code is imported inside the commands, so the start of
FEAB (the MCP server) stays light."""
from __future__ import annotations

import hashlib
import shutil
from pathlib import Path

from feab.app.session import CommandError, Session, command, on_snapshot


def _model(self: Session, analysis: str, cmd: str, solve: bool):
    """(analysis, discrete model, own results or None) of a static / modal analysis."""
    a = self.project.analysis(analysis)
    if a.type not in ("static", "modal"):
        raise CommandError(f"{cmd}: no Nastran export / comparison for {a.type!r} yet (static, modal)")
    if a.links:
        raise CommandError(f"{cmd}: an analysis with linked inputs (prestress) is not exported yet")
    if solve:
        self.solve(analysis)
    else:
        for name in self.solve_order(analysis)[:-1]:            # the sources (a heat analysis of a temperature field)
            self._solve_one(name)
    return a, self._discrete(a), (self.results(analysis) if solve else None)


@command
@on_snapshot
def export_bdf(self: Session, analysis: str, path: str, modes: int = 0) -> dict:
    """Write the discrete model of a static (SOL 101) or modal (SOL 103) analysis as a Nastran bulk data file for NX /
    Simcenter Nastran, MSC Nastran or MYSTRAN: the same nodes, tet10 elements, materials, supports, consistent nodal
    forces and temperatures as the own solution (GRID = node + 1, CTETRA = element + 1, units mm t s N MPa). `modes`
    of a modal analysis: 0 = its setting, plus 6 for a free body (rigid-body modes). Returns what was written."""
    import feab_nastran as nastran
    a, dm, _ = _model(self, analysis, "export_bdf", solve=False)
    if a.type == "modal" and modes <= 0:
        modes = int(float(a.settings.get("modes", 10))) + (0 if dm.fixed.any() else 6)
    p = Path(path)
    p = (p if p.is_absolute() else self.base / p).resolve()
    p.parent.mkdir(parents=True, exist_ok=True)
    try:
        return nastran.write_bdf(dm, p, a.type, modes=max(int(modes), 1), title=a.name)
    except nastran.BdfError as e:
        raise CommandError(f"export_bdf: {e}") from None


@command
@on_snapshot
def compare_op2(self: Session, analysis: str, path: str = "", mode: str = "nx", tol: dict | None = None,
                keep_files: bool = False) -> dict:
    """Compare the own results of a static or modal analysis with Nastran results in an OP2 file (NX / Simcenter
    Nastran, MSC, MYSTRAN; needs the package pyNastran): displacements, support reactions, frequencies, MAC matrix with
    mode pairing; stresses informative only. The same mesh (an exported BDF) is matched by GRID id or by coordinates,
    another mesh by interpolation to its grids. `path` '' = export the BDF, run MYSTRAN (FEAB_MYSTRAN, tools/mystran,
    PATH) and compare its OP2. `mode` 'nx' | 'msc' (pyNastran reader), `tol` = limits of the verdict."""
    import feab_nastran as nastran
    a, dm, own = _model(self, analysis, "compare_op2", solve=True)
    try:
        if path:
            p = Path(path)
            op = nastran.read_op2(p if p.is_absolute() else self.base / p, mode=mode)
            return nastran.compare(dm, own, a.type, op, tol)
        wd = self.workdir / f"mystran_{hashlib.sha256(a.name.encode()).hexdigest()[:8]}"
        shutil.rmtree(wd, ignore_errors=True)
        wd.mkdir(parents=True)
        try:
            modes = len(own.frequencies) if a.type == "modal" else 0
            nastran.write_bdf(dm, wd / "feab.bdf", a.type, modes=max(modes, 1), title=a.name)
            run = nastran.run_mystran(wd / "feab.bdf")
            out = nastran.compare(dm, own, a.type, nastran.read_op2(run["op2"], mode=mode), tol)
            out["mystran"] = {"exe": run["exe"], "seconds": run["seconds"]}
            if keep_files:
                out["workdir"] = str(wd)
            return out
        finally:
            if not keep_files:
                shutil.rmtree(wd, ignore_errors=True)
    except (nastran.BdfError, nastran.Op2Error, nastran.MystranError) as e:
        raise CommandError(f"compare_op2: {e}") from None
