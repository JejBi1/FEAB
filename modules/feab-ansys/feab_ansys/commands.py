"""Session commands of the Ansys cross-check: `export_ansys` and `compare_ansys`. FEAB loads this module through the entry
point group `feab.modules` when the package feab-ansys is installed. The code is imported inside the commands, so the
start of FEAB stays light."""
from __future__ import annotations

from pathlib import Path

from feab.app.session import CommandError, Session, command, on_snapshot

KINDS = {"static": "static", "shell_static": "static", "modal": "modal", "shell_modal": "modal", "heat": "heat"}


def _model(self: Session, analysis: str, cmd: str, solve: bool):
    """(analysis, discrete model, own results or None); the sources (a heat analysis of a temperature field) come first."""
    a = self.project.analysis(analysis)
    if a.type not in KINDS:
        raise CommandError(f"{cmd}: no Ansys input for {a.type!r} yet ({', '.join(KINDS)})")
    if a.links:
        raise CommandError(f"{cmd}: an analysis with linked inputs (prestress) is not written yet")
    if solve:
        self.solve(analysis)
    else:
        for name in self.solve_order(analysis)[:-1]:
            self._solve_one(name)
    return a, self._discrete(a), (self.results(analysis) if solve else None)


def _path(self: Session, path: str) -> Path:
    p = Path(path)
    return (p if p.is_absolute() else self.base / p).resolve()


@command(tet10=True)
@on_snapshot
def export_ansys(self: Session, analysis: str, path: str, modes: int = 0) -> dict:
    """Write the discrete model of a static, modal, shell_static, shell_modal or steady heat analysis as an input file of
    Ansys Mechanical APDL: the same nodes, elements (SOLID187 / SHELL281, heat: SOLID87 / SHELL132 / SURF152), materials,
    supports, nodal loads and temperatures as the own solution. Run it in a new folder in your licensed Ansys (File > Read
    Input from, or a batch run); it writes the text files that compare_ansys reads. `modes` of a modal analysis: 0 = its
    setting, plus 6 for a free body. Returns what was written."""
    from feab_ansys import apdl
    a, dm, _ = _model(self, analysis, "export_ansys", solve=False)
    p = _path(self, path)
    p.parent.mkdir(parents=True, exist_ok=True)
    try:
        if KINDS[a.type] == "static":
            out = apdl.write_static(dm, p, title=a.name)
        elif KINDS[a.type] == "heat":
            out = apdl.write_heat(dm, p, title=a.name)
        else:
            out = apdl.write_modal(dm, p, modes or int(float(a.settings.get("modes", 10))) + (0 if dm.fixed.any() else 6), title=a.name)
    except apdl.ApdlError as e:
        raise CommandError(f"export_ansys: {e}") from None
    return {"path": str(p), **out}


@command(tet10=True)
@on_snapshot
def compare_ansys(self: Session, analysis: str, folder: str, tol: dict | None = None) -> dict:
    """Compare the own results of an analysis with the text files (feab_*.txt) that the input of export_ansys made Ansys
    write into `folder`: displacements, von Mises stress and reactions; frequencies and MAC; temperatures. tol: other
    limits of the relative differences (U, von_mises, reactions, frequency, mac, T). Results of another state of the model
    are refused."""
    from feab_ansys import apdl, comparison
    a, dm, own = _model(self, analysis, "compare_ansys", solve=True)
    compare = {"static": comparison.compare_static, "modal": comparison.compare_modal, "heat": comparison.compare_heat}[KINDS[a.type]]
    try:
        out = compare(own, dm, _path(self, folder), tol)
    except (comparison.ResultError, apdl.ApdlError) as e:
        raise CommandError(f"compare_ansys: {e}") from None
    return {"backend": "ansys", "type": a.type, **out}
