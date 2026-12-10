"""Session commands of the Abaqus cross-check: `export_abaqus` and `compare_abaqus`. FEAB loads this module through the
entry point group `feab.modules` when the package feab-abaqus is installed. The cross-check code is imported inside the
commands, so the start of FEAB stays light."""
from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

from feab.app.session import CommandError, Session, command, on_snapshot

KINDS = {"static": "static", "modal": "modal", "heat": "heat", "transient_heat": "transient_heat"}


def _transient(a, dm) -> dict:
    s = {**dm.info.get("settings", {}), **a.settings}
    if float(s.get("theta", 1.0)) != 1.0:
        raise CommandError("compare_abaqus: Abaqus integrates transient heat by backward Euler; set theta = 1")
    return {"dt": float(s["dt"]), "end": float(s["end_time"]), "T0": float(s.get("initial_temperature", 20.0))}


def _model(self: Session, analysis: str, cmd: str, solve: bool):
    """(analysis, discrete model, own results or None); the sources (a heat analysis of a temperature field) are solved
    first, so the model is the one the own solution used (as feab-nastran)."""
    a = self.project.analysis(analysis)
    if a.type not in KINDS:
        raise CommandError(f"{cmd}: no Abaqus input for {a.type!r} yet ({', '.join(KINDS)})")
    if a.links:
        raise CommandError(f"{cmd}: an analysis with linked inputs is not written yet")
    if solve:
        self.solve(analysis)
    else:
        for name in self.solve_order(analysis)[:-1]:
            self._solve_one(name)
    return a, self._discrete(a), (self.results(analysis) if solve else None)


@command(tet10=True)
@on_snapshot
def export_abaqus(self: Session, analysis: str, path: str, modes: int = 0) -> dict:
    """Write the discrete model of a static, modal, heat or transient_heat analysis as an Abaqus/Standard input file: the
    same nodes, C3D10 / DC3D10 elements, materials, supports, consistent nodal loads (heat: films on the element faces)
    and temperatures as the own solution (node = FEAB node + 1, units of FEAB: mm t s N MPa; heat in mW). Returns what
    was written."""
    from feab_abaqus import inp
    a, dm, _ = _model(self, analysis, "export_abaqus", solve=False)
    p = Path(path)
    p = (p if p.is_absolute() else self.base / p).resolve()
    p.parent.mkdir(parents=True, exist_ok=True)
    try:
        if a.type == "static":
            return inp.write_static(dm, p, title=a.name)
        if a.type == "modal":
            modes = modes or int(float(a.settings.get("modes", 10))) + (0 if dm.fixed.any() else 6)   # + rigid modes
            return inp.write_modal(dm, p, modes, title=a.name)
        return inp.write_heat(dm, p, title=a.name, transient=_transient(a, dm) if a.type == "transient_heat" else None)
    except inp.InpError as e:
        raise CommandError(f"export_abaqus: {e}") from None


@command(tet10=True)
@on_snapshot
def compare_abaqus(self: Session, analysis: str, cpus: int = 1, keep_files: bool = True, tol: dict | None = None) -> dict:
    """Solve the same discrete model of a static, modal, heat or transient_heat analysis in Abaqus/Standard (a separate
    licensed program) and report the largest relative differences against the own results: displacements, von Mises
    stress and reactions; frequencies and MAC; temperatures. The work folder abaqus_<hash> of the project keeps the input,
    the odb and the extracted arrays (`keep_files`)."""
    from feab_abaqus import comparison as C
    from feab_abaqus.run import AbaqusError
    a, dm, own = _model(self, analysis, "compare_abaqus", solve=True)
    wd = self.workdir / f"abaqus_{hashlib.sha1(a.name.encode()).hexdigest()[:8]}"
    try:
        if a.type == "static":
            abq = C.solve_static(dm, wd, title=a.name, cpus=cpus)
            out = C.compare_static(own, abq, dm, tol)
        elif a.type == "modal":
            abq = C.solve_modal(dm, wd, len(own.frequencies), title=a.name, cpus=cpus)
            out = C.compare_modal(own, abq, tol)
        else:
            tr = _transient(a, dm) if a.type == "transient_heat" else None
            abq = C.solve_heat(dm, wd, title=a.name, transient=tr, cpus=cpus)
            out = C.compare_heat(own, abq, tol)
    except (AbaqusError, C.inp.InpError) as e:
        raise CommandError(f"compare_abaqus: {e}") from None
    finally:
        if not keep_files:
            shutil.rmtree(wd, ignore_errors=True)
    info = abq["info"] if isinstance(abq, dict) else abq.info
    out = {"backend": "abaqus", "type": a.type, **out, "seconds": info["run"]["seconds"]}
    if keep_files:
        out["workdir"] = str(wd)
    json.dumps(out)
    return out
