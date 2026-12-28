"""Parametric study: the watched results of a set of design points, each point = the project with some of its fields
changed (the command `parametric_study`).

Parameters are paths into the JSON of the project: dot-separated keys, a list element by its name or by its index in
brackets, e.g. `materials[Steel].E`, `mesh.size`, `shell_thickness.Panel`, `analyses[Static].settings.modes`,
`analyses[Static].cases[Tip].loads[0].F[2]`. Watched values are paths into the result summary of an analysis:
`<analysis>:<path>`, e.g. `Static:cases.Tip.max_displacement_mm`, `Modes:modes[0].frequency_Hz` (whatever `summary`
returns). The design points are the grid of all combinations of the parameter values (`mode` 'grid') or the values
taken together (`mode` 'zip': every list has the same length), or the explicit `points`.

Every point is solved in this session with the changed project (the meshes and results of equal inputs are reused: the
caches are keyed by the inputs); the project is restored afterwards, also after an error. A point that fails (an invalid
value, a solver error) gets its error in the table and the study goes on.
"""
from __future__ import annotations

import csv
import itertools
import json
import re
from typing import Any

from feab.app.results_api import csv_cell
from feab.app.session import CommandError, Session, command
from feab.model.project import Project
from feab.model.schema import SchemaError

_TOKEN = re.compile(r"([^.\[\]]+)|\[([^\]]+)\]")
MAX_POINTS = 1000


def _tokens(path: str) -> list[str]:
    out = [a or b for a, b in _TOKEN.findall(path)]
    if not out:
        raise CommandError(f"parametric_study: empty path {path!r}")
    return out


def _step(obj: Any, tok: str, path: str, create: bool = False) -> tuple[Any, Any]:
    """(container, key) of one step of a path: a dict key, a list index or the element with that name."""
    if isinstance(obj, dict):
        if tok not in obj and not create:
            raise CommandError(f"{path!r}: no key {tok!r} (keys: {', '.join(map(str, obj)) or 'none'})")
        return obj, tok
    if isinstance(obj, list):
        if re.fullmatch(r"-?\d+", tok):
            i = int(tok)
            if not -len(obj) <= i < len(obj):
                raise CommandError(f"{path!r}: index {i} outside the list of {len(obj)}")
            return obj, i
        for i, x in enumerate(obj):
            if isinstance(x, dict) and x.get("name") == tok:
                return obj, i
        raise CommandError(f"{path!r}: no element named {tok!r}")
    raise CommandError(f"{path!r}: {tok!r} goes into a value, not into a group")


def get_path(data: Any, path: str) -> Any:
    obj = data
    for tok in _tokens(path):
        c, k = _step(obj, tok, path)
        obj = c[k]
    return obj


def set_path(data: Any, path: str, value: Any) -> None:
    toks = _tokens(path)
    obj = data
    for tok in toks[:-1]:
        c, k = _step(obj, tok, path)
        obj = c[k]
    c, k = _step(obj, toks[-1], path, create=isinstance(obj, dict))
    c[k] = value


def design_points(parameters: dict[str, list], mode: str, points: list[dict] | None) -> list[dict]:
    if points:
        return [dict(p) for p in points]
    if not parameters:
        raise CommandError("parametric_study: give parameters (path -> values) or points")
    names = list(parameters)
    vals = [list(v) if isinstance(v, (list, tuple)) else [v] for v in parameters.values()]
    if mode == "grid":
        combos = list(itertools.product(*vals))
    elif mode == "zip":
        if len({len(v) for v in vals}) != 1:
            raise CommandError("parametric_study: mode 'zip' needs value lists of one length")
        combos = list(zip(*vals))
    else:
        raise CommandError(f"parametric_study: unknown mode {mode!r} (grid, zip)")
    return [dict(zip(names, c)) for c in combos]


@command
def parametric_study(self: Session, watch: list[str], parameters: dict | None = None, mode: str = "grid",
                     points: list[dict] | None = None, csv_path: str = "") -> dict:
    """Solve the project for a set of design points and tabulate watched results. `parameters` = {path in the project JSON:
    [values]} (e.g. {"materials[Steel].E": [200000, 210000], "mesh.size": [5, 3]}), combined as a grid (`mode` 'grid') or
    together ('zip'), or explicit `points` [{path: value}]; `watch` = ["<analysis>:<path in its summary>"] (e.g.
    "Static:cases.Tip.max_displacement_mm"). Returns the table (one row per point: the parameter values, the watched values,
    an error if the point failed) and writes it as CSV to `csv_path` (relative to the project folder) when given. The project
    is the same afterwards."""
    if not watch:
        raise CommandError("parametric_study: give the watched values ('<analysis>:<path in its summary>')")
    targets = []
    for w in watch:
        name, _, path = str(w).partition(":")
        if not path:
            raise CommandError(f"parametric_study: watched value {w!r} is not '<analysis>:<path>'")
        self.project.analysis(name)
        targets.append((w, name, path))
    f = self.output_path(csv_path, (".csv",), "parametric_study") if csv_path else None   # before anything is solved
    pts = design_points(parameters or {}, mode, points)
    if len(pts) > MAX_POINTS:
        raise CommandError(f"parametric_study: {len(pts)} design points (at most {MAX_POINTS})")
    base_json = self.project.to_json()
    base = json.loads(base_json)
    from feab.analyses import TYPES                           # here: the window and the MCP server start without the solvers
    for a in base.get("analyses", []):                        # a setting left on its default is not in the project: it can be varied too
        known = getattr(TYPES.get(a.get("type")), "SETTINGS", {})
        a["settings"] = {**known, **a.get("settings", {})}
    for p in pts:                                             # every path must exist before anything is solved
        for path in p:
            set_path(json.loads(base_json), path, get_path(base, path))
    rows = []
    try:
        for i, p in enumerate(pts):
            self.check_stop()
            row: dict[str, Any] = {"point": i + 1, **p}
            try:
                data = json.loads(base_json)
                for path, v in p.items():
                    set_path(data, path, v)
                self.project = Project.from_json(json.dumps(data))
                summaries = {}
                for w, name, path in targets:
                    if name not in summaries:
                        self.solve(name)
                        summaries[name] = self.run("summary", analysis=name)
                    row[w] = get_path(summaries[name], path)
            except (CommandError, SchemaError, ValueError, RuntimeError) as e:
                row["error"] = str(e)
            rows.append(row)
    finally:
        self.project = Project.from_json(base_json)
    out = {"points": len(rows), "failed": sum("error" in r for r in rows),
           "columns": list(dict.fromkeys([k for p in pts for k in p] + list(watch))), "rows": rows}
    if f is not None:
        f.parent.mkdir(parents=True, exist_ok=True)
        cols = ["point", *out["columns"], "error"]
        with f.open("w", newline="", encoding="utf-8-sig") as fh:
            wr = csv.writer(fh)
            wr.writerow([csv_cell(c) for c in cols])        # names of the project: no formula, no line break
            for r in rows:
                wr.writerow([csv_cell(json.dumps(v) if isinstance(v, (list, dict)) else v) for v in (r.get(c, "") for c in cols)])
        out["csv"] = str(f)
    return out
