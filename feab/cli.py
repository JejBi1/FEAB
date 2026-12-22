"""Command line: `python -m feab run project.feab.json [--analysis NAME] [--save-results [PATH]] [--memory-gb GB]`,
`python -m feab pack project.feab.json [-o ZIP]`, `python -m feab version`, `python -m feab commands`, `python -m feab mcp`.

Solving on another computer (docs/guide/en/07_remote.md): `pack` writes the project with its geometry files into one
ZIP; `run` takes that ZIP too (unpacked beside it into a folder of its name). `run` solves the analyses one after another;
a failed analysis does not stop the others (its error is in the output, the exit code is 1). The output is JSON:
{"analyses": {name: summary or {"error": ...}}, "results_file": ...} (an infinite number is null); a project that
cannot be opened gives a message and the exit code 2. `--save-results` writes what
was solved into a results file (`<project>.feabres`, command `save_results`), also when an analysis failed; the window
or the command `load_results` opens it at home. `--memory-gb` caps the memory of the solver (a cluster job gets less
than the free memory of its node). `version` prints the version and the code digest that a results file must match."""
from __future__ import annotations

import argparse
import json
import math
import os
import sys


def _finite(v):
    """`v` for JSON: an infinite or undefined number (a load factor without a load, for example) becomes null."""
    if isinstance(v, dict):
        return {k: _finite(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_finite(x) for x in v]
    return None if isinstance(v, float) and not math.isfinite(v) else v


def _dumps(v) -> str:
    return json.dumps(_finite(v), indent=1, allow_nan=False)


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else list(argv)
    if args[:1] == ["mcp"]:                       # `feab mcp [--transport ...]` = `python -m feab.mcp [...]`
        from feab.mcp.__main__ import main as mcp_main
        return mcp_main(args[1:])
    if args[:1] == ["ui"]:                        # `feab ui [project]` = `python -m feab.ui [project]`
        from feab.ui.__main__ import main as ui_main
        return ui_main(args[1:])
    ap = argparse.ArgumentParser(prog="feab")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="solve the analyses of a project (.feab.json or a project ZIP of 'pack')")
    r.add_argument("project")
    r.add_argument("--analysis", action="append", help="only this analysis (repeatable)")
    r.add_argument("--in-process", action="store_true", help="solve in this process (debugging)")
    r.add_argument("--save-results", nargs="?", const="", default=None, metavar="PATH",
                   help="write the solved results into a results file (default <project>.feabres beside the project)")
    r.add_argument("--memory-gb", type=float, default=None, help="memory budget of the solver in GB (default 80 %% of "
                   "the free memory)")
    k = sub.add_parser("pack", help="pack a project with its geometry files into one ZIP (to solve on another computer)")
    k.add_argument("project")
    k.add_argument("-o", "--output", default="", help="the ZIP (default <project>.feabpack.zip beside the project)")
    sub.add_parser("version", help="the version and the code digest (a results file must come from the same)")
    sub.add_parser("commands", help="list the session commands")
    sub.add_parser("features", help="list the feature schemas")
    sub.add_parser("mcp", help="start the MCP server (options: python -m feab.mcp --help)")
    u = sub.add_parser("ui", help="open the project window (needs the ui extra: PySide6, vtk; the installers bring it)")
    u.add_argument("project", nargs="?")
    a = ap.parse_args(args)
    for k in ("output", "save_results"):          # a path typed on the command line counts from the working folder (the
        if getattr(a, k, None):                    # session counts a relative path from the folder of the project)
            setattr(a, k, os.path.abspath(getattr(a, k)))

    if a.cmd == "version":
        from feab import __version__
        from feab.app.results_file import code_digest
        print(json.dumps({"version": __version__, "code_digest": code_digest(), "python": sys.version.split()[0]}))
        return 0
    from feab.app import CommandError, Session
    from feab.model import SchemaError
    if a.cmd == "commands":
        print(json.dumps(Session.commands(), indent=1))
        return 0
    if a.cmd == "features":
        with Session() as s:
            print(json.dumps(s.run("feature_kinds"), indent=1))
        return 0
    if a.cmd == "pack":
        with Session() as s:
            try:
                s.run("open", path=a.project)
                print(_dumps(s.run("pack_project", path=a.output)))
            except (CommandError, SchemaError, ValueError, OSError) as e:
                print(f"feab pack: {e}", file=sys.stderr)
                return 2
        return 0
    project = a.project
    if project.lower().endswith(".zip"):
        from feab.app.results_file import unpack_project
        try:
            project = str(unpack_project(project))
        except (CommandError, OSError) as e:
            print(f"feab run: {e}", file=sys.stderr)
            return 2
    with Session(in_process=a.in_process) as s:                 # closed at the end: the worker ends, the temporary folder goes
        try:
            s.run("open", path=project)
            if a.memory_gb is not None:
                s.run("set_memory_budget", gb=a.memory_gb)
        except (CommandError, SchemaError, ValueError, OSError) as e:
            print(f"feab run: {e}", file=sys.stderr)
            return 2
        solved, failed = {}, False
        out = {"analyses": solved}
        for an in a.analysis or [x.name for x in s.project.analyses]:
            try:
                solved[an] = s.run("solve", analysis=an)
            except Exception as e:                      # noqa: BLE001 - the other analyses are still solved
                solved[an] = {"error": f"{type(e).__name__}: {e}"}
                failed = True
        if a.save_results is not None:
            try:
                out["results_file"] = s.run("save_results", path=a.save_results)
            except Exception as e:                      # noqa: BLE001
                out["results_file"] = {"error": f"{type(e).__name__}: {e}"}
                failed = True
        print(_dumps(out))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
