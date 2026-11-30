"""Command line: `python -m feab run project.feab.json [--analysis NAME]`, `python -m feab commands`, `python -m feab mcp`."""
from __future__ import annotations

import argparse
import json
import sys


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
    r = sub.add_parser("run", help="solve the analyses of a project")
    r.add_argument("project")
    r.add_argument("--analysis", action="append", help="only this analysis (repeatable)")
    r.add_argument("--in-process", action="store_true", help="solve in this process (debugging)")
    sub.add_parser("commands", help="list the session commands")
    sub.add_parser("features", help="list the feature schemas")
    sub.add_parser("mcp", help="start the MCP server (options: python -m feab.mcp --help)")
    u = sub.add_parser("ui", help="open the project window (needs feab[ui])")
    u.add_argument("project", nargs="?")
    a = ap.parse_args(args)

    from feab.app import Session
    if a.cmd == "commands":
        print(json.dumps(Session.commands(), indent=1))
        return 0
    if a.cmd == "features":
        with Session() as s:
            print(json.dumps(s.run("feature_kinds"), indent=1))
        return 0
    with Session(in_process=a.in_process) as s:                 # closed at the end: the worker ends, the temporary folder goes
        s.run("open", path=a.project)
        out = {}
        for an in a.analysis or [x.name for x in s.project.analyses]:
            out[an] = s.run("solve", analysis=an)
        print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
