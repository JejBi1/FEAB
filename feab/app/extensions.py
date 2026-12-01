"""Command modules of the packages that sit above the application.

`feab.app` may not import upwards (`tests/test_layers.py`), but some commands need what lives above it: the `report` command
draws with the viewer's scene (`feab.ui.scene`), so its module is `feab.report.command`. Such a module registers its commands
with `@command` when it is imported; this list is where the application names them, and `feab.app` imports them by name at the end of
its own import. Whoever has a `Session` therefore has every command (window, MCP server, command line, tests) without
importing the upper package itself. A module is listed here only when it is above `app` in the layer order; the layer test
checks that, and that no other code reaches a higher layer through `importlib`.

Optional modules (separate packages, installed only by who needs them, for example `feab-nastran` in `modules/`) name their
command modules in the entry point group `feab.modules` of their pyproject.toml; `load` imports them after the own ones. A
module that fails to import is skipped with a warning (FEAB works without it)."""
from __future__ import annotations

import importlib
import warnings
from importlib.metadata import entry_points

EXTENSIONS: tuple[str, ...] = ("feab.report.command",)
GROUP = "feab.modules"


def optional_modules() -> list[str]:
    """The installed optional modules: 'name (module)' of the entry points of `GROUP`."""
    return [f"{ep.name} ({ep.value})" for ep in entry_points(group=GROUP)]


def load() -> None:
    for name in EXTENSIONS:
        importlib.import_module(name)
    for ep in entry_points(group=GROUP):
        try:
            ep.load()
        except Exception as e:                       # a broken optional module must not stop FEAB
            warnings.warn(f"optional FEAB module {ep.name!r} ({ep.value}) not loaded: {e}", stacklevel=2)
