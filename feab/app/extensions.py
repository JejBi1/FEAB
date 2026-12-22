"""Command modules of the packages that sit above the application.

`feab.app` may not import upwards (`tests/test_layers.py`), but some commands need what lives above it: the `report` command
draws with the viewer's scene (`feab.ui.scene`), so its module is `feab.report.command`. Such a module registers its commands
with `@command` when it is imported; this list is where the application names them, and `feab.app` imports them by name at the end of
its own import. Whoever has a `Session` therefore has every command (window, MCP server, command line, tests) without
importing the upper package itself. A module is listed here only when it is above `app` in the layer order; the layer test
checks that, and that no other code reaches a higher layer through `importlib`.

The commands of the optional modules (`feab.modules`) are loaded after the own ones."""
from __future__ import annotations

import importlib

from feab import modules

EXTENSIONS: tuple[str, ...] = ("feab.report.command",)


def load() -> None:
    for name in EXTENSIONS:
        importlib.import_module(name)
    modules.load("commands")
