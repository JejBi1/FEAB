"""Loading of the plugins: every module of the package `feab_plugins` registers its features when imported. The basic ones
(`FIRST`) come first, so their kinds lead the lists of the window (a new support starts as a fixed one). The features of the
optional modules (`feab.modules`) come after them, in every process, the compute worker too."""
from __future__ import annotations

import importlib
import pkgutil

from feab import modules

_loaded = False
FIRST = ("structural", "thermal")


def load() -> None:
    global _loaded
    if _loaded:
        return
    _loaded = True
    import feab_plugins
    names = [m.name for m in pkgutil.iter_modules(feab_plugins.__path__)]
    for name in [*(n for n in FIRST if n in names), *(n for n in names if n not in FIRST)]:
        importlib.import_module(f"feab_plugins.{name}")
    modules.load("features")
