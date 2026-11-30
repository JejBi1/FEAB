"""Loading of the plugins: every module of the package `feab_plugins` registers its features when imported."""
from __future__ import annotations

import importlib
import pkgutil

_loaded = False


def load() -> None:
    global _loaded
    if _loaded:
        return
    _loaded = True
    import feab_plugins
    for m in pkgutil.iter_modules(feab_plugins.__path__):
        importlib.import_module(f"feab_plugins.{m.name}")
