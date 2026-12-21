"""Loading of the plugins: every module of the package `feab_plugins` registers its features when imported. The basic ones
(`FIRST`) come first, so their kinds lead the lists of the window (a new support starts as a fixed one).

Optional modules (separate packages, `modules/` and `feab.app.extensions`) bring features of their own: they name the
module that registers them in the entry point group `GROUP` of their pyproject.toml, and `load` imports it after the own
plugins (in every process, the compute worker too). A module that fails to import is skipped with a warning; a project that
uses one of its features then says which module is missing (`missing_module_hint`)."""
from __future__ import annotations

import importlib
import pkgutil
import warnings
from importlib.metadata import entry_points

_loaded = False
FIRST = ("structural", "thermal")
GROUP = "feab.features"
# feature kinds of the optional modules of FEAB: the package to install when a project uses one and the module is missing
MODULE_KINDS = {"orbit_load": "feab-space"}


def load() -> None:
    global _loaded
    if _loaded:
        return
    _loaded = True
    import feab_plugins
    names = [m.name for m in pkgutil.iter_modules(feab_plugins.__path__)]
    for name in [*(n for n in FIRST if n in names), *(n for n in names if n not in FIRST)]:
        importlib.import_module(f"feab_plugins.{name}")
    for ep in entry_points(group=GROUP):
        try:
            ep.load()
        except Exception as e:                       # a broken optional module must not stop FEAB
            warnings.warn(f"optional FEAB module {ep.name!r} ({ep.value}) not loaded: {e}", stacklevel=2)


def missing_module_hint(kind: str) -> str:
    """' (it belongs to the optional module X, which is not installed: ...)' for a kind of `MODULE_KINDS`, else ''."""
    pkg = MODULE_KINDS.get(kind)
    return (f"; it belongs to the optional module {pkg}, which is not installed here: install it "
            f"(pip install -e modules/{pkg}, or the installer with that module) and open the project again") if pkg else ""
