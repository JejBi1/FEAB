"""Nastran cross-check (optional FEAB module): DiscreteModel -> bulk data file (.bdf) for NX / Simcenter Nastran, MSC
Nastran or MYSTRAN, and Nastran results (.op2) -> a comparison with the FEAB results.

The BDF writer needs nothing but numpy. Reading an OP2 needs the package pyNastran (BSD-3); it is imported only inside
`op2` when a file is read, and a clear message names the install command when it is missing.

Modules: `bdf` (writer), `shell` (the shell deck), `response` (the frequency response deck), `extras` (the parts outside the mesh), `op2` (reader, node matching), `comparison` (static and
modal comparison), `run` (MYSTRAN as a separate process), `commands` (the session commands). The names below are imported on first use (PEP 562), so loading the commands at the
start of FEAB imports nothing heavy.

`MODULE` describes the module for FEAB (`feab.modules`), `window` its tools in the window."""
from __future__ import annotations

import importlib

from feab.modules import Module

MODULE = Module(name="feab-nastran", title="Nastran: export of the bulk data, comparison with an OP2 file, MYSTRAN runs",
                titles={"cs": "Nastran: export vstupu BDF, porovnání se souborem OP2, výpočty v MYSTRAN"},
                commands=("feab_nastran.commands",),
                window="feab_nastran.window")

_WHERE = {"BdfError": "bdf", "real16": "bdf", "text": "bdf", "write_bdf": "bdf",
          "TOLERANCES": "comparison", "compare": "comparison", "compare_modal": "comparison", "compare_static": "comparison",
          "Op2Data": "op2", "Op2Error": "op2", "PyNastranMissing": "op2", "node_map": "op2", "read_op2": "op2",
          "MystranError": "run", "find_mystran": "run", "run_mystran": "run"}
_MODULES = ("bdf", "shell", "response", "extras", "comparison", "op2", "run", "commands")
__all__ = sorted(_WHERE)


def __getattr__(name: str):
    if name in _WHERE:
        return getattr(importlib.import_module(f"feab_nastran.{_WHERE[name]}"), name)
    if name in _MODULES:
        return importlib.import_module(f"feab_nastran.{name}")
    raise AttributeError(f"module 'feab_nastran' has no attribute {name!r}")
