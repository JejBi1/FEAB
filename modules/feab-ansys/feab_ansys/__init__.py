"""Ansys cross-check (optional FEAB module): DiscreteModel -> Mechanical APDL input, the text files that the input makes
Ansys write, and their comparison with the FEAB results.

Modules: `apdl` (writer), `comparison` (reader and comparison), `commands` (the session commands). FEAB does not start Ansys: the user runs the input in a licensed copy.

Ansys and Mechanical APDL are trademarks of ANSYS, Inc. This module is not affiliated with or endorsed by ANSYS, Inc.
and contains no part of its programs.

`MODULE` describes the module for FEAB (`feab.modules`), `window` its tools in the window."""
from __future__ import annotations

from feab.modules import Module

MODULE = Module(name="feab-ansys", title="Ansys: export of the APDL input, comparison with its results",
                titles={"cs": "Ansys: export vstupu APDL, porovnání s jeho výsledky"},
                commands=("feab_ansys.commands",), window="feab_ansys.window")
