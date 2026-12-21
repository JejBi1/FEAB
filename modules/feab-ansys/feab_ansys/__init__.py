"""Ansys cross-check (optional FEAB module): DiscreteModel -> Mechanical APDL input, the text files that the input makes
Ansys write, and their comparison with the FEAB results.

Modules: `apdl` (writer), `comparison` (reader and comparison), `commands` (the session commands, loaded by FEAB through
the entry point group `feab.modules`). FEAB does not start Ansys: the user runs the input in a licensed copy.

Ansys and Mechanical APDL are trademarks of ANSYS, Inc. This module is not affiliated with or endorsed by ANSYS, Inc.
and contains no part of its programs."""
