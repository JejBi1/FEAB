"""Orbit data of GMAT (NASA General Mission Analysis Tool) for the thermal analyses of FEAB (optional FEAB module).

Modules: `reader` (the text file of a GMAT ReportFile -> columns), `orbit` (time, position, Sun, eclipse and attitude ->
the orbit in the axes of the model; pure numpy / scipy), `commands` (the session commands, loaded by FEAB through the entry
point group `feab.modules`). The result is an ordinary `orbit_load` of FEAB: the project does not need this module.
The module reads files only. It does not contain or start GMAT."""
