"""Abaqus cross-check (optional FEAB module): DiscreteModel -> Abaqus/Standard input (.inp), the run of a licensed Abaqus
as a separate process, its odb read through `abaqus python` and the comparison with the FEAB results.

Modules: `inp` (writer), `run` (abaqus job / abaqus python), `odb_extract` (runs under the Python of Abaqus, not
imported here), `comparison` (static, modal, heat), `commands` (the session commands, loaded by FEAB through the entry
point group `feab.modules`).

Abaqus and SIMULIA are trademarks of Dassault Systemes or its subsidiaries. This module is not affiliated with or
endorsed by Dassault Systemes and contains no part of Abaqus; it writes the input file format and starts a copy of
Abaqus that the user has installed and licensed. Results of such runs stay with the user (examples/abaqus/results is
ignored by git)."""
