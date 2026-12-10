"""Abaqus cross-check (optional FEAB module): DiscreteModel -> Abaqus/Standard input (.inp), the run of a licensed Abaqus
as a separate process, its odb read through `abaqus python` and the comparison with the FEAB results.

Modules: `inp` (writer), `run` (abaqus job / abaqus python), `odb_extract` (runs under the Python of Abaqus, not
imported here), `comparison` (static, modal, heat), `commands` (the session commands, loaded by FEAB through the entry
point group `feab.modules`)."""
