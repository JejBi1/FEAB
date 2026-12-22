"""FEAB - finite element program built from one model, linked analyses and features as plugins.

Package map (imports only go downwards in this list; `tests/test_layers.py` checks it):

    feab.model      data only: project, materials, selections, analyses, feature schemas
    feab.analytic   closed-form calculations: sections, EN profiles, beams, curved bars, buckling; calculators
    feab.mesh       Gmsh in a child process -> Mesh (tet10 + tri6 surface)
    feab.kernel     numba kernels: reference elements, assembly, stress recovery; solver engines
    feab.discrete   model + mesh -> DiscreteModel (the one input of every analysis)
    feab.post       results, reactions, equilibrium check
    feab.analyses   analysis types (static, ...) over the kernel; the compute worker process
    feab.app        session: commands, cache, states
    feab.mcp        MCP server: the commands as tools
    feab.ui         desktop window (PySide6 + VTK), through the commands of the session
    feab.report     calculation report (HTML / PDF); draws with the scene of the window; its `report` command is loaded by feab.app
    feab.cli        command line

Beside the list: feab.plugins loads the features of `feab_plugins`, feab.modules the optional modules (`modules/`).

Units everywhere: mm, N, t, s, MPa.
"""
__version__ = "0.1.0.dev0"
