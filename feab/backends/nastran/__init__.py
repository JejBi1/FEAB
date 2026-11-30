"""Nastran cross-check (optional): DiscreteModel -> bulk data file (.bdf) for NX / Simcenter Nastran, MSC Nastran or
MYSTRAN, and Nastran results (.op2) -> a comparison with the FEAB results.

The BDF writer needs nothing but numpy. Reading an OP2 needs the optional package pyNastran (BSD-3); it is imported
only inside `op2` when a file is read, and a clear message names the install command when it is missing.

Modules: `bdf` (writer), `op2` (reader, node matching), `compare` (static and modal comparison), `run` (MYSTRAN as a
separate process, for the round trip without NX).
"""
from feab.backends.nastran.bdf import BdfError, real16, text, write_bdf
from feab.backends.nastran.compare import TOLERANCES, compare, compare_modal, compare_static
from feab.backends.nastran.op2 import Op2Data, Op2Error, PyNastranMissing, node_map, read_op2
from feab.backends.nastran.run import MystranError, find_mystran, run_mystran

__all__ = ["BdfError", "MystranError", "Op2Data", "Op2Error", "PyNastranMissing", "TOLERANCES", "compare", "compare_modal",
           "compare_static", "find_mystran", "node_map", "read_op2", "real16", "run_mystran", "text", "write_bdf"]
