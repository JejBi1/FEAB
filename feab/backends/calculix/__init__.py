"""CalculiX backend: DiscreteModel -> .inp deck -> ccx (separate process) -> .dat / .frd -> arrays.

CalculiX is GPL-2.0-only and FEAB is GPL-3.0-or-later, so FEAB never imports or links CalculiX code: it writes a text
input, starts the ccx executable and reads its text output. The first use is an independent cross-check of the own
linear static and modal solutions (`cross_check`); nonlinear procedures come later.

Modules: `deck` (input writer), `run` (finding and running ccx), `frd` (readers of .frd and .dat), `check` (the
backend solutions and the comparison with the own results).
"""
from feab.backends.calculix.check import CcxModal, cross_check, solve_modal, solve_static
from feab.backends.calculix.deck import DeckError, text, write_deck
from feab.backends.calculix.frd import read_dat_nodes, read_eigenvalues, read_frd
from feab.backends.calculix.run import CcxError, CcxNotFound, find_ccx, run_ccx, version_info

__all__ = ["CcxError", "CcxModal", "CcxNotFound", "DeckError", "cross_check", "find_ccx", "read_dat_nodes", "read_eigenvalues",
           "read_frd", "run_ccx", "solve_modal", "solve_static", "text", "version_info", "write_deck"]
