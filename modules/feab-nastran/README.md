# feab-nastran (optional FEAB module)

The Nastran cross-check of FEAB: a bulk data file of the FEAB discrete model (SOL 101 / SOL 103), the OP2 reader
(pyNastran) and the comparison with the own results, MYSTRAN runs. Needed only to compare FEAB with NX / Simcenter
Nastran, MSC Nastran or MYSTRAN (the diploma thesis); FEAB works without it.

Install into the environment of FEAB: `pip install -e modules/feab-nastran` (it pulls pyNastran). FEAB finds it through the
entry point group `feab.modules` and gets the session commands `export_bdf` and `compare_op2`.

Tests: `python -m pytest modules/feab-nastran/tests` from the FEAB folder. Docs: `docs/en.md` (Czech `docs/cs.md`).
