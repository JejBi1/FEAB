"""The fatigue module of FEAB (optional): the life of a part under a load that changes in time.

Modules: `analysis` (the analysis type `fatigue`, a post-processing of a linked static or random vibration analysis) with its
curves `sn` (S-N) and `en` (strain-life) and its numba kernels `rainflow`, `critical_plane`, `strain_life`,
`strain_critical_plane`; `load_history` (the feature: the factor of a load case over the time); `fatigue_life` (the calculator
of nominal stresses, without a mesh).

The core keeps what others use too: the material data of the curves, the result `feab.post.FatigueResults` and its fields.

`MODULE` describes the module for FEAB (`feab.modules`), `window` its calculator in the window."""
from __future__ import annotations

from feab.modules import Module

MODULE = Module(name="feab-fatigue", title="Fatigue: S-N, strain-life, critical plane, spectral fatigue, the calculator Fatigue life",
                titles={"cs": "Únava: Wöhlerova křivka, deformační křivka, kritická rovina, spektrální únava, kalkulátor únavové životnosti"},
                features=("feab_fatigue.load_history",), analyses={"fatigue": "feab_fatigue.analysis"},
                calculators=("feab_fatigue.fatigue_life",), window="feab_fatigue.window")
