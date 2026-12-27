"""The fatigue module of FEAB (optional): the life of a part under a load that changes in time.

Modules: `analysis` (the analysis type `fatigue`, a post-processing of a linked static or random vibration analysis) with its
curves `sn` (S-N) and `en` (strain-life) and its numba kernels `rainflow`, `critical_plane`, `strain_life`,
`strain_critical_plane`; `load_history` (the feature: the factor of a load case over the time); `fatigue_life` (the calculator
of nominal stresses, without a mesh).

The core keeps what others use too: the material data of the curves, the result `feab.post.FatigueResults` and its fields.

`MODULE` describes the module for FEAB (`feab.modules`), `window` its calculator in the window."""
from __future__ import annotations

from feab.modules import Module

KERNELS = """
rainflow.proportional_nodes f1 f2 i1 i i f1 f1 f1 f1 f1 f b f1 f1 f1
rainflow.history_nodes f2 f3 i1 i i f1 f1 f1 f1 f1 f b f1 f1 f1
critical_plane.critical_plane_nodes f2 f3 i1 f2 i f i f f i f1 f1 f1 f1 f1 f b i f1 f1 f1 f2
strain_critical_plane.strain_plane_nodes f2 f3 i1 f2 i f i i f1 f1 f1 f1 i f1 f1 f1 f1 f1 f1 f1 f1 f1 f1 f1 b f b f1 f1 f1 f2
strain_life.strain_life_nodes f2 f3 i1 i i i f1 f1 f1 f1 f1 f1 f1 f b b f1 f1 f1
rainflow.range_loss f2 f3 i f1 f1
"""
MODULE = Module(name="feab-fatigue", title="Fatigue: S-N, strain-life, critical plane, spectral fatigue, the calculator Fatigue life",
                titles={"cs": "Únava: Wöhlerova křivka, deformační křivka, kritická rovina, spektrální únava, kalkulátor únavové životnosti"},
                features=("feab_fatigue.load_history",), analyses={"fatigue": "feab_fatigue.analysis"},
                calculators=("feab_fatigue.fatigue_life",), window="feab_fatigue.window", kernels=KERNELS)
