"""Fracture mechanics of a meshed crack (optional FEAB module): J-integral and K_I, K_II, K_III along a straight crack front
of a solved static analysis.

Modules: `williams` (the asymptotic crack tip fields), `domain` (the crack front of a mesh and the domain integrals, pure
numpy), `commands` (the session commands).

`MODULE` describes the module for FEAB (`feab.modules`), `window` its tools in the window."""
from __future__ import annotations

from feab.modules import Module

MODULE = Module(name="feab-fracture", title="Fracture mechanics: J-integral and stress intensity factors of a meshed crack",
                titles={"cs": "Lomová mechanika: J-integrál a součinitele intenzity napětí trhliny v síti"},
                commands=("feab_fracture.commands",),
                window="feab_fracture.window")
