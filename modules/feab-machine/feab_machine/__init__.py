"""The machine parts module of FEAB (optional): thirteen analytic calculators of machine design.

Modules: `shaft_din743` (shaft), `bearing_iso281` (rolling_bearing), `critical_speed`, `mech_joints` (key_spline, pin, rivet),
`springs` (helical_spring), `flange`, `vessels` (press_fit and the thick cylinder of Lame), `bonded` (bonded_lap), `elements`
(snap_fit, friction), `hardness`; `calculators` imports them all and brings their texts (`calculators.json`).

The beams, sections, columns, plates, bolts, welds, frequencies and damping are calculators of FEAB itself.

`MODULE` describes the module for FEAB (`feab.modules`), `window` its calculators in the window."""
from __future__ import annotations

from feab.modules import Module

MODULE = Module(name="feab-machine", title="Machine parts: calculators of shafts, bearings, keys, pins, springs, flanges, press fits, hardness ...",
                titles={"cs": "Strojní součásti: kalkulátory hřídelů, ložisek, per, čepů, pružin, přírub, nalisovaných spojů, tvrdosti ..."},
                calculators=("feab_machine.calculators",), window="feab_machine.window")
