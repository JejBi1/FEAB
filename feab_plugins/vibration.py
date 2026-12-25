"""Base excitations of the response analyses (harmonic, random vibration, response spectrum).

The base = every supported DOF moves together (a rigid shaker table); the response is relative to it. Tables are
(frequency Hz, value) pairs, interpolated linearly in log-log (the way test specifications are written); outside the
table the excitation is zero, but a shock spectrum goes on (`response_spectrum.spectrum_at`). Accelerations in g (9810 mm/s^2).
"""
from __future__ import annotations

import numpy as np

from feab.discrete import Context
from feab.model.schema import Feature, SchemaError, Vec3, feature, field

Table = list[tuple[float, float]]


def _direction(v) -> list[float]:
    d = np.asarray(v, float)
    n = np.linalg.norm(d)
    if not n > 0:
        raise SchemaError("direction: a non-zero vector is required")
    return [float(x) for x in d / n]


def _check_table(name: str, t: Table, min_points: int = 2) -> None:
    if len(t) < min_points:
        raise SchemaError(f"{name}: at least {min_points} points (frequency Hz, value) are required")
    f = [p[0] for p in t]
    if any(x <= 0 for x in f) or any(b <= a for a, b in zip(f, f[1:])):
        raise SchemaError(f"{name}: frequencies must be positive and increasing")
    if any(p[1] < 0 for p in t):
        raise SchemaError(f"{name}: values must not be negative")


@feature("sine_base", "load", "Sine base excitation")
class SineBase(Feature):
    """Harmonic acceleration of the base: a constant level `g`, or a table of levels over frequency (sine sweep)."""

    direction: Vec3 = field(help="Direction of the base motion")
    g: float | None = field(None, unit="g", min=0.0, help="Constant amplitude (or give a table)")
    table: Table = field(default_factory=list, unit="Hz, g", help="Amplitude over frequency, log-log interpolated")

    def validate(self) -> None:
        _direction(self.direction)
        if (self.g is None) == (not self.table):
            raise SchemaError("sine_base: give either g or a table")
        if self.table:
            _check_table("sine_base.table", self.table)

    def discretize(self, ctx: Context) -> None:
        ctx.add_excitation("sine", {"direction": _direction(self.direction), "g": self.g, "table": [list(p) for p in self.table]})

    apply_shell = discretize


@feature("random_base", "load", "Random base excitation (PSD)")
class RandomBase(Feature):
    """Stationary random acceleration of the base given by its acceleration spectral density."""

    direction: Vec3 = field(help="Direction of the base motion")
    psd: Table = field(unit="Hz, g^2/Hz", help="Acceleration spectral density, log-log interpolated")

    def validate(self) -> None:
        _direction(self.direction)
        _check_table("random_base.psd", self.psd)

    def discretize(self, ctx: Context) -> None:
        ctx.add_excitation("psd", {"direction": _direction(self.direction), "table": [list(p) for p in self.psd]})

    apply_shell = discretize


@feature("shock_base", "load", "Shock response spectrum of the base")
class ShockBase(Feature):
    """Shock given by its (acceleration) shock response spectrum; the spectrum's Q should match the analysis damping."""

    direction: Vec3 = field(help="Direction of the base motion")
    srs: Table = field(unit="Hz, g", help="Peak acceleration of an oscillator over its frequency, log-log interpolated")

    def validate(self) -> None:
        _direction(self.direction)
        _check_table("shock_base.srs", self.srs)

    def discretize(self, ctx: Context) -> None:
        ctx.add_excitation("srs", {"direction": _direction(self.direction), "table": [list(p) for p in self.srs]})

    apply_shell = discretize
