"""Colour maps of the result legend (pure numpy; the viewer builds its VTK lookup table from them).

`colormap_rgb(name, n)` gives n colours (rows of r, g, b in 0..1) evenly from the low to the high end of the map, so a
banded legend has the end colours in its lowest and highest band (the maximum is red as in every FE program) and n = 256
is a smooth scale. The maps:

- rainbow: blue -> red over the hue circle (the classic FE contour plot, the default);
- jet: dark blue -> cyan -> yellow -> dark red;
- turbo: an improved rainbow with an even brightness (polynomial fit of Mikhailov 2019);
- viridis: perceptually uniform, readable in grey and for colour-blind readers;
- coolwarm: diverging blue - white - red (Moreland 2009) for signed fields, best with a range symmetric about 0;
- grey: dark -> light for printing.
"""
from __future__ import annotations

import colorsys

import numpy as np

COLORMAPS = ("rainbow", "jet", "turbo", "viridis", "coolwarm", "grey")
DEFAULT_BANDS = 12                 # colour bands of a new view (0 = smooth): the band edges are the legend labels
DEFAULT = "rainbow"
DIVERGING = frozenset({"coolwarm"})       # maps meant for a range symmetric about 0

_JET = [(0.0, (0.0, 0.0, 0.5)), (0.125, (0.0, 0.0, 1.0)), (0.375, (0.0, 1.0, 1.0)), (0.625, (1.0, 1.0, 0.0)),
        (0.875, (1.0, 0.0, 0.0)), (1.0, (0.5, 0.0, 0.0))]
_VIRIDIS = ["#440154", "#472c7a", "#3b518b", "#2c718e", "#21908d", "#27ad81", "#5cc863", "#aadc32", "#fde725"]
_COOLWARM = ["#3b4cc0", "#6788ee", "#9abbff", "#c9d7f0", "#edd1c2", "#f7a889", "#e26952", "#b40426"]
_TURBO = ((0.13572138, 4.61539260, -42.66032258, 132.13108234, -152.94239396, 59.28637943),
          (0.09140261, 2.19418839, 4.84296658, -14.18503333, 4.27729857, 2.82956604),
          (0.10667330, 12.64194608, -60.58204836, 110.36276771, -89.90310912, 27.34824973))


def _hex(c: str) -> tuple[float, float, float]:
    return tuple(int(c[i:i + 2], 16) / 255.0 for i in (1, 3, 5))


def _stops(x: np.ndarray, stops: list[tuple[float, tuple]]) -> np.ndarray:
    xs = np.array([s for s, _ in stops])
    cs = np.array([c for _, c in stops])
    return np.stack([np.interp(x, xs, cs[:, k]) for k in range(3)], axis=1)


def _even(colors: list[str]) -> list[tuple[float, tuple]]:
    return [(i / (len(colors) - 1), _hex(c)) for i, c in enumerate(colors)]


def colormap_rgb(name: str, n: int = 256) -> np.ndarray:
    """(n, 3) colours of a map of `COLORMAPS` in 0..1, low values first; an unknown name is the default map."""
    n = max(int(n), 1)
    x = np.linspace(0.0, 1.0, n) if n > 1 else np.array([0.5])
    if name == "jet":
        rgb = _stops(x, _JET)
    elif name == "turbo":
        rgb = np.stack([np.polyval(c[::-1], x) for c in _TURBO], axis=1)
    elif name == "viridis":
        rgb = _stops(x, _even(_VIRIDIS))
    elif name == "coolwarm":
        rgb = _stops(x, _even(_COOLWARM))
    elif name == "grey":
        rgb = np.repeat((0.12 + 0.8 * x)[:, None], 3, axis=1)
    else:
        rgb = np.array([colorsys.hsv_to_rgb(0.667 * (1.0 - t), 1.0, 1.0) for t in x])
    return np.clip(rgb, 0.0, 1.0)
