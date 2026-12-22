"""Hardness and tensile strength conversion for unalloyed and low-alloy steels after ISO 18265:2013, table A.1.

The table (from the interlaboratory tests of the VDEh, = the former DIN 50150) gives for HV 80 ... 940 the tensile
strength Rm, the Brinell hardness HBW (0.102 F/D^2 = 30), HRB and HRC; a value of one scale is converted to HV by monotone
linear interpolation in its column and from HV to the others. Outside a column there is no value (None, a warning).
Informative estimates: Rm = 3.2 HV and 3.4 HB (the slope of the table, Shigley 2.17), the fatigue limit sigma_W = 0.45 Rm
(FKM guideline, steel, tension-compression), tau_W = 0.577 sigma_W.
"""
from __future__ import annotations

import numpy as np

from feab.analytic.checks import check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError, field

nan = np.nan
# HV, Rm [MPa], HBW, HRB, HRC: ISO 18265:2013 table A.1 (rows of 5 HV to 300, then 10 HV, then 20 HV above 700)
TABLE = np.array([
    (80, 255, 76.0, nan, nan), (85, 270, 80.7, 41.0, nan), (90, 285, 85.5, 48.0, nan), (95, 305, 90.2, 52.0, nan),
    (100, 320, 95.0, 56.2, nan), (105, 335, 99.8, nan, nan), (110, 350, 105, 62.3, nan), (115, 370, 109, nan, nan),
    (120, 385, 114, 66.7, nan), (125, 400, 119, nan, nan), (130, 415, 124, 71.2, nan), (135, 430, 128, nan, nan),
    (140, 450, 133, 75.0, nan), (145, 465, 138, nan, nan), (150, 480, 143, 78.7, nan), (155, 495, 147, nan, nan),
    (160, 510, 152, 81.7, nan), (165, 530, 156, nan, nan), (170, 545, 162, 85.0, nan), (175, 560, 166, nan, nan),
    (180, 575, 171, 87.1, nan), (185, 595, 176, nan, nan), (190, 610, 181, 89.5, nan), (195, 625, 185, nan, nan),
    (200, 640, 190, 91.5, nan), (205, 660, 195, 92.5, nan), (210, 675, 199, 93.5, nan), (215, 690, 204, 94.0, nan),
    (220, 705, 209, 95.0, nan), (225, 720, 214, 96.0, nan), (230, 740, 219, 96.7, nan), (235, 755, 223, nan, nan),
    (240, 770, 228, 98.1, 20.3), (245, 785, 233, nan, 21.3), (250, 800, 238, 99.5, 22.2), (255, 820, 242, nan, 23.1),
    (260, 835, 247, nan, 24.0), (265, 850, 252, nan, 24.8), (270, 865, 257, nan, 25.6), (275, 880, 261, nan, 26.4),
    (280, 900, 266, nan, 27.1), (285, 915, 271, nan, 27.8), (290, 930, 276, nan, 28.5), (295, 950, 280, nan, 29.2),
    (300, 965, 285, nan, 29.8), (310, 995, 295, nan, 31.0), (320, 1030, 304, nan, 32.2), (330, 1060, 314, nan, 33.3),
    (340, 1095, 323, nan, 34.4), (350, 1125, 333, nan, 35.5), (360, 1155, 342, nan, 36.6), (370, 1190, 352, nan, 37.7),
    (380, 1220, 361, nan, 38.8), (390, 1255, 371, nan, 39.8), (400, 1290, 380, nan, 40.8), (410, 1320, 390, nan, 41.8),
    (420, 1350, 399, nan, 42.7), (430, 1385, 409, nan, 43.6), (440, 1420, 418, nan, 44.5), (450, 1455, 428, nan, 45.3),
    (460, 1485, 437, nan, 46.1), (470, 1520, 447, nan, 46.9), (480, 1555, 456, nan, 47.7), (490, 1595, 466, nan, 48.4),
    (500, 1630, 475, nan, 49.1), (510, 1665, 485, nan, 49.8), (520, 1700, 494, nan, 50.5), (530, 1740, 504, nan, 51.1),
    (540, 1775, 513, nan, 51.7), (550, 1810, 523, nan, 52.3), (560, 1845, 532, nan, 53.0), (570, 1880, 542, nan, 53.6),
    (580, 1920, 551, nan, 54.1), (590, 1955, 561, nan, 54.7), (600, 1995, 570, nan, 55.2), (610, 2030, 580, nan, 55.7),
    (620, 2070, 589, nan, 56.3), (630, 2105, 599, nan, 56.8), (640, 2145, 608, nan, 57.3), (650, 2180, 618, nan, 57.8),
    (660, nan, nan, nan, 58.3), (670, nan, nan, nan, 58.8), (680, nan, nan, nan, 59.2), (690, nan, nan, nan, 59.7),
    (700, nan, nan, nan, 60.1), (720, nan, nan, nan, 61.0), (740, nan, nan, nan, 61.8), (760, nan, nan, nan, 62.5),
    (780, nan, nan, nan, 63.3), (800, nan, nan, nan, 64.0), (820, nan, nan, nan, 64.7), (840, nan, nan, nan, 65.3),
    (860, nan, nan, nan, 65.9), (880, nan, nan, nan, 66.4), (900, nan, nan, nan, 67.0), (920, nan, nan, nan, 67.5),
    (940, nan, nan, nan, 68.0)])
SCALES = ("HV", "Rm", "HB", "HRB", "HRC")
UNITS = {"HV": "HV", "Rm": "MPa", "HB": "HBW", "HRB": "HRB", "HRC": "HRC"}


def _column(scale: str) -> tuple[np.ndarray, np.ndarray]:
    """(values of the scale, HV) of the rows where the scale has a value (increasing)."""
    c = TABLE[:, SCALES.index(scale)]
    ok = ~np.isnan(c)
    return c[ok], TABLE[ok, 0]


def to_hv(scale: str, value: float) -> float | None:
    v, hv = _column(scale)
    return float(np.interp(value, v, hv)) if v[0] <= value <= v[-1] else None


def from_hv(scale: str, hv: float) -> float | None:
    v, h = _column(scale)
    return float(np.interp(hv, h, v)) if h[0] <= hv <= h[-1] else None


@calculator("hardness", "Hardness and strength conversion (ISO 18265)")
class HardnessCalc:
    """Conversion of a hardness or tensile strength value of an unalloyed or low-alloy steel between Vickers HV,
    Brinell HBW, Rockwell HRB and HRC and the tensile strength Rm after ISO 18265:2013 table A.1 (monotone interpolation),
    with the informative estimates of the tensile strength and of the fatigue limit. The conversions are approximate:
    the scatter of the source data is large, the tensile strength the least reliable."""
    value: float = field(help="hardness or tensile strength [MPa]")
    scale: str = field("HV", choices=SCALES, help="scale of the given value")

    def run(self) -> dict:
        hv = to_hv(self.scale, self.value)
        if hv is None:
            v, _ = _column(self.scale)
            raise SchemaError(f"value: {self.value:g} {self.scale} is outside ISO 18265 table A.1 ({v[0]:g} ... {v[-1]:g})")
        conv = {s: from_hv(s, hv) for s in SCALES}
        conv[self.scale] = self.value
        warns = [f"{s}: outside the table at {hv:.0f} HV (no value)" for s, v in conv.items() if v is None]
        warns.append("conversions between scales are approximate (ISO 18265: an indication only, the tensile strength "
                     "the least reliable); valid for unalloyed and low-alloy steels and cast steel, not for cold-worked, "
                     "austenitic or case-hardened material")
        Rm = conv["Rm"] if conv["Rm"] is not None else 3.2 * hv
        res = {**conv, "Rm_estimate_HV": 3.2 * hv, "Rm_estimate_HB": 3.4 * conv["HB"] if conv["HB"] else None,
               "sigma_W_estimate": 0.45 * Rm, "tau_W_estimate": 0.577 * 0.45 * Rm}
        checks = [check_item(f"{self.scale} -> HV -> {self.scale} - value", from_hv(self.scale, hv) - self.value,
                             1e-9 * max(1.0, abs(self.value)))]
        return {"results": res, "units": {**UNITS, "Rm_estimate_HV": "MPa", "Rm_estimate_HB": "MPa",
                                          "sigma_W_estimate": "MPa", "tau_W_estimate": "MPa"},
                "warnings": warns, "self_check": checks,
                "method": ["ISO 18265:2013 table A.1: linear interpolation to HV in the column of the given scale, from HV "
                           "to the others", "estimates: Rm = 3.2 HV = 3.4 HB, sigma_W = 0.45 Rm (FKM, steel), "
                           "tau_W = 0.577 sigma_W"],
                "validity": {"material": "unalloyed and low-alloy steels, cast steel (ISO 18265 annex A)",
                             "range": "HV 80 ... 940; Rm and HBW to 650 HV, HRB 85 ... 250 HV, HRC from 240 HV"}}
