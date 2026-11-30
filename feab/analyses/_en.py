"""Strain-life (epsilon-N) parameters of a material: Coffin-Manson-Basquin and the cyclic Ramberg-Osgood curve.

Material fields (MPa): en_sigma_f (sigma'_f), en_b, en_eps_f (eps'_f), en_c, en_K (K'), en_n (n'). en_K or en_n 0 =
derived from the compatibility of the curves (the plastic strain amplitudes of Basquin and Coffin-Manson give one curve):
n' = b / c, K' = sigma'_f / eps'_f^n'.

Estimate (setting en_estimate 'uniform_material_law', en_sigma_f 0): the uniform material law of Baeumel and Seeger (1990)
from Rm and E, NOT a measured curve:
    steels (E >= 150 000 MPa): sigma'_f = 1.5 Rm, b = -0.087, eps'_f = 0.59 psi, c = -0.58, K' = 1.65 Rm, n' = 0.15,
        psi = 1 for Rm / E <= 0.003, else 1.375 - 125 Rm / E;
    aluminium and titanium alloys (E < 150 000 MPa): sigma'_f = 1.67 Rm, b = -0.095, eps'_f = 0.35, c = -0.69,
        K' = 1.61 Rm, n' = 0.11.
(The values follow the secondary literature on the uniform material law; not verified against the original book.)

Strain-based critical-plane criteria (`multiaxial_of`): shear strain-life en_tau_f, en_b0, en_gamma_f, en_c0 (missing =
ESTIMATE from the axial parameters by von Mises: tau'_f = sigma'_f / sqrt(3), gamma'_f = sqrt(3) eps'_f, b0 = b, c0 = c),
Fatemi-Socie en_k_fs (0 = 1.0, assumed) and en_sigma_y (0 = Re, else the cyclic 0.2 % proof stress K' 0.002^n'),
Brown-Miller en_bm_s (S, default 0.5).
"""
from __future__ import annotations

import dataclasses as dc

STEEL_E = 150000.0


class ENError(ValueError):
    pass


@dc.dataclass
class ENParameters:
    E: float
    sigma_f: float
    b: float
    eps_f: float
    c: float
    K: float
    n: float
    source: str

    def as_dict(self) -> dict:
        return dc.asdict(self)


def en_of(material: dict, estimate: str = "none") -> ENParameters:
    name = material.get("name", "?")
    E = float(material.get("E", 0.0) or 0.0)
    if not E > 0:
        raise ENError(f"material {name!r}: strain-life needs E > 0")
    sf, b, ef, c, K, n = (float(material.get(f, 0.0) or 0.0) for f in ("en_sigma_f", "en_b", "en_eps_f", "en_c", "en_K", "en_n"))
    if sf > 0:
        if not (b < 0 and ef > 0 and c < 0):
            raise ENError(f"material {name!r}: strain-life needs en_b < 0, en_eps_f > 0 and en_c < 0 with en_sigma_f")
        src = "given by the material"
        if K <= 0 or n <= 0:
            n = b / c
            K = sf / ef ** n
            src += "; K' and n' from compatibility (n' = b / c, K' = sigma'_f / eps'_f^n')"
        return ENParameters(E, sf, b, ef, c, K, n, src)
    if estimate != "uniform_material_law":
        raise ENError(f"material {name!r}: no strain-life parameters (en_sigma_f, en_b, en_eps_f, en_c); give them or "
                      "set en_estimate 'uniform_material_law' for an estimate from Rm")
    Rm = float(material.get("Rm", 0.0) or 0.0)
    if Rm <= 0:
        raise ENError(f"material {name!r}: the uniform material law needs Rm")
    if E >= STEEL_E:
        psi = 1.0 if Rm / E <= 0.003 else 1.375 - 125.0 * Rm / E
        p = ENParameters(E, 1.5 * Rm, -0.087, 0.59 * psi, -0.58, 1.65 * Rm, 0.15,
                         "ESTIMATE, uniform material law (Baeumel and Seeger 1990), steel")
    else:
        p = ENParameters(E, 1.67 * Rm, -0.095, 0.35, -0.69, 1.61 * Rm, 0.11,
                         "ESTIMATE, uniform material law (Baeumel and Seeger 1990), aluminium / titanium alloy")
    return p


SQRT3 = 3.0 ** 0.5
CYCLIC_PROOF_STRAIN = 0.002       # plastic strain of the cyclic 0.2 % proof stress


@dc.dataclass
class MultiaxialParameters:
    """Parameters of the strain-based critical-plane criteria (Fatemi-Socie, Brown-Miller)."""
    nu: float
    G: float
    tau_f: float
    b0: float
    gamma_f: float
    c0: float
    k_fs: float
    sigma_y: float
    S: float
    estimates: list[str]
    source: str

    def as_dict(self) -> dict:
        return dc.asdict(self)


def multiaxial_of(material: dict, p: ENParameters) -> MultiaxialParameters:
    """Shear strain-life parameters, k and sigma_y of Fatemi-Socie, S of Brown-Miller. Missing shear parameters are
    ESTIMATES from the axial ones (von Mises: tau'_f = sigma'_f / sqrt(3), gamma'_f = sqrt(3) eps'_f, b0 = b, c0 = c)."""
    name = material.get("name", "?")
    nu = float(material.get("nu", 0.3))
    G = p.E / (2.0 * (1.0 + nu))
    tf, b0, gf, c0, k, sy, Re = (float(material.get(f, 0.0) or 0.0) for f in
                                 ("en_tau_f", "en_b0", "en_gamma_f", "en_c0", "en_k_fs", "en_sigma_y", "Re"))
    S = float(material.get("en_bm_s", 0.5))
    if S < 0:
        raise ENError(f"material {name!r}: en_bm_s (S of Brown-Miller) must not be negative")
    if b0 > 0 or c0 > 0:
        raise ENError(f"material {name!r}: en_b0 and en_c0 must be negative (0 = estimate from en_b, en_c)")
    est, src = [], []
    if tf <= 0:
        tf = p.sigma_f / SQRT3
        est.append("tau'_f = sigma'_f / sqrt(3)")
    if b0 == 0:
        b0 = p.b
        est.append("b0 = b")
    if gf <= 0:
        gf = SQRT3 * p.eps_f
        est.append("gamma'_f = sqrt(3) eps'_f")
    if c0 == 0:
        c0 = p.c
        est.append("c0 = c")
    if k <= 0:
        k = 1.0
        src.append("k of Fatemi-Socie assumed 1.0 (en_k_fs not given)")
    if sy > 0:
        src.append("sigma_y = en_sigma_y")
    elif Re > 0:
        sy = Re
        src.append("sigma_y = Re")
    else:
        sy = p.K * CYCLIC_PROOF_STRAIN ** p.n
        src.append("sigma_y = cyclic 0.2 % proof stress K' 0.002^n'")
    if est:
        src.append("ESTIMATE of the shear strain-life parameters from the axial ones: " + ", ".join(est))
    return MultiaxialParameters(nu, G, tf, b0, gf, c0, k, sy, S, est, "; ".join(src))
