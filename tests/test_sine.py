"""Sine vibration assessment (feab/post/sine.py, session command sine_assessment): resonance search with Q from the
half-power points, the margin against a limit and primary notching of the input.

References: the single-DOF transmissibility (Q = 1 / (2 zeta) for small damping from the half-power bandwidth), and the
linearity of the response in the input (the notched response equals the limit exactly in the notch)."""
import numpy as np
import pytest

from feab.app import CommandError
from feab.post.sine import loglog, notch, resonances
from tests.test_response import add, session


def sdof(f, f0, zeta):
    r = f / f0
    return np.sqrt((1 + (2 * zeta * r) ** 2) / ((1 - r * r) ** 2 + (2 * zeta * r) ** 2))


def test_resonance_search_on_the_single_dof_transmissibility():
    f = np.linspace(50.0, 150.0, 20001)
    zeta = 0.02
    peaks = resonances(f, sdof(f, 100.0, zeta))
    assert len(peaks) == 1
    p = peaks[0]
    assert p["f_Hz"] == pytest.approx(100.0 * np.sqrt(np.sqrt(1 + 8 * zeta ** 2) - 1) / (2 * zeta), rel=1e-3)
    assert p["amplification"] == pytest.approx(1 / (2 * zeta), rel=2e-3)        # 25.01
    assert p["Q"] == pytest.approx(1 / (2 * zeta), rel=2e-2)
    assert resonances(f, sdof(f, 100.0, zeta), min_amplification=30.0) == []


def test_notching_keeps_the_response_at_the_limit():
    f = np.geomspace(5.0, 2000.0, 400)
    x = loglog([[5.0, 1.0], [2000.0, 1.0]], f)
    r = x * sdof(f, 120.0, 0.025)
    n = notch(f, x, r, np.full_like(f, 8.0))
    assert n["notched"] and len(n["bands"]) == 1
    b = n["bands"][0]
    assert b["f_start_Hz"] < 120.0 < b["f_end_Hz"]
    assert np.all(n["notched_response"] <= 8.0 * (1 + 1e-12))
    assert b["depth_dB"] == pytest.approx(20 * np.log10(8.0 / r.max()), rel=1e-12)
    assert n["min_margin_dB"] == pytest.approx(b["depth_dB"], rel=1e-12)
    assert np.allclose(n["notched_input"][r < 8.0], x[r < 8.0])                # outside the notch the input stays


def test_command_on_the_cantilever(tmp_path):
    s = session(tmp_path, modes=10)
    s.run("solve", analysis="Modal")
    mr = s.results("Modal")
    j = int(np.argmax(np.abs(mr.gamma[:, 1])))                              # first bending mode in y
    fj = float(mr.frequencies[j])
    zeta = 0.02
    add(s, "H", "harmonic", "sine", f_min=0.7 * fj, f_max=1.4 * fj, points=600, spacing="linear", damping=zeta)
    s.run("add_load", analysis="H", case="Sine", kind="sine_base", direction=[0, 1, 0], g=0.5)
    s.run("add_probe", analysis="H", name="Tip", point=[4.0, 8.0, 200.0], quantities=["acceleration", "von_mises"])
    s.run("solve", analysis="H")
    out = s.run("sine_assessment", analysis="H", probe="Tip", component="y")
    p = out["resonances"][0]
    assert p["f_Hz"] == pytest.approx(fj, rel=2e-3)
    assert p["Q"] == pytest.approx(1 / (2 * zeta), rel=0.05)                  # one dominant mode: Q = 1 / (2 zeta)
    lim = 0.25 * out["peak_response"]
    nt = s.run("sine_assessment", analysis="H", probe="Tip", component="y", limit=lim)
    assert nt["notched"] and nt["min_margin_dB"] == pytest.approx(20 * np.log10(0.25), rel=1e-9)
    band = nt["notch_bands"][0]
    assert band["f_start_Hz"] < fj < band["f_end_Hz"] and band["factor"] == pytest.approx(0.25, rel=1e-9)
    assert band["notched_input"] == pytest.approx(0.5 * 0.25, rel=1e-9)        # 0.5 g input at the peak
    tab = s.run("sine_assessment", analysis="H", probe="Tip", key="von_mises_MPa",
                limit=[[0.5 * fj, 1e6], [2 * fj, 1e6]])
    assert not tab["notched"] and tab["unit"] == "MPa"
    with pytest.raises(CommandError, match="no probe"):
        s.run("sine_assessment", analysis="H", probe="Nope")
    with pytest.raises(CommandError, match="harmonic"):
        s.run("sine_assessment", analysis="Modal", probe="Tip")
