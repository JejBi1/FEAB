"""Thin-walled structure through the whole chain (Gmsh STEP, session commands, compute worker): sunlight + infrared
radiation on a floor and a wall -> temperatures -> thermal stress of the shells; modes -> response to a random base; and the
response of a mixed model (a plate on a block, rigid joint, inclined support) by the modal and the direct method."""
import subprocess
import sys

import numpy as np
import pytest

from feab.app import Session

pytestmark = pytest.mark.slow

SIGMA = 5.670374419e-8
CORNER = """
import sys, math, gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
a = occ.addRectangle(0, 0, 0, 100, 60)
b = occ.addRectangle(0, 0, 0, 50, 60)
occ.rotate([(2, b)], 0, 0, 0, 0, 1, 0, -math.pi / 2)
occ.synchronize()
gmsh.write(sys.argv[1])
gmsh.finalize()
"""


def corner(tmp_path):
    path = tmp_path / "corner.step"
    subprocess.run([sys.executable, "-c", CORNER, str(path)], check=True, capture_output=True)
    s = Session(workdir=tmp_path / "w")
    s.run("set_geometry", kind="step", path=str(path))
    s.run("set_mesh", size=10.0)
    s.run("add_material", name="Al", E=70000.0, nu=0.33, rho=2.7e-9, alpha=23e-6, k=160.0, cp=900.0)
    parts = s.run("mesh")["parts"]
    for p in parts:
        s.run("set_shell_thickness", part=p, thickness=2.0)
    s.run("add_selection", name="Floor", plane={"point": [0, 0, 0], "normal": [0, 0, 1], "tol": 1e-6})
    s.run("add_selection", name="Wall", plane={"point": [0, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
    s.run("add_selection", name="Edge", plane={"point": [100, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
    return s


def errors(s, analysis):
    return [i for i in s.run("check_setup", analysis=analysis) if i["level"] == "error"]


def test_two_band_heat_to_stress_and_vibration(tmp_path):
    s = corner(tmp_path)
    s.run("add_analysis", name="Heat", type="heat")
    for f in ("Floor", "Wall"):
        s.run("add_support", analysis="Heat", kind="radiation", selection=f, emissivity=0.8, ambient=-270.0, side="both")
    s.run("add_load", analysis="Heat", case="Sun", kind="solar_load", selections=["Floor", "Wall"], absorptivity=[0.3],
          sides=["both"], direction=[0, 0, -1], reflections=True)
    assert not errors(s, "Heat")
    s.run("solve", analysis="Heat")
    h = s.results("Heat")
    sun, area = h.info["solar"][0], (100 * 60 + 50 * 60) * 1e-6
    assert sun["incident_W"] == pytest.approx(1361.0 * 6e-3, rel=1e-6)                 # the wall is edge-on to the light
    absorbed = sun["absorbed_direct_W"] + sun["absorbed_reflected_W"]
    assert 0 < sun["absorbed_reflected_W"] < 0.7 * 0.3 * sun["incident_W"]
    assert absorbed + sun["reflected_to_space_W"] == pytest.approx(sun["incident_W"], rel=1e-9)
    T4 = absorbed / (0.8 * SIGMA * 2 * area)                                            # both sides radiate to space
    assert (h.temperature("Sun") if callable(getattr(h, "temperature", None)) else h.T[:, 0]).mean() == pytest.approx(
        T4 ** 0.25 - 273.15, abs=4.0)

    s.run("add_analysis", name="Stress", type="shell_static")
    s.run("add_support", analysis="Stress", kind="shell_support", selection="Edge", type="fixed")
    s.run("add_load", analysis="Stress", case="Hot", kind="temperature_field", source="Heat", T_ref=20.0)
    assert not errors(s, "Stress")
    s.run("solve", analysis="Stress")
    r = s.results("Stress")
    x = s._mesh_for().nodes
    free = np.isclose(x[:, 0], 0.0) & np.isclose(x[:, 2], 0.0)                         # free growth away from the clamp
    dT = h.T[:, 0].mean() - 20.0
    assert r.U[free, 0, 0].mean() == pytest.approx(-23e-6 * dT * 100.0, rel=0.05)

    s.run("add_analysis", name="Modes", type="shell_modal", modes=8)
    s.run("add_support", analysis="Modes", kind="shell_support", selection="Edge", type="fixed")
    s.run("add_analysis", name="Random", type="random_vibration", damping=0.02)
    s.run("link_analysis", analysis="Random", role="basis", source="Modes")
    s.run("add_load", analysis="Random", case="Z", kind="random_base", direction=[0, 0, 1], psd=[[20, 0.01], [2000, 0.01]])
    s.run("add_probe", analysis="Random", name="top", point=[0, 30, 50])
    assert not errors(s, "Random")
    out = s.run("solve", analysis="Random")
    assert out["cases"]["Z"]["acc_rms_g"]["max"] > np.sqrt(0.01 * 1980) and "top" in out["probes"]
    s.run("export_results", analysis="Random", path=str(tmp_path / "r.vtu"))


def test_mixed_model_modal_and_direct_response(tmp_path):
    from tests.test_shell_mixed import model
    s, _, _ = model(tmp_path, size=5.0, rigid=False)
    s.run("add_selection", name="Side", plane={"point": [0, 0, 0], "normal": [1, 0, 0], "tol": 1e-6}, box={"lo": [-1, -1, -1], "hi": [1, 21, 9.9]})
    s.run("add_analysis", name="M", type="shell_modal", modes=12, joint="rigid")
    s.run("add_support", analysis="M", kind="shell_support", selection="Bottom", type="fixed")
    s.run("add_support", analysis="M", kind="shell_support", selection="Side", type="roller", direction=[1, 1, 0])
    for m in ("modal", "direct"):
        s.run("add_analysis", name=m, type="harmonic", f_min=100.0, f_max=4000.0, points=12, method=m, damping=0.0, eta=0.04)
        s.run("link_analysis", analysis=m, role="basis", source="M")
        s.run("add_load", analysis=m, case="Y", kind="sine_base", direction=[0, 1, 0], g=1.0)
        s.run("add_load", analysis=m, case="F", kind="shell_force", selection="Top", F=[0.0, 1.0, 5.0])
        s.run("solve", analysis=m)
    a, b = s.results("modal"), s.results("direct")
    assert a.info["physics"] == "shell" and a.info["settings"]["joint"] == "rigid"
    for k in ("max_u_mm", "max_acc_g"):
        assert np.allclose(a.curves[k], b.curves[k], rtol=0.01), k
    assert np.allclose(a.curves["max_vm_MPa"], b.curves["max_vm_MPa"], rtol=0.02)
