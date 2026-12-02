"""Kinematic and combined hardening of `nonlinear_static` (CalculiX *PLASTIC, HARDENING=KINEMATIC / COMBINED).

Independent reference: the closed-form uniaxial path of linear hardening (small strain) - the yield surface has the
centre a (back stress) and the radius R; a load segment from the last state to sigma that leaves the surface gives the
plastic strain increment dp = (|sigma - a| - R) / H, a += sign Hk dp, R += Hi dp (H = Hk + Hi; isotropic Hk = 0,
kinematic Hi = 0). Bauschinger effect: after loading to sigma_1 > Re, the reverse yield starts at sigma_1 - 2 Re with
kinematic hardening and at -sigma_1 with isotropic hardening.

CalculiX 2.23 runs kinematic and combined hardening only with NLGEOM (without NLGEOM the stresses are wrong, see
`test_small_strain_kinematic_hardening_of_calculix_is_wrong`), so the precise checks use a scaled material (E 210 000 MPa,
Re 0.025 MPa): the strains are 4e-7 and the large-strain terms of NLGEOM are below 2e-6 of the result. A second run at
Re 250 MPa checks the same path to the size of the large-strain terms (strain 4e-3).
"""
import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import nonlinear_static as nls
from feab.app import Session
from feab.backends import calculix
from feab.backends.calculix import nonlinear as ccxnl
from feab.backends.calculix.deck import DeckError
from feab.model import Project
from feab.model.schema import SchemaError, dump
from tests.helpers import box_mesh
from tests.test_nonlinear_static import BAR_SUPPORTS, model

E, NU, ET = 210000.0, 0.3, 21000.0
H = E * ET / (E - ET)                                   # plastic hardening modulus 23 333 MPa
CCX = calculix.find_ccx()
needs_ccx = pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
FACTORS = (1.0, 0.0, -0.5, -0.75, -1.0)
SEQ = "Pull*1, Pull*0, Pull*-0.5, Pull*-0.75, Pull*-1"


def uniaxial(stresses, Re, Hk, Hi):
    """Closed-form small-strain path of linear combined hardening under the stress targets: [(strain, PEEQ)]."""
    a = p = ep = 0.0
    out = []
    for s in stresses:
        over = abs(s - a) - (Re + Hi * p)
        if over > 0:
            dp = over / (Hk + Hi)
            sg = 1.0 if s > a else -1.0
            ep += sg * dp
            a += sg * Hk * dp
            p += dp
        out.append((s / E + ep, p))
    return out


def run_bar(Re, peak, rule, share=0.5, **settings):
    mat = {"Re": Re, "plastic_Et": ET, "plastic_hardening": rule, "plastic_kinematic_share": share}
    p, dm = model(mat, BAR_SUPPORTS, {"Pull": [{"kind": "force", "selection": "F6", "F": [0, 0, peak * 100.0]}]},
                  box_mesh((10, 10, 100), (1, 1, 4)), sequence=SEQ, initial_increment=0.05, max_increment=0.05, **settings)
    r = nls.solve(dm)
    top = np.isclose(dm.nodes[:, 2], 100.0)
    eps = np.array([r.U[top, 2, j].mean() / 100.0 for j in range(len(FACTORS))])
    return r, dm, eps


# ------------------------------------------------------------------------------------------------ without ccx
def test_hardening_cards_of_the_three_rules():
    tab = ccxnl.plastic_table({"Re": 250.0, "plastic_Et": ET}, E)
    assert ccxnl.hardening_cards({"Re": 250.0}, None) is None
    iso = ccxnl.hardening_cards({}, tab)
    assert iso == {"rule": "isotropic", "plastic": tab, "cyclic": None}
    kin = ccxnl.hardening_cards({"plastic_hardening": "kinematic"}, tab)
    assert kin["rule"] == "kinematic" and kin["plastic"] == tab and kin["cyclic"] is None
    com = ccxnl.hardening_cards({"plastic_hardening": "combined", "plastic_kinematic_share": 0.25}, tab)
    assert com["plastic"] == [(250.0, 0.0), (pytest.approx(250.0 + 0.25 * H), 1.0)]
    assert com["cyclic"] == [(250.0, 0.0), (pytest.approx(250.0 + 0.75 * H), 1.0)]
    assert ccxnl.hardening_cards({"plastic_hardening": "combined"}, [(250.0, 0.0)])["cyclic"] == [(250.0, 0.0)]
    assert ccxnl.needs_nlgeom([None, iso]) is False and ccxnl.needs_nlgeom([iso, kin]) is True
    with pytest.raises(DeckError, match="linear hardening"):
        ccxnl.hardening_cards({"name": "x", "plastic_hardening": "kinematic"}, [(200.0, 0.0), (300.0, 0.05), (320.0, 0.2)])
    with pytest.raises(DeckError, match="not one of"):
        ccxnl.hardening_cards({"name": "x", "plastic_hardening": "mixed"}, tab)
    with pytest.raises(SchemaError, match="not one of"):
        Project.from_json('{"materials": [{"name": "S", "E": 1.0, "plastic_hardening": "mixed"}]}')


def test_deck_writes_the_kinematic_and_combined_cards(tmp_path):
    for rule, extra in (("kinematic", None), ("combined", "*CYCLIC HARDENING")):
        p, dm = model({"Re": 250.0, "plastic_Et": ET, "plastic_hardening": rule}, BAR_SUPPORTS,
                      {"Pull": [{"kind": "force", "selection": "F6", "F": [0, 0, 30000.0]}]}, box_mesh((10, 10, 100), (1, 1, 2)))
        mat = dump(p.materials[0])
        tables = [ccxnl.plastic_table(mat, E)]
        rules = [ccxnl.hardening_cards(mat, tables[0])]
        with pytest.raises(DeckError, match="need NLGEOM"):
            ccxnl.write_nonlinear_deck(dm, tmp_path / "a.inp", [(0, 1.0)], tables, rules=rules)
        info = ccxnl.write_nonlinear_deck(dm, tmp_path / "b.inp", [(0, 1.0)], tables, rules=rules, nlgeom=True)
        txt = (tmp_path / "b.inp").read_text(encoding="ascii")
        assert f"*PLASTIC, HARDENING={rule.upper()}\n" in txt and "*STEP, INC=100, NLGEOM" in txt
        assert (extra in txt) if extra else ("*CYCLIC HARDENING" not in txt)
        assert info["materials"][0]["hardening"] == rule


# ------------------------------------------------------------------------------------------------ with ccx
SC = 1e-4                                               # scaled material: Re 0.025 MPa, strains 4e-7
RE_S, PEAK_S = 250.0 * SC, 309.0 * SC


@needs_ccx
@pytest.mark.parametrize("rule, Hk, Hi", [("kinematic", H, 0.0), ("isotropic", 0.0, H), ("combined", H / 2, H / 2)])
def test_bar_tension_unload_compression_follows_the_closed_form(rule, Hk, Hi):
    r, dm, eps = run_bar(RE_S, PEAK_S, rule)
    ref = uniaxial([f * PEAK_S for f in FACTORS], RE_S, Hk, Hi)
    eref = np.array([e for e, _ in ref])
    pref = np.array([q for _, q in ref])
    scale = np.abs(eref).max()
    assert np.abs(eps - eref).max() / scale < 3e-6                       # measured 1.2e-6 (kinematic)
    peeq = r.peeq.mean(axis=0)
    assert np.abs(peeq - pref).max() / pref.max() < 2e-5                  # 6-digit .frd
    for j, f in enumerate(FACTORS):
        assert r.S[:, 2, j] == pytest.approx(np.full(len(dm.nodes), f * PEAK_S), abs=2e-5 * PEAK_S)
    assert r.info["nlgeom"] is (rule != "isotropic") and max(r.equilibrium.values()) < 1e-6
    assert r.info["hardening"]["Steel"]["rule"] == rule
    assert (r.info.get("nlgeom_forced") is not None) == (rule != "isotropic")


@needs_ccx
def test_bauschinger_reverse_yield_starts_at_sigma_last_minus_two_re():
    """Kinematic: the compression step to -0.5 sigma_1 is elastic, -0.75 sigma_1 is plastic; the start of the reverse
    yield, from the measured plastic strain of that step, is sigma_1 - 2 Re. Isotropic: the reverse path stays elastic
    down to -sigma_1 (stress range 2 sigma_1 in place of 2 Re)."""
    r, _, eps = run_bar(RE_S, PEAK_S, "kinematic")
    s = [f * PEAK_S for f in FACTORS]
    ep = eps - np.array(s) / E                                            # measured plastic strain after each step
    assert abs(ep[2] - ep[1]) < 1e-6 * ep[0]                              # -0.5 sigma_1: elastic
    onset = s[3] - H * (ep[3] - ep[2])                                    # the plastic strain of the -0.75 step is linear
    assert onset == pytest.approx(PEAK_S - 2 * RE_S, rel=1e-5)            # sigma_1 - 2 Re = -0.0191 MPa
    ri, _, epsi = run_bar(RE_S, PEAK_S, "isotropic")
    epi = epsi - np.array(s) / E
    assert np.abs(epi[1:] - epi[0]).max() < 2e-6 * epi[0]                 # no reverse yield above -sigma_1
    assert np.abs(ri.peeq[:, 1:] - ri.peeq[:, :1]).max() < 1e-5 * ri.peeq.max()


@needs_ccx
def test_kinematic_bar_at_engineering_scale():
    """Re 250 MPa, sigma_1 309 MPa, strains 4e-3: the small-strain closed form holds to the size of the large-strain
    terms (measured 1.3e-2 of the largest strain); the Cauchy stress times the deformed area is the force."""
    r, dm, eps = run_bar(250.0, 309.0, "kinematic")
    ref = np.array([e for e, _ in uniaxial([f * 309.0 for f in FACTORS], 250.0, H, 0.0)])
    assert np.abs(eps - ref).max() / np.abs(ref).max() < 2e-2
    X = dm.nodes
    for j, f in enumerate(FACTORS):
        ax = r.U[np.isclose(X[:, 0], 10.0), 0, j].mean()
        ay = r.U[np.isclose(X[:, 1], 10.0), 1, j].mean()
        assert r.S[:, 2, j].mean() * (10 + ax) * (10 + ay) == pytest.approx(f * 30900.0, abs=3e-5 * 30900.0)
    assert r.info["nlgeom_forced"] and any("NLGEOM is on" in w for w in r.info["warnings"])


@needs_ccx
def test_small_strain_kinematic_hardening_of_calculix_is_wrong(tmp_path):
    """The measured reason for the forced NLGEOM: the same deck without NLGEOM does not follow the monotonic bilinear
    curve (a uniform bar in tension to 309 MPa)."""
    p, dm = model({"Re": 250.0, "plastic_Et": ET, "plastic_hardening": "kinematic"}, BAR_SUPPORTS,
                  {"Pull": [{"kind": "force", "selection": "F6", "F": [0, 0, 30900.0]}]}, box_mesh((10, 10, 100), (1, 1, 2)))
    mat = dump(p.materials[0])
    tables = [ccxnl.plastic_table(mat, E)]
    rules = [ccxnl.hardening_cards(mat, tables[0])]
    wd = tmp_path / "ccx"
    wd.mkdir()
    ccxnl.write_nonlinear_deck(dm, wd / f"{ccxnl.JOB}.inp", [(0, 1.0)], tables, rules=rules, nlgeom=True, dt0=0.05, dt_max=0.05)
    inp = wd / f"{ccxnl.JOB}.inp"
    inp.write_text(inp.read_text(encoding="ascii").replace(", NLGEOM", ""), encoding="ascii", newline="\n")
    strain = None
    try:
        calculix.run_ccx(wd, ccxnl.JOB)
        disp = ccxnl.frd.read_dat_nodes(wd / f"{ccxnl.JOB}.dat", "displacements")[-1]
        top = np.isclose(dm.nodes[disp[1] - 1, 2], 100.0)
        strain = disp[2][top, 2].mean() / 100.0
    except calculix.CcxError:
        pass                                                              # no convergence is also not the bilinear curve
    exact = 309.0 / E + 59.0 / H                                          # 4.000e-3
    assert strain is None or abs(strain - exact) > 1e-2 * exact


@needs_ccx
def test_session_passes_the_hardening_rule(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 100]])
    s.run("add_material", name="Steel", E=E, nu=NU, Re=RE_S, plastic_Et=ET, plastic_hardening="kinematic")
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((10, 10, 100), (1, 1, 2))
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("add_analysis", name="NL", type="nonlinear_static", sequence="Pull*1, Pull*-1", initial_increment=0.1,
          max_increment=0.1)
    for sp in BAR_SUPPORTS:
        s.run("add_support", analysis="NL", **sp)
    s.run("add_load", analysis="NL", case="Pull", kind="force", selection="F6", F=[0, 0, PEAK_S * 100.0])
    out = s.run("solve", analysis="NL")
    ref = uniaxial([PEAK_S, -PEAK_S], RE_S, H, 0.0)
    assert out["cases"]["Step 2: Pull x-1"]["max_peeq"] == pytest.approx(ref[1][1], rel=2e-5)
    assert out["info"]["hardening"]["Steel"]["rule"] == "kinematic" and out["info"]["nlgeom"] is True
