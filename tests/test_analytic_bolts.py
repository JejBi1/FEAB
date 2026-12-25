"""Fasteners, VDI 2230 and EN 1993-1-8 bolts (ported from the FEA Studio joint tests, plus a published VDI example)."""
import math

import numpy as np
import pytest

from feab.analytic import bolt_en1993 as en
from feab.analytic import fasteners as fs
from feab.analytic import registry
from feab.analytic.bolt_vdi2230 import (BoltJointInput, cone, cone_closed_form, fatigue_damage, joint_basics, stripping,
                                        table_n, vdi2230, Layer)
from feab.model.schema import SchemaError, load


def joint(**kw) -> BoltJointInput:
    """M10 8.8 hexagon bolt + nut, two steel plates 10 mm and two washers 2 mm (l_K = 24), d_W = 20, hole 11."""
    base = dict(d=10, layers=[{"t": 2, "E": 210000}, {"t": 10, "E": 210000}, {"t": 10, "E": 210000}, {"t": 2, "E": 210000}],
                d_W=20.0, d_W_nut=20.0, d_h=11.0, n=0.5)
    base.update(kw)
    return load(BoltJointInput, base)


# ------------------------------------------------------------------------------------------------ tables
def test_thread_tables():
    th = fs.thread(10)
    assert th.P == 1.5
    assert th.As == pytest.approx(58.0, abs=0.05)                  # ISO 898-1: M10 A_s = 58.0 mm^2
    assert fs.thread(8).As == pytest.approx(36.6, abs=0.05)
    assert fs.thread(16).As == pytest.approx(157.0, abs=0.5)
    assert fs.thread(20).As == pytest.approx(245.0, abs=0.5)
    assert fs.strength_class("8.8", 20).Rp02 == 660 and fs.strength_class("8.8", 16).Rp02 == 640
    assert fs.strength_class("10.9").fub == 1000 and fs.strength_class("12.9").fub is None
    with pytest.raises(fs.FastenerError, match="unknown strength class"):
        fs.strength_class("7.7")


def test_small_sizes_and_clear_errors():
    assert fs.thread(2).P == 0.4 and fs.thread(2.5).P == 0.45
    assert fs.head(2, "socket")["dw"] == 3.48 and fs.head(2.5, "socket")["dw"] == 4.18
    assert fs.tables()["nut"]["rows"]["2.5"] == [2.0] and fs.clearance(2.5) == 2.9 and fs.washer(2)["d2"] == 5.0
    # M2 / M2.5 values checked against Leinveber, Vavra: Strojnicke tabulky, 6th ed. 2017 (ISO 4014/4017 p. 412,
    # ISO 7089 p. 446)
    assert fs.head(2, "hex")["dw"] == 3.07 and fs.head(2.5, "hex")["dw"] == 4.07
    assert fs.washer(2.5) == {"d1": 2.7, "d2": 6.0, "h": 0.5}
    with pytest.raises(fs.FastenerError, match="give the pitch"):
        fs.thread(7)


def test_a_value_that_is_not_sourced_is_refused(monkeypatch):
    import copy
    t = copy.deepcopy(fs.tables())
    t["hex_head"]["rows"]["2"][2] = None
    t["washer"]["rows"]["2.5"] = None
    monkeypatch.setattr(fs, "tables", lambda: t)
    with pytest.raises(fs.FastenerError, match="'dw' is not sourced"):
        fs.nut(2)
    with pytest.raises(fs.FastenerError, match="not sourced"):
        fs.head(2, "hex")
    with pytest.raises(fs.FastenerError, match="ISO 7089"):
        fs.washer(2.5)
    with pytest.raises(SchemaError, match="not sourced"):          # through the calculator: a clear message
        registry.calculate("bolt_joint", {"d": 2, "layers": [{"t": 3, "E": 70000}], "D_A": 10, "n": 0.5})


def test_custom_bolt_material():
    m = fs.custom_material(Rm=1100, Rp02=900, E=114000, alpha=8.6e-6, name="Ti-6Al-4V")
    assert not m.is_class and m.fub is None
    with pytest.raises(fs.FastenerError):
        fs.custom_material(Rm=500, Rp02=900, E=1, alpha=0)
    out = registry.calculate("bolt_joint", {"d": 6, "layers": [{"t": 8, "E": 70000, "alpha": 23e-6}], "D_A": 16, "n": 0.5,
                                            "bolt_material": {"Rm": 1100, "Rp02": 900, "E": 114000, "alpha": 8.6e-6}})
    assert out["ok"] and any("custom bolt material" in w for w in out["warnings"])


def test_weld_filler_table():
    assert fs.filler("") is None and fs.filler("unknown") is None
    assert fs.filler("ER70S-6")[1] == 480 and fs.filler("G 42")[0] == 420 and fs.filler("316LSi")[1] == 510


# ------------------------------------------------------------------------------------------------ VDI 2230
def test_vdi_preload_and_torque():
    b = joint_basics(joint())
    th = fs.thread(10)
    k = 1.5 / (math.pi * th.d2) + 1.155 * 0.12
    fm = th.As * 0.9 * 640 / math.sqrt(1 + 3 * (1.5 * th.d2 / th.ds * k) ** 2)
    assert b["F_Mzul"] == pytest.approx(fm, rel=1e-12) and b["l_K"] == 24.0
    assert b["F_Mmin"] == pytest.approx(b["F_Mmax"] / 1.6)
    assert 44e3 < b["M_A"] < 55e3                                  # M10 8.8, mu 0.12: about 50 N m (in N mm)
    b2 = joint_basics(joint(preload="torque", preload_value=b["M_A"]))
    assert b2["F_Mmax"] == pytest.approx(fm, rel=1e-12)


def test_vdi_compliance_shank():
    """delta_S = sum of the pieces; a fully threaded bolt has no shank in the grip."""
    b = joint_basics(joint())
    th = fs.thread(10)
    exp = (0.5 * 10 / th.AN + 24.0 / th.Ad3 + 0.5 * 10 / th.Ad3 + 0.4 * 10 / th.AN) / 210000.0
    assert b["delta_S"] == pytest.approx(exp, rel=1e-12)
    b2 = joint_basics(joint(shank=[(20.0, 10.0)]))
    assert b2["delta_S"] == pytest.approx(exp + 20 * (1 / th.AN - 1 / th.Ad3) / 210000, rel=1e-12)
    with pytest.raises(SchemaError, match="longer than the grip"):
        joint_basics(joint(shank=[(30.0, 10.0)]))


def test_settlement_that_consumes_the_preload():
    """A small given preload is consumed by the embedding: the clamp-force row fails, nothing turns negative silently."""
    v = vdi2230(joint(preload="force", preload_value=1500.0))
    r = v["results"]
    assert r["F_Z"] > r["F_Mmin"] and r["F_KR_min"] < 0
    row = next(x for x in v["rows"] if x.key == "clamp_force")
    assert row.utilization > 1


def test_vdi_assess_opening_and_slip():
    ok = vdi2230(joint(F_A=2000, F_Q=500))
    assert ok["results"]["F_KR_min"] > 0
    assert all(r.utilization < 1 for r in ok["rows"] if r.counts)
    # with m_zu = 2 P and Rm,max = 1.2 Rm,min the ISO 4032 nut M10 (m = 8.4 mm) is short: m_ges,min = 5.633 + 3.0 mm, but a
    # standard nut of class 8 on an 8.8 bolt is exempt (ISO 898-2): the row stays, informative, with the reason
    eng = next(r for r in ok["rows"] if r.key == "engagement_length")
    assert eng.demand == pytest.approx(8.633, abs=1e-3) and eng.limit == 8.4 and eng.utilization > 1
    assert not eng.counts and "ISO 898-2" in eng.note
    bad = vdi2230(joint(F_A=40000))
    assert bad["results"]["F_KR_min"] < 0 and max(r.utilization for r in bad["rows"] if r.counts) >= 1.0


def _strip_rows(v) -> list:
    return [r for r in v["rows"] if r.key in ("thread_stripping", "engagement_length")]


def test_standard_nut_of_the_bolt_class_is_exempt_from_stripping():
    """ISO 898-2:2022, 5.2.1 / table 2: a regular nut of class 8 (10, 12) mates with bolts up to 8.8 (10.9, 12.9); the
    stripping rows stay in the result as informative rows with the reason and the source."""
    for cls, nut in (("8.8", "8"), ("10.9", "10"), ("12.9", "12")):
        v = vdi2230(joint(bolt_class=cls))
        s = v["results"]["stripping"]
        assert s["exempt"] and s["nut"]["class"] == nut and s["nut"]["style"] == "regular"
        rows = _strip_rows(v)
        assert len(rows) == 2 and all(not r.counts and "ISO 898-2" in r.note for r in rows)
        assert not any("nut class" in w for w in v["warnings"])
    # a higher nut class can replace a lower one; a high nut (style 2) too
    for kw in ({"nut_class": "10"}, {"nut_style": "high"}):
        assert vdi2230(joint(**kw))["results"]["stripping"]["exempt"], kw
    # the numbers do not change: the matching nut has Rm = Rm,min of the bolt as before
    assert vdi2230(joint())["results"]["stripping"]["m_ges_min"] == pytest.approx(8.633, abs=1e-3)


def test_stripping_still_checked_where_the_exemption_does_not_apply():
    # tapped hole: checked (counts)
    v = vdi2230(joint(connection="tapped", m_engaged=10.0, Rm_M=260.0))
    assert not v["results"]["stripping"]["exempt"] and "nut" not in v["results"]["stripping"]
    assert all(r.counts for r in _strip_rows(v)) and len(_strip_rows(v)) == 2
    # nut class below the bolt class: checked, warning, Rm of the nut = 100 x class
    low = vdi2230(joint(bolt_class="10.9", nut_class="8"))
    s = low["results"]["stripping"]
    assert not s["exempt"] and "below the bolt class" in s["nut"]["reason"] and s["nut"]["Rm_M"] == 800.0
    assert all(r.counts for r in _strip_rows(low))
    assert any("nut class 8 is below the bolt class 10.9" in w for w in low["warnings"])
    # a given engagement length (or Rm_M) with a nut: checked, no warning about the class
    for kw, why in (({"m_engaged": 8.4}, "m_engaged given"), ({"Rm_M": 800.0}, "Rm_M given")):
        g = vdi2230(joint(**kw))
        assert not g["results"]["stripping"]["exempt"] and why in g["results"]["stripping"]["nut"]["reason"]
        assert all(r.counts for r in _strip_rows(g))
    eng = next(r for r in vdi2230(joint(m_engaged=8.4))["rows"] if r.key == "engagement_length")
    assert eng.utilization > 1 and eng.counts
    # thin nut (style 0): checked, its height must be given
    thin = vdi2230(joint(nut_style="thin", nut_class="04", m_engaged=5.0))
    assert not thin["results"]["stripping"]["exempt"] and thin["results"]["stripping"]["nut"]["Rm_M"] == 400.0
    with pytest.raises(SchemaError, match="thin nut"):
        vdi2230(joint(nut_style="thin"))
    # fine thread, stainless bolt: checked
    assert not vdi2230(joint(pitch=1.25))["results"]["stripping"]["exempt"]
    assert not vdi2230(joint(bolt_class="A2-70"))["results"]["stripping"]["exempt"]
    # inconsistent nut input is refused
    for kw in ({"nut_class": "9"}, {"nut_class": "05"}, {"nut_style": "thin", "nut_class": "8"}):
        with pytest.raises(SchemaError, match="nut_class"):
            joint(**kw)


def test_vdi_fatigue_limit():
    d = 10.0
    sASV = 0.85 * (150 / d + 45)
    assert fatigue_damage([sASV], [2e6], d) == pytest.approx(1.0)
    assert fatigue_damage([2 * sASV], [2e6 / 8], d) == pytest.approx(1.0)


def test_auto_preload_limited_by_pressure_is_a_row():
    """FEA Studio limited the automatic preload by 0.9 p_G A_p; here F_M,max stays F_M,zul and the surface pressure row
    reports the overload (no hidden preload rule)."""
    v = vdi2230(joint(layers=[{"t": 12, "E": 3500}, {"t": 12, "E": 3500}], p_G=60.0))
    row = next(x for x in v["rows"] if x.key == "surface_pressure")
    A_p = math.pi / 4 * (20.0 ** 2 - 11.0 ** 2)
    assert row.demand == pytest.approx(v["results"]["F_Smax"] / A_p) and row.utilization > 1


def test_thread_stripping_nut_hand():
    """M10 8.8 + nut class 8 (hand calculation, VDI 2230 / Alexander): F_mGM 84 009 N, F_mGS 71 154 N, m_eff,min 4.694 mm,
    m_ges,min = m_eff,min + 2 P = 7.694 mm (VDI 2230-1:2015, eq. (213))."""
    th = fs.thread(10)
    r = stripping(10.0, 1.5, 7.2, 800.0, 0.65, 800.0, 0.65, 16.0, th.As)
    assert r["A_SGM"] / 7.2 == pytest.approx(math.pi * 10 * 0.875, rel=1e-6)
    assert r["A_SGS"] / 7.2 == pytest.approx(math.pi * 8.376202 * 0.75, rel=1e-6)
    assert r["R_S"] == pytest.approx(1.392835, rel=1e-6)
    assert r["C1"] == pytest.approx(0.91) and r["C3"] == pytest.approx(0.897) and r["C2"] == pytest.approx(1.05819, abs=1e-5)
    assert r["F_mGM"] == pytest.approx(84009, rel=1e-5) and r["F_mGS"] == pytest.approx(71154, rel=1e-5)
    assert r["governs"] == "bolt thread" and r["m_eff_min"] == pytest.approx(4.694, abs=1e-3)
    assert r["m_zu"] == 3.0 and r["m_ges_min"] == r["m_eff_min"] + 3.0 and "(213)" in r["m_zu_source"]


def test_thread_stripping_tapped_aluminium():
    """M8 8.8 into aluminium Rm 260: R_S 0.45636, C3 1.05535, F_mGM / m 3922.3 N/mm, m_ges,min 7.467 + 2 P = 9.967 mm."""
    th = fs.thread(8)
    r = stripping(8.0, 1.25, 10.0, 800.0, 0.65, 260.0, 0.65, None, th.As)
    assert r["R_S"] == pytest.approx(0.45636, rel=2e-5)
    assert r["C1"] == 1.0 and r["C3"] == pytest.approx(1.05535, abs=2e-5)
    assert r["F_mGM"] / 10 == pytest.approx(3922.3, rel=2e-4)
    assert r["governs"] == "internal thread" and r["m_ges_min"] == pytest.approx(9.967, abs=3e-3)


def test_vdi_2230_annex_b1():
    """VDI 2230-1:2015 annex B1 (piston on a piston rod, ISO 4762 M12x60 10.9, tapped into the rod with its end face of
    25 mm as the nut-side bearing), values as computed by HEXAGON SR1+ V19.8, "B1-VDI2230:2014", published at
    https://hexagon.de/rs/vdibspe.htm (screens image878.gif / image879.gif). All agree to the printed digits."""
    j = load(BoltJointInput, dict(d=12, bolt_class="10.9", head="socket", connection="tapped", layers=[{"t": 42, "E": 205000}],
                                  d_W=17.23, d_W_nut=25.0, d_h=13.5, D_A=80.0, shank=[(24.0, 12.0)], E_M=205000.0, mu_G=0.10,
                                  mu_K=0.10, mu_T=0.12, alpha_A=1.8, n=0.35, F_A=24900.0, F_K_req=1000.0, p_G=1300.0))
    out = vdi2230(j)
    r, c = out["results"], out["results"]["cone"]
    pieces = r["delta_S_pieces"]
    assert pieces["head"] == pytest.approx(0.202e-6, abs=5e-10) and pieces["shank 1"] == pytest.approx(1.01e-6, abs=5e-9)
    assert pieces["free thread"] == pytest.approx(1.124e-6, abs=5e-10) and pieces["engaged thread"] == pytest.approx(0.375e-6, abs=5e-10)
    assert pieces["nut / internal thread"] == pytest.approx(0.17e-6, abs=5e-9)
    assert r["n_origin"]["source"] == "input" and r["load_introduction_height"] == pytest.approx(0.35 * 42)
    expect = {"delta_S": (2.882e-6, 5e-10), "delta_P": (0.422e-6, 5e-10), "phi_K": (0.179, 5e-4), "F_Z": (2421, 0.5),
              "F_Mzul": (64902, 0.5), "M_A_Nm": (109, 0.5), "F_SA": (1563, 0.5), "F_PA": (23337, 0.5),
              "F_Mmin_req": (26758, 0.5), "F_Mmax_req": (48164, 0.5), "F_KR_min": (10299, 0.5), "F_Vmin": (33636, 0.5),
              "F_Vmax": (62481, 0.5), "F_Smax": (66466, 0.5), "sigma_z": (789, 0.5), "tau": (269, 0.5),
              "sigma_red": (823, 0.5), "S_F": (1.14, 5e-3), "sigma_AS": (49, 0.5), "sigma_a": (9, 0.5), "S_D": (5.27, 5e-3),
              "p_B": (738, 0.5)}
    for k, (v, tol) in expect.items():
        assert r[k] == pytest.approx(v, abs=tol), k
    assert r["phi_n"] == pytest.approx(0.063, abs=5e-4)
    assert c["D_A_Gr"] == pytest.approx(44.87, abs=5e-3) and c["phi_deg"] == pytest.approx(29.5, abs=0.05)
    assert c["l_K"] / c["d_W"] == pytest.approx(1.99, abs=5e-3) and c["w"] == 1 and c["model"] == "full cone"
    assert r["f_Z"] == pytest.approx(0.008) and all(x["ok"] for x in out["self_check"])
    # B1 gives n = 0.35 directly (HEXAGON screen); table 2 with the B1 data (SV4, l_A = 0, a_k = 3.89, h = l_K = 42) gives
    # 0.3459, which rounds to the printed 0.35. The asserted forces above are for 0.35, so n is given directly here.
    assert round(table_n("SV4", 42.0, 0.0, 3.89)["n"], 2) == 0.35


def test_vdi_2230_annex_b1_engagement_length():
    """B1 thread engagement (HEXAGON SR1+ screen image878.gif, https://hexagon.de/rs/vdibspe.htm): Rm = 1040,
    Rm,max = 1248 MPa (= 1.2 Rm,min), tau_BS/Rm 0.620, tau_BM/Rm 0.657 (16MnCr5, Rm 700), R_S = 0.988,
    "m tr = h M - 2,0 P" = 14.5 mm (m_geo = 18 mm), "m eff min Rmmax VDI 2230" = 9.5 mm, "thread strip safety at Rm,max
    m tr / m min" = 1.52. So 9.5 mm is m_eff,min (without the allowance) and 14.5 mm is the available effective length
    m - 2 P; m_ges,min is not printed (9.5 + 2 P = 13.0 mm follows from it). Rm,max, R_S and the available effective length
    agree to the printed digits. m_eff,min here is 7.71 mm, not 9.5 mm (m_ges,min 11.21 mm, not 13.0 mm; ratio 1.88, not
    1.52): the thread here has nominal dimensions (no ISO 965 tolerances); the difference is documented, not asserted."""
    j = load(BoltJointInput, dict(d=12, bolt_class="10.9", head="socket", connection="tapped", layers=[{"t": 42, "E": 205000}],
                                  d_W=17.23, d_W_nut=25.0, d_h=13.5, D_A=80.0, shank=[(24.0, 12.0)], E_M=205000.0, mu_G=0.10,
                                  mu_K=0.10, mu_T=0.12, alpha_A=1.8, n=0.35, F_A=24900.0, F_K_req=1000.0, p_G=1300.0,
                                  m_engaged=18.0, Rm_M=700.0, tau_ratio_M=0.657))
    s = vdi2230(j)["results"]["stripping"]
    assert s["Rm_max"] == pytest.approx(1248.0) and "1.2 Rm,min" in s["Rm_max_source"]
    assert s["R_S"] == pytest.approx(0.988, abs=5e-4) and s["governs"] == "internal thread"
    th = fs.thread(12)
    assert s["m_eff"] == pytest.approx(14.5, abs=0.05)                       # HEXAGON m_tr = m - 2.0 P = 14.5
    assert s["m_eff_min"] == pytest.approx(1248.0 * th.As / (s["F_mGM"] / (18.0 - 2 * 1.75)), rel=1e-12)
    assert s["m_eff_min"] == pytest.approx(7.713, abs=1e-3)                  # regression value (HEXAGON 9.5)
    assert s["m_ges_min"] == pytest.approx(s["m_eff_min"] + 3.5, rel=1e-12)  # m_zu = 2 P (VDI 2230-1:2015, eq. (213))
    row = next(x for x in vdi2230(j)["rows"] if x.key == "engagement_length")
    assert row.demand == s["m_ges_min"] and row.limit == 18.0
    given = vdi2230(load(BoltJointInput, {**j.__dict__, "layers": [{"t": 42, "E": 205000}], "Rm_max": 1100.0}))
    assert given["results"]["stripping"]["Rm_max"] == 1100.0
    assert given["results"]["stripping"]["Rm_max_source"] == "given"
    with pytest.raises(SchemaError, match="below Rm,min"):
        vdi2230(load(BoltJointInput, {**j.__dict__, "layers": [{"t": 42, "E": 205000}], "Rm_max": 900.0}))


# ------------------------------------------------------------------------------------------------ load introduction factor
def test_load_introduction_table_kadkraft_example():
    """Bolted joint 01 Bolts (VDI 2230 Example 1), calculation printout published by kadkraft:
    https://www.kadkraft.com/wp-content/uploads/2022/11/01-Bolts-VDI-2230-Example-1.pdf
    SV4, l_A = 0, a_k = 3.89 mm, h = l_K = 42 mm: n = 0.35 (printed), load application height 14.53 mm = n l_K, so the
    program used n = 0.42 + (3.89 / 42) / 0.1 (0.34 - 0.42) = 0.3459."""
    r = table_n("SV4", 42.0, 0.0, 3.89)
    assert r["n"] == pytest.approx(0.3459, abs=1e-4) and r["n"] * 42 == pytest.approx(14.53, abs=5e-3)
    j = load(BoltJointInput, dict(d=12, bolt_class="10.9", head="socket", connection="tapped", layers=[{"t": 42, "E": 205000}],
                                  d_W=17.23, d_W_nut=25.0, d_h=13.5, D_A=80.0, F_A=24900.0,
                                  load_introduction_table={"joint_type": "SV4", "h": 42.0, "l_A": 0.0, "a_k": 3.89}))
    res = vdi2230(j)["results"]
    o = res["n_origin"]
    assert res["n"] == pytest.approx(r["n"], rel=1e-15) and o["source"] == "table" and o["joint_type"] == "SV4"
    assert res["load_introduction_height"] == pytest.approx(14.53, abs=5e-3)
    assert o["Phi_n"] == pytest.approx(res["n"] * res["phi_K"]) and res["phi_n"] == pytest.approx(o["Phi_n"])
    assert "FVA" in o["data_source"] and "not compared" in o["data_note"]


def test_load_introduction_table_values():
    """Corner values of table 2 (FVA help; first column and SV1 row as mechCalc), interpolation midpoint, clipping."""
    for lA_h, n in zip((0.0, 0.1, 0.2, 0.3), (0.70, 0.52, 0.34, 0.16)):
        assert table_n("SV1", 100.0, 100.0 * lA_h, 0.0)["n"] == pytest.approx(n, abs=1e-12)
    for sv, n in zip(("SV1", "SV2", "SV3", "SV4", "SV5", "SV6"), (0.70, 0.57, 0.44, 0.42, 0.30, 0.15)):
        assert table_n(sv, 10.0, 0.0, 0.0)["n"] == pytest.approx(n, abs=1e-12)
    assert table_n("SV6", 10.0, 3.0, 5.0)["n"] == pytest.approx(0.03, abs=1e-12)
    mid = table_n("SV2", 100.0, 15.0, 20.0)                    # centre of the cell l_A/h 0.1 ... 0.2, a_k/h 0.1 ... 0.3
    assert mid["n"] == pytest.approx((0.36 + 0.21 + 0.25 + 0.16) / 4, abs=1e-12)
    clip = table_n("SV3", 10.0, 8.0, 9.0)                      # l_A/h 0.8, a_k/h 0.9: the '>=' columns
    assert clip["n"] == pytest.approx(0.04, abs=1e-12) and all(clip["clipped"].values())
    with pytest.raises(SchemaError, match="l_A >= 0"):
        table_n("SV1", 10.0, -1.0, 0.0)
    with pytest.raises(SchemaError, match="h > 0"):
        table_n("SV1", 0.0, 0.0, 0.0)


def test_load_introduction_inputs_are_explicit():
    """No silent n = 0.5: without n and without the table the input is refused; both together are refused; a tapped joint
    takes SV1, SV2, SV4 only; negative l_A is refused by the schema; classic = n 1 with the citation."""
    base = dict(d=10, layers=[{"t": 12, "E": 210000}, {"t": 12, "E": 210000}], d_W=20.0, d_W_nut=20.0, d_h=11.0, F_A=2000.0)
    with pytest.raises(SchemaError, match="give the load introduction factor n"):
        load(BoltJointInput, base)
    with pytest.raises(SchemaError, match="not both"):
        load(BoltJointInput, {**base, "n": 0.4, "load_introduction_table": {"joint_type": "SV1", "h": 24.0}})
    with pytest.raises(SchemaError, match="not a type of a tapped joint"):
        load(BoltJointInput, {**base, "connection": "tapped", "d_W_nut": None,
                              "load_introduction_table": {"joint_type": "SV3", "h": 24.0}})
    with pytest.raises(SchemaError, match="below the minimum"):
        load(BoltJointInput, {**base, "load_introduction_table": {"joint_type": "SV1", "h": 24.0, "l_A": -1.0}})
    with pytest.raises(SchemaError, match="sets n = 1"):
        load(BoltJointInput, {**base, "n": 0.5, "load_introduction": "classic"})
    c = vdi2230(load(BoltJointInput, {**base, "load_introduction": "classic"}))["results"]
    assert c["n"] == 1.0 and c["phi_n"] == pytest.approx(c["phi_K"]) and c["F_SA"] == pytest.approx(c["phi_K"] * 2000)
    assert "Strojne technicka prirucka" in c["n_origin"]["note"] and "p. 403" in c["n_origin"]["note"]
    assert c["load_introduction_height"] == pytest.approx(24.0)
    esv = vdi2230(load(BoltJointInput, {**base, "connection": "tapped", "d_W_nut": None,
                                        "load_introduction_table": {"joint_type": "SV4", "h": 24.0, "a_k": 2.0}}))
    assert esv["results"]["n_origin"]["source"] == "table"


def test_load_introduction_warnings():
    base = dict(d=10, layers=[{"t": 12, "E": 210000}, {"t": 12, "E": 70000}], d_W=20.0, d_W_nut=20.0, d_h=11.0, F_A=2000.0)
    w = vdi2230(load(BoltJointInput, {**base, "load_introduction_table": {"joint_type": "SV6", "h": 24.0, "a_k": 30.0},
                                      "M_b": 1000.0}))["warnings"]
    assert any("different E" in x for x in w) and any("<= 0.2" in x for x in w) and any("last column" in x for x in w)
    assert any("not applied to M_b" in x for x in w)
    w = vdi2230(load(BoltJointInput, {**base, "n": 0.5}))["warnings"]
    assert not any("load introduction" in x for x in w)


def test_cone_closed_forms_and_layers():
    """Layer-wise integration = the closed formulas of the guideline (DSV, ESV, cone + sleeve); two layers of the same E
    = one layer; the self-consistent wide-plate cone is a converged fixed point."""
    one = [Layer(20.0, 210000.0)]
    for dWn, DA in ((14.63, 1e3), (14.63, 22.0), (None, 1e3), (None, 30.0)):
        c = cone(14.63, dWn, 11.0, one, DA)
        ref = cone_closed_form(c["d_W"], 11.0, 20.0, 210000.0, c["w"], c["tan_phi"], DA)
        assert c["delta_P"] == pytest.approx(ref, rel=1e-12)
    split = cone(14.63, 14.63, 11.0, [Layer(7.0, 210000.0), Layer(13.0, 210000.0)], 22.0)
    assert split["delta_P"] == pytest.approx(cone(14.63, 14.63, 11.0, one, 22.0)["delta_P"], rel=1e-12)
    soft = cone(14.63, 14.63, 11.0, [Layer(10.0, 70000.0), Layer(10.0, 210000.0)], 1e3)
    assert cone(14.63, 14.63, 11.0, one, 1e3)["delta_P"] < soft["delta_P"] < cone(14.63, 14.63, 11.0, [Layer(20, 70000.0)], 1e3)["delta_P"]
    w = cone(14.63, 14.63, 11.0, one, None)                          # C2 of the port review: converged, not 3 steps
    assert w["y"] * w["d_W"] == pytest.approx(w["D_A_Gr"], rel=1e-13) and w["iterations"] > 3


def test_thermal_preload_change():
    """Steel bolt, aluminium plates, cooled by 100 K: the plates shrink more than the bolt -> preload LOSS
    dF = (alpha_S dT - alpha_P dT) l_K / (delta_S + delta_P); heated -> gain, which raises F_S,max."""
    lay = [{"t": 10, "E": 70000, "alpha": 23e-6}, {"t": 10, "E": 70000, "alpha": 23e-6}]
    cold = vdi2230(joint(layers=lay, dT=[(-100.0, -100.0)], D_A=30.0))["results"]
    hot = vdi2230(joint(layers=lay, dT=[(100.0, 100.0)], D_A=30.0))["results"]
    base = vdi2230(joint(layers=lay, D_A=30.0))["results"]
    exp = (11.5e-6 - 23e-6) * -100 * 20 / (base["delta_S"] + base["delta_P"])
    assert cold["dF_Vth"][0] == pytest.approx(exp, rel=1e-12) and exp > 0
    assert cold["F_KR_min"] == pytest.approx(base["F_KR_min"] - exp, rel=1e-12)
    assert hot["F_Smax"] == pytest.approx(base["F_Smax"] + exp, rel=1e-12)
    both = vdi2230(joint(layers=lay, dT=[(-100.0, -100.0), (100.0, 100.0)], D_A=30.0))["results"]
    assert both["F_KR_min"] == pytest.approx(cold["F_KR_min"]) and both["F_Smax"] == pytest.approx(hot["F_Smax"])


# ------------------------------------------------------------------------------------------------ EN 1993-1-8
def test_en1993_resistances_s2():
    """FEA Studio case S2: M10 8.8, thread in the shear plane, e1 = e2 = 20, d0 = 11, t = 10, fu = 360."""
    th = fs.thread(10)
    Fv, av = en.shear_resistance(800, th.As, "8.8")
    assert av == 0.6 and Fv == pytest.approx(0.6 * 800 * th.As / 1.25)
    assert en.shear_resistance(1000, th.As, "10.9")[1] == 0.5 and en.shear_resistance(1000, th.AN, "10.9", False)[1] == 0.6
    b = en.bearing_resistance(10, 11.0, 10, 800, 360, e1=20, e2=20)
    assert b["F_b_Rd"] == pytest.approx(2.5 * (20 / 33) * 360 * 10 * 10 / 1.25) and not b["warnings"]
    assert en.tension_resistance(800, th.As) == pytest.approx(0.9 * 800 * th.As / 1.25)
    assert en.tension_resistance(800, th.As, countersunk=True) == pytest.approx(0.63 * 800 * th.As / 1.25)
    assert en.combined(1, 2, 1.4, 2) == pytest.approx(1.0)
    assert en.punching_resistance(15, 10, 360) == pytest.approx(0.6 * math.pi * 15 * 10 * 360 / 1.25)
    s = en.slip_resistance(800, th.As, 0.4, n=1, F_t_Ed=1000)
    assert s["F_s_Rd"] == pytest.approx(0.4 * (0.7 * 800 * th.As - 800) / 1.25)


def test_en1993_bearing_s3_and_spacing_warning():
    """FEA Studio case S3: M12, d0 = 13.5, inner bolt e1 = 60, p1 = 40, e2 = 20, t = 10, fu = 360, fub = 800."""
    b = en.bearing_resistance(12, 13.5, 10, 800, 360, e1=60, e2=20, p1=40)
    alpha = min(60 / 40.5, 40 / 40.5 - 0.25, 800 / 360, 1.0)
    k1 = min(2.8 * 20 / 13.5 - 1.7, 2.5)
    assert b["F_b_Rd"] == pytest.approx(k1 * alpha * 360 * 12 * 10 / 1.25)
    assert en.bearing_resistance(12, 13.5, 10, 800, 360, e1=10)["warnings"]


def test_group_shear_s3_and_torsion():
    """Two bolts in a row (S3): 20 kN -> 10 kN each; torsion about the centroid of four bolts in a square."""
    g = en.group_forces([(0, 0), (40, 0)], V=(-20000.0, 0.0))
    assert g["Q_abs"] == pytest.approx([10000, 10000])
    sq = en.group_forces([(-50, -50), (50, -50), (50, 50), (-50, 50)], M=(1e6, 0, 0))
    assert sq["Q_abs"] == pytest.approx([1e6 / (4 * 50 * math.sqrt(2))] * 4)
    t = en.group_forces([(0, -50), (0, 50)], N=1000.0, M=(0, 1e5, 0))      # M_y = sum z F
    assert t["F"] == pytest.approx([500 - 1000, 500 + 1000])
    for k, v in t["back"].items():
        assert v == pytest.approx(t["loads_at_centroid"][k], abs=1e-9)


# ------------------------------------------------------------------------------------------------ calculators
def test_en1993_rows_of_a_stainless_bolt():
    """EN 1993-1-4:2006: f_ub of table 2.2, alpha_v 0.5 through the thread and 0.6 through the shank (6.2); no slip
    resistance without tests (2.2.2): that row is informative."""
    layers = [{"t": 10, "E": 210000}, {"t": 10, "E": 210000}]
    base = {"d": 10, "layers": layers, "F_A": 1000.0, "F_Q": 500.0, "n": 0.5}
    out = {}
    for cls in ("A2-70", "8.8", "12.9"):
        o = registry.calculate("bolt_joint", {**base, "bolt_class": cls, "en1993": {"fu": 360, "category": "B"}})
        out[cls] = ({c["key"]: c for c in o["checks"] if c["key"].startswith("en_")}, o["warnings"])
    rows, warns = out["A2-70"]
    assert rows["en_shear"]["limit"] == pytest.approx(0.5 * 700 * fs.thread(10).As / 1.25)
    assert rows["en_shear"]["counts"] and not rows["en_slip"]["counts"] and "EN 1993-1-4" in rows["en_shear"]["note"]
    assert any("slip" in w and "1993-1-4" in w for w in warns)
    assert out["8.8"][0]["en_slip"]["counts"] and not any("1993-1-4" in w for w in out["8.8"][1])
    assert not out["12.9"][0]["en_shear"]["counts"]                          # in neither table
    o = registry.calculate("bolt_joint", {**base, "bolt_class": "A4-80", "en1993": {"fu": 360, "thread_in_shear": False}})
    assert next(c for c in o["checks"] if c["key"] == "en_shear")["limit"] == pytest.approx(0.6 * 800 * fs.thread(10).AN / 1.25)


def test_bolt_joint_calculator_with_en1993():
    out = registry.calculate("bolt_joint", {"d": 10, "layers": [{"t": 10, "E": 210000}, {"t": 10, "E": 210000}], "D_A": 40,
                                            "n": 0.5, "F_A": 3000, "F_Q": 2000, "p_G": 600,
                                            "en1993": {"fu": 360, "e1": 20, "e2": 20}})
    assert out["ok"] and out["kind"] == "bolt_joint"
    keys = {r["key"] for r in out["checks"]}
    assert {"clamp_force", "working_stress", "slip", "fatigue", "surface_pressure", "thread_stripping", "en_shear", "en_bearing",
            "en_punching", "en_combined"} <= keys
    assert out["units"]["M_A"] == "N mm" and out["results"]["M_A"] == pytest.approx(1000 * out["results"]["M_A_Nm"])
    assert out["results"]["d_h"] == 11.0 and out["results"]["d_W"] == 14.63      # ISO 273 medium, ISO 4017 d_w


def test_bolt_group_calculator():
    out = registry.calculate("bolt_group", {"points": [[0, 0], [60, 0], [0, 60], [60, 60]], "V_y": 8000, "M_x": 2e5,
                                            "N": 4000, "M_z": 1.2e5, "d": 12, "t": 10, "en1993": {"fu": 360}})
    assert out["ok"], [c for c in out["self_check"] if not c["ok"]]
    F = np.array(out["results"]["F"])
    assert F.sum() == pytest.approx(4000) and out["results"]["Q_max"] > 2000
    assert {r["key"] for r in out["checks"]} >= {"en_shear", "en_tension"}
