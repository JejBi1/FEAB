"""The built-in material library (feab/model/data/materials.json): valid entries, groups, equivalents in other standards."""
import json

import pytest

from feab.model import library
from feab.model.library import library_groups, library_materials, library_to_material

GROUPS = ["Structural steel", "Engineering steel", "Stainless steel", "Tool steel", "Cast iron and cast steel", "Aluminium",
          "Copper alloys", "Titanium, nickel, magnesium", "Plastics", "Other"]
STANDARD_KEYS = ["EN", "W.Nr.", "ČSN", "DIN (old)", "ASTM / AISI", "UNS", "JIS", "GB"]
# plausible E [MPa] and rho [t/mm^3] of each group
RANGES = {
    "Structural steel": ((190000, 215000), (7.0e-9, 8.1e-9)),
    "Engineering steel": ((190000, 215000), (7.0e-9, 8.1e-9)),
    "Stainless steel": ((190000, 220000), (7.0e-9, 8.1e-9)),
    "Tool steel": ((190000, 225000), (7.0e-9, 8.3e-9)),
    "Cast iron and cast steel": ((80000, 215000), (6.8e-9, 8.0e-9)),
    "Aluminium": ((65000, 75000), (2.5e-9, 2.9e-9)),
    "Copper alloys": ((90000, 135000), (7.4e-9, 9.0e-9)),
    "Titanium, nickel, magnesium": ((40000, 215000), (1.7e-9, 8.5e-9)),
    "Plastics": ((300, 20000), (0.85e-9, 2.3e-9)),
    "Other": ((5000, 80000), (3e-10, 2.6e-9)),
}
ENTRIES = library_materials()


def test_the_file_format():
    raw = library._FILE.read_bytes()
    assert b"\r\n" not in raw and raw.endswith(b"}\n")
    d = json.loads(raw.decode("utf-8"))
    assert raw.decode("utf-8") == json.dumps(d, indent=2, ensure_ascii=False) + "\n"
    assert "MPa" in d["units"] and "approximate" in d["note"]


def test_ids_are_unique_and_the_groups_are_in_order():
    ids = [e["id"] for e in ENTRIES]
    assert len(ids) == len(set(ids)) and len({i.lower() for i in ids}) == len(ids)
    assert library_groups() == GROUPS
    assert len(ENTRIES) >= 55
    # the entries of a group are together
    order = [GROUPS.index(e["group"]) for e in ENTRIES]
    assert order == sorted(order)


@pytest.mark.parametrize("entry", ENTRIES, ids=lambda e: e["id"])
def test_every_entry_is_a_plausible_material(entry):
    m = library_to_material(entry["id"])
    assert entry["source"] and entry["name"] and entry["designation"]
    (e_lo, e_hi), (r_lo, r_hi) = RANGES[entry["group"]]
    assert e_lo <= m.E <= e_hi and r_lo <= m.rho <= r_hi
    assert 0.2 <= m.nu <= (0.49 if entry["group"] == "Plastics" else 0.45) and 1e-6 < m.alpha < 3e-4 and 0.1 < m.k < 500 and 300 < m.cp < 2000
    if m.Re > 0 and m.Rm > 0:
        assert m.Re <= m.Rm


@pytest.mark.parametrize("entry", ENTRIES, ids=lambda e: e["id"])
def test_the_standards_and_the_standard_values(entry):
    std = entry["standards"]
    assert isinstance(std, dict) and std
    assert all(k in STANDARD_KEYS for k in std)
    assert list(std) == [k for k in STANDARD_KEYS if k in std]                   # the order of the list
    assert all(isinstance(v, str) and v.strip() for v in std.values())
    for v in entry.get("standard_values", []):
        assert set(v) == {"standard", "Re", "Rm", "note"} and v["standard"] and v["note"]
        assert 0 <= v["Re"] <= v["Rm"] and v["Rm"] > 0


def test_the_standard_values_of_the_main_grades():
    by_id = {e["id"]: e for e in ENTRIES}
    for key in ("S235JR", "S275JR", "S355J2", "E295", "E335", "S460N", "C45E", "42CrMo4", "1.4301", "1.4404", "6061-T6",
                "6082-T6", "Ti-6Al-4V"):
        assert by_id[key].get("standard_values"), key
    assert {"standard": "ASTM A36", "Re": 250, "Rm": 400} .items() <= by_id["S235JR"]["standard_values"][1].items()
    assert by_id["1.4301"]["standards"]["ASTM / AISI"] == "304" and by_id["S235JR"]["standards"]["GB"] == "Q235B"


def test_the_filled_equivalents_and_values():
    by_id = {e["id"]: e for e in ENTRIES}
    assert by_id["S275JR"]["standards"]["ČSN"] == "11 443"
    assert by_id["1.4404"]["standards"]["ČSN"] == "17 349" and by_id["1.4571"]["standards"]["ČSN"] == "17 348"
    assert [by_id[f"EN-GJS-{g}"]["standards"]["ČSN"] for g in ("400-15", "500-7", "600-3", "700-2")] == \
        ["42 2304", "42 2305", "42 2306", "42 2307"]
    assert by_id["EN-GJL-200"]["standards"]["UNS"] == "F12101" and by_id["AlSi10Mg-T6"]["standards"]["UNS"] == "A13600"
    # Rp0.2 minimum of the copper alloy states, producer values where the standard gives hardness only
    assert (by_id["CuZn37"]["props"]["Re"], by_id["CuAl10Ni5Fe4"]["props"]["Re"]) == (170, 320)
    assert by_id["CuSn8"]["props"]["Re"] == 0 and by_id["CuZn39Pb3"]["props"]["Re"] == 0      # only a maximum Rp0.2
    assert by_id["16MnCr5"]["props"]["Rm"] == 900 and (by_id["100Cr6"]["props"]["Re"], by_id["100Cr6"]["props"]["Rm"]) == (410, 700)
    ptfe = by_id["PTFE"]["props"]
    assert ptfe["nu"] == 0.46 and 300 <= ptfe["E"] <= 800 and ptfe["Re"] == 0 and ptfe["Rm"] > 0
    m = library_to_material("PTFE")
    assert m.nu == 0.46 and m.E == ptfe["E"]                                    # the schema takes nu up to 0.4999


def test_the_original_entries_are_kept():
    ids = {e["id"] for e in ENTRIES}
    assert {"S235JR", "S355J2", "42CrMo4", "1.4301", "6061-T6", "6082-T6", "5754-H22", "EN-GJL-250", "EN-GJS-400-15",
            "Ti-6Al-4V", "Cu-ETP", "POM-C", "PA6"} <= ids
    assert ENTRIES[0]["id"] == "S235JR"


TABLED = ["S235JR-T", "S275JR-T", "S355J2-T", "P265GH", "P355GH", "1.4301-T", "1.4307-T", "1.4404-T", "1.4571-T",
          "6060-T66-T", "6061-T6-T", "6082-T6-T"]


def test_the_temperature_tables_validate_and_stay_out_of_the_base_grades():
    """The tables load into a valid Material (rising T, positive E, k, cp); the everyday grades keep no table (a table
    makes every analysis without a temperature state warn), their tables are in the entries "<id>-T" next to them."""
    by_id = {e["id"]: e for e in ENTRIES}
    for key in TABLED:
        m = library_to_material(key)
        assert len(m.temperature_table) >= 5, key
        assert "temperature" in by_id[key]["source"].lower() or "degC" in by_id[key]["source"]
    assert {e["id"] for e in ENTRIES if e["props"].get("temperature_table")} == set(TABLED)
    for base in ("S235JR", "1.4301", "6061-T6"):
        assert not library_to_material(base).temperature_table
        ids = [e["id"] for e in ENTRIES]
        assert ids.index(base + "-T") == ids.index(base) + 1


def test_the_temperature_tables_match_the_standards():
    from feab.kernel.temperature import property_at
    at = lambda key, p, T: property_at(library_to_material(key).temperature_table, p, None, T)  # noqa: E731
    # EN 1993-1-2 table 3.1: k_E 0.70 at 400, 0.31 at 600; k_y 1 at 400, 0.78 at 500, 0.11 at 800 (S355: fy = 355)
    assert at("S355J2-T", "E", 400) == pytest.approx(0.70 * 210000) and at("S355J2-T", "E", 600) == pytest.approx(0.31 * 210000)
    assert (at("S355J2-T", "Re", 400), at("S355J2-T", "Re", 500), at("S355J2-T", "Re", 800)) == pytest.approx(
        (355, 0.78 * 355, 0.11 * 355), abs=0.06)
    assert at("S235JR-T", "Re", 550) == pytest.approx(235 * (0.78 + 0.47) / 2, abs=0.1)     # linear between the rows
    # 3.4.1: lambda = 54 - 3.33e-2 T, 27.3 from 800; cp(20) = 439.8, cp(735) = 5000, 650 from 900; secant alpha from 20
    assert at("S275JR-T", "k", 400) == pytest.approx(54 - 3.33e-2 * 400) and at("S275JR-T", "k", 1000) == pytest.approx(27.3)
    assert at("S275JR-T", "cp", 20) == pytest.approx(439.8, abs=0.1) and at("S275JR-T", "cp", 735) == pytest.approx(5000)
    assert at("S275JR-T", "cp", 1000) == 650
    assert at("S235JR-T", "alpha", 400) * 380 == pytest.approx(1.2e-5 * 400 + 0.4e-8 * 400 ** 2 - 2.416e-4, rel=1e-3)
    assert at("S235JR-T", "alpha", 800) * 780 == pytest.approx(1.1e-2, rel=1e-3)
    # EN 10028-2 Rp0.2 (t <= 16 mm): P265GH 241 at 100, 150 at 400; P355GH 275 at 200
    assert (at("P265GH", "Re", 100), at("P265GH", "Re", 400), at("P355GH", "Re", 200)) == (241, 150, 275)
    assert at("P355GH", "Re", 20) == 355
    # EN 10088-2 table 15 / EN 10088-1 table A.3: 1.4301 Rp0.2 127 at 200, 1.4404 98 at 550, E 172 GPa at 400,
    # 1.4571 mean alpha 18.5e-6 at 400
    assert (at("1.4301-T", "Re", 200), at("1.4404-T", "Re", 550), at("1.4307-T", "Re", 300)) == (127, 98, 100)
    assert at("1.4404-T", "E", 400) == 172000 and at("1.4571-T", "alpha", 400) == pytest.approx(18.5e-6)
    # EN 1999-1-2: E 60 200 at 200 (table 2); k_0 6082 T6 0.65 at 200, 6061 T6 0.31 at 300 (table 1a); cp = 0.41 T + 903
    re6082 = library_to_material("6082-T6").Re
    assert at("6082-T6-T", "E", 200) == 60200 and at("6082-T6-T", "Re", 200) == pytest.approx(0.65 * re6082, abs=0.06)
    assert at("6061-T6-T", "Re", 300) == pytest.approx(0.31 * library_to_material("6061-T6").Re, abs=0.06)
    assert at("6061-T6-T", "cp", 300) == pytest.approx(0.41 * 300 + 903) and at("6061-T6-T", "k", 100) == pytest.approx(197)
    assert at("6060-T66-T", "alpha", 300) * 280 == pytest.approx(
        0.1e-7 * (300 ** 2 - 20 ** 2) + 22.5e-6 * (300 - 20), rel=1e-3)


CSN = [e for e in ENTRIES if e.get("family") == "ČSN"]


def test_the_czech_steels_with_their_states():
    """ČSN 41 xxxxx grades: one entry per state (supplementary number), found without spaces, with the other states."""
    from feab.model.library import csn_data, library_material
    assert len(CSN) >= 150 and len({e["csn"]["grade"] for e in CSN}) >= 100
    e = library_material("12 050.6")                                   # the number alone, with or without "ČSN"
    assert e["id"] == "ČSN 12 050.6" and library_material("csn 12050.6")["id"] == e["id"]
    assert e["standards"]["ČSN"] == "12 050.6" and e["standards"]["EN"].startswith("C45")
    assert {"ČSN 12 050.1", "ČSN 12 050.6"} <= set(e["csn"]["variants"]) and e["csn"]["related"] == "C45E"
    assert [m["id"] for m in library_materials("12050", family="ČSN")][:2] == ["ČSN 12 050.1", "ČSN 12 050.6"]
    assert not library_materials("12050", family="ČSN")[0]["id"].startswith("C45")
    assert library_materials("11 375", family="EN")[0]["id"] == "S235JR"           # the EN grade by its ČSN number
    codes = csn_data()["state_codes"]
    assert set(codes) == {f".{i}" for i in range(10)} and all(v["cs"] and v["en"] for v in codes.values())
    for m in CSN:
        st = m["csn"]
        assert m["id"] == f"ČSN {st['grade']}{st['state']}" and m["id"] in st["variants"]
        assert st["state_text"]["cs"] and st["state_text"]["en"] and m["source"]
        assert m["props"]["Rm"] > 0 and 0 <= m["props"]["Re"] <= m["props"]["Rm"] <= 2500, m["id"]
        assert st["related"] == "" or st["related"] in {x["id"] for x in ENTRIES}


def test_czech_steels_with_their_own_physical_data():
    """The manganese, the chromium cast and the duplex steels do not take E, alpha, k of 1.4301."""
    from feab.model.library import library_material
    get = lambda key: {**library_material(key)["props"], "source": library_material(key)["source"]}
    for key in ("ČSN 17 618.9", "ČSN 42 2920.4", "ČSN 42 2921.4"):          # BÖHLER K700 (1.3401)
        m = get(key)
        assert (m["E"], m["alpha"], m["k"], m["rho"], m["cp"]) == (190000, 1.82e-5, 13, 7.9e-9, 500) and "K700" in m["source"]
    for key in ("ČSN 42 2904.5", "ČSN 42 2905.5", "ČSN 42 2906.5"):          # 13 % Cr, martensitic: as 1.4021
        assert get(key)["k"] == 30 and get(key)["alpha"] == 1.05e-5
    assert get("ČSN 42 2911.2")["alpha"] == 1e-5 and get("ČSN 42 2914.2")["k"] == 18
    assert get("ČSN 42 2943.4")["alpha"] == 1.3e-5 and get("ČSN 42 2931.4")["alpha"] == 1.6e-5
