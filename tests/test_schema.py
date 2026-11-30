import json

import pytest

from feab.model import Project, SchemaError, describe, dump, load, load_feature
from feab.model.schema import features


def test_project_round_trip():
    p = Project.from_json(json.dumps({
        "geometry": {"kind": "boxes", "boxes": [[0, 0, 0, 10, 10, 100]]},
        "materials": [{"name": "Steel", "E": 210000}],
        "selections": [{"name": "End", "plane": {"point": [0, 0, 100], "normal": [0, 0, 1]}}],
        "analyses": [{"name": "Static", "supports": [{"kind": "fixed", "selection": "End"}],
                      "cases": [{"name": "LC1", "loads": [{"kind": "pressure", "selection": "End", "value": 1}]}]}]}))
    assert p.analyses[0].cases[0].loads[0].value == 1.0
    again = Project.from_json(p.to_json())
    assert dump(again) == dump(p)


def test_unknown_key_is_an_error():
    with pytest.raises(SchemaError, match="unknown key"):
        Project.from_json(json.dumps({"materials": [{"name": "S", "E": 1, "young": 2}]}))


def test_range_and_type():
    with pytest.raises(SchemaError, match="maximum"):
        Project.from_json(json.dumps({"materials": [{"name": "S", "E": 1, "nu": 0.6}]}))
    with pytest.raises(SchemaError, match="number"):
        load_feature({"kind": "pressure", "selection": "A", "value": "x"})


def test_feature_domain_is_checked():
    with pytest.raises(SchemaError, match="unknown feature kind"):
        Project.from_json(json.dumps({"analyses": [{"name": "A", "supports": [{"kind": "pressure", "selection": "x", "value": 1}]}]}))


def test_describe_has_units_and_help():
    d = describe(features()["pressure"])
    assert d["properties"]["value"]["unit"] == "MPa"
    assert d["required"] == ["selection", "value"]
    assert d["x-domain"] == "load"


def test_displacement_needs_a_component():
    with pytest.raises(SchemaError, match="at least one"):
        load_feature({"kind": "displacement", "selection": "A"})


def test_newer_file_is_refused():
    with pytest.raises(SchemaError, match="version"):
        load(Project, {"version": 99})


@pytest.mark.parametrize("bad", ["NaN", "Infinity", "-Infinity", "1" + "0" * 400])
def test_non_finite_numbers_are_refused_and_do_not_pass_the_range_check(bad):
    """json.loads accepts NaN / Infinity; NaN compares false with every bound, so it would pass min / max unnoticed."""
    with pytest.raises(SchemaError, match="finite"):
        Project.from_json('{"materials": [{"name": "S", "E": 1, "nu": %s}]}' % bad)       # nu has min and max
    with pytest.raises(SchemaError, match="finite"):
        load_feature(json.loads('{"kind": "pressure", "selection": "A", "value": %s}' % bad))
    assert Project.from_json('{"materials": [{"name": "S", "E": 1, "nu": 0.25}]}').materials[0].nu == 0.25


def test_tuple_schema_has_one_schema_per_position():
    """list[tuple[str, str, float]] (weld fatigue pairs): the third item is a number, not a string; tuple[X, ...] is a list."""
    import dataclasses as dc
    from feab.model.schema import field

    @dc.dataclass
    class Rows:
        pairs: list[tuple[str, str, float]] = field(default_factory=list)
        vec: tuple[float, float, float] = (0.0, 0.0, 0.0)
        many: tuple[float, ...] = ()

    props = describe(Rows)["properties"]
    assert props["pairs"]["items"] == {"type": "array", "minItems": 3, "maxItems": 3, "items": False,
                                       "prefixItems": [{"type": "string"}, {"type": "string"}, {"type": "number"}]}
    assert props["vec"] == {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3, "default": [0.0, 0.0, 0.0]}
    assert props["many"]["items"] == {"type": "number"} and "maxItems" not in props["many"]
    got = load(Rows, {"pairs": [["A", "", 1e5]], "many": [1, 2, 3, 4]})
    assert got.pairs == [("A", "", 1e5)] and got.many == (1.0, 2.0, 3.0, 4.0)
    with pytest.raises(SchemaError, match=r"many\[1\]: a number"):
        load(Rows, {"many": [1, "x"]})
    with pytest.raises(SchemaError, match=r"pairs\[0\]\[2\]: a number"):
        load(Rows, {"pairs": [["A", "B", "C"]]})
    weld = describe(features()["weld"])               # the real plugin schema
    fatigue = next(p for p in weld["properties"].values() if "pairs" in p.get("properties", {}))
    assert fatigue["properties"]["pairs"]["items"]["prefixItems"][2] == {"type": "number"}
