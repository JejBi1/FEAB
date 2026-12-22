"""A feature of a kind that is not registered here: an error where a feature is added, kept as inactive when a project is opened
(the whole behaviour with a real missing module: `test_module_interface.py`)."""
from __future__ import annotations

import json

import pytest

from feab.model import Project, SchemaError, load_feature
from feab.model.schema import InactiveFeature

UNKNOWN = {"kind": "no_such_kind", "selections": ["F1"], "nested": {"a": [1, 2]}}


def test_an_unknown_kind_is_an_error_outside_a_project_file():
    with pytest.raises(SchemaError, match="unknown feature kind 'no_such_kind'"):
        load_feature(UNKNOWN, "analyses[0].cases[0].loads[0]")


def test_a_project_keeps_an_unknown_feature_unchanged():
    d = {"analyses": [{"name": "A", "type": "static", "cases": [{"name": "C", "loads": [UNKNOWN]}]}],
         "modules": {"no_such_kind": "feab-none"}}
    p = Project.from_json(json.dumps(d))
    f = p.analyses[0].cases[0].loads[0]
    assert isinstance(f, InactiveFeature) and f.KIND == "no_such_kind"
    [why] = p.inactive(p.analyses[0])
    assert "feab-none" in why and "not installed" in why
    again = json.loads(p.to_json())
    assert again["analyses"][0]["cases"][0]["loads"] == [UNKNOWN] and again["modules"] == d["modules"]
