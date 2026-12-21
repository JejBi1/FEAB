"""Features of optional modules (`feab.plugins`, entry point group `feab.features`): a module registers its feature kinds in
every process, and a project that uses the kind of a module that is not installed says which module to install."""
from __future__ import annotations

import importlib.util

import pytest

from feab import plugins
from feab.model import SchemaError, load_feature
from feab.model import schema


def test_a_missing_module_is_named(monkeypatch):
    plugins.load()
    monkeypatch.delitem(schema.REGISTRY, "orbit_load", raising=False)     # as without feab-space
    with pytest.raises(SchemaError, match="optional module feab-space, which is not installed"):
        load_feature({"kind": "orbit_load", "selections": ["F1"]}, "analyses[0].cases[0].loads[0]")
    with pytest.raises(SchemaError) as e:                                  # an unknown kind of no module: no hint
        load_feature({"kind": "no_such_kind"}, "x")
    assert "optional module" not in str(e.value)


def test_every_kind_of_a_module_names_an_existing_module():
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "modules"
    for kind, pkg in plugins.MODULE_KINDS.items():
        assert (root / pkg / "pyproject.toml").is_file(), (kind, pkg)
        assert f'"{kind}"' in "".join(p.read_text(encoding="utf-8") for p in (root / pkg).rglob("*.py")), (kind, pkg)


@pytest.mark.skipif(importlib.util.find_spec("feab_space") is None, reason="feab-space is not installed")
def test_the_space_module_registers_the_orbit_load():
    plugins.load()
    assert schema.REGISTRY["orbit_load"].__module__ == "feab_space.orbit_load"
    assert "orbit_load" in schema.features("load", "thermal")
