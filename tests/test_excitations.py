"""Base excitations belong to the analysis types that declare them (EXCITATIONS); the session refuses the others."""
import pytest

from feab.analyses import TYPES, excitation_kinds, excitations_of, users_of
from feab.app import CommandError, Session
from feab.model import LoadCase, load_feature

SINE = {"direction": [0, 0, 1], "g": 1.0}
FEATURES = {"sine_base": SINE, "random_base": {"direction": [0, 0, 1], "psd": [[20, 0.01], [2000, 0.01]]},
            "shock_base": {"direction": [0, 0, 1], "srs": [[100, 10], [1000, 50]]},
            "base_acceleration_history": {"direction": [0, 0, 1], "table": [[0, 0], [0.01, 1]]},
            "initial_velocity": {"v": [0, 0, -1000], "parts": ["Block"]}}


def test_every_excitation_feature_has_an_analysis_type():
    assert excitation_kinds() >= set(FEATURES)                 # a module can bring its own
    assert excitations_of("harmonic") == {"sine_base"} and excitations_of("random_vibration") == {"random_base"}
    assert excitations_of("response_spectrum") == {"shock_base"}
    assert users_of("base_acceleration_history") == ["transient", "explicit_dynamics"]
    for kind in ("static", "modal", "buckling", "model_check", "heat"):
        assert excitations_of(kind) == frozenset()
    types = Session(in_process=True).run("analysis_types")["types"]
    assert types["harmonic"]["excitations"] == ["sine_base"] and types["static"]["excitations"] == []


@pytest.mark.parametrize("atype", ["static", "modal", "buckling", "model_check"])
@pytest.mark.parametrize("kind", list(FEATURES))
def test_add_load_refuses_an_excitation_the_type_does_not_use(tmp_path, atype, kind):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("add_analysis", name="A", type=atype)
    with pytest.raises(CommandError, match=f"the {kind} excitation is not used by this analysis type; it belongs to"):
        s.run("add_load", analysis="A", case="Shake", kind=kind, **FEATURES[kind])
    assert s.project.analysis("A").cases == []                 # the refused load makes no case


def test_the_accepting_types_take_their_excitation(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    for atype in TYPES:
        for kind in excitations_of(atype) & set(FEATURES):               # those of a module: its own tests
            name = f"{atype}_{kind}"
            s.run("add_analysis", name=name, type=atype)
            s.run("add_load", analysis=name, case="C", kind=kind, **FEATURES[kind])
            assert s.project.analysis(name).cases[0].loads[0].KIND == kind
    with pytest.raises(CommandError, match="belongs to harmonic"):
        s.run("add_load", analysis="transient_base_acceleration_history", case="C", kind="sine_base", **SINE)


def test_solve_refuses_an_excitation_from_a_project_file(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("add_analysis", name="A", type="static")
    s.project.analysis("A").cases.append(LoadCase(name="Shake", loads=[load_feature({"kind": "sine_base", **SINE})]))
    with pytest.raises(CommandError, match="sine_base excitation is not used"):
        s.run("solve", analysis="A")
