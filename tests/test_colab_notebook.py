"""The Google Colab notebook (examples/colab): written by its generator (in sync), valid nbformat 4, the setup cells
(FEAB from a ZIP / Drive / git, CalculiX of Ubuntu, pip install -e) and the example cells. The example cells themselves
run in the CI of this repository only as far as the session commands go (tests of the commands they use)."""
import pytest
pytestmark = pytest.mark.slow
import json
from pathlib import Path

NB = Path(__file__).resolve().parents[1] / "examples" / "colab"


def test_notebook_is_in_sync_and_valid():
    import importlib.util
    spec = importlib.util.spec_from_file_location("make_notebook", NB / "make_notebook.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    on_disk = json.loads((NB / "FEAB_Colab.ipynb").read_text(encoding="utf-8"))
    assert on_disk == json.loads(json.dumps(mod.notebook())), "run python examples/colab/make_notebook.py"
    assert on_disk["nbformat"] == 4
    code = ["".join(c["source"]) for c in on_disk["cells"] if c["cell_type"] == "code"]
    assert any("calculix-ccx" in c and "pip -q install -e /content/FEAB" in c for c in code)
    assert any('FEAB_CCX' in c for c in code) and any('"report"' in c for c in code)
    for c in code:
        if not c.startswith("%%"):
            compile(c.replace("%%bash", ""), "cell", "exec")


def test_sources_are_listed():
    nb = json.loads((NB / "FEAB_Colab.ipynb").read_text(encoding="utf-8"))
    src = "".join(nb["cells"][1]["source"])
    assert 'SOURCE = "upload"' in src and "DRIVE_ZIP" in src and "GIT_URL" in src
