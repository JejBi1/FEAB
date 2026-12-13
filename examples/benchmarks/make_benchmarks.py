"""Write the benchmark projects of docs/verification (NAFEMS benchmarks and classical problems) into this folder: one
`<name>.feab.json` per model at the mesh of the verification gate, its STEP file next to it (a relative path).

    .venv\\Scripts\\python examples\\benchmarks\\make_benchmarks.py

The models are the functions of `feab.app.verification` (they save the project before they solve it). NAFEMS LE11 takes
its temperature T = r + z as a `temperature_expression` load.
"""
from __future__ import annotations

import json
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

from feab.app import verification as V  # noqa: E402

MODELS = {
    "nafems_le10": lambda wd, p: V.le10_model(wd, 120.0, save=p),
    "nafems_le11": lambda wd, p: V.le11_model(wd, 100.0, save=p),
    "nafems_le1_2d": lambda wd, p: V.le1_2d_model(wd, 100.0, save=p),
    "nafems_fv32": lambda wd, p: V.fv32_model(wd, 250.0, save=p),
    "nafems_fv41": lambda wd, p: V.fv41_model(wd, 200.0, save=p),
    "nafems_fv52": lambda wd, p: V.fv52_model(wd, 2000.0, save=p),
    "nafems_nl2_elastic": lambda wd, p: V.nl2_elastic_model(wd, 5.0, save=p),
    "nafems_nl2_plastic": lambda wd, p: V.nl2_model(wd, 10.0, save=p),
    "nafems_t3": lambda wd, p: V.t3_model(wd, save=p),
    "nafems_t4": lambda wd, p: V.t4_model(wd, save=p),
    "scordelis_lo_roof": lambda wd, p: V.roof_model(wd, 475.0, save=p),
    "plate_buckling": lambda wd, p: V.plate_buckling_model(wd, 0.05, save=p),
}


def main(names=None) -> None:
    work = Path(tempfile.mkdtemp(prefix="benchmarks_", dir=HERE.parents[1] / ".scratch"))
    for name in names or MODELS:
        project = HERE / f"{name}.feab.json"
        values = MODELS[name](work / name, project)
        data = json.loads(project.read_text(encoding="utf-8"))
        geo = data.get("geometry", {})
        if geo.get("kind") == "step":
            src = Path(geo["path"])
            shutil.copyfile(src, HERE / f"{name}.step")
            geo["path"] = f"{name}.step"
            project.write_text(json.dumps(data, indent=1), encoding="utf-8")
        print(f"{name}: {values['own'] if not isinstance(values['own'], dict) else '...'}")
    shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
