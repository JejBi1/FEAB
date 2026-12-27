import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
os.environ.setdefault("FEAB_MODEL_CACHE", "off")          # the programs under test keep nothing in the cache folder of the user


@pytest.fixture(scope="module")
def qapp():
    """The QApplication of the widget tests (skipped when another test made a bare QGuiApplication: widgets would crash)."""
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication(["feab"])
    if not isinstance(app, QApplication):
        pytest.skip("the Qt application of this process cannot show widgets")
    return app


def pytest_sessionfinish(session, exitstatus):
    """Free the Qt widgets of the tests while the QApplication still exists. A widget whose signal is connected to one of
    its own methods sits in a reference cycle; without this, the cyclic garbage collector frees it while the interpreter
    shuts down, after the QApplication is gone, and the process ends with an access violation (exit 139 after a green run)."""
    if "PySide6.QtWidgets" not in sys.modules:
        return
    import gc
    from PySide6.QtCore import QCoreApplication, QEvent
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance()
    if app is None:
        return
    for w in QApplication.topLevelWidgets():
        w.close()
        w.deleteLater()
    gc.collect()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    app.processEvents()
