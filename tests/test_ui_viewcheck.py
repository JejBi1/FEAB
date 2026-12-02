"""`feab ui --check-view`: the verdict from the picture of the screen and the render of the view (`feab.ui.viewcheck`).
The real check needs a desktop; here the comparison of pictures and the refusal without a screen."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
from PySide6.QtGui import QColor, QImage, QPainter  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from feab.ui.viewcheck import check_view, compare  # noqa: E402

app = QApplication.instance() or QApplication([])


def picture(kind: str, w: int = 300, h: int = 200) -> QImage:
    img = QImage(w, h, QImage.Format.Format_RGB32)
    img.fill(QColor(40, 42, 48))
    if kind == "model":                                         # a coloured bar on the dark background
        p = QPainter(img)
        p.fillRect(120, 20, 50, 160, QColor(30, 120, 220))
        p.fillRect(120, 120, 50, 60, QColor(220, 60, 40))
        p.end()
    elif kind == "other":                                       # something else: stripes across
        p = QPainter(img)
        for y in range(0, h, 20):
            p.fillRect(0, y, w, 10, QColor(200, 200, 200))
        p.end()
    elif kind == "black":
        img.fill(QColor(0, 0, 0))
    return img


def test_compare_pictures():
    model = picture("model")
    assert compare(model, model)["verdict"] == "visible"
    scaled = model.scaled(450, 300)                             # the screen at another device pixel ratio
    assert compare(scaled, model)["verdict"] == "visible" and compare(scaled, model)["correlation"] > 0.95
    assert compare(picture("black"), model)["verdict"] == "not visible"
    assert compare(picture("other"), model)["verdict"] == "covered"
    assert compare(model, picture("empty"))["verdict"] == "nothing drawn"
    assert np.isfinite(compare(picture("black"), picture("empty"))["correlation"])


def test_no_verdict_without_a_screen():
    assert check_view()["verdict"] == "no screen"
