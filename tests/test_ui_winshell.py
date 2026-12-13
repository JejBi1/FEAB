"""Taskbar identity of the FEAB windows (feab.ui.winshell)."""
import sys

import pytest

from feab.ui import winshell


def test_no_window_no_identity():
    assert winshell.set_window_identity(0, "FEAB.FEAB", "app.ico") is False


def test_relaunch_command_starts_the_window():
    cmd = winshell.relaunch_command()
    assert cmd.endswith("-m feab.ui") and cmd.startswith('"')


@pytest.mark.skipif(sys.platform != "win32", reason="Windows taskbar")
def test_identity_of_a_real_window():
    pytest.importorskip("PySide6")
    from PySide6.QtGui import QGuiApplication
    from PySide6.QtWidgets import QApplication, QWidget
    from feab.ui import theme
    app = QApplication.instance() or QApplication([])
    if QGuiApplication.platformName() == "offscreen":
        pytest.skip("no native windows")
    w = QWidget()
    assert winshell.set_window_identity(int(w.winId()), theme.APP_ID, theme.APP_ICON_FILES[0]) is True
    w.close()
    del app
