"""Modal dialogs that do not outlive their use, and message boxes that show their text as plain text.

A dialog made with a parent belongs to that parent: after `exec()` it is only hidden, and it lives on as a child of the
window. Each material dialog, library, check or report opened stays in memory then, and every later restyle (theme, icon
size) and `findChildren` walks all of them; after a few dozen dialogs a theme switch took most of a second.

    dlg = MaterialDialog(..., parent=self)
    with modal(dlg) as ok:
        if ok:
            values = dlg.values()

`modal` runs the dialog, yields whether it was accepted and deletes the dialog afterwards (`deleteLater`, so its values can
still be read inside the block).

Message boxes carry names and values from project and STEP files (an analysis, a selection, a part, an error that quotes
a value of the file). Qt shows a text that looks like HTML as rich text: a name '<img src="file://host/share/x.png">' made
Qt read that network path (on Windows an SMB connection that sends the user's NTLM hash), an '<a href=...>' became a link
that starts any program, and a project that failed to open showed its error that way without a click. `message` shows the
text as plain text and offers no link. Importing this module makes the static functions `QMessageBox.information`,
`question`, `warning` and `critical` use it (same arguments, same answer), so every message box of the window is plain text;
the modules of the window import `QMessageBox` from here."""
from __future__ import annotations

import inspect
from contextlib import contextmanager
from typing import Iterator

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog, QMessageBox, QWidget

from feab.ui import i18n

Button = QMessageBox.StandardButton


@contextmanager
def modal(dlg: QDialog) -> Iterator[bool]:
    try:
        yield dlg.exec() == QDialog.DialogCode.Accepted
    finally:
        if hasattr(dlg, "deleteLater"):                       # a stand-in without it (tests) is left alone
            dlg.deleteLater()


def message(icon: QMessageBox.Icon, parent: QWidget | None, title: str, text: str, buttons=Button.Ok,
            default=Button.NoButton) -> QMessageBox.StandardButton:
    """A modal message box with `text` as plain text and no link. The buttons, the default button and the answer are those
    of the static `QMessageBox.warning` & co. (the standard button clicked; Escape gives the escape button)."""
    box = QMessageBox(icon, str(title), i18n.problem(text), Button.NoButton, parent)
    box.setTextFormat(Qt.TextFormat.PlainText)
    box.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)          # the text can be copied
    bits, want = int(getattr(buttons, "value", buttons)), int(getattr(default, "value", default))
    bit = Button.Ok.value
    while bit <= Button.RestoreDefaults.value:                # the order and the default of QMessageBox::warning
        if bits & bit:
            b = box.addButton(Button(bit))
            first = bit == want if want else box.buttonRole(b) == QMessageBox.ButtonRole.AcceptRole
            if first and box.defaultButton() is None:
                box.setDefaultButton(b)
        bit <<= 1
    try:
        if box.exec() == -1:
            return Button.Cancel
        clicked = box.clickedButton()
        return box.standardButton(clicked) if clicked is not None else Button.NoButton
    finally:
        box.deleteLater()


def _static(icon: QMessageBox.Icon, buttons: QMessageBox.StandardButton) -> staticmethod:
    def show(parent: QWidget | None, title: str, text: str, buttons=buttons, defaultButton=Button.NoButton):
        return message(icon, parent, title, text, buttons, defaultButton)
    return staticmethod(show)


for _name, _icon, _buttons in (("information", QMessageBox.Icon.Information, Button.Ok),
                               ("question", QMessageBox.Icon.Question, Button.Yes | Button.No),
                               ("warning", QMessageBox.Icon.Warning, Button.Ok),
                               ("critical", QMessageBox.Icon.Critical, Button.Ok)):
    if inspect.isbuiltin(getattr(QMessageBox, _name)):        # Qt's own function; a stand-in put there first (tests) stays
        setattr(QMessageBox, _name, _static(_icon, _buttons))
