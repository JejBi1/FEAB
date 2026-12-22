"""Windows taskbar identity of a FEAB window (no effect on other systems).

FEAB often runs on the Python of the Microsoft Store. That Python is a packaged app: the taskbar takes the icon of its
package (the Python logo) and ignores `SetCurrentProcessExplicitAppUserModelID`. The properties of the window itself
(`SHGetPropertyStoreForWindow`: System.AppUserModel.ID, RelaunchCommand, RelaunchDisplayNameResource and
RelaunchIconResource) do apply to a packaged process too, so each top-level window gets them: the taskbar then shows
the FEAB icon and pins a button that starts FEAB again."""
from __future__ import annotations

import ctypes
import sys
import uuid
from pathlib import Path

_FMTID = "{9F4C2855-9F79-4B39-A8D0-E1D42DE1D5F3}"          # PKEY_AppUserModel_*
_PID_RELAUNCH_COMMAND, _PID_RELAUNCH_ICON, _PID_RELAUNCH_NAME, _PID_ID = 2, 3, 4, 5
_IID_IPROPERTYSTORE = "{886D8EEB-8CF2-4446-8D02-CDBA1DBDCF99}"
_VT_LPWSTR = 31


class _GUID(ctypes.Structure):
    _fields_ = [("Data1", ctypes.c_ulong), ("Data2", ctypes.c_ushort), ("Data3", ctypes.c_ushort),
                ("Data4", ctypes.c_ubyte * 8)]

    @classmethod
    def of(cls, text: str) -> "_GUID":
        u = uuid.UUID(text)
        g = cls(u.fields[0], u.fields[1], u.fields[2])
        g.Data4[:] = list(u.bytes[8:])
        return g


class _PROPERTYKEY(ctypes.Structure):
    _fields_ = [("fmtid", _GUID), ("pid", ctypes.c_ulong)]


class _PROPVARIANT(ctypes.Structure):
    _fields_ = [("vt", ctypes.c_ushort), ("r1", ctypes.c_ushort), ("r2", ctypes.c_ushort), ("r3", ctypes.c_ushort),
                ("pwszVal", ctypes.c_wchar_p), ("pad", ctypes.c_void_p)]


def relaunch_command() -> str:
    """The command that starts the FEAB window again (a pinned taskbar button runs it); -I as the launchers: the folder it
    starts in is not on sys.path, no user site-packages."""
    exe = Path(sys.executable)
    pyw = exe.with_name("pythonw.exe")
    return f'"{pyw if pyw.is_file() else exe}" -I -m feab.ui'


def set_window_identity(hwnd: int, app_id: str, icon_file: str | Path, name: str = "FEAB",
                        command: str | None = None) -> bool:
    """Give the top-level window `hwnd` the AppUserModelID `app_id` and the taskbar icon `icon_file` (an .ico). True
    when the properties were written; False on another system or when Windows refuses (the window keeps working)."""
    if sys.platform != "win32" or not hwnd:
        return False
    try:
        store = ctypes.c_void_p()
        shell32 = ctypes.windll.shell32
        shell32.SHGetPropertyStoreForWindow.argtypes = [ctypes.c_void_p, ctypes.POINTER(_GUID),
                                                        ctypes.POINTER(ctypes.c_void_p)]
        if shell32.SHGetPropertyStoreForWindow(ctypes.c_void_p(int(hwnd)), ctypes.byref(_GUID.of(_IID_IPROPERTYSTORE)),
                                               ctypes.byref(store)) != 0 or not store:
            return False
        vtbl = ctypes.cast(ctypes.cast(store, ctypes.POINTER(ctypes.c_void_p))[0], ctypes.POINTER(ctypes.c_void_p))
        proto = ctypes.WINFUNCTYPE
        release = proto(ctypes.c_ulong, ctypes.c_void_p)(vtbl[2])
        set_value = proto(ctypes.c_long, ctypes.c_void_p, ctypes.POINTER(_PROPERTYKEY),
                          ctypes.POINTER(_PROPVARIANT))(vtbl[6])
        commit = proto(ctypes.c_long, ctypes.c_void_p)(vtbl[7])
        fmtid = _GUID.of(_FMTID)
        ok = True
        # the relaunch properties first, the ID last (the shell reads them when the ID changes)
        for pid, value in ((_PID_RELAUNCH_COMMAND, command or relaunch_command()),
                           (_PID_RELAUNCH_NAME, name),
                           (_PID_RELAUNCH_ICON, f"{Path(icon_file)},0"),
                           (_PID_ID, app_id)):
            pv = _PROPVARIANT(_VT_LPWSTR, 0, 0, 0, value, None)
            ok = set_value(store, ctypes.byref(_PROPERTYKEY(fmtid, pid)), ctypes.byref(pv)) == 0 and ok
        ok = commit(store) == 0 and ok
        release(store)
        return ok
    except (AttributeError, OSError, ValueError):
        return False


def follow_windows(app, app_id: str, icon_file: str | Path, name: str = "FEAB") -> None:
    """Give every top-level window of `app` the identity of `set_window_identity` when it first gets the focus (a new
    window gets it when it opens). A signal, not an event filter: nothing runs for the other events."""
    if sys.platform != "win32":
        return
    done: set[int] = set()

    def on_focus(win) -> None:
        if win is None:
            return
        hwnd = int(win.winId())
        if hwnd and hwnd not in done:
            done.add(hwnd)
            set_window_identity(hwnd, app_id, icon_file, name)
    app.focusWindowChanged.connect(on_focus)
    app._feab_winshell = on_focus                                 # keep a reference
