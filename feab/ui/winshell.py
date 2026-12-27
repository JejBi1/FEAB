"""What the FEAB window asks of Windows itself (no effect on other systems): its identity on the taskbar, and the graphics driver
loaded early (`hold_opengl`).

FEAB often runs on the Python of the Microsoft Store. That Python is a packaged app: the taskbar takes the icon of its
package (the Python logo) and ignores `SetCurrentProcessExplicitAppUserModelID`. The properties of the window itself
(`SHGetPropertyStoreForWindow`: System.AppUserModel.ID, RelaunchCommand, RelaunchDisplayNameResource and
RelaunchIconResource) do apply to a packaged process too, so each top-level window gets them: the taskbar then shows
the FEAB icon and pins a button that starts FEAB again."""
from __future__ import annotations

import ctypes
import sys
import threading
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


def set_window_identity(hwnd: int, app_id: str, icon_file: str | Path) -> bool:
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
        for pid, value in ((_PID_RELAUNCH_COMMAND, relaunch_command()),
                           (_PID_RELAUNCH_NAME, "FEAB"),
                           (_PID_RELAUNCH_ICON, f"{Path(icon_file)},0"),
                           (_PID_ID, app_id)):
            pv = _PROPVARIANT(_VT_LPWSTR, 0, 0, 0, value, None)
            ok = set_value(store, ctypes.byref(_PROPERTYKEY(fmtid, pid)), ctypes.byref(pv)) == 0 and ok
        ok = commit(store) == 0 and ok
        release(store)
        return ok
    except (AttributeError, OSError, ValueError):
        return False


def follow_windows(app, app_id: str, icon_file: str | Path) -> None:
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
            set_window_identity(hwnd, app_id, icon_file)
    app.focusWindowChanged.connect(on_focus)
    app._feab_winshell = on_focus                                 # keep a reference


class _PIXELFORMAT(ctypes.Structure):
    _fields_ = [("size", ctypes.c_ushort), ("version", ctypes.c_ushort), ("flags", ctypes.c_ulong), ("type", ctypes.c_ubyte),
                ("color_bits", ctypes.c_ubyte), ("rest", ctypes.c_ubyte * 30)]             # 40 bytes


def hold_opengl(until: threading.Event) -> bool:
    """Load the OpenGL driver and hold it `until` the event: a context of a hidden window of its own. Loading the driver takes most
    of a second, and it is unloaded with the last context; in a thread it goes on beside the imports of the start. False = there
    is no such driver (nothing is held)."""
    if sys.platform != "win32":
        return False
    try:
        user, gdi, gl = (ctypes.WinDLL(n) for n in ("user32", "gdi32", "opengl32"))
        handle, number = ctypes.c_void_p, ctypes.c_int
        for f, result, args in ((user.CreateWindowExW, handle, [ctypes.c_ulong, ctypes.c_wchar_p, ctypes.c_wchar_p, ctypes.c_ulong,
                                                                *[number] * 4, *[handle] * 4]),
                                (user.GetDC, handle, [handle]), (user.ReleaseDC, number, [handle] * 2), (user.DestroyWindow, number, [handle]),
                                (gdi.ChoosePixelFormat, number, [handle] * 2), (gdi.SetPixelFormat, number, [handle, number, handle]),
                                (gl.wglCreateContext, handle, [handle]), (gl.wglDeleteContext, number, [handle]),
                                (gl.wglMakeCurrent, number, [handle] * 2)):
            f.restype, f.argtypes = result, args
        window = user.CreateWindowExW(0, "STATIC", "", 0, 0, 0, 1, 1, None, None, None, None)
        if not window:
            return False
        dc, context = user.GetDC(window), None
        try:
            wanted = _PIXELFORMAT(ctypes.sizeof(_PIXELFORMAT), 1, 0x4 | 0x20 | 0x1, 0, 32)      # window, OpenGL, two buffers
            kind = gdi.ChoosePixelFormat(dc, ctypes.byref(wanted))
            if kind and gdi.SetPixelFormat(dc, kind, ctypes.byref(wanted)):
                context = gl.wglCreateContext(dc)
            if context and gl.wglMakeCurrent(dc, context):      # the driver starts the graphics card here
                until.wait()
                gl.wglMakeCurrent(None, None)
        finally:                                               # in the thread that made them
            if context:
                gl.wglDeleteContext(context)
            user.ReleaseDC(window, dc)
            user.DestroyWindow(window)
        return bool(context)
    except (AttributeError, OSError):
        return False
