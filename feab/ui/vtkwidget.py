"""The VTK widget of the 3D views: VTK renders into its own offscreen framebuffer, and Qt paints the finished frame.

Why not the stock `QVTKRenderWindowInteractor`: it gives VTK a native child window with a double-buffered OpenGL surface.
Some drivers (measured: AMD Radeon, driver 24.9, VTK 9.7) rebuild that surface on every change of the window size, which
took 0.8 s each time: the first show of the view, every switch between the result phase and the others (the display panel
changes the width of the view) and every step of resizing the main window froze the window. An offscreen framebuffer
changes its size in microseconds; reading the frame back and painting it costs about 2 to 7 ms at the usual sizes
(20 ms at 1920 x 1080), so turning the model stays smooth.

The mouse, wheel and key events are those of `QVTKRenderWindowInteractor` (inherited): only the creation and the painting
differ."""
from __future__ import annotations

import os

import numpy as np
import vtkmodules.vtkRenderingOpenGL2
from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QImage, QPainter
from PySide6.QtWidgets import QSizePolicy, QWidget
from vtkmodules.qt.QVTKRenderWindowInteractor import QVTKRenderWindowInteractor
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkObject, vtkUnsignedCharArray
from vtkmodules.vtkRenderingCore import vtkRenderWindow
from vtkmodules.vtkRenderingUI import vtkGenericRenderWindowInteractor

_PRIVATE = "_QVTKRenderWindowInteractor__"                 # the name-mangled state of the inherited event handlers


def offscreen_window() -> vtkRenderWindow:
    """A new offscreen render window. `vtkRenderWindow()` first tests OpenGL in a window of its own and closes it, and some
    drivers (measured: AMD Radeon, driver 24.9, VTK 9.7) then start from nothing again for the real window, 2 s more. On
    Windows the real window therefore opens before the same test. Without OpenGL 3.2 VTK chooses, as it does when
    VTK_DEFAULT_OPENGL_WINDOW asks for another window (OSMesa)."""
    win32 = getattr(vtkmodules.vtkRenderingOpenGL2, "vtkWin32OpenGLRenderWindow", None)
    if win32 is not None and not os.environ.get("VTK_DEFAULT_OPENGL_WINDOW"):
        rw = win32()
        rw.SetOffScreenRendering(1)
        shown = vtkObject.GetGlobalWarningDisplay()
        vtkObject.SetGlobalWarningDisplay(0)                    # a failed start is no error yet: VTK chooses another window
        try:
            rw.Initialize()
            if rw.SupportsOpenGL():
                return rw
        finally:
            vtkObject.SetGlobalWarningDisplay(shown)
    rw = vtkRenderWindow()
    rw.SetOffScreenRendering(1)
    return rw


class OffscreenVTKWidget(QVTKRenderWindowInteractor):
    """A `QVTKRenderWindowInteractor` whose render window draws offscreen; each finished frame is copied into a QImage
    and painted by Qt (an ordinary, non-native widget)."""

    def __init__(self, parent: QWidget | None = None) -> None:
        QWidget.__init__(self, parent)                          # not the base __init__: it makes a native OpenGL window
        self._ActiveButton = Qt.MouseButton.NoButton
        for name, value in (("saveX", 0), ("saveY", 0), ("saveModifiers", Qt.KeyboardModifier.NoModifier),
                            ("saveButtons", Qt.MouseButton.NoButton), ("wheelDelta", 0)):
            setattr(self, _PRIVATE + name, value)
        self._RenderWindow = offscreen_window()
        self._Iren = vtkGenericRenderWindowInteractor()
        self._Iren.SetRenderWindow(self._RenderWindow)
        self._pixels = vtkUnsignedCharArray()
        self._image: QImage | None = None
        self._painting = False

        self.setAttribute(Qt.WidgetAttribute.WA_OpaquePaintEvent)
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.WheelFocus)
        self.setSizePolicy(QSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding))

        self._Timer = QTimer(self)
        self._Timer.timeout.connect(self.TimerEvent)
        self._Iren.AddObserver("CreateTimerEvent", self.CreateTimer)
        self._Iren.AddObserver("DestroyTimerEvent", self.DestroyTimer)
        self._RenderWindow.AddObserver("CursorChangedEvent", self.CursorChangedEvent)
        self._RenderWindow.AddObserver("EndEvent", self._frame_done)
        if self.parent():
            self.parent().destroyed.connect(self.close, Qt.ConnectionType.DirectConnection)

    # ------------------------------------------------------------------------------------------------ frames
    def _frame_done(self, *_args) -> None:
        """Copy the frame VTK has just finished into the image that `paintEvent` draws."""
        rw = self._RenderWindow
        w, h = rw.GetSize()
        if w < 1 or h < 1:
            return
        rw.GetRGBACharPixelData(0, 0, w - 1, h - 1, 0, self._pixels)
        a = vtk_to_numpy(self._pixels)
        if a.size != w * h * 4:
            return
        a = np.ascontiguousarray(a.reshape(h, w, 4)[::-1])       # VTK rows start at the bottom
        img = QImage(a.data, w, h, 4 * w, QImage.Format.Format_RGBX8888).copy()   # alpha ignored: VTK leaves 0 in the background
        img.setDevicePixelRatio(self._pixel_ratio())
        self._image = img
        if not self._painting:
            self.update()

    def _pixel_ratio(self) -> float:
        return float(self.devicePixelRatioF()) or 1.0

    def _render_size(self) -> tuple[int, int]:
        r = self._pixel_ratio()
        return max(1, int(round(self.width() * r))), max(1, int(round(self.height() * r)))

    def paintEngine(self):                                       # a normal Qt paint engine
        return QWidget.paintEngine(self)

    def paintEvent(self, ev) -> None:
        img = self._image
        if img is None or (img.width(), img.height()) != self._render_size():
            if self._RenderWindow.GetMapped() or self._Iren.GetInitialized():
                self._painting = True                        # a frame of the current size first
                try:
                    self._Iren.Render()
                finally:
                    self._painting = False
                img = self._image
        p = QPainter(self)
        if img is not None:
            p.drawImage(0, 0, img)
        else:
            p.fillRect(self.rect(), Qt.GlobalColor.black)
        p.end()

    def resizeEvent(self, ev) -> None:
        r = self._pixel_ratio()
        w, h = self._render_size()
        self._RenderWindow.SetDPI(int(round(72 * r)))
        vtkRenderWindow.SetSize(self._RenderWindow, w, h)
        self._Iren.SetSize(w, h)
        self._Iren.ConfigureEvent()
        self.update()

    def _setEventInformation(self, x, y, ctrl, shift, key, repeat=0, keysum=None) -> None:
        """As the base class, with the pixel ratio of this widget's screen (the base takes the screen under the cursor)."""
        r = self._pixel_ratio()
        self._Iren.SetEventInformation(int(round(x * r)), int(round((self.height() - y - 1) * r)), ctrl, shift, key,
                                       repeat, keysum)

    def Render(self) -> None:
        self.update()
