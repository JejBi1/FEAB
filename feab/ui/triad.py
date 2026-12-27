"""The axes in the corner of the 3D view, to look at and to click: an axis turns the view along it, a plate between two axes straight
at their plane, the ball in the middle to the isometric view.

    triad = ViewTriad()
    render_window.AddRenderer(triad.renderer)                    # layer 1, over the model
    triad.place(render_window.GetSize(), ratio, camera)          # before each frame: the corner, turned as the model
    triad.part_at(x, y)                                          # '' | x | y | z | xy | yz | xz | iso (render pixels from the bottom left)

`part_under` is the geometry without VTK. The views themselves are those of `VtkScene.set_view`."""
from __future__ import annotations

import numpy as np
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData
from vtkmodules.vtkRenderingCore import vtkActor, vtkPolyDataMapper, vtkRenderer, vtkTextActor

from feab.ui.scene import arrow_mesh

AXES_RGB = ((0.90, 0.20, 0.20), (0.20, 0.65, 0.25), (0.15, 0.45, 0.90))    # x red, y green, z blue
HOVER_RGB = (1.0, 0.72, 0.15)                                             # as a picked face
BALL_RGB = (0.62, 0.65, 0.70)
PLANES = {"xy": (0, 1), "yz": (1, 2), "xz": (0, 2)}
SIZE_PX = 140.0                 # side of the corner; less in a small view
SHARE = (0.2, 0.3)              # ... at most these shares of the width and the height
HALF = 1.45                     # half of the side in lengths of an axis
PLATE = (0.16, 0.74)            # from .. to of a plate along its two axes
BALL = 0.15                     # radius of the ball
LABEL = 1.2                     # place of the letter along the axis
REACH = 0.12                    # how far beside an axis a click still counts
EDGE_ON = 0.15                  # a plate seen under a smaller sine is too thin to click, an axis that short is a point


def basis_of(direction, up) -> np.ndarray:
    """(3, 3) the rows right, up and towards the viewer of a camera that looks along `direction`."""
    back = -np.asarray(direction, float)
    back /= np.linalg.norm(back)
    right = np.cross(np.asarray(up, float), back)
    right /= np.linalg.norm(right)
    return np.array([right, np.cross(back, right), back])


def part_under(q, basis: np.ndarray) -> str:
    """The part at the point q = (right, up) from the middle, in lengths of an axis; '' = none."""
    q = np.asarray(q, float)
    if np.hypot(*q) <= BALL:
        return "iso"
    flat, depth = basis[:2].T, basis[2]                         # the ends of the axes in the picture, and towards the viewer
    near = []
    for i, p in enumerate(flat):
        n = float(np.hypot(*p))
        if n > EDGE_ON:
            t = np.clip(q @ p / n ** 2, 0.0, LABEL + 0.15 / n)
            near.append((float(np.hypot(*(q - t * p))), "xyz"[i]))
    if near and min(near)[0] <= REACH:
        return min(near)[1]
    hits = []
    for name, (i, j) in PLANES.items():
        m = np.column_stack([flat[i], flat[j]])
        if abs(np.linalg.det(m)) > EDGE_ON:
            s = np.linalg.solve(m, q)
            if (s >= PLATE[0]).all() and (s <= PLATE[1]).all():
                hits.append((float(s @ depth[[i, j]]), name))
    return max(hits)[1] if hits else ""


def _ball(r: float, n: int = 20) -> tuple[np.ndarray, list[tuple[int, ...]]]:
    """(points, four-sided faces) of a sphere."""
    a, b = np.meshgrid(np.linspace(0, 2 * np.pi, n, endpoint=False), np.linspace(-np.pi / 2, np.pi / 2, n // 2 + 1))
    p = r * np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], axis=-1).reshape(-1, 3)
    return p, [(n * j + i, n * j + (i + 1) % n, n * (j + 1) + (i + 1) % n, n * (j + 1) + i) for j in range(n // 2) for i in range(n)]


def _poly(points, cells) -> vtkPolyData:
    pd, pts, ca = vtkPolyData(), vtkPoints(), vtkCellArray()
    for p in points:
        pts.InsertNextPoint(*map(float, p))
    for c in cells:
        ca.InsertNextCell(len(c))
        for k in c:
            ca.InsertCellPoint(int(k))
    pd.SetPoints(pts)
    pd.SetPolys(ca)
    return pd


class ViewTriad:
    """The renderer of the corner and its parts."""

    def __init__(self) -> None:
        self.renderer = vtkRenderer()
        self.renderer.SetLayer(1)
        self.renderer.InteractiveOff()                           # dragging there turns the model
        self.renderer.GetActiveCamera().ParallelProjectionOn()
        self._actors: dict[str, vtkActor] = {}
        self._colors: dict[str, tuple[float, float, float]] = {}
        self._basis, self._middle, self._unit = np.eye(3), np.zeros(2), 1.0
        self.hovered = ""
        for i, color in enumerate(AXES_RGB):
            self._add("xyz"[i], _poly(*arrow_mesh(np.zeros(3), np.eye(3)[i], sides=16)), color)
        for name, (i, j) in PLANES.items():
            a, b = PLATE
            corners = [u * np.eye(3)[i] + v * np.eye(3)[j] for u, v in ((a, a), (b, a), (b, b), (a, b))]
            prop = self._add(name, _poly(corners, [range(4)]), AXES_RGB[3 - i - j]).GetProperty()      # the colour of its normal
            prop.LightingOff()
            prop.EdgeVisibilityOn()
        self._add("iso", _poly(*_ball(BALL)), BALL_RGB).GetProperty().SetAmbient(0.3)
        self._labels = []
        for i, color in enumerate(AXES_RGB):
            t = vtkTextActor()
            t.SetInput("XYZ"[i])
            tp = t.GetTextProperty()
            tp.SetFontFamilyToArial()
            tp.SetBold(True)
            tp.SetColor(*color)
            tp.SetJustificationToCentered()
            tp.SetVerticalJustificationToCentered()
            self.renderer.AddViewProp(t)
            self._labels.append(t)
        self.hover("", force=True)

    def _add(self, name: str, pd: vtkPolyData, color) -> vtkActor:
        mapper, actor = vtkPolyDataMapper(), vtkActor()
        mapper.SetInputData(pd)
        actor.SetMapper(mapper)
        self.renderer.AddActor(actor)
        self._actors[name], self._colors[name] = actor, color
        return actor

    def place(self, size: tuple[int, int], ratio: float, camera) -> None:
        """The corner of a view of `size` render pixels (`ratio` = render pixels per pixel of the screen), turned as `camera`."""
        w, h = max(size[0], 1), max(size[1], 1)
        side = max(min(SIZE_PX * ratio, SHARE[0] * w, SHARE[1] * h), 1.0)
        self.renderer.SetViewport(0.0, 0.0, side / w, side / h)
        self._basis = b = basis_of(camera.GetDirectionOfProjection(), camera.GetViewUp())
        self._middle, self._unit = np.array([side / 2, side / 2]), side / 2 / HALF
        cam = self.renderer.GetActiveCamera()
        cam.SetFocalPoint(0.0, 0.0, 0.0)
        cam.SetPosition(*(5.0 * b[2]))
        cam.SetViewUp(*b[1])
        cam.SetParallelScale(HALF)
        cam.SetClippingRange(1.0, 9.0)
        for i, t in enumerate(self._labels):
            across = bool(np.hypot(*b[:2, i]) > EDGE_ON)         # an axis towards the viewer would cover the ball
            t.GetTextProperty().SetFontSize(max(int(round(0.32 * self._unit)), 8))
            t.SetPosition(*(self._middle + LABEL * self._unit * b[:2, i]))
            t.SetVisibility(across)
            self._actors["xyz"[i]].SetVisibility(across)

    def part_at(self, x: float, y: float) -> str:
        """The part at a point of the view [render pixels from the bottom left]; '' = none."""
        q = np.array([x, y]) - self._middle
        return part_under(q / self._unit, self._basis) if np.abs(q).max() <= self._middle[0] else ""

    def hover(self, part: str, force: bool = False) -> bool:
        """Light up the part under the mouse; False when it is lit already."""
        if part == self.hovered and not force:
            return False
        self.hovered = part
        for name, actor in self._actors.items():
            on, prop = name == part, actor.GetProperty()
            prop.SetColor(*(HOVER_RGB if on else self._colors[name]))
            if name in PLANES:
                prop.SetEdgeColor(*(HOVER_RGB if on else self._colors[name]))
                prop.SetOpacity(0.85 if on else 0.35)
        return True
