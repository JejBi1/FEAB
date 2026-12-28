"""VTK 3D viewer embedded in Qt (`vtkmodules` only, never `import vtk`, no OCCT)."""
from __future__ import annotations

import colorsys
import weakref
from pathlib import Path

import numpy as np
import vtkmodules.qt

vtkmodules.qt.PyQtImpl = "PySide6"

import vtkmodules.vtkInteractionStyle
import vtkmodules.vtkRenderingFreeType
import vtkmodules.vtkRenderingOpenGL2
from PySide6.QtCore import QEvent, QPoint, Qt, Signal
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import QVBoxLayout, QWidget
from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkDoubleArray, vtkLookupTable, vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPlane, vtkPolyData
from vtkmodules.vtkInteractionStyle import vtkInteractorStyleTrackballCamera
from vtkmodules.vtkRenderingAnnotation import vtkLegendBoxActor, vtkScalarBarActor
from vtkmodules.vtkRenderingCore import (
    vtkActor,
    vtkActor2D,
    vtkBillboardTextActor3D,
    vtkCellPicker,
    vtkCoordinate,
    vtkPolyDataMapper,
    vtkPolyDataMapper2D,
    vtkRenderer,
    vtkRenderWindow,
    vtkTextActor,
    vtkTextRenderer,
    vtkWindowToImageFilter,
)

from feab.ui.colormaps import COLORMAPS, DEFAULT as DEFAULT_COLORMAP, DEFAULT_BANDS, colormap_rgb
from feab.ui.i18n import language, lookup, tr
from feab.ui.result_names import legend_text
from feab.ui.scene import (arrow_mesh, auto_scale, axes_arrows, legend_entries, legend_range, legend_ticks, on_surface,
                           reference_point, sub_triangles, surface_nodes, value_extrema, value_filter)
from feab.ui.triad import AXES_RGB, PLANES, ViewTriad
from feab.ui.vtkwidget import OffscreenVTKWidget, offscreen_window

_KEEP = object()          # "leave this legend option as it is" (None means automatic for the range)
PICK_PX = 8.0             # edge and point picking: the largest distance of the click from the curve / point [device pixels]
GHOST = 0.16              # opacity of the model while it is see-through
PICK_BEHIND = 0.02        # ... a curve or point behind the hit surface by more than this share of the model size is hidden


def _cells(rows: np.ndarray) -> vtkCellArray:
    """Cells of w points each from the rows (n, w): the connectivity taken as it is (~10x faster than the legacy format)."""
    ca = vtkCellArray()
    if len(rows):
        n, w = rows.shape
        conn = np.ascontiguousarray(rows, dtype=np.int64).ravel()
        try:
            if ca.SetData(w, numpy_to_vtkIdTypeArray(conn, deep=True)):
                return ca
        except TypeError:                                                       # pragma: no cover - VTK without SetData(w, ...)
            pass
        legacy = np.column_stack([np.full(n, w, dtype=np.int64), rows.astype(np.int64, copy=False)]).ravel()
        ca.ImportLegacyFormat(numpy_to_vtkIdTypeArray(legacy, deep=True))      # SetCells is deprecated since VTK 9.6
    return ca


def _vtk_points(coords: np.ndarray) -> vtkPoints:
    pts = vtkPoints()
    c = np.asarray(coords, dtype=np.float64).reshape(-1, 3)
    pts.SetData(numpy_to_vtk(np.ascontiguousarray(c if len(c) else np.zeros((0, 3), np.float64)), deep=True))
    return pts


cell_array, vtk_points = _cells, _vtk_points   # public names: the report draws its overlays with them


def _palette(count: int) -> np.ndarray:
    """Distinct uint8 RGB colors via golden-ratio hue stepping."""
    cols = []
    for i in range(max(count, 1)):
        r, g, b = colorsys.hsv_to_rgb((i * 0.61803398875 + 0.58) % 1.0, 0.52, 0.84)
        cols.append([int(255 * r), int(255 * g), int(255 * b)])
    return np.asarray(cols, dtype=np.uint8)


def _ranks(ids: np.ndarray) -> tuple[int, np.ndarray]:
    """(number of distinct ids, the rank of every id among them) = len and inverse of `np.unique(ids, return_inverse=True)`;
    integer ids of a moderate span are counted (no sort: ~5x faster on a large surface)."""
    ids = np.asarray(ids)
    if not len(ids) or ids.dtype.kind not in "iu" or int(ids.max()) - int(ids.min()) > 4 * len(ids):
        uniq, inv = np.unique(ids, return_inverse=True)
        return len(uniq), inv
    k = ids.astype(np.int64) - int(ids.min())
    present = np.zeros(int(k.max()) + 1, bool)
    present[k] = True
    return int(present.sum()), (np.cumsum(present) - 1)[k]


def _direct_colors(pd: vtkPolyData, mapper: vtkPolyDataMapper, rgb: np.ndarray, *, cells: bool) -> None:
    arr = numpy_to_vtk(np.ascontiguousarray(rgb, dtype=np.uint8), deep=True)
    arr.SetName("colors")
    (pd.GetCellData() if cells else pd.GetPointData()).SetScalars(arr)
    mapper.SetScalarModeToUseCellData() if cells else mapper.SetScalarModeToUsePointData()
    mapper.SetColorModeToDirectScalars()
    mapper.ScalarVisibilityOn()


LABEL_GAP = 5                                          # px between two labels of the legend one over another
LEGEND_PLACES = {"right": (0.88, 0.22), "left": (0.02, 0.22)}      # lower left corner of the legend card in the view
_SPAN = lambda r: None if r is None else (float(min(r)), float(max(r)))
_LEGEND_CHECK = {                                       # a legend option as given -> as kept (wrong values fall back)
    "range": _SPAN, "filter": _SPAN, "bands": lambda v: max(int(v), 0), "minmax": bool, "symmetric": bool, "surface": bool,
    "reverse": bool, "outside": bool, "colormap": lambda v: v if v in COLORMAPS else DEFAULT_COLORMAP,
    "place": lambda v: v if v in LEGEND_PLACES or v == "hidden" else "right",
    "clip": lambda v: float(v) if 50.0 < float(v) < 100.0 else 0.0}


# view -> (from where, up). An axis points at the viewer, a plane has its first axis to the right and the second one up
VIEWS = {"iso": ((1, 1, 1), (0, 0, 1)), "x": ((1, 0, 0), (0, 0, 1)), "y": ((0, 1, 0), (0, 0, 1)), "z": ((0, 0, 1), (0, 1, 0)),
         "xy": ((0, 0, 1), (0, 1, 0)), "yz": ((1, 0, 0), (0, 0, 1)), "xz": ((0, -1, 0), (0, 0, 1))}
OUTSIDE_RGB = ((0.62, 0.64, 0.68), (0.40, 0.42, 0.46))   # below / above the colour range (clipped peaks): greys


def _fill_lut(lut: vtkLookupTable, colormap: str, n: int, reverse: bool = False, outside: bool = False) -> None:
    """The colours of a lookup table: n entries of a colour map (n = the number of bands, 256 = smooth), high values
    first when `reverse`; `outside` = values out of the range grey (else the end colours)."""
    rgb = colormap_rgb(colormap, n)
    rgb = rgb[::-1] if reverse else rgb
    lut.SetNumberOfTableValues(len(rgb))
    for i, (r, g, b) in enumerate(rgb):
        lut.SetTableValue(i, float(r), float(g), float(b), 1.0)
    lut.SetBelowRangeColor(*OUTSIDE_RGB[0], 1.0)
    lut.SetAboveRangeColor(*OUTSIDE_RGB[1], 1.0)
    lut.SetUseBelowRangeColor(outside)
    lut.SetUseAboveRangeColor(outside)
    lut.Modified()


def _rounded_rect(x: float, y: float, w: float, h: float, r: float, outline: bool = False) -> vtkPolyData:
    """A rectangle with rounded corners in display pixels (lower left x, y): a polygon, or its closed outline."""
    r = min(r, w / 2, h / 2)
    t = np.linspace(0.0, np.pi / 2, 6)
    corners = ((x + w - r, y + h - r, 0.0), (x + r, y + h - r, np.pi / 2), (x + r, y + r, np.pi), (x + w - r, y + r, 1.5 * np.pi))
    pts = np.array([(cx + r * np.cos(a0 + a), cy + r * np.sin(a0 + a), 0.0) for cx, cy, a0 in corners for a in t])
    pd = vtkPolyData()
    pd.SetPoints(_vtk_points(pts))
    ring = np.arange(len(pts))
    cells = vtkCellArray()
    cells.InsertNextCell(len(ring) + outline)
    for i in (*ring, 0) if outline else ring:
        cells.InsertCellPoint(int(i))
    (pd.SetLines if outline else pd.SetPolys)(cells)
    return pd


def _empty_polys() -> vtkCellArray:
    return _cells(np.zeros((0, 3), np.int64))


class VtkScene:
    """Pure VTK scene graph: surface, perimeter edges, face highlight, frame lines, scalar bar, cell picker and the overlays
    of the result view (stale badge, setup markers, min / max markers, undeformed outline, deformation scale, probe)."""

    def __init__(self) -> None:
        self.language = ""                                      # of the texts in the picture ("" = that of the window)
        self.renderer = vtkRenderer()
        self.renderer.GradientBackgroundOn()

        self.lut = vtkLookupTable()
        _fill_lut(self.lut, DEFAULT_COLORMAP, 256)

        self.scalar_bar = vtkScalarBarActor()
        self.scalar_bar.SetLookupTable(self.lut)
        self._ticks = vtkDoubleArray()                          # labels at the band edges (`scene.legend_ticks`)
        self.scalar_bar.SetUseCustomLabels(True)
        self.scalar_bar.SetCustomLabels(self._ticks)
        self.scalar_bar.SetWidth(0.12)
        self.scalar_bar.SetHeight(0.6)
        self.scalar_bar.SetBarRatio(0.28)                       # a slim bar, the labels beside it
        self.scalar_bar.SetTextPad(6)
        self.scalar_bar.SetUnconstrainedFontSize(True)          # fixed sizes: the automatic ones let the title run into the top label
        for tp, size, bold in ((self.scalar_bar.GetLabelTextProperty(), 12, False), (self.scalar_bar.GetTitleTextProperty(), 12, True)):
            tp.SetFontFamilyToArial()                           # plain modern text: not the italic, shadowed default
            tp.SetFontSize(size)
            tp.SetBold(bold)
            tp.ItalicOff()
            tp.ShadowOff()
        self.scalar_bar.SetVerticalTitleSeparation(10)
        self.scalar_bar.DrawAnnotationsOff()                    # no 'Above' / 'Below' words beside the grey swatches
        self.scalar_bar.SetPosition(*LEGEND_PLACES["right"])
        self.scalar_bar.VisibilityOff()
        self.legend_card = []                                   # the card: a rounded panel and its thin frame around the bar,
        for _ in range(2):                                      # drawn here (VTK's own box cuts the top of the title)
            m2 = vtkPolyDataMapper2D()
            m2.SetInputData(vtkPolyData())
            a2 = vtkActor2D()
            a2.SetMapper(m2)
            a2.VisibilityOff()
            self.renderer.AddViewProp(a2)
            self.legend_card.append(a2)
        self.legend_card[0].GetProperty().SetOpacity(0.9)
        self.renderer.AddViewProp(self.scalar_bar)
        self.shown_range, self.data_range = (0.0, 1.0), (0.0, 1.0)
        self._uploaded: dict[int, np.ndarray] = {}              # the values each poly data holds (id -> array)
        self._id_rgb: dict[str, tuple] = {}                     # mode -> (face / part ids, their cell colours)
        self._surf_nodes: np.ndarray | None = None              # the nodes the surface triangles use
        self._hl_keys: dict[str, tuple] = {}                    # faces / curves / points highlighted on the surface
        self._lut_key = self._ticks_key = self._filter_key = None   # inputs of the colours, labels, filter mask drawn
        self._shown_key = None                                  # (view, case, field, step, scale) of the result drawn
        self._legend_texts: tuple[str, ...] = ()
        self._ticks_room = 13                                   # the most labels the last height of the view had room for
        self._legend_fit = None                                 # (view width, texts, place) of the last fit
        # held weakly: in a reference cycle the garbage collector would free the scene in any thread, and VTK frees what was
        # drawn in a window with the window's OpenGL context made current there (Mesa / GLX: X error BadAccess, the end)
        fit = weakref.WeakMethod(self._fit_legend)
        self.renderer.AddObserver("StartEvent", lambda *_: (f := fit()) and f())

        self._pts = vtkPoints()
        self._surf_pd, self._surf_map, self.surf_actor = self._layer(shared=True)
        self._edge_pd, self._edge_map, self.edge_actor = self._layer(shared=True, offset=-0.5, color=(0.14, 0.16, 0.20),
                                                                     line_width=1.0, opacity=0.35)          # soft lines
        self._hl_pd, self._hl_map, self.hl_actor = self._layer(shared=True, offset=-1.0, color=(1.0, 0.72, 0.15), opacity=0.55)
        self._frame_values: tuple[np.ndarray, str] | None = None   # (values, title) of the coloured beams of a frame
        self._frame_pd, self._frame_map, self.frame_actor = self._layer(color=(0.35, 0.78, 0.98), line_width=3.0)
        # picked geometry curves and points (edge and point selections), drawn on the shared surface points
        self._chl_pd, self._chl_map, self.chl_actor = self._layer(shared=True, offset=-2.0, color=(1.0, 0.45, 0.1), line_width=5.0)
        self._vhl_pd, self._vhl_map, self.vhl_actor = self._layer(shared=True, offset=-2.0, point_size=14.0, color=(1.0, 0.45, 0.1))

        self.picker = vtkCellPicker()
        self.picker.SetTolerance(0.005)
        self.picker.InitializePickList()
        self.picker.AddPickList(self.surf_actor)
        self.picker.PickFromListOn()

        self._surf: dict = _empty_surface()

        # legend / result display state
        self.legend_opts: dict = {"range": None, "bands": DEFAULT_BANDS, "clip": 0.0, "reverse": False, "outside": True, "minmax": False, "colormap": DEFAULT_COLORMAP, "symmetric": False,
                                  "surface": False, "filter": None, "place": "right"}
        self._cells_shown: np.ndarray | None = None      # triangles drawn under a value filter (None = all)
        self.stale = False
        self.deform_scale = 0.0                 # the factor the shown geometry is deformed with (0 = not deformed)
        self._surf_values: np.ndarray | None = None
        self._surf_title = ""
        self._extrema: dict | None = None
        self._ref_nodes = np.zeros((0, 3))
        self._undef_src: np.ndarray | None = None         # the nodes the undeformed outline was made of

        # undeformed outline (the element perimeters of the surface on the undeformed nodes)
        self._undef_pd, self._undef_map, self.undef_actor = self._layer(color=(0.82, 0.84, 0.90), line_width=1.0, opacity=0.6)
        self.undef_actor.VisibilityOff()
        # min / max markers (points on the surface with a label each)
        self._mm_pd, self._mm_map, self.mm_actor = self._layer(point_size=12.0, color=(1.0, 1.0, 1.0))
        self.mm_actor.VisibilityOff()
        self._mm_labels = {"min": self._billboard(), "max": self._billboard()}
        # setup markers: coloured faces (shared nodes), arrows, points / lines, legend box
        self._setup_pd, self._setup_map, self.setup_actor = self._layer(shared=True, offset=-0.75)
        self._arrow_pd, self._arrow_map, self.arrow_actor = self._layer()
        self._extra_pd, self._extra_map, self.extra_actor = self._layer(point_size=10.0, line_width=3.0)
        self.setup_legend = vtkLegendBoxActor()
        self.setup_legend.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
        self.setup_legend.GetPosition2Coordinate().SetCoordinateSystemToNormalizedViewport()
        self.setup_legend.GetEntryTextProperty().SetFontSize(12)
        self.setup_legend.UseBackgroundOn()
        self.setup_legend.SetBackgroundColor(0.10, 0.11, 0.14)
        self.setup_legend.SetBackgroundOpacity(0.7)
        self.setup_legend.BorderOff()
        self.setup_legend.VisibilityOff()
        self.renderer.AddViewProp(self.setup_legend)
        self._legend_symbol = vtkPolyData()
        self._legend_symbol.SetPoints(_vtk_points(np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]])))
        self._legend_symbol.SetPolys(_cells(np.array([[0, 1, 2, 3]])))
        self.setup: list[dict] = []

        # the coordinate system of the open form: three arrows with their names, in front of the model and never cut
        self._axes_pd, self._axes_map, self.axes_actor = self._layer()
        self._axes_map.SetResolveCoincidentTopologyToPolygonOffset()
        self._axes_map.SetRelativeCoincidentTopologyPolygonOffsetParameters(0.0, -1e7)
        self.axes_actor.VisibilityOff()
        self._axes_labels = [self._text(0.0, 0.0, 17, color, centered=True, bold=True) for color in AXES_RGB]
        for label in self._axes_labels:                         # drawn over the picture at a point of the model
            label.GetPositionCoordinate().SetCoordinateSystemToWorld()
            label.GetTextProperty().SetVerticalJustificationToCentered()
        self._axes: dict | None = None

        # single elements: their faces and edges over the model, never cut, and a dot with a label at a node. Their depth is
        # squeezed to the front of the picture, so they hide each other correctly and nothing hides them. The faces lie behind
        # their edges by the depth of about a pixel (a fixed step let the edges of the far side show through near the corners)
        self._el_pd, self._el_map, self.el_actor = self._layer(shared=True, color=(1.0, 0.72, 0.15))
        self._eledge_pd, self._eledge_map, self.eledge_actor = self._layer(shared=True, color=(0.05, 0.06, 0.09), line_width=2.0)
        self._elnode_pd, self._elnode_map, self.elnode_actor = self._layer(shared=True, point_size=15.0, color=(0.93, 0.10, 0.45))
        for actor, depth in ((self.el_actor, "0.01 * (gl_FragCoord.z + length(vec2(dFdx(gl_FragCoord.z), dFdy(gl_FragCoord.z)))) + 1.2e-6"),
                             (self.eledge_actor, "0.01 * gl_FragCoord.z + 1e-6"),
                             (self.elnode_actor, "0.0")):
            actor.GetShaderProperty().AddFragmentShaderReplacement("//VTK::Depth::Impl", True, f"gl_FragDepth = {depth};\n", False)
            actor.VisibilityOff()
        self.el_label = self._text(0.0, 0.0, 15, (1.0, 1.0, 1.0), centered=True, bold=True, bg=(0.10, 0.11, 0.14))
        self.el_label.GetTextProperty().SetVerticalJustificationToBottom()
        self._el_place = vtkCoordinate()                        # a point of the model; the label stands a little above it
        self._el_place.SetCoordinateSystemToWorld()
        self.el_label.GetPositionCoordinate().SetCoordinateSystemToViewport()
        self.el_label.GetPositionCoordinate().SetReferenceCoordinate(self._el_place)
        self.el_label.GetPositionCoordinate().SetValue(0.0, 14.0)
        self._el_at: np.ndarray | None = None                   # the nodes whose middle carries the label
        self.ghost = False

        # probe marker and text overlays
        self._probe_pd, self._probe_map, self.probe_actor = self._layer(point_size=14.0, color=(1.0, 1.0, 1.0))
        self.probe_actor.VisibilityOff()
        self._clip_plane = vtkPlane()
        self._clipped_maps = (self._surf_map, self._edge_map, self._hl_map, self._frame_map, self._setup_map, self._arrow_map,
                              self._extra_map, self._undef_map, self._chl_map, self._vhl_map, self._mm_map, self._probe_map)
        self.stale_actor = self._text(0.5, 0.94, 22, (1.0, 1.0, 1.0), centered=True, bold=True, bg=(0.78, 0.12, 0.10))
        self.scale_actor = self._text(0.20, 0.025, 13, (0.85, 0.88, 0.95))
        self.probe_label = self._text(0.20, 0.075, 14, (1.0, 0.95, 0.6), bold=True, bg=(0.10, 0.11, 0.14))
        self.time_actor = self._text(0.5, 0.88, 16, (0.9, 0.93, 1.0), centered=True, bold=True)
        self.stale_actor.SetInput("OUT OF DATE")
        self.set_theme("light")

    def set_clip_plane(self, axis: str | None, fraction: float = 0.5, flip: bool = False) -> None:
        """Enable or disable a section clipping plane along X, Y or Z at `fraction` (0..1) of the model bounds."""
        if not axis:
            for mp in self._clipped_maps:
                mp.RemoveAllClippingPlanes()
            return
        b = self._surf_pd.GetBounds()
        if b[1] <= b[0] and b[3] <= b[2] and b[5] <= b[4]:
            b = self.renderer.ComputeVisiblePropBounds()
        idx = {"X": 0, "Y": 2, "Z": 4}.get(axis.upper(), 0)
        lo, hi = b[idx], b[idx + 1]
        pos = lo + max(0.0, min(1.0, float(fraction))) * (hi - lo) if hi > lo else lo
        origin = [0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3]), 0.5 * (b[4] + b[5])]
        origin[idx // 2] = pos
        sgn = -1.0 if flip else 1.0
        normal = [0.0, 0.0, 0.0]
        normal[idx // 2] = sgn
        self._clip_plane.SetOrigin(*origin)
        self._clip_plane.SetNormal(*normal)
        for mp in self._clipped_maps:
            if mp.GetNumberOfClippingPlanes() == 0:
                mp.AddClippingPlane(self._clip_plane)

    def set_theme(self, name: str = "light") -> None:
        """Update viewport gradient and overlay text colors for the SolidWorks light or Graphite dark theme."""
        if name == "dark":
            self.renderer.SetBackground(0.118, 0.133, 0.165)
            self.renderer.SetBackground2(0.169, 0.192, 0.235)
            fg = (0.92, 0.94, 0.97)
            self.undef_actor.GetProperty().SetColor(0.82, 0.84, 0.90)
        else:
            self.renderer.SetBackground(0.812, 0.878, 0.961)
            self.renderer.SetBackground2(0.973, 0.980, 0.988)
            fg = (0.07, 0.09, 0.13)
            self.undef_actor.GetProperty().SetColor(0.35, 0.40, 0.48)
        self.scalar_bar.GetLabelTextProperty().SetColor(*fg)
        self.scalar_bar.GetTitleTextProperty().SetColor(*fg)
        card, edge = ((0.16, 0.18, 0.22), (0.30, 0.34, 0.41)) if name == "dark" else ((0.97, 0.98, 0.99), (0.72, 0.75, 0.79))
        self.legend_card[0].GetProperty().SetColor(*card)
        self.legend_card[1].GetProperty().SetColor(*edge)
        self.scale_actor.GetTextProperty().SetColor(*fg)
        self.time_actor.GetTextProperty().SetColor(*fg)

    # ------------------------------------------------------------------------------------------------ construction
    def _add_actor(self, mapper: vtkPolyDataMapper, *, color=None, line_width: float | None = None,
                   opacity: float | None = None) -> vtkActor:
        actor = vtkActor()
        actor.SetMapper(mapper)
        prop = actor.GetProperty()
        if color is not None:
            prop.SetColor(*color)
        if line_width is not None:
            prop.SetLineWidth(line_width)
        if opacity is not None:
            prop.SetOpacity(opacity)
        self.renderer.AddActor(actor)
        return actor

    def _layer(self, *, shared: bool = False, offset: float | None = None, point_size: float | None = None,
               **style) -> tuple[vtkPolyData, vtkPolyDataMapper, vtkActor]:
        """A poly data, its mapper and actor (`_add_actor` with `style`): on the surface points when `shared`, drawn in
        front of coincident surface triangles by `offset`, points as dots of `point_size` px. (Not as the spheres of VTK: they
        need gl_PointCoord, which is always 0 on some graphics, and then nothing at all is drawn.)"""
        pd, mp = vtkPolyData(), vtkPolyDataMapper()
        if shared:
            pd.SetPoints(self._pts)
        mp.SetInputData(pd)
        if offset is not None:
            mp.SetResolveCoincidentTopologyToPolygonOffset()
            mp.SetRelativeCoincidentTopologyPolygonOffsetParameters(offset, offset)
        actor = self._add_actor(mp, **style)
        if point_size is not None:
            actor.GetProperty().SetPointSize(point_size)
        return pd, mp, actor

    def _text(self, x: float, y: float, size: int, color, *, centered: bool = False, bold: bool = False, bg=None) -> vtkTextActor:
        t = vtkTextActor()
        t.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
        t.GetPositionCoordinate().SetValue(x, y)
        tp = t.GetTextProperty()
        tp.SetFontSize(size)
        tp.SetColor(*color)
        tp.SetBold(bool(bold))
        if centered:
            tp.SetJustificationToCentered()
        if bg is not None:
            tp.SetBackgroundColor(*bg)
            tp.SetBackgroundOpacity(0.85)
        t.VisibilityOff()
        self.renderer.AddViewProp(t)
        return t

    def _billboard(self) -> vtkBillboardTextActor3D:
        b = vtkBillboardTextActor3D()
        tp = b.GetTextProperty()
        tp.SetFontSize(16)
        tp.SetColor(1.0, 1.0, 1.0)
        tp.SetBold(True)
        tp.SetShadow(True)
        b.VisibilityOff()
        self.renderer.AddActor(b)
        return b

    # ------------------------------------------------------------------------------------------------ surface and frame
    def clear(self) -> None:
        """Empty scene: no surface, frame, highlight, setup markers, result colours, scalar bar, stale badge or probe."""
        self.set_surface(_empty_surface())
        self.set_frame({"points": np.zeros((0, 3)), "segments": np.zeros((0, 2), np.int64), "values": None, "field": ""})
        self.highlight_faces([])
        self._surf_values, self._surf_title = None, ""
        self._surf_pd.GetPointData().SetScalars(None)
        self._surf_pd.GetCellData().SetScalars(None)
        self._surf_map.ScalarVisibilityOff()
        self.scalar_bar.VisibilityOff()
        self.set_stale(False)
        self.clear_setup()
        self.clear_probe()
        self._set_extrema(None)
        self._update_scale_text(0.0)
        self.set_time_label(None)

    @property
    def nodes(self) -> np.ndarray:
        """The undeformed nodes of the surface shown (an animation deforms them)."""
        return self._surf["nodes"]

    def set_surface(self, surf: dict) -> None:
        self._surf = surf
        self._shown_key = self._filter_key = None
        self._uploaded.clear()
        self._id_rgb.clear()
        self._surf_nodes = None
        self.clear_setup()                                  # faces of the markers refer to the nodes of the old surface
        self.clear_probe()
        self.show_elements(None)
        self._set_extrema(None)
        self.update_geometry(surf["nodes"])
        self._surf_pd.SetPolys(_cells(surf["triangles"]))
        self._cells_shown = None
        edges = _cells(surf["edges"])                       # one cell array for the edges and the undeformed outline
        self._edge_pd.SetLines(edges)
        self._undef_pd.SetLines(edges)
        self._hl_pd.SetPolys(_empty_polys())
        self._chl_pd.SetLines(_cells(np.zeros((0, 2), np.int64)))
        self._vhl_pd.SetVerts(_cells(np.zeros((0, 1), np.int64)))
        self._hl_keys = {}

    def update_geometry(self, nodes: np.ndarray, disp: np.ndarray | None = None, scale: float = 0.0, *,
                        label_scale: float | None = None) -> None:
        """Set the node positions: nodes + scale * disp. `label_scale` = the deformation factor shown in the text (an
        animation passes the full factor while the geometry follows a sine of it)."""
        ref = np.asarray(nodes, dtype=np.float64)
        coords = ref
        deformed = disp is not None and bool(scale) and 0 < len(ref) <= len(disp)     # else: of another mesh
        if deformed:
            coords = ref + float(scale) * np.asarray(disp[:len(ref)], dtype=np.float64)
        arr = numpy_to_vtk(np.ascontiguousarray(coords if len(coords) else np.zeros((0, 3), np.float64)), deep=True)
        self._pts.SetData(arr)
        self._pts.Modified()
        for pd in (self._surf_pd, self._edge_pd, self._hl_pd, self._setup_pd, self._chl_pd, self._vhl_pd, self._el_pd,
                   self._eledge_pd, self._elnode_pd):
            pd.Modified()
        self._ref_nodes = ref
        if self.undef_actor.GetVisibility():
            self._refresh_undeformed()
        self.deform_scale = float(scale) if deformed else 0.0
        self._shown_key = None
        self._update_scale_text(self.deform_scale if label_scale is None else float(label_scale))
        self._place_extrema()
        self._place_element_label()

    def _refresh_undeformed(self) -> None:
        if self._undef_src is self._ref_nodes:              # the same nodes (every frame of an animation): already there
            return
        self._undef_pd.SetPoints(_vtk_points(self._ref_nodes))
        self._undef_pd.Modified()
        self._undef_src = self._ref_nodes

    def set_undeformed(self, show: bool) -> None:
        """Outline (element perimeters) of the undeformed model behind the deformed one."""
        if show:
            self._refresh_undeformed()
        self.undef_actor.SetVisibility(bool(show))

    def _tr(self, text: str, **values) -> str:
        """A text of the picture in the language of the scene."""
        return lookup(text, self.language or language()).format(**values)

    def set_time_label(self, text: str | None) -> None:
        """Text on top of the view (the output time of a time result); None / empty hides it."""
        self.time_actor.SetVisibility(bool(text))
        if text:
            self.time_actor.SetInput(text)

    def _update_scale_text(self, scale: float) -> None:
        self.scale_actor.SetVisibility(bool(scale))
        if scale:
            self.scale_actor.SetInput(self._tr("Deformation scale: x {scale}", scale=f"{scale:.4g}"))

    def set_frame(self, frame_data: dict) -> None:
        coords = np.asarray(frame_data["points"], dtype=np.float64)
        self._frame_pd.SetPoints(_vtk_points(coords))
        self._frame_pd.SetLines(_cells(frame_data["segments"]))
        vals = frame_data.get("values")
        self._frame_values = None
        if vals is not None and len(vals) == len(coords) and len(vals):
            self._frame_values = (vals, legend_text(frame_data.get("field") or "", self.language))
            self._apply_scalars(self._frame_pd, self._frame_map, *self._frame_values)
            if frame_data.get("scale"):
                self._update_scale_text(frame_data["scale"])
        else:
            self._frame_pd.GetPointData().SetScalars(None)
            self._uploaded.pop(id(self._frame_pd), None)    # the values are gone: the same array again is uploaded again
            self._frame_map.ScalarVisibilityOff()
            if self._surf_values is None:                       # plain beams and no result on a surface: no legend, no scale
                self.scalar_bar.VisibilityOff()
                self._update_scale_text(0.0)

    @property
    def frame_colored(self) -> bool:
        """The beams of a frame are drawn with the colours of a result."""
        return self._frame_values is not None

    def set_coloring(self, mode: str, values: np.ndarray | None = None, title: str = "") -> None:
        n_pts = len(self._surf["nodes"])
        if mode == "Result" and values is not None and len(values) == n_pts and n_pts:
            self._surf_values, self._surf_title = np.asarray(values, dtype=np.float64), title
            self._shown_key = None
            self._apply_scalars(self._surf_pd, self._surf_map, self._surf_values, title, surface=True)
            return
        self._surf_values, self._surf_title = None, ""
        self._set_extrema(None)
        self._show_cells(None)
        self._surf_pd.GetPointData().SetScalars(None)
        self._color_elements()
        self._uploaded.pop(id(self._surf_pd), None)         # the values are gone: the same array again is uploaded again
        if not len(self._surf["triangles"]):
            self._surf_pd.GetCellData().SetScalars(None)
            self._surf_map.ScalarVisibilityOff()
            self.scalar_bar.VisibilityOff()
            return
        ids = self._surf["face_id"] if mode == "Face" else self._surf["part_id"]
        if self._id_rgb.get(mode, (None,))[0] is not ids:            # the colours of a surface by face / part: once
            n, inv = _ranks(ids)
            self._id_rgb[mode] = (ids, _palette(n)[inv])
        _direct_colors(self._surf_pd, self._surf_map, self._id_rgb[mode][1], cells=True)
        if not self._frame_pd.GetNumberOfLines() or not self._frame_map.GetScalarVisibility():
            self.scalar_bar.VisibilityOff()

    def show_result(self, view, case: int = 0, field: str = "", step: int = -1, scale_mult: float = 1.0) -> dict:
        """Show a field of a `feab.app.results_api.ResultView` on the surface: the geometry deformed by `scale_mult` x the
        automatic factor (10 % of the diagonal for the largest displacement) and the field coloured with the legend
        options. Returns {'field', 'case', 'step', 'scale', 'range'}."""
        name = field or view.default_field
        key = (case, name, step, float(scale_mult))
        if self._shown_key is None or self._shown_key[0] is not view or self._shown_key[1:] != key or self._surf_values is None:
            nodes = self._surf["nodes"]
            disp = view.displacement(case, step) if view.disp is not None else None
            scale = float(scale_mult) * auto_scale(nodes, disp) if disp is not None else 0.0
            self.update_geometry(nodes, disp, scale)
            self.set_coloring("Result", view.field(name, case, step), legend_text(name, self.language))
            self._shown_key, self._shown_disp = (view, *key), disp       # the same picture again is not drawn again
        return {"field": name, "case": case, "step": view.step_index(step), "scale": self.deform_scale,
                "disp": self._shown_disp, "range": self.shown_range, "data": self.data_range}

    def auto_range(self, values: np.ndarray, opts: dict | None = None) -> tuple[float, float]:
        """The automatic colour range of `values` under legend options (surface only, symmetric, peaks cut off): `opts`, by
        default the scene's own."""
        o = opts or self.legend_opts
        v = np.asarray(values, dtype=np.float64)
        return legend_range(on_surface(v, self._surf["triangles"], self._surface_nodes()) if o["surface"] else v, None,
                            o["symmetric"], o["clip"])

    def _surface_nodes(self) -> np.ndarray:
        """`scene.surface_nodes` of the surface shown (once per surface)."""
        if self._surf_nodes is None:
            self._surf_nodes = surface_nodes(self._surf["triangles"], len(self._surf["nodes"]))
        return self._surf_nodes

    # ------------------------------------------------------------------------------------------------ legend
    def set_legend(self, *, range=_KEEP, bands=_KEEP, minmax=_KEEP, colormap=_KEEP, symmetric=_KEEP, surface=_KEEP,
                   filter=_KEEP, place=_KEEP, clip=_KEEP, reverse=_KEEP, outside=_KEEP, redraw: bool = True) -> None:
        """Colour legend: `range` = (lo, hi) fixed colour scale or None for the data range, `bands` = number of colour
        bands (0 = continuous), `minmax` = markers with labels at the nodes of the smallest and largest value, `colormap`
        = a name of `feab.ui.colormaps.COLORMAPS`, `symmetric` = the data range symmetric about 0, `surface` = the range
        and the min / max of the surface nodes only (what can be seen), `filter` = (lo, hi): only the triangles that reach
        into that value range are drawn (None = all), `place` = where the legend card stands: right, left or hidden, `clip` =
        a percentile that cuts singular peaks off the automatic range (0 = off), `reverse` = the colour map upside down,
        `outside` = values out of the range grey (with swatches on the legend) instead of the end colours; `redraw=False`
        only keeps the options (the next `show_result` draws with them)."""
        given = {k: v for k, v in dict(range=range, bands=bands, minmax=minmax, colormap=colormap, symmetric=symmetric,
                                       surface=surface, filter=filter, place=place, clip=clip, reverse=reverse,
                                       outside=outside).items() if v is not _KEEP}
        before = dict(self.legend_opts)
        self.legend_opts.update({k: _LEGEND_CHECK[k](v) for k, v in given.items()})
        if not redraw and self.legend_opts != before:
            self._shown_key = None                              # the picture on screen has the old options: `show_result` draws anew
        if self.legend_opts["place"] in LEGEND_PLACES and "place" in given:
            self.scalar_bar.SetPosition(*LEGEND_PLACES[self.legend_opts["place"]])
        if redraw and self._surf_values is not None:
            self._apply_scalars(self._surf_pd, self._surf_map, self._surf_values, self._surf_title, surface=True)
        elif redraw and self._frame_values is not None:
            self._apply_scalars(self._frame_pd, self._frame_map, *self._frame_values)

    def _apply_scalars(self, pd: vtkPolyData, mapper: vtkPolyDataMapper, values: np.ndarray, title: str, *,
                       surface: bool = False) -> None:
        o = self.legend_opts
        vals = np.asarray(values, dtype=np.float64)
        seen = on_surface(vals, self._surf["triangles"], self._surface_nodes()) if surface and o["surface"] else vals
        lo, hi = legend_range(seen, o["range"], o["symmetric"], o["clip"])
        self.shown_range = (lo, hi)
        finite = seen[np.isfinite(seen)]
        self.data_range = (float(finite.min()), float(finite.max())) if len(finite) else (lo, hi)
        cut = self.data_range[0] < lo - 1e-12 * abs(lo) or self.data_range[1] > hi + 1e-12 * abs(hi)
        bands = int(o["bands"])
        lut_key = (o["colormap"], bands if bands >= 2 else 256, o["reverse"], o["outside"] and cut)
        if lut_key != self._lut_key:
            _fill_lut(self.lut, *lut_key)
            self._lut_key = lut_key
        self.lut.SetTableRange(lo, hi)
        self.scalar_bar.SetDrawAboveRangeSwatch(o["outside"] and self.data_range[1] > hi)
        self.scalar_bar.SetDrawBelowRangeSwatch(o["outside"] and self.data_range[0] < lo)
        if self._uploaded.get(id(pd)) is not values:            # a legend change keeps the values: no new copy for VTK
            sarr = numpy_to_vtk(np.ascontiguousarray(vals), deep=True)
            sarr.SetName("field")
            pd.GetPointData().SetScalars(sarr)
            pd.GetCellData().SetScalars(None)
            self._uploaded[id(pd)] = values
        mapper.SetLookupTable(self.lut)
        mapper.SetScalarModeToUsePointData()
        mapper.SetColorModeToMapScalars()
        mapper.SetScalarRange(lo, hi)
        mapper.SetInterpolateScalarsBeforeMapping(1 if bands >= 2 else 0)        # sharp bands need the colour map per pixel
        mapper.ScalarVisibilityOn()
        if (lo, hi, bands, title) != self._ticks_key:
            self._ticks_key = (lo, hi, bands, title)
            self._set_ticks()
        self.scalar_bar.SetVisibility(o["place"] != "hidden")
        if surface:
            self._color_elements()
            self._set_extrema(value_extrema(seen) if o["minmax"] else None)
            flt = o["filter"]
            if self._filter_key is None or self._filter_key[0] is not values or self._filter_key[1] != flt:
                self._show_cells(None if flt is None else value_filter(vals, self._surf["triangles"], *flt))
                self._filter_key = (values, flt)

    def _set_ticks(self) -> None:
        """The title and the labels of the legend: at the band edges, no more of them than the height of the view has room for
        (`_fit_legend` asks again when the view gets lower or higher)."""
        lo, hi, bands, title = self._ticks_key
        ticks, fmt = legend_ticks(lo, hi, bands, self._labels_room())
        self._ticks.SetNumberOfValues(len(ticks))
        for i, t in enumerate(ticks):
            self._ticks.SetValue(i, t)
        self._ticks.Modified()
        self.scalar_bar.SetLabelFormat(fmt)
        self.scalar_bar.SetTitle(title)
        self._legend_texts = (title, *(fmt % t for t in ticks))
        self._ticks_room = self._labels_room()

    def _text_size(self, text: str, tp) -> tuple[int, int]:
        """Width and height of a text of the legend in pixels of the view."""
        rw = self.renderer.GetRenderWindow()
        box = [0, 0, 0, 0]
        if vtkTextRenderer.GetInstance().GetBoundingBox(tp, text, box, rw.GetDPI() if rw is not None else 72):
            return box[1] - box[0], box[3] - box[2]
        return 8 * len(text), 12

    def _labels_room(self) -> int:
        """How many labels stand one over another beside the bar without touching: 2 to 13."""
        h = self.renderer.GetSize()[1]
        if not h:
            return 13
        bar = self.scalar_bar
        label = self._text_size("0", bar.GetLabelTextProperty())[1] + LABEL_GAP
        title = self._text_size("Mg", bar.GetTitleTextProperty())[1] + bar.GetVerticalTitleSeparation() + 2 * bar.GetTextPad()
        swatches = (bool(bar.GetDrawAboveRangeSwatch()) + bool(bar.GetDrawBelowRangeSwatch())) * 2 * label
        return int(min(max((bar.GetHeight() * h - title - swatches) // label, 2), 13))

    def _fit_legend(self) -> None:
        """Size the legend card to its texts in pixels: as wide as the title or the bar with the longest label (the title
        never runs out of the card), the bar a fixed 16 px; on the right it stands at the edge of the view. Runs before a
        render, measures only when the view width, the texts or the place changed."""
        w, h = self.renderer.GetSize()
        place = self.legend_opts["place"]
        shown = bool(self.scalar_bar.GetVisibility())
        for a in self.legend_card:
            a.SetVisibility(shown)
        if not w or not self._legend_texts or (w, h, self._legend_texts, place) == self._legend_fit:
            return
        if self._ticks_key is not None and self._labels_room() != self._ticks_room:
            self._set_ticks()
        self._legend_fit = (w, h, self._legend_texts, place)
        title = self._text_size(self._legend_texts[0], self.scalar_bar.GetTitleTextProperty())[0]
        labels = max(self._text_size(t, self.scalar_bar.GetLabelTextProperty())[0] for t in self._legend_texts[1:])
        bar, pad = 16, 10
        px = max(title, bar + 6 + labels) + 2 * pad
        frac = min(px / w, 0.45)
        self.scalar_bar.SetWidth(frac)
        self.scalar_bar.SetBarRatio(min(bar / px, 0.5))
        x, y = self.scalar_bar.GetPosition()
        if place == "right":
            x = max(1.0 - frac - 12.0 / w, 0.0)
            self.scalar_bar.SetPosition(x, y)
        m = 8.0                                                 # the card reaches this far around the box of the bar
        box = (x * w - m, y * h - m, frac * w + 2 * m, self.scalar_bar.GetHeight() * h + 2 * m + 4, 7.0)
        for actor, outline in zip(self.legend_card, (False, True)):
            actor.GetMapper().GetInput().DeepCopy(_rounded_rect(*box, outline=outline))

    def _show_cells(self, mask: np.ndarray | None) -> None:
        """Draw only the triangles of `mask` (None = all); picking maps the drawn cells back (`_triangle`)."""
        if mask is None and self._cells_shown is None:
            return
        tris = self._surf["triangles"]
        self._surf_pd.SetPolys(_cells(tris if mask is None else tris[mask]))
        self._cells_shown = None if mask is None else np.flatnonzero(mask)
        self._surf_pd.Modified()

    def _triangle(self, cid: int) -> int:
        """The surface triangle of a drawn cell (cells are a subset under a value filter); -1 for none."""
        if cid < 0:
            return -1
        if self._cells_shown is None:
            return cid if cid < len(self._surf["triangles"]) else -1
        return int(self._cells_shown[cid]) if cid < len(self._cells_shown) else -1

    def _set_extrema(self, ex: dict | None) -> None:
        self._extrema = ex
        for key, lab in self._mm_labels.items():
            lab.SetVisibility(ex is not None)
            if ex is not None:
                node, val = ex[key]
                lab.SetInput(self._tr("{key} {value} (node {node})", key=key, value=f"{val:.4g}", node=node))
        self.mm_actor.SetVisibility(ex is not None)
        self._place_extrema()

    def _place_extrema(self) -> None:
        ex = self._extrema
        n = self._pts.GetNumberOfPoints()
        if ex is None or not n:
            return
        pos = []
        for key in ("min", "max"):
            node = ex[key][0]
            p = self._pts.GetPoint(node) if node < n else (0.0, 0.0, 0.0)
            self._mm_labels[key].SetPosition(*p)
            pos.append(p)
        self._mm_pd.SetPoints(_vtk_points(np.array(pos)))
        self._mm_pd.SetVerts(_cells(np.array([[0], [1]])))
        self._mm_pd.Modified()

    # ------------------------------------------------------------------------------------------------ stale, setup, probe
    def set_stale(self, stale: bool, text: str = "OUT OF DATE") -> None:
        """Mark what is shown as out of date (model changed after the mesh / result was made): a badge on the view."""
        self.stale = bool(stale)
        if stale:
            self.stale_actor.SetInput(self._tr(text))
        self.stale_actor.SetVisibility(self.stale)

    def show_setup(self, markers: list[dict]) -> None:
        """Show supports / loads / connections (`feab.ui.scene.setup_markers`): coloured faces, arrows, points and lines and
        a legend box. Faces use the nodes of the current surface (shown deformed with it); arrows and lines stay on the
        undeformed model."""
        self.setup = list(markers)
        n_pts = self._pts.GetNumberOfPoints()
        tris, cols = [], []
        for m in markers:
            t = np.asarray(m["triangles"], np.int64).reshape(-1, 3)
            t = t[(t < n_pts).all(axis=1)] if len(t) else t
            if len(t):
                tris.append(t)
                cols.append(np.tile(np.round(np.asarray(m["color"], float) * 255).astype(np.uint8), (len(t), 1)))
        self._setup_pd.SetPolys(_cells(np.concatenate(tris) if tris else np.zeros((0, 3), np.int64)))
        if tris:
            _direct_colors(self._setup_pd, self._setup_map, np.concatenate(cols), cells=True)
        self.setup_actor.SetVisibility(bool(tris))
        # arrows
        tails = [a["tail"] for m in markers for a in m["arrows"]]
        tips = [a["tip"] for m in markers for a in m["arrows"]]
        acol = [np.round(np.asarray(m["color"], float) * 255).astype(np.uint8) for m in markers for _ in m["arrows"]]
        pts, tri = arrow_mesh(np.array(tails).reshape(-1, 3), np.array(tips).reshape(-1, 3))
        self._arrow_pd.SetPoints(_vtk_points(pts))
        self._arrow_pd.SetPolys(_cells(tri))
        if len(pts):
            per = len(pts) // len(acol)
            _direct_colors(self._arrow_pd, self._arrow_map, np.repeat(np.array(acol), per, axis=0), cells=False)
        self._arrow_pd.Modified()
        self.arrow_actor.SetVisibility(bool(len(pts)))
        # points and lines
        xyz, verts, lines, ccol = [], [], [], []
        for m in markers:
            col = np.round(np.asarray(m["color"], float) * 255).astype(np.uint8)
            for p in np.asarray(m["points"], float).reshape(-1, 3):
                verts.append(len(xyz))
                xyz.append(p)
                ccol.append(col)
        for m in markers:
            col = np.round(np.asarray(m["color"], float) * 255).astype(np.uint8)
            for a, b in m["lines"]:
                lines.append([len(xyz), len(xyz) + 1])
                xyz += [np.asarray(a, float), np.asarray(b, float)]
                ccol.append(col)
        self._extra_pd.SetPoints(_vtk_points(np.array(xyz).reshape(-1, 3)))
        self._extra_pd.SetVerts(_cells(np.array(verts, np.int64).reshape(-1, 1)))
        self._extra_pd.SetLines(_cells(np.array(lines, np.int64).reshape(-1, 2)))
        if ccol:
            _direct_colors(self._extra_pd, self._extra_map, np.array(ccol), cells=True)
        self._extra_pd.Modified()
        self.extra_actor.SetVisibility(bool(ccol))
        # legend box
        entries = legend_entries(markers)
        self.setup_legend.SetNumberOfEntries(len(entries))
        for i, (label, color) in enumerate(entries):
            self.setup_legend.SetEntry(i, self._legend_symbol, self._tr(label), tuple(float(c) for c in color))
        h = 0.034 * max(len(entries), 1) + 0.02
        self.setup_legend.GetPositionCoordinate().SetValue(0.82, 0.97 - h)
        self.setup_legend.GetPosition2Coordinate().SetValue(0.17, h)
        self.setup_legend.SetVisibility(bool(entries))

    def clear_setup(self) -> None:
        self.setup = []
        for pd in (self._setup_pd, self._arrow_pd, self._extra_pd):
            pd.SetPolys(_empty_polys())
            pd.Modified()
        self._extra_pd.SetVerts(_cells(np.zeros((0, 1), np.int64)))
        self._extra_pd.SetLines(_cells(np.zeros((0, 2), np.int64)))
        for a in (self.setup_actor, self.arrow_actor, self.extra_actor, self.setup_legend):
            a.VisibilityOff()

    def show_axes(self, values: dict | None) -> bool:
        """Draw the axes of a coordinate system (`scene.axes_arrows`), None = none. False when they are drawn like this already."""
        n = self._surf["nodes"]
        size = float(np.linalg.norm(np.ptp(n, axis=0))) if len(n) else 0.0
        length = 0.16 * (size or 1.0)
        key = None if values is None else {**{k: values.get(k) for k in ("kind", "origin", "z", "x")}, "length": length}
        if key == self._axes:
            return False
        self._axes = key
        axes = axes_arrows(values, length)
        if axes is not None:
            tails, tips, names = axes
            pts, tri = arrow_mesh(tails, tips, sides=16)
            self._axes_pd.SetPoints(_vtk_points(pts))
            self._axes_pd.SetPolys(_cells(tri))
            colors = np.round(np.array(AXES_RGB) * 255).astype(np.uint8)
            _direct_colors(self._axes_pd, self._axes_map, np.repeat(colors, len(pts) // 3, axis=0), cells=False)
            self._axes_pd.Modified()
            for label, tail, tip, name in zip(self._axes_labels, tails, tips, names):
                label.SetInput(name)
                label.GetPositionCoordinate().SetValue(*(tail + 1.15 * (tip - tail)))
        for a in (self.axes_actor, *self._axes_labels):
            a.SetVisibility(axes is not None)
        return True

    def show_elements(self, faces: np.ndarray | None, node: int = -1, text: str = "") -> None:
        """Draw single elements over the model: their `faces` (`feab.mesh.elements.element_faces`, nodes of this surface) with their
        edges in the colours of the shown result, a dot at `node` (-1 = none) and `text` at it, without a node in the middle of
        the elements. None = nothing."""
        n = self._pts.GetNumberOfPoints()
        some = faces is not None and len(faces) > 0 and int(np.max(faces)) < n
        dot = 0 <= node < n and faces is not None
        if some:
            tri, loops, _ = sub_triangles(np.asarray(faces, np.int64))
            self._el_pd.SetPolys(_cells(tri))
            self._eledge_pd.SetLines(_cells(loops))
        if dot:
            self._elnode_pd.SetVerts(_cells(np.array([[node]])))
        used = np.unique(faces) if some else np.zeros(0, np.int64)
        self._el_at = np.array([node]) if dot else used[used >= 0] if some else None
        self.el_actor.SetVisibility(some)
        self.eledge_actor.SetVisibility(some)
        self.elnode_actor.SetVisibility(dot)
        self.el_label.SetInput(text)
        self.el_label.SetVisibility(bool(text) and self._el_at is not None)
        self._color_elements()
        self._place_element_label()

    def _place_element_label(self) -> None:
        if self._el_at is not None:
            p = vtk_to_numpy(self._pts.GetData())[self._el_at]
            self._el_place.SetValue(*(0.5 * (p.min(axis=0) + p.max(axis=0))))

    def _color_elements(self) -> None:
        """The single elements have the colours of the model when it shows a result, else one colour of their own."""
        on = self._surf_values is not None
        self._el_pd.GetPointData().SetScalars(self._surf_pd.GetPointData().GetScalars() if on else None)
        self._el_map.SetScalarVisibility(on)
        if on:
            self._el_map.SetLookupTable(self.lut)
            self._el_map.SetScalarModeToUsePointData()
            self._el_map.SetColorModeToMapScalars()
            self._el_map.SetScalarRange(*self.shown_range)
            self._el_map.SetInterpolateScalarsBeforeMapping(self._surf_map.GetInterpolateScalarsBeforeMapping())

    def values_at(self, nodes) -> tuple[str, np.ndarray] | None:
        """(title of the shown field, its values at these nodes); None when the colours show no field."""
        v = self._surf_values
        ids = np.asarray(nodes, np.int64)
        return None if v is None or not len(ids) or ids.max() >= len(v) else (self._surf_title, v[ids])

    def set_ghost(self, on: bool) -> None:
        """Draw the model see-through, so that single elements inside it stand out."""
        self.ghost = bool(on)
        self.surf_actor.GetProperty().SetOpacity(GHOST if on else 1.0)
        self.edge_actor.GetProperty().SetOpacity(0.10 if on else 0.35)

    def look_at(self, nodes, normal: np.ndarray | None = None, margin: float = 1.5) -> None:
        """Zoom to these nodes with `margin` x their size around them. `normal` = the direction out of the body there: a place on
        the side turned away is turned to the viewer first."""
        p = vtk_to_numpy(self._pts.GetData())
        ids = np.asarray(nodes, np.int64)
        if not len(ids) or ids.max() >= len(p):
            return
        c = 0.5 * (p[ids].min(axis=0) + p[ids].max(axis=0))
        r = margin * 0.5 * float(np.ptp(p[ids], axis=0).max())
        size = float(np.ptp(p, axis=0).max())
        r = min(r, 0.5 * size) if r > 0 else 0.03 * size
        cam = self.renderer.GetActiveCamera()
        d, up = np.array(cam.GetDirectionOfProjection()), np.array(cam.GetViewUp())
        if normal is not None and float(d @ normal) > -0.35:
            n = np.asarray(normal, float)
            up = max(np.eye(3)[[2, 1]], key=lambda a: 1.0 - abs(float(a @ n)) + 0.1 * a[2])        # z upwards, on a horizontal face y
            side = np.cross(up, n)
            d = -(n + 0.45 * side / np.linalg.norm(side) + 0.35 * up)
            d /= np.linalg.norm(d)
        cam.SetFocalPoint(*c)
        cam.SetPosition(*(c - d * cam.GetDistance()))
        cam.SetViewUp(*up)
        self.renderer.ResetCamera(c[0] - r, c[0] + r, c[1] - r, c[1] + r, c[2] - r, c[2] + r)
        self.renderer.ResetCameraClippingRange()

    def set_probe_marker(self, xyz, text: str = "") -> None:
        """A marker at a point (world coordinates as shown) and a text line with its values."""
        self._probe_pd.SetPoints(_vtk_points(np.asarray(xyz, float).reshape(1, 3)))
        self._probe_pd.SetVerts(_cells(np.array([[0]])))
        self._probe_pd.Modified()
        self.probe_actor.SetVisibility(True)
        self.probe_label.SetInput(text)
        self.probe_label.SetVisibility(bool(text))

    def clear_probe(self) -> None:
        self.probe_actor.VisibilityOff()
        self.probe_label.VisibilityOff()

    def _hl_same(self, what: str, ids) -> bool:
        """The highlight `what` of the surface shows these ids already (every redraw of the window sets it again)."""
        key = tuple(ids)
        if self._hl_keys.get(what) == key:
            return True
        self._hl_keys[what] = key
        return False

    def highlight_faces(self, face_ids) -> None:
        if self._hl_same("faces", face_ids):
            return
        tris = self._surf["triangles"]
        if not len(tris) or not face_ids:
            self._hl_pd.SetPolys(_empty_polys())
            return
        mask = np.isin(self._surf["face_id"], np.asarray(list(face_ids), dtype=np.int32))
        self._hl_pd.SetPolys(_cells(tris[mask]))

    def highlight_curves(self, curve_ids) -> None:
        """Draw the geometry curves with these numbers thick (the picked edges); [] removes them."""
        if self._hl_same("curves", curve_ids):
            return
        seg, cid = self._surf.get("curve_segments"), self._surf.get("curve_id")
        if seg is None or not len(seg) or not len(curve_ids):
            self._chl_pd.SetLines(_cells(np.zeros((0, 2), np.int64)))
            return
        self._chl_pd.SetLines(_cells(seg[np.isin(cid, np.asarray(list(curve_ids), np.int32))]))

    def highlight_vertices(self, vertex_ids) -> None:
        """Mark the geometry points with these numbers (the picked points); [] removes them."""
        if self._hl_same("points", vertex_ids):
            return
        vn, vid = self._surf.get("vertex_node"), self._surf.get("vertex_id")
        if vn is None or not len(vn) or not len(vertex_ids):
            self._vhl_pd.SetVerts(_cells(np.zeros((0, 1), np.int64)))
            return
        self._vhl_pd.SetVerts(_cells(vn[np.isin(vid, np.asarray(list(vertex_ids), np.int32))][:, None]))

    def set_edges(self, show: bool) -> None:
        self.edge_actor.SetVisibility(bool(show))

    def set_view(self, orient: str) -> None:
        """Show the whole model from a side (`VIEWS`, '-xy' = the same from behind), 'fit' = without turning."""
        cam = self.renderer.GetActiveCamera()
        if orient.lstrip("-") in VIEWS:
            pos, up = VIEWS[orient.lstrip("-")]
            side = -1.0 if orient.startswith("-") else 1.0
            cam.SetFocalPoint(0.0, 0.0, 0.0)
            cam.SetPosition(*(side * c for c in pos))
            cam.SetViewUp(*up)
        self.renderer.ResetCamera()
        self.renderer.ResetCameraClippingRange()

    def turn_to(self, part: str) -> str:
        """The view of a part of the axes in the corner (`ViewTriad`): when the model is seen like this already, from the other side.
        Gives the view."""
        cam = self.renderer.GetActiveCamera()
        pos, up = (np.asarray(v, float) for v in VIEWS[part])
        seen = -np.asarray(cam.GetDirectionOfProjection()) @ pos / np.linalg.norm(pos) > 0.9999 and np.asarray(cam.GetViewUp()) @ up > 0.9999
        orient = f"-{part}" if seen and part != "iso" else part
        self.set_view(orient)
        return orient

    # ------------------------------------------------------------------------------------------------ picking, export
    def _hit(self, x: float, y: float) -> int:
        """The surface triangle under the display position (x, y); -1 when the surface is not hit."""
        if not len(self._surf["triangles"]):
            return -1
        self.picker.Pick(float(x), float(y), 0.0, self.renderer)
        return self._triangle(self.picker.GetCellId())

    def pick(self, x: float, y: float) -> tuple[int, str] | None:
        cid = self._hit(x, y)
        if cid < 0:
            return None
        pid = int(self._surf["part_id"][cid])
        pnames = self._surf["part_names"]
        return int(self._surf["face_id"][cid]), (pnames[pid] if 0 <= pid < len(pnames) else "")

    def pick_element(self, x: float, y: float) -> dict | None:
        """The face of an element under the display position: {'corners': three of its corner nodes, 'part': the number of its part,
        'node': its node nearest to the click}; None when the surface is not hit."""
        hit = self.pick_point(x, y)
        if hit is None:
            return None
        loop = self._surf["edges"][hit["cell"] * len(self._surf["edges"]) // len(self._surf["triangles"])]
        pts = vtk_to_numpy(self._pts.GetData())[loop]
        near = int(np.argmin(np.linalg.norm(pts - np.array(hit["shown"]), axis=1)))
        return {"corners": [int(i) for i in loop[[0, 2, 4]]], "part": int(self._surf["part_id"][hit["cell"]]), "node": int(loop[near])}

    def _display(self, X: np.ndarray) -> np.ndarray | None:
        """Display coordinates (n, 2) [device pixels] of the world points X (n, 3); None without a sized render window."""
        w, h = self.renderer.GetSize()
        if w <= 0 or h <= 0:
            return None
        M = self.renderer.GetActiveCamera().GetCompositeProjectionTransformMatrix(self.renderer.GetTiledAspectRatio(), -1, 1)
        m = np.array([[M.GetElement(i, j) for j in range(4)] for i in range(4)])
        p = np.column_stack([X, np.ones(len(X))]) @ m.T
        ndc = p[:, :2] / p[:, 3:4]
        ox, oy = self.renderer.GetOrigin()
        return np.column_stack([ox + (ndc[:, 0] + 1) / 2 * w, oy + (ndc[:, 1] + 1) / 2 * h])

    def _visible(self, x: float, y: float, P: np.ndarray) -> np.ndarray:
        """Which of the world points P (k, 3) are not hidden by the surface at the display position (x, y): the surface hit
        there is the nearest thing the person sees; a candidate further from the camera by more than PICK_BEHIND x the
        model size lies behind it."""
        if not len(self._surf["triangles"]) or not self.picker.Pick(float(x), float(y), 0.0, self.renderer):
            return np.ones(len(P), bool)
        if self.picker.GetCellId() < 0:
            return np.ones(len(P), bool)
        eye = np.array(self.renderer.GetActiveCamera().GetPosition(), float)
        hit = np.linalg.norm(np.array(self.picker.GetPickPosition(), float) - eye)
        pts = vtk_to_numpy(self._pts.GetData())
        size = float(np.ptp(pts, axis=0).max()) if len(pts) else 1.0
        return np.linalg.norm(P - eye, axis=1) <= hit + PICK_BEHIND * size

    def pick_curve(self, x: float, y: float, tol: float = PICK_PX) -> int | None:
        """The number of the geometry curve drawn nearest to the display position (x, y), within `tol` pixels and not hidden
        by the surface; None when there is none."""
        seg, cid = self._surf.get("curve_segments"), self._surf.get("curve_id")
        if seg is None or not len(seg):
            return None
        pts = vtk_to_numpy(self._pts.GetData())
        used, inv = np.unique(seg, return_inverse=True)
        xy = self._display(pts[used])
        if xy is None:
            return None
        a, b = xy[inv.reshape(-1, 2)[:, 0]], xy[inv.reshape(-1, 2)[:, 1]]
        ab = b - a
        t = np.clip(((np.array([x, y]) - a) * ab).sum(axis=1) / np.maximum((ab * ab).sum(axis=1), 1e-30), 0.0, 1.0)
        d = np.linalg.norm(a + t[:, None] * ab - np.array([x, y]), axis=1)
        near = np.nonzero(d <= tol)[0]
        if not len(near):
            return None
        P = pts[seg[near, 0]] * (1 - t[near, None]) + pts[seg[near, 1]] * t[near, None]
        ok = self._visible(x, y, P)
        if not ok.any():
            return None
        near = near[ok]
        return int(cid[near[np.argmin(d[near])]])

    def pick_vertex(self, x: float, y: float, tol: float = PICK_PX) -> int | None:
        """The number of the geometry point drawn nearest to the display position (x, y), within `tol` pixels and not hidden
        by the surface; None when there is none."""
        vn, vid = self._surf.get("vertex_node"), self._surf.get("vertex_id")
        if vn is None or not len(vn):
            return None
        P = vtk_to_numpy(self._pts.GetData())[vn]
        xy = self._display(P)
        if xy is None:
            return None
        d = np.linalg.norm(xy - np.array([x, y]), axis=1)
        near = np.nonzero(d <= tol)[0]
        if not len(near):
            return None
        near = near[self._visible(x, y, P[near])]
        return int(vid[near[np.argmin(d[near])]]) if len(near) else None

    def pick_point(self, x: float, y: float) -> dict | None:
        """The surface point under the display position (x, y): {'xyz': the same place on the undeformed model (what a probe
        command needs), 'shown': the position as displayed, 'cell', 'face'}; None when the surface is not hit."""
        cid = self._hit(x, y)
        if cid < 0:
            return None
        shown = np.array(self.picker.GetPickPosition(), float)
        tri = self._surf["triangles"][cid]
        cur = vtk_to_numpy(self._pts.GetData())[tri]
        xyz = reference_point(shown, cur, np.asarray(self._surf["nodes"], float)[tri])
        return {"xyz": [float(v) for v in xyz], "shown": [float(v) for v in shown], "cell": int(cid),
                "face": int(self._surf["face_id"][cid])}

    def grab(self, render_window: vtkRenderWindow | None = None, size: tuple[int, int] = (800, 600)) -> np.ndarray:
        """What the renderer draws as an (h, w, 3) uint8 image, top row first: in `render_window`, or offscreen at `size`."""
        own = render_window is None
        rw = render_window
        if own:
            rw = offscreen_window()
            rw.SetSize(*size)
            rw.AddRenderer(self.renderer)
        try:
            rw.Render()
            w2i = vtkWindowToImageFilter()
            w2i.SetInput(rw)
            w2i.SetInputBufferTypeToRGB()
            w2i.ReadFrontBufferOff()
            w2i.Update()
            img = w2i.GetOutput()
            w, h, _ = img.GetDimensions()
            rgb = vtk_to_numpy(img.GetPointData().GetScalars()).reshape(h, w, -1)[:, :, :3]
            return np.ascontiguousarray(rgb[::-1]).astype(np.uint8)
        finally:
            if own:
                rw.RemoveRenderer(self.renderer)
                rw.Finalize()

    def save_png(self, path: str | Path, render_window: vtkRenderWindow | None = None,
                 size: tuple[int, int] = (800, 600)) -> None:
        from feab.ui.movie import write_png
        write_png(self.grab(render_window, size), path)


def _empty_surface() -> dict:
    return {"nodes": np.zeros((0, 3)), "triangles": np.zeros((0, 3), np.int64), "edges": np.zeros((0, 7), np.int64),
            "face_id": np.zeros(0, np.int32), "part_id": np.zeros(0, np.int32), "part_names": [],
            "curve_segments": np.zeros((0, 2), np.int64), "curve_id": np.zeros(0, np.int32),
            "vertex_node": np.zeros(0, np.int64), "vertex_id": np.zeros(0, np.int32)}


class VtkViewer(QWidget):
    """Qt widget wrapping the VTK widget (`vtkwidget.OffscreenVTKWidget`), orientation axes, face picking and the result overlays.

    Signals: `facePicked(face_id, part, shift)`, `edgePicked(curve, shift)`, `vertexPicked(point, shift)` (probe mode off,
    by the pick mode `set_pick_mode`: face | edge | point), `elementPicked(hit, shift)` (pick mode element: a dict of
    `VtkScene.pick_element`), `pointProbed(xyz)` (probe mode on: a list [x, y, z] of
    the clicked surface point on the undeformed model, mm). The scene methods used by the application are mirrored here
    with a render call: `set_stale`, `show_setup` / `clear_setup`, `set_legend`, `set_undeformed`, `show_result`,
    `show_probe_label`, `save_screenshot`."""

    facePicked = Signal(int, str, bool)
    edgePicked = Signal(int, bool)
    vertexPicked = Signal(int, bool)
    elementPicked = Signal(object, bool)
    pointProbed = Signal(object)
    distanceMeasured = Signal(object, object, float)
    viewTurned = Signal()                       # the user turned, moved or zoomed the model in this view
    PICK_MODES = ("face", "edge", "point", "element")

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.scene = VtkScene()
        self.iren = OffscreenVTKWidget(self)
        rw = self.iren.GetRenderWindow()
        rw.AddRenderer(self.scene.renderer)
        style = vtkInteractorStyleTrackballCamera()
        self.iren.SetInteractorStyle(style)
        turned = weakref.WeakMethod(self._on_turned)
        for event in ("InteractionEvent", "EndInteractionEvent"):       # dragging; the wheel has only the second one
            style.AddObserver(event, lambda *_: (f := turned()) and f())
        self.iren.installEventFilter(self)

        self.triad = ViewTriad()
        rw.SetNumberOfLayers(2)
        rw.AddRenderer(self.triad.renderer)
        place = weakref.WeakMethod(self._place_triad)            # weakly, as the legend of the scene
        self.scene.renderer.AddObserver("StartEvent", lambda *_: (f := place()) and f())

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.iren)
        self._press_pos: QPoint | None = None
        self._initialized = False
        self._probe_mode = False
        self._measure_mode = False
        self._measure_pts: list[list[float]] = []
        self._measure_on: np.ndarray | None = None              # the nodes of the surface the first point lies on
        self._pick_mode = "face"
        self.last_probe: dict | None = None       # the last click of the probe mode: {'xyz', 'shown', 'cell', 'face'}

    def _ensure_init(self) -> None:
        if self._initialized or QGuiApplication.platformName() == "offscreen":
            return
        self._initialized = True
        self.iren.Initialize()

    def _on_turned(self) -> None:
        self.viewTurned.emit()

    def _place_triad(self) -> None:
        """The axes in the corner follow the camera and the size of the view."""
        self.triad.place(self.iren.GetRenderWindow().GetSize(), self.iren.devicePixelRatioF(), self.scene.renderer.GetActiveCamera())

    def _hover_triad(self, part: str) -> None:
        """The part of the corner axes under the mouse: lit up, with the hand and what a click does."""
        if not self.triad.hover(part):
            return
        text = ""
        if part == "iso":
            text = tr("Isometric view")
        elif part in PLANES:
            text = tr("Look straight at the plane {plane}; click again to see the other side", plane=part.upper())
        elif part:
            text = tr("Look along the axis {axis}; click again to see the other side", axis=part.upper())
        self.iren.setToolTip(text)
        if part:
            self.iren.setCursor(Qt.CursorShape.PointingHandCursor)
        else:
            self._mode_cursor()
        self.render()

    def prestart(self) -> None:
        """Start OpenGL now, while the view is still hidden (the start splash of the window): creating the context and the
        first frame take seconds with some drivers, and the first switch to a 3D phase would freeze the window that long."""
        if self._initialized or QGuiApplication.platformName() == "offscreen":
            return
        self._ensure_init()
        rw = self.iren.GetRenderWindow()
        w, h = rw.GetSize()
        if w < 2 or h < 2:                                      # never shown: size 0, and VTK would draw nothing
            rw.SetSize(max(self.width(), 640), max(self.height(), 480))
        rw.Render()                                             # compiles the shaders of the first frame

    def showEvent(self, event) -> None:
        super().showEvent(event)
        self._ensure_init()
        self.render()

    def render(self) -> None:
        if QGuiApplication.platformName() == "offscreen":
            return
        if not self._initialized and not self.isVisible():     # OpenGL starts (seconds) when the view is first shown:
            return                                              # the window opens on the start page without it
        self._ensure_init()
        if self._initialized:
            self.iren.GetRenderWindow().Render()

    # ------------------------------------------------------------------------------------------------ result display
    def set_stale(self, stale: bool, text: str = "OUT OF DATE") -> None:
        """Keep the last mesh and result on the screen with an 'out of date' badge (False removes it)."""
        self.scene.set_stale(stale, text)
        self.render()

    def show_setup(self, markers: list[dict]) -> None:
        self.scene.show_setup(markers)
        self.render()

    def clear_setup(self) -> None:
        self.scene.clear_setup()
        self.render()

    def show_axes(self, values: dict | None) -> None:
        if self.scene.show_axes(values):
            self.render()

    def show_elements(self, faces: np.ndarray | None, node: int = -1, text: str = "") -> None:
        self.scene.show_elements(faces, node, text)
        self.render()

    def set_ghost(self, on: bool) -> None:
        self.scene.set_ghost(on)
        self.render()

    def look_at(self, nodes, normal: np.ndarray | None = None) -> None:
        self.scene.look_at(nodes, normal)
        self.render()

    def set_legend(self, **opts) -> None:
        """range=(lo, hi) | None, bands=int, minmax=bool; see `VtkScene.set_legend`."""
        self.scene.set_legend(**opts)
        self.render()

    def set_undeformed(self, show: bool) -> None:
        self.scene.set_undeformed(show)
        self.render()

    def show_result(self, view, case: int = 0, field: str = "", step: int = -1, scale_mult: float = 1.0) -> dict:
        info = self.scene.show_result(view, case, field, step, scale_mult)
        self.render()
        return info

    def show_probe_label(self, text: str) -> None:
        """Text line with the values of the last probe and a marker at the clicked point (`last_probe['shown']`). Empty text
        without a marker position removes both."""
        at = (self.last_probe or {}).get("shown")
        if at is None:
            self.scene.clear_probe()
            if text:
                self.scene.probe_label.SetInput(text)
                self.scene.probe_label.VisibilityOn()
        else:
            self.scene.set_probe_marker(at, text)
        self.render()

    def _mode_cursor(self) -> None:
        self.iren.setCursor(Qt.CursorShape.CrossCursor if self._probe_mode or self._measure_mode else Qt.CursorShape.ArrowCursor)

    def set_probe_mode(self, on: bool) -> None:
        """Probe mode: a click on the surface emits `pointProbed` (no face picking). The cursor is a cross."""
        if on and self._measure_mode:
            self.set_measure_mode(False)
        self._probe_mode = bool(on)
        self._mode_cursor()
        if not on:
            self.last_probe = None
            self.scene.clear_probe()
            self.render()

    def set_measure_mode(self, on: bool) -> None:
        """Measure mode: two surface clicks measure the Euclidean distance between them."""
        if on and self._probe_mode:
            self.set_probe_mode(False)
        self._measure_mode = bool(on)
        self._measure_pts.clear()
        self._mode_cursor()
        if not on:
            self.scene.clear_probe()
            self.render()

    @property
    def probe_mode(self) -> bool:
        return self._probe_mode

    def set_pick_mode(self, mode: str) -> None:
        """What a click picks outside the probe mode: 'face', 'edge' (a geometry curve), 'point' (a geometry point) or 'element'
        (an element of the mesh)."""
        if mode not in self.PICK_MODES:
            raise ValueError(f"pick mode {mode!r} ({', '.join(self.PICK_MODES)})")
        self._pick_mode = mode

    def set_clip_plane(self, axis: str | None, fraction: float = 0.5, flip: bool = False) -> None:
        self.scene.set_clip_plane(axis, fraction, flip)
        self.render()

    def set_theme(self, name: str = "light") -> None:
        self.scene.set_theme(name)
        self.render()

    @property
    def pick_mode(self) -> str:
        return self._pick_mode

    def save_screenshot(self, path: str | Path, size: tuple[int, int] | None = None) -> str:
        """Write what the view shows (result, legend, overlays) to a PNG; returns the path (`grab_image`)."""
        from feab.ui.movie import write_png
        return str(write_png(self.grab_image(size), path))

    def grab_image(self, size: tuple[int, int] | None = None) -> np.ndarray:
        """What the view shows as an (h, w, 3) uint8 image (screenshot, the frames of an exported animation). Without a
        shown window the scene is rendered offscreen at `size` (default the widget size, at least 400 x 300)."""
        self.scene.renderer.ResetCameraClippingRange()
        if self._initialized and size is None:
            return self.scene.grab(self.iren.GetRenderWindow())
        rw = self.iren.GetRenderWindow()
        w, h = size or (max(self.iren.width(), 400), max(self.iren.height(), 300))
        img = self.scene.grab(None, (int(w), int(h)))
        rw.RemoveRenderer(self.scene.renderer)                  # the offscreen window took the renderer: give it back
        rw.AddRenderer(self.scene.renderer)
        return img

    # ------------------------------------------------------------------------------------------------ events
    def _render_xy(self, event) -> tuple[float, float]:
        """The place of a mouse event in render pixels from the bottom left."""
        p, dpr = event.position(), self.iren.devicePixelRatioF()
        return p.x() * dpr, (self.iren.height() - p.y() - 1) * dpr

    def eventFilter(self, obj, event) -> bool:
        if obj is self.iren:
            if event.type() == QEvent.Type.MouseMove and event.buttons() == Qt.MouseButton.NoButton:
                self._place_triad()
                self._hover_triad(self.triad.part_at(*self._render_xy(event)))
            elif event.type() == QEvent.Type.Leave:
                self._hover_triad("")
            elif event.type() == QEvent.Type.MouseButtonPress and event.button() == Qt.MouseButton.LeftButton:
                self._press_pos = event.position().toPoint()
            elif event.type() == QEvent.Type.MouseButtonRelease and event.button() == Qt.MouseButton.LeftButton:
                if self._press_pos is not None and (event.position().toPoint() - self._press_pos).manhattanLength() <= 4:
                    dpr = self.iren.devicePixelRatioF()
                    x, y = self._render_xy(event)
                    self._place_triad()
                    if part := self.triad.part_at(x, y):          # a click on the axes in the corner turns the view, nothing else
                        self.scene.turn_to(part)
                        self.render()
                        self.viewTurned.emit()
                    elif self._measure_mode:
                        hit = self.scene.pick_point(x, y)
                        if hit is not None:
                            pt = [float(v) for v in hit["xyz"]]
                            if self._measure_on is not self.scene.nodes:      # another model: its first point is gone
                                self._measure_pts.clear()
                            if not self._measure_pts:
                                self._measure_pts.append(pt)
                                self._measure_on = self.scene.nodes
                                self.scene.set_probe_marker(hit["shown"], "A")
                                self.render()
                            else:
                                p0 = self._measure_pts.pop(0)
                                d = float(np.linalg.norm(np.asarray(pt) - np.asarray(p0)))
                                self.scene.set_probe_marker(hit["shown"], f"d = {d:.3f} mm")
                                self.render()
                                self.distanceMeasured.emit(p0, pt, d)
                    elif self._probe_mode:
                        hit = self.scene.pick_point(x, y)
                        if hit is not None:
                            self.last_probe = hit
                            self.pointProbed.emit(hit["xyz"])
                    else:
                        shift = bool(event.modifiers() & Qt.KeyboardModifier.ShiftModifier)
                        if self._pick_mode == "edge":
                            c = self.scene.pick_curve(x, y, PICK_PX * dpr)
                            if c is not None:
                                self.edgePicked.emit(c, shift)
                        elif self._pick_mode == "point":
                            v = self.scene.pick_vertex(x, y, PICK_PX * dpr)
                            if v is not None:
                                self.vertexPicked.emit(v, shift)
                        elif self._pick_mode == "element":
                            el = self.scene.pick_element(x, y)
                            if el is not None:
                                self.elementPicked.emit(el, shift)
                        else:
                            face = self.scene.pick(x, y)
                            if face is not None:
                                self.facePicked.emit(face[0], face[1], shift)
                self._press_pos = None
        return super().eventFilter(obj, event)

    def closeEvent(self, event) -> None:
        if self._initialized:
            self.iren.Finalize()
        super().closeEvent(event)
