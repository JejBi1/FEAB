"""VTK 3D viewer embedded in Qt (`vtkmodules` only, never `import vtk`, no OCCT)."""
from __future__ import annotations

import colorsys
from pathlib import Path

import numpy as np
import vtkmodules.qt

vtkmodules.qt.PyQtImpl = "PySide6"

import vtkmodules.vtkInteractionStyle  # noqa: F401, E402
import vtkmodules.vtkRenderingFreeType  # noqa: F401, E402
import vtkmodules.vtkRenderingOpenGL2  # noqa: F401, E402
from PySide6.QtCore import QEvent, QPoint, Qt, Signal  # noqa: E402
from PySide6.QtGui import QGuiApplication  # noqa: E402
from PySide6.QtWidgets import QVBoxLayout, QWidget  # noqa: E402
from vtkmodules.qt.QVTKRenderWindowInteractor import QVTKRenderWindowInteractor  # noqa: E402
from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy  # noqa: E402
from vtkmodules.vtkCommonCore import vtkPoints  # noqa: E402

try:  # vtkLookupTable lives in vtkCommonCore (VTK >= 9.0; vtkRenderingCore re-exported it in older builds)
    from vtkmodules.vtkCommonCore import vtkLookupTable  # noqa: E402
except ImportError:  # pragma: no cover
    from vtkmodules.vtkRenderingCore import vtkLookupTable  # noqa: E402
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPlane, vtkPolyData  # noqa: E402
from vtkmodules.vtkInteractionStyle import vtkInteractorStyleTrackballCamera  # noqa: F402
from vtkmodules.vtkInteractionWidgets import vtkOrientationMarkerWidget  # noqa: F402
from vtkmodules.vtkRenderingAnnotation import vtkAxesActor, vtkLegendBoxActor, vtkScalarBarActor  # noqa: E402
from vtkmodules.vtkRenderingCore import (  # noqa: E402
    vtkActor,
    vtkBillboardTextActor3D,
    vtkCellPicker,
    vtkPolyDataMapper,
    vtkRenderer,
    vtkRenderWindow,
    vtkTextActor,
    vtkWindowToImageFilter,
)

from feab.ui.colormaps import COLORMAPS, DEFAULT as DEFAULT_COLORMAP, colormap_rgb  # noqa: E402
from feab.ui.scene import arrow_mesh, auto_scale, legend_entries, legend_range, on_surface, value_filter, reference_point, value_extrema  # noqa: E402

_KEEP = object()          # "leave this legend option as it is" (None means automatic for the range)
PICK_PX = 8.0             # edge and point picking: the largest distance of the click from the curve / point [device pixels]
PICK_BEHIND = 0.02        # ... a curve or point behind the hit surface by more than this share of the model size is hidden


def _cells(rows: np.ndarray) -> vtkCellArray:
    ca = vtkCellArray()
    if len(rows):
        n, w = rows.shape
        conn = np.column_stack([np.full(n, w, dtype=np.int64), rows.astype(np.int64, copy=False)]).ravel()
        ca.ImportLegacyFormat(numpy_to_vtkIdTypeArray(conn, deep=True))        # SetCells is deprecated since VTK 9.6
    return ca


def _vtk_points(coords: np.ndarray) -> vtkPoints:
    pts = vtkPoints()
    c = np.asarray(coords, dtype=np.float64).reshape(-1, 3)
    pts.SetData(numpy_to_vtk(np.ascontiguousarray(c if len(c) else np.zeros((0, 3), np.float64)), deep=True))
    return pts


def _palette(count: int) -> np.ndarray:
    """Distinct uint8 RGB colors via golden-ratio hue stepping."""
    cols = []
    for i in range(max(count, 1)):
        r, g, b = colorsys.hsv_to_rgb((i * 0.61803398875 + 0.58) % 1.0, 0.52, 0.84)
        cols.append([int(255 * r), int(255 * g), int(255 * b)])
    return np.asarray(cols, dtype=np.uint8)


def _direct_colors(pd: vtkPolyData, mapper: vtkPolyDataMapper, rgb: np.ndarray, *, cells: bool) -> None:
    arr = numpy_to_vtk(np.ascontiguousarray(rgb, dtype=np.uint8), deep=True)
    arr.SetName("colors")
    (pd.GetCellData() if cells else pd.GetPointData()).SetScalars(arr)
    mapper.SetScalarModeToUseCellData() if cells else mapper.SetScalarModeToUsePointData()
    mapper.SetColorModeToDirectScalars()
    mapper.ScalarVisibilityOn()


LEGEND_PLACES = {"right": (0.88, 0.22), "left": (0.02, 0.22)}      # lower left corner of the legend card in the view


def _fill_lut(lut: vtkLookupTable, colormap: str, n: int) -> None:
    """The colours of a lookup table: n entries of a colour map (n = the number of bands, 256 = smooth)."""
    rgb = colormap_rgb(colormap, n)
    lut.SetNumberOfTableValues(len(rgb))
    for i, (r, g, b) in enumerate(rgb):
        lut.SetTableValue(i, float(r), float(g), float(b), 1.0)
    lut.Modified()


def _empty_polys() -> vtkCellArray:
    return _cells(np.zeros((0, 3), np.int64))


class VtkScene:
    """Pure VTK scene graph: surface, perimeter edges, face highlight, frame lines, scalar bar, cell picker and the overlays
    of the result view (stale badge, setup markers, min / max markers, undeformed outline, deformation scale, probe)."""

    def __init__(self) -> None:
        self.renderer = vtkRenderer()
        self.renderer.GradientBackgroundOn()
        self.renderer.SetBackground(0.118, 0.133, 0.165)
        self.renderer.SetBackground2(0.169, 0.192, 0.235)

        self.lut = vtkLookupTable()
        _fill_lut(self.lut, DEFAULT_COLORMAP, 256)

        self.scalar_bar = vtkScalarBarActor()
        self.scalar_bar.SetLookupTable(self.lut)
        self.scalar_bar.SetNumberOfLabels(5)
        self.scalar_bar.SetLabelFormat("%.4g")
        self.scalar_bar.SetWidth(0.09)
        self.scalar_bar.SetHeight(0.55)
        self.scalar_bar.SetUnconstrainedFontSize(True)          # fixed sizes: the automatic ones let the title run into the top label
        self.scalar_bar.GetLabelTextProperty().SetFontSize(13)
        self.scalar_bar.GetTitleTextProperty().SetFontSize(14)
        self.scalar_bar.SetVerticalTitleSeparation(14)
        self.scalar_bar.DrawBackgroundOn()                      # a card: a half transparent panel with a frame
        self.scalar_bar.DrawFrameOn()
        self.scalar_bar.GetBackgroundProperty().SetOpacity(0.72)
        self.scalar_bar.SetPosition(*LEGEND_PLACES["right"])
        self.scalar_bar.VisibilityOff()
        self.renderer.AddViewProp(self.scalar_bar)

        self._pts = vtkPoints()
        self._surf_pd, self._edge_pd, self._hl_pd, self._frame_pd = vtkPolyData(), vtkPolyData(), vtkPolyData(), vtkPolyData()
        for pd in (self._surf_pd, self._edge_pd, self._hl_pd):
            pd.SetPoints(self._pts)

        self._surf_map, self._edge_map, self._hl_map, self._frame_map = (
            vtkPolyDataMapper(), vtkPolyDataMapper(), vtkPolyDataMapper(), vtkPolyDataMapper()
        )
        self._surf_map.SetInputData(self._surf_pd)
        self._edge_map.SetInputData(self._edge_pd)
        self._edge_map.SetResolveCoincidentTopologyToPolygonOffset()
        self._edge_map.SetRelativeCoincidentTopologyPolygonOffsetParameters(-0.5, -0.5)
        self._hl_map.SetInputData(self._hl_pd)
        self._hl_map.SetResolveCoincidentTopologyToPolygonOffset()
        self._hl_map.SetRelativeCoincidentTopologyPolygonOffsetParameters(-1.0, -1.0)
        self._frame_map.SetInputData(self._frame_pd)

        self.surf_actor = self._add_actor(self._surf_map)
        self.edge_actor = self._add_actor(self._edge_map, color=(0.14, 0.16, 0.20), line_width=1.0)
        self.hl_actor = self._add_actor(self._hl_map, color=(1.0, 0.72, 0.15), opacity=0.55)
        self.frame_actor = self._add_actor(self._frame_map, color=(0.35, 0.78, 0.98), line_width=3.0)

        # picked geometry curves and points (edge and point selections), drawn on the shared surface points
        self._chl_pd, self._vhl_pd = vtkPolyData(), vtkPolyData()
        self._chl_map, self._vhl_map = vtkPolyDataMapper(), vtkPolyDataMapper()
        for pd, mp in ((self._chl_pd, self._chl_map), (self._vhl_pd, self._vhl_map)):
            pd.SetPoints(self._pts)
            mp.SetInputData(pd)
            mp.SetResolveCoincidentTopologyToPolygonOffset()
            mp.SetRelativeCoincidentTopologyPolygonOffsetParameters(-2.0, -2.0)
        self.chl_actor = self._add_actor(self._chl_map, color=(1.0, 0.45, 0.1), line_width=5.0)
        self.vhl_actor = self._add_actor(self._vhl_map, color=(1.0, 0.45, 0.1))
        self.vhl_actor.GetProperty().SetPointSize(14.0)
        self.vhl_actor.GetProperty().RenderPointsAsSpheresOn()

        self.picker = vtkCellPicker()
        self.picker.SetTolerance(0.005)
        self.picker.InitializePickList()
        self.picker.AddPickList(self.surf_actor)
        self.picker.PickFromListOn()

        self._surf: dict = _empty_surface()

        # legend / result display state
        self.legend_opts: dict = {"range": None, "bands": 0, "minmax": False, "colormap": DEFAULT_COLORMAP, "symmetric": False,
                                  "surface": False, "filter": None, "place": "right"}
        self._cells_shown: np.ndarray | None = None      # triangles drawn under a value filter (None = all)
        self.stale = False
        self.deform_scale = 0.0                 # the factor the shown geometry is deformed with (0 = not deformed)
        self._surf_values: np.ndarray | None = None
        self._surf_title = ""
        self._extrema: dict | None = None
        self._ref_nodes = np.zeros((0, 3))

        # undeformed outline (the element perimeters of the surface on the undeformed nodes)
        self._undef_pd = vtkPolyData()
        self._undef_map = vtkPolyDataMapper()
        self._undef_map.SetInputData(self._undef_pd)
        self.undef_actor = self._add_actor(self._undef_map, color=(0.82, 0.84, 0.90), line_width=1.0, opacity=0.6)
        self.undef_actor.VisibilityOff()

        # min / max markers (points on the surface with a label each)
        self._mm_pd = vtkPolyData()
        self._mm_map = vtkPolyDataMapper()
        self._mm_map.SetInputData(self._mm_pd)
        self.mm_actor = self._add_actor(self._mm_map, color=(1.0, 1.0, 1.0))
        self.mm_actor.GetProperty().SetPointSize(12.0)
        self.mm_actor.GetProperty().RenderPointsAsSpheresOn()
        self.mm_actor.VisibilityOff()
        self._mm_labels = {"min": self._billboard(), "max": self._billboard()}

        # setup markers: coloured faces (shared nodes), arrows, points / lines, legend box
        self._setup_pd, self._arrow_pd, self._extra_pd = vtkPolyData(), vtkPolyData(), vtkPolyData()
        self._setup_pd.SetPoints(self._pts)
        self._setup_map, self._arrow_map, self._extra_map = vtkPolyDataMapper(), vtkPolyDataMapper(), vtkPolyDataMapper()
        for pd, mp in ((self._setup_pd, self._setup_map), (self._arrow_pd, self._arrow_map), (self._extra_pd, self._extra_map)):
            mp.SetInputData(pd)
        self._setup_map.SetResolveCoincidentTopologyToPolygonOffset()
        self._setup_map.SetRelativeCoincidentTopologyPolygonOffsetParameters(-0.75, -0.75)
        self.setup_actor = self._add_actor(self._setup_map)
        self.arrow_actor = self._add_actor(self._arrow_map)
        self.extra_actor = self._add_actor(self._extra_map, line_width=3.0)
        self.extra_actor.GetProperty().SetPointSize(10.0)
        self.extra_actor.GetProperty().RenderPointsAsSpheresOn()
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

        # probe marker and text overlays
        self._probe_pd = vtkPolyData()
        self._probe_map = vtkPolyDataMapper()
        self._probe_map.SetInputData(self._probe_pd)
        self.probe_actor = self._add_actor(self._probe_map, color=(1.0, 1.0, 1.0))
        self.probe_actor.GetProperty().SetPointSize(14.0)
        self.probe_actor.GetProperty().RenderPointsAsSpheresOn()
        self.probe_actor.VisibilityOff()
        self._clip_plane = vtkPlane()
        self._clipped_maps = (self._surf_map, self._edge_map, self._hl_map, self._frame_map, self._setup_map)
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
        self.scalar_bar.GetBackgroundProperty().SetColor(*card)
        self.scalar_bar.GetFrameProperty().SetColor(*edge)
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

    def set_surface(self, surf: dict) -> None:
        self._surf = surf
        self.clear_setup()                                  # faces of the markers refer to the nodes of the old surface
        self.clear_probe()
        self._set_extrema(None)
        self.update_geometry(surf["nodes"])
        self._surf_pd.SetPolys(_cells(surf["triangles"]))
        self._cells_shown = None
        self._edge_pd.SetLines(_cells(surf["edges"]))
        self._undef_pd.SetLines(_cells(surf["edges"]))
        self._hl_pd.SetPolys(_empty_polys())
        self._chl_pd.SetLines(_cells(np.zeros((0, 2), np.int64)))
        self._vhl_pd.SetVerts(_cells(np.zeros((0, 1), np.int64)))

    def update_geometry(self, nodes: np.ndarray, disp: np.ndarray | None = None, scale: float = 0.0, *,
                        label_scale: float | None = None) -> None:
        """Set the node positions: nodes + scale * disp. `label_scale` = the deformation factor shown in the text (an
        animation passes the full factor while the geometry follows a sine of it)."""
        ref = np.asarray(nodes, dtype=np.float64)
        coords = ref
        deformed = disp is not None and bool(scale) and len(ref)
        if deformed:
            coords = ref + float(scale) * np.asarray(disp[:len(ref)], dtype=np.float64)
        arr = numpy_to_vtk(np.ascontiguousarray(coords if len(coords) else np.zeros((0, 3), np.float64)), deep=True)
        self._pts.SetData(arr)
        self._pts.Modified()
        for pd in (self._surf_pd, self._edge_pd, self._hl_pd, self._setup_pd, self._chl_pd, self._vhl_pd):
            pd.Modified()
        self._ref_nodes = ref
        if self.undef_actor.GetVisibility():
            self._refresh_undeformed()
        self.deform_scale = float(scale) if deformed else 0.0
        self._update_scale_text(self.deform_scale if label_scale is None else float(label_scale))
        self._place_extrema()

    def _refresh_undeformed(self) -> None:
        self._undef_pd.SetPoints(_vtk_points(self._ref_nodes))
        self._undef_pd.Modified()

    def set_undeformed(self, show: bool) -> None:
        """Outline (element perimeters) of the undeformed model behind the deformed one."""
        if show:
            self._refresh_undeformed()
        self.undef_actor.SetVisibility(bool(show))

    def set_time_label(self, text: str | None) -> None:
        """Text on top of the view (the output time of a time result); None / empty hides it."""
        self.time_actor.SetVisibility(bool(text))
        if text:
            self.time_actor.SetInput(text)

    def _update_scale_text(self, scale: float) -> None:
        self.scale_actor.SetVisibility(bool(scale))
        if scale:
            self.scale_actor.SetInput(f"Deformation scale: x {scale:.4g}")

    def set_frame(self, frame_data: dict) -> None:
        coords = np.asarray(frame_data["points"], dtype=np.float64)
        self._frame_pd.SetPoints(_vtk_points(coords))
        self._frame_pd.SetLines(_cells(frame_data["segments"]))
        vals = frame_data.get("values")
        if vals is not None and len(vals) == len(coords) and len(vals):
            self._apply_scalars(self._frame_pd, self._frame_map, vals, frame_data.get("field") or "")
        else:
            self._frame_pd.GetPointData().SetScalars(None)
            self._frame_map.ScalarVisibilityOff()

    def set_coloring(self, mode: str, values: np.ndarray | None = None, title: str = "") -> None:
        n_pts = len(self._surf["nodes"])
        if mode == "Result" and values is not None and len(values) == n_pts and n_pts:
            self._surf_values, self._surf_title = np.asarray(values, dtype=np.float64), title
            self._apply_scalars(self._surf_pd, self._surf_map, values, title, surface=True)
            return
        self._surf_values, self._surf_title = None, ""
        self._set_extrema(None)
        self._show_cells(None)
        self._surf_pd.GetPointData().SetScalars(None)
        if not len(self._surf["triangles"]):
            self._surf_pd.GetCellData().SetScalars(None)
            self._surf_map.ScalarVisibilityOff()
            self.scalar_bar.VisibilityOff()
            return
        ids = self._surf["face_id"] if mode == "Face" else self._surf["part_id"]
        uniq, inv = np.unique(ids, return_inverse=True)
        _direct_colors(self._surf_pd, self._surf_map, _palette(len(uniq))[inv], cells=True)
        if not self._frame_pd.GetNumberOfLines() or not self._frame_map.GetScalarVisibility():
            self.scalar_bar.VisibilityOff()

    def show_result(self, view, case: int = 0, field: str = "", step: int = -1, scale_mult: float = 1.0) -> dict:
        """Show a field of a `feab.app.results_api.ResultView` on the surface: the geometry deformed by `scale_mult` x the
        automatic factor (10 % of the diagonal for the largest displacement) and the field coloured with the legend
        options. Returns {'field', 'case', 'step', 'scale', 'range'}."""
        name = field or view.default_field
        nodes = self._surf["nodes"]
        disp = view.displacement(case, step) if view.disp is not None else None
        scale = float(scale_mult) * auto_scale(nodes, disp) if disp is not None else 0.0
        self.update_geometry(nodes, disp, scale)
        vals = view.field(name, case, step)
        self.set_coloring("Result", vals, name)
        return {"field": name, "case": case, "step": view.step_index(step), "scale": scale,
                "range": legend_range(vals, self.legend_opts["range"], self.legend_opts["symmetric"])}

    # ------------------------------------------------------------------------------------------------ legend
    def set_legend(self, *, range=_KEEP, bands=_KEEP, minmax=_KEEP, colormap=_KEEP, symmetric=_KEEP, surface=_KEEP,
                   filter=_KEEP, place=_KEEP) -> None:
        """Colour legend: `range` = (lo, hi) fixed colour scale or None for the data range, `bands` = number of colour
        bands (0 = continuous), `minmax` = markers with labels at the nodes of the smallest and largest value, `colormap`
        = a name of `feab.ui.colormaps.COLORMAPS`, `symmetric` = the data range symmetric about 0, `surface` = the range
        and the min / max of the surface nodes only (what can be seen), `filter` = (lo, hi): only the triangles that reach
        into that value range are drawn (None = all), `place` = where the legend card stands: right, left or hidden."""
        if place is not _KEEP:
            self.legend_opts["place"] = place if place in LEGEND_PLACES or place == "hidden" else "right"
            if place in LEGEND_PLACES:
                self.scalar_bar.SetPosition(*LEGEND_PLACES[place])
        if surface is not _KEEP:
            self.legend_opts["surface"] = bool(surface)
        if filter is not _KEEP:
            self.legend_opts["filter"] = None if filter is None else (float(min(filter)), float(max(filter)))
        if colormap is not _KEEP:
            self.legend_opts["colormap"] = colormap if colormap in COLORMAPS else DEFAULT_COLORMAP
        if symmetric is not _KEEP:
            self.legend_opts["symmetric"] = bool(symmetric)
        if range is not _KEEP:
            self.legend_opts["range"] = None if range is None else (float(min(range)), float(max(range)))
        if bands is not _KEEP:
            self.legend_opts["bands"] = max(int(bands), 0)
        if minmax is not _KEEP:
            self.legend_opts["minmax"] = bool(minmax)
        if self._surf_values is not None:
            self._apply_scalars(self._surf_pd, self._surf_map, self._surf_values, self._surf_title, surface=True)

    def _apply_scalars(self, pd: vtkPolyData, mapper: vtkPolyDataMapper, values: np.ndarray, title: str, *,
                       surface: bool = False) -> None:
        vals = np.asarray(values, dtype=np.float64)
        seen = on_surface(vals, self._surf["triangles"]) if surface and self.legend_opts["surface"] else vals
        lo, hi = legend_range(seen, self.legend_opts["range"], self.legend_opts["symmetric"])
        bands = int(self.legend_opts["bands"])
        _fill_lut(self.lut, self.legend_opts["colormap"], bands if bands >= 2 else 256)
        self.lut.SetTableRange(lo, hi)
        sarr = numpy_to_vtk(np.ascontiguousarray(vals), deep=True)
        sarr.SetName("field")
        pd.GetPointData().SetScalars(sarr)
        pd.GetCellData().SetScalars(None)
        mapper.SetLookupTable(self.lut)
        mapper.SetScalarModeToUsePointData()
        mapper.SetColorModeToMapScalars()
        mapper.SetScalarRange(lo, hi)
        mapper.SetInterpolateScalarsBeforeMapping(1 if bands >= 2 else 0)        # sharp bands need the colour map per pixel
        mapper.ScalarVisibilityOn()
        self.scalar_bar.SetNumberOfLabels(min(bands + 1, 11) if bands >= 2 else 5)
        self.scalar_bar.SetTitle(title)
        self.scalar_bar.SetVisibility(self.legend_opts["place"] != "hidden")
        if surface:
            self._set_extrema(value_extrema(seen) if self.legend_opts["minmax"] else None)
            flt = self.legend_opts["filter"]
            self._show_cells(None if flt is None else value_filter(vals, self._surf["triangles"], *flt))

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
                lab.SetInput(f"{key} {val:.4g} (node {node})")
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
            self.stale_actor.SetInput(text)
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
            self.setup_legend.SetEntry(i, self._legend_symbol, label, tuple(float(c) for c in color))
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

    def highlight_faces(self, face_ids) -> None:
        tris = self._surf["triangles"]
        if not len(tris) or not face_ids:
            self._hl_pd.SetPolys(_empty_polys())
            return
        mask = np.isin(self._surf["face_id"], np.asarray(list(face_ids), dtype=np.int32))
        self._hl_pd.SetPolys(_cells(tris[mask]))

    def highlight_curves(self, curve_ids) -> None:
        """Draw the geometry curves with these numbers thick (the picked edges); [] removes them."""
        seg, cid = self._surf.get("curve_segments"), self._surf.get("curve_id")
        if seg is None or not len(seg) or not len(curve_ids):
            self._chl_pd.SetLines(_cells(np.zeros((0, 2), np.int64)))
            return
        self._chl_pd.SetLines(_cells(seg[np.isin(cid, np.asarray(list(curve_ids), np.int32))]))

    def highlight_vertices(self, vertex_ids) -> None:
        """Mark the geometry points with these numbers (the picked points); [] removes them."""
        vn, vid = self._surf.get("vertex_node"), self._surf.get("vertex_id")
        if vn is None or not len(vn) or not len(vertex_ids):
            self._vhl_pd.SetVerts(_cells(np.zeros((0, 1), np.int64)))
            return
        self._vhl_pd.SetVerts(_cells(vn[np.isin(vid, np.asarray(list(vertex_ids), np.int32))][:, None]))

    def set_edges(self, show: bool) -> None:
        self.edge_actor.SetVisibility(bool(show))

    def set_view(self, orient: str) -> None:
        cam = self.renderer.GetActiveCamera()
        dirs = {"iso": ((1, 1, 1), (0, 0, 1)), "x": ((1, 0, 0), (0, 0, 1)),
                "y": ((0, 1, 0), (0, 0, 1)), "z": ((0, 0, 1), (0, 1, 0))}
        if orient in dirs:
            pos, up = dirs[orient]
            cam.SetFocalPoint(0.0, 0.0, 0.0)
            cam.SetPosition(*pos)
            cam.SetViewUp(*up)
        self.renderer.ResetCamera()
        self.renderer.ResetCameraClippingRange()

    # ------------------------------------------------------------------------------------------------ picking, export
    def pick(self, x: float, y: float) -> tuple[int, str] | None:
        if not len(self._surf["triangles"]):
            return None
        self.picker.Pick(float(x), float(y), 0.0, self.renderer)
        cid = self._triangle(self.picker.GetCellId())
        if cid < 0:
            return None
        pid = int(self._surf["part_id"][cid])
        pnames = self._surf["part_names"]
        return int(self._surf["face_id"][cid]), (pnames[pid] if 0 <= pid < len(pnames) else "")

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
        if not len(self._surf["triangles"]):
            return None
        self.picker.Pick(float(x), float(y), 0.0, self.renderer)
        cid = self._triangle(self.picker.GetCellId())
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
            rw = vtkRenderWindow()
            rw.SetOffScreenRendering(1)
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
    """Qt widget wrapping QVTKRenderWindowInteractor, orientation axes, face picking and the result overlays.

    Signals: `facePicked(face_id, part, shift)`, `edgePicked(curve, shift)`, `vertexPicked(point, shift)` (probe mode off,
    by the pick mode `set_pick_mode`: face | edge | point), `pointProbed(xyz)` (probe mode on: a list [x, y, z] of
    the clicked surface point on the undeformed model, mm). The scene methods used by the application are mirrored here
    with a render call: `set_stale`, `show_setup` / `clear_setup`, `set_legend`, `set_undeformed`, `show_result`,
    `show_probe_label`, `save_screenshot`."""

    facePicked = Signal(int, str, bool)
    edgePicked = Signal(int, bool)
    vertexPicked = Signal(int, bool)
    pointProbed = Signal(object)
    distanceMeasured = Signal(object, object, float)
    PICK_MODES = ("face", "edge", "point")

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.scene = VtkScene()
        self.iren = QVTKRenderWindowInteractor(self)
        rw = self.iren.GetRenderWindow()
        rw.AddRenderer(self.scene.renderer)
        self.iren.SetInteractorStyle(vtkInteractorStyleTrackballCamera())
        self.iren.installEventFilter(self)

        axes = vtkAxesActor()
        self._marker = vtkOrientationMarkerWidget()
        self._marker.SetOrientationMarker(axes)
        self._marker.SetInteractor(self.iren)
        self._marker.SetViewport(0.0, 0.0, 0.18, 0.18)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.iren)
        self._press_pos: QPoint | None = None
        self._initialized = False
        self._probe_mode = False
        self._measure_mode = False
        self._measure_pts: list[list[float]] = []
        self._pick_mode = "face"
        self.last_probe: dict | None = None       # the last click of the probe mode: {'xyz', 'shown', 'cell', 'face'}

    def _ensure_init(self) -> None:
        if self._initialized or QGuiApplication.platformName() == "offscreen":
            return
        self._initialized = True
        self.iren.Initialize()
        self._marker.SetEnabled(1)
        self._marker.InteractiveOff()

    def showEvent(self, event) -> None:
        super().showEvent(event)
        self._ensure_init()
        self.render()

    def render(self) -> None:
        if QGuiApplication.platformName() == "offscreen":
            return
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

    def show_probe_label(self, text: str, xyz=None) -> None:
        """Text line with the values of the last probe and a marker at the clicked point (`last_probe['shown']`, or `xyz` in
        the world coordinates as displayed). Empty text without a marker position removes both."""
        at = xyz if xyz is not None else (self.last_probe or {}).get("shown")
        if at is None:
            self.scene.clear_probe()
            if text:
                self.scene.probe_label.SetInput(text)
                self.scene.probe_label.VisibilityOn()
        else:
            self.scene.set_probe_marker(at, text)
        self.render()

    def set_probe_mode(self, on: bool) -> None:
        """Probe mode: a click on the surface emits `pointProbed` (no face picking). The cursor is a cross."""
        if on and self._measure_mode:
            self.set_measure_mode(False)
        self._probe_mode = bool(on)
        self.iren.setCursor(Qt.CursorShape.CrossCursor if (on or self._measure_mode) else Qt.CursorShape.ArrowCursor)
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
        self.iren.setCursor(Qt.CursorShape.CrossCursor if (on or self._probe_mode) else Qt.CursorShape.ArrowCursor)
        if not on:
            self.scene.clear_probe()
            self.render()

    @property
    def probe_mode(self) -> bool:
        return self._probe_mode

    def set_pick_mode(self, mode: str) -> None:
        """What a click picks outside the probe mode: 'face', 'edge' (a geometry curve) or 'point' (a geometry point)."""
        if mode not in self.PICK_MODES:
            raise ValueError(f"pick mode {mode!r} (face, edge, point)")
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
    def eventFilter(self, obj, event) -> bool:
        if obj is self.iren:
            if event.type() == QEvent.Type.MouseButtonPress and event.button() == Qt.MouseButton.LeftButton:
                self._press_pos = event.position().toPoint()
            elif event.type() == QEvent.Type.MouseButtonRelease and event.button() == Qt.MouseButton.LeftButton:
                if self._press_pos is not None and (event.position().toPoint() - self._press_pos).manhattanLength() <= 4:
                    p = event.position()
                    dpr = self.iren.devicePixelRatioF()
                    x, y = p.x() * dpr, (self.iren.height() - p.y() - 1) * dpr
                    if self._measure_mode:
                        hit = self.scene.pick_point(x, y)
                        if hit is not None:
                            pt = [float(v) for v in hit["xyz"]]
                            if not self._measure_pts:
                                self._measure_pts.append(pt)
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
                        else:
                            face = self.scene.pick(x, y)
                            if face is not None:
                                self.facePicked.emit(face[0], face[1], shift)
                self._press_pos = None
        return super().eventFilter(obj, event)

    def closeEvent(self, event) -> None:
        if self._initialized:
            self._marker.SetEnabled(0)
            self.iren.Finalize()
        super().closeEvent(event)
