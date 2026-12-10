"""Pictures of the report, rendered offscreen with the viewer's scene (`feab.ui.viewer.VtkScene.save_png`): the model by parts,
the setup (supports blue, loads red) and the result contours with the deformation. Everything here is optional: when the 3D
rendering is not available (no VTK, no OpenGL) `available()` is False and the report goes on without pictures."""
from __future__ import annotations

import threading

import numpy as np

SIZE = (900, 620)
_WINDOW = threading.local()
_SUPPORT_RGB = (0.20, 0.45, 0.95)
_LOAD_RGB = (0.92, 0.18, 0.18)

_scene_cls = None
_why = ""


def _load():
    """The VtkScene class, or None with the reason in `unavailable_reason()`."""
    global _scene_cls, _why
    if _scene_cls is not None or _why:
        return _scene_cls
    try:
        import vtkmodules.vtkRenderingCore as rc
        if not hasattr(rc, "vtkLookupTable"):                   # VTK 9.7 moved the class to vtkCommonCore
            from vtkmodules.vtkCommonCore import vtkLookupTable
            rc.vtkLookupTable = vtkLookupTable
        from feab.ui.viewer import VtkScene
        _scene_cls = VtkScene
    except Exception as e:                                      # noqa: BLE001 - no PySide6 / vtk: the report has no pictures
        _why = f"{type(e).__name__}: {e}"
    return _scene_cls


def available() -> bool:
    return _load() is not None


def unavailable_reason() -> str:
    _load()
    return _why


def _overlay(scene, surf: dict, face_ids: set[int], rgb: tuple, offset: float) -> None:
    """Draw the triangles of the given geometry faces in a colour on top of the surface."""
    from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
    from vtkmodules.vtkCommonCore import vtkPoints
    from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData
    from vtkmodules.vtkRenderingCore import vtkActor, vtkPolyDataMapper
    if not face_ids or not len(surf["triangles"]):
        return
    mask = np.isin(surf["face_id"], np.fromiter(face_ids, np.int32, len(face_ids)))
    tris = surf["triangles"][mask].astype(np.int64)
    if not len(tris):
        return
    pts = vtkPoints()
    pts.SetData(numpy_to_vtk(np.ascontiguousarray(surf["nodes"], dtype=np.float64), deep=True))
    ca = vtkCellArray()
    conn = np.column_stack([np.full(len(tris), 3, np.int64), tris]).ravel()
    arr = numpy_to_vtkIdTypeArray(conn, deep=True)
    if hasattr(ca, "ImportLegacyFormat"):                        # VTK >= 9.4; SetCells(n, array) is deprecated since 9.6
        ca.ImportLegacyFormat(arr)
    else:
        ca.SetCells(len(tris), arr)
    pd = vtkPolyData()
    pd.SetPoints(pts)
    pd.SetPolys(ca)
    mp = vtkPolyDataMapper()
    mp.SetInputData(pd)
    mp.SetResolveCoincidentTopologyToPolygonOffset()
    mp.SetRelativeCoincidentTopologyPolygonOffsetParameters(offset, offset)
    ac = vtkActor()
    ac.SetMapper(mp)
    ac.GetProperty().SetColor(*rgb)
    scene.renderer.AddActor(ac)


def _legend(scene, lines: list[tuple[str, tuple]]) -> None:
    from vtkmodules.vtkRenderingCore import vtkTextActor
    for i, (text, rgb) in enumerate(lines):
        ta = vtkTextActor()
        ta.SetInput(text)
        ta.SetPosition(14, 14 + 24 * i)
        p = ta.GetTextProperty()
        p.SetFontSize(18)
        p.SetColor(*rgb)
        p.BoldOn()
        scene.renderer.AddViewProp(ta)


def _window(size: tuple[int, int]):
    """The offscreen render window of this thread at `size`, kept for the next picture: a new window (and its OpenGL context)
    costs about 0.25 s, a picture in the kept one about 15 ms. Every picture is the first drawing of its scene (a scene
    drawn again in the same window can have some edge pixels one colour level off)."""
    rw = getattr(_WINDOW, "rw", None)
    if rw is None:
        from vtkmodules.vtkRenderingCore import vtkRenderWindow
        rw = _WINDOW.rw = vtkRenderWindow()
        rw.SetOffScreenRendering(1)
    rw.SetSize(*size)
    return rw


def _png(scene, size: tuple[int, int]) -> bytes:
    from feab.ui.movie import png_bytes
    rw = _window(size)
    rw.AddRenderer(scene.renderer)
    try:
        return png_bytes(scene.grab(rw))
    finally:
        rw.RemoveRenderer(scene.renderer)


def _scene(surf: dict, nodes: np.ndarray, disp=None, scale: float = 0.0):
    sc = _load()()
    sc.set_surface(surf)
    sc.update_geometry(nodes, disp, scale)
    sc.set_edges(True)
    return sc


def render_parts(surf: dict, size: tuple[int, int] = SIZE) -> bytes:
    """The model, one colour per part."""
    sc = _scene(surf, surf["nodes"])
    sc.set_coloring("Part")
    sc.set_view("iso")
    return _png(sc, size)


def _look(sc, direction: tuple[float, float, float]) -> None:
    """The camera on the model from a direction (z up), the model fitted in the picture."""
    cam = sc.renderer.GetActiveCamera()
    cam.SetFocalPoint(0.0, 0.0, 0.0)
    cam.SetPosition(*direction)
    cam.SetViewUp(0.0, 0.0, 1.0)
    sc.renderer.ResetCamera()
    sc.renderer.ResetCameraClippingRange()


def render_setup(surf: dict, support_faces: set[int], load_faces: set[int], labels: tuple[str, str],
                 size: tuple[int, int] = SIZE) -> list[bytes]:
    """The model in a neutral grey with the faces of the supports (blue) and of the loads (red), seen from two opposite
    corners, so that a face on the far side shows in one of the pictures (a scene each: a scene drawn again with a turned
    camera in the same render window has some edge pixels one colour level off)."""
    legend = []
    if load_faces:
        legend.append((labels[1], _LOAD_RGB))
    if support_faces:
        legend.append((labels[0], _SUPPORT_RGB))
    both = support_faces & load_faces
    out = []
    for d in ((1.0, 1.0, 1.0), (-1.0, -1.0, -0.8)):
        sc = _scene(surf, surf["nodes"])
        sc.set_coloring("Part")
        try:                                                     # a neutral base: the part colours would hide the overlays
            sc.surf_actor.GetMapper().ScalarVisibilityOff()
            sc.surf_actor.GetProperty().SetColor(0.80, 0.82, 0.85)
        except Exception:                                        # noqa: BLE001 - another scene without these members
            pass
        _overlay(sc, surf, support_faces, _SUPPORT_RGB, -1.0)
        _overlay(sc, surf, load_faces - support_faces, _LOAD_RGB, -1.0)
        if both:
            _overlay(sc, surf, both, (0.8, 0.3, 0.8), -2.0)
        _legend(sc, legend)
        _look(sc, d)
        out.append(_png(sc, size))
    return out


def render_result(surf: dict, nodes: np.ndarray, values: np.ndarray, title: str, disp: np.ndarray | None = None,
                  scale: float = 0.0, size: tuple[int, int] = SIZE) -> bytes:
    """A scalar field (nodal values) on the (deformed) model with a colour bar."""
    sc = _scene(surf, nodes, disp, scale if disp is not None else 0.0)
    sc.set_coloring("Result", np.asarray(values, float), title)
    sc.set_view("iso")
    return _png(sc, size)
