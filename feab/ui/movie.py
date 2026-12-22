"""Files of an exported animation: the frames that `ResultAnimation.record` took, as an animated GIF or as numbered PNGs.

- `write_gif(frames, path, fps)`: one palette of 256 colours for all frames (taken from samples of every frame, so the
  colours of the legend do not flicker between frames), endless loop. Needs Pillow (the extra `feab[ui]`).
- `write_png_frames(frames, folder, stem)`: `stem_0001.png` ... (for a video tool, or Pillow is missing); `png_bytes`
  encodes them (Pillow, VTK without it; `write_png`: one image, also the screenshot of the view and the report pictures).

`write_animation(frames, path, fps)` chooses by the suffix: `.gif`, else a folder of PNGs named after the path.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

GIF_COLORS = 256
SAMPLE_ROWS = 64                # rows of every frame that go into the common palette


def _frames(frames) -> list[np.ndarray]:
    out = [np.ascontiguousarray(np.asarray(f, dtype=np.uint8)[:, :, :3]) for f in frames]
    if not out:
        raise ValueError("no frames to write")
    if any(f.shape != out[0].shape for f in out):
        raise ValueError("the frames differ in size")
    return out


def write_gif(frames, path: str | Path, fps: float = 12.0) -> Path:
    """An animated GIF of (h, w, 3) uint8 frames at `fps` frames per second, looping; returns the path."""
    try:
        from PIL import Image
    except ImportError as e:                                  # pragma: no cover - Pillow comes with feab[ui]
        raise RuntimeError("writing a GIF needs Pillow (pip install Pillow); export PNG frames instead") from e
    imgs = _frames(frames)
    h = imgs[0].shape[0]
    rows = np.linspace(0, h - 1, min(SAMPLE_ROWS, h)).astype(int)
    sample = Image.fromarray(np.concatenate([f[rows] for f in imgs], axis=0))
    pal = sample.quantize(colors=GIF_COLORS, method=Image.Quantize.MEDIANCUT)
    seq = [Image.fromarray(f).quantize(palette=pal, dither=Image.Dither.NONE) for f in imgs]
    path = Path(path)
    seq[0].save(path, save_all=True, append_images=seq[1:], duration=max(int(round(1000.0 / max(fps, 0.1))), 20),
                loop=0, optimize=False, disposal=1)
    return path


def png_bytes(image: np.ndarray) -> bytes:
    """One (h, w, 3) uint8 image (top row first) as the bytes of a PNG file, encoded in memory: by Pillow (about 4x faster
    than VTK at the same compression level 5), by VTK without it."""
    f = _frames([image])[0]
    try:
        import io

        from PIL import Image
    except ImportError:                                       # pragma: no cover - Pillow comes with feab[ui]
        pass
    else:
        buf = io.BytesIO()
        Image.fromarray(f).save(buf, "PNG", compress_level=5)
        return buf.getvalue()
    from vtkmodules.util.numpy_support import numpy_to_vtk
    from vtkmodules.vtkCommonDataModel import vtkImageData
    from vtkmodules.vtkIOImage import vtkPNGWriter
    h, w, _ = f.shape
    im = vtkImageData()
    im.SetDimensions(w, h, 1)
    arr = numpy_to_vtk(np.ascontiguousarray(f[::-1].reshape(-1, 3)), deep=True)
    arr.SetNumberOfComponents(3)
    im.GetPointData().SetScalars(arr)
    wr = vtkPNGWriter()
    wr.WriteToMemoryOn()
    wr.SetInputData(im)
    wr.Write()
    return bytes(memoryview(wr.GetResult()))


def write_png(image: np.ndarray, path: str | Path) -> Path:
    """One (h, w, 3) uint8 image (top row first) to a PNG file (`png_bytes`)."""
    path = Path(path)
    path.write_bytes(png_bytes(image))
    return path


def write_png_frames(frames, folder: str | Path, stem: str = "frame") -> list[Path]:
    """Numbered PNG files `stem_0001.png` ... in `folder` (made when missing); returns their paths. Frames of an earlier,
    longer animation of the same name are removed: they would play on after the new ones."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    out = [write_png(f, folder / f"{stem}_{i:04d}.png") for i, f in enumerate(_frames(frames), 1)]
    for old in folder.iterdir():
        n = old.name[len(stem) + 1:-4]
        if old.name == f"{stem}_{n}.png" and len(n) >= 4 and n.isdecimal() and int(n) > len(out):
            old.unlink()
    return out


def write_animation(frames, path: str | Path, fps: float = 12.0) -> Path:
    """`.gif` -> `write_gif`; anything else -> PNG frames in the folder `path` without its suffix. Returns the GIF or the
    folder."""
    path = Path(path)
    if path.suffix.lower() == ".gif":
        return write_gif(frames, path, fps)
    folder = path.with_suffix("")
    write_png_frames(frames, folder, folder.name)
    return folder
