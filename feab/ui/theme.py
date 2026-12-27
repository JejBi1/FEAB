"""The two styles of the window, "light" (default) and "dark" (QSS), and the monochrome SVG icons."""
from __future__ import annotations

import dataclasses as dc
from pathlib import Path

from PySide6.QtCore import QByteArray, QSize, Qt
from PySide6.QtGui import QColor, QIcon, QPainter, QPalette, QPixmap
from PySide6.QtSvg import QSvgRenderer

THEMES = ("light", "dark")
APP_ID = "FEAB.FEAB"            # Windows AppUserModelID: the taskbar shows the icon of FEAB, not that of python.exe
APP_ICON_FILES = tuple(Path(__file__).resolve().parent / "data" / n for n in ("app.ico", "app.png"))   # the FEA Studio icon


def app_icon() -> QIcon:
    """The icon of the application (windows, taskbar): the ICO (sharp 16 ... 128 px) and the PNG (256 px); the same picture
    as FEA Studio (its installer/icons/fea_studio.ico / .png, copied: FEAB imports nothing of FEA Studio). Empty when the
    files are missing."""
    icon = QIcon()
    for p in APP_ICON_FILES:
        if p.is_file():
            icon.addFile(str(p))
    return icon


# Own icon set: outline strokes on a 24 x 24 grid (round caps and joins, no fill), drawn in the colour of the theme by
# `svg_icon`. Every name a button asks for must be a key here (tests/test_ui_icons.py); an unknown name is drawn as "model".
_ICONS: dict[str, str] = {
    # phases and project
    "schematic": '<rect x="3" y="3" width="7" height="6" rx="1.5"/><rect x="14" y="15" width="7" height="6" rx="1.5"/>'
                 '<rect x="14" y="3" width="7" height="6" rx="1.5"/><path d="M10 6h4M6.5 9v6a3 3 0 0 0 3 3H14"/>',
    "model": '<path d="M12 2.5 20.5 7v10L12 21.5 3.5 17V7z"/><path d="M3.5 7 12 11.5 20.5 7M12 11.5v10"/>',
    "assembly": '<path d="M12 3 21 7.5 12 12 3 7.5z"/><path d="M3 12l9 4.5 9-4.5"/><path d="M3 16.5 12 21l9-4.5"/>',
    "setup": '<path d="M12 3v10"/><path d="m8 9 4 4 4-4"/><path d="M4 17h16"/><path d="m6 17-2 3m6-3-2 3m6-3-2 3m6-3-2 3"/>',
    "results": '<rect x="4" y="3" width="5" height="18" rx="1"/><path d="M4 9h5M4 15h5"/><path d="M13 19l3-5 2.5 2L21 8"/>',
    "open": '<path d="M3 18V6a1 1 0 0 1 1-1h5l2 2h7a1 1 0 0 1 1 1v2"/><path d="M3 18l3-8h15l-3 8z"/>',
    "new": '<path d="M14 3H6a1 1 0 0 0-1 1v16a1 1 0 0 0 1 1h12a1 1 0 0 0 1-1V8z"/><path d="M14 3v5h5M12 11v6M9 14h6"/>',
    "save": '<path d="M5 3h11l4 4v13a1 1 0 0 1-1 1H5a1 1 0 0 1-1-1V4a1 1 0 0 1 1-1z"/><path d="M8 3v5h7V3"/>'
            '<rect x="7" y="13" width="10" height="8" rx=".5"/>',
    "step": '<path d="M12 9 19 12.5v6L12 22l-7-3.5v-6z"/><path d="M5 12.5 12 16l7-3.5M12 16v6"/><path d="M12 2v5m-2.5-2.5L12 7l2.5-2.5"/>',
    "add": '<path d="M12 5v14M5 12h14"/>',
    "mesh": '<path d="M3 20 12 4l9 16z"/><path d="M7.5 12h9M12 20l-4.5-8M12 20l4.5-8"/>',
    "check": '<path d="m5 12.5 4.5 4.5L19 7"/>',
    "solve": '<path d="M13 2 4.5 13.5H11L10 22l8.5-11.5H12z"/>',
    "report": '<path d="M14 3H6a1 1 0 0 0-1 1v16a1 1 0 0 0 1 1h12a1 1 0 0 0 1-1V8z"/><path d="M14 3v5h5M9 18v-3m3 3v-6m3 6v-2"/>',
    "calc": '<rect x="5" y="2.5" width="14" height="19" rx="2"/><path d="M8 6.5h8"/>'
            '<path d="M8.5 11h.01M12 11h.01M15.5 11h.01M8.5 14.5h.01M12 14.5h.01M15.5 14.5h.01M8.5 18h.01M12 18h.01M15.5 18h.01"/>',
    "export": '<path d="M12 15V3M7.5 7.5 12 3l4.5 4.5"/><path d="M4 14v5a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2v-5"/>',
    "popout": '<path d="M14 4h6v6M20 4l-9 9"/><path d="M18 14v5a1 1 0 0 1-1 1H5a1 1 0 0 1-1-1V7a1 1 0 0 1 1-1h5"/>',
    "replace": '<path d="M20 11a8 8 0 0 0-14.3-4.9L4 8"/><path d="M4 3v5h5"/><path d="M4 13a8 8 0 0 0 14.3 4.9L20 16"/>'
               '<path d="M20 21v-5h-5"/>',
    # the view
    "fit": '<path d="M3 8V4a1 1 0 0 1 1-1h4m8 0h4a1 1 0 0 1 1 1v4m0 8v4a1 1 0 0 1-1 1h-4m-8 0H4a1 1 0 0 1-1-1v-4"/>'
           '<rect x="8" y="8" width="8" height="8" rx="1"/>',
    "probe": '<circle cx="12" cy="12" r="6"/><circle cx="12" cy="12" r="1.5"/><path d="M12 2v4m0 12v4M2 12h4m12 0h4"/>',
    "measure": '<path d="M3 16.5 16.5 3 21 7.5 7.5 21z"/><path d="m7 12.5 2 2m1-5 2 2m1-5 2 2"/>',
    "section": '<path d="M12 3 20 7.5v9L12 21l-8-4.5v-9z"/><path d="M2 15 22 9" stroke-dasharray="3 2.5"/>',
    # the animation
    "play": '<path d="M7 4.6v14.8a.6.6 0 0 0 .9.5l11.2-7.4a.6.6 0 0 0 0-1L7.9 4.1a.6.6 0 0 0-.9.5z"/>',
    "first": '<path d="M6 5v14"/><path d="M18 5.5 9 12l9 6.5z"/>',
    "prev": '<path d="m15 5-7 7 7 7"/>',
    "next": '<path d="m9 5 7 7-7 7"/>',
    "last": '<path d="M18 5v14"/><path d="M6 5.5 15 12l-9 6.5z"/>',
    "loop": '<path d="m17 2.5 3 3-3 3"/><path d="M4 11.5v-2a4 4 0 0 1 4-4h12"/><path d="m7 21.5-3-3 3-3"/>'
            '<path d="M20 12.5v2a4 4 0 0 1-4 4H4"/>',
    "film": '<rect x="3" y="5" width="18" height="14" rx="2"/><path d="M7 5v14M17 5v14M3 9.5h4m-4 5h4m10-5h4m-4 5h4"/>',
    "camera": '<path d="M4 7h3l2-3h6l2 3h3a1 1 0 0 1 1 1v11a1 1 0 0 1-1 1H4a1 1 0 0 1-1-1V8a1 1 0 0 1 1-1z"/>'
              '<circle cx="12" cy="13" r="4"/>',
    "table": '<rect x="3" y="4" width="18" height="16" rx="1"/><path d="M3 9h18M3 14.5h18M9 4v16m6-16v16"/>',
    "compare": '<rect x="3" y="4" width="18" height="16" rx="1"/><path d="M12 4v16"/><path d="m6 10 2 2-2 2m12-4-2 2 2 2"/>',
    "filter": '<path d="M3 4h18l-7 8.5V19l-4 2v-8.5z"/>',
    "csys": '<path d="M5 19V5m0 14h14M5 19l9-6"/><path d="m3 7 2-2 2 2m10 10 2 2-2 2"/>',
    # result tools and assessments
    "hotspot": '<path d="M12 3c1 4 5 5.5 5 10a5 5 0 0 1-10 0c0-2.5 1.5-4 2.5-5 .5 2 1.5 3 2.5 3 0-3-1-5 0-8z"/>',
    "path": '<circle cx="5" cy="19" r="2"/><circle cx="19" cy="5" r="2"/><path d="M6.4 17.6 17.6 6.4" stroke-dasharray="2.5 2.5"/>',
    "cut": '<path d="M4 8h16v8H4z"/><path d="M12 2v6m0 8v6"/><path d="m9.5 4.5 2.5-2.5 2.5 2.5m-5 15 2.5 2.5 2.5-2.5"/>',
    "estimate": '<path d="M12 3 22 20H2z"/><path d="M12 10v4m0 3h.01"/>',
    "refine": '<rect x="3" y="3" width="18" height="18" rx="1"/><path d="M12 3v18M3 12h18m-13.5 0v9M3 16.5h9"/>',
    "convergence": '<path d="M3 20h18M3 4v16"/><path d="M5 18c3-9 7-11 15-11"/><path d="M5 7h15" stroke-dasharray="2 2.5"/>',
    "margin": '<path d="M12 3 20 6v6c0 4.5-3.5 8-8 9-4.5-1-8-4.5-8-9V6z"/><path d="m8.5 12 2.5 2.5 4.5-5"/>',
    "plasticity": '<path d="M3 21V3m0 18h18"/><path d="M3 21 9 9c3-2 7-2.5 12-2.5"/>',
    "combine": '<path d="M18 4H6l7 8-7 8h12"/>',
    "envelope": '<path d="M3 8c4-4 8 2 12-1s4-2 6-2M3 16c4 4 8-2 12 1s4 2 6 2"/><path d="M3 12h18" stroke-dasharray="2 2.5"/>',
    "bolt": '<path d="M7 3h10l2 3.5-2 3.5H7L5 6.5z"/><path d="M9 10v11h6V10m-6 3.5h6M9 17h6"/>',
    "weld": '<path d="M3 20h18M10 20V5"/><path d="M10 20v-6l6 6z"/>',
    "steel": '<path d="M5 4h14M5 20h14M12 4v16"/>',
    "sine": '<path d="M2 12c2.7-8 5.3-8 8 0s5.3 8 8 0c1-3 2.5-4 4-4"/>',
    # analytic calculators
    "beam": '<path d="M2 11h20"/><path d="m5 11-2.5 4h5zm14 0-2.5 4h5z"/><path d="M12 2v5.5m-2-2 2 2 2-2"/>',
    "cbeam": '<path d="M1 11h22"/><path d="m4 11-2 3.5h4zm8 0-2 3.5h4zm8 0-2 3.5h4z"/><path d="M8 4v4m8-4v4"/>',
    "curved": '<path d="M3 21A15 15 0 0 1 21 5"/><path d="M8 21A10 10 0 0 1 21 10"/>',
    "ring": '<circle cx="12" cy="12" r="6.5"/><path d="M12 1v3.5m-2-2 2 2 2-2M12 23v-3.5m-2 2 2-2 2 2"/>',
    "torsion": '<path d="M2 12h13"/><rect x="15" y="8.5" width="6" height="7" rx="1"/><path d="M9 6.5a5.5 5.5 0 1 0 0 11"/>'
               '<path d="m7 15.5 2 2-2 2"/>',
    "column": '<path d="M7 3h10M7 21h10"/><path d="M12 3c3 4 3 14 0 18"/><path d="M12 3v18" stroke-dasharray="2 2"/>',
    "boltgroup": '<rect x="3" y="3" width="18" height="18" rx="2"/><circle cx="8" cy="8" r="2"/><circle cx="16" cy="8" r="2"/>'
                 '<circle cx="8" cy="16" r="2"/><circle cx="16" cy="16" r="2"/>',
    "lap": '<path d="M2 8.5h13v3.5H2zM9 12h13v3.5H9z"/><path d="M5 6.5 2 10m19 7.5-3-3.5"/>',
    "pressfit": '<circle cx="12" cy="12" r="9"/><circle cx="12" cy="12" r="4.5"/><path d="M12 4.5v3m0 9v3m-7.5-7.5h3m9 0h3"/>',
    "snap": '<path d="M3 21h5V6h7l5 5h-7"/><path d="M8 11.5h3"/>',
    "plate": '<path d="M2 16 8 10h14l-6 6z"/><path d="M14 2v6m-2-2 2 2 2-2"/>',
    "damping": '<path d="M2 12c1.5-8 3-8 4.5 0s3 6 4.5 0 2.5-4 3.5 0 2 2.5 3 0 1.5-1.5 4.5 0"/>',
    "friction": '<path d="M2 20 22 8v12z"/><path d="m7 15.5 6-3.6 2.2 3.6-6 3.6z" transform="translate(0 -3.5)"/>',
    "spring": '<path d="M12 1.5v3l-5.5 2 11 3-11 3 11 3-11 3 5.5 2v3"/>',
    "key": '<circle cx="12" cy="13" r="9"/><circle cx="12" cy="13" r="5"/><rect x="10" y="6" width="4" height="4" rx=".5"/>',
    "pin": '<path d="M3 7h7v10H3M21 7h-7v10h7"/><path d="M10 9.5h4m-4 5h4"/><rect x="6" y="11" width="12" height="2" rx="1"/>',
    "rivet": '<path d="M2 8h14v4H2zM8 12h14v4H8z"/><path d="M10.5 6.5a1.5 1.5 0 0 1 3 0v11a1.5 1.5 0 0 1-3 0z"/>',
    "flange": '<path d="M4 3v18M10 3v18M14 3v18M20 3v18"/><path d="M4 3h6M4 21h6M14 3h6M14 21h6"/><path d="M10 8h4m-4 8h4"/>'
              '<path d="M2 12h20" stroke-dasharray="2 2"/>',
    "sn": '<path d="M3 3v18h18"/><path d="M6 6c3 1 5 4 8 8h7"/><path d="M14 14v7" stroke-dasharray="2 2"/>',
    "hardness": '<path d="M12 2v6m-4 0h8l-4 6z"/><path d="M3 16h18v5H3z"/><path d="M10 16l2-2 2 2"/>',
    "shaft": '<path d="M2 10h5V8h10v2h5v4h-5v2H7v-2H2z"/><path d="M7 8v8m10-8v8"/>',
    "rotor": '<path d="M2 12h20"/><ellipse cx="9" cy="12" rx="1.6" ry="6"/><ellipse cx="15" cy="12" rx="1.6" ry="6"/>'
             '<path d="M19 6a6 6 0 0 1 0 12"/><path d="m17.5 17.5 1.5.5-.5 1.5"/>',
    "crack": '<path d="M3 4h18v16H3z"/><path d="m3 12 5-1 2 2 3-3 2 1"/>',
    "bearing": '<circle cx="12" cy="12" r="9.5"/><circle cx="12" cy="12" r="4"/><circle cx="12" cy="4.8" r="1.6"/>'
               '<circle cx="12" cy="19.2" r="1.6"/><circle cx="4.8" cy="12" r="1.6"/><circle cx="19.2" cy="12" r="1.6"/>',
}
ICON_NAMES = frozenset(_ICONS)


def bar_icon_px(ribbon_px: int) -> int:
    """px of the icons of the toolbars, the view header and the animation bar for a ribbon icon size."""
    return max(14, round(0.8 * ribbon_px))


@dc.dataclass(frozen=True)
class Sizes:
    """px of the icons and buttons of the window (View > Icon size)."""
    icon: int = 22                        # icons of the ribbon
    bar_icon: int = 18                    # icons of all other buttons
    height: int = 26                      # buttons and fields; a higher icon or text needs more
    side: int = 8                         # left and right of the text of a button
    ribbon_width: int = 54                # least width of a ribbon button; a longer label needs more
    beside: bool = False                  # the low ribbon: labels beside the icons, no group captions


SIZES = {"small": Sizes(16, bar_icon_px(16), 22, 5, 40), "medium": Sizes(), "large": Sizes(32, bar_icon_px(32), 34, 8, 54)}
SIZE_LIMITS = {"icon": (12, 48), "bar_icon": (10, 40), "height": (18, 48), "side": (2, 24), "ribbon_width": (24, 160)}


def read_sizes(values: object) -> Sizes:
    """Sizes from the saved settings: a missing or wrong value takes its default, a number out of the limits the limit."""
    values = values if isinstance(values, dict) else {}
    out = {}
    for key, (lo, hi) in SIZE_LIMITS.items():
        v = values.get(key)
        if isinstance(v, (int, float)) and not isinstance(v, bool) and v == v:
            out[key] = int(min(max(v, lo), hi))
    return Sizes(beside=values.get("beside") is True, **out)


def ribbon_height(s: Sizes) -> int:
    """px of the ribbon: the icon and what stands around it (label, group caption, scroll bar of a narrow window)."""
    return max(s.icon, 16) + RIBBON_LOW if s.beside else s.icon + RIBBON_TEXT


RIBBON_TEXT = 56                # px of the ribbon besides its icons (label, group caption, scroll bar)
RIBBON_LOW = 22                 # px of the low ribbon besides its icons (padding, scroll bar)


_PALETTES = {
    "light": {
        "axis_x": "#c62828",             # the axes in the forms: red, green, blue as the axes in the corner of the view
        "axis_y": "#2e7d32",
        "axis_z": "#1565c0",
        "chrome": "#e6e8eb",
        "panel": "#f7f8fa",
        "head": "#eceef1",
        "input": "#ffffff",
        "border": "#b8bfc9",
        "border_soft": "#dfe3e8",
        "text": "#111827",
        "muted": "#4b5563",
        "ribbon_text": "#2d3748",        # labels of the ribbon buttons: a touch softer than the text
        "caption": "#8b95a5",            # group captions of the ribbon: small, quiet
        "ribbon_icon": "#2f5f98",        # icons of the ribbon: a muted engineering blue, set off from the labels
        "sel_bg": "#2b6cb0",
        "sel_fg": "#ffffff",
        "link": "#1d5fa8",               # a number in a table that a click shows in the model
        "accent": "#d97706",
        "btn_bg": "#ffffff",
        "btn_hover": "#eef2f7",
        "btn_border": "#b5bcc7",
        "icon": "#1f2937",
    },
    "dark": {
        "axis_x": "#ff7070",
        "axis_y": "#5fd068",
        "axis_z": "#6ea8fe",
        "chrome": "#1b1d22",
        "panel": "#23262d",
        "head": "#2b2f38",
        "input": "#16181d",
        "border": "#3f4654",
        "border_soft": "#2f343f",
        "text": "#eef1f5",
        "muted": "#aeb6c4",
        "ribbon_text": "#cfd5de",
        "caption": "#737d8e",
        "ribbon_icon": "#8fb3e3",
        "sel_bg": "#2b6cb0",
        "sel_fg": "#ffffff",
        "link": "#8fb8f5",
        "accent": "#f59e0b",
        "btn_bg": "#2f343e",
        "btn_hover": "#3a404c",
        "btn_border": "#4a5262",
        "icon": "#e5e7eb",
    },
}


def palette(name: str = "light") -> dict:
    return _PALETTES.get(name, _PALETTES["light"])


def qt_palette(name: str = "light") -> QPalette:
    """Explicit QPalette so OS dark mode never leaks white text into the light theme (or vice versa)."""
    c = palette(name)
    pal = QPalette()
    for role, key in (
        (QPalette.ColorRole.Window, "panel"),
        (QPalette.ColorRole.WindowText, "text"),
        (QPalette.ColorRole.Base, "input"),
        (QPalette.ColorRole.AlternateBase, "head"),
        (QPalette.ColorRole.Text, "text"),
        (QPalette.ColorRole.Button, "btn_bg"),
        (QPalette.ColorRole.ButtonText, "text"),
        (QPalette.ColorRole.Highlight, "sel_bg"),
        (QPalette.ColorRole.HighlightedText, "sel_fg"),
        (QPalette.ColorRole.ToolTipBase, "input"),
        (QPalette.ColorRole.ToolTipText, "text"),
        (QPalette.ColorRole.PlaceholderText, "muted"),
        (QPalette.ColorRole.Link, "link"),
    ):
        pal.setColor(role, QColor(c[key]))
    pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Text, QColor(c["muted"]))
    pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.ButtonText, QColor(c["muted"]))
    return pal


ICON_STROKE = 1.75          # line width on the 24-unit grid (1.2 px at 16 px, 1.75 px at 24 px)


def icon_svg(name: str, color: str = "#1f2937") -> str:
    """The SVG document of an icon of `_ICONS` in one colour."""
    body = _ICONS.get(name, _ICONS["model"])
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" fill="none" stroke="{color}" '
            f'stroke-width="{ICON_STROKE}" stroke-linecap="round" stroke-linejoin="round">{body}</svg>')


def svg_icon(name: str, color: str = "#1f2937", size: int = 16) -> QIcon:
    """Render a monochrome SVG icon from `_ICONS` into a crisp QIcon: the size asked for and twice it (high-DPI screens)."""
    renderer = QSvgRenderer(QByteArray(icon_svg(name, color).encode("utf-8")))
    icon = QIcon()
    for px in (size, 2 * size):
        pm = QPixmap(QSize(px, px))
        pm.fill(Qt.GlobalColor.transparent)
        p = QPainter(pm)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        renderer.render(p)
        p.end()
        icon.addPixmap(pm)
    return icon


CHEVRONS = {"up": "m6 15 6-6 6 6", "down": "m6 9 6 6 6-6"}


def arrow_files(name: str = "light") -> dict[str, str]:
    """Chevron images (SVG files in the cache folder: a style sheet takes images only by path) for the spin boxes and the
    combo boxes of a theme: up, down and their disabled forms up_off, down_off. Paths with '/' as Qt wants them."""
    from PySide6.QtCore import QStandardPaths
    c = palette(name)
    folder = Path(QStandardPaths.writableLocation(QStandardPaths.StandardLocation.CacheLocation) or ".") / "feab-arrows"
    folder.mkdir(parents=True, exist_ok=True)
    out = {}
    for key, color in (("", c["icon"]), ("_off", c["muted"])):
        for d, path in CHEVRONS.items():
            f = folder / f"{name}_{d}{key}.svg"
            svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" fill="none" stroke="{color}" '
                   f'stroke-width="3" stroke-linecap="round" stroke-linejoin="round"><path d="{path}"/></svg>')
            if not f.is_file() or f.read_text(encoding="utf-8") != svg:
                f.write_text(svg, encoding="utf-8")
            out[d + key] = f.as_posix()
    return out


def stylesheet(name: str = "light", sizes: Sizes = Sizes()) -> str:
    c = palette(name)
    side = sizes.side
    pad = min(max((sizes.height - 18) // 2, 0), 3)              # px over and under the text of a button (2 px = its border)
    button_h, field_h = sizes.height - 2 - 2 * pad, sizes.height - 2 - 2 * min(pad, 2)
    arrows = arrow_files(name)
    return f"""
QMainWindow, QDialog, QWidget {{
    background: {c["panel"]};
    color: {c["text"]};
}}
QLabel, QCheckBox, QRadioButton, QGroupBox {{
    background: transparent;
    color: {c["text"]};
}}
QLabel[axis="x"], QLabel[axis="y"], QLabel[axis="z"] {{
    font-weight: 700;
}}
QLabel[axis="x"] {{
    color: {c["axis_x"]};
}}
QLabel[axis="y"] {{
    color: {c["axis_y"]};
}}
QLabel[axis="z"] {{
    color: {c["axis_z"]};
}}
QLabel[axis]:disabled {{
    color: {c["caption"]};
}}
QCheckBox::indicator, QGroupBox::indicator {{
    width: 14px;
    height: 14px;
    border: 1px solid {c["btn_border"]};
    border-radius: 2px;
    background: {c["input"]};
}}
QCheckBox::indicator:hover, QGroupBox::indicator:hover {{
    border-color: {c["sel_bg"]};
}}
QCheckBox::indicator:checked, QGroupBox::indicator:checked {{
    background: {c["sel_bg"]};
    border-color: {c["sel_bg"]};
}}
QMenuBar {{
    background: {c["chrome"]};
    color: {c["text"]};
    border-bottom: 1px solid {c["border"]};
    padding: 2px 4px;
}}
QMenuBar::item {{
    background: transparent;
    color: {c["text"]};
    padding: 3px 8px;
}}
QMenuBar::item:selected {{
    background: {c["sel_bg"]};
    color: {c["sel_fg"]};
}}
QMenu {{
    background: {c["panel"]};
    color: {c["text"]};
    border: 1px solid {c["border"]};
}}
QMenu::item {{
    color: {c["text"]};
    padding: 4px 18px;
}}
QMenu::item:selected {{
    background: {c["sel_bg"]};
    color: {c["sel_fg"]};
}}
QToolBar {{
    background: {c["head"]};
    border-bottom: 1px solid {c["border"]};
    spacing: 2px;
    padding: 2px 4px;
}}
QToolBar QToolButton {{
    padding: 2px 5px;
}}
QToolButton, QPushButton {{
    background: {c["btn_bg"]};
    color: {c["text"]};
    border: 1px solid {c["btn_border"]};
    border-radius: 3px;
    padding: {pad}px {side}px;
    min-height: {button_h}px;
}}
QToolButton:hover, QPushButton:hover {{
    background: {c["btn_hover"]};
    border-color: {c["sel_bg"]};
}}
QToolButton:checked, QPushButton:checked {{
    background: {c["sel_bg"]};
    color: {c["sel_fg"]};
    border-color: {c["sel_bg"]};
}}
QToolButton:disabled, QPushButton:disabled {{
    background: {c["panel"]};
    color: {c["caption"]};
    border-color: {c["border_soft"]};
}}
QPushButton#primaryAction, QToolButton#primaryAction {{
    background: {c["sel_bg"]};
    color: {c["sel_fg"]};
    border: 1px solid {c["sel_bg"]};
    font-weight: 600;
}}
QWidget#phaseBar {{
    background: {c["chrome"]};
    border-bottom: 1px solid {c["border"]};
}}
QPushButton#phaseTab {{
    background: transparent;
    border: none;
    border-bottom: 2px solid transparent;
    border-radius: 0px;
    padding: {pad + 2}px {side + 2}px;
    color: {c["muted"]};
}}
QPushButton#phaseTab:hover {{
    color: {c["text"]};
}}
QPushButton#phaseTab:checked {{
    background: {c["panel"]};
    color: {c["text"]};
    border-bottom: 2px solid {c["accent"]};
    font-weight: 600;
}}
QWidget#vpHeader {{
    background: {c["head"]};
    border-bottom: 1px solid {c["border"]};
}}
QScrollArea#ribbonArea, QWidget#ribbon {{
    background: {c["chrome"]};
    border-bottom: 1px solid {c["border"]};
}}
QToolButton#ribbonBtn {{
    background: transparent;
    border: 1px solid transparent;
    border-radius: 4px;
    padding: 2px 3px;
    font-size: 8pt;
    color: {c["ribbon_text"]};
}}
QToolButton#ribbonBtn:hover {{
    background: {c["btn_bg"]};
    border-color: {c["border_soft"]};
    color: {c["text"]};
}}
QToolButton#ribbonBtn:pressed {{
    background: {c["btn_hover"]};
    border-color: {c["sel_bg"]};
}}
QToolButton#ribbonBtn:checked {{
    background: {c["sel_bg"]};
    color: {c["sel_fg"]};
}}
QToolButton#ribbonBtn:disabled {{
    color: {c["muted"]};
}}
QLabel#ribbonCaption {{
    color: {c["caption"]};
    font-size: 6.5pt;
    font-weight: 600;
    letter-spacing: 1.5px;
    padding-bottom: 1px;
}}
QWidget#startPage {{
    background: {c["chrome"]};
}}
QLabel#startTitle {{
    font-size: 26pt;
    font-weight: 700;
    color: {c["sel_bg"]};
}}
QLabel#startSub, QLabel#startCardText {{
    color: {c["muted"]};
}}
QPushButton#startAction {{
    text-align: left;
    padding: 8px 12px;
    font-size: 10pt;
}}
QFrame#startCard {{
    background: {c["panel"]};
    border: 1px solid {c["border_soft"]};
    border-radius: 8px;
}}
QFrame#startCard:hover {{
    border-color: {c["sel_bg"]};
}}
QToolButton#startPicture {{
    border: none;
    background: transparent;
}}
QLabel#startCardTitle {{
    font-weight: 600;
    font-size: 10pt;
}}
QLabel#startCardTags {{
    color: {c["caption"]};
    font-size: 8pt;
}}
QFrame#ribbonSep {{
    color: {c["border_soft"]};
}}
QMainWindow::separator {{
    background: {c["border_soft"]};
    width: 5px;
    height: 5px;
}}
QMainWindow::separator:hover {{
    background: {c["sel_bg"]};
}}
QDockWidget {{
    color: {c["text"]};
    border: 1px solid {c["border"]};
}}
QTreeWidget, QTableWidget, QPlainTextEdit, QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox, QAbstractItemView {{
    background: {c["input"]};
    color: {c["text"]};
    border: 1px solid {c["border"]};
    selection-background-color: {c["sel_bg"]};
    selection-color: {c["sel_fg"]};
}}
QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox {{
    border-radius: 4px;
    padding: {min(pad, 2)}px 4px;
    min-height: {field_h}px;
}}
QLineEdit:focus, QComboBox:focus, QSpinBox:focus, QDoubleSpinBox:focus {{
    border-color: {c["sel_bg"]};
}}
QLineEdit:disabled, QComboBox:disabled, QSpinBox:disabled, QDoubleSpinBox:disabled, QAbstractItemView:disabled {{
    background: {c["panel"]};
    color: {c["caption"]};
    border-color: {c["border_soft"]};
}}
QSpinBox, QDoubleSpinBox {{
    padding-right: 22px;
}}
QSpinBox::up-button, QDoubleSpinBox::up-button, QSpinBox::down-button, QDoubleSpinBox::down-button {{
    subcontrol-origin: border;
    width: 20px;
    border: none;
    border-left: 1px solid {c["border_soft"]};
    background: transparent;
}}
QSpinBox::up-button, QDoubleSpinBox::up-button {{
    subcontrol-position: top right;
    border-top-right-radius: 4px;
}}
QSpinBox::down-button, QDoubleSpinBox::down-button {{
    subcontrol-position: bottom right;
    border-bottom-right-radius: 4px;
}}
QSpinBox::up-button:hover, QDoubleSpinBox::up-button:hover, QSpinBox::down-button:hover, QDoubleSpinBox::down-button:hover {{
    background: {c["btn_hover"]};
}}
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow {{
    image: url("{arrows["up"]}");
    width: 11px;
    height: 11px;
}}
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow {{
    image: url("{arrows["down"]}");
    width: 11px;
    height: 11px;
}}
QSpinBox::up-arrow:disabled, QDoubleSpinBox::up-arrow:disabled {{
    image: url("{arrows["up_off"]}");
}}
QSpinBox::down-arrow:disabled, QDoubleSpinBox::down-arrow:disabled {{
    image: url("{arrows["down_off"]}");
}}
QComboBox {{
    padding-right: 22px;
}}
QComboBox::drop-down {{
    subcontrol-origin: padding;
    subcontrol-position: top right;
    width: 20px;
    border: none;
}}
QComboBox::down-arrow {{
    image: url("{arrows["down"]}");
    width: 10px;
    height: 10px;
}}
QComboBox::down-arrow:disabled {{
    image: url("{arrows["down_off"]}");
}}
QComboBox QAbstractItemView {{
    background: {c["input"]};
    color: {c["text"]};
    border: 1px solid {c["border"]};
    selection-background-color: {c["sel_bg"]};
    selection-color: {c["sel_fg"]};
}}
QHeaderView::section {{
    background: {c["head"]};
    color: {c["muted"]};
    border: none;
    border-right: 1px solid {c["border_soft"]};
    border-bottom: 1px solid {c["border"]};
    padding: 3px 6px;
    font-weight: 600;
}}
QTabWidget::pane {{
    border: 1px solid {c["border"]};
    background: {c["panel"]};
}}
QTabBar::tab {{
    background: {c["head"]};
    color: {c["muted"]};
    border: 1px solid {c["border"]};
    border-bottom: none;
    padding: {pad + 1}px {side + 2}px;
    margin-right: 2px;
}}
QTabBar::tab:selected {{
    background: {c["panel"]};
    color: {c["text"]};
    border-top: 2px solid {c["accent"]};
    font-weight: 600;
}}
QStatusBar {{
    background: {c["chrome"]};
    color: {c["muted"]};
    border-top: 1px solid {c["border"]};
}}
QScrollBar:vertical {{
    background: {c["chrome"]};
    width: 10px;
    margin: 0px;
}}
QScrollBar::handle:vertical {{
    background: {c["btn_border"]};
    min-height: 24px;
    border-radius: 3px;
    margin: 2px;
}}
QScrollBar::handle:vertical:hover {{
    background: {c["sel_bg"]};
}}
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {{
    height: 0px;
}}
QScrollBar::add-page:vertical, QScrollBar::sub-page:vertical {{
    background: none;
}}
QScrollBar:horizontal {{
    background: {c["chrome"]};
    height: 10px;
    margin: 0px;
}}
QScrollBar::handle:horizontal {{
    background: {c["btn_border"]};
    min-width: 24px;
    border-radius: 3px;
    margin: 2px;
}}
QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal {{
    width: 0px;
}}
QScrollBar::add-page:horizontal, QScrollBar::sub-page:horizontal {{
    background: none;
}}
"""
