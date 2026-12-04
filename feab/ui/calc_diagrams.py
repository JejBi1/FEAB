"""Engineering SVG schematics for the analytic calculators (`CalculatorDialog`)."""
from __future__ import annotations

from PySide6.QtCore import QByteArray, QSize, Qt
from PySide6.QtGui import QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer

from feab.ui.theme import palette

# Each entry returns SVG body inside viewBox="0 0 360 120" using {fg}, {mut}, {acc}, {load}.
_BODIES: dict[str, str] = {
    "beam": (
        '<line x1="40" y1="62" x2="310" y2="62" stroke="{fg}" stroke-width="4"/>'
        '<polygon points="40,64 30,84 50,84" fill="none" stroke="{acc}" stroke-width="1.8"/>'
        '<polygon points="310,64 300,84 320,84" fill="none" stroke="{acc}" stroke-width="1.8"/>'
        '<line x1="175" y1="22" x2="175" y2="56" stroke="{load}" stroke-width="2.2"/>'
        '<polygon points="175,60 170,50 180,50" fill="{load}"/>'
        '<text x="182" y="34" fill="{load}" font-size="11">F, q, M</text>'
        '<text x="170" y="96" fill="{mut}" font-size="11">L</text>'
    ),
    "continuous_beam": (
        '<line x1="30" y1="62" x2="330" y2="62" stroke="{fg}" stroke-width="4"/>'
        '<polygon points="30,64 22,82 38,82" fill="none" stroke="{acc}" stroke-width="1.6"/>'
        '<polygon points="130,64 122,82 138,82" fill="none" stroke="{acc}" stroke-width="1.6"/>'
        '<polygon points="230,64 222,82 238,82" fill="none" stroke="{acc}" stroke-width="1.6"/>'
        '<polygon points="330,64 322,82 338,82" fill="none" stroke="{acc}" stroke-width="1.6"/>'
        '<text x="72" y="98" fill="{mut}" font-size="10">L₁</text>'
        '<text x="172" y="98" fill="{mut}" font-size="10">L₂</text>'
        '<text x="272" y="98" fill="{mut}" font-size="10">L₃</text>'
    ),
    "curved_beam": (
        '<path d="M 80 95 A 95 95 0 0 1 260 45" fill="none" stroke="{fg}" stroke-width="16" opacity="0.25"/>'
        '<path d="M 80 95 A 95 95 0 0 1 260 45" fill="none" stroke="{fg}" stroke-width="2" stroke-dasharray="5,3"/>'
        '<text x="160" y="96" fill="{mut}" font-size="11">R_c, r_i, r_o</text>'
        '<text x="258" y="38" fill="{load}" font-size="11">M, N</text>'
    ),
    "column": (
        '<line x1="180" y1="22" x2="180" y2="100" stroke="{fg}" stroke-width="4"/>'
        '<path d="M 180 22 Q 198 61 180 100" fill="none" stroke="{acc}" stroke-width="1.6" stroke-dasharray="4,3"/>'
        '<line x1="180" y1="4" x2="180" y2="20" stroke="{load}" stroke-width="2.2"/>'
        '<polygon points="180,22 175,13 185,13" fill="{load}"/>'
        '<text x="190" y="18" fill="{load}" font-size="11">N_cr</text>'
        '<text x="150" y="65" fill="{mut}" font-size="11">L, K</text>'
    ),
    "bolt_joint": (
        '<rect x="110" y="42" width="140" height="22" fill="none" stroke="{fg}" stroke-width="1.6"/>'
        '<rect x="110" y="64" width="140" height="22" fill="none" stroke="{fg}" stroke-width="1.6"/>'
        '<rect x="166" y="28" width="28" height="14" fill="{acc}" opacity="0.35" stroke="{acc}" stroke-width="1.5"/>'
        '<rect x="172" y="42" width="16" height="58" fill="{acc}" opacity="0.25" stroke="{acc}" stroke-width="1.5"/>'
        '<text x="258" y="56" fill="{load}" font-size="11">F_A, F_Q</text>'
        '<text x="206" y="38" fill="{acc}" font-size="10">F_M, d</text>'
    ),
    "bolt_group": (
        '<rect x="105" y="24" width="150" height="72" fill="none" stroke="{fg}" stroke-width="1.6"/>'
        '<circle cx="135" cy="44" r="6" fill="none" stroke="{acc}" stroke-width="1.8"/>'
        '<circle cx="225" cy="44" r="6" fill="none" stroke="{acc}" stroke-width="1.8"/>'
        '<circle cx="135" cy="76" r="6" fill="none" stroke="{acc}" stroke-width="1.8"/>'
        '<circle cx="225" cy="76" r="6" fill="none" stroke="{acc}" stroke-width="1.8"/>'
        '<line x1="270" y1="60" x2="310" y2="60" stroke="{load}" stroke-width="2"/>'
        '<text x="275" y="52" fill="{load}" font-size="11">F, M_z</text>'
    ),
    "bonded_lap": (
        '<rect x="55" y="44" width="150" height="14" fill="none" stroke="{fg}" stroke-width="1.6"/>'
        '<rect x="155" y="64" width="150" height="14" fill="none" stroke="{fg}" stroke-width="1.6"/>'
        '<rect x="155" y="58" width="50" height="6" fill="{acc}" opacity="0.5"/>'
        '<line x1="25" y1="51" x2="55" y2="51" stroke="{load}" stroke-width="2"/>'
        '<line x1="305" y1="71" x2="335" y2="71" stroke="{load}" stroke-width="2"/>'
        '<text x="165" y="38" fill="{mut}" font-size="10">L_overlap, t_a</text>'
    ),
    "weld": (
        '<line x1="80" y1="90" x2="280" y2="90" stroke="{fg}" stroke-width="2"/>'
        '<line x1="160" y1="22" x2="160" y2="90" stroke="{fg}" stroke-width="2"/>'
        '<polygon points="160,90 160,64 186,90" fill="{load}" opacity="0.5" stroke="{load}" stroke-width="1.5"/>'
        '<text x="192" y="76" fill="{load}" font-size="11">a (krk), L</text>'
    ),
    "helical_spring": (
        '<path d="M 140 20 L 220 32 L 140 44 L 220 56 L 140 68 L 220 80 L 140 92 L 220 100" '
        'fill="none" stroke="{fg}" stroke-width="2.5" stroke-linejoin="round"/>'
        '<line x1="180" y1="4" x2="180" y2="18" stroke="{load}" stroke-width="2"/>'
        '<text x="235" y="58" fill="{mut}" font-size="11">D, d, n</text>'
    ),
    "press_fit": (
        '<circle cx="165" cy="60" r="42" fill="none" stroke="{fg}" stroke-width="2"/>'
        '<circle cx="165" cy="60" r="24" fill="none" stroke="{acc}" stroke-width="2"/>'
        '<circle cx="165" cy="60" r="10" fill="none" stroke="{mut}" stroke-width="1.5" stroke-dasharray="3,2"/>'
        '<text x="220" y="56" fill="{mut}" font-size="11">d_i, d_f, d_o</text>'
        '<text x="220" y="74" fill="{load}" font-size="10">p_c, T_ax, F_press</text>'
    ),
    "plate": (
        '<rect x="100" y="24" width="160" height="72" fill="none" stroke="{fg}" stroke-width="1.8"/>'
        '<text x="172" y="64" fill="{load}" font-size="11">p, F, t</text>'
        '<text x="172" y="110" fill="{mut}" font-size="11">a × b</text>'
    ),
    "section": (
        '<path d="M 135 24 H 225 V 36 H 186 V 84 H 225 V 96 H 135 V 84 H 174 V 36 H 135 Z" '
        'fill="{acc}" opacity="0.22" stroke="{fg}" stroke-width="1.8"/>'
        '<text x="240" y="62" fill="{mut}" font-size="11">A, I_y, I_z, W_y</text>'
    ),
    "torsion_section": (
        '<rect x="125" y="28" width="110" height="64" fill="none" stroke="{fg}" stroke-width="2"/>'
        '<path d="M 155 60 A 25 20 0 1 1 205 60" fill="none" stroke="{load}" stroke-width="2"/>'
        '<text x="170" y="65" fill="{load}" font-size="11">T, J_t</text>'
    ),
    "snap_fit": (
        '<rect x="70" y="42" width="160" height="16" fill="none" stroke="{fg}" stroke-width="1.8"/>'
        '<polygon points="230,42 252,58 230,72" fill="{acc}" opacity="0.3" stroke="{fg}" stroke-width="1.6"/>'
        '<text x="120" y="88" fill="{mut}" font-size="11">L, h, y_undercut, α, β</text>'
    ),
}


def render_diagram(kind: str, theme_name: str = "dark", width: int = 440, height: int = 120) -> QPixmap:
    """Render an engineering schematic SVG for `kind` adapted to `theme_name`."""
    pal = palette(theme_name)
    body = _BODIES.get(kind)
    if body is None:
        # Clean generic engineering block schematic for remaining calculators
        body = (
            f'<rect x="90" y="24" width="180" height="68" fill="none" stroke="{pal["border"]}" stroke-width="1.6"/>'
            f'<text x="180" y="62" text-anchor="middle" fill="{pal["muted"]}" font-size="12">{kind}</text>'
        )
    else:
        body = body.format(fg=pal["text"], mut=pal["muted"], acc=pal["sel_bg"], load="#ef4444")
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 360 120">'
        f'<rect x="1" y="1" width="358" height="118" rx="3" fill="{pal["input"]}" stroke="{pal["border"]}" stroke-width="1"/>'
        f'{body}</svg>'
    )
    renderer = QSvgRenderer(QByteArray(svg.encode("utf-8")))
    pm = QPixmap(QSize(width, height))
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    renderer.render(p)
    p.end()
    return pm
