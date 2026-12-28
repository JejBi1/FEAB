"""Animation of a result on the 3D view: a mode shape or deformation (sine cycle), the output times of a time result, the
states of a load path.

`ResultAnimation` drives `VtkViewer.scene` with a QTimer; `AnimationBar` is the play / stop button, the step buttons, the
loop switch, the speed, the step slider and the export button. Which kind of animation a result gets is
`ResultView.animation`:

- mode (modal, buckling): the shape is scaled with sin(2 pi phase) - the vibration / buckling cycle;
- static (static, model check): the deformation grows 0 -> 1 -> 0 (0.5 (1 - cos));
- time (transient, explicit_dynamics, transient_heat): the output times one after another, the colour scale fixed over all
  times (the deformation too: one scale factor for the largest displacement of all times);
- sequence (arc length, nonlinear statics: `ResultView.path`): the cases are the states of one load path and are shown one
  after another like output times (fixed colour scale and deformation factor over all states); the step of the animation
  is the case;
- pulse (harmonic, random, spectrum): those results keep envelopes of the amplitude (no phase, no direction), so the
  field breathes 0 -> amplitude -> 0 on the unchanged geometry.

A result of beams has no `ResultView`: `set_frame` takes the frame and its result, a mode shape vibrates (mode), a deformation
grows and goes back (static).

Steps (time, sequence) can be walked one by one (`show_step`, `step_by`); without `loop` the playing stops at the last
step. `record(grab)` draws the frames of one cycle (every step of a time / sequence result, `frames` phases of the others)
with the colour scale of the playing and returns what `grab()` gave for each; `feab.ui.movie` writes them to a file.

Usage: `anim = ResultAnimation(viewer)`, `bar = AnimationBar(anim)`, then `anim.set_result(view, case, field, scale_mult)`
whenever the shown result changes (it stops a running animation and does not draw)."""
from __future__ import annotations

import math
from typing import Callable

import numpy as np
from PySide6.QtCore import QObject, Qt, QTimer, Signal
from PySide6.QtWidgets import QHBoxLayout, QLabel, QPushButton, QSlider, QToolButton, QWidget

from feab.app.results_api import step_of
from feab.ui.field_editors import SciSpin
from feab.ui.scene import auto_scale, frame_fields, frame_lines
from feab.ui.i18n import tr
from feab.ui.result_names import case_text, legend_text

_UNSET = object()
STEPS_PER_SECOND = 10.0         # a time result runs through its output times at this rate (speed 1)
STEPPED = ("time", "sequence")  # animations through discrete steps (the slider and the step buttons)
CYCLE_FRAMES = 36               # frames of one recorded cycle of a mode / deformation / pulse


def sine_factor(phase: float) -> float:
    """Factor of a mode shape at the phase 0..1 of a cycle: sin(2 pi phase)."""
    return math.sin(2.0 * math.pi * phase)


def ramp_factor(phase: float) -> float:
    """Factor of a deformation that grows from 0 to 1 and back: 0.5 (1 - cos(2 pi phase))."""
    return 0.5 * (1.0 - math.cos(2.0 * math.pi * phase))


def step_of_phase(phase: float, n_steps: int) -> int:
    """Output time shown at a phase 0..1 of the cycle through n_steps output times."""
    return min(int(phase * n_steps), n_steps - 1) if n_steps > 0 else 0


def record_phases(mode: str | None, n_steps: int, frames: int = CYCLE_FRAMES) -> list[float]:
    """Phases of the frames of one recorded cycle: the middle of every step of a stepped result, else `frames` even phases."""
    if mode is None:
        return []
    if mode in STEPPED:
        return [(j + 0.5) / n_steps for j in range(n_steps)]
    return [i / frames for i in range(frames)]


class ResultAnimation(QObject):
    """Plays a cycle of the shown result. Signals: `playingChanged(bool)`, `frameShown(phase, step)` (step = the output time
    / state index of a stepped result, else -1), `stepChosen(step)` when the step shown at rest changes (slider, step
    buttons, the end of a playing without loop; a load path: the case), `configured()` after `set_result`. Playing does
    not change the chosen step: stopping shows it again."""

    playingChanged = Signal(bool)
    frameShown = Signal(float, int)
    stepChosen = Signal(int)
    configured = Signal()

    def __init__(self, viewer, parent: QObject | None = None, fps: int = 25) -> None:
        super().__init__(parent)
        self.viewer = viewer
        self.view = None
        self.case, self.field, self.scale_mult, self.step = 0, "", 1.0, -1
        self.speed = 1.0
        self.loop = True
        self.cycle_seconds = 2.0              # one sine cycle of a mode at speed 1
        self.phase = 0.0
        self._disp: np.ndarray | None = None
        self._scale = 0.0
        self._beams: dict | None = None                         # a result of beams: `frame_lines` with the straight points
        self._saved_range = _UNSET
        self._drawn: int | None = None                          # the step drawn last while playing
        self._unit_scale: tuple = (None, 0.0, None)            # (key, scale of the largest step, the view it is of)
        self._timer = QTimer(self)
        self._timer.setInterval(max(int(1000 / fps), 1))
        self._timer.timeout.connect(self.tick)

    # ------------------------------------------------------------------------------------------------ setup
    @property
    def mode(self) -> str | None:
        """mode | static | time | sequence | pulse, None without an animatable result."""
        if self._beams is not None:
            return self._beams["mode"]
        return None if self.view is None else self.view.animation

    @property
    def playing(self) -> bool:
        return self._timer.isActive()

    @property
    def n_steps(self) -> int:
        """Steps of the animation: the output times, the states of a load path (its cases), else 1."""
        if self.view is None:
            return 1
        return len(self.view.cases) if self.mode == "sequence" else self.view.n_steps

    def set_result(self, view, case: int = 0, field: str = "", scale_mult: float = 1.0, step: int = -1,
                   disp: np.ndarray | None = None, scale: float | None = None) -> None:
        """Choose what is animated (does not draw; a running animation stops). `view` = `ResultView`, `case` its case index,
        `field` the coloured field (empty = default), `scale_mult` x the automatic deformation factor, `step` the output
        time shown when the animation is not running (a load path: the state is the case); `disp` and `scale` = what the
        view has just drawn for that case and step (not read and scaled again)."""
        self.stop()
        self._beams = None
        self.view, self.case, self.scale_mult, self.step = view, int(case), float(scale_mult), int(step)
        self.field = field or (view.default_field if view is not None else "")
        self._disp, self._scale = None, 0.0
        if self.mode == "sequence":
            self.step = self.case
        self._drawn = None
        if view is not None and view.cases and view.disp is not None:
            nodes = self.viewer.scene.nodes
            if self.mode in STEPPED:                             # one scale for all steps: of the largest displacement
                key = (id(view), self.mode, self.case if self.mode != "sequence" else -1, len(nodes))
                if self._unit_scale[0] != key:
                    best = max(range(self.n_steps), key=lambda j: float(np.linalg.norm(self._displacement(j), axis=1).max()))
                    self._unit_scale = (key, auto_scale(nodes, self._displacement(best)), view)
                self._scale = self.scale_mult * self._unit_scale[1]
            elif disp is not None and scale is not None:
                self._disp, self._scale = disp, float(scale)
            else:
                self._disp = view.displacement(self.case, self.step)
                self._scale = self.scale_mult * auto_scale(nodes, self._disp)
        self.viewer.scene.set_time_label(self.step_text(self.step_index(self.step)) if self.mode in STEPPED else None)
        self.configured.emit()

    def set_frame(self, frame, res, case: int = 0, field: str = "", scale_mult: float = 1.0) -> None:
        """The same for a result of beams (does not draw): `frame` = the frame of the project, `res` its result; any other result
        leaves nothing to play."""
        self.set_result(None)
        if not frame_fields(res):
            return
        shown = frame_lines(frame, res, case, scale_mult, field)
        self.case, self.field, self.scale_mult = int(case), shown["field"], float(scale_mult)
        self._beams = {**shown, "mode": "static" if hasattr(res, "diagrams") else "mode",
                       "straight": frame_lines(frame, res, case, 0.0, field)["points"]}
        self.configured.emit()

    def _draw_beams(self, factor: float) -> None:
        """The beams deformed by `factor` x what is drawn at rest; the colours and the scale in the text stay."""
        b = self._beams
        self.viewer.scene.set_frame({**b, "points": b["straight"] + factor * (b["points"] - b["straight"])})

    def step_index(self, step: int) -> int:
        return step_of(step, self.n_steps)

    def _displacement(self, j: int) -> np.ndarray:
        """Displacements of step j: the output time j of the case, or the state (case) j of a load path."""
        return self.view.displacement(j, -1) if self.mode == "sequence" else self.view.displacement(self.case, j)

    def _field_values(self, j: int) -> np.ndarray:
        return self.view.field(self.field, j, -1) if self.mode == "sequence" else self.view.field(self.field, self.case, j)

    def step_text(self, j: int) -> str:
        """The label of step j for the view and the bar: the time, or the state and its load factor."""
        v = self.view
        if v is None:
            return ""
        if self.mode == "sequence":
            row = (v.path or [{}])[j] if j < len(v.path or []) else {}
            lf, case = row.get("load_factor"), v.cases[j]
            factor = "" if lf is None or "load factor" in case else ", " + tr("load factor {value}", value=f"{lf:.4g}")
            return f"{case_text(case)}   ({tr('state')} {j + 1} / {self.n_steps}{factor})"
        if v.times is not None:
            return f"t = {float(v.times[j]):.5g} s   ({tr('step')} {j + 1} / {v.n_steps})"
        return ""

    # ------------------------------------------------------------------------------------------------ playing
    def cycle(self) -> float:
        """Seconds of one cycle at speed 1."""
        return max(2.0, self.n_steps / STEPS_PER_SECOND) if self.mode in STEPPED else self.cycle_seconds

    def set_speed(self, speed: float) -> None:
        self.speed = min(max(float(speed), 0.05), 20.0)

    def set_loop(self, on: bool) -> None:
        self.loop = bool(on)

    def _fix_legend(self) -> None:
        """Fix the colour scale over the whole cycle (kept until `_restore_legend`)."""
        sc = self.viewer.scene
        if self._saved_range is _UNSET:
            self._saved_range = sc.legend_opts["range"]
        if self.view is None or self.field not in self.view.fields:
            return
        if self.mode == "sequence":
            rs = [self.view.value_range(self.field, j, all_steps=False) for j in range(self.n_steps)]
            lo, hi = min(r[0] for r in rs), max(r[1] for r in rs)
            if lo <= hi:
                sc.set_legend(range=(lo, hi))
        elif self.mode in ("time", "pulse"):
            lo, hi = self.view.value_range(self.field, self.case, all_steps=True)
            sc.set_legend(range=(min(lo, 0.0) if self.mode == "pulse" else lo, hi))

    def _restore_legend(self) -> None:
        if self._saved_range is not _UNSET:
            self.viewer.scene.set_legend(range=self._saved_range)
            self._saved_range = _UNSET

    def play(self) -> bool:
        """Start (False when the result cannot be animated). The colour scale is fixed for the run (a range the user set is
        kept); without `loop` a stepped result that stands at its last step starts from the first."""
        if self.mode is None or self.playing:
            return self.playing
        self._fix_legend()
        if not self.loop and self.mode in STEPPED and self.step_index(self.step) == self.n_steps - 1:
            self.phase = 0.0
        self._timer.start()
        self.playingChanged.emit(True)
        return True

    def stop(self) -> None:
        """Stop and show the result as it is without animation (full amplitude, the chosen output time / state)."""
        was = self._timer.isActive()
        self._timer.stop()
        self._restore_legend()
        if was:
            self.show_rest()
            self.playingChanged.emit(False)

    def toggle(self) -> None:
        self.stop() if self.playing else self.play()

    def tick(self, dt: float | None = None) -> None:
        """Advance by one timer interval (or `dt` seconds) and draw; without `loop` a stepped result stops at its last step."""
        dt = self._timer.interval() / 1000.0 if dt is None else dt
        phase = self.phase + dt * self.speed / self.cycle()
        if phase >= 1.0 and not self.loop and self.mode in STEPPED:
            self._timer.stop()
            self._restore_legend()
            self.show_step(self.n_steps - 1)
            self.playingChanged.emit(False)
            return
        self.show_phase(phase % 1.0)

    # ------------------------------------------------------------------------------------------------ drawing
    def show_phase(self, phase: float) -> None:
        """Draw the frame at a phase 0..1 of the cycle."""
        v, sc = self.view, self.viewer.scene
        self.phase = float(phase) % 1.0
        step = -1
        if self.mode is None:
            return
        if self._beams is not None:
            self._draw_beams((sine_factor if self.mode == "mode" else ramp_factor)(self.phase))
            self.viewer.render()
            self.frameShown.emit(self.phase, step)
            return
        nodes = sc.nodes
        if v.animation in ("mode", "static") and self._disp is not None:
            f = sine_factor(self.phase) if v.animation == "mode" else ramp_factor(self.phase)
            sc.update_geometry(nodes, self._disp, self._scale * f, label_scale=self._scale)
        elif v.animation in STEPPED:
            step = step_of_phase(self.phase, self.n_steps)
            if step == self._drawn:                              # 25 frames a second, fewer steps: nothing new to draw
                return
            self._show_step(step)
            self._drawn = step
        elif v.animation == "pulse" and self.field in v.fields:
            sc.set_coloring("Result", v.field(self.field, self.case) * ramp_factor(self.phase), self._title())
        self.viewer.render()
        self.frameShown.emit(self.phase, step)

    def _title(self) -> str:
        """The title of the legend, as `VtkScene.show_result` writes it."""
        return legend_text(self.field, self.viewer.scene.language)

    def _show_step(self, j: int) -> None:
        v, sc = self.view, self.viewer.scene
        d = self._displacement(j) if v.disp is not None else None
        sc.update_geometry(sc.nodes, d, self._scale if d is not None else 0.0)
        if self.field in v.fields:
            sc.set_coloring("Result", self._field_values(j), self._title())
        sc.set_time_label(self.step_text(j) or None)

    def show_step(self, step: int) -> None:
        """Draw one step of a stepped result (the slider, the step buttons); the animation keeps its state."""
        if self.mode not in STEPPED:
            return
        j = self.step_index(step)
        self.step = j
        if self.mode == "sequence":
            self.case = j
        self._show_step(j)
        self.viewer.render()
        self.frameShown.emit((j + 0.5) / self.n_steps, j)
        self.stepChosen.emit(j)

    def step_by(self, delta: int) -> None:
        """One step forward (delta > 0) or back, stopping at the ends (the step buttons; a running animation stops)."""
        if self.mode not in STEPPED:
            return
        if self.playing:
            self.stop()
        self.show_step(min(max(self.step_index(self.step) + int(delta), 0), self.n_steps - 1))

    def show_rest(self) -> None:
        """The result without animation: a stepped result at `step`, a mode / deformation at full amplitude, a pulse at the
        amplitude."""
        v, sc = self.view, self.viewer.scene
        if self.mode is None:
            return
        if self._beams is not None:
            self._draw_beams(1.0)
        elif v.animation in STEPPED:
            self._show_step(self.step_index(self.step))
        elif v.animation in ("mode", "static") and self._disp is not None:
            sc.update_geometry(sc.nodes, self._disp, self._scale)
        elif v.animation == "pulse" and self.field in v.fields:
            sc.set_coloring("Result", v.field(self.field, self.case), self._title())
        self.viewer.render()

    # ------------------------------------------------------------------------------------------------ recording
    def record(self, grab: Callable[[], np.ndarray], frames: int = CYCLE_FRAMES) -> list[np.ndarray]:
        """The images of one cycle (`record_phases`), each drawn with the fixed colour scale of the playing and taken by
        `grab()`; afterwards the result is shown as before. A running animation stops first."""
        if self.mode is None:
            return []
        self.stop()
        keep_step, keep_case = self.step, self.case
        self._fix_legend()
        try:
            out = []
            for ph in record_phases(self.mode, self.n_steps, frames):
                self.show_phase(ph)
                out.append(grab())
            return out
        finally:
            self._restore_legend()
            self.step, self.case, self.phase = keep_step, keep_case, 0.0
            self.show_rest()


class AnimationBar(QWidget):
    """Play / stop, the step buttons (first, back, forward, last), loop, speed, the step slider with its label and the export
    button (signal `exportRequested`); controls that the result cannot use are disabled or hidden (`anim.mode`)."""

    exportRequested = Signal()

    def __init__(self, anim: ResultAnimation, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.anim = anim
        self.btn = QPushButton("Play")
        self.btn.setCheckable(True)
        self.btn.setProperty("icon_name", "play")
        self.btn.setMinimumWidth(84)

        def tool(icon: str, tip: str, slot=None, checkable: bool = False) -> QToolButton:
            b = QToolButton()
            b.setProperty("icon_name", icon)
            b.setToolTip(tip)
            b.setAutoRaise(True)
            b.setCheckable(checkable)
            if slot is not None:
                b.clicked.connect(lambda _=False: slot())
            return b

        self.btn_first = tool("first", "First step", lambda: anim.show_step(0))
        self.btn_prev = tool("prev", "Step back", lambda: anim.step_by(-1))
        self.btn_next = tool("next", "Step forward", lambda: anim.step_by(1))
        self.btn_last = tool("last", "Last step", lambda: anim.show_step(-1))
        self.btn_loop = tool("loop", "Repeat (off: stop at the last step)", checkable=True)
        self.btn_loop.setChecked(anim.loop)
        self.btn_loop.toggled.connect(anim.set_loop)
        self.btn_export = tool("film", "Export the animation (GIF or PNG frames)", self.exportRequested.emit)
        self.spn = SciSpin(0.05, 20.0)
        self.spn.setRange(0.05, 20.0)
        self.spn.setSingleStep(0.25)
        self.spn.setValue(1.0)
        self.spn.setSuffix(" x")
        self.spn.setFixedWidth(84)
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.lbl = QLabel("")
        self._steps = (self.btn_first, self.btn_prev, self.btn_next, self.btn_last)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(4, 2, 4, 2)
        lay.setSpacing(4)
        for w in (self.btn, *self._steps, self.btn_loop, QLabel("speed"), self.spn, self.slider, self.lbl, self.btn_export):
            lay.addWidget(w)
        lay.addStretch(1)                                  # a bar without the slider keeps its controls on the left
        lay.setStretchFactor(self.slider, 1000)
        self.btn.clicked.connect(self._on_click)
        self.spn.valueChanged.connect(anim.set_speed)
        self.slider.valueChanged.connect(self._on_slider)
        anim.playingChanged.connect(self._on_playing)
        anim.frameShown.connect(self._on_frame)
        anim.configured.connect(self.refresh)
        self.refresh()

    def refresh(self) -> None:
        """Adapt to the configured result: enabled when animatable, the slider and the step buttons only for stepped results."""
        a = self.anim
        on = a.mode is not None
        for w in (self.btn, self.spn, self.btn_loop, self.btn_export):
            w.setEnabled(on)
        stepped = a.mode in STEPPED
        self.slider.setVisible(stepped)
        self.lbl.setVisible(stepped)
        for b in self._steps:
            b.setVisible(stepped)
        if stepped:
            j = a.step_index(a.step)
            self.slider.blockSignals(True)
            self.slider.setRange(0, a.n_steps - 1)
            self.slider.setValue(j)
            self.slider.blockSignals(False)
            self._label(j)
        self.btn.setChecked(a.playing)
        self.btn.setText(tr("Stop") if a.playing else tr("Play"))

    def _label(self, j: int) -> None:
        a = self.anim
        if a.mode == "sequence":
            row = (a.view.path or [{}])[j] if j < len(a.view.path or []) else {}
            lf = row.get("load_factor")
            self.lbl.setText(f"{j + 1}/{a.n_steps}" + (f"  λ = {lf:.4g}" if lf is not None else ""))
        else:
            v = a.view
            self.lbl.setText(f"t = {float(v.times[j]):.4g} s ({j + 1}/{v.n_steps})" if v is not None and v.times is not None else "")

    def _on_click(self) -> None:
        self.anim.toggle()

    def _on_playing(self, on: bool) -> None:
        self.btn.setChecked(on)
        self.btn.setText(tr("Stop") if on else tr("Play"))

    def _on_frame(self, _phase: float, step: int) -> None:
        if step >= 0 and self.anim.mode in STEPPED:
            self.slider.blockSignals(True)
            self.slider.setValue(step)
            self.slider.blockSignals(False)
            self._label(step)

    def _on_slider(self, j: int) -> None:
        if self.anim.playing:
            self.anim.stop()
        self._label(j)
        self.anim.show_step(j)
