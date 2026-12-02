"""Animation of a result on the 3D view: a mode shape or deformation (sine cycle), the output times of a time result.

`ResultAnimation` drives `VtkViewer.scene` with a QTimer; `AnimationBar` is the play / stop button, the speed and the time
slider. Which kind of animation a result gets is `ResultView.animation`:

- mode (modal, buckling): the shape is scaled with sin(2 pi phase) - the vibration / buckling cycle;
- static (static, model check): the deformation grows 0 -> 1 -> 0 (0.5 (1 - cos));
- time (transient, explicit_dynamics, transient_heat): the output times one after another, the colour scale fixed over all
  times (the deformation too: one scale factor for the largest displacement of all times);
- pulse (harmonic, random, spectrum): those results keep envelopes of the amplitude (no phase, no direction), so the
  field breathes 0 -> amplitude -> 0 on the unchanged geometry.

Usage: `anim = ResultAnimation(viewer)`, `bar = AnimationBar(anim)`, then `anim.set_result(view, case, field, scale_mult)`
whenever the shown result changes (it stops a running animation and does not draw)."""
from __future__ import annotations

import math

import numpy as np
from PySide6.QtCore import QObject, Qt, QTimer, Signal
from PySide6.QtWidgets import QDoubleSpinBox, QHBoxLayout, QLabel, QPushButton, QSlider, QWidget

from feab.ui.scene import auto_scale
from feab.ui.i18n import tr

_UNSET = object()
STEPS_PER_SECOND = 10.0         # a time result runs through its output times at this rate (speed 1)


def sine_factor(phase: float) -> float:
    """Factor of a mode shape at the phase 0..1 of a cycle: sin(2 pi phase)."""
    return math.sin(2.0 * math.pi * phase)


def ramp_factor(phase: float) -> float:
    """Factor of a deformation that grows from 0 to 1 and back: 0.5 (1 - cos(2 pi phase))."""
    return 0.5 * (1.0 - math.cos(2.0 * math.pi * phase))


def step_of_phase(phase: float, n_steps: int) -> int:
    """Output time shown at a phase 0..1 of the cycle through n_steps output times."""
    return min(int(phase * n_steps), n_steps - 1) if n_steps > 0 else 0


class ResultAnimation(QObject):
    """Plays a cycle of the shown result. Signals: `playingChanged(bool)`, `frameShown(phase, step)` (step = the output time
    index of a time result, else -1), `configured()` after `set_result`."""

    playingChanged = Signal(bool)
    frameShown = Signal(float, int)
    configured = Signal()

    def __init__(self, viewer, parent: QObject | None = None, fps: int = 25) -> None:
        super().__init__(parent)
        self.viewer = viewer
        self.view = None
        self.case, self.field, self.scale_mult, self.step = 0, "", 1.0, -1
        self.speed = 1.0
        self.cycle_seconds = 2.0              # one sine cycle of a mode at speed 1
        self.phase = 0.0
        self._disp: np.ndarray | None = None
        self._scale = 0.0
        self._saved_range = _UNSET
        self._timer = QTimer(self)
        self._timer.setInterval(max(int(1000 / fps), 1))
        self._timer.timeout.connect(self.tick)

    # ------------------------------------------------------------------------------------------------ setup
    @property
    def mode(self) -> str | None:
        """mode | static | time | pulse, None without an animatable result."""
        return None if self.view is None else self.view.animation

    @property
    def playing(self) -> bool:
        return self._timer.isActive()

    @property
    def n_steps(self) -> int:
        return 1 if self.view is None else self.view.n_steps

    def set_result(self, view, case: int = 0, field: str = "", scale_mult: float = 1.0, step: int = -1) -> None:
        """Choose what is animated (does not draw; a running animation stops). `view` = `ResultView`, `case` its case index,
        `field` the coloured field (empty = default), `scale_mult` x the automatic deformation factor, `step` the output
        time shown when the animation is not running."""
        self.stop()
        self.view, self.case, self.scale_mult, self.step = view, int(case), float(scale_mult), int(step)
        self.field = field or (view.default_field if view is not None else "")
        self._disp, self._scale = None, 0.0
        if view is not None and view.cases and view.disp is not None:
            nodes = self.viewer.scene._surf["nodes"]
            if view.animation == "time":
                best = max(range(view.n_steps), key=lambda j: float(np.linalg.norm(view.displacement(self.case, j), axis=1).max()))
                self._scale = self.scale_mult * auto_scale(nodes, view.displacement(self.case, best))
            else:
                self._disp = view.displacement(self.case, self.step)
                self._scale = self.scale_mult * auto_scale(nodes, self._disp)
        self.configured.emit()

    # ------------------------------------------------------------------------------------------------ playing
    def cycle(self) -> float:
        """Seconds of one cycle at speed 1."""
        return max(2.0, self.n_steps / STEPS_PER_SECOND) if self.mode == "time" else self.cycle_seconds

    def set_speed(self, speed: float) -> None:
        self.speed = min(max(float(speed), 0.05), 20.0)

    def play(self) -> bool:
        """Start (False when the result cannot be animated). The colour scale is fixed for the run."""
        if self.mode is None or self.playing:
            return self.playing
        sc = self.viewer.scene
        self._saved_range = sc.legend_opts["range"]
        if self.mode in ("time", "pulse") and self.field in self.view.fields:
            lo, hi = self.view.value_range(self.field, self.case, all_steps=True)
            sc.set_legend(range=(min(lo, 0.0) if self.mode == "pulse" else lo, hi))
        self._timer.start()
        self.playingChanged.emit(True)
        return True

    def stop(self) -> None:
        """Stop and show the result as it is without animation (full amplitude, the chosen output time)."""
        was = self._timer.isActive()
        self._timer.stop()
        if self._saved_range is not _UNSET:
            self.viewer.scene.set_legend(range=self._saved_range)
            self._saved_range = _UNSET
        if was:
            self.show_rest()
            self.playingChanged.emit(False)

    def toggle(self) -> None:
        self.stop() if self.playing else self.play()

    def tick(self, dt: float | None = None) -> None:
        """Advance by one timer interval (or `dt` seconds) and draw."""
        dt = self._timer.interval() / 1000.0 if dt is None else dt
        self.show_phase((self.phase + dt * self.speed / self.cycle()) % 1.0)

    # ------------------------------------------------------------------------------------------------ drawing
    def show_phase(self, phase: float) -> None:
        """Draw the frame at a phase 0..1 of the cycle."""
        v, sc = self.view, self.viewer.scene
        self.phase = float(phase) % 1.0
        step = -1
        if v is None or v.animation is None:
            return
        nodes = sc._surf["nodes"]
        if v.animation in ("mode", "static") and self._disp is not None:
            f = sine_factor(self.phase) if v.animation == "mode" else ramp_factor(self.phase)
            sc.update_geometry(nodes, self._disp, self._scale * f, label_scale=self._scale)
        elif v.animation == "time":
            step = step_of_phase(self.phase, v.n_steps)
            self._show_step(step)
        elif v.animation == "pulse" and self.field in v.fields:
            sc.set_coloring("Result", v.field(self.field, self.case) * ramp_factor(self.phase), self.field)
        self.viewer.render()
        self.frameShown.emit(self.phase, step)

    def _show_step(self, j: int) -> None:
        v, sc = self.view, self.viewer.scene
        d = v.displacement(self.case, j) if v.disp is not None else None
        sc.update_geometry(sc._surf["nodes"], d, self._scale if d is not None else 0.0)
        if self.field in v.fields:
            sc.set_coloring("Result", v.field(self.field, self.case, j), self.field)
        sc.set_time_label(f"t = {float(v.times[j]):.5g} s   (step {j + 1} / {v.n_steps})" if v.times is not None else None)

    def show_step(self, step: int) -> None:
        """Draw one output time of a time result (the time slider); the animation keeps its state."""
        v = self.view
        if v is None or v.times is None:
            return
        j = v.step_index(step)
        self.step = j
        self._show_step(j)
        self.viewer.render()
        self.frameShown.emit((j + 0.5) / v.n_steps, j)

    def show_rest(self) -> None:
        """The result without animation: a time result at `step`, a mode / deformation at full amplitude, a pulse at the
        amplitude."""
        v, sc = self.view, self.viewer.scene
        if v is None or v.animation is None:
            return
        if v.animation == "time":
            self._show_step(v.step_index(self.step))
        elif v.animation in ("mode", "static") and self._disp is not None:
            sc.update_geometry(sc._surf["nodes"], self._disp, self._scale)
        elif v.animation == "pulse" and self.field in v.fields:
            sc.set_coloring("Result", v.field(self.field, self.case), self.field)
        self.viewer.render()


class AnimationBar(QWidget):
    """Play / stop, speed and (time results) the time slider for a `ResultAnimation`; hidden controls follow `anim.mode`."""

    def __init__(self, anim: ResultAnimation, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.anim = anim
        self.btn = QPushButton("Play")
        self.btn.setCheckable(True)
        self.spn = QDoubleSpinBox()
        self.spn.setRange(0.05, 20.0)
        self.spn.setSingleStep(0.25)
        self.spn.setValue(1.0)
        self.spn.setSuffix(" x")
        self.btn.setFixedWidth(72)
        self.spn.setFixedWidth(84)
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.lbl = QLabel("")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        for w in (self.btn, QLabel("speed"), self.spn, self.slider, self.lbl):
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
        """Adapt to the configured result: enabled when animatable, the slider only for time results."""
        a = self.anim
        self.btn.setEnabled(a.mode is not None)
        self.spn.setEnabled(a.mode is not None)
        timed = a.mode == "time"
        self.slider.setVisible(timed)
        self.lbl.setVisible(timed)
        if timed:
            self.slider.blockSignals(True)
            self.slider.setRange(0, a.n_steps - 1)
            self.slider.setValue(a.view.step_index(a.step))
            self.slider.blockSignals(False)
            self._label(a.view.step_index(a.step))
        self.btn.setChecked(a.playing)
        self.btn.setText(tr("Stop") if a.playing else tr("Play"))

    def _label(self, j: int) -> None:
        v = self.anim.view
        self.lbl.setText(f"t = {float(v.times[j]):.4g} s ({j + 1}/{v.n_steps})" if v is not None and v.times is not None else "")

    def _on_click(self) -> None:
        self.anim.toggle()

    def _on_playing(self, on: bool) -> None:
        self.btn.setChecked(on)
        self.btn.setText(tr("Stop") if on else tr("Play"))

    def _on_frame(self, _phase: float, step: int) -> None:
        if step >= 0 and self.anim.mode == "time":
            self.slider.blockSignals(True)
            self.slider.setValue(step)
            self.slider.blockSignals(False)
            self._label(step)

    def _on_slider(self, j: int) -> None:
        if self.anim.playing:
            self.anim.stop()
        self._label(j)
        self.anim.show_step(j)
