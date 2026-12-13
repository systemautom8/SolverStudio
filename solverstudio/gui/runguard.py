"""A study run in the window: its worker thread (with its runctl.Run active, so every solver process it starts is
recorded), Stop, the hang watchdog's verdict, and exactly one end - whichever comes first: the worker's result, the
user's Stop, or the watchdog. After Stop the window does not wait for the worker: the run's processes are ended (only
those), the study shows "stopped" at once, and whatever the worker still returns later is ignored."""
from __future__ import annotations

import traceback

from PySide6.QtCore import QObject, QTimer, Signal
from PySide6.QtWidgets import QPushButton

from ..core import runctl
from . import crash

DONE, FAILED, STOPPED = "done", "failed", "stopped"


class RunGuard(QObject):
    line = Signal(str)
    ended = Signal(object, str, str)      # payload (None unless done), status (done | failed | stopped), message
    _posted = Signal(object, str, str)

    def __init__(self, parent, name, kind=""):
        super().__init__(parent)
        self.run = runctl.Run(name, kind)
        self.name = name
        self.status = "running"
        self._over = False
        self._posted.connect(self._finish)              # queued: the worker posts, the window thread finishes
        self._timer = QTimer(self)
        self._timer.setInterval(500)
        self._timer.timeout.connect(self._poll)
        self._timer.start()
        crash.note(f"[run] {name} started")

    @property
    def running(self):
        return not self._over

    def start(self, work):
        """work(log) -> payload, in a thread with this run active. log(line): a sign of life for the watchdog, a stop
        point, and the line goes to `line` (the run dialog's log)."""
        log = runctl.logger(self._line, self.run)

        def body():
            try:
                payload = work(log)
            except runctl.Stopped as e:
                self._post(None, STOPPED, str(e) or "Stopped by the user")
            except Exception as e:  # noqa: BLE001 - a failed run is reported, never raised in the window
                self._post(None, FAILED, f"{e}\n\n{traceback.format_exc()}")
            else:
                self._post(payload, DONE, "")
        runctl.thread(body, self.run, name=f"run {self.name}")
        return self

    def _line(self, s):
        crash.note(f"[log] {s}")
        try:
            self.line.emit(str(s))
        except RuntimeError:                            # the window was closed meanwhile
            pass

    def _post(self, payload, status, msg):
        try:
            self._posted.emit(payload, status, msg)
        except RuntimeError:                            # the window was closed meanwhile: nothing to tell
            pass

    def stop(self, reason="Stopped by the user"):
        """Stop the run (its own processes only) and end it now."""
        if self._over:
            return
        self.run.stop(reason)
        self._finish(None, STOPPED, reason)

    def _poll(self):
        if self.run.state == "hung":
            self._finish(None, FAILED, self.run.reason)

    def _finish(self, payload, status, msg):
        if self._over:
            return
        if self.run.state == "hung" and status != FAILED:     # the worker saw the watchdog's stop first: hung = failed
            status, msg, payload = FAILED, self.run.reason, None
        elif status == DONE and self.run.stopped:       # the result came in just after Stop: Stop wins
            status, msg, payload = STOPPED, self.run.reason, None
        self._over = True
        self.status = status
        self._timer.stop()
        self.run.end()
        crash.note(f"[run] {self.name} {status}" + (f": {crash.plain(msg)[:200]}" if msg else ""))
        self.ended.emit(payload, status, msg)


def stop_button(dialog_layout, guard_getter, text="Stop"):
    """A Stop button for a run dialog (added to the layout); it stops the run that guard_getter() returns."""
    from impactstudio.gui.icons import icon
    b = QPushButton(icon("stop"), "  " + text)
    b.setToolTip("Stop the run: ends the solver processes this study started (nothing else)")
    b.clicked.connect(lambda: (guard_getter() is not None and guard_getter().stop()))
    dialog_layout.addWidget(b)
    return b
