"""Shared playback and video export of every results window (2026-12-21: the Play button showed Play while playing,
and only the structural window could save a video).

    play_button(btn)                          a checkable button that shows Play / Pause for its state
    record(viewer, n, show, path, ...)        frames 0..n-1 of a 3-D view (show(k) draws frame k) -> .mp4 / .gif
    export_video_dialog(parent, viewer, ...)  the same with a file dialog, a progress bar and a message
"""
import os

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QAbstractButton, QStyle

FPS = 16


def _icon(w, playing):
    return w.style().standardIcon(QStyle.SP_MediaPause if playing else QStyle.SP_MediaPlay)


def show_state(btn: QAbstractButton, playing: bool, text=True):
    """Play icon and words while stopped, Pause while it plays."""
    btn.setIcon(_icon(btn, playing))
    btn.setToolTip("Pause" if playing else "Play")
    if text and btn.text().strip():
        btn.setText("  Pause" if playing else "  Play")


def play_button(btn: QAbstractButton, text=True):
    """Make a checkable button follow its state: Play when unchecked, Pause when checked (whoever changes it)."""
    btn.setCheckable(True)
    show_state(btn, btn.isChecked(), text)
    btn.toggled.connect(lambda on: show_state(btn, on, text))
    return btn


class _Stream:
    """A video written frame by frame: an H.264 .mp4, or a .gif when the path says so (review 2026-12-24: every frame
    was held in memory until the end - 1000 frames of a 1500 x 900 view are about 4 GB). It is written to a part file
    first: a cancelled or failed export leaves no broken video behind."""

    def __init__(self, path, fps=FPS):
        import imageio
        gif = path.lower().endswith(".gif")
        if not gif and not path.lower().endswith(".mp4"):
            path += ".mp4"
        self.path, self.part, self.n = path, path + (".part.gif" if gif else ".part.mp4"), 0
        if gif:
            # this imageio (2.38) takes the frame time in milliseconds (review 2026-12-24: 1.0 / fps - seconds - was
            # stored as 0 ms per frame, and viewers played the GIF at their own speed)
            self._wr = imageio.get_writer(self.part, mode="I", duration=1000.0 / fps, loop=0)
        else:
            self._wr = imageio.get_writer(self.part, fps=fps, codec="libx264", quality=8, macro_block_size=2,
                                          pixelformat="yuv420p")

    def add(self, img):
        self._wr.append_data(img)
        self.n += 1

    def close(self):
        if not self.n:
            raise ValueError("there is nothing to record")
        wr, self._wr = self._wr, None
        wr.close()
        os.replace(self.part, self.path)
        return self.path

    def abort(self):
        """Close and remove what was written (nothing to do after close())."""
        if self._wr is not None:
            wr, self._wr = self._wr, None
            try:
                wr.close()
            except Exception:  # noqa: BLE001 - a half-written file is removed below
                pass
        if os.path.exists(self.part):
            os.remove(self.part)


def write(imgs, path, fps=FPS):
    """Frames (H x W x 3 uint8) -> an H.264 .mp4 (or a .gif when the path says so). Returns the path written."""
    if not imgs:
        raise ValueError("there is nothing to record")
    out = _Stream(path, fps)
    try:
        for im in imgs:
            out.add(im)
        return out.close()
    finally:
        out.abort()


def grab(viewer):
    img = np.asarray(viewer.screenshot(return_img=True))
    h, w = img.shape[0] // 2 * 2, img.shape[1] // 2 * 2               # H.264 needs even sizes
    return img[:h, :w, :3].copy()


def record(viewer, n, show, path, fps=FPS, progress=None, cancelled=None):
    """show(k) draws frame k into the viewer; every frame is captured and written as it comes (_Stream). Returns the
    path written, None when cancelled (nothing is left behind)."""
    from PySide6.QtWidgets import QApplication
    out = _Stream(path, fps)
    try:
        for k in range(n):
            if cancelled is not None and cancelled():
                return None
            show(k)
            QApplication.processEvents()
            out.add(grab(viewer))
            if progress:
                progress(k + 1, n)
        return out.close()
    finally:
        out.abort()


def export_video_dialog(parent, viewer, n, show, restore, default_path, path=None, quiet=False):
    """Ask where to save, record with a progress bar (Cancel works), put the view back, say where it went."""
    from PySide6.QtWidgets import QFileDialog, QMessageBox, QProgressDialog
    if n < 2:
        if not quiet:
            QMessageBox.information(parent, "Export video", "This result has a single frame: there is nothing to "
                                                            "animate. Save Image keeps it.")
        return None
    if path is None:
        path, _ = QFileDialog.getSaveFileName(parent, "Export video", default_path,
                                              "MP4 video (*.mp4);;Animated GIF (*.gif)")
        if not path:
            return None
    dlg = QProgressDialog("Recording the animation...", "Cancel", 0, n, parent)
    dlg.setWindowTitle("Export video")
    dlg.setWindowModality(Qt.WindowModal)
    dlg.setMinimumDuration(0)
    try:
        out = record(viewer, n, show, path, progress=lambda k, _n: dlg.setValue(k), cancelled=dlg.wasCanceled)
    except Exception as e:  # noqa: BLE001
        if not quiet:
            QMessageBox.warning(parent, "Export video", f"The video could not be written:\n{e}")
        return None
    finally:
        dlg.close()
        restore()
    if out and not quiet:
        QMessageBox.information(parent, "Export video", f"Video saved:\n{out}")
    return out
