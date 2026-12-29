"""The unit of a CAD file that states none (STL, BREP): one box for every New Study dialog and for Replace CAD File.

It appears only for such a file, shows how large the part becomes in the chosen unit, and asks for a choice instead of
assuming one when millimetres would give a part under 1 mm or over 10 m."""
from __future__ import annotations

import os

from PySide6.QtWidgets import (QComboBox, QDialog, QDialogButtonBox, QFormLayout, QLabel, QMessageBox, QTreeWidgetItem)

from impactstudio.gui.icons import icon

from ..core import cadfile

LABEL = "Unit of the file"


def show_remarks(item, tess):
    """What the import changed (loose faces joined, hair-thin faces removed, surfaces left out): one line each under the
    tree item. Until 2026-12-25 only the flow window told it. Returns the sentences."""
    said = list(getattr(tess, "notes", None) or [])
    for text in said:
        row = QTreeWidgetItem(item, [text])
        row.setIcon(0, icon("body"))
        row.setToolTip(0, text)
    if said:
        item.setExpanded(True)
    return said


class UnitBox(QComboBox):
    """Add it with add_to(form), then follow(path edit). scale(): millimetres per unit of the file; problem(): why the
    dialog cannot be accepted yet ("" = it can)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.path, self.size_, self._key = "", None, None
        self._form = None
        self._wanted = True
        self.addItem("Choose the unit...", None)
        for text, mm in cadfile.UNITS:
            self.addItem(text, mm)
        self.setCurrentIndex(1)
        self.hint = QLabel("")
        self.hint.setWordWrap(True)
        self.currentIndexChanged.connect(lambda *_a: self._say())

    # -------------------------------------------------------------------------------------------- in a dialog
    def add_to(self, form: QFormLayout, row=None):
        """The box and its sentence as two rows of a form, hidden until a file without a unit is chosen."""
        self._form = form
        if row is None:
            form.addRow(LABEL, self)
            form.addRow("", self.hint)
        else:
            form.insertRow(row, LABEL, self)
            form.insertRow(row + 1, "", self.hint)
        self._show(False)

    def follow(self, edit):
        """Looks at the file each time the path changes."""
        edit.textChanged.connect(self.look_at)
        self.look_at(edit.text())

    def use(self, on):
        """False while the dialog uses another source than the file."""
        self._wanted = bool(on)
        self._show(self._asks())

    def look_at(self, path, scale=None):
        """`scale`: the unit this part had so far (a replaced file); else millimetres where that gives a likely size."""
        self.path = path = cadfile.clean(path)
        if self._asks():
            try:
                key = (path, os.path.getmtime(path), os.path.getsize(path))
            except OSError:
                key = None
            if key != self._key:
                self._key = key
                self.size_ = cadfile.stl_size(path) if path.lower().endswith(".stl") else None
                i = self.findData(scale if scale else 1.0)
                self.setCurrentIndex(0 if i < 0 or (self.size_ and cadfile.doubtful(self.size_, scale or 1.0)) else i)
            self._say()
        self._show(self._asks())

    def _asks(self):
        return self._wanted and not cadfile.states_unit(self.path) and os.path.isfile(self.path)

    def _show(self, on):
        if self._form is not None:
            self._form.setRowVisible(self, on)
            self._form.setRowVisible(self.hint, on)

    def _say(self):
        kind = "An STL" if self.path.lower().endswith(".stl") else "A BREP"
        mm = self.currentData()
        text, bad = f"{kind} file does not say which unit its numbers have.", False
        if self.size_:
            own = " x ".join(f"{v:.4g}" for v in self.size_)
            if mm is None:
                text += (f" They run over {own}. As millimetres the part would be only "
                         f"{cadfile.length(max(self.size_))} across." if max(self.size_) < cadfile.SMALL else
                         f" They run over {own}. As millimetres the part would be "
                         f"{cadfile.length(max(self.size_))} across.") + " Choose the unit it was saved in."
                bad = True
            else:
                bad = cadfile.doubtful(self.size_, mm)
                text += f" In this unit the part is <b>{cadfile.size_text(self.size_, mm)}</b>."
                if bad:
                    text += " Check this: few parts are that " + (
                        "small." if max(self.size_) * mm < cadfile.SMALL else "large.")
        elif mm is None:
            text += " Choose the unit it was saved in."
            bad = True
        else:
            text += " The size is shown once the model is loaded: check it there."
        self.hint.setText(text)
        self.hint.setStyleSheet("color:#a32121;" if bad else "color:#555;")

    # -------------------------------------------------------------------------------------------- the answer
    def scale(self) -> float:
        return float(self.currentData() or 1.0) if self._asks() else 1.0

    def problem(self) -> str:
        if self._asks() and self.currentData() is None:
            return "Choose the unit of the CAD file. The file itself does not say which unit its numbers have."
        return ""


def chosen_file(parent, edit, box, title="New study"):
    """The CAD file typed, pasted or browsed to in a New Study dialog; None after telling the user what is wrong with it."""
    path = cadfile.clean(edit.text())
    if path != edit.text():
        edit.setText(path)
    text = cadfile.problem(path) or box.problem()
    if text:
        QMessageBox.warning(parent, title, text)
        return None
    return path


def ask(parent, path, scale=1.0):
    """The unit of `path` as millimetres per unit, asked in a small dialog when the file does not state it. None: the
    user cancelled."""
    if cadfile.states_unit(path):
        return 1.0
    d = QDialog(parent)
    d.setWindowTitle("Unit of the CAD file")
    form = QFormLayout(d)
    form.addRow("File", QLabel(os.path.basename(path)))
    box = UnitBox(d)
    box.add_to(form)
    box.look_at(path, scale)
    bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
    ok = bb.button(QDialogButtonBox.Ok)
    ok.setEnabled(not box.problem())
    box.currentIndexChanged.connect(lambda *_a: ok.setEnabled(not box.problem()))
    bb.accepted.connect(d.accept)
    bb.rejected.connect(d.reject)
    form.addRow(bb)
    d.setMinimumWidth(460)
    d.box = box                          # (for the tests)
    return box.scale() if d.exec() == QDialog.Accepted else None
