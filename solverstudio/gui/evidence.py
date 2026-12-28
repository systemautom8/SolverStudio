"""How far the result on the screen is proven: one line under the verdict, the evidence behind it on a click, and the same
table in the exported report.

The verdict (VERIFIED, ...) says whether the solvers agree on this run. This line says something else: whether what the
study uses has been measured against exact, published or measured answers. Both are needed; solvers that agree can share a
mistake. The words, grades and ranges come from solverstudio/core/validation.py."""
from __future__ import annotations

import html
import re

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog, QDialogButtonBox, QLabel, QTextBrowser, QVBoxLayout

from ..core import validation as va

COLOUR = {"proven": ("#1e7d32", "#edf6ee"), "partly": ("#8a5300", "#fdf5e6"), "unproven": ("#a32121", "#fbeeee"),
          None: ("#4a5560", "#f0f2f4")}
KIND = {"exact": "exact solution", "manufactured": "manufactured solution", "published": "published benchmark",
        "measured": "measurement", "independent": "independent code on its own mesh",
        "same_mesh": "solvers on the same mesh", "runs": "runs only"}
MEANING = ("<b>Proven</b>: at least two solvers met an exact, published or measured reference for this very thing, within a "
           "limit fixed beforehand, and the answer did not depend on the mesh. <b>Partly proven</b>: one of these points is "
           "missing. <b>Not proven yet</b>: only solvers that agree with each other on the same mesh, or nothing. "
           "SolverStudio has no certification. Check a safety-relevant part by hand or by test as well.")


def key_of(study, fallback=""):
    """The study's key in the validation matrix: its type; a kind without types (flow, impact, ...) names itself."""
    return getattr(study, "type", "") if fallback in ("", None) else fallback


def summary(key, study, mesh=None):
    """(grade, one sentence, rows used, ranges left) of a study; never an error: the results must open without it."""
    try:
        return va.statement(va.load(), key, study, mesh)
    except Exception as e:  # noqa: BLE001
        return None, f"The evidence for this study could not be read ({type(e).__name__}: {e}).", [], []


class EvidenceLine(QLabel):
    """The line under a verdict."""

    def __init__(self, key, study, mesh=None, parent=None):
        super().__init__(parent)
        self.key, self.study, self.mesh = key, study, mesh
        grade, text, rows, left = summary(key, study, mesh)
        self.grade = grade
        fg, bg = COLOUR[grade]
        head = "Evidence" if grade is None else f"Evidence: {va.LABEL[grade].lower()}"
        body = f"<b>{head}.</b> {html.escape(text)}"
        if left:
            body += "<br><b>Outside the proven range:</b> " + "; ".join(html.escape(t) for t in left[:4]) + (
                f" and {len(left) - 4} more" if len(left) > 4 else "") + "."
        if rows:
            body += f" <a href='#' style='color:{fg}'>Show the evidence</a>"
        self.setText(body)
        self.setWordWrap(True)
        self.setTextInteractionFlags(Qt.TextBrowserInteraction)
        self.setOpenExternalLinks(False)
        self.linkActivated.connect(self.show_details)
        self.setAccessibleName("Evidence for this kind of result")
        self.setStyleSheet(f"color:{fg};background:{bg};padding:6px 8px;border-left:4px solid {fg};")

    def show_details(self, *_):
        d = QDialog(self.window())
        d.setWindowTitle("Evidence for this study")
        d.resize(1000, 700)
        lay = QVBoxLayout(d)
        tb = QTextBrowser()
        tb.setOpenExternalLinks(True)
        tb.setHtml("<div style='font-family:Segoe UI,Arial;font-size:10pt'>" + table_html(self.key, self.study, self.mesh)
                   + "</div>")
        lay.addWidget(tb)
        bb = QDialogButtonBox(QDialogButtonBox.Close)
        bb.rejected.connect(d.reject)
        lay.addWidget(bb)
        d.setAttribute(Qt.WA_DeleteOnClose)
        d.show()
        self._dialog = d
        return d


def add(lay, key, study, mesh=None):
    """Puts the line into a results panel's layout, under the verdict, and returns it."""
    line = EvidenceLine(key, study, mesh)
    lay.addWidget(line)
    return line


def report_section(key, study, tag="h2", mesh=None):
    """The evidence as a section of an exported report."""
    return f"<{tag}>Evidence for this kind of study</{tag}>" + table_html(key, study, mesh)


def _link(text):
    """Escaped text with its web addresses as links."""
    return re.sub(r"https?://[^\s<>\"')]+[^\s<>\"').,;:]", lambda m: f"<a href='{m.group(0)}'>{m.group(0)}</a>",
                  html.escape(str(text), quote=False))


def table_html(key, study, mesh=None):
    """The evidence for everything the study uses, weakest first: the dialog and the exported report show the same."""
    grade, text, rows, left = summary(key, study, mesh)
    fg = COLOUR[grade][0]
    out = [f"<p style='color:{fg}'><b>{html.escape(text)}</b></p>"]
    if left:
        out.append("<p style='color:#a32121'><b>Outside the proven range:</b></p><ul>" +
                   "".join(f"<li>{html.escape(t)}</li>" for t in left) + "</ul>")
    if not rows:
        return "".join(out)
    m = va.load()
    safety = {"high": 0, "medium": 1, "low": 2}
    out.append("<table border='1' cellspacing='0' cellpadding='4' width='100%'><tr><th align='left'>What the study uses</th>"
               "<th align='left'>Grade</th><th align='left'>Compared with</th><th align='left'>Limit</th>"
               "<th align='left'>Last result</th><th align='left'>Range covered</th></tr>")
    for r in sorted(rows, key=lambda r: (va.GRADES.index(m.grades[r["id"]]), safety.get(r["safety"], 3), r["capability"])):
        g = m.grades[r["id"]]
        ev = r["evidence"] or [None]
        why = "; ".join(va.missing(r, m.status)) if g != "proven" else ""
        span = f" rowspan='{len(ev)}'" if len(ev) > 1 else ""
        for i, e in enumerate(ev):
            out.append("<tr>")
            if i == 0:
                more = f"<br><span style='color:#555'>Not covered: {_link(r['not_covered'])}</span>" if r["not_covered"].strip() else ""
                out.append(f"<td{span} valign='top'><b>{html.escape(r['capability'])}</b>{more}</td>"
                           f"<td{span} valign='top'><span style='color:{COLOUR[g][0]}'><b>{va.LABEL[g]}</b></span>"
                           + (f"<br><span style='color:#555'>{html.escape(why)}</span>" if why else "") + "</td>")
            if e is None:
                out.append("<td>nothing yet</td><td>-</td><td>-</td>")
            else:
                s = m.status.get(e["test"])
                state = "no recorded result" if s is None else ("passed " if s["ok"] else "FAILED ") + s["when"]
                src = f"<br>{_link(e['source'])}" if e["source"].strip() else ""
                out.append(f"<td valign='top'>{KIND.get(e['kind'], e['kind'])}: {_link(e['reference'])}{src}</td>"
                           f"<td valign='top'>{html.escape(e['limit']) or 'none'}</td>"
                           f"<td valign='top'>{html.escape(str(e['last'])) or '-'}<br><span style='color:#555'>{state}</span></td>")
            if i == 0:
                out.append(f"<td{span} valign='top'>{html.escape(r['range']) or '-'}</td>")
            out.append("</tr>")
    out.append(f"</table><p style='color:#555'>{MEANING}</p>")
    return "".join(out)
