"""Small vector icons drawn with QPainter (no image assets needed)."""
from __future__ import annotations

from PySide6.QtCore import Qt, QPointF, QRectF
from PySide6.QtGui import QIcon, QPixmap, QPainter, QColor, QPen, QBrush, QPolygonF, QFont

_cache: dict[str, QIcon] = {}

BLUE = QColor("#1f6fd1")
GREEN = QColor("#2e9d48")
PURPLE = QColor("#8a3fc4")
ORANGE = QColor("#e07b16")
RED = QColor("#d23a3a")
GREY = QColor("#5b6573")
TEAL = QColor("#138a8a")


def _pm(size=64):
    pm = QPixmap(size, size)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing)
    p.scale(size / 64.0, size / 64.0)
    return pm, p


def _arrow(p, x1, y1, x2, y2, color, w=5):
    import math
    p.setPen(QPen(color, w, Qt.SolidLine, Qt.RoundCap))
    p.drawLine(QPointF(x1, y1), QPointF(x2, y2))
    a = math.atan2(y2 - y1, x2 - x1)
    h = 12
    pts = [QPointF(x2, y2),
           QPointF(x2 - h * math.cos(a - 0.45), y2 - h * math.sin(a - 0.45)),
           QPointF(x2 - h * math.cos(a + 0.45), y2 - h * math.sin(a + 0.45))]
    p.setBrush(QBrush(color))
    p.setPen(Qt.NoPen)
    p.drawPolygon(QPolygonF(pts))


def _block(p, color=GREY, x=14, y=22, w=36, h=30):
    p.setPen(QPen(color.darker(140), 2))
    p.setBrush(QBrush(color.lighter(160)))
    p.drawRect(QRectF(x, y, w, h))
    top = QPolygonF([QPointF(x, y), QPointF(x + 8, y - 8), QPointF(x + w + 8, y - 8), QPointF(x + w, y)])
    p.setBrush(QBrush(color.lighter(185)))
    p.drawPolygon(top)
    side = QPolygonF([QPointF(x + w, y), QPointF(x + w + 8, y - 8), QPointF(x + w + 8, y + h - 8), QPointF(x + w, y + h)])
    p.setBrush(QBrush(color.lighter(130)))
    p.drawPolygon(side)


def icon(name: str) -> QIcon:
    if name in _cache:
        return _cache[name]
    pm, p = _pm()
    if name == "study":
        _block(p, BLUE)
        _arrow(p, 32, 2, 32, 18, ORANGE, 4)
    elif name == "drop":
        _block(p, BLUE, 18, 12, 28, 22)
        _arrow(p, 32, 36, 32, 52, ORANGE, 4)
        p.setPen(QPen(GREY, 4))
        p.drawLine(6, 58, 58, 58)
    elif name == "impact":
        _block(p, BLUE, 6, 24, 26, 22)
        _arrow(p, 36, 34, 50, 34, ORANGE, 4)
        p.setPen(QPen(GREY, 5))
        p.drawLine(56, 10, 56, 58)
    elif name == "dynamic":
        _block(p, BLUE, 12, 26, 34, 26)
        _arrow(p, 30, 2, 30, 20, PURPLE, 4)
    elif name == "material":
        p.setPen(QPen(GREY.darker(120), 2))
        p.setBrush(QBrush(QColor("#b8c2cc")))
        p.drawEllipse(QRectF(8, 8, 48, 48))
        p.setBrush(QBrush(QColor("#e6ebf0")))
        p.drawEllipse(QRectF(16, 14, 20, 14))
    elif name == "fixture":
        p.setPen(QPen(GREEN, 3))
        p.setBrush(QBrush(GREEN.lighter(150)))
        for x in (14, 32, 50):
            p.drawPolygon(QPolygonF([QPointF(x, 22), QPointF(x - 8, 40), QPointF(x + 8, 40)]))
        p.drawLine(4, 44, 60, 44)
        for x in range(6, 62, 8):
            p.drawLine(x, 44, x - 6, 54)
    elif name == "load":
        for x in (16, 32, 48):
            _arrow(p, x, 6, x, 40, PURPLE, 4)
        p.setPen(QPen(GREY, 4))
        p.drawLine(6, 48, 58, 48)
    elif name == "pressure":
        p.setPen(QPen(PURPLE, 3))
        for x in (14, 26, 38, 50):
            _arrow(p, x, 8, x, 38, PURPLE, 3)
        p.setPen(QPen(GREY, 4))
        p.drawLine(6, 46, 58, 46)
    elif name == "velocity":
        _block(p, GREY, 8, 24, 26, 22)
        _arrow(p, 38, 34, 60, 34, TEAL, 5)
    elif name == "contact":
        _block(p, BLUE, 6, 18, 24, 20)
        _block(p, ORANGE, 30, 32, 24, 20)
    elif name == "floor":
        _arrow(p, 32, 6, 32, 34, ORANGE, 4)
        p.setPen(QPen(GREY, 3))
        p.setBrush(QBrush(QColor("#d3d8de")))
        p.drawPolygon(QPolygonF([QPointF(4, 52), QPointF(16, 40), QPointF(60, 40), QPointF(48, 52)]))
    elif name == "mesh":
        p.setPen(QPen(BLUE, 2.5))
        for k in range(4):
            p.drawLine(8 + k * 16, 8, 8 + k * 16, 56)
            p.drawLine(8, 8 + k * 16, 56, 8 + k * 16)
        for k in range(3):
            p.drawLine(8 + k * 16, 56, 24 + k * 16, 8 + 32 * 0 + 0)
    elif name == "run":
        p.setPen(Qt.NoPen)
        p.setBrush(QBrush(GREEN))
        p.drawPolygon(QPolygonF([QPointF(16, 8), QPointF(56, 32), QPointF(16, 56)]))
    elif name == "stop":
        p.setPen(Qt.NoPen)
        p.setBrush(QBrush(RED))
        p.drawRoundedRect(QRectF(12, 12, 40, 40), 6, 6)
    elif name == "results":
        grad = [QColor("#2b39c9"), QColor("#18b4d6"), QColor("#3fd13f"), QColor("#f2e01b"), QColor("#e8261f")]
        for k, c in enumerate(grad):
            p.setPen(Qt.NoPen)
            p.setBrush(QBrush(c))
            p.drawRect(QRectF(10, 50 - k * 10, 14, 10))
        _block(p, QColor("#e8261f"), 30, 26, 22, 26)
    elif name == "graph":
        p.setPen(QPen(GREY, 3))
        p.drawLine(8, 56, 58, 56)
        p.drawLine(8, 56, 8, 6)
        p.setPen(QPen(BLUE, 4))
        pts = [QPointF(10, 50), QPointF(22, 18), QPointF(32, 40), QPointF(44, 28), QPointF(56, 34)]
        for a, b in zip(pts, pts[1:]):
            p.drawLine(a, b)
    elif name == "report":
        p.setPen(QPen(GREY, 2))
        p.setBrush(QBrush(QColor("#ffffff")))
        p.drawRect(QRectF(12, 6, 40, 52))
        p.setPen(QPen(BLUE, 3))
        for y in (18, 28, 38, 48):
            p.drawLine(18, y, 46, y)
    elif name == "open":
        p.setPen(QPen(ORANGE.darker(130), 2))
        p.setBrush(QBrush(QColor("#f5c26b")))
        p.drawPolygon(QPolygonF([QPointF(6, 16), QPointF(24, 16), QPointF(28, 22), QPointF(58, 22),
                                 QPointF(58, 54), QPointF(6, 54)]))
    elif name == "save":
        p.setPen(QPen(BLUE.darker(130), 2))
        p.setBrush(QBrush(BLUE))
        p.drawRoundedRect(QRectF(8, 8, 48, 48), 4, 4)
        p.setBrush(QBrush(QColor("#ffffff")))
        p.drawRect(QRectF(18, 10, 28, 16))
        p.drawRect(QRectF(16, 36, 32, 18))
    elif name == "new":
        p.setPen(QPen(GREY, 2))
        p.setBrush(QBrush(QColor("#ffffff")))
        p.drawPolygon(QPolygonF([QPointF(14, 6), QPointF(40, 6), QPointF(52, 18), QPointF(52, 58), QPointF(14, 58)]))
        p.setPen(QPen(GREEN, 5))
        p.drawLine(33, 26, 33, 48)
        p.drawLine(22, 37, 44, 37)
    elif name == "body":
        _block(p, QColor("#7f8c99"), 12, 22, 34, 30)
    elif name == "settings":
        p.setPen(QPen(GREY, 6))
        p.setBrush(Qt.NoBrush)
        p.drawEllipse(QRectF(18, 18, 28, 28))
        for k in range(8):
            import math
            a = k * math.pi / 4
            p.drawLine(QPointF(32 + 16 * math.cos(a), 32 + 16 * math.sin(a)),
                       QPointF(32 + 24 * math.cos(a), 32 + 24 * math.sin(a)))
    elif name == "probe":
        p.setPen(QPen(RED, 4))
        p.drawLine(12, 52, 34, 30)
        p.setBrush(QBrush(RED))
        p.drawEllipse(QRectF(32, 10, 22, 22))
    elif name == "ok":
        p.setPen(QPen(GREEN, 9, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
        p.drawPolyline(QPolygonF([QPointF(12, 34), QPointF(26, 48), QPointF(52, 16)]))
    elif name == "cancel":
        p.setPen(QPen(RED, 9, Qt.SolidLine, Qt.RoundCap))
        p.drawLine(16, 16, 48, 48)
        p.drawLine(48, 16, 16, 48)
    elif name == "section":
        # a block cut in half by a plane: the kept half, its hatched cut face, the plane's outline
        _block(p, BLUE, 8, 24, 22, 30)
        p.setPen(QPen(BLUE.darker(140), 2))
        p.setBrush(QBrush(QColor("#9fb4cf")))
        face = QPolygonF([QPointF(30, 24), QPointF(38, 16), QPointF(38, 46), QPointF(30, 54)])
        p.drawPolygon(face)
        p.setPen(QPen(BLUE.darker(160), 1.5))
        for k in range(4):
            p.drawLine(QPointF(30, 30 + 7 * k), QPointF(38, 22 + 7 * k))
        p.setPen(QPen(ORANGE, 2.5, Qt.DashLine))
        p.setBrush(Qt.NoBrush)
        p.drawPolygon(QPolygonF([QPointF(28, 10), QPointF(48, 4), QPointF(48, 50), QPointF(28, 60)]))
    elif name == "measure":
        # a caliper / ruler with a dimension arrow
        p.setPen(QPen(GREY, 2))
        p.setBrush(QBrush(QColor("#f2d06b")))
        p.drawRect(QRectF(6, 36, 52, 14))
        p.setPen(QPen(GREY.darker(130), 2))
        for k in range(7):
            x = 10 + 7 * k
            p.drawLine(QPointF(x, 36), QPointF(x, 36 + (8 if k % 2 == 0 else 5)))
        _arrow(p, 30, 20, 56, 20, BLUE, 3)
        _arrow(p, 34, 20, 8, 20, BLUE, 3)
    elif name == "mass":
        # a weight with a ring
        p.setPen(QPen(GREY.darker(140), 2))
        p.setBrush(QBrush(QColor("#5b6573")))
        p.drawPolygon(QPolygonF([QPointF(16, 22), QPointF(48, 22), QPointF(58, 58), QPointF(6, 58)]))
        p.setBrush(Qt.NoBrush)
        p.setPen(QPen(GREY.darker(140), 4))
        p.drawEllipse(QRectF(24, 6, 16, 16))
        p.setPen(QPen(QColor("#ffffff")))
        p.setFont(QFont("Segoe UI", 15, QFont.Bold))
        p.drawText(QRectF(6, 28, 52, 28), Qt.AlignCenter, "kg")
    elif name == "magnet":
        # horseshoe magnet: red / blue poles
        p.setPen(QPen(RED, 11, Qt.SolidLine, Qt.FlatCap))
        p.setBrush(Qt.NoBrush)
        p.drawArc(QRectF(12, 8, 40, 40), 0, 180 * 16)
        p.drawLine(QPointF(12, 28), QPointF(12, 44))
        p.setPen(QPen(BLUE, 11, Qt.SolidLine, Qt.FlatCap))
        p.drawLine(QPointF(52, 28), QPointF(52, 44))
        p.setPen(QPen(QColor("#d8dde3"), 11, Qt.SolidLine, Qt.FlatCap))
        p.drawLine(QPointF(12, 46), QPointF(12, 58))
        p.drawLine(QPointF(52, 46), QPointF(52, 58))
    elif name == "lens":
        p.setPen(QPen(TEAL.darker(130), 2))
        p.setBrush(QBrush(QColor("#bfe6ef")))
        p.drawEllipse(QRectF(22, 4, 20, 56))
        p.setPen(QPen(RED, 2))
        for y in (16, 32, 48):
            p.drawLine(QPointF(2, y), QPointF(30, y))
            p.drawLine(QPointF(30, y), QPointF(62, 32 + (32 - y) * -0.1))
    elif name == "flame":
        p.setPen(QPen(ORANGE.darker(130), 2))
        p.setBrush(QBrush(ORANGE))
        p.drawPolygon(QPolygonF([QPointF(32, 4), QPointF(48, 30), QPointF(46, 50), QPointF(32, 60),
                                 QPointF(18, 50), QPointF(16, 30), QPointF(26, 34)]))
        p.setBrush(QBrush(QColor("#ffd54a")))
        p.setPen(Qt.NoPen)
        p.drawPolygon(QPolygonF([QPointF(32, 28), QPointF(40, 44), QPointF(32, 56), QPointF(24, 44)]))
    elif name == "warning":
        p.setPen(QPen(ORANGE.darker(120), 2))
        p.setBrush(QBrush(QColor("#ffcc33")))
        p.drawPolygon(QPolygonF([QPointF(32, 6), QPointF(60, 56), QPointF(4, 56)]))
        p.setPen(QPen(QColor("#000000"), 5))
        p.drawLine(32, 22, 32, 40)
        p.drawPoint(32, 48)
    elif name == "light":
        # light bulb with rays
        import math
        p.setPen(QPen(ORANGE, 3, Qt.SolidLine, Qt.RoundCap))
        for k in range(7):
            a = math.pi * (1.0 + k / 6.0)
            p.drawLine(QPointF(32 + 21 * math.cos(a), 26 + 21 * math.sin(a)),
                       QPointF(32 + 29 * math.cos(a), 26 + 29 * math.sin(a)))
        p.setPen(QPen(ORANGE.darker(140), 2))
        p.setBrush(QBrush(QColor("#ffd54a")))
        p.drawEllipse(QRectF(19, 13, 26, 26))
        p.setBrush(QBrush(QColor("#9aa3ad")))
        p.drawRect(QRectF(25, 38, 14, 12))
        p.drawLine(QPointF(25, 44), QPointF(39, 44))
    elif name == "mirror":
        # slanted mirror; a ray comes in and is reflected
        p.setPen(QPen(GREY.darker(130), 2))
        p.setBrush(QBrush(QColor("#d8e2ee")))
        p.drawPolygon(QPolygonF([QPointF(6, 50), QPointF(54, 38), QPointF(58, 44), QPointF(10, 56)]))
        _arrow(p, 8, 8, 30, 44, RED, 3)
        _arrow(p, 32, 42, 56, 8, RED, 3)
    elif name == "matte":
        # matte (diffuse) surface: one ray in, light scattered every way
        p.setPen(QPen(GREY.darker(130), 2))
        p.setBrush(QBrush(QColor("#f4f1ea")))
        p.drawRect(QRectF(4, 46, 56, 12))
        _arrow(p, 10, 8, 30, 44, RED, 3)
        for x2, y2 in ((10, 26), (32, 14), (54, 26)):
            _arrow(p, 32, 44, x2, y2, ORANGE, 2)
    elif name == "target":
        # target: rings with a lit centre
        p.setPen(QPen(GREEN.darker(130), 3))
        p.setBrush(QBrush(QColor("#ffffff")))
        p.drawEllipse(QRectF(6, 6, 52, 52))
        p.setBrush(QBrush(QColor("#c8e6c9")))
        p.drawEllipse(QRectF(16, 16, 32, 32))
        p.setBrush(QBrush(QColor("#ffd54a")))
        p.drawEllipse(QRectF(26, 26, 12, 12))
    else:
        p.setPen(QPen(GREY, 2))
        p.setFont(QFont("Segoe UI", 28, QFont.Bold))
        p.drawText(QRectF(0, 0, 64, 64), Qt.AlignCenter, name[:1].upper())
    p.end()
    ic = QIcon(pm)
    _cache[name] = ic
    return ic
