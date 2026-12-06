"""Draw the EDSPRESSO icon: an espresso cup whose steam is an EDS spectrum, white on the action teal of gui/theme.py.

    python tools/make_icon.py          # writes branding/edspresso.png (1024 px), branding/edspresso.ico,
                                       # branding/edspresso.icns and edspresso/data/edspresso_256.png (window icon)

Needs PySide6 (drawing) and Pillow (ICO / ICNS). Rerun after changing the drawing; the files are committed.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QPointF, QRectF, Qt  # noqa: E402
from PySide6.QtGui import QBrush, QColor, QGuiApplication, QImage, QPainter, QPainterPath, QPen  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from edspresso.gui.theme import LIGHT  # noqa: E402

SIZE = 1024
CUP = "#FFFFFF"
STEAM = "#BFEFE3"  # pale mint: the spectrum above the cup


def draw(size: int = SIZE) -> QImage:
    img = QImage(size, size, QImage.Format.Format_ARGB32)
    img.fill(Qt.GlobalColor.transparent)
    p = QPainter(img)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.scale(size / SIZE, size / SIZE)
    # background: rounded square (macOS-like proportions: 824 px body on a 1024 canvas)
    bg = QPainterPath()
    bg.addRoundedRect(QRectF(100, 100, 824, 824), 185, 185)
    p.fillPath(bg, QColor(LIGHT.action))
    # saucer
    p.setPen(Qt.PenStyle.NoPen)
    p.setBrush(QBrush(QColor(CUP)))
    p.drawRoundedRect(QRectF(232, 742, 560, 46), 23, 23)
    # cup body: flat rim, rounded bottom
    body = QPainterPath()
    body.moveTo(282, 500)
    body.lineTo(682, 500)
    body.cubicTo(682, 640, 640, 718, 560, 724)
    body.lineTo(404, 724)
    body.cubicTo(324, 718, 282, 640, 282, 500)
    body.closeSubpath()
    p.fillPath(body, QColor(CUP))
    # handle
    p.setBrush(Qt.BrushStyle.NoBrush)
    p.setPen(QPen(QColor(CUP), 38, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
    p.drawArc(QRectF(626, 538, 132, 116), -80 * 16, 170 * 16)
    # steam = an EDS spectrum: baseline with three peaks of different heights
    pts = [(300, 430), (360, 430), (385, 410), (402, 290), (420, 410), (450, 430), (505, 430), (522, 380),
           (538, 430), (590, 430), (610, 400), (628, 220), (646, 400), (664, 430), (724, 430)]
    path = QPainterPath(QPointF(*pts[0]))
    for x, y in pts[1:]:
        path.lineTo(QPointF(x, y))
    p.setPen(QPen(QColor(STEAM), 30, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin))
    p.drawPath(path)
    p.end()
    return img


def main() -> int:
    app = QGuiApplication.instance() or QGuiApplication([])  # noqa: F841  QPainter needs a GUI application
    branding = ROOT / "branding"
    branding.mkdir(exist_ok=True)
    big = branding / "edspresso.png"
    draw(SIZE).save(str(big))
    draw(256).save(str(ROOT / "edspresso" / "data" / "edspresso_256.png"))
    from PIL import Image
    im = Image.open(big).convert("RGBA")
    im.save(branding / "edspresso.ico", sizes=[(16, 16), (20, 20), (24, 24), (32, 32), (40, 40), (48, 48), (64, 64),
                                               (128, 128), (256, 256)])
    im.save(branding / "edspresso.icns")
    for f in (big, branding / "edspresso.ico", branding / "edspresso.icns", ROOT / "edspresso" / "data" / "edspresso_256.png"):
        print(f"wrote {f} ({f.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
