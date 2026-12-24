"""Profile panel shared by the line-scan view and the map view's line tool: element profiles along a line, stacked
(one row each, names on the left in their colour) or overlaid (one axis, the legend outside the plot, right).

Profiles never differ by colour alone: each has its own symbol too. "Each ÷ its maximum" scales every profile to its
own highest value so profiles of very different intensity can be compared on one axis (display only; the readout
and the data exports keep the counts).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import QFrame, QScrollArea, QVBoxLayout, QWidget

from . import theme
from .plotkit import finite_span, pen, style_plot

ROW_PX = 70  # height of one stacked profile; with many profiles the stack scrolls
LABEL_PX = 64  # width of the profile names column
SYMBOLS = ("o", "s", "t", "d", "+", "x", "star", "p", "h", "t1", "t2", "t3")  # pyqtgraph symbol codes
MPL_SYMBOLS = ("o", "s", "^", "D", "P", "X", "*", "p", "h", "v", "<", ">")  # the same order in matplotlib


@dataclass
class ProfileLine:
    label: str
    y: np.ndarray  # one value per point (display units)
    sigma: np.ndarray | None  # 1 sigma band, or None
    color: str
    note: str = ""


class _ProfileBox(pg.ViewBox):
    """x zoom and pan only; when the stack scrolls, the wheel scrolls it (Ctrl+wheel zooms)."""

    def __init__(self, panel: "ProfilePanel"):
        super().__init__(enableMenu=False)
        self.panel = panel
        self.setMouseEnabled(x=True, y=False)

    def wheelEvent(self, ev, axis=None):
        if self.panel.scrolling and not (ev.modifiers() & Qt.KeyboardModifier.ControlModifier):
            ev.ignore()
            return
        super().wheelEvent(ev, axis)


def normalized(lines: list[ProfileLine]) -> list[ProfileLine]:
    """Each profile divided by its own maximum (sigma too); a profile with no positive value is left as is."""
    out = []
    for p in lines:
        top = np.nanmax(p.y) if np.isfinite(p.y).any() else np.nan
        k = 1.0 / top if np.isfinite(top) and top > 0 else 1.0
        out.append(ProfileLine(p.label, p.y * k, None if p.sigma is None else p.sigma * k, p.color,
                               p.note + ("; divided by its maximum (display)" if k != 1.0 else "")))
    return out


class ProfilePanel(QWidget):
    hovered = Signal(int)  # point index under the mouse, -1 when outside
    clicked = Signal(int)
    context_requested = Signal(object)  # global QPoint

    def __init__(self, parent=None, empty_text: str = ""):
        super().__init__(parent)
        self.stacked = True
        self.per_max = False
        self.d = np.zeros(0)
        self.lines: list[ProfileLine] = []
        self.y_label = "Counts"
        self.x_label = "Distance along the line (µm)"
        self.point: int | None = None
        self.empty_text = empty_text
        self.gw = pg.GraphicsLayoutWidget()
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scroll.setWidget(self.gw)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.scroll)
        self.gw.scene().sigMouseMoved.connect(self._moved)
        self.gw.scene().sigMouseClicked.connect(self._clicked)
        self.gw.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.gw.customContextMenuRequested.connect(lambda pos: self.context_requested.emit(self.gw.mapToGlobal(pos)))
        self.plots: list[pg.PlotItem] = []
        self._vlines: list[pg.InfiniteLine] = []
        self.legend: pg.LegendItem | None = None
        self.redraw()

    # ------------------------------------------------------------------ data
    def set_data(self, d_um: np.ndarray, lines: list[ProfileLine], y_label: str, x_label: str | None = None):
        self.d = np.asarray(d_um, dtype=np.float64)
        self.lines = list(lines)
        self.y_label = y_label
        if x_label:
            self.x_label = x_label
        self.redraw()

    def shown(self) -> list[ProfileLine]:
        """The profiles as drawn (scaled to their maximum when per_max)."""
        return normalized(self.lines) if self.per_max else list(self.lines)

    def shown_y_label(self) -> str:
        return "Fraction of each profile's maximum" if self.per_max else self.y_label

    def set_stacked(self, on: bool):
        self.stacked = bool(on)
        self.redraw()

    def set_per_max(self, on: bool):
        self.per_max = bool(on)
        self.redraw()

    @property
    def scrolling(self) -> bool:
        return self.gw.minimumHeight() > self.scroll.viewport().height()

    # ------------------------------------------------------------------ drawing
    def redraw(self):
        gw = self.gw
        gw.clear()
        t = theme.tokens()
        gw.setBackground(t.card)
        self.plots, self._vlines, self.legend = [], [], None
        lines = self.shown()
        if not lines or self.d.size == 0:
            gw.setMinimumHeight(0)
            pi = gw.addPlot(row=0, col=0)
            style_plot(pi)
            pi.hideAxis("left")
            pi.hideAxis("bottom")
            txt = pg.TextItem(self.empty_text, color=QColor(t.muted), anchor=(0.5, 0.5))
            pi.addItem(txt)
            txt.setPos(0.5, 0.5)
            pi.setRange(xRange=(0, 1), yRange=(0, 1))
            pi.setMouseEnabled(False, False)
            return
        n = len(lines) if self.stacked else 1
        gw.setMinimumHeight(n * ROW_PX + 40 if self.stacked else 0)  # taller than the pane: it scrolls
        first = None
        for i in range(n):
            col = 1 if self.stacked else 0
            if self.stacked:
                lab = gw.addLabel(lines[i].label, row=i, col=0, color=QColor(lines[i].color), size="9pt", bold=True,
                                  justify="right")
                lab.setFixedWidth(LABEL_PX)
            pi = gw.addPlot(row=i, col=col, viewBox=_ProfileBox(self))
            pi.hideButtons()
            pi.setMenuEnabled(False)
            style_plot(pi)
            pi.getAxis("left").setWidth(52)
            pi.getAxis("left").enableAutoSIPrefix(False)
            if first is None:
                first = pi
            else:
                pi.setXLink(first)
            if i < n - 1:
                pi.getAxis("bottom").setStyle(showValues=False)
            self.plots.append(pi)
            v = pg.InfiniteLine(angle=90, movable=False, pen=pen(t.muted, 1.0, "dot"))
            v.hide()
            pi.addItem(v, ignoreBounds=True)
            self._vlines.append(v)
        if not self.stacked:
            # the legend in its own column right of the plot: it never hides a data point
            self.legend = pg.LegendItem(labelTextSize="8pt", labelTextColor=QColor(t.ink), brush=QColor(t.card),
                                        pen=pen(t.line))
            gw.addItem(self.legend, row=0, col=1)
        for i, p in enumerate(lines):
            pi = self.plots[i if self.stacked else 0]
            if p.sigma is not None:
                lo = pg.PlotDataItem(*finite_span(self.d, p.y - p.sigma), pen=pen(p.color, 0.5, "dot"))
                hi = pg.PlotDataItem(*finite_span(self.d, p.y + p.sigma), pen=pen(p.color, 0.5, "dot"))
                c = QColor(p.color)
                c.setAlpha(50)
                pi.addItem(pg.FillBetweenItem(lo, hi, brush=c))
            k = (i + 5 * (i // len(SYMBOLS))) % len(SYMBOLS)  # same rule as plot.mapline.profile_symbol
            sym = SYMBOLS[k]
            line_pen = pen(p.color, 1.4, "dash" if i >= len(SYMBOLS) else "solid")
            every = max(1, self.d.size // 30)  # symbols on ~30 points; the line carries every point
            pi.plot(*finite_span(self.d, p.y), pen=line_pen, connect="finite")
            j = np.arange(i % every, self.d.size, every)
            sym_kw = dict(symbol=sym, symbolSize=5 if sym in "o+x" else 6, symbolBrush=QColor(p.color),
                          symbolPen=pen(p.color, 1.0))
            pi.plot(self.d[j], p.y[j], pen=None, **sym_kw)
            if self.legend is not None:  # the sample shows the line with its symbol (an item not in the plot)
                self.legend.addItem(pg.PlotDataItem([], [], pen=line_pen, **sym_kw), p.label)
        self.plots[-1].setLabel("bottom", self.x_label)
        if not self.stacked:
            self.plots[0].setLabel("left", self.shown_y_label())
        self._place_point()

    def set_point(self, i: int | None):
        self.point = i
        self._place_point()

    def _place_point(self):
        for v in self._vlines:
            if self.point is None or not 0 <= self.point < self.d.size:
                v.hide()
            else:
                v.setPos(self.d[self.point])
                v.show()

    def restyle(self):
        self.redraw()

    def grab_image(self):
        return self.gw.grab()

    # ------------------------------------------------------------------ mouse
    def point_at_scene(self, pos) -> int | None:
        if self.d.size == 0:
            return None
        for pi in self.plots:
            if pi.vb.sceneBoundingRect().contains(pos):
                x = pi.vb.mapSceneToView(pos).x()
                return int(np.argmin(np.abs(self.d - x)))
        return None

    def _moved(self, pos):
        i = self.point_at_scene(pos)
        self.hovered.emit(-1 if i is None else i)

    def _clicked(self, ev):
        if ev.button() != Qt.MouseButton.LeftButton:
            return
        i = self.point_at_scene(ev.scenePos())
        if i is not None:
            self.clicked.emit(i)
