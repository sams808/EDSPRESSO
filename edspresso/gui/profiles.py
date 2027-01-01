"""Profile panel shared by the line-scan view and the map view's line tool: element profiles along a line, stacked
(one row each, names on the left in their colour) or overlaid (one axis, the legend outside the plot, right); a fit
can be drawn over its profile (`ProfileOverlay`). Also the read-only window the tools of these views put their
numbers in (`ResultWindow`).

Profiles never differ by colour alone: each has its own symbol too. "Each ÷ its maximum" scales every profile to its
own highest value so profiles of very different intensity can be compared on one axis (display only; the readout
and the data exports keep the counts).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QDialog, QDialogButtonBox, QFrame, QHeaderView,
                               QScrollArea, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)

from . import theme
from .plotkit import finite_span, pen, style_plot
from .widgets import enable_copy_menu, table_tsv, wrapping_label

ROW_PX = 70  # height of one stacked profile; with many profiles the stack scrolls
LABEL_PX = 64  # width of the profile names column
PICK_PX = 14  # a right-click this near a curve of the overlaid layout is a click on that profile
LEGEND_ROW_PX = 19  # height of one legend entry (8 pt label and its sample)
LEGEND_MARGIN_PX = 18  # frame of the legend and the margins of the layout
SYMBOLS = ("o", "s", "t", "d", "+", "x", "star", "p", "h", "t1", "t2", "t3")  # pyqtgraph symbol codes
MPL_SYMBOLS = ("o", "s", "^", "D", "P", "X", "*", "p", "h", "v", "<", ">")  # the same order in matplotlib


@dataclass
class ProfileLine:
    label: str
    y: np.ndarray  # one value per point (display units)
    sigma: np.ndarray | None  # 1 sigma band, or None
    color: str
    note: str = ""


@dataclass
class ProfileOverlay:
    """A curve drawn over one profile (a fit): dashed, in the text colour, in the units of the profile's `y`."""
    label: str  # the ProfileLine it belongs to
    x: np.ndarray
    y: np.ndarray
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


def max_factor(p: ProfileLine) -> float:
    """1 / the profile's maximum; 1 for a profile with no positive value."""
    top = np.nanmax(p.y) if np.isfinite(p.y).any() else np.nan
    return 1.0 / top if np.isfinite(top) and top > 0 else 1.0


def normalized(lines: list[ProfileLine]) -> list[ProfileLine]:
    """Each profile divided by its own maximum (sigma too); a profile with no positive value is left as is."""
    out = []
    for p in lines:
        k = max_factor(p)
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
        self.overlays: list[ProfileOverlay] = []
        self._overlay_items: list[tuple[pg.PlotItem, pg.PlotDataItem]] = []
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

    def set_overlays(self, overlays: list[ProfileOverlay]):
        """Curves drawn over their profiles (fits). The plots are not rebuilt: the zoom stays where it is."""
        self.overlays = list(overlays)
        self._draw_overlays()

    def x_range(self) -> tuple[float, float]:
        """The distance range in view (the whole profile when nothing is drawn)."""
        if self.plots:
            lo, hi = self.plots[0].vb.viewRange()[0]
            return float(lo), float(hi)
        if self.d.size:
            return float(np.nanmin(self.d)), float(np.nanmax(self.d))
        return float("nan"), float("nan")

    @property
    def scrolling(self) -> bool:
        return self.gw.minimumHeight() > self.scroll.viewport().height()

    def legend_columns(self, n: int) -> int:
        """Columns of the legend of the overlaid layout: as many as it takes for the legend to be no taller than
        the pane. One tall column made the row of the layout taller than the pane: the plot was cut at the bottom."""
        rows = max(2, (self.scroll.viewport().height() - LEGEND_MARGIN_PX) // LEGEND_ROW_PX)
        return max(1, -(-n // rows))

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        if self.legend is not None and self.legend_columns(len(self.shown())) != self.legend.columnCount:
            self.redraw()

    # ------------------------------------------------------------------ drawing
    def redraw(self):
        gw = self.gw
        gw.clear()
        t = theme.tokens()
        gw.setBackground(t.card)
        self.plots, self._vlines, self.legend = [], [], None
        self._overlay_items = []  # cleared with the rest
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
                                        pen=pen(t.line), colCount=self.legend_columns(len(lines)))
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
        self._draw_overlays()
        self._place_point()

    def _draw_overlays(self):
        for pi, item in self._overlay_items:
            pi.removeItem(item)
        self._overlay_items = []
        if not self.plots:
            return
        labels = [p.label for p in self.lines]
        for o in self.overlays:
            if o.label not in labels:
                continue
            i = labels.index(o.label)
            k = max_factor(self.lines[i]) if self.per_max else 1.0  # scaled as its profile is
            pi = self.plots[i if self.stacked else 0]
            item = pi.plot(*finite_span(o.x, np.asarray(o.y, dtype=np.float64) * k),
                           pen=pen(theme.tokens().ink, 1.8, "dash"), connect="finite")
            item.setZValue(10)  # over the profile and its symbols
            self._overlay_items.append((pi, item))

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

    def line_at_global(self, gpos) -> int | None:
        """Index of the profile at a screen position (the place of a right-click): its row in the stacked layout; on
        one shared axis, the curve nearest to it within PICK_PX pixels. None when there is none."""
        if not self.plots:
            return None
        pos = self.gw.mapToScene(self.gw.mapFromGlobal(gpos))
        if self.stacked:
            for i, pi in enumerate(self.plots):
                r = pi.sceneBoundingRect()
                if r.top() <= pos.y() <= r.bottom():
                    return i
            return None
        i = self.point_at_scene(pos)
        if i is None:
            return None
        vb = self.plots[0].vb
        best, best_px = None, float(PICK_PX)
        for j, p in enumerate(self.shown()):
            if np.isfinite(p.y[i]):
                px = abs(vb.mapViewToScene(pg.Point(float(self.d[i]), float(p.y[i]))).y() - pos.y())
                if px <= best_px:
                    best, best_px = j, px
        return best

    def _moved(self, pos):
        i = self.point_at_scene(pos)
        self.hovered.emit(-1 if i is None else i)

    def _clicked(self, ev):
        if ev.button() != Qt.MouseButton.LeftButton:
            return
        i = self.point_at_scene(ev.scenePos())
        if i is not None:
            self.clicked.emit(i)


# ------------------------------------------------------------------------------------------------ result windows
class ResidualPlot(pg.PlotWidget):
    """Residuals of a fit in units of the sigma of each point, against distance: what the fit leaves, to judge it."""

    def __init__(self, x_um: np.ndarray, residual_sigma: np.ndarray, parent=None):
        super().__init__(parent)
        self._x, self._r = np.asarray(x_um, dtype=np.float64), np.asarray(residual_sigma, dtype=np.float64)
        self.setFixedHeight(150)
        self.setMenuEnabled(False)
        self.setMouseEnabled(x=False, y=False)
        self.hideButtons()
        self.setToolTip("Residual of each fitted point (measured − fitted) over its sigma. A good fit scatters "
                        "around 0, mostly within ± 2, with no trend")
        self.restyle()

    def restyle(self):
        t = theme.tokens()
        pi = self.getPlotItem()
        pi.clear()
        style_plot(pi, self)
        pi.addItem(pg.InfiniteLine(pos=0.0, angle=0, movable=False, pen=pen(t.muted, 1.0)), ignoreBounds=True)
        for level in (-2.0, 2.0):
            pi.addItem(pg.InfiniteLine(pos=level, angle=0, movable=False, pen=pen(t.muted, 1.0, "dot")),
                       ignoreBounds=True)
        pi.plot(*finite_span(self._x, self._r), pen=None, symbol="o", symbolSize=5, symbolBrush=QColor(t.ink),
                symbolPen=pen(t.ink, 1.0))
        pi.setLabel("left", "Residual (σ)")
        pi.setLabel("bottom", "Distance along the line (µm)")
        top = max(3.0, float(np.max(np.abs(self._r))) * 1.1) if self._r.size else 3.0
        pi.setYRange(-top, top, padding=0)


@dataclass
class ResultRow:
    cells: list[str]
    tone: str = ""  # "": plain; "check": the last cell in the amber of a check; "muted": a row without a number
    color: str = ""  # colour of the first cell (the element's colour)
    tip: str = ""


class ResultWindow(QDialog):
    """The result of a tool (homogeneity of a map, step fit, statistics of a stretch of a profile): one sentence, a
    table that copies as tab-separated text (right-click, or Copy), and the explanation under it. Read-only and
    never modal: the app stays usable next to it. `content()` -> (sentence, rows, explanation) is asked again by
    `refresh` (the colours follow the theme). `extra`: a widget shown between the sentence and the table."""

    def __init__(self, parent, title: str, headers: list[tuple[str, str]],
                 content: Callable[[], tuple[str, list[ResultRow], str]], extra: QWidget | None = None):
        super().__init__(parent)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setModal(False)
        self.setWindowTitle(title)
        self._content = content
        self._extra = extra
        lay = QVBoxLayout(self)
        self.intro = wrapping_label()
        self.intro.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.intro)
        if extra is not None:
            lay.addWidget(extra)
        self.table = QTableWidget(0, len(headers))
        for c, (text, tip) in enumerate(headers):
            it = QTableWidgetItem(text)
            it.setToolTip(tip)
            self.table.setHorizontalHeaderItem(c, it)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setToolTip("Right-click to copy the selection or the whole table (tab-separated, pastes into a "
                              "spreadsheet)")
        enable_copy_menu(self.table)
        lay.addWidget(self.table, 1)
        self.notes = wrapping_label(name="hint")
        self.notes.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.notes)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        copy = bb.addButton("Copy", QDialogButtonBox.ButtonRole.ActionRole)
        copy.setToolTip("Copy the sentence, the table (tab-separated) and the explanation")
        copy.clicked.connect(lambda: QApplication.clipboard().setText(self.text()))
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.refresh()

    def refresh(self):
        intro, rows, notes = self._content()
        if self._extra is not None and hasattr(self._extra, "restyle"):
            self._extra.restyle()
        self.intro.setText(intro)
        self.notes.setText(notes)
        self.notes.setVisible(bool(notes))
        t = self.table
        t.setRowCount(len(rows))
        muted = QColor(theme.tokens().muted)
        for r, row in enumerate(rows):
            for c, text in enumerate(row.cells):
                it = QTableWidgetItem(text)
                it.setToolTip(row.tip or text)
                if row.tone == "muted":
                    it.setForeground(muted)
                elif row.tone == "check" and c == len(row.cells) - 1:
                    it.setForeground(QColor(theme.tone_color("warning")))
                elif c == 0 and row.color:
                    it.setForeground(QColor(row.color))
                t.setItem(r, c, it)

    def fit_width(self, lowest: int = 520, highest: int = 1180):
        """Wide enough for every column (no elided number), within what a laptop screen shows."""
        self.table.resizeColumnsToContents()
        self.resize(max(lowest, min(highest, self.table.horizontalHeader().length() + 48)), self.height())

    def text(self) -> str:
        parts = [self.intro.text(), table_tsv(self.table, selected_only=False), self.notes.text()]
        return "\n\n".join(p for p in parts if p)
