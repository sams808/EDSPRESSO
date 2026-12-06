"""pyqtgraph building blocks for the interactive views (on screen only; exported figures are matplotlib).

SpectrumPlot: stepped spectra with element markers, a crosshair and an energy window. Mouse:
    drag             zoom to the dragged energy range (y follows the visible data)
    wheel            zoom the energy axis around the cursor
    Shift + drag     select an energy window (map it, integrate it, normalize to it)
    Ctrl/middle drag pan
    click            identify the peak under the cursor (Elements panel)
    double-click     show everything
    right-click      the view's menu
Markers are drawn in view coordinates (their heights follow the visible range), never added to the data bounds.
"""

from __future__ import annotations

import os
from dataclasses import dataclass

os.environ.setdefault("PYQTGRAPH_QT_LIB", "PySide6")

import numpy as np  # noqa: E402
import pyqtgraph as pg  # noqa: E402
from PySide6.QtCore import QPointF, Qt, Signal  # noqa: E402
from PySide6.QtGui import QColor, QFont, QFontMetrics, QPen  # noqa: E402
from PySide6.QtWidgets import QVBoxLayout, QWidget  # noqa: E402

from ..core import identify  # noqa: E402
from ..core import lines as xlines  # noqa: E402
from . import theme  # noqa: E402

pg.setConfigOptions(antialias=True, imageAxisOrder="row-major", useNumba=False, exitCleanup=False)

LABEL_TIERS = 2  # staggered rows of line labels
RANK_HEIGHT = {1: 0.90, 2: 0.66, 3: 0.48}  # marker height as a fraction of the visible range: display only
DASH = {"solid": Qt.PenStyle.SolidLine, "dash": Qt.PenStyle.DashLine, "dot": Qt.PenStyle.DotLine,
        "dashdot": Qt.PenStyle.DashDotLine}
SERIES_DASHES = ("solid", "dash", "dashdot", "dot")


def pen(color: str, width: float = 1.0, style: str = "solid", alpha: int = 255) -> QPen:
    c = QColor(color)
    c.setAlpha(alpha)
    p = QPen(c)
    p.setWidthF(width)
    p.setCosmetic(True)
    p.setStyle(DASH.get(style, Qt.PenStyle.SolidLine))
    return p


def style_plot(plot: pg.PlotItem, background_widget=None):
    """Theme one PlotItem: axes, ticks and labels in the window's colours."""
    t = theme.tokens()
    if background_widget is not None:
        background_widget.setBackground(t.card)
    for name in ("left", "bottom", "right", "top"):
        ax = plot.getAxis(name)
        ax.setPen(pen(t.edge))
        ax.setTextPen(pen(t.ink))
        ax.label.setDefaultTextColor(QColor(t.muted))
    plot.showGrid(x=False, y=False)


@dataclass
class Curve:
    key: str
    label: str
    x_edges: np.ndarray  # n + 1 channel edges (keV)
    y: np.ndarray  # n values (display units; log is applied by the plot)
    color: str
    dash: str = "solid"
    visible: bool = True
    width: float = 1.2


class _SpectrumBox(pg.ViewBox):
    def __init__(self, owner: "SpectrumPlot"):
        super().__init__(enableMenu=False)
        self._owner = owner
        self._band: pg.LinearRegionItem | None = None
        self.setMouseEnabled(x=True, y=False)

    def mouseClickEvent(self, ev):
        x = self.mapSceneToView(ev.scenePos()).x()
        if ev.button() == Qt.MouseButton.LeftButton:
            ev.accept()
            if ev.double():
                self._owner.view_all()
            else:
                self._owner.clicked.emit(float(x))
        elif ev.button() == Qt.MouseButton.RightButton:
            ev.accept()
            self._owner.context_requested.emit(ev.screenPos().toPoint(), float(x))
        else:
            super().mouseClickEvent(ev)

    def mouseDragEvent(self, ev, axis=None):
        mods = ev.modifiers()
        if ev.button() != Qt.MouseButton.LeftButton or (mods & Qt.KeyboardModifier.ControlModifier):
            super().mouseDragEvent(ev, axis)  # pan (left with Ctrl, middle) / scale (right): pyqtgraph defaults
            return
        ev.accept()
        x0 = self.mapSceneToView(ev.buttonDownScenePos()).x()
        x1 = self.mapSceneToView(ev.scenePos()).x()
        lo, hi = sorted((x0, x1))
        window = bool(mods & Qt.KeyboardModifier.ShiftModifier)
        if ev.isStart():
            t = theme.tokens()
            c = QColor(t.action if window else t.muted)
            c.setAlpha(60)
            self._band = pg.LinearRegionItem((lo, hi), movable=False, brush=c, pen=pen(t.action if window else t.muted))
            self._band.setZValue(-5)
            self.addItem(self._band, ignoreBounds=True)
        if self._band is not None:
            self._band.setRegion((lo, hi))
        if ev.isFinish():
            if self._band is not None:
                self.removeItem(self._band)
                self._band = None
            if hi - lo <= 0:
                return
            if window:
                self._owner.window_selected.emit(float(lo), float(hi))
            else:
                self.setXRange(lo, hi, padding=0)


class SpectrumPlot(QWidget):
    hovered = Signal(float)  # energy keV under the mouse (nan when it leaves)
    clicked = Signal(float)
    window_selected = Signal(float, float)
    window_changed = Signal(float, float)  # the kept window was dragged
    context_requested = Signal(object, float)  # global QPoint, energy keV

    def __init__(self, parent=None, x_label: str = "Energy (keV)"):
        super().__init__(parent)
        self.box = _SpectrumBox(self)
        self.widget = pg.PlotWidget(viewBox=self.box)
        self.plot: pg.PlotItem = self.widget.getPlotItem()
        self.plot.setLabel("bottom", x_label)
        self.plot.setLabel("left", "Counts")
        self.plot.hideButtons()
        self.plot.getAxis("left").enableAutoSIPrefix(False)
        self.box.enableAutoRange(axis="y", enable=True)
        self.box.setAutoVisible(y=True)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.widget)
        self.legend = self.plot.addLegend(offset=(-8, 8), labelTextSize="8pt")
        self._items: dict[str, pg.PlotDataItem] = {}
        self._curves: list[Curve] = []
        self.log_y = False
        self._x_max = 1.0
        self._markers: list[tuple] = []  # (energy, rank, label, color, style)
        self._marker_items: list = []
        self.cross = pg.InfiniteLine(angle=90, movable=False)
        self.cross.setZValue(20)
        self.cross.hide()
        self.box.addItem(self.cross, ignoreBounds=True)
        self.window_item: pg.LinearRegionItem | None = None
        self.widget.scene().sigMouseMoved.connect(self._moved)
        self.box.sigRangeChanged.connect(self._layout_markers)
        self.box.sigResized.connect(self._layout_markers)
        self.empty_text = pg.TextItem("", anchor=(0.5, 0.5))
        self.box.addItem(self.empty_text, ignoreBounds=True)
        self.restyle()

    # ------------------------------------------------------------------ data
    def set_curves(self, curves: list[Curve], x_max: float | None = None, keep_view: bool = True):
        old_range = self.box.viewRange()[0] if (keep_view and self._curves) else None
        for it in self._items.values():
            self.plot.removeItem(it)
        self.legend.clear()
        self._items = {}
        self._curves = list(curves)
        for c in curves:
            y = self._display_y(c.y)
            it = pg.PlotDataItem(c.x_edges, y, stepMode="center", pen=pen(c.color, c.width, c.dash), name=c.label,
                                 connect="finite")
            it.setVisible(c.visible)
            self.plot.addItem(it)
            self._items[c.key] = it
        self._x_max = x_max if x_max is not None else (max(float(c.x_edges[-1]) for c in curves) if curves else 1.0)
        self.empty_text.setText("")
        if old_range is not None:
            self.box.setXRange(*old_range, padding=0)
        else:
            self.view_all()
        self._layout_markers()

    def curves(self) -> list[Curve]:
        """The curves as handed in (y before the log display transform), in drawing order."""
        return list(self._curves)

    def _display_y(self, y: np.ndarray) -> np.ndarray:
        y = np.asarray(y, dtype=np.float64)
        if self.log_y:
            with np.errstate(divide="ignore", invalid="ignore"):
                return np.where(y > 0, np.log10(np.where(y > 0, y, 1.0)), np.nan)
        return y

    def set_log(self, on: bool):
        self.log_y = bool(on)
        self.plot.getAxis("left").setLogMode(self.log_y)
        for c in self._curves:
            self._items[c.key].setData(c.x_edges, self._display_y(c.y))
        self.box.enableAutoRange(axis="y", enable=True)
        self._layout_markers()

    def set_y_label(self, text: str):
        self.plot.setLabel("left", text)

    def set_visible(self, key: str, on: bool):
        if key in self._items:
            self._items[key].setVisible(on)

    def show_empty(self, text: str):
        for it in self._items.values():
            self.plot.removeItem(it)
        self._items, self._curves = {}, []
        self.legend.clear()
        self.box.setRange(xRange=(0, 1), yRange=(0, 1), padding=0)
        self.empty_text.setText(text)
        self.empty_text.setPos(0.5, 0.5)
        self.set_markers([])

    def view_all(self):
        self.box.setXRange(0.0, self._x_max, padding=0.0)
        self.box.enableAutoRange(axis="y", enable=True)

    def x_range(self) -> tuple[float, float]:
        lo, hi = self.box.viewRange()[0]
        return float(lo), float(hi)

    def set_x_range(self, lo: float, hi: float):
        self.box.setXRange(lo, hi, padding=0)

    # ------------------------------------------------------------------ markers
    def set_markers(self, markers: list[tuple]):
        """markers: (energy keV, rank, label, color, style)."""
        self._markers = list(markers)
        self._layout_markers()

    def _layout_markers(self, *_):
        """Lines at every marker; labels only where they do not collide (main lines first, at most LABEL_TIERS
        staggered rows). An unlabelled line is still named in the cursor readout."""
        for it in self._marker_items:
            self.box.removeItem(it)
        self._marker_items = []
        if not self._markers:
            return
        (x0, x1), (y0, y1) = self.box.viewRange()
        w_px, h_px = max(self.box.width(), 1.0), max(self.box.height(), 1.0)
        kev_per_px = max(x1 - x0, 1e-9) / w_px
        y_per_px = (y1 - y0) / h_px
        font = QFont()
        font.setPointSizeF(7.5)
        fm = QFontMetrics(font)
        gap_kev = (fm.height() + 1) * kev_per_px  # vertical text: its height is its width on the energy axis
        tiers: list[list[float]] = [[] for _ in range(LABEL_TIERS)]
        order = sorted(self._markers, key=lambda m: (m[4] != "dash", m[1], m[0]))  # hovered candidate first
        for e, rank, label, color, style in order:
            if not (x0 <= e <= x1):
                continue
            top = y0 + (y1 - y0) * RANK_HEIGHT.get(rank, 0.45)
            seg = pg.PlotCurveItem([e, e], [y0, top], pen=pen(color, 1.0 if rank <= 2 else 0.8, style, 200))
            seg.setZValue(5)
            self.box.addItem(seg, ignoreBounds=True)
            self._marker_items.append(seg)
            if h_px < 90:  # a short plot: lines only, names in the readout
                continue
            for k, placed in enumerate(tiers):
                if all(abs(e - q) >= gap_kev for q in placed):
                    ty = min(top, y1 - 2 * y_per_px) - k * (fm.horizontalAdvance("Wm Lβ1") + 6) * y_per_px
                    if ty - (fm.horizontalAdvance(label) + 4) * y_per_px < y0:
                        break  # no room under the top: line only
                    # vertical text hanging down from the top of its line, just right of it (never crossed by
                    # its own line), on a half-opaque card so other markers do not run through it
                    bg = QColor(theme.tokens().card)
                    bg.setAlpha(215)
                    txt = pg.TextItem(label, color=QColor(color), anchor=(1.0, 0.0), angle=90, fill=bg)
                    txt.setFont(font)
                    txt.setPos(e, ty)
                    txt.setZValue(6)
                    self.box.addItem(txt, ignoreBounds=True)
                    self._marker_items.append(txt)
                    placed.append(e)
                    break

    # ------------------------------------------------------------------ energy window
    def set_window(self, lo: float | None, hi: float | None = None):
        if lo is None:
            if self.window_item is not None:
                self.box.removeItem(self.window_item)
                self.window_item = None
            return
        t = theme.tokens()
        if self.window_item is None:
            c = QColor(t.action)
            c.setAlpha(45)
            self.window_item = pg.LinearRegionItem((lo, hi), brush=c, pen=pen(t.action, 1.2))
            self.window_item.setZValue(-4)
            self.window_item.sigRegionChangeFinished.connect(self._window_moved)
            self.box.addItem(self.window_item, ignoreBounds=True)
        else:
            self.window_item.blockSignals(True)
            self.window_item.setRegion((lo, hi))
            self.window_item.blockSignals(False)

    def window(self) -> tuple[float, float] | None:
        return tuple(float(v) for v in self.window_item.getRegion()) if self.window_item is not None else None

    def _window_moved(self, *_):
        lo, hi = self.window()
        self.window_changed.emit(lo, hi)

    # ------------------------------------------------------------------ mouse
    def _moved(self, pos: QPointF):
        if not self.box.sceneBoundingRect().contains(pos):
            self.cross.hide()
            self.hovered.emit(float("nan"))
            return
        x = self.box.mapSceneToView(pos).x()
        self.cross.setPos(x)
        self.cross.show()
        self.hovered.emit(float(x))

    def leaveEvent(self, ev):
        self.cross.hide()
        self.hovered.emit(float("nan"))
        super().leaveEvent(ev)

    # ------------------------------------------------------------------ theme
    def restyle(self):
        t = theme.tokens()
        style_plot(self.plot, self.widget)
        self.cross.setPen(pen(t.muted, 1.0, "dot"))
        self.empty_text.setColor(QColor(t.muted))
        self.legend.setLabelTextColor(QColor(t.ink))
        self.legend.setBrush(QColor(t.card))
        self.legend.setPen(pen(t.line))
        self._layout_markers()

    def grab_image(self):
        return self.widget.grab()


def element_markers(elements, beam_kev: float, emin: float, emax: float) -> list[tuple]:
    """Marker tuples for the marked elements (and the hovered candidate) under the ElementSet's display options."""
    out = []
    zs = list(elements.zs)
    for z in zs:
        col = elements.color(z)
        for ln in xlines.excited_lines(z, beam_kev, emin, emax):
            if elements.all_lines or ln.rank <= 2:
                out.append((ln.energy_kev, ln.rank, ln.name, col, "solid"))
    if elements.preview is not None and elements.preview not in elements:
        col = theme.tokens().action
        for ln in xlines.excited_lines(elements.preview, beam_kev, emin, emax):
            if ln.rank <= 2:
                out.append((ln.energy_kev, ln.rank, ln.name, col, "dash"))
    if zs and elements.escape:
        for a in identify.escape_peaks(zs, beam_kev, emin, emax):
            out.append((a.energy_kev, 3, a.label, elements.color(a.parents[0].z), "dot"))
    if zs and elements.sums:
        for a in identify.sum_peaks(zs, beam_kev, emin, emax):
            out.append((a.energy_kev, 3, a.label, elements.color(a.parents[0].z), "dot"))
    return out


def edges_of(energy_kev: np.ndarray) -> np.ndarray:
    """Channel edges for a stepped curve: midpoints between channel energies, half a channel beyond each end."""
    e = np.asarray(energy_kev, dtype=np.float64)
    if e.size < 2:
        return np.array([e[0] - 0.005, e[0] + 0.005]) if e.size else np.zeros(2)
    mid = 0.5 * (e[1:] + e[:-1])
    return np.concatenate([[e[0] - (mid[0] - e[0])], mid, [e[-1] + (e[-1] - mid[-1])]])
