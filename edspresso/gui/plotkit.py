"""pyqtgraph building blocks for the interactive views (on screen only; exported figures are matplotlib).

SpectrumPlot: stepped spectra with element markers, a crosshair and an energy window. Mouse:
    drag             zoom to the dragged energy range (y follows the visible data)
    wheel            zoom the energy axis around the cursor
    wheel on y axis  zoom the y axis around the cursor (also Shift + wheel in the plot); double-click to refit y
    Shift + drag     select an energy window (map it, integrate it, normalize to it)
    Ctrl/middle drag pan
    click            identify the peak under the cursor (Elements panel)
    Ctrl + click     add a background point there (mode "through my points")
    double-click     show everything
    right-click      the view's menu
Log scale and legend are remembered for every spectrum plot (settings keys spectrum/log_y, spectrum/legend), so a
new dataset opens the way the last one was shown; axis ranges are not kept (they differ between spectra).
Markers are drawn in view coordinates (their heights follow the visible range), never added to the data bounds.
Peak areas (set_areas): each marked element's fitted line family (core.fitnet.decompose: every line of the family,
e.g. Ba Lα, Lβ1, Lβ2, Lγ1) shaded as a band of its fitted counts on top of the display continuum and of the
overlapping families; the counts of the Net intensities table and of the Composition tab. Display only, toggled by
add_areas_toggle (settings key spectrum/peak_areas); fits run in the background (submit_decompositions).
Background (add_background_menu): the display continuum under the bands, one of core.background.MODES (settings key
spectrum/background, remembered for every plot), drawn as a dashed curve (spectrum/show_background); EDAX's stored
background points and the user's own points (energies, kept per dataset in background_points/<sha1 of the key>) are
drawn as markers on each spectrum.
"""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass, field, replace

os.environ.setdefault("PYQTGRAPH_QT_LIB", "PySide6")

import numpy as np  # noqa: E402
import pyqtgraph as pg  # noqa: E402
from PySide6.QtCore import QPointF, Qt, Signal  # noqa: E402
from PySide6.QtGui import (QActionGroup, QBrush, QColor, QFont, QFontMetrics, QPainterPath, QPen,  # noqa: E402
                           QPolygonF)
from PySide6.QtWidgets import (QColorDialog, QGraphicsPathItem, QInputDialog, QMenu, QVBoxLayout,  # noqa: E402
                               QWidget)

from ..core import identify  # noqa: E402
from ..core import lines as xlines  # noqa: E402
from . import theme  # noqa: E402

pg.setConfigOptions(antialias=True, imageAxisOrder="row-major", useNumba=False, exitCleanup=False)

LABEL_TIERS = 2  # staggered rows of line labels
LABEL_REACH_PX = 30.0  # a line label is drawn only where it can sit this close to its line: further away it reads as
# the label of another line (with 19 marked elements the labels fanned over the whole plot). The line itself stays,
# is named in the cursor read-out, and gets its label when the view is zoomed in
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


def finite_span(x, y, step: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """A curve from its first to its last finite sample: what a curve item is given (display only; samples that are
    not finite are not drawn, and gaps inside the span stay gaps).

    A curve with connect="finite" that starts on a sample that is not finite becomes a QPainterPath whose first
    sub-path is a MoveTo alone (pyqtgraph `arrayToQPath`, stream route). Qt's stroker for cosmetic pens of 1 px or
    less then reads the point before the first one, outside its buffer (`QCosmeticStroker::drawPath`, closed
    sub-path branch, `p[-4]`; qtbase 5.0 to 6.11): a segmentation fault on macOS, where that buffer starts a memory
    page once the curve has 8192 points (the dashed continuum curve, Intel build of 0.2.0).
    `step`: `x` holds the bin edges, one more than `y`."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    ok = np.isfinite(y) & ((np.isfinite(x[:-1]) & np.isfinite(x[1:])) if step else np.isfinite(x))
    idx = np.flatnonzero(ok)
    if idx.size == 0:
        return x[:1 if step else 0], y[:0]
    lo, hi = int(idx[0]), int(idx[-1]) + 1
    return x[lo:hi + 1 if step else hi], y[lo:hi]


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


@dataclass
class Area:
    """A shaded integration window: channels x_edges[k]..x_edges[k + 1] between base[k] and top[k] (curve units)."""
    key: str  # the curve it belongs to (hidden with it)
    x_edges: np.ndarray  # m + 1 edges (keV)
    top: np.ndarray  # m values: the curve
    base: np.ndarray  # m values: the background under it
    color: str
    text: str  # for the cursor readout


AREA_ALPHA = 80  # fill opacity of a peak area (0-255): display only


@dataclass
class BackgroundCurve:
    """The display continuum of one curve: y per channel (curve units), and its points (energy keV, level)."""
    key: str
    x_edges: np.ndarray
    y: np.ndarray
    color: str
    text: str = ""  # for the cursor readout
    user_points: list = field(default_factory=list)
    edax_points: list = field(default_factory=list)


POINT_PICK_KEV = 0.08  # a right-click this close to one of the user's points offers to remove it: display only


def areas_on_setting() -> bool:
    from .widgets import settings
    return str(settings().value("spectrum/peak_areas", "true")).lower() == "true"


def _flag_setting(key: str, default: bool) -> bool:
    from .widgets import settings
    return str(settings().value(key, "true" if default else "false")).lower() == "true"


def _save_flag(key: str, on: bool):
    from .widgets import settings
    settings().setValue(key, "true" if on else "false")


Y_WHEEL_STEP = 1.02  # zoom factor per wheel unit (pyqtgraph's own step): display only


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
            if ev.modifiers() & Qt.KeyboardModifier.ControlModifier:
                self._owner.add_background_point(float(x))
            elif ev.double():
                self._owner.view_all()
            else:
                self._owner.clicked.emit(float(x))
        elif ev.button() == Qt.MouseButton.RightButton:
            ev.accept()
            self._owner.context_requested.emit(ev.screenPos().toPoint(), float(x))
        else:
            super().mouseClickEvent(ev)

    def wheelEvent(self, ev, axis=None):
        """Wheel over the y axis, or Shift + wheel in the plot: zoom y around the cursor (y autorange off until a
        double-click or View all). Otherwise pyqtgraph's own wheel: zoom the energy axis."""
        shift = bool(ev.modifiers() & Qt.KeyboardModifier.ShiftModifier)
        if axis == 1 or (axis is None and shift):
            ev.accept()
            d = ev.delta() if hasattr(ev, "delta") else ev.angleDelta().y()
            if not d and hasattr(ev, "angleDelta"):  # Shift turns a vertical wheel into a horizontal one on some systems
                d = ev.angleDelta().x()
            if not d:
                return
            f = Y_WHEEL_STEP ** (-d / 8.0)
            y = self.mapSceneToView(ev.scenePos()).y()
            (y0, y1) = self.viewRange()[1]
            self.enableAutoRange(axis="y", enable=False)
            self.setYRange(y + (y0 - y) * f, y + (y1 - y) * f, padding=0)
            return
        super().wheelEvent(ev, axis)

    def mouseDragEvent(self, ev, axis=None):
        mods = ev.modifiers()
        if axis is not None and ev.button() == Qt.MouseButton.LeftButton:
            # a drag that starts on an axis scrolls the plot along it: the energy axis sideways, the counts axis up
            # and down (the y axis then stops following the data until View all or a double-click)
            ev.accept()
            now, last = self.mapSceneToView(ev.scenePos()), self.mapSceneToView(ev.lastScenePos())
            if axis == 0:
                self.translateBy(x=last.x() - now.x())
            else:
                self.enableAutoRange(axis="y", enable=False)
                self.translateBy(y=last.y() - now.y())
            return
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
    background_changed = Signal()  # mode or points changed: the views refit their areas

    def __init__(self, parent=None, x_label: str = "Energy (keV)"):
        super().__init__(parent)
        self.box = _SpectrumBox(self)
        self.widget = pg.PlotWidget(viewBox=self.box)
        self.plot: pg.PlotItem = self.widget.getPlotItem()
        self.plot.setLabel("bottom", x_label)
        self.plot.setLabel("left", "Counts")
        self.plot.hideButtons()
        self.plot.getAxis("left").enableAutoSIPrefix(False)
        # the cursor says an axis can be dragged (scroll) as the wheel over it zooms
        self.plot.getAxis("bottom").setCursor(Qt.CursorShape.SizeHorCursor)
        self.plot.getAxis("left").setCursor(Qt.CursorShape.SizeVerCursor)
        self.box.enableAutoRange(axis="y", enable=True)
        self.box.setAutoVisible(y=True)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.widget)
        self.legend = self.plot.addLegend(offset=(-8, 8), labelTextSize="8pt")
        self._items: dict[str, pg.PlotDataItem] = {}
        self._curves: list[Curve] = []  # as drawn (with the user's names and colours)
        self._given: list[Curve] = []  # as handed in by the view
        self.user_names: dict[str, tuple[str, str]] = {}  # key -> (name it replaces, new name)
        self.user_colors: dict[str, str] = {}  # key -> colour chosen by the user
        # an invisible envelope above the data: autorange leaves room for the line labels at the top
        # cosmetic pen: a plain QPen is 1 data unit wide, and pyqtgraph pads the bounds by it (0.7 decade on log)
        self._headroom = pg.PlotDataItem([], [], pen=pg.mkPen(QColor(0, 0, 0, 0), width=1))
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
        self._areas: list[Area] = []
        self._area_items: list = []
        self.areas_on = areas_on_setting()
        from ..core.background import DEFAULT_MODE, MODES
        from .widgets import settings
        mode = str(settings().value("spectrum/background", DEFAULT_MODE))
        self.background_mode = mode if mode in MODES else DEFAULT_MODE
        self.show_background = _flag_setting("spectrum/show_background", True)
        self.show_edax_points = _flag_setting("spectrum/edax_points", False)
        self.points_kev: list[float] = []
        self._points_key: str | None = None
        self._backgrounds: list[BackgroundCurve] = []
        self._bg_items: list = []
        self.restyle()
        # the last display choices of any spectrum plot (not the axis ranges)
        if _flag_setting("spectrum/log_y", False):
            self.set_log(True, remember=False)
        self.legend_on = _flag_setting("spectrum/legend", True)  # the user's choice (Display > Legend)
        # set by a view that names a single curve in a line of its own beside the plot ("Spectrum: whole map
        # · counts · live time"): a legend of one entry would say it again, in the plot
        self.named_beside = False
        self._sync_legend()

    # ------------------------------------------------------------------ data
    def set_curves(self, curves: list[Curve], x_max: float | None = None, keep_view: bool = True):
        old_range = self.box.viewRange()[0] if (keep_view and self._curves) else None
        for it in self._items.values():
            self.plot.removeItem(it)
        self.legend.clear()
        self._items = {}
        self._given = list(curves)
        curves = [replace(c, label=self.shown_name(c.key, c.label), color=self.user_colors.get(c.key, c.color))
                  for c in curves]
        self._curves = list(curves)
        for c in curves:
            x, y = finite_span(c.x_edges, self._display_y(c.y), step=True)
            it = pg.PlotDataItem(x, y, stepMode="center", pen=pen(c.color, c.width, c.dash), name=c.label,
                                 connect="finite")
            it.setVisible(c.visible)
            self.plot.addItem(it)
            self._items[c.key] = it
        self._x_max = x_max if x_max is not None else (max(float(c.x_edges[-1]) for c in curves) if curves else 1.0)
        self.empty_text.setText("")
        self._areas = []
        self._backgrounds = []
        self._draw_areas()
        self._update_headroom()
        if old_range is not None:
            self.box.setXRange(*old_range, padding=0)
        else:
            self.view_all()
        self._sync_legend()
        self._layout_markers()

    def curves(self) -> list[Curve]:
        """The curves as drawn (y before the log display transform; the user's names and colours), in order."""
        return list(self._curves)

    # ---- the user's names and colours of the curves (kept while the view lives)
    def shown_name(self, key: str, default: str) -> str:
        """The user's name of a curve, as long as the curve still shows what it showed when renamed."""
        old_new = self.user_names.get(key)
        return old_new[1] if old_new is not None and old_new[0] == default else default

    def shown_color(self, key: str, default: str) -> str:
        return self.user_colors.get(key, default)

    def rename_curve(self, key: str, name: str | None):
        given = next((c for c in self._given if c.key == key), None)
        if given is None:
            return
        if name and name.strip() and name.strip() != given.label:
            self.user_names[key] = (given.label, name.strip())
        else:
            self.user_names.pop(key, None)
        self.set_curves(self._given, self._x_max, keep_view=True)

    def recolor_curve(self, key: str, color: str | None):
        if color:
            self.user_colors[key] = QColor(color).name()
        else:
            self.user_colors.pop(key, None)
        self.set_curves(self._given, self._x_max, keep_view=True)

    def curve_near(self, global_pos, tol_px: float = 10.0) -> Curve | None:
        """The visible curve passing closest to a screen point (within tol_px), or None."""
        sp = self.widget.mapToScene(self.widget.mapFromGlobal(global_pos))
        if not self.box.sceneBoundingRect().contains(sp):
            return None
        # distance in pixels to the drawn step line (flats and risers) of the channels within tol_px: one pixel can
        # span several channels, so the channel under the cursor alone misses a click on a peak top or a flank
        o = self.box.mapViewToScene(QPointF(0.0, 0.0))
        u = self.box.mapViewToScene(QPointF(1.0, 1.0))
        sx, sy = u.x() - o.x(), u.y() - o.y()  # scene px per view unit (linear view box)
        if sx == 0 or sy == 0:
            return None
        x = (sp.x() - o.x()) / sx
        dx_view = tol_px / abs(sx)
        best = None
        for c in self._curves:
            if not c.visible:
                continue
            i0 = max(0, int(np.searchsorted(c.x_edges, x - dx_view)) - 1)
            i1 = min(len(c.y), int(np.searchsorted(c.x_edges, x + dx_view)) + 1)
            if i0 >= i1:
                continue
            ys = o.y() + sy * self._display_y(np.asarray(c.y[i0:i1]))
            xa = o.x() + sx * np.asarray(c.x_edges[i0:i1], dtype=np.float64)
            xb = o.x() + sx * np.asarray(c.x_edges[i0 + 1:i1 + 1], dtype=np.float64)
            ok = np.isfinite(ys)
            if not ok.any():
                continue
            # flats: channel k from xa to xb at ys[k]
            dxf = np.maximum.reduce([xa - sp.x(), np.zeros_like(xa), sp.x() - xb])
            d = np.hypot(dxf, ys - sp.y())[ok]
            # risers: at xb[k] from ys[k] to ys[k + 1] (both finite)
            if len(ys) > 1:
                y0, y1 = ys[:-1], ys[1:]
                both = np.isfinite(y0) & np.isfinite(y1)
                if both.any():
                    lo, hi = np.minimum(y0, y1)[both], np.maximum(y0, y1)[both]
                    dyr = np.maximum.reduce([lo - sp.y(), np.zeros_like(lo), sp.y() - hi])
                    d = np.concatenate([d, np.hypot(xb[:-1][both] - sp.x(), dyr)])
            dmin = float(d.min())
            if dmin <= tol_px and (best is None or dmin < best[0]):
                best = (dmin, c)
        return best[1] if best else None

    def _place_legend(self, below_px: float):
        """The legend under the row of line labels (never over them)."""
        want = (-8, 8 + int(below_px))
        if getattr(self, "_legend_offset", None) != want:
            self._legend_offset = want
            self.legend.anchor(itemPos=(1, 0), parentPos=(1, 0), offset=want)

    def set_legend_visible(self, on: bool, remember: bool = True):
        self.legend_on = bool(on)
        self._sync_legend()
        if remember:
            _save_flag("spectrum/legend", bool(on))

    def _sync_legend(self):
        """The legend shows when the user wants it and it says something: not for a single curve that the view
        names beside the plot (`named_beside`)."""
        drawn = sum(1 for c in self._curves if c.visible)
        self.legend.setVisible(self.legend_on and not (self.named_beside and drawn <= 1))

    def _update_headroom(self):
        """Room above the data for the line labels: an invisible copy of the highest curve, raised (counts in the
        y autorange of the visible x range, so it follows zooming)."""
        if self._headroom.scene() is None:
            self.plot.addItem(self._headroom)
        shown = [c for c in self._curves if c.visible]
        if not shown or not self._markers:
            self._headroom.setData([], [])
            return
        top = None
        for c in shown:
            y = np.asarray(c.y, dtype=np.float64)
            top = y if top is None or len(y) != len(top) else np.fmax(top, y)
        c0 = shown[0]
        if len(top) != len(c0.y):
            self._headroom.setData([], [])
            return
        centres = 0.5 * (c0.x_edges[:-1] + c0.x_edges[1:])
        if self.log_y:
            with np.errstate(divide="ignore", invalid="ignore"):
                y = np.where(top > 0, np.log10(np.where(top > 0, top, 1.0)) + 0.35, np.nan)  # 2.2x above, in decades
        else:
            y = top * 1.3
        self._headroom.setData(*finite_span(centres, y), connect="finite")

    def _display_y(self, y: np.ndarray) -> np.ndarray:
        y = np.asarray(y, dtype=np.float64)
        if self.log_y:
            with np.errstate(divide="ignore", invalid="ignore"):
                return np.where(y > 0, np.log10(np.where(y > 0, y, 1.0)), np.nan)
        return y

    def set_log(self, on: bool, remember: bool = True):
        self.log_y = bool(on)
        if remember:
            _save_flag("spectrum/log_y", self.log_y)
        self.plot.getAxis("left").setLogMode(self.log_y)
        for c in self._curves:
            self._items[c.key].setData(*finite_span(c.x_edges, self._display_y(c.y), step=True))
        self._update_headroom()
        self.box.enableAutoRange(axis="y", enable=True)
        self._layout_markers()
        self._draw_areas()

    def set_y_label(self, text: str):
        self.plot.setLabel("left", text)

    def set_visible(self, key: str, on: bool):
        if key in self._items:
            self._items[key].setVisible(on)
            self._curves = [replace(c, visible=on) if c.key == key else c for c in self._curves]
            self._update_headroom()
            self._draw_areas()
            self._sync_legend()

    def show_empty(self, text: str):
        for it in self._items.values():
            self.plot.removeItem(it)
        self._items, self._curves, self._given = {}, [], []
        self._areas = []
        self._backgrounds = []
        self._draw_areas()
        self.legend.clear()
        self.box.setRange(xRange=(0, 1), yRange=(0, 1), padding=0)
        self.empty_text.setText(text)
        self.empty_text.setPos(0.5, 0.5)
        self.set_markers([])

    # ------------------------------------------------------------------ peak areas
    def set_areas(self, areas: list[Area]):
        self._areas = list(areas)
        self._draw_areas()

    def set_areas_visible(self, on: bool):
        from .widgets import settings
        self.areas_on = bool(on)
        settings().setValue("spectrum/peak_areas", "true" if on else "false")
        self._draw_areas()

    def areas(self) -> list[Area]:
        return list(self._areas)

    # ------------------------------------------------------------------ background
    def background_state(self) -> tuple[str, tuple[float, ...]]:
        """(mode, the user's points in keV) of this plot, as core.fitnet.decompose takes them."""
        return self.background_mode, tuple(self.points_kev)

    def set_background_mode(self, mode: str, remember: bool = True):
        from ..core.background import MODES
        from .widgets import settings
        if mode not in MODES or mode == self.background_mode:
            return
        self.background_mode = mode
        if remember:
            settings().setValue("spectrum/background", mode)
        self.background_changed.emit()

    def set_background_visible(self, on: bool):
        self.show_background = bool(on)
        _save_flag("spectrum/show_background", self.show_background)
        self._draw_areas()

    def set_edax_points_visible(self, on: bool):
        self.show_edax_points = bool(on)
        _save_flag("spectrum/edax_points", self.show_edax_points)
        self._draw_areas()

    def set_points_key(self, key: str | None):
        """The dataset whose background points this plot edits (points are kept per dataset, as energies)."""
        from .widgets import settings
        self._points_key = None if key is None else "background_points/" + hashlib.sha1(key.encode("utf-8")).hexdigest()
        pts: list[float] = []
        if self._points_key is not None:
            try:
                pts = [float(v) for v in json.loads(str(settings().value(self._points_key, "[]")))]
            except (TypeError, ValueError):
                pts = []
        self.points_kev = sorted(pts)

    def _save_points(self):
        from .widgets import settings
        if self._points_key is not None:
            if self.points_kev:
                settings().setValue(self._points_key, json.dumps([round(p, 4) for p in self.points_kev]))
            else:
                settings().remove(self._points_key)
        self.background_changed.emit()

    def add_background_point(self, energy_kev: float):
        """Add a point (and draw the continuum through the user's points)."""
        if not np.isfinite(energy_kev) or energy_kev <= 0:
            return
        self.points_kev = sorted(self.points_kev + [round(float(energy_kev), 4)])
        if self.background_mode != "manual":
            self.set_background_mode("manual")  # emits; the save below emits again (a newer fit replaces the older)
        self._save_points()

    def point_near(self, energy_kev: float, tol_kev: float = POINT_PICK_KEV) -> float | None:
        if not self.points_kev or not np.isfinite(energy_kev):
            return None
        p = min(self.points_kev, key=lambda v: abs(v - energy_kev))
        return p if abs(p - energy_kev) <= tol_kev else None

    def remove_background_point(self, energy_kev: float):
        if energy_kev in self.points_kev:
            self.points_kev = [p for p in self.points_kev if p != energy_kev]
            self._save_points()

    def clear_background_points(self):
        if self.points_kev:
            self.points_kev = []
            self._save_points()

    def set_backgrounds(self, curves: list[BackgroundCurve]):
        self._backgrounds = list(curves)
        self._draw_areas()

    def backgrounds(self) -> list[BackgroundCurve]:
        return list(self._backgrounds)

    def _draw_backgrounds(self, shown: set):
        t = theme.tokens()
        for b in self._backgrounds:
            if b.key not in shown or len(b.y) == 0:
                continue
            if self.show_background:
                x, y = finite_span(b.x_edges, self._display_y(np.where(np.asarray(b.y) > 0, b.y, np.nan)), step=True)
                line = pg.PlotDataItem(x, y, stepMode="center", pen=pen(b.color, 1.0, "dash", 230), connect="finite")
                line.setZValue(-3)
                self.box.addItem(line, ignoreBounds=True)
                self._bg_items.append(line)
            for pts, symbol, on in ((b.user_points, "o", True),
                                    (b.edax_points, "d", self.show_edax_points or self.background_mode == "edax")):
                pts = [(e, lv) for e, lv in pts if lv > 0] if self.log_y else list(pts)
                if not on or not pts:
                    continue
                xs = [e for e, _ in pts]
                ys = list(self._display_y(np.array([lv for _, lv in pts])))
                sc = pg.ScatterPlotItem(xs, ys, symbol=symbol, size=9, pen=pen(t.ink, 1.2), brush=QBrush(QColor(b.color)))
                sc.setZValue(30)
                self.box.addItem(sc, ignoreBounds=True)
                self._bg_items.append(sc)

    def _draw_areas(self):
        for it in self._area_items + self._bg_items:
            self.box.removeItem(it)
        self._area_items = []
        self._bg_items = []
        self._draw_backgrounds({c.key for c in self._curves if c.visible})
        if not self.areas_on:
            return
        shown = {c.key for c in self._curves if c.visible}
        for a in self._areas:
            if a.key not in shown or len(a.top) == 0:
                continue
            top, base = self._display_y(a.top), self._display_y(a.base)
            if self.log_y:
                # display only: a background <= 0 has no logarithm; draw it at the lowest positive value of the window
                pos = np.concatenate([a.base[a.base > 0], a.top[a.top > 0]])
                if pos.size == 0:
                    continue
                floor = float(np.log10(pos.min()))
                base = np.where(np.isfinite(base), base, floor)
                top = np.where(np.isfinite(top), top, base)
            x = np.asarray(a.x_edges, dtype=np.float64)
            pts = []
            for k in range(len(top)):
                pts += [QPointF(x[k], top[k]), QPointF(x[k + 1], top[k])]
            for k in range(len(base) - 1, -1, -1):
                pts += [QPointF(x[k + 1], base[k]), QPointF(x[k], base[k])]
            path = QPainterPath()
            path.setFillRule(Qt.FillRule.WindingFill)  # odd-even (the default) leaves holes at the steps
            path.addPolygon(QPolygonF(pts))
            path.closeSubpath()
            fill = QGraphicsPathItem(path)
            col = QColor(a.color)
            col.setAlpha(AREA_ALPHA)
            fill.setBrush(QBrush(col))
            fill.setPen(QPen(Qt.PenStyle.NoPen))
            fill.setZValue(-5)
            centres = 0.5 * (x[1:] + x[:-1])
            line = pg.PlotCurveItem(centres, base, pen=pen(a.color, 1.0, "dash", 200))
            line.setZValue(-4)
            for it in (fill, line):
                self.box.addItem(it, ignoreBounds=True)
                self._area_items.append(it)

    def areas_at(self, energy_kev: float) -> list[str]:
        """Readout texts of the shown peak areas containing an energy; where there is none, the texts of the drawn
        continua (mode, Duane-Hunt limit, problems)."""
        if not np.isfinite(energy_kev):
            return []
        shown = {c.key for c in self._curves if c.visible}
        out = [a.text for a in self._areas
               if self.areas_on and a.key in shown and len(a.x_edges) and a.x_edges[0] <= energy_kev <= a.x_edges[-1]]
        return out or (self.background_texts() if self.show_background else [])

    def background_texts(self) -> list[str]:
        """Readout texts of the drawn continua (mode, Duane-Hunt limit, problems)."""
        shown = {c.key for c in self._curves if c.visible}
        return [b.text for b in self._backgrounds if b.key in shown and b.text]

    def view_all(self):
        self.box.setXRange(0.0, self._x_max, padding=0.0)
        self.box.enableAutoRange(axis="y", enable=True)

    def fit_y(self):
        """The y axis back to the data (after a change of scale); the energy range stays."""
        self.box.enableAutoRange(axis="y", enable=True)

    def x_range(self) -> tuple[float, float]:
        lo, hi = self.box.viewRange()[0]
        return float(lo), float(hi)

    def set_x_range(self, lo: float, hi: float):
        self.box.setXRange(lo, hi, padding=0)

    # ------------------------------------------------------------------ markers
    def set_markers(self, markers: list[tuple]):
        """markers: (energy keV, rank, label, color, style)."""
        had = bool(self._markers)
        self._markers = list(markers)
        if had != bool(self._markers):
            self._update_headroom()
        self._layout_markers()

    def _layout_markers(self, *_):
        """Lines at every marker. Labels (main lines first, the hovered candidate before all) in a row along the
        top, each centred on its line; crowded labels move sideways, by LABEL_REACH_PX at most, and an elbow joins
        them to their line. Labels that do not fit near their line are left out: the line is still named in the
        cursor readout, and labelled when the view is zoomed in."""
        from ..plot.spectrum import _spread
        for it in self._marker_items:
            self.box.removeItem(it)
        self._marker_items = []
        if not self._markers:
            self._place_legend(0.0)
            return
        (x0, x1), (y0, y1) = self.box.viewRange()
        w_px, h_px = max(self.box.width(), 1.0), max(self.box.height(), 1.0)
        kev_per_px = max(x1 - x0, 1e-9) / w_px
        y_per_px = (y1 - y0) / h_px
        font = QFont()
        font.setPointSizeF(7.5)
        fm = QFontMetrics(font)
        lab_w = fm.height() + 2.0  # vertical text: its height is its width on the energy axis
        inview = [m for m in self._markers if x0 <= m[0] <= x1]
        chosen, at_px = [], []  # the labels kept and the pixel of their lines
        if h_px >= 90:
            room = int((2 * LABEL_REACH_PX + lab_w) // (lab_w + 2))  # labels that fit within reach of one place
            for m in sorted(inview, key=lambda m: (m[4] != "dash", m[1], m[0])):
                if (len(chosen) + 1) * (lab_w + 2) > w_px - 4:
                    break
                x = (m[0] - x0) / kev_per_px
                if sum(1 for q in at_px if abs(q - x) <= LABEL_REACH_PX) >= room:
                    continue  # no place left near its line (the quick test; the exact one follows)
                trial = at_px + [x]
                lefts, _ = _spread(trial, [lab_w] * len(trial), 2.0, w_px - 2.0, 2.0)
                if max(abs(left + lab_w / 2 - q) for left, q in zip(lefts, trial)) <= LABEL_REACH_PX:
                    chosen.append(m)
                    at_px.append(x)
        chosen.sort(key=lambda m: m[0])
        lengths = [fm.horizontalAdvance(m[2]) + 8.0 for m in chosen]
        lefts, _ = _spread([(m[0] - x0) / kev_per_px for m in chosen], [lab_w] * len(chosen), 2.0, w_px - 2.0, 2.0)
        top_y = y1 - 3 * y_per_px
        elbow_px = 10.0
        knee_y = top_y - (max(lengths, default=0.0) + 3.0 + elbow_px) * y_per_px  # under every label
        self._place_legend(max(lengths, default=0.0) + elbow_px + 6.0 if chosen else 0.0)
        bg = QColor(theme.tokens().card)
        bg.setAlpha(215)
        labelled = {}
        for m, left, length in zip(chosen, lefts, lengths):
            labelled[id(m)] = (x0 + (left + lab_w / 2) * kev_per_px, top_y - length * y_per_px)
        for m in inview:
            e, rank, label, color, style = m
            p = pen(color, 1.0 if rank <= 2 else 0.8, style, 200)
            if id(m) in labelled:
                xa, bottom = labelled[id(m)]
                if abs(xa - e) <= 1.0 * kev_per_px:
                    xs, ys = [e, e], [y0, bottom - 2 * y_per_px]
                else:  # up its energy to the knee, slanted to the label, up into it
                    up = knee_y + elbow_px * y_per_px
                    xs, ys = [e, e, xa, xa], [y0, knee_y, up, bottom - 2 * y_per_px]
                txt = pg.TextItem(label, color=QColor(color), anchor=(1.0, 0.5), angle=90, fill=bg)
                txt.setFont(font)
                txt.setPos(xa, top_y)  # the end of the text at the top, centred on xa
                txt.setZValue(6)
                self.box.addItem(txt, ignoreBounds=True)
                self._marker_items.append(txt)
            else:
                top = min(y0 + (y1 - y0) * RANK_HEIGHT.get(rank, 0.45), knee_y if chosen else y1)
                xs, ys = [e, e], [y0, top]
            seg = pg.PlotCurveItem(xs, ys, pen=p)
            seg.setZValue(5)
            self.box.addItem(seg, ignoreBounds=True)
            self._marker_items.insert(0, seg)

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


def element_markers(elements, beam_kev: float, emin: float, emax: float, spectra=()) -> list[tuple]:
    """Marker tuples for the marked elements (and the hovered candidate) under the ElementSet's display options.
    spectra: the spectra of the plot; the sum peaks drawn are those that can stand out of them
    (`identify.sum_peaks_shown`)."""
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
        for a in identify.sum_peaks_shown(spectra, zs, beam_kev, emin, emax):
            out.append((a.energy_kev, 3, a.label, elements.color(a.parents[0].z), "dot"))
    drawn = {m[2] for m in out}
    for e, text, z in elements.label_markers(beam_kev, emin, emax):  # labelled by the user: named before the lines
        if text not in drawn:
            out.append((e, 0, text, elements.color(z) if z in elements else theme.tokens().muted, "dot"))
    return out


def add_label_menu(menu: QMenu, elements, spec, energy_kev: float) -> QMenu:
    """'Label a peak here' submenu of a spectrum's right-click menu: the escape and sum peaks of the marked
    elements within one detector width of the clicked energy (ticked: labelled; a click labels or removes), and
    the removal of every label. spec: the spectrum under the click (its beam energy and resolution), or None."""
    from ..core.spectrum import fwhm_ev
    sub = menu.addMenu("Label a peak here")
    sub.setToolTipsVisible(True)
    beam = float(spec.hv_kv) if spec is not None and spec.hv_kv and spec.hv_kv > 0 else None
    near = []
    if beam and elements.zs and np.isfinite(energy_kev):
        tol = fwhm_ev(spec, max(energy_kev, 0.1)) / 1000
        near = sorted((a for a in identify.escape_peaks(elements.zs, beam) + identify.sum_peaks(elements.zs, beam)
                       if abs(a.energy_kev - energy_kev) <= tol), key=lambda a: abs(a.energy_kev - energy_kev))
    for a in near[:8]:
        act = sub.addAction(f"{a.label}   {a.energy_kev:.3f} keV", lambda key=a.key: elements.toggle_label(key))
        act.setCheckable(True)
        act.setChecked(elements.has_label(a.key))
        act.setToolTip(a.note)
    if not near:
        act = sub.addAction("No escape or sum peak of the marked elements here")
        act.setEnabled(False)
        act.setToolTip("Escape peaks: a marked line minus Si Kα. Sum peaks: two alpha lines of the marked elements "
                       "added. Mark the elements of the strong peaks first")
    sub.addSeparator()
    act = sub.addAction(f"Remove every label ({len(elements.labels)})", elements.clear_labels)
    act.setEnabled(bool(elements.labels))
    return sub


def edges_of(energy_kev: np.ndarray) -> np.ndarray:
    """Channel edges for a stepped curve: midpoints between channel energies, half a channel beyond each end."""
    e = np.asarray(energy_kev, dtype=np.float64)
    if e.size < 2:
        return np.array([e[0] - 0.005, e[0] + 0.005]) if e.size else np.zeros(2)
    mid = 0.5 * (e[1:] + e[:-1])
    return np.concatenate([[e[0] - (mid[0] - e[0])], mid, [e[-1] + (e[-1] - mid[-1])]])


def add_curve_actions(menu: QMenu, plot: SpectrumPlot, global_pos, parent, rename=None, recolor=None) -> Curve | None:
    """When the right-click was on a curve: a titled group "Rename…", "Colour…", "Default colour" for it.
    rename(key, name|None) / recolor(key, color|None) default to the plot's own names and colours."""
    c = plot.curve_near(global_pos)
    if c is None:
        return None
    rename = rename or plot.rename_curve
    recolor = recolor or plot.recolor_curve
    head = menu.addAction(f"Spectrum “{c.label[:48]}”")
    head.setEnabled(False)

    def ask_name():
        name, ok = QInputDialog.getText(parent, "Rename spectrum", "Name (on screen, in the legend and in exports):",
                                        text=c.label)
        if ok:
            rename(c.key, name)

    def ask_color():
        col = QColorDialog.getColor(QColor(c.color), parent, f"Colour of {c.label}")
        if col.isValid():
            recolor(c.key, col.name())

    menu.addAction("Rename…", ask_name)
    menu.addAction("Colour…", ask_color)
    menu.addAction("Default colour", lambda: recolor(c.key, None))
    menu.addSeparator()
    return c


# ---- several spectra of one map or line on one plot: how each is scaled, and stacking
REGION_NORMS = [("none", "Counts", "Counts as summed; the whole map (or line) is scaled to the live time of the "
                                   "selection so both compare"),
                ("live_time", "Counts per second", "Each spectrum divided by its live time (nominal for pixels "
                                                   "and regions)"),
                ("max", "Each to its highest peak", "Each spectrum divided by its highest channel (above 0.1 keV): "
                                                    "spectra of very different counts compare by shape"),
                ("total", "Each to its total counts", "Each spectrum divided by its total counts")]
REGION_Y_LABEL = {"none": "Counts", "live_time": "Counts s⁻¹", "max": "Counts / highest channel",
                  "total": "Fraction of total counts"}
REGION_OFFSETS = [(0.0, "Overlaid"), (0.1, "Offset 10 %"), (0.25, "Offset 25 %"), (0.5, "Offset 50 %")]


def region_display() -> tuple[str, float]:
    """(scale, stack offset) remembered for the spectra of maps and lines."""
    from .widgets import settings
    norm = str(settings().value("spectrum/region_norm", "none"))
    try:
        off = float(settings().value("spectrum/region_offset", 0.0))
    except (TypeError, ValueError):
        off = 0.0
    return (norm if norm in REGION_Y_LABEL else "none"), (off if off in [v for v, _ in REGION_OFFSETS] else 0.0)


def display_y(items, norm: str, offset_rel: float, fixed: dict | None = None) -> dict:
    """How several spectra are drawn together. items: [(key, Spectrum)] in drawing order; fixed: {key: scale} for a
    curve with its own scale (the whole map scaled to the selection's live time). Returns {key: (y, scale, offset)}
    with y = counts * scale + offset: every scale is linear, so areas and continua follow with the same two
    numbers. offset = position in the list x offset_rel x the highest value drawn (stacking, display only)."""
    from ..core.spectrum import normalize
    fixed = fixed or {}
    scaled = []
    for key, sp in items:
        counts = np.asarray(sp.counts, dtype=np.float64)
        if key in fixed:
            k = float(fixed[key])
        else:
            try:
                y, _, _ = normalize(sp, norm)
                tot = float(counts.sum())
                k = float(np.sum(y)) / tot if tot > 0 else 1.0
            except ValueError:  # no counts to divide by: an empty spectrum is flat at zero in any scale
                k = 0.0
        scaled.append((key, counts * k, k))
    tops = [float(np.nanmax(y)) for _, y, _ in scaled if y.size and np.isfinite(y).any()]
    top = max(tops) if tops else 0.0
    return {key: (y + i * offset_rel * top, k, i * offset_rel * top) for i, (key, y, k) in enumerate(scaled)}


def add_scale_menus(menu: QMenu, norm: str, offset: float, n_curves: int, set_norm, set_offset) -> None:
    """'Scale' and 'Stack spectra' submenus of a plot that shows the spectra of one map or line."""
    sm = menu.addMenu("Scale")
    sm.setToolTipsVisible(True)
    g = QActionGroup(sm)
    for key, text, tip in REGION_NORMS:
        a = sm.addAction(text, lambda k=key: set_norm(k))
        a.setCheckable(True)
        a.setChecked(key == norm)
        a.setToolTip(tip)
        g.addAction(a)
    st = menu.addMenu("Stack spectra")
    st.setToolTipsVisible(True)
    g2 = QActionGroup(st)
    for v, text in REGION_OFFSETS:
        a = st.addAction(text, lambda x=v: set_offset(x))
        a.setCheckable(True)
        a.setChecked(v == offset)
        a.setToolTip("Every spectrum on the same baseline" if not v else
                     f"Each spectrum raised by {100 * v:g} % of the highest value above the one before (display only)")
        g2.addAction(a)
    st.setEnabled(n_curves > 1)
    st.menuAction().setToolTip("Stack the spectra one above the other" if n_curves > 1 else
                               "Not available: one spectrum is shown (select a region, or keep several)")


def peak_area_items(key: str, dec, elements, scale: float = 1.0, offset: float = 0.0) -> list[Area]:
    """Areas of the fitted families of one spectrum (core.fitnet.decompose / drawn_segments), in the units of a curve
    drawn as counts * scale + offset: band from model - profile to model, one Area per run of drawn channels."""
    from ..core.fitnet import drawn_segments
    if dec is None:
        return []
    edges = edges_of(dec.fit.energy_kev)
    model = dec.model
    out = []
    for c, i0, i1 in drawn_segments(dec):
        f = c.family
        top = model[i0:i1 + 1]
        base = top - c.profile[i0:i1 + 1]
        lines = ", ".join(lab for lab, _, _ in f.lines)
        check = "; fit: check (see the Net intensities tab)" if dec.fit.problems else ""
        out.append(Area(key, edges[i0:i1 + 2], top * scale + offset, base * scale + offset, elements.color(f.z),
                        f"{f.name} fitted ({lines}): net {f.net:,.0f} ± {f.sigma:,.0f} counts{check}"))
    return out


def background_text(dec) -> str:
    """One line on the continuum of a decomposition: its mode, the Duane-Hunt limit, its problems."""
    from ..core.background import MODES
    cont = getattr(dec, "continuum", None)
    if cont is None or (cont.mode == "snip" and not cont.problems):
        return ""  # the default says nothing worth a readout line
    parts = [f"background: {MODES.get(cont.mode, cont.mode)}"]
    e0, beam = cont.params.get("E0_kev"), cont.params.get("beam_kv")
    if e0 is not None and beam:
        parts.append(f"Duane-Hunt limit {e0:.2f} keV (beam {beam:g} kV)")
    if cont.problems:
        parts.append("! " + "; ".join(cont.problems))
    return ", ".join(parts)


def background_item(key: str, dec, spec, color: str, scale: float = 1.0, offset: float = 0.0) -> BackgroundCurve | None:
    """The continuum of a decomposition (core.fitnet.decompose) drawn on a curve shown as counts * scale + offset,
    with the user's points it went through and EDAX's stored points of that spectrum."""
    from ..core.background import edax_points_kev, levels_at
    if dec is None:
        return None
    cont = getattr(dec, "continuum", None)
    user = [(e, lv * scale + offset) for src, e, lv, _ in (cont.anchors if cont is not None else []) if src == "user"]
    edax = [(e, lv * scale + offset) for e, lv, _ in levels_at(spec, edax_points_kev(spec))]
    return BackgroundCurve(key, edges_of(dec.fit.energy_kev), np.asarray(dec.background) * scale + offset, color,
                           background_text(dec), user, edax)


def submit_decompositions(ws, key: str, spectra: dict, zs, done, background: tuple = ("snip", ())):
    """Fit every spectrum of {name: Spectrum} for the elements zs on a worker thread (core.fitnet.decompose, cached),
    then call done({name: Decomposition | error text}) on the GUI thread. A newer request with the same key wins.
    background: (mode, points keV), as SpectrumPlot.background_state() gives it."""
    from ..core.fitnet import decompose
    from ..core.maptools import Cancelled
    zs = list(zs)
    items = dict(spectra)
    mode, points = background
    if not zs or not items:
        ws.jobs.cancel(f"fit:{key}")
        done({})
        return

    def work(progress, cancelled):
        out = {}
        for n, (k, sp) in enumerate(items.items()):
            if cancelled():
                raise Cancelled()
            try:
                out[k] = decompose(sp, zs, background=mode, points_kev=points)
            except Exception as exc:  # noqa: BLE001  one spectrum that cannot be fitted is shown as such, not a crash
                out[k] = f"{type(exc).__name__}: {exc}"
            progress((n + 1) / len(items))
        return out

    ws.jobs.submit(f"fit:{key}", "Peak fit", work, done)


def add_areas_toggle(menu: QMenu, plot: SpectrumPlot):
    a = menu.addAction("Peak areas", lambda: plot.set_areas_visible(not plot.areas_on))
    a.setCheckable(True)
    a.setChecked(plot.areas_on)
    a.setToolTip("Shade each marked element's fitted lines (all lines of its family) as a band of its fitted counts: "
                 "the counts of the Net intensities table and of the Composition tab")


def add_background_menu(menu: QMenu, plot: SpectrumPlot, energy_kev: float = float("nan")) -> QMenu:
    """Background submenu: the continuum drawn under the peak areas, the curve and point markers, the user's points."""
    from ..core.background import MODES
    sub = menu.addMenu("Background")
    sub.setToolTipsVisible(True)
    tips = {
        "snip": "Clipping filter (SNIP): follows the floor between the peaks; falls below the continuum at high "
                "energy",
        "physical": "Bremsstrahlung model (Kramers-Lifshin x absorption in the sample x detector window) fitted to "
                    "the channels free of peaks; gives the Duane-Hunt limit (charging)",
        "edax": "The physical model passed through the background points EDAX stored with the spectrum",
        "manual": "The physical model passed through your points: Ctrl + click on the spectrum to add one",
        "joint": "Peaks and the physical model fitted together to the spectrum: the Net intensities table then shows "
                 "the counts of this fit (the Composition tab keeps the filtered fit)",
    }
    for mode, label in MODES.items():
        a = sub.addAction(label, lambda m=mode: plot.set_background_mode(m))
        a.setCheckable(True)
        a.setChecked(plot.background_mode == mode)
        a.setToolTip(tips[mode])
    sub.addSeparator()
    a = sub.addAction("Show background curve", lambda: plot.set_background_visible(not plot.show_background))
    a.setCheckable(True)
    a.setChecked(plot.show_background)
    a.setToolTip("The continuum as a dashed curve under each spectrum (display only: no net count depends on it, "
                 "except in 'fitted together', where peaks and continuum are one fit)")
    a = sub.addAction("Show EDAX background points", lambda: plot.set_edax_points_visible(not plot.show_edax_points))
    a.setCheckable(True)
    a.setChecked(plot.show_edax_points or plot.background_mode == "edax")
    a.setEnabled(plot.background_mode != "edax")
    a.setToolTip("Diamonds at the background points EDAX stored with each spectrum (SPC.BackgroundChannels), "
                 "at the level of the data there")
    sub.addSeparator()
    if np.isfinite(energy_kev) and energy_kev > 0:
        sub.addAction(f"Add a background point at {energy_kev:.3f} keV",
                      lambda: plot.add_background_point(energy_kev)).setToolTip(
            "Ctrl + click does the same. The continuum is then drawn through your points")
        near = plot.point_near(energy_kev)
        if near is not None:
            sub.addAction(f"Remove the point at {near:.3f} keV", lambda: plot.remove_background_point(near))
    clr = sub.addAction(f"Remove my points ({len(plot.points_kev)})", plot.clear_background_points)
    clr.setEnabled(bool(plot.points_kev))
    notes = plot.background_texts()
    if notes:
        sub.addSeparator()
        for t in notes[:4]:
            info = sub.addAction(t if len(t) <= 90 else t[:89] + "…")
            info.setEnabled(False)
            info.setToolTip(t)
    return sub


def add_legend_toggle(menu: QMenu, plot: SpectrumPlot):
    a = menu.addAction("Legend", lambda: plot.set_legend_visible(not plot.legend_on))
    a.setCheckable(True)
    a.setChecked(plot.legend_on)
    a.setToolTip("Names of the spectra on the plot (the export has its own legend option)"
                 + (". Shown from two spectra on: a single one is named in the line above the plot"
                    if plot.named_beside else ""))
