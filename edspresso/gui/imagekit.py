"""Image tiles for the field and map views (pyqtgraph, on screen only).

TileCanvas shows one or more images side by side in micrometres (non-square pixels at their true aspect, nothing
resampled), all tiles zooming and panning together. Mouse, by tool:
    pick   click = pick a pixel; drag = pan
    box    drag = rectangle selection
    lasso  drag = free-hand selection
    line   drag = a line (profile)
    any    wheel = zoom (Ctrl+wheel when the grid scrolls), Ctrl/middle drag = pan, double-click = whole image,
           right-click = menu
Tiles never shrink below MIN_TILE_PX: with many layers the grid scrolls instead.
Display levels and colour maps are display-only; the values under the cursor are always the stored ones.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QPointF, QRectF, Qt, QTimer, Signal
from PySide6.QtGui import QColor, QFont, QPainter, QPainterPath
from PySide6.QtWidgets import QFrame, QGraphicsPathItem, QGraphicsRectItem, QScrollArea, QVBoxLayout, QWidget

from . import theme
from .plotkit import pen

AUTO_PCT = (0.5, 99.5)  # automatic display levels: percentiles of the finite values (display only)
MIN_TILE_PX = 150  # smallest tile width on screen; below it the grid scrolls
TITLE_PX = 24  # tile title row (the height of a 9 pt bold title)
GAP_PX = 8  # between tiles
TITLE_GAP_PX = 1  # between a title and its own image: a title reads with the image under it, not the one above
MARGIN_PX = 4
_NO_LIMIT = float(np.finfo(np.float32).max)  # Qt's "no maximum" of a layout column (FLT_MAX)


def choose_columns(n: int, aspect: float, width_px: float, height_px: float) -> tuple[int, int]:
    """Columns that make the tiles largest in the space; (columns, minimum canvas height px, 0 = fit)."""
    if n <= 1:
        return 1, 0
    best_c, best = 1, -1.0
    for c in range(1, n + 1):
        rows = -(-n // c)
        w = (width_px - 2 * MARGIN_PX - GAP_PX * (c - 1)) / c
        h = (height_px - 2 * MARGIN_PX - rows * (TITLE_PX + TITLE_GAP_PX) - (rows - 1) * GAP_PX) / rows
        size = min(w, h / max(aspect, 1e-6))
        if size > best:
            best_c, best = c, size
    if best >= MIN_TILE_PX:
        return best_c, 0
    c = max(1, int((width_px - 2 * MARGIN_PX + GAP_PX) // (MIN_TILE_PX + GAP_PX)))
    rows = -(-n // c)
    w = (width_px - 2 * MARGIN_PX - GAP_PX * (c - 1)) / c
    return c, int(rows * (w * aspect + TITLE_PX + TITLE_GAP_PX) + (rows - 1) * GAP_PX + 2 * MARGIN_PX)


def auto_levels(values: np.ndarray, pct=AUTO_PCT) -> tuple[float, float]:
    v = np.asarray(values, dtype=np.float64)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return 0.0, 1.0
    lo, hi = (float(x) for x in np.percentile(v, pct))
    if hi <= lo:
        lo, hi = float(v.min()), float(v.max())
    if hi <= lo:
        hi = lo + 1.0
    return lo, hi


NET_WHITE_SIGMA = 5.0  # white level of a net map, in counting sigma of a pixel, at the least (display only)


def net_levels(values: np.ndarray, noise: float | None = None) -> tuple[float, float]:
    """Automatic display levels of a map of net counts (background or overlapping lines taken out, so it scatters
    around zero where the element is not). Black at zero: a net count under zero is noise. White at the 99.5th
    percentile and not under NET_WHITE_SIGMA counting sigma of a pixel when that noise is known: the 99.5th
    percentile of pure noise is 2.6 sigma, so a map within its noise stays in the dark half of the scale
    instead of filling its tile with noise stretched from black to white (seen on a real map: the maps of six
    marked elements that are not in the sample looked as full as those of the sample). Display only: the
    values are not changed, and the levels in use are written with every exported figure."""
    lo, hi = auto_levels(values)
    if noise is not None and noise > 0:
        hi = max(hi, NET_WHITE_SIGMA * float(noise))
    if hi > 0:  # after the white level: a map all under zero with a known noise is black at zero too
        lo = max(lo, 0.0)
    return (lo, hi) if hi > lo else (lo, lo + 1.0)


def minmax_levels(values: np.ndarray) -> tuple[float, float]:
    v = np.asarray(values, dtype=np.float64)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return 0.0, 1.0
    lo, hi = float(v.min()), float(v.max())
    return (lo, hi) if hi > lo else (lo, lo + 1.0)


def colormap(name: str, color: str | None = None) -> pg.ColorMap:
    """'element' = black to the element's colour; 'gray'; or a matplotlib colour map name."""
    if name == "element" and color:
        return pg.ColorMap([0.0, 1.0], [QColor(theme.IMAGE_BG), QColor(color)])
    if name in ("gray", "grey"):
        return pg.ColorMap([0.0, 1.0], [QColor(theme.IMAGE_BG), QColor(theme.IMAGE_INK)])
    return pg.colormap.getFromMatplotlib(name)


@dataclass
class TileSpec:
    key: str
    title: str
    width_um: float
    height_um: float
    values: np.ndarray | None = None  # 2-D (stored values) or (rows, cols, 3) RGB 0..1; None = still computing
    cmap: pg.ColorMap | None = None
    levels: tuple[float, float] | None = None
    title_color: str | None = None
    tooltip: str = ""
    underlay: np.ndarray | None = None  # grey image drawn beneath (overlay mode)
    underlay_levels: tuple[float, float] | None = None
    opacity: float = 1.0
    pending_text: str = ""


@dataclass
class _Tile:
    spec: TileSpec
    label: pg.LabelItem
    box: "ImageBox"
    image: pg.ImageItem
    under: pg.ImageItem | None = None
    overlays: list = field(default_factory=list)
    cursor: pg.ScatterPlotItem | None = None
    pending: pg.TextItem | None = None
    backing: QGraphicsRectItem | None = None  # the black under the image (pixels without a value)


class ImageBox(pg.ViewBox):
    def __init__(self, canvas: "TileCanvas", key: str):
        super().__init__(enableMenu=False, lockAspect=True, invertY=True)
        self.canvas = canvas
        self.key = key
        self._rubber = None
        self._path: list[QPointF] = []

    def mouseClickEvent(self, ev):
        p = self.mapSceneToView(ev.scenePos())
        if ev.button() == Qt.MouseButton.LeftButton:
            ev.accept()
            if ev.double():
                self.canvas.view_all()
            else:
                self.canvas.clicked.emit(self.key, float(p.x()), float(p.y()),
                                         bool(ev.modifiers() & Qt.KeyboardModifier.ControlModifier))
        elif ev.button() == Qt.MouseButton.RightButton:
            ev.accept()
            self.canvas.context_requested.emit(self.key, ev.screenPos().toPoint(), float(p.x()), float(p.y()))
        else:
            super().mouseClickEvent(ev)

    def wheelEvent(self, ev, axis=None):
        if self.canvas.scrolling and not (ev.modifiers() & Qt.KeyboardModifier.ControlModifier):
            ev.ignore()  # the grid scrolls; Ctrl+wheel zooms
            return
        super().wheelEvent(ev, axis)

    def mouseDragEvent(self, ev, axis=None):
        tool = self.canvas.tool
        if (ev.button() != Qt.MouseButton.LeftButton or (ev.modifiers() & Qt.KeyboardModifier.ControlModifier)
                or tool == "pick"):
            super().mouseDragEvent(ev, axis)
            return
        ev.accept()
        p0 = self.mapSceneToView(ev.buttonDownScenePos())
        p1 = self.mapSceneToView(ev.scenePos())
        t = theme.tokens()
        if ev.isStart():
            self._path = [p0]
            if tool == "box":
                self._rubber = QGraphicsRectItem()
            else:
                self._rubber = QGraphicsPathItem()
            self._rubber.setPen(pen(t.action, 1.5, "dash"))
            self._rubber.setZValue(50)
            self.addItem(self._rubber, ignoreBounds=True)
        if self._rubber is not None:
            if tool == "box":
                self._rubber.setRect(QRectF(p0, p1).normalized())
            elif tool == "line":
                path = QPainterPath(p0)
                path.lineTo(p1)
                self._rubber.setPath(path)
            else:
                self._path.append(p1)
                path = QPainterPath(self._path[0])
                for q in self._path[1:]:
                    path.lineTo(q)
                self._rubber.setPath(path)
        if ev.isFinish():
            if self._rubber is not None:
                self.removeItem(self._rubber)
                self._rubber = None
            if tool == "box":
                self.canvas.box_selected.emit(self.key, float(p0.x()), float(p0.y()), float(p1.x()), float(p1.y()))
            elif tool == "line":
                self.canvas.line_drawn.emit(self.key, float(p0.x()), float(p0.y()), float(p1.x()), float(p1.y()))
            elif len(self._path) >= 3:
                pts = np.array([(q.x(), q.y()) for q in self._path], dtype=np.float64)
                self.canvas.lasso_drawn.emit(self.key, pts)
            self._path = []


class TileCanvas(QWidget):
    hovered = Signal(str, float, float)  # tile key, x um, y um ('' when outside)
    clicked = Signal(str, float, float, bool)  # tile, x, y, ctrl
    context_requested = Signal(str, object, float, float)
    box_selected = Signal(str, float, float, float, float)
    lasso_drawn = Signal(str, object)
    line_drawn = Signal(str, float, float, float, float)
    levels_changed = Signal(str, float, float)  # the colour bar of a single tile was dragged

    def __init__(self, parent=None):
        super().__init__(parent)
        self.tool = "pick"
        self.gw = pg.GraphicsLayoutWidget()
        self.gw.ci.setContentsMargins(MARGIN_PX, MARGIN_PX, MARGIN_PX, MARGIN_PX)
        self.gw.ci.setSpacing(GAP_PX)
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scroll.setWidget(self.gw)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.scroll)
        self.scrolling = False
        self._specs: list[TileSpec] = []
        self._columns_req = 0
        self._colorbar_req = False
        self._grid = (1, 0)
        self._sized = (0, 0)  # columns and rows of the layout that hold a size of ours
        self._relayout = QTimer(self)
        self._relayout.setSingleShot(True)
        self._relayout.setInterval(120)
        self._relayout.timeout.connect(self._maybe_relayout)
        self.tiles: dict[str, _Tile] = {}
        self._order: list[str] = []
        self.colorbar: pg.ColorBarItem | None = None
        self._selection: tuple | None = None  # ("box", x0, y0, x1, y1) | ("poly", pts) | ("line", x0, y0, x1, y1)
        self._extra: list[tuple] = []  # overlay shapes of the field view: (kind, coords, color, label)
        self._regions: list[tuple] = []  # kept map regions: (kind "box"|"poly", geometry, colour, label)
        self._annotations: list = []  # plot.annotations.Annotation, drawn on every tile
        self.gw.scene().sigMouseMoved.connect(self._moved)
        self.restyle()

    # ------------------------------------------------------------------ building
    def _target_range(self):
        """The zoomed part of the data, or None when the whole image is in view (then a rebuild shows it all)."""
        if not self._order or self._order[0] not in self.tiles:
            return None
        s = self.tiles[self._order[0]].spec
        (x0, x1), (y0, y1) = self.tiles[self._order[0]].box.viewRange()
        if x0 <= 0 and y0 <= 0 and x1 >= s.width_um and y1 >= s.height_um:
            return None
        cx = (max(0.0, x0), min(s.width_um, x1))
        cy = (max(0.0, y0), min(s.height_um, y1))
        if cx[1] <= cx[0] or cy[1] <= cy[0]:
            return None
        return (s.width_um, s.height_um), cx, cy

    def _layout_for(self, n: int, aspect: float, columns: int) -> tuple[int, int]:
        if columns:
            return columns, 0
        vp = self.scroll.viewport()
        w, h = vp.width(), vp.height()
        if w < 50 or h < 50:  # not laid out yet: a sensible guess, fixed on the first resize
            w, h = 900, 600
        return choose_columns(n, aspect, w, h)

    def _size_cells(self):
        """Every tile the same size: one fixed width for the columns of the grid, a title one pixel above its own
        image. Left to the layout, a column takes its width from the titles in it (their minimum and preferred
        widths differ), and the tiles of one column came out a tenth narrower than those of the others."""
        lay = self.gw.ci.layout
        n = len(self._specs)
        cols = self._grid[0] if n > 1 else 0
        rows = -(-n // cols) if cols else 0
        w_px = self.scroll.viewport().width()
        if w_px < 50:  # not laid out yet: sized at the first resize
            cols = rows = 0
        width = (w_px - 2 * MARGIN_PX - GAP_PX * (cols - 1)) / cols if cols else 0.0
        for c in range(max(cols, self._sized[0])):
            if c < cols:
                lay.setColumnFixedWidth(c, width)
            else:  # a column of a former grid: back to what its items ask for
                lay.setColumnMinimumWidth(c, 0)
                lay.setColumnPreferredWidth(c, 0)
                lay.setColumnMaximumWidth(c, _NO_LIMIT)
        for r in range(max(rows, self._sized[1])):
            lay.setRowSpacing(2 * r, TITLE_GAP_PX if r < rows else GAP_PX)
        self._sized = (cols, rows)

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        self._size_cells()
        self._relayout.start()

    def showEvent(self, ev):
        super().showEvent(ev)
        self._relayout.start()  # tiles built while hidden got their zoom from a zero-size geometry

    def _maybe_relayout(self):
        if len(self._specs) > 1 and not self._columns_req:
            s = self._specs[0]
            grid = self._layout_for(len(self._specs), s.height_um / max(s.width_um, 1e-12), 0)
            if grid[0] != self._grid[0] or abs(grid[1] - self._grid[1]) > 4:
                self.set_tiles(self._specs, 0, self._colorbar_req, keep_view=True)
                return
        self._size_cells()
        if self._target_range() is None:  # not zoomed in: fit the image to the tile's new size
            self.view_all()

    def set_tiles(self, specs: list[TileSpec], columns: int = 0, colorbar: bool = False, keep_view: bool = True):
        target = self._target_range() if keep_view else None
        self._specs, self._columns_req, self._colorbar_req = list(specs), columns, colorbar
        self.gw.ci.clear()
        self.tiles = {}
        self._order = []
        self.colorbar = None
        n = len(specs)
        if n == 0:
            self.gw.setMinimumHeight(0)
            self.scrolling = False
            self._size_cells()
            return
        aspect = specs[0].height_um / max(specs[0].width_um, 1e-12)
        self._grid = self._layout_for(n, aspect, columns)
        cols, min_h = self._grid
        self.scrolling = min_h > 0
        self.gw.setMinimumHeight(min_h)
        first = None
        font = QFont()
        font.setBold(True)
        for i, s in enumerate(specs):
            r, c = divmod(i, cols)
            label = self.gw.addLabel(s.title, row=2 * r, col=c, size="9pt", bold=True,
                                     color=QColor(s.title_color or theme.tokens().ink))
            label.setMinimumWidth(0)  # a long title does not widen its column: every tile has the same width
            box = ImageBox(self, s.key)
            self.gw.addItem(box, row=2 * r + 1, col=c)
            img = pg.ImageItem(axisOrder="row-major")
            under = None
            if s.underlay is not None:
                under = pg.ImageItem(axisOrder="row-major")
                under.setImage(s.underlay, levels=s.underlay_levels or auto_levels(s.underlay),
                               lut=colormap("gray").getLookupTable(nPts=256))
                under.setRect(QRectF(0, 0, s.width_um, s.height_um))
                box.addItem(under)
                img.setCompositionMode(QPainter.CompositionMode.CompositionMode_Plus)
            box.addItem(img)
            tile = _Tile(s, label, box, img, under)
            self.tiles[s.key] = tile
            self._order.append(s.key)
            self._fill(tile)
            if first is None:
                first = box
            # every tile shows the same area: a zoom or pan by the user is copied to the others. No setXLink /
            # setYLink: with the aspect locked, linked boxes of slightly different sizes correct each other's range
            # in turn and the range grows without bound (tiles shrink to thumbnails)
            box.sigRangeChangedManually.connect(lambda *_, b=box: self._sync_from(b))
            # outline labels are pixel-sized: their free place changes with the zoom
            box.sigTransformChanged.connect(lambda *_, t=tile: self._place_labels(t))
        if colorbar and n == 1:
            t = self.tiles[self._order[0]]
            if t.spec.cmap is not None and t.spec.values is not None and t.spec.values.ndim == 2:
                self.colorbar = pg.ColorBarItem(values=t.spec.levels or auto_levels(t.spec.values),
                                                colorMap=t.spec.cmap, interactive=True, width=14)
                self.colorbar.setImageItem(t.image)
                self.gw.addItem(self.colorbar, row=1, col=1)
                self.colorbar.sigLevelsChangeFinished.connect(self._bar_moved)
                self._style_colorbar()
        self._size_cells()
        s0 = self.tiles[self._order[0]].spec
        if target is not None and target[0] == (s0.width_um, s0.height_um):
            self._set_all(target[1], target[2])
        else:
            self.view_all()
        self._draw_selection()
        self._draw_extra()
        self._draw_regions()
        self._draw_annotations()

    def _fill(self, tile: _Tile):
        s = tile.spec
        if tile.pending is not None:
            tile.box.removeItem(tile.pending)
            tile.pending = None
        # under an image, over its extent only: the black of the colour tables, so a pixel without a value (NaN,
        # drawn transparent) is dark in both schemes. On the light paper it read as the brightest grey of a
        # calculated BSE image. Not the background of the box: a cell wider than the image showed black bands
        if tile.backing is None:
            tile.backing = QGraphicsRectItem(QRectF(0, 0, s.width_um, s.height_um))
            tile.backing.setPen(pen(theme.IMAGE_BG, 0.0))
            tile.backing.setBrush(QColor(theme.IMAGE_BG))
            tile.backing.setZValue(-20)
            tile.box.addItem(tile.backing, ignoreBounds=True)
        tile.backing.setVisible(s.values is not None)
        if s.values is None:
            tile.image.clear()
            tile.pending = pg.TextItem(s.pending_text or "computing…", color=QColor(theme.tokens().muted),
                                       anchor=(0.5, 0.5))
            tile.pending.setPos(s.width_um / 2, s.height_um / 2)
            tile.box.addItem(tile.pending, ignoreBounds=True)
            ref = self.tiles.get(self._order[0]) if self._order else None
            if ref is not None and ref is not tile:  # the same area as the other tiles
                xr, yr = ref.box.viewRange()
                tile.box.setRange(xRange=xr, yRange=yr, padding=0)
            else:
                tile.box.setRange(xRange=(0, s.width_um), yRange=(0, s.height_um), padding=0)
            return
        if s.values.ndim == 3:
            tile.image.setImage(np.clip(s.values, 0, 1), levels=(0, 1))
        else:
            lv = s.levels or auto_levels(s.values)
            lut = s.cmap.getLookupTable(nPts=256) if s.cmap is not None else None
            tile.image.setImage(np.asarray(s.values, dtype=np.float64), levels=lv, lut=lut)
        tile.image.setRect(QRectF(0, 0, s.width_um, s.height_um))
        tile.image.setOpacity(s.opacity)
        tile.label.setToolTip(s.tooltip) if hasattr(tile.label, "setToolTip") else None

    def update_tile(self, spec: TileSpec):
        """Replace one tile's image (e.g. when its computation finished) without rebuilding the grid."""
        tile = self.tiles.get(spec.key)
        if tile is None:
            return
        tile.spec = spec
        tile.label.setText(spec.title, color=QColor(spec.title_color or theme.tokens().ink), size="9pt", bold=True)
        self._fill(tile)
        if self.colorbar is not None and spec.values is not None and spec.values.ndim == 2:
            self.colorbar.setLevels(spec.levels or auto_levels(spec.values))

    def set_levels(self, key: str, lo: float, hi: float):
        tile = self.tiles.get(key)
        if tile is not None and tile.spec.values is not None and tile.spec.values.ndim == 2:
            tile.spec.levels = (lo, hi)
            tile.image.setLevels((lo, hi))
            if self.colorbar is not None:
                self.colorbar.setLevels((lo, hi))

    def _bar_moved(self, bar):
        lo, hi = bar.levels()
        key = self._order[0]
        self.tiles[key].spec.levels = (float(lo), float(hi))
        self.levels_changed.emit(key, float(lo), float(hi))

    def view_all(self):
        if not self._order:
            return
        s = self.tiles[self._order[0]].spec
        self._set_all((0, s.width_um), (0, s.height_um))

    def _set_all(self, x_range, y_range):
        self._syncing = True
        try:
            for t in self.tiles.values():
                t.box.setRange(xRange=x_range, yRange=y_range, padding=0)
        finally:
            self._syncing = False

    def _sync_from(self, src):
        if getattr(self, "_syncing", False):
            return
        (x0, x1), (y0, y1) = src.viewRange()
        self._syncing = True
        try:
            for t in self.tiles.values():
                if t.box is not src:
                    t.box.setRange(xRange=(x0, x1), yRange=(y0, y1), padding=0)
        finally:
            self._syncing = False

    def view_range(self):
        if not self._order:
            return None
        return self.tiles[self._order[0]].box.viewRange()

    # ------------------------------------------------------------------ overlays
    def set_selection(self, sel: tuple | None):
        self._selection = sel
        self._draw_selection()

    def _draw_selection(self):
        t = theme.tokens()
        for tile in self.tiles.values():
            for it in tile.overlays:
                if getattr(it, "_selection", False):
                    tile.box.removeItem(it)
            tile.overlays = [it for it in tile.overlays if not getattr(it, "_selection", False)]
            if self._selection is None:
                continue
            kind = self._selection[0]
            if kind == "box":
                x0, y0, x1, y1 = self._selection[1:]
                it = QGraphicsRectItem(QRectF(QPointF(x0, y0), QPointF(x1, y1)).normalized())
            else:
                pts = self._selection[1] if kind == "poly" else np.array([self._selection[1:3], self._selection[3:5]])
                path = QPainterPath(QPointF(*pts[0]))
                for x, y in pts[1:]:
                    path.lineTo(QPointF(x, y))
                if kind == "poly":
                    path.closeSubpath()
                it = QGraphicsPathItem(path)
            it.setPen(pen(t.action, 1.6))
            it._selection = True
            it.setZValue(40)
            tile.box.addItem(it, ignoreBounds=True)
            tile.overlays.append(it)

    # ------------------------------------------------------------------ kept regions and annotations
    @staticmethod
    def _remove_tagged(tile, tag: str):
        for it in tile.overlays:
            if getattr(it, tag, False):
                tile.box.removeItem(it)
        tile.overlays = [it for it in tile.overlays if not getattr(it, tag, False)]

    def set_regions(self, regions: list[tuple]):
        """Kept map regions, each in its own colour with its name: (kind "box"|"poly", geometry, colour, label);
        box geometry (x0, y0, x1, y1) um, poly geometry an (n, 2) array of um vertices."""
        self._regions = list(regions)
        self._draw_regions()

    def _draw_regions(self):
        for tile in self.tiles.values():
            self._remove_tagged(tile, "_region")
            for kind, geom, color, label in self._regions:
                if kind == "box":
                    x0, y0, x1, y1 = geom
                    it = QGraphicsRectItem(QRectF(QPointF(x0, y0), QPointF(x1, y1)).normalized())
                    lx, ly = min(x0, x1), min(y0, y1)
                else:
                    pts = np.asarray(geom, dtype=np.float64)
                    path = QPainterPath(QPointF(*pts[0]))
                    for x, y in pts[1:]:
                        path.lineTo(QPointF(x, y))
                    path.closeSubpath()
                    it = QGraphicsPathItem(path)
                    lx, ly = float(pts[:, 0].min()), float(pts[:, 1].min())
                it.setPen(pen(color, 1.8))
                items = [it]
                if label:
                    bg = QColor(theme.tokens().card)
                    bg.setAlpha(190)
                    # inside the top-left corner: a region drawn at the edge of the map keeps its name in view
                    txt = pg.TextItem(label, color=QColor(color), anchor=(0, 0), fill=bg)
                    f = QFont()
                    f.setPointSizeF(8)
                    f.setBold(True)
                    txt.setFont(f)
                    txt.setPos(lx, ly)
                    items.append(txt)
                for one in items:
                    one._region = True
                    one.setZValue(41)
                    tile.box.addItem(one, ignoreBounds=True)
                    tile.overlays.append(one)

    def set_annotations(self, annotations: list):
        """User notes and markers (plot.annotations.Annotation), the same on every tile. Empty list: none shown."""
        self._annotations = list(annotations)
        self._draw_annotations()

    def _draw_annotations(self):
        from ..plot.annotations import halo_color
        for tile in self.tiles.values():
            self._remove_tagged(tile, "_annot")
            for n, a in enumerate(self._annotations):
                col = QColor(a.color)
                halo = QColor(halo_color(a.color))
                halo.setAlpha(110)  # a light backing: the image stays visible around the text
                items = []
                f = QFont()
                f.setPointSizeF(8.5)
                if a.kind == "marker":
                    sc = pg.ScatterPlotItem([a.x_um], [a.y_um], symbol="o", size=11, pen=pen(a.color, 1.6),
                                            brush=None)
                    items.append(sc)
                    if a.text:
                        txt = pg.TextItem(a.text, color=col, anchor=(-0.25, 0.5), fill=halo)
                        txt.setFont(f)
                        txt.setPos(a.x_um, a.y_um)
                        items.append(txt)
                else:
                    txt = pg.TextItem(a.text or " ", color=col, anchor=(0, 0.5), fill=halo)
                    txt.setFont(f)
                    txt.setPos(a.x_um, a.y_um)
                    items.append(txt)
                for one in items:
                    one._annot = True
                    one._annot_index = n
                    one.setZValue(45)
                    tile.box.addItem(one, ignoreBounds=True)
                    tile.overlays.append(one)

    def annotation_at(self, key: str, x_um: float, y_um: float, tol_px: float = 12.0) -> int | None:
        """Index of the annotation under a point of tile `key`: the point inside its text, or its anchor within
        tol_px screen pixels (the nearest wins), else None."""
        tile = self.tiles.get(key)
        if tile is None or not self._annotations:
            return None
        p = tile.box.mapViewToScene(QPointF(x_um, y_um))
        hits: dict[int, float] = {}
        for it in tile.overlays:
            i = getattr(it, "_annot_index", None)
            if i is not None and isinstance(it, pg.TextItem) and it.sceneBoundingRect().contains(p):
                hits[i] = 0.0
        for i, a in enumerate(self._annotations):
            q = tile.box.mapViewToScene(QPointF(a.x_um, a.y_um))
            d = float(np.hypot(q.x() - p.x(), q.y() - p.y()))
            if d <= tol_px:
                hits[i] = min(hits.get(i, d), d)
        return min(hits, key=hits.get) if hits else None

    def set_shapes(self, shapes: list[tuple]):
        """Field-view outlines: (kind 'area'|'spot'|'line', (x, y, w, h) um, colour, label, highlighted)."""
        self._extra = list(shapes)
        self._draw_extra()

    def _draw_extra(self):
        for tile in self.tiles.values():
            for it in tile.overlays:
                if getattr(it, "_extra", False):
                    tile.box.removeItem(it)
            tile.overlays = [it for it in tile.overlays if not getattr(it, "_extra", False)]
            for kind, (x, y, w, h), color, label, hi in self._extra:
                p = pen(color, 2.4 if hi else 1.4)
                items = []
                if kind == "area":
                    it = QGraphicsRectItem(QRectF(x, y, w, h))
                    it.setPen(p)
                    items.append(it)
                elif kind == "line":
                    path = QPainterPath(QPointF(x, y))
                    path.lineTo(QPointF(x + w, y + h))
                    it = QGraphicsPathItem(path)
                    it.setPen(p)
                    items.append(it)
                else:
                    sc = pg.ScatterPlotItem([x], [y], symbol="+", size=16 if hi else 12, pen=p, brush=None)
                    items.append(sc)
                if label:
                    bg = QColor(theme.tokens().card)
                    bg.setAlpha(190)  # a backing: readable on any part of the image
                    txt = pg.TextItem(label, color=QColor(color), anchor=(0, 1), fill=bg)
                    f = QFont()
                    f.setPointSizeF(8)
                    f.setBold(hi)
                    txt.setFont(f)
                    txt.setPos(x, y)
                    txt._label_of = (kind, (x, y, w, h))
                    txt._label_hi = bool(hi)
                    items.append(txt)
                for it in items:
                    it._extra = True
                    it.setZValue(30)
                    tile.box.addItem(it, ignoreBounds=True)
                    tile.overlays.append(it)
            self._place_labels(tile)

    @staticmethod
    def _label_candidates(kind: str, r: QRectF, th: float) -> list[tuple[float, float, float, float]]:
        """Places for one label around its outline, in scene pixels: (x, y, anchor x, anchor y), best first."""
        if kind == "spot":
            c = r.center()
            near = [(c.x() + 7, c.y(), 0.0, 0.5), (c.x() - 7, c.y(), 1.0, 0.5),
                    (c.x(), c.y() - 7, 0.5, 1.0), (c.x(), c.y() + 7, 0.5, 0.0)]
            return near + [(c.x(), c.y() - 7 - th, 0.5, 1.0), (c.x(), c.y() + 7 + th, 0.5, 0.0)]
        near = [(r.left(), r.top(), 0.0, 1.0), (r.left(), r.bottom(), 0.0, 0.0),
                (r.right(), r.top(), 1.0, 1.0), (r.right(), r.bottom(), 1.0, 0.0),
                (r.left(), r.top(), 0.0, 0.0), (r.right(), r.top(), 1.0, 0.0)]
        # one text line further out: outlines that share a corner (or are drawn twice) still get free places
        return near + [(r.left(), r.top() - th, 0.0, 1.0), (r.left(), r.bottom() + th, 0.0, 0.0),
                       (r.right(), r.top() - th, 1.0, 1.0), (r.right(), r.bottom() + th, 1.0, 0.0)]

    def _place_labels(self, tile: "_Tile"):
        """Each outline label goes to the free place nearest its outline's top-left corner: no label sits on
        another one or leaves the tile when another place avoids it. In screen pixels, redone at every zoom."""
        texts = [it for it in tile.overlays if getattr(it, "_label_of", None) is not None]
        if not texts:
            return
        box = tile.box
        view = box.sceneBoundingRect()
        placed: list[QRectF] = []
        for txt in sorted(texts, key=lambda t: not t._label_hi):  # stable: highlighted first, then file order
            kind, (x, y, w, h) = txt._label_of
            r = QRectF(box.mapViewToScene(QPointF(x, y)), box.mapViewToScene(QPointF(x + w, y + h))).normalized()
            size = txt.textItem.boundingRect()
            tw, th = size.width(), size.height()
            best = None
            for rank, (sx, sy, ax, ay) in enumerate(self._label_candidates(kind, r, th)):
                rect = QRectF(sx - ax * tw, sy - ay * th, tw, th)
                cost = rank * 1.0
                for o in placed:
                    i = rect.intersected(o)
                    cost += 10.0 * i.width() * i.height()
                inside = rect.intersected(view)
                cost += 5.0 * (tw * th - inside.width() * inside.height())
                if best is None or cost < best[0]:
                    best = (cost, sx, sy, ax, ay, rect)
            _, sx, sy, ax, ay, rect = best
            txt.setAnchor((ax, ay))
            txt.setPos(box.mapSceneToView(QPointF(sx, sy)))
            placed.append(rect)

    def set_cursor(self, x: float | None, y: float | None):
        """A small cross at the same place on every tile (compare layers pixel by pixel)."""
        t = theme.tokens()
        for tile in self.tiles.values():
            if x is None:
                if tile.cursor is not None:
                    tile.cursor.hide()
                continue
            if tile.cursor is None:
                tile.cursor = pg.ScatterPlotItem(size=11, symbol="+", pen=pen(t.action, 1.4), brush=None)
                tile.cursor.setZValue(60)
                tile.box.addItem(tile.cursor, ignoreBounds=True)
            tile.cursor.setData([x], [y])
            tile.cursor.show()

    # ------------------------------------------------------------------ mouse
    def _moved(self, pos):
        for key, tile in self.tiles.items():
            if tile.box.sceneBoundingRect().contains(pos):
                p = tile.box.mapSceneToView(pos)
                self.hovered.emit(key, float(p.x()), float(p.y()))
                return
        self.hovered.emit("", float("nan"), float("nan"))

    def leaveEvent(self, ev):
        self.hovered.emit("", float("nan"), float("nan"))
        super().leaveEvent(ev)

    # ------------------------------------------------------------------ theme
    def restyle(self):
        t = theme.tokens()
        self.gw.setBackground(t.paper)
        for tile in self.tiles.values():
            tile.label.setText(tile.spec.title, color=QColor(tile.spec.title_color or t.ink), size="9pt", bold=True)
        self._style_colorbar()
        self._draw_selection()
        self._draw_extra()

    def _style_colorbar(self):
        if self.colorbar is None:
            return
        t = theme.tokens()
        ax = self.colorbar.getAxis("right") if hasattr(self.colorbar, "getAxis") else None
        if ax is not None:
            ax.setPen(pen(t.edge))
            ax.setTextPen(pen(t.ink))

    def grab_image(self):
        return self.gw.grab()
