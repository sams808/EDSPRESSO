"""Line-scan view: the field image with the line, the element profiles (overlaid or stacked, counts or counts per
second, optional ratio of two profiles with Poisson errors) and the spectrum of any point.

Profiles are the windows APEX stored (ROIs) plus, for each marked element without one, its main line ± 1 FWHM summed
from the stored point spectra (LSD). Gross counts (background included), as APEX's profiles are.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QKeySequence, QShortcut
from PySide6.QtWidgets import (QFrame, QHBoxLayout, QLabel, QMenu, QScrollArea, QSizePolicy, QSplitter, QToolButton,
                               QVBoxLayout, QWidget)

from ...core import lines as xlines
from ...core.mapline import line_point_spectrum
from ...core.maptools import channels_of
from ...core.spectrum import default_roi, fwhm_ev
from ...io.elements import atomic_number, symbol
from ...plot.mapline import line_point_um
from .. import theme
from ..imagekit import TileCanvas, TileSpec, auto_levels, colormap
from ..plotkit import Curve, SpectrumPlot, edges_of, element_markers, pen, style_plot
from .base import DocumentView, ExportOption, FigureRequest


@dataclass
class Profile:
    key: str
    label: str
    counts: np.ndarray  # gross counts per point
    z: int | None
    note: str


ROW_PX = 70  # height of one stacked profile; with many profiles the stack scrolls
LABEL_PX = 64  # width of the profile names column


class _ProfileBox(pg.ViewBox):
    """x zoom and pan only; when the stack scrolls, the wheel scrolls it (Ctrl+wheel zooms)."""

    def __init__(self, view: "LineView"):
        super().__init__(enableMenu=False)
        self.view = view
        self.setMouseEnabled(x=True, y=False)

    def wheelEvent(self, ev, axis=None):
        if self.view.prof_scrolling and not (ev.modifiers() & Qt.KeyboardModifier.ControlModifier):
            ev.ignore()
            return
        super().wheelEvent(ev, axis)


def _z_of(label: str) -> int | None:
    s = label.replace(" ", "")
    s = s[:-1] if len(s) > 1 and s[-1] in "KLMN" else s
    try:
        return atomic_number(s)
    except ValueError:
        return None


class LineView(DocumentView):
    kind = "line"

    def __init__(self, workspace, project, analysis, field=None):
        super().__init__(workspace, project)
        self.an = analysis
        self.ln = analysis.line_data
        self.fld = field
        self.per_second = False
        self.stacked = True
        self.point: int | None = None
        self.ratio: tuple[str, str] | None = None
        self.d = np.asarray(self.ln.distance_um, dtype=np.float64)
        self.spec_point = analysis.spectrum

        self.unit_group = self.tb_choice([("counts", "Counts", "Counts per point (gross, as stored)"),
                                          ("cps", "Counts / s", "Counts divided by the dwell time per point")],
                                         "counts", self._set_unit)
        self.toolbar.addSeparator()
        self.layout_group = self.tb_choice([("stacked", "Stacked", "One row per element, shared distance axis"),
                                            ("overlaid", "Overlaid", "All profiles on one axis")],
                                           "stacked", self._set_layout)
        self.toolbar.addSeparator()
        self.ratio_menu = QMenu(self)
        self.ratio_menu.aboutToShow.connect(self._fill_ratio_menu)
        self.tb_menu_button("Ratio ▾", "Ratio of two profiles point by point (Poisson 1 sigma band)", self.ratio_menu)
        self.tb_spacer()
        self.tb_action("Export…", "Figure of the profiles, live preview (Ctrl+E)", self._export)

        # left: field image with the line
        self.canvas = TileCanvas()
        self.canvas.hovered.connect(self._image_hover)
        self.canvas.context_requested.connect(lambda k, g, x, y: self._menu(g))
        # right: profiles over the point spectrum
        self.prof = pg.GraphicsLayoutWidget()
        self.prof_scroll = QScrollArea()
        self.prof_scroll.setWidgetResizable(True)
        self.prof_scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.prof_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.prof_scroll.setWidget(self.prof)
        self.prof.scene().sigMouseMoved.connect(self._prof_moved)
        self.prof.scene().sigMouseClicked.connect(self._prof_clicked)
        self.prof.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.prof.customContextMenuRequested.connect(lambda pos: self._menu(self.prof.mapToGlobal(pos)))
        self._plots: list[pg.PlotItem] = []
        self._vlines: list[pg.InfiniteLine] = []
        self.spec = SpectrumPlot()
        self.spec.hovered.connect(self._spec_hover)
        self.spec.clicked.connect(self.peak_clicked.emit)
        self.spec.context_requested.connect(lambda g, e: self._menu(g, e))
        spec_box = QWidget()
        sl = QVBoxLayout(spec_box)
        sl.setContentsMargins(0, 0, 0, 0)
        sl.setSpacing(0)
        head = QHBoxLayout()
        head.setContentsMargins(8, 2, 4, 2)
        self.sel_label = QLabel("")
        self.sel_label.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        head.addWidget(self.sel_label, 1)
        self.sum_button = QToolButton()
        self.sum_button.setText("Line sum")
        self.sum_button.setToolTip("Back to the stored sum spectrum of the whole line (Esc)")
        self.sum_button.clicked.connect(lambda: self.set_point(None))
        head.addWidget(self.sum_button)
        cmp_button = QToolButton()
        cmp_button.setText("→ Compare")
        cmp_button.setToolTip("Add this spectrum to the Compare tab")
        cmp_button.clicked.connect(self.send_to_compare)
        head.addWidget(cmp_button)
        sl.addLayout(head)
        sl.addWidget(self.spec, 1)
        right = QSplitter(Qt.Orientation.Vertical)
        right.addWidget(self.prof_scroll)
        right.addWidget(spec_box)
        right.setSizes([420, 260])
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(self.canvas)
        split.addWidget(right)
        split.setStretchFactor(0, 1)
        split.setStretchFactor(1, 3)
        split.setSizes([330, 820])
        self.body.addWidget(split)
        esc = QShortcut(QKeySequence("Escape"), self)
        esc.setContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
        esc.activated.connect(lambda: self.set_point(None))

        self.profiles = self._build_profiles()
        self._draw_image()
        self.redraw()
        self._show_spectrum()

    # ------------------------------------------------------------------ data
    def _build_profiles(self) -> list[Profile]:
        ln, an = self.ln, self.an
        out, have = [], set()
        for p in ln.profiles:
            z = _z_of(p.label)
            out.append(Profile(f"stored:{p.label}", p.label, np.asarray(p.counts, dtype=np.float64), z,
                               f"stored by APEX: channels {p.start_channel}–{p.end_channel} "
                               f"({p.start_kev:.3f}–{p.end_kev:.3f} keV), gross counts per point"))
            if z:
                have.add(z)
        beam = self.beam_kev()
        zs = self.ws.elements.zs
        for z in zs:
            if z in have or not beam:
                continue
            line = xlines.main_line(z, beam)
            if line is None:
                continue
            roi = default_roi(an.spectrum, line, avoid_z=zs)
            ch = channels_of(ln.energy_kev, roi.lo_kev, roi.hi_kev, ln.n_channels)
            if ch is None:
                continue
            out.append(Profile(f"win:{line.name}", line.name, ln.window_profile(*ch).astype(np.float64), z,
                               f"{line.name} ± 1 FWHM: channels {ch[0]}–{ch[1]} summed from the point spectra (LSD), "
                               f"gross counts per point"))
        return out

    def _profile(self, key) -> Profile | None:
        return next((p for p in self.profiles if p.key == key), None)

    def _colour(self, p: Profile, scheme: str | None = None) -> str:
        els = self.ws.elements
        pal = theme.element_palette(scheme)
        if p.z and p.z in els:
            return pal[els.slot(p.z) % len(pal)]
        unmarked = [q.key for q in self.profiles if not (q.z and q.z in els)]
        return pal[(len(els.zs) + unmarked.index(p.key)) % len(pal)]

    def series(self, scheme: str | None = None):
        """[(label, y, sigma or None, colour, note)] as shown."""
        k = 1.0 / self.ln.dwell_s if self.per_second else 1.0
        out = [(p.label, p.counts * k, None, self._colour(p, scheme), p.note) for p in self.profiles]
        if self.ratio is not None:
            a, b = self._profile(self.ratio[0]), self._profile(self.ratio[1])
            if a is not None and b is not None:
                with np.errstate(divide="ignore", invalid="ignore"):
                    r = np.where(b.counts > 0, a.counts / b.counts, np.nan)
                    sig = np.abs(r) * np.sqrt(np.where(a.counts > 0, 1 / a.counts, np.nan) + 1 / b.counts)
                ink = theme.tokens().ink if scheme is None else "black"
                out.append((f"{a.label} / {b.label}", r, sig, ink,
                            f"ratio of gross counts per point; 1 sigma Poisson, uncorrelated; NaN where "
                            f"{b.label} = 0"))
        return out

    @property
    def prof_scrolling(self) -> bool:
        return self.prof.minimumHeight() > self.prof_scroll.viewport().height()

    def y_label(self) -> str:
        return "Counts / s" if self.per_second else "Counts per point"

    # ------------------------------------------------------------------ drawing
    def _draw_image(self):
        ln = self.ln
        img = self.fld.image if (self.fld is not None and self.fld.image is not None) else None
        if img is not None:
            rows, cols = img.data.shape[:2]
            w, h = cols * img.pixel_um_x, rows * img.pixel_um_y
            spec = TileSpec("image", f"{self.fld.name}  ({img.detector})", w, h, values=img.data,
                            cmap=colormap("gray"), levels=auto_levels(img.data, (0.1, 99.9)))
        else:
            w, h = ln.field_width_um, ln.field_height_um
            spec = TileSpec("image", "no field image stored", w, h, values=np.zeros((2, 2)), cmap=colormap("gray"),
                            levels=(0, 1))
        self.canvas.set_tiles([spec], columns=1)
        (x0, y0), (x1, y1) = ln.start_um, ln.end_um
        self.canvas.set_shapes([("line", (x0, y0, x1 - x0, y1 - y0), theme.tokens().action, "", True)])
        # start on the line and its surroundings (double-click: the whole field)
        pad = max(abs(x1 - x0), abs(y1 - y0), 1e-6) * 0.6
        box = self.canvas.tiles["image"].box
        box.setRange(xRange=(max(0.0, min(x0, x1) - pad), min(w, max(x0, x1) + pad)),
                     yRange=(max(0.0, min(y0, y1) - pad), min(h, max(y0, y1) + pad)), padding=0)

    def redraw(self):
        gw = self.prof
        gw.clear()
        t = theme.tokens()
        gw.setBackground(t.card)
        self._plots, self._vlines = [], []
        series = self.series()
        n = len(series) if self.stacked else 1
        self.prof.setMinimumHeight(n * ROW_PX + 40 if self.stacked else 0)  # taller than the pane: it scrolls
        first = None
        for i in range(max(1, n)):
            if self.stacked and series:
                label, _, _, col, note = series[i]
                lab = gw.addLabel(label, row=i, col=0, color=QColor(col), size="9pt", bold=True, justify="right")
                lab.setFixedWidth(LABEL_PX)
            pi = gw.addPlot(row=i, col=1, viewBox=_ProfileBox(self))
            pi.hideButtons()
            pi.setMenuEnabled(False)
            style_plot(pi)
            pi.getAxis("left").setWidth(52)
            if first is None:
                first = pi
            else:
                pi.setXLink(first)
            if i < n - 1:
                pi.getAxis("bottom").setStyle(showValues=False)
            self._plots.append(pi)
            v = pg.InfiniteLine(angle=90, movable=False, pen=pen(t.muted, 1.0, "dot"))
            v.hide()
            pi.addItem(v, ignoreBounds=True)
            self._vlines.append(v)
        if not series:
            return
        if not self.stacked:
            self._plots[0].addLegend(offset=(-8, 8), labelTextSize="8pt")
        for i, (label, y, sig, col, note) in enumerate(series):
            pi = self._plots[i if self.stacked else 0]
            if sig is not None:
                lo = pg.PlotDataItem(self.d, y - sig, pen=pen(col, 0.5, "dot"))
                hi = pg.PlotDataItem(self.d, y + sig, pen=pen(col, 0.5, "dot"))
                c = QColor(col)
                c.setAlpha(50)
                pi.addItem(pg.FillBetweenItem(lo, hi, brush=c))
            pi.plot(self.d, y, pen=pen(col, 1.4), symbol="o", symbolSize=4, symbolBrush=QColor(col),
                    symbolPen=None, name=label, connect="finite")
        self._plots[-1].setLabel("bottom", "Distance along the line (µm)")
        if not self.stacked:
            self._plots[0].setLabel("left", self.y_label())
        self._place_point()
        parts = [f"{self.ln.n_points} points over {self.ln.length_um:.4g} µm (step {self.ln.step_um:.4g} µm)",
                 f"dwell {self.ln.dwell_s:g} s per point", f"y: {self.y_label().lower()}"]
        n_comp = sum(1 for p in self.profiles if p.key.startswith("win:"))
        if n_comp:
            parts.append(f"{n_comp} profile(s) summed from the point spectra for marked elements")
        self.note.setText(". ".join(parts) + ". Gross counts (background included), as stored.")

    def _place_point(self):
        for v in self._vlines:
            if self.point is None:
                v.hide()
            else:
                v.setPos(self.d[self.point])
                v.show()
        if self.point is None:
            self.canvas.set_cursor(None, None)
        else:
            x, y = line_point_um(self.ln, self.point)
            self.canvas.set_cursor(x, y)

    def _show_spectrum(self, keep_view: bool = False):
        sp = self.spec_point
        whole = self.an.spectrum
        curves = []
        if sp is not whole and whole is not None and whole.live_time_s > 0:
            k = sp.live_time_s / whole.live_time_s
            curves.append(Curve("whole", f"line sum × {k:.3g} (live-time scaled)", edges_of(whole.energy_kev),
                                whole.counts * k, theme.tokens().muted, "solid", True, 1.0))
        what = "line sum (stored)" if sp is whole else sp.label.split(", ", 1)[-1]
        curves.append(Curve("sel", what, edges_of(sp.energy_kev), sp.counts, theme.series_color(0)))
        beam = self.beam_kev() or float(sp.energy_kev[-1])
        self.spec.set_curves(curves, x_max=min(beam, float(sp.energy_kev[-1])), keep_view=keep_view)
        self.spec.set_markers(element_markers(self.ws.elements, beam, 0.0, beam))
        self.sel_label.setText(f"Spectrum: {what}  ·  {int(sp.counts.sum()):,} counts  ·  live time "
                               f"{sp.live_time_s:.4g} s")
        self.sum_button.setEnabled(sp is not whole)

    def set_point(self, i: int | None):
        self.point = i
        self.spec_point = self.an.spectrum if i is None else line_point_spectrum(self.an, i)
        self._place_point()
        self._show_spectrum(keep_view=True)
        self.touched.emit()

    # ------------------------------------------------------------------ mouse
    def _point_at_scene(self, pos):
        for pi in self._plots:
            if pi.vb.sceneBoundingRect().contains(pos):
                x = pi.vb.mapSceneToView(pos).x()
                return int(np.argmin(np.abs(self.d - x)))
        return None

    def _prof_moved(self, pos):
        i = self._point_at_scene(pos)
        if i is None:
            self.readout.emit("")
            return
        vals = "  ·  ".join(f"{label} {y[i]:.4g}" for label, y, _, _, _ in self.series())
        self.readout.emit(f"point {i} at {self.d[i]:.3f} µm  |  {vals}  |  click: its spectrum")
        x, y = line_point_um(self.ln, i)
        self.canvas.set_cursor(x, y)

    def _prof_clicked(self, ev):
        if ev.button() != Qt.MouseButton.LeftButton:
            return
        i = self._point_at_scene(ev.scenePos())
        if i is not None:
            self.set_point(i)

    def _image_hover(self, key, x, y):
        if not key or not np.isfinite(x):
            self.readout.emit("")
            return
        self.readout.emit(f"x {x:.2f} µm, y {y:.2f} µm  |  the line: ({self.ln.start_um[0]:.2f}, "
                          f"{self.ln.start_um[1]:.2f}) → ({self.ln.end_um[0]:.2f}, {self.ln.end_um[1]:.2f}) µm")

    def _spec_hover(self, e):
        sp = self.spec_point
        if not np.isfinite(e):
            self.readout.emit("")
            return
        i = int(round((e * 1000 - sp.offset_ev) / sp.ev_per_channel))
        cnt = f"counts {int(sp.counts[i])}" if 0 <= i < sp.n_channels else "outside the spectrum"
        near = xlines.nearest_lines(e, sp.hv_kv, fwhm_ev(sp, max(e, 0.1)) / 2000, limit=3)
        self.readout.emit(f"E {e:.3f} keV: {cnt}   |   " +
                          (", ".join(f"{ln.name} {1000 * d:+.0f} eV" for ln, d in near) or "no line within FWHM/2"))

    def _menu(self, gpos, e: float | None = None):
        menu = QMenu(self)
        if e is not None:
            menu.addAction("Identify peak here", lambda: self.peak_clicked.emit(e))
        menu.addAction("Line sum spectrum", lambda: self.set_point(None)).setEnabled(self.point is not None)
        menu.addAction("Spectrum → Compare", self.send_to_compare)
        menu.addSeparator()
        menu.addAction("Export figure…", self._export)
        menu.addAction("Export line data (CSV)…", self.export_data_dialog)
        menu.addAction("Copy profiles as image", lambda: self.ws.copy_image(self.prof.grab()))
        menu.exec(gpos)

    def _fill_ratio_menu(self):
        m = self.ratio_menu
        m.clear()
        a = m.addAction("No ratio", self._ratio_setter(None))
        a.setCheckable(True)
        a.setChecked(self.ratio is None)
        for p in self.profiles:
            sub = m.addMenu(f"{p.label} / …")
            for q in self.profiles:
                if q.key != p.key:
                    a = sub.addAction(f"{p.label} / {q.label}", self._ratio_setter((p.key, q.key)))
                    a.setCheckable(True)
                    a.setChecked(self.ratio == (p.key, q.key))

    def _ratio_setter(self, r):
        def slot(*_):
            self.ratio = r
            self.redraw()
            self.touched.emit()
        return slot

    def _set_unit(self, key):
        self.per_second = key == "cps"
        self.redraw()
        self.touched.emit()

    def _set_layout(self, key):
        self.stacked = key == "stacked"
        self.redraw()
        self.touched.emit()

    def send_to_compare(self):
        self.ws.compare([self.spec_point])

    # ------------------------------------------------------------------ contract
    def key(self) -> str:
        return f"line:{self.project.path}::{self.an.h5path}"

    def title(self) -> str:
        return self.an.label

    def tooltip(self) -> str:
        return f"{self.project.path.name}: {self.an.label} (line scan)"

    def beam_kev(self):
        return self.an.spectrum.hv_kv if self.an.spectrum is not None else None

    def edax_zs(self):
        return list(self.an.spectrum.z_identified) if self.an.spectrum else []

    def fwhm_at(self):
        sp = self.an.spectrum
        return (lambda e: fwhm_ev(sp, e)) if sp is not None else None

    def details_nodes(self):
        return [self.an]

    def on_elements_changed(self):
        self.profiles = self._build_profiles()
        if self.ratio and not all(self._profile(k) for k in self.ratio):
            self.ratio = None
        self.redraw()
        self._show_spectrum(keep_view=True)

    def on_preview_changed(self):
        beam = self.beam_kev()
        if beam:
            self.spec.set_markers(element_markers(self.ws.elements, beam, 0.0, beam))

    def restyle(self):
        self.canvas.restyle()
        self.spec.restyle()
        self._draw_image()
        self.redraw()
        self._show_spectrum(keep_view=True)

    def _export(self):
        self.ws.export_figure(self)

    def figure_request(self) -> FigureRequest:
        from ...plot.mapline import ProfileSeries, draw_profiles
        ser = [ProfileSeries(label, y, col, note, sig) for label, y, sig, col, note in self.series("light")]

        def draw(fig, s):
            stacked = s.get("layout", "stacked" if self.stacked else "overlaid") == "stacked"
            rec = draw_profiles(fig, self.d, ser, self.y_label(), stacked, s["style"], s.get("title", ""),
                                self.point if s.get("point", False) else None)
            rec["line"] = self.an.label
            rec["source"] = self.ln.source
            return rec

        def height_for(w, s):
            stacked = s.get("layout", "stacked") == "stacked"
            return 18.0 + (22.0 * len(ser) if stacked else 60.0)

        return FigureRequest(
            what=f"Line {self.an.label}", suggested_name=f"{self.an.label.replace(' / ', '__')}_profiles",
            folder=self.ws.default_dir(self.project), draw=draw, width_mm=160, height_for=height_for,
            options=[ExportOption("layout", "Layout", ["stacked", "overlaid"] if self.stacked else
                                  ["overlaid", "stacked"], "One row per profile, or all on one axis"),
                     ExportOption("point", "Mark the picked point", False, "A dotted line at the point shown below")],
            data_export=self.export_data)

    def export_data(self, folder):
        from ...export.mapline import export_line
        from ...export.paths import safe_name
        return export_line(self.ln, folder, safe_name(self.an.label.replace(" / ", "__")))

    def export_data_dialog(self):
        folder = self.ws.ask_dir(self.project)
        if folder is None:
            return
        files = self.ws.guarded_write(lambda: self.export_data(folder), folder)
        if files:
            self.message.emit(f"wrote {len(files)} files → {folder}")
