"""Spectra view: overlay and compare any number of spectra (analyses, map regions, line points).

Top: the interactive plot (plotkit.SpectrumPlot). Bottom: three tabs, Series (show/hide, rename, remove,
counts, live time), Net intensities (fitted net counts per second of each marked element's default line family in
every spectrum, core.fitnet: top-hat filtered least squares, the counts the peak areas shade and the Composition tab
uses) and Composition (gui.composition_panel). Nothing modifies a spectrum: the
normalization is a display choice, recorded in every export.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QColor
from PySide6.QtWidgets import (QAbstractItemView, QColorDialog, QHeaderView, QMenu, QSplitter, QTableWidget,
                               QTableWidgetItem, QTabWidget)

from ...core import lines as xlines
from ...core.spectrum import NORMALIZATIONS, channel_mask, fwhm_ev, normalize
from ...core.stats import ADDED_NOTE, largest_difference, shares_counts, time_factor
from ...io.elements import symbol
from ...io.model import Spectrum
from .. import theme
from ..plotkit import SERIES_DASHES, Curve, SpectrumPlot, edges_of, element_markers
from ..widgets import enable_copy_menu
from .base import DocumentView, ExportOption, FigureRequest

log = logging.getLogger("edspresso.gui")

NORM_TEXT = {"none": "Counts", "live_time": "Counts / s", "live_time_per_kev": "Counts / s / keV",
             "total": "Fraction of total", "max": "÷ highest peak", "window": "÷ window"}
NORM_TIP = {"none": "Counts as stored", "live_time": "Counts divided by the live time of each spectrum",
            "live_time_per_kev": "Counts per second per keV (live time and channel width)",
            "total": "Each spectrum divided by its total counts",
            "max": "Each spectrum divided by its highest channel (above 0.1 keV): peaks compare by shape",
            "window": "Each spectrum divided by its counts in the energy window (Shift + drag to set it)"}
Y_LABEL = {"none": "Counts", "live_time": "Counts s⁻¹", "live_time_per_kev": "Counts s⁻¹ keV⁻¹",
           "total": "Fraction of total counts", "max": "Counts / highest channel",
           "window": "Counts / counts in window"}


@dataclass
class Entry:
    spectrum: Spectrum
    label: str
    visible: bool = True
    slot: int = 0  # colour / dash slot, kept for the life of the entry
    color: str | None = None  # chosen by the user (screen and figures); None = the slot's colour

    def shown_color(self, scheme: str | None = None) -> str:
        return self.color or theme.series_color(self.slot, scheme)

    def dash(self) -> str:
        return SERIES_DASHES[(self.slot // 7) % len(SERIES_DASHES)]


MPL_DASH = {"solid": "-", "dash": "--", "dashdot": "-.", "dot": ":"}


# ---- the names and colours the user gave a stored spectrum: kept in gui.ini, found again when the file is reopened
def _kept_key(sp: Spectrum) -> str | None:
    if "::" not in sp.source:  # derived spectra (sums, ...) have no stable identity
        return None
    import hashlib
    return "spectrum_looks/" + hashlib.sha1(sp.source.encode("utf-8")).hexdigest()[:20]


def kept_look(sp: Spectrum) -> tuple[str | None, str | None]:
    """(name, colour) the user gave this spectrum in an earlier session, None where none was given."""
    key = _kept_key(sp)
    if key is None:
        return None, None
    from ..widgets import settings
    raw = settings().value(key)
    if not raw:
        return None, None
    name, _, color = str(raw).partition("	")
    return (name or None), (color if color and QColor(color).isValid() else None)


def keep_look(sp: Spectrum, name: str | None, color: str | None):
    key = _kept_key(sp)
    if key is None:
        return
    from ..widgets import settings
    st = settings()
    name = name if name and name != sp.label else None
    if name or color:
        st.setValue(key, f"{name or ''}	{color or ''}")
    else:
        st.remove(key)
PER_SERIES = 8  # spectra that get their own name and colour fields in the export dialog
AS_ABOVE = "as chosen above"
PRECISION_TARGET = 0.01  # relative counting uncertainty the hint of the Net intensities tooltips aims at (a choice)
GREYS = ("black", "0.45", "0.65", "0.3", "0.55", "0.75")
LABEL_MODE = {"above the peaks": "above", "top of the plot": "top", "none (lines only)": "none"}
LABEL_TEXT = {"line names (Si Kα)": "line", "element symbols (Si)": "element"}
MARKER_STYLE = {"leader from the peak": "leader", "full height": "full", "none": "none"}
WHICH_LINES = {"α lines": "alpha", "α and β lines": "main", "all lines": "all"}
LOG_FLOOR = {"automatic": None, "10⁻² × the highest": 1e-2, "10⁻³ × the highest": 1e-3, "10⁻⁴ × the highest": 1e-4,
             "10⁻⁵ × the highest": 1e-5, "all data": 0.0}


def spectrum_request(ws, project, spectra: list[Spectrum], labels: list[str], colors: list[str] | None,
                     dashes: list[str] | None, *, norm: str = "none", window=None, log_y: bool = False,
                     x_range: tuple[float, float] | None = None, offset: float = 0.0, what: str = "Spectra",
                     stem: str = "spectra", data_export=None, background: tuple = ("snip", ()),
                     show_background: bool = False) -> FigureRequest:
    """The figure request of one or more spectra, shared by the spectra, map and line views (the same options and
    look everywhere). colors/dashes: the on-screen look of each series (light-scheme colours). background: the
    plot's (mode, points keV) of the continuum (SpectrumPlot.background_state)."""
    elements = ws.elements
    lo, hi = x_range if x_range is not None else (0.0, None)
    lo = max(lo, 0.0)
    top = 0.0
    if offset:
        for sp in spectra:
            y, _, _ = normalize(sp, norm, window)
            top = max(top, float(np.nanmax(y)))

    def draw(fig, s):
        from ...plot.spectrum import SpectrumPlotOptions, draw_spectra
        from ...plot.style import DEFAULT
        look = s.get("colors", "as on screen")
        cols, dsh = None, None
        if look == "as on screen":
            cols, dsh = colors, [MPL_DASH.get(d, "-") for d in dashes] if dashes else None
        elif look == "black":
            cols = ["black"] * len(spectra)
        elif look == "greys":
            cols = [GREYS[i % len(GREYS)] for i in range(len(spectra))]
        names = list(labels)
        for i in range(min(len(spectra), PER_SERIES)):  # one spectrum's own name and colour win
            names[i] = str(s.get(f"name{i}", labels[i])).strip() or labels[i]
            own = s.get(f"color{i}", AS_ABOVE)
            if own != AS_ABOVE:
                if cols is None:  # the style cycle: spell it out so one entry can change
                    import matplotlib as mpl
                    cyc = mpl.rcParams["axes.prop_cycle"].by_key().get("color", ["black"])
                    cols = [cyc[k % len(cyc)] for k in range(len(spectra))]
                cols = list(cols)
                cols[i] = own
        mark_col = s.get("marker_colors", "element colours") == "element colours"
        floor = LOG_FLOOR.get(s.get("log_floor", "automatic"))
        yscale = "log" if log_y else "linear"
        if floor is not None and log_y:
            # relative to the highest value shown; 0 = every positive channel
            tops = [float(np.nanmax(normalize(sp, norm, window)[0])) for sp in spectra]
            floor = (floor * max(tops)) if floor > 0 else min(
                float(np.nanmin(np.where(normalize(sp, norm, window)[0] > 0, normalize(sp, norm, window)[0], np.inf)))
                for sp in spectra)
        opts = SpectrumPlotOptions(
            yscale=yscale, normalization=norm, norm_window_kev=window if norm == "window" else None,
            stack_offset=offset * top, emin_kev=lo, emax_kev=hi, elements=list(elements.zs),
            peak_labels=elements.label_markers(max((sp.hv_kv or 0.0) for sp in spectra)),
            show_markers=bool(s.get("markers", True)), marker_lines=WHICH_LINES.get(s.get("which_lines"), "main"),
            peak_areas=bool(s.get("peak_areas", False)),
            background=background[0], background_points_kev=tuple(background[1]),
            background_curve=bool(s.get("background_curve", False)),
            show_legend=s.get("legend", "auto") != "none", legend_loc=s.get("legend", "auto"), labels=names,
            title=s.get("title", ""), width_mm=s["width_mm"], height_mm=s["height_mm"], colors=cols, linestyles=dsh,
            line_width_pt=float(s.get("line_width", 0.8)),
            element_colors={z: elements.color(z, "light") for z in elements.zs} if mark_col else None,
            label_mode=LABEL_MODE.get(s.get("label_mode"), "above"), label_text=LABEL_TEXT.get(s.get("label_text"), "line"),
            marker_style=MARKER_STYLE.get(s.get("marker_style"), "leader"),
            label_orientation=s.get("label_orientation", "vertical"), log_floor=floor)
        return draw_spectra(fig, spectra, opts, s.get("style", DEFAULT))

    from ..plotkit import areas_on_setting
    lines_default = "all lines" if elements.all_lines else "α and β lines"
    opts = [ExportOption("markers", "Element lines", True, "Lines of the marked elements", group="Element lines"),
            ExportOption("which_lines", "Lines", [lines_default] + [k for k in WHICH_LINES if k != lines_default],
                         "Which lines of each marked element are drawn"),
            ExportOption("label_mode", "Labels", list(LABEL_MODE),
                         "Above the peaks: each label above its peak; crowded labels move sideways, joined to their "
                         "line. Top: labels in a row along the top. None: lines only. Labels never overlap"),
            ExportOption("label_text", "Label text", list(LABEL_TEXT),
                         "Line names on every line, or the element symbol once (fewer labels on crowded spectra)"),
            ExportOption("marker_style", "Line style", list(MARKER_STYLE),
                         "Leader: a line from the peak up to its label. Full height: from the axis up"),
            ExportOption("label_orientation", "Orientation", ["vertical", "horizontal"], "Direction of the labels"),
            ExportOption("peak_areas", "Peak areas", areas_on_setting(),
                         "Shade each marked element's fitted lines (all lines of its family) as a band of its fitted "
                         "counts: the counts of the Net intensities table (listed in the JSON record)",
                         remember=False),
            ExportOption("background_curve", "Background curve", bool(show_background) and background[0] != "snip",
                         "The display continuum under each spectrum as a dashed curve (the plot's Background choice; "
                         "its method and parameters are in the JSON record). On at the start when a background other "
                         "than SNIP is chosen on screen and shown there", remember=False),
            ExportOption("marker_colors", "Colours", ["element colours", "grey"],
                         "Element colours: the colour each element has on screen (right-click an element in the "
                         "periodic table to change it)"),
            ExportOption("colors", "Spectra colours", ["as on screen", "black", "greys", "journal palette"],
                         "As on screen: the colours of the series table (right-click a series to change one). Journal "
                         "palette: Okabe–Ito, colour-blind safe", group="Spectra"),
            ExportOption("line_width", "Line width", 0.8, "Width of the spectrum lines", range=(0.2, 3.0, 0.1),
                         suffix=" pt"),
            ExportOption("legend", "Legend", ["auto", "upper right", "upper left", "outside right", "below", "none"],
                         "Where the names of the spectra go")]
    for i, lab in enumerate(labels[:PER_SERIES]):
        opts.append(ExportOption(f"name{i}", f"Name {i + 1}", lab, "The name of this spectrum in the legend",
                                 kind="text", group="Names and colours" if i == 0 else "", remember=False))
        opts.append(ExportOption(f"color{i}", f"Colour {i + 1}", AS_ABOVE,
                                 "This spectrum's colour; 'as chosen above' follows the Spectra colours choice",
                                 kind="color", remember=False))
    if log_y:
        opts.append(ExportOption("log_floor", "Log axis from", list(LOG_FLOOR),
                                 "Lower end of the log axis. Automatic: half the 2nd percentile of the values shown, "
                                 "so single-count channels do not stretch the axis"))
    return FigureRequest(what=what, suggested_name=stem, folder=ws.default_dir(project), draw=draw, width_mm=160,
                         height_mm=90, options=opts, data_export=data_export, kind="spectra")


class SpectraView(DocumentView):
    kind = "spectra"

    def __init__(self, workspace, project, spectra: list[Spectrum], key: str, title: str | None = None):
        super().__init__(workspace, project)
        self._key = key
        self._title = title
        self.entries: list[Entry] = []
        self._fits: dict = {}  # entry key -> Decomposition | error text, for _fit_zs and _fit_specs (see _refit)
        self._fit_zs, self._fit_specs, self._fit_pending = None, None, None
        self.norm = "none"
        self.offset = 0.0  # stack offset per series, display only (fraction of the highest visible value)
        self.plot = SpectrumPlot()
        self.plot.hovered.connect(self._hover)
        self.plot.clicked.connect(self._clicked)
        self.plot.window_selected.connect(self._window_selected)
        self.plot.window_changed.connect(self._window_selected)
        self.plot.context_requested.connect(self._context_menu)
        self.plot.background_changed.connect(self._on_background_changed)

        self._build_toolbar()
        self.series = QTableWidget(0, 5)
        self.series.setHorizontalHeaderLabels(["Spectrum", "kV", "Live time (s)", "Counts", "Source"])
        self.series.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for c in range(1, 5):
            self.series.horizontalHeader().setSectionResizeMode(c, QHeaderView.ResizeMode.ResizeToContents)
        self.series.verticalHeader().setVisible(False)
        self.series.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.series.setEditTriggers(QAbstractItemView.EditTrigger.DoubleClicked | QAbstractItemView.EditTrigger.EditKeyPressed)
        self.series.setToolTip("Tick to show; double-click a name to rename it; right-click for colour, order, "
                               "remove. A right-click on a curve in the plot renames or recolours it too")
        self.series.itemChanged.connect(self._series_edited)
        self.series.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.series.customContextMenuRequested.connect(self._series_menu)
        self.net = QTableWidget(0, 0)
        self.net.verticalHeader().setVisible(False)
        self.net.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.net.setToolTip("Fitted net counts per second (± 1 sigma) of each marked element's line family (all its "
                            "lines), by filtered least squares: the shaded peak areas. Right-click to copy")
        enable_copy_menu(self.net)
        from ..composition_panel import CompositionPanel
        self.composition = CompositionPanel(workspace, f"spectra:{key}")
        self.tables = QTabWidget()
        self.tables.addTab(self.series, "Series")
        self.tables.addTab(self.net, "Net intensities")
        self.tables.addTab(self.composition, "Composition")
        self.tables.setTabToolTip(2, "Composition of every shown spectrum side by side (wt %, at %, oxide wt %, "
                                     "oxide mol %), by the method chosen in the tab")
        split = QSplitter(Qt.Orientation.Vertical)
        split.setChildrenCollapsible(True)
        split.addWidget(self.plot)
        split.addWidget(self.tables)
        split.setStretchFactor(0, 4)
        split.setStretchFactor(1, 1)
        split.setSizes([520, 150])
        self.split = split
        self._composition_fitted = 0  # rows of the Composition table the lower pane was last grown for
        self.composition.filled.connect(self._fit_composition_pane)
        self.tables.currentChanged.connect(self._fit_composition_pane)
        self.body.addWidget(split)
        self.add_spectra(spectra, fit=True)

    # ------------------------------------------------------------------ toolbar
    def _build_toolbar(self):
        self.scale_group = self.tb_choice([("lin", "Linear", "Linear counts axis"),
                                           ("log", "Log", "Logarithmic counts axis (channels with 0 counts not drawn)")],
                                          "log" if self.plot.log_y else "lin", self._set_scale)
        self.toolbar.addSeparator()
        self.tb_label("Y")
        menu = QMenu(self)
        self.norm_actions = {}
        for k in NORMALIZATIONS:
            a = QAction(NORM_TEXT[k], menu)
            a.setCheckable(True)
            a.setChecked(k == self.norm)
            a.setToolTip(NORM_TIP[k])
            a.triggered.connect(self._norm_setter(k))
            menu.addAction(a)
            self.norm_actions[k] = a
        menu.setToolTipsVisible(True)
        self.norm_button = self.tb_menu_button(NORM_TEXT[self.norm] + " ▾", "What the y axis shows (display only; "
                                               "recorded in every export)", menu)
        self.toolbar.addSeparator()
        self.tb_action("View all", "Whole energy range, y fitted to the data (double-click the plot)", self.plot.view_all)
        self.tb_spacer()
        self.tb_action("Export…", "Figure for a paper or a slide, with a live preview (Ctrl+E)", self._export)

    def _norm_setter(self, k):
        def slot(*_):
            self.set_norm(k)
        return slot

    def set_norm(self, k: str):
        if k == "window" and self.plot.window() is None:
            self.message.emit("Set an energy window first: Shift + drag on the spectrum")
            k = self.norm
        self.norm = k
        for key, a in self.norm_actions.items():
            a.setChecked(key == k)
        self.norm_button.setText(NORM_TEXT[k] + " ▾")
        self.redraw(keep_view=True)
        self.touched.emit()

    def _set_scale(self, key):
        self.plot.set_log(key == "log")
        self.touched.emit()

    # ------------------------------------------------------------------ data
    def add_spectra(self, spectra: list[Spectrum], fit: bool = False) -> int:
        """Add spectra not already shown (same object, or same source and label); returns how many were added."""
        used = {e.slot for e in self.entries}
        shown = {(e.spectrum.source, e.spectrum.label) for e in self.entries}
        added = 0
        for sp in spectra:
            if any(sp is e.spectrum for e in self.entries) or (sp.source, sp.label) in shown:
                continue
            slot = next(i for i in range(len(used) + 1) if i not in used)
            used.add(slot)
            shown.add((sp.source, sp.label))
            name, color = kept_look(sp)
            self.entries.append(Entry(sp, name or sp.label, True, slot, color))
            added += 1
        if not added and spectra:
            return 0
        self._fill_series()
        self.redraw(keep_view=not fit)
        self.context_changed.emit()
        self.title_changed.emit()
        return added

    def remove_entry(self, i: int):
        if 0 <= i < len(self.entries):
            del self.entries[i]
            self._fill_series()
            self.redraw(keep_view=True)
            self.context_changed.emit()
            self.title_changed.emit()

    def visible(self) -> list[Entry]:
        return [e for e in self.entries if e.visible]

    def add_sum(self):
        """Add the sum of the spectra shown as one more spectrum of this view: counts and live times added
        (`core.stats.add_spectra`), for the statistics of several acquisitions of one material. Returns it, or None
        when they cannot be added (the reason goes to the status bar)."""
        from ...core.stats import add_spectra
        # a sum made here is left out: adding it to its own parts would count them twice
        vis = [e for e in self.visible() if not str(e.spectrum.header.get("derived", "")).startswith(ADDED_NOTE)]
        if len(vis) < 2:
            self.message.emit("Not added up: show at least two spectra (a sum already made is left out)")
            return None
        try:
            sp = add_spectra([e.spectrum for e in vis], f"Sum of {len(vis)} spectra")
        except ValueError as exc:
            self.message.emit(f"Not added up: {exc}")
            return None
        if not self.add_spectra([sp]):
            self.message.emit("This sum is already in the list")
            return None
        return sp

    def _y(self, sp: Spectrum):
        win = self.plot.window() if self.norm == "window" else None
        return normalize(sp, self.norm, win)

    def redraw(self, keep_view: bool = True):
        if not self.entries:
            self.plot.show_empty("No spectrum: select analyses in the project list, or send a map region here")
            self.note.setText("")
            self._fill_net()
            return
        curves, problems, top = [], [], 0.0
        ys = []
        self._scales = {}  # curve key -> (scale, offset): displayed y = counts * scale + offset (normalizations are linear)
        for e in self.entries:
            try:
                y, _, _ = self._y(e.spectrum)
            except ValueError as exc:
                problems.append(f"{e.label}: {exc}")
                y = np.full(e.spectrum.n_channels, np.nan)
            ys.append(y)
            if e.visible and np.isfinite(y).any():
                top = max(top, float(np.nanmax(y)))
        for i, (e, y) in enumerate(zip(self.entries, ys)):
            off = i * self.offset * top
            curves.append(Curve(str(id(e)), e.label + (f" (+{off:.3g})" if off else ""), edges_of(e.spectrum.energy_kev),
                                y + off, e.shown_color(), e.dash(), e.visible))
            tot = float(e.spectrum.counts.sum())
            if tot > 0 and np.isfinite(y).all():
                self._scales[str(id(e))] = (float(np.sum(y)) / tot, off)
        beam = self.beam_kev() or float(max(e.spectrum.energy_kev[-1] for e in self.entries))
        pkey = "spectra:" + "|".join(sorted({e.spectrum.source for e in self.entries}))
        if pkey != getattr(self, "_points_for", None):
            self._points_for = pkey
            self.plot.set_points_key(pkey)
        self.plot.set_curves(curves, x_max=beam, keep_view=keep_view)
        self.plot.set_y_label(Y_LABEL[self.norm])
        self._update_markers()
        n = len(self.entries)
        notes = [f"{n} spectr{'a' if n != 1 else 'um'}", f"y: {NORM_TEXT[self.norm].lower()}"]
        if self.offset:
            notes.append(f"stacked: +{self.offset:g} × the highest value per series (display only)")
        if problems:
            notes.append("not drawn: " + "; ".join(problems))
        sums = [e for e in self.entries if str(e.spectrum.header.get("derived", "")).startswith(ADDED_NOTE)]
        derived = [e for e in self.entries if "derived" in e.spectrum.header and e not in sums]
        if derived:
            notes.append(f"{len(derived)} summed from pixels or points (nominal live time)")
        if sums:
            notes.append(f"{len(sums)} added up from the spectra of this list")
        kvs = sorted({float(e.spectrum.hv_kv) for e in self.entries})
        if len(kvs) > 1:  # facts: peak heights at two beam energies are not a difference of composition
            notes.append("beam energies differ (" + ", ".join(f"{k:g}" for k in kvs) + " kV): line intensities "
                         "change with the beam energy, compare compositions, not peak heights")
        self._note_base = ". ".join(notes) + ". Data are never modified."
        self.note.setText(self._note_base)
        self._fill_net()

    def _update_markers(self):
        beam = self.beam_kev()
        self._update_areas()
        if not beam:
            self.plot.set_markers([])
            return
        self.plot.set_markers(element_markers(self.ws.elements, beam, 0.0, beam,
                                              [e.spectrum for e in self.entries if e.visible]))

    def _fits_current(self) -> bool:
        """The fits held are those of the spectra shown, for the marked elements."""
        return (getattr(self, "_fit_zs", None) == tuple(self.ws.elements.zs)
                and getattr(self, "_fit_specs", None) == {str(id(e)): id(e.spectrum) for e in self.entries}
                and getattr(self, "_fit_bg", None) == self.plot.background_state())

    def _refit(self):
        """Fit every spectrum for the marked elements on a worker thread (cached per spectrum); the areas and the Net
        intensities table are filled when the fits are back."""
        from ..plotkit import submit_decompositions
        zs, specs = tuple(self.ws.elements.zs), {str(id(e)): e.spectrum for e in self.entries}
        bg = self.plot.background_state()
        want = (zs, {k: id(v) for k, v in specs.items()}, bg)
        if self._fits_current() or getattr(self, "_fit_pending", None) == want:
            return
        self._fit_pending = want

        def done(res):
            self._fit_pending = None
            self._fits, self._fit_zs, self._fit_specs = res, zs, {k: id(v) for k, v in specs.items()}
            self._fit_bg = bg
            self._draw_fit_areas()
            self._fill_net()

        submit_decompositions(self.ws, f"spectra:{id(self)}", specs, zs, done, background=bg)

    def _fit_composition_pane(self, *_):
        """When the Composition tab shows a table with more rows than the lower pane was last grown for, grow the
        pane (never beyond 45 % of the view) until every row shows. It never shrinks: a size the user sets is kept
        until the table gets longer."""
        rows = self.composition.table.rowCount()
        if rows <= self._composition_fitted or self.tables.currentWidget() is not self.composition:
            return
        self._composition_fitted = rows
        top, bottom = self.split.sizes()
        need = self.composition.wanted_height() + self.tables.tabBar().sizeHint().height() + 4
        want = min(need, int(0.45 * (top + bottom)))
        if want > bottom:
            self.split.setSizes([top + bottom - want, want])

    def shutdown(self):
        self.ws.jobs.cancel(f"fit:spectra:{id(self)}")

    def _on_background_changed(self):
        self._fit_pending = None
        self._update_areas()

    def _draw_fit_areas(self):
        from ..plotkit import background_item, peak_area_items
        areas, bgs = [], []
        if self._fits_current():
            cols = {c.key: c.color for c in self.plot.curves()}
            for e in self.entries:
                key = str(id(e))
                dec = self._fits.get(key)
                if key in getattr(self, "_scales", {}) and dec is not None and not isinstance(dec, str):
                    k, off = self._scales[key]
                    areas += peak_area_items(key, dec, self.ws.elements, k, off)
                    b = background_item(key, dec, e.spectrum, cols.get(key, e.shown_color()), k, off)
                    if b is not None:
                        bgs.append(b)
        self.plot.set_backgrounds(bgs)
        self.plot.set_areas(areas)
        # a continuum that ends well below the beam energy is worth a line under the plot (glyph + word, calm)
        charging = []
        if self._fits_current():
            for e in self.entries:
                dec = self._fits.get(str(id(e)))
                cont = getattr(dec, "continuum", None)
                for q in (cont.problems if cont is not None else []):
                    if "charges" in q:
                        charging.append(f"{e.label}: {q}")
        base = getattr(self, "_note_base", self.note.text())
        self.note.setText(base + "".join(f"  ! check: {t}." for t in charging[:3])
                          + (f"  ! check: {len(charging) - 3} more spectra charge." if len(charging) > 3 else ""))

    def _update_areas(self):
        self._draw_fit_areas()
        self._refit()

    def on_elements_changed(self):
        self._update_markers()
        self._fill_net()

    def on_preview_changed(self):
        self._update_markers()

    # ------------------------------------------------------------------ tables
    def _fill_series(self):
        self._update_composition()  # shown spectra, names: the Composition tab follows them
        t = self.series
        t.blockSignals(True)
        t.setRowCount(len(self.entries))
        for r, e in enumerate(self.entries):
            sp = e.spectrum
            it = QTableWidgetItem(e.label)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable | Qt.ItemFlag.ItemIsEditable)
            it.setCheckState(Qt.CheckState.Checked if e.visible else Qt.CheckState.Unchecked)
            it.setForeground(QColor(e.shown_color()))
            it.setToolTip(sp.source)
            t.setItem(r, 0, it)
            lt = f"{sp.live_time_s:.4g}" + (" (nominal)" if "derived" in sp.header and "nominal" in str(sp.header["derived"]) else "")
            for c, text in enumerate([f"{sp.hv_kv:g}", lt, f"{int(sp.counts.sum()):,}", sp.source.split("::")[-1]], 1):
                cell = QTableWidgetItem(text)
                cell.setFlags(cell.flags() & ~Qt.ItemFlag.ItemIsEditable)
                if c == 4:
                    cell.setToolTip(sp.source + (f"\n{sp.header['derived']}" if "derived" in sp.header else ""))
                t.setItem(r, c, cell)
        t.blockSignals(False)

    def _series_edited(self, it: QTableWidgetItem):
        r = it.row()
        if it.column() != 0 or not 0 <= r < len(self.entries):
            return
        e = self.entries[r]
        e.visible = it.checkState() == Qt.CheckState.Checked
        e.label = it.text().strip() or e.spectrum.label
        keep_look(e.spectrum, e.label, e.color)
        self.redraw(keep_view=True)
        self.touched.emit()

    def _series_menu(self, pos):
        r = self.series.rowAt(pos.y())
        menu = QMenu(self)
        if 0 <= r < len(self.entries):
            menu.addAction("Show only this", lambda: self._only(r))
            menu.addAction("Move up", lambda: self._move(r, -1)).setEnabled(r > 0)
            menu.addAction("Move down", lambda: self._move(r, 1)).setEnabled(r < len(self.entries) - 1)
            menu.addAction("Remove", lambda: self.remove_entry(r))
            menu.addSeparator()
            menu.addAction("Rename…", lambda: self._ask_rename(r))
            menu.addAction("Colour…", lambda: self._choose_color(r))
            menu.addAction("Default colour", lambda: self._set_color(r, None)).setEnabled(
                self.entries[r].color is not None)
            menu.addSeparator()
        menu.addAction("Show all", self._show_all)
        a = menu.addAction("Add up the spectra shown", self.add_sum)
        a.setEnabled(len(self.visible()) >= 2)
        a.setToolTip("One more spectrum: the counts and live times of the spectra shown, added (same energy axis "
                     "and beam energy only)")
        menu.setToolTipsVisible(True)
        from ..widgets import copy_menu
        copy_menu(self.series, menu)
        menu.exec(self.series.viewport().mapToGlobal(pos))

    def _choose_color(self, r):
        c = QColorDialog.getColor(QColor(self.entries[r].shown_color()), self, f"Colour of {self.entries[r].label}")
        if c.isValid():
            self._set_color(r, c.name())

    def _set_color(self, r, color):
        if 0 <= r < len(self.entries):
            self.entries[r].color = color
            keep_look(self.entries[r].spectrum, self.entries[r].label, color)
            self._fill_series()
            self.redraw(keep_view=True)
            self.touched.emit()

    def _only(self, r):
        for i, e in enumerate(self.entries):
            e.visible = i == r
        self._fill_series()
        self.redraw()

    def _show_all(self):
        for e in self.entries:
            e.visible = True
        self._fill_series()
        self.redraw()

    def _move(self, r, d):
        j = r + d
        self.entries[r], self.entries[j] = self.entries[j], self.entries[r]
        self._fill_series()
        self.redraw()

    def net_rows(self, compute: bool = False):
        """[(entry, [(Z, FamilyNet | None, Decomposition | None, note)])] of the marked elements in every spectrum.
        Fits not back yet are pending (note "fitting…") unless compute=True, which fits them here (exports)."""
        from ...core.fitnet import decompose
        zs = self.ws.elements.zs
        fits = self._fits if self._fits_current() else {}
        out = []
        for e in self.entries:
            dec = fits.get(str(id(e)))
            if dec is None and compute and zs:
                try:
                    mode, pts = self.plot.background_state()
                    dec = decompose(e.spectrum, zs, background=mode, points_kev=pts)
                except Exception as exc:  # noqa: BLE001  reported in the cell
                    dec = f"{type(exc).__name__}: {exc}"
            cells = []
            for z in zs:
                if dec is None:
                    cells.append((z, None, None, "fitting…"))
                elif isinstance(dec, str):
                    cells.append((z, None, None, f"fit failed: {dec}"))
                else:
                    f = dec.fit.net_of(z)
                    if f is None:
                        cells.append((z, None, dec, f"no line excited at {e.spectrum.hv_kv:g} kV"))
                    elif not np.isfinite(f.net):
                        cells.append((z, None, dec, f"{f.name}: no line in the fitted range"))
                    else:
                        cells.append((z, f, dec, ""))
            out.append((e, cells))
        return out

    def _update_composition(self):
        from ..composition_panel import project_of
        items = [(e.label, e.spectrum, project_of(self.ws, e.spectrum)) for e in self.entries if e.visible]
        self.composition.set_inputs(items, self.ws.elements.zs)

    def _fill_net(self):
        self._update_composition()
        zs = self.ws.elements.zs
        t = self.net
        t.clear()
        if not zs or not self.entries:
            t.setRowCount(1)
            t.setColumnCount(1)
            t.setHorizontalHeaderLabels([""])
            t.setItem(0, 0, QTableWidgetItem("Mark elements (Elements panel, or click a peak) to see their net "
                                             "intensities in every spectrum"))
            t.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
            return
        rows = self.net_rows()
        t.setColumnCount(1 + len(zs))
        t.setRowCount(len(rows) + (1 if len(rows) > 1 else 0))
        t.setHorizontalHeaderLabels(["Spectrum"] + [f"{symbol(z)} (cps)" for z in zs])
        self._refit()
        if len(rows) > 1:
            self._fill_differences(rows)
        for r, (e, cells) in enumerate(rows):
            it = QTableWidgetItem(e.label)
            it.setForeground(QColor(e.shown_color()))
            t.setItem(r, 0, it)
            live = e.spectrum.live_time_s
            for c, (z, f, dec, note) in enumerate(cells, 1):
                if f is None:
                    cell = QTableWidgetItem("…" if note == "fitting…" else "—")
                    cell.setToolTip(note)
                else:
                    neg = np.isfinite(f.sigma) and f.sigma > 0 and f.net < -3 * f.sigma
                    unknown = not (np.isfinite(f.sigma) and f.sigma > 0)
                    check = bool(dec.fit.problems) or neg or unknown
                    glyph = "! " if check else ""
                    nopeak = (f.z, f.family) in dec.fit.no_peak
                    if nopeak:  # not fitted: said in words, a 0 would read as a measured value
                        cell = QTableWidgetItem(f"{glyph}no peak" + (f" (± {f.sigma / live:.2g})"
                                                                    if live > 0 and not unknown else ""))
                    elif live > 0:
                        sig = f"{f.sigma / live:.2g}" if not unknown else "?"
                        cell = QTableWidgetItem(f"{glyph}{f.net / live:.4g} ± {sig}")
                    else:
                        cell = QTableWidgetItem(f"{glyph}{f.net:.4g} counts")
                    if check:
                        cell.setForeground(QColor(theme.tone_color("warning")))
                    elif nopeak:
                        cell.setForeground(QColor(theme.tokens().muted))
                    r_ = dec.fit.refined
                    tip = [f"{f.name} fitted ({', '.join(lab for lab, _, _ in f.lines)}): net {f.net:,.0f} ± "
                           f"{f.sigma:,.0f} counts in {live:g} s",
                           f"reduced chi-square {dec.fit.chi2_reduced:.3g}; energy offset {r_.get('offset_ev', 0):+.1f} eV,"
                           f" gain {100 * r_.get('gain_rel', 0):+.2f} %, width² {r_.get('fwhm2_add_ev2', 0):+.0f} eV²"]
                    if neg:
                        tip.append("check: negative net counts: the fit does not describe the spectrum here (an overlap "
                                   "or an unmarked element?)")
                    if unknown:
                        tip.append("check: net counts undetermined (references not separable)")
                    elif f.net > 0:
                        rel = f.sigma / f.net
                        k = time_factor(rel, PRECISION_TARGET)
                        tip.append(f"counting uncertainty {100 * rel:.2g} % of the net"
                                   + (f"; {100 * PRECISION_TARGET:g} % would take {k:.3g} × the live time "
                                      f"({k * live:.0f} s) at this count rate" if k > 1 and live > 0 else ""))
                    if nopeak:
                        tip.append("no peak at the line: not fitted. The ± is the counting uncertainty a net would "
                                   "have had there: a peak under about 3 times it would not show")
                    tip += [f"also fitted: {g.name} net {g.net:,.0f} ± {g.sigma:,.0f} counts (seen in what the fit "
                            f"of {f.name} left; shaded, not used for the composition)"
                            for g in dec.fit.families if g.companion and g.z == z]
                    tip += [f"check: {pr}" for pr in dec.fit.problems]
                    cell.setToolTip("\n".join(tip))
                cell.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                t.setItem(r, c, cell)
        t.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for c in range(1, t.columnCount()):
            t.horizontalHeader().setSectionResizeMode(c, QHeaderView.ResizeMode.ResizeToContents)
        self.tables.setTabText(1, f"Net intensities ({len(zs)})")

    def _fill_differences(self, rows):
        """Last row of the Net intensities table: per element, the pair of spectra whose count rates differ most,
        in units of the counting uncertainty of their difference (`core.stats.largest_difference`)."""
        t = self.net
        r = len(rows)
        head = QTableWidgetItem("Largest difference")
        head.setForeground(QColor(theme.tokens().muted))
        head.setToolTip("Per element: the two shown spectra whose net count rates differ most, in units of the "
                        "counting uncertainty of their difference. Around 1: no difference beyond counting "
                        "statistics. Count rates compare only at one beam energy and beam current.\n"
                        "Left out: unticked spectra, lines with no peak, a sum made from the spectra of this list, "
                        "and a whole map or line scan against one of its own regions (the region's counts are in "
                        "the whole). Two regions of one map are compared as separate measurements: if they share "
                        "pixels, their difference reads smaller than it is")
        t.setItem(r, 0, head)
        for c in range(1, t.columnCount()):
            vals, sigs = [], []
            for e, cells in rows:
                _, f, dec, _ = cells[c - 1]
                live = e.spectrum.live_time_s
                ok = e.visible and f is not None and live > 0 and np.isfinite(f.sigma) and f.sigma > 0 \
                    and (f.z, f.family) not in dec.fit.no_peak \
                    and not str(e.spectrum.header.get("derived", "")).startswith(ADDED_NOTE)
                vals.append(f.net / live if ok else np.nan)
                sigs.append(f.sigma / live if ok else np.nan)
            best = largest_difference(vals, sigs, skip=lambda i, j: shares_counts(rows[i][0].spectrum.source,
                                                                                  rows[j][0].spectrum.source))
            if best is None:
                cell = QTableWidgetItem("—")
                cell.setToolTip("No two independent shown spectra with a fitted net for this element")
            else:
                d, i, j = best
                cell = QTableWidgetItem(f"{d:.1f} σ")
                cell.setToolTip(f"{rows[i][0].label}: {vals[i]:.4g} ± {sigs[i]:.2g} cps\n"
                                f"{rows[j][0].label}: {vals[j]:.4g} ± {sigs[j]:.2g} cps\n"
                                f"difference {abs(vals[i] - vals[j]):.3g} cps = {d:.1f} × its counting uncertainty")
            cell.setForeground(QColor(theme.tokens().muted))
            cell.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            t.setItem(r, c, cell)

    # ------------------------------------------------------------------ mouse
    def _hover(self, e: float):
        if not np.isfinite(e) or not self.entries:
            self.readout.emit("")
            return
        parts = [f"E {e:.3f} keV"]
        for en in self.visible()[:4]:
            sp = en.spectrum
            i = int(round((e * 1000 - sp.offset_ev) / sp.ev_per_channel))
            if 0 <= i < sp.n_channels:
                parts.append(f"{en.label[-28:]}: {int(sp.counts[i])}")
        sp = self.entries[0].spectrum
        tol = fwhm_ev(sp, max(e, 0.1)) / 2000
        near = xlines.nearest_lines(e, sp.hv_kv, tol, limit=3)
        parts.append(("near " + ", ".join(f"{ln.name} {1000 * d:+.0f} eV" for ln, d in near)) if near
                     else "no line within FWHM/2")
        parts += self.plot.areas_at(e)[:2]
        self.readout.emit("   |   ".join(parts))

    def _clicked(self, e: float):
        if self.entries:
            self.peak_clicked.emit(e)

    def _window_selected(self, lo: float, hi: float):
        self.plot.set_window(lo, hi)
        self.touched.emit()
        parts = []
        for en in self.visible()[:6]:
            sp = en.spectrum
            m = channel_mask(sp, lo, hi)
            parts.append(f"{en.label[-24:]}: {int(sp.counts[m].sum()):,} counts")
        self.message.emit(f"window {lo:.3f}–{hi:.3f} keV: " + "; ".join(parts))
        if self.norm == "window":
            self.redraw(keep_view=True)

    def _entry_of(self, key: str) -> int:
        return next((r for r, en in enumerate(self.entries) if str(id(en)) == key), -1)

    def rename_entry(self, r: int, name: str | None):
        if 0 <= r < len(self.entries):
            e = self.entries[r]
            e.label = (name or "").strip() or e.spectrum.label
            keep_look(e.spectrum, e.label, e.color)
            self._fill_series()
            self._fill_net()
            self.redraw(keep_view=True)
            self.touched.emit()

    def _ask_rename(self, r: int):
        from PySide6.QtWidgets import QInputDialog
        name, ok = QInputDialog.getText(self, "Rename spectrum", "Name (on screen, in the legend and in exports):",
                                        text=self.entries[r].label)
        if ok:
            self.rename_entry(r, name)

    def _context_menu(self, gpos, e: float):
        self.context_menu(gpos, e).exec(gpos)

    def context_menu(self, gpos, e: float) -> QMenu:
        """The context menu of the plot, for a right-click at the screen position `gpos`, energy e (keV)."""
        from ..plotkit import add_curve_actions
        menu = QMenu(self)
        menu.setToolTipsVisible(True)
        add_curve_actions(menu, self.plot, gpos, self,
                          rename=lambda key, name: self.rename_entry(self._entry_of(key), name),
                          recolor=lambda key, col: self._set_color(self._entry_of(key), col))
        menu.addAction("Identify peak here", lambda: self.peak_clicked.emit(e))
        from ..plotkit import add_label_menu
        shown = self.visible()
        add_label_menu(menu, self.ws.elements, shown[0].spectrum if shown else None, e)
        menu.addSeparator()
        menu.addAction("View all", self.plot.view_all)
        show = menu.addMenu("Display")  # as in the spectrum menus of the map and line views
        show.setToolTipsVisible(True)
        from ..plotkit import add_areas_toggle, add_legend_toggle
        add_legend_toggle(show, self.plot)
        add_areas_toggle(show, self.plot)
        st = show.addMenu("Stack spectra")
        for v, text in ((0.0, "Overlaid"), (0.1, "Offset 10 %"), (0.25, "Offset 25 %"), (0.5, "Offset 50 %")):
            a = st.addAction(text, self._offset_setter(v))
            a.setCheckable(True)
            a.setChecked(self.offset == v)
        from ..plotkit import add_background_menu
        add_background_menu(menu, self.plot, e)
        menu.addSeparator()
        win = self.plot.window()
        if win is not None:
            wm = menu.addMenu(f"Window {win[0]:.3f}–{win[1]:.3f} keV")
            wm.addAction("Zoom to the window", lambda: self.plot.set_x_range(*win))
            wm.addAction("Normalize to the window", lambda: self.set_norm("window"))
            wm.addAction("Remove the window", self._remove_window)
        else:
            a = menu.addAction("Energy window: Shift + drag")
            a.setEnabled(False)
        a = menu.addAction("Add up the spectra shown", self.add_sum)
        a.setEnabled(len(self.visible()) >= 2)
        a.setToolTip("One more spectrum: the counts and live times of the spectra shown, added (same energy axis "
                     "and beam energy only)")
        menu.addSeparator()
        menu.addAction("Export figure…", self._export)
        menu.addAction("Export data (CSV + MSA)…", self.export_data_dialog)
        menu.addAction("Copy view as image", lambda: self.ws.copy_image(self.plot.grab_image()))
        return menu

    def _offset_setter(self, v):
        def slot(*_):
            self.offset = v
            self.redraw(keep_view=True)
        return slot

    def _remove_window(self):
        self.plot.set_window(None)
        if self.norm == "window":
            self.set_norm("none")

    # ------------------------------------------------------------------ contract
    def key(self) -> str:
        return self._key

    def title(self) -> str:
        if self._title:
            return self._title
        if len(self.entries) == 1:
            return self.entries[0].label.split(" / ", 1)[-1]
        return f"{len(self.entries)} spectra"

    def tooltip(self) -> str:
        return "\n".join(e.label for e in self.entries) or self.title()

    def beam_kev(self):
        return max((e.spectrum.hv_kv for e in self.entries), default=None)

    def edax_zs(self):
        return sorted({z for e in self.entries for z in e.spectrum.z_identified})

    def fwhm_at(self):
        if not self.entries:
            return None
        sp = self.entries[0].spectrum
        return lambda ekev: fwhm_ev(sp, ekev)

    auto_id_independent = True  # a list of spectra: each is searched on its own (core.autoid.identify_many)

    def auto_id_signature(self):
        return tuple((e.spectrum.source, e.spectrum.label) for e in self.visible())

    def beam_kevs(self):
        return sorted({float(e.spectrum.hv_kv) for e in self.visible() if e.spectrum.hv_kv and e.spectrum.hv_kv > 0})

    def auto_id_source(self):
        spectra = [e.spectrum for e in self.visible()]  # the spectra shown, in the order of the list
        return (lambda progress, cancelled: spectra) if spectra else None

    def details_nodes(self):
        """The analyses whose spectra are shown (stored spectra only; derived ones have no analysis of their own)."""
        shown = [e.spectrum for e in self.entries]
        out = []
        for p in self.ws.projects:
            for _, _, a in p.iter_analyses():
                if "spectrum" in a.__dict__ and any(a.spectrum is sp for sp in shown):  # cached: no file read
                    out.append(a)
        return out

    def spectra_held(self):
        return [e.spectrum for e in self.entries]

    def names_changed(self, old_labels):
        for e in self.entries:  # a name the user gave the spectrum itself stays; the default one follows
            if e.label == old_labels.get(id(e.spectrum)):
                e.label = e.spectrum.label
        self._fill_series()
        self.redraw(keep_view=True)
        self.title_changed.emit()

    def restyle(self):
        self.plot.restyle()
        self._fill_series()
        self.redraw(keep_view=True)

    def _export(self):
        self.ws.export_figure(self)

    def figure_request(self) -> FigureRequest | None:
        vis = self.visible()
        if not vis:
            return None
        stem = "spectra" if len(vis) > 1 else vis[0].label.replace(" / ", "__").replace(", ", "__")
        return spectrum_request(
            self.ws, self.project, [e.spectrum for e in vis], [e.label for e in vis],
            [e.color or theme.series_color(e.slot, "light") for e in vis], [e.dash() for e in vis], norm=self.norm,
            window=self.plot.window(), log_y=self.plot.log_y, x_range=self.plot.x_range(), offset=self.offset,
            what=f"Spectra ({len(vis)})", stem=stem, data_export=self.export_data,
            background=self.plot.background_state(), show_background=self.plot.show_background)

    def export_data(self, folder: Path) -> list[Path]:
        from ...export.paths import safe_name
        from ...export.spectrum import write_msa, write_spectrum_csv
        from ...export.tables import write_fit_csv
        folder.mkdir(parents=True, exist_ok=True)
        files = []
        for e in self.entries:
            stem = safe_name(e.label.replace(" / ", "__").replace(", ", "__"))
            proc = [e.spectrum.header["derived"]] if "derived" in e.spectrum.header else None
            files.append(write_spectrum_csv(e.spectrum, folder / f"{stem}.csv", processing=proc))
            files.append(write_msa(e.spectrum, folder / f"{stem}.msa"))
        rows = [(e.label, e.spectrum, f, dec) for e, cells in self.net_rows(compute=True)
                for _, f, dec, _ in cells if f is not None]
        if rows:
            files.append(write_fit_csv(rows, folder / "net_intensities.csv"))
        return files

    def export_data_dialog(self):
        folder = self.ws.ask_dir(self.project)
        if folder is None:
            return
        files = self.ws.guarded_write(lambda: self.export_data(folder), folder)
        if files:
            self.message.emit(f"wrote {len(files)} files → {folder}")
