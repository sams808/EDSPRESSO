"""Line-scan view: the field image with the line, the element profiles (stacked or overlaid, counts or counts per
second, each scaled to its maximum, optional ratio of two profiles with Poisson errors) and the spectrum of any point.

Profiles follow the marked elements: the windows APEX stored (ROIs) for marked elements, and for each marked element
without one, its main line ± 1 FWHM summed from the stored point spectra (LSD). Unmarking an element removes its
profile; "EDAX set" marks every element with a stored profile. Gross counts (background included), as APEX's are.

Export: the toolbar's Export gives the layout figure (image with the line, profiles, optionally the spectrum); the
right-click menu of each part exports that part (the spectrum menu exports the spectrum).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QKeySequence, QShortcut
from PySide6.QtWidgets import (QHBoxLayout, QLabel, QMenu, QSizePolicy, QSplitter, QTabWidget, QToolButton, QVBoxLayout,
                               QWidget)

from ...core import lines as xlines
from ...core import profilefit
from ...core.mapline import line_point_spectrum
from ...core.maptools import channels_of
from ...core.spectrum import default_roi, fwhm_ev
from ...io.elements import atomic_number
from ...plot.mapline import line_point_um
from .. import theme
from ..imagekit import TileCanvas, TileSpec, auto_levels, colormap
from ..plotkit import Curve, SpectrumPlot, edges_of, element_markers
from ..profiles import ProfileLine, ProfileOverlay, ProfilePanel, ResidualPlot, ResultRow, ResultWindow
from .base import DocumentView, ExportOption, FigureRequest

PARTS = ("Image with the line", "Profiles", "Spectrum (picked point or line sum)")

# ---------------------------------------------------------------------------------------------- result windows
STEP_HEADERS = [("Quantity", "What the row gives"),
                ("Value", "The fitted value"),
                ("± (1 σ)", "One standard deviation from the counting statistics of the points (nothing else)"),
                ("Unit", "Unit of the value"),
                ("Note", "What to look at, if anything")]
STEP_NOTES = ("Model: a level before x0 and a level after it, joined by a normal cumulative curve (erfc). The "
              "10–90 % width is the distance over which the profile goes from 10 % to 90 % of the step. Fitted over "
              "the distance range in view, each point weighted by its counting statistics; the ± are 1 sigma from "
              "counting statistics only. The width is that of the measured profile: the true interface widened by "
              "the size of the volume the X-rays come from (of the order of the analysed depth, Composition tab). "
              "Gross counts: the continuum under the peak is in both levels.")
STATS_HEADERS = [("Profile", "The profile, as named in the panel"),
                 ("Points", "Points of the profile in the distance range in view"),
                 ("Mean", "Mean of the points"),
                 ("± (standard error)", "Standard error of the mean: SD / √n"),
                 ("SD", "Standard deviation of the points (n − 1)"),
                 ("Counting σ", "What counting statistics alone would give: root mean square of the points' "
                                "counting sigma"),
                 ("SD ÷ counting σ", "1 = flat within counting statistics; above 1 = the profile changes over this "
                                     "stretch"),
                 ("Result", f"flat when the chance of such a scatter from counting statistics alone is "
                            f"{profilefit.P_CHECK:g} or more; varies otherwise")]
STATS_NOTES = ("Statistics of the points in the distance range in view. SD ÷ counting σ compares the scatter of the "
               "points with what counting statistics alone would give: 1 = flat within counting statistics. Gross "
               "counts: the continuum under the peak is included. A ratio profile: every point with counts in the "
               "denominator, its counting σ from the ratio of the summed counts of the stretch; where the "
               "denominator holds few counts the mean of the point ratios reads high.")


def step_rows(fit: profilefit.StepFit, unit: str) -> list[ResultRow]:
    """The rows of a step fit's window: what the status has, and nothing else."""
    rows = [ResultRow(["Points fitted", str(fit.n_points), "", "",
                       f"{fit.x_range_um[0]:.4g}–{fit.x_range_um[1]:.4g} µm"
                       + (f", one every {fit.spacing_um:.3g} µm" if np.isfinite(fit.spacing_um) else "")
                       + (f"; {fit.n_dropped} left out (no value)" if fit.n_dropped else "")])]
    if fit.significance is not None and not fit.drawn:
        rows.append(ResultRow(["Height of the best step", f"{fit.significance:.1f}", "", "σ",
                               f"{fit.threshold:.1f} σ needed for a step"]))
    if not fit.drawn:
        return rows
    if fit.status == profilefit.FITTED:
        rows.append(ResultRow(["Position x0", *profilefit.with_sigma(fit.x0_um, fit.x0_sigma_um), "µm", ""]))
        rows.append(ResultRow(["10–90 % width", *profilefit.with_sigma(fit.width_um, fit.width_sigma_um), "µm", ""]))
    else:  # not resolved: an interval and a bound in place of the two values
        rows.append(ResultRow(["Position x0", f"{fit.x0_bounds_um[0]:.4g} – {fit.x0_bounds_um[1]:.4g}", "", "µm",
                               "1 σ interval"]))
        rows.append(ResultRow(["10–90 % width", f"< {fit.width_bound_um:.2g}", "", "µm",
                               f"! {fit.checks[0]}; {100 * profilefit.BOUND_LEVEL:.0f} % upper bound"], "check"))
    lo_first = fit.left <= fit.right
    lo = (fit.left, fit.left_sigma) if lo_first else (fit.right, fit.right_sigma)
    hi = (fit.right, fit.right_sigma) if lo_first else (fit.left, fit.left_sigma)
    rows.append(ResultRow(["Low level", *profilefit.with_sigma(*lo), unit,
                           "before the step" if lo_first else "after the step"]))
    rows.append(ResultRow(["High level", *profilefit.with_sigma(*hi), unit,
                           "after the step" if lo_first else "before the step"]))
    rows.append(ResultRow(["Step height", *profilefit.with_sigma(abs(fit.height), fit.height_sigma), unit,
                           "rising" if lo_first else "falling"]))
    misfit = [c for c in fit.checks if "does not describe" in c]
    rows.append(ResultRow([f"Reduced chi-square ({fit.dof} degrees of freedom)", f"{fit.chi2_reduced:.2f}", "", "",
                           ("! not one clean step: the ± hold counting statistics only"
                            + ("; do not rely on the bound of the width" if fit.status == profilefit.NOT_RESOLVED
                               else "")) if misfit
                           else "1 = the step describes the points within their sigma"],
                          "check" if misfit else "", tip=misfit[0] if misfit else ""))
    for c in fit.checks:  # any other check of the fit, in its own row
        if not c.startswith("not resolved") and c not in misfit:
            rows.append(ResultRow(["Check", "", "", "", f"! {c}"], "check"))
    return rows


@dataclass
class Profile:
    key: str
    label: str
    counts: np.ndarray  # gross counts per point
    z: int | None
    note: str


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
        self.point: int | None = None
        self.ratio: tuple[str, str] | None = None
        self.d = np.asarray(self.ln.distance_um, dtype=np.float64)
        self.spec_point = analysis.spectrum
        self._hidden_stored: list[str] = []
        self.step: dict | None = None  # the step fit shown: label, fit (StepFit), k (unit scale it was fitted in)
        self._result_windows: list[ResultWindow] = []  # step fits and statistics shown (snapshots; closed = deleted)
        from ..plotkit import region_display
        self.spec_norm, self.spec_offset = region_display()  # how the point and the line sum are drawn together
        self._spec_scales: dict[str, tuple[float, float]] = {}  # curve key -> (scale, offset) of what is drawn
        # opening the view marks the elements of its stored profiles (added to the marked set, nothing unmarked);
        # unmarking one afterwards hides its profile here and in every other view
        new = [z for z in self.stored_zs() if z not in self.ws.elements.zs]
        if new:
            self.ws.elements.set(list(self.ws.elements.zs) + new)

        self.unit_group = self.tb_choice([("counts", "Counts", "Counts per point (gross, as stored)"),
                                          ("cps", "Counts / s", "Counts divided by the dwell time per point")],
                                         "counts", self._set_unit)
        self.toolbar.addSeparator()
        self.layout_group = self.tb_choice([("stacked", "Stacked", "One row per element, shared distance axis"),
                                            ("overlaid", "Overlaid", "All profiles on one axis, legend at the right")],
                                           "stacked", self._set_layout)
        self.per_max_action = self.tb_action("÷ max", "Each profile divided by its own maximum, so profiles of very "
                                             "different intensity compare on one axis (display only)",
                                             self._set_per_max, checkable=True)
        self.toolbar.addSeparator()
        self.ratio_menu = QMenu(self)
        self.ratio_menu.aboutToShow.connect(self._fill_ratio_menu)
        self.tb_menu_button("Ratio ▾", "Ratio of two profiles point by point (Poisson 1 sigma band)", self.ratio_menu)
        self.tb_spacer()
        self.tb_action("Export…", "Figure: the image with the line, the profiles, and the spectrum if you want it; "
                       "live preview (Ctrl+E)", self._export)

        # left: field image with the line
        self.canvas = TileCanvas()
        self.canvas.hovered.connect(self._image_hover)
        self.canvas.context_requested.connect(lambda k, g, x, y: self._image_menu(g))
        # right: profiles over the point spectrum
        self.profiles_panel = ProfilePanel(empty_text="No profile: mark elements (Elements panel, or EDAX set)")
        self.profiles_panel.hovered.connect(self._prof_moved)
        self.profiles_panel.clicked.connect(self.set_point)
        self.profiles_panel.context_requested.connect(self._profiles_menu)
        self.spec = SpectrumPlot()
        self.spec.named_beside = True  # `sel_label` above the plot names a single spectrum
        self.spec.hovered.connect(self._spec_hover)
        self.spec.clicked.connect(self.peak_clicked.emit)
        self.spec.context_requested.connect(self._spec_menu)
        self.spec.set_points_key(self.ln.source)
        self.spec.background_changed.connect(self._on_background_changed)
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
        from ..composition_panel import CompositionPanel
        self.composition = CompositionPanel(workspace, f"line:{analysis.h5path}")
        self.bottom = QTabWidget()
        self.bottom.addTab(spec_box, "Spectrum")
        self.bottom.addTab(self.composition, "Composition")
        self.bottom.setTabToolTip(1, "Composition of the spectrum shown: the line sum, or the point clicked on a "
                                     "profile (a single point holds few counts: see its ±)")
        right = QSplitter(Qt.Orientation.Vertical)
        right.addWidget(self.profiles_panel)
        right.addWidget(self.bottom)
        self.right_split = right
        self._composition_fitted = 0  # rows of the Composition table the lower pane was last grown for
        self.composition.filled.connect(self._fit_composition_pane)
        self.bottom.currentChanged.connect(self._fit_composition_pane)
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

    # ------------------------------------------------------------------ compatibility (tests, snapshots)
    @property
    def stacked(self) -> bool:
        return self.profiles_panel.stacked

    @property
    def prof(self):
        return self.profiles_panel.gw

    @property
    def prof_scroll(self):
        return self.profiles_panel.scroll

    @property
    def prof_scrolling(self) -> bool:
        return self.profiles_panel.scrolling

    @property
    def _plots(self):
        return self.profiles_panel.plots

    # ------------------------------------------------------------------ data
    def stored_zs(self) -> list[int]:
        return [z for z in (_z_of(p.label) for p in self.ln.profiles) if z]

    def _build_profiles(self) -> list[Profile]:
        """Profiles of the marked elements (stored window if APEX kept one, else summed from the point spectra),
        plus stored profiles that name no element. Stored profiles of unmarked elements are left out (listed in the
        note)."""
        ln, an = self.ln, self.an
        marked = self.ws.elements.zs
        out, have = [], set()
        self._hidden_stored = []
        for p in ln.profiles:
            z = _z_of(p.label)
            if z and z not in marked:
                self._hidden_stored.append(p.label)
                continue
            out.append(Profile(f"stored:{p.label}", p.label, np.asarray(p.counts, dtype=np.float64), z,
                               f"stored by APEX: channels {p.start_channel}–{p.end_channel} "
                               f"({p.start_kev:.3f}–{p.end_kev:.3f} keV), gross counts per point"))
            if z:
                have.add(z)
        beam = self.beam_kev()
        for z in marked:
            if z in have or not beam:
                continue
            line = xlines.main_line(z, beam)
            if line is None:
                continue
            roi = default_roi(an.spectrum, line, avoid_z=marked)
            ch = channels_of(ln.energy_kev, roi.lo_kev, roi.hi_kev, ln.n_channels)
            if ch is None:
                continue
            out.append(Profile(f"win:{line.name}", line.name, ln.window_profile(*ch).astype(np.float64), z,
                               f"{line.name} ± 1 FWHM: channels {ch[0]}–{ch[1]} summed from the point spectra (LSD), "
                               f"gross counts per point"))
        # marking order: the profiles follow the order of the Elements panel
        order = {z: i for i, z in enumerate(marked)}
        out.sort(key=lambda p: order.get(p.z, len(order)))
        return out

    def _profile(self, key) -> Profile | None:
        return next((p for p in self.profiles if p.key == key), None)

    def _colour(self, p: Profile, scheme: str | None = None) -> str:
        els = self.ws.elements
        if p.z and p.z in els:
            return els.color(p.z, scheme)
        pal = theme.element_palette(scheme)
        unmarked = [q.key for q in self.profiles if not (q.z and q.z in els)]
        return pal[(len(els.zs) + unmarked.index(p.key)) % len(pal)]

    def series(self, scheme: str | None = None):
        """[(label, y, sigma or None, colour, note)] as shown (counts or counts per second; before ÷ max)."""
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

    def y_label(self) -> str:
        return "Counts / s" if self.per_second else "Counts per point"

    # ------------------------------------------------------------------ drawing
    def _draw_image(self):
        ln = self.ln
        img = self.fld.image if (self.fld is not None and self.fld.image is not None) else None
        if img is not None:
            rows, cols = img.data.shape[:2]
            w, h = cols * img.pixel_um_x, rows * img.pixel_um_y
            self._img_levels = auto_levels(img.data, (0.1, 99.9))
            spec = TileSpec("image", f"{self.fld.name}  ({img.detector})", w, h, values=img.data,
                            cmap=colormap("gray"), levels=self._img_levels)
        else:
            w, h = ln.field_width_um, ln.field_height_um
            self._img_levels = (0, 1)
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
        lines = [ProfileLine(label, y, sig, col, note) for label, y, sig, col, note in self.series()]
        if self.step is not None and self.step["label"] not in [p.label for p in lines]:
            self.step = None  # its profile is gone (element unmarked, ratio changed)
        self.profiles_panel.overlays = self._step_overlays()  # drawn by set_data
        self.profiles_panel.set_data(self.d, lines, self.y_label())
        self._place_point()
        self._write_note()

    def _write_note(self):
        parts = [f"{self.ln.n_points} points over {self.ln.length_um:.4g} µm (step {self.ln.step_um:.4g} µm)",
                 f"dwell {self.ln.dwell_s:g} s per point", f"y: {self.profiles_panel.shown_y_label().lower()}"]
        n_comp = sum(1 for p in self.profiles if p.key.startswith("win:"))
        if n_comp:
            parts.append(f"{n_comp} profile(s) summed from the point spectra for marked elements")
        if self._hidden_stored:
            parts.append(f"{len(self._hidden_stored)} stored profile(s) of unmarked elements hidden "
                         f"({', '.join(self._hidden_stored)}): mark them, or EDAX set")
        text = ". ".join(parts) + ". Gross counts (background included), as stored."
        if self.step is not None:
            text += f" {self.step['words']}."
        self.note.setText(text)

    def _place_point(self):
        self.profiles_panel.set_point(self.point)
        if self.point is None:
            self.canvas.set_cursor(None, None)
        else:
            x, y = line_point_um(self.ln, self.point)
            self.canvas.set_cursor(x, y)

    def _show_spectrum(self, keep_view: bool = False):
        sp = self.spec_point
        whole = self.an.spectrum
        from ..plotkit import REGION_Y_LABEL, display_y
        with_whole = sp is not whole and whole is not None and whole.live_time_s > 0
        k = sp.live_time_s / whole.live_time_s if with_whole else 1.0
        counts_scale = self.spec_norm == "none"
        drawn = display_y(([("whole", whole)] if with_whole else []) + [("sel", sp)], self.spec_norm,
                          self.spec_offset, {"whole": k} if (with_whole and counts_scale) else None)
        self._spec_scales = {key: (s, o) for key, (_, s, o) in drawn.items()}
        curves = []
        if with_whole:
            name = f"line sum × {k:.3g} (live-time scaled)" if counts_scale else "line sum"
            curves.append(Curve("whole", name, edges_of(whole.energy_kev), drawn["whole"][0],
                                theme.tokens().muted, "solid", True, 1.0))
        what = self.spectrum_what()
        off = drawn["sel"][2]
        curves.append(Curve("sel", what + (f" (+{off:.3g})" if off else ""), edges_of(sp.energy_kev), drawn["sel"][0],
                            theme.series_color(0)))
        beam = self.beam_kev() or float(sp.energy_kev[-1])
        self.spec.set_curves(curves, x_max=min(beam, float(sp.energy_kev[-1])), keep_view=keep_view)
        self.spec.set_y_label(REGION_Y_LABEL[self.spec_norm])
        self.composition.set_inputs([(what, sp, self.project)], self.ws.elements.zs)
        self.spec.set_markers(element_markers(self.ws.elements, beam, 0.0, beam, self.spectra_drawn()))
        self._fit_areas(sp)
        self.sel_label.setText(f"Spectrum: {what}  ·  {int(sp.counts.sum()):,} counts  ·  live time "
                               f"{sp.live_time_s:.4g} s")
        self.sum_button.setEnabled(sp is not whole)
        self.sum_button.setToolTip("Back to the stored sum spectrum of the whole line (Esc)" if sp is not whole
                                   else "The line sum is shown: click a point of a profile for its spectrum")

    def _fit_areas(self, sp):
        """Peak areas and continuum of the shown spectrum: fitted on a worker thread, drawn when the fit is back (if
        that spectrum is still the one shown, with the same background choice)."""
        from ..plotkit import background_item, peak_area_items, submit_decompositions
        self.spec.set_areas([])
        self.spec.set_backgrounds([])
        bg = self.spec.background_state()
        self._areas_for = (sp, bg)

        def done(res):
            dec = res.get("sel")
            cur = getattr(self, "_areas_for", None)
            if cur is not None and cur[0] is sp and cur[1] == bg and dec is not None and not isinstance(dec, str):
                col = next((c.color for c in self.spec.curves() if c.key == "sel"), "")
                k, off = self._spec_scales.get("sel", (1.0, 0.0))  # drawn as counts * k + off
                b = background_item("sel", dec, sp, col, k, off)
                self.spec.set_backgrounds([b] if b is not None else [])
                self.spec.set_areas(peak_area_items("sel", dec, self.ws.elements, k, off))

        submit_decompositions(self.ws, f"areas:{id(self)}", {"sel": sp}, self.ws.elements.zs, done, background=bg)

    def shutdown(self):
        self.ws.jobs.cancel(f"fit:areas:{id(self)}")

    def _on_background_changed(self):
        cur = getattr(self, "_areas_for", None)
        if cur is not None:
            self._fit_areas(cur[0])

    def spectrum_what(self) -> str:
        sp = self.spec_point
        return "line sum (stored)" if sp is self.an.spectrum else sp.label.split(", ", 1)[-1]

    def set_point(self, i: int | None):
        self.point = i
        self.spec_point = self.an.spectrum if i is None else line_point_spectrum(self.an, i)
        self._place_point()
        self._show_spectrum(keep_view=True)
        self.touched.emit()

    # ------------------------------------------------------------------ mouse
    def _prof_moved(self, i: int):
        if i < 0:
            self.readout.emit("")
            return
        vals = "  ·  ".join(f"{label} {y[i]:.4g}" for label, y, _, _, _ in self.series())
        self.readout.emit(f"point {i} at {self.d[i]:.3f} µm  |  {vals}  |  click: its spectrum")
        x, y = line_point_um(self.ln, i)
        self.canvas.set_cursor(x, y)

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
                          (", ".join(f"{ln.name} {1000 * d:+.0f} eV" for ln, d in near) or "no line within FWHM/2")
                          + "".join(f"   |   {t}" for t in self.spec.areas_at(e)[:1]))

    def _common(self, menu: QMenu):
        menu.addAction("Line sum spectrum", lambda: self.set_point(None)).setEnabled(self.point is not None)
        menu.addAction("Spectrum → Compare", self.send_to_compare)

    def _image_menu(self, gpos):
        menu = QMenu(self)
        self._common(menu)
        menu.addSeparator()
        menu.addAction("Export figure (image, profiles, spectrum)…", self._export)
        menu.addAction("Export line data (CSV)…", self.export_data_dialog)
        menu.addAction("Copy view as image", lambda: self.ws.copy_image(self.canvas.grab_image()))
        menu.exec(gpos)

    def profiles_menu(self, gpos) -> QMenu:
        """The context menu of the profiles, built for a right-click at the screen position `gpos`."""
        menu = QMenu(self)
        menu.setToolTipsVisible(True)
        self._common(menu)
        menu.addSeparator()
        ser = self.series()
        i = self.profiles_panel.line_at_global(gpos)
        i = i if (i is not None and i < len(ser)) else 0  # no profile under the cursor: the first one shown
        a = menu.addAction(f"Fit a step (interface): {ser[i][0]}…" if ser else "Fit a step (interface)…",
                           lambda: self.fit_step(i))
        a.setToolTip("Fit a step between two levels to the profile under the cursor (the first one when there is "
                     "none), over the distance range in view: position, 10–90 % width, levels, each with its ±")
        a.setEnabled(bool(ser))
        a = menu.addAction("Clear the fit", self.clear_fit)
        a.setToolTip("Remove the fitted curve from the profile and its sentence from the note")
        a.setEnabled(self.step is not None)
        a = menu.addAction("Statistics of this stretch…", self.stretch_statistics)
        a.setToolTip("Mean, standard error and scatter of every profile shown over the distance range in view, "
                     "compared with counting statistics")
        a.setEnabled(bool(ser))
        menu.addSeparator()
        menu.addAction("Export profiles figure…", self._export_profiles)
        menu.addAction("Export figure (image, profiles, spectrum)…", self._export)
        menu.addAction("Export line data (CSV)…", self.export_data_dialog)
        menu.addAction("Copy profiles as image", lambda: self.ws.copy_image(self.profiles_panel.grab_image()))
        return menu

    def _profiles_menu(self, gpos):
        self.profiles_menu(gpos).exec(gpos)

    # ------------------------------------------------------------------ step fit, statistics of a stretch
    def _unit_scale(self) -> float:
        """What the counts are multiplied by to give the profiles as shown (before ÷ max)."""
        return 1.0 / self.ln.dwell_s if self.per_second else 1.0

    def _unit(self) -> str:
        return "counts/s" if self.per_second else "counts"

    def _in_view(self) -> tuple[np.ndarray, float, float]:
        """(which points lie in the distance range in view, its two ends in µm)."""
        lo, hi = self.profiles_panel.x_range()
        if not (np.isfinite(lo) and np.isfinite(hi)):
            return np.ones(self.d.shape, dtype=bool), float("nan"), float("nan")
        return (self.d >= lo) & (self.d <= hi), lo, hi

    def _step_overlays(self) -> list[ProfileOverlay]:
        """The fitted step as a curve over its profile, in the unit shown now."""
        st = self.step
        if st is None or not st["fit"].drawn:
            return []
        fit = st["fit"]
        lo, hi = fit.x_range_um
        x = np.concatenate([np.linspace(lo, hi, 400), fit.x0_um + fit.s_um * np.linspace(-4.0, 4.0, 81)])
        x = np.unique(x[(x >= lo) & (x <= hi)])  # the transition drawn smooth, however narrow
        k = 1.0 if st["k"] is None else self._unit_scale() / st["k"]  # a ratio has no unit to follow
        return [ProfileOverlay(st["label"], x, fit.curve(x) * k, st["words"])]

    def fit_step(self, index: int = 0) -> profilefit.StepFit | None:
        """Fit a step to the profile `index` of `series()` over the distance range in view (`core.profilefit`): the
        curve over the profile when there is one, the numbers in a window and in the note. An element profile is
        fitted as Poisson counts; a ratio profile with its own 1 sigma."""
        ser = self.series()
        if not ser:
            self.message.emit("Step fit: no profile shown (mark elements)")
            return None
        index = index if 0 <= index < len(ser) else 0
        label, y, sig, _, _ = ser[index]
        inside, lo, hi = self._in_view()
        if index < len(self.profiles):
            k, unit = self._unit_scale(), self._unit()
            fit = profilefit.fit_step_counts(self.d[inside], self.profiles[index].counts[inside], k)
        else:  # the ratio: from the counts of its two profiles, weighted by the fitted ratio
            k, unit = None, ""
            a, b = self._profile(self.ratio[0]), self._profile(self.ratio[1])
            fit = profilefit.fit_step_ratio(self.d[inside], a.counts[inside], b.counts[inside])
        if fit.n_points:
            lo, hi = fit.x_range_um
        words = f"Step fit of {label} over {lo:.4g}–{hi:.4g} µm: {fit.words(unit)}"
        self.step = {"label": label, "fit": fit, "k": k, "unit": unit, "words": words}
        self.profiles_panel.set_overlays(self._step_overlays())  # not redraw(): the zoom stays where it is
        self._write_note()
        self.message.emit(words)
        self._show_step(label, fit, unit, words)
        self.touched.emit()
        return fit

    def clear_fit(self):
        self.step = None
        self.profiles_panel.set_overlays([])
        self._write_note()
        self.touched.emit()

    def _show_step(self, label: str, fit: profilefit.StepFit, unit: str, words: str) -> ResultWindow:
        """The window of a step fit: a snapshot (it does not follow the view)."""
        said = fit.notes + [c for c in fit.checks if "does not describe" in c]  # the check in full, under the table
        notes = " ".join([STEP_NOTES] + [f"{n[0].upper()}{n[1:]}." for n in said])
        scan = self.an.label

        def content():
            return f"{scan}. {words}.", step_rows(fit, unit), notes

        extra = ResidualPlot(fit.x_um, fit.residual_sigma) if fit.drawn else None
        win = ResultWindow(self.ws, f"Step fit: {label}, {scan} ({self.project.path.name})", STEP_HEADERS, content,
                           extra)
        win.resize(700, 640 if fit.drawn else 360)
        win.fit_width(lowest=640)
        self._result_windows = self._open_result_windows() + [win]
        self.ws._keep_tool_window(win)
        win.show()
        return win

    def stretch_statistics(self) -> ResultWindow | None:
        """Statistics of every profile shown over the distance range in view (`profilefit.stretch_stats`), in a
        window. The counting sigma of an element profile is the square root of its counts (in the unit shown); a
        ratio profile brings its own."""
        ser = self.series()
        if not ser:
            self.message.emit("Statistics: no profile shown (mark elements)")
            return None
        inside, lo, hi = self._in_view()
        k, unit = self._unit_scale(), self._unit()
        got = []
        for i, (label, y, sig, _, _) in enumerate(ser):
            element = i < len(self.profiles)
            if element:
                sigma = np.sqrt(self.profiles[i].counts) * k
            else:  # the ratio: every point with a denominator (a numerator of 0 is a value), the counting sigma of
                # a flat stretch from the ratio of its summed counts (`profilefit.ratio_sigma`)
                a, b = (self._profile(z).counts.astype(np.float64) for z in self.ratio)
                y = profilefit.point_ratio(a, b)
                has = inside & (b > 0)
                pooled = float(a[has].sum() / b[has].sum()) if has.any() else float("nan")
                sigma = profilefit.ratio_sigma(b, pooled, 1.0 / b[has].sum() if has.any() else 0.0)
            got.append((label, self.profiles[i].z if element else None, unit if element else "",
                        profilefit.stretch_stats(y[inside], sigma[inside])))
        n_in = int(inside.sum())
        if n_in:
            lo, hi = float(self.d[inside][0]), float(self.d[inside][-1])
        els, scan = self.ws.elements, self.an.label
        with_ratio = " (a ratio profile has no unit)" if len(ser) > len(self.profiles) else ""

        def content():
            rows = []
            for label, z, u, s in got:
                color = els.color(z) if (z and z in els) else ""
                left_out = f"; {s.n_dropped} point(s) without a value left out" if s.n_dropped else ""
                if s.n < 2:
                    rows.append(ResultRow([label, str(s.n)] + ["—"] * 5 + [s.words() + left_out], "muted"))
                    continue
                mean, sem = profilefit.with_sigma(s.mean, s.sem)
                varies = s.p_flat is not None and s.p_flat < profilefit.P_CHECK
                rows.append(ResultRow(
                    [label, str(s.n), mean, sem, f"{s.sd:.4g}",
                     "—" if s.counting_sigma is None else f"{s.counting_sigma:.4g}",
                     "—" if s.ratio is None else f"{s.ratio:.2f}", ("! " if varies else "") + s.words() + left_out],
                    "check" if varies else "", color,
                    f"{label}: mean, standard error, SD and counting σ in {u}" if u else ""))
            intro = f"{scan}: {n_in} point(s) from {lo:.4g} to {hi:.4g} µm, in {unit}{with_ratio}."
            return intro, rows, STATS_NOTES

        win = ResultWindow(self.ws, f"Statistics of a stretch: {scan} ({self.project.path.name})", STATS_HEADERS,
                           content)
        win.resize(900, 420)
        win.fit_width()
        self._result_windows = self._open_result_windows() + [win]
        self.ws._keep_tool_window(win)
        win.show()
        self.message.emit(f"Statistics of {len(got)} profile(s) over {lo:.4g}–{hi:.4g} µm")
        return win

    def _open_result_windows(self) -> list[ResultWindow]:
        """The result windows of this view that are still open (a closed one is deleted by Qt)."""
        import shiboken6
        return [w for w in self._result_windows if shiboken6.isValid(w) and w.isVisible()]

    def _spec_menu(self, gpos, e: float):
        self.spec_menu(gpos, e).exec(gpos)

    def spec_menu(self, gpos, e: float) -> QMenu:
        """The context menu of the spectrum, for a right-click at the screen position `gpos`, energy e (keV)."""
        from ..plotkit import add_curve_actions
        menu = QMenu(self)
        add_curve_actions(menu, self.spec, gpos, self)
        menu.addAction("Identify peak here", lambda: self.peak_clicked.emit(e))
        from ..plotkit import add_label_menu
        add_label_menu(menu, self.ws.elements, self.an.spectrum, e)
        menu.addSeparator()
        menu.addAction("View all", self.spec.view_all)
        show = menu.addMenu("Display")  # one submenu: the menu stays within a dozen rows
        show.setToolTipsVisible(True)
        from ..plotkit import add_areas_toggle, add_legend_toggle
        add_legend_toggle(show, self.spec)
        add_areas_toggle(show, self.spec)
        a = show.addAction("Log scale", lambda: self.spec.set_log(not self.spec.log_y))
        a.setCheckable(True)
        a.setChecked(self.spec.log_y)
        from ..plotkit import add_scale_menus
        add_scale_menus(show, self.spec_norm, self.spec_offset, len(self.spec.curves()), self.set_spec_norm,
                        self.set_spec_offset)
        from ..plotkit import add_background_menu
        add_background_menu(menu, self.spec, e)
        menu.addSeparator()
        self._common(menu)
        menu.addSeparator()
        menu.addAction("Export spectrum figure…", self._export_spectrum)
        menu.addAction("Export spectrum (CSV + MSA)…", self._export_spectrum_data)
        menu.addAction("Copy spectrum as image", lambda: self.ws.copy_image(self.spec.grab_image()))
        return menu

    def _fit_composition_pane(self, *_):
        """When the Composition tab shows more rows than the lower pane was last grown for, grow the pane (never
        beyond 45 % of the view) until every row shows. It never shrinks: a size the user sets is kept."""
        rows = self.composition.table.rowCount()
        if rows <= self._composition_fitted or self.bottom.currentWidget() is not self.composition:
            return
        self._composition_fitted = rows
        top, bottom = self.right_split.sizes()
        need = self.composition.wanted_height() + self.bottom.tabBar().sizeHint().height() + 4
        want = min(need, int(0.45 * (top + bottom)))
        if want > bottom:
            self.right_split.setSizes([top + bottom - want, want])

    def set_spec_norm(self, norm: str):
        """How the point spectrum and the line sum are scaled (plotkit.REGION_NORMS); remembered."""
        from ..widgets import settings
        self.spec_norm = norm
        settings().setValue("spectrum/region_norm", norm)
        self._show_spectrum(keep_view=True)
        self.spec.fit_y()

    def set_spec_offset(self, offset: float):
        """Stacking of the point spectrum over the line sum; remembered."""
        from ..widgets import settings
        self.spec_offset = offset
        settings().setValue("spectrum/region_offset", offset)
        self._show_spectrum(keep_view=True)
        self.spec.fit_y()

    def _fill_ratio_menu(self):
        m = self.ratio_menu
        m.clear()
        a = m.addAction("No ratio", self._ratio_setter(None))
        a.setCheckable(True)
        a.setChecked(self.ratio is None)
        if len(self.profiles) < 2:
            m.addAction("Mark two elements for a ratio").setEnabled(False)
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
        for a in self.layout_group.actions():  # the toolbar follows when the layout is set from elsewhere
            a.setChecked(a.data() == key)
        self.profiles_panel.set_stacked(key == "stacked")
        self._place_point()
        self.touched.emit()

    def _set_per_max(self, on):
        self.profiles_panel.set_per_max(on)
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
        """EDAX's identified elements and every element with a stored profile."""
        zs = list(self.an.spectrum.z_identified) if self.an.spectrum else []
        return zs + [z for z in self.stored_zs() if z not in zs]

    def fwhm_at(self):
        sp = self.an.spectrum
        return (lambda e: fwhm_ev(sp, e)) if sp is not None else None

    def auto_id_source(self):
        """The line sum, then the clicked point, then stretches of the line (`autoid.line_spectra`)."""
        an = self.an
        if an.spectrum is None:
            return None
        held = [sp for sp in self.spectra_held() if sp is not an.spectrum]

        def spectra(progress, cancelled):
            from ...core import autoid
            return [an.spectrum, *held, *autoid.line_spectra(an)]

        return spectra

    def details_nodes(self):
        return [self.an]

    def spectra_held(self):
        return [self.spec_point]

    def spectra_drawn(self) -> list:
        """The spectra of the curves of the spectrum panel (`_show_spectrum`): the line sum when it is drawn
        beside the point, and the point. What the markers of the plot are chosen from."""
        sp, whole = self.spec_point, self.an.spectrum
        with_whole = sp is not whole and whole is not None and whole.live_time_s > 0
        return ([whole] if with_whole else []) + [sp]

    def names_changed(self, old_labels):
        if self.fld is not None and self.fld.image is not None:  # the image tile is titled with the field's name
            self.canvas.tiles["image"].spec.title = f"{self.fld.name}  ({self.fld.image.detector})"
            self.canvas.restyle()
        if old_labels:  # the notes of the Composition tab name the spectrum they are about
            self._show_spectrum(keep_view=True)

    def on_elements_changed(self):
        self.profiles = self._build_profiles()
        if self.ratio and not all(self._profile(k) for k in self.ratio):
            self.ratio = None
        self.redraw()
        self._show_spectrum(keep_view=True)

    def on_preview_changed(self):
        beam = self.beam_kev()
        if beam:
            self.spec.set_markers(element_markers(self.ws.elements, beam, 0.0, beam, self.spectra_drawn()))

    def restyle(self):
        self.canvas.restyle()
        self.spec.restyle()
        self._draw_image()
        self.redraw()
        self._show_spectrum(keep_view=True)
        for w in self._open_result_windows():  # their text colours follow the theme
            w.refresh()

    # ------------------------------------------------------------------ export
    def _export(self):
        self.ws.export_figure(self)

    def _export_profiles(self):
        self.ws.export_figure(self, self.figure_request(parts=("Profiles",)))

    def _export_spectrum(self):
        self.ws.export_figure(self, self.spectrum_request())

    def spectrum_request(self) -> FigureRequest:
        from .spectra import spectrum_request
        sp = self.spec_point
        what = self.spectrum_what()
        name = self.spec.shown_name("sel", what)
        return spectrum_request(self.ws, self.project, [sp], [name if name != what else f"{self.an.label}: {what}"],
                                [self.spec.shown_color("sel", theme.series_color(0, "light"))], ["solid"],
                                norm=self.spec_norm,
                                log_y=self.spec.log_y, background=self.spec.background_state(),
                                show_background=self.spec.show_background,
                                x_range=self.spec.x_range(), what=f"Spectrum: {self.an.label}, {what}",
                                stem=f"{self.an.label.replace(' / ', '__')}_{what.replace(' ', '_')}_spectrum")

    def _line_image(self, s, scheme="light"):
        from ...plot.mapline import LineImage
        img = self.fld.image if (self.fld is not None and self.fld.image is not None) else None
        (x0, y0), (x1, y1) = self.ln.start_um, self.ln.end_um
        pt = line_point_um(self.ln, self.point) if (self.point is not None and s.get("point", True)) else None
        if img is None:
            return None
        rows, cols = img.data.shape[:2]
        return LineImage(img.data, cols * img.pixel_um_x, rows * img.pixel_um_y, (x0, y0, x1, y1), "gray",
                         self._img_levels, f"{self.fld.name} ({img.detector})" if s.get("image_title", True) else "",
                         s.get("line_color", "orange"), pt, s.get("image_area", "around the line") == "around the line",
                         bool(s.get("scale_bar", True)), img.source)

    def figure_request(self, parts: tuple[str, ...] | None = None) -> FigureRequest:
        from ...plot.mapline import ProfileSeries, draw_profiles
        from ..profiles import normalized
        has_image = self.fld is not None and self.fld.image is not None
        default_parts = parts or ((PARTS[0], PARTS[1]) if has_image else (PARTS[1],))
        n_series = len(self.series("light"))

        def chosen(s):
            got = s.get("parts", list(default_parts))
            return [p for p in PARTS if p in got] or [PARTS[1]]

        def draw(fig, s):
            got = chosen(s)
            lines = [ProfileLine(label, y, sig, col, note) for label, y, sig, col, note in self.series("light")]
            per_max = s.get("scale", "counts") == "each ÷ its maximum"
            if per_max:
                lines = normalized(lines)
            ser = [ProfileSeries(p.label, p.y, p.color, p.note, p.sigma) for p in lines]
            stacked = s.get("layout", "stacked") == "stacked"
            ylabel = "Fraction of each profile's maximum" if per_max else self.y_label()
            spectrum = None
            if PARTS[2] in got:
                spectrum = self._spectrum_for()
            rec = draw_profiles(fig, self.d, ser if PARTS[1] in got else [], ylabel, stacked, s["style"],
                                s.get("title", ""), self.point if s.get("point", True) else None,
                                image=self._line_image(s) if (PARTS[0] in got and has_image) else None,
                                spectrum=spectrum, legend=s.get("legend", "outside right"))
            rec["line"] = self.an.label
            rec["source"] = self.ln.source
            return rec

        def height_for(w, s):
            got = chosen(s)
            stacked = s.get("layout", "stacked") == "stacked"
            prof = 14.0 + (16.0 * n_series if stacked else 55.0)
            top = max(prof, w * 0.32) if PARTS[0] in got else prof
            return top + (55.0 if PARTS[2] in got else 0.0)

        opts = [ExportOption("parts", "Parts", [(p, p in default_parts) for p in PARTS],
                             "What the figure shows: the image with the line drawn (start = dot), the profiles, the "
                             "spectrum of the picked point (or the line sum)", kind="multi"),
                ExportOption("layout", "Profiles", ["stacked", "overlaid"] if self.stacked else ["overlaid", "stacked"],
                             "One row per profile, or all on one axis", group="Profiles"),
                ExportOption("scale", "Scale", ["each ÷ its maximum", "counts"] if self.profiles_panel.per_max
                             else ["counts", "each ÷ its maximum"],
                             "Counts as shown, or each profile divided by its own maximum (display only, recorded)"),
                ExportOption("legend", "Legend (overlaid)", ["outside right", "below", "best", "none"],
                             "Where the profile names go when they share one axis"),
                ExportOption("point", "Mark the picked point", True, "A dotted line at the point (and a + on the "
                             "image)"),
                ExportOption("image_area", "Image", ["around the line", "whole field"],
                             "The image around the line (as on screen) or the whole field", group="Image"),
                ExportOption("line_color", "Line colour", "orange", "Colour of the line on the image", kind="color"),
                ExportOption("scale_bar", "Scale bar", True, "On the image"),
                ExportOption("image_title", "Image title", True, "The field name above the image")]
        return FigureRequest(
            what=f"Line {self.an.label}", suggested_name=f"{self.an.label.replace(' / ', '__')}_line",
            folder=self.ws.default_dir(self.project), draw=draw, width_mm=175, height_for=height_for,
            options=opts, data_export=self.export_data, kind="line" if parts is None else "line_profiles")

    def _spectrum_for(self):
        """(spectra, SpectrumPlotOptions) of the spectrum part, with the spectrum export defaults."""
        from ...plot.spectrum import SpectrumPlotOptions
        els = self.ws.elements
        sp = self.spec_point
        lo, hi = self.spec.x_range()
        return ([sp], SpectrumPlotOptions(
            yscale="log" if self.spec.log_y else "linear", emin_kev=max(0.0, lo), emax_kev=hi,
            elements=list(els.zs), marker_lines="all" if els.all_lines else "main", show_legend=False,
            peak_labels=els.label_markers(sp.hv_kv),
            peak_areas=self.spec.areas_on,
            labels=[self.spec.shown_name("sel", self.spectrum_what())],
            colors=[self.spec.shown_color("sel", "black")], line_width_pt=0.8,
            element_colors={z: els.color(z, "light") for z in els.zs}, label_text="element"))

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

    def _export_spectrum_data(self):
        sp = self.spec_point
        from ...export.paths import safe_name
        from ...export.spectrum import write_msa, write_spectrum_csv
        base = self.ws.ask_save(self.project, "Spectrum (CSV + EMSA/MSA)", "CSV (*.csv)",
                                f"{safe_name(sp.label.replace(' / ', '__').replace(', ', '__'))}.csv")
        if base is None:
            return
        proc = [sp.header["derived"]] if "derived" in sp.header else None
        files = self.ws.guarded_write(lambda: [write_spectrum_csv(sp, base.with_suffix(".csv"), processing=proc),
                                               write_msa(sp, base.with_suffix(".msa"))], base.parent)
        if files:
            self.message.emit(f"wrote {files[0].name} and {files[1].name} → {base.parent}")
