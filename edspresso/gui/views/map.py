"""Map explorer: every element map side by side, one map large with its colour bar, or an RGB composite; the spectrum
of any pixel, box, lasso, phase or brightest fraction of a layer; a map of any energy band; profiles along a line.

Layers come from the file (APEX element maps, total counts, electron image, phase image) or are recomputed from the
spectrum cube in the background (marked elements without a stored map, energy bands, background-subtracted maps),
all in one pass over the cube. The values are never altered: colour tables and levels are display-only.

Element maps follow the marked elements: unmarking an element removes its map; "EDAX set" marks every element with a
stored map (opening a map adds them to the marked elements).
"""

from __future__ import annotations

import dataclasses
import hashlib
import logging

import numpy as np
from matplotlib.path import Path as MplPath
from PySide6.QtCore import Qt
from PySide6.QtGui import QActionGroup, QColor
from PySide6.QtWidgets import (QAbstractItemView, QCheckBox, QHBoxLayout, QHeaderView, QLabel, QMenu, QSizePolicy, QSplitter,
                               QTableWidget, QTableWidgetItem, QTabWidget, QToolButton, QVBoxLayout, QWidget)

from ..profiles import ProfileLine, ProfilePanel, ResultRow, ResultWindow

from ...core import depth as xdepth
from ...core import homogeneity as xhomog
from ...core import lines as xlines
from ...core import maptools
from ...core.mapline import map_region_spectrum
from ...core.maptools import Layer
from ...core.spectrum import fwhm_ev
from ...io.elements import atomic_number, symbol
from ...io.mapline import UNALLOCATED_ARGB
from ...plot.mapline import phase_rgb
from .. import theme
from ..imagekit import TileCanvas, TileSpec, auto_levels, colormap, minmax_levels, net_levels
from ..plotkit import Curve, SpectrumPlot, edges_of, element_markers
from .base import DocumentView, ExportOption, FigureRequest

log = logging.getLogger("edspresso.gui")

CMAPS = [("element", "Element colour", "Black to the element's colour (the colour it has in every view)"),
         ("viridis", "Viridis", "Perceptually uniform, colour-blind safe"),
         ("inferno", "Inferno", "Perceptually uniform, dark to bright"),
         ("cividis", "Cividis", "Perceptually uniform, readable with colour-vision deficiency"),
         ("gray", "Grey", "Black to white")]
DEPTH_BY = [("blocks", "By blocks of pixels", "The map cut into about 300 blocks of pixels, one composition and one "
                                               "depth per block (about a minute; blocks hold at least 1 000 counts)"),
            ("fine", "By blocks, finer", "About 1 200 blocks: four times the detail, four times the time"),
            ("regions", "By kept region", "One depth per kept region (Keep regions, or Shift while selecting), from "
                                          "the region's summed spectrum; no value outside the regions")]
RGB_SUGGEST_TIP = ("Several red-green-blue images side by side, made from the maps that show structure above their "
                   "own noise and are bright in different places (maps that show the same picture count once). "
                   "Right-click one to show it alone")
# Computed maps that are not shown are kept up to this many (the oldest go first): going from one kind of element
# maps to another and back does not read the cube again, and a session of many changes of marks does not keep
# every map it ever computed. A choice.
CACHE_SPARE = 24
# Element maps the suggested RGB combinations are made from when the maps shown are counts in a window ("": as
# shown). Window maps carry the continuum: on a mount, every one of them shows the outline of the sample.
SUGGEST_FROM = "fit"
ELEMENT_MAPS = [
    ("counts", "Counts in the line window", "As APEX stores them: counts per pixel in a window around the line, "
                                            "continuum and neighbouring lines included"),
    ("net", "Background-subtracted (side windows)",
     "Net counts: window minus a background from line-free side windows, per pixel (the integrate_roi model); "
     "recomputed from the cube. Values can be negative and are not clipped"),
    ("fit", "From the peak fit (overlapping lines separated)",
     "Net counts of each element by the peak fit of the whole-map spectrum applied to every pixel: no continuum, "
     "and lines that overlap are separated. Lines the fit cannot tell apart share one map. Values can be negative"),
]
TOOLS = [("pick", "Pick", "Click a pixel for its spectrum; drag to pan"),
         ("box", "Box", "Drag a rectangle: the summed spectrum of its pixels"),
         ("lasso", "Lasso", "Draw around a region: the summed spectrum of the pixels inside"),
         ("line", "Line", "Draw a line: the profile of the shown maps along it (Profile tab)")]


@dataclasses.dataclass(eq=False)
class KeptRegion:
    """One of several selections kept side by side (Keep regions, or Shift while selecting)."""
    rid: int  # its number: default name R<rid>
    kind: str  # "box" | "poly" (lasso) | "mask" (brightest pixels, phase: no outline)
    geom: object  # box (x0, y0, x1, y1) um; poly (n, 2) um vertices; mask None
    slot: int  # colour slot (theme.series_color); 0 is the temporary selection's
    n_px: int
    spec: object = None  # summed Spectrum, None while summing
    what: str = ""
    name: str = ""  # the user's name
    mask: object = None  # pixels of a "mask" region (the others are found again from geom)

    @property
    def label(self) -> str:
        return self.name or f"R{self.rid}"


def _z_of(sym: str) -> int | None:
    try:
        return atomic_number(sym)
    except ValueError:
        return None


# ---------------------------------------------------------------------------------------------- homogeneity window
HOMOGENEITY_TIP = ("Is the map uniform, or phase-separated / zoned? For each marked element, tests whether its share "
                   "of the counts is the same in every block of pixels, at three block sizes, within counting "
                   "statistics. The result opens in its own window")
HOMOGENEITY_HEADERS = [
    ("Line", "The element's line: the counts in its window (line ± 1 FWHM, as on the map tiles) are what is tested"),
    ("Blocks", "Blocks of pixels the map is cut into (columns × rows); every pixel is in one block"),
    ("Block (µm)", "Edge of a block: the scale this row is about"),
    ("χ²", "Chi-square of the table blocks × [counts in the window, counts in all the other channels]"),
    ("dof", "Degrees of freedom: blocks − 1"),
    ("p", "Chance of a chi-square this large when the blocks differ by counting statistics only"),
    ("Scatter ÷ counting", "sqrt(χ² / dof): the scatter between blocks over the scatter counting statistics alone "
                           "would give. 1 = uniform"),
    ("Spread (%)", "How much the window's share of the counts changes from block to block beyond counting "
                   "statistics (relative, 1 standard deviation). Given when the line varies. '< x': it varies by "
                   "less than this map can put a number on (below 'Sees from')"),
    ("Sees from (%)", f"The spread this map would have shown as 'varies' {10 * xhomog.POWER:.0f} times out of 10: "
                      f"'uniform' means uniform down to this number, not below"),
    ("Result", f"uniform when p ≥ {xhomog.P_UNIFORM:g}, varies otherwise; too few counts when a block expects fewer "
               f"than {xhomog.MIN_EXPECTED:g} counts in the window (the chi-square law does not hold)"),
]


def homogeneity_headers(length_unit: str = "µm") -> list[tuple[str, str]]:
    """HOMOGENEITY_HEADERS with the block edge in the unit of the result (px for a map with no pixel size)."""
    if length_unit == "µm":
        return HOMOGENEITY_HEADERS
    return [(f"Block ({length_unit})", tip + ", in pixels: the file holds no pixel size") if head == "Block (µm)"
            else (head, tip) for head, tip in HOMOGENEITY_HEADERS]


def homogeneity_rows(res: xhomog.Homogeneity, color_of=None) -> list[ResultRow]:
    """One row per element line and block size of a homogeneity result, as the window shows them."""
    rows = []
    for e in res.elements:
        tip = (f"{e.line}: channels {e.channels[0]}–{e.channels[1]} ({e.window_kev[0]:.3f}–{e.window_kev[1]:.3f} keV)"
               + (f"; {e.note}" if e.note else ""))
        color = color_of(e.z) if color_of is not None else ""
        for s in e.scales:
            same = abs(s.edge_x_um - s.edge_y_um) <= 0.02 * max(s.edge_x_um, s.edge_y_um)
            head = [e.line, f"{s.n_bx} × {s.n_by}",
                    f"{s.edge_x_um:.3g}" if same else f"{s.edge_x_um:.3g} × {s.edge_y_um:.3g}"]
            counts = f"; {s.window_counts:,} counts in the window, {s.total_counts:,} in the pixel spectra"
            if s.status != xhomog.TESTED:  # no number: nothing is raised, the reason is said
                rows.append(ResultRow(head + ["—"] * 6 + [s.words()], "muted", tip=tip + counts))
                continue
            varies = not s.uniform
            rows.append(ResultRow(
                head + [f"{s.chi2:.4g}", str(s.dof), f"{s.p_value:.2g}" if s.p_value >= 1e-99 else "< 1e-99",
                        f"{s.index:.2f}", s.spread_words(),
                        f"{100 * s.detectable_rel:.2g}", ("! " if varies else "") + s.words()],
                "check" if varies else "", color, tip + counts))
    return rows


def homogeneity_notes(res: xhomog.Homogeneity) -> str:
    """What the test does and what it cannot see, in the words of the window."""
    text = ("For each marked element, the counts in its line window are compared with all the other counts of the "
            "same block of pixels, block by block (chi-square test of homogeneity). The window's share of the "
            "block's own counts is what is tested, so topography and shadowing, which change every channel together, "
            "are not a variation. "
            "The test cannot see a variation smaller than a block (it averages out inside the block), nor a change "
            "of the whole spectrum together, a gradient of the continuum with it (removed on purpose). "
            "A line window also holds the continuum under the peak and any overlapping line: 'varies' says that the "
            "share of the spectrum in this window changes, not which of them changes. Shares sum to one: an element "
            "that varies moves the others. On a rough surface the absorption of soft X-rays changes with the local "
            "tilt, and light-element lines can vary for that reason.")
    if res.n_tests:
        text += (f" {res.n_tests} tests in this table: on a uniform sample about "
                 f"{res.n_tests * xhomog.P_UNIFORM:.1g} of them would say 'varies' by chance.")
    shared = [f"{e.line} ({e.note})" for e in res.elements if e.note]
    if shared:
        text += " Windows that share channels cannot be told apart here: " + "; ".join(shared) + "."
    return text


class MapView(DocumentView):
    kind = "map"

    def __init__(self, workspace, project, analysis):
        super().__init__(workspace, project)
        self.an = analysis
        self.m = analysis.map_data
        m = self.m
        # False when the file holds neither a pixel size nor a field width: px and py are then 1, lengths are pixels
        self.px_known = bool((np.isfinite(m.pixel_um_x) and m.pixel_um_x > 0) or np.isfinite(m.field_width_um))
        self.px = m.pixel_um_x if np.isfinite(m.pixel_um_x) and m.pixel_um_x > 0 else (
            m.field_width_um / m.n_points if np.isfinite(m.field_width_um) else 1.0)
        self.py = m.pixel_um_y if np.isfinite(m.pixel_um_y) and m.pixel_um_y > 0 else (
            m.field_height_um / m.n_lines if np.isfinite(m.field_height_um) else 1.0)
        self.width_um, self.height_um = m.n_points * self.px, m.n_lines * self.py
        self.mode = "grid"
        self.cmap_name = "element"
        self.contrast = "auto"
        self.net = False
        self.fit = False  # element maps from the peak fit of the whole-map spectrum (`maptools.fit_layers`)
        self._fit_shared: list[list[str]] = []
        self._fit_refused = ""  # why the maps of the peak fit could not be made, when they were asked for
        self.overlay = False
        self.single_key: str | None = None
        self.rgb_keys: list[str | None] = [None, None, None]
        self.rgb_gallery = False  # RGB mode: the suggested combinations side by side, not the one composite
        self._rgb_chosen = False  # the user set a channel or took a suggestion: the composite is theirs
        self._rgb_sug: maptools.RgbSuggestions | None = None
        self._rgb_sug_sig: tuple | None = None
        self.user_levels: dict[str, tuple[float, float]] = {}
        self.hidden: set[str] = set()
        self.bands: list[Layer] = []
        self._cache: dict[str, np.ndarray] = {}
        self.layers: list[Layer] = []
        self._progress = 0.0
        self.depth_of: str | None = None  # the depth layer: a line ("Si K"), "range" (electron range), None = off
        self.depth_by = "blocks"  # one of DEPTH_BY
        self._depth: maptools.DepthMap | None = None
        self._depth_sig = None  # what the depth map (or the one being computed) is computed from
        self._depth_progress = 0.0
        self._depth_error = ""
        self._depth_job = None  # the background job computing the depth map
        from ..widgets import settings
        try:  # the calculated BSE layer: pixels per bin (1, 2, 4), 0 = off; remembered for every map
            self.bse_bin = int(settings().value("map/calculated_bse", 0))
        except (TypeError, ValueError):
            self.bse_bin = 0
        if self.bse_bin not in maptools.BSE_BINS:
            self.bse_bin = 0
        self._bse: maptools.BseMap | None = None
        self._bse_sig = None  # what the calculated BSE (or the one being computed) is computed from
        self._bse_progress = 0.0
        self._bse_error = ""
        self._bse_job = None
        self._sel_mask = None  # pixels of the temporary selection when it is a mask
        from ..plotkit import region_display
        self.spec_norm, self.spec_offset = region_display()  # how the spectra of the Spectrum tab are drawn together
        self._spec_scales: dict[str, tuple[float, float]] = {}  # curve key -> (scale, offset) of what is drawn
        self.sel_spec = analysis.spectrum
        self.sel_what = "whole map (stored sum spectrum)"
        self.profile: tuple | None = None  # (x0, y0, x1, y1) um
        from ..widgets import settings
        self.kept: list[KeptRegion] = []
        self.keep_regions = str(settings().value("map/keep_regions", "false")).lower() == "true"
        self._sel_shape: tuple | None = None  # (kind, geometry, pixels) of the temporary selection
        self.profile_width = 1
        self._hidden_stored: list[str] = []
        self._result_windows: list[ResultWindow] = []  # homogeneity results shown (snapshots; closed = deleted)
        # opening the view marks the elements of its stored maps (added to the marked set, nothing unmarked);
        # unmarking one afterwards hides its map here and in every other view
        new = [z for z in self.stored_zs() if z not in self.ws.elements.zs]
        if new:
            self.ws.elements.set(list(self.ws.elements.zs) + new)

        self._build_toolbar()
        self.canvas = TileCanvas()
        self.canvas.hovered.connect(self._hover)
        self.canvas.clicked.connect(self._clicked)
        self.canvas.box_selected.connect(self._box)
        self.canvas.lasso_drawn.connect(self._lasso)
        self.canvas.line_drawn.connect(self._line)
        self.canvas.context_requested.connect(self._tile_menu)
        self.canvas.levels_changed.connect(self._levels_dragged)
        from ..annotate import Annotations
        self.annotations = Annotations(self, self.canvas, self.m.source)

        # bottom: spectrum of the selection | profile
        self.spec = SpectrumPlot()
        self.spec.named_beside = True  # `sel_label` above the plot names a single spectrum
        self.spec.hovered.connect(self._spec_hover)
        self.spec.clicked.connect(self.peak_clicked.emit)
        self.spec.window_selected.connect(self._band_from_window)
        self.spec.context_requested.connect(self._spec_menu)
        self.spec.set_points_key(self.m.source)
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
        self.keep_box = QCheckBox("Keep regions")
        self.keep_box.setChecked(self.keep_regions)
        self.keep_box.setToolTip("Each new box, lasso or pixel is kept next to the others, in its own colour, to "
                                 "compare their spectra and compositions (or hold Shift while selecting). Regions "
                                 "tab: rename, remove")
        self.keep_box.toggled.connect(self._set_keep)
        head.addWidget(self.keep_box)
        self.view_all_button = QToolButton()
        self.view_all_button.setText("View all")
        self.view_all_button.setToolTip("The whole spectrum again: every energy, counts fitted to the data (also a "
                                        "double-click in the plot)")
        self.view_all_button.clicked.connect(lambda: self.spec.view_all())
        head.addWidget(self.view_all_button)
        self.whole_button = QToolButton()
        self.whole_button.setText("Whole map")
        self.whole_button.setToolTip("Back to the stored sum spectrum of the whole map (Esc)")
        self.whole_button.clicked.connect(self.whole_map)
        head.addWidget(self.whole_button)
        self.compare_button = QToolButton()
        self.compare_button.setText("→ Compare")
        self.compare_button.setToolTip("Add this spectrum to the Compare tab, next to other spectra")
        self.compare_button.clicked.connect(self.send_to_compare)
        head.addWidget(self.compare_button)
        sl.addLayout(head)
        sl.addWidget(self.spec, 1)
        self.profile_panel = ProfilePanel(empty_text="Line tool (toolbar): draw a line on a map for its profile")
        self.profile_panel.stacked = False
        self.profile_panel.hovered.connect(self._profile_hover)
        self.profile_panel.context_requested.connect(self._profile_menu)
        from ..composition_panel import CompositionPanel
        self.composition = CompositionPanel(workspace, f"map:{analysis.h5path}")
        self.composition.inputs_changed.connect(self._depth_refresh)
        self.composition.density_changed.connect(self._depth_show)
        workspace.cancel_button.clicked.connect(self._depth_show)  # Cancel stops the depth map too: say so on its tile
        self.composition.inputs_changed.connect(self._bse_refresh)
        workspace.cancel_button.clicked.connect(self._bse_show)
        self.regions_table = QTableWidget(0, 4)
        self.regions_table.setHorizontalHeaderLabels(["Region", "Pixels", "Counts", "What"])
        self.regions_table.verticalHeader().setVisible(False)
        self.regions_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.regions_table.setEditTriggers(QAbstractItemView.EditTrigger.DoubleClicked
                                           | QAbstractItemView.EditTrigger.EditKeyPressed)
        hh = self.regions_table.horizontalHeader()
        for c in range(3):
            hh.setSectionResizeMode(c, QHeaderView.ResizeMode.ResizeToContents)
        hh.setSectionResizeMode(3, QHeaderView.ResizeMode.Stretch)
        self.regions_table.setToolTip("Kept regions, each in its colour on the maps and in the spectrum: double-click "
                                      "a name to rename it, Delete or right-click to remove")
        self.regions_table.itemChanged.connect(self._region_edited)
        self.regions_table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.regions_table.customContextMenuRequested.connect(self._regions_menu)
        from PySide6.QtGui import QKeySequence, QShortcut
        dele = QShortcut(QKeySequence(QKeySequence.StandardKey.Delete), self.regions_table)
        dele.setContext(Qt.ShortcutContext.WidgetShortcut)
        dele.activated.connect(lambda: self.remove_regions(self._selected_regions()))
        self.bottom = QTabWidget()
        self.bottom.addTab(spec_box, "Spectrum")
        self.bottom.addTab(self.regions_table, "Regions")
        self.bottom.setTabToolTip(1, "Several regions kept side by side (Keep regions in the Spectrum tab, or Shift "
                                     "while selecting): rename, remove, compare")
        self.bottom.addTab(self.profile_panel, "Profile")
        self.bottom.addTab(self.composition, "Composition")
        self.bottom.setTabToolTip(3, "Composition of the selection (wt %, at %, oxide wt %, oxide mol %), calibrated on "
                                     "EDAX's quantifications in this file")
        split = QSplitter(Qt.Orientation.Vertical)
        split.addWidget(self.canvas)
        split.addWidget(self.bottom)
        split.setStretchFactor(0, 3)
        split.setStretchFactor(1, 2)
        split.setSizes([520, 300])
        self.split = split
        self.body.addWidget(split)

        from PySide6.QtGui import QKeySequence, QShortcut
        esc = QShortcut(QKeySequence("Escape"), self)
        esc.setContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
        esc.activated.connect(self.whole_map)

        self._fill_regions()
        self.rebuild()
        self._show_spectrum()
        self._note()

    # ================================================================== toolbar
    def _build_toolbar(self):
        self.mode_group = self.tb_choice([("grid", "Grid", "Every map side by side, zooming together"),
                                          ("single", "Single", "One map large, with its colour bar (drag its ends for "
                                                               "contrast)"),
                                          ("rgb", "RGB", "Three maps as the red, green and blue of one image")],
                                         self.mode, self.set_mode)
        self.layer_menu = QMenu(self)
        self.layer_button = self.tb_menu_button("Layer ▾", "Which map the Single view shows", self.layer_menu)
        self.layer_action = self.toolbar.actions()[-1]
        self.rgb_menu = QMenu(self)
        self.rgb_menu.setToolTipsVisible(True)
        self.rgb_button = self.tb_menu_button("Channels ▾", "Which maps are red, green and blue; combinations worth "
                                              "looking at, suggested from the maps", self.rgb_menu)
        self.rgb_action = self.toolbar.actions()[-1]
        self.toolbar.addSeparator()
        self.display_menu = QMenu(self)
        self.display_menu.setToolTipsVisible(True)
        self.tb_menu_button("Display ▾", "Colour table, contrast, background subtraction, overlay, calculated layers, "
                            "homogeneity test", self.display_menu)
        self.display_menu.aboutToShow.connect(self._fill_display_menu)
        self.toolbar.addSeparator()
        self.tool_group = self.tb_choice(TOOLS, "pick", self._set_tool)
        self.tb_spacer()
        self.tb_action("Export…", "Figure of what is shown, with a live preview (Ctrl+E)", self._export)
        self._mode_controls()

    def _mode_controls(self):
        self.layer_action.setVisible(self.mode == "single")
        self.rgb_action.setVisible(self.mode == "rgb")

    def _fill_display_menu(self):
        menu = self.display_menu
        menu.clear()
        g = QActionGroup(menu)
        for key, text, tip in CMAPS:
            a = menu.addAction(text, self._setter("cmap_name", key))
            a.setCheckable(True)
            a.setChecked(self.cmap_name == key)
            a.setToolTip(tip)
            g.addAction(a)
        menu.addSeparator()
        g2 = QActionGroup(menu)
        for key, text, tip in (("auto", "Contrast: 0.5–99.5 %", "Display levels at the 0.5 and 99.5 percentiles: a "
                                                                 "few hot pixels do not wash out the map"),
                               ("minmax", "Contrast: min–max", "Display levels at the lowest and highest value")):
            a = menu.addAction(text, self._setter("contrast", key))
            a.setCheckable(True)
            a.setChecked(self.contrast == key)
            a.setToolTip(tip)
            g2.addAction(a)
        if self.user_levels:
            menu.addAction("Reset dragged levels", self._reset_levels)
        menu.addSeparator()
        sub = menu.addMenu("Element maps")
        sub.setToolTipsVisible(True)
        g3 = QActionGroup(sub)
        for key, text, tip in ELEMENT_MAPS:
            a = sub.addAction(text, lambda checked=False, k=key: self.set_element_maps(k))
            a.setCheckable(True)
            a.setChecked(self.element_maps() == key)
            a.setToolTip(tip)
            g3.addAction(a)
        a = menu.addAction("Over the electron image", self._setter("overlay", not self.overlay))
        a.setCheckable(True)
        a.setChecked(self.overlay)
        a.setEnabled(self.m.electron_image is not None)
        a.setToolTip("Single view: the map added over the electron image (display only)")
        menu.addSeparator()
        sub = menu.addMenu("Calculated BSE")
        sub.setToolTipsVisible(True)
        sub.setToolTip("An image like a backscattered-electron image, computed from the spectra of the map: the "
                       "backscatter coefficient of the composition at each pixel (heavier = brighter). Composition "
                       "contrast only; method and entries of the Composition tab")
        g5 = QActionGroup(sub)
        tips = {0: "No calculated image", 1: "One value per pixel: full detail, the most noise",
                2: "Net counts summed over 2 × 2 pixels first: half the noise",
                4: "Net counts summed over 4 × 4 pixels first: a quarter of the noise"}
        for key, text in [(0, "Off")] + list(maptools.BSE_BINS.items()):
            a = sub.addAction(text, lambda k=key: self.set_bse(k))
            a.setCheckable(True)
            a.setChecked(self.bse_bin == key)
            a.setToolTip(tips[key])
            g5.addAction(a)
        sub = menu.addMenu("Analysed depth")
        sub.setToolTipsVisible(True)
        sub.setToolTip("A map of the depth the X-rays come from, computed from the composition found at each place "
                       "(method and entries of the Composition tab; micrometres with its Density)")
        g3 = QActionGroup(sub)
        choices = [(None, "Off", "No depth map")]
        choices += [(n, n, f"Depth from the surface holding {100 * xdepth.FRACTION:.0f} % of the {n} X-rays that "
                           f"leave the sample toward the detector") for n in self.depth_lines()]
        choices.append(("range", "Electron range", "How deep the beam electrons go (Kanaya-Okayama range): the "
                                                   "outer limit of everything the spectrum can hold"))
        for key, text, tip in choices:
            a = sub.addAction(text, self._depth_setter("depth_of", key))
            a.setCheckable(True)
            a.setChecked(self.depth_of == key)
            a.setToolTip(tip)
            g3.addAction(a)
        sub.addSeparator()
        g4 = QActionGroup(sub)
        for key, text, tip in DEPTH_BY:
            a = sub.addAction(text, self._depth_setter("depth_by", key))
            a.setCheckable(True)
            a.setChecked(self.depth_by == key)
            a.setToolTip(tip)
            g4.addAction(a)
        menu.addSeparator()
        menu.addAction("Homogeneity…", self.run_homogeneity).setToolTip(HOMOGENEITY_TIP)

    def element_maps(self) -> str:
        """What the element maps hold: a key of ELEMENT_MAPS."""
        return "fit" if self.fit else "net" if self.net else "counts"

    def set_element_maps(self, key: str):
        self.fit, self.net = key == "fit", key == "net"
        self.rebuild()
        self.touched.emit()

    def _setter(self, name, value):
        def slot(*_):
            setattr(self, name, value)
            if name in ("cmap_name", "contrast"):
                self.user_levels.clear()
            self.rebuild()
            self.touched.emit()
        return slot

    def _reset_levels(self):
        self.user_levels.clear()
        self.redraw()

    # ================================================================== analysed depth
    def _depth_setter(self, name, value):
        def slot(*_):
            setattr(self, name, value)
            self.user_levels.pop("depth", None)
            if name == "depth_of" and value and self.mode == "single":
                self.single_key = "depth"
            if self._depth_stopped():  # stopped with Cancel: asking again computes it
                self._depth_sig = None
            self.rebuild()
            self.touched.emit()
        return slot

    def depth_lines(self) -> list[str]:
        """Lines a depth can be shown for: those of the computed depth map, else of the marked elements."""
        if self._depth is not None and self._depth.emitted_ug_cm2:
            return list(self._depth.emitted_ug_cm2)
        from ...core import fitnet
        beam = self.beam_kev()
        fams = [(z, fitnet.default_family(z, beam)) for z in self.composition.used_zs()] if beam else []
        return [f"{symbol(z)} {fam}" for z, fam in fams if fam]

    def region_mask(self, k: KeptRegion) -> np.ndarray:
        """Pixels of a kept region."""
        if k.kind == "poly":
            return self.lasso_mask(np.asarray(k.geom))
        if k.kind == "box":
            x0, y0, x1, y1 = k.geom
            mask = np.zeros((self.m.n_lines, self.m.n_points), dtype=bool)
            mask[int(round(y0 / self.py)):int(round(y1 / self.py)), int(round(x0 / self.px)):int(round(x1 / self.px))] = True
            return mask
        return k.mask if k.mask is not None else np.zeros((self.m.n_lines, self.m.n_points), dtype=bool)

    def _depth_stopped(self) -> bool:
        """The depth map was being computed and the work was stopped (Cancel in the status bar)."""
        return self._depth is None and self._depth_job is not None and self._depth_job.cancelled()

    def _depth_start(self) -> bool:
        """Start the depth map when it is shown and what it is computed from changed; True when it started."""
        job = f"depth:{self.key()}"
        if not self.depth_of:
            if self._depth is None and self._depth_sig is not None:  # being computed for nothing
                self.ws.jobs.cancel(job)
                self._depth_sig = None
            return False
        compose, sig = self.composition.composer(self.project)
        an, m = self.an, self.m
        if self.depth_by == "regions":
            kept = [k for k in self.kept if k.spec is not None]
            sig = (sig, "regions", tuple((k.rid, id(k.spec)) for k in kept))

            def work(progress, cancelled):
                regions = [(k.label, self.region_mask(k), k.spec) for k in kept]
                return maptools.depth_map_regions(an, compose, regions, progress, cancelled)
            title = f"Analysed depth of {len(kept)} region(s)"
        else:
            edge = maptools.block_edge_px(m, float(np.sum(an.spectrum.counts)), maptools.DEPTH_BLOCKS[self.depth_by])
            sig = (sig, "blocks", edge)

            def work(progress, cancelled):
                return maptools.depth_map_blocks(an, compose, edge, progress, cancelled)
            title = f"Analysed depth map ({-(-m.n_lines // edge) * -(-m.n_points // edge)} blocks)"
        if sig == self._depth_sig:
            return False
        self.ws.jobs.cancel(job)
        self._depth, self._depth_sig, self._depth_progress, self._depth_error = None, sig, 0.0, ""

        def done(dm, sig=sig):
            if sig != self._depth_sig:
                return
            self._depth = dm
            self._depth_show()

        def error(text, sig=sig):
            if sig != self._depth_sig:
                return
            self._depth_error = f"no depth map: {text}"
            self._depth_show()
            self.message.emit(f"Could not compute the depth map: {text}")

        self._depth_job = self.ws.jobs.submit(job, title, work, done, error, self._depth_progressed)
        return True

    def _depth_refresh(self, *_):
        """Something the depth map is computed from may have changed (method, entries, regions)."""
        if self._depth_start():
            self._depth_show()

    def _depth_progressed(self, f: float):
        self._depth_progress = f
        if self._depth is None and "depth" in self.canvas.tiles:
            spec = self.canvas.tiles["depth"].spec
            spec.pending_text = self._pending_text("depth")
            self.canvas.update_tile(spec)

    def _pending_text(self, kind: str) -> str:
        if kind == "bse":
            if self._bse_stopped():
                return "stopped: choose it again in Display ▾ > Calculated BSE"
            return self._bse_error or f"computing {100 * self._bse_progress:.0f} %"
        if kind != "depth":
            return f"computing {100 * self._progress:.0f} %"
        if self._depth_stopped():
            return "depth map stopped: choose it again in Display ▾ > Analysed depth"
        return self._depth_error or f"computing the depth {100 * self._depth_progress:.0f} %"

    def _depth_layer(self) -> Layer:
        dm, rho = self._depth, self.composition.density_g_cm3
        if self.depth_of == "range":
            title, what = "Electron range", f"electron range ({xdepth.KO_SOURCE})"
        else:
            title = f"Depth {self.depth_of}"
            what = (f"depth from the surface holding {100 * xdepth.FRACTION:.0f} % of the {self.depth_of} X-rays that "
                    f"leave the sample toward the detector ({xdepth.METHOD})")
        values = None
        if dm is not None:
            mass = dm.range_ug_cm2 if self.depth_of == "range" else dm.emitted_ug_cm2.get(self.depth_of)
            if mass is None:  # a line the composition does not have
                mass = np.full((self.m.n_lines, self.m.n_points), np.nan)
            values = xdepth.depth_um(mass, rho) if rho else mass
        note = what + ("; " + dm.what if dm is not None else "")
        note += (f"; mass depth divided by the density entered, {rho:g} g/cm³" if rho else
                 "; mass depth (µg/cm²): enter a Density in the Composition tab for micrometres")
        return Layer("depth", title, "depth", "µm" if rho else "µg/cm²", note, values=values)

    def _depth_show(self, *_):
        """Put the depth layer (values, unit) as it is now into the shown layers."""
        if not self.depth_of or not any(ly.kind == "depth" for ly in self.layers):
            return
        self.user_levels.pop("depth", None)
        self.layers = [self._depth_layer() if ly.kind == "depth" else ly for ly in self.layers]
        self.redraw(keep_view=True)
        self._note()

    # ================================================================== calculated BSE
    def set_bse(self, bin_px: int):
        """Show the calculated BSE layer with bins of bin_px pixels (1, 2, 4), or hide it (0)."""
        from ..widgets import settings
        self.bse_bin = int(bin_px) if int(bin_px) in maptools.BSE_BINS else 0
        settings().setValue("map/calculated_bse", self.bse_bin)
        self.user_levels.pop("bse", None)
        if self.bse_bin and self.mode == "single":
            self.single_key = "bse"
        if self._bse_stopped():  # stopped with Cancel: asking again computes it
            self._bse_sig = None
        self.rebuild()
        self.touched.emit()

    def _bse_stopped(self) -> bool:
        return self._bse is None and self._bse_job is not None and self._bse_job.cancelled()

    def _bse_start(self) -> bool:
        """Start the calculated BSE when it is shown and what it is computed from changed; True when it started."""
        job = f"bse:{self.key()}"
        if not self.bse_bin:
            if self._bse is None and self._bse_sig is not None:  # being computed for nothing
                self.ws.jobs.cancel(job)
                self._bse_sig = None
            return False
        compose, sig = self.composition.composer(self.project)
        an, avoid, bin_px = self.an, self._avoid(), self.bse_bin
        sig = (sig, bin_px, tuple(avoid))
        if sig == self._bse_sig:
            return False
        self.ws.jobs.cancel(job)
        self._bse, self._bse_sig, self._bse_progress, self._bse_error = None, sig, 0.0, ""

        def work(progress, cancelled):
            comp, why = compose(an.spectrum)  # the composition of the whole map, as the Composition tab gives it
            if comp is None:
                return why or "no composition of the whole map"
            try:
                return maptools.bse_map(an, comp, avoid, bin_px, progress, cancelled)
            except maptools.NoImage as exc:  # a reason to show in the tile; anything else is logged by the jobs
                return str(exc)

        def done(result, sig=sig):
            if sig != self._bse_sig:
                return
            if isinstance(result, str):
                if result.endswith("bin the pixels"):
                    result += " (Display ▾ > Calculated BSE)"
                self._bse_error = f"no calculated BSE: {result}"
                self.message.emit(f"Could not compute the BSE image: {result}")
            else:
                self._bse = result
            self._bse_show()

        def error(text, sig=sig):
            if sig != self._bse_sig:
                return
            self._bse_error = f"no calculated BSE: {text}"
            self._bse_show()
            self.message.emit(f"Could not compute the BSE image: {text}")

        self._bse_job = self.ws.jobs.submit(job, "Calculated BSE image", work, done, error, self._bse_progressed)
        return True

    def _bse_refresh(self, *_):
        """Something the calculated BSE is computed from may have changed (elements, method, entries)."""
        if self._bse_start():
            self._bse_show()

    def _bse_progressed(self, f: float):
        self._bse_progress = f
        if self._bse is None and "bse" in self.canvas.tiles:
            spec = self.canvas.tiles["bse"].spec
            spec.pending_text = self._pending_text("bse")
            self.canvas.update_tile(spec)

    def _bse_layer(self) -> Layer:
        b = self._bse
        note = b.what if b is not None else ("backscatter coefficient of the composition at each pixel, computed "
                                             "from the spectra of the map")
        return Layer("bse", "Calculated BSE", "bse", "backscatter coefficient", note,
                     values=None if b is None else b.eta)

    def _bse_show(self, *_):
        """Put the calculated BSE layer as it is now into the shown layers."""
        if not self.bse_bin or not any(ly.kind == "bse" for ly in self.layers):
            return
        self.user_levels.pop("bse", None)
        self.layers = [self._bse_layer() if ly.kind == "bse" else ly for ly in self.layers]
        self.redraw(keep_view=True)
        self._note()

    # ================================================================== homogeneity
    def run_homogeneity(self):
        """Homogeneity test of the map (`core.homogeneity`) for the elements marked at this moment: one pass over
        the cube on a worker (job homogeneity:<view>), then a window that stays open next to the app."""
        an = self.an
        if an.spectrum is None:
            self.message.emit("Homogeneity: this map stores no sum spectrum (no beam energy for the line windows)")
            return
        stored = {z: e.family for e in self.m.element_maps if (z := _z_of(e.element))}
        wanted = [(z, stored.get(z) or None) for z in self.ws.elements.zs]  # the line of the stored map, if any
        if not wanted:
            self.message.emit("Homogeneity: mark elements first (Elements panel, or EDAX set)")
            return
        avoid, pixel_um, unit = self._avoid(), (self.px, self.py), "µm" if self.px_known else "px"

        def work(progress, cancelled):
            return xhomog.map_homogeneity(an, wanted, avoid, pixel_um, progress, cancelled, unit)

        self.ws.jobs.submit(f"homogeneity:{self.key()}", f"Homogeneity of {an.label}", work, self.show_homogeneity,
                            self._job_error)

    def show_homogeneity(self, res: xhomog.Homogeneity) -> ResultWindow:
        """The window of a homogeneity result: a snapshot (it does not follow later marks)."""
        els = self.ws.elements

        def content():
            size = (f"px of {res.pixel_um[0]:.3g} × {res.pixel_um[1]:.3g} µm" if res.length_unit == "µm" else
                    "px (no pixel size in the file: block sizes are in pixels)")
            intro = (f"{res.label}: {res.n_points} × {res.n_lines} {size}, {res.total_counts:,} counts in the pixel "
                     f"spectra. {res.summary()}")
            return intro, homogeneity_rows(res, lambda z: els.color(z) if z in els else ""), homogeneity_notes(res)

        win = ResultWindow(self.ws, f"Homogeneity: {res.label} ({self.project.path.name})",
                           homogeneity_headers(res.length_unit), content)
        win.resize(1000, 600)
        win.fit_width()
        self._result_windows = self._open_result_windows() + [win]
        self.ws._keep_tool_window(win)
        win.show()
        n = sum(1 for e in res.elements if any(s.uniform is False for s in e.scales))
        self.message.emit(f"Homogeneity of {res.label}: {n} of {len(res.elements)} line(s) vary at one scale or more"
                          if res.elements else f"Homogeneity of {res.label}: no marked element has a line in the "
                                               f"pixel spectra")
        return win

    def _open_result_windows(self) -> list[ResultWindow]:
        """The result windows of this view that are still open (a closed one is deleted by Qt)."""
        import shiboken6
        return [w for w in self._result_windows if shiboken6.isValid(w) and w.isVisible()]

    def set_mode(self, mode: str):
        self.mode = mode
        for a in self.mode_group.actions():
            a.setChecked(a.data() == mode)
        self._mode_controls()
        if mode == "rgb":
            self._rgb_default()
        self.redraw(keep_view=True)
        if self.rgb_gallery:
            self._note()
        self.touched.emit()

    def _set_tool(self, tool: str):
        self.canvas.tool = tool
        self.message.emit({"pick": "Pick: click a pixel for its spectrum, drag to pan",
                           "box": "Box: drag a rectangle on any map", "lasso": "Lasso: draw around a region",
                           "line": "Line: draw a line for a profile (Profile tab)"}[tool])

    # ================================================================== layers
    def beam_kev(self):
        return self.an.spectrum.hv_kv if self.an.spectrum is not None else None

    def _avoid(self) -> list[int]:
        zs = set(self.ws.elements.zs) | set(self.an.spectrum.z_identified)
        zs |= {z for z in (_z_of(e.element) for e in self.m.element_maps) if z}
        return sorted(zs)

    @staticmethod
    def _cache_key(ly: Layer) -> str:
        """Name of a computed map in the cache: the layer key AND what its values are computed from. A layer
        keeps its key while the marked elements change, but not its values: the weights of a map of the peak
        fit come from the fit of every marked family, and the side windows of a net map avoid their lines.
        Under the layer key alone the pixels of the former marks stayed, under the new note, in the view and
        in its exports."""
        if ly.weights is not None:
            return f"{ly.key}@{hashlib.sha1(np.ascontiguousarray(ly.weights).tobytes()).hexdigest()}"
        if ly.windows:
            return f"{ly.key}@{[(int(a), int(b)) for a, b in ly.windows]}"
        return ly.key

    def _build_layers(self) -> list[Layer]:
        m, an = self.m, self.an
        beam = self.beam_kev()
        out: list[Layer] = []
        if m.electron_image is not None:
            out.append(Layer("electron", "Electron image", "electron", "grey level",
                             "MAPIMAGE: the electron image recorded with the map, as stored", values=m.electron_image))
        elems: list[Layer] = []
        stored_z: dict[int, str] = {}
        marked = self.ws.elements.zs
        self._hidden_stored = []
        for e in m.element_maps:
            z = _z_of(e.element)
            if z and z not in marked:
                self._hidden_stored.append(f"{e.element} {e.family}".strip())
                continue
            ly = Layer(f"stored:{e.label}", f"{e.element} {e.family}".strip(), "stored", "counts",
                       f"stored by APEX: counts per pixel in channels {e.start_channel}–{e.end_channel} "
                       f"({e.start_kev:.3f}–{e.end_kev:.3f} keV), background included", z=z,
                       windows=[(e.start_channel, e.end_channel)], values=e.counts)
            if z:
                stored_z[z] = e.family
            elems.append(ly)
        self._skipped = []
        for z in self.ws.elements.zs:
            if z in stored_z:
                continue
            line = xlines.main_line(z, beam) if beam else None
            if line is None:
                self._skipped.append(f"{symbol(z)}: no line excited at {beam:g} kV" if beam else
                                     f"{symbol(z)}: no map (the beam energy is not recorded in this file)")
                continue
            try:
                elems.append(maptools.window_layer(an, line, self._avoid()))
            except ValueError as exc:
                self._skipped.append(str(exc))
        order = {z: i for i, z in enumerate(marked)}  # the order of the Elements panel
        elems.sort(key=lambda ly: order.get(ly.z, len(order)))
        self._fit_shared = []
        self._fit_refused = ""
        fitted = None
        if self.fit and beam:
            try:
                fitted = maptools.fit_layers(an, marked, beam)
            except ValueError as exc:  # said, and the side windows instead
                self._fit_refused = str(exc)
                self._skipped.append(f"maps from the peak fit not possible ({exc}): background-subtracted with side "
                                     f"windows instead")
        elif self.fit:  # no line can be chosen without it: the maps stay the counts of the file, and it is said
            self._fit_refused = "the beam energy is not recorded in this file"
            self._skipped.append(f"maps from the peak fit not possible ({self._fit_refused}): the maps are the "
                                 f"counts stored in the file")
        if fitted is not None:
            elems = fitted.layers
            self._skipped = [s for s in self._skipped if "no line excited" not in s] + fitted.skipped
            self._fit_shared = fitted.shared
        elif self.net or self.fit:
            nets = []
            for ly in elems:
                fam = stored_z.get(ly.z) if ly.kind == "stored" else None
                line = xlines.main_line(ly.z, beam, family=fam or None) if (ly.z and beam) else None
                if line is None:
                    nets.append(ly)
                    continue
                try:
                    nets.append(maptools.net_layer(an, line, self._avoid()))
                except ValueError as exc:
                    self._skipped.append(str(exc))
                    nets.append(ly)
            elems = nets
        out += elems + self.bands
        if m.total_counts is not None:
            out.append(Layer("total", "Total counts", "total", "counts",
                             "CPS dataset: total counts per pixel (all channels), as stored", values=m.total_counts))
        if m.phase_colors is not None and m.phases:
            out.append(Layer("phases", "Phases (APEX)", "phases", "phase",
                             "PHASEOVERLAYDAT: the phase image as stored by APEX (colours not remapped)",
                             values=phase_rgb(m)))
        current = {self._cache_key(ly) for ly in out}
        for ly in out:
            if ly.values is None and self._cache_key(ly) in self._cache:
                ly.values = self._cache[self._cache_key(ly)]
        spare = [k for k in self._cache if k not in current]
        for k in spare[:max(0, len(spare) - CACHE_SPARE)]:
            del self._cache[k]
        if self.depth_of:
            out.append(self._depth_layer())
        if self.bse_bin:  # next to the electron image it is compared with
            out.insert(1 if out and out[0].kind == "electron" else 0, self._bse_layer())
        return out

    def stored_zs(self) -> list[int]:
        return [z for z in (_z_of(e.element) for e in self.m.element_maps) if z]

    def layer(self, key: str | None) -> Layer | None:
        return next((ly for ly in self.layers if ly.key == key), None)

    def element_layers(self) -> list[Layer]:
        return [ly for ly in self.layers if ly.kind in ("stored", "window", "net", "band")]

    def rebuild(self):
        """Layers changed (marks, net, bands): rebuild the list, start any cube pass, redraw."""
        self._depth_start()
        self._bse_start()
        self.layers = self._build_layers()
        keys = [ly.key for ly in self.layers]
        el = [ly.key for ly in self.element_layers()]
        if self.single_key not in keys:
            self.single_key = el[0] if el else (keys[0] if keys else None)
        self.rgb_keys = [k if k in keys else None for k in self.rgb_keys]
        if not any(self.rgb_keys):
            self.rgb_keys = (el + [None, None, None])[:3]
            self._rgb_chosen = False  # the maps of the user's choice are gone: the first suggestion again
        self._fill_layer_menus()
        self._compute_pending()
        self.redraw(keep_view=True)
        self._note()

    def _compute_pending(self):
        pending = [ly for ly in self.layers if ly.values is None and (ly.windows or ly.weights is not None)]
        if not pending:
            return
        m = self.m
        copies = [dataclasses.replace(ly, values=None) for ly in pending]
        names = [self._cache_key(c) for c in copies]

        def work(progress, cancelled):
            maptools.compute_layers(m, copies, progress, cancelled)
            return {name: c.values for name, c in zip(names, copies)}

        self._progress = 0.0
        self.ws.jobs.submit(f"layers:{self.key()}", f"Computing {len(copies)} map(s) from the spectrum cube", work,
                            self._layers_done, self._job_error, self._layers_progress)

    def _layers_progress(self, f: float):
        self._progress = f
        for ly in self.layers:
            if ly.values is None and ly.kind not in ("depth", "bse") and ly.key in self.canvas.tiles:
                spec = self.canvas.tiles[ly.key].spec
                spec.pending_text = f"computing {100 * f:.0f} %"
                self.canvas.update_tile(spec)

    def _layers_done(self, values: dict):
        self._cache.update(values)
        for ly in self.layers:
            if ly.values is None and self._cache_key(ly) in values:
                ly.values = values[self._cache_key(ly)]
        self.redraw(keep_view=True)
        self._note()

    def _job_error(self, text: str):
        self.message.emit(f"Could not compute from the spectrum cube: {text}")

    # ================================================================== drawing
    def _colour(self, ly: Layer, scheme: str | None = None) -> str:
        """Element colour of a layer: the marked colour, else a colour after the marked ones (stable per view)."""
        els = self.ws.elements
        pal = theme.element_palette(scheme)
        if ly.z and ly.z in els:
            return els.color(ly.z, scheme)
        if ly.kind == "band":
            return theme.tokens().action if scheme is None else pal[-1]
        unmarked = [x.key for x in self.element_layers() if not (x.z and x.z in els)]
        i = unmarked.index(ly.key) if ly.key in unmarked else 0
        return pal[(len(els.zs) + i) % len(pal)]

    def _cmap_for(self, ly: Layer, scheme: str | None = None):
        if ly.kind in ("electron", "bse") or (ly.kind == "total" and self.cmap_name == "element"):
            return "gray", None  # the calculated BSE is read against the electron image: grey like it
        if ly.kind == "total":
            return self.cmap_name, None
        if ly.kind == "depth":  # not an element's map: no element colour
            return ("viridis" if self.cmap_name == "element" else self.cmap_name), None
        return self.cmap_name, self._colour(ly, scheme)

    def levels_of(self, ly: Layer) -> tuple[float, float] | None:
        if ly.values is None or ly.values.ndim == 3:
            return None
        if ly.key in self.user_levels:
            return self.user_levels[ly.key]
        if ly.kind == "electron":
            return minmax_levels(ly.values)
        if ly.kind == "net" and self.contrast == "auto":
            return net_levels(ly.values, ly.noise)
        return auto_levels(ly.values) if self.contrast == "auto" else minmax_levels(ly.values)

    def _spec(self, ly: Layer, single: bool = False) -> TileSpec:
        name, col = self._cmap_for(ly)
        title = ly.title
        if single and ly.values is not None and ly.values.ndim == 2:
            title += f"   ({ly.unit})"
        s = TileSpec(ly.key, title, self.width_um, self.height_um, values=ly.values,
                     cmap=None if ly.kind == "phases" else colormap(name, col), levels=self.levels_of(ly),
                     title_color=col if ly.kind in ("stored", "window", "net", "band") else None, tooltip=ly.note,
                     pending_text=self._pending_text(ly.kind))
        if single and self.overlay and self.m.electron_image is not None and ly.kind not in ("electron", "phases"):
            s.underlay = self.m.electron_image
            s.underlay_levels = minmax_levels(self.m.electron_image)
        return s

    def _rgb_spec(self, keys=None, key: str = "rgb", tooltip: str = "") -> TileSpec:
        keys = self.rgb_keys if keys is None else keys
        chans, levels, names = [], [], []
        for k, col in zip(keys, "RGB"):
            ly = self.layer(k)
            chans.append(ly.values if ly is not None else None)
            levels.append(self.levels_of(ly) if ly is not None else None)
            names.append(f"{col}: {ly.title}" if ly is not None else f"{col}: —")
        ready = any(c is not None for c in chans) and all(
            (self.layer(k) is None) or (self.layer(k).values is not None) for k in keys)
        from ...plot.layers import rgb_composite
        rgb = rgb_composite(chans, levels) if ready else None
        return TileSpec(key, "  ·  ".join(names), self.width_um, self.height_um, values=rgb,
                        tooltip=(tooltip + " " if tooltip else "") + "Each channel scaled between its display "
                                                                     "levels (display only)",
                        pending_text=f"computing {100 * self._progress:.0f} %")

    # ------------------------------------------------------------------ suggested combinations
    def rgb_suggestions(self) -> maptools.RgbSuggestions:
        """Red-green-blue combinations of the element maps as shown that are worth looking at
        (`maptools.rgb_suggestions`); worked out again when a map changes."""
        lys = self.element_layers()
        sig = tuple((ly.key, id(ly.values)) for ly in lys)
        if self._rgb_sug is None or sig != self._rgb_sug_sig:
            self._rgb_sug, self._rgb_sug_sig = maptools.rgb_suggestions(lys, (self.px, self.py)), sig
        return self._rgb_sug

    def _rgb_default(self):
        """Until the user chooses the channels, the composite is the first suggested combination when there is
        one: the first three element maps are often three maps of noise."""
        if self._rgb_chosen:
            return
        sug = self.rgb_suggestions().suggestions
        if sug and list(sug[0].keys) != self.rgb_keys:
            self.rgb_keys = list(sug[0].keys)
            self._fill_layer_menus()

    def set_rgb_gallery(self, on: bool):
        """The suggested combinations side by side (on), or the one composite of the Channels menu. Maps of
        counts in a window carry the continuum (on a mount, every one of them shows the outline of the sample): the
        suggestions are made from the maps of the peak fit, which the view switches to, and says so."""
        switched = on and SUGGEST_FROM == "fit" and self.element_maps() == "counts" and bool(self.beam_kev())
        said = ""  # in front of the one message of this call: the status bar keeps the last message only
        if switched:
            # `rebuild`, as for a choice in the menu: the keys of the single map and of the channels are those
            # of the count maps, which are gone (the composite read "R: — · G: — · B: —" otherwise)
            self.set_element_maps("fit")
            if self._fit_refused:  # the maps shown are the side-window ones: the menu says what is shown
                self.fit, self.net = False, True
                said = (f"Element maps switched to background-subtracted maps for the suggestions (the peak fit "
                        f"is not possible: {self._fit_refused}; Display ▾ > Element maps to go back). ")
            else:
                said = ("Element maps switched to the peak fit for the suggestions (Display ▾ > Element maps to "
                        "go back). ")
        sug = self.rgb_suggestions() if on else None
        if on and not sug.suggestions and sug.pending:  # stays on: `redraw` shows them when the maps are there
            self.message.emit(f"{said}The combinations are shown once the maps are computed "
                              f"({len(sug.pending)} to go).")
        elif on and not sug.suggestions:
            on = False
            self.message.emit(said + sug.summary())
        elif on:
            self.message.emit(said + sug.summary() + " Right-click one to show it alone.")
        self.rgb_gallery = bool(on)
        self._fill_layer_menus()
        if self.mode != "rgb":
            self.set_mode("rgb")
        else:
            self.redraw(keep_view=True)
        self._note()

    def use_suggestion(self, i: int):
        """Make the i-th suggested combination the composite, shown alone."""
        sug = self.rgb_suggestions().suggestions
        if not 0 <= i < len(sug):
            return
        self.rgb_keys = list(sug[i].keys)
        self._rgb_chosen = True
        self.set_rgb_gallery(False)

    def _rgb_keys_of(self, tile_key: str) -> list[str | None]:
        """The layers of the three channels of an RGB tile: a suggested combination, or the composite."""
        if self.rgb_gallery and tile_key.startswith("rgbs:"):
            sug = self.rgb_suggestions().suggestions
            i = int(tile_key[5:])
            if i < len(sug):
                return list(sug[i].keys)
        return list(self.rgb_keys)

    def _gallery_specs(self) -> list[TileSpec]:
        return [self._rgb_spec(s.keys, f"rgbs:{i}", s.why) for i, s in enumerate(self.rgb_suggestions().suggestions)]

    def redraw(self, keep_view: bool = True):
        if self.mode == "grid":
            specs = [self._spec(ly) for ly in self.layers if ly.key not in self.hidden]
            self.canvas.set_tiles(specs, keep_view=keep_view)
        elif self.mode == "single":
            ly = self.layer(self.single_key)
            self.canvas.set_tiles([self._spec(ly, single=True)] if ly else [], columns=1, colorbar=True,
                                  keep_view=keep_view)
        else:
            self._rgb_default()  # maps computed since RGB was entered count too
            specs = self._gallery_specs() if self.rgb_gallery else []
            # nothing to show while maps are being computed: the one composite meanwhile, and the combinations
            # come back with the maps. Switched off only when the maps are there and nothing is left to suggest,
            # and then said
            if self.rgb_gallery and not specs and not self.rgb_suggestions().pending:
                self.rgb_gallery = False
                self.message.emit(self.rgb_suggestions().summary())
                self._fill_layer_menus()
                self._note()
            if specs:
                self.canvas.set_tiles(specs, keep_view=keep_view)
            else:
                self.canvas.set_tiles([self._rgb_spec()], columns=1, keep_view=keep_view)
        self._show_profile()

    def _levels_dragged(self, key: str, lo: float, hi: float):
        self.user_levels[key] = (lo, hi)
        self.touched.emit()

    def _fill_layer_menus(self):
        self.layer_menu.clear()
        g = QActionGroup(self.layer_menu)
        for ly in self.layers:
            a = self.layer_menu.addAction(ly.title, self._single_setter(ly.key))
            a.setCheckable(True)
            a.setChecked(ly.key == self.single_key)
            g.addAction(a)
        self.rgb_menu.clear()
        a = self.rgb_menu.addAction("Suggest combinations")
        a.setCheckable(True)
        a.setChecked(self.rgb_gallery)
        a.setToolTip(RGB_SUGGEST_TIP)
        a.triggered.connect(lambda checked=False: self.set_rgb_gallery(bool(checked)))
        if self.rgb_gallery:
            for i, s in enumerate(self.rgb_suggestions().suggestions):
                self.rgb_menu.addAction("Show alone: " + " · ".join(s.titles), self._suggestion_setter(i)
                                        ).setToolTip(s.why)
        self.rgb_menu.addSeparator()
        el = self.element_layers()
        for i, col in enumerate(("Red", "Green", "Blue")):
            sub = self.rgb_menu.addMenu(col)
            gg = QActionGroup(sub)
            for ly in el:
                a = sub.addAction(ly.title, self._rgb_setter(i, ly.key))
                a.setCheckable(True)
                a.setChecked(self.rgb_keys[i] == ly.key)
                gg.addAction(a)
            a = sub.addAction("None", self._rgb_setter(i, None))
            a.setCheckable(True)
            a.setChecked(self.rgb_keys[i] is None)
            gg.addAction(a)

    def _single_setter(self, key):
        def slot(*_):
            self.single_key = key
            self._fill_layer_menus()
            if self.mode != "single":
                self.set_mode("single")
            else:
                self.redraw(keep_view=True)
        return slot

    def _rgb_setter(self, i, key):
        def slot(*_):
            self.rgb_keys[i] = key
            self._rgb_chosen = True
            if self.rgb_gallery:  # the choice is shown: the composite alone
                self.set_rgb_gallery(False)
                return
            self._fill_layer_menus()
            self.redraw(keep_view=True)
        return slot

    def _suggestion_setter(self, i):
        def slot(*_):
            self.use_suggestion(i)
        return slot

    def on_elements_changed(self):
        self.rebuild()
        self._show_spectrum(keep_view=True)

    def on_preview_changed(self):
        beam = self.beam_kev()
        if beam:
            self.spec.set_markers(element_markers(self.ws.elements, beam, 0.0, beam, self.spectra_drawn()))

    def restyle(self):
        self.canvas.restyle()
        self.spec.restyle()
        self.redraw(keep_view=True)
        self._show_spectrum(keep_view=True)
        for w in self._open_result_windows():  # their text colours follow the theme
            w.refresh()

    # ================================================================== mouse on the maps
    def pixel_at(self, x_um: float, y_um: float) -> tuple[int, int] | None:
        r, c = int(np.floor(y_um / self.py)), int(np.floor(x_um / self.px))
        if 0 <= r < self.m.n_lines and 0 <= c < self.m.n_points:
            return r, c
        return None

    def _value_text(self, ly: Layer, r: int, c: int) -> str:
        if ly.values is None:
            return f"{ly.title} …"
        if ly.kind == "phases":
            v = int(self.m.phase_colors[r, c])
            name = next((p.label for p in self.m.phases if p.color_argb == v),
                        "unallocated" if v == UNALLOCATED_ARGB else "no listed phase")
            return f"phase {name}"
        v = ly.values[r, c]
        if ly.kind == "depth":
            return f"{ly.title} {v:.3g} {ly.unit}" if np.isfinite(v) else f"{ly.title}: no value here"
        if ly.kind == "bse":
            return f"{ly.title} η {v:.3f}" if np.isfinite(v) else f"{ly.title}: no value here"
        return f"{ly.title} {v:.4g}" if ly.kind == "net" else f"{ly.title} {v:g}"

    def _hover(self, key: str, x: float, y: float):
        if not key or not np.isfinite(x):
            self.canvas.set_cursor(None, None)
            self.readout.emit("")
            return
        pix = self.pixel_at(x, y)
        if pix is None:
            self.canvas.set_cursor(None, None)
            self.readout.emit(f"x {x:.2f} µm, y {y:.2f} µm: outside the map")
            return
        r, c = pix
        self.canvas.set_cursor(x, y)
        if self.mode == "grid":
            shown = [ly for ly in self.layers if ly.key not in self.hidden and ly.kind != "electron"]
        elif self.mode == "single":
            shown = [self.layer(self.single_key)]
        else:
            shown = [self.layer(k) for k in dict.fromkeys(self._rgb_keys_of(key)) if k]
        vals = "  ·  ".join(self._value_text(ly, r, c) for ly in shown if ly is not None)
        self.readout.emit(f"x {x:.2f} µm, y {y:.2f} µm  |  pixel row {r}, col {c}  |  {vals}")

    def _clicked(self, key: str, x: float, y: float, ctrl: bool):
        pix = self.pixel_at(x, y)
        if pix is not None:
            r, c = pix
            self.select_box(r, r + 1, c, c + 1)

    def _box(self, key, x0, y0, x1, y1):
        xa, xb = sorted((x0, x1))
        ya, yb = sorted((y0, y1))
        c0, c1 = max(0, int(np.floor(xa / self.px))), min(self.m.n_points, int(np.floor(xb / self.px)) + 1)
        r0, r1 = max(0, int(np.floor(ya / self.py))), min(self.m.n_lines, int(np.floor(yb / self.py)) + 1)
        if r1 > r0 and c1 > c0:
            self.select_box(r0, r1, c0, c1)

    def lasso_mask(self, pts_um: np.ndarray) -> np.ndarray:
        """Pixels whose centre lies inside the polygon (micrometre vertices)."""
        cc, rr = np.meshgrid((np.arange(self.m.n_points) + 0.5) * self.px, (np.arange(self.m.n_lines) + 0.5) * self.py)
        inside = MplPath(pts_um).contains_points(np.column_stack([cc.ravel(), rr.ravel()]))
        return inside.reshape(self.m.n_lines, self.m.n_points)

    def _lasso(self, key, pts):
        mask = self.lasso_mask(pts)
        if not mask.any():
            self.message.emit("The lasso holds no pixel centre")
            return
        self.select_mask(mask, "lasso", outline=("poly", pts))

    def _line(self, key, x0, y0, x1, y1):
        self.profile = (x0, y0, x1, y1)
        self.canvas.set_selection(("line", x0, y0, x1, y1))
        self.bottom.setCurrentIndex(self.bottom.indexOf(self.profile_panel))
        self._show_profile()
        self.touched.emit()

    # ================================================================== selections -> spectrum
    def keeping(self) -> bool:
        """A new selection is kept next to the others: the Keep regions toggle is on, or Shift is held."""
        from PySide6.QtWidgets import QApplication
        return self.keep_regions or bool(QApplication.keyboardModifiers() & Qt.KeyboardModifier.ShiftModifier)

    def _show_spectrum_tab(self):
        if self.bottom.currentWidget() not in (self.composition, self.regions_table):
            self.bottom.setCurrentIndex(0)

    def select_box(self, r0: int, r1: int, c0: int, c1: int, wait: bool = False, keep: bool | None = None):
        keep = self.keeping() if keep is None else keep
        geom = (c0 * self.px, r0 * self.py, c1 * self.px, r1 * self.py)
        self._show_spectrum_tab()
        an = self.an

        def work(progress, cancelled):
            return map_region_spectrum(an, r0, r1, c0, c1)

        if keep:
            self._new_region("box", geom, (r1 - r0) * (c1 - c0), work, wait)
        else:
            self.canvas.set_selection(("box", *geom))
            self._sel_shape = ("box", geom, (r1 - r0) * (c1 - c0))
            self._run_selection(work, wait)
        self.touched.emit()

    def select_mask(self, mask: np.ndarray, what: str, wait: bool = False, keep: bool | None = None,
                    outline: tuple | None = None):
        """Sum the pixels of a mask. outline = ("poly", (n, 2) um vertices) of a lasso, drawn on the maps."""
        keep = self.keeping() if keep is None else keep
        self._show_spectrum_tab()
        an, m = self.an, self.m

        def work(progress, cancelled):
            counts = maptools.mask_sum(m, mask, progress, cancelled)
            return maptools.mask_spectrum(an, mask, what, counts)

        kind, geom = (outline[0], outline[1]) if outline is not None else ("mask", None)
        if keep:
            self._new_region(kind, geom, int(mask.sum()), work, wait, mask=mask if kind == "mask" else None)
        else:
            self.canvas.set_selection(outline)
            self._sel_shape = (kind, geom, int(mask.sum()))
            self._sel_mask = mask if kind == "mask" else None
            self._run_selection(work, wait)
        self.touched.emit()

    def _run_selection(self, work, wait: bool):
        self.sel_label.setText("summing the pixel spectra…")
        if wait:
            self._selection_done(self.ws.jobs.run_now(work))
            return
        self.ws.jobs.submit(f"sel:{self.key()}", "Summing pixel spectra", work, self._selection_done, self._job_error)

    def _selection_done(self, sp):
        self.sel_spec = sp
        self.sel_what = sp.label.split(", ", 1)[-1]
        self._show_spectrum(keep_view=True)

    # ---- kept regions (several selections side by side)
    def _new_region(self, kind: str, geom, n_px: int, work, wait: bool = False, spec=None, mask=None) -> KeptRegion:
        used = {k.slot for k in self.kept}
        slot = next(i for i in range(1, len(used) + 2) if i not in used)  # slot 0: the temporary selection
        rid = max((k.rid for k in self.kept), default=0) + 1
        reg = KeptRegion(rid, kind, geom, slot, n_px, mask=mask)
        self.kept.append(reg)
        if self.bottom.currentWidget() is not self.regions_table:
            self.canvas.set_selection(None if self.profile is None else ("line", *self.profile))
        self._draw_kept()
        self._fill_regions()

        def done(sp, reg=reg):
            if reg not in self.kept:
                return
            reg.spec = sp
            reg.what = sp.label.split(", ", 1)[-1]
            self.sel_spec, self.sel_what = sp, f"{reg.label}: {reg.what}"
            self._fill_regions()
            self._show_spectrum(keep_view=True)

        if spec is not None:
            done(spec)
        elif wait:
            done(self.ws.jobs.run_now(work))
        else:
            self.ws.jobs.submit(f"kept:{self.key()}:{rid}", f"Summing {reg.label}", work, done, self._job_error)
        return reg

    def keep_selection(self):
        """Keep the current (temporary) selection as a region, without summing it again."""
        sp = self.sel_spec
        if sp is None or sp is self.an.spectrum or any(k.spec is sp for k in self.kept) or self._sel_shape is None:
            return
        kind, geom, n_px = self._sel_shape
        self._new_region(kind, geom, n_px, None, spec=sp, mask=self._sel_mask if kind == "mask" else None)
        self.touched.emit()

    def remove_regions(self, regions):
        gone = {id(r) for r in regions}
        if not gone:
            return
        active_gone = any(r.spec is self.sel_spec for r in self.kept if id(r) in gone)
        self.kept = [k for k in self.kept if id(k) not in gone]
        for r in regions:
            self.ws.jobs.cancel(f"kept:{self.key()}:{r.rid}")
        if active_gone:
            self.sel_spec = self.an.spectrum
            self.sel_what = "whole map (stored sum spectrum)"
        self._draw_kept()
        self._fill_regions()
        self._show_spectrum(keep_view=True)
        self.touched.emit()

    def region_at(self, x_um: float, y_um: float) -> KeptRegion | None:
        for k in reversed(self.kept):
            if k.kind == "box":
                x0, y0, x1, y1 = k.geom
                if min(x0, x1) <= x_um <= max(x0, x1) and min(y0, y1) <= y_um <= max(y0, y1):
                    return k
            elif k.kind == "poly" and MplPath(np.asarray(k.geom)).contains_point((x_um, y_um)):
                return k
        return None

    def region_color(self, k: KeptRegion, scheme: str | None = None) -> str:
        return theme.series_color(k.slot, scheme) if scheme else theme.series_color(k.slot)

    def _draw_kept(self):
        self.canvas.set_regions([(k.kind, k.geom, self.region_color(k), k.label) for k in self.kept
                                 if k.kind in ("box", "poly")])

    def _fill_regions(self):
        t = self.regions_table
        t.blockSignals(True)
        if not self.kept:
            t.setRowCount(1)
            it = QTableWidgetItem("No kept region. Turn on Keep regions (Spectrum tab), or hold Shift while drawing "
                                  "a box or a lasso, to keep several regions side by side")
            it.setFlags(Qt.ItemFlag.ItemIsEnabled)
            t.setItem(0, 0, it)
            for c in range(1, t.columnCount()):
                t.setItem(0, c, QTableWidgetItem(""))
            t.setSpan(0, 0, 1, t.columnCount())
        else:
            t.clearSpans()
            t.setRowCount(len(self.kept))
            for r, k in enumerate(self.kept):
                it = QTableWidgetItem(k.label)
                it.setForeground(QColor(self.region_color(k)))
                it.setFlags(it.flags() | Qt.ItemFlag.ItemIsEditable)
                it.setToolTip("Double-click to rename; right-click to remove or compare")
                t.setItem(r, 0, it)
                counts = f"{int(k.spec.counts.sum()):,}" if k.spec is not None else "summing…"
                for c, text in enumerate([f"{k.n_px:,}", counts, k.what or k.kind], 1):
                    cell = QTableWidgetItem(text)
                    cell.setFlags(cell.flags() & ~Qt.ItemFlag.ItemIsEditable)
                    t.setItem(r, c, cell)
        t.blockSignals(False)
        self.bottom.setTabText(self.bottom.indexOf(t), f"Regions ({len(self.kept)})" if self.kept else "Regions")
        if self.depth_by == "regions":
            self._depth_refresh()

    def _region_edited(self, it: QTableWidgetItem):
        r = it.row()
        if it.column() != 0 or not 0 <= r < len(self.kept):
            return
        k = self.kept[r]
        k.name = it.text().strip() if it.text().strip() != f"R{k.rid}" else ""
        if self.sel_spec is k.spec and k.spec is not None:
            self.sel_what = f"{k.label}: {k.what}"
        self._draw_kept()
        self._fill_regions()
        self._show_spectrum(keep_view=True)

    def _selected_regions(self) -> list[KeptRegion]:
        rows = sorted({i.row() for i in self.regions_table.selectedIndexes()})
        return [self.kept[r] for r in rows if 0 <= r < len(self.kept)]

    def _regions_menu(self, pos):
        menu = QMenu(self)
        sel = self._selected_regions()
        it = self.regions_table.itemAt(pos)
        if not sel and it is not None and 0 <= it.row() < len(self.kept):
            sel = [self.kept[it.row()]]
        if sel:
            menu.addAction(f"Remove {', '.join(k.label for k in sel)}", lambda: self.remove_regions(sel))
            menu.addAction("Rename…", lambda: self.regions_table.editItem(self.regions_table.item(
                self.kept.index(sel[0]), 0)))
            ready = [k.spec for k in sel if k.spec is not None]
            menu.addAction("→ Compare", lambda: self.ws.compare(ready)).setEnabled(bool(ready))
            menu.addSeparator()
        menu.addAction("Keep the current selection", self.keep_selection).setEnabled(self._can_keep())
        menu.addAction(f"Remove all ({len(self.kept)})", lambda: self.remove_regions(list(self.kept))).setEnabled(
            bool(self.kept))
        menu.exec(self.regions_table.viewport().mapToGlobal(pos))

    def _can_keep(self) -> bool:
        sp = self.sel_spec
        return sp is not None and sp is not self.an.spectrum and not any(k.spec is sp for k in self.kept)

    def _set_keep(self, on: bool):
        from ..widgets import settings
        self.keep_regions = bool(on)
        settings().setValue("map/keep_regions", "true" if on else "false")
        self.message.emit("Keep regions: every new box, lasso or pixel is kept next to the others (Regions tab)"
                          if on else "Keep regions off: a new selection replaces the last one (hold Shift to keep it)")

    def shown_spectra(self) -> list[tuple[str, str, object, str]]:
        """(curve key, name, Spectrum, colour) of the selections shown in the spectrum panel: kept regions, then the
        temporary selection (not the scaled whole-map reference)."""
        out = [(f"k{k.rid}", f"{k.label}: {k.what}", k.spec, self.region_color(k)) for k in self.kept
               if k.spec is not None]
        sp = self.sel_spec
        if sp is not None and not any(k.spec is sp for k in self.kept):
            out.append(("sel", self.sel_what, sp, theme.series_color(0)))
        return out

    def _update_composition(self):
        self.composition.set_inputs([(name, sp, self.project) for _, name, sp, _ in self.shown_spectra()],
                                    self.ws.elements.zs)
        self._depth_refresh()  # the depth map is computed from the tab's elements
        self._bse_refresh()

    def whole_map(self):
        """Back to the stored sum spectrum (the temporary selection goes; kept regions stay)."""
        self.sel_spec = self.an.spectrum
        self.sel_what = "whole map (stored sum spectrum)"
        self._sel_shape = None
        self.canvas.set_selection(None if self.profile is None else ("line", *self.profile))
        self._show_spectrum(keep_view=True)

    def mask_brightest(self, key: str, fraction: float):
        ly = self.layer(key)
        if ly is None or ly.values is None or ly.values.ndim != 2:
            return
        thr = float(np.quantile(ly.values, 1 - fraction))
        mask = ly.values >= thr
        self.select_mask(mask, f"pixels of {ly.title} ≥ {thr:g} (brightest {100 * fraction:g} %)")

    def mask_phase(self, i: int):
        idx, _, _ = self.m.phase_index_map()
        mask = idx == i
        if not mask.any():
            self.message.emit("No pixel of that phase")
            return
        self.select_mask(mask, f"phase {self.m.phases[i].label}")

    def send_to_compare(self):
        spectra = [sp for _, _, sp, _ in self.shown_spectra()]
        if spectra:
            self.ws.compare(spectra)

    def _show_spectrum(self, keep_view: bool = False):
        sp = self.sel_spec
        if sp is None:
            self.spec.show_empty("This map stores no sum spectrum")
            return
        whole = self.an.spectrum
        from ..plotkit import REGION_Y_LABEL, display_y
        shown = self.shown_spectra()
        with_whole = sp is not whole and whole is not None and whole.live_time_s > 0
        k = sp.live_time_s / whole.live_time_s if with_whole else 1.0
        counts_scale = self.spec_norm == "none"
        drawn = display_y(([("whole", whole)] if with_whole else []) + [(key, one) for key, _, one, _ in shown],
                          self.spec_norm, self.spec_offset, {"whole": k} if (with_whole and counts_scale) else None)
        self._spec_scales = {key: (s, o) for key, (_, s, o) in drawn.items()}

        def raised(key):
            off = drawn[key][2]
            return f" (+{off:.3g})" if off else ""

        curves = []
        if with_whole:
            name = f"whole map × {k:.3g} (live-time scaled)" if counts_scale else "whole map"
            curves.append(Curve("whole", name + raised("whole"), edges_of(whole.energy_kev), drawn["whole"][0],
                                theme.tokens().muted, "solid", True, 1.0))
        for key, name, one, col in shown:
            curves.append(Curve(key, name + raised(key), edges_of(one.energy_kev), drawn[key][0], col))
        beam = self.beam_kev() or float(sp.energy_kev[-1])
        self.spec.set_curves(curves, x_max=min(beam, float(sp.energy_kev[-1])), keep_view=keep_view)
        self.spec.set_y_label(REGION_Y_LABEL[self.spec_norm])
        self.spec.set_markers(element_markers(self.ws.elements, beam, 0.0, beam, self.spectra_drawn()))
        self._fit_areas({key: one for key, _, one, _ in shown}, {key: col for key, _, _, col in shown})
        lt = f"live time {sp.live_time_s:.4g} s{' (nominal)' if sp is not whole else ' (nominal, whole map)'}"
        more = f"  ·  {len(self.kept)} kept region{'s' if len(self.kept) != 1 else ''}" if self.kept else ""
        self.sel_label.setText(f"Spectrum: {self.sel_what}  ·  {int(sp.counts.sum()):,} counts  ·  {lt}{more}")
        self.sel_label.setToolTip(sp.header.get("derived", "stored sum spectrum of the map (SPC)"))
        self.whole_button.setEnabled(sp is not whole)
        self._update_composition()
        self.context_changed.emit()

    def _fit_areas(self, spectra: dict, colors: dict | None = None):
        """Peak areas and continua of the shown spectra: fitted on a worker thread, drawn when the fits are back (if
        those spectra are still the ones shown, with the same background choice)."""
        from ..plotkit import background_item, peak_area_items, submit_decompositions
        self.spec.set_areas([])
        self.spec.set_backgrounds([])
        bg = self.spec.background_state()
        token = ({k: id(v) for k, v in spectra.items()}, bg)
        self._areas_for = token
        self._areas_input = (spectra, colors or {})

        def done(res):
            if getattr(self, "_areas_for", None) != token:
                return
            areas, bgs = [], []
            cols = {c.key: c.color for c in self.spec.curves()}
            for key, dec in res.items():
                if not isinstance(dec, str):
                    k, off = self._spec_scales.get(key, (1.0, 0.0))  # drawn as counts * k + off
                    areas += peak_area_items(key, dec, self.ws.elements, k, off)
                    b = background_item(key, dec, spectra[key], cols.get(key, (colors or {}).get(key, "")), k, off)
                    if b is not None:
                        bgs.append(b)
            self.spec.set_backgrounds(bgs)
            self.spec.set_areas(areas)

        submit_decompositions(self.ws, f"areas:{id(self)}", spectra, self.ws.elements.zs, done, background=bg)

    def _on_background_changed(self):
        spectra, colors = getattr(self, "_areas_input", ({}, {}))
        if spectra:
            self._fit_areas(spectra, colors)

    def _spec_hover(self, e: float):
        sp = self.sel_spec
        if sp is None or not np.isfinite(e):
            self.readout.emit("")
            return
        i = int(round((e * 1000 - sp.offset_ev) / sp.ev_per_channel))
        cnt = f"counts {int(sp.counts[i])}" if 0 <= i < sp.n_channels else "outside the spectrum"
        near = xlines.nearest_lines(e, sp.hv_kv, fwhm_ev(sp, max(e, 0.1)) / 2000, limit=3)
        areas = "".join(f"   |   {t}" for t in self.spec.areas_at(e)[:1])
        self.readout.emit(f"E {e:.3f} keV: {cnt}   |   " + (", ".join(f"{ln.name} {1000 * d:+.0f} eV" for ln, d in near)
                                                         or "no line within FWHM/2")
                          + areas + "   |   click: identify, Shift + drag: map this energy band")

    def _band_from_window(self, lo: float, hi: float):
        try:
            ly = maptools.band_layer(self.m, lo, hi)
        except ValueError as exc:
            self.message.emit(str(exc))
            return
        if ly.key not in [b.key for b in self.bands]:
            self.bands.append(ly)
        self.single_key = ly.key
        self.message.emit(f"mapping {ly.title} from the spectrum cube (shown in Single)…")
        self.mode = "single"
        for a in self.mode_group.actions():
            a.setChecked(a.data() == "single")
        self._mode_controls()
        self.rebuild()
        self.touched.emit()

    # ================================================================== profile
    def profile_layers(self) -> list[Layer]:
        """The layers whose profiles are shown: the count maps shown in the current mode (not the electron image,
        nor the computed layers: a depth or a backscatter coefficient is not summed across the line; in the grid,
        not the total counts when element maps are shown)."""
        if self.mode == "single":
            shown = [self.layer(self.single_key)]
        elif self.mode == "rgb":
            keys = ([k for s in self.rgb_suggestions().suggestions for k in s.keys] if self.rgb_gallery
                    else self.rgb_keys)
            shown = [self.layer(k) for k in dict.fromkeys(keys)]  # a map in two channels or combinations: once
        else:
            shown = [ly for ly in self.layers if ly.key not in self.hidden]
        out = [ly for ly in shown if ly is not None and ly.values is not None and ly.values.ndim == 2
               and ly.kind not in ("electron", "phases", "depth", "bse")]
        if self.mode == "grid" and any(ly.kind != "total" for ly in out):
            # next to element maps the total counts (all channels) would set the scale of the shared axis and
            # flatten every element profile: its profile is that of the Single view of Total counts
            out = [ly for ly in out if ly.kind != "total"]
        return out

    def profile_series(self, scheme: str | None = None) -> tuple[np.ndarray, list[ProfileLine]]:
        """(distance µm, profiles) along the drawn line, summed over profile_width pixels across."""
        if self.profile is None:
            return np.zeros(0), []
        x0, y0, x1, y1 = self.profile
        p0, p1 = (x0 / self.px, y0 / self.py), (x1 / self.px, y1 / self.py)
        length_um = float(np.hypot(x1 - x0, y1 - y0))
        out, d = [], np.zeros(0)
        for ly in self.profile_layers():
            d_px, sums, n = maptools.line_profile(np.asarray(ly.values, dtype=np.float64), p0, p1, self.profile_width)
            scale = length_um / d_px[-1] if d_px[-1] > 0 else 0.0
            d = d_px * scale
            col = (self._colour(ly, scheme) if ly.kind in ("stored", "window", "net", "band")
                   else (theme.tokens().ink if scheme is None else "black"))
            out.append(ProfileLine(ly.title, np.asarray(sums, dtype=np.float64), None, col,
                                   f"{ly.note}; summed over {self.profile_width} px across the line"))
        return d, out

    def _show_profile(self):
        d, lines = self.profile_series()
        # short on screen (the panel is low; the long form clipped); the export keeps the full wording
        self.profile_panel.set_data(d, lines, f"Counts ({self.profile_width} px wide)")

    def _profile_hover(self, i: int):
        if i < 0 or self.profile is None:
            return
        d, lines = self.profile_series()
        if not 0 <= i < d.size:
            return
        x0, y0, x1, y1 = self.profile
        f = d[i] / d[-1] if d[-1] > 0 else 0.0
        self.canvas.set_cursor(x0 + f * (x1 - x0), y0 + f * (y1 - y0))
        vals = "  ·  ".join(f"{p.label} {p.y[i]:.4g}" for p in lines)
        self.readout.emit(f"{d[i]:.3f} µm along the line  |  {vals}")

    def _profile_menu(self, gpos):
        menu = QMenu(self)
        wm = menu.addMenu("Width across the line")
        for w in (1, 3, 5, 9, 15):
            a = wm.addAction(f"{w} px", self._width_setter(w))
            a.setCheckable(True)
            a.setChecked(self.profile_width == w)
        a = menu.addAction("Stacked", lambda: (self.profile_panel.set_stacked(not self.profile_panel.stacked)))
        a.setCheckable(True)
        a.setChecked(self.profile_panel.stacked)
        a = menu.addAction("Each ÷ its maximum", lambda: self.profile_panel.set_per_max(not self.profile_panel.per_max))
        a.setCheckable(True)
        a.setChecked(self.profile_panel.per_max)
        menu.addSeparator()
        has = self.profile is not None
        menu.addAction("Export profile figure (with the map)…", self._export_profile).setEnabled(has)
        menu.addAction("Export profile data (CSV)…", self._export_profile_data).setEnabled(has)
        menu.addAction("Copy profile as image", lambda: self.ws.copy_image(self.profile_panel.grab_image()))
        menu.addSeparator()
        menu.addAction("Clear the line", self._clear_profile).setEnabled(has)
        menu.exec(gpos)

    def _width_setter(self, w):
        def slot(*_):
            self.profile_width = w
            self._show_profile()
        return slot

    def _clear_profile(self):
        self.profile = None
        self.canvas.set_selection(None)
        self._show_profile()

    def _export_profile(self):
        if self.profile is not None:
            self.ws.export_figure(self, self.profile_request())

    def profile_request(self) -> FigureRequest:
        from ...plot.layers import element_cmap
        from ...plot.mapline import LineImage, ProfileSeries, draw_profiles
        from ..profiles import normalized
        n = len(self.profile_layers())
        layers = self.profile_layers()
        x0, y0, x1, y1 = self.profile

        def image_for(s):
            want = s.get("image_layer", "")
            ly = next((x for x in self.layers if x.title == want), None) or (layers[0] if layers else None)
            if ly is None or ly.values is None:
                return None
            name, col = self._cmap_for(ly, "light")
            cmap = element_cmap(col) if (name == "element" and col) else name
            return LineImage(ly.values, self.width_um, self.height_um, (x0, y0, x1, y1),
                             cmap if ly.kind != "phases" else None, self.levels_of(ly),
                             ly.title if s.get("image_title", True) else "", s.get("line_color", "white"), None,
                             s.get("image_area", "whole map") == "around the line", bool(s.get("scale_bar", True)),
                             self.m.source)

        def draw(fig, s):
            d, lines = self.profile_series("light")
            per_max = s.get("scale", "counts") == "each ÷ its maximum"
            if per_max:
                lines = normalized(lines)
            ser = [ProfileSeries(p.label, p.y, p.color, p.note, p.sigma) for p in lines]
            ylabel = ("Fraction of each profile's maximum" if per_max
                      else f"Counts (sum over {self.profile_width} px across)")
            rec = draw_profiles(fig, d, ser, ylabel, s.get("layout", "overlaid") == "stacked", s["style"],
                                s.get("title", ""), None, image=image_for(s) if s.get("with_image", True) else None,
                                legend=s.get("legend", "outside right"))
            rec["map"] = self.an.label
            rec["line_um"] = list(self.profile)
            rec["width_px"] = self.profile_width
            return rec

        def height_for(w, s):
            stacked = s.get("layout", "overlaid") == "stacked"
            prof = 14.0 + (16.0 * n if stacked else 55.0)
            return max(prof, w * 0.36) if s.get("with_image", True) else prof

        titles = [ly.title for ly in self.layers if ly.values is not None and ly.kind != "phases"]
        first = layers[0].title if layers else (titles[0] if titles else "")
        opts = [ExportOption("layout", "Profiles", ["stacked", "overlaid"] if self.profile_panel.stacked
                             else ["overlaid", "stacked"], "All profiles on one axis, or one row each"),
                ExportOption("scale", "Scale", ["each ÷ its maximum", "counts"] if self.profile_panel.per_max
                             else ["counts", "each ÷ its maximum"], "Counts, or each profile divided by its maximum"),
                ExportOption("legend", "Legend (overlaid)", ["outside right", "below", "best", "none"],
                             "Where the profile names go when they share one axis"),
                ExportOption("with_image", "The map with the line", True, "The map beside the profiles, the line "
                             "drawn on it (start = dot)", group="Map"),
                ExportOption("image_layer", "Map", [first] + [t for t in titles if t != first],
                             "Which map is drawn beside the profiles"),
                ExportOption("image_area", "Area", ["whole map", "around the line"], "The whole map, or zoomed on "
                             "the line"),
                ExportOption("line_color", "Line colour", "white", "Colour of the line on the map", kind="color"),
                ExportOption("scale_bar", "Scale bar", True, "On the map"),
                ExportOption("image_title", "Map title", True, "The map's name above it")]
        return FigureRequest(what=f"Profile on {self.an.label}",
                             suggested_name=f"{self.an.label.replace(' / ', '__')}_profile",
                             folder=self.ws.default_dir(self.project), draw=draw, width_mm=175, height_for=height_for,
                             options=opts, data_export=self.export_profile_data, kind="map_profile")

    def export_profile_data(self, folder):
        """CSV: distance and every profile shown (sums over the width across), with a JSON record."""
        import csv
        import json
        from ...export.paths import safe_name
        folder.mkdir(parents=True, exist_ok=True)
        d, lines = self.profile_series("light")
        stem = safe_name(self.an.label.replace(" / ", "__")) + "_profile"
        path = folder / f"{stem}.csv"
        with path.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["distance_um"] + [p.label for p in lines])
            for i in range(d.size):
                w.writerow([f"{d[i]:.10g}"] + [f"{p.y[i]:.10g}" for p in lines])  # summed counts can pass 1e6
        meta = folder / f"{stem}.json"
        meta.write_text(json.dumps({"source": self.m.source, "map": self.an.label, "line_um": list(self.profile),
                                    "width_px": self.profile_width,
                                    "profiles": [{"label": p.label, "definition": p.note} for p in lines],
                                    "values": "counts summed over the width across the line, per sample along it"},
                                   indent=2), encoding="utf-8")
        return [path, meta]

    def _export_profile_data(self):
        if self.profile is None:
            return
        folder = self.ws.ask_dir(self.project)
        if folder is None:
            return
        files = self.ws.guarded_write(lambda: self.export_profile_data(folder), folder)
        if files:
            self.message.emit(f"wrote {files[0].name} → {folder}")

    # ================================================================== menus
    def _tile_menu(self, key: str, gpos, x: float, y: float):
        self.tile_menu(key, x, y).exec(gpos)

    def tile_menu(self, key: str, x: float, y: float) -> QMenu:
        """The context menu of a map tile, for a right-click at (x, y) micrometres."""
        menu = QMenu(self)
        menu.setToolTipsVisible(True)
        ly = self.layer(key)
        if self.mode == "rgb" and self.rgb_gallery and key.startswith("rgbs:"):
            menu.addAction("Show this combination alone", self._suggestion_setter(int(key[5:])))
            menu.addAction("Back to the one composite", lambda: self.set_rgb_gallery(False))
        elif self.mode == "rgb":
            menu.addAction("Suggest combinations", lambda: self.set_rgb_gallery(True)).setToolTip(RGB_SUGGEST_TIP)
        if ly is not None:
            if self.mode != "single":
                menu.addAction(f"Show {ly.title} large", self._single_setter(ly.key))
            if self.mode == "grid":
                menu.addAction(f"Hide {ly.title} here", lambda: (self.hidden.add(key), self.redraw()))
            if ly.z and ly.z in self.ws.elements:
                menu.addAction(f"Unmark {symbol(ly.z)} (every view)", lambda: self.ws.elements.remove(ly.z))
            if ly.kind == "phases":
                pix = self.pixel_at(x, y)
                if pix is not None:
                    idx, _, _ = self.m.phase_index_map()
                    i = int(idx[pix])
                    if i >= 0:
                        menu.addAction(f"Spectrum of phase {self.m.phases[i].label}", lambda: self.mask_phase(i))
        if self.hidden and self.mode == "grid":
            menu.addAction("Show all maps", lambda: (self.hidden.clear(), self.redraw()))
        menu.addSeparator()
        regions = menu.addMenu("Regions")  # one submenu: the menu stays within a dozen rows
        reg = self.region_at(x, y)
        if reg is not None:
            regions.addAction(f"Remove region {reg.label}", lambda: self.remove_regions([reg]))
        regions.addAction("Keep the current selection", self.keep_selection).setEnabled(self._can_keep())
        if self.kept:
            regions.addAction(f"Remove all kept regions ({len(self.kept)})",
                              lambda: self.remove_regions(list(self.kept)))
        self.annotations.fill_menu(menu, key, x, y)
        menu.addSeparator()
        spec = menu.addMenu("Spectrum")  # one submenu: the menu stays within a dozen rows
        if ly is not None and ly.values is not None and ly.values.ndim == 2 and ly.kind != "electron":
            for f in (0.05, 0.1, 0.25):
                spec.addAction(f"Of the brightest {100 * f:g} % of the pixels of {ly.title}", self._brightest(key, f))
            spec.addSeparator()
        spec.addAction("Of the whole map", self.whole_map).setEnabled(self.sel_spec is not self.an.spectrum)
        spec.addAction("Send to Compare", self.send_to_compare)
        menu.addAction("Homogeneity…", self.run_homogeneity).setToolTip(HOMOGENEITY_TIP)
        menu.addAction("View all", self.canvas.view_all)
        menu.addSeparator()
        menu.addAction("Export figure…", self._export)
        menu.addAction("Export map data (TIFF + CSV)…", self.export_data_dialog)
        menu.addAction("Copy view as image", lambda: self.ws.copy_image(self.canvas.grab_image()))
        return menu

    def _brightest(self, key, f):
        def slot(*_):
            self.mask_brightest(key, f)
        return slot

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
        menu.addAction("Whole-map spectrum", self.whole_map).setEnabled(self.sel_spec is not self.an.spectrum)
        menu.addAction("Spectrum → Compare", self.send_to_compare)
        band = menu.addAction("Map an energy band: Shift + drag here")
        band.setEnabled(False)
        menu.addSeparator()
        menu.addAction("Export spectrum figure…", self._export_spectrum_figure)
        menu.addAction("Export spectrum (CSV + MSA)…", self._export_spectrum)
        menu.addAction("Copy spectrum as image", lambda: self.ws.copy_image(self.spec.grab_image()))
        return menu

    def set_spec_norm(self, norm: str):
        """How the spectra of the Spectrum tab are scaled (plotkit.REGION_NORMS); remembered."""
        from ..widgets import settings
        self.spec_norm = norm
        settings().setValue("spectrum/region_norm", norm)
        self._show_spectrum(keep_view=True)
        self.spec.fit_y()

    def set_spec_offset(self, offset: float):
        """Stacking of the spectra of the Spectrum tab (fraction of the highest value per spectrum); remembered."""
        from ..widgets import settings
        self.spec_offset = offset
        settings().setValue("spectrum/region_offset", offset)
        self._show_spectrum(keep_view=True)
        self.spec.fit_y()

    def _note(self):
        m = self.m
        n_comp = sum(1 for ly in self.layers if ly.kind in ("window", "net", "band"))
        parts = [f"{m.n_points} × {m.n_lines} px of {self.px:.4g} × {self.py:.4g} µm",
                 f"{m.n_channels} channels per pixel to {m.energy_kev[-1]:.2f} keV",
                 f"dwell {m.dwell_us:g} µs × {m.n_frames} frame(s)"]
        if n_comp:
            parts.append(f"{n_comp} map(s) recomputed from the cube")
        if self.fit and any(ly.weights is not None for ly in self.layers):
            parts.append("element maps from the peak fit of the whole-map spectrum: net counts, overlapping lines "
                         "separated (can be negative)")
            for names in self._fit_shared:
                parts.append(f"{', '.join(names[:-1])} and {names[-1]} stand in one peak that the fit cannot split: "
                             f"one map for them (unmark the elements that are not in the sample to split it)")
        elif (self.net or self.fit) and any(ly.kind == "net" for ly in self.layers):
            parts.append("element maps background-subtracted (can be negative)")
        if self.mode == "rgb" and self.rgb_gallery:
            sug = self.rgb_suggestions()
            parts.append("suggested combinations, from the maps as shown: " + sug.summary().rstrip(".")
                         + " (right-click one to show it alone)")
            parts += sug.details()
        if self.depth_of:
            dm = self._depth
            if dm is None:
                parts.append(self._depth_error or ("depth map stopped" if self._depth_stopped() else
                                                   "depth map being computed"))
            else:
                text = f"depth map: {dm.what}"
                if dm.failed:
                    text += f"; {len(dm.failed)} of {dm.n_parts} without a depth ({dm.failed[0]})"
                if self.depth_by == "regions" and not dm.n_parts:
                    text = "depth map by kept region: no kept region yet (Keep regions, or Shift while selecting)"
                parts.append(text)
        if self.bse_bin:
            if self._bse is None:
                parts.append(self._bse_error or ("calculated BSE stopped" if self._bse_stopped() else
                                                 "calculated BSE being computed"))
            else:
                per = "per pixel" if self.bse_bin == 1 else f"per bin of {self.bse_bin} × {self.bse_bin} px"
                text = (f"calculated BSE: backscatter coefficient {per} from the net maps of "
                        f"{', '.join(self._bse.scaled)} and the whole-map composition (whole map "
                        f"{self._bse.eta_whole:.3f})")
                if self._bse.held:
                    text += f"; without a map of their own, spread evenly: {', '.join(self._bse.held)}"
                if self._bse.left_out:
                    text += (f"; not in the image: {', '.join(self._bse.left_out)} (not quantified with this "
                             f"method: Composition tab)")
                if self._bse.n_empty:
                    unit = "pixel" if self.bse_bin == 1 else "bin"
                    text += f"; {self._bse.n_empty} {unit}(s) without a value"
                    if self._bse.n_faint:
                        text += (f" ({self._bse.n_faint} where the elements are not detected: hole, shadow, "
                                 f"mount or too few counts)")
                parts.append(text + "; composition contrast only, method in the tile's tooltip")
        if getattr(self, "_skipped", None):
            parts.append("not mapped: " + "; ".join(self._skipped))
        if self._hidden_stored:
            parts.append(f"{len(self._hidden_stored)} stored map(s) of unmarked elements hidden "
                         f"({', '.join(self._hidden_stored)}): mark them, or EDAX set")
        self.note.setText(". ".join(parts) + ". Display levels and colours are display-only.",
                          short="  ·  ".join(self._note_short()),
                          parts=[p[0].upper() + p[1:] + "." for p in parts]
                          + ["Display levels and colours are display-only."])

    def _note_short(self) -> list[str]:
        """The line under the maps: what the map is, then what the user has to know now about the calculated layers
        and the maps left out (each in a few words; the sentences are behind Details)."""
        m = self.m
        square = abs(self.px - self.py) <= 0.01 * self.px
        size = f"{self.px:.3g} µm/px" if square else f"{self.px:.3g} × {self.py:.3g} µm/px"
        out = [f"{m.n_points} × {m.n_lines} px", size if self.px_known else "pixel size not recorded",
               f"dwell {m.dwell_us:g} µs × {m.n_frames} frame{'s' if m.n_frames != 1 else ''}"]
        if self.fit and any(ly.weights is not None for ly in self.layers):
            out.append("maps from the peak fit")
            if self._fit_shared:
                out.append("! " + "; ".join(" + ".join(n.split(" ")[0] for n in names) for names in self._fit_shared)
                           + " not separable")
        elif (self.net or self.fit) and any(ly.kind == "net" for ly in self.layers):
            out.append("background-subtracted")
        if self.mode == "rgb" and self.rgb_gallery:
            out.append(f"{len(self.rgb_suggestions().suggestions)} suggested combinations: right-click one to show "
                       f"it alone")
        if self.depth_of:
            dm = self._depth
            if dm is None:
                out.append(self._depth_error or ("depth map stopped" if self._depth_stopped() else
                                                 "depth map being computed"))
            elif self.depth_by == "regions" and not dm.n_parts:
                out.append("depth map: no kept region yet")
            elif dm.failed:
                out.append(f"depth map: {len(dm.failed)} of {dm.n_parts} without a depth")
        if self.bse_bin:
            if self._bse is None:
                out.append(self._bse_error or ("calculated BSE stopped" if self._bse_stopped() else
                                               "calculated BSE being computed"))
            else:
                facts = []
                if self._bse.left_out:
                    facts.append(f"{', '.join(self._bse.left_out)} not in the image")
                if self._bse.n_empty:
                    unit = "pixel" if self.bse_bin == 1 else "bin"
                    facts.append(f"{self._bse.n_empty} {unit}{'s' if self._bse.n_empty != 1 else ''} without a value")
                if facts:
                    out.append("calculated BSE: " + ", ".join(facts))
        if getattr(self, "_skipped", None):
            out.append(f"{len(self._skipped)} element{'s' if len(self._skipped) != 1 else ''} not mapped")
        if self._hidden_stored:
            out.append(f"{len(self._hidden_stored)} stored map{'s' if len(self._hidden_stored) != 1 else ''} hidden "
                       f"(unmarked)")
        return out

    # ================================================================== contract
    def key(self) -> str:
        return f"map:{self.project.path}::{self.an.h5path}"

    def title(self) -> str:
        return self.an.label

    def tooltip(self) -> str:
        return f"{self.project.path.name}: {self.an.label} (spectrum map)"

    def edax_zs(self):
        """EDAX's identified elements and every element with a stored map."""
        zs = list(self.an.spectrum.z_identified) if self.an.spectrum else []
        return zs + [z for z in self.stored_zs() if z not in zs]

    def fwhm_at(self):
        sp = self.an.spectrum
        return (lambda e: fwhm_ev(sp, e)) if sp is not None else None

    def auto_id_source(self):
        """The whole map, then the selection and the kept regions, then blocks of pixels (`autoid.map_spectra`)."""
        an = self.an
        if an.spectrum is None:
            return None
        held = [sp for sp in self.spectra_held() if sp is not an.spectrum]

        def spectra(progress, cancelled):
            from ...core import autoid
            return [an.spectrum, *held, *autoid.map_spectra(an, progress, cancelled)]

        return spectra

    def details_nodes(self):
        return [self.an]

    def spectra_held(self):
        return [sp for sp in (self.sel_spec, *(k.spec for k in self.kept)) if sp is not None]

    def spectra_drawn(self) -> list:
        """The spectra of the curves of the spectrum panel (`_show_spectrum`): the whole map when it is drawn
        beside a selection, the kept regions, the selection. What the markers of the plot are chosen from: with
        the selection alone, a pixel of thirty counts took the sum-peak markers off the whole-map curve drawn
        beside it."""
        sp, whole = self.sel_spec, self.an.spectrum
        if sp is None:
            return []
        with_whole = sp is not whole and whole is not None and whole.live_time_s > 0
        return ([whole] if with_whole else []) + [one for _, _, one, _ in self.shown_spectra()]

    def names_changed(self, old_labels):
        if old_labels:  # the notes of the Composition tab name the spectrum they are about
            self._update_composition()

    def shutdown(self):
        self.ws.jobs.cancel(f"layers:{self.key()}")
        self.ws.jobs.cancel(f"depth:{self.key()}")
        self.ws.jobs.cancel(f"bse:{self.key()}")
        self.ws.jobs.cancel(f"homogeneity:{self.key()}")
        self.ws.jobs.cancel(f"sel:{self.key()}")
        self.ws.jobs.cancel(f"fit:areas:{id(self)}")
        for r in self.kept:
            self.ws.jobs.cancel(f"kept:{self.key()}:{r.rid}")

    # ================================================================== export
    def _export(self):
        self.ws.export_figure(self)

    def _panels(self, scheme="light"):
        from ...plot.layers import Panel, element_cmap, rgb_composite
        out = []
        if self.mode == "rgb":
            combos = [s.keys for s in self.rgb_suggestions().suggestions] if self.rgb_gallery else [self.rgb_keys]
            for keys in combos:
                chans = [self.layer(k) for k in keys]
                vals = [ly.values if ly is not None else None for ly in chans]
                if not any(v is not None for v in vals):
                    continue
                rgb = rgb_composite(vals, [self.levels_of(ly) if ly is not None else None for ly in chans])
                title = "   ".join(f"{c}: {ly.title}" for c, ly in zip("RGB", chans) if ly is not None)
                note = "; ".join(f"{c} = {ly.title} ({ly.note}), levels {self.levels_of(ly)}"
                                 for c, ly in zip("RGB", chans) if ly is not None)
                out.append(Panel(title, rgb, None, None, "", note))
            return out
        lys = ([self.layer(self.single_key)] if self.mode == "single"
               else [ly for ly in self.layers if ly.key not in self.hidden])
        for ly in lys:
            if ly is None or ly.values is None:
                continue
            name, col = self._cmap_for(ly, scheme)
            cmap = element_cmap(col) if (name == "element" and col) else ("gray" if name == "gray" else name)
            p = Panel(ly.title, ly.values, cmap if ly.kind != "phases" else None, self.levels_of(ly), ly.unit, ly.note,
                      col if ly.kind in ("stored", "window", "net", "band") else "black")
            if self.mode == "single" and self.overlay and self.m.electron_image is not None and ly.kind not in (
                    "electron", "phases"):
                p.underlay = self.m.electron_image
                p.underlay_levels = minmax_levels(self.m.electron_image)
            out.append(p)
        return out

    def figure_request(self) -> FigureRequest | None:
        panels = self._panels()
        if not panels:
            return None
        from ...plot.layers import draw_panels, grid_height_mm
        n = len(panels)
        aspect = self.height_um / self.width_um
        gallery = self.mode == "rgb" and self.rgb_gallery  # several composites side by side, like the grid
        single = self.mode != "grid" and not gallery

        def height_for(w, s):
            cols = 1 if single else int(s.get("columns", "auto") if str(s.get("columns", "auto")).isdigit() else 0) or \
                max(1, min(n, int(np.ceil(np.sqrt(n * 1.3)))))
            return grid_height_mm(n, cols, w, aspect, colorbar=single and bool(s.get("colorbar", True)),
                                  title=bool(s.get("title")), titles=bool(s.get("titles", True)))

        def draw(fig, s):
            cols = 1 if single else (int(s["columns"]) if str(s.get("columns", "auto")).isdigit() else 0)
            rec = draw_panels(fig, panels, self.width_um, self.height_um, columns=cols,
                              scale_bar=bool(s.get("scale_bar", True)),
                              colorbar=single and bool(s.get("colorbar", True)), title=s.get("title", ""),
                              style=s["style"], source=self.m.source, titles=bool(s.get("titles", True)),
                              scale_color=s.get("scale_color", "white"),
                              annotations=self.annotations.for_export(s))
            rec["map"] = self.an.label
            return rec

        opts = [ExportOption("titles", "Map names" if self.mode != "rgb" else "Channel names", True,
                             "The name above each map (element and line, or the energy band). Untick for the bare "
                             "image"),
                ExportOption("scale_bar", "Scale bar", True, "On the first map; every map has the same scale"),
                ExportOption("scale_color", "Scale bar colour", "white", "Colour of the scale bar and its label",
                             kind="color"),
                self.annotations.export_option()]
        if single and self.mode != "rgb":
            opts.append(ExportOption("colorbar", "Colour bar", True, "Values of the colours (the display levels)"))
        elif not single:
            opts.append(ExportOption("columns", "Columns", ["auto", "1", "2", "3", "4", "5", "6"], "Maps per row"))
        mode = self.mode + ("_suggestions" if gallery else "")
        stem = f"{self.an.label.replace(' / ', '__')}_{mode}"
        return FigureRequest(what=f"Map: {self.an.label} ({mode.replace('_', ' ')})", suggested_name=stem,
                             folder=self.ws.default_dir(self.project), draw=draw, width_mm=175 if not single else 120,
                             height_for=height_for, options=opts, data_export=self.export_data,
                             kind=f"map_{mode}")

    def export_data(self, folder):
        from ...export.mapline import export_map, write_array_tiff
        from ...export.paths import safe_name
        stem = safe_name(self.an.label.replace(" / ", "__"))
        files = export_map(self.m, folder, stem)
        for ly in self.layers:
            if ly.kind in ("window", "net", "band") and ly.values is not None:
                arr = ly.values.astype(np.float32) if ly.kind == "net" else ly.values
                files += write_array_tiff(arr, folder / f"{stem}_{safe_name(ly.title)}.tif", self.px, self.py,
                                          {"source": self.m.source, "quantity": ly.unit, "definition": ly.note,
                                           "origin": "recomputed from the spectrum cube"})
            if ly.kind == "bse" and ly.values is not None:  # float32; NaN = no value
                files += write_array_tiff(ly.values.astype(np.float32), folder / f"{stem}_calculated_BSE.tif",
                                          self.px, self.py,
                                          {"source": self.m.source, "quantity": "backscatter coefficient (calculated)",
                                           "definition": ly.note, "origin": "computed from the spectrum cube and "
                                           "the composition of the whole map (pixels without a value are NaN)"})
            if ly.kind == "depth" and ly.values is not None:  # float32: 7 digits; NaN = no value
                files += write_array_tiff(ly.values.astype(np.float32), folder / f"{stem}_{safe_name(ly.title)}.tif",
                                          self.px, self.py,
                                          {"source": self.m.source, "quantity": f"{ly.title} ({ly.unit})",
                                           "definition": ly.note, "origin": "computed from the composition of "
                                           "each part of the map (pixels without a value are NaN)"})
        from ...export.spectrum import write_msa, write_spectrum_csv
        for key, name, sp, _ in self.shown_spectra():
            if sp is self.an.spectrum:
                continue
            reg = next((k for k in self.kept if f"k{k.rid}" == key), None)
            tag = "selection" if reg is None else safe_name(reg.label)
            files.append(write_spectrum_csv(sp, folder / f"{stem}_{tag}.csv",
                                            processing=[sp.header.get("derived", "")]))
            files.append(write_msa(sp, folder / f"{stem}_{tag}.msa"))
        return files

    def export_data_dialog(self):
        folder = self.ws.ask_dir(self.project)
        if folder is None:
            return
        files = self.ws.guarded_write(lambda: self.export_data(folder), folder)
        if files:
            self.message.emit(f"wrote {len(files)} files → {folder}")

    def _export_spectrum_figure(self):
        if self.sel_spec is not None:
            self.ws.export_figure(self, self.spectrum_request())

    def spectrum_request(self) -> FigureRequest:
        from .spectra import spectrum_request
        shown = self.shown_spectra()
        names, cols = [], []
        for key, name, _, _ in shown:
            own = self.spec.shown_name(key, name)
            names.append(own if own != name else (f"{self.an.label}: {name}" if len(shown) == 1 else name))
            reg = next((k for k in self.kept if f"k{k.rid}" == key), None)
            default = theme.series_color(0 if reg is None else reg.slot, "light")
            cols.append(self.spec.shown_color(key, default) if key in self.spec.user_colors else default)
        return spectrum_request(self.ws, self.project, [sp for _, _, sp, _ in shown], names, cols,
                                ["solid"] * len(shown), norm=self.spec_norm, offset=self.spec_offset,
                                log_y=self.spec.log_y, background=self.spec.background_state(),
                                show_background=self.spec.show_background,
                                x_range=self.spec.x_range(), what=f"Spectrum: {self.an.label}, {self.sel_what}",
                                stem=f"{self.an.label.replace(' / ', '__')}_spectrum")

    def _export_spectrum(self):
        sp = self.sel_spec
        if sp is None:
            return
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
