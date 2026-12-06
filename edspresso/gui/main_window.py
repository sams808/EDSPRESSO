"""Main window: project tree (left), viewer (centre), tool tabs (right), log dock (bottom).

House style: sami-desktop-gui skill (Fusion + full palette, scannable menus, right-click menus, wheel-safe fields,
non-modal read-only windows, remembered window state, drag-and-drop)."""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from PySide6.QtCore import QObject, QSize, Qt, Signal
from PySide6.QtGui import QAction, QActionGroup, QColor, QGuiApplication, QKeySequence
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QDialog, QDialogButtonBox, QDockWidget, QFileDialog,
                               QHeaderView, QLabel, QListWidget, QListWidgetItem, QMainWindow, QMenu, QMessageBox,
                               QPlainTextEdit, QScrollArea, QSizePolicy, QSplitter, QTableWidget, QTableWidgetItem, QTabWidget,
                               QTreeWidget, QTreeWidgetItem, QVBoxLayout, QWidget)

from .. import APP_NAME, __version__, batch
from ..core import lines as xlines
from ..core.quant import quant_table
from ..core.spectrum import fwhm_ev, integrate_roi, normalize
from ..export.figures import save_figure
from ..export.spectrum import write_msa, write_spectrum_csv
from ..export.tables import write_quant_csv, write_quant_xlsx, write_roi_csv
from ..io.elements import atomic_number
from ..plot.spectrum import draw_spectra, new_figure
from ..core.image import apply_geometry, crop_from_view_rect, view_to_raw_xy
from ..export.image import export_micrograph, write_raw_tiff
from ..plot.image import draw_micrograph
from matplotlib.patches import Rectangle
from ..core.mapline import line_point_spectrum, map_region_spectrum
from ..export.mapline import export_line, export_map
from ..io.mapline import UNALLOCATED_ARGB
from ..plot.mapline import (LineFigureOptions, MapFigureOptions, draw_line_view, draw_map_view, layer_values,
                            map_layers)
from .image_panel import ImagePanel, value_at
from .mapline_panel import LinePanel, MapPanel
from .periodic_table import PeriodicTableDialog
from .quant_panel import QuantPanel
from .spectrum_panel import SpectrumPanel
from .valence_dialog import ValenceDialog
from ..core.checks import check_analysis, check_field
from ..core.metadata import jsonable, methods_text, node_entries, raw_metadata
from ..export.metadata import export_metadata, write_analysis_json
from ..export.paths import default_output_dir, safe_name
from ..io import open_project
from ..io.model import Analysis, Field, Project, Specimen
from ..plot.style import DEFAULT
from . import theme
from .shortcuts import key_text, native_text
from .widgets import copy_menu, enable_copy_menu, install_no_wheel, open_folder, settings, wrapping_label

log = logging.getLogger("edspresso.gui")
ROLE_PATH = Qt.ItemDataRole.UserRole
MAX_RECENT = 10
MIN_SIZE = (1200, 760)
EMPTY_HINT = "Open an .edaxh5 file: File > Open (Ctrl+O), or drop it on this window"


class _LogBridge(QObject):
    message = Signal(str)


class _LogFormatter(logging.Formatter):
    def format(self, record):
        level = "" if record.levelno == logging.INFO else f"{record.levelname.lower()}: "
        return f"{self.formatTime(record, '%H:%M:%S')}  {level}{record.getMessage()}"


class QtLogHandler(logging.Handler):
    def __init__(self):
        super().__init__(level=logging.INFO)
        self.bridge = _LogBridge()
        self.setFormatter(_LogFormatter())

    def emit(self, record):
        self.bridge.message.emit(self.format(record))


def fmt(v) -> str:
    v = jsonable(v)
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.6g}"
    if isinstance(v, list):
        s = ", ".join(fmt(x) for x in v[:16])
        return f"[{s}{', …' if len(v) > 16 else ''}] ({len(v)})" if len(v) > 4 else f"[{s}]"
    return str(v)


def menu_actions(widget) -> list[QAction]:
    """Every action of a menu bar or menu, submenus (and their own menu actions) included."""
    out = []
    for a in widget.actions():
        out.append(a)
        if a.menu() is not None:
            out += menu_actions(a.menu())
    return out


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.project: Project | None = None
        # Qt appends the application display name (" - EDSPRESSO") to every title on Windows and Linux: the title
        # itself is only the open file (empty = the bare application name); the version is in Help > About
        self.setWindowTitle("")
        self.setMinimumSize(*MIN_SIZE)
        self.resize(1500, 940)
        self.setAcceptDrops(True)
        app = QApplication.instance()
        self._settings = settings()
        if not theme.applied():
            theme.apply(app, self._settings.value("scheme", "system"), self._settings.value("text_size", "normal"))
        install_no_wheel(app)

        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Name", "Type", "Acquired", "kV", "Mag", "LT (s)"])
        for c, tip in enumerate(["Project > specimen > field > analysis", "Kind of node (image detector in brackets)",
                                 "Acquisition time (instrument clock, US Pacific, ±5 min)", "Accelerating voltage (kV)",
                                 "Magnification as stored by APEX", "Live time of the spectrum (s)"]):
            self.tree.headerItem().setToolTip(c, tip)
        self.tree.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tree.setToolTip(native_text("Click a field for its image, an analysis for its spectrum; "
                                         "Ctrl/Shift-click to overlay several spectra; right-click for more"))
        self.tree.itemSelectionChanged.connect(self._on_select)
        self.tree.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._tree_menu_at)
        hdr = self.tree.header()
        hdr.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        hdr.customContextMenuRequested.connect(lambda pos: self.tree_columns_menu().exec(hdr.mapToGlobal(pos)))
        hdr.setToolTip("Right-click to show or hide columns")
        self._spectra = []  # spectra currently drawn
        self._field: Field | None = None  # field whose image is drawn
        self._view = None  # ImageView currently drawn
        self._roi_results = []

        self.figure = Figure(figsize=(6, 5), layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.canvas.customContextMenuRequested.connect(self._canvas_menu_at)
        self.viewer = viewer = QWidget()
        vl = QVBoxLayout(viewer)
        vl.setContentsMargins(4, 0, 4, 4)
        self._viewer_layout = vl
        self.mpl_toolbar = self._make_mpl_toolbar()
        vl.addWidget(self.mpl_toolbar)
        vl.addWidget(self.canvas, 1)
        self.viewer_note = wrapping_label("", "viewer_note")
        self.viewer_note.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        vl.addWidget(self.viewer_note)
        self.cursor_label = QLabel("")
        self.cursor_label.setObjectName("cursor_readout")
        self.cursor_label.setFont(theme.mono_font())
        self.cursor_label.setToolTip("Value under the mouse: stored counts or stored pixel value, never a display value")
        self.cursor_label.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        vl.addWidget(self.cursor_label)
        self.canvas.mpl_connect("motion_notify_event", self._on_motion)
        self.canvas.mpl_connect("motion_notify_event", self._on_drag)
        self.canvas.mpl_connect("button_press_event", self._on_press)
        self.canvas.mpl_connect("button_release_event", self._on_release)

        self.table = QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels(["Section", "Quantity", "Value", "Unit", "Status", "Source"])
        self.table.horizontalHeaderItem(4).setToolTip("V = verified in docs/FORMAT.md, H = hypothesis, raw = shown as stored")
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        enable_copy_menu(self.table)
        self.raw_tree = QTreeWidget()
        self.raw_tree.setHeaderLabels(["Key", "Value", "Type"])
        self.raw_tree.setToolTip("Every stored attribute and record of the selected node, as read from the file")
        enable_copy_menu(self.raw_tree)
        self.flags = QListWidget()
        self.flags.setWordWrap(True)
        self.flags.setSpacing(2)
        self.flags.setToolTip("Checks on the selection: ✗ impossible value, ! worth a look, · note")
        enable_copy_menu(self.flags)
        self.tabs = QTabWidget()
        self.tabs.addTab(self.table, "Metadata")
        self.tabs.addTab(self.raw_tree, "Raw")
        self.tabs.addTab(self.flags, "Flags")
        self.spec_panel = SpectrumPanel()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.spec_panel)
        self.tabs.insertTab(0, scroll, "Spectrum")
        self.quant_panel = QuantPanel()
        self.tabs.insertTab(1, self.quant_panel, "Quant")
        self.image_panel = ImagePanel()
        self.image_scroll = QScrollArea()
        self.image_scroll.setWidgetResizable(True)
        self.image_scroll.setWidget(self.image_panel)
        self.tabs.insertTab(0, self.image_scroll, "Image")
        self.spec_scroll = scroll
        self.map_panel = MapPanel()
        self.map_scroll = QScrollArea()
        self.map_scroll.setWidgetResizable(True)
        self.map_scroll.setWidget(self.map_panel)
        self.tabs.insertTab(0, self.map_scroll, "Map")
        self.line_panel = LinePanel()
        self.line_scroll = QScrollArea()
        self.line_scroll.setWidgetResizable(True)
        self.line_scroll.setWidget(self.line_panel)
        self.tabs.insertTab(1, self.line_scroll, "Line")
        for w in (self.map_scroll, self.line_scroll):
            self.tabs.setTabVisible(self.tabs.indexOf(w), False)
        self.tabs.setCurrentWidget(self.table)
        mp = self.map_panel
        mp.changed.connect(self._draw_map)
        mp.whole_map_requested.connect(self._map_whole)
        mp.export_spectrum_requested.connect(self._export_view_spectrum)
        mp.export_map_requested.connect(self._export_map_set)
        lp = self.line_panel
        lp.changed.connect(self._draw_line)
        lp.export_line_requested.connect(self._export_line)
        lp.export_spectrum_requested.connect(self._export_view_spectrum)
        self._map_an = None  # map analysis drawn, its region (r0, r1, c0, c1) or None = whole map, its spectrum
        self._map_region = None
        self._map_spec = None
        self._line_an = None  # line scan drawn, the spectrum shown
        self._line_spec = None
        self._view_axes = {}
        self._selector = None
        ip = self.image_panel
        ip.changed.connect(self._draw_image)
        ip.crop_to_view_requested.connect(self._crop_to_view)
        ip.export_tiff_requested.connect(self._export_tiff)
        ip.export_figure_requested.connect(self._export_micrograph)
        sp = self.spec_panel
        sp.changed.connect(self._redraw)
        sp.elements_requested.connect(self._pick_elements)
        sp.rois_requested.connect(self._make_rois)
        sp.integrate_requested.connect(self._integrate)
        sp.export_figure_requested.connect(self._export_spectrum_figure)
        sp.export_data_requested.connect(self._export_spectrum_data)
        sp.export_roi_requested.connect(self._export_roi_table)
        self.quant_panel.export_requested.connect(self._export_quant)
        self.quant_panel.valences_requested.connect(self._edit_valences)

        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setFont(theme.mono_font())
        self.log_view.setMaximumBlockCount(20000)
        self._log_handler = QtLogHandler()
        self._log_handler.bridge.message.connect(self.log_view.appendPlainText)
        logging.getLogger("edspresso").addHandler(self._log_handler)
        logging.getLogger("edspresso").setLevel(logging.INFO)
        self.log_dock = QDockWidget("Log: every file read and written", self)
        self.log_dock.setObjectName("log_dock")
        self.log_dock.setWidget(self.log_view)
        self.log_dock.setFeatures(QDockWidget.DockWidgetFeature.DockWidgetClosable
                                  | QDockWidget.DockWidgetFeature.DockWidgetMovable)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, self.log_dock)
        self.resizeDocks([self.log_dock], [110], Qt.Orientation.Vertical)

        # side panels must never be squeezed until their controls clip
        panel_w = max(w.minimumSizeHint().width() for w in (self.spec_panel, self.image_panel, self.map_panel,
                                                            self.line_panel)) + 24
        self.tabs.setMinimumWidth(panel_w)
        self.tree.setMinimumWidth(260)
        self.hsplit = h = QSplitter(Qt.Orientation.Horizontal)
        h.setChildrenCollapsible(False)
        h.addWidget(self.tree)
        h.addWidget(viewer)
        h.addWidget(self.tabs)
        h.setStretchFactor(1, 1)
        h.setSizes([340, 640, max(panel_w, 500)])
        self.setCentralWidget(h)
        self._build_actions()
        self._restore_state()
        self._show_empty()
        self.statusBar().showMessage(native_text(EMPTY_HINT), 8000)

    # ---------------------------------------------------------------- actions
    # Small slot factories: a closure per action, accepting and ignoring whatever the signal sends.
    @staticmethod
    def _call(fn, *args):
        def slot(*_):
            fn(*args)
        return slot

    @staticmethod
    def _mirror_enabled(src, dst):
        def slot(*_):
            dst.setEnabled(src.isEnabled())
        return slot

    def _column_toggler(self, col):
        def slot(on):
            self._toggle_tree_column(col, bool(on))
        return slot

    def _act(self, menu, text, slot, tip, shortcut=None, role=QAction.MenuRole.NoRole):
        a = QAction(text, self)
        a.triggered.connect(slot)
        a.setToolTip(tip)
        a.setStatusTip(tip)
        if shortcut:
            a.setShortcut(QKeySequence(shortcut))
        # macOS: only Quit and About go to the application menu. Qt's default text heuristic would also move any
        # entry whose text starts with 'settings', 'options', 'setup' or 'quit' (e.g. 'Open settings folder')
        a.setMenuRole(role)
        menu.addAction(a)
        return a

    def _build_actions(self):
        mb = self.menuBar()
        # File
        m = mb.addMenu("&File")
        m.setToolTipsVisible(True)
        self.act_open = self._act(m, "Open…", self._open_dialog, "Open an EDAX APEX project (.edaxh5), read-only", "Ctrl+O")
        self.recent_menu = m.addMenu("Open recent")
        m.addSeparator()
        ex = m.addMenu("Export")
        ex.setToolTipsVisible(True)
        self.act_export_everything = self._act(
            ex, "Everything…", self._export_everything,
            "Metadata, spectra (CSV + MSA), quant tables and images of the whole project, into one folder", "Ctrl+E")
        ex.addSeparator()
        self.act_export_sel = self._act(ex, "Metadata of the selection…", self._export_selection,
                                        "One JSON file per analysis under the selected node")
        self.act_export_all = self._act(ex, "Metadata of the project…", self._export_project,
                                        "Summary CSV + one JSON file per analysis")
        m.addSeparator()
        self.act_quit = self._act(m, "Quit", self.close, f"Close {APP_NAME}", "Ctrl+Q", QAction.MenuRole.QuitRole)
        # View
        v = mb.addMenu("&View")
        v.setToolTipsVisible(True)
        ap = v.addMenu("Appearance")
        self._scheme_group = QActionGroup(self)
        system = {"darwin": "macOS", "win32": "Windows"}.get(sys.platform, "the system")
        for key, label in (("system", f"Follow {system}"), ("light", "Light"), ("dark", "Dark")):
            a = self._act(ap, label, self._call(self.set_scheme, key), f"{label} colours")
            a.setCheckable(True)
            a.setData(key)
            self._scheme_group.addAction(a)
        ts = v.addMenu("Text size")
        self._size_group = QActionGroup(self)
        for key in theme.TEXT_SIZES_PT:
            a = self._act(ts, key.capitalize(), self._call(self.set_text_size, key),
                          f"{theme.point_size(key)} pt interface text")
            a.setCheckable(True)
            a.setData(key)
            self._size_group.addAction(a)
        v.addSeparator()
        self.act_log = self.log_dock.toggleViewAction()
        self.act_log.setText("Log panel")
        self.act_log.setShortcut(QKeySequence("Ctrl+L"))
        self.act_log.setMenuRole(QAction.MenuRole.NoRole)
        v.addAction(self.act_log)
        self._act(v, "Reset layout", self._reset_layout, "Default panel sizes and positions")
        # Tools
        t = mb.addMenu("&Tools")
        t.setToolTipsVisible(True)
        self.act_methods = self._act(t, "Methods text…", self._show_methods,
                                     "A methods paragraph written from the file's values only", "Ctrl+M")
        self.act_elements = self._act(t, "Mark elements…", self._pick_elements,
                                      "Periodic table: elements whose lines are drawn on the spectra")
        self._act(t, "Oxide valences…", self._edit_valences, "Valences used to write elements as oxides")
        t.addSeparator()
        self._act(t, "Open settings folder", self._open_config_dir,
                  "Folder holding your style, valence and window settings")
        # Help
        hm = mb.addMenu("&Help")
        hm.setToolTipsVisible(True)
        self._act(hm, "Keyboard shortcuts", self._show_shortcuts, "List of keyboard shortcuts", "F1")
        self.act_about = self._act(hm, f"About {APP_NAME}", self._show_about, "Version, author, licence and libraries",
                                   role=QAction.MenuRole.AboutRole)

        tb = self.addToolBar("Main")
        tb.setObjectName("main_toolbar")
        tb.setMovable(False)
        tb.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self._toolbar_mirrors = []
        for a, short in ((self.act_open, "Open"), (self.act_export_everything, "Export all"),
                         (self.act_methods, "Methods text")):
            m_ = QAction(short, self)
            m_.setToolTip(f"{a.toolTip()} ({key_text(a.shortcut())})" if not a.shortcut().isEmpty() else a.toolTip())
            m_.triggered.connect(a.trigger)
            a.changed.connect(self._mirror_enabled(a, m_))
            m_.setEnabled(a.isEnabled())
            tb.addAction(m_)
            self._toolbar_mirrors.append(m_)
        self._project_actions = (self.act_export_sel, self.act_export_all, self.act_export_everything, self.act_methods,
                                 self.act_elements)
        for a in self._project_actions:
            a.setEnabled(False)
        self._refresh_recent()
        for a in menu_actions(self.menuBar()):  # submenus and Qt's own actions too: no heuristic moves on macOS
            if a.menuRole() == QAction.MenuRole.TextHeuristicRole:
                a.setMenuRole(QAction.MenuRole.NoRole)

    # ------------------------------------------------------- window state
    def _restore_state(self):
        st = self._settings
        geo = st.value("geometry")
        if geo is not None:
            self.restoreGeometry(geo)
        else:
            self._fit_to_screen()
        state = st.value("window_state")
        if state is not None:
            self.restoreState(state)
        split = st.value("splitter")
        if split is not None:
            self.hsplit.restoreState(split)
        for g, key, default in ((self._scheme_group, "scheme", "system"), (self._size_group, "text_size", "normal")):
            val = st.value(key, default)
            for a in g.actions():
                a.setChecked(a.data() == val)
        self._apply_tree_columns()

    def _fit_to_screen(self):
        scr = QGuiApplication.primaryScreen()
        if scr is None:
            return
        av = scr.availableGeometry()
        w, h = min(1500, av.width() - 40), min(940, av.height() - 40)
        self.resize(max(w, MIN_SIZE[0]), max(h, MIN_SIZE[1]))
        self.move(av.x() + (av.width() - self.width()) // 2, av.y() + (av.height() - self.height()) // 2)

    def _save_state(self):
        st = self._settings
        st.setValue("geometry", self.saveGeometry())
        st.setValue("window_state", self.saveState())
        st.setValue("splitter", self.hsplit.saveState())
        st.sync()

    def _reset_layout(self):
        self.log_dock.show()
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, self.log_dock)
        self.resizeDocks([self.log_dock], [110], Qt.Orientation.Vertical)
        self.hsplit.setSizes([340, 640, max(self.tabs.minimumWidth(), 500)])

    def set_scheme(self, scheme: str):
        self._settings.setValue("scheme", scheme)
        self._restyle()

    def set_text_size(self, size: str):
        self._settings.setValue("text_size", size)
        self._restyle()

    def _restyle(self):
        theme.apply(QApplication.instance(), self._settings.value("scheme", "system"),
                    self._settings.value("text_size", "normal"))
        # matplotlib's toolbar picks dark or light icons when it is built
        old = self.mpl_toolbar
        self.mpl_toolbar = self._make_mpl_toolbar()
        self._viewer_layout.replaceWidget(old, self.mpl_toolbar)
        old.deleteLater()
        self.cursor_label.setFont(theme.mono_font())
        self.log_view.setFont(theme.mono_font())
        node = self._selected_node()
        if node is not None:
            self._show_flags(node)
            self._on_select()
        else:
            self._show_empty()
        log.info("appearance: %s, text %s", theme.tokens().name, self._settings.value("text_size", "normal"))

    def _make_mpl_toolbar(self):
        tb = NavigationToolbar2QT(self.canvas, None)
        tb.setIconSize(QSize(20, 20))
        tb.setToolTip("Zoom and pan the view; Home resets it to the whole data")
        return tb

    # ------------------------------------------------------- recent files
    def _recent(self) -> list[str]:
        v = self._settings.value("recent", [])
        return [v] if isinstance(v, str) else list(v or [])

    def _add_recent(self, path: Path):
        lst = [str(path)] + [p for p in self._recent() if Path(p) != Path(path)]
        self._settings.setValue("recent", lst[:MAX_RECENT])
        self._settings.setValue("last_dir", str(Path(path).parent))
        self._refresh_recent()

    def _refresh_recent(self):
        self.recent_menu.clear()
        items = self._recent()
        for p in items:
            a = self.recent_menu.addAction(Path(p).name)
            a.setToolTip(p)
            a.setStatusTip(p)
            a.setEnabled(Path(p).is_file())
            a.triggered.connect(self._call(self.open_file, Path(p)))
        if items:
            self.recent_menu.addSeparator()
            self.recent_menu.addAction("Clear list", lambda: (self._settings.setValue("recent", []),
                                                              self._refresh_recent()))
        for a in self.recent_menu.actions():  # a file named 'settings…' must stay in this menu on macOS
            a.setMenuRole(QAction.MenuRole.NoRole)
        self.recent_menu.setEnabled(bool(items))

    # -------------------------------------------------------- drag & drop
    def dragEnterEvent(self, event):
        urls = event.mimeData().urls() if event.mimeData().hasUrls() else []
        if any(u.toLocalFile().lower().endswith(".edaxh5") for u in urls):
            event.acceptProposedAction()

    def dropEvent(self, event):
        for u in event.mimeData().urls():
            if u.toLocalFile().lower().endswith(".edaxh5"):
                self.open_file(Path(u.toLocalFile()))
                event.acceptProposedAction()
                return

    def _open_dialog(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open EDAX APEX project", self._settings.value("last_dir", ""),
                                              "EDAX APEX (*.edaxh5);;All files (*)")
        if path:
            self.open_file(Path(path))

    def open_file(self, path: Path):
        try:
            project = open_project(path)
        except Exception as exc:
            log.error("could not open %s: %s", path, exc)
            QMessageBox.warning(self, APP_NAME, f"Could not open {Path(path).name}.\n\n{exc}\n\n{path}")
            return
        if self.project is not None:
            self.project.close()
        self.project = project
        self.setWindowTitle(project.path.name)
        self._field = None
        self._view = None
        self._spectra = []
        self._map_an = self._line_an = None
        self._populate_tree()
        for a in self._project_actions:
            a.setEnabled(True)
        self._add_recent(project.path)
        self.statusBar().showMessage(f"opened {project.path} (read-only)", 8000)

    def closeEvent(self, event):
        self._save_state()
        if self.project is not None:
            self.project.close()
        logging.getLogger("edspresso").removeHandler(self._log_handler)
        super().closeEvent(event)

    # ------------------------------------------------------------------ tree
    def _populate_tree(self):
        p = self.project
        self.tree.clear()
        root = QTreeWidgetItem([p.name, "project", f"{p.timestamp:%Y-%m-%d %H:%M}" if p.timestamp else "", "", "", ""])
        root.setData(0, ROLE_PATH, p.h5path)
        self.tree.addTopLevelItem(root)
        for s in p.specimens:
            si = QTreeWidgetItem([s.name, "specimen", "", "", "", ""])
            si.setData(0, ROLE_PATH, s.h5path)
            root.addChild(si)
            for f in s.fields:
                ipr = f.ipr or {}
                det = (f.image_params or {}).get("DetectorLabel", b"").decode("latin-1")
                fi = QTreeWidgetItem([f.name, f"field ({det})" if det else "field",
                                      f"{f.timestamp:%Y-%m-%d %H:%M}" if f.timestamp else "",
                                      f"{ipr['KVolt'] / 10:g}" if "KVolt" in ipr else "",
                                      f"{ipr.get('Magnification', '')}", ""])
                fi.setData(0, ROLE_PATH, f.h5path)
                si.addChild(fi)
                for a in f.analyses:
                    sp = a.spectrum
                    ai = QTreeWidgetItem([a.name, a.kind, f"{sp.collect_time:%Y-%m-%d %H:%M}" if sp and sp.collect_time else "",
                                          f"{sp.hv_kv:g}" if sp else "", f"{(a.host or {}).get('Magnification', ''):g}",
                                          f"{sp.live_time_s:.3f}" if sp else ""])
                    ai.setData(0, ROLE_PATH, a.h5path)
                    if a.is_map:
                        ai.setToolTip(0, "Spectrum map: click for the map view (element maps, pixel and region spectra)")
                        ai.setToolTip(5, "Nominal live time: pixels × dwell × frames (APEX stores no measured value)")
                    elif a.is_line:
                        ai.setToolTip(0, "Line scan: click for the line on the image, its profiles and point spectra")
                    fi.addChild(ai)
        self.tree.expandAll()
        for c in range(self.tree.columnCount()):
            self.tree.resizeColumnToContents(c)
        self._apply_tree_columns()
        self.tree.setCurrentItem(root)

    def _selected_nodes(self):
        if self.project is None:
            return []
        return [n for n in (self.project.find(i.data(0, ROLE_PATH)) for i in self.tree.selectedItems()) if n is not None]

    def _selected_node(self):
        nodes = self._selected_nodes()
        return nodes[0] if nodes else None

    def _selected_analyses(self) -> list[Analysis]:
        """Analyses with a spectrum under the selection (an analysis itself, or everything below a node)."""
        nodes = self._selected_nodes()
        out = []
        for s, f, a in self.project.iter_analyses() if self.project else []:
            if a.spectrum is not None and any(n is a or n is f or n is s or n is self.project for n in nodes):
                out.append(a)
        return out

    def _on_select(self):
        node = self._selected_node()
        if node is None:
            return
        self._show_metadata(node)
        self._show_raw(node)
        self._show_flags(node)
        ans = self._selected_analyses()
        if not self.spec_panel.elements_user_set:
            self.spec_panel.blockSignals(True)
            self.spec_panel.set_elements(sorted({z for a in ans for z in a.spectrum.z_identified}))
            self.spec_panel.blockSignals(False)
        self.quant_panel.show_tables([quant_table(a.quant, a.label) for a in ans if a.quant is not None])
        self._show_viewer(node)

    # -------------------------------------------------------------- panels
    def _show_metadata(self, node):
        entries = node_entries(node)
        self.table.setRowCount(len(entries))
        for r, e in enumerate(entries):
            full = fmt(e.value)
            shown = full if len(full) <= 40 else full[:38] + "…"
            vals = [e.section, e.quantity, shown, e.unit, e.status, e.source]
            for c, text in enumerate(vals):
                it = QTableWidgetItem(text)
                tip = "\n".join(x for x in (full if c == 2 and shown != full else "", e.note) if x)
                if tip:
                    it.setToolTip(tip)
                self.table.setItem(r, c, it)

    def _show_raw(self, node):
        self.raw_tree.clear()

        def add(parent, key, value):
            if isinstance(value, dict):
                it = QTreeWidgetItem([str(key), "", f"{len(value)} entries"])
                for k, v in value.items():
                    add(it, k, v)
            else:
                typ = type(value).__name__
                if isinstance(value, np.ndarray):
                    typ = f"{value.dtype} {value.shape}"
                it = QTreeWidgetItem([str(key), fmt(value) if not isinstance(value, bytes) else repr(value), typ])
                it.setToolTip(1, repr(jsonable(value))[:4000])
            parent.addChild(it) if isinstance(parent, QTreeWidgetItem) else parent.addTopLevelItem(it)

        for k, v in raw_metadata(node).items():
            add(self.raw_tree, k, v)
        self.raw_tree.expandToDepth(0)
        self.raw_tree.resizeColumnToContents(0)

    def _show_flags(self, node):
        self.flags.clear()
        flags = []
        if isinstance(node, Field):
            flags = check_field(node)
        elif isinstance(node, Analysis):
            flags = check_analysis(node)
        elif isinstance(node, (Project, Specimen)):
            for _, f in self.project.iter_fields():
                if isinstance(node, Project) or f in node.fields:
                    flags += check_field(f) + [fl for a in f.analyses for fl in check_analysis(a)]
        word = {"error": "impossible", "warning": "check", "info": "note"}
        order = {"error": 0, "warning": 1}
        flags = sorted(flags, key=lambda fl: order.get(fl.level, 2))
        for fl in flags:
            it = QListWidgetItem(f"{theme.TONE_GLYPH.get(fl.level, '·')} {word.get(fl.level, fl.level)}   "
                                 f"{fl.where}: {fl.message}")
            it.setForeground(QColor(theme.tone_color(fl.level)))
            it.setToolTip(f"{fl.where}: {fl.message}")
            self.flags.addItem(it)
        if not flags:
            self.flags.addItem(QListWidgetItem("✓ nothing to check"))
        n_bad = sum(fl.level != "info" for fl in flags)
        self.tabs.setTabText(self.tabs.indexOf(self.flags), f"Flags ({n_bad})" if n_bad else "Flags")

    def _show_viewer(self, node):
        nodes = self._selected_nodes()
        single = len(nodes) == 1 and isinstance(node, Analysis)
        is_map = single and node.is_map
        is_line = single and node.is_line
        self.tabs.setTabVisible(self.tabs.indexOf(self.map_scroll), is_map)
        self.tabs.setTabVisible(self.tabs.indexOf(self.line_scroll), is_line)
        if is_map or is_line:
            self._field = None
            self._view = None
            self._spectra = []
            if is_map:
                self._line_an = None
                self._open_map(node)
            else:
                self._map_an = None
                self._open_line(node)
            return
        self._map_an = self._line_an = None
        self._clear_view_state()
        if len(nodes) == 1 and isinstance(node, Field) and node.image is not None:
            self._spectra = []
            if node is not self._field:
                self.image_panel.set_image(node.image)
            self._field = node
            if self.tabs.currentWidget() in (self.spec_scroll, self.quant_panel):
                self.tabs.setCurrentWidget(self.image_scroll)
            self._draw_image()
            return
        self._field = None
        self._view = None
        self._spectra = [a.spectrum for a in self._selected_analyses()]
        if self._spectra and self.tabs.currentWidget() is self.image_scroll:
            self.tabs.setCurrentWidget(self.spec_scroll)
        self._redraw()

    def _draw_image(self):
        fld = self._field
        if fld is None:
            return
        self.figure.clear()
        self.figure.set_layout_engine("none")
        try:
            opts = self.image_panel.options()
            rec = draw_micrograph(self.figure, fld, opts, DEFAULT)
            # margins around the micrograph take the window colour; the image itself is untouched
            self.figure.set_facecolor(theme.tokens().paper)
            self._view = apply_geometry(fld.image, opts.geometry)
        except ValueError as exc:
            self.figure.clear()
            self.figure.text(0.5, 0.5, str(exc), ha="center", va="center", wrap=True)
            self.viewer_note.setText(f"Not drawn: {exc}")
            log.warning("image view: %s", exc)
            self._view = None
            self.canvas.draw_idle()
            return
        img = fld.image
        steps = [p["step"] for p in rec["processing"] if p["step"] != "display_levels"]
        lv = rec["processing"][-1]
        sb = rec.get("scale_bar")
        self.viewer_note.setText(
            f"{fld.name} ({img.detector}): stored {img.data.dtype} {img.data.shape}, pixel {img.pixel_um_x:.7g} × "
            f"{img.pixel_um_y:.7g} µm (non-square, drawn at true aspect, not resampled). "
            f"Shown {rec['displayed']['shape'][1]} × {rec['displayed']['shape'][0]} px = "
            f"{rec['displayed']['width_um']:.4g} × {rec['displayed']['height_um']:.4g} µm"
            f"{'; geometry: ' + ', '.join(steps) if steps else ''}. Display levels {lv['black']:g}–{lv['white']:g}, "
            f"γ {lv['gamma']:g}{' (identity)' if lv['identity'] else ' (display only)'}"
            f"{'; scale bar ' + sb['label'] if sb else ''}"
            f"{'. ' + '; '.join(rec['notes'][1:]) if len(rec['notes']) > 1 else ''}.")
        self.canvas.draw_idle()

    # ------------------------------------------------------ maps and line scans
    def _field_of(self, an: Analysis) -> Field | None:
        for _, f, a in self.project.iter_analyses() if self.project else []:
            if a is an:
                return f
        return None

    def _switch_to(self, tab):
        """Show the map / line controls unless the user is reading Quant, Raw or Flags."""
        if self.tabs.currentWidget() in (self.spec_scroll, self.image_scroll, self.map_scroll, self.line_scroll,
                                         self.table):
            self.tabs.setCurrentWidget(tab)

    def _open_map(self, an: Analysis):
        if an is not self._map_an:
            self._map_an = an
            self._map_region = None
            self._map_spec = an.spectrum
            m = an.map_data
            self.map_panel.set_layers(map_layers(m))
            cube_mb = m.n_lines * m.n_points * m.n_channels * m.spd.dtype.base.itemsize / 1e6
            self.map_panel.info.setText(
                f"{m.n_points} × {m.n_lines} pixels of {m.pixel_um_x:.4g} × {m.pixel_um_y:.4g} µm; {m.n_channels} "
                f"channels per pixel (to {m.energy_kev[-1]:.2f} keV); dwell {m.dwell_us:g} µs × {m.n_frames} "
                f"frame(s); live time {m.nominal_live_time_s:g} s (nominal). The {cube_mb:,.0f} MB spectrum cube "
                f"stays in the file: pixel and box spectra are read from it on demand.")
            self._map_region_label()
        self._switch_to(self.map_scroll)
        self._draw_map()

    def _map_region_label(self):
        if self._map_region is None:
            self.map_panel.region_label.setText("Showing: whole map (stored sum spectrum).")
        else:
            self.map_panel.region_label.setText(f"Showing: {self._map_spec.label.split(', ', 1)[-1]} "
                                                f"(sum of the stored pixel spectra).")

    def _draw_map(self):
        an = self._map_an
        if an is None:
            return
        m = an.map_data
        layer = self.map_panel.current_layer()
        if layer is None:
            self._show_empty("This map stores no layer to draw")
            return
        self.figure.clear()
        self.figure.set_facecolor("white")
        self.figure.set_layout_engine("constrained")
        try:
            rec = draw_map_view(self.figure, m, layer, self.map_panel.cmap.currentText(), self._map_spec,
                                self._map_region, self.map_panel.log_y.isChecked(), DEFAULT)
        except ValueError as exc:
            self.figure.clear()
            self.figure.text(0.5, 0.5, str(exc), ha="center", va="center", wrap=True)
            self.viewer_note.setText(f"Not drawn: {exc}")
            log.warning("map view: %s", exc)
            self.canvas.draw_idle()
            return
        self._view_axes = rec["axes"]
        scale = ("stored colours" if layer == "phases" else
                 f"colour scale {rec['vmin']:g}–{rec['vmax']:g} {rec['unit']} (min–max)")
        whole = ("stored sum spectrum of the whole map" if self._map_region is None else
                 f"sum of {self._map_spec.label.split(', ', 1)[-1]}, nominal live time {self._map_spec.live_time_s:g} s")
        self.viewer_note.setText(f"{an.label}: {scale}; spectrum = {whole}"
                                 f"{'; log counts (display)' if self.map_panel.log_y.isChecked() else ''}. "
                                 f"Click a pixel or drag a box on the map. Data are not modified.")
        self.canvas.draw_idle()

    def _map_whole(self):
        if self._map_an is None:
            return
        self._map_region = None
        self._map_spec = self._map_an.spectrum
        self._map_region_label()
        self._draw_map()

    def map_select(self, r0: int, r1: int, c0: int, c1: int):
        """Spectrum of rows r0..r1-1, cols c0..c1-1 of the current map (a pixel when the box is 1 × 1)."""
        an = self._map_an
        m = an.map_data
        r0, r1 = max(0, r0), min(m.n_lines, r1)
        c0, c1 = max(0, c0), min(m.n_points, c1)
        if r1 <= r0 or c1 <= c0:
            return
        n_mb = (r1 - r0) * (c1 - c0) * m.n_channels / 1e6
        if n_mb > 50:
            self.statusBar().showMessage(f"summing {(r1 - r0) * (c1 - c0)} pixel spectra ({n_mb:,.0f} MB of the cube)…")
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            self._map_spec = map_region_spectrum(an, r0, r1, c0, c1)
        finally:
            QApplication.restoreOverrideCursor()
        self._map_region = (r0, r1, c0, c1)
        self.statusBar().clearMessage()
        self._map_region_label()
        self._draw_map()

    def _map_pixel_at(self, x_um: float, y_um: float) -> tuple[int, int]:
        m = self._map_an.map_data
        return int(np.floor(y_um / m.pixel_um_y)), int(np.floor(x_um / m.pixel_um_x))

    def _on_press(self, event):
        self._press = None
        if event.button != 1 or self.mpl_toolbar.mode or event.inaxes is None or event.xdata is None:
            return
        if self._map_an is not None and event.inaxes is self._view_axes.get("map"):
            self._press = (event.xdata, event.ydata)
            self._drag = Rectangle((event.xdata, event.ydata), 0, 0, fill=False, lw=1.0, ls="--",
                                   ec=DEFAULT.series(1)["color"])
            event.inaxes.add_patch(self._drag)

    def _on_drag(self, event):
        if getattr(self, "_press", None) is None or event.xdata is None or event.inaxes is not self._view_axes.get("map"):
            return
        x0, y0 = self._press
        self._drag.set_bounds(min(x0, event.xdata), min(y0, event.ydata), abs(event.xdata - x0), abs(event.ydata - y0))
        self._last_drag = (event.xdata, event.ydata)
        self.canvas.draw_idle()

    def _on_release(self, event):
        press, self._press = getattr(self, "_press", None), None
        if press is not None and self._map_an is not None:
            end = (event.xdata, event.ydata) if (event.inaxes is self._view_axes.get("map") and event.xdata is not None) \
                else getattr(self, "_last_drag", press)
            (ra, ca), (rb, cb) = self._map_pixel_at(*press), self._map_pixel_at(*end)
            self._last_drag = None
            self.map_select(min(ra, rb), max(ra, rb) + 1, min(ca, cb), max(ca, cb) + 1)
            return
        if (self._line_an is not None and event.button == 1 and not self.mpl_toolbar.mode and event.xdata is not None
                and event.inaxes in self._view_axes.get("profiles", [])):
            d = np.asarray(self._line_an.line_data.distance_um, dtype=np.float64)
            self.line_panel.set_point(int(np.argmin(np.abs(d - event.xdata))))

    def _open_line(self, an: Analysis):
        if an is not self._line_an:
            self._line_an = an
            ln = an.line_data
            self.line_panel.set_line([p.label for p in ln.profiles], ln.n_points)
            self.line_panel.info.setText(
                f"{ln.n_points} points over {ln.length_um:.4g} µm (step {ln.step_um:.4g} µm), dwell {ln.dwell_s:g} s "
                f"per point; {ln.n_channels} channels per point (to {ln.energy_kev[-1]:.2f} keV). The image is the "
                f"field's stored image (identical to LINEIMAGE in the verified file).")
        self._switch_to(self.line_scroll)
        self._draw_line()

    def _draw_line(self):
        an = self._line_an
        if an is None:
            return
        ln = an.line_data
        lp = self.line_panel
        i = lp.current_point()
        self._line_spec = an.spectrum if i is None else line_point_spectrum(an, i)
        fld = self._field_of(an)
        self.figure.clear()
        self.figure.set_facecolor("white")
        self.figure.set_layout_engine("constrained")
        rec = draw_line_view(self.figure, ln, fld.image if fld is not None else None, lp.selected_labels(),
                             lp.per_second.isChecked(), i, self._line_spec, lp.log_y.isChecked(), DEFAULT)
        self._view_axes = rec["axes"]
        what = "stored sum spectrum of the line" if i is None else f"point {i} at {float(ln.distance_um[i]):.3f} µm"
        self.viewer_note.setText(f"{an.label}: profiles in {rec['unit']}"
                                 f"{' (' + '; '.join(rec['processing']) + ')' if rec['processing'] else ' (as stored)'}; "
                                 f"spectrum = {what}. Click a profile to pick a point. Data are not modified.")
        self.canvas.draw_idle()

    def _spectrum_readout(self, sp, e: float) -> str:
        i = int(round((e * 1000 - sp.offset_ev) / sp.ev_per_channel))
        if not 0 <= i < sp.n_channels:
            return f"E = {e:.3f} keV (outside the acquired range)"
        return f"E = {sp.energy_kev[i]:.3f} keV (ch {i}): counts {int(sp.counts[i])}"

    def _mapline_motion(self, event) -> bool:
        ax = event.inaxes
        if ax is None or event.xdata is None:
            return False
        if self._map_an is not None:
            if ax is self._view_axes.get("map"):
                m = self._map_an.map_data
                r, c = self._map_pixel_at(event.xdata, event.ydata)
                if 0 <= r < m.n_lines and 0 <= c < m.n_points:
                    layer = self.map_panel.current_layer()
                    if layer == "phases":
                        v = int(m.phase_colors[r, c])
                        name = next((p.label for p in m.phases if p.color_argb == v), "unallocated"
                                    if v == UNALLOCATED_ARGB else "no listed phase")
                        val = f"phase colour 0x{v:08X} ({name})"
                    else:
                        arr, unit, _ = layer_values(m, layer)
                        val = f"{arr[r, c]:g} {unit}"
                    self.cursor_label.setText(f"x {event.xdata:.3f} µm, y {event.ydata:.3f} µm  |  pixel row {r}, "
                                              f"col {c}: {val}")
                return True
            if ax is self._view_axes.get("spectrum"):
                self.cursor_label.setText(self._spectrum_readout(self._map_spec, event.xdata))
                return True
            return True
        if self._line_an is not None:
            ln = self._line_an.line_data
            if ax is self._view_axes.get("spectrum"):
                self.cursor_label.setText(self._spectrum_readout(self._line_spec, event.xdata))
            elif ax in self._view_axes.get("profiles", []):
                d = np.asarray(ln.distance_um, dtype=np.float64)
                i = int(np.argmin(np.abs(d - event.xdata)))
                vals = ", ".join(f"{p.label} {int(p.counts[i])}" for p in ln.profiles
                                 if p.label in self.line_panel.selected_labels())
                self.cursor_label.setText(f"point {i} at {d[i]:.3f} µm: {vals} counts (click to show its spectrum)")
            else:
                self.cursor_label.setText(f"x {event.xdata:.3f} µm, y {event.ydata:.3f} µm")
            return True
        return False

    def _export_view_spectrum(self):
        sp = self._map_spec if self._map_an is not None else self._line_spec if self._line_an is not None else None
        if sp is None or self.project is None:
            return
        base = self._ask_save("Spectrum (CSV + EMSA/MSA)", "CSV (*.csv)",
                              f"{safe_name(sp.label.replace(' / ', '__').replace(', ', '__'))}.csv")
        if base is None:
            return
        proc = [sp.header["derived"]] if "derived" in sp.header else None
        files = [write_spectrum_csv(sp, base.with_suffix(".csv"), processing=proc),
                 write_msa(sp, base.with_suffix(".msa"))]
        self.statusBar().showMessage(f"wrote {files[0].name} and {files[1].name} → {base.parent}")

    def _export_map_set(self):
        an = self._map_an
        if an is None:
            return
        out = self._ask_dir()
        if out is None:
            return
        stem = f"{safe_name(an.h5path.rsplit('/', 2)[-2])}__{safe_name(an.name)}"
        self.statusBar().showMessage(f"exporting {an.label}…")
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            files = export_map(an.map_data, out, stem, MapFigureOptions(title=an.label),
                               cube_npy=self.map_panel.cube.isChecked())
        except OSError as exc:
            QMessageBox.warning(self, APP_NAME, f"Could not write to {out}: {exc}")
            return
        finally:
            QApplication.restoreOverrideCursor()
        self.statusBar().showMessage(f"wrote {len(files)} files ({stem}_*) → {out}")

    def _export_line(self):
        an = self._line_an
        if an is None:
            return
        out = self._ask_dir()
        if out is None:
            return
        stem = f"{safe_name(an.h5path.rsplit('/', 2)[-2])}__{safe_name(an.name)}"
        try:
            files = export_line(an.line_data, out, stem, LineFigureOptions(title=an.label,
                                                                           labels=self.line_panel.selected_labels(),
                                                                           per_second=self.line_panel.per_second.isChecked()))
        except OSError as exc:
            QMessageBox.warning(self, APP_NAME, f"Could not write to {out}: {exc}")
            return
        self.statusBar().showMessage(f"wrote {len(files)} files ({stem}_*) → {out}")

    def _clear_view_state(self):
        self._view_axes = {}
        self._press = None

    def _crop_to_view(self):
        if self._field is None or self._view is None or not self.figure.axes:
            return
        ax = self.figure.axes[0]
        try:
            geom = crop_from_view_rect(ax.get_xlim(), ax.get_ylim(), self._view)
        except ValueError as exc:
            self.viewer_note.setText(str(exc))
            return
        log.info("crop to zoom: rows %d:%d, cols %d:%d (raw pixels)", *geom.crop)
        self.image_panel.set_geometry(geom)

    def _current_rois(self):
        try:
            return self.spec_panel.rois()
        except ValueError as exc:
            self.viewer_note.setText(f"ROI table: {exc}")
            return []

    def _show_empty(self, text: str | None = None):
        """Empty view: a muted hint on the window colour, never bare axes."""
        t = theme.tokens()
        self.figure.clear()
        self.figure.set_layout_engine("none")
        self.figure.set_facecolor(t.paper)
        self.figure.text(0.5, 0.5, text or (native_text(EMPTY_HINT) if self.project is None else
                                            "Select a field for its image, or one or more analyses for their spectra"),
                         ha="center", va="center", color=t.muted, fontsize=11, wrap=True)
        self.viewer_note.setText("")
        self.canvas.draw_idle()

    def _redraw(self):
        if self._map_an is not None or self._line_an is not None:
            return  # the map / line view has its own spectrum; spectrum-tab settings do not apply
        if not self._spectra:
            if not any(isinstance(n, Field) for n in self._selected_nodes()):
                self._show_empty()
            return
        self.figure.clear()
        self.figure.set_facecolor("white")  # the spectrum view is a WYSIWYG page of the exported figure
        self.figure.set_layout_engine("constrained")
        opts = self.spec_panel.options(self._current_rois())
        try:
            rec = draw_spectra(self.figure, self._spectra, opts, DEFAULT)
        except ValueError as exc:
            self.figure.clear()
            self.figure.text(0.5, 0.5, str(exc), ha="center", va="center", wrap=True)
            self.viewer_note.setText(f"Not drawn: {exc}")
            log.warning("spectrum view: %s", exc)
            self.canvas.draw_idle()
            return
        procs = {p["mode"] for sr in rec["series"] for p in sr["processing"] if p.get("step") == "normalize"}
        n = len(self._spectra)
        self.viewer_note.setText(f"{n} spectr{'a' if n > 1 else 'um'}; normalization: {', '.join(sorted(procs))}"
                                 f"{'; offset ' + format(opts.stack_offset, 'g') + ' per series (display)' if opts.stack_offset else ''}"
                                 f"{'; ' + '; '.join(rec['display_notes']) if rec['display_notes'] else ''}. Data are not modified.")
        self.canvas.draw_idle()

    def _on_motion(self, event):
        if self._mapline_motion(event):
            return
        if self._field is not None and self._view is not None and event.inaxes is not None and event.xdata is not None:
            v = self._view
            xr, yr = view_to_raw_xy(event.xdata / v.pixel_um_x, event.ydata / v.pixel_um_y, v.raw_shape, v.geometry)
            hit = value_at(self._field.image.data, float(xr), float(yr))
            if hit:
                r, c, val = hit
                self.cursor_label.setText(f"x {event.xdata:.2f} µm, y {event.ydata:.2f} µm (shown)  |  raw pixel row {r}, "
                                          f"col {c}: stored value {val}")
            return
        if not self._spectra or event.inaxes is None or event.xdata is None:
            return
        sp = self._spectra[0]
        e = float(event.xdata)
        i = int(round((e * 1000 - sp.offset_ev) / sp.ev_per_channel))
        if not 0 <= i < sp.n_channels:
            self.cursor_label.setText(f"E = {e:.3f} keV (outside acquired range)")
            return
        opts = self.spec_panel.options()
        try:
            y, _, _ = normalize(sp, opts.normalization, opts.norm_window_kev)
            val = f"{y[i]:.5g}"
        except ValueError:
            val = "—"
        tol = fwhm_ev(sp, max(e, 0.1)) / 2000
        marked = set(self.spec_panel.elements) | set(sp.z_identified)
        near = sorted(xlines.nearest_lines(e, sp.hv_kv, tol, limit=50), key=lambda t: (t[0].z not in marked, abs(t[1])))[:4]
        lines = ", ".join(f"{ln.name} {ln.energy_kev:.3f} ({1000 * d:+.0f} eV)" for ln, d in near) or "no line within FWHM/2"
        self.cursor_label.setText(f"E = {sp.energy_kev[i]:.3f} keV (ch {i})  {sp.label}: counts {int(sp.counts[i])}"
                                  f"{'' if opts.normalization == 'none' else ', shown ' + val}  |  {lines}")

    # --------------------------------------------------------- spectrum tools
    def _pick_elements(self):
        ans = self._selected_analyses()
        edax = {z for a in ans for z in a.spectrum.z_identified}
        beam = max((a.spectrum.hv_kv for a in ans), default=None)
        dlg = PeriodicTableDialog(set(self.spec_panel.elements), edax, beam, self)
        if dlg.exec():
            self.spec_panel.set_elements(dlg.selected(), user=True)
            log.info("line markers: %s", " ".join(map(str, dlg.selected())))

    def _make_rois(self):
        ans = self._selected_analyses()
        if not ans or not self.spec_panel.elements:
            self.viewer_note.setText("Select spectra and mark elements first.")
            return
        from ..io.elements import symbol
        specs = [symbol(z) for z in self.spec_panel.elements]
        rois, flags = batch.series_rois(ans, specs)
        for f in flags:
            log.warning("%s: %s", f.where, f.message)
        self.spec_panel.set_rois(rois)
        log.info("ROIs for %s (main line ± 1 FWHM, background windows clear of other lines):", " ".join(specs))
        for r in rois:
            bg = "; ".join(f"{side} {w[0]:.3f}–{w[1]:.3f}" for side, w in (("bg L", r.bg_left_kev), ("bg R", r.bg_right_kev)) if w)
            log.info("  %-8s %.3f–%.3f keV%s%s", r.name, r.lo_kev, r.hi_kev, f"; {bg}" if bg else "",
                     f" ({r.note})" if r.note else "")

    def _integrate(self):
        ans = self._selected_analyses()
        rois = self._current_rois()
        if not ans or not rois:
            return
        res = []
        for a in ans:
            z_check = sorted(set(a.spectrum.z_identified) | set(self.spec_panel.elements))
            for r in rois:
                own = None
                try:
                    own = atomic_number(r.name.split()[0])
                except ValueError:
                    pass
                try:
                    res.append(integrate_roi(a.spectrum, r, check_z=z_check, own_z=own))
                except ValueError as exc:
                    log.error("%s, %s: %s", a.label, r.name, exc)
        self._roi_results = res
        self.spec_panel.show_results(res)
        log.info("integrated %d ROI(s) on %d spectrum(s)", len(rois), len(ans))

    # ------------------------------------------------------------- exports
    def _ask_dir(self) -> Path | None:
        default = default_output_dir(self.project.path)
        d = QFileDialog.getExistingDirectory(self, "Output folder", str(default if default.exists() else default.parent))
        return Path(d) if d else None

    def _export_selection(self):
        node = self._selected_node()
        if node is None:
            return
        targets = [(s, f, a) for s, f, a in self.project.iter_analyses()
                   if node is self.project or node is s or node is f or node is a]
        out = self._ask_dir()
        if out is None:
            return
        written = [write_analysis_json(self.project, s, f, a, out / safe_name(f.name)) for s, f, a in targets]
        self.statusBar().showMessage(f"wrote {len(written)} file(s) to {out}")

    def _export_project(self):
        out = self._ask_dir()
        if out is None:
            return
        written = export_metadata(self.project, out)
        self.statusBar().showMessage(f"wrote {len(written)} file(s) to {out}")

    def _ask_save(self, title, filt, suggested):
        default = default_output_dir(self.project.path)
        path, _ = QFileDialog.getSaveFileName(self, title, str(default / suggested), filt)
        return Path(path) if path else None

    def _export_spectrum_figure(self):
        if not self._spectra:
            return
        base = self._ask_save("Figure base name (PDF + SVG + PNG + JSON)", "PDF (*.pdf)", "spectra.pdf")
        if base is None:
            return
        opts = self.spec_panel.options(self._current_rois())
        fig = new_figure(opts.width_mm, opts.height_mm)
        rec = draw_spectra(fig, self._spectra, opts, DEFAULT)
        files = save_figure(fig, base.with_suffix(""), rec)
        self.statusBar().showMessage(f"wrote {len(files)} files: {base.with_suffix('')}.*")

    def _export_spectrum_data(self):
        if not self._spectra:
            return
        out = self._ask_dir()
        if out is None:
            return
        n = 0
        for sp in self._spectra:
            stem = safe_name(sp.label.replace(" / ", "__"))
            write_spectrum_csv(sp, out / f"{stem}.csv")
            write_msa(sp, out / f"{stem}.msa")
            n += 2
        self.statusBar().showMessage(f"wrote {n} files to {out}")

    def _export_roi_table(self):
        if not self._roi_results:
            self.viewer_note.setText("Integrate ROIs first.")
            return
        path = self._ask_save("ROI table", "CSV (*.csv)", f"{safe_name(self.project.name)}_roi.csv")
        if path:
            write_roi_csv(self._roi_results, path)
            self.statusBar().showMessage(f"wrote {path}")

    def _export_quant(self):
        tabs = [quant_table(a.quant, a.label) for a in self._selected_analyses() if a.quant is not None]
        if not tabs:
            return
        path = self._ask_save("Quant table", "Excel (*.xlsx)", f"{safe_name(self.project.name)}_quant.xlsx")
        if path:
            write_quant_xlsx(tabs, path.with_suffix(".xlsx"))
            write_quant_csv(tabs, path.with_name(path.stem + "_long.csv"))
            self.statusBar().showMessage(f"wrote {path.with_suffix('.xlsx')} and the long CSV")

    def _edit_valences(self):
        dlg = ValenceDialog(self)
        try:
            if dlg.exec():
                log.info("oxide valences saved to the user config folder")
                self._on_select()
        except ValueError as exc:
            QMessageBox.warning(self, APP_NAME, str(exc))

    def _export_tiff(self):
        fld = self._field
        if fld is None:
            return
        path = self._ask_save("Raw TIFF (stored array, unchanged)", "TIFF (*.tif)",
                              f"{safe_name(fld.name)}/{safe_name(fld.name)}_{safe_name(fld.image.detector)}_raw.tif")
        if path:
            files = write_raw_tiff(fld.image, path.with_suffix(".tif"))
            self.statusBar().showMessage(f"wrote {files[0]} (+ JSON)")

    def _export_micrograph(self):
        fld = self._field
        if fld is None:
            return
        try:
            opts = self.image_panel.options()
        except ValueError as exc:
            QMessageBox.warning(self, APP_NAME, str(exc))
            return
        base = self._ask_save("Figure base name (PDF + SVG + PNG + JSON)", "PDF (*.pdf)",
                              f"{safe_name(fld.name)}/{safe_name(fld.name)}_{safe_name(fld.image.detector)}.pdf")
        if base:
            files = export_micrograph(fld, base.with_suffix(""), opts)
            self.statusBar().showMessage(f"wrote {len(files)} files: {base.with_suffix('')}.*")

    def _export_everything(self):
        out = self._ask_dir()
        if out is None:
            return
        files = (export_metadata(self.project, out) + batch.export_spectra(self.project, out)
                 + batch.export_quant(self.project, out) + batch.export_images(self.project, out))
        self.statusBar().showMessage(f"wrote {len(files)} files to {out}")

    def _show_methods(self):
        text = methods_text(self.project)
        log.info("methods text generated from %s", self.project.path)
        dlg = QDialog(self)
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dlg.setModal(False)
        dlg.setWindowTitle("Methods text (values from the file only)")
        lay = QVBoxLayout(dlg)
        ed = QPlainTextEdit(text)
        lay.addWidget(QLabel("Bracketed blanks are not in the file. Edit freely; nothing here is saved automatically."))
        lay.addWidget(ed)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        copy = bb.addButton("Copy", QDialogButtonBox.ButtonRole.ActionRole)
        copy.clicked.connect(lambda: QApplication.clipboard().setText(ed.toPlainText()))
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        dlg.resize(700, 320)
        self._tool_windows = [w for w in getattr(self, "_tool_windows", []) if w.isVisible()] + [dlg]
        dlg.show()  # non-modal: work continues while the text is open

    # ------------------------------------------------------------- context menus
    def tree_menu(self, item) -> QMenu:
        """Right-click menu of a tree item (built separately so tests can inspect it)."""
        menu = QMenu(self)
        menu.setToolTipsVisible(True)
        node = self.project.find(item.data(0, ROLE_PATH)) if (self.project and item) else None
        if isinstance(node, Field) and node.image is not None:
            menu.addAction("Show image", lambda: self.tree.setCurrentItem(item))
            menu.addAction("Export raw TIFF…", lambda: (self.tree.setCurrentItem(item), self._export_tiff()))
            menu.addAction("Export annotated figure…", lambda: (self.tree.setCurrentItem(item), self._export_micrograph()))
        if isinstance(node, Analysis) and node.is_map:
            menu.addAction("Export map set…", lambda: (self.tree.setCurrentItem(item), self._export_map_set()))
        elif isinstance(node, Analysis) and node.is_line:
            menu.addAction("Export line…", lambda: (self.tree.setCurrentItem(item), self._export_line()))
        if self._selected_analyses():
            menu.addAction("Show spectra of the selection", lambda: self._show_viewer(self._selected_node()))
            menu.addAction("Export spectra CSV + MSA…", self._export_spectrum_data)
        if node is not None:
            menu.addAction("Export metadata…", self._export_selection)
            menu.addSeparator()
            menu.addAction("Copy name", lambda: QApplication.clipboard().setText(item.text(0)))
            menu.addAction("Copy HDF5 path", lambda: QApplication.clipboard().setText(str(item.data(0, ROLE_PATH))))
        menu.addSeparator()
        copy_menu(self.tree, menu)
        return menu

    TREE_OPTIONAL = {1: "Type", 4: "Mag"}  # hidden by default; the rest always shown

    def _tree_hidden(self) -> set[int]:
        v = self._settings.value("tree_hidden_columns", None)
        if v is None:
            return set(self.TREE_OPTIONAL)
        v = [v] if isinstance(v, str) else list(v)
        return {int(x) for x in v if str(x).strip().lstrip("-").isdigit()}

    def _apply_tree_columns(self):
        hidden = self._tree_hidden()
        for c in range(self.tree.columnCount()):
            self.tree.setColumnHidden(c, c in hidden)

    def tree_columns_menu(self) -> QMenu:
        menu = QMenu(self)
        hidden = self._tree_hidden()
        for c in range(1, self.tree.columnCount()):
            a = menu.addAction(self.tree.headerItem().text(c))
            a.setCheckable(True)
            a.setChecked(c not in hidden)
            a.toggled.connect(self._column_toggler(c))
        return menu

    def _toggle_tree_column(self, col: int, on: bool):
        hidden = self._tree_hidden()
        hidden.discard(col) if on else hidden.add(col)
        self._settings.setValue("tree_hidden_columns", [str(c) for c in sorted(hidden)] or ["-1"])
        self._apply_tree_columns()
        self.tree.resizeColumnToContents(col)

    def _tree_menu_at(self, pos):
        item = self.tree.itemAt(pos)
        if item is not None and not item.isSelected():
            self.tree.setCurrentItem(item)
        self.tree_menu(item).exec(self.tree.viewport().mapToGlobal(pos))

    def canvas_menu(self) -> QMenu:
        menu = QMenu(self)
        menu.setToolTipsVisible(True)
        if self._map_an is not None:
            menu.addAction("Whole-map spectrum", self._map_whole)
            menu.addAction("Export spectrum (CSV + MSA)…", self._export_view_spectrum)
            menu.addAction("Export map set…", self._export_map_set)
        elif self._line_an is not None:
            menu.addAction("Line sum spectrum", lambda: self.line_panel.set_point(None))
            menu.addAction("Export spectrum (CSV + MSA)…", self._export_view_spectrum)
            menu.addAction("Export line…", self._export_line)
        elif self._field is not None:
            menu.addAction("Export figure…", self._export_micrograph)
            menu.addAction("Export raw TIFF…", self._export_tiff)
            menu.addAction("Crop to zoom", self._crop_to_view)
        elif self._spectra:
            menu.addAction("Export figure…", self._export_spectrum_figure)
            menu.addAction("Export spectra CSV + MSA…", self._export_spectrum_data)
        menu.addAction("Copy view as image", self._copy_view)
        menu.addAction("Reset zoom", lambda: self.mpl_toolbar.home())
        return menu

    def _canvas_menu_at(self, pos):
        self.canvas_menu().exec(self.canvas.mapToGlobal(pos))

    def _copy_view(self):
        QApplication.clipboard().setPixmap(self.canvas.grab())
        self.statusBar().showMessage("view copied to the clipboard (screen copy; use Export for the figure files)", 6000)

    # ------------------------------------------------------------------- help
    def _open_config_dir(self):
        from ..config import user_dir
        d = user_dir()
        d.mkdir(parents=True, exist_ok=True)
        if not open_folder(d):
            self.statusBar().showMessage(f"could not open the folder: {d}", 10000)

    def shortcuts_text(self, platform: str | None = None) -> str:
        """Help > Keyboard shortcuts: every action with a shortcut, keys as this platform writes them (⌘ on macOS)."""
        rows = [(a.text().replace("&", ""), key_text(a.shortcut(), platform)) for a in self.findChildren(QAction)
                if not a.shortcut().isEmpty()]
        rows.sort(key=lambda r: r[1])
        return "\n".join(f"{k:<14}{t}" for t, k in rows)

    def _show_shortcuts(self):
        box = QMessageBox(self)
        box.setWindowTitle("Keyboard shortcuts")
        box.setText(f"<pre>{self.shortcuts_text()}</pre>The mouse wheel scrolls the side panels and never changes a "
                    f"value: type it, use the arrows, or the Up/Down keys.")
        box.setModal(False)
        box.show()

    def _show_about(self):
        import h5py
        import matplotlib
        import PySide6
        try:
            import xraylib
            xl = xraylib.__version__
        except Exception:  # noqa: BLE001
            xl = "?"
        QMessageBox.about(self, f"About {APP_NAME}",
                          f"<h3>{APP_NAME} {__version__}</h3>"
                          f"<p>Browse, process and export EDAX APEX <code>.edaxh5</code> SEM-EDS projects. "
                          f"Raw files are opened read-only.</p>"
                          f"<p>Sami Soudani, MIT licence.</p>"
                          f"<p>Line energies and atomic weights: xraylib {xl}. "
                          f"h5py {h5py.__version__}, matplotlib {matplotlib.__version__}, PySide6 {PySide6.__version__}.</p>")
