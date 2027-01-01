"""Main window: Project navigator (left), document tabs (centre), Elements panel (right), Details (bottom, hidden
until asked for: View > Details panel, Ctrl+3).

The centre holds one tab per opened item: a field (image with its analyses), a spectrum map (map explorer), a line
scan, or spectra (one or many, overlaid). Clicking in the navigator opens a preview tab that the next click replaces;
working in a tab (or double-clicking) keeps it. The Elements panel is shared: marking an element draws its lines on
every spectrum, adds its map to every map view and its profile to every line scan.

House style: sami-desktop-gui skill (Fusion + full palette, scannable menus, right-click menus, wheel-safe fields,
non-modal read-only windows, remembered window state, drag-and-drop).
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QAction, QActionGroup, QColor, QGuiApplication, QKeySequence
from PySide6.QtWidgets import (QApplication, QDialog, QDialogButtonBox, QDockWidget, QFileDialog, QHBoxLayout,
                               QLabel, QListWidget, QListWidgetItem, QMainWindow, QMenu, QMessageBox, QPlainTextEdit,
                               QProgressBar, QPushButton, QScrollArea, QSizePolicy, QStackedWidget, QTabBar,
                               QTabWidget, QToolButton, QVBoxLayout, QWidget)

from .. import APP_NAME, __version__
from ..core.metadata import methods_text
from ..export.metadata import export_metadata, write_analysis_json
from ..export.paths import default_output_dir, safe_name
from ..io import open_project
from ..io.elements import symbol
from ..io.model import Analysis, Field, Project, Specimen
from . import names, theme
from .details import DetailsPanel, QtLogHandler
from .elements_panel import (ElementSet, ElementsPanel, file_marks, remove_set, save_set, saved_sets,
                             store_file_marks)
from .jobs import Jobs
from .navigator import Navigator
from .shortcuts import key_text, native_text
from .views.base import DocumentView
from .widgets import copy_menu, install_no_wheel, open_folder, settings

log = logging.getLogger("edspresso.gui")

MANY_FILES = 12  # a folder with more projects than this is opened only after a question
LINES_MARGIN_KEV = 0.4  # room left on each side of an element's lines by "Show the lines of ..."


def xlines_min_overvoltage() -> float:
    from ..core import lines as xlines
    return xlines.MIN_OVERVOLTAGE
MAX_RECENT = 10
MIN_SIZE = (1200, 760)
WIDE_PX = 1450  # narrower windows: Elements tabbed with Project (left) by default
NAV_PX = 240  # width of the Project panel in the default layout
NAV_USABLE_PX = 160  # narrower, the Project panel shows no name whole: it is widened again when there is room
EMPTY_HINT = "Open an .edaxh5 file: File > Open (Ctrl+O), or drop it on this window"
COMPARE_KEY = "compare"


def menu_actions(widget) -> list[QAction]:
    """Every action of a menu bar or menu, submenus (and their own menu actions) included."""
    out = []
    for a in widget.actions():
        out.append(a)
        if a.menu() is not None:
            out += menu_actions(a.menu())
    return out


def show_menus(widget) -> None:
    """Fill every menu of a menu bar or menu that is filled when shown (`aboutToShow`), each submenu after its
    parent. A menu that fills itself again deletes the entries it had: its entries are asked for after its fill and
    nothing is kept across one (a list made before would hold deleted entries where the system has already shown
    the menu, as macOS 26 does at start)."""
    for a in list(widget.actions()):
        m = a.menu()
        if m is not None:
            m.aboutToShow.emit()
            show_menus(m)


QUICK_START = """<h3>EDSPRESSO in one minute</h3>
<p><b>Open</b> one or more .edaxh5 files (File &gt; Open, or drop them on the window). Their data are never modified;
only Rename (right-click an item of the Project panel, or F2) writes into a file: the new name, with the original
one kept.</p>
<p><b>Click</b> an item on the left to look at it: a field shows its image with every analysis outlined (click an
outline to open it); a map opens the map explorer; a line scan its profiles; an area or spot its spectrum.
<b>Ctrl/Shift-click</b> several analyses to overlay their spectra. A click opens a preview tab; working in it, or a
double-click, keeps it.</p>
<p><b>Identify elements</b>: click a peak in any spectrum. The Elements panel lists the lines within one detector
FWHM. Click a candidate, or a cell of the periodic table, to mark or unmark it: its lines appear on every spectrum,
its map in every map view, its profile in every line scan. <b>Right-click</b> an element for its colour.</p>
<p><b>Spectra</b>: drag to zoom, wheel to zoom, Shift + drag for an energy window, double-click for everything.
<b>Maps</b>: Grid / Single / RGB; Pick, Box, Lasso or Line give the spectrum of a pixel or a region, or a profile.
<b>→ Compare</b> collects spectra from anywhere into one tab.</p>
<p><b>Export</b> (Ctrl+E, or right-click the part you want) shows the exact figure it will write, with its options:
labels, colours, parts, scale bar. Metadata and checks: View &gt; Details panel (Ctrl+3). Everything else: Help &gt;
User manual (F1).</p>
"""


class MainWindow(QMainWindow):
    """Also the workspace the views talk to (elements, jobs, compare, open, export, file dialogs)."""

    def __init__(self):
        super().__init__()
        self.projects: list[Project] = []
        self.setWindowTitle("")  # Qt appends " - EDSPRESSO"; the title itself is the active file
        self.setMinimumSize(*MIN_SIZE)
        self.resize(1500, 940)
        self.setAcceptDrops(True)
        self.setDockNestingEnabled(True)
        app = QApplication.instance()
        self._settings = settings()
        if not theme.applied():
            theme.apply(app, self._settings.value("scheme", "system"), self._settings.value("text_size", "normal"))
        install_no_wheel(app)
        self._tool_windows: list = []
        self._auto_results: dict[str, object] = {}  # view key -> the last Auto ID result of that view
        self._app_only_told: set[Path] = set()  # files whose renames stay in the app: said in a box once each

        self.elements = ElementSet(self)
        self.jobs = Jobs(self)

        # centre: start page / documents
        self.docs = QTabWidget()
        self.docs.setObjectName("documents")
        self.docs.setDocumentMode(True)
        self.docs.setTabsClosable(False)  # own close buttons (quiet, themed): see _add_view
        self.docs.setMovable(True)
        self.docs.currentChanged.connect(self._tab_changed)
        self.docs.tabBar().tabBarDoubleClicked.connect(self._pin_index)
        self.docs.tabBar().setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.docs.tabBar().customContextMenuRequested.connect(self._tab_menu)
        self._preview: DocumentView | None = None
        self.start = self._start_page()
        self.stack = QStackedWidget()
        self.stack.addWidget(self.start)
        self.stack.addWidget(self.docs)
        self.setCentralWidget(self.stack)

        # docks
        self.navigator = Navigator()
        self.navigator.open_requested.connect(self.open_node)
        self.navigator.current_changed.connect(self._navigator_current)
        self.navigator.context_requested.connect(self._navigator_menu)
        self.navigator.rename_requested.connect(self._ask_rename)
        self.nav_dock = self._dock("Project", "nav_dock", self.navigator, Qt.DockWidgetArea.LeftDockWidgetArea)
        self.elements_panel = ElementsPanel(self.elements)
        self.elements_panel.mark_all_requested.connect(self._mark_edax)
        self.elements_panel.auto_id_requested.connect(self.auto_id)
        self.elements_panel.auto_report_requested.connect(self._show_auto_report)
        self.elements_panel.lines_requested.connect(self._show_lines)
        el_scroll = QScrollArea()
        el_scroll.setWidgetResizable(True)
        el_scroll.setWidget(self.elements_panel)
        el_scroll.setMinimumWidth(self.elements_panel.minimumSizeHint().width() + 20)
        self.el_dock = self._dock("Elements", "elements_dock", el_scroll, Qt.DockWidgetArea.RightDockWidgetArea)
        self.details = DetailsPanel()
        self.details.jobs = self.jobs
        self.details.quant.export_requested.connect(self._export_quant)
        self.details.quant.valences_requested.connect(self._edit_valences)
        self.det_dock = self._dock("Details", "details_dock", self.details, Qt.DockWidgetArea.BottomDockWidgetArea)
        # the side docks run the full height; Details sits under the documents only
        self.setCorner(Qt.Corner.BottomLeftCorner, Qt.DockWidgetArea.LeftDockWidgetArea)
        self.setCorner(Qt.Corner.BottomRightCorner, Qt.DockWidgetArea.RightDockWidgetArea)
        self._default_layout_pending = False

        # log into the Details dock
        self._log_handler = QtLogHandler()
        self._log_handler.bridge.message.connect(self.details.log_view.appendPlainText)
        logging.getLogger("edspresso").addHandler(self._log_handler)
        logging.getLogger("edspresso").setLevel(logging.INFO)

        # status bar: readout + background work
        self.readout = QLabel("")
        self.readout.setObjectName("cursor_readout")
        self.readout.setFont(theme.mono_font())
        self.readout.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.readout.setToolTip("Value under the mouse: stored counts or stored pixel values, never a display value")
        self.statusBar().addWidget(self.readout, 1)
        self.progress = QProgressBar()
        self.progress.setMaximumWidth(160)
        self.progress.setRange(0, 100)
        self.progress.setTextVisible(False)
        self.progress.setToolTip("Background work (a pass over a spectrum cube)")
        self.progress_label = QLabel("")
        self.progress_label.setObjectName("muted")
        self.cancel_button = QToolButton()
        self.cancel_button.setText("Cancel")
        self.cancel_button.setToolTip("Stop the background work")
        self.cancel_button.clicked.connect(lambda: self.jobs.cancel_all(0.2))
        for w in (self.progress_label, self.progress, self.cancel_button):
            self.statusBar().addPermanentWidget(w)
            w.hide()
        self.jobs.activity.connect(self._activity)

        self.elements.changed.connect(self._elements_changed)
        self.elements.preview_changed.connect(self._preview_changed)
        self._build_actions()
        self._restore_state()
        self._update_actions()
        self.statusBar().showMessage(native_text(EMPTY_HINT), 8000)

    # ================================================================== layout pieces
    def _dock(self, title, name, widget, area) -> QDockWidget:
        d = QDockWidget(title, self)
        d.setObjectName(name)
        d.setWidget(widget)
        d.setFeatures(QDockWidget.DockWidgetFeature.DockWidgetClosable | QDockWidget.DockWidgetFeature.DockWidgetMovable
                      | QDockWidget.DockWidgetFeature.DockWidgetFloatable)
        self.addDockWidget(area, d)
        return d

    def _start_page(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.addStretch(2)
        title = QLabel(f"<h2>{APP_NAME}</h2>")
        title.setAlignment(Qt.AlignmentFlag.AlignCenter)
        lay.addWidget(title)
        hint = QLabel(native_text(EMPTY_HINT))
        hint.setObjectName("empty_hint")
        hint.setAlignment(Qt.AlignmentFlag.AlignCenter)
        hint.setWordWrap(True)
        lay.addWidget(hint)
        row = QHBoxLayout()
        row.addStretch(1)
        b = QPushButton("Open…")
        b.setToolTip("Open an EDAX APEX project (.edaxh5), read-only")
        b.clicked.connect(self._open_dialog)
        row.addWidget(b)
        q = QPushButton("Quick start")
        q.setToolTip("How to use EDSPRESSO, in one minute")
        q.clicked.connect(self._show_quick_start)
        row.addWidget(q)
        man = QPushButton("User manual")
        man.setToolTip("Every view, tool and export option explained (F1)")
        man.clicked.connect(self.show_manual)
        row.addWidget(man)
        row.addStretch(1)
        lay.addLayout(row)
        rec = QLabel("Recent files")
        rec.setObjectName("section")
        rec.setAlignment(Qt.AlignmentFlag.AlignCenter)
        lay.addWidget(rec)
        self.start_recent = QListWidget()
        self.start_recent.setMaximumWidth(560)
        self.start_recent.setMaximumHeight(220)
        self.start_recent.setToolTip("Click to open")
        self.start_recent.itemClicked.connect(lambda it: self.open_file(Path(it.data(Qt.ItemDataRole.UserRole))))
        row2 = QHBoxLayout()
        row2.addStretch(1)
        row2.addWidget(self.start_recent, 3)
        row2.addStretch(1)
        lay.addLayout(row2)
        lay.addStretch(3)
        return w

    # ================================================================== actions
    @staticmethod
    def _call(fn, *args):
        def slot(*_):
            fn(*args)
        return slot

    def _act(self, menu, text, slot, tip, shortcut=None, role=QAction.MenuRole.NoRole):
        a = QAction(text, self)
        a.triggered.connect(slot)
        a.setToolTip(tip)
        a.setStatusTip(tip)
        if shortcut:
            a.setShortcut(QKeySequence(shortcut))
        a.setMenuRole(role)
        menu.addAction(a)
        return a

    def _build_actions(self):
        mb = self.menuBar()
        m = mb.addMenu("&File")
        m.setToolTipsVisible(True)
        self.act_open = self._act(m, "Open…", self._open_dialog, "Open EDAX APEX projects (.edaxh5), read-only", "Ctrl+O")
        self._act(m, "Open folder…", self._open_folder_dialog,
                  "Open every EDAX APEX project (.edaxh5) of a folder (its sub-folders are not searched)",
                  "Ctrl+Shift+O")
        self.recent_menu = m.addMenu("Open recent")
        self.act_close_file = self._act(m, "Close file", self._close_current_file, "Close the file of the active tab")
        m.addSeparator()
        self.act_export_fig = self._act(m, "Export figure…", self._export_current,
                                        "The active view as a figure, with a live preview", "Ctrl+E")
        self.act_export_data = self._act(m, "Export data of the view…", self._export_current_data,
                                         "The numbers behind the active view (CSV, MSA, TIFF)")
        ex = m.addMenu("Export project")
        ex.setToolTipsVisible(True)
        self.act_export_everything = self._act(ex, "Everything…", self._export_everything,
                                               "Metadata, spectra (CSV + MSA), quant tables and images of the whole "
                                               "file, into one folder", "Ctrl+Shift+E")
        self.act_export_meta = self._act(ex, "Metadata…", self._export_project_metadata,
                                         "Summary CSV + one JSON file per analysis")
        m.addSeparator()
        self.act_quit = self._act(m, "Quit", self.close, f"Close {APP_NAME}", "Ctrl+Q", QAction.MenuRole.QuitRole)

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
        for dock, short, text, tip in (
                (self.nav_dock, "Ctrl+1", "Project panel", "The files and their fields and analyses"),
                (self.el_dock, "Ctrl+2", "Elements panel", "Periodic table, marked elements, peak identification"),
                (self.det_dock, "Ctrl+3", "Details panel", "Metadata, quant table, checks and the log of the active "
                                                           "item (hidden by default)")):
            a = dock.toggleViewAction()
            a.setText(text)
            a.setToolTip(tip)
            a.setStatusTip(tip)
            a.setShortcut(QKeySequence(short))
            a.setMenuRole(QAction.MenuRole.NoRole)
            v.addAction(a)
        self._act(v, "Reset layout", self._reset_layout, "Default panel sizes and positions")
        v.addSeparator()
        self._act(v, "Next analysis", self._call(self._step_analysis, 1),
                  "Open the next analysis of the Project panel", "Alt+Down")
        self._act(v, "Previous analysis", self._call(self._step_analysis, -1),
                  "Open the previous analysis of the Project panel", "Alt+Up")
        self.act_close_tab = self._act(v, "Close tab", self._close_current_tab, "Close the active tab", "Ctrl+W")
        self._act(v, "Close all tabs", self._close_all_tabs, "Close every tab")

        t = mb.addMenu("&Tools")
        t.setToolTipsVisible(True)
        self.act_compare = self._act(t, "Compare spectra", self.show_compare,
                                     "The Compare tab: spectra sent from anywhere (→ Compare), overlaid, with their "
                                     "net intensities", "Ctrl+K")
        self.act_methods = self._act(t, "Methods text…", self._show_methods,
                                     "A methods paragraph written from the file's values only", "Ctrl+M")
        self.act_overview = self._act(t, "Project overview…", self._show_overview,
                                      "Every analysis of the file in one table: beam energy, live time, counts, "
                                      "count rate; double-click a row to open it")
        t.addSeparator()
        self.act_auto_id = self._act(t, "Auto ID: find the elements", self.auto_id,
                                     "Find the elements whose lines explain the peaks of the active view and mark "
                                     "them (also the Auto ID button of the Elements panel)", "Ctrl+I")
        self._act(t, "Mark elements by symbol…", self.elements_panel._type_symbols,
                  "Type element symbols to mark (e.g. Si Na O Fe)")
        self.sets_menu = t.addMenu("Element sets")
        self.sets_menu.setToolTipsVisible(True)
        self.sets_menu.aboutToShow.connect(self._fill_sets_menu)
        self.act_undo_marks = self._act(t, "Undo marking", self.elements.undo,
                                        "Back to the elements marked before the last change (a click, Auto ID, EDAX "
                                        "set, Clear)", "Ctrl+Z")
        self.act_redo_marks = self._act(t, "Redo marking", self.elements.redo, "Forward again", "Ctrl+Shift+Z")
        self.act_beam = self._act(t, "Beam energy check…", self._show_beam_check,
                                  "Which lines of the marked elements the beam energy of the active view excites, "
                                  "and how well (overvoltage)")
        t.addSeparator()
        self._act(t, "Oxide valences…", self._edit_valences, "Valences used to write elements as oxides")
        t.addSeparator()
        self._act(t, "Open settings folder", self._open_config_dir,
                  "Folder holding your plot style, valences and window settings")

        hm = mb.addMenu("&Help")
        hm.setToolTipsVisible(True)
        self._act(hm, "User manual", self.show_manual, "Every view, tool and export option explained", "F1")
        self._act(hm, "Quick start", self._show_quick_start, "How to use EDSPRESSO, in one minute")
        self._act(hm, "Keyboard shortcuts", self._show_shortcuts, "Every keyboard shortcut")
        self.act_about = self._act(hm, f"About {APP_NAME}", self._show_about, "Version, author, licence and libraries",
                                   role=QAction.MenuRole.AboutRole)

        tb = self.addToolBar("Main")
        tb.setObjectName("main_toolbar")
        tb.setMovable(False)
        tb.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        for a, short in ((self.act_open, "Open"), (self.act_compare, "Compare"), (self.act_export_fig, "Export figure"),
                         (self.act_methods, "Methods text")):
            mirror = QAction(short, self)
            mirror.setToolTip(f"{a.toolTip()} ({key_text(a.shortcut())})" if not a.shortcut().isEmpty() else a.toolTip())
            mirror.triggered.connect(a.trigger)
            a.changed.connect(self._mirror(a, mirror))
            mirror.setEnabled(a.isEnabled())
            tb.addAction(mirror)
        self._refresh_recent()
        for a in menu_actions(self.menuBar()):
            if a.menuRole() == QAction.MenuRole.TextHeuristicRole:
                a.setMenuRole(QAction.MenuRole.NoRole)

    @staticmethod
    def _mirror(src, dst):
        def slot(*_):
            dst.setEnabled(src.isEnabled())
            dst.setToolTip(src.toolTip())
        return slot

    def _update_actions(self):
        v = self.current_view()
        has_p = bool(self.projects)
        for a, ok, why in ((self.act_export_fig, v is not None, "open a view first"),
                           (self.act_export_data, v is not None and hasattr(v, "export_data"), "open a view first"),
                           (self.act_export_everything, has_p, "open a file first"),
                           (self.act_export_meta, has_p, "open a file first"),
                           (self.act_methods, has_p, "open a file first"),
                           (self.act_overview, has_p, "open a file first"),
                           (self.act_undo_marks, self.elements.can_undo(), "no earlier marking"),
                           (self.act_redo_marks, self.elements.can_redo(), "nothing undone"),
                           (self.act_beam, bool(self.elements.zs) and v is not None and bool(v.beam_kev()),
                            "mark elements and open a view first"),
                           (self.act_auto_id, v is not None and v.auto_id_source() is not None,
                            "open a spectrum, a map or a line scan first"),
                           (self.act_close_file, has_p, "no file is open"),
                           (self.act_close_tab, v is not None, "no tab is open")):
            a.setEnabled(ok)
            base = a.statusTip()
            a.setToolTip(base if ok else f"Not available: {why}")

    # ================================================================== window state
    def _restore_state(self):
        st = self._settings
        geo = st.value("geometry")
        if geo is not None:
            self.restoreGeometry(geo)
        else:
            self._fit_to_screen()
        state = st.value("window_state_v3")
        if state is None or not self.restoreState(state):
            self._reset_layout()
            self._default_layout_pending = True  # sizes again once the window has its real size
        for g, key, default in ((self._scheme_group, "scheme", "system"), (self._size_group, "text_size", "normal")):
            val = st.value(key, default)
            for a in g.actions():
                a.setChecked(a.data() == val)

    def showEvent(self, event):
        super().showEvent(event)
        if self._default_layout_pending:
            self._default_layout_pending = False
            QTimer.singleShot(0, self._reset_layout)
        else:  # a layout saved while the window was small
            QTimer.singleShot(0, self._widen_project)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if event.size().width() > event.oldSize().width() > 0:
            QTimer.singleShot(0, self._widen_project)  # once the docks have their new sizes

    def _widen_project(self):
        """Give the Project panel its default width back when it is too narrow to show a name and the views have
        the room to spare. A window made small squeezes the panel to its minimum; Qt then keeps a dock at that
        size and gives all new room to the views, so the panel stayed unreadable until its edge was dragged."""
        d = self.nav_dock
        if not d.isVisible() or d.isFloating() or d.width() >= NAV_USABLE_PX:
            return
        if self.dockWidgetArea(d) not in (Qt.DockWidgetArea.LeftDockWidgetArea, Qt.DockWidgetArea.RightDockWidgetArea):
            return
        centre = self.centralWidget()
        spare = centre.width() - max(centre.minimumWidth(), centre.minimumSizeHint().width())
        if spare >= NAV_PX - d.width():
            self.resizeDocks([d], [NAV_PX], Qt.Orientation.Horizontal)

    def _fit_to_screen(self):
        scr = QGuiApplication.primaryScreen()
        if scr is None:
            return
        av = scr.availableGeometry()
        w, h = min(1600, av.width() - 40), min(980, av.height() - 40)
        self.resize(max(w, MIN_SIZE[0]), max(h, MIN_SIZE[1]))
        self.move(av.x() + (av.width() - self.width()) // 2, av.y() + (av.height() - self.height()) // 2)

    def _save_state(self):
        st = self._settings
        st.setValue("geometry", self.saveGeometry())
        st.setValue("window_state_v3", self.saveState())
        st.sync()

    def _reset_layout(self):
        """Default docks: Project left, Elements right, Details below but hidden (opt-in: View > Details panel). On a
        window narrower than WIDE_PX the Elements panel shares the left side with Project (tabs) so the maps and
        spectra keep most of the width."""
        # side by side only when both docks leave the data at least 55 % of the window (macOS fonts make the periodic
        # table wider than on Windows: there a 1500 px window is too narrow for it)
        el_min = self.el_dock.widget().minimumWidth()
        wide = self.width() >= WIDE_PX and self.width() - (NAV_PX + el_min + 24) >= 0.55 * self.width()
        for d, area in ((self.nav_dock, Qt.DockWidgetArea.LeftDockWidgetArea),
                        (self.el_dock, Qt.DockWidgetArea.RightDockWidgetArea if wide
                         else Qt.DockWidgetArea.LeftDockWidgetArea),
                        (self.det_dock, Qt.DockWidgetArea.BottomDockWidgetArea)):
            d.setFloating(False)
            self.addDockWidget(area, d)
            d.show()
        if wide:
            self.resizeDocks([self.nav_dock, self.el_dock], [NAV_PX, max(380, el_min + 8)], Qt.Orientation.Horizontal)
        else:
            self.tabifyDockWidget(self.nav_dock, self.el_dock)
            self.nav_dock.raise_()
            self.resizeDocks([self.nav_dock], [self.el_dock.widget().minimumWidth() + 8], Qt.Orientation.Horizontal)
        self.resizeDocks([self.det_dock], [170], Qt.Orientation.Vertical)
        self.det_dock.hide()  # opt-in: metadata, quant, checks and the log are one shortcut away (Ctrl+3)

    def set_scheme(self, scheme: str):
        self._settings.setValue("scheme", scheme)
        self._restyle()

    def set_text_size(self, size: str):
        self._settings.setValue("text_size", size)
        self._restyle()

    def _restyle(self):
        theme.apply(QApplication.instance(), self._settings.value("scheme", "system"),
                    self._settings.value("text_size", "normal"))
        self.readout.setFont(theme.mono_font())
        self.details.restyle()
        self.navigator.restyle()
        self.elements_panel.restyle()
        self.el_dock.widget().setMinimumWidth(self.elements_panel.minimumSizeHint().width() + 20)
        for v in self.views():
            v.restyle()
        self._style_tabs()
        log.info("appearance: %s, text %s", theme.tokens().name, self._settings.value("text_size", "normal"))

    # ================================================================== recent files, drag and drop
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
        self.start_recent.clear()
        for p in items:
            a = self.recent_menu.addAction(Path(p).name)
            a.setToolTip(p)
            a.setStatusTip(p)
            a.setEnabled(Path(p).is_file())
            a.triggered.connect(self._call(self.open_file, Path(p)))
            it = QListWidgetItem(f"{Path(p).name}    {Path(p).parent}")
            it.setData(Qt.ItemDataRole.UserRole, p)
            it.setToolTip(p)
            if not Path(p).is_file():
                it.setFlags(Qt.ItemFlag.NoItemFlags)
            self.start_recent.addItem(it)
        if items:
            self.recent_menu.addSeparator()
            self.recent_menu.addAction("Clear list", lambda: (self._settings.setValue("recent", []),
                                                              self._refresh_recent()))
        else:
            it = QListWidgetItem("No recent file yet")
            it.setFlags(Qt.ItemFlag.NoItemFlags)
            self.start_recent.addItem(it)
        for a in self.recent_menu.actions():
            a.setMenuRole(QAction.MenuRole.NoRole)
        self.recent_menu.setEnabled(bool(items))

    def dragEnterEvent(self, event):
        urls = event.mimeData().urls() if event.mimeData().hasUrls() else []
        if any(u.toLocalFile().lower().endswith(".edaxh5") or Path(u.toLocalFile()).is_dir() for u in urls):
            event.acceptProposedAction()

    def dropEvent(self, event):
        hit = False
        for u in event.mimeData().urls():
            if u.toLocalFile().lower().endswith(".edaxh5"):
                self.open_file(Path(u.toLocalFile()))
                hit = True
            elif Path(u.toLocalFile()).is_dir():
                self.open_folder(Path(u.toLocalFile()))
                hit = True
        if hit:
            event.acceptProposedAction()

    # ================================================================== files
    def _open_dialog(self):
        paths, _ = QFileDialog.getOpenFileNames(self, "Open EDAX APEX projects", self._settings.value("last_dir", ""),
                                                "EDAX APEX (*.edaxh5);;All files (*)")
        for p in paths:
            self.open_file(Path(p))

    def _open_folder_dialog(self):
        d = QFileDialog.getExistingDirectory(self, "Open every EDAX APEX project of a folder",
                                             self._settings.value("last_dir", ""))
        if d:
            self.open_folder(Path(d))

    def open_folder(self, folder: Path) -> int:
        """Open every .edaxh5 file of a folder (not its sub-folders), in name order. Returns how many it holds.
        Above MANY_FILES the user is asked first: each file adds its tree to the Project panel."""
        files = sorted(p for p in Path(folder).iterdir() if p.is_file() and p.suffix.lower() == ".edaxh5")
        if not files:
            self.statusBar().showMessage(f"no .edaxh5 file in {folder} (sub-folders are not searched)", 8000)
            return 0
        if len(files) > MANY_FILES and QMessageBox.question(
                self, APP_NAME, f"{folder.name} holds {len(files)} EDAX APEX projects. Open them all?"
        ) != QMessageBox.StandardButton.Yes:
            return len(files)
        for p in files:
            self.open_file(p)
        self.statusBar().showMessage(f"opened {len(files)} file(s) of {folder}", 8000)
        return len(files)

    def _step_analysis(self, direction: int):
        self.nav_dock.show()
        if not self.navigator.step(direction):
            self.statusBar().showMessage("no next analysis" if direction > 0 else "no previous analysis", 4000)

    @property
    def project(self) -> Project | None:
        """The file of the active tab, else the last opened file."""
        v = self.current_view()
        if v is not None and v.project in self.projects:
            return v.project
        return self.projects[-1] if self.projects else None

    def open_file(self, path: Path):
        path = Path(path)
        for p in self.projects:
            if p.path.resolve() == path.resolve():
                self.navigator.select(p, p, open_now=False)
                self.statusBar().showMessage(f"{path.name} is already open", 5000)
                return
        try:
            project = open_project(path)
        except Exception as exc:  # noqa: BLE001  shown to the user, never a traceback
            log.error("could not open %s: %s", path, exc)
            QMessageBox.warning(self, APP_NAME, f"Could not open {path.name}.\n\n{exc}\n\n{path}")
            return
        names.apply(project)  # the names an earlier session kept in the app (the file could not be written)
        self.projects.append(project)
        self.navigator.add_project(project)
        self._add_recent(project.path)
        self.stack.setCurrentWidget(self.docs)
        self.setWindowTitle(project.path.name)
        self.details.show_nodes(project, [project])
        self._update_actions()
        self.statusBar().showMessage(f"opened {project.path} (read-only)", 8000)
        # show something straight away: the first field with an image
        first = next((f for _, f in project.iter_fields() if f.image_shape is not None), None)
        if first is not None:
            self.navigator.select(project, first, open_now=True)

    def close_file(self, project: Project):
        for i in reversed(range(self.docs.count())):
            v = self.docs.widget(i)
            if v.project is project:
                self.close_tab(i)
        cmp_ = self.find_view(COMPARE_KEY)
        if cmp_ is not None:
            for j in reversed(range(len(cmp_.entries))):
                if str(project.path) in cmp_.entries[j].spectrum.source:
                    cmp_.remove_entry(j)
        self.navigator.remove_project(project)
        self.projects = [p for p in self.projects if p is not project]
        project.close()
        if not self.projects and self.docs.count() == 0:
            self.stack.setCurrentWidget(self.start)
        self._update_actions()

    def _close_current_file(self):
        p = self.project
        if p is not None:
            self.close_file(p)

    def closeEvent(self, event):
        self._save_state()
        self.jobs.cancel_all()
        for v in self.views():
            v.shutdown()
        for p in self.projects:
            p.close()
        logging.getLogger("edspresso").removeHandler(self._log_handler)
        super().closeEvent(event)

    # ================================================================== views and tabs
    def views(self) -> list[DocumentView]:
        return [self.docs.widget(i) for i in range(self.docs.count())]

    def current_view(self) -> DocumentView | None:
        w = self.docs.currentWidget()
        return w if isinstance(w, DocumentView) else None

    def find_view(self, key: str) -> DocumentView | None:
        return next((v for v in self.views() if v.key() == key), None)

    def _make_view(self, project: Project, node) -> DocumentView | None:
        from .views.field import FieldView
        from .views.line import LineView
        from .views.map import MapView
        from .views.spectra import SpectraView
        if isinstance(node, list):
            ans = [a for a in node if a.spectrum is not None]
            if not ans:
                return None
            key = "spectra:" + str(project.path) + "::" + "|".join(a.h5path for a in ans)
            return SpectraView(self, project, [a.spectrum for a in ans], key)
        if isinstance(node, Field):
            if node.image_shape is None:
                ans = [a for a in node.analyses if a.spectrum is not None]
                return self._make_view(project, ans) if ans else None
            return FieldView(self, project, node)
        if isinstance(node, Analysis):
            if node.is_map and node.map_data is not None:
                return MapView(self, project, node)
            if node.is_line and node.line_data is not None:
                fld = next((f for _, f, a in project.iter_analyses() if a is node), None)
                return LineView(self, project, node, fld)
            if node.spectrum is not None:
                return SpectraView(self, project, [node.spectrum], f"spectra:{project.path}::{node.h5path}")
        return None

    def open_node(self, project: Project, node, pin: bool = False) -> DocumentView | None:
        """Open a field, an analysis or a list of analyses in a tab (the preview tab unless pin)."""
        if isinstance(node, list) and len(node) == 1:
            node = node[0]
        key_guess = None
        if isinstance(node, Field):
            key_guess = f"field:{project.path}::{node.h5path}"
        elif isinstance(node, Analysis):
            key_guess = (f"map:{project.path}::{node.h5path}" if node.is_map else
                         f"line:{project.path}::{node.h5path}" if node.is_line else
                         f"spectra:{project.path}::{node.h5path}")
        elif isinstance(node, list):
            key_guess = "spectra:" + str(project.path) + "::" + "|".join(a.h5path for a in node if a.spectrum)
        existing = self.find_view(key_guess) if key_guess else None
        if existing is not None:
            self.docs.setCurrentWidget(existing)
            if pin:
                self.pin(existing)
            return existing
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            view = self._make_view(project, node)
        except Exception as exc:  # noqa: BLE001  shown to the user, never a traceback
            log.exception("could not open the view")
            QMessageBox.warning(self, APP_NAME, f"Could not show this item:\n{type(exc).__name__}: {exc}")
            return None
        finally:
            QApplication.restoreOverrideCursor()
        if view is None:
            self.statusBar().showMessage("nothing to show for this item (no image, no spectrum)", 6000)
            return None
        self._add_view(view, pin)
        return view

    def _add_view(self, view: DocumentView, pin: bool):
        view.readout.connect(self.readout.setText)
        view.message.connect(lambda t: self.statusBar().showMessage(t, 10000))
        view.context_changed.connect(self._context_from_view)
        view.peak_clicked.connect(self._peak_clicked)
        view.title_changed.connect(self._retitle)
        view.touched.connect(self._touched)
        old = self._preview
        index = None
        if old is not None and not pin and self.docs.indexOf(old) >= 0:
            index = self.docs.indexOf(old)
        if index is not None:
            self.docs.insertTab(index, view, view.title())
            self._remove_view(old)
        else:
            self.docs.addTab(view, view.title())
        close = QToolButton()
        close.setObjectName("tab_close")
        close.setText("✕")
        close.setAutoRaise(True)
        close.setToolTip("Close this tab (Ctrl+W)")
        close.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        close.clicked.connect(lambda *_, v=view: self.close_tab(self.docs.indexOf(v)))
        self.docs.tabBar().setTabButton(self.docs.indexOf(view), QTabBar.ButtonPosition.RightSide, close)
        self._preview = None if pin else view
        self.stack.setCurrentWidget(self.docs)
        self.docs.setCurrentWidget(view)
        self._retitle()
        self._context_from_view()
        self._update_actions()

    def _remove_view(self, view: DocumentView):
        i = self.docs.indexOf(view)
        if i >= 0:
            self.docs.removeTab(i)
        self.jobs.cancel(f"autoid:{view.key()}")
        self._auto_results.pop(view.key(), None)
        view.shutdown()
        if self._preview is view:
            self._preview = None
        view.deleteLater()

    def close_tab(self, index: int):
        v = self.docs.widget(index)
        if v is not None:
            self._remove_view(v)
        if self.docs.count() == 0:
            self.readout.setText("")
            if not self.projects:
                self.stack.setCurrentWidget(self.start)
            self._context_from_view()
        self._update_actions()

    def _close_current_tab(self):
        i = self.docs.currentIndex()
        if i >= 0:
            self.close_tab(i)

    def _close_all_tabs(self):
        for i in reversed(range(self.docs.count())):
            self.close_tab(i)

    def pin(self, view: DocumentView):
        if self._preview is view:
            self._preview = None
            self._style_tabs()

    def _pin_index(self, i):
        v = self.docs.widget(i)
        if v is not None:
            self.pin(v)

    def _touched(self):
        v = self.sender()
        if isinstance(v, DocumentView):
            self.pin(v)

    def _retitle(self):
        self._style_tabs()
        v = self.current_view()
        self.setWindowTitle(v.project.path.name if v is not None and v.project is not None else
                            (self.projects[-1].path.name if self.projects else ""))

    def _style_tabs(self):
        t = theme.tokens()
        bar = self.docs.tabBar()
        for i in range(self.docs.count()):
            v = self.docs.widget(i)
            prev = v is self._preview
            text = v.title()
            bar.setTabText(i, text if len(text) <= 38 else text[:36] + "…")
            bar.setTabToolTip(i, v.tooltip() + ("\n\nPreview: the next item you open replaces it. Work in it, or "
                                                "double-click this tab, to keep it." if prev else ""))
            bar.setTabTextColor(i, QColor(t.muted if prev else t.ink))

    def _tab_changed(self, i):
        v = self.current_view()
        self.readout.setText("")
        self._retitle()
        self._context_from_view()
        self._update_actions()
        if v is not None:
            nodes = v.details_nodes()
            self.details.show_nodes(v.project, nodes)
            if nodes and v.project is not None:  # the project list follows the active tab (nothing opens)
                self.navigator.select(v.project, nodes[0], open_now=False)

    def _tab_menu(self, pos):
        bar = self.docs.tabBar()
        i = bar.tabAt(pos)
        menu = QMenu(self)
        if i >= 0:
            v = self.docs.widget(i)
            if v is self._preview:
                menu.addAction("Keep this tab", lambda: self.pin(v))
            menu.addAction("Close", lambda: self.close_tab(self.docs.indexOf(v)))
            menu.addAction("Close the others", lambda: [self.close_tab(self.docs.indexOf(w)) for w in self.views()
                                                        if w is not v])
        menu.addAction("Close all", self._close_all_tabs)
        menu.exec(bar.mapToGlobal(pos))

    # ================================================================== elements
    def _context_from_view(self):
        v = self.current_view()
        if v is None:
            self.elements_panel.set_context(None, [], None)
            return
        self.elements_panel.set_context(v.beam_kev(), v.edax_zs(), v.fwhm_at(),
                                        auto_id=v.auto_id_source() is not None,
                                        auto_result=self._auto_result_of(v))

    def _auto_result_of(self, v):
        """The last Auto ID result of a view, or None: also when the view no longer shows what was searched (a
        spectrum added to or removed from a list), since "marked, not found" would then speak of spectra that were
        never searched."""
        res, sig = self._auto_results.get(v.key(), (None, None))
        if res is not None and sig is not None and sig != v.auto_id_signature():
            del self._auto_results[v.key()]
            return None
        return res

    def _peak_clicked(self, e: float):
        self.el_dock.show()
        self.el_dock.raise_()  # in front when it shares the side with Project
        self.elements_panel.show_peak(e)

    def _elements_changed(self):
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            for v in self.views():
                v.on_elements_changed()
        finally:
            QApplication.restoreOverrideCursor()
        v = self.current_view()
        if v is not None and v.project in self.projects:  # Tools > Element sets offers them again for this file
            store_file_marks(v.project.path, self.elements.zs)
        self._update_actions()

    def _fill_sets_menu(self):
        """Tools > Element sets: the set marked last with the file of the active view, the sets saved by name,
        save the marked elements, remove a set. Choosing a set marks exactly its elements (Undo marking reverts)."""
        m = self.sets_menu
        m.clear()

        def names_of(zs):
            return " ".join(symbol(z) for z in zs)

        p = self.project
        last = file_marks(p.path) if p is not None else []
        if last and last != self.elements.zs:
            a = m.addAction(f"Marked last with {p.path.name}: {names_of(last)}",
                            self._call(self.elements.set, last))
            a.setToolTip("The elements that were marked the last time a view of this file was active")
            m.addSeparator()
        sets = saved_sets()
        for name, zs in sorted(sets.items()):
            a = m.addAction(f"{name}: {names_of(zs)}", self._call(self.elements.set, zs))
            a.setToolTip("Mark exactly these elements")
        if sets:
            m.addSeparator()
        a = m.addAction("Save the marked elements as…", self._save_set)
        a.setEnabled(bool(self.elements.zs))
        a.setToolTip("Keep the marked elements under a name, for the next sample of the same kind"
                     if self.elements.zs else "Not available: mark elements first")
        if sets:
            rm = m.addMenu("Remove a set")
            for name in sorted(sets):
                rm.addAction(name, self._call(remove_set, name))
        # Filled when shown, so after the pass of `_menus` that gives every entry no role: macOS would move an entry
        # whose text starts like an application-menu one (a set named "Settings ...") out of this menu.
        for a in menu_actions(m):
            a.setMenuRole(QAction.MenuRole.NoRole)

    def _save_set(self):
        from PySide6.QtWidgets import QInputDialog
        name, ok = QInputDialog.getText(self, "Save the marked elements",
                                        "Name of this set (" + " ".join(symbol(z) for z in self.elements.zs) + "):")
        if ok and name.strip():
            save_set(name, self.elements.zs)
            self.statusBar().showMessage(f"saved the element set '{name.strip()}' (Tools > Element sets)", 6000)

    def _show_lines(self, z: int):
        """Zoom the spectrum plots of the active view on the lines of an element (Elements panel, right-click)."""
        from ..core import lines as xlines
        from .plotkit import SpectrumPlot
        v = self.current_view()
        beam = v.beam_kev() if v is not None else None
        plots = [p for p in v.findChildren(SpectrumPlot) if p.isVisible()] if v is not None else []
        es = [ln.energy_kev for ln in xlines.excited_lines(z, beam)] if beam else []
        if not plots or not es:
            self.statusBar().showMessage(f"{symbol(z)}: no spectrum in the active view" if not plots else
                                         f"{symbol(z)}: no line excited at {beam:g} kV", 6000)
            return
        self.elements.add(z)
        for p in plots:
            p.set_x_range(max(0.0, min(es) - LINES_MARGIN_KEV), max(es) + LINES_MARGIN_KEV)

    def _table_window(self, title: str, heads, rows, text: str = "", tips=None, on_open=None, size=(900, 480)):
        """A non-modal window with one read-only table (copy menu) and a line of text under it. rows: lists of cell
        texts; tips: one tooltip per row or None; on_open(row index): called on a double-click."""
        from PySide6.QtWidgets import QHeaderView, QTableWidget, QTableWidgetItem
        from .widgets import enable_copy_menu, wrapping_label
        dlg = QDialog(self)
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dlg.setModal(False)
        dlg.setWindowTitle(title)
        lay = QVBoxLayout(dlg)
        t = QTableWidget(len(rows), len(heads))
        t.setObjectName("tool_table")
        t.setHorizontalHeaderLabels(list(heads))
        t.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        t.setAlternatingRowColors(True)
        t.verticalHeader().setVisible(False)
        for r, cells in enumerate(rows):
            for c, cell in enumerate(cells):
                it = QTableWidgetItem(cell)
                if tips is not None and tips[r]:
                    it.setToolTip(tips[r])
                t.setItem(r, c, it)
        t.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        enable_copy_menu(t)
        if on_open is not None:
            t.cellDoubleClicked.connect(lambda r, _c: on_open(r))
        lay.addWidget(t, 1)
        if text:
            lab = wrapping_label(text, "muted")
            lab.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            lay.addWidget(lab)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        # wide enough for every column, within the screen the main window is on
        need = t.horizontalHeader().length() + t.verticalScrollBar().sizeHint().width() + 48
        room = self.screen().availableGeometry().width() - 80
        dlg.resize(min(max(size[0], need), max(size[0], room)), size[1])
        self._keep_tool_window(dlg)
        dlg.show()
        return dlg

    def _show_beam_check(self):
        from ..core import beam
        v = self.current_view()
        kv = v.beam_kev() if v is not None else None
        if not kv or not self.elements.zs:
            return
        kvs = v.beam_kevs() or [kv]  # a list of spectra can hold several beam energies: one block of rows each
        u_min = xlines_min_overvoltage()
        cells, text = [], []
        for k in kvs:
            rows = beam.check(self.elements.zs, k)
            cells += [[f"{k:g}", r.name, f"{r.energy_kev:.3f}", f"{r.edge_kev:.3f}", f"{r.overvoltage:.2f}",
                       f"{r.kv_for_min:.1f}", ("! " if r.used and r.status == beam.WEAK else "") + r.words]
                      for r in rows]
            text += beam.summary(rows, k)
        self._table_window(
            "Beam energy check: " + ", ".join(f"{k:g}" for k in kvs) + f" kV ({v.title()})",
            ["Beam (kV)", "Line", "Energy (keV)", "Edge (keV)", "U", f"kV for U = {u_min:g}", "At this beam energy"],
            cells,
            " ".join(text) + f" U = beam energy / edge energy of the line's shell; below 1 the line is not excited, "
            f"and the app prefers a line with U of {u_min:g} or more.", size=(860, 460))

    def _show_overview(self):
        from ..core import overview
        p = self.project
        if p is None:
            return
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            rows = overview.rows(p)
        finally:
            QApplication.restoreOverrideCursor()
        log.info("project overview of %s: %d analyses", p.path, len(rows))
        zs = [z for z in self.elements.zs]
        n0 = len(overview.COLUMNS)
        dlg = self._table_window(
            f"Project overview: {p.path.name}", list(overview.COLUMNS) + [f"{symbol(z)} (cps)" for z in zs],
            [r.cells() + ["…"] * len(zs) for r in rows],
            f"{len(rows)} analyses with a spectrum (a map or a line scan: its sum spectrum). Beam energies: "
            f"{overview.beam_energies(rows) or 'none'}. Values as the file records them; double-click a row to open "
            "the analysis."
            + (" Last columns: net count rate of the marked elements, from the peak fit of the Net intensities "
               "table (± counting uncertainty; — = no line excited or fitted); they compare between analyses only "
               "at one beam energy and beam current." if zs else
               " Mark elements before opening this window to add their net count rates."),
            on_open=lambda r: self.navigator.select(p, rows[r].analysis, open_now=True), size=(1040, 520))
        if not zs or not rows:
            return
        from PySide6.QtWidgets import QTableWidget, QTableWidgetItem
        table = dlg.findChild(QTableWidget, "tool_table")
        key = f"overview:{id(dlg)}"

        def fill(res):
            import shiboken6
            if not shiboken6.isValid(table):  # the window was closed while the fits ran
                return
            for r, vals in enumerate(res):
                for c, z in enumerate(zs, n0):
                    v = vals.get(z)
                    cell = QTableWidgetItem("—" if v is None else f"{v[0]:.4g} ± {v[1]:.2g}")
                    cell.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                    table.setItem(r, c, cell)

        def failed(msg):
            import shiboken6
            self.statusBar().showMessage(f"Project overview: the net intensities were not computed: {msg}", 12000)
            if not shiboken6.isValid(table):
                return
            for r in range(table.rowCount()):
                for c in range(n0, table.columnCount()):
                    table.setItem(r, c, QTableWidgetItem("—"))

        dlg.finished.connect(lambda *_: self.jobs.cancel(key))  # a closed window takes its job with it
        self.jobs.submit(key, f"Net intensities of {len(rows)} analyses",
                         lambda progress, cancelled: overview.net_rates(rows, zs, progress, cancelled), fill, failed)

    def _preview_changed(self):
        v = self.current_view()
        if v is not None:
            v.on_preview_changed()

    def _mark_edax(self):
        v = self.current_view()
        if v is not None and v.edax_zs():
            self.elements.set(list(self.elements.zs) + [z for z in v.edax_zs() if z not in self.elements])

    def auto_id(self):
        """Search the elements of the active view (core.autoid) on a worker and mark what is found. The search
        starts from nothing: the elements marked now are not taken as known (a wrong mark would hide a peak), and
        none is unmarked."""
        v = self.current_view()
        source = v.auto_id_source() if v is not None else None
        if source is None:
            self.statusBar().showMessage("Auto ID: open a spectrum, a map or a line scan first", 6000)
            return
        key, sig, independent = v.key(), v.auto_id_signature(), v.auto_id_independent

        def work(progress, cancelled):
            from ..core import autoid
            spectra = source(lambda f: progress(0.3 * f), cancelled)
            return autoid.identify_many(spectra, progress=lambda f: progress(0.3 + 0.7 * f), cancelled=cancelled,
                                        independent=independent)

        def failed(msg):  # the note of an earlier search must not stay as if it were this one's
            self._auto_results.pop(key, None)
            self._context_from_view()
            self.statusBar().showMessage(f"Auto ID did not finish: {msg}", 12000)

        self.jobs.submit(f"autoid:{key}", "Auto ID: searching the elements", work,
                         lambda res: self._auto_id_done(key, res, sig), failed)

    def _auto_id_done(self, key: str, res, sig=None):
        if self.find_view(key) is None:  # its tab was closed meanwhile
            return
        self._auto_results[key] = (res, sig)
        new = [z for z in res.zs if z not in self.elements]
        log.info("Auto ID %s: %s; newly marked %s", key, res.summary(), [symbol(z) for z in new])
        if new:
            self.elements.set(list(self.elements.zs) + new)
        self._context_from_view()
        self.el_dock.show()
        self.el_dock.raise_()  # in front when it shares the side with Project: the result is in this panel
        marked =("; marked " + ", ".join(symbol(z) for z in new)) if new else "; nothing new to mark"
        self.statusBar().showMessage(f"Auto ID: {res.summary()}{marked}", 15000)

    def _show_auto_report(self):
        v = self.current_view()
        res = self._auto_result_of(v) if v is not None else None
        if res is None:
            return
        dlg = QDialog(self)
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dlg.setModal(False)
        dlg.setWindowTitle(f"Auto ID report: {v.title()}")
        lay = QVBoxLayout(dlg)
        ed = QPlainTextEdit(res.report(marked=self.elements.zs))
        ed.setReadOnly(True)
        ed.setFont(theme.mono_font())  # the found lines are a table
        ed.setObjectName("auto_id_report")
        lay.addWidget(ed)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        copy = bb.addButton("Copy", QDialogButtonBox.ButtonRole.ActionRole)
        copy.setToolTip("Copy the report as text")
        copy.clicked.connect(lambda: QApplication.clipboard().setText(ed.toPlainText()))
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        dlg.resize(760, 520)
        self._keep_tool_window(dlg)
        dlg.show()

    # ================================================================== workspace API (used by the views)
    def compare(self, spectra):
        from .views.spectra import SpectraView
        v = self.find_view(COMPARE_KEY)
        if v is None:
            v = SpectraView(self, self.project, [], COMPARE_KEY, title="Compare")
            self._add_view(v, pin=True)
        n = v.add_spectra(list(spectra))
        self.docs.setCurrentWidget(v)
        self.statusBar().showMessage(f"added {n} spectrum(a) to Compare ({len(v.entries)} in all)" if n else
                                     "already in Compare", 6000)

    def show_compare(self):
        from .views.spectra import SpectraView
        v = self.find_view(COMPARE_KEY)
        if v is None:
            p, ans = self.navigator.selected_analyses()
            v = SpectraView(self, self.project, [a.spectrum for a in ans], COMPARE_KEY, title="Compare")
            self._add_view(v, pin=True)
        self.docs.setCurrentWidget(v)

    def default_dir(self, project: Project | None) -> Path:
        last = self._settings.value("export_dir", "")
        if last and Path(last).is_dir():
            return Path(last)
        if project is not None:
            return default_output_dir(project.path, "figures")
        return Path.home()

    def ask_dir(self, project: Project | None) -> Path | None:
        default = default_output_dir(project.path) if project is not None else Path.home()
        d = QFileDialog.getExistingDirectory(self, "Output folder", str(default if default.exists() else default.parent))
        return Path(d) if d else None

    def ask_save(self, project, title, filt, suggested) -> Path | None:
        default = default_output_dir(project.path) if project is not None else Path.home()
        path, _ = QFileDialog.getSaveFileName(self, title, str(default / suggested), filt)
        return Path(path) if path else None

    def guarded_write(self, fn, folder):
        """Run a writer; a failed write is a plain sentence, never a traceback."""
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            return fn()
        except OSError as exc:
            QMessageBox.warning(self, APP_NAME, f"Could not write to {folder}:\n{exc.strerror or exc}\n\n"
                                                f"Is a file open in another program, or the folder read-only?")
            return None
        finally:
            QApplication.restoreOverrideCursor()

    def copy_image(self, pixmap):
        QApplication.clipboard().setPixmap(pixmap)
        self.statusBar().showMessage("view copied to the clipboard (a screen copy; Export gives the figure files)", 6000)

    def export_figure(self, view: DocumentView | None = None, request=None):
        """The export dialog for a view's figure, or for a given request (a part of a view: its spectrum, its
        profile...)."""
        view = view or self.current_view()
        if view is None and request is None:
            return
        req = request if request is not None else view.figure_request()
        if req is None:
            self.statusBar().showMessage("nothing to export in this view yet", 6000)
            return
        from .export_dialog import ExportDialog
        dlg = ExportDialog(req, self)
        if dlg.exec() and dlg.written:
            self._settings.setValue("export_dir", str(dlg.written[0].parent))
            self.statusBar().showMessage(f"wrote {len(dlg.written)} files → {dlg.written[0].parent}", 12000)

    # ================================================================== menus
    def _export_current(self):
        self.export_figure()

    def _export_current_data(self):
        v = self.current_view()
        if v is not None and hasattr(v, "export_data_dialog"):
            v.export_data_dialog()

    def _export_everything(self):
        from .. import batch
        p = self.project
        if p is None:
            return
        out = self.ask_dir(p)
        if out is None:
            return
        files = self.guarded_write(lambda: export_metadata(p, out) + batch.export_spectra(p, out)
                                   + batch.export_quant(p, out) + batch.export_images(p, out), out)
        if files:
            self.statusBar().showMessage(f"wrote {len(files)} files to {out}", 12000)

    def _export_project_metadata(self):
        p = self.project
        if p is None:
            return
        out = self.ask_dir(p)
        if out is None:
            return
        files = self.guarded_write(lambda: export_metadata(p, out), out)
        if files:
            self.statusBar().showMessage(f"wrote {len(files)} files to {out}", 12000)

    def _export_node_metadata(self, project, node):
        targets = [(s, f, a) for s, f, a in project.iter_analyses()
                   if node is project or node is s or node is f or node is a]
        out = self.ask_dir(project)
        if out is None:
            return
        files = self.guarded_write(lambda: [write_analysis_json(project, s, f, a, out / safe_name(f.name))
                                            for s, f, a in targets], out)
        if files:
            self.statusBar().showMessage(f"wrote {len(files)} file(s) to {out}", 12000)

    def _export_quant(self):
        from ..export.tables import write_quant_csv, write_quant_xlsx
        tabs = self.details.quant_tables()
        p = self.details.project or self.project
        if not tabs or p is None:
            return
        path = self.ask_save(p, "Quant table", "Excel (*.xlsx)", f"{safe_name(p.name)}_quant.xlsx")
        if path:
            files = self.guarded_write(lambda: [write_quant_xlsx(tabs, path.with_suffix(".xlsx")),
                                                write_quant_csv(tabs, path.with_name(path.stem + "_long.csv"))],
                                       path.parent)
            if files:
                self.statusBar().showMessage(f"wrote {files[0].name} and {files[1].name}", 10000)

    def _edit_valences(self):
        from .valence_dialog import ValenceDialog
        dlg = ValenceDialog(self)
        try:
            if dlg.exec():
                log.info("oxide valences saved to the user config folder")
                self.details.show_nodes(self.details.project, self.details.nodes)
        except ValueError as exc:
            QMessageBox.warning(self, APP_NAME, str(exc))

    def _navigator_current(self, project, node):
        if node is not None:
            self.details.show_nodes(project, [node])

    def navigator_menu(self, item) -> QMenu:
        """Right-click menu of a navigator item (built separately so tests can inspect it)."""
        menu = QMenu(self)
        menu.setToolTipsVisible(True)
        p, node = self.navigator.node_of(item) if item is not None else (None, None)
        if p is not None and node is p:
            menu.addAction("Close file", lambda: self.close_file(p))
            menu.addAction("Show in folder", lambda: open_folder(p.path.parent))
            menu.addAction("Export everything…", self._export_everything)
            menu.addSeparator()
        if isinstance(node, (Field, Analysis)):
            menu.addAction("Open in a new tab", lambda: self.open_node(p, node, pin=True))
        _, ans = self.navigator.selected_analyses()
        if ans:
            menu.addAction(f"Overlay {len(ans)} spectr{'a' if len(ans) > 1 else 'um'}",
                           lambda: self.open_node(p, ans, pin=True))
            menu.addAction("Add to Compare", lambda: self.compare([a.spectrum for a in ans]))
        if isinstance(node, (Specimen, Field, Analysis)):
            a = menu.addAction("Rename…\tF2", lambda: self._ask_rename(item))
            a.setToolTip("Another name on screen, in exports and in the file (only its Name is written); the file "
                         "keeps the original name")
            a = menu.addAction("Original name", lambda: self._original_name(p, node))
            renamed = node.original_name is not None or node.name != node.stored_name
            a.setToolTip(f"Back to “{node.original_name}”: written into the file again"
                         if node.original_name is not None
                         else f"Back to the name in the file: “{node.stored_name}”" if renamed
                         else "Not available: the item has its original name")
            a.setEnabled(renamed)
        if node is not None:
            menu.addAction("Export metadata (JSON)…", lambda: self._export_node_metadata(p, node))
            menu.addSeparator()
            menu.addAction("Copy name", lambda: QApplication.clipboard().setText(item.text(0)))
            menu.addAction("Copy HDF5 path", lambda: QApplication.clipboard().setText(node.h5path))
        menu.addSeparator()
        copy_menu(self.navigator.tree, menu)
        return menu

    def _navigator_menu(self, item, gpos):
        self.navigator_menu(item).exec(gpos)

    # ================================================================== names of specimens, fields and analyses
    def _ask_rename(self, item):
        from PySide6.QtWidgets import QInputDialog
        p, node = self.navigator.node_of(item) if item is not None else (None, None)
        if not isinstance(node, (Specimen, Field, Analysis)):
            return
        kind = "specimen" if isinstance(node, Specimen) else "field" if isinstance(node, Field) else "analysis"
        text = node.name
        while True:
            text, ok = QInputDialog.getText(
                self, f"Rename {kind}", "Name (on screen, in exports, and written into the file, which keeps the "
                f"original name).\nEmpty: the original name, “{node.original_name or node.stored_name}”.", text=text)
            if not ok:
                return
            why = self.rename_node(p, node, text)
            if not why:
                return
            QMessageBox.information(self, APP_NAME, why)

    def _original_name(self, project: Project, node):
        why = self.rename_node(project, node, None)
        if why:
            QMessageBox.information(self, APP_NAME, why)

    def rename_node(self, project: Project, node, name: str | None) -> str:
        """Rename a specimen, a field or an analysis (None or empty: its original name again). The name is written
        into the file (only the Name of the item; the file keeps the original name), or kept in the app when the
        file cannot be written; Project panel, tabs, spectra already shown and exports follow. No confirmation:
        the original name puts everything back. Returns "" when done, else why the name cannot be given."""
        name = (name or "").strip() or node.original_name or node.stored_name
        if name == node.name == node.stored_name != node.original_name:
            return ""
        why = names.problem(project, node, name)
        if why:
            return why
        if not self.jobs.quiet():  # a worker reading the file would fail while its handle is replaced
            return "A calculation is still reading the file. Rename again when it has finished."
        held = {id(sp): sp for v in self.views() for sp in v.spectra_held()}
        before = {i: sp.label for i, sp in held.items()}
        try:
            res = names.rename(project, node, name)
        except names.file_rename.Lost as exc:  # logged by io/rename.py
            self._close_unreadable(project)
            QMessageBox.warning(self, APP_NAME, f"{exc}.\n\nIt has been closed here: nothing of it could be read "
                                                f"any more. Open it again to see the name it holds.")
            return ""
        except Exception as exc:  # noqa: BLE001  not foreseen: said, never a traceback
            log.exception("%s: rename of %s not completed", project.path, node.h5path)
            QMessageBox.warning(self, APP_NAME, f"The rename could not be completed. Close {project.path.name} and "
                                                f"open it again to see the name it holds."
                                                f"\n\n{type(exc).__name__}: {exc}")
            return ""
        if res.error:  # said first: the refreshes below read the file
            QMessageBox.warning(self, APP_NAME, f"{project.path.name} is not as expected after the rename. Check "
                                                f"the file before relying on it.\n\n{res.error}")
        for sp in held.values():
            names.relabel(sp, res.changes)
        old = {i: lab for i, lab in before.items() if held[i].label != lab}
        from .composition_panel import forget_calibrations
        forget_calibrations(project)
        self.navigator.refresh_names(project)
        for v in self.views():
            v.names_changed(old)
        self._retitle()
        self.details.show_nodes(self.details.project, self.details.nodes)
        self.statusBar().showMessage(res.message, 8000)
        if not res.error and not res.in_file and project.path not in self._app_only_told:
            self._app_only_told.add(project.path)
            QMessageBox.information(self, APP_NAME, res.message)
        return ""

    def _close_unreadable(self, project: Project):
        """Close a file that a rename could not open again (io/rename.Lost). Nothing of it can be read: its tabs and
        its items go without the refreshes a tab or selection change starts, which would read it."""
        self.details.show_nodes(None, [])
        quiet = (self.docs, self.navigator.tree)
        for w in quiet:
            w.blockSignals(True)
        try:
            self.close_file(project)
        finally:
            for w in quiet:
                w.blockSignals(False)
        self._tab_changed(self.docs.currentIndex())

    def _activity(self, text: str, f: float):
        busy = bool(text)
        for w in (self.progress_label, self.progress, self.cancel_button):
            w.setVisible(busy)
        if busy:
            self.progress_label.setText(text)
            self.progress.setValue(int(100 * f))

    # ================================================================== help
    def _keep_tool_window(self, dlg):
        """Hold a non-modal tool window while it is open. A closed one is deleted by Qt (WA_DeleteOnClose): asking
        it anything then raises, which stopped every later help window from opening."""
        import shiboken6
        self._tool_windows = [w for w in self._tool_windows if shiboken6.isValid(w) and w.isVisible()] + [dlg]

    def _show_methods(self):
        p = self.project
        if p is None:
            return
        text = methods_text(p)
        log.info("methods text generated from %s", p.path)
        dlg = QDialog(self)
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dlg.setModal(False)
        dlg.setWindowTitle(f"Methods text: {p.path.name} (values from the file only)")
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
        self._keep_tool_window(dlg)
        dlg.show()

    def _show_quick_start(self):
        dlg = QDialog(self)
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dlg.setModal(False)
        dlg.setWindowTitle("Quick start")
        lay = QVBoxLayout(dlg)
        lab = QLabel(native_text(QUICK_START))
        lab.setWordWrap(True)
        lab.setTextFormat(Qt.TextFormat.RichText)
        lay.addWidget(lab)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        dlg.resize(640, 520)
        self._keep_tool_window(dlg)
        dlg.show()

    def show_manual(self):
        """The user manual (edspresso/data/USER_MANUAL.md) in a non-modal window with search and text size."""
        from PySide6.QtWidgets import QLineEdit, QTextBrowser
        from ..config import package_data
        try:
            text = package_data("USER_MANUAL.md").read_text(encoding="utf-8")
        except OSError as exc:
            QMessageBox.warning(self, APP_NAME, f"The manual could not be read: {exc}")
            return
        dlg = QDialog(self)
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dlg.setModal(False)
        dlg.setWindowTitle(f"{APP_NAME} user manual")
        lay = QVBoxLayout(dlg)
        top = QHBoxLayout()
        find = QLineEdit()
        find.setPlaceholderText("Find in the manual (Enter: next)")
        find.setToolTip("Type a word and press Enter to jump to it; Enter again for the next one")
        top.addWidget(find, 1)
        browser = QTextBrowser()
        browser.setOpenExternalLinks(True)
        browser.setMarkdown(text)
        for label, step, tip in (("A−", -1, "Smaller text"), ("A+", 1, "Larger text")):
            b = QToolButton()
            b.setText(label)
            b.setToolTip(tip)
            b.clicked.connect(lambda *_, s=step: browser.zoomIn(s) if s > 0 else browser.zoomOut(-s))
            top.addWidget(b)
        lay.addLayout(top)
        lay.addWidget(browser, 1)

        def find_next():
            if find.text() and not browser.find(find.text()):
                browser.moveCursor(browser.textCursor().MoveOperation.Start)
                browser.find(find.text())
        find.returnPressed.connect(find_next)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        dlg.resize(820, 760)
        self._keep_tool_window(dlg)
        dlg.show()
        self.manual_browser = browser

    def _open_config_dir(self):
        from ..config import user_dir
        d = user_dir()
        d.mkdir(parents=True, exist_ok=True)
        if not open_folder(d):
            self.statusBar().showMessage(f"could not open the folder: {d}", 10000)

    def shortcuts_text(self, platform: str | None = None) -> str:
        rows = [(a.text().replace("&", ""), key_text(a.shortcut(), platform)) for a in self.findChildren(QAction)
                if not a.shortcut().isEmpty()]
        rows = sorted(set(rows), key=lambda r: r[1])
        return "\n".join(f"{k:<14}{t}" for t, k in rows)

    def _show_shortcuts(self):
        box = QMessageBox(self)
        box.setWindowTitle("Keyboard shortcuts")
        box.setText(f"<pre>{self.shortcuts_text()}</pre>"
                    + native_text("Mouse on a spectrum: drag = zoom, wheel = zoom, Shift + drag = energy window, "
                                  "Ctrl + drag = pan, double-click = all, click = identify. On a map: wheel = zoom, "
                                  "Ctrl + drag = pan, Esc = whole-map spectrum. The wheel never changes a field's "
                                  "value."))
        box.setModal(False)
        box.show()

    def _show_about(self):
        import h5py
        import matplotlib
        import PySide6
        import pyqtgraph
        try:
            import xraylib
            xl = xraylib.__version__
        except Exception:  # noqa: BLE001
            xl = "?"
        QMessageBox.about(self, f"About {APP_NAME}",
                          f"<h3>{APP_NAME} {__version__}</h3>"
                          f"<p>Explore, compare and export EDAX APEX <code>.edaxh5</code> SEM-EDS data: images, "
                          f"spectra, maps and line scans. Raw files are opened read-only.</p>"
                          f"<p>Sami Soudani, MIT licence.</p>"
                          f"<p>Line energies and atomic weights: xraylib {xl}. h5py {h5py.__version__}, "
                          f"matplotlib {matplotlib.__version__}, pyqtgraph {pyqtgraph.__version__}, "
                          f"PySide6 {PySide6.__version__}.</p>")
