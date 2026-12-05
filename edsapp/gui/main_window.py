"""Main window: project tree (left), viewer (centre), metadata / raw / flags (right), log (bottom)."""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtGui import QAction, QFont, QKeySequence
from PySide6.QtWidgets import (QApplication, QDialog, QDialogButtonBox, QFileDialog, QHeaderView, QLabel,
                               QListWidget, QListWidgetItem, QMainWindow, QMessageBox, QPlainTextEdit,
                               QSplitter, QTableWidget, QTableWidgetItem, QTabWidget, QTreeWidget,
                               QTreeWidgetItem, QVBoxLayout, QWidget)

from .. import APP_NAME, __version__
from ..core.checks import check_analysis, check_field
from ..core.metadata import jsonable, methods_text, node_entries, raw_metadata
from ..export.metadata import export_metadata, write_analysis_json
from ..export.paths import default_output_dir, safe_name
from ..io import open_project
from ..io.model import Analysis, Field, Project, Specimen
from ..plot.preview import draw_fov_image, draw_spectrum
from ..plot.style import DEFAULT

log = logging.getLogger("edsapp.gui")
ROLE_PATH = Qt.ItemDataRole.UserRole


class _LogBridge(QObject):
    message = Signal(str)


class QtLogHandler(logging.Handler):
    def __init__(self):
        super().__init__(level=logging.INFO)
        self.bridge = _LogBridge()
        self.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(name)s: %(message)s", "%H:%M:%S"))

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


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.project: Project | None = None
        self.setWindowTitle(f"{APP_NAME} {__version__}")
        self.resize(1500, 900)

        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Name", "Type", "Acquired", "kV", "Mag", "LT (s)"])
        self.tree.itemSelectionChanged.connect(self._on_select)

        self.figure = Figure(figsize=(6, 5), layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.figure)
        viewer = QWidget()
        vl = QVBoxLayout(viewer)
        vl.setContentsMargins(0, 0, 0, 0)
        vl.addWidget(NavigationToolbar2QT(self.canvas, viewer))
        vl.addWidget(self.canvas)
        self.viewer_note = QLabel("")
        self.viewer_note.setWordWrap(True)
        vl.addWidget(self.viewer_note)

        self.table = QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels(["Section", "Quantity", "Value", "Unit", "Status", "Source"])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.raw_tree = QTreeWidget()
        self.raw_tree.setHeaderLabels(["Key", "Value", "Type"])
        self.flags = QListWidget()
        self.tabs = QTabWidget()
        self.tabs.addTab(self.table, "Metadata")
        self.tabs.addTab(self.raw_tree, "Raw")
        self.tabs.addTab(self.flags, "Flags")

        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setFont(QFont("Consolas", 9))
        self._log_handler = QtLogHandler()
        self._log_handler.bridge.message.connect(self.log_view.appendPlainText)
        logging.getLogger("edsapp").addHandler(self._log_handler)
        logging.getLogger("edsapp").setLevel(logging.INFO)

        h = QSplitter(Qt.Orientation.Horizontal)
        h.addWidget(self.tree)
        h.addWidget(viewer)
        h.addWidget(self.tabs)
        h.setSizes([380, 620, 500])
        v = QSplitter(Qt.Orientation.Vertical)
        v.addWidget(h)
        v.addWidget(self.log_view)
        v.setSizes([720, 160])
        self.setCentralWidget(v)
        self._build_actions()
        self.statusBar().showMessage("Open an .edaxh5 file (File > Open)")

    # ---------------------------------------------------------------- actions
    def _build_actions(self):
        m = self.menuBar().addMenu("&File")
        tb = self.addToolBar("Main")
        tb.setObjectName("main_toolbar")

        def act(text, slot, shortcut=None, toolbar=True):
            a = QAction(text, self)
            a.triggered.connect(slot)
            if shortcut:
                a.setShortcut(QKeySequence(shortcut))
            m.addAction(a)
            if toolbar:
                tb.addAction(a)
            return a

        act("Open…", self._open_dialog, "Ctrl+O")
        m.addSeparator()
        self.act_export_sel = act("Export metadata (selection)…", self._export_selection)
        self.act_export_all = act("Export metadata (project)…", self._export_project)
        self.act_methods = act("Methods text…", self._show_methods, "Ctrl+M")
        m.addSeparator()
        act("Quit", self.close, "Ctrl+Q", toolbar=False)
        for a in (self.act_export_sel, self.act_export_all, self.act_methods):
            a.setEnabled(False)

    def _open_dialog(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open EDAX APEX project", "", "EDAX APEX (*.edaxh5);;All files (*)")
        if path:
            self.open_file(Path(path))

    def open_file(self, path: Path):
        try:
            project = open_project(path)
        except Exception as exc:
            log.error("could not open %s: %s", path, exc)
            QMessageBox.critical(self, APP_NAME, f"Could not open\n{path}\n\n{exc}")
            return
        if self.project is not None:
            self.project.close()
        self.project = project
        self.setWindowTitle(f"{APP_NAME} {__version__} — {project.path.name}")
        self._populate_tree()
        for a in (self.act_export_sel, self.act_export_all, self.act_methods):
            a.setEnabled(True)
        self.statusBar().showMessage(str(project.path))

    def closeEvent(self, event):
        if self.project is not None:
            self.project.close()
        logging.getLogger("edsapp").removeHandler(self._log_handler)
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
                    fi.addChild(ai)
        self.tree.expandAll()
        for c in range(self.tree.columnCount()):
            self.tree.resizeColumnToContents(c)
        self.tree.setCurrentItem(root)

    def _selected_node(self):
        items = self.tree.selectedItems()
        if not items or self.project is None:
            return None
        return self.project.find(items[0].data(0, ROLE_PATH))

    def _on_select(self):
        node = self._selected_node()
        if node is None:
            return
        self._show_metadata(node)
        self._show_raw(node)
        self._show_flags(node)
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
        for fl in flags:
            it = QListWidgetItem(f"{fl.level.upper()}  {fl.where}: {fl.message}")
            if fl.level == "error":
                it.setForeground(Qt.GlobalColor.red)
            elif fl.level == "warning":
                it.setForeground(Qt.GlobalColor.darkYellow)
            self.flags.addItem(it)
        n_bad = sum(fl.level != "info" for fl in flags)
        self.tabs.setTabText(2, f"Flags ({n_bad})" if n_bad else "Flags")

    def _show_viewer(self, node):
        self.figure.clear()
        note = ""
        if isinstance(node, Field) and node.image is not None:
            ax = self.figure.add_subplot()
            img = node.image
            draw_fov_image(ax, img, DEFAULT, title=f"{node.name} ({img.detector})")
            note = (f"Raw {img.data.dtype} {img.data.shape}, display range = full dtype range, no processing. "
                    f"Pixel {img.pixel_um_x:.5f} × {img.pixel_um_y:.5f} µm.")
        elif isinstance(node, Analysis) and node.spectrum is not None:
            ax = self.figure.add_subplot()
            sp = node.spectrum
            draw_spectrum(ax, sp, DEFAULT)
            ax.set_title(sp.label)
            note = (f"{sp.n_channels} channels × {sp.ev_per_channel:g} eV, raw counts, no processing. "
                    f"x range 0–{sp.hv_kv:g} keV (beam energy); data extend to {sp.energy_kev[-1]:.2f} keV.")
        else:
            self.figure.text(0.5, 0.5, "Select a field (image) or an analysis (spectrum)", ha="center", va="center")
        self.viewer_note.setText(note)
        self.canvas.draw_idle()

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

    def _show_methods(self):
        text = methods_text(self.project)
        log.info("methods text generated from %s", self.project.path)
        dlg = QDialog(self)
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
        dlg.exec()
