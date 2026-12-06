"""Main window: project tree (left), viewer (centre), metadata / raw / flags (right), log (bottom)."""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtGui import QAction, QFont, QKeySequence
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QDialog, QScrollArea, QDialogButtonBox, QFileDialog, QHeaderView, QLabel,
                               QListWidget, QListWidgetItem, QMainWindow, QMessageBox, QPlainTextEdit,
                               QSplitter, QTableWidget, QTableWidgetItem, QTabWidget, QTreeWidget,
                               QTreeWidgetItem, QVBoxLayout, QWidget)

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
from .image_panel import ImagePanel, value_at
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

log = logging.getLogger("edspresso.gui")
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
        self.tree.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tree.itemSelectionChanged.connect(self._on_select)
        self._spectra = []  # spectra currently drawn
        self._field: Field | None = None  # field whose image is drawn
        self._view = None  # ImageView currently drawn
        self._roi_results = []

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
        self.cursor_label = QLabel("")
        self.cursor_label.setFont(QFont("Consolas", 9))
        vl.addWidget(self.cursor_label)
        self.canvas.mpl_connect("motion_notify_event", self._on_motion)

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
        self.tabs.setCurrentWidget(self.table)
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
        self.log_view.setFont(QFont("Consolas", 9))
        self._log_handler = QtLogHandler()
        self._log_handler.bridge.message.connect(self.log_view.appendPlainText)
        logging.getLogger("edspresso").addHandler(self._log_handler)
        logging.getLogger("edspresso").setLevel(logging.INFO)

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
        self.act_export_everything = act("Export all (project)…", self._export_everything)
        self.act_methods = act("Methods text…", self._show_methods, "Ctrl+M")
        m.addSeparator()
        act("Quit", self.close, "Ctrl+Q", toolbar=False)
        for a in (self.act_export_sel, self.act_export_all, self.act_export_everything, self.act_methods):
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
        for a in (self.act_export_sel, self.act_export_all, self.act_export_everything, self.act_methods):
            a.setEnabled(True)
        self.statusBar().showMessage(str(project.path))

    def closeEvent(self, event):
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
                    fi.addChild(ai)
        self.tree.expandAll()
        for c in range(self.tree.columnCount()):
            self.tree.resizeColumnToContents(c)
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
        for fl in flags:
            it = QListWidgetItem(f"{fl.level.upper()}  {fl.where}: {fl.message}")
            if fl.level == "error":
                it.setForeground(Qt.GlobalColor.red)
            elif fl.level == "warning":
                it.setForeground(Qt.GlobalColor.darkYellow)
            self.flags.addItem(it)
        n_bad = sum(fl.level != "info" for fl in flags)
        self.tabs.setTabText(self.tabs.indexOf(self.flags), f"Flags ({n_bad})" if n_bad else "Flags")

    def _show_viewer(self, node):
        nodes = self._selected_nodes()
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

    def _redraw(self):
        if not self._spectra:
            if not any(isinstance(n, Field) for n in self._selected_nodes()):
                self.figure.clear()
                self.figure.text(0.5, 0.5, "Select a field (image) or analyses (spectra)", ha="center", va="center")
                self.canvas.draw_idle()
            return
        self.figure.clear()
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
        self.viewer_note.setText(f"{n} spectrum{'s' if n > 1 else ''}; normalization: {', '.join(sorted(procs))}"
                                 f"{'; offset ' + format(opts.stack_offset, 'g') + ' per series (display)' if opts.stack_offset else ''}"
                                 f"{'; ' + '; '.join(rec['display_notes']) if rec['display_notes'] else ''}. Data are not modified.")
        self.canvas.draw_idle()

    def _on_motion(self, event):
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
        log.info("default ROIs for %s (line ±1 FWHM, background windows clear of lines): %s",
                 " ".join(specs), [r.to_dict() for r in rois])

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
