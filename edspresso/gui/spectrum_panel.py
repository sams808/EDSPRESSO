"""Spectrum controls: display options, line markers, ROIs and ROI results. Emits `changed` on any edit."""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDoubleSpinBox, QFormLayout, QGroupBox, QHBoxLayout, QHeaderView,
                               QLabel, QPushButton, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)

from ..core.spectrum import NORMALIZATIONS, ROI, ROIResult
from ..io.elements import symbol
from ..plot.spectrum import SpectrumPlotOptions
from .widgets import enable_copy_menu, wrapping_label

NORM_TEXT = {"none": "None (counts)", "live_time": "Per live time (cps)", "live_time_per_kev": "Per live time and keV",
             "total": "Total counts", "window": "Counts in a window"}
ROI_COLS = ["Name", "ROI lo", "ROI hi", "Bg L lo", "Bg L hi", "Bg R lo", "Bg R hi"]
ROI_TIPS = ["Line or label of the ROI (e.g. Se Lα)", "ROI lower bound (keV)", "ROI upper bound (keV)",
            "Left background window, lower bound (keV)", "Left background window, upper bound (keV)",
            "Right background window, lower bound (keV)", "Right background window, upper bound (keV)"]
RESULT_COLS = ["Spectrum", "ROI", "Net counts", "σ", "Net cps", "Background", "Flags"]
RESULT_TIPS = ["Analysis", "ROI name", "Gross − background counts in the ROI", "Poisson 1σ of the net counts",
               "Net counts per live second", "Background model used", "Checks on this integration"]


def _table(cols, tips):
    t = QTableWidget(0, len(cols))
    t.setHorizontalHeaderLabels(cols)
    for c, tip in enumerate(tips):
        t.horizontalHeaderItem(c).setToolTip(tip)
    t.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
    t.verticalHeader().setVisible(False)
    t.setAlternatingRowColors(True)
    t.setMinimumHeight(140)
    enable_copy_menu(t)
    return t


def _spin(lo, hi, val, step=0.01, dec=3):
    s = QDoubleSpinBox()
    s.setRange(lo, hi)
    s.setDecimals(dec)
    s.setSingleStep(step)
    s.setValue(val)
    s.setKeyboardTracking(False)
    return s


class SpectrumPanel(QWidget):
    changed = Signal()
    elements_requested = Signal()
    rois_requested = Signal()
    integrate_requested = Signal()
    export_figure_requested = Signal()
    export_data_requested = Signal()
    export_roi_requested = Signal()

    def __init__(self):
        super().__init__()
        self.elements: list[int] = []
        self.elements_user_set = False
        lay = QVBoxLayout(self)

        disp = QGroupBox("Display")
        f = QFormLayout(disp)
        self.yscale = QComboBox()
        self.yscale.addItems(["linear", "log", "sqrt"])
        self.yscale.setToolTip("Axis scale only; the counts are not changed")
        self.norm = QComboBox()
        for k in NORMALIZATIONS:
            self.norm.addItem(NORM_TEXT[k], k)
        self.norm.setToolTip("Display normalization, recorded in every export; the stored counts are not changed")
        self.win_lo, self.win_hi = _spin(0, 40, 1.0), _spin(0, 40, 2.0)
        win = QHBoxLayout()
        win.addWidget(self.win_lo)
        win.addWidget(QLabel("–"))
        win.addWidget(self.win_hi)
        win.addWidget(QLabel("keV"))
        win.addStretch()
        self.win_lo.setToolTip("Normalization window, lower bound")
        self.win_hi.setToolTip("Normalization window, upper bound")
        self.offset = _spin(0, 1e9, 0.0, step=1.0, dec=4)
        self.offset.setToolTip("Vertical offset added per series for a stacked display (display only)")
        self.emin, self.emax = _spin(0, 40, 0.0, 0.1), _spin(0.1, 41, 15.0, 0.5)
        self.emin.setToolTip("Lowest energy shown")
        self.emax.setToolTip("Highest energy shown (used when 'up to beam energy' is off)")
        self.emin.setSuffix(" keV")
        self.emax.setSuffix(" keV")
        self.emax_auto = QCheckBox("up to beam energy")
        self.emax_auto.setToolTip("Show the spectrum up to the accelerating voltage of the selected analyses")
        self.emax_auto.setChecked(True)
        xr = QHBoxLayout()
        for w in (self.emin, QLabel("–"), self.emax):
            xr.addWidget(w)
        f.addRow("Y scale", self.yscale)
        f.addRow("Normalization", self.norm)
        f.addRow("  window", win)
        f.addRow("Stack offset", self.offset)
        f.addRow("Energy range", xr)
        f.addRow("", self.emax_auto)
        lay.addWidget(disp)

        mk = QGroupBox("Line markers (xraylib)")
        m = QVBoxLayout(mk)
        row = QHBoxLayout()
        self.show_markers = QCheckBox("show")
        self.show_markers.setToolTip("Draw the line energies (xraylib) of the marked elements")
        self.show_markers.setChecked(True)
        self.marker_lines = QComboBox()
        self.marker_lines.addItem("α lines", "alpha")
        self.marker_lines.addItem("all lines", "all")
        self.marker_lines.setToolTip("Which lines of each marked element are drawn")
        self.btn_elements = QPushButton("Elements…")
        self.btn_elements.setToolTip("Pick the elements to mark from a periodic table")
        self.btn_elements.clicked.connect(self.elements_requested)
        for w in (self.show_markers, self.marker_lines, self.btn_elements):
            row.addWidget(w)
        row.addStretch()
        m.addLayout(row)
        self.elements_label = wrapping_label("")
        m.addWidget(self.elements_label)
        lay.addWidget(mk)

        rg = QGroupBox("ROIs (keV, same windows for every spectrum)")
        r = QVBoxLayout(rg)
        self.roi_table = _table(ROI_COLS, ROI_TIPS)
        self.roi_table.setToolTip("Double-click a cell to edit it; right-click to copy")
        self.roi_table.itemChanged.connect(lambda *_: self.changed.emit())
        r.addWidget(self.roi_table)
        b_add = QPushButton("Make ROIs")
        b_add.setToolTip("One ROI per marked element: main line ± 1 FWHM, background windows clear of other lines")
        b_add.clicked.connect(self.rois_requested)
        b_del = QPushButton("Remove")
        b_del.setToolTip("Remove the selected ROI rows")
        b_del.clicked.connect(self._remove_roi)
        b_int = QPushButton("Integrate")
        b_int.setToolTip("Net counts in every ROI for every selected spectrum")
        b_int.clicked.connect(self.integrate_requested)
        b_exp = QPushButton("Export…")
        b_exp.setToolTip("Save the ROI results as CSV")
        b_exp.clicked.connect(self.export_roi_requested)
        row = QHBoxLayout()
        for w in (b_add, b_del, b_int, b_exp):
            row.addWidget(w)
        r.addLayout(row)
        self.results = _table(RESULT_COLS, RESULT_TIPS)
        self.results.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        r.addWidget(self.results)
        lay.addWidget(rg)

        ex = QGroupBox("Export")
        e = QFormLayout(ex)
        self.width_mm, self.height_mm = _spin(30, 500, 160, 5, 0), _spin(20, 500, 90, 5, 0)
        self.width_mm.setSuffix(" mm")
        self.height_mm.setSuffix(" mm")
        self.width_mm.setToolTip("Exported figure width")
        self.height_mm.setToolTip("Exported figure height")
        size = QHBoxLayout()
        for w in (self.width_mm, QLabel("×"), self.height_mm):
            size.addWidget(w)
        size.addStretch()
        e.addRow("Figure size", size)
        b_fig = QPushButton("Figure…")
        b_fig.setToolTip("PDF + SVG + PNG of the plot as shown, with a JSON record of every setting")
        b_fig.clicked.connect(self.export_figure_requested)
        b_dat = QPushButton("Spectra CSV + MSA…")
        b_dat.setToolTip("The stored counts of the shown spectra, as CSV and EMSA/MSA files")
        b_dat.clicked.connect(self.export_data_requested)
        btns = QHBoxLayout()
        btns.addWidget(b_fig)
        btns.addWidget(b_dat)
        btns.addStretch()
        e.addRow(btns)
        lay.addWidget(ex)
        lay.addStretch()

        for w in (self.yscale, self.norm, self.marker_lines):
            w.currentIndexChanged.connect(lambda *_: self.changed.emit())
        for w in (self.win_lo, self.win_hi, self.offset, self.emin, self.emax):
            w.valueChanged.connect(lambda *_: self.changed.emit())
        for w in (self.show_markers, self.emax_auto):
            w.toggled.connect(lambda *_: self.changed.emit())
        self.norm.currentIndexChanged.connect(self._update_enabled)
        self.emax_auto.toggled.connect(self._update_enabled)
        self._update_enabled()

    def _update_enabled(self):
        w = self.norm.currentData() == "window"
        self.win_lo.setEnabled(w)
        self.win_hi.setEnabled(w)
        self.emax.setEnabled(not self.emax_auto.isChecked())

    def set_elements(self, zs: list[int], user: bool = False):
        self.elements = sorted(zs)
        self.elements_user_set = user or self.elements_user_set
        self.elements_label.setText(" ".join(symbol(z) for z in self.elements) or "(none)")
        self.changed.emit()

    # ------------------------------------------------------------------ ROIs
    def set_rois(self, rois: list[ROI]):
        self.roi_table.blockSignals(True)
        self.roi_table.setRowCount(len(rois))
        for i, r in enumerate(rois):
            vals = [r.name, r.lo_kev, r.hi_kev, *(r.bg_left_kev or ("", "")), *(r.bg_right_kev or ("", ""))]
            for c, v in enumerate(vals):
                it = QTableWidgetItem(v if isinstance(v, str) else f"{v:.4f}")
                if c == 0 and r.note:
                    it.setToolTip(r.note)
                self.roi_table.setItem(i, c, it)
        self.roi_table.blockSignals(False)
        self.changed.emit()

    def rois(self) -> list[ROI]:
        """ROIs as edited in the table. Raises ValueError on an unreadable cell."""
        out = []
        for i in range(self.roi_table.rowCount()):
            cell = [(self.roi_table.item(i, c).text().strip() if self.roi_table.item(i, c) else "") for c in range(len(ROI_COLS))]
            num = [float(x) if x else None for x in cell[1:]]
            if num[0] is None or num[1] is None:
                raise ValueError(f"ROI row {i + 1}: lower and upper bounds are required")
            bl = (num[2], num[3]) if num[2] is not None and num[3] is not None else None
            br = (num[4], num[5]) if num[4] is not None and num[5] is not None else None
            out.append(ROI(cell[0] or f"ROI {i + 1}", num[0], num[1], bl, br, line=cell[0]))
        return out

    def _remove_roi(self):
        rows = sorted({i.row() for i in self.roi_table.selectedIndexes()}, reverse=True)
        for r in rows:
            self.roi_table.removeRow(r)
        self.changed.emit()

    def show_results(self, results: list[ROIResult]):
        self.results.setRowCount(len(results))
        for i, r in enumerate(results):
            vals = [r.spectrum, r.roi.name, f"{r.net:.1f}", f"{r.net_sigma:.1f}", f"{r.net_cps:.3f}",
                    r.background_model, "; ".join(f"{f.level}: {f.message}" for f in r.flags)]
            for c, v in enumerate(vals):
                it = QTableWidgetItem(v)
                if c == 6 and v:
                    it.setToolTip(v)
                self.results.setItem(i, c, it)

    # --------------------------------------------------------------- options
    def options(self, rois: list[ROI] | None = None) -> SpectrumPlotOptions:
        return SpectrumPlotOptions(
            yscale=self.yscale.currentText(), normalization=self.norm.currentData(),
            norm_window_kev=(self.win_lo.value(), self.win_hi.value()) if self.norm.currentData() == "window" else None,
            stack_offset=self.offset.value(), emin_kev=self.emin.value(),
            emax_kev=None if self.emax_auto.isChecked() else self.emax.value(),
            elements=list(self.elements), show_markers=self.show_markers.isChecked(),
            marker_lines=self.marker_lines.currentData(), rois=rois or [],
            width_mm=self.width_mm.value(), height_mm=self.height_mm.value())
