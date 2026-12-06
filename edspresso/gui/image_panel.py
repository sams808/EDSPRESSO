"""Image controls: display levels (display only), geometry (recorded), scale bar, info bar, outlines, export."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import Signal
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDoubleSpinBox, QFormLayout, QGridLayout, QGroupBox, QHBoxLayout,
                               QLabel, QLineEdit, QPushButton, QSpinBox, QVBoxLayout, QWidget)

from ..core.image import DisplayLevels, Geometry, auto_levels, dtype_range
from ..io.model import FovImage
from ..plot.image import INFO_DEFAULT, INFO_ITEMS, POSITIONS, MicrographOptions
from .widgets import wrapping_label

ROT_TEXT = {0: "0°", 90: "90° counter-clockwise", 180: "180°", 270: "90° clockwise"}
INFO_TEXT = {"detector": "detector", "hv": "kV", "wd": "WD", "hfw": "HFW", "mag": "mag (APEX)", "date": "date"}


def _dspin(lo, hi, val, step, dec):
    s = QDoubleSpinBox()
    s.setRange(lo, hi)
    s.setDecimals(dec)
    s.setSingleStep(step)
    s.setValue(val)
    s.setKeyboardTracking(False)
    return s


def _ispin(lo, hi, val):
    s = QSpinBox()
    s.setRange(lo, hi)
    s.setValue(val)
    s.setKeyboardTracking(False)
    return s


class ImagePanel(QWidget):
    changed = Signal()
    crop_to_view_requested = Signal()
    export_tiff_requested = Signal()
    export_figure_requested = Signal()

    def __init__(self):
        super().__init__()
        self._shape = (1, 1)
        self.rotation_deg = 0
        self._loading = False
        lay = QVBoxLayout(self)

        disp = QGroupBox("Display (never changes the data)")
        disp.setToolTip("Levels, gamma and colour map act on the screen and the annotated figure only; "
                        "the stored image and the raw TIFF are never changed")
        f = QFormLayout(disp)
        self.black, self.white = _dspin(-1e9, 1e9, 0, 1, 0), _dspin(-1e9, 1e9, 255, 1, 0)
        self.black.setToolTip("Stored value shown as black")
        self.white.setToolTip("Stored value shown as white")
        self.gamma = _dspin(0.1, 5.0, 1.0, 0.05, 2)
        self.gamma.setToolTip("shown = ((x − black)/(white − black))^γ; γ > 1 darkens mid-tones, γ < 1 brightens them")
        lv = QHBoxLayout()
        for w in (QLabel("black"), self.black, QLabel("white"), self.white):
            lv.addWidget(w)
        f.addRow("Levels", lv)
        f.addRow("Gamma", self.gamma)
        row = QHBoxLayout()
        b_auto = QPushButton("Auto")
        b_auto.setToolTip("Black and white at the 0.1 % and 99.9 % percentiles of the stored values")
        b_auto.clicked.connect(self._auto)
        b_full = QPushButton("Full range")
        b_full.setToolTip("Black and white at the limits of the data type (0–255 for 8-bit); gamma 1")
        b_full.clicked.connect(self._full)
        row.addWidget(b_auto)
        row.addWidget(b_full)
        f.addRow("", row)
        self.cmap = QComboBox()
        self.cmap.addItems(["gray", "gray_r", "viridis", "cividis"])
        self.cmap.setToolTip("gray is an exact 256-level table: every stored grey level is shown as itself")
        f.addRow("Colour map", self.cmap)
        self.stats = wrapping_label("", "hint")
        f.addRow(self.stats)
        lay.addWidget(disp)

        geo = QGroupBox("Geometry (recorded in every export)")
        geo.setToolTip("Crop and rotation select and reorient pixels; values are never changed")
        g = QFormLayout(geo)
        rot = QHBoxLayout()
        b_ccw = QPushButton("⟲ 90°")
        b_ccw.setToolTip("Rotate 90° counter-clockwise")
        b_ccw.clicked.connect(lambda: self._rotate(1))
        b_cw = QPushButton("⟳ 90°")
        b_cw.setToolTip("Rotate 90° clockwise")
        b_cw.clicked.connect(lambda: self._rotate(-1))
        self.rot_label = QLabel("0°")
        for w in (b_ccw, b_cw, self.rot_label):
            rot.addWidget(w)
        rot.addStretch()
        g.addRow("Rotate", rot)
        self.r0, self.r1, self.c0, self.c1 = (_ispin(0, 100000, 0) for _ in range(4))
        self.r0.setToolTip("First row kept (stored image, row 0 = top)")
        self.r1.setToolTip("Row after the last row kept")
        self.c0.setToolTip("First column kept")
        self.c1.setToolTip("Column after the last column kept")
        for lab, a, b in (("Rows", self.r0, self.r1), ("Columns", self.c0, self.c1)):
            cr = QHBoxLayout()
            for w in (a, QLabel("to"), b, QLabel("px")):
                cr.addWidget(w)
            cr.addStretch()
            g.addRow(lab, cr)
        row = QHBoxLayout()
        b_zoom = QPushButton("Crop to zoom")
        b_zoom.setToolTip("Crop to the area currently zoomed in the view (whole pixels)")
        b_zoom.clicked.connect(self.crop_to_view_requested)
        b_reset = QPushButton("No crop")
        b_reset.setToolTip("Show the whole stored image")
        b_reset.clicked.connect(self._reset_crop)
        row.addWidget(b_zoom)
        row.addWidget(b_reset)
        row.addStretch()
        g.addRow("", row)
        lay.addWidget(geo)

        sb = QGroupBox("Scale bar")
        s = QFormLayout(sb)
        self.sb_show = QCheckBox("show")
        self.sb_show.setToolTip("Draw a scale bar computed from the stored pixel size")
        self.sb_show.setChecked(True)
        self.sb_auto = QCheckBox("auto length")
        self.sb_auto.setToolTip("A round length (1, 2 or 5 × 10ⁿ µm) near 20 % of the shown width")
        self.sb_auto.setChecked(True)
        self.sb_len = _dspin(0.001, 1e6, 100, 10, 3)
        self.sb_len.setSuffix(" µm")
        self.sb_len.setToolTip("Scale bar length when 'auto length' is off")
        r = QHBoxLayout()
        for w in (self.sb_show, self.sb_auto, self.sb_len):
            r.addWidget(w)
        r.addStretch()
        s.addRow(r)
        self.sb_pos = QComboBox()
        self.sb_pos.addItems(POSITIONS)
        self.sb_color = QComboBox()
        self.sb_color.addItems(["white", "black"])
        self.sb_font = _dspin(4, 30, 8, 0.5, 1)
        self.sb_font.setSuffix(" pt")
        self.sb_font.setToolTip("Label font size in the exported figure")
        self.sb_thick = _dspin(0.5, 12, 3, 0.5, 1)
        self.sb_thick.setSuffix(" pt")
        self.sb_thick.setToolTip("Bar thickness in the exported figure")
        self.sb_box = QCheckBox("contrast box")
        self.sb_box.setToolTip("Put the bar and label on a box of the opposite colour")
        self.sb_label = QLineEdit()
        self.sb_label.setPlaceholderText("auto (e.g. 100 µm)")
        self.sb_label.setToolTip("Leave empty to write the length automatically")
        self.sb_pos.setToolTip("Corner of the image where the bar is drawn")
        self.sb_color.setToolTip("Colour of the bar and its label")
        s.addRow("Position", self.sb_pos)
        r = QHBoxLayout()
        for w in (self.sb_color, self.sb_box):
            r.addWidget(w)
        r.addStretch()
        s.addRow("Colour", r)
        r = QHBoxLayout()
        for w in (QLabel("font"), self.sb_font, QLabel("bar"), self.sb_thick):
            r.addWidget(w)
        r.addStretch()
        s.addRow("Size", r)
        s.addRow("Label", self.sb_label)
        lay.addWidget(sb)

        ib = QGroupBox("Info bar")
        ib.setToolTip("Acquisition values under the image, read from the file")
        i = QVBoxLayout(ib)
        self.info_show = QCheckBox("show")
        self.info_show.setToolTip("Draw the info bar under the image")
        self.info_show.setChecked(True)
        i.addWidget(self.info_show)
        grid = QGridLayout()
        self.info_checks = {}
        tips = {"detector": "Image detector (e.g. SE1)", "hv": "Accelerating voltage", "wd": "Working distance",
                "hfw": "Horizontal field width of the shown image", "date": "Acquisition date (instrument clock)",
                "mag": "APEX magnification refers to its own display width (FORMAT.md 4); HFW is unambiguous"}
        for n, k in enumerate(INFO_ITEMS):
            c = QCheckBox(INFO_TEXT[k])
            c.setChecked(k in INFO_DEFAULT)
            c.setToolTip(tips.get(k, ""))
            self.info_checks[k] = c
            grid.addWidget(c, n // 3, n % 3)
        i.addLayout(grid)
        r = QHBoxLayout()
        self.info_font = _dspin(4, 30, 7, 0.5, 1)
        self.info_font.setSuffix(" pt")
        self.info_font.setToolTip("Info bar font size in the exported figure")
        r.addWidget(QLabel("font"))
        r.addWidget(self.info_font)
        r.addStretch()
        i.addLayout(r)
        lay.addWidget(ib)

        rg = QGroupBox("Analysis positions (REGION)")
        r = QHBoxLayout(rg)
        self.reg_show = QCheckBox("show")
        self.reg_show.setToolTip("Outline the spots and areas analysed in this field")
        self.reg_show.setChecked(True)
        self.reg_full = QCheckBox("outline whole-field areas")
        self.reg_full.setToolTip("Also outline 'Full Area' analyses that cover the whole field")
        r.addWidget(self.reg_show)
        r.addWidget(self.reg_full)
        r.addStretch()
        lay.addWidget(rg)

        ex = QGroupBox("Export")
        e = QHBoxLayout(ex)
        self.width_mm = _dspin(20, 500, 85, 5, 0)
        self.width_mm.setSuffix(" mm")
        self.width_mm.setToolTip("Width of the annotated figure (85 mm = one journal column)")
        e.addWidget(QLabel("width"))
        e.addWidget(self.width_mm)
        b_t = QPushButton("Raw TIFF…")
        b_t.setToolTip("The stored array, unchanged, with the pixel size in the TIFF resolution tags")
        b_t.clicked.connect(self.export_tiff_requested)
        b_f = QPushButton("Figure…")
        b_f.setToolTip("Annotated figure as shown: PDF + SVG + PNG, with a JSON record of every setting")
        b_f.clicked.connect(self.export_figure_requested)
        e.addWidget(b_t)
        e.addWidget(b_f)
        lay.addWidget(ex)
        lay.addStretch()

        for w in (self.black, self.white, self.gamma, self.sb_len, self.sb_font, self.sb_thick, self.info_font, self.width_mm):
            w.valueChanged.connect(self._emit)
        for w in (self.r0, self.r1, self.c0, self.c1):
            w.valueChanged.connect(self._emit)
        for w in (self.cmap, self.sb_pos, self.sb_color):
            w.currentIndexChanged.connect(self._emit)
        for w in (self.sb_show, self.sb_auto, self.sb_box, self.info_show, self.reg_show, self.reg_full, *self.info_checks.values()):
            w.toggled.connect(self._emit)
        self.sb_label.editingFinished.connect(self._emit)
        self.sb_auto.toggled.connect(lambda on: self.sb_len.setEnabled(not on))
        self.sb_len.setEnabled(False)

    def _emit(self, *_):
        if not self._loading:
            self.changed.emit()

    # ------------------------------------------------------------------ image
    def set_image(self, img: FovImage):
        """New image: crop and rotation reset (they are per image); display levels to the full dtype range."""
        self._loading = True
        self._shape = img.data.shape[:2]
        rows, cols = self._shape
        for w, hi, val in ((self.r0, rows - 1, 0), (self.r1, rows, rows), (self.c0, cols - 1, 0), (self.c1, cols, cols)):
            w.setRange(0, hi)
            w.setValue(val)
        self.rotation_deg = 0
        self.rot_label.setText("0°")
        lo, hi = dtype_range(img.data)
        self.black.setValue(lo)
        self.white.setValue(hi)
        self.gamma.setValue(1.0)
        self._data = img.data
        self.stats.setText(f"stored {img.data.dtype} {img.data.shape}, values {int(img.data.min())}–{int(img.data.max())}")
        self._loading = False

    def _auto(self):
        if getattr(self, "_data", None) is None:
            return
        lv = auto_levels(self._data)
        self._loading = True
        self.black.setValue(lv.black)
        self.white.setValue(lv.white)
        self._loading = False
        self.changed.emit()

    def _full(self):
        if getattr(self, "_data", None) is None:
            return
        lo, hi = dtype_range(self._data)
        self._loading = True
        self.black.setValue(lo)
        self.white.setValue(hi)
        self.gamma.setValue(1.0)
        self._loading = False
        self.changed.emit()

    def _rotate(self, quarter_turns_ccw: int):
        self.rotation_deg = (self.rotation_deg + 90 * quarter_turns_ccw) % 360
        self.rot_label.setText(ROT_TEXT[self.rotation_deg])
        self.changed.emit()

    def _reset_crop(self):
        self._loading = True
        rows, cols = self._shape
        self.r0.setValue(0)
        self.r1.setValue(rows)
        self.c0.setValue(0)
        self.c1.setValue(cols)
        self._loading = False
        self.changed.emit()

    def set_geometry(self, geom: Geometry):
        self._loading = True
        if geom.crop is not None:
            r0, r1, c0, c1 = geom.crop
            self.r0.setValue(r0)
            self.r1.setValue(r1)
            self.c0.setValue(c0)
            self.c1.setValue(c1)
        self.rotation_deg = geom.rotation_deg
        self.rot_label.setText(ROT_TEXT[self.rotation_deg])
        self._loading = False
        self.changed.emit()

    def geometry(self) -> Geometry:
        rows, cols = self._shape
        crop = (self.r0.value(), self.r1.value(), self.c0.value(), self.c1.value())
        return Geometry(None if crop == (0, rows, 0, cols) else crop, self.rotation_deg)

    def options(self) -> MicrographOptions:
        """Raises ValueError for an impossible setting (white <= black, empty crop)."""
        return MicrographOptions(
            levels=DisplayLevels(self.black.value(), self.white.value(), self.gamma.value()),
            geometry=self.geometry(), cmap=self.cmap.currentText(),
            scale_bar=self.sb_show.isChecked(), scale_length_um=None if self.sb_auto.isChecked() else self.sb_len.value(),
            scale_position=self.sb_pos.currentText(), scale_color=self.sb_color.currentText(),
            scale_font_pt=self.sb_font.value(), scale_label=self.sb_label.text().strip() or None,
            scale_box=self.sb_box.isChecked(), scale_bar_pt=self.sb_thick.value(),
            info_bar=self.info_show.isChecked(), info_items=tuple(k for k, c in self.info_checks.items() if c.isChecked()),
            info_font_pt=self.info_font.value(), regions=self.reg_show.isChecked(),
            regions_full_field=self.reg_full.isChecked(), width_mm=self.width_mm.value())


def value_at(data: np.ndarray, x_raw: float, y_raw: float):
    r, c = int(np.floor(y_raw)), int(np.floor(x_raw))
    if 0 <= r < data.shape[0] and 0 <= c < data.shape[1]:
        return r, c, data[r, c]
    return None
