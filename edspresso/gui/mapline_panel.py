"""Side panels for spectrum maps (Map tab) and line scans (Line tab). Display choices only; the data are never changed."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (QCheckBox, QComboBox, QFormLayout, QGroupBox, QHBoxLayout, QLabel, QListWidget,
                               QListWidgetItem, QPushButton, QSpinBox, QVBoxLayout, QWidget)

from .widgets import wrapping_label

MAP_CMAPS = ["viridis", "magma", "cividis", "gray"]


class MapPanel(QWidget):
    changed = Signal()
    whole_map_requested = Signal()
    export_spectrum_requested = Signal()
    export_map_requested = Signal()

    def __init__(self):
        super().__init__()
        lay = QVBoxLayout(self)

        show = QGroupBox("Show")
        show.setToolTip("What the map view draws; display only, the stored maps are never changed")
        f = QFormLayout(show)
        self.layer = QComboBox()
        self.layer.setToolTip("Element maps are APEX's stored counts per pixel in each element's energy window; "
                              "'all channels' is the stored total counts per pixel; phases are drawn in the "
                              "colours APEX stored")
        self.layer.currentIndexChanged.connect(self.changed)
        f.addRow("Layer", self.layer)
        self.cmap = QComboBox()
        self.cmap.addItems(MAP_CMAPS)
        self.cmap.currentIndexChanged.connect(self.changed)
        self.layer.currentIndexChanged.connect(self._sync_cmap)
        self._sync_cmap()
        f.addRow("Colour map", self.cmap)
        lay.addWidget(show)

        spec = QGroupBox("Spectrum")
        spec.setToolTip("Spectrum under the map: the whole map, one pixel or a box of pixels")
        s = QVBoxLayout(spec)
        s.addWidget(wrapping_label("Click a pixel on the map for its spectrum, or drag a box to sum the pixels "
                                   "inside it.", "hint"))
        self.region_label = wrapping_label("Whole map (stored sum spectrum)", "hint")
        s.addWidget(self.region_label)
        self.log_y = QCheckBox("Log counts")
        self.log_y.setToolTip("Symmetric log axis (linear below 1 count): shows small peaks; display only")
        self.log_y.toggled.connect(self.changed)
        s.addWidget(self.log_y)
        row = QHBoxLayout()
        b_whole = QPushButton("Whole map")
        b_whole.setToolTip("Back to the stored sum spectrum of the whole map")
        b_whole.clicked.connect(self.whole_map_requested)
        b_exp = QPushButton("Export spectrum…")
        b_exp.setToolTip("The spectrum shown, as CSV + EMSA/MSA (raw counts; the pixels summed are written in the file)")
        b_exp.clicked.connect(self.export_spectrum_requested)
        row.addWidget(b_whole)
        row.addWidget(b_exp)
        row.addStretch()
        s.addLayout(row)
        lay.addWidget(spec)

        exp = QGroupBox("Export the map")
        exp.setToolTip("Every stored element map, the total counts and the electron image as raw TIFFs with the pixel "
                       "size, a CSV of totals and a PDF/SVG/PNG figure of all maps")
        e = QVBoxLayout(exp)
        self.cube = QCheckBox("Include the spectrum cube (.npy)")
        self.cube.setToolTip("All pixel spectra as one NumPy array (rows × columns × channels, as stored). "
                             "Large: 1.2 GB for a 1024 × 800 map")
        e.addWidget(self.cube)
        b_map = QPushButton("Export map set…")
        b_map.setToolTip("Choose a folder; files are named after the map")
        b_map.clicked.connect(self.export_map_requested)
        row = QHBoxLayout()
        row.addWidget(b_map)
        row.addStretch()
        e.addLayout(row)
        lay.addWidget(exp)

        self.info = wrapping_label("", "hint")
        self.info.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.info)
        lay.addStretch()

    def _sync_cmap(self, *_):
        counts = self.current_layer() not in ("electron", "phases")
        self.cmap.setEnabled(counts)
        self.cmap.setToolTip("Colour map of count layers (each layer spans its own min..max)" if counts else
                             "Not available for this layer: the electron image is drawn in grey, phases in the "
                             "colours APEX stored")

    def set_layers(self, layers: list[tuple[str, str]], keep: str | None = None):
        """Fill the layer list; keep the current layer when the new map has it (same element, next map)."""
        cur = keep if keep is not None else self.layer.currentData()
        self.layer.blockSignals(True)
        self.layer.clear()
        for key, text in layers:
            self.layer.addItem(text, key)
        i = self.layer.findData(cur) if cur is not None else -1
        self.layer.setCurrentIndex(i if i >= 0 else 0)
        self.layer.blockSignals(False)
        self._sync_cmap()

    def current_layer(self) -> str | None:
        return self.layer.currentData()


class LinePanel(QWidget):
    changed = Signal()
    export_line_requested = Signal()
    export_spectrum_requested = Signal()

    def __init__(self):
        super().__init__()
        lay = QVBoxLayout(self)

        prof = QGroupBox("Profiles")
        prof.setToolTip("Counts in each element's energy window at every point, as stored by APEX")
        p = QVBoxLayout(prof)
        self.profiles = QListWidget()
        self.profiles.setToolTip("Tick the profiles to draw")
        self.profiles.setMaximumHeight(170)
        self.profiles.itemChanged.connect(self.changed)
        p.addWidget(self.profiles)
        self.per_second = QCheckBox("Counts per second")
        self.per_second.setToolTip("Divide the counts by the dwell time per point (recorded in the exports); "
                                   "off = counts per point as stored")
        self.per_second.toggled.connect(self.changed)
        p.addWidget(self.per_second)
        lay.addWidget(prof)

        pt = QGroupBox("Point spectrum")
        pt.setToolTip("Spectrum of one point of the line; click a profile to pick the point")
        f = QFormLayout(pt)
        prow = QHBoxLayout()
        self.point = QSpinBox()
        self.point.setRange(-1, 0)
        self.point.setSpecialValueText("line sum")
        self.point.setKeyboardTracking(False)
        self.point.setToolTip("Point index along the line, from 0 at the start; 'line sum' = the stored sum spectrum")
        self.point.valueChanged.connect(self.changed)
        self.point_of = QLabel("")
        self.point_of.setToolTip("Number of points stored on the line")
        prow.addWidget(self.point)
        prow.addWidget(self.point_of)
        prow.addStretch()
        f.addRow("Point", prow)
        self.log_y = QCheckBox("Log counts")
        self.log_y.setToolTip("Symmetric log axis (linear below 1 count); display only")
        self.log_y.toggled.connect(self.changed)
        f.addRow("", self.log_y)
        lay.addWidget(pt)

        exp = QGroupBox("Export")
        exp.setToolTip("Raw values; every file says where its numbers come from")
        e = QHBoxLayout(exp)
        b_line = QPushButton("Export line…")
        b_line.setToolTip("Profiles CSV, every point spectrum CSV, and a PDF/SVG/PNG figure of the profiles")
        b_line.clicked.connect(self.export_line_requested)
        b_sp = QPushButton("Export spectrum…")
        b_sp.setToolTip("The spectrum shown (one point or the line sum), as CSV + EMSA/MSA")
        b_sp.clicked.connect(self.export_spectrum_requested)
        e.addWidget(b_line)
        e.addWidget(b_sp)
        e.addStretch()
        lay.addWidget(exp)

        self.info = wrapping_label("", "hint")
        self.info.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.info)
        lay.addStretch()

    def set_line(self, labels: list[str], n_points: int):
        keep = set(self.selected_labels() or [])
        self.blockSignals(True)
        self.profiles.blockSignals(True)
        self.profiles.clear()
        for lab in labels:
            it = QListWidgetItem(lab)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Checked if (not keep or lab in keep) else Qt.CheckState.Unchecked)
            self.profiles.addItem(it)
        self.profiles.blockSignals(False)
        self.point.blockSignals(True)
        self.point.setRange(-1, max(0, n_points - 1))
        self.point.setValue(-1)
        self.point.blockSignals(False)
        self.point_of.setText(f"of 0–{n_points - 1}")
        self.blockSignals(False)

    def selected_labels(self) -> list[str]:
        return [self.profiles.item(i).text() for i in range(self.profiles.count())
                if self.profiles.item(i).checkState() == Qt.CheckState.Checked]

    def current_point(self) -> int | None:
        v = self.point.value()
        return None if v < 0 else v

    def set_point(self, i: int | None):
        self.point.setValue(-1 if i is None else i)
