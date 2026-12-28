"""Export dialog: a live preview of the exact figure that will be written, and a short form.

The preview is the figure itself (matplotlib, the same draw function as the files), rendered at screen resolution on
a white page: what you see is what the files hold. Settings kept between exports: size preset, font size, formats,
resolution, the data option, and every figure option (per kind of figure: spectra, map, field, line...).
"""

from __future__ import annotations

import dataclasses
import io
import logging
from pathlib import Path

import matplotlib as mpl
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from PySide6.QtCore import QSize, Qt, QTimer
from PySide6.QtGui import QColor, QImage, QPixmap
from PySide6.QtWidgets import (QApplication, QCheckBox, QColorDialog, QComboBox, QDialog, QDoubleSpinBox, QFileDialog,
                               QFormLayout, QFrame, QHBoxLayout, QLabel, QLineEdit, QListWidget, QListWidgetItem,
                               QPushButton, QScrollArea, QSizePolicy, QSpinBox, QToolButton, QVBoxLayout, QWidget)

from ..export.figures import save_figure
from ..export.paths import safe_name
from ..plot.style import DEFAULT, MM_PER_INCH, Style
from . import theme
from .views.base import FigureRequest
from .widgets import settings

log = logging.getLogger("edspresso.gui")

# Common journal column widths (Elsevier / ACS / RSC / Springer all fall within a few mm of these) and a 16:9 slide.
PRESETS = [("1 column (85 mm)", 85.0, None), ("1.5 columns (120 mm)", 120.0, None), ("2 columns (175 mm)", 175.0, None),
           ("Slide 16:9 (250 × 140 mm)", 250.0, 140.0), ("Custom", None, None)]
FORMATS = ("png", "pdf", "svg", "tif")
DPIS = (300, 600, 1200)
# colour choices offered by colour options (matplotlib colour names; "Custom…" opens a colour picker)
NAMED_COLORS = ("orange", "gold", "yellow", "white", "black", "red", "deepskyblue", "cyan", "lime", "magenta",
                "dimgray")
CUSTOM = "Custom…"


def styled(font_pt: float, dpi: int, base: Style = DEFAULT) -> Style:
    """The plot style at another font size (labels at the size, ticks and legend one point smaller) and resolution."""
    small = max(5.0, font_pt - 1)
    rc = {**base.rc, "font.size": font_pt, "axes.labelsize": font_pt, "axes.titlesize": font_pt,
          "xtick.labelsize": small, "ytick.labelsize": small, "legend.fontsize": small, "savefig.dpi": dpi}
    return dataclasses.replace(base, rc=rc)


class ExportDialog(QDialog):
    def __init__(self, request: FigureRequest, parent=None):
        super().__init__(parent)
        self.req = request
        self.setWindowTitle(f"Export figure: {request.what}")
        self.setModal(True)
        self._st = settings()
        self._rendering = False
        self.written: list[Path] = []

        # ---- preview
        self.page = QLabel()
        self.page.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.page.setObjectName("export_page")
        self.page.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Ignored)
        self.page.setMinimumSize(QSize(420, 300))
        self.size_note = QLabel("")
        self.size_note.setObjectName("muted")
        self.size_note.setWordWrap(True)
        left = QVBoxLayout()
        left.addWidget(self.page, 1)
        left.addWidget(self.size_note)

        # ---- form
        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        self.preset = QComboBox()
        for text, _, _ in PRESETS:
            self.preset.addItem(text)
        self.preset.setToolTip("Width of a journal column or of a slide")
        form.addRow("Size", self.preset)
        self.width = QDoubleSpinBox()
        self.width.setRange(30, 400)
        self.width.setDecimals(0)
        self.width.setSuffix(" mm")
        self.width.setKeyboardTracking(False)
        self.width.setToolTip("Figure width")
        self.height = QDoubleSpinBox()
        self.height.setRange(20, 400)
        self.height.setDecimals(0)
        self.height.setSuffix(" mm")
        self.height.setKeyboardTracking(False)
        self.height.setToolTip("Figure height (set by the content for images and map grids)")
        wh = QHBoxLayout()
        wh.addWidget(self.width)
        wh.addWidget(QLabel("×"))
        wh.addWidget(self.height)
        form.addRow("Width × height", wh)
        self.font = QSpinBox()
        self.font.setRange(5, 24)
        self.font.setSuffix(" pt")
        self.font.setKeyboardTracking(False)
        self.font.setToolTip("Text size of labels (ticks and legend one point smaller). Journals ask for 6–9 pt at "
                             "the printed size")
        form.addRow("Text", self.font)
        self.title = QLineEdit()
        self.title.setPlaceholderText("none")
        self.title.setToolTip("Optional title drawn on the figure")
        form.addRow("Title", self.title)
        self.opts: dict[str, QWidget] = {}
        self._kinds: dict[str, str] = {}
        group = None
        for o in request.options:
            if o.group and o.group != group:
                group = o.group
                head = QLabel(o.group)
                head.setObjectName("section")
                form.addRow(head)
            w = self._option_widget(o)
            w.setToolTip(o.tip)
            if self._kinds[o.key] == "bool":
                form.addRow("", w)
            else:
                form.addRow(o.label, w)
            self.opts[o.key] = w
        sep = QFrame()
        sep.setFrameShape(QFrame.Shape.HLine)
        form.addRow(sep)
        fm = QHBoxLayout()
        self.fmt: dict[str, QCheckBox] = {}
        for f in FORMATS:
            cb = QCheckBox(f.upper())
            cb.setToolTip({"png": "Raster at the resolution below", "pdf": "Vector; text kept as text (Type 42 fonts)",
                           "svg": "Vector; text kept as text", "tif": "Raster at the resolution below (LZW)"}[f])
            fm.addWidget(cb)
            self.fmt[f] = cb
        fm.addStretch(1)
        form.addRow("Formats", fm)
        self.dpi = QComboBox()
        for d in DPIS:
            self.dpi.addItem(f"{d} dpi", d)
        self.dpi.setToolTip("Resolution of PNG and TIFF (600 dpi suits most journals for line art with images)")
        form.addRow("Resolution", self.dpi)
        self.data = QCheckBox("Also the data behind it")
        self.data.setToolTip("CSV / MSA / TIFF of the numbers drawn, next to the figure")
        self.data.setEnabled(request.data_export is not None)
        form.addRow("", self.data)
        self.folder = QLineEdit(str(request.folder))
        self.folder.setToolTip("Output folder (never the folder of the raw file)")
        browse = QToolButton()
        browse.setText("…")
        browse.setToolTip("Choose the folder")
        browse.clicked.connect(self._browse)
        fr = QHBoxLayout()
        fr.addWidget(self.folder, 1)
        fr.addWidget(browse)
        form.addRow("Folder", fr)
        self.name = QLineEdit(safe_name(request.suggested_name))
        self.name.setToolTip("File name without extension; a JSON record of sources and settings is written with it")
        form.addRow("Name", self.name)

        buttons = QHBoxLayout()
        self.copy_button = QPushButton("Copy image")
        self.copy_button.setToolTip("The figure as an image on the clipboard (at the chosen resolution)")
        self.copy_button.clicked.connect(self._copy)
        self.save_button = QPushButton("Save")
        self.save_button.setDefault(True)
        self.save_button.setToolTip("Write the chosen formats and the JSON record")
        self.save_button.clicked.connect(self._save)
        close = QPushButton("Close")
        close.setToolTip("Close without writing")
        close.clicked.connect(self.reject)
        buttons.addWidget(self.copy_button)
        buttons.addStretch(1)
        buttons.addWidget(close)
        buttons.addWidget(self.save_button)
        self.status = QLabel("")
        self.status.setWordWrap(True)
        self.status.setObjectName("muted")

        right_w = QWidget()
        rl = QVBoxLayout(right_w)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.addLayout(form)
        rl.addStretch(1)
        rl.addWidget(self.status)
        rl.addLayout(buttons)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setWidget(right_w)
        scroll.setMinimumWidth(right_w.minimumSizeHint().width() + 24)
        lay = QHBoxLayout(self)
        lay.addLayout(left, 3)
        lay.addWidget(scroll, 2)

        self._restore()
        self.preset.currentIndexChanged.connect(self._preset_changed)
        for w in (self.width, self.height, self.font):
            w.valueChanged.connect(self._schedule)
        self.title.textChanged.connect(self._schedule)
        self.dpi.currentIndexChanged.connect(self._remember)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(180)
        self._timer.timeout.connect(self.render_preview)
        self.resize(1100, 680)
        self._sync_height()
        self.render_preview()

    # ------------------------------------------------------------------ option widgets
    def _option_widget(self, o) -> QWidget:
        d = o.default
        kind = o.kind or ("bool" if isinstance(d, bool) else "number" if isinstance(d, (int, float)) else "choice")
        self._kinds[o.key] = kind
        saved = self._st.value(f"export/{self.req.kind}/{o.key}") if o.remember else None
        if kind == "bool":
            w = QCheckBox(o.label)
            w.setChecked(str(saved).lower() == "true" if saved is not None else bool(d))
            w.toggled.connect(self._schedule)
        elif kind == "number":
            w = QDoubleSpinBox()
            lo, hi, step = o.range or (0.0, 100.0, 1.0)
            w.setRange(lo, hi)
            w.setSingleStep(step)
            w.setDecimals(0 if float(step).is_integer() else 1)
            w.setSuffix(o.suffix)
            w.setKeyboardTracking(False)
            try:
                w.setValue(float(saved) if saved is not None else float(d))
            except (TypeError, ValueError):
                w.setValue(float(d))
            w.valueChanged.connect(self._schedule)
        elif kind == "text":
            w = QLineEdit(str(saved) if saved is not None else str(d))
            w.textChanged.connect(self._schedule)
        elif kind == "multi":
            w = QListWidget()
            on = None if saved in (None, "") else ([saved] if isinstance(saved, str) else list(saved))
            texts = {t for t, _ in d}
            # the same items as last time: keep the user's ticks. An empty selection is not carried over: a list
            # that had no item (a field with no region) would untick every item of the next one.
            use_saved = bool(on) and set(on) <= texts
            for text, checked in d:
                it = QListWidgetItem(text)
                it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                state = (text in on) if use_saved else checked
                it.setCheckState(Qt.CheckState.Checked if state else Qt.CheckState.Unchecked)
                w.addItem(it)
            w.setMaximumHeight(min(150, 22 * max(3, len(d)) + 6))
            w.itemChanged.connect(self._schedule)
        elif kind == "color":
            w = QComboBox()
            names = [str(d)] + [c for c in NAMED_COLORS if c != str(d)]
            if saved and str(saved) not in names and QColor(str(saved)).isValid():
                names.insert(0, str(saved))
            w.addItems(names + [CUSTOM])
            if saved and str(saved) in names:
                w.setCurrentText(str(saved))
            w.activated.connect(self._color_chosen(w))
            w.currentIndexChanged.connect(self._schedule)
        else:
            w = QComboBox()
            items = [str(x) for x in d]
            w.addItems(items)
            if saved is not None and str(saved) in items:
                w.setCurrentText(str(saved))
            w.currentIndexChanged.connect(self._schedule)
        return w

    def _color_chosen(self, w: QComboBox):
        def slot(i):
            if w.itemText(i) != CUSTOM:
                return
            prev = w.itemText(0)
            c = QColorDialog.getColor(QColor(prev) if QColor(prev).isValid() else QColor("orange"), self, "Colour")
            w.blockSignals(True)
            if c.isValid():
                w.insertItem(0, c.name())
                w.setCurrentIndex(0)
            else:
                w.setCurrentIndex(0)
            w.blockSignals(False)
            self._schedule()
        return slot

    def _option_value(self, key: str):
        w, kind = self.opts[key], self._kinds[key]
        if kind == "bool":
            return w.isChecked()
        if kind == "number":
            return float(w.value())
        if kind == "text":
            return w.text()
        if kind == "multi":
            return [w.item(i).text() for i in range(w.count()) if w.item(i).checkState() == Qt.CheckState.Checked]
        return w.currentText()

    # ------------------------------------------------------------------ settings
    def _restore(self):
        st = self._st
        pi = int(st.value(f"export/preset_{self.req.kind}", -1))
        if pi < 0:
            pi = min(range(len(PRESETS) - 1), key=lambda i: abs((PRESETS[i][1] or 0) - self.req.width_mm))
        self.preset.setCurrentIndex(pi)
        w = PRESETS[pi][1] or float(st.value("export/custom_width", self.req.width_mm))
        self.width.setValue(w)
        self.height.setValue(PRESETS[pi][2] or self.req.height_mm)
        self.width.setEnabled(PRESETS[pi][1] is None)
        self.font.setValue(int(st.value("export/font_pt", 8)))
        fmts = st.value("export/formats", ["png", "pdf", "svg"])
        fmts = [fmts] if isinstance(fmts, str) else list(fmts)
        for f, cb in self.fmt.items():
            cb.setChecked(f in fmts)
        self.dpi.setCurrentIndex(max(0, self.dpi.findData(int(st.value("export/dpi", 600)))))
        self.data.setChecked(self.data.isEnabled() and str(st.value("export/data", "false")).lower() == "true")

    def _remember(self, *_):
        st = self._st
        st.setValue(f"export/preset_{self.req.kind}", self.preset.currentIndex())
        keep = {o.key for o in self.req.options if o.remember}
        for k in self.opts:
            if k in keep:
                st.setValue(f"export/{self.req.kind}/{k}", self._option_value(k))
        if PRESETS[self.preset.currentIndex()][1] is None:
            st.setValue("export/custom_width", self.width.value())
        st.setValue("export/font_pt", self.font.value())
        st.setValue("export/formats", [f for f, cb in self.fmt.items() if cb.isChecked()] or ["png"])
        st.setValue("export/dpi", self.dpi.currentData())
        st.setValue("export/data", self.data.isChecked())

    def _preset_changed(self, i):
        _, w, h = PRESETS[i]
        self.width.setEnabled(w is None)
        self.width.blockSignals(True)
        if w is not None:
            self.width.setValue(w)
        self.width.blockSignals(False)
        if h is not None:
            self.height.blockSignals(True)
            self.height.setValue(h)
            self.height.blockSignals(False)
        self._schedule()

    def values(self) -> dict:
        s = {"width_mm": float(self.width.value()), "height_mm": float(self.height.value()),
             "font_pt": float(self.font.value()), "title": self.title.text().strip()}
        for k in self.opts:
            s[k] = self._option_value(k)
        s["style"] = styled(s["font_pt"], int(self.dpi.currentData()))
        return s

    def _sync_height(self):
        s = self.values()
        fixed = self.req.height_for is not None or self.req.aspect is not None
        slide = PRESETS[self.preset.currentIndex()][2] is not None
        if fixed and not slide:
            h = (self.req.height_for(s["width_mm"], s) if self.req.height_for is not None
                 else s["width_mm"] * self.req.aspect)
            self.height.blockSignals(True)
            self.height.setValue(round(h))
            self.height.blockSignals(False)
        self.height.setEnabled(not fixed or slide)

    def _schedule(self, *_):
        self._timer.start()

    # ------------------------------------------------------------------ figure
    def build(self) -> tuple[Figure, dict]:
        self._sync_height()
        s = self.values()
        with mpl.rc_context(s["style"].rc):
            fig = Figure(figsize=(s["width_mm"] / MM_PER_INCH, s["height_mm"] / MM_PER_INCH),
                         layout="constrained" if self.req.height_for is None and self.req.aspect is None else None)
            rec = self.req.draw(fig, s)
        rec = {**rec, "export": {"width_mm": s["width_mm"], "height_mm": s["height_mm"], "font_pt": s["font_pt"],
                                 "options": {k: v for k, v in s.items() if k not in ("style",)}}}
        return fig, rec

    def render_preview(self):
        try:
            fig, _ = self.build()
        except Exception as exc:  # noqa: BLE001 shown to the user, never a traceback
            log.warning("export preview: %s", exc)
            self.page.setText(f"Cannot draw this figure: {exc}")
            return
        avail_w, avail_h = max(200, self.page.width() - 24), max(150, self.page.height() - 24)
        w_in, h_in = fig.get_figwidth(), fig.get_figheight()
        dpi = max(30.0, min(avail_w / w_in, avail_h / h_in))
        buf = io.BytesIO()
        FigureCanvasAgg(fig)
        with mpl.rc_context(self.values()["style"].rc):
            fig.savefig(buf, format="png", dpi=dpi, facecolor="white")
        img = QImage.fromData(buf.getvalue(), "PNG")
        self.page.setPixmap(QPixmap.fromImage(img))
        t = theme.tokens()
        self.page.setStyleSheet(f"QLabel#export_page {{ background: {t.paper}; }}")
        self.size_note.setText(f"{self.width.value():.0f} × {self.height.value():.0f} mm at {self.font.value()} pt; "
                               f"preview at {dpi:.0f} dpi (screen). "
                               f"The files hold exactly this figure.")

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        if hasattr(self, "_timer"):
            self._schedule()

    def _browse(self):
        d = QFileDialog.getExistingDirectory(self, "Output folder", self.folder.text())
        if d:
            self.folder.setText(d)

    def _copy(self):
        fig, _ = self.build()
        buf = io.BytesIO()
        FigureCanvasAgg(fig)
        fig.savefig(buf, format="png", dpi=int(self.dpi.currentData()), facecolor="white")
        QApplication.clipboard().setImage(QImage.fromData(buf.getvalue(), "PNG"))
        self.status.setText(f"copied: {self.width.value():.0f} × {self.height.value():.0f} mm at "
                            f"{self.dpi.currentData()} dpi")

    def _save(self):
        fmts = tuple(f for f, cb in self.fmt.items() if cb.isChecked())
        if not fmts:
            self.status.setText("Tick at least one format.")
            return
        folder = Path(self.folder.text().strip())
        name = safe_name(self.name.text().strip() or self.req.suggested_name)
        base = folder / name
        self._remember()
        try:
            fig, rec = self.build()
            files = save_figure(fig, base, rec, self.values()["style"], fmts)
            if self.data.isChecked() and self.req.data_export is not None:
                files += self.req.data_export(folder / f"{name}_data")
        except OSError as exc:
            self.status.setText(f"Could not write to {folder}: {exc.strerror or exc} (a file open in another "
                                f"program?)")
            return
        self.written = files
        self.status.setText(f"wrote {len(files)} files → {folder}")
        log.info("figure exported: %s (%s)", base, ", ".join(fmts))
        self.accept()
