"""The Elements panel: the one set of marked elements every view shares, and the identification tools.

- ElementSet: marked elements in marking order, each with a stable colour used everywhere (spectrum markers, map tiles,
  RGB channels, profiles, exported figures). A colour can be chosen per element (kept between sessions). Display
  options (all lines, escape peaks, sum peaks) live here too, so every view agrees.
- ElementsPanel: compact periodic table (click = mark / unmark, right-click = colour, mark only this), the marked list
  with overlap checks, and the peak
  identification list filled when a spectrum is clicked (candidates within the detector FWHM, escape and sum peaks of
  the marked elements). Line energies: xraylib (core.lines.SOURCE).
"""

from __future__ import annotations

from PySide6.QtCore import QObject, QSize, Qt, Signal
from PySide6.QtGui import QAction, QColor, QFont, QFontMetrics
from PySide6.QtWidgets import (QColorDialog, QGridLayout, QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QMenu,
                               QSizePolicy, QToolButton, QVBoxLayout, QWidget)

from ..core import identify
from ..core import lines as xlines
from ..io.elements import atomic_number, symbol
from . import theme
from .periodic_table import table_position

ROLE_Z = Qt.ItemDataRole.UserRole
ROLE_KIND = Qt.ItemDataRole.UserRole + 1
Z_TABLE_MAX = 94  # Pu: the last element with tabulated lines in core.lines


class ElementSet(QObject):
    """Marked elements (ordered) with stable colours, and the line-display options shared by every view."""

    changed = Signal()
    preview_changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._zs: list[int] = []
        self._slot: dict[int, int] = {}  # z -> colour slot, kept while marked
        self.all_lines = False  # False: alpha lines only (with their beta partner markers shorter)
        self.escape = False
        self.sums = False
        self.preview: int | None = None  # candidate element shown dashed while hovered
        self._custom: dict[int, str] = {}  # z -> colour chosen by the user (both schemes, screen and figures)
        self._load_custom()

    # ---- marked elements
    @property
    def zs(self) -> list[int]:
        return list(self._zs)

    def __contains__(self, z) -> bool:
        return z in self._slot

    def color(self, z: int, scheme: str | None = None) -> str:
        """Colour of an element: the user's choice, else its palette slot (scheme None = the window's scheme;
        'light' for figures, which are always on white)."""
        if z in self._custom:
            return self._custom[z]
        if z not in self._slot:
            return theme.tokens().action  # a candidate preview
        pal = theme.element_palette(scheme)
        return pal[self._slot[z] % len(pal)]

    # ---- colours chosen by the user
    def custom_color(self, z: int) -> str | None:
        return self._custom.get(z)

    def set_color(self, z: int, color: str | None):
        """Give an element its own colour (None: back to the palette). Kept in the settings file."""
        if color:
            self._custom[int(z)] = QColor(color).name()
        else:
            self._custom.pop(int(z), None)
        self._save_custom()
        self.changed.emit()

    def _load_custom(self):
        from .widgets import settings
        raw = str(settings().value("element_colors", "") or "")
        for part in raw.split(";"):
            if "=" in part:
                k, v = part.split("=", 1)
                if k.strip().isdigit() and QColor(v.strip()).isValid():
                    self._custom[int(k)] = QColor(v.strip()).name()

    def _save_custom(self):
        from .widgets import settings
        settings().setValue("element_colors", ";".join(f"{z}={c}" for z, c in sorted(self._custom.items())))

    def slot(self, z: int) -> int | None:
        """Colour slot of a marked element (exports use the light palette at the same slot)."""
        return self._slot.get(z)

    def _free_slot(self) -> int:
        used = set(self._slot.values())
        return next(i for i in range(len(used) + 1) if i not in used)

    def set(self, zs, emit: bool = True):
        zs = [int(z) for z in dict.fromkeys(zs) if xlines.has_lines(int(z))]
        keep = {z: s for z, s in self._slot.items() if z in zs}
        self._slot = keep
        self._zs = []
        for z in zs:
            if z not in self._slot:
                self._slot[z] = self._free_slot()
            self._zs.append(z)
        if emit:
            self.changed.emit()

    def add(self, z: int):
        if z not in self._slot and xlines.has_lines(z):
            self.set(self._zs + [z])

    def remove(self, z: int):
        if z in self._slot:
            self.set([x for x in self._zs if x != z])

    def toggle(self, z: int):
        self.remove(z) if z in self._slot else self.add(z)

    def only(self, z: int):
        self.set([z])

    def clear(self):
        self.set([])

    def set_option(self, name: str, value: bool):
        setattr(self, name, bool(value))
        self.changed.emit()

    def set_preview(self, z: int | None):
        if z != self.preview:
            self.preview = z
            self.preview_changed.emit()


class _Cell(QToolButton):
    def __init__(self, z: int):
        super().__init__()
        self.z = z
        self.setObjectName("pt_cell")
        self.setText(symbol(z))
        self.setAutoRaise(False)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)


class ElementsPanel(QWidget):
    """Right-hand dock content. The main window feeds it the active view's context with `set_context`."""

    mark_all_requested = Signal()

    def __init__(self, elements: ElementSet, parent=None):
        super().__init__(parent)
        self.elements = elements
        self._beam_kev: float | None = None
        self._edax: set[int] = set()
        self._fwhm_at = None  # energy keV -> FWHM eV of the active spectrum
        self._candidates_z: set[int] = set()
        self._peak_kev: float | None = None

        lay = QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 6, 6)
        lay.setSpacing(4)

        head = QHBoxLayout()
        title = QLabel("Periodic table")
        title.setObjectName("section")
        head.addWidget(title)
        head.addStretch(1)
        self.options_button = QToolButton()
        self.options_button.setText("Lines ▾")
        self.options_button.setToolTip("Which lines are drawn for the marked elements; escape and sum peaks")
        self.options_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.options_button.setMenu(self._options_menu())
        head.addWidget(self.options_button)
        lay.addLayout(head)

        grid = QGridLayout()
        grid.setSpacing(1)
        grid.setContentsMargins(0, 0, 0, 0)
        self.cells: dict[int, _Cell] = {}
        for z in range(1, Z_TABLE_MAX + 1):
            r, c = table_position(z)
            cell = _Cell(z)
            cell.setEnabled(xlines.has_lines(z))
            cell.clicked.connect(self._cell_clicked(z))
            cell.customContextMenuRequested.connect(self._cell_menu_slot(z))
            grid.addWidget(cell, r + (1 if r >= 8 else 0), c)
            self.cells[z] = cell
        grid.setRowMinimumHeight(8, 5)  # gap above the f-block
        self._size_cells()
        table = QWidget()
        table.setLayout(grid)
        table.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        lay.addWidget(table, 0, Qt.AlignmentFlag.AlignHCenter)
        self.legend = QLabel("")
        self.legend.setObjectName("muted")
        self.legend.setWordWrap(True)
        self.legend.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        lay.addWidget(self.legend)

        mh = QHBoxLayout()
        lab = QLabel("Marked")
        lab.setObjectName("section")
        mh.addWidget(lab)
        mh.addStretch(1)
        self.edax_button = QToolButton()
        self.edax_button.setText("EDAX set")
        self.edax_button.setToolTip("Mark the elements EDAX identified in the spectra of the active view")
        self.edax_button.clicked.connect(self.mark_all_requested.emit)
        mh.addWidget(self.edax_button)
        self.clear_button = QToolButton()
        self.clear_button.setText("Clear")
        self.clear_button.setToolTip("Unmark every element (maps and profiles of unmarked elements are hidden)")
        self.clear_button.clicked.connect(self.elements.clear)
        mh.addWidget(self.clear_button)
        lay.addLayout(mh)
        self.marked = QListWidget()
        self.marked.setToolTip("Marked elements: their main line and any line of another marked element closer than "
                               "the detector FWHM (not resolved). Click a row to unmark it; right-click for its colour")
        self.marked.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.marked.customContextMenuRequested.connect(self._marked_menu)
        self.marked.itemClicked.connect(self._marked_clicked)
        self.marked.setWordWrap(True)
        self.marked.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        lay.addWidget(self.marked, 2)

        self.peak_title = QLabel("Identify a peak")
        self.peak_title.setObjectName("section")
        lay.addWidget(self.peak_title)
        self.peaks = QListWidget()
        self.peaks.setWordWrap(True)
        self.peaks.setMouseTracking(True)
        self.peaks.setToolTip("Lines within one detector FWHM of the clicked energy (best first; an order, not a "
                              "probability). Click a row to mark or unmark its element; hover to preview its lines")
        self.peaks.itemClicked.connect(self._peak_clicked)
        self.peaks.itemEntered.connect(self._peak_hovered)
        self.peaks.viewport().installEventFilter(self)
        lay.addWidget(self.peaks, 3)
        self._hint_peaks()

        self.elements.changed.connect(self.refresh)
        self.refresh()

    # ------------------------------------------------------------------ context from the active view
    def set_context(self, beam_kev: float | None, edax_zs, fwhm_at=None):
        self._beam_kev = beam_kev
        self._edax = set(edax_zs or [])
        self._fwhm_at = fwhm_at
        self.edax_button.setEnabled(bool(self._edax))
        self.edax_button.setToolTip("Mark the elements EDAX identified in the spectra of the active view" if self._edax
                                    else "Not available: the active view has no EDAX element list")
        self.refresh()

    # ------------------------------------------------------------------ periodic table
    def _cell_clicked(self, z):
        def slot(*_):
            self.elements.toggle(z)
        return slot

    def _cell_menu_slot(self, z):
        def slot(pos):
            self.cell_menu(z).exec(self.cells[z].mapToGlobal(pos))
        return slot

    def cell_menu(self, z: int) -> QMenu:
        """Right-click on an element (table cell or marked row): mark, unmark, only this, its colour."""
        menu = QMenu(self)
        menu.setToolTipsVisible(True)
        sym = symbol(z)
        if z in self.elements:
            menu.addAction(f"Unmark {sym}", lambda: self.elements.remove(z))
        else:
            menu.addAction(f"Mark {sym}", lambda: self.elements.add(z)).setEnabled(xlines.has_lines(z))
        menu.addAction(f"Mark only {sym}", lambda: self.elements.only(z)).setEnabled(xlines.has_lines(z))
        menu.addSeparator()
        menu.addAction(f"Colour of {sym}…", lambda: self.choose_color(z)).setEnabled(xlines.has_lines(z))
        a = menu.addAction("Default colour", lambda: self.elements.set_color(z, None))
        a.setEnabled(self.elements.custom_color(z) is not None)
        a.setToolTip("Back to the colour of its place in the marked list")
        if self.elements.zs:
            menu.addSeparator()
            menu.addAction("Unmark all", self.elements.clear)
        return menu

    def choose_color(self, z: int):
        c = QColorDialog.getColor(QColor(self.elements.color(z)), self, f"Colour of {symbol(z)}")
        if c.isValid():
            self.elements.set_color(z, c.name())
            if z not in self.elements:
                self.elements.add(z)

    def _cell_tip(self, z: int) -> str:
        tip = f"{symbol(z)}, Z = {z}"
        beam = self._beam_kev
        ls = xlines.excited_lines(z, beam) if beam else list(xlines.element_lines(z))
        main = [ln for ln in ls if ln.rank <= 2][:6]
        if main:
            tip += "\n" + "\n".join(f"{ln.label}  {ln.energy_kev:.3f} keV" for ln in main)
        elif beam and xlines.element_lines(z):
            tip += f"\nno line excited at {beam:g} kV"
        if z in self._edax:
            tip += "\nidentified by EDAX"
        if z in self._candidates_z:
            tip += "\ncandidate for the clicked peak"
        tip += "\nclick to mark or unmark; right-click for its colour or to mark it alone"
        return tip

    def _size_cells(self):
        """Cells sized from the text (bold 'Mg' plus a little air): they follow View > Text size."""
        small = QFont()
        small.setPointSizeF(max(6.5, QFont().pointSizeF() * 0.8))
        bold = QFont(small)
        bold.setBold(True)
        fm = QFontMetrics(bold)
        size = QSize(fm.horizontalAdvance("Mg") + 3, fm.height() + 3)
        for z, cell in self.cells.items():
            f = QFont(small)
            f.setBold(z in self._edax)
            f.setUnderline(z in self._edax)
            cell.setFont(f)
            cell.setFixedSize(size)

    def restyle(self):
        self._size_cells()
        self.refresh()

    def _style_cells(self):
        t = theme.tokens()
        for z, cell in self.cells.items():
            if not cell.isEnabled():
                cell.setToolTip(f"{symbol(z)}, Z = {z}\nno EDS line in the line database")
                cell.setStyleSheet("")
                continue
            excited = (not self._beam_kev) or bool(xlines.excited_lines(z, self._beam_kev))
            css = []
            if z in self.elements:
                bg = self.elements.color(z)
                ink = t.card if theme.contrast(t.card, bg) >= theme.contrast(t.ink, bg) else t.ink
                css.append(f"background: {bg}; color: {ink}; border-color: {bg};")
            elif not excited:
                css.append(f"color: {t.muted}; background: {t.paper};")
            if z in self._candidates_z:
                css.append(f"border: 2px solid {t.action};")
            f = cell.font()
            f.setBold(z in self._edax)
            f.setUnderline(z in self._edax)
            cell.setFont(f)
            cell.setStyleSheet(f"QToolButton#pt_cell {{ {' '.join(css)} }}" if css else "")
            cell.setToolTip(self._cell_tip(z))

    # ------------------------------------------------------------------ marked list
    def refresh(self):
        self._style_cells()
        self.legend.setText(("Bold underlined = identified by EDAX. " if self._edax else "")
                            + ("Dimmed = no line excited at " + f"{self._beam_kev:g} kV. " if self._beam_kev else "")
                            + "Click to mark or unmark; right-click for colours.")
        self.marked.clear()
        beam = self._beam_kev
        ov = identify.overlaps(self.elements.zs, beam, self._fwhm_at) if (beam and self._fwhm_at) else []
        for z in self.elements.zs:
            ln = xlines.main_line(z, beam) if beam else next(iter(xlines.element_lines(z)), None)
            text = f"●  {symbol(z)}" + ("  (own colour)" if self.elements.custom_color(z) else "")
            if ln is not None:
                text += f"   {ln.label} {ln.energy_kev:.3f} keV"
            elif beam:
                text += f"   no line excited at {beam:g} kV"
            mine = [o for o in ov if z in (o.a.z, o.b.z)]
            for o in mine[:2]:
                mine_l, other = (o.a, o.b) if o.a.z == z else (o.b, o.a)
                text += f"\n      ! {mine_l.label} overlaps {other.name} ({o.separation_ev:.0f} eV < FWHM {o.fwhm_ev:.0f})"
            it = QListWidgetItem(text)
            it.setData(ROLE_Z, z)
            it.setForeground(QColor(self.elements.color(z)) if not mine else QColor(theme.tone_color("warning")))
            tip = "\n".join(f"{x.label} {x.energy_kev:.3f} keV" for x in (xlines.excited_lines(z, beam) if beam else
                                                                      xlines.element_lines(z)))
            if mine:
                tip += "\n\nNot resolved (closer than the detector FWHM):\n" + "\n".join(
                    f"{o.a.name} {o.a.energy_kev:.3f} / {o.b.name} {o.b.energy_kev:.3f} keV: {o.separation_ev:.0f} eV"
                    for o in mine)
            it.setToolTip(tip)
            self.marked.addItem(it)
        if not self.elements.zs:
            it = QListWidgetItem("Nothing marked: click an element in the table, or click a peak in a spectrum")
            it.setFlags(Qt.ItemFlag.NoItemFlags)
            self.marked.addItem(it)
        if self._peak_kev is not None:
            self.show_peak(self._peak_kev)

    def _marked_menu(self, pos):
        it = self.marked.itemAt(pos)
        if it is not None and it.data(ROLE_Z):
            menu = self.cell_menu(int(it.data(ROLE_Z)))
        else:
            menu = QMenu(self)
            menu.addAction("Unmark all", self.elements.clear).setEnabled(bool(self.elements.zs))
        menu.exec(self.marked.viewport().mapToGlobal(pos))

    def _marked_clicked(self, it: QListWidgetItem):
        if it.data(ROLE_Z):
            self.elements.remove(int(it.data(ROLE_Z)))

    # ------------------------------------------------------------------ peak identification
    def _hint_peaks(self):
        self.peaks.clear()
        it = QListWidgetItem("Click a peak in a spectrum: the lines within one detector FWHM are listed here")
        it.setFlags(Qt.ItemFlag.NoItemFlags)
        self.peaks.addItem(it)
        self.peak_title.setText("Identify a peak")

    def show_peak(self, energy_kev: float | None):
        """List what could explain a peak at this energy (candidates, escape and sum peaks of the marked elements)."""
        self._peak_kev = energy_kev
        self.peaks.clear()
        self._candidates_z = set()
        beam = self._beam_kev
        if energy_kev is None or not beam:
            self._hint_peaks()
            self._style_cells()
            return
        fwhm_kev = (self._fwhm_at(max(energy_kev, 0.1)) if self._fwhm_at else 130.0) / 1000.0
        self.peak_title.setText(f"Peak at {energy_kev:.3f} keV  (± FWHM {1000 * fwhm_kev:.0f} eV)")
        cands = identify.candidates(energy_kev, beam, fwhm_kev, set(self.elements.zs))
        for c in cands:
            comp = ", ".join(f"{x.label} {x.energy_kev:.2f}" for x in c.companions[:3])
            mark = "✓ " if c.marked else "+ "
            text = (f"{mark}{c.line.name}  {c.line.energy_kev:.3f} keV  ({1000 * c.delta_kev:+.0f} eV)"
                    + (f"\n      also {comp}" if comp else ""))
            it = QListWidgetItem(text)
            it.setData(ROLE_Z, c.z)
            it.setData(ROLE_KIND, "line")
            it.setToolTip(("Marked: click to unmark" if c.marked else "Click to mark") +
                          f" {symbol(c.z)}. Check its other lines: " +
                          (", ".join(f"{x.label} {x.energy_kev:.3f} keV" for x in c.companions) or "none in range"))
            if c.marked:
                it.setForeground(QColor(self.elements.color(c.z)))
            self.peaks.addItem(it)
            self._candidates_z.add(c.z)
        arts = []
        if self.elements.zs:
            arts = [a for a in identify.escape_peaks(self.elements.zs, beam) + identify.sum_peaks(self.elements.zs, beam)
                    if abs(a.energy_kev - energy_kev) <= fwhm_kev]
        for a in arts:
            it = QListWidgetItem(f"◇ {a.label}  {a.energy_kev:.3f} keV  ({1000 * (a.energy_kev - energy_kev):+.0f} eV)"
                                 f"\n      {'escape peak' if a.kind == 'escape' else 'sum peak'} of a marked line")
            it.setData(ROLE_KIND, a.kind)
            it.setToolTip(a.note)
            it.setForeground(QColor(theme.tone_color("warning")))
            self.peaks.addItem(it)
        if not cands and not arts:
            it = QListWidgetItem(f"No excited line within {1000 * fwhm_kev:.0f} eV of {energy_kev:.3f} keV")
            it.setFlags(Qt.ItemFlag.NoItemFlags)
            self.peaks.addItem(it)
        self._style_cells()

    def _peak_clicked(self, it: QListWidgetItem):
        if it.data(ROLE_KIND) == "line":
            self.elements.toggle(int(it.data(ROLE_Z)))

    def _peak_hovered(self, it: QListWidgetItem):
        z = it.data(ROLE_Z) if it.data(ROLE_KIND) == "line" else None
        self.elements.set_preview(int(z) if z else None)

    def eventFilter(self, obj, event):
        from PySide6.QtCore import QEvent
        if obj is self.peaks.viewport() and event.type() == QEvent.Type.Leave:
            self.elements.set_preview(None)
        return super().eventFilter(obj, event)

    # ------------------------------------------------------------------ options
    def _options_menu(self) -> QMenu:
        menu = QMenu(self)
        menu.setToolTipsVisible(True)
        for name, text, tip in (
                ("all_lines", "All lines", "Every tabulated line of the marked elements (default: the alpha line of "
                                           "each family, with the beta line shorter)"),
                ("escape", "Escape peaks", identify.ESCAPE_NOTE),
                ("sums", "Sum peaks", identify.SUM_NOTE)):
            a = QAction(text, menu)
            a.setCheckable(True)
            a.setChecked(getattr(self.elements, name))
            a.setToolTip(tip)
            a.toggled.connect(self._option_toggler(name))
            menu.addAction(a)
        menu.addSeparator()
        menu.addAction("Type symbols…", self._type_symbols)
        return menu

    def _option_toggler(self, name):
        def slot(on):
            self.elements.set_option(name, on)
        return slot

    def _type_symbols(self):
        from PySide6.QtWidgets import QInputDialog
        text, ok = QInputDialog.getText(self, "Mark elements", "Symbols, separated by spaces or commas (e.g. Si Na O Fe):",
                                        text=" ".join(symbol(z) for z in self.elements.zs))
        if not ok:
            return
        zs, bad = [], []
        for tok in text.replace(",", " ").split():
            try:
                zs.append(atomic_number(tok.strip().capitalize()))
            except ValueError:
                bad.append(tok)
        self.elements.set(zs)
        if bad:
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.information(self, "Mark elements", f"Not element symbols, ignored: {' '.join(bad)}")
