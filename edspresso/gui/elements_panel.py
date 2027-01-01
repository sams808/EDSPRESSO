"""The Elements panel: the one set of marked elements every view shares, and the identification tools.

- ElementSet: marked elements in marking order, each with a stable colour used everywhere (spectrum markers, map tiles,
  RGB channels, profiles, exported figures). A colour can be chosen per element (kept between sessions). Display
  options (all lines, escape peaks, sum peaks) live here too, so every view agrees.
- ElementsPanel: compact periodic table (click = mark / unmark, right-click = colour, mark only this), the marked list
  with overlap checks, and the peak
  identification list filled when a spectrum is clicked (candidates within the detector FWHM, escape and sum peaks of
  the marked elements). Line energies: xraylib (core.lines.SOURCE).
  Auto ID (button next to EDAX set) asks the main window for the search of `core.autoid` on the active view; the
  result is shown under the buttons (`set_auto_result`) against the elements marked now.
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
ROLE_KEY = Qt.ItemDataRole.UserRole + 2  # identify.Artefact.key of an escape or sum peak row
AUTO_TIP = ("Find the elements whose lines explain the peaks of the active view and mark them. A map or a line scan "
            "is searched as its sum, then in parts (a phase held by a few pixels). Nothing is unmarked; what one "
            "peak cannot decide is listed as possible, not marked")
AUTO_OFF_TIP = "Not available: open a spectrum, a map or a line scan"
Z_TABLE_MAX = 94  # Pu: the last element with tabulated lines in core.lines
HISTORY = 50  # states of the marked set kept for Undo
SETS_KEY = "element_sets"  # settings: {name: [Z, ...]} as JSON, the sets saved by the user
FILE_MARKS_KEY = "file_marks"  # settings group: sha1(file path) -> "Z Z Z", the set marked last with that file


def saved_sets() -> dict[str, list[int]]:
    """The element sets the user saved (Tools > Element sets), by name."""
    import json
    from .widgets import settings
    try:
        raw = json.loads(str(settings().value(SETS_KEY, "") or "{}"))
    except ValueError:
        return {}
    return {str(k): [int(z) for z in v] for k, v in raw.items() if isinstance(v, list)} if isinstance(raw, dict) else {}


def save_set(name: str, zs) -> None:
    import json
    from .widgets import settings
    sets = saved_sets()
    sets[name.strip()] = [int(z) for z in zs]
    settings().setValue(SETS_KEY, json.dumps(sets))


def remove_set(name: str) -> None:
    import json
    from .widgets import settings
    sets = saved_sets()
    sets.pop(name, None)
    settings().setValue(SETS_KEY, json.dumps(sets))


def _file_key(path) -> str:
    import hashlib
    return f"{FILE_MARKS_KEY}/{hashlib.sha1(str(path).encode('utf-8')).hexdigest()}"


def file_marks(path) -> list[int]:
    """The elements marked last while a view of this file was active ([] when never)."""
    from .widgets import settings
    return [int(t) for t in str(settings().value(_file_key(path), "") or "").split() if t.isdigit()]


def store_file_marks(path, zs) -> None:
    from .widgets import settings
    settings().setValue(_file_key(path), " ".join(str(int(z)) for z in zs))


class ElementSet(QObject):
    """Marked elements (ordered) with stable colours, and the line-display options shared by every view."""

    changed = Signal()
    preview_changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._zs: list[int] = []
        self._slot: dict[int, int] = {}  # z -> colour slot, kept while marked
        self._undo: list[list[int]] = []  # earlier marked sets, oldest first
        self._redo: list[list[int]] = []
        self.all_lines = False  # False: alpha lines only (with their beta partner markers shorter)
        self.escape = False
        self.sums = False
        self.preview: int | None = None  # candidate element shown dashed while hovered
        self._labels: list[str] = []  # escape and sum peaks labelled by the user (identify.Artefact.key), in order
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

    def set(self, zs, emit: bool = True, history: bool = True):
        zs = [int(z) for z in dict.fromkeys(zs) if xlines.has_lines(int(z))]
        if history and zs != self._zs:  # every change of the set can be undone (Tools > Undo marking)
            self._undo = (self._undo + [list(self._zs)])[-HISTORY:]
            self._redo = []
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

    def can_undo(self) -> bool:
        return bool(self._undo)

    def can_redo(self) -> bool:
        return bool(self._redo)

    def undo(self):
        """Back to the marked set before the last change (a click, Auto ID, EDAX set, Clear, a saved set)."""
        if self._undo:
            self._redo.append(list(self._zs))
            self.set(self._undo.pop(), history=False)

    def redo(self):
        if self._redo:
            self._undo.append(list(self._zs))
            self.set(self._redo.pop(), history=False)

    def set_option(self, name: str, value: bool):
        setattr(self, name, bool(value))
        self.changed.emit()

    # ---- labels on escape and sum peaks (kept for the session; they do not depend on the marks)
    @property
    def labels(self) -> list[str]:
        return list(self._labels)

    def has_label(self, key: str) -> bool:
        return key in self._labels

    def set_labels(self, keys):
        keys = list(dict.fromkeys(str(k) for k in keys))
        if keys != self._labels:
            self._labels = keys
            self.changed.emit()

    def toggle_label(self, key: str):
        self.set_labels([k for k in self._labels if k != key] if key in self._labels else self._labels + [key])

    def clear_labels(self):
        self.set_labels([])

    def label_markers(self, beam_kev: float | None, emin_kev: float = 0.0,
                      emax_kev: float = float("inf")) -> list[tuple[float, str, int]]:
        """(energy keV, text, Z of the first parent line) of the labelled peaks that exist at this beam energy."""
        out = []
        for key in self._labels if beam_kev else ():
            a = identify.artefact_of(key, beam_kev)
            if a is not None and emin_kev <= a.energy_kev <= emax_kev:
                out.append((a.energy_kev, a.label, a.parents[0].z))
        return out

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
    auto_id_requested = Signal()
    auto_report_requested = Signal()
    lines_requested = Signal(int)  # Z: show this element's lines in the spectrum of the active view

    def __init__(self, elements: ElementSet, parent=None):
        super().__init__(parent)
        self.elements = elements
        self._auto = None  # core.autoid.AutoId of the active view, or None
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
        self.auto_button = QToolButton()
        self.auto_button.setText("Auto ID")
        self.auto_button.setToolTip(AUTO_OFF_TIP)
        self.auto_button.setEnabled(False)
        self.auto_button.clicked.connect(self.auto_id_requested.emit)
        mh.addWidget(self.auto_button)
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
        self.auto_note = QLabel("")
        self.auto_note.setObjectName("muted")
        self.auto_note.setWordWrap(True)
        self.auto_note.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.auto_note.setTextFormat(Qt.TextFormat.RichText)
        self.auto_note.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
        self.auto_note.setOpenExternalLinks(False)
        self.auto_note.linkActivated.connect(self._auto_link)
        self.auto_note.setToolTip("Result of the last Auto ID on the active view, against the elements marked now")
        self.auto_note.hide()
        lay.addWidget(self.auto_note)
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
                              "probability). Click a row to mark or unmark its element; hover to preview its lines. "
                              "◇ rows are escape and sum peaks of the marked lines: click one to label it in the "
                              "spectra")
        self.peaks.itemClicked.connect(self._peak_clicked)
        self.peaks.itemEntered.connect(self._peak_hovered)
        self.peaks.viewport().installEventFilter(self)
        lay.addWidget(self.peaks, 3)
        self._hint_peaks()

        self.elements.changed.connect(self.refresh)
        self.refresh()

    # ------------------------------------------------------------------ context from the active view
    def set_context(self, beam_kev: float | None, edax_zs, fwhm_at=None, auto_id: bool = False, auto_result=None):
        """auto_id: the active view has something to search; auto_result: its last Auto ID result, or None."""
        self._beam_kev = beam_kev
        self._edax = set(edax_zs or [])
        self._fwhm_at = fwhm_at
        self._auto = auto_result
        self.auto_button.setEnabled(bool(auto_id))
        self.auto_button.setToolTip(AUTO_TIP if auto_id else AUTO_OFF_TIP)
        self.edax_button.setEnabled(bool(self._edax))
        self.edax_button.setToolTip("Mark the elements EDAX identified in the spectra of the active view" if self._edax
                                    else "Not available: the active view has no EDAX element list")
        self.refresh()

    # ------------------------------------------------------------------ Auto ID result
    def set_auto_result(self, result):
        """Show the result of an Auto ID (core.autoid.AutoId) under the buttons; None hides it."""
        self._auto = result
        self._show_auto()

    def auto_not_found(self) -> list[int]:
        """Elements marked now that the last Auto ID of the active view did not find."""
        return self._auto.not_found(self.elements.zs) if self._auto is not None else []

    def _show_auto(self):
        r = self._auto
        if r is None:
            self.auto_note.hide()
            return
        names = ", ".join(symbol(z) for z in r.zs)
        parts = [f"Auto ID found {names}." if names else "Auto ID found no element above its thresholds."]
        if r.to_check:  # the reason in a word or two next to each; the sentences are in the report
            parts.append("To check: " + ", ".join(f.tagged for f in r.to_check) + ".")
        if r.possible_zs:  # a click marks one: the user knows what the sample can hold
            parts.append("Possible, not marked: " + ", ".join(
                symbol(z) if z in self.elements else f"<a href='mark:{z}'>{symbol(z)}</a>" for z in r.possible_zs) + ".")
        if r.left:
            parts.append(f"{len(r.left)} peak{'s' if len(r.left) > 1 else ''} not explained.")
        missing = self.auto_not_found()
        if missing:
            parts.append("Marked, not found: " + ", ".join(symbol(z) for z in missing)
                         + f" (<a href='unmark'>unmark {'them' if len(missing) > 1 else 'it'}</a>).")
        keys = self.auto_label_keys()
        if keys:  # escape and sum peaks of the found lines: one click names them in the spectra
            n = len(keys)
            what = f"{n} escape or sum peak{'s' if n > 1 else ''}"
            if all(self.elements.has_label(k) for k in keys):
                parts.append(f"{what} labelled (<a href='unlabel'>remove</a>).")
            else:
                parts.append(f"{what} (<a href='label'>label {'them' if n > 1 else 'it'}</a>).")
        parts.append("<a href='report'>Report</a>")
        self.auto_note.setText("<br>".join(parts))  # one fact per line: found, to check, possible, not found
        self.auto_note.setToolTip(
            "Result of the last Auto ID on the active view, against the elements marked now"
            + ("".join(f"\n{symbol(f.z)}: {'; '.join(f.checks)}" for f in r.to_check)))
        self.auto_note.show()

    def auto_label_keys(self) -> list[str]:
        """The escape and sum peaks the last Auto ID of the active view lists (identify.Artefact.key), each once."""
        return list(dict.fromkeys(a.key for a in self._auto.artefacts)) if self._auto is not None else []

    def _auto_link(self, href: str):
        if href == "report":
            self.auto_report_requested.emit()
        elif href == "unmark":
            gone = set(self.auto_not_found())
            self.elements.set([z for z in self.elements.zs if z not in gone])
        elif href.startswith("mark:"):
            self.elements.add(int(href.split(":", 1)[1]))
        elif href == "label":
            self.elements.set_labels(self.elements.labels + self.auto_label_keys())
        elif href == "unlabel":
            gone = set(self.auto_label_keys())
            self.elements.set_labels([k for k in self.elements.labels if k not in gone])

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
        a = menu.addAction(f"Show the lines of {sym} in the spectrum", lambda: self.lines_requested.emit(z))
        a.setEnabled(xlines.has_lines(z))
        a.setToolTip("Zoom the spectrum of the active view on the lines of this element (marks it if needed)")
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
        self._show_auto()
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
            if mine:  # a fact of the detector, not an alarm: one line, the element keeps its colour (the list is
                # also the legend of the colours); distances and widths are in the tooltip
                others = list(dict.fromkeys((o.b if o.a.z == z else o.a).name for o in mine))
                text += ("\n      not resolved from " + ", ".join(others[:3])
                         + (f" and {len(others) - 3} more" if len(others) > 3 else ""))
            it = QListWidgetItem(text)
            it.setData(ROLE_Z, z)
            it.setForeground(QColor(self.elements.color(z)))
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
        self._share_height(listing=False)

    def _share_height(self, listing: bool):
        """The height below the periodic table goes to the list in use: the marked elements while the peak list
        only holds its hint, the candidates of a clicked peak once there are some."""
        lay = self.layout()
        lay.setStretchFactor(self.marked, 2 if listing else 6)
        lay.setStretchFactor(self.peaks, 3 if listing else 1)

    def show_peak(self, energy_kev: float | None):
        """List what could explain a peak at this energy (candidates, escape and sum peaks of the marked elements)."""
        self._peak_kev = energy_kev
        self.peaks.clear()
        self._candidates_z = set()
        beam = self._beam_kev
        self._share_height(listing=energy_kev is not None and bool(beam))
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
            on = self.elements.has_label(a.key)
            what = "sum peak of two marked lines"
            if a.kind == "escape":  # its size is known: the calculated share of the parent line
                k = identify.escape_fraction(a.parents[0].energy_kev)
                what = f"escape peak, {100 * k / (1 - k):.2g} % of {a.parents[0].name} (calculated)"
            it = QListWidgetItem(f"{'◆' if on else '◇'} {a.label}  {a.energy_kev:.3f} keV  "
                                 f"({1000 * (a.energy_kev - energy_kev):+.0f} eV)\n      {what}"
                                 + ("  ·  labelled" if on else ""))
            it.setData(ROLE_KIND, a.kind)
            it.setData(ROLE_KEY, a.key)
            it.setToolTip(("Labelled in the spectra: click to remove the label. " if on
                           else "Click to label this peak in the spectra. ") + a.note)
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
        elif it.data(ROLE_KEY):  # an escape or sum peak: its label on or off in every spectrum
            self.elements.toggle_label(str(it.data(ROLE_KEY)))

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
                ("sums", "Sum peaks", identify.SUM_SHOWN_NOTE)):
            a = QAction(text, menu)
            a.setCheckable(True)
            a.setChecked(getattr(self.elements, name))
            a.setToolTip(tip)
            a.toggled.connect(self._option_toggler(name))
            menu.addAction(a)
        self.act_clear_labels = menu.addAction("Remove the peak labels", self.elements.clear_labels)
        self.act_clear_labels.setToolTip("Remove the labels put on escape and sum peaks (click a ◇ row of Identify a "
                                         "peak, or right-click a spectrum > Label a peak here, to put one)")
        menu.aboutToShow.connect(lambda: self.act_clear_labels.setEnabled(bool(self.elements.labels)))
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
