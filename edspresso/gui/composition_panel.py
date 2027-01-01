"""Composition tab: wt %, at %, oxide wt % or oxide mol % of any spectrum (a pixel, a box, a lasso, a phase, a stored
analysis), from `core.composition`: calibrated on EDAX's quantifications in the same file, or on the user's standards
library (`core.standards`, XPP matrix correction), as the Method menu says.

The calibration of a file and beam energy is computed once in the background and kept for the session. The
composition of the shown spectra is recomputed when the spectra, the marked elements or the coating change; the
basis menu only changes the display.

Around the table, without recomputing anything: the mean and the scatter of the spectra shown (Mean, SD (n)), the
atoms per formula unit of N oxygens, the oxygen measured against the oxygen of the oxides (one line of the notes) and
the distance to a nominal composition typed by the user (Nominal, Δ). What the table shows is what Copy and Export
give.
"""

from __future__ import annotations

import logging
import threading

import numpy as np
from PySide6.QtCore import QEvent, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QGuiApplication, QPainter
from PySide6.QtWidgets import (QComboBox, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QStyledItemDelegate,
                               QTableWidget, QTableWidgetItem, QToolButton, QVBoxLayout, QWidget)

from ..core import composition as C
from ..core.quant import formula_atoms, oxygen_ratio, oxygen_sentence, quant_table, spread
from ..io.elements import atomic_number, symbol
from . import theme
from .widgets import NotesWindow, enable_copy_menu, plain_text, settings, table_tsv, wrapping_label

log = logging.getLogger("edspresso.gui")

BASES = [("wt", "wt % (elements)", "Weight percent of the elements, normalized to 100 % over the marked elements"),
         ("at", "at % (elements)", "Atomic percent of the elements (from wt % and xraylib atomic weights)"),
         ("oxwt", "Oxide wt %", "Weight percent of oxides: each cation written as one oxide (valence table), O by "
                                "stoichiometry, normalized to 100 %"),
         ("oxmol", "Oxide mol %", "Mole percent of oxide formula units (Na2O, SiO2, …), normalized to 100 %"),
         ("formula", "Atoms per formula (N oxygens)",
          "Atoms of each cation in a formula unit holding the number of oxygens entered in 'O per formula' (mineral "
          "or glass formula): cations from the valence table, O by stoichiometry"),
         ("depth", "Analysed depth", "How deep the signal comes from, in the composition found: per line, the depth "
                                     "above which 90 % of the X-rays reaching the detector are produced; and the "
                                     "electron range. Mass depth, and micrometres when a density is entered")]
DEPTH_ROW = "Electron range"
UNITS = {"wt": "wt %", "at": "at %", "oxwt": "wt %", "oxmol": "mol %", "depth": "µg/cm²"}  # of the values of a basis
NO_VALUE = ("", "—", "n.d.")  # cell texts that are not a number
BAR_ROLE = Qt.ItemDataRole.UserRole + 20  # of a value cell: its value over the largest of the table (0 to 1)
BAR_MIN_PX = 40  # a bar is drawn when the column leaves it this much room beside the number
BAR_PAD_PX = 8  # between the cell edge, the bar and the number
BAR_ALPHA = 0.45  # of the accent colour: the bar is a background for the eye, the number is the value
VALUE_MIN_PX = 64  # a spectrum's column is never narrower (and never narrower than its numbers)


class _BarDelegate(QStyledItemDelegate):
    """Draws a bar as long as the value in the room a wide column leaves beside its number (`BAR_ROLE`: the value
    over the largest value of the table). The columns of the spectra share the width of the tab, so with one or
    two spectra they are wide: the bars make that room a bar chart of the composition, and a row is read across
    it. Never under the number; nothing when the room is under BAR_MIN_PX."""

    def paint(self, painter, option, index):
        super().paint(painter, option, index)
        frac = index.data(BAR_ROLE)
        if frac is None:
            return
        room = self.bar_room(option.rect.width(), option.fontMetrics.horizontalAdvance(str(index.data() or "")))
        if room < BAR_MIN_PX or not frac > 0:
            return
        height = max(4.0, option.rect.height() - 12.0)
        colour = QColor(theme.tokens().action)
        colour.setAlphaF(BAR_ALPHA)
        painter.save()
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(colour)
        painter.drawRoundedRect(QRectF(option.rect.left() + BAR_PAD_PX, option.rect.center().y() - height / 2 + 0.5,
                                       room * min(float(frac), 1.0), height), 2.0, 2.0)
        painter.restore()

    @staticmethod
    def bar_room(cell_px: float, text_px: float) -> float:
        """Length in pixels of the bar of the largest value in a cell of this width holding a text this wide."""
        return cell_px - text_px - 3 * BAR_PAD_PX
FORMULA_HINT = "Enter the number of oxygens of the formula (O per formula)"
FORMULA_TIP = ("Number of oxygens of one formula unit: the Atoms per formula basis writes the composition as atoms "
               "per that many oxygens (8 for a feldspar, 4 for an olivine, 6 for a pyroxene, 12 for a garnet; for a "
               "glass, the number wanted). Cations from the valence table, O by stoichiometry. Not remembered when "
               "the app closes.")
METHODS = [("file", "EDAX results in this file",
            "Sensitivities fitted to EDAX's own quantifications stored in the same file (no ZAF of its own)"),
           ("standards", "Standards library",
            "Pure-element references measured on standards (edspresso standards build) with the XPP matrix "
            "correction; normalized to 100 %. At a beam energy with no library of its own, the references of the "
            "nearest library are converted by calculation (an estimate, said in the note)")]
COAT_LIMIT = "Not corrected: the absorption of the sample's X-rays in the coat."
_IN_FIT = ("when marked, its lines stay in the peak fit (they overlap lines of the sample: left out, their counts "
           "would go to the neighbours) and it is left out of the composition")
# (settings value, text, elements of the coat, kept in the peak fit, tooltip). Carbon keeps the route of the former
# "Leave out C" box, out of the fit as well: fitting C K changes the other light elements (O by up to 1 % on real
# spectra with a carbon peak), so the two routes are not interchangeable and the numbers of existing work stay.
# The overlaps named are lines within 1.5 FWHM of each other at xraylib's energies (core.lines.SOURCE).
COATINGS = [("None", "None", (), False, "No coat: every marked element is part of the sample"),
            ("C", "C", ("C",), False, "Carbon coat: C is left out of the peak fit and of the composition"),
            ("Au", "Au", ("Au",), True, f"Gold coat: Au, {_IN_FIT} (Au M overlaps P K, Zr L and S K)"),
            ("Au-Pd", "Au-Pd", ("Au", "Pd"), True, f"Gold-palladium coat: each of Au and Pd, {_IN_FIT} (Au M overlaps "
                                                   f"P K, Zr L and S K; Pd L overlaps Cl Kβ)"),
            ("Pt", "Pt", ("Pt",), True, f"Platinum coat: Pt, {_IN_FIT} (Pt M overlaps P K and Zr L)"),
            ("Ir", "Ir", ("Ir",), True, f"Iridium coat: Ir, {_IN_FIT} (Ir M overlaps P K and Zr L)"),
            ("Cr", "Cr", ("Cr",), True, f"Chromium coat: Cr, {_IN_FIT} (Cr L overlaps O K)")]


def coating_setting() -> str:
    """The coat remembered (settings `composition/coating`). Before that key existed there was a box "Leave out C"
    (`composition/leave_out_c`, ticked by default): ticked reads as C, not ticked as None."""
    v = settings().value("composition/coating")
    if v is None:
        v = "C" if str(settings().value("composition/leave_out_c", "true")).lower() == "true" else "None"
    return str(v) if str(v) in [k for k, *_ in COATINGS] else "C"


_LIBS: dict = {"mtime": None, "libs": [], "error": ""}
_LIBS_LOCK = threading.Lock()


def standards_libraries() -> list:
    """The user's standards libraries, read again when the file changes (thread-safe)."""
    from ..core import standards as S
    path = S.library_path()
    mtime = path.stat().st_mtime if path.is_file() else None
    with _LIBS_LOCK:
        if _LIBS["mtime"] != mtime:
            try:
                _LIBS["libs"], _LIBS["error"] = (S.load_libraries(path) if mtime is not None else []), ""
            except (ValueError, KeyError, TypeError, OSError) as exc:  # a damaged file: said where it is used
                _LIBS["libs"], _LIBS["error"] = [], f"standards library not readable ({path}): {exc}"
            _LIBS["mtime"] = mtime
        return list(_LIBS["libs"])

_CAL: dict[tuple[str, float], C.Calibration] = {}
_CAL_LOCK = threading.Lock()


def calibration_for(project, kv: float) -> C.Calibration:
    """Calibration of a file at a beam energy, computed once per session (thread-safe: called from worker jobs)."""
    key = (str(project.path), round(float(kv), 1))
    with _CAL_LOCK:
        cal = _CAL.get(key)
    if cal is None:
        cal = C.calibrate([a for _s, _f, a in project.iter_analyses()], float(kv))
        with _CAL_LOCK:
            _CAL[key] = cal
    return cal


def forget_calibrations(project):
    """Drop a file's calibrations: its analyses were renamed, and a calibration names the analyses it is fitted on."""
    with _CAL_LOCK:
        for key in [k for k in _CAL if k[0] == str(project.path)]:
            del _CAL[key]


def compose_spectrum(sp, proj, zs, use_standards: bool, not_measured, libs,
                     coating=(), check: bool = True, not_checked=()) -> tuple[C.Composition | None, str]:
    """Composition of one spectrum as the Composition tab computes it, or (None, why not). Thread-safe.
    check, not_checked: the search for what the marked elements leave out (`core.composition.compose`).
    libs: the standards libraries (`standards_libraries()`), read with use_standards only. coating: the marked
    elements of a metal coat (in the peak fit, not in the composition: `core.composition.compose`)."""
    if use_standards:
        from ..core import standards as S
        # the library measured at this beam energy, else the nearest one converted by calculation
        lib = S.library_at(sp.hv_kv, libs, C.KV_TOLERANCE) if sp.hv_kv and sp.hv_kv > 0 else None
        if lib is None:
            have = ", ".join(f"{x.kv:g} kV" for x in libs) or "none"
            return None, _LIBS["error"] or (f"no standards library at {sp.hv_kv:g} kV (libraries: {have}; "
                                            f"build one with 'edspresso standards build')")
        try:
            return C.compose(sp, zs, S.calibration(lib), not_measured, coating, check, not_checked), ""
        except RuntimeError as exc:  # references or matrix iteration: this spectrum only
            return None, f"no composition: {exc}"
    if proj is None:
        return None, "this spectrum's file is not open: no calibration"
    if not (sp.hv_kv and sp.hv_kv > 0):
        return None, "beam energy not recorded: no calibration at a known kV"
    return C.compose(sp, zs, calibration_for(proj, sp.hv_kv), not_measured, coating, check, not_checked), ""


def project_of(ws, spectrum):
    """The open file a spectrum comes from (its source starts with the file path), else None."""
    src = str(spectrum.source).split("::", 1)[0]
    for p in ws.projects:
        if str(p.path) == src:
            return p
    return None


def _pct(v: float | None, digits: int = 2) -> str:
    return "" if v is None or not np.isfinite(v) else f"{100 * v:.{digits}f}"


def _pm(v: float | None, rel: float | None) -> str:
    """The ± cell: empty when there is no value, "?" when its uncertainty is unknown (one calibration analysis)."""
    if v is None or not np.isfinite(v) or rel is None:
        return ""
    return _pct(v * rel) if np.isfinite(rel) else "?"


def _number(v: float, e, scale: float = 100.0) -> tuple[float, float, float]:
    """A cell as numbers in the unit shown: (value, 1 sigma, the counting part of that sigma); nan for a sigma that
    is not known. The counting part is what differs from one spectrum to the next: the calibration spread, the rest
    of the sigma, is the same for every spectrum of the table."""
    nan = float("nan")
    counting = e.sigma / e.net if np.isfinite(e.net) and np.isfinite(e.sigma) and e.net > 0 else nan
    return scale * v, scale * v * (e.rel_unc if e.rel_unc is not None else nan), scale * v * counting


def _two(v: float) -> str:
    """Two significant digits (a scatter of 0.03 wt % must not read 0.0), without the exponent Python writes from
    100 on."""
    return f"{v:.2g}" if abs(v) < 99.5 else f"{v:.0f}"


class _Results(list):
    """Results of one computation, with the number of the request they answer."""

    def __init__(self, gen: int):
        super().__init__()
        self.gen = gen


NOT_MEASURED_TIP = ("A compound known to be in the sample that the spectrum cannot give (B2O3, Li2O): its formula "
                    "and its wt % of the whole sample, for example B2O3 17.3; several separated by commas. It "
                    "enters the matrix correction and the total. Not remembered when the app closes.")
NOMINAL_TIP = ("The composition the sample should have (batched, certified, expected): compounds and their wt %, "
               "for example SiO2 70, Na2O 15, CaO 10, Al2O3 5. Taken as wt % of the compounds as typed and "
               "normalised to 100. In the wt %, at % and oxide bases the table then shows it next to the measured "
               "values (Nominal) with the difference (Δ = mean of the spectra shown − nominal), over the rows of "
               "the table. Nothing is recomputed. Not remembered when the app closes.")
NOMINAL_BASIS_TEXT = {"wt": "wt % of the elements", "at": "at %", "oxwt": "wt % of the oxides",
                      "oxmol": "mol % of the oxides"}


class CompositionPanel(QWidget):
    filled = Signal()  # the table has new content
    inputs_changed = Signal()  # the method or the compounds not measured changed: compositions are others
    density_changed = Signal()  # the density entered changed (micrometres only; nothing is recomputed)

    def __init__(self, ws, key: str):
        super().__init__()
        self.ws = ws
        self.key = key
        self.items: list[tuple[str, object, object]] = []  # (label, Spectrum, Project)
        self.zs: list[int] = []
        self.results: list[tuple[str, C.Composition | None, str]] = []  # (label, composition, error)
        self._dirty = False
        self._nm: list[C.NotMeasured] = []  # compounds entered as not measured (this panel, this session)
        self._nm_text = ""
        self._nm_error = ""
        self._computing = False  # a computation runs in the background: the table shows the previous one
        self._gen = 0  # number of the last computation asked for: an older one coming back late is dropped
        lay = QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 6, 4)
        row = QHBoxLayout()
        row.addWidget(QLabel("Basis"))
        self.basis = QComboBox()
        for k, text, tip in BASES:
            self.basis.addItem(text, k)
            self.basis.setItemData(self.basis.count() - 1, tip, Qt.ItemDataRole.ToolTipRole)
        b = str(settings().value("composition/basis", "oxwt"))
        self.basis.setCurrentIndex(max(0, [k for k, _, _ in BASES].index(b) if b in [k for k, _, _ in BASES] else 0))
        self.basis.setToolTip("How to express the composition; changing it does not recompute anything")
        self.basis.currentIndexChanged.connect(self._basis_changed)
        row.addWidget(self.basis)
        row.addWidget(QLabel("Method"))
        self.method = QComboBox()
        for k, text, tip in METHODS:
            self.method.addItem(text, k)
            self.method.setItemData(self.method.count() - 1, tip, Qt.ItemDataRole.ToolTipRole)
        default = "standards" if standards_libraries() else "file"
        m = str(settings().value("composition/method", default))
        self.method.setCurrentIndex(next((i for i, (k, _, _) in enumerate(METHODS) if k == m), 0))
        self.method.setToolTip("Where the sensitivities come from; changing it recomputes the composition")
        self.method.currentIndexChanged.connect(self._method_changed)
        row.addWidget(self.method)
        row.addWidget(QLabel("Coating"))
        self.coating = QComboBox()
        for k, text, _els, _fit, tip in COATINGS:
            self.coating.addItem(text, k)
            self.coating.setItemData(self.coating.count() - 1, f"{tip}. {COAT_LIMIT}" if _els else tip,
                                     Qt.ItemDataRole.ToolTipRole)
        self.coating.setCurrentIndex(self.coating.findData(coating_setting()))
        self.coating.setToolTip("The conductive coat is not part of the sample: its elements are left out of the "
                                "composition (recorded in the export). C is left out of the peak fit too; the "
                                "elements of a metal coat stay in the peak fit when they are marked, because their "
                                "lines overlap lines of the sample. " + COAT_LIMIT)
        self.coating.currentIndexChanged.connect(self._coating_changed)
        row.addWidget(self.coating)
        row2 = QHBoxLayout()  # its own line: the first one is as wide as a narrow window allows
        row2.addWidget(QLabel("Not measured"))
        self.not_measured = QLineEdit()
        self.not_measured.setPlaceholderText("e.g. B2O3 17.3")
        self.not_measured.setClearButtonEnabled(True)
        self.not_measured.setFixedWidth(self.fontMetrics().horizontalAdvance("B2O3 17.3, Li2O 2.5") + 34)
        self.not_measured.editingFinished.connect(self._not_measured_changed)
        self.not_measured.textChanged.connect(self._not_measured_cleared)  # the clear button ends no edit
        row2.addWidget(self.not_measured)
        row2.addSpacing(12)
        self.nominal_label = QLabel("Nominal")  # the two show in the bases a nominal composition is given in
        row2.addWidget(self.nominal_label)
        self.nominal = QLineEdit()  # takes the width the row has left: a glass has many oxides
        self.nominal.setPlaceholderText("e.g. SiO2 70, Na2O 15, CaO 10, Al2O3 5")
        self.nominal.setClearButtonEnabled(True)
        self.nominal.setMinimumWidth(self.fontMetrics().horizontalAdvance("SiO2 70, Na2O 15") + 34)
        self.nominal.setMaximumWidth(self.fontMetrics().horizontalAdvance(8 * "Al2O3 12.5, ") + 34)
        self.nominal.setToolTip(NOMINAL_TIP)
        self.nominal.editingFinished.connect(self._nominal_changed)
        self.nominal.textChanged.connect(lambda text: self._nominal_changed() if not text.strip() else None)
        self._nominal: list[C.Nominal] = []  # the nominal composition typed (this panel, this session)
        self._nominal_text = ""
        self._nominal_error = ""
        row2.addWidget(self.nominal, 1)
        row2.addSpacing(12)
        row2.addWidget(QLabel("Density"))
        self.density = QLineEdit()
        self.density.setPlaceholderText("g/cm³")
        self.density.setClearButtonEnabled(True)
        self.density.setFixedWidth(self.fontMetrics().horizontalAdvance("2.5555 g/cm³") + 34)
        self.density.setToolTip("Density of the sample in g/cm³ (not in the file): turns the mass depths of the "
                                "Analysed depth basis into micrometres. One value for every spectrum of this tab; "
                                "nothing is recomputed. Not remembered when the app closes.")
        self.density.editingFinished.connect(self._density_changed)
        self.density.textChanged.connect(lambda text: self._density_changed() if not text.strip() else None)
        self._density: float | None = None
        self._density_text = ""
        self._density_error = ""
        row2.addWidget(self.density)
        row2.addSpacing(12)
        self.formula_label = QLabel("O per formula")  # the two show in the Atoms per formula basis only
        row2.addWidget(self.formula_label)
        self.formula_o = QLineEdit()
        self.formula_o.setPlaceholderText("e.g. 8")
        self.formula_o.setClearButtonEnabled(True)
        self.formula_o.setFixedWidth(self.fontMetrics().horizontalAdvance("e.g. 88") + 34)
        self.formula_o.setToolTip(FORMULA_TIP)
        self.formula_o.editingFinished.connect(self._formula_o_changed)
        self.formula_o.textChanged.connect(lambda text: self._formula_o_changed() if not text.strip() else None)
        self._formula_o: float | None = None  # no default: a formula has the oxygens its user gives it
        self._formula_text = ""
        self._formula_error = ""
        row2.addWidget(self.formula_o)
        row2.addStretch()
        self._sync_not_measured()
        row.addStretch()
        # the notes of the composition (what to check, method, calibration) are behind this button: the tab is the
        # table. It shows a warning sign and how many messages there are to check, or "Notes" when there is none
        self.notes_button = QToolButton()
        self.notes_button.setObjectName("notes_button")
        self.notes_button.clicked.connect(self.show_notes)
        row.addWidget(self.notes_button)
        self.copy_button = QToolButton()
        self.copy_button.setText("Copy")
        self.copy_button.setToolTip("Copy the table (tab-separated, pastes into Excel)")
        self.copy_button.clicked.connect(self.copy)
        row.addWidget(self.copy_button)
        self.export_button = QToolButton()
        self.export_button.setText("Export…")
        self.export_button.setToolTip("Save every basis as CSV, with a JSON record of the method and calibration")
        self.export_button.clicked.connect(self.export_dialog)
        row.addWidget(self.export_button)
        lay.addLayout(row)
        lay.addLayout(row2)
        self._sync_formula()  # once the rows are in the panel: a widget shown before that would be a window
        self.table = QTableWidget(0, 0)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(self.fontMetrics().lineSpacing() + 8)  # compact rows
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.setItemDelegate(_BarDelegate(self.table))
        self.table.horizontalHeader().setTextElideMode(Qt.TextElideMode.ElideRight)
        self._value_cols: list[int] = []  # the columns of the spectra (they share the width of the table)
        self.table.viewport().installEventFilter(self)  # their widths follow the width of the tab
        enable_copy_menu(self.table)
        lay.addWidget(self.table, 1)
        # what the tab waits for, in place of an empty table
        self.hint = wrapping_label("", "empty_hint")
        self.hint.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.hint.hide()
        lay.addWidget(self.hint, 1)
        # the notes: in a window that does not block the app, opened by the button (the text is kept up to date
        # while the window is open)
        self.notes_window = NotesWindow(self, "Composition: notes")
        self.notes_window.link.connect(self._link)
        self.notes = self.notes_window.body
        # a small minimum: the tab must fit the views' default table height (the spectra view gives it 150 px)
        # without taking height from the plot; the splitter makes it larger
        self.table.setMinimumHeight(int(2.5 * (self.fontMetrics().lineSpacing() + 8)))
        self._empty("Select a region (Pick, Box, Lasso) or keep the whole map, and mark the elements to quantify")

    # ------------------------------------------------------------------ inputs
    def set_inputs(self, items, zs):
        self.items = list(items)
        self.zs = list(zs)
        self._dirty = True
        if self.isVisible():
            self.refresh()

    def showEvent(self, ev):
        super().showEvent(ev)
        if self._dirty:
            self.refresh()

    def coat(self) -> tuple[list[int], bool]:
        """(elements of the coat chosen, whether they stay in the peak fit when marked)."""
        _k, _text, els, in_fit, _tip = COATINGS[max(0, self.coating.currentIndex())]
        return [atomic_number(s) for s in els], in_fit

    def used_zs(self) -> list[int]:
        """The marked elements of the composition: those of the coat are not."""
        coat, _ = self.coat()
        return [z for z in self.zs if z not in coat]

    def coat_zs(self) -> list[int]:
        """The marked elements of the coat that stay in the peak fit (none for a carbon coat)."""
        coat, in_fit = self.coat()
        return [z for z in self.zs if z in coat] if in_fit else []

    def refresh(self, wait: bool = False):
        self._dirty = False
        self._gen += 1  # also when nothing is computed below: a computation still running is then out of date
        gen = self._gen
        zs, coat = self.used_zs(), self.coat_zs()
        items = [(lab, sp, p) for lab, sp, p in self.items if sp is not None]
        if not items:
            self._empty("No spectrum to quantify")
            return
        if not zs:
            self._empty("Mark the elements to quantify (Elements panel, or click a peak)")
            return

        use_standards = self.method.currentData() == "standards"
        not_measured = list(self._nm)  # the other method says in its notes that it leaves them out
        coat_choice = list(self.coat()[0])  # left out on purpose, marked or not: not reported as left out

        def work(progress, cancelled):
            out = _Results(gen)
            libs = standards_libraries() if use_standards else []
            for i, (lab, sp, proj) in enumerate(items):
                out.append((lab, *compose_spectrum(sp, proj, zs, use_standards, not_measured, libs, coat,
                                                   not_checked=coat_choice)))
                progress((i + 1) / len(items))
            return out

        self._set_notes("computing the composition…", busy=True)
        if wait:
            self._done(self.ws.jobs.run_now(work))
        else:
            self._computing = True
            self.ws.jobs.submit(f"comp:{self.key}", "Composition", work, self._done, self._error)

    def composer(self, project):
        """(function Spectrum -> (Composition or None, why not), signature): the composition as this tab computes
        it now, for a spectrum of `project`; the signature changes when the function would give another answer.
        The function can run on a worker."""
        zs, coat = self.used_zs(), self.coat_zs()
        use_standards = self.method.currentData() == "standards"
        not_measured = list(self._nm)
        libs = standards_libraries() if use_standards else []

        def compose(sp):
            if not zs:
                return None, "no element marked"
            # no search for what is left out: this runs for every block of a map, and its flags are not shown
            return compose_spectrum(sp, project, zs, use_standards, not_measured, libs, coat, check=False)

        return compose, (tuple(zs), tuple(coat), use_standards, self._nm_text,
                         _LIBS["mtime"] if use_standards else None)

    @property
    def density_g_cm3(self) -> float | None:
        """The density entered in the tab, None when there is none (or not a density)."""
        return self._density

    def _done(self, results):
        if results.gen != self._gen:
            return  # asked before the last change (an entry, the method, the elements): a newer one is the answer
        self._computing = False
        self.results = list(results)
        self.render()

    def _error(self, text: str):
        self._computing = False
        self._empty(f"Could not compute the composition: {text}")

    def _settle(self):
        """Before a copy or an export: apply an entry still being typed and wait for a running computation, so that
        what leaves the tab is what the tab shows."""
        self._density_changed()  # a density typed and not confirmed
        self._formula_o_changed()  # likewise the oxygens of the formula
        self._nominal_changed()  # and the nominal composition
        typed = self.not_measured.isEnabled() and self.not_measured.text().strip() != self._nm_text
        if typed:
            self._read_not_measured()
        if typed or self._computing:
            self.refresh(wait=True)

    def _basis_changed(self, *_):
        settings().setValue("composition/basis", self.basis.currentData())
        self._sync_formula()
        self.render()

    def _sync_formula(self):
        """Each field of the second row shows in the bases that use it: the oxygens of the formula in the Atoms per
        formula basis, the nominal composition in the element and oxide bases (the row has no room for both in a
        narrow tab; what was typed is kept)."""
        on = self.basis.currentData() == "formula"
        self.formula_label.setVisible(on)
        self.formula_o.setVisible(on)
        self.nominal_label.setVisible(self.basis.currentData() in C.NOMINAL_BASES)
        self.nominal.setVisible(self.basis.currentData() in C.NOMINAL_BASES)

    def _formula_o_changed(self):
        text = self.formula_o.text().strip()
        if text == self._formula_text:
            return
        self._formula_text, self._formula_o, self._formula_error = text, None, ""
        if text:
            try:
                v = float(text.replace(",", "."))
            except ValueError:
                v = float("nan")
            if v > 0 and np.isfinite(v):
                self._formula_o = v
            else:
                self._formula_error = f"'{text}' is not a number of oxygens (a number above 0)"
        if self.results:
            self.render()

    def _nominal_changed(self):
        text = self.nominal.text().strip()
        if text == self._nominal_text:
            return
        self._nominal_text = text
        try:
            self._nominal, self._nominal_error = C.parse_nominal(text), ""
        except ValueError as exc:
            self._nominal, self._nominal_error = [], str(exc)
        if self.results:  # the measured compositions stay: two columns more, or less
            self.render()

    def _method_changed(self, *_):
        settings().setValue("composition/method", self.method.currentData())
        self._sync_not_measured()
        self.refresh()
        self.inputs_changed.emit()

    def _sync_not_measured(self):
        on = self.method.currentData() == "standards"
        self.not_measured.setEnabled(on)
        self.not_measured.setToolTip(NOT_MEASURED_TIP if on else
                                     "Not available: needs the Standards library method (the entry is part of its "
                                     "matrix correction)")

    def _read_not_measured(self) -> bool:
        """Read the field; True when it changed."""
        text = self.not_measured.text().strip()
        if text == self._nm_text:
            return False
        self._nm_text = text
        try:
            self._nm, self._nm_error = C.parse_not_measured(text), ""
        except ValueError as exc:
            self._nm, self._nm_error = [], str(exc)
        return True

    def _not_measured_changed(self):
        if self._read_not_measured():
            self.refresh()
            self.inputs_changed.emit()

    def _not_measured_cleared(self, text: str):
        if not text.strip():
            self._not_measured_changed()

    def _density_changed(self):
        text = self.density.text().strip()
        if text == self._density_text:
            return
        self._density_text, self._density, self._density_error = text, None, ""
        if text:
            try:
                v = float(text.replace(",", "."))
            except ValueError:
                v = float("nan")
            if v > 0 and v < 30:  # osmium, the densest element, is 22.6 g/cm3
                self._density = v
            else:
                self._density_error = f"'{text}' is not a density in g/cm³ (a number above 0)"
        if self.results:
            self.render()
        self.density_changed.emit()

    def _coating_changed(self, *_):
        settings().setValue("composition/coating", self.coating.currentData())
        self.refresh()
        self.inputs_changed.emit()

    def _empty(self, text: str):
        self.results = []
        self.table.clear()
        self.table.setRowCount(0)
        self.table.setColumnCount(0)
        self.hint.setText(text)
        self.table.hide()
        self.hint.show()
        self._set_notes(text)

    def note_counts(self) -> tuple[int, int]:
        """(messages in the tone of an error, of a warning) among the lines of the notes."""
        lines = self.notes.text().split("<br>")
        return (sum(f"color:{theme.tone_color('error')}'" in ln for ln in lines),
                sum(f"color:{theme.tone_color('warning')}'" in ln for ln in lines))

    def _set_notes(self, html: str, busy: bool = False):
        """The notes, and the button that opens them: a sign and the number of messages to check, else 'Notes'."""
        self.notes.setText(html)
        b = self.notes_button
        n_err, n_warn = self.note_counts()
        n = n_err + n_warn
        tone = "error" if n_err else "warning" if n_warn else ""
        if busy:
            b.setText("computing…")
            b.setToolTip("The composition is being computed")
        elif n:
            b.setText(f"{theme.TONE_GLYPH[tone]} {n} to check")
            colours = [f"color:{theme.tone_color(t)}'" for t in ("error", "warning")]
            first = [plain_text(ln) for ln in html.split("<br>") if any(c in ln for c in colours)]
            more = f"\n… and {len(first) - 5} more" if len(first) > 5 else ""
            b.setToolTip("\n".join(first[:5]) + more + "\n\nClick for all the notes (method, calibration, remarks)")
        else:
            b.setText("Notes")
            b.setToolTip("Method, calibration and remarks on this composition, in a window of their own (nothing "
                         "to check)")
        b.setEnabled(bool(html) and not busy)
        if b.property("tone") != tone:
            b.setProperty("tone", tone)
            b.style().unpolish(b)
            b.style().polish(b)

    def show_notes(self):
        """The notes in their window (not modal)."""
        self.notes_window.show_notes()

    # ------------------------------------------------------------------ display
    def rows(self) -> tuple[list[str], list[list[tuple[str, str, str]]]]:
        """(row names, per row: per spectrum (value text, ± text, tooltip)) for the current basis."""
        names, cells, _nums, _row_z = self._rows()
        return names, cells

    def _rows(self):
        """`rows`, the numbers behind its cells: {row name: {spectrum: `_number`}} for the cells that hold a
        number (not n.d., not —), in the unit shown, and the element of each row: {row name: Z}."""
        basis = self.basis.currentData()
        comps = [(lab, c) for lab, c, _ in self.results if c is not None]
        names: list[str] = []
        cells: dict[str, dict[int, tuple[str, str, str]]] = {}
        nums: dict[str, dict[int, tuple[float, float, float]]] = {}
        row_z: dict[str, int] = {}
        if basis == "depth":
            return (*self._depth_rows(comps), nums, row_z)
        if basis == "formula" and self._formula_o is None:
            return names, [], nums, row_z  # no number of oxygens, no formula: the table says what to enter
        for i, (lab, comp) in enumerate(comps):
            qt = {r.z: r for r in quant_table(comp.quant, lab).rows} if comp.quant is not None else {}
            atoms: dict[int, float] = {}
            if basis == "formula" and comp.quant is not None:
                try:
                    atoms = formula_atoms(comp.quant, self._formula_o)
                except ValueError:  # no element with a valence: every row says it has none
                    atoms = {}
            for e in comp.elements:
                s = None if e.coating else e.sens  # a coat has no calibration to tell about
                num = None  # the value of the cell as a fraction, when it holds one
                tip = (f"{e.symbol} {e.family or ''}: net {e.net:.0f} ± {e.sigma:.0f} counts" if np.isfinite(e.net)
                       else f"{e.symbol}: not fitted")
                if s is not None and comp.record.get("calibration", {}).get("matrix"):
                    conv = comp.record["calibration"]["matrix"].get("converted_from_kv")
                    tip += (f"\nreference from {s.n} standard(s)"
                            + (f" measured at {conv:g} kV, converted by calculation" if conv is not None else "")
                            + (f"; spread {100 * s.log_sd:.0f} %" if np.isfinite(s.log_sd) else " (no spread known)"))
                    if np.isfinite(s.loo_rel_err):
                        tip += f"; median error on the standards (leave one out) {100 * s.loo_rel_err:.0f} %"
                    if conv is not None:
                        tip += f"\nspread and error are those at {conv:g} kV: the conversion is not in them"
                elif s is not None:
                    tip += (f"\ncalibrated on {s.n} EDAX analysis(es); spread {100 * s.log_sd:.0f} %"
                            if np.isfinite(s.log_sd) else f"\ncalibrated on {s.n} EDAX analysis (no spread known)")
                    if np.isfinite(s.loo_rel_err):
                        tip += f"; median error vs EDAX (leave one out) {100 * s.loo_rel_err:.0f} %"
                if e.note:
                    tip += f"\n{e.note}"
                r = qt.get(e.z)
                if e.coating:  # of the coat: the same row in every basis, its net counts in the tooltip
                    name, val, pm = e.symbol, "—", "coating"
                    tip += f"\n{COAT_LIMIT}"
                elif basis in ("wt", "at"):
                    name = e.symbol
                    if e.wt_frac is None:
                        val, pm = "—", ""
                    elif not e.detected:
                        val, pm = "n.d.", ""
                    else:
                        v = num = e.wt_frac if basis == "wt" else (r.at_frac if r is not None else None)
                        val, pm = _pct(v), _pm(v, e.rel_unc)
                elif basis == "formula":
                    if e.z == 8:
                        continue  # O is the oxygens of the formula unit, by stoichiometry
                    name = e.symbol
                    if e.z in atoms:
                        num = atoms[e.z]
                        val = f"{num:.3f}"
                        pm = "" if e.rel_unc is None else f"{num * e.rel_unc:.3f}" if np.isfinite(e.rel_unc) else "?"
                    elif e.wt_frac is not None and not e.detected:
                        val, pm = "n.d.", ""
                    else:
                        val, pm = "—", ""
                        if e.wt_frac:
                            tip += f"\nno valence set: not in the formula; {100 * e.wt_frac:.2f} wt % as element"
                else:
                    if e.z == 8:
                        continue  # O comes from the stoichiometry of the oxides
                    if r is not None and r.oxide is None:
                        name = f"{e.symbol} (not an oxide)"
                        val, pm = "—", ""
                        tip += f"\nno valence set: not converted; {100 * e.wt_frac:.2f} wt % as element"
                    elif r is not None:
                        name = r.oxide
                        v = num = r.oxide_wt_frac if basis == "oxwt" else r.oxide_mol_frac
                        val, pm = _pct(v), _pm(v, e.rel_unc)
                    else:
                        from ..core.quant import load_valences, oxide_formula
                        vv = load_valences()[0].get(e.symbol)
                        name = oxide_formula(e.symbol, int(vv))[0] if vv else f"{e.symbol} (not an oxide)"
                        val, pm = ("n.d." if (e.wt_frac is not None and not e.detected) else "—"), ""
                if e.entered:  # typed, not measured: said in the ± cell and the tooltip
                    pm, tip = "entered", e.note
                if name not in cells:
                    names.append(name)
                    cells[name] = {}
                    row_z[name] = e.z
                cells[name][i] = (val, pm, tip)
                if num is not None and np.isfinite(num):
                    nums.setdefault(name, {})[i] = _number(num, e, 1.0 if basis == "formula" else 100.0)
        n = len(comps)
        return names, [[cells[nm].get(i, ("", "", "")) for i in range(n)] for nm in names], nums, row_z

    def _unit(self) -> tuple[str, int]:
        """(unit of the values of the current basis, decimals shown)."""
        basis = self.basis.currentData()
        if basis == "formula":
            return (f"atoms per {self._formula_o:g} O" if self._formula_o else "atoms"), 3
        return UNITS[basis], 2

    def repeats(self) -> dict[int, int]:
        """The columns of the table that repeat counts of another column (`core.stats.shared_with`: a sum next to a
        spectrum it holds, the whole of a map next to one of its regions): {column: a column that stays}. They are
        shown, and left out of Mean, SD (n) and Δ: the same counts twice are not two measurements."""
        from ..core.stats import shared_with
        comps = [c for _, c, _ in self.results if c is not None]
        return {i: j for i, j in enumerate(shared_with([c.source for c in comps])) if j is not None}

    def _repeat_words(self) -> str:
        """The spectra left out of Mean, SD (n) and Δ and why, in words; '' when none is."""
        labs = [lab for lab, c, _ in self.results if c is not None]
        return "; ".join(f"{labs[i]} (shares counts with {labs[j]})" for i, j in sorted(self.repeats().items()))

    def summary(self) -> list[tuple[str, str, str]]:
        """Per row of the table: (mean, "SD (n)", tooltip) over the spectra shown; [] when the table has no such
        columns (fewer than two spectra that are measurements of their own, or the Analysed depth basis)."""
        return self._summary(*self._rows()[:3])[0]

    def _summary(self, names, cells, nums) -> tuple[list[tuple[str, str, str]], str]:
        """`summary`, and the total of the means of the rows (of the means, not of the cells as rounded)."""
        basis = self.basis.currentData()
        rep = self.repeats()
        n_spec = (len(cells[0]) if cells else 0) - len(rep)  # the spectra that are measurements of their own
        if basis == "depth" or n_spec < 2:
            return [], ""
        unit, d = self._unit()
        twice = f"\nNot in the mean: {self._repeat_words()}" if rep else ""
        out, means = [], []
        for nm, row in zip(names, cells):
            got = [v for i, v in nums.get(nm, {}).items() if i not in rep]
            nd = sum(1 for i, (val, _, _) in enumerate(row) if val == "n.d." and i not in rep)
            left = [f"not detected in {nd}"] if nd else []
            if n_spec - len(got) - nd:
                left.append(f"no value in {n_spec - len(got) - nd}")
            left = f"\nLeft out, of the {n_spec} spectra: {', '.join(left)}" if left else ""
            if nd and got:
                left += " (the mean of the detected values is above the mean over all the spectra)"
            left += twice
            total = spread([v for v, _, _ in got], [s for _, s, _ in got])
            if total is None:
                out.append(("", "", f"No value in the {n_spec} spectra: no mean{twice}"))
                continue
            means.append(total.mean)
            if total.n == 1:
                out.append((f"{total.mean:.{d}f}", "— (1)", f"One spectrum with a value in this row: "
                                                            f"{total.mean:.{d}f} {unit}, no standard deviation{left}"))
                continue
            counting = spread([v for v, _, _ in got], [c for _, _, c in got])
            tip = (f"Mean of {total.n} spectra: {total.mean:.{d}f} {unit}\n"
                   f"SD between the spectra {_two(total.sd)} (n − 1); standard error of the mean {_two(total.sem)} "
                   f"(SD/√n)")
            if np.isfinite(counting.ratio):
                # the normalisation to 100 % ties the rows together: a major element scatters less than its own
                # peak ((1 - w) x its counting noise, plus the share of the others), so spectra that agree read 1
                # or less, not 1
                tip += (f"\nScatter between spectra = {_two(counting.ratio)} × the counting noise of one spectrum "
                        f"(median {_two(counting.median_sigma)} {unit}); about 1 or below: the spectra agree (the "
                        f"normalisation to 100 % makes a major element scatter less than its own peak)")
            if np.isfinite(total.ratio):
                tip += (f"\nScatter between spectra = {_two(total.ratio)} × the uncertainty of one spectrum (median ± "
                        f"{_two(total.median_sigma)} {unit}): ± also holds the calibration spread, the same for every "
                        f"spectrum, which does not make them differ")
            out.append((f"{total.mean:.{d}f}", f"{total.sd:.{d}f} ({total.n})", tip + left))
        return out, f"{sum(means):.{d}f}"

    def nominal_columns(self) -> list[tuple[str, str, str, str]]:
        """Per row of the table: (nominal, Δ = mean of the spectra shown − nominal, tooltip of the nominal, tooltip
        of Δ); [] when the table has no such columns (no nominal composition typed, or a basis it is not given in)."""
        return self._nominal_columns(*self._rows())[0]

    def _nominal_columns(self, names, cells, nums, row_z) -> tuple[list[tuple[str, str, str, str]], str]:
        """`nominal_columns`, and the total of the nominal values of the rows (of the values, not of the cells as
        rounded: a nominal that fills the rows reads 100.00)."""
        basis = self.basis.currentData()
        if not self._nominal or basis not in C.NOMINAL_BASES or not names:
            return [], ""
        try:
            nominal, _missing = C.nominal_values(self._nominal, [c for _, c, _ in self.results if c is not None], basis)
        except ValueError:  # none of the rows is in the nominal: the notes say so
            return [], ""
        unit, d = self._unit()
        rep = self.repeats()
        n_spec = len(cells[0]) - len(rep)  # the spectra that are measurements of their own
        out = []
        for nm, row in zip(names, cells):
            z = row_z.get(nm)
            if z not in nominal:
                why = ("Not written as an oxide: no nominal value in this basis" if nm.endswith("(not an oxide)") else
                       "Not in the composition (coat, or not quantified): no nominal value")
                out.append(("", "", why, why))
                continue
            nom = 100.0 * nominal[z]
            nom_tip = f"Nominal: {nom:.{d}f} {unit}" + ("" if nom > 0 else " (not in the nominal composition typed)")
            got = [v for i, v in nums.get(nm, {}).items() if i not in rep]
            s = spread([v for v, _, _ in got], [sg for _, sg, _ in got])
            if s is None:
                out.append((f"{nom:.{d}f}", "", nom_tip, f"No measured value in this row: no difference with the "
                                                         f"nominal {nom:.{d}f} {unit}"))
                continue
            delta = s.mean - nom
            what = f"Mean of {s.n} spectra" if s.n > 1 else "Measured"
            tip = f"{what} − nominal = {delta:+.{d}f} {unit} ({s.mean:.{d}f} − {nom:.{d}f})"
            side = "Higher" if delta > 0 else "Lower"
            if any(pm == "entered" for _, pm, _ in row):
                tip += "\nEntered as not measured: the difference of two entries, no σ"
            elif delta == 0:
                tip += "\nEqual to nominal"
            elif s.n > 1:
                # A difference with a nominal value is a question of accuracy: the yardstick is the ± of a spectrum,
                # which holds the calibration spread (it moves every spectrum together, so the SD between the
                # spectra does not show it). The SD comes second: on a homogeneous sample it is small, and the
                # difference in SD units is large without meaning that the sample is off.
                if np.isfinite(s.median_sigma) and s.median_sigma > 0:
                    tip += (f"\n{side} than nominal by {_two(abs(delta) / s.median_sigma)} × the ± of one spectrum "
                            f"(median {_two(s.median_sigma)} {unit}: counting noise and calibration spread)")
                else:
                    tip += f"\n{side} than nominal; the ± of the spectra is not known"
                if np.isfinite(s.sd) and s.sd > 0:
                    tip += (f"\nThe {s.n} spectra agree within SD {_two(s.sd)} {unit}: the difference is "
                            f"{_two(abs(delta) / s.sd)} × that scatter, the same in every spectrum")
                else:
                    tip += f"\nThe {s.n} spectra do not differ: no scatter to compare with"
            elif np.isfinite(got[0][1]) and got[0][1] > 0:
                tip += (f"\n{side} than nominal by {_two(abs(delta) / got[0][1])} σ (σ = 1σ of the spectrum, "
                        f"{_two(got[0][1])} {unit})")
            else:
                tip += f"\n{side} than nominal; no σ to compare with (the uncertainty of this row is not known)"
            if s.n < n_spec:
                tip += f"\n{n_spec - s.n} of the {n_spec} spectra have no value in this row: not in the mean"
            if rep:
                tip += f"\nNot in the mean: {self._repeat_words()}"
            shown = f"{delta:+.{d}f}"
            out.append((f"{nom:.{d}f}", shown if float(shown) else f"{0.0:.{d}f}", nom_tip, tip))  # no "-0.00"
        total = sum(100.0 * nominal[z] for z in {row_z.get(nm) for nm in names} if z in nominal)
        return out, f"{total:.{d}f}"

    def _nominal_notes(self, comps) -> tuple[str, str]:
        """What the notes say of the nominal composition typed: (why it shows no column, what was done with it);
        '' for a line there is nothing to say in."""
        if self._nominal_error:
            return self._nominal_error, ""
        if not self._nominal or not comps:
            return "", ""
        basis = self.basis.currentData()
        if basis not in C.NOMINAL_BASES:
            return "", "Nominal: shown in the wt %, at % and oxide bases."
        try:
            _nominal, missing = C.nominal_values(self._nominal, [c for _, c in comps], basis)
        except ValueError as exc:
            return str(exc), ""
        typed = sum(n.amount for n in self._nominal)
        text = (f"Nominal: {', '.join(f'{n.formula} {n.amount:g}' for n in self._nominal)} taken as wt % of the "
                f"compounds, normalised to 100 (typed total {typed:g}); converted to {NOMINAL_BASIS_TEXT[basis]} and "
                f"normalised over the rows of the table, as the measured values are.")
        if missing:
            text += f" Not rows of the table, so left out: {', '.join(symbol(z) for z in missing)}."
        return "", text

    def _depth_rows(self, comps):
        """Rows of the Analysed depth basis: per line (mass depth ug/cm2, depth um or '', tooltip), then the electron
        range. Micrometres only with a density entered."""
        from ..core.depth import FRACTION, depth_um
        names: list[str] = []
        cells: dict[str, dict[int, tuple[str, str, str]]] = {}
        rho = self._density

        def cell(mass, tip):
            if not np.isfinite(mass):
                return "—", "", tip
            return f"{mass:.0f}", (f"{depth_um(mass, rho):.2f}" if rho else ""), tip

        for i, (lab, comp) in enumerate(comps):
            d = comp.depth
            if d is None:  # no composition found for this spectrum (the notes say why): no depth, and shown as such
                cells.setdefault(DEPTH_ROW, {})[i] = ("—", "", "No composition for this spectrum: no depth")
                continue
            for ln in d.lines:
                tip = (f"{ln.name}: {100 * FRACTION:.0f} % of the X-rays that reach the detector are produced above "
                       f"{ln.emitted_ug_cm2:.0f} µg/cm²" if np.isfinite(ln.emitted_ug_cm2) else f"{ln.name}: no depth")
                if np.isfinite(ln.generated_ug_cm2):
                    tip += f"\n{100 * FRACTION:.0f} % of those generated (before absorption): above {ln.generated_ug_cm2:.0f} µg/cm²"
                if ln.note:
                    tip += f"\n{ln.note}"
                tip += f"\n{d.beam_kv:g} kV, take-off {d.toa_deg:g}°, in the composition found here"
                if ln.name not in cells:
                    names.append(ln.name)
                    cells[ln.name] = {}
                cells[ln.name][i] = cell(ln.emitted_ug_cm2, tip)
            cells.setdefault(DEPTH_ROW, {})[i] = cell(
                d.range_ug_cm2, f"How deep the beam electrons go at {d.beam_kv:g} kV in the composition found here "
                                f"(Kanaya & Okayama 1972): {d.range_ug_cm2:.0f} µg/cm²")
        if DEPTH_ROW in cells:
            names.append(DEPTH_ROW)
        n = len(comps)
        for i in range(n):  # a line another spectrum has: said, not left blank
            for nm in names:
                cells[nm].setdefault(i, ("—", "", "No depth for this line in this spectrum"))
        return names, [[cells[nm].get(i, ("", "", "")) for i in range(n)] for nm in names]

    def render(self):
        comps = [(lab, c) for lab, c, _ in self.results if c is not None]
        errors = [(lab, err) for lab, c, err in self.results if c is None]
        t = self.table
        t.clear()
        self.hint.hide()
        t.show()
        names, cells, nums, row_z = self._rows()
        depth, formula = self.basis.currentData() == "depth", self.basis.currentData() == "formula"
        if formula and self._formula_o is None and comps:  # the table says what it waits for
            t.setColumnCount(1)
            t.setRowCount(1)
            t.setHorizontalHeaderLabels(["Atoms per formula"])
            it = QTableWidgetItem(FORMULA_HINT)
            it.setToolTip(FORMULA_TIP)
            t.setItem(0, 0, it)
            self._value_cols = []
            self._size_columns()
            self._set_notes(self.notes_html(comps, errors))
            self.filled.emit()
            return
        unit, digits = self._unit()
        heads = ["Line" if depth else "Element" if self.basis.currentData() in ("wt", "at", "formula") else "Oxide"]
        for lab, _ in comps:
            heads += [f"{lab} ({unit})", "µm" if depth else "± (1σ)"]
        first_extra = len(heads)  # the columns after those of the spectra
        summ, mean_total = self._summary(names, cells, nums)
        if summ:
            heads += ["Mean", "SD (n)"]
        first_nominal = len(heads)
        nomi, nominal_total = self._nominal_columns(names, cells, nums, row_z)
        if nomi:
            heads += ["Nominal", "Δ"]
        t.setColumnCount(len(heads))
        t.setRowCount(len(names) + (1 if names and not depth else 0))
        t.setHorizontalHeaderLabels(heads)
        if summ:
            t.horizontalHeaderItem(first_extra).setToolTip(
                f"Mean ({unit}) over the spectra shown that have a value in the row; n.d. and — are left out (the "
                f"tooltip of each cell says how many)")
            t.horizontalHeaderItem(first_extra + 1).setToolTip(
                "Standard deviation between the spectra (n − 1), and the number of spectra in it. The tooltip of each "
                "cell compares it with the uncertainty of one spectrum: a scatter near or below the counting noise "
                "means the spectra agree, a larger one that they differ (the sample, or the conditions, vary). A sum shown "
                "with a spectrum it holds, and a whole map or line shown with one of its regions, are left out. "
                "Regions of one map count as separate measurements: true when they do not overlap")
        if nomi:
            t.horizontalHeaderItem(first_nominal).setToolTip(
                f"The nominal composition typed (Nominal field), in {unit}: taken as wt % of the compounds, normalised "
                f"to 100, converted to this basis and normalised over the rows of the table")
            t.horizontalHeaderItem(first_nominal + 1).setToolTip(
                f"Measured − nominal, in {unit}: the mean of the spectra shown minus the nominal value. The tooltip of "
                f"each cell compares it with the ± of one spectrum (counting noise and calibration spread) and, with "
                f"two spectra or more, with the scatter between them")
        for c in range(1, first_extra, 2):
            t.horizontalHeaderItem(c).setToolTip(heads[c])
            t.horizontalHeaderItem(c + 1).setToolTip(
                ("Depth in micrometres = mass depth / density: " + (f"{self._density:g} g/cm³ entered" if self._density
                                                                     else "enter the density of the sample (Density)"))
                if depth else "1 sigma: counting statistics of the fitted peak and the spread "
                              "of its calibration; normalization correlations ignored")
        right = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        self._value_cols = list(range(1, first_extra, 2))
        # the bar beside a number: its value over the largest of the table (one scale for every spectrum)
        shown = [float(val) for row in cells for val, _, _ in row if val not in NO_VALUE] if not depth else []
        largest = max(shown, default=0.0)
        for r, nm in enumerate(names):
            t.setItem(r, 0, QTableWidgetItem(nm))
            for i, (val, pm, tip) in enumerate(cells[r]):
                a, b = QTableWidgetItem(val), QTableWidgetItem(pm)
                if largest > 0 and val not in NO_VALUE:
                    a.setData(BAR_ROLE, max(float(val), 0.0) / largest)
                for it in (a, b):
                    it.setTextAlignment(right)
                    it.setToolTip(tip)
                t.setItem(r, 1 + 2 * i, a)
                t.setItem(r, 2 + 2 * i, b)
            if summ:
                for c, text in enumerate(summ[r][:2]):
                    it = QTableWidgetItem(text)
                    it.setTextAlignment(right)
                    it.setToolTip(summ[r][2])
                    t.setItem(r, first_extra + c, it)
            if nomi:
                for c in range(2):
                    it = QTableWidgetItem(nomi[r][c])
                    it.setTextAlignment(right)
                    it.setToolTip(nomi[r][2 + c])
                    t.setItem(r, first_nominal + c, it)
        if names and not depth:
            r = len(names)
            t.setItem(r, 0, QTableWidgetItem("Total"))
            for i in range(len(comps)):
                tot = sum(float(cells[k][i][0]) for k in range(len(names)) if cells[k][i][0] not in NO_VALUE)
                it = QTableWidgetItem(f"{tot:.{digits}f}")
                it.setTextAlignment(right)
                it.setToolTip(f"Sum of the cations in a formula unit of {self._formula_o:g} oxygens" if formula else
                              "Normalized to 100 % over the quantified elements"
                              + (" and the compounds entered as not measured" if self._nm else ""))
                t.setItem(r, 1 + 2 * i, it)
            if summ:
                it = QTableWidgetItem(mean_total)
                it.setTextAlignment(right)
                it.setToolTip("Sum of the means of the rows. It differs from the totals of the spectra when a row is "
                              "not detected in some of them: those are left out of its mean")
                t.setItem(r, first_extra, it)
            if nomi:
                it = QTableWidgetItem(nominal_total)
                it.setTextAlignment(right)
                it.setToolTip("Sum of the nominal values of the rows: the nominal composition is normalised over the "
                              "rows of the table")
                t.setItem(r, first_nominal, it)
        self._size_columns()
        self._set_notes(self.notes_html(comps, errors))
        self.filled.emit()

    def _size_columns(self):
        """Widths of the columns. Each is as wide as its header and cells need; the columns of the spectra then
        share the width the table has left, all the same: the table is as wide as the tab (it stood narrow beside
        an empty half of it). Too many spectra for their full headers: the headers are cut with … (the tooltip has
        them whole). Too many even so: the table scrolls. A number is never cut."""
        t = self.table
        h = t.horizontalHeader()
        n = t.columnCount()
        values = [c for c in self._value_cols if c < n]
        if not values:
            h.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
            return
        h.setSectionResizeMode(QHeaderView.ResizeMode.Fixed)
        cells = [max(t.sizeHintForColumn(c), 0) for c in range(n)]
        width = [max(cells[c], h.sectionSizeHint(c)) for c in range(n)]
        fixed = sum(width[c] for c in range(n) if c not in values)
        least = max(max(cells[c] for c in values), VALUE_MIN_PX)
        share = max((t.viewport().width() - fixed) // len(values), least)
        for c in range(n):
            h.resizeSection(c, share if c in values else width[c])

    def eventFilter(self, obj, ev):
        if obj is self.table.viewport() and ev.type() == QEvent.Type.Resize:
            self._size_columns()
        return super().eventFilter(obj, ev)

    def wanted_height(self) -> int:
        """Height of the panel at which every row of the table shows."""
        t, lay = self.table, self.layout()
        table = (t.horizontalHeader().sizeHint().height() + t.rowCount() * t.verticalHeader().defaultSectionSize()
                 + 2 * t.frameWidth() + t.horizontalScrollBar().sizeHint().height())
        m = lay.contentsMargins()
        return (m.top() + self.basis.sizeHint().height() + lay.spacing() + self.not_measured.sizeHint().height()
                + lay.spacing() + table + m.bottom())

    def _coat_note(self) -> str:
        """The sentence of the notes for a coat left out of the peak fit (carbon). A metal coat is said by each
        composition (`core.composition.compose`: a line of its own)."""
        coat, in_fit = self.coat()
        out = [symbol(z) for z in self.zs if z in coat]
        return f" {', '.join(out)} left out (coating)." if out and not in_fit else ""

    def _basis_note(self) -> str:
        """The sentence of the notes on where the oxygen of the basis shown comes from."""
        basis = self.basis.currentData()
        if basis in ("oxwt", "oxmol"):
            return " Oxides: O by stoichiometry from the valence table."
        if basis == "formula" and self._formula_o is not None:
            return (f" Atoms per formula unit of {self._formula_o:g} oxygens: cations from the valence table, O by "
                    f"stoichiometry (a measured O is not used); an element with no valence is not in the formula.")
        return ""

    def notes_html(self, comps, errors) -> str:
        parts = []
        if self._nm_error:
            parts.append(f"<span style='color:{theme.tone_color('warning')}'>! Not measured: {self._nm_error}. "
                         f"Nothing entered is used.</span>")
        if self._density_error:
            parts.append(f"<span style='color:{theme.tone_color('warning')}'>! Density: {self._density_error}. "
                         f"No depth in micrometres.</span>")
        nominal_problem, nominal_fact = self._nominal_notes(comps)
        if nominal_problem:
            parts.append(f"<span style='color:{theme.tone_color('warning')}'>! Nominal: {nominal_problem}. "
                         f"No nominal column.</span>")
        if self.basis.currentData() == "formula":
            if self._formula_error:
                parts.append(f"<span style='color:{theme.tone_color('warning')}'>! O per formula: "
                             f"{self._formula_error}. No formula.</span>")
            elif self._formula_o is None:
                parts.append(f"{FORMULA_HINT}: the table then gives the atoms of each cation in one formula unit.")
        if self.basis.currentData() == "depth":
            from ..core.depth import FRACTION
            made = sorted({n for _, c in comps if c.depth is not None for n in c.depth.notes})
            none = [lab for lab, c in comps if c.depth is None]
            parts.append(
                f"<i>Analysed depth: for each line, the depth above which {100 * FRACTION:.0f} % of the X-rays that "
                f"reach the detector are produced (depth distribution of the XPP model, absorption along the take-off "
                f"direction), and the electron range (Kanaya &amp; Okayama 1972), both in the composition found in each "
                f"spectrum. Flat, homogeneous sample assumed: a coating, a layer or a grain thinner than the depth is "
                f"not described. "
                + ("".join(f"{m}. " for m in made))
                + (f"Micrometres for a density of {self._density:g} g/cm³." if self._density else
                   "Mass depth only: enter the density of the sample for micrometres (µm = µg/cm² / density / 100).")
                + (f" No depth for {', '.join(none)}: nothing quantified." if none else "") + "</i>")
        cals = {}
        same: dict[tuple[str, str, str], list[str]] = {}  # (level, message, link) -> spectra: one line per message
        for lab, comp in comps:
            cal = comp.record.get("calibration", {})
            cals[(cal.get("beam_kv"), len(cal.get("analyses_used", [])))] = cal
            for f in comp.flags:
                text = f.message
                link = ""
                for p in comp.unexplained:
                    if p.text() in text and p.candidates:
                        links = []  # one link per candidate named in the message: the order is not a probability
                        for cand in p.candidates[:3]:
                            sym = cand.split()[0]
                            try:
                                links.append(f"<a href='mark:{atomic_number(sym)}'>Mark {sym}</a>")
                            except ValueError:
                                continue
                        link = (" " + " · ".join(dict.fromkeys(links))) if links else ""
                same.setdefault((f.level, text, link), []).append(lab)
        for (level, text, link), labs in same.items():
            who = f"All {len(labs)} spectra" if len(labs) == len(comps) > 1 else ", ".join(labs)
            parts.append(f"<span style='color:{theme.tone_color(level)}'>{theme.TONE_GLYPH.get(level, '')} "
                         f"{who}: {text}</span>{link}")
        for lab, err in errors:
            parts.append(f"<span style='color:{theme.tone_color('warning')}'>! {lab}: {err}</span>")
        coat, in_fit = self.coat()
        unmarked = [z for z in coat if z not in self.zs] if in_fit and comps else []
        if unmarked:  # the choice does nothing for them: said, with the way to change it
            parts.append(f"Coating {self.coating.currentText()}: {', '.join(symbol(z) for z in unmarked)} not marked, "
                         f"so not in the peak fit. "
                         + " · ".join(f"<a href='mark:{z}'>Mark {symbol(z)}</a>" for z in unmarked))
        n_own = len(comps) - len(self.repeats())
        if self.basis.currentData() != "depth" and self.repeats() and (n_own >= 2 or self._nominal):
            # the same counts twice are not two measurements: said once, a fact in plain text, and only when the
            # table shows a mean or a difference (a whole map next to a selection, with nothing typed, shows none)
            parts.append(f"Not in Mean, SD (n) and Δ: {self._repeat_words()}. "
                         + ("Δ is that of the one spectrum left." if n_own < 2 else
                            f"They are taken over the {n_own} other spectra."))
        if self.basis.currentData() != "depth":
            # O measured against the O of the oxides, where it can be said (O measured, every valence known): a fact
            # in plain text, no tone and no verdict
            checks = [(lab, oxygen_ratio(c.quant)) for lab, c in comps if c.quant is not None]
            checks = [(lab, k) for lab, k in checks if k is not None]
            if len(checks) == 1:
                parts.append(f"{checks[0][0]}: {oxygen_sentence(checks[0][1])}")
            elif checks:
                parts.append("O measured / O of the oxides (measured at %, at % from the valences): "
                             + "; ".join(f"{lab} {k:.2f} ({100 * m:.1f}, {100 * need:.1f})"
                                         for lab, (k, m, need) in checks))
        if nominal_fact:
            parts.append(nominal_fact)
        for (kv, n), cal in cals.items():
            loo = cal.get("sensitivities", {})
            if cal.get("matrix"):
                errs = ", ".join(f"{k.split()[0]} {100 * v['leave_one_out_median_rel_err']:.0f} %"
                                 for k, v in loo.items() if k.split()[0] in {e.symbol for _, c in comps
                                                                            for e in c.elements}
                                 and np.isfinite(v["leave_one_out_median_rel_err"]))
                conv = cal["matrix"].get("converted_from_kv")
                head = (f"Standards library at {kv:g} kV ({n} standards)" if conv is None else
                        f"Standards library measured at {conv:g} kV, converted to {kv:g} kV ({n} standards)")
                at = "" if conv is None else f" (at {conv:g} kV)"
                parts.append(f"<i>{head}: pure-element references, XPP "
                             f"matrix correction, normalized to 100 % (no beam current on the sample). "
                             f"{'Median error on the standards, each predicted from the others' + at + ': ' + errs + '. ' if errs else ''}"
                             f"Elements neither marked nor entered as not measured (B, Li, H) are not in the total."
                             f"{self._coat_note()}"
                             f"{self._basis_note()}</i>")
                continue
            errs = ", ".join(f"{k.split()[0]} {100 * v['leave_one_out_median_rel_err']:.0f} %"
                             for k, v in loo.items() if np.isfinite(v["leave_one_out_median_rel_err"]))
            why: dict = {}
            for reason in cal.get("left_out_reasons", []):
                short = ("their element list misses a peak" if reason.startswith("EDAX list") else
                         "peak fit problem" if reason.startswith("peak fit") else
                         "fit failed" if reason.startswith("fit failed") else
                         "no element line shared with the others" if reason.startswith("shares no") else
                         "fewer than two usable elements" if reason.startswith("fewer") else reason or "other")
                why[short] = why.get(short, 0) + 1
            left = "; ".join(f"{k}: {v}" for k, v in why.items())
            parts.append(f"<i>Calibrated on {n} EDAX quantification(s) at {kv:g} kV in this file"
                         f"{f' (left out: {left})' if left else ''}. "
                         f"{'Median error against EDAX, each analysis predicted from the others (elements ≥ 0.5 wt % and ≥ 10 σ; minor elements have no such estimate): ' + errs + '. ' if errs else ''}"
                         f"No ZAF of its own: a region far from the calibrated compositions may be off by more."
                         f"{self._coat_note()}"
                         f"{self._basis_note()}</i>")
        return "<br>".join(parts)

    def _link(self, href: str):
        if href.startswith("mark:"):
            z = int(href.split(":", 1)[1])
            if z not in self.ws.elements:
                self.ws.elements.set(list(self.ws.elements.zs) + [z])

    # ------------------------------------------------------------------ copy / export
    def copy(self):
        self._settle()
        QGuiApplication.clipboard().setText(table_tsv(self.table, False))
        self.ws.statusBar().showMessage("composition table copied", 4000)

    def export(self, path):
        from ..export.tables import write_composition
        res = [(lab, c) for lab, c, _ in self.results if c is not None]
        if not res:
            return []
        return write_composition(res, path, self._density, self._formula_o, self._nominal)

    def export_dialog(self):
        self._settle()
        res = [(lab, c) for lab, c, _ in self.results if c is not None]
        if not res:
            self.ws.statusBar().showMessage("nothing to export: no composition computed", 5000)
            return
        proj = next((p for _, _, p in self.items if p is not None), None)
        path = self.ws.ask_save(proj, "Save composition", "CSV (*.csv)", "composition.csv")
        if path is None:
            return
        out = self.ws.guarded_write(lambda: self.export(path), path.parent)
        if out:
            self.ws.statusBar().showMessage(f"wrote {', '.join(p.name for p in out)} → {path.parent}", 8000)
