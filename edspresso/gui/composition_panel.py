"""Composition tab: wt %, at %, oxide wt % or oxide mol % of any spectrum (a pixel, a box, a lasso, a phase, a stored
analysis), from `core.composition`: calibrated on EDAX's quantifications in the same file, or on the user's standards
library (`core.standards`, XPP matrix correction), as the Method menu says.

The calibration of a file and beam energy is computed once in the background and kept for the session. The
composition of the shown spectra is recomputed when the spectra, the marked elements or "Leave out C" change; the
basis menu only changes the display.
"""

from __future__ import annotations

import logging
import threading

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import (QCheckBox, QComboBox, QFrame, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QScrollArea,
                               QTableWidget, QTableWidgetItem, QToolButton, QVBoxLayout, QWidget)

from ..core import composition as C
from ..core.quant import quant_table
from ..io.elements import atomic_number
from . import theme
from .widgets import enable_copy_menu, settings, table_tsv, wrapping_label

log = logging.getLogger("edspresso.gui")

BASES = [("wt", "wt % (elements)", "Weight percent of the elements, normalized to 100 % over the marked elements"),
         ("at", "at % (elements)", "Atomic percent of the elements (from wt % and xraylib atomic weights)"),
         ("oxwt", "Oxide wt %", "Weight percent of oxides: each cation written as one oxide (valence table), O by "
                                "stoichiometry, normalized to 100 %"),
         ("oxmol", "Oxide mol %", "Mole percent of oxide formula units (Na2O, SiO2, …), normalized to 100 %"),
         ("depth", "Analysed depth", "How deep the signal comes from, in the composition found: per line, the depth "
                                     "above which 90 % of the X-rays reaching the detector are produced; and the "
                                     "electron range. Mass depth, and micrometres when a density is entered")]
DEPTH_ROW = "Electron range"
METHODS = [("file", "EDAX results in this file",
            "Sensitivities fitted to EDAX's own quantifications stored in the same file (no ZAF of its own)"),
           ("standards", "Standards library",
            "Pure-element references measured on standards (edspresso standards build) with the XPP matrix "
            "correction; normalized to 100 %. At a beam energy with no library of its own, the references of the "
            "nearest library are converted by calculation (an estimate, said in the note)")]
Z_C = 6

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


def compose_spectrum(sp, proj, zs, use_standards: bool, not_measured, libs) -> tuple[C.Composition | None, str]:
    """Composition of one spectrum as the Composition tab computes it, or (None, why not). Thread-safe.
    libs: the standards libraries (`standards_libraries()`), read with use_standards only."""
    if use_standards:
        from ..core import standards as S
        # the library measured at this beam energy, else the nearest one converted by calculation
        lib = S.library_at(sp.hv_kv, libs, C.KV_TOLERANCE) if sp.hv_kv and sp.hv_kv > 0 else None
        if lib is None:
            have = ", ".join(f"{x.kv:g} kV" for x in libs) or "none"
            return None, _LIBS["error"] or (f"no standards library at {sp.hv_kv:g} kV (libraries: {have}; "
                                            f"build one with 'edspresso standards build')")
        try:
            return C.compose(sp, zs, S.calibration(lib), not_measured), ""
        except RuntimeError as exc:  # references or matrix iteration: this spectrum only
            return None, f"no composition: {exc}"
    if proj is None:
        return None, "this spectrum's file is not open: no calibration"
    if not (sp.hv_kv and sp.hv_kv > 0):
        return None, "beam energy not recorded: no calibration at a known kV"
    return C.compose(sp, zs, calibration_for(proj, sp.hv_kv), not_measured), ""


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


class _Results(list):
    """Results of one computation, with the number of the request they answer."""

    def __init__(self, gen: int):
        super().__init__()
        self.gen = gen


NOT_MEASURED_TIP = ("A compound known to be in the sample that the spectrum cannot give (B2O3, Li2O): its formula "
                    "and its wt % of the whole sample, for example B2O3 17.3; several separated by commas. It "
                    "enters the matrix correction and the total. Not remembered when the app closes.")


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
        self.leave_c = QCheckBox("Leave out C (coating)")
        self.leave_c.setToolTip("Carbon from the conductive coat is not part of the sample: leave it out of the "
                                "normalization (recorded in the export)")
        self.leave_c.setChecked(str(settings().value("composition/leave_out_c", "true")).lower() == "true")
        self.leave_c.toggled.connect(self._leave_c_changed)
        row.addWidget(self.leave_c)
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
        row2.addStretch()
        self._sync_not_measured()
        row.addStretch()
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
        self.table = QTableWidget(0, 0)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(self.fontMetrics().lineSpacing() + 8)  # compact rows
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        enable_copy_menu(self.table)
        lay.addWidget(self.table, 1)
        self.notes = wrapping_label("", "composition_notes")
        self.notes.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
        self.notes.setOpenExternalLinks(False)
        self.notes.linkActivated.connect(self._link)
        # the notes scroll in a short strip so the table keeps the space (about 4 lines visible)
        self.notes_area = QScrollArea()
        self.notes_area.setWidgetResizable(True)
        self.notes_area.setFrameShape(QFrame.Shape.NoFrame)
        self.notes_area.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.notes_area.setWidget(self.notes)
        self.notes_area.setMaximumHeight(int(4.6 * self.fontMetrics().lineSpacing()) + 6)
        # small minimums: the tab must fit the views' default table height (the spectra view gives it 150 px) without
        # taking height from the plot; the splitter makes it larger
        self.notes_area.setMinimumHeight(int(1.5 * self.fontMetrics().lineSpacing()))
        self.table.setMinimumHeight(int(2.5 * (self.fontMetrics().lineSpacing() + 8)))
        lay.addWidget(self.notes_area)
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

    def used_zs(self) -> list[int]:
        return [z for z in self.zs if not (self.leave_c.isChecked() and z == Z_C)]

    def refresh(self, wait: bool = False):
        self._dirty = False
        self._gen += 1  # also when nothing is computed below: a computation still running is then out of date
        gen = self._gen
        zs = self.used_zs()
        items = [(lab, sp, p) for lab, sp, p in self.items if sp is not None]
        if not items:
            self._empty("No spectrum to quantify")
            return
        if not zs:
            self._empty("Mark the elements to quantify (Elements panel, or click a peak)")
            return

        use_standards = self.method.currentData() == "standards"
        not_measured = list(self._nm)  # the other method says in its notes that it leaves them out

        def work(progress, cancelled):
            out = _Results(gen)
            libs = standards_libraries() if use_standards else []
            for i, (lab, sp, proj) in enumerate(items):
                out.append((lab, *compose_spectrum(sp, proj, zs, use_standards, not_measured, libs)))
                progress((i + 1) / len(items))
            return out

        self.notes.setText("computing the composition…")
        if wait:
            self._done(self.ws.jobs.run_now(work))
        else:
            self._computing = True
            self.ws.jobs.submit(f"comp:{self.key}", "Composition", work, self._done, self._error)

    def composer(self, project):
        """(function Spectrum -> (Composition or None, why not), signature): the composition as this tab computes
        it now, for a spectrum of `project`; the signature changes when the function would give another answer.
        The function can run on a worker."""
        zs = self.used_zs()
        use_standards = self.method.currentData() == "standards"
        not_measured = list(self._nm)
        libs = standards_libraries() if use_standards else []

        def compose(sp):
            if not zs:
                return None, "no element marked"
            return compose_spectrum(sp, project, zs, use_standards, not_measured, libs)

        return compose, (tuple(zs), use_standards, self._nm_text, _LIBS["mtime"] if use_standards else None)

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
        typed = self.not_measured.isEnabled() and self.not_measured.text().strip() != self._nm_text
        if typed:
            self._read_not_measured()
        if typed or self._computing:
            self.refresh(wait=True)

    def _basis_changed(self, *_):
        settings().setValue("composition/basis", self.basis.currentData())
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

    def _leave_c_changed(self, on: bool):
        settings().setValue("composition/leave_out_c", "true" if on else "false")
        self.refresh()
        self.inputs_changed.emit()

    def _empty(self, text: str):
        self.results = []
        self.table.clear()
        self.table.setRowCount(0)
        self.table.setColumnCount(0)
        self.notes.setText(text)

    # ------------------------------------------------------------------ display
    def rows(self) -> tuple[list[str], list[list[tuple[str, str, str]]]]:
        """(row names, per row: per spectrum (value text, ± text, tooltip)) for the current basis."""
        basis = self.basis.currentData()
        comps = [(lab, c) for lab, c, _ in self.results if c is not None]
        names: list[str] = []
        cells: dict[str, dict[int, tuple[str, str, str]]] = {}
        if basis == "depth":
            return self._depth_rows(comps)
        for i, (lab, comp) in enumerate(comps):
            qt = {r.z: r for r in quant_table(comp.quant, lab).rows} if comp.quant is not None else {}
            for e in comp.elements:
                s = e.sens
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
                if basis in ("wt", "at"):
                    name = e.symbol
                    if e.wt_frac is None:
                        val, pm = "—", ""
                    elif not e.detected:
                        val, pm = "n.d.", ""
                    else:
                        v = e.wt_frac if basis == "wt" else (r.at_frac if r is not None else None)
                        val, pm = _pct(v), _pm(v, e.rel_unc)
                else:
                    if e.z == 8:
                        continue  # O comes from the stoichiometry of the oxides
                    if r is not None and r.oxide is None:
                        name = f"{e.symbol} (not an oxide)"
                        val, pm = "—", ""
                        tip += f"\nno valence set: not converted; {100 * e.wt_frac:.2f} wt % as element"
                    elif r is not None:
                        name = r.oxide
                        v = r.oxide_wt_frac if basis == "oxwt" else r.oxide_mol_frac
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
                cells[name][i] = (val, pm, tip)
        n = len(comps)
        return names, [[cells[nm].get(i, ("", "", "")) for i in range(n)] for nm in names]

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
        names, cells = self.rows()
        depth = self.basis.currentData() == "depth"
        unit = {"wt": "wt %", "at": "at %", "oxwt": "wt %", "oxmol": "mol %", "depth": "µg/cm²"}[self.basis.currentData()]
        heads = ["Line" if depth else "Element" if self.basis.currentData() in ("wt", "at") else "Oxide"]
        for lab, _ in comps:
            heads += [f"{lab} ({unit})", "µm" if depth else "± (1σ)"]
        t.setColumnCount(len(heads))
        t.setRowCount(len(names) + (1 if names and not depth else 0))
        t.setHorizontalHeaderLabels(heads)
        for c in range(1, len(heads), 2):
            t.horizontalHeaderItem(c).setToolTip(heads[c])
            t.horizontalHeaderItem(c + 1).setToolTip(
                ("Depth in micrometres = mass depth / density: " + (f"{self._density:g} g/cm³ entered" if self._density
                                                                     else "enter the density of the sample (Density)"))
                if depth else "1 sigma: counting statistics of the fitted peak and the spread "
                              "of its calibration; normalization correlations ignored")
        right = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        for r, nm in enumerate(names):
            t.setItem(r, 0, QTableWidgetItem(nm))
            for i, (val, pm, tip) in enumerate(cells[r]):
                a, b = QTableWidgetItem(val), QTableWidgetItem(pm)
                for it in (a, b):
                    it.setTextAlignment(right)
                    it.setToolTip(tip)
                t.setItem(r, 1 + 2 * i, a)
                t.setItem(r, 2 + 2 * i, b)
        if names and not depth:
            r = len(names)
            t.setItem(r, 0, QTableWidgetItem("Total"))
            for i in range(len(comps)):
                tot = sum(float(cells[k][i][0]) for k in range(len(names))
                          if cells[k][i][0] not in ("", "—", "n.d."))
                it = QTableWidgetItem(f"{tot:.2f}")
                it.setTextAlignment(right)
                it.setToolTip("Normalized to 100 % over the quantified elements"
                              + (" and the compounds entered as not measured" if self._nm else ""))
                t.setItem(r, 1 + 2 * i, it)
        t.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.notes.setText(self.notes_html(comps, errors))
        self.filled.emit()

    def wanted_height(self) -> int:
        """Height of the panel at which every row of the table shows (notes at their capped height)."""
        t, lay = self.table, self.layout()
        table = (t.horizontalHeader().sizeHint().height() + t.rowCount() * t.verticalHeader().defaultSectionSize()
                 + 2 * t.frameWidth() + t.horizontalScrollBar().sizeHint().height())
        m = lay.contentsMargins()
        return (m.top() + self.basis.sizeHint().height() + lay.spacing() + self.not_measured.sizeHint().height()
                + lay.spacing() + table + lay.spacing()
                + self.notes_area.maximumHeight() + m.bottom())

    def notes_html(self, comps, errors) -> str:
        parts = []
        if self._nm_error:
            parts.append(f"<span style='color:{theme.tone_color('warning')}'>! Not measured: {self._nm_error}. "
                         f"Nothing entered is used.</span>")
        if self._density_error:
            parts.append(f"<span style='color:{theme.tone_color('warning')}'>! Density: {self._density_error}. "
                         f"No depth in micrometres.</span>")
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
                             f"{' C left out (coating).' if self.leave_c.isChecked() and Z_C in self.zs else ''}"
                             f"{' Oxides: O by stoichiometry from the valence table.' if self.basis.currentData() in ('oxwt', 'oxmol') else ''}</i>")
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
                         f"{' C left out (coating).' if self.leave_c.isChecked() and Z_C in self.zs else ''}"
                         f"{' Oxides: O by stoichiometry from the valence table.' if self.basis.currentData() in ('oxwt', 'oxmol') else ''}</i>")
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
        return write_composition(res, path, self._density)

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
