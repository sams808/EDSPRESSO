"""Common parts of the document views (spectra, map, field, line): the compact view toolbar, the contract with the
main window (status readouts, Elements context, figure export) and the figure request handed to the export dialog."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QAction, QActionGroup
from PySide6.QtWidgets import QLabel, QSizePolicy, QToolBar, QToolButton, QVBoxLayout, QWidget


@dataclass
class ExportOption:
    """One control of the export dialog. The kind follows the default unless given:
    bool -> check box; list of strings -> choice (first = default); float -> number (range, step, suffix);
    kind 'color' -> colour choice (default = a colour name); kind 'multi' -> check list (default = [(text, on)]);
    kind 'text' -> one-line text. `group` starts a new titled section in the form."""

    key: str
    label: str
    default: object
    tip: str = ""
    kind: str = ""  # "", "color", "multi", "text"
    range: tuple[float, float, float] | None = None  # (minimum, maximum, step) of a number
    suffix: str = ""
    group: str = ""
    remember: bool = True  # False: always start from the default (names of the spectra of this figure)


@dataclass
class FigureRequest:
    """What the export dialog needs: a draw function into a matplotlib Figure, a size, a few view-specific options."""

    what: str  # e.g. "Spectra", "Map Si K" (dialog title)
    suggested_name: str  # file stem
    folder: Path
    draw: Callable  # draw(fig, settings: dict) -> record dict (sources, processing)
    width_mm: float = 160.0
    height_mm: float = 90.0
    aspect: float | None = None  # height / width when the figure has a fixed shape (images); None = free
    height_for: Callable | None = None  # height_for(width_mm, settings) -> height_mm (overrides aspect)
    options: list[ExportOption] = field(default_factory=list)
    data_export: Callable | None = None  # data_export(folder) -> list[Path]: the numbers behind the figure
    kind: str = "figure"  # settings are remembered per kind: spectra, map, field, line, profile, layout


class DocumentView(QWidget):
    """Base class. Subclasses fill `self.body` and the toolbar, and override the hooks below."""

    kind = "view"
    readout = Signal(str)  # cursor readout for the status bar
    message = Signal(str)  # transient status message
    context_changed = Signal()  # beam / EDAX set / resolution changed: the Elements panel follows
    peak_clicked = Signal(float)  # identify the peak at this energy
    title_changed = Signal()
    touched = Signal()  # the user worked in the view: a preview tab becomes a kept tab

    def __init__(self, workspace, project, parent=None):
        super().__init__(parent)
        self.ws = workspace
        self.project = project
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        self.toolbar = QToolBar()
        self.toolbar.setObjectName("view_toolbar")
        self.toolbar.setMovable(False)
        self.toolbar.setFloatable(False)
        self.toolbar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        lay.addWidget(self.toolbar)
        self.body = QVBoxLayout()
        self.body.setContentsMargins(0, 0, 0, 0)
        self.body.setSpacing(0)
        lay.addLayout(self.body, 1)
        self.note = QLabel("")
        self.note.setObjectName("viewer_note")
        self.note.setWordWrap(True)
        self.note.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.note.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.note.setContentsMargins(8, 2, 8, 4)
        lay.addWidget(self.note)

    # ------------------------------------------------------------------ toolbar helpers
    def tb_action(self, text: str, tip: str, slot=None, checkable: bool = False, checked: bool = False,
                  shortcut: str | None = None) -> QAction:
        a = QAction(text, self)
        a.setToolTip(tip + (f" ({shortcut})" if shortcut else ""))
        a.setStatusTip(tip)
        a.setCheckable(checkable)
        if checkable:
            a.setChecked(checked)
        if slot is not None:
            (a.toggled if checkable else a.triggered).connect(slot)
        if shortcut:
            from PySide6.QtGui import QKeySequence
            a.setShortcut(QKeySequence(shortcut))
            a.setShortcutContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
        self.toolbar.addAction(a)
        return a

    def tb_choice(self, items: list[tuple[str, str, str]], current: str, slot) -> QActionGroup:
        """Segmented exclusive buttons: items (key, text, tip). slot(key) on change."""
        g = QActionGroup(self)
        g.setExclusive(True)
        for key, text, tip in items:
            a = QAction(text, self)
            a.setCheckable(True)
            a.setChecked(key == current)
            a.setData(key)
            a.setToolTip(tip)
            g.addAction(a)
            self.toolbar.addAction(a)
        g.triggered.connect(lambda a: slot(a.data()))
        return g

    def tb_label(self, text: str) -> QLabel:
        lab = QLabel(text)
        lab.setObjectName("muted")
        lab.setContentsMargins(6, 0, 2, 0)
        self.toolbar.addWidget(lab)
        return lab

    def tb_spacer(self):
        w = QWidget()
        w.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        self.toolbar.addWidget(w)

    def tb_menu_button(self, text: str, tip: str, menu) -> QToolButton:
        b = QToolButton()
        b.setText(text)
        b.setToolTip(tip)
        b.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        b.setMenu(menu)
        self.toolbar.addWidget(b)
        return b

    # ------------------------------------------------------------------ hooks
    def key(self) -> str:
        raise NotImplementedError

    def title(self) -> str:
        raise NotImplementedError

    def tooltip(self) -> str:
        return self.title()

    def beam_kev(self) -> float | None:
        return None

    def edax_zs(self) -> list[int]:
        return []

    def fwhm_at(self):
        """callable energy_keV -> FWHM eV for the Elements panel, or None."""
        return None

    auto_id_independent = False  # True: the spectra of `auto_id_source` are searched each on its own

    def auto_id_signature(self):
        """What an Auto ID result of this view depends on: the result is forgotten when this changes."""
        return self.key()

    def beam_kevs(self) -> list[float]:
        """Every beam energy of the view (one, except in a list of spectra acquired at several)."""
        kv = self.beam_kev()
        return [kv] if kv else []

    def auto_id_source(self):
        """What Auto ID (Elements panel) searches in this view: None when there is nothing, else a callable
        (progress, cancelled) -> [Spectrum], run on a worker thread, that only reads what it was given here (the
        sum spectrum first, then its parts)."""
        return None

    def details_nodes(self) -> list:
        """io nodes whose metadata, quant and checks the Details dock shows for this view."""
        return []

    def figure_request(self) -> FigureRequest | None:
        return None

    def spectra_held(self) -> list:
        """Every Spectrum the view holds, stored or summed: their labels follow a rename in the Project panel."""
        return []

    def names_changed(self, old_labels: dict):
        """A specimen, field or analysis was renamed in the Project panel and the labels of the spectra held were
        updated: show the new names. old_labels: {id(Spectrum): the label it had} for those that changed."""
        pass

    def restyle(self):
        pass

    def on_elements_changed(self):
        pass

    def on_preview_changed(self):
        """A candidate element is hovered in the Elements panel: redraw line markers only (cheap)."""
        pass

    def shutdown(self):
        pass
