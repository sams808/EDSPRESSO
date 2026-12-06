"""Periodic-table element picker. Elements without EDS lines in the line database are disabled."""

from __future__ import annotations

from PySide6.QtGui import QFont
from PySide6.QtWidgets import (QDialog, QDialogButtonBox, QGridLayout, QHBoxLayout, QLabel, QPushButton, QToolButton,
                               QVBoxLayout)

from ..core import lines as xlines
from ..io.elements import symbol

_PERIOD_START = [1, 3, 11, 19, 37, 55, 87]


def table_position(z: int) -> tuple[int, int]:
    """(row, column) in the 18-column layout; lanthanides/actinides on rows 8/9 (0-based)."""
    p = max(i for i, s in enumerate(_PERIOD_START) if z >= s)
    i = z - _PERIOD_START[p]
    if p == 0:
        return 0, 0 if z == 1 else 17
    if p in (1, 2):
        return p, i if i < 2 else i + 10
    if p in (3, 4):
        return p, i
    # periods 6 and 7
    if i < 2:
        return p, i
    if 2 <= i <= 15:  # La..Yb / Ac..No
        return 8 + (p - 5), i + 1
    if i == 16:  # Lu / Lr
        return p, 2
    return p, i - 14


class PeriodicTableDialog(QDialog):
    def __init__(self, selected: set[int], highlighted: set[int] = frozenset(), beam_kev: float | None = None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Elements for line markers")
        self.buttons: dict[int, QToolButton] = {}
        grid = QGridLayout()
        grid.setSpacing(2)
        bold = QFont()
        bold.setBold(True)
        for z in range(1, 104):
            r, c = table_position(z)
            b = QToolButton()
            b.setText(symbol(z))
            b.setCheckable(True)
            b.setFixedSize(34, 28)
            b.setChecked(z in selected)
            ok = xlines.has_lines(z)
            b.setEnabled(ok)
            tip = f"Z = {z}"
            if ok:
                ls = xlines.excited_lines(z, beam_kev) if beam_kev else list(xlines.element_lines(z))
                tip += "\n" + "\n".join(f"{ln.label} {ln.energy_kev:.3f} keV" for ln in ls[:8])
            else:
                tip += "\nno EDS line in the line database"
            if z in highlighted:
                b.setFont(bold)
                tip += "\n(identified by EDAX)"
            b.setToolTip(tip)
            grid.addWidget(b, r + (1 if r >= 8 else 0), c)
            self.buttons[z] = b
        grid.addWidget(QLabel(""), 8, 0)  # gap above the f-block rows
        lay = QVBoxLayout(self)
        lay.addLayout(grid)
        lay.addWidget(QLabel(f"Bold = identified by EDAX. Line energies: {xlines.SOURCE}"))
        row = QHBoxLayout()
        for text, fn in (("None", lambda: self._set(set())), ("EDAX set", lambda: self._set(set(highlighted)))):
            pb = QPushButton(text)
            pb.clicked.connect(fn)
            row.addWidget(pb)
        row.addStretch()
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        row.addWidget(bb)
        lay.addLayout(row)

    def _set(self, zs: set[int]):
        for z, b in self.buttons.items():
            if b.isEnabled():
                b.setChecked(z in zs)

    def selected(self) -> list[int]:
        return sorted(z for z, b in self.buttons.items() if b.isChecked())
