"""Editor for the oxide valence table. Saves to the user's config folder (the package default is untouched)."""

from __future__ import annotations

import json

from PySide6.QtWidgets import (QDialog, QDialogButtonBox, QHeaderView, QLabel, QTableWidget, QTableWidgetItem,
                               QVBoxLayout)

from ..config import user_dir
from ..core.quant import load_valences
from ..io.elements import atomic_number


class ValenceDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Oxide valences (assumption used for oxide wt%)")
        vals, files = load_valences()
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("Valence v gives MO(v/2) if v is even, M2Ov if odd. Empty = not converted to an oxide.\n"
                             f"Loaded from: {'; '.join(files)}\nSaved to: {user_dir() / 'oxide_valences.json'}"))
        self.table = QTableWidget(len(vals), 2)
        self.table.setHorizontalHeaderLabels(["Element", "Valence"])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        for i, (el, v) in enumerate(sorted(vals.items(), key=lambda kv: atomic_number(kv[0]))):
            it = QTableWidgetItem(el)
            it.setFlags(it.flags() & ~it.flags().ItemIsEditable)
            self.table.setItem(i, 0, it)
            self.table.setItem(i, 1, QTableWidgetItem("" if v is None else str(v)))
        lay.addWidget(self.table)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Save | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self._save)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.resize(360, 600)

    def values(self) -> dict[str, int | None]:
        out = {}
        for i in range(self.table.rowCount()):
            el = self.table.item(i, 0).text()
            t = self.table.item(i, 1).text().strip()
            if t and (not t.isdigit() or int(t) <= 0):
                raise ValueError(f"{el}: valence must be a positive integer or empty, got {t!r}")
            out[el] = int(t) if t else None
        return out

    def _save(self):
        vals = self.values()
        d = user_dir()
        d.mkdir(parents=True, exist_ok=True)
        data = {"_source": "user-edited valence table (assumption), saved by the valence editor", **vals}
        (d / "oxide_valences.json").write_text(json.dumps(data, indent=1), encoding="utf-8")
        self.accept()
