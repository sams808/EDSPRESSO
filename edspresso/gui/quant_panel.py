"""Quant tab: EDAX results as wt%, at% and oxide wt%, with sum checks, for the selected analyses."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (QHBoxLayout, QHeaderView, QLabel, QPushButton, QTableWidget, QTableWidgetItem,
                               QVBoxLayout, QWidget)

from ..core.quant import QuantTable

COLS = ["Analysis", "Element", "Shell", "wt%", "± wt% (1σ)", "at%", "Oxide", "Oxide wt%", "Net cps", "Net rel. err"]


class QuantPanel(QWidget):
    export_requested = Signal()
    valences_requested = Signal()

    def __init__(self):
        super().__init__()
        lay = QVBoxLayout(self)
        self.table = QTableWidget(0, len(COLS))
        self.table.setHorizontalHeaderLabels(COLS)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        lay.addWidget(self.table)
        self.summary = QLabel("")
        self.summary.setWordWrap(True)
        self.summary.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.summary)
        row = QHBoxLayout()
        b_val = QPushButton("Oxide valences…")
        b_val.clicked.connect(self.valences_requested)
        b_exp = QPushButton("Export XLSX + CSV…")
        b_exp.clicked.connect(self.export_requested)
        row.addWidget(b_val)
        row.addStretch()
        row.addWidget(b_exp)
        lay.addLayout(row)

    def show_tables(self, tables: list[QuantTable]):
        rows = [(t, r) for t in tables for r in t.rows]
        self.table.setRowCount(len(rows))
        for i, (t, r) in enumerate(rows):
            vals = [t.label, r.symbol, r.shell, f"{100 * r.wt_frac:.2f}", f"{100 * r.wt_frac * r.wt_rel_unc:.2f}",
                    f"{100 * r.at_frac:.2f}", r.oxide or "—",
                    "" if r.oxide_wt_frac is None else f"{100 * r.oxide_wt_frac:.2f}",
                    f"{r.net_cps:.1f}", f"{r.net_rel_err:.4f}"]
            for c, v in enumerate(vals):
                self.table.setItem(i, c, QTableWidgetItem(v))
        lines = []
        for t in tables:
            s = (f"<b>{t.label}</b>: Σwt {100 * t.wt_sum:.2f} %, Σat {100 * t.at_sum:.2f} %")
            if t.oxide_sum_unnorm is not None:
                s += (f", oxide total before normalization {100 * t.oxide_sum_unnorm:.2f} %, "
                      f"O stoichiometric {100 * t.o_stoich_wt_frac:.2f} vs measured "
                      f"{'—' if t.o_measured_wt_frac is None else f'{100 * t.o_measured_wt_frac:.2f}'} wt%")
            if t.excluded:
                s += f"; not converted: {' '.join(t.excluded)}"
            for f in t.flags:
                s += f"<br><span style='color:#b06000'>{f.level}: {f.message}</span>"
            lines.append(s)
        if tables:
            lines.append("<i>Uncertainty: EDAX relative wt uncertainty, not propagated to at% / oxide wt%. "
                         "Atomic weights: xraylib. Oxide formulas: valence table (an assumption, editable).</i>")
        self.summary.setText("<br>".join(lines) if tables else "Select one or more analyses.")
