"""Details dock (bottom): Metadata, Quant, Checks, Raw and Log of the selected item or of the active view."""

from __future__ import annotations

import logging

import numpy as np
from PySide6.QtCore import QObject, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QFrame, QHeaderView, QListWidget, QListWidgetItem, QPlainTextEdit, QScrollArea,
                               QTableWidget, QTableWidgetItem, QTabWidget, QTreeWidget, QTreeWidgetItem)

from ..core.checks import check_analysis, check_field
from ..core.metadata import jsonable, node_entries, raw_metadata
from ..core.quant import quant_table
from ..io.model import Analysis, Field, Project, Specimen
from . import theme
from .quant_panel import QuantPanel
from .widgets import enable_copy_menu


def fmt(v) -> str:
    v = jsonable(v)
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.6g}"
    if isinstance(v, list):
        s = ", ".join(fmt(x) for x in v[:16])
        return f"[{s}{', …' if len(v) > 16 else ''}] ({len(v)})" if len(v) > 4 else f"[{s}]"
    return str(v)


class _LogBridge(QObject):
    message = Signal(str)


class _LogFormatter(logging.Formatter):
    def format(self, record):
        level = "" if record.levelno == logging.INFO else f"{record.levelname.lower()}: "
        return f"{self.formatTime(record, '%H:%M:%S')}  {level}{record.getMessage()}"


class QtLogHandler(logging.Handler):
    """Log lines as sentences into the Log tab (emitted from any thread; the bridge lives on the GUI thread)."""

    def __init__(self):
        super().__init__(level=logging.INFO)
        self.bridge = _LogBridge()
        self.setFormatter(_LogFormatter())

    def emit(self, record):
        try:
            self.bridge.message.emit(self.format(record))
        except RuntimeError:  # the window (and its bridge) is gone: drop the line, never raise from logging
            logging.getLogger("edspresso").removeHandler(self)


class DetailsPanel(QTabWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.jobs = None  # the window's job runner (set by the main window): slow checks run there
        self.project: Project | None = None
        self.nodes: list = []
        self.table = QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels(["Section", "Quantity", "Value", "Unit", "Status", "Source"])
        self.table.horizontalHeaderItem(4).setToolTip("V = verified in docs/FORMAT.md, H = hypothesis, raw = shown as "
                                                      "stored")
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        enable_copy_menu(self.table)
        self.quant = QuantPanel()
        self.flags = QListWidget()
        self.flags.setWordWrap(True)
        self.flags.setToolTip("Checks: ✗ physically impossible, ! worth a look, · note")
        enable_copy_menu(self.flags)
        self.raw_tree = QTreeWidget()
        self.raw_tree.setHeaderLabels(["Key", "Value", "Type"])
        self.raw_tree.setToolTip("Every stored attribute and record of the item, as read from the file")
        enable_copy_menu(self.raw_tree)
        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setFont(theme.mono_font())
        self.log_view.setMaximumBlockCount(20000)
        self.log_view.setToolTip("Every file read and written, every computation (sentences, newest last)")
        self.addTab(self.table, "Metadata")
        quant_scroll = QScrollArea()  # the dock may be short: the quant page scrolls instead of setting its height
        quant_scroll.setWidgetResizable(True)
        quant_scroll.setFrameShape(QFrame.Shape.NoFrame)
        quant_scroll.setWidget(self.quant)
        self.addTab(quant_scroll, "Quant")
        self.addTab(self.flags, "Checks")
        self.addTab(self.raw_tree, "Raw")
        self.addTab(self.log_view, "Log")
        self.show_nodes(None, [])

    def show_nodes(self, project: Project | None, nodes: list):
        self.project = project
        self.nodes = [n for n in nodes if n is not None]
        node = self.nodes[0] if self.nodes else None
        self._metadata(node)
        self._raw(node)
        self._flags(project, node)
        ans = [n for n in self.nodes if isinstance(n, Analysis)]
        if not ans and isinstance(node, Field):
            ans = list(node.analyses)
        tabs = [quant_table(a.quant, a.label) for a in ans if a.quant is not None]
        self.quant.show_tables(tabs)
        self.setTabText(1, f"Quant ({len(tabs)})" if tabs else "Quant")

    def quant_tables(self):
        ans = [n for n in self.nodes if isinstance(n, Analysis)]
        if not ans and self.nodes and isinstance(self.nodes[0], Field):
            ans = list(self.nodes[0].analyses)
        return [quant_table(a.quant, a.label) for a in ans if a.quant is not None]

    def _metadata(self, node):
        entries = node_entries(node) if node is not None else []
        self.table.setRowCount(len(entries))
        for r, e in enumerate(entries):
            full = fmt(e.value)
            shown = full if len(full) <= 48 else full[:46] + "…"
            for c, text in enumerate([e.section, e.quantity, shown, e.unit, e.status, e.source]):
                it = QTableWidgetItem(text)
                tip = "\n".join(x for x in (full if c == 2 and shown != full else "", e.note) if x)
                if tip:
                    it.setToolTip(tip)
                self.table.setItem(r, c, it)

    def _raw(self, node):
        self.raw_tree.clear()
        if node is None:
            return

        def add(parent, key, value):
            if isinstance(value, dict):
                it = QTreeWidgetItem([str(key), "", f"{len(value)} entries"])
                for k, v in value.items():
                    add(it, k, v)
            else:
                typ = f"{value.dtype} {value.shape}" if isinstance(value, np.ndarray) else type(value).__name__
                it = QTreeWidgetItem([str(key), fmt(value) if not isinstance(value, bytes) else repr(value), typ])
                it.setToolTip(1, repr(jsonable(value))[:4000])
            parent.addChild(it) if isinstance(parent, QTreeWidgetItem) else parent.addTopLevelItem(it)

        for k, v in raw_metadata(node).items():
            add(self.raw_tree, k, v)
        self.raw_tree.expandToDepth(0)
        self.raw_tree.resizeColumnToContents(0)

    def _flags(self, project, node):
        flags, ans = [], []
        if isinstance(node, Field):
            flags = check_field(node) + [fl for a in node.analyses for fl in check_analysis(a)]
            ans = list(node.analyses)
        elif isinstance(node, Analysis):
            flags = check_analysis(node)
            ans = [node]
        elif isinstance(node, (Project, Specimen)) and project is not None:
            for _, f in project.iter_fields():
                if isinstance(node, Project) or f in node.fields:
                    flags += check_field(f) + [fl for a in f.analyses for fl in check_analysis(a)]
                    ans += list(f.analyses)
        self._show_flags(node, flags)
        # is EDAX's element list complete and real? one peak fit per quantified analysis (cached): in the background
        ans = [a for a in ans if a.quant is not None and a.spectrum is not None]
        if ans:
            from ..core.composition import edax_list_flags
            if self.jobs is None:
                self._show_flags(node, flags + [fl for a in ans for fl in edax_list_flags(a)])
                return
            self._checking = node

            def work(progress, cancelled):
                out = []
                for i, a in enumerate(ans):
                    if cancelled():
                        break
                    out += edax_list_flags(a)
                    progress((i + 1) / len(ans))
                return out

            def done(extra, node=node, flags=flags):
                if getattr(self, "_checking", None) is node:
                    self._show_flags(node, flags + extra)

            self.jobs.submit("details-checks", "Checking the EDAX element lists", work, done)

    def _show_flags(self, node, flags):
        self.flags.clear()
        word = {"error": "impossible", "warning": "check", "info": "note"}
        order = {"error": 0, "warning": 1}
        for fl in sorted(flags, key=lambda fl: order.get(fl.level, 2)):
            it = QListWidgetItem(f"{theme.TONE_GLYPH.get(fl.level, '·')} {word.get(fl.level, fl.level)}   "
                                 f"{fl.where}: {fl.message}")
            it.setForeground(QColor(theme.tone_color(fl.level)))
            it.setToolTip(f"{fl.where}: {fl.message}")
            self.flags.addItem(it)
        if node is None:
            self.flags.addItem(QListWidgetItem("Select an item in the project list"))
        elif not flags:
            self.flags.addItem(QListWidgetItem("✓ nothing to check"))
        n_bad = sum(fl.level != "info" for fl in flags)
        self.setTabText(2, f"Checks ({n_bad})" if n_bad else "Checks")

    def restyle(self):
        self.log_view.setFont(theme.mono_font())
        self.show_nodes(self.project, self.nodes)
