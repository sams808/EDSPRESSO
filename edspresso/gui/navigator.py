"""Project navigator (left dock): every open file, its specimens, fields (with image thumbnails) and analyses.

Click = open in the preview tab (replaced by the next click); double-click = open in a kept tab; Ctrl/Shift-click
several analyses = their spectra overlaid. A filter box narrows the list by name or kind.
"""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QPointF, QRect, QRectF, QSize, QTimer, Qt, Signal
from PySide6.QtGui import (QAction, QColor, QFont, QFontMetrics, QIcon, QImage, QKeySequence, QPainter, QPalette,
                           QPen, QPixmap)
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QLineEdit, QStyle, QStyledItemDelegate,
                               QStyleOptionViewItem, QTreeWidget, QTreeWidgetItem, QVBoxLayout, QWidget)

from ..io.model import Analysis, Field, Project, Specimen
from . import theme

ROLE_NODE = Qt.ItemDataRole.UserRole  # h5 path
ROLE_FILE = Qt.ItemDataRole.UserRole + 1  # project path (str)
THUMB = 44


def _stored_note(node) -> str:
    """Tooltip lines for a renamed item: its original name (the file keeps it), and the name in the file when the
    one shown is kept in the app only."""
    return ((f"\noriginal name: {node.original_name}" if node.original_name is not None else "")
            + (f"\nname in the file: {node.stored_name}" if node.name != node.stored_name else ""))


def _field_tip(fld: Field) -> str:
    return (f"Field {fld.name}: {len(fld.analyses)} analyses"
            + (f"\n{fld.timestamp:%Y-%m-%d %H:%M} (instrument clock)" if fld.timestamp else "") + _stored_note(fld))


def _analysis_tip(a: Analysis) -> str:
    sp = a.spectrum
    tip = f"{a.label} ({a.kind})"
    if sp is not None:
        tip += f"\n{sp.hv_kv:g} kV, live time {sp.live_time_s:.4g} s" + (
            " (nominal)" if a.is_map else "") + (f"\nEDAX elements: {' '.join(sp.elements)}" if sp.elements else "")
    return tip + _stored_note(a)


def thumbnail(values: np.ndarray, size: int = THUMB) -> QPixmap:
    """A small grey picture of an image (display levels at the 1-99 percentiles; display only)."""
    a = np.asarray(values, dtype=np.float64)
    if a.ndim == 3:
        a = a.mean(axis=2)
    step = max(1, int(max(a.shape) // (size * 2)))
    a = a[::step, ::step]
    fin = a[np.isfinite(a)]
    lo, hi = (np.percentile(fin, [1, 99]) if fin.size else (0.0, 1.0))
    if hi <= lo:
        hi = lo + 1
    g = np.ascontiguousarray((np.clip((a - lo) / (hi - lo), 0, 1) * 255).astype(np.uint8))
    img = QImage(g.data, g.shape[1], g.shape[0], g.strides[0], QImage.Format.Format_Grayscale8).copy()
    return QPixmap.fromImage(img).scaled(size, size, Qt.AspectRatioMode.KeepAspectRatio,
                                         Qt.TransformationMode.SmoothTransformation)


def kind_icon(kind: str, size: int = 16) -> QIcon:
    """A tiny drawn symbol per analysis kind (area, spot, line, map); built per call, never cached."""
    t = theme.tokens()
    pm = QPixmap(size, size)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    pen = QPen(QColor(t.action if kind in ("Map", "Line scan") else t.muted))
    pen.setWidthF(1.6)
    p.setPen(pen)
    m = 3.0
    r = QRectF(m, m, size - 2 * m, size - 2 * m)
    if kind == "Map":
        for i in range(3):
            for j in range(3):
                p.fillRect(QRectF(m + i * (r.width() / 3) + 0.5, m + j * (r.height() / 3) + 0.5, r.width() / 3 - 1,
                                  r.height() / 3 - 1), QColor(t.action if (i + j) % 2 == 0 else t.line))
    elif kind == "Line scan":
        p.drawLine(QPointF(m, size - m), QPointF(size - m, m))
    elif kind == "Spot":
        p.drawLine(QPointF(size / 2, m), QPointF(size / 2, size - m))
        p.drawLine(QPointF(m, size / 2), QPointF(size - m, size / 2))
    elif kind == "Full Area":
        p.fillRect(r, QColor(t.line))
        p.drawRect(r)
    else:
        p.drawRect(r)
    p.end()
    return QIcon(pm)


class _TwoLineDelegate(QStyledItemDelegate):
    """Name on the first line, the details (column 1, hidden) below it in the muted colour: both stay readable in a
    narrow panel, next to the thumbnails."""

    def _details(self, index) -> str:
        return index.sibling(index.row(), 1).data() or ""

    def paint(self, painter, option, index):
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        name, details = opt.text, self._details(index)
        opt.text = ""
        style = opt.widget.style() if opt.widget is not None else QApplication.style()
        style.drawControl(QStyle.ControlElement.CE_ItemViewItem, opt, painter, opt.widget)
        r = style.subElementRect(QStyle.SubElement.SE_ItemViewItemText, opt, opt.widget).adjusted(2, 0, -2, 0)
        selected = bool(opt.state & QStyle.StateFlag.State_Selected)
        ink = opt.palette.color(QPalette.ColorRole.HighlightedText if selected else QPalette.ColorRole.Text)
        fm = QFontMetrics(opt.font)
        painter.save()
        painter.setFont(opt.font)
        painter.setPen(ink)
        h = fm.height()
        top = r.top() + (r.height() - (2 * h if details else h)) // 2
        painter.drawText(QRect(r.left(), top, r.width(), h), Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                         fm.elidedText(name, Qt.TextElideMode.ElideMiddle, r.width()))
        if details:
            small = QFont(opt.font)
            small.setBold(False)
            painter.setFont(small)
            painter.setPen(ink if selected else QColor(theme.tokens().muted))
            fs = QFontMetrics(small)
            painter.drawText(QRect(r.left(), top + h, r.width(), h),
                             Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                             fs.elidedText(details, Qt.TextElideMode.ElideRight, r.width()))
        painter.restore()

    def sizeHint(self, option, index):
        sz = super().sizeHint(option, index)
        fm = QFontMetrics(option.font)
        lines = 2 if self._details(index) else 1
        return QSize(sz.width(), max(sz.height(), lines * fm.height() + 6))


class Navigator(QWidget):
    open_requested = Signal(object, object, bool)  # project, node or list of analyses, pin
    current_changed = Signal(object, object)  # project, node (Details dock)
    context_requested = Signal(object, object)  # QTreeWidgetItem, global pos
    rename_requested = Signal(object)  # QTreeWidgetItem (F2)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.projects: list[Project] = []
        lay = QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        lay.setSpacing(4)
        self.filter = QLineEdit()
        self.filter.setPlaceholderText("Filter: name or kind (map, line, spot…)")
        self.filter.setClearButtonEnabled(True)
        self.filter.setToolTip("Show only the items whose name or kind contains this text")
        self.filter.textChanged.connect(self._apply_filter)
        lay.addWidget(self.filter)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Name", "Details"])
        self.tree.setHeaderHidden(True)
        self.tree.setColumnHidden(1, True)  # drawn under the name by the delegate
        self.tree.setItemDelegateForColumn(0, _TwoLineDelegate(self.tree))
        self.tree.setIndentation(14)
        self.tree.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tree.setIconSize(QSize(THUMB, THUMB))
        self.tree.setUniformRowHeights(False)
        self.tree.setToolTip("Click to open; double-click to keep the tab; Ctrl/Shift-click analyses to overlay "
                             "their spectra; F2 to rename; right-click for more")
        self.rename_action = QAction("Rename…", self.tree)
        self.rename_action.setShortcut(QKeySequence(Qt.Key.Key_F2))
        self.rename_action.setShortcutContext(Qt.ShortcutContext.WidgetShortcut)
        self.rename_action.triggered.connect(lambda *_: self.rename_requested.emit(self.tree.currentItem()))
        self.tree.addAction(self.rename_action)
        self.tree.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(
            lambda pos: self.context_requested.emit(self.tree.itemAt(pos), self.tree.viewport().mapToGlobal(pos)))
        self.tree.itemSelectionChanged.connect(self._selection_changed)
        self.tree.itemDoubleClicked.connect(self._double)
        lay.addWidget(self.tree, 1)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(120)
        self._timer.timeout.connect(self._open_selection)
        self._suppress = False

    # ------------------------------------------------------------------ files
    def add_project(self, p: Project) -> QTreeWidgetItem:
        self.projects.append(p)
        n_an = sum(1 for _ in p.iter_analyses())
        root = QTreeWidgetItem([p.path.name, f"{n_an} analyses"])
        root.setToolTip(0, f"{p.path}\nopened read-only")
        root.setData(0, ROLE_NODE, p.h5path)
        root.setData(0, ROLE_FILE, str(p.path))
        f = root.font(0)
        f.setBold(True)
        root.setFont(0, f)
        self.tree.addTopLevelItem(root)
        single = len(p.specimens) == 1
        for s in p.specimens:
            parent = root
            if not single:
                si = QTreeWidgetItem([s.name, f"{len(s.fields)} fields"])
                si.setData(0, ROLE_NODE, s.h5path)
                si.setData(0, ROLE_FILE, str(p.path))
                si.setToolTip(0, _stored_note(s).strip())
                root.addChild(si)
                parent = si
            for fld in s.fields:
                ipr = fld.ipr or {}
                det = (fld.image_params or {}).get("DetectorLabel", b"")
                det = det.decode("latin-1") if isinstance(det, bytes) else str(det)
                kv = f"{ipr['KVolt'] / 10:g} kV" if "KVolt" in ipr else ""
                fi = QTreeWidgetItem([fld.name, " · ".join(x for x in (det, kv) if x)])
                fi.setData(0, ROLE_NODE, fld.h5path)
                fi.setData(0, ROLE_FILE, str(p.path))
                fi.setToolTip(0, _field_tip(fld))
                try:
                    if fld.image_shape is not None:
                        fi.setIcon(0, QIcon(thumbnail(fld.image.data)))
                except Exception:  # noqa: BLE001  a thumbnail is never worth an error
                    pass
                parent.addChild(fi)
                for a in fld.analyses:
                    self._add_analysis(fi, a, p)
        self.tree.expandItem(root)
        for i in range(root.childCount()):
            self.tree.expandItem(root.child(i))
        self._apply_filter()
        return root

    def _add_analysis(self, parent: QTreeWidgetItem, a: Analysis, p: Project):
        sp = a.spectrum
        kind = a.kind
        if a.is_map and a.map_data is not None:
            m = a.map_data
            info = f"map {m.n_points}×{m.n_lines}"
        elif a.is_line and a.line_data is not None:
            info = f"line {a.line_data.n_points} pts"
        else:
            info = kind.lower()
        if sp is not None:
            info += f" · {sp.live_time_s:.3g} s"
        it = QTreeWidgetItem([a.name, info])
        it.setData(0, ROLE_NODE, a.h5path)
        it.setData(0, ROLE_FILE, str(p.path))
        it.setToolTip(0, _analysis_tip(a))
        if a.is_map and a.map_data is not None:
            m = a.map_data
            src = m.electron_image if m.electron_image is not None else m.total_counts
            try:
                it.setIcon(0, QIcon(thumbnail(src, 30)) if src is not None else kind_icon(kind))
            except Exception:  # noqa: BLE001
                it.setIcon(0, kind_icon(kind))
        else:
            it.setIcon(0, kind_icon(kind))
        parent.addChild(it)

    def remove_project(self, p: Project):
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            if it.data(0, ROLE_FILE) == str(p.path):
                self.tree.takeTopLevelItem(i)
                break
        self.projects = [x for x in self.projects if x is not p]

    def refresh_names(self, p: Project):
        """Names and tooltips of a file's items again from its tree (after a rename)."""
        for it in self.items():
            if it.data(0, ROLE_FILE) != str(p.path):
                continue
            node = p.find(it.data(0, ROLE_NODE))
            if isinstance(node, (Specimen, Field, Analysis)):
                it.setText(0, node.name)
                it.setToolTip(0, _field_tip(node) if isinstance(node, Field) else
                              _analysis_tip(node) if isinstance(node, Analysis) else _stored_note(node).strip())
        self._apply_filter()

    def restyle(self):
        """Icons follow the scheme (kind symbols are drawn in theme colours)."""
        stack = [self.tree.topLevelItem(i) for i in range(self.tree.topLevelItemCount())]
        while stack:
            it = stack.pop()
            p, node = self.node_of(it)
            if isinstance(node, Analysis) and not node.is_map:
                it.setIcon(0, kind_icon(node.kind))
            stack += [it.child(i) for i in range(it.childCount())]

    # ------------------------------------------------------------------ lookup
    def project_of(self, it: QTreeWidgetItem) -> Project | None:
        path = it.data(0, ROLE_FILE) if it is not None else None
        return next((p for p in self.projects if str(p.path) == path), None)

    def node_of(self, it: QTreeWidgetItem):
        p = self.project_of(it)
        return p, (p.find(it.data(0, ROLE_NODE)) if p is not None else None)

    def item_of(self, project: Project, node) -> QTreeWidgetItem | None:
        stack = [self.tree.topLevelItem(i) for i in range(self.tree.topLevelItemCount())]
        while stack:
            it = stack.pop()
            if it.data(0, ROLE_FILE) == str(project.path) and it.data(0, ROLE_NODE) == node.h5path:
                return it
            stack += [it.child(i) for i in range(it.childCount())]
        return None

    def items(self):
        stack = [self.tree.topLevelItem(i) for i in range(self.tree.topLevelItemCount())]
        while stack:
            it = stack.pop(0)
            yield it
            stack[0:0] = [it.child(i) for i in range(it.childCount())]

    def select(self, project: Project, node, open_now: bool = True):
        it = self.item_of(project, node)
        if it is None:
            return
        quiet = not open_now  # only show where the item is: no open, no Details change
        if quiet:
            self.tree.blockSignals(True)
        try:
            self.tree.clearSelection()
            self.tree.setCurrentItem(it)
            it.setSelected(True)
            self.tree.scrollToItem(it)
        finally:
            if quiet:
                self.tree.blockSignals(False)
                self.tree.viewport().update()
        if open_now:
            self._timer.stop()
            self._open_selection()

    def step(self, direction: int) -> bool:
        """Go to the next (+1) or previous (-1) analysis of the tree, as it is shown (filter applied, every file),
        and open it like a click does. False at the end of the list or when there is none."""
        ans = [it for it in self.items() if not it.isHidden() and isinstance(self.node_of(it)[1], Analysis)]
        if not ans:
            return False
        cur = self.tree.currentItem()
        if cur in ans:
            i = ans.index(cur) + (1 if direction > 0 else -1)
        else:  # from a field or a specimen: its first analysis below, or the last one above
            order = list(self.items())
            at = order.index(cur) if cur in order else -1
            later = [k for k, it in enumerate(ans) if order.index(it) > at]
            i = (later[0] if later else len(ans)) if direction > 0 else ((later[0] if later else len(ans)) - 1)
        if not 0 <= i < len(ans):
            return False
        self.tree.clearSelection()
        self.tree.setCurrentItem(ans[i])
        ans[i].setSelected(True)
        self.tree.scrollToItem(ans[i])
        self._timer.stop()
        self._open_selection()
        return True

    def selected_analyses(self) -> tuple[Project | None, list[Analysis]]:
        """Analyses with a spectrum under the selection (one file: the current item's)."""
        cur = self.tree.currentItem()
        p = self.project_of(cur)
        out = []
        for it in self.tree.selectedItems():
            if self.project_of(it) is not p:
                continue
            _, node = self.node_of(it)
            if isinstance(node, Analysis) and node.spectrum is not None and node not in out:
                out.append(node)
        return p, out

    # ------------------------------------------------------------------ selection -> open
    def _selection_changed(self):
        cur = self.tree.currentItem()
        if cur is not None:
            p, node = self.node_of(cur)
            self.current_changed.emit(p, node)
        if not self._suppress:
            self._timer.start()

    def _open_selection(self):
        cur = self.tree.currentItem()
        if cur is None or not cur.isSelected():
            return
        p, node = self.node_of(cur)
        if p is None or node is None:
            return
        _, ans = self.selected_analyses()
        if len(ans) > 1:
            self.open_requested.emit(p, ans, False)
        elif isinstance(node, (Field, Analysis)):
            self.open_requested.emit(p, node, False)

    def _double(self, it: QTreeWidgetItem, col: int):
        p, node = self.node_of(it)
        if isinstance(node, (Field, Analysis)):
            self._timer.stop()
            self.open_requested.emit(p, node, True)

    # ------------------------------------------------------------------ filter
    def _apply_filter(self, *_):
        text = self.filter.text().strip().lower()

        def visit(it: QTreeWidgetItem) -> bool:
            shown_child = False
            for i in range(it.childCount()):
                shown_child |= visit(it.child(i))
            hay = f"{it.text(0)} {it.text(1)}".lower()
            match = (not text) or text in hay
            show = match or shown_child or it.parent() is None
            it.setHidden(not show)
            return match or shown_child

        for i in range(self.tree.topLevelItemCount()):
            visit(self.tree.topLevelItem(i))
