"""Small GUI helpers shared by the panels: wheel-safe fields, settings file, copy menus, wrapping labels."""

from __future__ import annotations

from html import escape

from PySide6.QtCore import QEvent, QObject, QSettings, Qt, Signal
from PySide6.QtGui import QAction, QTextDocumentFragment
from PySide6.QtWidgets import (QAbstractScrollArea, QAbstractSlider, QAbstractSpinBox, QApplication, QComboBox,
                               QDialog, QDialogButtonBox, QFrame, QHBoxLayout, QLabel, QListWidget, QMenu, QScrollArea,
                               QScrollBar, QSizePolicy, QTableWidget, QToolButton, QTreeWidget, QVBoxLayout, QWidget)

from ..config import user_dir


# ------------------------------------------------------------------ wheel
class NoWheelOnFields(QObject):
    """The mouse wheel never edits a spin box, combo box or slider, focused or not (a field keeps focus after
    typing, and scrolling the panel would then change it): the wheel scrolls the panel around them.
    Values change by typing, the arrows, or the keyboard Up/Down keys."""

    def eventFilter(self, obj, event):
        # scroll bars are sliders too, and the scroll area hands the wheel to them: never touch those
        if (event.type() == QEvent.Type.Wheel and isinstance(obj, (QAbstractSpinBox, QComboBox, QAbstractSlider))
                and not isinstance(obj, QScrollBar)):
            parent = obj.parentWidget()
            while parent is not None and not isinstance(parent, QAbstractScrollArea):
                parent = parent.parentWidget()
            if parent is not None:
                QApplication.sendEvent(parent.viewport(), event)
            event.ignore()
            return True
        return False


_no_wheel: NoWheelOnFields | None = None  # module state: no Python attributes on Qt wrappers


def install_no_wheel(app: QApplication) -> NoWheelOnFields:
    global _no_wheel
    if _no_wheel is None:
        _no_wheel = NoWheelOnFields(app)  # parented to the app: destroyed with it
        app.installEventFilter(_no_wheel)
    return _no_wheel


# --------------------------------------------------------------- settings
def settings() -> QSettings:
    """Window state, theme, recent files. An .ini file in the config folder (EDSPRESSO_CONFIG_DIR in tests):
    QSettings(org, app) would write the real registry and ignores setDefaultFormat."""
    d = user_dir()
    d.mkdir(parents=True, exist_ok=True)
    return QSettings(str(d / "gui.ini"), QSettings.Format.IniFormat)


# ------------------------------------------------------------- copy menus
def table_tsv(table: QTableWidget, selected_only: bool) -> str:
    if selected_only and table.selectedIndexes():
        idx = table.selectedIndexes()
        rows = sorted({i.row() for i in idx})
        cols = sorted({i.column() for i in idx})
    else:
        rows = range(table.rowCount())
        cols = range(table.columnCount())
    head = [table.horizontalHeaderItem(c).text() if table.horizontalHeaderItem(c) else "" for c in cols]
    out = ["\t".join(head)]
    for r in rows:
        out.append("\t".join(table.item(r, c).text() if table.item(r, c) else "" for c in cols))
    return "\n".join(out)


def table_markdown(table: QTableWidget, selected_only: bool = False) -> str:
    """The table as a Markdown table (pastes into a notebook, a README, an electronic lab book). Numbers are the
    text shown; a '|' inside a cell is escaped."""
    cols = range(table.columnCount())
    which = sorted({i.row() for i in table.selectedIndexes()}) if selected_only and table.selectedIndexes() \
        else range(table.rowCount())
    # read cell by cell: a tab or a line break inside a cell must not shift the columns or the rows
    rows = [[table.horizontalHeaderItem(c).text() if table.horizontalHeaderItem(c) else "" for c in cols]]
    rows += [[table.item(r, c).text() if table.item(r, c) else "" for c in cols] for r in which]

    def line(cells):
        return "| " + " | ".join(" ".join(c.replace("|", "\\|").split()) if c.strip() else "" for c in cells) + " |"

    return "\n".join([line(rows[0]), "|" + "|".join(" --- " for _ in rows[0]) + "|"] + [line(r) for r in rows[1:]])


def tree_tsv(tree: QTreeWidget, selected_only: bool) -> str:
    items = tree.selectedItems() if selected_only and tree.selectedItems() else []
    if not items:
        stack = [tree.topLevelItem(i) for i in range(tree.topLevelItemCount())]
        while stack:
            it = stack.pop(0)
            items.append(it)
            stack[0:0] = [it.child(i) for i in range(it.childCount())]
    cols = tree.columnCount()
    head = "\t".join(tree.headerItem().text(c) for c in range(cols))
    return "\n".join([head] + ["\t".join(it.text(c) for c in range(cols)) for it in items])


def copy_menu(widget: QWidget, menu: QMenu | None = None) -> QMenu:
    """'Copy selection' / 'Copy all' (tab-separated, pastes into Excel) for a table, tree or list."""
    menu = menu or QMenu(widget)

    def text(sel: bool) -> str:
        if isinstance(widget, QTableWidget):
            return table_tsv(widget, sel)
        if isinstance(widget, QTreeWidget):
            return tree_tsv(widget, sel)
        if isinstance(widget, QListWidget):
            items = widget.selectedItems() if sel and widget.selectedItems() else [widget.item(i) for i in range(widget.count())]
            return "\n".join(i.text() for i in items)
        return ""

    def copier(sel: bool):
        def slot(*_):
            QApplication.clipboard().setText(text(sel))
        return slot

    for label, sel in (("Copy selection", True), ("Copy all (tab-separated)", False)):
        a = QAction(label, menu)
        a.triggered.connect(copier(sel))
        menu.addAction(a)
    if isinstance(widget, QTableWidget):
        a = QAction("Copy all as a Markdown table", menu)
        a.setToolTip("For a notebook, a README or an electronic lab book")
        a.triggered.connect(lambda *_: QApplication.clipboard().setText(table_markdown(widget)))
        menu.addAction(a)
    return menu


def enable_copy_menu(widget: QWidget):
    """Right-click on a table/tree/list offers copy actions."""
    from PySide6.QtCore import Qt
    widget.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
    widget.customContextMenuRequested.connect(
        lambda pos: copy_menu(widget).exec(widget.viewport().mapToGlobal(pos)))


def open_folder_command(path, platform: str | None = None) -> list[str]:
    """The system command that shows a folder: Finder (`open`) on macOS, `xdg-open` on Linux, Explorer on Windows."""
    import sys
    platform = platform or sys.platform
    if platform == "darwin":
        return ["open", str(path)]
    if platform == "win32":
        return ["explorer", str(path)]
    return ["xdg-open", str(path)]


def open_folder(path) -> bool:
    """Show a folder in the system file browser. Qt's own route first; the platform command if Qt declines.
    True when one of them was started."""
    import subprocess
    from PySide6.QtCore import QUrl
    from PySide6.QtGui import QDesktopServices
    if QDesktopServices.openUrl(QUrl.fromLocalFile(str(path))):
        return True
    try:
        subprocess.Popen(open_folder_command(path), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return True
    except OSError:
        return False


def wrapping_label(text: str = "", name: str | None = None) -> QLabel:
    """Word-wrapped label that never forces the window wider (horizontal policy Ignored)."""
    lab = QLabel(text)
    lab.setWordWrap(True)
    lab.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
    if name:
        lab.setObjectName(name)
    return lab


# ------------------------------------------------------------------ notes
def plain_text(html: str) -> str:
    """The text of a rich-text note, without its markup."""
    return QTextDocumentFragment.fromHtml(html).toPlainText()


class NotesWindow(QDialog):
    """Read-only notes in a window that never blocks the app: the whole note of a view, the messages behind the
    warning button of the Composition tab. Rich text in `body`; a link is passed on by `link`. Its owner keeps one
    window and replaces the text of `body` (also while the window is open)."""

    link = Signal(str)

    def __init__(self, parent: QWidget | None, title: str):
        super().__init__(parent)
        self.setModal(False)
        self.setWindowTitle(title)
        lay = QVBoxLayout(self)
        self.body = wrapping_label("", "notes_text")
        self.body.setTextFormat(Qt.TextFormat.RichText)
        self.body.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
        self.body.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
        self.body.setOpenExternalLinks(False)
        self.body.linkActivated.connect(self.link)
        self.body.setContentsMargins(4, 4, 4, 4)
        area = QScrollArea()
        area.setWidgetResizable(True)
        area.setFrameShape(QFrame.Shape.NoFrame)
        area.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        area.setWidget(self.body)
        lay.addWidget(area, 1)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        copy = bb.addButton("Copy", QDialogButtonBox.ButtonRole.ActionRole)
        copy.setToolTip("Copy the text")
        copy.clicked.connect(lambda: QApplication.clipboard().setText(plain_text(self.body.text())))
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.resize(680, 360)

    def show_notes(self):
        self.show()
        self.raise_()
        self.activateWindow()


class NoteLine(QWidget):
    """The facts under a view, on one line: cut with an ellipsis when longer than the view. The whole text is in the
    tooltip and in a window that does not block the app (Details, or a click on the line).

    `setText(text, short, parts)`: `short` is the line shown when the view has a summary of its own; `parts` are the
    paragraphs of the window (default: the text). `text()` is always the whole text. `setToolTip` adds lines that are
    shown under it (tooltip and window)."""

    def __init__(self, title: str = "Notes of this view", parent: QWidget | None = None):
        super().__init__(parent)
        self._title = title
        self._full, self._short, self._tip = "", "", ""
        self._parts: list[str] = []
        self._window: NotesWindow | None = None
        lay = QHBoxLayout(self)
        lay.setContentsMargins(8, 2, 4, 4)
        lay.setSpacing(6)
        self.line = QLabel("")
        self.line.setObjectName("viewer_note")
        self.line.setTextFormat(Qt.TextFormat.PlainText)
        self.line.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        lay.addWidget(self.line, 1)
        self.more = QToolButton()
        self.more.setObjectName("note_more")
        self.more.setText("Details")
        self.more.setCursor(Qt.CursorShape.PointingHandCursor)
        self.more.setToolTip("The whole note of this view, in a window of its own")
        self.more.clicked.connect(self.show_details)
        lay.addWidget(self.more)
        self.more.hide()
        self.hide()

    def setText(self, text: str, short: str = "", parts: list[str] | None = None):
        self._full, self._short = text or "", short or ""
        self._parts = list(parts) if parts else ([self._full] if self._full else [])
        self.setVisible(bool(self._full))
        self._refresh()

    def text(self) -> str:
        return self._full

    def shown_text(self) -> str:
        """What the line shows now (cut or not)."""
        return self.line.text()

    def setToolTip(self, tip: str):
        self._tip = tip or ""
        self._refresh()

    def details_html(self) -> str:
        paragraphs = [p for p in self._parts if p] + [p for p in self._tip.splitlines() if p.strip()]
        return "".join(f"<p>{escape(p)}</p>" for p in paragraphs)

    def _refresh(self):
        shown = " ".join((self._short or self._full).split())
        m = self.layout().contentsMargins()
        room = self.width() - m.left() - m.right()
        fm = self.line.fontMetrics()
        more = bool(self._full) and (bool(self._tip) or " ".join(self._full.split()) != shown
                                     or fm.horizontalAdvance(shown) > room)
        self.more.setVisible(more)
        if more:
            room -= self.more.sizeHint().width() + self.layout().spacing()
        self.line.setText(fm.elidedText(shown, Qt.TextElideMode.ElideRight, max(room, 0)) if room > 0 else shown)
        tip = f"<qt>{self.details_html()}</qt>" if self._full else ""
        self.line.setToolTip(tip)
        QWidget.setToolTip(self, tip)
        if self._window is not None:
            self._window.body.setText(self.details_html())

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        self._refresh()

    def mouseReleaseEvent(self, ev):
        if ev.button() == Qt.MouseButton.LeftButton and self.more.isVisible():
            self.show_details()
        super().mouseReleaseEvent(ev)

    def show_details(self) -> NotesWindow:
        if self._window is None:
            self._window = NotesWindow(self.window(), self._title)
        self._window.body.setText(self.details_html())
        self._window.show_notes()
        return self._window
