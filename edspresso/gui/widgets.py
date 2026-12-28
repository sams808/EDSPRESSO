"""Small GUI helpers shared by the panels: wheel-safe fields, settings file, copy menus, wrapping labels."""

from __future__ import annotations

from PySide6.QtCore import QEvent, QObject, QSettings
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (QAbstractScrollArea, QAbstractSlider, QAbstractSpinBox, QApplication, QComboBox, QLabel,
                               QListWidget, QMenu, QScrollBar, QSizePolicy, QTableWidget, QTreeWidget, QWidget)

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
