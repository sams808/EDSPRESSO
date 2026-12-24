"""GUI house-style checks (sami-desktop-gui skill): contrast, colours only in theme.py, no clipped or hidden controls,
wheel-safe fields, remembered settings, right-click menus, tooltips, non-modal read-only windows, readable log."""

import os
import re
from pathlib import Path

import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QCoreApplication, QEvent, QPoint, QPointF, Qt  # noqa: E402
from PySide6.QtGui import QFontDatabase, QWheelEvent  # noqa: E402
from PySide6.QtWidgets import (QAbstractButton, QAbstractSpinBox, QApplication, QCheckBox, QComboBox,  # noqa: E402
                               QDialog, QDoubleSpinBox, QLabel, QPushButton, QScrollArea, QToolBar, QToolButton,
                               QVBoxLayout, QWidget)

from edspresso.gui import theme  # noqa: E402

DATA = Path(__file__).parent / "data"
FIXTURE = DATA / "synthetic.edaxh5"
MAPS = DATA / "synthetic_maps.edaxh5"
GUI_DIR = Path(__file__).resolve().parents[1] / "edspresso" / "gui"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def settle(app):
    for _ in range(4):
        app.processEvents()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.fixture
def win(app):
    from edspresso.gui.main_window import MainWindow
    w = MainWindow()
    w.resize(1500, 940)
    w.show()
    w.open_file(FIXTURE)
    settle(app)
    yield w
    w.close()
    w.deleteLater()
    settle(app)


def _all_views(win, app):
    """One view of every kind: field, spectra, map, line (pinned tabs)."""
    p = win.projects[0]
    ans = [a for _, _, a in p.iter_analyses() if a.spectrum is not None]
    win.pin(win.current_view())
    views = [win.current_view(), win.open_node(p, ans, pin=True)]
    win.open_file(MAPS)
    settle(app)
    pm = win.projects[-1]
    win.pin(win.current_view())
    views.append(win.open_node(pm, next(a for _, _, a in pm.iter_analyses() if a.is_map), pin=True))
    views.append(win.open_node(pm, next(a for _, _, a in pm.iter_analyses() if a.is_line), pin=True))
    win.jobs.wait(30)
    settle(app)
    return views


@pytest.mark.parametrize("t", [theme.LIGHT, theme.DARK], ids=["light", "dark"])
def test_contrast(t):
    text_pairs = [(t.ink, t.paper), (t.ink, t.card), (t.ink, t.alt), (t.muted, t.paper), (t.muted, t.card),
                  (t.select_ink, t.select), (t.action_ink, t.action), (t.ok, t.card), (t.warn, t.card), (t.bad, t.card)]
    for fg, bg in text_pairs:
        assert theme.contrast(fg, bg) >= 4.5, (t.name, fg, bg, theme.contrast(fg, bg))
    assert theme.contrast(t.edge, t.card) >= 3.0  # UI parts


@pytest.mark.parametrize("scheme", ["light", "dark"])
def test_element_and_series_colours_read_on_their_background(scheme):
    t = theme.LIGHT if scheme == "light" else theme.DARK
    for c in theme.element_palette(scheme):  # spectrum markers and labels, on the plot background
        assert theme.contrast(c, t.card) >= 3.0, (scheme, c)
    for c in theme.element_palette(scheme):  # map tiles run from black to the element colour
        assert theme.contrast(c, theme.IMAGE_BG) >= 3.0, (scheme, c)


def test_colours_only_in_theme_module():
    pat = re.compile(r"#[0-9a-fA-F]{6}\b|GlobalColor\.(red|green|blue|yellow|darkYellow|darkRed|white|black)")
    files = [p for p in GUI_DIR.rglob("*.py") if p.name != "theme.py"]
    assert any(p.parent.name == "views" for p in files)  # the views are checked too
    bad = [f"{p.relative_to(GUI_DIR)}:{i}" for p in files
           for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1) if pat.search(line)]
    assert not bad, bad


def _clipped(root: QWidget, clip_w: int) -> tuple[int, list[str]]:
    problems, checked = [], 0
    for w in root.findChildren(QWidget):
        if not isinstance(w, (QPushButton, QComboBox, QCheckBox, QToolButton)) or not w.isVisibleTo(root):
            continue
        if isinstance(w, QToolButton) and w.objectName() == "pt_cell":  # periodic-table cells: fixed square size
            continue
        checked += 1
        name = f"{type(w).__name__} '{getattr(w, 'text', lambda: '')()}'"
        if w.width() < w.sizeHint().width() - 2:
            problems.append(f"{name} {w.width()} < {w.sizeHint().width()}")
        x = w.mapTo(root, QPoint(0, 0)).x()
        if x < 0 or x + w.width() > clip_w + 1:
            problems.append(f"{name} outside ({x}+{w.width()} > {clip_w})")
    return checked, problems


@pytest.mark.parametrize("size", [(1200, 760), (1500, 940)])
def test_no_clipped_or_hidden_controls(app, win, size):
    if not QFontDatabase.families():
        pytest.skip("no fonts in the offscreen platform: sizes would be meaningless")
    views = _all_views(win, app)
    win.resize(*size)
    settle(app)
    win._reset_layout()  # the default layout for this width
    settle(app)
    assert win.docs.width() >= 0.55 * size[0], (size, win.docs.width())  # the data keep most of the window
    problems, checked = [], 0
    for v in views:
        win.docs.setCurrentWidget(v)
        for mode in (("grid", "single", "rgb") if v.kind == "map" else ("",)):  # each map mode has its own buttons
            if mode:
                v.set_mode(mode)
            settle(app)
            ext = v.toolbar.findChild(QToolButton, "qt_toolbar_ext_button")
            if ext is not None and ext.isVisible():  # actions pushed into the » overflow menu
                problems.append(f"{v.kind} {mode} toolbar overflows at {size}")
            n, pr = _clipped(v, v.width())
            checked += n
            problems += [f"{v.kind} {mode}: {x}" for x in pr]
    win.el_dock.raise_()
    settle(app)
    scroll = win.el_dock.widget()
    n, pr = _clipped(scroll.widget(), scroll.viewport().width())
    checked += n
    problems += [f"elements: {x}" for x in pr]
    assert checked > 30, checked  # the test looked at the real panels
    assert not problems, (size, problems)


def test_export_dialog_fits_a_laptop_and_clips_nothing(app, win):
    from edspresso.gui.export_dialog import ExportDialog
    dlg = ExportDialog(win.current_view().figure_request(), win)
    dlg.resize(1100, 680)
    dlg.show()
    settle(app)
    assert dlg.minimumSizeHint().height() <= 740  # fits a 768 px high screen
    if QFontDatabase.families():
        root = dlg.findChild(QScrollArea).widget()
        n, pr = _clipped(root, dlg.findChild(QScrollArea).viewport().width())
        assert n > 8 and not pr, pr
    tips = [w for w in dlg.findChildren(QWidget) if isinstance(w, (QAbstractButton, QComboBox, QAbstractSpinBox))]
    assert all(w.toolTip() for w in tips), [getattr(w, "text", lambda: "")() for w in tips if not w.toolTip()]
    dlg.close()
    dlg.deleteLater()


def test_wheel_does_not_edit_fields(app):
    from edspresso.gui.widgets import install_no_wheel
    install_no_wheel(app)
    area = QScrollArea()
    inner = QWidget()
    lay = QVBoxLayout(inner)
    spin = QDoubleSpinBox()
    spin.setValue(5.0)
    lay.addWidget(spin)
    for _ in range(30):
        lay.addWidget(QPushButton("x"))
    area.setWidget(inner)
    area.resize(200, 150)
    area.show()
    settle(app)
    ev = QWheelEvent(QPointF(5, 5), QPointF(5, 5), QPoint(0, 0), QPoint(0, -120), Qt.MouseButton.NoButton,
                     Qt.KeyboardModifier.NoModifier, Qt.ScrollPhase.NoScrollPhase, False)
    spin.setFocus()  # even a focused field must not take the wheel
    settle(app)
    QApplication.sendEvent(spin, ev)
    assert spin.value() == 5.0
    assert area.verticalScrollBar().value() > 0  # the wheel scrolled the panel instead
    area.close()


def test_settings_scheme_recent_and_restyle(app, win):
    from edspresso.gui.widgets import settings
    views = _all_views(win, app)
    win.set_scheme("dark")
    settle(app)
    assert theme.tokens().name == "dark"
    assert settings().value("scheme") == "dark"
    win.set_scheme("light")
    settle(app)
    assert theme.tokens().name == "light"
    assert Path(win._recent()[0]) == MAPS and Path(win._recent()[1]) == FIXTURE
    assert all(v.isVisibleTo(win) or win.docs.indexOf(v) >= 0 for v in views)


def test_context_menus(app, win):
    nav = win.navigator
    items = list(nav.items())
    root = items[0]
    field_item = next(it for it in items if type(nav.node_of(it)[1]).__name__ == "Field")
    assert "Close file" in [a.text() for a in win.navigator_menu(root).actions()]
    nav.tree.setCurrentItem(field_item)
    settle(app)
    texts = [a.text() for a in win.navigator_menu(field_item).actions()]
    for t in ("Open in a new tab", "Copy HDF5 path", "Export metadata (JSON)…"):
        assert t in texts, texts
    from edspresso.gui.widgets import table_tsv
    t = win.details.table
    tsv = table_tsv(t, selected_only=False)
    assert tsv.splitlines()[0] == "Section\tQuantity\tValue\tUnit\tStatus\tSource"
    assert len(tsv.splitlines()) == t.rowCount() + 1


def test_every_toolbar_action_and_control_has_a_tooltip(app, win):
    views = _all_views(win, app)
    missing = []
    for v in views:
        for a in v.toolbar.actions():
            if a.isSeparator():
                continue
            w = v.toolbar.widgetForAction(a)
            if isinstance(w, QLabel) or (w is not None and not isinstance(w, QAbstractButton)
                                         and type(w) is QWidget):  # labels and spacers
                continue
            tip = a.toolTip() if w is None or not isinstance(w, QToolButton) or not w.toolTip() else w.toolTip()
            if not tip or tip == a.text().replace("&", ""):
                missing.append(f"{v.kind}: {a.text()}")
        for w in v.findChildren(QWidget):
            if isinstance(w, (QPushButton, QComboBox, QCheckBox, QAbstractSpinBox)) and w.isVisibleTo(v) \
                    and not w.toolTip():
                missing.append(f"{v.kind}: {type(w).__name__} {getattr(w, 'text', lambda: '')()}")
    for tb in win.findChildren(QToolBar):
        if tb.parent() is win:
            missing += [f"main: {a.text()}" for a in tb.actions() if not a.isSeparator() and not a.toolTip()]
    assert not missing, missing


def test_menus_are_scannable(app, win):
    from edspresso.gui.main_window import menu_actions
    for top in win.menuBar().actions():
        m = top.menu()
        rows = [a for a in m.actions() if not a.isSeparator()]
        assert len(rows) <= 14, (top.text(), [a.text() for a in rows])
    assert all(a.toolTip() for a in menu_actions(win.menuBar()) if a.text())


def test_methods_and_help_windows_are_not_modal(app, win):
    win._show_methods()
    win._show_quick_start()
    settle(app)
    dlgs = [w for w in QApplication.topLevelWidgets() if isinstance(w, QDialog) and w.isVisible()]
    assert len(dlgs) >= 2 and not any(d.isModal() for d in dlgs)
    for d in dlgs:
        d.close()


def test_help_windows_open_again_after_one_was_closed(app, win):
    # as a user does: Help > User manual, close it, then Quick start, the manual again, the methods text.
    # A closed window is deleted (WA_DeleteOnClose); the list that kept it must not be asked about it afterwards.
    import sys
    from PySide6.QtGui import QAction
    errors = []
    hook, sys.excepthook = sys.excepthook, lambda *exc: errors.append(f"{exc[0].__name__}: {exc[1]}")
    try:
        acts = {a.text().replace("&", ""): a for a in win.findChildren(QAction)}
        for name, title in (("User manual", "user manual"), ("Quick start", "Quick start"),
                            ("User manual", "user manual"), ("Quick start", "Quick start")):
            acts[name].trigger()
            settle(app)
            shown = [w for w in QApplication.topLevelWidgets() if isinstance(w, QDialog) and w.isVisible()]
            assert [d for d in shown if title in d.windowTitle()], (name, errors)
            for d in shown:
                d.close()
            settle(app)  # the closed window is deleted here
        win._show_methods()
        settle(app)
        shown = [w for w in QApplication.topLevelWidgets() if isinstance(w, QDialog) and w.isVisible()]
        assert any("Methods text" in d.windowTitle() for d in shown), errors
        for d in shown:
            d.close()
        settle(app)
    finally:
        sys.excepthook = hook
    assert not errors, errors


def test_log_lines_are_sentences(app, win):
    text = win.details.log_view.toPlainText()
    assert "opened" in text or "read" in text
    assert " INFO " not in text and "edspresso." not in text


def test_empty_window_explains_the_next_step(app):
    from edspresso.gui.main_window import EMPTY_HINT, MainWindow
    w = MainWindow()
    w.show()
    settle(app)
    assert w.stack.currentWidget() is w.start
    texts = " ".join(lab.text() for lab in w.start.findChildren(QLabel))
    assert "Open" in texts and ("drop" in texts or EMPTY_HINT.split(":")[0] in texts)
    w.close()
    w.deleteLater()
    settle(app)
