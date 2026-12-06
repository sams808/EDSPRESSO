"""GUI house-style checks (sami-desktop-gui skill): contrast, colours only in theme.py, no clipped controls,
wheel-safe fields, remembered settings, right-click menus, tooltips, non-modal read-only windows."""

import os
import re
from pathlib import Path

import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QCoreApplication, QEvent, QPoint, QPointF, Qt  # noqa: E402
from PySide6.QtGui import QFontDatabase, QWheelEvent  # noqa: E402
from PySide6.QtWidgets import (QAbstractSpinBox, QApplication, QCheckBox, QComboBox, QDialog, QDoubleSpinBox,  # noqa: E402
                               QPushButton, QScrollArea, QVBoxLayout, QWidget)

from edspresso.gui import theme  # noqa: E402

FIXTURE = Path(__file__).parent / "data" / "synthetic.edaxh5"
GUI_DIR = Path(__file__).resolve().parents[1] / "edspresso" / "gui"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def settle(app):
    for _ in range(3):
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


@pytest.mark.parametrize("t", [theme.LIGHT, theme.DARK], ids=["light", "dark"])
def test_contrast(t):
    text_pairs = [(t.ink, t.paper), (t.ink, t.card), (t.ink, t.alt), (t.muted, t.paper), (t.muted, t.card),
                  (t.select_ink, t.select), (t.action_ink, t.action), (t.ok, t.card), (t.warn, t.card), (t.bad, t.card)]
    for fg, bg in text_pairs:
        assert theme.contrast(fg, bg) >= 4.5, (t.name, fg, bg, theme.contrast(fg, bg))
    assert theme.contrast(t.edge, t.card) >= 3.0  # UI parts


def test_colours_only_in_theme_module():
    pat = re.compile(r"#[0-9a-fA-F]{6}\b|GlobalColor\.(red|green|blue|yellow|darkYellow|darkRed|white|black)")
    bad = [f"{p.name}:{i}" for p in GUI_DIR.glob("*.py") if p.name != "theme.py"
           for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1) if pat.search(line)]
    assert not bad, bad


def _have_fonts():
    return bool(QFontDatabase.families())


@pytest.mark.parametrize("size", [(1200, 760), (1500, 940)])
def test_no_clipped_controls(app, win, size):
    if not _have_fonts():
        pytest.skip("no fonts in the offscreen platform: sizes would be meaningless")
    win.resize(*size)
    settle(app)
    fld = win.tree.topLevelItem(0).child(0).child(0)
    problems = []
    checked = 0
    for tab in (win.image_scroll, win.spec_scroll, win.quant_panel):
        win.tree.clearSelection()
        if tab is win.image_scroll:
            win.tree.setCurrentItem(fld)
        else:
            fld.child(0).setSelected(True)
        win.tabs.setCurrentWidget(tab)
        settle(app)
        root = tab.widget() if isinstance(tab, QScrollArea) else tab
        clip_w = (tab.viewport().width() if isinstance(tab, QScrollArea) else tab.width())
        for w in root.findChildren(QWidget):
            if not isinstance(w, (QPushButton, QComboBox, QCheckBox)) or not w.isVisibleTo(root):
                continue
            checked += 1
            if w.width() < w.sizeHint().width() - 2:
                problems.append(f"{type(w).__name__} '{getattr(w, 'text', lambda: '')()}' {w.width()} < {w.sizeHint().width()}")
            x = w.mapTo(root, QPoint(0, 0)).x()
            if x < 0 or x + w.width() > clip_w + 1:
                problems.append(f"{type(w).__name__} '{getattr(w, 'text', lambda: '')()}' outside the panel ({x}+{w.width()} > {clip_w})")
    assert checked > 30, checked  # the test looked at the real panels
    assert not problems, (size, problems)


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


def test_settings_scheme_recent_columns(app, win):
    from edspresso.gui.widgets import settings
    win.set_scheme("dark")
    assert theme.tokens().name == "dark"
    assert settings().value("scheme") == "dark"
    win.set_scheme("light")
    assert theme.tokens().name == "light"
    assert Path(win._recent()[0]) == FIXTURE
    assert win.tree.isColumnHidden(1) and win.tree.isColumnHidden(4) and not win.tree.isColumnHidden(2)
    win._toggle_tree_column(4, True)
    assert not win.tree.isColumnHidden(4) and 4 not in win._tree_hidden()
    win._toggle_tree_column(4, False)
    assert win.tree.isColumnHidden(4)


def test_context_menus(app, win):
    fld = win.tree.topLevelItem(0).child(0).child(0)
    win.tree.setCurrentItem(fld)
    settle(app)
    texts = [a.text() for a in win.tree_menu(fld).actions()]
    for t in ("Export raw TIFF…", "Copy HDF5 path", "Copy selection", "Copy all (tab-separated)"):
        assert t in texts, texts
    assert "Export figure…" in [a.text() for a in win.canvas_menu().actions()]
    from edspresso.gui.widgets import table_tsv
    tsv = table_tsv(win.table, selected_only=False)
    assert tsv.splitlines()[0] == "Section\tQuantity\tValue\tUnit\tStatus\tSource"
    assert len(tsv.splitlines()) == win.table.rowCount() + 1


def test_tooltips_on_controls(app, win):
    controls = [w for panel in (win.image_panel, win.spec_panel, win.quant_panel)
                for w in panel.findChildren(QWidget) if isinstance(w, (QPushButton, QComboBox, QCheckBox, QAbstractSpinBox))]
    with_tip = [w for w in controls if w.toolTip()]
    assert len(with_tip) >= 0.95 * len(controls), [getattr(w, "text", lambda: type(w).__name__)() for w in controls
                                                     if not w.toolTip()]


def test_methods_window_is_not_modal(app, win):
    win._show_methods()
    settle(app)
    dlgs = [w for w in QApplication.topLevelWidgets() if isinstance(w, QDialog) and w.isVisible()]
    assert dlgs and not any(d.isModal() for d in dlgs)
    for d in dlgs:
        d.close()


def test_log_lines_are_sentences(app, win):
    text = win.log_view.toPlainText()
    assert "opened" in text or "read" in text
    assert " INFO " not in text and "edspresso." not in text
