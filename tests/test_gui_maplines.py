"""GUI for spectrum maps and line scans (synthetic_maps.edaxh5): the views draw what the file holds, a box spectrum is
the sum of its pixel spectra, clicking a profile picks its point, panels follow the house style."""

import os
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QCoreApplication, QEvent, QPoint  # noqa: E402
from PySide6.QtGui import QFontDatabase  # noqa: E402
from PySide6.QtWidgets import (QAbstractSpinBox, QApplication, QCheckBox, QComboBox, QPushButton,  # noqa: E402
                               QWidget)

FIXTURE = Path(__file__).parent / "data" / "synthetic_maps.edaxh5"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def settle(app):
    for _ in range(3):
        app.processEvents()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.fixture
def win(app, monkeypatch):
    """The main window on the map fixture; any exception raised inside a Qt slot fails the test (Qt only prints it)."""
    import sys
    errors = []
    monkeypatch.setattr(sys, "excepthook", lambda *exc: errors.append(exc))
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
    assert not errors, [f"{e[0].__name__}: {e[1]}" for e in errors]


def _item(win, pred):
    root = win.tree.topLevelItem(0)
    stack = [root]
    while stack:
        it = stack.pop()
        node = win.project.find(it.data(0, 256))
        if node is not None and pred(node):
            return it, node
        stack += [it.child(i) for i in range(it.childCount())]
    raise LookupError


def _select(win, app, pred):
    it, node = _item(win, lambda n: getattr(n, "spectrum", None) is not None and pred(n))
    win.tree.clearSelection()
    win.tree.setCurrentItem(it)
    settle(app)
    return it, node


def test_map_view_layers_and_tabs(app, win):
    _, an = _select(win, app, lambda n: n.is_map)
    assert win.tabs.isTabVisible(win.tabs.indexOf(win.map_scroll))
    assert not win.tabs.isTabVisible(win.tabs.indexOf(win.line_scroll))
    m = an.map_data
    keys = [win.map_panel.layer.itemData(i) for i in range(win.map_panel.layer.count())]
    assert keys == [f"el:{e.label}" for e in m.element_maps] + ["total", "electron", "phases"]
    for i in range(len(keys)):
        win.map_panel.layer.setCurrentIndex(i)
        settle(app)
        assert set(win._view_axes) == {"map", "spectrum"}
        im = win._view_axes["map"].images[0].get_array()
        if keys[i].startswith("el:"):
            assert np.array_equal(np.asarray(im), m.element_maps[i].counts)  # drawn values = stored values
    # whole map: the stored sum spectrum, all its channels
    line = win._view_axes["spectrum"].lines[0]
    assert np.array_equal(line.get_ydata(), an.spectrum.counts)


def test_map_box_and_pixel_spectra(app, win):
    _, an = _select(win, app, lambda n: n.is_map)
    m = an.map_data
    win.map_select(2, 6, 3, 9)
    assert np.array_equal(win._map_spec.counts, m.region_spectrum(2, 6, 3, 9))
    assert win._map_spec.live_time_s == pytest.approx(24 * m.dwell_us * 1e-6 * m.n_frames)
    assert "24 px" in win._map_spec.label and "nominal" in win._map_spec.header["derived"]
    assert np.array_equal(win._view_axes["spectrum"].lines[0].get_ydata(), win._map_spec.counts)
    win.map_select(4, 5, 7, 8)
    assert np.array_equal(win._map_spec.counts, m.pixel_spectrum(4, 7))
    # mouse: a click on a pixel centre selects that pixel
    ax = win._view_axes["map"]
    x, y = 10.5 * m.pixel_um_x, 3.5 * m.pixel_um_y
    px, py = ax.transData.transform((x, y))
    from matplotlib.backend_bases import MouseEvent
    for name in ("button_press_event", "button_release_event"):
        ev = MouseEvent(name, win.canvas, px, py, button=1)
        win.canvas.callbacks.process(name, ev)
    assert win._map_region == (3, 4, 10, 11)
    win._map_whole()
    assert win._map_region is None and win._map_spec is an.spectrum


def test_map_export_from_gui(app, win, tmp_path, monkeypatch):
    _, an = _select(win, app, lambda n: n.is_map)
    monkeypatch.setattr(win, "_ask_dir", lambda: tmp_path)
    win._export_map_set()
    tifs = sorted(tmp_path.glob("*.tif"))
    assert len(tifs) == len(an.map_data.element_maps) + 2
    win.map_select(0, 2, 0, 2)
    monkeypatch.setattr(win, "_ask_save", lambda *a: tmp_path / "box.csv")
    win._export_view_spectrum()
    text = (tmp_path / "box.csv").read_text(encoding="utf-8")
    assert "rows 0–1, cols 0–1 (4 px)" in text and (tmp_path / "box.msa").is_file()


def test_line_view_and_point_pick(app, win):
    _, an = _select(win, app, lambda n: n.is_line)
    assert win.tabs.isTabVisible(win.tabs.indexOf(win.line_scroll))
    assert not win.tabs.isTabVisible(win.tabs.indexOf(win.map_scroll))
    ln = an.line_data
    profs = win._view_axes["profiles"]
    assert len(profs) == len(ln.profiles)
    for ax, p in zip(profs, ln.profiles):
        assert np.array_equal(ax.lines[0].get_ydata(), p.counts)
    # click on a profile at the 10th point's distance
    ax = profs[0]
    px, py = ax.transData.transform((float(ln.distance_um[10]), float(ln.profiles[0].counts[10])))
    from matplotlib.backend_bases import MouseEvent
    for name in ("button_press_event", "button_release_event"):
        win.canvas.callbacks.process(name, MouseEvent(name, win.canvas, px, py, button=1))
    settle(app)
    assert win.line_panel.current_point() == 10
    assert np.array_equal(win._line_spec.counts, ln.spectra[10])
    assert win._line_spec.live_time_s == ln.dwell_s
    # per second is a recorded display change
    win.line_panel.per_second.setChecked(True)
    settle(app)
    assert np.allclose(win._view_axes["profiles"][0].lines[0].get_ydata(), ln.profiles[0].counts / ln.dwell_s)
    assert "divided by the dwell time" in win.viewer_note.text()
    # unticking a profile removes its panel
    win.line_panel.profiles.item(0).setCheckState(win.line_panel.profiles.item(0).checkState().Unchecked)
    settle(app)
    assert len(win._view_axes["profiles"]) == len(ln.profiles) - 1


def test_spectrum_settings_do_not_wipe_the_map(app, win):
    _select(win, app, lambda n: n.is_map)
    n_axes = len(win.figure.axes)
    win.spec_panel.changed.emit()
    settle(app)
    assert len(win.figure.axes) == n_axes and win._map_an is not None


def test_menus(app, win):
    it, _ = _select(win, app, lambda n: n.is_map)
    assert "Export map set…" in [a.text() for a in win.tree_menu(it).actions()]
    assert "Whole-map spectrum" in [a.text() for a in win.canvas_menu().actions()]
    it, _ = _select(win, app, lambda n: n.is_line)
    assert "Export line…" in [a.text() for a in win.tree_menu(it).actions()]


@pytest.mark.parametrize("size", [(1200, 760), (1500, 940)])
def test_no_clipped_controls_in_map_and_line_tabs(app, win, size):
    if not QFontDatabase.families():
        pytest.skip("no fonts in the offscreen platform")
    win.resize(*size)
    problems, checked = [], 0
    for pred, scroll in ((lambda n: n.is_map, win.map_scroll), (lambda n: n.is_line, win.line_scroll)):
        _select(win, app, pred)
        win.tabs.setCurrentWidget(scroll)
        settle(app)
        root = scroll.widget()
        for w in root.findChildren(QWidget):
            if not isinstance(w, (QPushButton, QComboBox, QCheckBox)) or not w.isVisibleTo(root):
                continue
            checked += 1
            if w.width() < w.sizeHint().width() - 2:
                problems.append(f"{type(w).__name__} {w.width()} < {w.sizeHint().width()}")
            x = w.mapTo(root, QPoint(0, 0)).x()
            if x < 0 or x + w.width() > scroll.viewport().width() + 1:
                problems.append(f"{type(w).__name__} outside the panel")
    assert checked >= 10, checked
    assert not problems, (size, problems)


def test_tooltips(app, win):
    controls = [w for panel in (win.map_panel, win.line_panel) for w in panel.findChildren(QWidget)
                if isinstance(w, (QPushButton, QComboBox, QCheckBox, QAbstractSpinBox))]
    assert controls and all(w.toolTip() for w in controls)
