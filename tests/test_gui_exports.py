"""Element marks and colours, and the export options: what is drawn follows the marked elements, every export reaches
the figure it names, labels do not overlap, and the parts the user unticks are left out of the figure."""

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QCoreApplication, QEvent, Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QCheckBox, QDoubleSpinBox, QLineEdit, QListWidget  # noqa: E402

DATA = Path(__file__).parent / "data"
SPECTRA = DATA / "synthetic.edaxh5"
MAPS = DATA / "synthetic_maps.edaxh5"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def settle(app):
    for _ in range(4):
        app.processEvents()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.fixture
def win(app, monkeypatch):
    errors = []
    monkeypatch.setattr(sys, "excepthook", lambda *exc: errors.append(exc))
    from edspresso.gui.main_window import MainWindow
    w = MainWindow()
    w.resize(1500, 940)
    w.show()
    settle(app)
    yield w
    for z in list(w.elements._custom):
        w.elements.set_color(z, None)
    w.close()
    w.deleteLater()
    settle(app)
    assert not errors, [f"{e[0].__name__}: {e[1]}" for e in errors]


def _open_maps(win, app):
    win.open_file(MAPS)
    settle(app)
    p = win.projects[-1]
    ans = [a for _, _, a in p.iter_analyses() if a.spectrum is not None]
    return p, next(a for a in ans if a.is_map), next(a for a in ans if a.is_line)


def _set(dlg, key, value):
    w = dlg.opts[key]
    if isinstance(w, QCheckBox):
        w.setChecked(bool(value))
    elif isinstance(w, QDoubleSpinBox):
        w.setValue(float(value))
    elif isinstance(w, QLineEdit):
        w.setText(str(value))
    elif isinstance(w, QListWidget):
        for i in range(w.count()):
            w.item(i).setCheckState(Qt.CheckState.Checked if w.item(i).text() in value else Qt.CheckState.Unchecked)
    else:
        assert w.findText(value) >= 0, (key, value, [w.itemText(i) for i in range(w.count())])
        w.setCurrentText(value)


def _build(win, app, req, **opts):
    """The figure and record the export dialog would write with these options."""
    from edspresso.gui.export_dialog import ExportDialog
    dlg = ExportDialog(req, win)
    settle(app)
    for k, v in opts.items():
        _set(dlg, k, v)
    fig, rec = dlg.build()
    fig.draw_without_rendering()
    dlg.deleteLater()
    settle(app)
    return fig, rec


# ============================================================================ element marks and colours
def test_element_colour_is_kept_and_used_everywhere(app, win):
    from edspresso.gui.elements_panel import ElementSet
    els = win.elements
    els.set([14, 26])
    default = els.color(14, "light")
    els.set_color(14, "#123456")
    assert els.color(14) == els.color(14, "light") == els.color(14, "dark") == "#123456"
    assert ElementSet().color(14) == "#123456"  # read back from the settings file
    assert els.color(26, "light") != "#123456"
    els.set_color(14, None)
    assert els.color(14, "light") == default and ElementSet().custom_color(14) is None


def test_element_menu_offers_unmark_only_and_colour(app, win):
    win.elements.set([14, 26])
    menu = win.elements_panel.cell_menu(14)
    texts = [a.text() for a in menu.actions() if a.text()]
    assert any(t.startswith("Unmark") for t in texts) and any("only" in t for t in texts)
    assert any("olour" in t for t in texts)
    next(a for a in menu.actions() if "only" in a.text()).trigger()
    assert win.elements.zs == [14]
    menu.deleteLater()


def test_unmarking_hides_the_stored_map_and_profile(app, win):
    from edspresso.io.elements import atomic_number
    p, man, lan = _open_maps(win, app)
    win.elements.set([])
    mv = win.open_node(p, man, pin=True)
    win.jobs.wait(30)
    settle(app)
    stored = [ly for ly in mv.layers if ly.kind == "stored"]
    assert stored and len(stored) == len(man.map_data.element_maps)  # opening the map marks its elements
    z = stored[0].z
    win.elements.remove(z)
    win.jobs.wait(30)
    settle(app)
    assert not any(ly.kind == "stored" and ly.z == z for ly in mv.layers)
    assert stored[0].key not in mv.canvas.tiles
    win.elements.add(z)
    win.jobs.wait(30)
    settle(app)
    assert any(ly.kind == "stored" and ly.z == z for ly in mv.layers)
    # the line scan follows the same marks
    lv = win.open_node(p, lan, pin=True)
    settle(app)
    zl = next(pr for pr in lv.profiles if pr.key.startswith("stored:"))
    from edspresso.gui.views.line import _z_of
    zz = _z_of(zl.label)
    assert zz and atomic_number(lan.line_data.profiles[0].label.split()[0]) is not None
    win.elements.remove(zz)
    settle(app)
    assert not any(_z_of(pr.label) == zz for pr in lv.profiles if pr.key.startswith("stored:"))


def test_opening_a_map_adds_its_elements_to_the_marks(app, win):
    p, man, _ = _open_maps(win, app)
    win.elements.set([29])  # Cu: no stored map
    assert win.elements.zs == [29]
    mv = win.open_node(p, man, pin=True)
    win.jobs.wait(30)
    settle(app)
    assert 29 in win.elements.zs
    assert len([ly for ly in mv.layers if ly.kind == "stored"]) == len(man.map_data.element_maps)


# ============================================================================ the right figure for each menu
def test_line_spectrum_menu_exports_the_spectrum(app, win, monkeypatch):
    p, _, lan = _open_maps(win, app)
    lv = win.open_node(p, lan, pin=True)
    settle(app)
    got = []
    monkeypatch.setattr(win, "export_figure", lambda view=None, request=None: got.append(request))
    lv._export_spectrum()
    assert got and got[0].kind == "spectra"
    lv._export_profiles()
    assert got[1].kind == "line_profiles"


def test_details_panel_is_opt_in(app, win):
    assert not win.det_dock.isVisible()


def test_user_manual_opens_without_blocking(app, win):
    win.show_manual()
    settle(app)
    text = win.manual_browser.toPlainText()
    assert "Maps" in text and "Line scans" in text and "Export" in text
    assert not win.manual_browser.window().isModal()
    win.manual_browser.window().close()


# ============================================================================ export options
def test_line_layout_export_parts(app, win):
    from edspresso.gui.views.line import PARTS
    p, _, lan = _open_maps(win, app)
    lv = win.open_node(p, lan, pin=True)
    settle(app)
    lv.set_point(5)
    settle(app)
    fig, rec = _build(win, app, lv.figure_request(), parts=list(PARTS), layout="overlaid")
    assert "spectrum" in rec and rec["spectrum"]["series"][0]["label"].find("point 5") >= 0
    assert "image" in rec["parts"] and "profiles" in rec["parts"]
    fig2, rec2 = _build(win, app, lv.figure_request(), parts=[PARTS[1]], layout="overlaid")
    assert "spectrum" not in rec2 and "image" not in rec2["parts"]
    assert len(fig2.axes) == 1 and len(fig.axes) == 3


def test_map_export_without_titles(app, win):
    p, man, _ = _open_maps(win, app)
    mv = win.open_node(p, man, pin=True)
    win.jobs.wait(30)
    settle(app)
    req = mv.figure_request()
    fig, _ = _build(win, app, req, titles=True)
    assert any(ax.get_title() for ax in fig.axes)
    fig, _ = _build(win, app, req, titles=False)
    assert not any(ax.get_title() for ax in fig.axes)
    assert not any(t.get_text() for t in fig.texts if t.get_text() and "Map" in t.get_text())


def test_map_profile_export_and_data(app, win, tmp_path):
    p, man, _ = _open_maps(win, app)
    mv = win.open_node(p, man, pin=True)
    win.jobs.wait(30)
    settle(app)
    y = 3.5 * mv.py
    mv._line("x", 0.5 * mv.px, y, (man.map_data.n_points - 0.5) * mv.px, y)
    settle(app)
    fig, rec = _build(win, app, mv.profile_request())
    assert rec["series"] and fig.axes
    files = mv.export_profile_data(tmp_path)
    csv = next(f for f in files if f.suffix == ".csv")
    rows = [ln.split(",") for ln in csv.read_text(encoding="utf-8").splitlines() if ln and not ln.startswith("#")]
    head, body = rows[0], np.array(rows[1:], dtype=float)
    first = mv.profile_layers()[0]
    col = head.index(first.title)
    assert np.allclose(body[:, col], first.values[3].astype(float))
    assert any(f.suffix == ".json" for f in files)


def test_short_names():
    from edspresso.plot.image import short_name
    assert short_name("Selected Area 3") == "SA3" and short_name("Live Map 1") == "LM1"
    assert short_name("EDS Spot 2") == "S2" and short_name("LineScan 1") == "L1" and short_name("Area") == "A"


@pytest.mark.parametrize("place", ["inside", "above", "right"])
def test_crowded_region_labels_do_not_overlap(place):
    """Twelve touching areas with full names: no two drawn labels overlap (checked on the drawn text boxes)."""
    from matplotlib.figure import Figure
    from edspresso.plot.image import MicrographOptions, _place_region_labels
    fig = Figure(figsize=(3.4, 2.7), dpi=150)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.imshow(np.zeros((80, 100)), extent=(0, 100, 80, 0), cmap="gray")
    outlines = [("area", (10 + 14 * (i % 6), 15 + 25 * (i // 6), 22 + 14 * (i % 6), 35 + 25 * (i // 6)))
                for i in range(12)]
    labels = [(f"Selected Area {i + 1}", "area", g, "orange", i) for i, (_, g) in enumerate(outlines)]
    out = _place_region_labels(ax, labels, outlines, MicrographOptions(region_label_place=place), 7.0)
    assert len(out) == 12
    assert not any(o["partly_outside"] for o in out)
    r = fig.canvas.get_renderer()
    boxes = [t.get_window_extent(r) for t in ax.texts]
    hits = [(i, j) for i in range(12) for j in range(i + 1, 12) if boxes[i].overlaps(boxes[j])]
    assert not hits, (hits, out)
    assert not any(o["overlaps"] for o in out)


def test_field_export_label_modes_and_which(app, win):
    from edspresso.plot.image import short_name
    win.open_file(MAPS)
    settle(app)
    p = win.projects[-1]
    fld = next(f for _, f in p.iter_fields() if f.name == "Area 5")
    fv = win.open_node(p, fld, pin=True)
    settle(app)
    names = [s.analysis for s in fv.shapes if not s.covers_field]
    assert names
    _, rec = _build(win, app, fv.figure_request(), labels="short (SA3, LM1, L1)")
    assert [lb["text"] for lb in rec["region_labels"]] == [short_name(n) for n in names]
    _, rec = _build(win, app, fv.figure_request(), labels="none")
    assert "region_labels" not in rec and len(rec["regions"]) == len(names)
    _, rec = _build(win, app, fv.figure_request(), which=[])
    assert rec["regions"] == []


def test_crowded_spectrum_labels_do_not_overlap(app):
    import matplotlib as mpl
    from matplotlib.figure import Figure
    from edspresso.io.reader import open_project
    from edspresso.plot.spectrum import SpectrumPlotOptions, draw_spectra
    from edspresso.plot.style import DEFAULT as style
    with open_project(SPECTRA) as proj:
        sp = next(a.spectrum for _, _, a in proj.iter_analyses() if a.spectrum is not None)
        zs = [8, 11, 12, 13, 14, 15, 16, 19, 20, 22, 25, 26, 83]
        cases = [("above", "linear", "vertical", "element"), ("above", "log", "vertical", "line"),
                 ("top", "log", "vertical", "line"), ("top", "linear", "horizontal", "line")]
        for mode, scale, orient, text in cases:
            with mpl.rc_context(style.rc):
                fig = Figure(figsize=(6.3, 3.5), layout="constrained")
                rec = draw_spectra(fig, [sp], SpectrumPlotOptions(elements=zs, label_mode=mode, yscale=scale,
                                                                  label_orientation=orient, label_text=text,
                                                                  marker_lines="main"), style)
            ax = fig.axes[0]
            if scale == "log":  # the axis is extended once, never by decades of empty space
                lo, hi = ax.get_ylim()
                assert np.log10(hi / lo) < 3 * np.log10(max(np.max(sp.counts), 2) / lo), (mode, lo, hi)
            assert not any(lb.get("outside_axes") for lb in rec["labels"]), mode
            assert rec["labels"], mode
            assert not any(lb.get("overlaps") for lb in rec["labels"]), (mode, scale, orient, rec["display_notes"])
            json.dumps(rec, default=str)


def test_map_grid_rebuilt_in_a_background_tab_fills_its_tiles(app, win):
    """Marking elements while the map tab is hidden rebuilds the grid; back in front, every tile shows the whole map
    (the zoom is not left at what a zero-size geometry gave)."""
    from PySide6.QtTest import QTest
    p, man, _ = _open_maps(win, app)
    mv = win.open_node(p, man, pin=True)
    win.jobs.wait(30)
    settle(app)
    other = win.open_node(p, [a for _, _, a in p.iter_analyses() if a.spectrum is not None and not a.is_map][:1],
                          pin=True)
    settle(app)
    assert win.current_view() is other
    win.elements.set(list(win.elements.zs) + [29])
    win.jobs.wait(30)
    settle(app)
    win.docs.setCurrentWidget(mv)
    QTest.qWait(400)
    settle(app)
    m = man.map_data
    w_um, h_um = m.n_points * mv.px, m.n_lines * mv.py
    for tile in mv.canvas.tiles.values():
        (x0, x1), (y0, y1) = tile.box.viewRange()
        assert max(x1 - x0, y1 - y0) < 1.6 * max(w_um, h_um), (tile.spec.key, x0, x1, y0, y1, w_um, h_um)


def test_a_zoom_on_one_tile_is_shown_by_every_tile(app, win):
    p, man, _ = _open_maps(win, app)
    mv = win.open_node(p, man, pin=True)
    win.jobs.wait(30)
    settle(app)
    keys = list(mv.canvas.tiles)
    assert len(keys) > 2
    b = mv.canvas.tiles[keys[2]].box
    b.setRange(xRange=(1.0, 3.0), yRange=(1.0, 2.5), padding=0)
    b.sigRangeChangedManually.emit([True, True])  # what a wheel or a drag emits
    settle(app)
    want = b.viewRange()
    for k in keys:  # same centre, the whole zoomed area shown (boxes a few px taller show a little more, aspect kept)
        got = mv.canvas.tiles[k].box.viewRange()
        for g, w in zip(got, want):
            assert abs((g[0] + g[1]) - (w[0] + w[1])) / 2 < 0.05 and g[0] <= w[0] + 0.01 and g[1] >= w[1] - 0.01, (k, got)
            assert (g[1] - g[0]) < 1.3 * (w[1] - w[0]), (k, got, want)
