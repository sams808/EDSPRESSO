"""The document views on the synthetic fixtures: what is drawn equals what the file holds (or what an independent
route computes from it), selections sum the right pixel spectra, marking an element adds its map, tabs behave like
previews, and the export dialog writes the figure, its JSON record and the data behind it."""

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import shiboken6  # noqa: E402
from PySide6.QtCore import QCoreApplication, QEvent  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from edspresso.core import lines as xlines  # noqa: E402
from edspresso.core.mapline import line_point_spectrum  # noqa: E402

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
    """The main window; any exception raised inside a Qt slot fails the test (Qt would only print it)."""
    errors = []
    monkeypatch.setattr(sys, "excepthook", lambda *exc: errors.append(exc))
    from edspresso.gui.main_window import MainWindow
    w = MainWindow()
    w.resize(1500, 940)
    w.show()
    settle(app)
    yield w
    w.close()
    w.deleteLater()
    settle(app)
    assert not errors, [f"{e[0].__name__}: {e[1]}" for e in errors]


def _analyses(project, pred=lambda a: True):
    return [a for _, _, a in project.iter_analyses() if a.spectrum is not None and pred(a)]


def _open_maps(win, app):
    win.open_file(MAPS)
    settle(app)
    p = win.projects[-1]
    return p, _analyses(p, lambda a: a.is_map)[0], _analyses(p, lambda a: a.is_line)[0]


def _map_view(win, app):
    p, man, _ = _open_maps(win, app)
    mv = win.open_node(p, man, pin=True)
    win.jobs.wait(30)
    settle(app)
    return mv, man


def _export(win, app, view, tmp_path, fmts=("png", "pdf", "svg", "tif"), data=True, **opts):
    from PySide6.QtWidgets import QCheckBox
    from edspresso.gui.export_dialog import ExportDialog
    dlg = ExportDialog(view.figure_request(), win)
    settle(app)
    for k, v in opts.items():
        w = dlg.opts[k]
        w.setChecked(v) if isinstance(w, QCheckBox) else w.setCurrentText(v)
    dlg.folder.setText(str(tmp_path))
    for f, cb in dlg.fmt.items():
        cb.setChecked(f in fmts)
    dlg.data.setChecked(data and dlg.data.isEnabled())
    dlg._save()
    files = list(dlg.written)
    dlg.deleteLater()
    settle(app)
    return files


# ============================================================================ tabs
def test_open_file_shows_a_field_and_tabs_are_previews(app, win):
    win.open_file(SPECTRA)
    settle(app)
    p = win.projects[0]
    assert type(win.current_view()).__name__ == "FieldView"
    a, b, c = (_analyses(p) * 3)[:3]
    assert win.docs.count() == 1 and win._preview is win.current_view()  # the first field is a preview too
    n0 = win.docs.count()
    va = win.open_node(p, a)  # replaces it
    settle(app)
    assert win.docs.count() == n0
    vb = win.open_node(p, [a, b])  # replaces the preview
    settle(app)
    assert win.docs.count() == n0 and not shiboken6.isValid(va) and win.current_view() is vb
    vb.set_norm("live_time")  # working in the tab keeps it
    settle(app)
    win.open_node(p, c)
    assert win.docs.count() == n0 + 1 and win.docs.indexOf(vb) >= 0
    assert win.open_node(p, [a, b]) is vb  # an open view is reused, never duplicated


# ============================================================================ spectra
def test_spectra_drawn_normalised_and_net_table(app, win):
    win.open_file(SPECTRA)
    settle(app)
    p = win.projects[0]
    ans = _analyses(p)
    v = win.open_node(p, ans, pin=True)
    settle(app)
    curves = v.plot.curves()
    assert len(curves) == len(ans)
    for c, a in zip(curves, ans):
        assert np.array_equal(c.y, a.spectrum.counts)  # drawn = stored
        assert len(c.x_edges) == len(c.y) + 1  # channel edges: one step per channel, no resampling
    v.set_norm("live_time")
    settle(app)
    for c, a in zip(v.plot.curves(), ans):
        assert np.allclose(c.y, a.spectrum.counts / a.spectrum.live_time_s)
    # marking an element fills the net-intensity table with the fitted family nets (the peak areas, the exports)
    win.elements.set([14])
    win.jobs.wait()
    settle(app)
    # one row per spectrum, and the "Largest difference" row when there are several
    assert v.net.rowCount() == len(ans) + (len(ans) > 1) and v.net.columnCount() == 2
    sp = ans[0].spectrum
    from edspresso.core import fitnet
    f = fitnet.fit(sp, [(14, fitnet.default_family(14, sp.hv_kv))]).net_of(14)
    assert v.net.item(0, 1).text().lstrip("✗! ").startswith(f"{f.net / sp.live_time_s:.4g}")
    # the markers follow the marked elements
    assert any("Si" in m[2] for m in v.plot._markers)


def test_click_on_a_peak_lists_candidates(app, win):
    win.open_file(SPECTRA)
    settle(app)
    p = win.projects[0]
    v = win.open_node(p, _analyses(p)[0], pin=True)
    settle(app)
    v.peak_clicked.emit(1.740)
    settle(app)
    panel = win.elements_panel
    texts = [panel.peaks.item(i).text() for i in range(panel.peaks.count())]
    assert texts and "Si" in texts[0], texts


def test_compare_collects_spectra_from_anywhere(app, win):
    win.open_file(SPECTRA)
    settle(app)
    p = win.projects[0]
    a, b = _analyses(p)[:2]
    win.compare([a.spectrum])
    win.compare([b.spectrum])
    cmp_view = win.current_view()
    assert cmp_view.title() == "Compare" and len(cmp_view.entries) == 2
    win.compare([a.spectrum])  # the same spectrum is not added twice
    assert len(cmp_view.entries) == 2


# ============================================================================ maps
def test_map_layers_are_the_stored_maps(app, win):
    mv, an = _map_view(win, app)
    m = an.map_data
    for e in m.element_maps:
        ly = mv.layer(f"stored:{e.label}")
        assert ly is not None and np.array_equal(ly.values, e.counts)
        assert np.array_equal(mv.canvas.tiles[ly.key].spec.values, e.counts)  # handed to the screen unchanged
    for mode in ("single", "rgb", "grid"):
        mv.set_mode(mode)
        settle(app)
    assert set(mv.canvas.tiles) >= {ly.key for ly in mv.element_layers()}


def test_box_lasso_and_brightest_spectra(app, win):
    mv, an = _map_view(win, app)
    m = an.map_data
    mv.select_box(2, 6, 3, 9, wait=True)
    assert np.array_equal(mv.sel_spec.counts, m.region_spectrum(2, 6, 3, 9))
    assert mv.sel_spec.live_time_s == pytest.approx(24 * m.dwell_us * 1e-6 * m.n_frames)
    # the spectrum pane shows the selection, and the whole map scaled by live time for reference
    sel = next(c for c in mv.spec.curves() if c.key == "sel")
    assert np.array_equal(sel.y, mv.sel_spec.counts)
    # lasso: pixels whose centre is inside, summed pixel by pixel as a second route
    pts = np.array([[1.0, 1.0], [10, 1], [10, 10], [1, 10]]) * [mv.px, mv.py]
    mask = mv.lasso_mask(pts)
    assert mask.sum() == 81  # centres 1.5..9.5 in both directions
    mv.select_mask(mask, "lasso", wait=True)
    ref = sum(m.pixel_spectrum(r, c) for r, c in zip(*np.nonzero(mask)))
    assert np.array_equal(mv.sel_spec.counts, ref) and "81 px" in mv.sel_spec.label
    # whole map again: the stored sum spectrum
    mv.whole_map()
    assert mv.sel_spec is an.spectrum


def test_marking_an_element_adds_its_map(app, win):
    mv, an = _map_view(win, app)
    m = an.map_data
    stored = {ly.z for ly in mv.layers if ly.kind == "stored"}
    beam = an.spectrum.hv_kv
    z = next(z for z in (26, 22, 25, 29, 12, 16, 17) if z not in stored and xlines.main_line(z, beam) is not None
             and xlines.main_line(z, beam).energy_kev < m.energy_kev[-1])
    win.elements.set([z])
    win.jobs.wait(30)
    settle(app)
    ly = next(ly for ly in mv.layers if ly.kind == "window" and ly.z == z)
    assert np.array_equal(ly.values, m.window_map(*ly.windows[0]))
    assert ly.key in mv.canvas.tiles
    win.elements.clear()
    settle(app)
    assert not any(ly.kind == "window" for ly in mv.layers)


def test_net_maps_and_energy_band(app, win):
    mv, an = _map_view(win, app)
    m = an.map_data
    mv._setter("net", True)()
    win.jobs.wait(30)
    settle(app)
    nets = [ly for ly in mv.layers if ly.kind == "net"]
    assert nets and all(ly.values is not None and ly.values.dtype == np.float64 for ly in nets)
    # the net model can go below zero on a pixel; such values are kept (never clipped): same sum as the model
    for ly in nets:
        assert np.isfinite(ly.values).all()
    mv._band_from_window(1.0, 1.2)
    win.jobs.wait(30)
    settle(app)
    band = next(ly for ly in mv.layers if ly.kind == "band")
    assert mv.mode == "single" and mv.single_key == band.key
    assert np.array_equal(band.values, m.window_map(*band.windows[0]))


def test_line_profile_on_the_map(app, win):
    mv, an = _map_view(win, app)
    y = 3.5 * mv.py
    mv._line("x", 0.5 * mv.px, y, (an.map_data.n_points - 0.5) * mv.px, y)
    settle(app)
    assert mv.profile is not None and mv.bottom.currentWidget() is mv.profile_panel
    items = [it for pl in mv.profile_panel.plots for it in pl.listDataItems()]
    assert items  # one curve per shown layer
    first = mv.element_layers()[0]
    ys = [np.asarray(it.yData) for it in items]
    assert any(np.array_equal(yy, first.values[3].astype(float)) for yy in ys)


# ============================================================================ line scans
def lv_z(label):
    from edspresso.gui.views.line import _z_of
    return _z_of(label)


def test_line_view_point_pick(app, win):
    p, _, lan = _open_maps(win, app)
    lv = win.open_node(p, lan, pin=True)
    settle(app)
    ln = lan.line_data
    stored = [pr for pr in lv.profiles if pr.key.startswith("stored:")]
    marked = set(win.elements.zs)
    want = [r for r in ln.profiles if not lv_z(r.label) or lv_z(r.label) in marked]  # profiles follow the marks
    assert stored and len(stored) == len(want)
    by_label = {r.label: r for r in ln.profiles}
    for pr in stored:
        assert np.array_equal(pr.counts, by_label[pr.label].counts)
    drawn = [np.asarray(it.yData) for pl in lv._plots for it in pl.listDataItems()]
    assert any(np.array_equal(y, stored[0].counts) for y in drawn)  # drawn = stored
    lv.set_point(10)
    settle(app)
    assert np.array_equal(lv.spec_point.counts, ln.spectra[10])
    assert np.array_equal(lv.spec_point.counts, line_point_spectrum(lan, 10).counts)
    lv._set_unit("cps")
    settle(app)
    assert np.allclose(lv.series()[0][1], stored[0].counts / ln.dwell_s)
    lv._ratio_setter((stored[0].key, stored[1].key))()
    label, r, sig, _, _ = lv.series()[-1]
    ok = stored[1].counts > 0
    assert np.allclose(r[ok], stored[0].counts[ok] / stored[1].counts[ok]) and np.isnan(r[~ok]).all()


# ============================================================================ exports
def test_export_dialog_writes_figures_record_and_data(app, win, tmp_path):
    mv, an = _map_view(win, app)
    files = _export(win, app, mv, tmp_path)
    names = {f.name for f in files}
    stem = mv.figure_request().suggested_name
    from edspresso.export.paths import safe_name
    stem = safe_name(stem)
    for ext in ("png", "pdf", "svg", "tif", "json"):
        assert f"{stem}.{ext}" in names, names
    rec = json.loads((tmp_path / f"{stem}.json").read_text(encoding="utf-8"))
    assert "export" in rec and rec["export"]["width_mm"] > 0
    assert any(f.suffix == ".tif" and f.parent.name.endswith("_data") for f in files)  # the maps behind it
    from PIL import Image
    with Image.open(tmp_path / f"{stem}.png") as im:
        w_px = im.size[0]
    assert w_px == pytest.approx(rec["export"]["width_mm"] / 25.4 * 600, rel=0.02)  # 600 dpi at the chosen size


def test_spectra_export_writes_csv_and_msa(app, win, tmp_path):
    win.open_file(SPECTRA)
    settle(app)
    p = win.projects[0]
    v = win.open_node(p, _analyses(p), pin=True)
    files = _export(win, app, v, tmp_path, fmts=("svg",))
    assert any(f.suffix == ".msa" for f in files) and any(f.suffix == ".csv" for f in files)


def test_field_export_crops_to_the_screen_and_rotates(app, win, tmp_path):
    win.open_file(SPECTRA)
    settle(app)
    fv = win.current_view()
    rows, cols = fv.img.data.shape[:2]
    assert fv.visible_crop() is None  # whole image on screen: nothing to crop
    box = fv.canvas.tiles["image"].box
    box.setRange(xRange=(100 * fv.px, 300 * fv.px), yRange=(50 * fv.py, 250 * fv.py), padding=0)
    settle(app)
    crop = fv.visible_crop()
    assert crop is not None and crop[0] <= 50 and crop[1] >= 250 and crop[2] <= 100 and crop[3] >= 300
    files = _export(win, app, fv, tmp_path, fmts=("png",), rotate="90° left")
    rec = json.loads(next(f for f in files if f.suffix == ".json").read_text(encoding="utf-8"))
    text = json.dumps(rec)
    assert '"crop"' in text and '"rotate"' in text and "rot90" in text
