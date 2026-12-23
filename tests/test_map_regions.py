"""Several regions kept side by side on a map: each summed from the cube (checked against MapData.region_spectrum and
a pixel-by-pixel sum), drawn in its own colour on the maps and in the spectrum panel, listed in the Regions tab, sent
to the Composition tab together, removable one by one."""

import numpy as np
import pytest
from PySide6.QtCore import Qt

from tests.test_gui_views import _map_view, app, settle, win  # noqa: F401  (fixtures)


def test_kept_boxes_stay_side_by_side_and_can_be_removed(app, win):
    mv, an = _map_view(win, app)
    m = an.map_data
    mv.select_box(2, 6, 3, 9, wait=True, keep=True)
    mv.select_box(0, 3, 0, 4, wait=True, keep=True)
    assert [k.label for k in mv.kept] == ["R1", "R2"]
    assert np.array_equal(mv.kept[0].spec.counts, m.region_spectrum(2, 6, 3, 9))
    assert np.array_equal(mv.kept[1].spec.counts, m.region_spectrum(0, 3, 0, 4))
    assert mv.kept[0].n_px == 24 and mv.kept[1].n_px == 12
    # the spectrum panel draws both, each in its region's colour; the latest is the active selection
    curves = {c.key: c for c in mv.spec.curves()}
    for k in mv.kept:
        c = curves[f"k{k.rid}"]
        assert np.array_equal(c.y, k.spec.counts) and c.color == mv.region_color(k)
    assert "sel" not in curves and mv.sel_spec is mv.kept[1].spec
    assert mv.kept[0].slot != mv.kept[1].slot
    # outlines with their names on every map tile
    assert len(mv.canvas._regions) == 2 and {r[3] for r in mv.canvas._regions} == {"R1", "R2"}
    tile = next(iter(mv.canvas.tiles.values()))
    assert sum(1 for it in tile.overlays if getattr(it, "_region", False)) == 4  # 2 outlines + 2 labels
    # the Composition tab gets both
    assert [n for n, _, _ in mv.composition.items] == [f"R1: {mv.kept[0].what}", f"R2: {mv.kept[1].what}"]
    # the Regions tab lists them; a hit on the map finds R1
    assert mv.regions_table.rowCount() == 2 and mv.regions_table.item(0, 0).text() == "R1"
    x, y = 5.0 * mv.px, 4.0 * mv.py
    assert mv.region_at(x, y) is mv.kept[0]
    # remove R2: R1 stays, the whole map is shown again, R1's colour slot is reused by the next region
    r2_slot = mv.kept[1].slot
    mv.remove_regions([mv.kept[1]])
    assert [k.label for k in mv.kept] == ["R1"] and mv.sel_spec is an.spectrum
    mv.select_box(5, 7, 5, 7, wait=True, keep=True)
    assert mv.kept[-1].label == "R2" and mv.kept[-1].slot == r2_slot


def test_a_temporary_selection_replaces_itself_and_can_be_kept(app, win):
    mv, an = _map_view(win, app)
    m = an.map_data
    mv.select_box(2, 6, 3, 9, wait=True, keep=True)
    mv.select_box(0, 2, 0, 2, wait=False, keep=False)  # temporary: drawn next to R1
    win.jobs.wait()
    settle(app)
    keys = [c.key for c in mv.spec.curves()]
    assert "k1" in keys and "sel" in keys and len(mv.kept) == 1
    first = mv.sel_spec
    mv.select_box(1, 3, 1, 3, wait=True, keep=False)  # replaces the temporary one, R1 stays
    assert mv.sel_spec is not first and len(mv.kept) == 1
    assert np.array_equal(mv.sel_spec.counts, m.region_spectrum(1, 3, 1, 3))
    sp = mv.sel_spec
    mv.keep_selection()  # kept as is, not summed again
    assert len(mv.kept) == 2 and mv.kept[-1].spec is sp and mv.kept[-1].kind == "box"
    assert "sel" not in [c.key for c in mv.spec.curves()]


def test_shift_keeps_a_lasso_and_rename_follows_everywhere(app, win, monkeypatch):
    mv, an = _map_view(win, app)
    m = an.map_data
    from PySide6.QtWidgets import QApplication
    monkeypatch.setattr(QApplication, "keyboardModifiers", staticmethod(lambda: Qt.KeyboardModifier.ShiftModifier))
    assert mv.keeping()
    pts = np.array([[1.0, 1.0], [10, 1], [10, 10], [1, 10]]) * [mv.px, mv.py]
    mv._lasso("x", pts)
    win.jobs.wait()
    settle(app)
    (k,) = mv.kept
    mask = mv.lasso_mask(pts)
    ref = sum(m.pixel_spectrum(r, c) for r, c in zip(*np.nonzero(mask)))
    assert k.kind == "poly" and k.n_px == 81 and np.array_equal(k.spec.counts, ref)
    mv.regions_table.item(0, 0).setText("crystal")
    settle(app)
    assert k.label == "crystal"
    assert any(c.label.startswith("crystal:") for c in mv.spec.curves())
    assert mv.canvas._regions[0][3] == "crystal"
    assert mv.composition.items[0][0].startswith("crystal:")


def test_spectrum_export_and_compare_take_every_shown_region(app, win):
    mv, an = _map_view(win, app)
    mv.select_box(2, 6, 3, 9, wait=True, keep=True)
    mv.select_box(0, 3, 0, 4, wait=True, keep=True)
    req = mv.spectrum_request()
    assert req is not None
    sent = []
    win.compare = lambda spectra: sent.append(list(spectra))
    mv.send_to_compare()
    assert [s for s in sent[0]] == [k.spec for k in mv.kept]


@pytest.mark.parametrize("on", [True, False])
def test_keep_toggle_is_remembered(app, win, on):
    mv, an = _map_view(win, app)
    mv.keep_action.setChecked(on)
    from edspresso.gui.views.map import MapView
    mv2 = MapView(win, mv.project, an)  # the next map opened
    try:
        assert mv2.keep_regions is on and mv2.keep_action.isChecked() is on
    finally:
        mv.keep_action.setChecked(False)
        mv2.shutdown()
        mv2.deleteLater()
        settle(app)
