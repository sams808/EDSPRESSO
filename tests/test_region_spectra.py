"""Spectra of one map or line drawn together (Scale and Stack spectra of the Spectrum tab), and the Composition tab of
a line scan.

Checks against numbers worked out here: the scale of each curve from the counts, live time and highest channel of its
spectrum; the stacking offsets from the highest value drawn; the peak areas and continua drawn on the scaled curve
against the fitted model times that scale; the composition of a line scan against `core.composition.compose` called
here on the same spectrum.
"""

import dataclasses

import numpy as np
import pytest

from edspresso.core import composition as C
from edspresso.core.spectrum import NORM_MAX_FROM_KEV, normalize
from edspresso.gui import plotkit
from edspresso.gui.widgets import settings
from tests.test_gui_views import _map_view, _open_maps, app, settle, win  # noqa: F401  (fixtures)


@pytest.fixture(autouse=True)
def _default_display():
    yield
    settings().remove("spectrum/region_norm")
    settings().remove("spectrum/region_offset")


def _spectrum(win, app):
    _, man, _ = _open_maps(win, app)
    return man.spectrum


def test_highest_channel_scale_ignores_the_noise_peak(app, win):
    sp = _spectrum(win, app)
    y, label, rec = normalize(sp, "max")
    above = sp.energy_kev >= NORM_MAX_FROM_KEV
    top = sp.counts[above].max()
    assert y == pytest.approx(sp.counts / top) and y[above].max() == 1.0 and label == "Counts / highest channel"
    assert rec["divisor_highest_channel_counts"] == top and rec["highest_channel_kev"] >= NORM_MAX_FROM_KEV
    assert sp.counts[rec["highest_channel"]] == top
    # a noise peak near 0 keV higher than every line: not the divisor
    counts = sp.counts.copy()
    counts[np.argmin(np.abs(sp.energy_kev - 0.02))] = 50 * top
    y2, _, rec2 = normalize(dataclasses.replace(sp, counts=counts), "max")
    assert rec2["divisor_highest_channel_counts"] == top and y2.max() == 50.0
    with pytest.raises(ValueError):
        normalize(dataclasses.replace(sp, counts=np.zeros_like(sp.counts)), "max")
    assert np.array_equal(sp.counts[above], (y[above] * top).round().astype(sp.counts.dtype))  # nothing altered


def test_display_y_scales_and_stacks(app, win):
    sp = _spectrum(win, app)
    half = dataclasses.replace(sp, counts=sp.counts // 2, live_time_s=sp.live_time_s / 4)
    empty = dataclasses.replace(sp, counts=np.zeros_like(sp.counts))
    items = [("a", sp), ("b", half), ("c", empty)]
    above = sp.energy_kev >= NORM_MAX_FROM_KEV
    for norm, want in (("none", (1.0, 1.0)), ("live_time", (1 / sp.live_time_s, 4 / sp.live_time_s)),
                       ("max", (1 / sp.counts[above].max(), 1 / half.counts[above].max())),
                       ("total", (1 / sp.counts.sum(), 1 / half.counts.sum()))):
        d = plotkit.display_y(items, norm, 0.0)
        assert d["a"][1] == pytest.approx(want[0], rel=1e-12) and d["b"][1] == pytest.approx(want[1], rel=1e-12)
        assert d["a"][0] == pytest.approx(sp.counts * want[0]) and d["b"][0] == pytest.approx(half.counts * want[1])
        assert not d["c"][0].any() and all(v[2] == 0.0 for v in d.values())  # an empty spectrum: flat, no error
    # stacking: each curve raised by its position x the offset x the highest value drawn
    d = plotkit.display_y(items, "none", 0.25)
    top = float(sp.counts.max())
    assert [d[k][2] for k in "abc"] == pytest.approx([0.0, 0.25 * top, 0.5 * top])
    assert d["b"][0] == pytest.approx(half.counts + 0.25 * top) and d["b"][1] == 1.0
    # a curve with its own scale (the whole map scaled to the selection's live time) keeps it
    d = plotkit.display_y(items, "none", 0.0, {"a": 0.125})
    assert d["a"][1] == 0.125 and d["a"][0] == pytest.approx(sp.counts * 0.125) and d["b"][1] == 1.0


def test_map_spectrum_tab_scales_and_stacks_its_spectra(app, win, monkeypatch, tmp_path):
    from PySide6.QtWidgets import QMenu
    mv, man = _map_view(win, app)
    whole = man.spectrum
    mv.select_box(2, 9, 3, 12, wait=True, keep=True)
    mv.select_box(8, 15, 10, 19, wait=True, keep=True)
    win.jobs.wait(60)
    settle(app)
    r1, r2 = mv.kept[0].spec, mv.kept[1].spec
    keys = [c.key for c in mv.spec.curves()]
    assert keys == ["whole", "k1", "k2"] and mv.spec_norm == "none" and mv.spec_offset == 0.0
    by = {c.key: c for c in mv.spec.curves()}
    assert by["k1"].y == pytest.approx(r1.counts) and "live-time scaled" in by["whole"].label  # as before
    # the menu
    menu = QMenu(mv)
    plotkit.add_scale_menus(menu, mv.spec_norm, mv.spec_offset, len(mv.spec.curves()), mv.set_spec_norm,
                            mv.set_spec_offset)
    shown = {a.menu().title(): [(x.text(), x.isChecked(), x.toolTip()) for x in a.menu().actions()]
             for a in menu.actions() if a.menu()}
    assert [t for t, _, _ in shown["Scale"]] == ["Counts", "Counts per second", "Each to its highest peak",
                                                 "Each to its total counts"]
    assert [c for _, c, _ in shown["Scale"]] == [True, False, False, False] and all(t for _, _, t in shown["Scale"])
    assert [t for t, _, _ in shown["Stack spectra"]][0] == "Overlaid" and shown["Stack spectra"][0][1]
    one = QMenu(mv)  # one spectrum shown: nothing to stack, and the menu says why
    plotkit.add_scale_menus(one, "none", 0.0, 1, mv.set_spec_norm, mv.set_spec_offset)
    stack = next(a for a in one.actions() if a.text() == "Stack spectra")
    assert not stack.menu().isEnabled() and "Not available" in stack.toolTip()
    next(a for a in menu.actions() if a.text() == "Scale").menu().actions()[2].trigger()  # the menu drives the view
    assert mv.spec_norm == "max"
    mv.set_spec_norm("none")
    # each to its highest peak
    mv.set_spec_norm("max")
    win.jobs.wait(60)
    settle(app)
    by = {c.key: c for c in mv.spec.curves()}
    above = whole.energy_kev >= NORM_MAX_FROM_KEV
    for key, sp in (("whole", whole), ("k1", r1), ("k2", r2)):
        n = min(len(by[key].y), len(sp.counts))
        assert by[key].y[:n] == pytest.approx(sp.counts[:n] / sp.counts[sp.energy_kev >= NORM_MAX_FROM_KEV].max())
    assert by["whole"].label == "whole map" and above.any()
    assert mv.spec.plot.getAxis("left").labelText == "Counts / highest channel"
    assert settings().value("spectrum/region_norm") == "max"
    # areas and continuum follow the curve: model of the fit x the same scale
    from edspresso.core import fitnet
    k1 = 1.0 / r1.counts[r1.energy_kev >= NORM_MAX_FROM_KEV].max()
    dec = fitnet.decompose(r1, win.elements.zs, background=mv.spec.background_state()[0])
    areas = [a for a in mv.spec.areas() if a.key == "k1"]
    segs = fitnet.drawn_segments(dec)
    assert len(areas) == len(segs) > 0
    for a, (_c, i0, i1) in zip(areas, segs):
        assert a.top == pytest.approx(dec.model[i0:i1 + 1] * k1, rel=1e-9, abs=1e-12)
    # stacked on top of that: second and third curves raised by 25 % and 50 % of the highest value (1 here)
    mv.set_spec_offset(0.25)
    win.jobs.wait(60)
    settle(app)
    by = {c.key: c for c in mv.spec.curves()}
    assert mv._spec_scales["whole"][1] == 0.0 and mv._spec_scales["k1"][1] == pytest.approx(0.25)
    assert mv._spec_scales["k2"][1] == pytest.approx(0.5)
    assert by["k2"].y[:len(r2.counts)] == pytest.approx(r2.counts * mv._spec_scales["k2"][0] + 0.5)
    assert "(+0.25)" in by["k1"].label
    a = next(a for a in mv.spec.areas() if a.key == "k1")
    _c, i0, i1 = segs[0]
    assert a.top == pytest.approx(dec.model[i0:i1 + 1] * k1 + 0.25, rel=1e-9)
    # the figure of the tab is drawn the same way
    from edspresso.gui.export_dialog import ExportDialog
    dlg = ExportDialog(mv.spectrum_request(), win)
    settle(app)
    dlg.folder.setText(str(tmp_path))
    for f, cb in dlg.fmt.items():
        cb.setChecked(f == "png")
    dlg._save()
    import json
    side = json.loads(next(f for f in dlg.written if f.suffix == ".json").read_text(encoding="utf-8"))
    dlg.deleteLater()
    text = json.dumps(side)
    assert '"mode": "max"' in text and "divisor_highest_channel_counts" in text
    # a new view starts with what was chosen; counts again restores the first drawing
    mv.set_spec_offset(0.0)
    mv.set_spec_norm("none")
    win.jobs.wait(60)
    by = {c.key: c for c in mv.spec.curves()}
    assert by["k1"].y == pytest.approx(r1.counts) and mv.spec.plot.getAxis("left").labelText == "Counts"


def test_line_scan_has_a_composition_tab_and_the_same_scales(app, win):
    from edspresso.core.mapline import line_point_spectrum
    from edspresso.gui.composition_panel import calibration_for
    p, _, lan = _open_maps(win, app)
    lv = win.open_node(p, lan, pin=True)
    win.jobs.wait(60)
    settle(app)
    assert [lv.bottom.tabText(i) for i in range(lv.bottom.count())] == ["Spectrum", "Composition"]
    panel = lv.composition
    panel.method.setCurrentIndex(panel.method.findData("file"))
    lv.bottom.setCurrentWidget(panel)
    panel.refresh(wait=True)
    settle(app)
    assert [lab for lab, _, _ in panel.results] == ["line sum (stored)"]
    # the lower pane grew for the table: every row shows, or the pane reached its 45 % limit
    top_px, bottom_px = lv.right_split.sizes()
    need_px = panel.wanted_height() + lv.bottom.tabBar().sizeHint().height() + 4
    assert bottom_px >= min(need_px, int(0.45 * (top_px + bottom_px))) - 2
    zs = panel.used_zs()
    cal = calibration_for(p, float(lan.spectrum.hv_kv))
    want = C.compose(lan.spectrum, zs, cal)
    got = panel.results[0][1]
    assert got is not None and [e.z for e in got.elements] == [e.z for e in want.elements]
    for a, b in zip(got.elements, want.elements):
        assert a.net == b.net and (a.wt_frac == b.wt_frac or (a.wt_frac is None and b.wt_frac is None))
    # a point of the line: the tab follows it
    lv.set_point(3)
    panel.refresh(wait=True)
    settle(app)
    pt = line_point_spectrum(lan, 3)
    assert "point 3" in panel.results[0][0] and panel.results[0][1].total_counts == float(pt.counts.sum())
    # the point and the line sum, each to its highest peak, the point raised
    assert [c.key for c in lv.spec.curves()] == ["whole", "sel"]
    lv.set_spec_norm("max")
    lv.set_spec_offset(0.5)
    win.jobs.wait(60)
    by = {c.key: c for c in lv.spec.curves()}
    top = pt.counts[pt.energy_kev >= NORM_MAX_FROM_KEV].max()
    assert by["sel"].y == pytest.approx(pt.counts / top + 0.5) and by["whole"].label == "line sum"
    lv.set_point(None)
    assert [c.key for c in lv.spec.curves()] == ["sel"] and lv._spec_scales["sel"][1] == 0.0
