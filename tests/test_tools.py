"""Small tools around the views: beam energy check, sum of spectra, largest difference, counting-time hint, undo of
the marks, element sets, Markdown copy, project overview, next / previous analysis, open a folder.

Each number is checked against something the tool does not use: xraylib's edge energies read directly, closed
forms, the counts read with h5py, or a fit run outside the view."""

import dataclasses
import itertools
import shutil
from math import hypot

import h5py
import numpy as np
import pytest
import xraylib as xrl

from edspresso.core import beam, fitnet, overview, stats
from edspresso.core import lines as xlines
from edspresso.io import open_project
from tests.test_gui_exports import MAPS, SPECTRA, _spectra_view, app, settle, win  # noqa: F401  (fixtures)
from tests.test_fit_families import _family_peaks
from tests.test_peak_areas import _spectrum, template  # noqa: F401  (helper and fixture)

from PySide6.QtWidgets import QDialog, QTableWidget, QTableWidgetItem  # noqa: E402  (Qt platform set above)

O, NA, SI, FE, SE, PB = 8, 11, 14, 26, 34, 82


# ---------------------------------------------------------------- beam energy check
def test_overvoltage_is_the_beam_energy_over_the_edge_of_xraylib():
    rows = {(r.z, r.family): r for r in beam.check([FE, PB], 10.0)}
    for (z, fam), shell in (((FE, "K"), xrl.K_SHELL), ((FE, "L"), xrl.L3_SHELL), ((PB, "L"), xrl.L3_SHELL),
                            ((PB, "M"), xrl.M5_SHELL)):
        edge_kev = xrl.EdgeEnergy(z, shell)  # the shell the alpha line of the family starts from
        r = rows[(z, fam)]
        assert r.edge_kev == pytest.approx(edge_kev, rel=1e-9)
        assert r.overvoltage == pytest.approx(10.0 / edge_kev, rel=1e-9)
        assert r.kv_for_min == pytest.approx(xlines.MIN_OVERVOLTAGE * edge_kev, rel=1e-9)
        assert r.status == (beam.NOT_EXCITED if edge_kev > 10 else
                            beam.WEAK if 10 / edge_kev < xlines.MIN_OVERVOLTAGE else beam.EXCITED)
    # Fe at 10 kV: K edge 7.11 keV gives U = 1.4, so the element goes on its L line; at 20 kV on K
    assert rows[(FE, "K")].status == beam.WEAK and not rows[(FE, "K")].used and rows[(FE, "L")].used
    assert next(r for r in beam.check([FE], 20.0) if r.family == "K").used
    # Pb at 10 kV: L3 edge 13.0 keV is above the beam
    assert rows[(PB, "L")].status == beam.NOT_EXCITED and rows[(PB, "M")].used


def test_the_summary_names_what_is_not_excited_and_what_is_weak():
    edge_kev = xrl.EdgeEnergy(FE, xrl.L3_SHELL)
    low = 0.9 * edge_kev  # under the lowest edge of Fe that gives a tabulated line
    text = " ".join(beam.summary(beam.check([FE], low), low))
    assert "No line excited" in text and "Fe" in text
    weak = 1.5 * edge_kev  # only L excited, with U = 1.5
    rows = beam.check([FE], weak)
    used = next(r for r in rows if r.used)
    assert used.family == "L" and used.status == beam.WEAK
    assert f"U = {1.5:.2f}" in " ".join(beam.summary(rows, weak))
    assert "Every element has a line" in " ".join(beam.summary(beam.check([SI, O], 15.0), 15.0))
    assert beam.summary([], 15.0) == []


# ---------------------------------------------------------------- counting statistics
def test_time_factor_is_the_poisson_closed_form():
    # N counts: relative uncertainty 1/sqrt(N). 400 counts give 5 %; 1 % needs 10 000 counts = 25 x the time
    assert stats.time_factor(1 / np.sqrt(400), 0.01) == pytest.approx(10_000 / 400)
    assert stats.time_factor(0.01, 0.02) == pytest.approx(0.25)
    for bad in ((0.0, 0.01), (float("nan"), 0.01), (0.05, 0.0), (-0.1, 0.01)):
        assert np.isnan(stats.time_factor(*bad))


def test_largest_difference_picks_the_pair_and_leaves_out_what_has_no_uncertainty():
    d, i, j = stats.largest_difference([10.0, 12.0, 11.0], [1.0, 1.0, 0.5])
    assert (i, j) == (0, 1) and d == pytest.approx(2 / np.sqrt(2))
    # a tight third value far from the others wins although its difference is the same in counts
    d, i, j = stats.largest_difference([10.0, 12.0, 14.0], [1.0, 1.0, 0.1])
    assert (i, j) == (0, 2) and d == pytest.approx(4 / np.sqrt(1.01))
    d, i, j = stats.largest_difference([10.0, np.nan, 13.0, 50.0], [1.0, 1.0, 1.0, 0.0])
    assert (i, j) == (0, 2) and d == pytest.approx(3 / np.sqrt(2))
    assert stats.largest_difference([1.0, np.nan], [1.0, 1.0]) is None


# ---------------------------------------------------------------- sum of spectra
def _stored(path, an):
    """Counts and live time of an analysis read with h5py, by field name."""
    with h5py.File(path, "r") as f:
        ds = f[an.h5path + "/SPC"]
        return np.squeeze(ds["SpectrumCounts"]).astype(np.int64), float(np.squeeze(ds["LiveTime"]))


def test_a_sum_holds_every_count_and_every_second_once():
    p = open_project(SPECTRA)
    ans = [a for _, _, a in p.iter_analyses() if a.spectrum is not None][:3]
    raw = [_stored(SPECTRA, a) for a in ans]
    sp = stats.add_spectra([a.spectrum for a in ans], "Sum")
    assert np.array_equal(sp.counts, sum(c for c, _ in raw))
    assert sp.live_time_s == pytest.approx(sum(t for _, t in raw), rel=1e-12)
    assert np.isnan(sp.count_rate_kcps) and sp.dead_time_recorded is None  # one acquisition's values: not a sum's
    assert sp.label == "Sum" and sp.header["derived"].startswith(stats.ADDED_NOTE)
    assert all(a.spectrum.label in sp.header["derived"] for a in ans)
    assert sp.source.startswith(f"{p.path}::")  # still a spectrum of that file
    assert set(sp.z_identified) == {z for a in ans for z in a.spectrum.z_identified}
    assert all(np.array_equal(a.spectrum.counts, c) for a, (c, _) in zip(ans, raw))  # the parts are untouched


def test_spectra_on_another_axis_or_beam_energy_are_not_added():
    p = open_project(SPECTRA)
    a, b = [x.spectrum for _, _, x in p.iter_analyses() if x.spectrum is not None][:2]
    with pytest.raises(ValueError, match="kV"):
        stats.add_spectra([a, dataclasses.replace(b, hv_kv=a.hv_kv + 5)], "Sum")
    with pytest.raises(ValueError, match="energy axis"):
        stats.add_spectra([a, dataclasses.replace(b, counts=b.counts[:-1], energy_kev=b.energy_kev[:-1])], "Sum")
    with pytest.raises(ValueError, match="energy axis"):
        stats.add_spectra([a, dataclasses.replace(b, offset_ev=b.offset_ev + 1)], "Sum")
    with pytest.raises(ValueError, match="at least two"):
        stats.add_spectra([a], "Sum")
    other = dataclasses.replace(b, source="elsewhere.edaxh5::/x")
    assert not stats.add_spectra([a, other], "Sum").source.startswith(str(p.path))  # two files: no file in front


def test_spectra_that_share_counts_or_differ_in_detector_setting_are_not_added():
    p = open_project(MAPS)
    an = next(a for _, _, a in p.iter_analyses() if a.is_map)
    whole = an.spectrum
    part = dataclasses.replace(whole, counts=whole.counts // 2, label="top half",
                               source=f"{an.map_data.source} summed over a 10-pixel mask (box)")
    other = dataclasses.replace(whole, label="bottom half",
                                source=f"{an.map_data.source}[5:10, 0:4] summed over pixels")
    assert stats.acquisition(whole.source) == (stats.acquisition(part.source)[0], "whole")
    assert stats.acquisition(part.source)[1] == "part" and stats.acquisition("t::made up") is None
    assert stats.shares_counts(whole.source, part.source) and not stats.shares_counts(part.source, other.source)
    for pair in ([whole, part], [part, other]):  # the whole and a part: the same counts twice; two parts: maybe
        with pytest.raises(ValueError, match="one map or line scan"):
            stats.add_spectra(pair, "Sum")
    a, b = [x.spectrum for _, _, x in open_project(SPECTRA).iter_analyses() if x.spectrum is not None][:2]
    with pytest.raises(ValueError, match="live time"):
        stats.add_spectra([a, dataclasses.replace(b, live_time_s=0.0)], "Sum")
    with pytest.raises(ValueError, match="resolution"):
        stats.add_spectra([a, dataclasses.replace(b, resolution_ev=b.resolution_ev + 20)], "Sum")
    tilted = stats.add_spectra([a, dataclasses.replace(b, takeoff_deg=a.takeoff_deg + 10)], "Sum")
    assert tilted.takeoff_deg == a.takeoff_deg and "take-off angles" in tilted.header["derived"]
    level = stats.add_spectra([a, dataclasses.replace(b, takeoff_deg=a.takeoff_deg)], "Sum")
    assert "take-off" not in level.header["derived"]  # said only when the angles differ


def test_a_difference_is_not_taken_between_measurements_that_share_counts():
    # three values, the first two far apart but not independent: the pair that counts is another one
    d, i, j = stats.largest_difference([10.0, 20.0, 11.0], [1.0, 1.0, 1.0], skip=lambda i, j: {i, j} == {0, 1})
    assert (i, j) == (1, 2) and d == pytest.approx(9 / np.sqrt(2))
    assert stats.largest_difference([10.0, 20.0], [1.0, 1.0], skip=lambda i, j: True) is None


def test_spectra_that_repeat_counts_of_another_are_found_from_their_sources():
    a, b = [x.spectrum for _, _, x in open_project(SPECTRA).iter_analyses() if x.spectrum is not None][:2]
    c = dataclasses.replace(b, label="c", source=f"{b.source.split('::')[0]}::/Synth/spec/FieldZ/Full Area 9/SPC")
    ab = stats.add_spectra([a, b], "a + b")
    abc = stats.add_spectra([ab, c], "all")
    far = dataclasses.replace(c, source="elsewhere.edaxh5::/x")
    # what a sum holds is read back from its source text: the sources of the spectra added, as they had them
    assert stats.sum_parts(a.source) is None and stats.sum_parts("t::made up [1 + 2]") is None
    assert stats.sum_parts(ab.source) == [a.source, b.source]
    assert stats.sum_parts(abc.source) == [a.source, b.source, c.source]  # a sum of a sum, opened up
    assert stats.sum_parts(stats.add_spectra([a, far], "two files").source) == [a.source, far.source]
    assert stats.sum_parts(stats.add_spectra([ab, far], "mixed").source) == [a.source, b.source, far.source]
    bad = dataclasses.replace(a, source=f"f::{stats.ADDED_NOTE} [a] + b]]")
    assert stats.sum_parts(bad.source) == []  # cannot be taken apart

    def rep(*spectra):
        return stats.shared_with([s.source for s in spectra])

    assert rep(a, b, c) == [None, None, None] and rep(a, a) == [None, 0]
    assert rep(a, b, ab) == [None, None, 0] and rep(ab, a, b) == [1, None, None]  # the sum goes, wherever it stands
    assert rep(ab, c) == [None, None]  # a sum next to a spectrum it does not hold: two measurements
    assert rep(ab, abc) == [None, 0] and rep(abc, c, ab) == [1, None, None]
    assert rep(bad) == [None] and rep(bad, a) == [1, None]
    # the whole of a map holds the counts of each of its regions: the regions stay
    an = next(x for _, _, x in open_project(MAPS).iter_analyses() if x.is_map)
    whole = an.spectrum
    one = dataclasses.replace(whole, source=f"{an.map_data.source} summed over a 10-pixel mask (lasso)")
    two = dataclasses.replace(whole, source=f"{an.map_data.source}[5:10, 0:4] summed over pixels")
    assert rep(whole, one, two) == [1, None, None] and rep(one, whole) == [None, 0]
    assert rep(one, one) == [None, None]  # two masks of 10 pixels read alike: not known to be the same pixels
    assert rep(whole, far) == [None, None]
    mixed = stats.add_spectra([one, dataclasses.replace(whole, source="elsewhere.edaxh5::/y")], "mixed")
    assert rep(mixed, whole) == [1, None] and rep(mixed, one) == [1, None] and rep(mixed, far) == [None, None]


# ---------------------------------------------------------------- overview
def test_the_overview_lists_every_analysis_with_the_counts_of_the_file():
    for path in (SPECTRA, MAPS):
        p = open_project(path)
        ans = [a for _, _, a in p.iter_analyses() if a.spectrum is not None]
        rows = overview.rows(p)
        assert [r.analysis for r in rows] == ans
        for r, a in zip(rows, ans):
            counts, live_time_s = _stored(path, a)
            assert r.counts == int(counts.sum()) and r.live_time_s == pytest.approx(live_time_s)
            assert r.kind == ("map" if a.is_map else "line scan" if a.is_line else a.kind)
            assert len(r.cells()) == len(overview.COLUMNS)
    blank = dataclasses.replace(rows[0], dead_time_recorded=None, rate_kcps=None)
    assert blank.cells()[7:9] == ["not recorded", "not recorded"]  # a missing value is never a 0
    four = [dataclasses.replace(rows[0], hv_kv=kv) for kv in (15.0, 10.0, 15.0, None)]
    assert overview.beam_energies(four) == "15 kV (2), 10 kV (1), not recorded (1)"
    assert overview.beam_energies([]) == ""


def test_overview_net_rates_are_the_areas_put_in_over_the_live_time(template):
    from types import SimpleNamespace
    from edspresso.core.maptools import Cancelled
    p = open_project(SPECTRA)
    rows = overview.rows(p)
    # spectra made of line families of known area at the detector's width (tests/test_peak_areas.py), in place of the
    # stored ones: the fixture's own peaks are wider than the detector model and cost the fit 5 % (it flags them)
    areas = [{SI: 4.0e5, O: 3.0e5}, {SI: 1.0e5, O: 6.0e5}]
    made = [dataclasses.replace(r, analysis=SimpleNamespace(
        spectrum=_spectrum(template, _family_peaks(SI, "K", template.hv_kv, a[SI])
                           + _family_peaks(O, "K", template.hv_kv, a[O]), f"made {i}")))
        for i, (r, a) in enumerate(zip(rows, areas))]
    seen = []
    res = overview.net_rates(made, [SI, O], progress=seen.append)
    assert seen == [(i + 1) / len(made) for i in range(len(made))]
    for row, vals, a in zip(made, res, areas):
        live_time_s = row.analysis.spectrum.live_time_s
        for z in (SI, O):
            rate, sigma = vals[z]
            assert rate == pytest.approx(a[z] / live_time_s, rel=0.01)
            assert sigma == pytest.approx(np.sqrt(a[z]) / live_time_s, rel=0.5)  # counting noise of the peak, about
    # no line under the beam energy: None, not 0
    cold = dataclasses.replace(rows[0], analysis=SimpleNamespace(
        spectrum=dataclasses.replace(rows[0].analysis.spectrum, hv_kv=0.4)))
    assert overview.net_rates([cold], [SI]) == [{SI: None}]
    with pytest.raises(Cancelled):
        overview.net_rates(rows, [SI], cancelled=lambda: True)


def _window_net(energy_kev, counts, peak, left, right):
    """Net counts of a peak window above the straight line through the means of two side windows: no fit."""
    c = np.asarray(counts, dtype=float)
    sel = [(energy_kev >= lo) & (energy_kev < hi) for lo, hi in (peak, left, right)]
    x0, y0 = energy_kev[sel[1]].mean(), c[sel[1]].mean()
    x1, y1 = energy_kev[sel[2]].mean(), c[sel[2]].mean()
    return c[sel[0]].sum() - (y0 + (y1 - y0) * (energy_kev[sel[0]] - x0) / (x1 - x0)).sum()


def test_overview_net_rates_agree_with_a_window_sum_of_the_stored_counts():
    from types import SimpleNamespace
    from edspresso.core.maptools import Cancelled
    p = open_project(SPECTRA)
    rows = overview.rows(p)
    seen = []
    res = overview.net_rates(rows, [SI, O], progress=seen.append)
    assert seen == [(i + 1) / len(rows) for i in range(len(rows))]
    windows = {SI: ((1.60, 1.95), (1.50, 1.58), (1.97, 2.05)), O: ((0.42, 0.63), (0.33, 0.40), (0.65, 0.72))}
    for r, vals in zip(rows, res):
        counts, live_time_s = _stored(SPECTRA, r.analysis)
        for z, (peak, left, right) in windows.items():
            rate, sigma = vals[z]
            crude = _window_net(r.analysis.spectrum.energy_kev, counts, peak, left, right) / live_time_s
            assert rate == pytest.approx(crude, rel=0.08)  # measured: within 5 % for both lines of the fixture
            assert 0 < sigma < 0.01 * rate  # about a million counts in each peak
    # no line under the beam energy: None, not 0
    cold = dataclasses.replace(rows[0], analysis=SimpleNamespace(
        spectrum=dataclasses.replace(rows[0].analysis.spectrum, hv_kv=0.4)))
    assert overview.net_rates([cold], [SI]) == [{SI: None}]
    with pytest.raises(Cancelled):
        overview.net_rates(rows, [SI], cancelled=lambda: True)


# ---------------------------------------------------------------- marks: undo, sets
def test_every_change_of_the_marks_can_be_undone_and_redone(app):
    from edspresso.gui.elements_panel import HISTORY, ElementSet
    els = ElementSet()
    seen = []
    els.changed.connect(lambda: seen.append(list(els.zs)))
    assert not els.can_undo() and not els.can_redo()
    els.set([SI, O])
    els.add(FE)
    els.remove(O)
    els.clear()
    states = [[SI, O], [SI, O, FE], [SI, FE], []]
    assert seen == states
    for want in ([SI, FE], [SI, O, FE], [SI, O], []):
        els.undo()
        assert els.zs == want
    assert not els.can_undo()
    els.undo()  # nothing left: no change
    assert els.zs == []
    for want in states:
        els.redo()
        assert els.zs == want
    assert not els.can_redo()
    els.undo()
    els.add(NA)  # a new change after an undo: there is nothing to redo any more
    assert els.zs == [SI, FE, NA] and not els.can_redo()
    els.set(els.zs)  # no change: not a step
    els.undo()
    assert els.zs == [SI, FE]
    for z in range(HISTORY + 20):  # the history is bounded
        els.set([FE] if z % 2 else [SI])
    n = 0
    while els.can_undo():
        els.undo()
        n += 1
    assert n == HISTORY


def test_sets_are_saved_by_name_and_marks_by_file(app, tmp_path):
    from edspresso.gui import elements_panel as ep
    assert ep.saved_sets() == {} or "Glass test" not in ep.saved_sets()
    ep.save_set("  Glass test ", [SI, O, NA])
    assert ep.saved_sets()["Glass test"] == [SI, O, NA]
    ep.save_set("Glass test", [SI, O])  # same name: replaced
    assert ep.saved_sets()["Glass test"] == [SI, O]
    ep.remove_set("Glass test")
    assert "Glass test" not in ep.saved_sets()
    a, b = tmp_path / "a.edaxh5", tmp_path / "b.edaxh5"
    assert ep.file_marks(a) == []
    ep.store_file_marks(a, [SI, FE])
    ep.store_file_marks(b, [])
    assert ep.file_marks(a) == [SI, FE] and ep.file_marks(b) == []


def test_tools_menu_undoes_marks_and_offers_the_sets(app, win):
    from edspresso.gui import elements_panel as ep
    v = _spectra_view(win, app, n=2)
    p = v.project
    win.elements.set([SI, O])
    settle(app)
    assert ep.file_marks(p.path) == [SI, O]  # remembered for this file
    assert win.act_undo_marks.isEnabled() and not win.act_redo_marks.isEnabled()
    win.act_undo_marks.trigger()
    settle(app)
    assert win.elements.zs != [SI, O] and win.act_redo_marks.isEnabled()
    before = list(win.elements.zs)
    win.act_redo_marks.trigger()
    assert win.elements.zs == [SI, O]
    ep.save_set("Selenide test", [SE, NA])
    ep.save_set("Settings of the glass run", [SI, O])  # macOS moves an entry that starts like this, unless told not to
    try:
        win.elements.set(before)
        ep.store_file_marks(p.path, [SI, O])  # as left by an earlier session
        win._fill_sets_menu()
        from PySide6.QtGui import QAction
        from edspresso.gui.main_window import menu_actions, show_menus
        made = menu_actions(win.sets_menu)
        assert any(a.text().startswith("Settings of the glass run") for a in made) and len(made) >= 6
        assert all(a.menuRole() == QAction.MenuRole.NoRole for a in made), [a.text() for a in made]
        # the self-test fills the menus before it reads them. Here the menu is already filled, with a submenu, as
        # where the system shows the menus at start (macOS 26): filling again deletes those entries, and the walk
        # must not keep any (the first version did, and failed there only)
        texts_made = [a.text() for a in made]
        show_menus(win.menuBar())
        show_menus(win.menuBar())
        again = menu_actions(win.menuBar())
        assert [a.text() for a in menu_actions(win.sets_menu)] == texts_made  # the same menu, made anew
        assert all(a.menuRole() in (QAction.MenuRole.NoRole, QAction.MenuRole.QuitRole, QAction.MenuRole.AboutRole)
                   for a in again)
        ep.remove_set("Settings of the glass run")
        win._fill_sets_menu()
        texts = [a.text() for a in win.sets_menu.actions() if a.text()]
        assert any(t.startswith(f"Marked last with {p.path.name}: Si O") for t in texts)
        assert "Selenide test: Se Na" in texts and "Save the marked elements as…" in texts
        next(a for a in win.sets_menu.actions() if a.text().startswith("Selenide test")).trigger()
        assert win.elements.zs == [SE, NA]
        win.act_undo_marks.trigger()  # a set is one step back
        assert win.elements.zs == before
        next(a for a in win.sets_menu.actions() if a.text().startswith("Marked last")).trigger()
        assert win.elements.zs == [SI, O]
    finally:
        ep.remove_set("Selenide test")
        ep.remove_set("Settings of the glass run")
    win._fill_sets_menu()
    assert not any(a.text().startswith("Selenide test") for a in win.sets_menu.actions())


# ---------------------------------------------------------------- tables
def test_a_table_copies_as_markdown(app):
    from edspresso.gui.widgets import table_markdown
    t = QTableWidget(2, 2)
    t.setHorizontalHeaderLabels(["Element", "wt %"])
    for r, row in enumerate((("Si", "46.7"), ("a|b", ""))):
        for c, text in enumerate(row):
            t.setItem(r, c, QTableWidgetItem(text))
    assert table_markdown(t) == "| Element | wt % |\n| --- | --- |\n| Si | 46.7 |\n| a\\|b |  |"
    t.item(0, 0).setText("two\nlines\tand a tab")  # one cell stays one cell
    assert table_markdown(t).split("\n")[2] == "| two lines and a tab | 46.7 |"


def _tool_table(win, title_start):
    dlg = next(d for d in win.findChildren(QDialog) if d.windowTitle().startswith(title_start))
    return dlg, dlg.findChild(QTableWidget, "tool_table")


def test_beam_check_window_lists_the_families_of_the_marked_elements(app, win):
    v = _spectra_view(win, app, n=1)
    win.elements.set([SI, SE])
    settle(app)
    assert win.act_beam.isEnabled()
    win.act_beam.trigger()
    settle(app)
    dlg, t = _tool_table(win, "Beam energy check")
    rows = beam.check([SI, SE], v.beam_kev())
    assert not dlg.isModal() and t.rowCount() == len(rows)
    for r, row in enumerate(rows):
        assert t.item(r, 1).text() == row.name
        assert float(t.item(r, 4).text()) == pytest.approx(v.beam_kev() / row.edge_kev, abs=0.006)
    dlg.close()
    win.elements.set([])
    settle(app)
    assert not win.act_beam.isEnabled() and "mark elements" in win.act_beam.toolTip()


def test_project_overview_window_opens_the_analysis_of_a_row(app, win):
    v = _spectra_view(win, app, n=1)
    p = v.project
    win.elements.set([SI, O])
    settle(app)
    rows = overview.rows(p)
    win.act_overview.trigger()
    settle(app)
    dlg, t = _tool_table(win, "Project overview")
    n0 = len(overview.COLUMNS)
    marked = win.elements.zs
    assert not dlg.isModal() and t.rowCount() == len(rows) and t.columnCount() == n0 + len(marked)
    assert [t.item(r, 2).text() for r in range(t.rowCount())] == [r.name for r in rows]
    win.jobs.wait()
    settle(app)
    want = overview.net_rates(rows, marked)  # the table shows these numbers, row by row
    for r in range(len(rows)):
        for c, z in enumerate(marked, n0):
            v = want[r][z]
            assert t.item(r, c).text() == ("—" if v is None else f"{v[0]:.4g} ± {v[1]:.2g}")
    assert marked == [SI, O] and all(want[0][z] is not None for z in marked)
    t.cellDoubleClicked.emit(len(rows) - 1, 0)
    settle(app)
    assert win.current_view().key().endswith(rows[-1].analysis.h5path)
    dlg.close()


# ---------------------------------------------------------------- spectra view
def test_adding_up_the_shown_spectra_gives_one_more_spectrum(app, win):
    v = _spectra_view(win, app, n=2)
    said = []
    v.message.connect(said.append)
    parts = [e.spectrum for e in v.entries]
    assert len(parts) == 2
    sp = v.add_sum()
    settle(app)
    assert len(v.entries) == 3 and v.entries[-1].spectrum is sp
    assert np.array_equal(sp.counts, sum(np.asarray(s.counts, dtype=np.int64) for s in parts))
    assert "1 added up from the spectra of this list" in v.note.text()
    win.elements.set([SI])
    win.jobs.wait()
    settle(app)
    # the difference row compares the two stored spectra only: the sum is not a measurement of its own
    assert v.net.rowCount() == 4 and v.net.item(3, 0).text() == "Largest difference"
    fits = [fitnet.fit(s, [(SI, fitnet.default_family(SI, s.hv_kv))]).net_of(SI) for s in parts]
    a, b = [(f.net / s.live_time_s, f.sigma / s.live_time_s) for f, s in zip(fits, parts)]
    assert v.net.item(3, 1).text() == f"{abs(a[0] - b[0]) / hypot(a[1], b[1]):.1f} σ"
    assert "Sum of 2 spectra" not in v.net.item(3, 1).toolTip()
    # the sum is not added to its own parts, and is not made twice
    assert v.add_sum() is None and len(v.entries) == 3 and "already in the list" in said[-1]
    v.entries[1].visible = False
    assert v.add_sum() is None and "at least two" in said[-1]  # one stored spectrum and the sum shown
    # another beam energy: said, not added
    v.add_spectra([dataclasses.replace(parts[1], hv_kv=parts[1].hv_kv + 5, label="other kV", source="x::other")])
    settle(app)
    assert "beam energies differ" in v.note.text()
    assert v.add_sum() is None and "kV" in said[-1] and len(v.entries) == 4


def test_net_table_tells_the_largest_difference_and_the_time_for_one_percent(app, win):
    from edspresso.gui.views.spectra import PRECISION_TARGET
    v = _spectra_view(win, app, n=2)
    win.elements.set([SI])
    win.jobs.wait()
    settle(app)
    t = v.net
    last = len(v.entries)
    assert last == 2 and t.rowCount() == 3 and t.item(last, 0).text() == "Largest difference"
    fits = [fitnet.fit(e.spectrum, [(SI, fitnet.default_family(SI, e.spectrum.hv_kv))]).net_of(SI)
            for e in v.entries]
    rate = [(f.net / e.spectrum.live_time_s, f.sigma / e.spectrum.live_time_s) for f, e in zip(fits, v.entries)]
    want = max(abs(a[0] - b[0]) / hypot(a[1], b[1]) for a, b in itertools.combinations(rate, 2))
    assert t.item(last, 1).text() == f"{want:.1f} σ"
    assert all(e.label in t.item(last, 1).toolTip() for e in v.entries)  # the pair is named
    for r, (f, e) in enumerate(zip(fits, v.entries)):
        tip = t.item(r, 1).toolTip()
        rel = f.sigma / f.net
        k = (rel / PRECISION_TARGET) ** 2  # 1 / sqrt(time)
        assert f"counting uncertainty {100 * rel:.2g} % of the net" in tip
        assert (f"{k:.3g} × the live time" in tip) == (k > 1)
    win.elements.set([SI])  # one spectrum: no difference row
    w = _spectra_view(win, app, n=1)
    win.jobs.wait()
    settle(app)
    assert w.net.rowCount() == 1


def test_net_table_says_no_peak_in_words_and_leaves_it_out_of_the_difference(app, win):
    v = _spectra_view(win, app, n=2)
    stored = [e.spectrum for e in v.entries]
    e_o, e_si = xrl.LineEnergy(O, xrl.KA_LINE), xrl.LineEnergy(SI, xrl.KA_LINE)
    # two made spectra with silicon; only the second has an oxygen peak
    bare = _spectrum(stored[0], [(e_si, 4e5)], "Si only")
    both = _spectrum(stored[0], [(e_si, 4e5), (e_o, 3e5)], "Si and O")
    for e in v.entries:
        e.visible = False
    v.add_spectra([bare, both])
    win.elements.set([SI, O])
    win.jobs.wait()
    settle(app)
    t = v.net
    col = {t.horizontalHeaderItem(c).text().split()[0]: c for c in range(1, t.columnCount())}
    row = {t.item(r, 0).text(): r for r in range(t.rowCount())}
    cell = t.item(row["Si only"], col["O"])
    assert fitnet.fit(bare, fitnet.display_families([SI, O], bare.hv_kv)).no_peak == [(O, "K")]
    assert cell.text().startswith("no peak") and "0 ±" not in cell.text() and "no peak at the line" in cell.toolTip()
    assert "±" in t.item(row["Si and O"], col["O"]).text() and "no peak" not in t.item(row["Si and O"], col["O"]).text()
    # oxygen: one spectrum has no peak, the stored ones are unticked: no pair left to compare
    last = row["Largest difference"]
    assert t.item(last, col["O"]).text() == "—"
    assert t.item(last, col["Si"]).text().endswith("σ")  # silicon is fitted in both made spectra
    assert all(lab not in t.item(last, col["Si"]).toolTip() for lab in (s.label for s in stored))  # unticked: left out


def test_an_auto_id_note_is_dropped_when_the_view_no_longer_shows_what_was_searched(app, win):
    from edspresso.core.autoid import AutoId
    v = _spectra_view(win, app, n=2)
    win.elements.set([SI, FE])
    win._auto_id_done(v.key(), AutoId(spectra=[e.label for e in v.entries]), v.auto_id_signature())
    settle(app)
    assert "Marked, not found" in win.elements_panel.auto_note.text()
    v.entries[1].visible = False  # the list changed: the result no longer speaks of what is shown
    v.context_changed.emit()
    settle(app)
    assert win.elements_panel.auto_note.isHidden() and v.key() not in win._auto_results
    assert v.auto_id_independent and len(v.auto_id_signature()) == 1


def test_beam_check_has_one_block_per_beam_energy_of_a_list(app, win):
    v = _spectra_view(win, app, n=2)
    sp = v.entries[0].spectrum
    v.add_spectra([dataclasses.replace(sp, hv_kv=sp.hv_kv + 10, label="hotter", source="x::hotter")])
    win.elements.set([SI])
    settle(app)
    assert v.beam_kevs() == [sp.hv_kv, sp.hv_kv + 10]
    win.act_beam.trigger()
    settle(app)
    dlg, t = _tool_table(win, "Beam energy check")
    kvs = [t.item(r, 0).text() for r in range(t.rowCount())]
    assert sorted(set(kvs), key=float) == [f"{sp.hv_kv:g}", f"{sp.hv_kv + 10:g}"]
    for r in range(t.rowCount()):  # U of each row is its own beam energy over the edge
        assert float(t.item(r, 4).text()) == pytest.approx(float(kvs[r]) / float(t.item(r, 3).text()), abs=0.02)
    dlg.close()


def test_show_the_lines_of_an_element_zooms_the_spectrum_on_them(app, win):
    v = _spectra_view(win, app, n=1)
    win.elements.set([SI])
    settle(app)
    es = [ln.energy_kev for ln in xlines.excited_lines(SE, v.beam_kev())]
    win.elements_panel.lines_requested.emit(SE)
    settle(app)
    lo, hi = v.plot.x_range()
    assert SE in win.elements.zs
    assert lo == pytest.approx(max(0.0, min(es) - 0.4), abs=1e-6) and hi == pytest.approx(max(es) + 0.4, abs=1e-6)
    assert "Show the lines of Se in the spectrum" in [a.text() for a in win.elements_panel.cell_menu(SE).actions()]


# ---------------------------------------------------------------- navigation, folders
def test_next_and_previous_analysis_walk_the_project_panel(app, win):
    win.open_file(SPECTRA)
    settle(app)
    p = win.projects[-1]
    ans = [a for _, _, a in p.iter_analyses()]
    nav = win.navigator
    nav.select(p, ans[0], open_now=True)
    settle(app)
    assert not nav.step(-1)  # the first one: nowhere to go
    assert len(ans) == 2
    assert nav.step(+1)
    settle(app)
    assert nav.node_of(nav.tree.currentItem())[1] is ans[1]
    assert win.current_view().key().endswith(ans[1].h5path)
    assert not nav.step(+1)  # the last one
    assert nav.step(-1) and nav.node_of(nav.tree.currentItem())[1] is ans[0]
    settle(app)
    assert win.current_view().key().endswith(ans[0].h5path)
    # from a field (not an analysis): the first analysis under it
    fld = next(f for _, f, a in p.iter_analyses() if a is ans[0])
    nav.select(p, fld, open_now=False)
    assert nav.step(+1) and nav.node_of(nav.tree.currentItem())[1] is ans[0]


def test_open_folder_opens_its_projects_and_not_its_subfolders(app, win, tmp_path):
    shutil.copy(SPECTRA, tmp_path / "b.edaxh5")
    shutil.copy(MAPS, tmp_path / "a.EDAXH5")
    (tmp_path / "notes.txt").write_text("not a project", encoding="utf-8")
    (tmp_path / "sub").mkdir()
    shutil.copy(SPECTRA, tmp_path / "sub" / "c.edaxh5")
    n0 = len(win.projects)
    assert win.open_folder(tmp_path) == 2
    settle(app)
    assert [p.path.name for p in win.projects[n0:]] == ["a.EDAXH5", "b.edaxh5"]
    empty = tmp_path / "empty"
    empty.mkdir()
    assert win.open_folder(empty) == 0 and "no .edaxh5 file" in win.statusBar().currentMessage()
    assert len(win.projects) == n0 + 2
    for p in list(win.projects[n0:]):  # copies in tmp_path: close them so the folder can be removed
        win.close_file(p)


def test_a_possible_element_of_auto_id_is_marked_by_its_link(app, win):
    from edspresso.core.autoid import AutoId
    _spectra_view(win, app, n=1)
    panel = win.elements_panel
    win.elements.set([SI])
    res = AutoId()
    res._hold(O, "O: a peak at 0.525 keV could be O Kα")
    res._hold(FE, "Fe: only its L line")
    panel.set_auto_result(res)
    note = panel.auto_note.text()
    assert "href='mark:8'" in note and "href='mark:26'" in note
    panel._auto_link("mark:8")
    settle(app)
    assert win.elements.zs == [SI, O]
    note = panel.auto_note.text()  # a marked one is no longer a link; the other still is
    assert "href='mark:8'" not in note and "href='mark:26'" in note
    win.act_undo_marks.trigger()
    assert win.elements.zs == [SI]
    panel.set_auto_result(None)
