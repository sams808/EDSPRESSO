"""Auto ID: the elements that explain the peaks of a spectrum, a map or a line scan.

Spectra are built from Gaussians of known area at xraylib energies, written out independently of the search (the
helpers of tests/test_peak_areas.py and tests/test_fit_families.py): what was put in must be found, with its counts,
and nothing else; what one peak cannot decide must be named as possible and left unmarked. The parts of a map and of
a line scan are checked against the stored data (every count in one part)."""

import dataclasses
import json

import numpy as np
import pytest
import xraylib as xrl

from edspresso.core import autoid, fitnet
from edspresso.io import open_project
from tests.test_fit_families import _family_peaks
from tests.test_gui_exports import MAPS, _open_maps, _spectra_view, app, settle, win  # noqa: F401  (fixtures)
from tests.test_peak_areas import _spectrum, template  # noqa: F401  (helper and fixture)

from PySide6.QtWidgets import QPlainTextEdit  # noqa: E402  (after test_gui_exports set the Qt platform)

B, C, O, NA, AL, SI, CA, TI, V, FE, ND, AU, BR = 5, 6, 8, 11, 13, 14, 20, 22, 23, 26, 60, 79, 35


def _ka(z):
    return xrl.LineEnergy(z, xrl.KA_LINE)


def _fam(template, z, area, family=None):
    beam = template.hv_kv
    return _family_peaks(z, family or fitnet.default_family(z, beam), beam, area)


def _glass(template):
    """[(energy, area)] of a silicate glass with iron, and the area put in per element."""
    areas = {O: 3.0e5, NA: 1.5e5, AL: 1.0e5, SI: 4.0e5, CA: 8.0e4, FE: 5.0e4}
    peaks = []
    for z, a in areas.items():
        peaks += _fam(template, z, a)
    return peaks, areas


def test_finds_what_was_put_in_with_its_counts_and_nothing_else(template):
    peaks, areas = _glass(template)
    r = autoid.identify(_spectrum(template, peaks, "glass"))
    assert r.zs == sorted(areas)
    for f in r.found:
        assert abs(f.net - areas[f.z]) < max(5 * f.sigma, 0.03 * areas[f.z]), (f.z, f.net, f.sigma)
        assert not f.given and f.where == "glass"
    assert r.left == [] and r.possible == [] and r.dropped == []
    # one peak, two readings: the K line is kept and the other reading is said
    al = next(d for d in r.doubts if "Al Kα kept" in d)
    assert "Br Lα" in al
    assert BR not in r.zs
    assert r.summary().startswith("found O, Na, Al, Si, Ca, Fe")
    json.dumps(r.record())  # the record is plain data
    text = r.report(marked=[SI, AU])
    assert "Marked before the search, not found by it" in text and "Au" in text.split("not found by it")[1]


def test_nothing_is_found_in_a_spectrum_without_peaks(template):
    r = autoid.identify(_spectrum(template, [], "continuum"))
    assert (r.zs, r.left, r.possible, r.doubts) == ([], [], [], [])
    assert r.summary() == "no new element found"


def test_a_line_below_the_limit_is_named_possible_not_marked(template):
    peaks, areas = _glass(template)
    r = autoid.identify(_spectrum(template, peaks + [(_ka(B), 2.0e4)], "glass with a peak at B K"))
    assert r.zs == sorted(areas)
    assert r.possible_zs == [B] and "B Kα possible" in r.possible[0]


def test_excess_at_a_line_of_a_found_element_is_not_a_new_element(template):
    ti = _fam(template, TI, 3.0e5)
    more_kb = [(xrl.LineEnergy(TI, xrl.KB_LINE), 2.0e4)]  # more Ti Kβ than the tabulated ratio: where V Kα lies
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5)] + ti + more_kb, "Ti, strong Kβ"))
    assert r.zs == [O, TI]
    assert r.possible_zs == [V] and "more Ti Kβ than fitted" in r.possible[0]
    # with its own Kβ, away from the titanium lines, vanadium is there
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5)] + ti + _fam(template, V, 1.5e5), "Ti and V"))
    assert r.zs == [O, TI, V]
    v = next(f for f in r.found if f.z == V)
    assert abs(v.net - 1.5e5) < max(5 * v.sigma, 0.03 * 1.5e5)


def test_a_small_peak_at_silicon_k_is_the_detector_and_a_large_one_is_silicon(template):
    base = [(_ka(O), 3.0e5)] + _fam(template, FE, 3.0e5)
    small = _spectrum(template, base + [(_ka(SI), 2.0e3)], "no silicon")
    assert 2.0e3 < autoid.SMALL_SI_SHARE * small.counts.sum()
    r = autoid.identify(small)
    assert r.zs == [O, FE]
    assert r.possible_zs == [SI] and "silicon line of the detector" in r.possible[0]
    r = autoid.identify(_spectrum(template, base + [(_ka(SI), 4.0e5)], "silicon"))
    assert r.zs == [O, SI, FE]


def test_an_element_needs_its_main_line(template):
    beam = template.hv_kv
    assert fitnet.default_family(FE, beam) == "K"  # Fe Kα is excited: its L line alone is not iron
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5), (xrl.LineEnergy(FE, xrl.LA_LINE), 5.0e4)], "0.7 keV"))
    assert FE not in r.zs
    # one L line of a family whose other lines are resolved and absent is not that element either
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5), (xrl.LineEnergy(ND, xrl.LA_LINE), 5.0e4)], "5.23 keV"))
    assert r.zs == [O]
    assert [round(e, 1) for e, _ in r.left] == [5.2]
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5)] + _fam(template, ND, 2.0e5), "Nd"))
    assert r.zs == [O, ND]


def test_given_elements_stay_and_are_not_reported_as_new(template):
    peaks, areas = _glass(template)
    r = autoid.identify(_spectrum(template, peaks, "glass"), given=[SI, AU])
    assert r.zs == sorted([*areas, AU])
    assert sorted(f.z for f in r.found if f.given) == [SI, AU]
    assert [f.z for f in r.new] == sorted(z for z in areas if z != SI)
    assert r.not_found([SI, AU, BR]) == [BR]


def test_a_part_adds_what_the_sum_did_not_show_and_says_where(template):
    peaks, areas = _glass(template)
    whole = _spectrum(template, peaks, "whole map")
    part = _spectrum(template, [(e, a / 16) for e, a in peaks] + _fam(template, TI, 2.0e4), "one block")
    other = _spectrum(template, [(e, a / 16) for e, a in peaks], "another block")
    seen = []
    r = autoid.identify_many([whole, other, part], progress=seen.append)
    assert r.zs == sorted([*areas, TI])
    where = {f.z: f.where for f in r.found}
    assert where[TI] == "one block" and all(where[z] == "whole map" for z in areas)
    assert r.spectra == ["whole map", "another block", "one block"]
    assert seen == [0.0, 1 / 3, 2 / 3]
    assert "[one block]" in r.report()
    # stopped before the first spectrum: nothing searched
    assert autoid.identify_many([whole, part], cancelled=lambda: True).spectra == []


def test_what_stays_possible_or_unexplained_in_every_part_is_said_once(template):
    peaks, _ = _glass(template)
    extra = [(_ka(B), 2.0e4), (xrl.LineEnergy(ND, xrl.LA_LINE), 5.0e4)]
    spectra = [_spectrum(template, peaks + extra, f"s{i}") for i in range(3)]
    r = autoid.identify_many(spectra)
    assert r.possible_z == [B] and len(r.possible) == 1 and r.possible[0].startswith("s0: ")
    assert [round(e, 1) for e, _ in r.left] == [5.2]


def test_spectra_of_their_own_are_searched_each_from_nothing(template):
    MO, S = 42, 16
    a = _spectrum(template, _fam(template, O, 3e5) + _fam(template, MO, 3e5), "sample A")
    b = _spectrum(template, _fam(template, O, 3e5) + _fam(template, S, 1e5), "sample B")
    assert autoid.identify(b).zs == [O, S]
    # as parts of one dataset, the Mo of A is taken as known in B and its L lines hide the S K of B: wrong for two
    # samples, which is why a list of spectra is searched with independent=True
    res = autoid.identify_many([a, b], independent=True)
    assert res.zs == [O, S, MO] and res.independent
    by_z = {f.z: f for f in res.found}
    assert by_z[MO].where == "sample A" and by_z[S].where == "sample B"
    assert by_z[O].where == "sample A; sample B"  # found in both: said, with its strongest detection
    assert "each on its own" in res.report().splitlines()[0] and "then its parts" not in res.report()
    assert "[sample B]" in next(ln for ln in res.report().splitlines() if ln.strip().startswith("S "))
    one = autoid.identify_many([b], independent=True)  # a single spectrum: nothing to say about parts
    assert one.zs == [O, S] and not one.independent
    # a given element stays given in every spectrum and is not judged
    res = autoid.identify_many([a, b], given=[AU], independent=True)
    assert AU in res.zs and next(f for f in res.found if f.z == AU).given


def test_a_beta_line_alone_names_its_element_only_when_the_alpha_line_can_be_hidden(template):
    beam = template.hv_kv
    W = 74
    e_mb = xrl.LineEnergy(W, xrl.MB_LINE)
    half_kev = autoid.fwhm_ev(template, e_mb) / 2000
    e_ma = next(ln.energy_kev for ln in autoid.xlines.excited_lines(W, beam) if ln.family == "M" and ln.rank == 1)
    assert e_ma < e_mb - half_kev  # W Mα is outside the window of a peak at W Mβ
    # a beta line has no peak without its alpha line: W is not a candidate for a peak at its Mβ line
    assert W not in {c.z for c in autoid._candidates(template, e_mb, beam, [])}
    assert {c.z: c for c in autoid._candidates(template, e_ma, beam, [])}[W].line.label == "Mα"
    # with silicon found, W Mα can sit under Si Kα: W is then named for the peak at its beta line, with the reason
    assert autoid._beta_only(template, e_mb, beam, [], set()) == []
    named = autoid._beta_only(template, e_mb, beam, [SI], set())
    c, alpha, hiding = next(t for t in named if t[0].z == W)
    assert c.line.label == "Mβ" and alpha.label == "Mα" and hiding.startswith("Si")
    assert W not in {t[0].z for t in autoid._beta_only(template, e_mb, beam, [SI], {W})}  # already offered: not twice


def test_an_element_whose_main_line_is_off_the_axis_is_possible_not_marked(template):
    n = 1024  # a 10.23 keV axis at 30 kV: Br Kα (11.9 keV), the line bromine is judged on at 30 kV, is not acquired
    short = dataclasses.replace(template, counts=template.counts[:n], energy_kev=template.energy_kev[:n], hv_kv=30.0)
    assert fitnet.default_family(BR, 30.0) == "K" and _ka(BR) > float(short.energy_kev[-1])
    sp = _spectrum(short, _fam(short, O, 3e5) + _fam(short, SI, 4e5) + _fam(short, BR, 2e5, "L"), "Br L only")
    res = autoid.identify(sp)
    assert O in res.zs and SI in res.zs and BR not in res.zs
    told = " ".join(res.possible + res.doubts)
    assert "Br" in told and "outside the acquired" in told  # named, with the reason
    if AL in res.zs:  # Al Kα sits on Br Lα: kept only with the doubt written
        assert any("Br" in d for d in res.doubts)
    # the whole axis and the K lines: bromine is found
    full = dataclasses.replace(template, hv_kv=30.0)
    sp = _spectrum(full, _fam(full, O, 3e5) + _fam(full, SI, 4e5) + _fam(full, BR, 2e5, "L")
                   + _fam(full, BR, 1e5, "K"), "Br full axis")
    assert BR in autoid.identify(sp).zs


def test_a_beam_energy_that_is_not_recorded_is_said(template):
    blind = dataclasses.replace(template, hv_kv=0.0)
    sp = _spectrum(blind, _fam(template, O, 3e5) + _fam(template, SI, 4e5), "no kV")
    res = autoid.identify(sp)
    assert any("beam energy is not recorded" in d for d in res.doubts)
    assert "beam energy is not recorded" in res.report()
    assert not any("beam energy" in d for d in autoid.identify(_spectrum(template, _fam(template, SI, 4e5), "kV")).doubts)


@pytest.fixture(scope="module")
def maps():
    p = open_project(MAPS)
    ans = [a for _, _, a in p.iter_analyses() if a.spectrum is not None]
    yield next(a for a in ans if a.is_map), next(a for a in ans if a.is_line)
    p.close()


def test_the_parts_of_a_map_hold_every_count_once(maps, monkeypatch):
    an, _ = maps
    m = an.map_data
    assert autoid.map_spectra(an) == []  # too few counts in this map for parts of PART_MIN_COUNTS
    monkeypatch.setattr(autoid, "PART_MIN_COUNTS", 100.0)
    parts = autoid.map_spectra(an)
    assert 1 < len(parts) <= 2 * autoid.MAP_PARTS
    total = np.sum([sp.counts for sp in parts], axis=0)
    assert np.array_equal(total, m.sum_spectrum_from_cube())
    n_px = 0
    for sp in parts:
        assert np.array_equal(sp.energy_kev, m.energy_kev) and sp.hv_kv == an.spectrum.hv_kv
        assert sp.label.startswith(an.label + ", rows ")
        n_px += round(sp.live_time_s / (m.dwell_us * 1e-6 * m.n_frames))
    assert n_px == m.n_lines * m.n_points


def test_the_parts_of_a_line_scan_hold_every_point_once(maps, monkeypatch):
    _, an = maps
    ln = an.line_data
    parts = autoid.line_spectra(an)
    assert len(parts) == autoid.LINE_PARTS
    assert np.array_equal(np.sum([sp.counts for sp in parts], axis=0), np.asarray(ln.spectra, dtype=np.int64).sum(axis=0))
    assert round(sum(sp.live_time_s for sp in parts) / ln.dwell_s) == ln.n_points
    assert parts[0].label.startswith(an.label + ", points 0–")
    # a line with too few counts for two stretches is searched as its sum only
    monkeypatch.setattr(autoid, "PART_MIN_COUNTS", float(np.sum(ln.spectra)))
    assert autoid.line_spectra(an) == []


# ------------------------------------------------------------------------------------------------ the button
def test_auto_id_button_marks_what_the_search_finds_and_unmarks_nothing(app, win):
    panel = win.elements_panel
    assert not panel.auto_button.isEnabled() and panel.auto_button.toolTip().startswith("Not available")
    assert not win.act_auto_id.isEnabled()
    v = _spectra_view(win, app, n=1)
    assert panel.auto_button.isEnabled() and win.act_auto_id.isEnabled()
    assert panel.auto_note.isHidden()
    sp = v.entries[0].spectrum
    expected = autoid.identify(sp)  # the search itself is checked above: here, what the window does with it
    assert expected.zs and AU not in expected.zs
    win.elements.set([AU])  # a mark the search will not find: it must stay
    panel.auto_button.click()
    win.jobs.wait(60)
    settle(app)
    assert win.elements.zs == [AU] + expected.zs
    assert not panel.auto_note.isHidden()
    note = panel.auto_note.text()
    assert "Auto ID found" in note and "Marked, not found: Au" in note and "href='report'" in note
    assert panel.auto_not_found() == [AU]
    # the link unmarks what was not found and only that; the note follows the marks
    panel._auto_link("unmark")
    settle(app)
    assert win.elements.zs == expected.zs
    assert "not found" not in panel.auto_note.text()
    # the report: a window of its own that does not block the app
    n = len(win._tool_windows)
    panel._auto_link("report")
    settle(app)
    dlg = win._tool_windows[-1]
    assert len(win._tool_windows) == n + 1 and not dlg.isModal() and dlg.isVisible()
    text = dlg.findChild(QPlainTextEdit, "auto_id_report").toPlainText()
    assert text.startswith("Auto ID: 1 spectrum searched") and "Method" in text
    for f in expected.found:
        assert f.line in text
    dlg.close()
    # closing the tab forgets the result
    win.close_tab(win.docs.indexOf(v))
    settle(app)
    assert win._auto_results == {} and panel.auto_note.isHidden() and not panel.auto_button.isEnabled()


def test_auto_id_searches_a_line_scan_in_parts_and_a_field_not_at_all(app, win):
    from edspresso.io.elements import symbol
    p, man, lan = _open_maps(win, app)
    lv = win.open_node(p, lan, pin=True)
    settle(app)
    assert win.elements_panel.auto_button.isEnabled()
    win.act_auto_id.trigger()
    win.jobs.wait(120)
    settle(app)
    res = win._auto_result_of(lv)
    assert len(res.spectra) == 1 + autoid.LINE_PARTS and res.spectra[0] == lan.spectrum.label
    assert set(res.zs) <= set(win.elements.zs)
    assert all(symbol(z) in win.elements_panel.auto_note.text() for z in res.zs)
    # a map with too few counts for parts: its sum spectrum alone
    mv = win.open_node(p, man, pin=True)
    settle(app)
    assert win.elements_panel.auto_note.isHidden()  # the note is the active view's
    win.auto_id()
    win.jobs.wait(120)
    settle(app)
    assert win._auto_result_of(mv).spectra == [man.spectrum.label]
    assert not win.elements_panel.auto_note.isHidden()
    # a field (an image, no spectrum of its own): nothing to search
    fld = next(f for _, f in p.iter_fields())
    win.open_node(p, fld, pin=True)
    settle(app)
    assert not win.elements_panel.auto_button.isEnabled() and not win.act_auto_id.isEnabled()
    win.jobs.wait(120)
    win.auto_id()  # asked anyway (shortcut): a message, no job
    assert not any(k.startswith("autoid:") for k in win.jobs._jobs)
    assert "Auto ID" in win.statusBar().currentMessage()
