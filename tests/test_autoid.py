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


# ---------------------------------------------------------------- what the search says beyond its list
S, MO, ZR = 16, 42, 40


def _alpha(peaks, z):
    """Counts put in the K alpha line of an element: the entry of `peaks` at its energy."""
    return next(a for e, a in peaks if abs(e - _ka(z)) < 1e-6)


def _escape_share(e_kev):
    """Escape counts per count left in the parent peak, written out here from the xraylib data."""
    from math import log
    mu, mu_k = xrl.CS_Total(SI, e_kev), xrl.CS_Total(SI, _ka(SI))
    k = (xrl.FluorYield(SI, xrl.K_SHELL) * xrl.RadRate(SI, xrl.KA_LINE) * (1 - 1 / xrl.JumpFactor(SI, xrl.K_SHELL))
         / 2 * (1 - mu_k / mu * log(1 + mu / mu_k)))
    return k / (1 - k)


def test_a_peak_three_widths_below_a_strong_one_is_a_peak_not_its_tail(template):
    """Al Kα at 7 % of a Si Kα three detector widths above it (a map acquired at a coarse resolution): read as
    the tail of Si Kα by one fraction for the whole reach. A residual of 1 % at that distance stays a flank."""
    coarse = dataclasses.replace(template, resolution_ev=140.0)
    w = np.sqrt(140.0 ** 2 + 2.5 * (1000 * _ka(AL) - 5898.75)) / 1000
    assert autoid.NEAR_FWHM * w < _ka(SI) - _ka(AL) <= autoid.NEIGHBOUR_FWHM * w  # in the far part of the reach
    base = [(_ka(O), 1.3e6)] + _fam(coarse, SI, 1.3e6)
    r = autoid.identify(_spectrum(coarse, base + _fam(coarse, AL, 0.07 * 1.3e6), "Al below Si"))
    assert r.zs == [O, AL, SI]
    al = next(f for f in r.found if f.z == AL)
    assert abs(al.net - 0.07 * 1.3e6) < max(5 * al.sigma, 0.03 * 0.07 * 1.3e6)
    r = autoid.identify(_spectrum(coarse, base + _fam(coarse, AL, 0.01 * 1.3e6), "1 % below Si"))
    assert r.zs == [O, SI]


def test_an_escape_peak_is_calculated_and_is_not_an_element(template):
    ti = _fam(template, TI, 3.0e6)
    n_ka = _alpha(ti, TI)
    e_esc = _ka(TI) - _ka(SI)
    put = n_ka * _escape_share(_ka(TI))
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5)] + ti + [(e_esc, put)], "Ti with its escape peak"))
    assert r.zs == [O, TI] and r.left == [] and r.possible == []
    esc = next(a for a in r.artefacts if a.label == "Ti Kα esc")
    assert esc.kind == "escape" and esc.free and abs(esc.energy_kev - e_esc) < 0.003  # Kα1 against the mean Kα
    assert esc.calculated == pytest.approx(put, rel=0.02)  # from the fitted Ti Kα, not from what was put in
    assert abs(esc.seen - put) < max(5 * esc.sigma, 0.05 * put), (esc.seen, esc.sigma, put)
    assert "Ti Kα esc" in r.report() and "calculated" in r.report()
    assert r.record()["escape_and_sum_peaks"][0]["calculated_counts"] == pytest.approx(put, rel=0.02)
    # five times the calculated size is not the escape peak: the peak is not swallowed
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5)] + ti + [(e_esc, 5 * put)], "more than an escape"))
    said = [e for e, _ in r.left] + [p.energy_kev for p in r.small] + [f.energy_kev for f in r.found if f.z not in (O, TI)]
    assert any(abs(e - e_esc) < 0.06 for e in said) or r.possible, r.report()


def _piled(template, tau_ns, live_s, si_x2=1.0):
    """O, Al and Si with the sum peak of every pair of their alpha lines for one pulse-pair time (written out:
    k tau N_a N_b / T, k = 1 for a line with itself, 2 for two lines); si_x2 scales Si Kα ×2. Returns the spectrum
    and {label: (energy, counts put in)}."""
    al, si = _fam(template, AL, 1.0e6), _fam(template, SI, 1.0e6)
    n = {"O Kα": (_ka(O), 3.0e5), "Al Kα": (_ka(AL), _alpha(al, AL)), "Si Kα": (_ka(SI), _alpha(si, SI))}
    t = 1e-9 * tau_ns / live_s
    names = list(n)
    sums = {}
    for i, a in enumerate(names):
        for b in names[i:]:
            label = f"{a} ×2" if a == b else f"{a} + {b}"
            sums[label] = (n[a][0] + n[b][0], (1 if a == b else 2) * t * n[a][1] * n[b][1])
    e, c = sums["Si Kα ×2"]
    sums["Si Kα ×2"] = (e, si_x2 * c)
    sp = _spectrum(template, [n["O Kα"]] + al + si + list(sums.values()), f"piled {tau_ns:g} ns x{si_x2:g}")
    return dataclasses.replace(sp, live_time_s=live_s), sums


def test_sum_peaks_need_one_pair_time_and_one_that_needs_more_is_said(template):
    sp, sums = _piled(template, 200.0, 50.0)
    r = autoid.identify(sp)
    assert r.zs == [O, AL, SI] and r.left == [] and r.possible == []
    seen = {a.label: a for a in r.artefacts if a.kind == "sum"}
    assert {"Al Kα ×2", "Al Kα + Si Kα", "Si Kα ×2"} <= set(seen) <= set(sums)
    for label, a in seen.items():
        e, put = sums[label]
        assert abs(a.energy_kev - e) < 0.005 and abs(a.seen - put) < max(5 * a.sigma, 0.05 * put), (label, a.seen, put)
        assert a.pair_time_ns == pytest.approx(200.0, rel=0.1), label  # the time that was put in
        assert not a.too_large
    assert 200.0 <= r.pair_max_ns < 300.0  # the bound: what is seen at the pairs, plus the noise
    assert "at most" in r.report()
    # the same spectrum with a peak three times too large at Si Kα ×2: the other pairs say it is not (only) a sum
    sp, _ = _piled(template, 100.0, 50.0, si_x2=6.0)
    r = autoid.identify(sp)
    big = next(a for a in r.artefacts if a.label == "Si Kα ×2")
    assert big.pair_time_ns == pytest.approx(600.0, rel=0.08) and big.too_large
    assert not next(a for a in r.artefacts if a.label == "Al Kα + Si Kα").too_large
    assert "not a sum peak, or not only" in r.report()
    # no live time recorded: no time is given, and nothing is said to be too large
    r = autoid.identify(dataclasses.replace(sp, live_time_s=0.0))
    assert r.pair_max_ns is None and all(a.pair_time_ns is None and not a.too_large for a in r.artefacts)


def test_a_small_peak_is_named_and_not_searched(template):
    peaks, areas = _glass(template)
    peaks = [(e, 3 * a) for e, a in peaks]  # enough counts for a peak of 0.05 % of them to stand out of the noise
    sp = _spectrum(template, peaks + [(_ka(TI), 1700.0)], "glass with a trace of Ti")
    assert 1700.0 < autoid.MIN_SHARE * sp.counts.sum()
    r = autoid.identify(sp)
    assert r.zs == sorted(areas)
    small = [p for p in r.small if abs(p.energy_kev - _ka(TI)) < 0.03]
    assert len(small) == 1 and small[0].could_be[0] == "Ti Kα" and small[0].significance >= autoid.PEAK_SIGMA
    assert "Small peaks, not searched" in r.report() and "Ti Kα" in r.report().split("Small peaks")[1]
    # found in a part of the same dataset, it is an element and no longer a small peak
    part = _spectrum(template, [(_ka(O), 3.0e4)] + _fam(template, TI, 4.0e4), "one block")
    both = autoid.identify_many([sp, part])
    assert TI in both.zs and not [p for p in both.small if abs(p.energy_kev - _ka(TI)) < 0.03]


def test_an_element_detected_below_the_clear_level_is_listed_to_check(template):
    weak = 1800.0
    sp = _spectrum(template, [(_ka(O), 3.0e4)] + _fam(template, SI, 2.0e5) + _fam(template, TI, weak), "a little Ti")
    r = autoid.identify(sp)
    assert r.zs == [O, SI, TI]
    ti = next(f for f in r.found if f.z == TI)
    assert autoid.ID_MIN_SIGMA <= ti.significance < autoid.CHECK_SIGMA
    assert [f.z for f in r.to_check] == [TI] and [f.z for f in r.clear] == [O, SI]
    assert ti.tags == [f"{ti.significance:.0f} σ"] and "sigma" in ti.checks[0]
    assert f"to check: Ti ({ti.significance:.0f} σ)" in r.summary()
    lines = r.report().splitlines()
    assert lines[2] == "Clear:    O, Si" and lines[3].startswith("To check: Ti (")
    assert r.record()["found"][2]["to_check"] == ti.checks
    # every element clear: no such lines
    peaks, _ = _glass(template)
    r = autoid.identify(_spectrum(template, peaks, "glass"))
    assert r.to_check == [] and "To check" not in r.report() and "to check" not in r.summary()


def test_a_peak_another_element_fits_better_is_said_with_the_element_kept(template):
    """Sulfur and molybdenum in one peak (Mo K is not excited: Mo has its L lines only). The search keeps the K
    line of sulfur, the simpler reading, and says that Mo Lα fits the peak better. Molybdenum alone is found as
    molybdenum."""
    assert fitnet.default_family(MO, template.hv_kv) == "L"
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5)] + _fam(template, MO, 3.0e5), "molybdenum"))
    assert MO in r.zs and S not in r.zs
    mix = [(_ka(O), 3.0e5)] + _fam(template, MO, 1.8e5) + _fam(template, S, 1.2e5)
    r = autoid.identify(_spectrum(template, mix, "sulfur and molybdenum"))
    assert S in r.zs and MO not in r.zs
    s = next(f for f in r.found if f.z == S)
    assert s.tags == ["or Mo"] and "Mo Lα fits the peak better" in s.checks[0]
    assert S in [f.z for f in r.to_check]
    # sulfur itself: S Kα fits best, nothing to check
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5)] + _fam(template, S, 3.0e5), "sulfur"))
    s = next(f for f in r.found if f.z == S)
    assert s.checks == [] and r.to_check == []


def _piled_oxide(template, tau_ns, live_s, n_na=0.0):
    """O Kα, the Si K lines and, when asked, Na Kα, with the sum peak of every pair of alpha lines for a pulse-pair
    time (k tau N_a N_b / T, k = 1 for a line with itself, 2 for two lines). O Kα ×2 falls on Na Kα."""
    si = _fam(template, SI, 1.0e6)
    n = {O: 3.0e6, SI: _alpha(si, SI)} | ({NA: n_na} if n_na else {})
    t, zs = 1e-9 * tau_ns / live_s, list(n)
    sums = [(_ka(a) + _ka(b), (1 if a == b else 2) * t * n[a] * n[b]) for i, a in enumerate(zs) for b in zs[i:]]
    lines = [(_ka(O), n[O])] + si + ([(_ka(NA), n_na)] if n_na else [])
    sp = _spectrum(template, lines + sums, f"piled oxide {tau_ns:g} ns")
    return dataclasses.replace(sp, live_time_s=live_s)


def test_a_line_that_can_be_the_sum_peak_of_two_others_is_listed_to_check(template):
    """No sodium: the peak at Na Kα is O Kα ×2. The pairs of "Na" say nothing about the pair time (nothing stands
    at them because Na is not there), so the bound comes from Si Kα ×2 alone and allows all of the peak."""
    assert abs(2 * _ka(O) - _ka(NA)) < 0.01
    r = autoid.identify(_piled_oxide(template, 800.0, 50.0))
    assert [f.z for f in r.clear] == [O, SI] and [f.z for f in r.to_check] == [NA]
    na = next(f for f in r.found if f.z == NA)
    assert na.tags == ["sum peak?"] and "O Kα ×2" in na.checks[0] and "up to 100 %" in na.checks[0]
    assert 800.0 <= r.pair_max_ns < 900.0  # the time put in, plus the noise at Si Kα ×2
    assert "To check: Na (sum peak?)" in r.report()
    # no live time: the size a sum peak can have is not known, and that is said, not passed over
    r = autoid.identify(dataclasses.replace(_piled_oxide(template, 800.0, 50.0), live_time_s=0.0))
    na = next(f for f in r.found if f.z == NA)
    assert r.no_live_time and na.tags == ["sum peak?"] and "live time is not recorded" in na.checks[0]
    # real sodium eight times the sum peak under it: clear (the bound allows about an eighth of its peak)
    r = autoid.identify(_piled_oxide(template, 100.0, 50.0, n_na=1.5e5))
    assert [f.z for f in r.clear] == [O, NA, SI] and r.to_check == []
    assert 100.0 <= r.pair_max_ns < 130.0  # with the pairs of sodium, now a line known to be real


def test_the_pair_time_bound_does_not_read_a_misfit_as_no_counts(template):
    """Where the fit overshoots (here a dip put in by hand at Si Kα ×2) nothing can be read: the place gives no
    bound. Taken as "no counts", it bounded the pair time far below the time of the real sum peaks."""
    sp, sums = _piled(template, 200.0, 50.0)
    e_dip, put = sums["Si Kα ×2"]
    hole = _spectrum(template, [(e_dip, 1.6 * put)], "d").counts - _spectrum(template, [], "d0").counts
    dip = sp.counts - hole  # the sum peak taken out 1.6 times: a dip of 0.6 times its counts
    assert dip.min() > 0
    r = autoid.identify(dataclasses.replace(sp, counts=dip))
    seen = {a.label: a for a in r.artefacts if a.kind == "sum"}
    assert "Al Kα ×2" in seen and not any(a.too_large for a in seen.values())
    assert r.pair_max_ns >= 200.0


def test_a_peak_just_beyond_the_near_reach_of_a_strong_line_is_a_peak(template):
    """2.15 detector widths below Fe Kα: beyond NEAR_FWHM, where the fraction of a flank is REL_NEIGHBOUR_FAR. The
    rising side of Fe Kα inside the near window was taken for a line centred there, and 8 % passed as a flank."""
    fe = _fam(template, FE, 1.5e6)
    n = _alpha(fe, FE)
    w = np.sqrt(template.resolution_ev ** 2 + 2.5 * (1000 * _ka(FE) - 5898.75)) / 1000
    e_odd = _ka(FE) - 2.15 * w
    assert autoid.NEAR_FWHM < 2.15 < autoid.NEIGHBOUR_FWHM and autoid.REL_NEIGHBOUR_FAR < 0.08 < autoid.REL_NEIGHBOUR_TAIL
    base = [(_ka(O), 3.0e5)] + _fam(template, SI, 4.0e5) + fe
    r = autoid.identify(_spectrum(template, base + [(e_odd, 0.08 * n)], "8 % below Fe"))
    said = [e for e, _ in r.left] + [f.energy_kev for f in r.found if f.z not in (O, SI, FE)]
    assert any(abs(e - e_odd) < 0.04 for e in said) or r.possible, r.report()
    r = autoid.identify(_spectrum(template, base + [(e_odd, 0.01 * n)], "1 % below Fe"))
    assert r.zs == [O, SI, FE] and r.left == [] and r.possible == []


def test_a_peak_nothing_explains_is_listed_and_a_residual_at_a_found_line_is_said_apart(template):
    """Between MIN_SHARE and the share the Composition tab flags from, a searched peak with no element was in no
    list. A residual at a line of a found element is not counted as a peak (line ratios are not exact) and is said
    once, in its own part of the report."""
    peaks = [(e, 3 * a) for e, a in _glass(template)[0]]
    total = float(_spectrum(template, peaks, "g").counts.sum())
    area = 0.0014 * total
    from edspresso.core import composition
    assert autoid.MIN_SHARE < area / total < composition.UNEXPLAINED_MIN_SHARE
    for e_odd in (3.95, 6.75):
        r = autoid.identify(_spectrum(template, peaks + [(e_odd, area)], f"odd {e_odd}"))
        assert r.zs == [O, NA, AL, SI, CA, FE]
        assert [round(e, 1) for e, _ in r.left] == [round(e_odd, 1)], (e_odd, r.left)
        assert "Peaks nothing explains" in r.report() and r.unread == []
    kb = xrl.LineEnergy(FE, xrl.KB_LINE)
    r = autoid.identify(_spectrum(template, peaks + [(kb + 0.04, area)], "beside Fe Kβ"))
    assert r.zs == [O, NA, AL, SI, CA, FE] and r.left == []
    assert [(round(e, 1), name) for e, name, _ in r.unread] == [(round(kb + 0.04, 1), "Fe Kβ")]
    assert "not counted as a peak" in r.report() and "Fe Kβ" in r.report()
    assert r.record()["residual_not_read"]


def test_a_peak_larger_than_an_escape_peak_at_its_place_is_said(template):
    """Three times the calculated escape peak: above ESCAPE_MARGIN, so not the escape peak alone. The cap was
    compared with the filtered height and reached up to five times."""
    ti = _fam(template, TI, 3.0e6)
    e_esc, put = _ka(TI) - _ka(SI), _alpha(ti, TI) * _escape_share(_ka(TI))
    assert autoid.ESCAPE_MARGIN < 3
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5)] + ti + [(e_esc, 3 * put)], "three escapes"))
    esc = next(a for a in r.artefacts if a.label == "Ti Kα esc")
    assert esc.more_than_escape and "more than an escape peak" in r.report()
    said = [e for e, _ in r.left] + [f.energy_kev for f in r.found if f.z not in (O, TI)]
    assert any(abs(e - e_esc) < 0.06 for e in said) or r.possible, r.report()
    r = autoid.identify(_spectrum(template, [(_ka(O), 3.0e5)] + ti + [(e_esc, put)], "one escape"))
    assert not next(a for a in r.artefacts if a.label == "Ti Kα esc").more_than_escape and r.left == []


def test_a_line_beside_a_sum_peak_place_is_an_element_not_that_sum_peak(template):
    """Sulfur Kα stands half a detector width above O Kα + Si Kα. What a small sulfur peak reads AT the sum place
    is within what a sum peak can hold, but it reads clearly more at its own position: centred beside the place,
    so searched and found. Without that, it was set aside as the sum peak and sulfur was not found."""
    peaks, _ = _glass(template)
    e_sum = _ka(O) + _ka(SI)
    w = np.sqrt(template.resolution_ev ** 2 + 2.5 * (1000 * e_sum - 5898.75)) / 1000
    assert 0.3 * w < _ka(S) - e_sum < 0.6 * w
    put = 5000.0
    assert put < autoid.ARTEFACT_MAX_SHARE * min(_alpha(peaks, O), _alpha(peaks, SI))  # all of it under the cap
    r = autoid.identify(_spectrum(template, peaks + _fam(template, S, put), "glass with a little S"))
    assert r.zs == [O, NA, AL, SI, S, CA, FE] and r.left == []
    s = next(f for f in r.found if f.z == S)
    assert abs(s.net - put) < max(5 * s.sigma, 0.05 * put), (s.net, s.sigma)
    assert not [a for a in r.artefacts if a.label == "O Kα + Si Kα"]


def test_spectra_of_their_own_keep_the_checks_of_each(template):
    """S with Mo in one sample, S alone and stronger in the other: the merged entry is the stronger detection, and
    it still says that Mo fits the peak better in the first sample."""
    a = _spectrum(template, [(_ka(O), 3.0e5)] + _fam(template, MO, 1.8e5) + _fam(template, S, 1.2e5), "sample A")
    b = _spectrum(template, [(_ka(O), 3.0e5)] + _fam(template, S, 6.0e5), "sample B")
    for order in ([a, b], [b, a]):
        res = autoid.identify_many(order, independent=True)
        s = next(f for f in res.found if f.z == S)
        assert "or Mo" in s.tags and S in [f.z for f in res.to_check]
        assert any(c.startswith("sample A: ") and "Mo Lα fits the peak better" in c for c in s.checks)
        assert res.pair_max_ns is None  # two samples: no pair time of one holds for the other


def test_escape_and_sum_peaks_are_labelled_in_the_spectra_and_in_the_figure(app, win, template):
    from matplotlib.figure import Figure
    from PySide6.QtWidgets import QMenu

    from edspresso.core import identify
    from edspresso.gui import plotkit
    from edspresso.gui.elements_panel import ROLE_KEY
    from edspresso.plot.spectrum import SpectrumPlotOptions, draw_spectra
    v = _spectra_view(win, app, n=1)
    panel, els = win.elements_panel, win.elements
    beam = v.beam_kev()
    els.set([SI])
    settle(app)
    x2 = next(a for a in identify.sum_peaks([SI], beam) if a.label == "Si Kα ×2")
    assert els.labels == [] and not [m for m in v.plot._markers if m[2] == x2.label]
    # the row of the peak in Identify a peak: a click labels it in every spectrum, a second one removes the label
    v.peak_clicked.emit(x2.energy_kev)
    settle(app)
    row = next(panel.peaks.item(i) for i in range(panel.peaks.count()) if panel.peaks.item(i).data(ROLE_KEY) == x2.key)
    assert row.text().startswith("◇ Si Kα ×2")
    panel._peak_clicked(row)
    settle(app)
    assert els.labels == [x2.key] and els.label_markers(beam) == [(x2.energy_kev, "Si Kα ×2", SI)]
    drawn = [m for m in v.plot._markers if m[2] == x2.label]
    assert len(drawn) == 1 and drawn[0][0] == pytest.approx(x2.energy_kev) and drawn[0][4] == "dot"
    row = next(panel.peaks.item(i) for i in range(panel.peaks.count()) if panel.peaks.item(i).data(ROLE_KEY) == x2.key)
    assert row.text().startswith("◆ Si Kα ×2") and "labelled" in row.text()
    assert els.label_markers(1.0) == []  # Si K is not excited at 1 kV: no such peak there
    # the label stays when the lines are redrawn, and goes into the exported figure
    req = v.figure_request() if hasattr(v, "figure_request") else None
    sp = v.entries[0].spectrum
    fig = Figure(figsize=(6, 3))
    rec = draw_spectra(fig, [sp], SpectrumPlotOptions(elements=[SI], peak_labels=els.label_markers(beam)))
    assert [lb["energy_kev"] for lb in rec["labels"] if lb["text"] == "Si Kα ×2"] == [pytest.approx(x2.energy_kev)]
    rec = draw_spectra(Figure(figsize=(6, 3)), [sp], SpectrumPlotOptions(elements=[SI]))
    assert not [lb for lb in rec["labels"] if lb["text"] == "Si Kα ×2"]
    del req
    # right-click on the spectrum: the peaks near the click, ticked when labelled; one entry removes every label
    menu = QMenu()
    sub = plotkit.add_label_menu(menu, els, sp, x2.energy_kev)
    acts = {a.text().split("   ")[0]: a for a in sub.actions() if not a.isSeparator()}
    assert acts["Si Kα ×2"].isChecked() and acts["Remove every label (1)"].isEnabled()
    acts["Si Kα ×2"].trigger()
    settle(app)
    assert els.labels == [] and not [m for m in v.plot._markers if m[2] == x2.label]
    menu2 = QMenu()
    sub = plotkit.add_label_menu(menu2, els, sp, 12.0)  # nothing of silicon there
    assert [a.isEnabled() for a in sub.actions() if not a.isSeparator()] == [False, False]
    # the Auto ID note: the peaks its result lists, labelled and unlabelled by one link each
    sp2, _ = _piled(template, 200.0, 50.0)
    res = autoid.identify(sp2)
    keys = list(dict.fromkeys(a.key for a in res.artefacts))
    assert len(keys) >= 3
    panel.set_auto_result(res)
    assert f"{len(keys)} escape or sum peaks" in panel.auto_note.text() and "href='label'" in panel.auto_note.text()
    panel._auto_link("label")
    settle(app)
    assert els.labels == keys and "href='unlabel'" in panel.auto_note.text()
    panel._options_menu().aboutToShow.emit()
    assert panel.act_clear_labels.isEnabled()
    panel._auto_link("unlabel")
    settle(app)
    assert els.labels == [] and "href='label'" in panel.auto_note.text()
    panel.set_auto_result(None)


def test_the_auto_id_note_names_what_to_check(app, win, template):
    _spectra_view(win, app, n=1)
    panel = win.elements_panel
    sp = _spectrum(template, [(_ka(O), 3.0e4)] + _fam(template, SI, 2.0e5) + _fam(template, TI, 1800.0), "a little Ti")
    res = autoid.identify(sp)
    panel.set_auto_result(res)
    ti = next(f for f in res.found if f.z == TI)
    note = panel.auto_note.text()
    assert "Auto ID found O, Si, Ti." in note and f"To check: Ti ({ti.significance:.0f} σ)." in note
    assert ti.checks[0] in panel.auto_note.toolTip()
    panel.set_auto_result(None)
