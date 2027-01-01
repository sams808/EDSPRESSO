"""Element maps from the peak fit of the whole-map spectrum (`maptools.fit_layers`; map view > Display > Element
maps): against the counts put in each phase of a simulated map, the lines the fit cannot tell apart (two elements
on one peak, in the fixture), and the map view (the three kinds of element maps, the note, the switch made by the
RGB suggestions)."""

import dataclasses

import numpy as np
import pytest

from edspresso.core import fitnet, maptools
from edspresso.gui.views import map as map_view
from edspresso.io import open_project
from tests.test_calculated_bse import AL, CA, FE, NA, SI, _simulated_map
from tests.test_gui_exports import MAPS
from tests.test_gui_views import _map_view, app, settle, win  # noqa: F401  (fixtures)

HE, F, BR = 2, 9, 35


def test_the_maps_of_the_fit_hold_the_counts_put_in_each_phase():
    """Matrix and particles of the simulated map: the mean of an element's map over the pixels of a phase is the
    counts put in its K lines there (counts per mass fraction times the fraction). The window maps of the same
    lines carry the background and the neighbours; these do not."""
    an, _cube, phase, true, _mean, per = _simulated_map()
    fm = maptools.fit_layers(an, [NA, AL, SI, CA, FE, HE], 15.0)
    assert [ly.title for ly in fm.layers] == ["Na K", "Al K", "Si K", "Ca K", "Fe K"]
    assert fm.shared == [] and fm.skipped == ["He: no line excited at 15 kV"]
    assert all(ly.kind == "net" and ly.values is None and ly.weights.shape == (an.map_data.n_channels,)
               for ly in fm.layers)
    maptools.compute_layers(an.map_data, fm.layers)
    for ly in fm.layers:
        for p in (0, 1):  # thousands of pixels each
            v = ly.values[phase == p]
            want = per[ly.z] * true[p].get(ly.z, 0.0)
            assert abs(v.mean() - want) < max(5 * v.std() / np.sqrt(v.size), 0.03 * want), (ly.title, p, v.mean(), want)
    # the pixels add up to the net of the fit of the whole map
    fit = fitnet.fit(an.spectrum, fitnet.display_families([NA, AL, SI, CA, FE], 15.0), companions=True)
    for ly in fm.layers:
        assert ly.values.sum() == pytest.approx(fit.net_of(ly.z).net, rel=1e-9)
    # the counting noise of a pixel given with each map: the scatter of the pixels inside the phases (each of the
    # four is uniform, so what is left around its mean is counting noise), pooled over every pixel of the map
    for ly in fm.layers:
        inside = np.concatenate([(ly.values[phase == p] - ly.values[phase == p].mean()).ravel()
                                 for p in np.unique(phase)])
        assert inside.size == phase.size
        assert ly.noise == pytest.approx(float(np.sqrt(np.mean(inside ** 2))), rel=0.03), ly.title


def test_a_net_map_within_its_noise_stays_dark():
    """Automatic levels of a map of net counts: black at zero, white not under five counting sigma of a pixel.
    Gaussian noise of known sigma: its brightest pixels (99.5th percentile, 2.58 sigma) come out at half scale;
    a map with a signal keeps its own white level; without the noise only the black level moves."""
    from edspresso.gui.imagekit import NET_WHITE_SIGMA, auto_levels, net_levels
    rng = np.random.default_rng(5)
    sigma = 3.0
    flat = rng.normal(0.0, sigma, (200, 256))
    lo, hi = net_levels(flat, sigma)
    assert (lo, hi) == (0.0, NET_WHITE_SIGMA * sigma)
    p995 = float(np.percentile(flat, 99.5))
    assert p995 == pytest.approx(2.576 * sigma, rel=0.05) and (p995 - lo) / (hi - lo) == pytest.approx(0.515, abs=0.03)
    assert auto_levels(flat)[0] < -2 * sigma  # the plain levels start far under zero: the tile was all noise
    signal = flat.copy()
    signal[:100] += 200.0  # half of the map holds the element
    assert net_levels(signal, sigma) == (0.0, auto_levels(signal)[1]) and auto_levels(signal)[1] > 190
    assert net_levels(flat) == (0.0, p995)  # noise not known: the white level stays the percentile
    below = flat - 50.0  # nothing above zero: the plain levels; with the noise known, black at zero all the same
    assert net_levels(below) == auto_levels(below)
    assert net_levels(below, sigma) == (0.0, NET_WHITE_SIGMA * sigma)


@pytest.fixture(scope="module")
def stored_map():
    p = open_project(MAPS)
    an = next(a for _, _, a in p.iter_analyses() if a.spectrum is not None and a.is_map)
    yield an
    p.close()


def test_lines_the_fit_cannot_tell_apart_share_one_map(stored_map):
    """Br Lα and Al Kα are 7 eV apart: marked together, the fit splits one peak between them by the shapes of
    their families, and each net is poorly known while their sum is not. One map for the two."""
    an = stored_map
    m, sp = an.map_data, an.spectrum
    zs = [AL, SI, BR]
    fm = maptools.fit_layers(an, zs, sp.hv_kv)
    assert fm.shared == [["Al K", "Br L"]]
    assert [ly.title for ly in fm.layers] == ["Al K + Br L", "Si K"] and "cannot tell them apart" in fm.layers[0].note
    fit = fitnet.fit(sp, fitnet.display_families(zs, sp.hv_kv), companions=True)
    fams, w = fitnet.net_weights(sp, fit, m.n_channels)
    row = {f.name: w[k] for k, f in enumerate(fams)}
    counts = np.asarray(sp.counts[:m.n_channels], dtype=float)

    def variance(weights):  # Poisson counts through the weights
        return float((weights ** 2) @ counts)

    group = fm.layers[0]
    assert np.allclose(group.weights, row["Al K"] + row["Br L"])
    assert variance(group.weights) < 0.2 * min(variance(row["Al K"]), variance(row["Br L"]))
    rho = float((row["Al K"] * row["Br L"]) @ counts) / np.sqrt(variance(row["Al K"]) * variance(row["Br L"]))
    assert abs(rho) >= maptools.FIT_SHARED
    assert abs(float((row["Al K"] * row["Si K"]) @ counts)) / np.sqrt(variance(row["Al K"]) * variance(row["Si K"])) < 0.5
    # alone, aluminium has its own map; the pixels of the group add up to the weights on the summed cube
    assert [ly.title for ly in maptools.fit_layers(an, [AL, SI], sp.hv_kv).layers] == ["Al K", "Si K"]
    maptools.compute_layers(m, fm.layers)
    total = maptools.weighted_maps(m, np.zeros((1, m.n_channels)))[1]
    assert group.values.shape == (m.n_lines, m.n_points)
    assert group.values.sum() == pytest.approx(float(group.weights @ total), rel=1e-9)


def test_the_map_view_offers_three_kinds_of_element_maps(app, win, monkeypatch):
    mv, _ = _map_view(win, app)
    assert mv.element_maps() == "counts"
    counts_keys = [ly.key for ly in mv.element_layers()]
    mv._fill_display_menu()
    sub = next(a.menu() for a in mv.display_menu.actions() if a.text() == "Element maps")
    assert [a.text() for a in sub.actions()] == [text for _key, text, _tip in map_view.ELEMENT_MAPS]
    assert [a.isChecked() for a in sub.actions()] == [True, False, False] and all(a.toolTip() for a in sub.actions())
    sub.actions()[2].trigger()
    win.jobs.wait(30)
    settle(app)
    assert mv.element_maps() == "fit" and mv.fit and not mv.net
    el = mv.element_layers()
    assert el and all(ly.key.startswith("fit:") and ly.values is not None for ly in el if ly.kind == "net")
    assert "maps from the peak fit" in mv.note.shown_text() and "overlapping lines separated" in mv.note.text()
    assert any("Al K" in names and "Br L" in names for names in mv._fit_shared)  # the stored list holds both
    assert "not separable" in mv.note.shown_text() and "cannot split" in mv.note.text()
    # side windows, then counts again: the maps APEX stored
    mv.set_element_maps("net")
    win.jobs.wait(30)
    settle(app)
    assert mv.element_maps() == "net" and not any(ly.key.startswith("fit:") for ly in mv.element_layers())
    assert "background-subtracted" in mv.note.shown_text()
    mv.set_element_maps("counts")
    settle(app)
    assert [ly.key for ly in mv.element_layers()] == counts_keys and "background" not in mv.note.shown_text()
    # the fit refuses: said, and the side windows instead

    def refuse(*_a, **_k):
        raise ValueError("no fitted line family in the spectra")

    monkeypatch.setattr(maptools, "fit_layers", refuse)
    mv.set_element_maps("fit")
    win.jobs.wait(30)
    settle(app)
    assert not any(ly.key.startswith("fit:") for ly in mv.element_layers())
    assert any(ly.key.startswith("net:") for ly in mv.element_layers())
    assert "maps from the peak fit not possible (no fitted line family in the spectra)" in mv.note.text()


def test_the_suggestions_are_made_from_the_maps_of_the_peak_fit(app, win):
    """Maps of counts in a window carry the continuum: asking for the combinations switches the element maps to
    the peak fit, says so, and does not switch again when the user goes back to counts."""
    mv, _ = _map_view(win, app)
    msgs = []
    mv.message.connect(msgs.append)
    assert map_view.SUGGEST_FROM == "fit" and mv.element_maps() == "counts"
    mv.set_rgb_gallery(True)
    assert mv.element_maps() == "fit" and any("switched to the peak fit" in t for t in msgs)
    # one message, the last, says the switch and what comes of the suggestions (the status bar keeps the last)
    assert msgs[-1].startswith("Element maps switched to the peak fit") and "combination" in msgs[-1].lower()
    # the single map and the channels are maps that exist (those of the count maps are gone)
    keys = [ly.key for ly in mv.layers]
    assert mv.single_key in keys and any(mv.rgb_keys) and all(k is None or k in keys for k in mv.rgb_keys)
    win.jobs.wait(30)
    settle(app)
    assert all(ly.values is not None for ly in mv.element_layers())
    mv.set_element_maps("counts")
    settle(app)
    assert mv.element_maps() == "counts"
    n = len(msgs)
    mv.set_element_maps("net")  # already net maps: asking again changes nothing
    win.jobs.wait(30)
    settle(app)
    mv.set_rgb_gallery(True)
    assert mv.element_maps() == "net" and not any("switched" in t for t in msgs[n:])


def _computed_again(mv):
    """Every computed element map of the view against the same layer computed afresh from what defines it (its
    weights or its windows), and the maps of the peak fit against their weights on the summed cube."""
    m = mv.m
    total = maptools.weighted_maps(m, np.zeros((1, m.n_channels)))[1]
    seen = {}
    for ly in mv.element_layers():
        if ly.kind == "stored":
            continue
        assert ly.values is not None, ly.key
        fresh = dataclasses.replace(ly, values=None)
        maptools.compute_layers(m, [fresh])
        # to rounding: one map alone and several in one pass are not summed in the same order
        assert np.allclose(fresh.values, ly.values, rtol=1e-9, atol=1e-9, equal_nan=True), ly.key
        if ly.weights is not None:
            assert ly.values.sum() == pytest.approx(float(ly.weights @ total), rel=1e-9, abs=1e-6), ly.key
        seen[ly.key] = ly
    return seen


def test_the_maps_follow_the_marked_elements(app, win):
    """A layer keeps its key while the marks change, not its values: the weights of a map of the peak fit come
    from the fit of every marked family (rubidium marked beside silicon takes a share of the Si K peak), and the
    side windows of a net map avoid the lines of the marked elements. Under the layer key alone the pixels of the
    former marks stayed in the view, under the new note, and went into its exports."""
    mv, _ = _map_view(win, app)

    def marked(zs, kind):
        win.elements.set(zs)
        mv.set_element_maps(kind)
        win.jobs.wait(30)
        settle(app)
        return _computed_again(mv)

    first = marked([AL, SI], "fit")
    si = first["fit:Si K"]
    values, weights = si.values.copy(), si.weights.copy()
    second = marked([AL, SI, 37], "fit")
    assert "fit:Si K" in second and not np.allclose(second["fit:Si K"].weights, weights)
    assert not np.array_equal(second["fit:Si K"].values, values)
    back = marked([AL, SI], "fit")  # the first marks again: the first map, to the last digit
    assert np.array_equal(back["fit:Si K"].values, values) and np.array_equal(back["fit:Si K"].weights, weights)
    for zs in ([AL, SI], [AL, SI, 37], [SI, 15]):  # side windows: whatever the marks, each map is that of its windows
        assert marked(zs, "net")
    # the cache does not grow with every change of marks
    for z in range(20, 20 + 2 * map_view.CACHE_SPARE):
        marked([AL, SI, z], "fit")
    assert len(mv._cache) <= len(mv.layers) + map_view.CACHE_SPARE


def test_a_fit_that_cannot_be_made_is_said_where_the_maps_are_switched(app, win, monkeypatch):
    """Suggest combinations on count maps when the peak fit refuses: the maps shown are the background-subtracted
    ones, and the menu and the message say so (not "From the peak fit" ticked over side-window maps)."""
    mv, _ = _map_view(win, app)
    msgs = []
    mv.message.connect(msgs.append)

    def refuse(*_a, **_k):
        raise ValueError("no fitted line family in the spectra")

    monkeypatch.setattr(maptools, "fit_layers", refuse)
    assert mv.element_maps() == "counts"
    mv.set_rgb_gallery(True)
    # the one message of the call (a later one says what came of the suggestions once the maps are computed; the
    # line under the maps keeps saying what they are)
    assert "switched to background-subtracted maps" in msgs[-1]
    assert "the peak fit is not possible: no fitted line family in the spectra" in msgs[-1]
    win.jobs.wait(30)
    settle(app)
    assert mv.element_maps() == "net" and not any(ly.key.startswith("fit:") for ly in mv.element_layers())
    assert "background-subtracted" in mv.note.shown_text()
    assert "maps from the peak fit not possible (no fitted line family in the spectra)" in mv.note.text()
    keys = [ly.key for ly in mv.layers]
    assert mv.single_key in keys and all(k is None or k in keys for k in mv.rgb_keys)
    mv._fill_display_menu()
    sub = next(a.menu() for a in mv.display_menu.actions() if a.text() == "Element maps")
    assert [a.isChecked() for a in sub.actions()] == [False, True, False]


def test_maps_of_the_fit_without_a_beam_energy_are_said_not_possible(app, win, monkeypatch):
    """No beam energy in the file: no line can be chosen, the maps stay the counts stored by APEX, and the note
    says so instead of calling them background-subtracted."""
    mv, _ = _map_view(win, app)
    monkeypatch.setattr(mv, "beam_kev", lambda: 0.0)
    win.elements.set([*win.elements.zs, 37])  # a marked element APEX stored no map for
    mv.set_element_maps("fit")
    win.jobs.wait(30)
    settle(app)
    # the zero of a beam energy that is not recorded is not shown as a value
    assert "Rb: no map (the beam energy is not recorded in this file)" in mv.note.text()
    assert "0 kV" not in mv.note.text()
    assert mv._fit_refused == "the beam energy is not recorded in this file"
    assert "maps from the peak fit not possible (the beam energy is not recorded in this file)" in mv.note.text()
    assert not any(ly.kind == "net" for ly in mv.layers)
    assert "background-subtracted" not in mv.note.shown_text() and "background-subtracted" not in mv.note.text()
