"""Suggested red-green-blue combinations of the maps (`maptools.rgb_suggestions`; map view > RGB > Channels >
Suggest combinations): the structure of a map against the closed form of a simulated one, also when its counts are
not Poisson; maps of known phases (which pictures, which channel); and the map view (tiles, menu, choice, export).
Every map here is simulated."""

import numpy as np
import pytest

from edspresso.core import maptools
from edspresso.core.homogeneity import block_bounds, block_grid
from edspresso.core.maptools import Layer
from tests.test_gui_views import _map_view, app, settle, win  # noqa: F401  (fixtures)


@pytest.fixture(autouse=True)
def maps_as_shown(monkeypatch):
    """The view tests below put simulated maps in the layers shown: the suggestions are made from those, without
    the switch to the maps of the peak fit (tested in tests/test_fit_maps.py)."""
    from edspresso.gui.views import map as map_view
    monkeypatch.setattr(map_view, "SUGGEST_FROM", "")


def _layer(name: str, values) -> Layer:
    return Layer(f"k:{name}", name, "stored", "counts", "simulated", values=np.asarray(values))


def _bands(shape, shares) -> np.ndarray:
    """Index map of vertical bands holding the given shares of the width."""
    edges = np.round(np.cumsum([0.0] + list(shares)) * shape[1]).astype(int)
    idx = np.zeros(shape, dtype=int)
    for i in range(len(shares)):
        idx[:, edges[i]:edges[i + 1]] = i
    return idx


def test_the_structure_of_a_map_is_measured_against_its_own_noise():
    """Left half of the map at lam1 counts per pixel, right half at lam2, the boundary on a block edge. Between
    blocks the sample gives S = ((lam1 - lam2) / 2) ** 2 and the noise of a block mean is factor x mean / pixels:
    reliability S / (S + noise), contrast sqrt(S) / mean. Doubled counts (variance twice the Poisson one) are
    followed with no model of the noise."""
    rng = np.random.default_rng(11)
    n = 256
    n_by, n_bx = block_grid(n, n, maptools.RGB_BLOCKS)
    rows, cols = block_bounds(n, n_by)[:-1], block_bounds(n, n_bx)[:-1]
    npx = (n / n_by) * (n / n_bx)
    assert (n_by, n_bx, npx) == (32, 32, 64.0)
    for lam1, lam2 in ((2.0, 2.5), (20.0, 21.0)):
        lam = np.full((n, n), lam1)
        lam[:, n // 2:] = lam2
        s = ((lam1 - lam2) / 2) ** 2
        for factor in (1.0, 2.0):
            got = [maptools.map_structure(rng.poisson(lam) if factor == 1.0 else 2 * rng.poisson(lam / 2), rows, cols)
                   for _ in range(12)]
            noise = factor * (lam1 + lam2) / 2 / npx
            assert np.mean([g[0] for g in got]) == pytest.approx(s / (s + noise), abs=0.03), (lam1, factor)
            assert np.mean([g[1] for g in got]) == pytest.approx(np.sqrt(s) / ((lam1 + lam2) / 2), rel=0.05)
    # a uniform field: nothing above the noise, whatever the counts
    flat = [maptools.map_structure(rng.poisson(np.full((n, n), 50.0)), rows, cols)[0] for _ in range(12)]
    assert max(flat) < 0.2 and np.mean(flat) < 0.06


def test_three_phases_give_one_combination_with_the_smallest_in_green():
    rng = np.random.default_rng(3)
    shape = (96, 128)
    phase = _bands(shape, (0.5, 0.3125, 0.1875))  # 16, 10 and 6 of the 32 columns of blocks
    a = rng.poisson(np.where(phase == 0, 30.0, 1.0))
    layers = [_layer("A", a), _layer("B", rng.poisson(np.where(phase == 1, 20.0, 1.0))),
              _layer("C", rng.poisson(np.where(phase == 2, 25.0, 1.0))),
              _layer("A2", rng.poisson(np.where(phase == 0, 0.3, 0.01))),  # the same picture as A, fewer counts
              _layer("U", rng.poisson(np.full(shape, 40.0))),  # uniform
              _layer("N", rng.poisson(np.full(shape, 0.05))),  # a few counts of noise
              Layer("k:P", "P", "window", "counts", "not computed yet")]
    res = maptools.rgb_suggestions(layers)
    assert {p.title for p in res.pictures} == {"A", "B", "C"} and res.n_blocks == (24, 32)
    pic = {p.title: p for p in res.pictures}
    assert pic["A"].same == ["A2"] and not pic["B"].same and not pic["C"].same
    assert res.flat == ["U", "N"] and res.pending == ["P"] and res.n_maps == 6
    assert [pic[t].area for t in "ABC"] == [0.5, 0.3125, 0.1875]  # the bands, counted in blocks
    assert all(p.reliability > 0.99 for p in res.pictures)
    (s,) = res.suggestions
    assert s.keys == ("k:B", "k:C", "k:A") and s.titles == ("B", "C", "A")  # red middle, green smallest, blue largest
    assert s.score == pytest.approx(min(p.reliability for p in res.pictures))  # no pair is bright in the same places
    assert "A shows the same picture as A2" in s.why
    assert res.summary().startswith("1 combination(s) of 3 different pictures: 4 of 6 maps show structure")
    assert "(1 map(s) still being computed)" in res.summary()


def test_two_pictures_are_shown_in_magenta_and_green():
    rng = np.random.default_rng(4)
    shape = (96, 128)
    phase = _bands(shape, (0.7, 0.3))
    layers = [_layer("Y", rng.poisson(np.where(phase == 1, 20.0, 1.0))),
              _layer("X", rng.poisson(np.where(phase == 0, 20.0, 1.0)))]
    (s,) = maptools.rgb_suggestions(layers).suggestions
    assert s.keys == ("k:X", "k:Y", "k:X") and s.titles == ("X", "Y")  # the wider one in red and blue
    assert "magenta" in s.why and "green" in s.why


def test_nothing_is_suggested_without_two_different_pictures():
    rng = np.random.default_rng(5)
    shape = (96, 128)
    uniform = [_layer(n, rng.poisson(np.full(shape, lam))) for n, lam in (("U", 30.0), ("V", 2.0), ("W", 0.1))]
    res = maptools.rgb_suggestions(uniform)
    assert not res.suggestions and not res.pictures and res.flat == ["U", "V", "W"]
    assert res.summary().startswith("No combination to suggest: no map shows structure above its noise")
    phase = _bands(shape, (0.5, 0.5))
    one = [_layer("A", rng.poisson(np.where(phase == 0, 30.0, 1.0))),
           _layer("A2", rng.poisson(np.where(phase == 0, 3.0, 0.1)))] + uniform
    res = maptools.rgb_suggestions(one)
    assert not res.suggestions and [p.title for p in res.pictures] == ["A"] and res.pictures[0].same == ["A2"]
    assert res.summary() == "No combination to suggest: the 2 map(s) with structure show one picture (A and A2)."
    small = maptools.rgb_suggestions([_layer("A", rng.poisson(np.full((6, 6), 5.0)))])
    assert not small.suggestions and small.n_blocks == (0, 0) and "too few pixels" in small.summary()
    assert maptools.rgb_suggestions([]).summary().startswith("No combination to suggest: no element map")


def test_no_map_is_in_every_combination():
    """A mount that is bright where the sample is not, and eight elements of the sample that share its outline
    (as count windows do through the continuum) with patches of their own: nine pictures, RGB_MAX combinations,
    none of them twice and no picture in more than RGB_REPEAT of them. Four phases give two combinations."""
    rng = np.random.default_rng(6)
    shape = (128, 160)
    mount = np.zeros(shape, dtype=bool)
    mount[:, :64] = True
    layers = [_layer("M", rng.poisson(np.where(mount, 20.0, 1.0)))]
    for i in range(8):
        patch = np.kron(rng.random((8, 10)) < 0.3, np.ones((16, 16), dtype=bool))
        layers.append(_layer(f"E{i}", rng.poisson(np.where(mount, 0.5, 4.0 + 12.0 * patch))))
    res = maptools.rgb_suggestions(layers)
    assert len(res.pictures) == 9 and len(res.suggestions) == maptools.RGB_MAX
    used = [k for s in res.suggestions for k in s.keys]
    assert max(used.count(k) for k in set(used)) <= maptools.RGB_REPEAT
    assert len({frozenset(s.keys) for s in res.suggestions}) == maptools.RGB_MAX
    assert all(len(set(s.keys)) == 3 for s in res.suggestions)
    # the first one is the best ranked of all: the mount with two elements of the sample
    assert "k:M" in res.suggestions[0].keys and res.suggestions[0].score == max(s.score for s in res.suggestions)
    phase = _bands((96, 128), (0.4, 0.3, 0.2, 0.1))
    four = [_layer(n, rng.poisson(np.where(phase == i, 20.0, 1.0))) for i, n in enumerate("ABCD")]
    res = maptools.rgb_suggestions(four)
    assert len(res.pictures) == 4 and len(res.suggestions) == 2
    assert {k for s in res.suggestions for k in s.keys} == {"k:A", "k:B", "k:C", "k:D"}


# ------------------------------------------------------------------------------------------------ the map view
def _phases_in(mv, rng, n_phases: int):
    """Give the first n_phases element maps of the view one phase each (vertical bands) and make the others
    uniform; returns the layers with a phase."""
    lys = mv.element_layers()
    shape = lys[0].values.shape
    phase = _bands(shape, [1.0 / n_phases] * n_phases) if n_phases else np.full(shape, -1)
    for i, ly in enumerate(lys):
        ly.values = rng.poisson(np.where(phase == i, 200.0, 5.0)) if i < n_phases else rng.poisson(np.full(shape, 9.0))
    return lys[:n_phases]


def test_the_rgb_view_shows_the_suggested_combinations_and_takes_one(app, win):
    from edspresso.plot.layers import rgb_composite
    mv, _ = _map_view(win, app)
    rng = np.random.default_rng(8)
    with_phase = _phases_in(mv, rng, 4)
    first_three = mv.rgb_keys[:]
    msgs, readout = [], []
    mv.message.connect(msgs.append)
    mv.readout.connect(readout.append)
    # entering RGB: the composite is the first suggestion while the user has not chosen the channels
    mv.set_mode("rgb")
    settle(app)
    sug = mv.rgb_suggestions().suggestions
    assert len(sug) == 2 and {k for s in sug for k in s.keys} == {ly.key for ly in with_phase}
    assert mv.rgb_keys == list(sug[0].keys) and mv.rgb_keys != first_three and mv.canvas._order == ["rgb"]
    # Channels > Suggest combinations: one tile per combination, each the composite of its three maps
    texts = [a.text() for a in mv.rgb_menu.actions() if not a.isSeparator()]
    assert texts == ["Suggest combinations", "Red", "Green", "Blue"] and not mv.rgb_menu.actions()[0].isChecked()
    mv.rgb_menu.actions()[0].trigger()
    settle(app)
    assert mv.rgb_gallery and mv.mode == "rgb" and mv.canvas._order == ["rgbs:0", "rgbs:1"]
    for i, s in enumerate(sug):
        chans = [mv.layer(k) for k in s.keys]
        want = rgb_composite([c.values for c in chans], [mv.levels_of(c) for c in chans])
        tile = mv.canvas.tiles[f"rgbs:{i}"].spec
        assert np.array_equal(tile.values, want)
        assert tile.title == "  ·  ".join(f"{col}: {c.title}" for col, c in zip("RGB", chans))
        assert s.why in tile.tooltip
    texts = [a.text() for a in mv.rgb_menu.actions() if not a.isSeparator()]
    assert texts[0] == "Suggest combinations" and mv.rgb_menu.actions()[0].isChecked()
    assert texts[1:3] == ["Show alone: " + " · ".join(s.titles) for s in sug] and texts[3:] == ["Red", "Green", "Blue"]
    assert msgs[-1].startswith("2 combination(s) of 4 different pictures") and "Right-click" in msgs[-1]
    assert "2 suggested combinations" in mv.note.shown_text() and "structure above their noise" in mv.note.text()
    # the read-out under the pointer gives the maps of that tile; profiles: every map shown, once
    mv._hover("rgbs:1", 3.5 * mv.px, 2.5 * mv.py)
    assert all(mv.layer(k).title in readout[-1] for k in sug[1].keys)
    assert [ly.key for ly in mv.profile_layers()] == list(dict.fromkeys(k for s in sug for k in s.keys))
    # the figure is the same set of composites
    panels = mv._panels()
    assert len(panels) == 2 and all(np.array_equal(p.values, mv.canvas.tiles[f"rgbs:{i}"].spec.values)
                                    for i, p in enumerate(panels))
    req = mv.figure_request()
    assert req.kind == "map_rgb_suggestions" and "columns" in [o.key for o in req.options]
    # taking the second: it is the composite, alone, and stays when the mode is left and entered again
    mv.rgb_menu.actions()[2].trigger()
    settle(app)
    assert not mv.rgb_gallery and mv.rgb_keys == list(sug[1].keys) and mv.canvas._order == ["rgb"]
    assert np.array_equal(mv.canvas.tiles["rgb"].spec.values, panels[1].values)
    assert mv.figure_request().kind == "map_rgb" and "suggested" not in mv.note.shown_text() + mv.note.text()
    mv.set_mode("grid")
    mv.set_mode("rgb")
    settle(app)
    assert mv.rgb_keys == list(sug[1].keys)
    # a channel chosen by hand while the combinations are shown: back to the one composite, with that channel
    mv.set_rgb_gallery(True)
    other = next(ly.key for ly in mv.element_layers() if ly.key not in mv.rgb_keys)
    mv._rgb_setter(0, other)()
    settle(app)
    assert not mv.rgb_gallery and mv.rgb_keys[0] == other and mv.canvas._order == ["rgb"]


def test_the_combinations_wait_for_maps_being_computed_and_come_back(app, win, monkeypatch):
    mv, _ = _map_view(win, app)
    rng = np.random.default_rng(8)
    shape = mv.element_layers()[0].values.shape

    def computed(m, copies, progress=None, cancelled=None):  # the cube pass: four maps hold one phase each
        phase = _bands(shape, [0.25] * 4)
        for i, c in enumerate(copies):
            c.values = rng.poisson(np.where(phase == i, 200.0, 5.0)) if i < 4 else rng.poisson(np.full(shape, 9.0))

    monkeypatch.setattr(maptools, "compute_layers", computed)
    msgs = []
    mv.message.connect(msgs.append)
    mv.set_mode("rgb")
    mv._setter("net", True)()  # background-subtracted maps: every element map is computed again from the cube
    assert [ly.key for ly in mv.element_layers() if ly.values is None]
    # asked for while the maps are pending: it stays on, says why nothing shows yet, and the composite is shown
    mv.set_rgb_gallery(True)
    assert mv.rgb_gallery and mv.canvas._order == ["rgb"] and "once the maps are computed" in msgs[-1]
    assert mv.rgb_menu.actions()[0].isChecked()
    win.jobs.wait(60)
    settle(app)
    sug = mv.rgb_suggestions().suggestions
    assert all(ly.values is not None for ly in mv.element_layers())
    assert len(sug) == 2 and mv.rgb_gallery and mv.canvas._order == ["rgbs:0", "rgbs:1"]
    # the maps are there and none shows structure: switched off, and said
    _phases_in(mv, rng, 0)
    n = len(msgs)
    mv.redraw()
    settle(app)
    assert not mv.rgb_gallery and mv.canvas._order == ["rgb"]
    assert any(m.startswith("No combination to suggest") for m in msgs[n:])
    assert not mv.rgb_menu.actions()[0].isChecked()


def test_the_default_composite_follows_maps_computed_after_rgb_was_entered(app, win):
    mv, _ = _map_view(win, app)
    rng = np.random.default_rng(3)
    _phases_in(mv, rng, 0)  # nothing to suggest yet
    mv.set_mode("rgb")
    settle(app)
    at_entry = mv.rgb_keys[:]
    assert not mv._rgb_chosen and mv.rgb_suggestions().suggestions == []
    with_phase = _phases_in(mv, rng, 3)  # the maps as they are once computed: three phases
    lys = mv.element_layers()
    for ly, src in zip(lys[-3:], [w.values.copy() for w in with_phase]):  # ... in the last three maps
        ly.values = src
    for ly in lys[:3]:
        ly.values = rng.poisson(np.full(ly.values.shape, 9.0))
    mv._layers_done({})
    settle(app)
    sug = mv.rgb_suggestions().suggestions
    assert len(sug) == 1 and mv.rgb_keys == list(sug[0].keys) and mv.rgb_keys != at_entry
    # a choice of the user is not replaced
    mv._rgb_setter(0, lys[0].key)()
    settle(app)
    chosen = mv.rgb_keys[:]
    mv._layers_done({})
    settle(app)
    assert mv.rgb_keys == chosen


def test_uniform_maps_give_no_combination_and_the_view_says_why(app, win):
    mv, _ = _map_view(win, app)
    _phases_in(mv, np.random.default_rng(9), 0)
    first_three = mv.rgb_keys[:]
    msgs = []
    mv.message.connect(msgs.append)
    mv.set_mode("rgb")
    assert mv.rgb_keys == first_three  # nothing to suggest: the first three element maps, as before
    mv.set_rgb_gallery(True)
    settle(app)
    assert not mv.rgb_gallery and mv.canvas._order == ["rgb"]
    assert msgs[-1].startswith("No combination to suggest: no map shows structure above its noise")
    assert not mv.rgb_menu.actions()[0].isChecked()
