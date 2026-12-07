"""Map exploration tools on the synthetic map fixture: every product is checked against a second, independent route
(the io layer's own sums, pixel-by-pixel sums, integrate_roi on the summed spectrum)."""

from pathlib import Path

import numpy as np
import pytest

from edspresso.core import lines as xlines
from edspresso.core import maptools
from edspresso.core.mapline import map_region_spectrum
from edspresso.core.spectrum import integrate_roi
from edspresso.io.reader import open_project

SYNTH = Path(__file__).parent / "data" / "synthetic_maps.edaxh5"


@pytest.fixture(scope="module")
def an():
    p = open_project(SYNTH)
    yield next(a for _, _, a in p.iter_analyses() if a.is_map)
    p.close()


def test_streamed_window_maps_equal_the_reader(an):
    m = an.map_data
    wins = [(e.start_channel, e.end_channel) for e in m.element_maps]
    seen = []
    got = maptools.window_maps(m, wins, progress=seen.append)
    for g, ref in zip(got, m.window_maps(wins)):
        assert np.array_equal(g, ref)
    assert seen and seen[-1] == pytest.approx(1.0)
    with pytest.raises(maptools.Cancelled):
        maptools.window_maps(m, wins, cancelled=lambda: True)


def test_mask_sum_is_the_sum_of_its_pixel_spectra(an):
    m = an.map_data
    mask = np.zeros((m.n_lines, m.n_points), bool)
    mask[2, 3] = mask[2, 9] = mask[7, 4] = mask[15, 19] = True
    ref = sum(m.pixel_spectrum(r, c) for r, c in zip(*np.nonzero(mask)))
    assert np.array_equal(maptools.mask_sum(m, mask), ref)
    sp = maptools.mask_spectrum(an, mask, "lasso")
    assert "4 px" in sp.label and sp.live_time_s == pytest.approx(4 * m.dwell_us * 1e-6 * m.n_frames)
    assert "mask" in sp.header["derived"]
    assert not maptools.mask_sum(m, np.zeros_like(mask)).any()


def test_net_map_sums_to_integrate_roi_on_the_summed_spectrum(an):
    m = an.map_data
    z = an.spectrum.z_identified[0]
    line = xlines.main_line(z, an.spectrum.hv_kv)
    ly = maptools.net_layer(an, line, an.spectrum.z_identified)
    maptools.compute_layers(m, [ly])
    assert ly.values.shape == (m.n_lines, m.n_points) and ly.values.dtype == np.float64
    # the same model on the summed spectrum of all pixels (independent: spectrum domain, keV windows)
    whole = map_region_spectrum(an, 0, m.n_lines, 0, m.n_points)
    res = integrate_roi(whole, maptools.element_roi(an, line, an.spectrum.z_identified))
    assert float(ly.values.sum()) == pytest.approx(res.net, rel=1e-9, abs=1e-6)
    # gross window layer: equals the reader's own inclusive window sum
    w = maptools.window_layer(an, line, an.spectrum.z_identified)
    maptools.compute_layers(m, [w])
    assert np.array_equal(w.values, m.window_map(*w.windows[0]))
    assert int(w.values.sum()) == int(res.gross)


def test_band_layer_and_out_of_range(an):
    m = an.map_data
    ly = maptools.band_layer(m, 1.0, 1.2)
    s, e = ly.windows[0]
    assert m.energy_kev[s] >= 1.0 - 1e-9 and m.energy_kev[e] <= 1.2 + 1e-9
    with pytest.raises(ValueError):
        maptools.band_layer(m, 50.0, 60.0)


def test_line_profile_sums_nearest_pixels():
    a = np.arange(5 * 8, dtype=float).reshape(5, 8)
    d, s, n = maptools.line_profile(a, (0.5, 2.5), (7.5, 2.5), 1)  # along row 2, pixel centres
    assert np.array_equal(s, a[2]) and np.all(n == 1) and d[-1] == pytest.approx(7.0)
    d, s, n = maptools.line_profile(a, (0.5, 2.5), (7.5, 2.5), 3)  # rows 1..3 summed
    assert np.array_equal(s, a[1:4].sum(axis=0)) and np.all(n == 3)
    d, s, n = maptools.line_profile(a, (0.5, 0.5), (7.5, 0.5), 3)  # the row above the map is outside: 2 pixels
    assert np.all(n == 2) and np.array_equal(s, a[0:2].sum(axis=0))
