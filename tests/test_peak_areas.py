"""Peak areas: the integration windows of the Net intensities table drawn on the spectra.

The window's net counts are checked against a closed form (a Gaussian of known area on a straight background: the
counts in the window are area x [Phi(hi) - Phi(lo)] over the window's channel edges); the drawn areas against the
curve and the table they claim to show."""

import dataclasses
from math import erf, sqrt
from pathlib import Path

import numpy as np
import pytest

from edspresso.core import lines as xlines
from edspresso.core.spectrum import default_roi, integrate_roi, peak_areas, roi_background_channels
from edspresso.io import open_project
from tests.test_gui_exports import _build, _spectra_view, app, settle, win  # noqa: F401  (fixtures)

DATA = Path(__file__).parent / "data"
SI = 14


@pytest.fixture(scope="module")
def template():
    p = open_project(DATA / "synthetic.edaxh5")
    sp = next(a.spectrum for _, _, a in p.iter_analyses() if a.spectrum is not None)
    yield sp
    p.close()


def _phi(x):
    return 0.5 * (1 + erf(x / sqrt(2)))


def test_window_net_counts_match_a_closed_form(template):
    e = template.energy_kev
    e0 = xlines.main_line(SI, template.hv_kv).energy_kev
    # Fiori & Newbury (1978) width, written out here: FWHM^2 = FWHM(Mn Ka)^2 + 2.5 (E - 5898.75 eV), eV
    s_kev = sqrt(template.resolution_ev ** 2 + 2.5 * (1000 * e0 - 5898.75)) / 1000 / 2.3548200450309493
    area = 2.0e7
    de = template.ev_per_channel / 1000
    bg = 400.0 - 30.0 * e  # straight: the two-window line reproduces it exactly
    y = bg + area * de / (s_kev * sqrt(2 * np.pi)) * np.exp(-0.5 * ((e - e0) / s_kev) ** 2)
    sp = dataclasses.replace(template, counts=np.round(y).astype(np.int64), label="closed form", source="t::cf")
    (pa,) = peak_areas(sp, [SI])
    lo_edge = e[pa.channels[0]] - de / 2
    hi_edge = e[pa.channels[-1]] + de / 2
    expect = area * (_phi((hi_edge - e0) / s_kev) - _phi((lo_edge - e0) / s_kev))
    assert abs(pa.result.net / expect - 1) < 2e-3, (pa.result.net, expect)
    # what is drawn is what the table sums
    assert np.isclose(pa.background.sum(), pa.result.background)
    assert np.isclose((pa.counts - pa.background).sum(), pa.result.net)
    # the drawn background is the documented model: the straight line through the mean counts of the two side
    # windows at their mean energies (recomputed here from the raw counts)
    r = pa.result.roi
    (l0, l1), (r0, r1) = r.bg_left_kev, r.bg_right_kev
    ml = (e >= l0 - 1e-9) & (e <= l1 + 1e-9)
    mr = (e >= r0 - 1e-9) & (e <= r1 + 1e-9)
    yl, yr = sp.counts[ml].mean(), sp.counts[mr].mean()
    el, er = e[ml].mean(), e[mr].mean()
    line = yl + (yr - yl) * (e[pa.channels] - el) / (er - el)
    assert np.allclose(pa.background, line)


def test_one_window_and_no_window_backgrounds_sum_like_the_table(template):
    ln = xlines.main_line(SI, template.hv_kv)
    roi = default_roi(template, ln)
    for left, right in ((roi.bg_left_kev, None), (None, None)):
        r = dataclasses.replace(roi, bg_left_kev=left, bg_right_kev=right)
        _, bg = roi_background_channels(template, r)
        assert np.isclose(bg.sum(), integrate_roi(template, r).background)


def test_spectra_view_draws_the_table_windows_and_follows_the_toggle(app, win):
    zs = [8, 11, 14]
    win.elements.set(zs)
    v = _spectra_view(win, app, n=2)
    pl = v.plot
    pl.set_areas_visible(True)
    v.redraw(keep_view=True)
    settle(app)
    areas = pl.areas()
    rows = v.net_rows()
    expect = sum(1 for _, cells in rows for _, res, _ in cells if res is not None)
    assert len(areas) == expect and expect > 0
    # the shaded top is the curve itself, channel for channel
    curves = {c.key: c for c in pl.curves()}
    for a in areas:
        c = curves[a.key]
        i0 = int(np.searchsorted(c.x_edges, a.x_edges[0] + 1e-9)) - 1
        assert np.allclose(c.y[i0:i0 + len(a.top)], a.top)
    # and the net under it is the table's number
    nets = sorted(round(res.net, 3) for _, cells in rows for _, res, _ in cells if res is not None)
    drawn = sorted(round(float(np.sum(a.top - a.base)), 3) for a in areas)
    assert drawn == nets
    assert pl._area_items
    pl.set_log(True)  # no crash, still drawn
    assert pl._area_items
    pl.set_log(False)
    pl.set_areas_visible(False)
    assert not pl._area_items and pl.areas()
    pl.set_areas_visible(True)
    assert pl._area_items


def test_areas_follow_the_y_normalization_and_the_export_lists_them(app, win):
    win.elements.set([8, 11, 14])
    v = _spectra_view(win, app, n=1)
    v.plot.set_areas_visible(True)
    v.set_norm("live_time")
    settle(app)
    sp = v.entries[0].spectrum
    for a in v.plot.areas():
        assert np.all(a.top <= sp.counts.max() / sp.live_time_s + 1e-9)
    req = v.figure_request()
    _, rec = _build(win, app, req, peak_areas=True)
    table = {(c[0].name, round(c[1].net, 3)) for _, cells in v.net_rows() for c in cells if c[1] is not None}
    assert {(p["line"], round(p["net_counts"], 3)) for p in rec["peak_areas"]} == table
    _, rec = _build(win, app, v.figure_request(), peak_areas=False)
    assert "peak_areas" not in rec
