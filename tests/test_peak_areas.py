"""Peak areas: the fitted line families (core.fitnet.decompose) drawn on the spectra.

Spectra are built here from Gaussians of known area, written out independently of fitnet (Fiori & Newbury width
typed in this file), on a straight background: the fitted nets must return those areas, the drawn bands must hold
those counts and cover every line of a family, and the GUI and the export must show the numbers of the Net
intensities table."""

import dataclasses
from math import sqrt
from pathlib import Path

import numpy as np
import pytest
import xraylib as xrl

from edspresso.core import fitnet
from edspresso.io import open_project
from tests.test_gui_exports import _build, _spectra_view, app, settle, win  # noqa: F401  (fixtures)

DATA = Path(__file__).parent / "data"
O, F, SI, BA = 8, 9, 14, 56


@pytest.fixture(scope="module")
def template():
    p = open_project(DATA / "synthetic.edaxh5")
    sp = next(a.spectrum for _, _, a in p.iter_analyses() if a.spectrum is not None)
    yield sp
    p.close()


def _gauss(template, e0_kev, area):
    # Fiori & Newbury (1978) width, written out here: FWHM^2 = FWHM(Mn Ka)^2 + 2.5 (E - 5898.75 eV), eV
    s_kev = sqrt(template.resolution_ev ** 2 + 2.5 * (1000 * e0_kev - 5898.75)) / 1000 / 2.3548200450309493
    de = template.ev_per_channel / 1000
    e = template.energy_kev
    return area * de / (s_kev * sqrt(2 * np.pi)) * np.exp(-0.5 * ((e - e0_kev) / s_kev) ** 2)


def _spectrum(template, peaks, label):
    e = template.energy_kev
    y = 300.0 - 6.0 * e  # straight continuum, positive over the whole axis: the top-hat filter removes it from the fit
    for e0, area in peaks:
        y = y + _gauss(template, e0, area)
    return dataclasses.replace(template, counts=np.round(y).astype(np.int64), label=label, source=f"t::{label}")


def test_a_small_peak_on_the_tail_of_a_big_one_gets_its_own_counts(template):
    e_o, e_f = xrl.LineEnergy(O, xrl.KA_LINE), xrl.LineEnergy(F, xrl.KA_LINE)
    a_o, a_f, a_si = 3.0e6, 2.0e4, 2.0e6
    sp = _spectrum(template, [(e_o, a_o), (e_f, a_f), (xrl.LineEnergy(SI, xrl.KA_LINE), a_si)], "O tail F")
    dec = fitnet.decompose(sp, [O, F])
    f = dec.fit.net_of(F)
    assert abs(f.net - a_f) < max(3 * f.sigma, 0.03 * a_f), (f.net, f.sigma)
    assert abs(dec.fit.net_of(O).net / a_o - 1) < 0.01
    # the F band: one run of channels around F Kα, its thickness the fitted counts, sitting on the O tail
    segs = [(c, i0, i1) for c, i0, i1 in fitnet.drawn_segments(dec) if c.family.z == F]
    assert len(segs) == 1
    c, i0, i1 = segs[0]
    e = sp.energy_kev
    assert e[i0] < e_f < e[i1]
    assert np.sum(c.profile[i0:i1 + 1]) > 0.99 * f.net
    model = dec.model
    # the band's top is the model, and the model follows the data over the band: within Poisson noise (5 sigma) plus
    # what SNIP clipping leaves of a very tall neighbour (here ~3e-4 of the 5e5-count O peak; display only)
    y = sp.counts[i0:i1 + 1]
    assert np.all(np.abs(model[i0:i1 + 1] - y) < 5 * np.sqrt(y) + 1e-3 * sp.counts.max())


def test_every_line_of_a_family_is_drawn(template):
    # Ba L lines with the xraylib weights the fit uses (photon cross sections at the beam energy): drawn bands must
    # cover each line holding >= 2 % of the family
    beam = template.hv_kv
    codes = [xrl.LA_LINE, xrl.LB1_LINE, xrl.LB2_LINE, xrl.LG1_LINE, xrl.LL_LINE]
    w = np.array([xrl.CS_FluorLine_Kissel_Cascade(BA, c, beam) for c in codes])
    es = np.array([xrl.LineEnergy(BA, c) for c in codes])
    w = w / w.sum()
    area = 1.0e6
    sp = _spectrum(template, [(ei, area * wi) for ei, wi in zip(es, w)], "Ba L")
    dec = fitnet.decompose(sp, [BA])
    f = dec.fit.net_of(BA)
    assert f.family == "L" and abs(f.net / area - 1) < 0.01
    e = sp.energy_kev
    runs = [(e[i0], e[i1]) for c, i0, i1 in fitnet.drawn_segments(dec)]
    for ei, wi in zip(es, w):
        if wi >= 0.02:
            assert any(lo <= ei <= hi for lo, hi in runs), (ei, runs)


def test_negative_families_are_not_drawn_and_snip_sits_under_the_peaks(template):
    e_o = xrl.LineEnergy(O, xrl.KA_LINE)
    sp = _spectrum(template, [(e_o, 2.0e6)], "O only")
    counts = sp.counts.astype(np.int64)
    # carve a dip at Si Kα: the fitted Si net is negative. The same dip at F Kα (a light-element line, below 1 keV):
    # no peak stands at the line, so F K is not fitted at all and reported with net 0
    e = sp.energy_kev
    for z in (F, SI):
        near = np.abs(e - xrl.LineEnergy(z, xrl.KA_LINE)) < 0.03
        counts[near] = (counts[near] * 0.7).astype(np.int64)
    sp = dataclasses.replace(sp, counts=counts)
    dec = fitnet.decompose(sp, [O, F, SI])
    assert dec.fit.net_of(SI).net < 0
    f = dec.fit.net_of(F)
    assert f.net == 0 and f.sigma > 0 and dec.fit.no_peak == [(F, "K")]
    assert all(c.family.z == O for c, _, _ in fitnet.drawn_segments(dec))
    # the display continuum stays under the data everywhere, and on the true straight line under the O peak
    bg = fitnet.snip_background(sp)
    assert np.all(bg <= sp.counts + 1e-6)
    i = int(np.argmin(np.abs(e - e_o)))
    assert abs(bg[i] - (300.0 - 6.0 * e[i])) < 1e-3 * sp.counts.max()  # SNIP residue of a tall peak, as above


def test_spectra_view_draws_the_table_fits_and_follows_the_toggle(app, win):
    zs = [8, 11, 14]
    win.elements.set(zs)
    v = _spectra_view(win, app, n=2)
    pl = v.plot
    pl.set_areas_visible(True)
    v.redraw(keep_view=True)
    win.jobs.wait()
    settle(app)
    areas = pl.areas()
    rows = v.net_rows()
    nets = {}
    for e, cells in rows:
        for z, f, dec, _ in cells:
            assert f is not None, "fits are back"
            nets[(str(id(e)), f.z)] = f.net
    assert areas
    # each band holds the fitted counts of its family (bands of one family summed; >= 99 %: 1 % tails not drawn)
    drawn = {}
    for a in areas:
        z = next(z for z in zs if win.elements.color(z) == a.color)
        drawn[(a.key, z)] = drawn.get((a.key, z), 0.0) + float(np.sum(a.top - a.base))
    for k, d in drawn.items():
        assert 0.99 * nets[k] <= d <= nets[k] * 1.0001, (k, d, nets[k])
    # the table cell shows the same number per second
    e0 = v.entries[0]
    col = 1 + zs.index(14)
    shown = v.net.item(0, col).text().lstrip("! ").split(" ± ")[0]
    assert float(shown) == pytest.approx(nets[(str(id(e0)), 14)] / e0.spectrum.live_time_s, rel=1e-3)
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
    win.jobs.wait()
    settle(app)
    sp = v.entries[0].spectrum
    assert v.plot.areas()
    for a in v.plot.areas():
        assert np.all(a.base <= a.top + 1e-12)
        assert np.all(a.top <= 1.5 * sp.counts.max() / sp.live_time_s)
    req = v.figure_request()
    _, rec = _build(win, app, req, peak_areas=True)
    table = {(f.name, round(f.net, 3)) for _, cells in v.net_rows() for _, f, _, _ in cells if f is not None}
    assert {(p["family"], round(p["net_counts"], 3)) for p in rec["peak_areas"]} == table
    _, rec = _build(win, app, v.figure_request(), peak_areas=False)
    assert "peak_areas" not in rec
