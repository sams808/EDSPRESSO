"""Display continuum (core.background): physical continuum, EDAX's points, the user's points, and the GUI menu.

The synthetic spectra are written out here: a Kramers continuum (E0 - E)/E cut at a known Duane-Hunt limit, times a
carbon window transmission (xraylib attenuation, the only shared input), a constant floor, Gaussian peaks and Poisson
noise. The fit must find the Duane-Hunt limit it was built with, follow the continuum where no peak is, and never
rise above the spectrum."""

import dataclasses
from math import sqrt

import numpy as np
import pytest
import xraylib as xrl
from PySide6.QtCore import QPoint, Qt
from PySide6.QtTest import QTest

from edspresso.core import background as bg
from edspresso.core import fitnet
from tests.test_gui_exports import _build, _spectra_view, app, settle, win  # noqa: F401  (fixtures)
from tests.test_peak_areas import template  # noqa: F401  (fixture)

O, NA, SI, CA = 8, 11, 14, 20


def _si3n4_window(e_kev: float, t_sin_um: float, t_al_um: float) -> float:
    """Si3N4 film + Al layer on a Si grid (0.15 mm, 78 % open), written out here from xraylib elemental
    attenuation and hand stoichiometry: Si3N4 mass fractions from the atomic weights, densities 3.44 (Si3N4,
    NIST EPQ), xraylib element densities for Al and Si."""
    from math import exp
    a_si, a_n = xrl.AtomicWeight(14), xrl.AtomicWeight(7)
    w_si = 3 * a_si / (3 * a_si + 4 * a_n)
    mu_sin = w_si * xrl.CS_Total(14, e_kev) + (1 - w_si) * xrl.CS_Total(7, e_kev)
    film = exp(-mu_sin * 3.44 * t_sin_um * 1e-4 - xrl.CS_Total(13, e_kev) * xrl.ElementDensity(13) * t_al_um * 1e-4)
    grid = 0.78 + 0.22 * exp(-xrl.CS_Total(14, e_kev) * xrl.ElementDensity(14) * 0.015)
    return film * grid


def _synthetic(template, e0_frac=0.8, m_c=3e-5, a=4000.0, floor=1.0, seed=1, header_window=False):
    """header_window=False: a carbon window only (the header's window fields are removed); True: the Si3N4 + Al
    window of the template's header (ApThickness, AlThickness in um) and no carbon."""
    rng = np.random.default_rng(seed)
    e = np.asarray(template.energy_kev, dtype=np.float64)
    beam = template.hv_kv
    e0 = e0_frac * beam
    ok = (e >= 0.1) & (e < e0)  # xraylib attenuation starts at 0.1 keV
    cont = np.zeros_like(e)
    if header_window:
        win_t = np.array([_si3n4_window(float(v), float(template.header["ApThickness"]),
                                        float(template.header["AlThickness"])) for v in e[ok]])
    else:
        win_t = np.exp(-np.array([xrl.CS_Total(6, float(v)) for v in e[ok]]) * m_c)
    cont[ok] = a * (e0 - e[ok]) / e[ok] * win_t
    cont += floor
    y = cont.copy()
    for z, line, area in ((O, xrl.KA_LINE, 4e6), (NA, xrl.KA_LINE, 2e6), (SI, xrl.KA_LINE, 3e6),
                          (CA, xrl.KA_LINE, 1e6), (CA, xrl.KB_LINE, 1.3e5)):
        ek = xrl.LineEnergy(z, line)
        # Fiori & Newbury (1978) width written out: FWHM^2 = FWHM(Mn Ka)^2 + 2.5 (E - 5898.75 eV), eV
        s = sqrt(template.resolution_ev ** 2 + 2.5 * (1000 * ek - 5898.75)) / 1000 / 2.3548200450309493
        de = template.ev_per_channel / 1000
        y += area * de / (s * sqrt(2 * np.pi)) * np.exp(-0.5 * ((e - ek) / s) ** 2)
    counts = rng.poisson(y).astype(np.int64)
    header = {k: v for k, v in template.header.items()
              if k not in ("NumberofZElements", "ZAtoms", "WeightFraction", "NumberOfBackgroundPoints",
                           "BackgroundChannels") + (() if header_window else ("ApThickness", "AlThickness"))}
    sp = dataclasses.replace(template, counts=counts, header=header, z_identified=[O, NA, SI, CA],
                             source=f"t::bg{e0_frac}{seed}{header_window}", label="synthetic continuum")
    return sp, cont, e0


AREAS = {O: 4e6, NA: 2e6, SI: 3e6, CA: 1e6 + 1.3e5}  # family totals of the peaks _synthetic draws


def test_physical_continuum_finds_the_duane_hunt_limit_and_follows_the_continuum(template):
    sp, truth, e0 = _synthetic(template)
    c = bg.continuum(sp, [O, NA, SI, CA], "physical")
    assert c.mode == "physical"
    assert abs(c.params["E0_kev"] - e0) < 0.15, (c.params["E0_kev"], e0)
    e = sp.energy_kev
    free = (e > 2.2) & (e < e0 - 0.5) & (np.abs(e - xrl.LineEnergy(CA, xrl.KA_LINE)) > 0.3) \
        & (np.abs(e - xrl.LineEnergy(CA, xrl.KB_LINE)) > 0.3)
    ratio = c.counts[free].sum() / truth[free].sum()
    assert abs(ratio - 1) < 0.02, ratio
    # bin by bin over 2-9 keV within 5 % (the model family holds the truth; noise is ~1 %)
    for lo in np.arange(2.2, e0 - 1.0, 1.0):
        m = free & (e >= lo) & (e < lo + 1.0)
        if m.sum() > 10:
            assert abs(c.counts[m].sum() / truth[m].sum() - 1) < 0.05, lo
    # never above the spectrum (beyond Poisson noise) anywhere it is drawn
    y = sp.counts.astype(float)
    span = (e >= bg.FIT_EMIN_KEV) & (e <= e0)
    assert np.all(c.counts[span] <= y[span] + 4 * np.sqrt(np.maximum(y[span], 1.0)) + 1.0)
    # a limit 20 % under the beam is reported as charging; the record names the method and the parameters
    assert any("Duane-Hunt" in p and "charges" in p for p in c.problems)
    rec = c.record()
    assert rec["params"]["E0_kev"] == pytest.approx(c.params["E0_kev"]) and "Kramers" in rec["method"]
    assert np.all(c.counts[e < bg.FIT_EMIN_KEV] == 0)


def test_no_charging_note_when_the_limit_is_at_the_beam(template):
    sp, _, e0 = _synthetic(template, e0_frac=1.0, seed=2)
    c = bg.continuum(sp, [O, NA, SI, CA], "physical")
    assert abs(c.params["E0_kev"] - e0) < 0.25
    assert not any("charges" in p for p in c.problems)


def test_edax_points_are_read_from_the_header_and_the_curve_goes_through_them(template):
    sp, _, _ = _synthetic(template, seed=3)
    ch = [446, 646, 894]
    sp = dataclasses.replace(sp, header={**sp.header, "NumberOfBackgroundPoints": 3,
                                         "BackgroundChannels": np.array(ch + [0] * 61, dtype=np.int16)})
    # channel k of the spectrum: offset + k x eV per channel
    want = [(template.offset_ev + k * template.ev_per_channel) / 1000 for k in ch]
    assert bg.edax_points_kev(sp) == pytest.approx(want)
    c = bg.continuum(sp, [O, NA, SI, CA], "edax")
    assert c.mode == "edax" and [a[0] for a in c.anchors] == ["edax"] * 3
    e = sp.energy_kev
    y = sp.counts.astype(float)
    for p in want:
        # the level at a point: mean count within +-0.5 FWHM(E) (Fiori & Newbury width written out here)
        fw = sqrt(template.resolution_ev ** 2 + 2.5 * (1000 * p - 5898.75)) / 1000
        m = np.abs(e - p) <= 0.5 * fw
        lv, sig = y[m].mean(), sqrt(y[m].mean() / m.sum())
        assert abs(c.counts[m].mean() - lv) < 2 * sig, (p, c.counts[m].mean(), lv, sig)


def test_a_mode_that_cannot_apply_says_so_and_draws_the_automatic_curve(template):
    sp, _, _ = _synthetic(template, seed=4)
    for mode, pts in (("edax", ()), ("manual", ())):
        c = bg.continuum(sp, [O, NA, SI, CA], mode, pts)
        assert c.mode == "physical" and c.problems and "automatic physical continuum shown" in c.problems[-1]
    snip = bg.continuum(sp, [O], "snip")
    assert snip.mode == "snip" and np.array_equal(snip.counts, fitnet.snip_background(sp))


def test_decompose_carries_the_continuum_and_the_nets_do_not_depend_on_it(template):
    sp, _, _ = _synthetic(template, seed=5)
    a = fitnet.decompose(sp, [O, NA, SI, CA])
    b = fitnet.decompose(sp, [O, NA, SI, CA], background="physical")
    assert a.continuum.mode == "snip" and b.continuum.mode == "physical"
    assert [f.net for f in a.fit.families] == [f.net for f in b.fit.families]
    assert np.allclose(b.model - sum(c.profile for c in b.components), b.background)
    assert b.record()["background (display only)"]["mode"] == "physical"


def test_window_from_the_header_matches_a_hand_built_si3n4_window_and_is_used(template):
    w, text = bg.window_transmission(template)
    e = np.asarray(template.energy_kev, dtype=np.float64)
    for ev in (0.3, 0.45, 0.6, 1.0, 1.9, 5.0):  # below and above the N K edge (0.40 keV) and the Si K edge (1.84)
        i = int(np.argmin(np.abs(e - ev)))
        want = _si3n4_window(float(e[i]), float(template.header["ApThickness"]),
                             float(template.header["AlThickness"]))
        assert w[i] == pytest.approx(want, rel=2e-3), ev
    assert "Si3N4 40 nm" in text and "Al 30 nm" in text
    assert w[int(np.argmin(np.abs(e - 0.39)))] > w[int(np.argmin(np.abs(e - 0.43)))]  # the N K edge is there
    bare = dataclasses.replace(template, header={k: v for k, v in template.header.items()
                                                 if k not in ("ApThickness", "AlThickness")})
    w0, text0 = bg.window_transmission(bare)
    assert np.all(w0 == 1.0) and "not recorded" in text0
    # a spectrum built with that window: the continuum follows it with no extra layer
    sp, truth, e0 = _synthetic(template, seed=8, header_window=True)
    c = bg.continuum(sp, [O, NA, SI, CA], "physical")
    free = (e > 2.2) & (e < e0 - 0.5) & (np.abs(e - xrl.LineEnergy(CA, xrl.KA_LINE)) > 0.3) \
        & (np.abs(e - xrl.LineEnergy(CA, xrl.KB_LINE)) > 0.3)
    assert abs(c.counts[free].sum() / truth[free].sum() - 1) < 0.02
    assert c.params["m_C_g_cm2"] < 5e-6 and "Si3N4" in c.params["window"]


def test_joint_fit_sigma_is_the_scatter_of_repeated_spectra(template):
    # Monte Carlo (nothing in common with the formula): 60 Poisson realisations of one spectrum. The standard
    # deviation of the joint fit's nets must be the 1 sigma it reports (an SD from 60 samples is known to 9 %).
    # Multiplied by the square root of the reduced deviance, that sigma was 3.7 times too large here.
    zs = [O, NA, SI, CA]
    nets, sig = [], []
    for seed in range(60):
        sp, _truth, _e0 = _synthetic(template, seed=300 + seed, header_window=True)
        fit = fitnet.decompose(sp, zs, background="joint").fit
        nets.append([fit.net_of(z).net for z in zs])
        sig.append([fit.net_of(z).sigma for z in zs])
    nets, sig = np.array(nets), np.array(sig)
    for i, z in enumerate(zs):
        assert 0.7 < nets[:, i].std(ddof=1) / sig[:, i].mean() < 1.4, (z, nets[:, i].std(ddof=1), sig[:, i].mean())


def test_joint_fit_recovers_the_peak_areas_and_the_continuum(template):
    sp, truth, e0 = _synthetic(template, seed=9, header_window=True)
    zs = [O, NA, SI, CA]
    d = fitnet.decompose(sp, zs, background="joint")
    assert d.continuum.mode == "joint" and not d.fit.problems, d.fit.problems
    for f in d.fit.families:
        assert abs(f.net / AREAS[f.z] - 1) < 0.02, (f.name, f.net, AREAS[f.z])
        assert 0 < f.sigma < 0.01 * f.net
    e = sp.energy_kev
    mid = (e > 0.3) & (e < e0 - 0.5)
    assert abs(d.background[mid].sum() / truth[mid].sum() - 1) < 0.02
    assert abs(d.continuum.params["E0_kev"] - e0) < 0.15
    # the nets of this mode are the joint fit's: they differ from the filtered fit's, and the record says which
    top = fitnet.decompose(sp, zs)
    assert [f.net for f in top.fit.families] != [f.net for f in d.fit.families]
    rec = d.record()
    assert rec["background (fitted with the peaks)"]["mode"] == "joint" and "fitted together" in rec["fit"]["method"]
    assert np.allclose(d.model, d.fit.model)


# ---------------------------------------------------------------------------------------------------- GUI
def test_ctrl_click_adds_a_point_kept_per_dataset_and_the_view_draws_through_it(app, win):
    win.elements.set([8, 11, 14])
    v = _spectra_view(win, app, n=1)
    pl = v.plot
    pl.set_background_mode("snip")
    pl.clear_background_points()
    pl.set_areas_visible(True)
    win.jobs.wait()
    settle(app)
    try:
        assert pl.backgrounds() and all(b.text == "" for b in pl.backgrounds())  # SNIP: no readout line
        # a real Ctrl + click at 6 keV
        pl.set_x_range(0.0, 10.0)
        settle(app)
        from PySide6.QtCore import QPointF
        y_mid = float(np.mean(pl.box.viewRange()[1]))
        local = pl.widget.mapFromScene(pl.box.mapViewToScene(QPointF(6.0, y_mid)))
        QTest.mouseClick(pl.widget.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.ControlModifier,
                         QPoint(local.x(), local.y()))
        settle(app)
        assert pl.background_mode == "manual" and len(pl.points_kev) == 1
        assert abs(pl.points_kev[0] - 6.0) < 0.05
        win.jobs.wait()
        settle(app)
        (b,) = pl.backgrounds()
        assert b.text.startswith("background: Physical, through my points") and len(b.user_points) == 1
        assert pl._bg_items  # the dashed curve and the point marker
        assert pl.areas_at(20.0) == [b.text]  # where no band is, the readout names the continuum
        # kept per dataset: a new plot on the same dataset gets the point; another dataset does not
        from edspresso.gui.plotkit import SpectrumPlot
        p2 = SpectrumPlot()
        p2.set_points_key(v._points_for)
        assert p2.points_kev == pl.points_kev and p2.background_mode == "manual"
        p2.set_points_key("another dataset")
        assert p2.points_kev == []
        p2.deleteLater()
        # the menu lists the modes, the point and the continuum note
        from PySide6.QtWidgets import QMenu
        from edspresso.gui.plotkit import add_background_menu
        menu = QMenu()
        sub = add_background_menu(menu, pl, pl.points_kev[0] + 0.01)
        texts = [a.text() for a in sub.actions()]
        assert "Physical continuum (automatic)" in texts and any(t.startswith("Remove the point at") for t in texts)
        assert any(t.startswith("background: Physical") for t in texts)
        menu.deleteLater()
        # the export record uses the same continuum
        req = v.figure_request()
        _, rec = _build(win, app, req, peak_areas=True, background_curve=True)
        (r,) = rec["backgrounds"]
        assert r["mode"] == "manual" and len(r["anchors"]) == 1
        fits = rec["peak_area_fits"][0]["background (display only)"]
        assert fits["mode"] == "manual"
    finally:
        pl.clear_background_points()
        pl.set_background_mode("snip")
        settle(app)


# ---------------------------------------------------------------------------------------------------- real file
def _dh_extrapolated(e, y, beam):
    """Duane-Hunt limit by the classic graphical method, independent of core.background, for a spectrum that charges:
    0.25 keV bins; floor = median bin between 4 and 1 keV under the beam energy (the plateau of stray counts that runs
    from the cut-off up to the beam energy in such spectra); the straight line through the last 1.5 keV of bins
    standing 10 sigma above the floor, extrapolated down to the floor."""
    edges = np.arange(1.0, float(e[-1]), 0.25)
    mids, means, ns = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (e >= lo) & (e < hi)
        if m.any():
            mids.append(0.5 * (lo + hi))
            means.append(float(y[m].mean()))
            ns.append(int(m.sum()))
    mids, means, ns = map(np.asarray, (mids, means, ns))
    floor = float(np.median(means[(mids > beam - 4.0) & (mids < beam - 1.0)]))
    high = np.nonzero(means > floor + 10 * np.sqrt(np.maximum(floor, 1.0) / ns))[0]
    top = mids[high[-1]]
    sel = (mids > top - 1.5) & (mids <= top)
    k, b = np.polyfit(mids[sel], means[sel], 1)
    return (floor - b) / k


def test_real_file_duane_hunt_limit_agrees_with_the_extrapolated_continuum(local_values):
    from pathlib import Path
    from edspresso.io import open_project
    cfg = local_values.get("background_check") or {}
    path = Path(cfg.get("file", "background-file-not-set"))
    if not path.is_file():
        pytest.skip(f"background check file not present: {path}")
    p = open_project(path)
    try:
        by_label = {a.label: a for _, _, a in p.iter_analyses()}
        for lab in cfg["analyses"]:
            sp = by_label[lab].spectrum
            c = bg.continuum(sp, sp.z_identified, "physical")
            ref = _dh_extrapolated(sp.energy_kev, sp.counts.astype(float), sp.hv_kv)
            print(f"{lab}: fitted E0 {c.params['E0_kev']:.2f} keV, extrapolated {ref:.2f} keV, beam {sp.hv_kv} kV")
            assert abs(c.params["E0_kev"] - ref) < cfg["tolerance_kev"], (lab, c.params["E0_kev"], ref)
            assert any("charges" in q for q in c.problems) == (ref < (1 - bg.CHARGING_REL) * sp.hv_kv)
        # a cut-off smeared over ~2 keV (a spread of landing energies) has no single limit: the fit puts it where the
        # last electrons land, the straight line where the fall is steepest; both must call it charging
        for lab in cfg.get("smeared", []):
            sp = by_label[lab].spectrum
            c = bg.continuum(sp, sp.z_identified, "physical")
            ref = _dh_extrapolated(sp.energy_kev, sp.counts.astype(float), sp.hv_kv)
            print(f"{lab} (smeared): fitted E0 {c.params['E0_kev']:.2f} keV, extrapolated {ref:.2f} keV")
            assert ref < (1 - bg.CHARGING_REL) * sp.hv_kv and any("charges" in q for q in c.problems)
    finally:
        p.close()
