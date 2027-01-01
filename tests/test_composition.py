"""Peak fit, EDAX-list checks and composition (core.fitnet, core.composition), against spectra built here from known
peak areas: Gaussians written out in this file from xraylib energies and rates and the Fiori & Newbury width formula
(no code shared with the fit), a curved background and Poisson noise. Oxide mol% against hand stoichiometry."""

import dataclasses
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import xraylib as xrl

from edspresso.core import composition as C
from edspresso.core import fitnet
from edspresso.core.quant import quant_table
from edspresso.io import open_project
from edspresso.io.model import QuantResult

DATA = Path(__file__).parent / "data"
RNG = np.random.default_rng(20261222)
LINES_K = (xrl.KA_LINE, xrl.KB_LINE)


@pytest.fixture(scope="module")
def template():
    p = open_project(DATA / "synthetic.edaxh5")
    sp = next(a.spectrum for _, _, a in p.iter_analyses() if a.spectrum is not None)
    yield sp
    p.close()


def _fwhm_ev(res_ev, e_kev):
    # Fiori & Newbury (1978): FWHM^2 = FWHM(Mn Ka)^2 + 2.5 (E - E(Mn Ka)), eV
    return np.sqrt(res_ev ** 2 + 2.5 * (1000 * e_kev - 1000 * xrl.LineEnergy(25, xrl.KA_LINE)))


def make_spectrum(tpl, areas: dict[int, float], shift_ev=0.0, background=3000.0, noise=True, label="synthetic",
                  shifts_ev: dict[int, float] | None = None, rng=None, fwhm2_add_ev2: dict[int, float] | None = None):
    """K-family peaks of known total areas (counts) on a curved background; shifts_ev: extra shift per element;
    fwhm2_add_ev2: eV^2 added to the squared FWHM of an element's peaks (broader than the resolution model)."""
    e = tpl.energy_kev
    de = tpl.ev_per_channel / 1000
    y = background * np.exp(-e / 4.0) + 0.1 * background * np.exp(-((e - 0.8) / 0.4) ** 2)
    for z, area in areas.items():
        rates = []
        for ln in LINES_K:
            try:
                rates.append((xrl.LineEnergy(z, ln), xrl.RadRate(z, ln)))
            except ValueError:
                pass
        tot = sum(r for _, r in rates)
        for e0, r in rates:
            s = np.sqrt(_fwhm_ev(tpl.resolution_ev, e0) ** 2 + (fwhm2_add_ev2 or {}).get(z, 0.0)) / 1000 / 2.3548200450309493
            y = y + area * r / tot * de / (s * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((e - e0 - (shift_ev + (shifts_ev or {}).get(z, 0.0)) / 1000) / s) ** 2)
    counts = (rng or RNG).poisson(y) if noise else np.round(y)
    return dataclasses.replace(tpl, counts=counts.astype(np.int64), label=label, source=f"test::{label}")


NA, MG, SI, P, CA = 11, 12, 14, 15, 20


def test_the_sigma_of_the_net_counts_is_the_scatter_of_repeated_spectra(template):
    # Monte Carlo, nothing in common with the formula: 150 Poisson realisations of one spectrum (weak and strong
    # peaks on a high continuum). The standard deviation of the fitted nets must be the 1 sigma the fit reports
    # (an SD from 150 samples is known to 6 %); the nets must be unbiased. Filtered channels taken as independent
    # gave a sigma about 3 times too small here.
    areas = {NA: 2.5e4, 13: 1.4e4, SI: 1.3e5, CA: 1.1e4}
    fams = [(z, "K") for z in areas]
    nets, sig = [], []
    for seed in range(150):
        r = fitnet.fit(make_spectrum(template, areas, rng=np.random.default_rng(5000 + seed)), fams)
        nets.append([r.net_of(z).net for z in areas])
        sig.append([r.net_of(z).sigma for z in areas])
    nets, sig = np.array(nets), np.array(sig)
    for i, (z, a) in enumerate(areas.items()):
        sd = nets[:, i].std(ddof=1)
        assert 0.8 < sd / sig[:, i].mean() < 1.25, (z, sd, sig[:, i].mean())
        assert abs(nets[:, i].mean() - a) < 4 * sd / np.sqrt(len(nets)), (z, nets[:, i].mean(), a)
        assert sig[:, i].mean() > np.sqrt(a)  # never below the Poisson noise of the peak's own counts


def test_a_peak_left_out_of_the_model_does_not_change_the_sigma_of_the_others(template):
    # Na, Si and Ca in the model; O K (0.52 keV) is in the spectrum and not in the model, as when oxides are taken
    # by stoichiometry. The sigma is counting noise: it stays what it was, and never below the square root of the
    # peak's own counts. (One reduced chi-square for the whole spectrum multiplied every sigma by about 10 here.)
    areas = {NA: 2.0e5, SI: 4.0e5, CA: 1.0e5}
    fams = [(z, "K") for z in areas]
    clean = fitnet.fit(make_spectrum(template, areas, rng=np.random.default_rng(31)), fams)
    far = fitnet.fit(make_spectrum(template, {**areas, 8: 3.0e5}, rng=np.random.default_rng(31)), fams)
    assert far.chi2_reduced > 20 * clean.chi2_reduced  # the misfit is reported, apart from the sigma
    for z in areas:
        assert far.net_of(z).sigma == pytest.approx(clean.net_of(z).sigma, rel=0.02), z
        assert np.sqrt(areas[z]) < far.net_of(z).sigma < 3 * np.sqrt(areas[z]), z
        assert abs(far.net_of(z).net - areas[z]) < 4 * far.net_of(z).sigma, z


def test_a_sparse_spectrum_gives_an_absent_element_a_finite_sigma_and_no_alarm(template):
    # a map pixel: about 200 counts in all, none where the marked element (Ti) would be. Its net must read 0 within
    # a sigma of the order of one count (not 0 +- 0), so that it is 'not detected' and nothing is flagged.
    rng = np.random.default_rng(77)
    for _ in range(40):
        sp = make_spectrum(template, {SI: 150.0}, background=0.02, rng=rng)
        r = fitnet.fit(sp, [(SI, "K"), (22, "K")])
        ti = r.net_of(22)
        assert np.isfinite(ti.sigma) and ti.sigma >= 0.5, ti
        assert abs(ti.net) < 3 * ti.sigma, ti


def test_fit_recovers_known_areas(template):
    areas = {NA: 2.0e5, SI: 4.0e5, CA: 1.0e5}
    sp = make_spectrum(template, areas)
    for refine in (False, True):
        r = fitnet.fit(sp, [(z, "K") for z in areas], refine=refine)
        for z, a in areas.items():
            f = r.net_of(z)
            assert abs(f.net - a) < max(4 * f.sigma, 0.03 * a), (refine, z, f.net, a, f.sigma)


def test_refinement_follows_a_calibration_shift(template):
    areas = {NA: 2.0e5, SI: 4.0e5, CA: 1.0e5}
    sp = make_spectrum(template, areas, shift_ev=8.0)
    r = fitnet.fit(sp, [(z, "K") for z in areas], refine=True)
    assert 4.0 < r.refined["offset_ev"] + 1000 * r.refined["gain_rel"] * 2.0 < 12.0
    for z, a in areas.items():
        assert abs(r.net_of(z).net / a - 1) < 0.03


def test_a_low_energy_line_shift_is_refined_apart_from_the_axis(template):
    # O K 9 eV below its tabulated energy, Na..Ca K in place: the low-line shift takes it, the gain stays near 0
    areas = {8: 6.0e5, NA: 2.0e5, SI: 4.0e5, CA: 1.0e5}
    sp = make_spectrum(template, areas, shifts_ev={8: -9.0}, label="low-shift", rng=np.random.default_rng(1))
    r = fitnet.fit(sp, [(z, "K") for z in areas], refine=True)
    (anchor,) = r.refined["low_line_shifts"]
    assert anchor["line"] == "O K" and -12.0 < anchor["shift_ev"] + r.refined["offset_ev"] < -6.0, r.refined
    assert abs(r.refined["gain_rel"]) < 0.003 and not r.problems, (r.refined, r.problems)
    for z, a in areas.items():
        assert abs(r.net_of(z).net / a - 1) < 0.03, (z, r.net_of(z).net, a)


def test_broadened_peaks_get_their_own_widths_and_keep_their_areas(template):
    # every peak broader than the resolution model by 1000 eV^2, O K by 3000 eV^2 (what incomplete charge collection
    # does to a light-element line): the two refined widths must be the ones the spectrum was written with, and the
    # areas the ones it was written with
    areas = {8: 6.0e5, NA: 2.0e5, SI: 4.0e5, CA: 1.0e5}
    added = {8: 3000.0, NA: 1000.0, SI: 1000.0, CA: 1000.0}
    sp = make_spectrum(template, areas, fwhm2_add_ev2=added, label="broadened", rng=np.random.default_rng(3))
    r = fitnet.fit(sp, [(z, "K") for z in areas], refine=True)
    assert abs(r.refined["fwhm2_add_ev2"] - 1000.0) < 150.0, r.refined
    assert abs(r.refined["low_fwhm2_add_ev2"] - 3000.0) < 300.0, r.refined
    assert not r.problems, r.problems
    for z, a in areas.items():
        assert abs(r.net_of(z).net / a - 1) < 0.02, (z, r.net_of(z).net, a)


def test_secondary_families_are_held_non_negative_and_main_ones_are_not(template):
    # holes in the background at Ca Ll (fitted with Ca K) and at Mg Ka (main family, absent): the free fit makes
    # both negative; Ca L is held at 0, Mg K keeps its negative value
    sp = make_spectrum(template, {NA: 2.0e5, SI: 4.0e5, CA: 1.0e5}, label="secondary", rng=np.random.default_rng(2))
    counts = sp.counts.copy()
    for z, line in ((CA, xrl.L3M1_LINE), (MG, xrl.KA_LINE)):
        dip = np.abs(sp.energy_kev - xrl.LineEnergy(z, line)) < 0.04
        counts[dip] = (counts[dip] * 0.5).astype(np.int64)
    sp = dataclasses.replace(sp, counts=counts)
    fams = [(NA, "K"), (MG, "K"), (SI, "K"), (CA, "K"), (CA, "L")]
    r = fitnet.fit(sp, fams, refine=False)
    by = {(f.z, f.family): f for f in r.families}
    assert r.held_at_zero == ["Ca L"] and by[(CA, "L")].net == 0.0
    assert by[(MG, "K")].net < 0
    for z, a in {NA: 2.0e5, SI: 4.0e5, CA: 1.0e5}.items():
        assert abs(by[(z, "K")].net / a - 1) < 0.03


def test_l_lines_of_an_absent_element_are_not_fitted(template):
    # Ti is absent (no Ti K peak at 4.51 keV): its L family (0.45 keV, between C K and O K) is not fitted, reported
    # with net 0 and the reason; Ca is present, so Ca L stays in the fit (held >= 0)
    TI, C_ = 22, 6
    areas = {C_: 1.0e5, 8: 6.0e5, SI: 4.0e5, CA: 1.0e5}
    sp = make_spectrum(template, areas, label="ti-l-absent", rng=np.random.default_rng(5))
    r = fitnet.fit(sp, [(C_, "K"), (8, "K"), (SI, "K"), (TI, "K"), (TI, "L"), (CA, "K"), (CA, "L")])
    by = {(f.z, f.family): f for f in r.families}
    assert by[(TI, "L")].net == 0.0 and "Ti L (main K family not detected)" in r.held_at_zero
    assert not any(h.startswith("Ca L (main") for h in r.held_at_zero) and by[(CA, "L")].net >= 0
    for z in (C_, 8, SI, CA):
        assert abs(by[(z, "K")].net / areas[z] - 1) < 0.03, (z, by[(z, "K")].net)
    assert [a["line"] for a in r.refined["low_line_shifts"]] == ["C K", "O K"] and not r.problems


def test_a_missing_element_is_reported_and_a_listed_absent_one_too(template):
    sp = make_spectrum(template, {NA: 2.0e5, SI: 4.0e5, P: 6.0e4, CA: 1.0e5})
    # Ca not listed: its Ka (3.69 keV) is found even though the Si Ka + P Ka sum peak (3.75 keV) lies next to it
    up = C.unexplained_peaks(sp, [NA, SI, P])
    assert any(abs(p.energy_kev - xrl.LineEnergy(CA, xrl.KA_LINE)) < 0.05 and p.candidates[0] == "Ca Kα" for p in up)
    # everything listed: nothing unexplained
    assert C.unexplained_peaks(sp, [NA, SI, P, CA]) == []
    # Mg listed but absent: reported; the present elements are not
    fit = fitnet.fit(sp, [(z, "K") for z in (NA, MG, SI, P, CA)])
    assert [f.z for f in C.absent_elements(fit)] == [MG]


def _fake_analysis(tpl, wt: dict[int, float], a_true: dict[int, float], scale: float, label: str):
    sp = make_spectrum(tpl, {z: w * a_true[z] * scale for z, w in wt.items()}, label=label)
    zs = sorted(wt)
    q = QuantResult(z=np.array(zs), shell=["K"] * len(zs), net_cps=np.ones(len(zs)), net_rel_err=np.zeros(len(zs)),
                    wt_frac=np.array([wt[z] for z in zs]), wt_rel_unc=np.zeros(len(zs)), bg_windows_kev=[], raw={},
                    source=sp.source, processing=[])
    return SimpleNamespace(spectrum=sp, quant=q, label=label, h5path=label)


def test_calibration_on_edax_results_then_composition_of_a_new_spectrum(template):
    a_true = {NA: 1.0e6, SI: 1.6e6, CA: 1.3e6}  # counts per unit weight fraction (arbitrary, element dependent)
    cal_set = []
    for i in range(6):
        w = RNG.dirichlet([3, 5, 2])
        cal_set.append(_fake_analysis(template, dict(zip((NA, SI, CA), w)), a_true, RNG.uniform(0.5, 2.0), f"cal{i}"))
    cal = C.calibrate(cal_set, template.hv_kv)
    assert len(cal.used) == 6 and not cal.left_out
    for z in a_true:
        s = cal.of(z)
        assert s.loo_rel_err < 0.03
    # ratios of the sensitivities match the truth
    assert abs((cal.of(SI).a / cal.of(NA).a) / 1.6 - 1) < 0.03
    truth = {NA: 0.15, SI: 0.55, CA: 0.30}
    new = make_spectrum(template, {z: w * a_true[z] * 1.2 for z, w in truth.items()}, label="new")
    comp = C.compose(new, [NA, MG, SI, CA], cal)
    got = {e.z: e for e in comp.elements}
    for z, w in truth.items():
        assert abs(got[z].wt_frac - w) < max(3 * got[z].wt_frac * got[z].rel_unc, 0.01), (z, got[z].wt_frac, w)
    # Mg has no calibration: listed as not quantified, never given a number
    assert got[MG].wt_frac is None and "not quantified" in " ".join(f.message for f in comp.flags)
    # an analysis whose EDAX list misses a strong peak is left out of the calibration
    bad = _fake_analysis(template, {NA: 0.3, SI: 0.7}, a_true, 1.0, "bad")
    bad.spectrum = make_spectrum(template, {NA: 3e5, SI: 1.1e6, CA: 3e5}, label="bad")
    cal2 = C.calibrate(cal_set + [bad], template.hv_kv)
    assert [lab for lab, _ in cal2.left_out] == ["bad"]


def test_calibration_pairs_by_element_links_groups_and_reports_unknown_spread(template):
    a_true = {NA: 1.0e6, SI: 1.6e6, CA: 1.3e6, 15: 0.9e6, 19: 1.1e6, 22: 1.2e6}
    rng = np.random.default_rng(7)
    cal_set = []
    for i in range(5):
        w = rng.dirichlet([3, 5, 2])
        an = _fake_analysis(template, dict(zip((NA, SI, CA), w)), a_true, rng.uniform(0.5, 2.0), f"cal{i}")
        # an EDAX list entry with a shell code that is not K/L/M, first in the list: the weights must stay paired
        q = an.quant
        an.quant = dataclasses.replace(q, z=np.concatenate([[26], q.z]), shell=["?"] + list(q.shell),
                                       wt_frac=np.concatenate([[0.1], 0.9 * q.wt_frac]),
                                       net_cps=np.ones(len(q.z) + 1), net_rel_err=np.zeros(len(q.z) + 1),
                                       wt_rel_unc=np.zeros(len(q.z) + 1))
        cal_set.append(an)
    # P appears in one analysis only: calibrated, spread unknown
    cal_set.append(_fake_analysis(template, {NA: 0.2, SI: 0.4, CA: 0.2, 15: 0.2}, a_true, 1.0, "withP"))
    # two analyses sharing no element with the others: their scale is undetermined
    cal_set += [_fake_analysis(template, {19: 0.5, 22: 0.5}, a_true, 1.0, "KTi1"),
                _fake_analysis(template, {19: 0.3, 22: 0.7}, a_true, 1.3, "KTi2")]
    cal = C.calibrate(cal_set, template.hv_kv)
    assert abs((cal.of(SI).a / cal.of(NA).a) / 1.6 - 1) < 0.03  # misaligned weights would break this ratio
    assert abs((cal.of(CA).a / cal.of(NA).a) / 1.3 - 1) < 0.03
    left = dict(cal.left_out)
    assert set(left) == {"KTi1", "KTi2"} and all("shares no element" in r for r in left.values())
    assert cal.of(19) is None and cal.of(15).n == 1
    comp = C.compose(make_spectrum(template, {NA: 2e5, SI: 6e5, CA: 2e5, 15: 1e5}, label="new"), [NA, SI, 15, CA], cal)
    p = next(e for e in comp.elements if e.z == 15)
    assert p.wt_frac > 0 and not np.isfinite(p.rel_unc)
    assert any("± unknown for P" in f.message for f in comp.flags)


def test_a_strongly_negative_net_is_flagged(template):
    sp = make_spectrum(template, {NA: 3e5, SI: 6e5}, label="dip")
    e = sp.energy_kev
    dip = np.abs(e - xrl.LineEnergy(MG, xrl.KA_LINE)) < 0.05  # a hole in the background where Mg Kα would be
    counts = sp.counts.copy()
    counts[dip] = (counts[dip] * 0.5).astype(np.int64)
    sp = dataclasses.replace(sp, counts=counts)
    cal = C.calibrate([_fake_analysis(template, {NA: 0.4, SI: 0.6}, {NA: 1e6, SI: 1.6e6}, 1.0, f"c{i}")
                       for i in range(2)], template.hv_kv)
    comp = C.compose(sp, [NA, MG, SI], cal)
    assert any("Mg K: negative net counts" in f.message and f.level == "warning" for f in comp.flags)


def test_the_composition_reads_the_same_check_as_auto_id(template):
    """Calcium at 0.15 % of the counts and not marked: under the share the tab's former search started at, above
    the one of Auto ID (at 0.10 % the peak stands at the 8 sigma of that search: found in 7 noise draws of 12,
    at 0.15 % in 12 of 12, and by the former search in none). One search for both: the composition names the
    elements of Auto ID's own list that are not marked, one amber flag each; nothing once they are marked, for
    an element left out on purpose or for the spectra of a map; a plain note, not a flag to check, when the
    peak is fitted under the name of a marked element."""
    from edspresso.core import autoid
    areas = {NA: 3e5, SI: 6e5}
    base = make_spectrum(template, areas, label="glass", rng=np.random.default_rng(31))
    small = 0.0015 * float(base.counts.sum())
    assert autoid.MIN_SHARE < small / float(base.counts.sum()) < C.UNEXPLAINED_MIN_SHARE
    sp = make_spectrum(template, areas | {CA: small}, label="glass with a little Ca",
                       rng=np.random.default_rng(32))
    cal = C.calibrate([_fake_analysis(template, {NA: 0.4, SI: 0.6}, {NA: 1e6, SI: 1.6e6}, 1.0, f"c{i}")
                       for i in range(2)], template.hv_kv)
    assert not [p for p in C.unexplained_peaks(sp, [NA, SI]) if abs(p.energy_kev - 3.69) < 0.05]  # the former search
    auto = autoid.identify(sp)  # what the Auto ID button gives for this spectrum
    assert sorted(f.z for f in auto.found) == [NA, SI, CA] and not auto.left
    assert [p.candidates for p in C.left_out(sp, [f.z for f in auto.found])] == []
    comp = C.compose(sp, [NA, SI], cal)
    (p,) = comp.unexplained
    assert p.candidates == ["Ca Kα"] and abs(p.energy_kev - xrl.LineEnergy(CA, xrl.KA_LINE)) < 0.01
    assert p.text().startswith("Ca is seen in the spectrum (Ca Kα, ") and "not marked" in p.text()
    (flag,) = [f for f in comp.flags if f.message == p.text()]
    assert flag.level == "warning"
    # marked: nothing left out; left out on purpose: not reported; the many spectra of a map: not searched
    assert C.compose(sp, [NA, SI, CA], cal).unexplained == []
    assert C.compose(sp, [NA, SI], cal, not_checked=[CA]).unexplained == []
    quiet = C.compose(sp, [NA, SI], cal, check=False)
    assert quiet.unexplained == [] and not any("seen in the spectrum" in f.message for f in quiet.flags)
    # sulfur in the spectrum, molybdenum marked for it (Mo Lα 14 eV below S Kα). A small peak is in the fit
    # under that name and the fit leaves nothing: a note and nothing to check. A large one is not: a Mo L family
    # has not the shape of a S K family (Lβ1 where sulfur has nothing, nothing at S Kβ), the fit of the marks
    # leaves peaks of tens of sigma and sulfur is a flag (measured over 8 noise draws: 1 to 2.5 sigma left at
    # S Kα for 5 000 counts, 31 to 37 for 100 000). With neither marked, sulfur is a flag
    sulf = make_spectrum(template, areas | {16: 5.0e3}, label="glass with S", rng=np.random.default_rng(34))
    assert 16 in [f.z for f in autoid.identify(sulf).found]
    (q,) = C.left_out(sulf, [NA, SI, 42])
    assert q.covered == "Mo Lα" and "S is seen" in q.text() and "fitted as Mo Lα, which is marked" in q.text()
    assert abs(xrl.LineEnergy(42, xrl.LA1_LINE) - xrl.LineEnergy(16, xrl.KA_LINE)) < 0.02
    noted = C.compose(sulf, [NA, SI, 42], cal)
    assert [f.level for f in noted.flags if f.message == q.text()] == ["info"]
    (q0,) = C.left_out(sulf, [NA, SI])
    assert q0.covered == "" and q0.text().endswith("it is not in the composition")
    much = make_spectrum(template, areas | {16: 1.0e5}, label="glass with much S", rng=np.random.default_rng(35))
    (q1,) = C.left_out(much, [NA, SI, 42])
    assert q1.covered == "" and q1.text().endswith("the fit of Mo Lα, which is marked, leaves a peak there")
    assert [f.level for f in C.compose(much, [NA, SI, 42], cal).flags if f.message == q1.text()] == ["warning"]
    # a peak that no element explains is said as such
    odd = make_spectrum(template, areas, label="odd", rng=np.random.default_rng(33))
    e = odd.energy_kev
    s = np.sqrt(template.resolution_ev ** 2 + 2.5 * (5000.0 - 5898.75)) / 1000 / 2.3548200450309493
    bump = 2.5 * small * template.ev_per_channel / 1000 / (s * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((e - 5.0) / s) ** 2)
    odd = dataclasses.replace(odd, counts=odd.counts + np.round(bump).astype(odd.counts.dtype))
    left = [p.text() for p in C.compose(odd, [NA, SI], cal).unexplained]
    assert left == [t for t in left if "5.00 keV" in t] and len(left) == 1, left
    # ... also when a marked element that is not in the spectrum has a weak line there (Sm Ll, 4.99 keV: the
    # Sm L family has nothing to fit at its main lines, so the fit leaves the peak). A line of a mark at the
    # place is not an explanation
    assert abs(xrl.LineEnergy(62, xrl.LL_LINE) - 5.0) < 0.02
    (q2,) = C.left_out(odd, [NA, SI, 62])
    assert "5.00 keV" in q2.text() and "which is marked, is there and the fit leaves the peak" in q2.text()
    assert [f.level for f in C.compose(odd, [NA, SI, 62], cal).flags if f.message == q2.text()] == ["warning"]


def test_oxide_mol_percent_against_hand_stoichiometry():
    na, si, o = xrl.AtomicWeight(11), xrl.AtomicWeight(14), xrl.AtomicWeight(8)
    # 1 Na2O : 2 SiO2 -> 33.3 / 66.7 mol %
    mass = {8: 5 * o, 11: 2 * na, 14: 2 * si}
    tot = sum(mass.values())
    q = QuantResult(z=np.array([8, 11, 14]), shell=["K"] * 3, net_cps=np.ones(3), net_rel_err=np.zeros(3),
                    wt_frac=np.array([mass[z] / tot for z in (8, 11, 14)]), wt_rel_unc=np.zeros(3), bg_windows_kev=[],
                    raw={}, source="t", processing=[])
    rows = {r.symbol: r for r in quant_table(q, "t").rows}
    assert rows["Na"].oxide == "Na2O" and abs(rows["Na"].oxide_mol_frac - 1 / 3) < 1e-9
    assert abs(rows["Si"].oxide_mol_frac - 2 / 3) < 1e-9
    assert abs(rows["O"].at_frac - 5 / 9) < 1e-9


# ------------------------------------------------------------------------------------------------ real file
def _real(local_values):
    cfg = local_values.get("composition_check") or {}
    path = Path(cfg.get("file", "composition-file-not-set"))
    if not path.is_file():
        pytest.skip(f"composition check file not present: {path}")
    return cfg, open_project(path)


def test_real_file_missing_element_found_and_calibration_accuracy(local_values):
    cfg, p = _real(local_values)
    try:
        an = next(a for _, f, a in p.iter_analyses() if f.name == cfg["field"] and a.quant is not None)
        flags = C.edax_list_flags(an)
        text = " ".join(f.message for f in flags)
        assert f"{cfg['missing']} Kα" in text  # the element EDAX left out
        for sym in cfg["absent"]:
            assert f"{sym} (" in text  # listed by EDAX, no peak
        cal = C.calibrate([a for _, _, a in p.iter_analyses()], an.spectrum.hv_kv)
        assert an.label in [lab for lab, _ in cal.left_out]
        for sym, z in (("O", 8), ("Na", 11), ("Al", 13), ("Si", 14), ("Ca", 20)):
            assert cal.of(z).loo_rel_err < cfg.get("loo_max", 0.15), sym
        from edspresso.io.elements import atomic_number
        zs = [int(z) for z in an.quant.z if int(z) != 6] + [atomic_number(cfg["missing"])]
        comp = C.compose(an.spectrum, zs, cal)
        got = {e.symbol: e for e in comp.elements}
        assert got[cfg["missing"]].detected and got[cfg["missing"]].wt_frac > 0.01
        for sym in cfg["absent"]:
            assert not got[sym].detected
    finally:
        p.close()


# ------------------------------------------------------------------------------------------------ GUI
def test_map_composition_tab_shows_every_basis_and_exports(tmp_path, monkeypatch):
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    errors = []
    monkeypatch.setattr(sys, "excepthook", lambda *exc: errors.append(exc))
    from edspresso.gui.main_window import MainWindow
    w = MainWindow()
    w.resize(1500, 940)
    w.show()
    try:
        w.open_file(DATA / "synthetic_maps.edaxh5")
        app.processEvents()
        p = w.projects[-1]
        man = next(a for _, _, a in p.iter_analyses() if a.is_map)
        mv = w.open_node(p, man, pin=True)
        w.jobs.wait(60)
        mv.bottom.setCurrentWidget(mv.composition)
        mv.composition.refresh(wait=True)
        app.processEvents()
        panel = mv.composition
        assert panel.results and panel.results[0][1] is not None
        seen = {}
        for i in range(panel.basis.count()):
            panel.basis.setCurrentIndex(i)
            if panel.basis.currentData() == "formula":  # atoms per formula: no row until the oxygens are given
                assert panel.rows()[0] == [] and "number of oxygens" in panel.table.item(0, 0).text()
                panel.formula_o.setText("8")
                panel._formula_o_changed()
            names, cells = panel.rows()
            seen[panel.basis.currentData()] = names
            total = 0 if panel.basis.currentData() == "depth" else 1  # depths have no Total row
            assert panel.table.rowCount() == len(names) + total and names
        assert "O" in seen["wt"] and "O" not in seen["oxwt"]
        assert any(n.endswith("O") or "O2" in n or "O3" in n or "O5" in n for n in seen["oxmol"])
        # a box selection: the tab follows the new spectrum
        mv.select_box(2, 12, 3, 15, wait=True)
        panel.refresh(wait=True)
        assert "rows 2" in panel.results[0][0]
        out = panel.export(tmp_path / "comp.csv")
        assert [o.suffix for o in out] == [".csv", ".json"]
        text = out[0].read_text(encoding="utf-8")
        assert "oxide_mol_pct" in text and "leave_one_out_median_rel_err" in text
    finally:
        w.close()
        w.deleteLater()
        app.processEvents()
    assert not errors, [f"{e[0].__name__}: {e[1]}" for e in errors]


def test_a_candidate_whose_other_family_is_also_a_peak_is_listed_first(template):
    # a peak put exactly at Pt Mα (Zr Lα is 8 eV away): Pt is listed first by distance; with a peak at Zr Kα too,
    # Zr goes first. The flank of a strong neighbour is not a second family: Mg Kα beside nothing of Tb stays Mg
    # although Fe Kα stands 130 eV from Tb Lα.
    tpl = dataclasses.replace(template, hv_kv=20.0)
    e = tpl.energy_kev

    def peak(y, e0, area):
        s = _fwhm_ev(tpl.resolution_ev, e0) / 1000 / 2.3548200450309493
        return y + area * (tpl.ev_per_channel / 1000) / (s * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((e - e0) / s) ** 2)

    base = make_spectrum(tpl, {SI: 4.0e5}, label="companions", rng=np.random.default_rng(4))
    pt_ma = xrl.LineEnergy(78, xrl.MA1_LINE)
    y = peak(base.counts.astype(float), pt_ma, 2.0e5)
    alone = dataclasses.replace(base, counts=np.round(y).astype(np.int64), source="test::l-alone")
    with_k = dataclasses.replace(base, source="test::l-and-k", counts=np.round(
        peak(y, xrl.LineEnergy(40, xrl.KA1_LINE), 3.0e3)).astype(np.int64))

    def first(sp, zs, e0):
        (p,) = [p for p in C.unexplained_peaks(sp, zs) if abs(p.energy_kev - e0) < 0.05]
        return p.candidates[0].split()[0]

    assert first(alone, [SI], pt_ma) == "Pt" and first(with_k, [SI], pt_ma) == "Zr"
    fe = make_spectrum(tpl, {MG: 2.0e5, 26: 4.0e5}, label="flank", rng=np.random.default_rng(5))
    assert first(fe, [SI], xrl.LineEnergy(MG, xrl.KA_LINE)) == "Mg"
