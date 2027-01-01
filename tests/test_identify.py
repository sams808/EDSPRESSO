"""Element identification helpers, checked against textbook facts (X-ray Data Booklet values, known EDS overlaps),
not against the code that computes them."""

import pytest

from edspresso.core import identify
from edspresso.core import lines as xlines
from tests.test_composition import make_spectrum, template  # noqa: F401  (spectra of known areas; fixture)


def flat_fwhm(e_kev):  # a typical SDD (about 130 eV at Mn Kα), enough for these checks
    return 130.0


def test_iron_k_alpha_is_the_first_candidate_at_6_40_kev():
    c = identify.candidates(6.40, beam_kev=20.0, tol_kev=0.065)
    assert c[0].line.name == "Fe Kα"
    assert c[0].line.energy_kev == pytest.approx(6.404, abs=0.003)  # X-ray Data Booklet Fe Kα1 6.40384 keV
    # what else to look for: Fe Kβ near 7.06 keV and Fe Lα near 0.705 keV
    comp = {ln.label: ln.energy_kev for ln in c[0].companions}
    assert comp["Kβ"] == pytest.approx(7.058, abs=0.003) and comp["Lα"] == pytest.approx(0.705, abs=0.003)


def test_one_entry_per_element_and_marked_first_among_alpha_lines():
    c = identify.candidates(2.30, beam_kev=20.0, tol_kev=0.07, marked={42})
    zs = [x.z for x in c]
    assert len(zs) == len(set(zs))
    assert {16, 42} <= set(zs)  # S Kα 2.307, Mo Lα 2.293
    assert zs[0] == 42  # marked Mo before unmarked S at similar distance


def test_unexcited_lines_are_not_candidates():
    # W Lα 8.40 keV needs the L3 edge (10.2 keV): not excited at 10 kV
    assert 74 not in [x.z for x in identify.candidates(8.40, beam_kev=10.0, tol_kev=0.06)]
    assert 74 in [x.z for x in identify.candidates(8.40, beam_kev=20.0, tol_kev=0.06)]


def test_classic_overlaps_are_reported_and_resolved_pairs_are_not():
    ov = identify.overlaps([16, 42, 82], 20.0, flat_fwhm)
    pairs = {frozenset((o.a.z, o.b.z)) for o in ov}
    assert frozenset((16, 42)) in pairs and frozenset((16, 82)) in pairs  # S Kα / Mo Lα / Pb Mα
    assert all(o.separation_ev < o.fwhm_ev for o in ov)
    assert identify.overlaps([14, 26], 20.0, flat_fwhm) == []  # Si and Fe: nothing within a FWHM
    ti_ba = identify.overlaps([22, 56], 20.0, flat_fwhm)  # Ti Kα 4.511 vs Ba Lα 4.466
    assert any({o.a.label, o.b.label} == {"Kα", "Lα"} for o in ti_ba)


def test_escape_and_sum_peaks():
    esc = {a.parents[0].name: a.energy_kev for a in identify.escape_peaks([26], 20.0)}
    si_ka = xlines.line_by_label(14, "Kα").energy_kev
    assert si_ka == pytest.approx(1.740, abs=0.002)
    assert esc["Fe Kα"] == pytest.approx(6.404 - 1.740, abs=0.004)
    # lines below the Si K edge (1.839 keV) make no escape peak
    assert identify.escape_peaks([8, 11], 20.0) == []
    s = {a.label: a.energy_kev for a in identify.sum_peaks([14], 20.0)}
    assert s["Si Kα ×2"] == pytest.approx(2 * 1.740, abs=0.004)
    assert "silicon" in identify.ESCAPE_NOTE


def test_the_sum_peaks_drawn_are_those_of_the_strong_lines_of_the_spectrum(template):
    """Nineteen marked elements give more than a hundred pairs of alpha lines under the beam energy. The size of a
    sum peak goes as the product of its two lines: the pairs drawn are those of the lines that stand in the
    spectrum, one per place. Truth: the areas put in the spectrum (sodium, silicon and potassium; none of the
    others), the places from xraylib energies written out here."""
    import dataclasses

    import numpy as np
    import xraylib as xrl

    many = [6, 8, 9, 11, 12, 13, 14, 16, 17, 19, 22, 26, 28, 29, 30, 40, 42, 43, 83]
    beam = float(template.hv_kv)
    areas = {11: 2.0e5, 14: 6.0e5, 19: 2.0e5}
    sp = make_spectrum(template, areas, label="three elements", rng=np.random.default_rng(41))
    ka = {z: xrl.LineEnergy(z, xrl.KA_LINE) for z in areas}

    def fwhm_kev(e):  # Fiori & Newbury, as in the spectra of tests/test_composition
        return float(np.sqrt(template.resolution_ev ** 2 + 2.5 * (1000 * e - 1000 * xrl.LineEnergy(25, xrl.KA_LINE)))) / 1000

    every = identify.sum_peaks(many, beam)
    assert len(every) > 100
    assert identify.sum_peaks_shown([], many, beam) == every  # no spectrum: nothing to rank them by
    # the strength of a line: about its counts (the whole K family here: Kβ is under the same filter width only
    # for sodium), and nothing for the lines of elements that are not in the spectrum
    lines = {z: xlines.line_by_label(z, "Kα") for z in (11, 14, 19, 12, 13, 22, 26, 29)}
    strength = dict(zip(lines, identify.line_strengths(sp, lines.values())))
    for z, area in areas.items():
        assert 0.4 * area < strength[z] < 2.0 * area, (z, strength[z], area)
    assert [strength[z] for z in (12, 13, 22, 26, 29)] == [0.0] * 5
    shown = identify.sum_peaks_shown([sp], many, beam)
    places = sorted(ka[a] + ka[b] for a in areas for b in areas if a <= b)  # six sums of the three lines
    assert len(places) == 6 and len(shown) == 6 <= identify.SUM_SHOWN_MAX
    got = sorted(a.energy_kev for a in shown)
    assert all(abs(g - p) <= fwhm_kev(p) / 2 for g, p in zip(got, places)), (got, places)
    # one marker per place: no two closer than half a detector width
    assert all(b - a > fwhm_kev(a) / 2 for a, b in zip(got, got[1:]))
    # a line that stands in the spectrum and whose products stay far under the largest: seen, and not drawn
    weak = make_spectrum(template, areas | {26: 1.0e3}, noise=False, label="a little iron")
    fe = xlines.line_by_label(26, "Kα")
    assert identify.line_strengths(weak, [fe])[0] > 0
    largest = max(areas.values()) ** 2
    assert 2 * 1.0e3 * max(areas.values()) < identify.SUM_SHOWN_SHARE * largest / 2  # by the areas put in
    assert not [a for a in identify.sum_peaks_shown([weak], many, beam) if fe in a.parents]
    strong = make_spectrum(template, areas | {26: 6.0e4}, noise=False, label="iron")
    assert 2 * 6.0e4 * max(areas.values()) > 5 * identify.SUM_SHOWN_SHARE * largest
    assert [a.label for a in identify.sum_peaks_shown([strong], many, beam) if fe in a.parents]
    # several spectra: a pair is drawn when one of them holds it
    both = identify.sum_peaks_shown([sp, strong], many, beam)
    assert [a for a in both if fe in a.parents] and len(both) <= identify.SUM_SHOWN_MAX
    # two marked lines on one peak are that peak once. Aluminium and silicon in the spectrum, bromine marked and
    # absent (Br Lα 7 eV under Al Kα): the largest sum peak is aluminium with itself (4 : 2 : 0.25 by the areas
    # put in), and the list is the one without bromine. Counted as two peaks, "Al Kα + Br Lα" came first
    al = make_spectrum(template, {13: 4.0e5, 14: 1.0e5}, label="Al and Si", rng=np.random.default_rng(7))
    with_br = identify.sum_peaks_shown([al], [13, 14, 35], beam)
    assert [a.label for a in with_br] == [a.label for a in identify.sum_peaks_shown([al], [13, 14], beam)]
    assert [a.label for a in with_br] == ["Al Kα ×2", "Al Kα + Si Kα", "Si Kα ×2"]
    # channels four times wider (the spectrum rebinned here): the lines still count. With half a detector width
    # as the window, two channels were left in it and every line under 3 keV read 0
    n = 4
    wide = dataclasses.replace(sp, counts=sp.counts[:sp.counts.size // n * n].reshape(-1, n).sum(axis=1),
                               energy_kev=sp.energy_kev[:sp.counts.size // n * n].reshape(-1, n).mean(axis=1),
                               ev_per_channel=n * sp.ev_per_channel)
    rebinned = dict(zip(lines, identify.line_strengths(wide, lines.values())))
    for z, area in areas.items():
        assert 0.4 * area < rebinned[z] < 2.0 * area, (z, rebinned[z], area)
    assert [rebinned[z] for z in (12, 13, 22, 26, 29)] == [0.0] * 5


def test_the_escape_fraction_is_the_integral_it_stands_for():
    """The closed form against the double integral written out and done numerically (scipy): absorption depth of
    the photon, direction of the Si Kα photon, loss through the entrance face."""
    import numpy as np
    import xraylib as xrl
    from scipy import integrate
    # Si Kα at the energy of the app's line table: xraylib's weighted Kα lies 0.2 eV lower, which moves mu_K and
    # the result by up to 3e-4 and would hide a smaller error of the closed form behind the tolerance
    mu_k = xrl.CS_Total(14, identify.xlines.line_by_label(14, "Kα").energy_kev)
    emitted = xrl.FluorYield(14, xrl.K_SHELL) * xrl.RadRate(14, xrl.KA_LINE) * (1 - 1 / xrl.JumpFactor(14, xrl.K_SHELL))
    for e_kev in (1.85, 2.31, 4.51, 8.05, 15.0):
        mu = xrl.CS_Total(14, e_kev)
        # u = mu t (depth in mean free paths), c = cosine to the outward normal; half of the directions go out.
        # The depth is integrated to 50 decay lengths of the integrand at each direction: towards grazing exit it
        # is a spike at the surface, which a fixed upper limit makes the quadrature step over
        a = mu_k / mu
        geo, _ = integrate.dblquad(lambda u, c: 0.5 * np.exp(-u) * np.exp(-a * u / c), 1e-9, 1.0,
                                   0.0, lambda c: 50.0 / (1.0 + a / c))
        assert identify.escape_fraction(e_kev) == pytest.approx(emitted * geo, rel=1e-8), e_kev
    assert identify.escape_fraction(1.74) == 0.0 and identify.escape_fraction(1.0) == 0.0  # below the Si K edge
    k = [identify.escape_fraction(e) for e in (1.85, 2.3, 3.7, 6.4, 8.0)]
    assert k == sorted(k, reverse=True) and 0.01 < k[0] < 0.02 and k[-1] < 0.003  # falls with the energy


def test_the_escape_fraction_is_that_of_the_literature():
    """G. I. Johansson, X-Ray Spectrom. 11 (1982) 194, Table 2: counts of the escape peak over escape plus
    full-energy peak of a Si(Li) detector at five energies, calculated there (the same expression with other
    absorption coefficients, a fluorescence yield of 0.0482 and (r - 1)/r = 0.918) and measured on
    single-element foils (the curve fitted to the measurements, known to 1 to 5 %). The tolerance is the
    uncertainty the paper gives for its calculation, 10 % at the least (fluorescence yield and absorption
    coefficients); the exact form is held by the integral of the test above."""
    table2 = {4.0: (0.00791, 0.00816), 5.0: (0.00527, 0.00544), 6.0: (0.00355, 0.00374),
              8.0: (0.00174, 0.00187), 10.0: (0.00094, 0.00104)}  # keV: (calculated, measured)
    for e_kev, (calculated, measured) in table2.items():
        k = identify.escape_fraction(e_kev)
        assert k == pytest.approx(calculated, rel=0.10), e_kev
        assert k == pytest.approx(measured, rel=0.10), e_kev
        assert measured == pytest.approx(0.0614 / e_kev - 0.00858 + 0.000347 * e_kev, abs=1.5e-5)  # as copied


def test_an_escape_or_sum_peak_is_named_by_a_key_that_reads_back():
    arts = identify.escape_peaks([8, 14, 26], 20.0) + identify.sum_peaks([8, 14, 26], 20.0)
    assert arts and len({a.key for a in arts}) == len(arts)
    for a in arts:
        assert identify.artefact_of(a.key, 20.0) == a
    fe_esc = next(a for a in arts if a.label == "Fe Kα esc")
    assert identify.artefact_of(fe_esc.key, 5.0) is None  # Fe K is not excited at 5 kV
    assert identify.artefact_of("escape|8:Kα", 20.0) is None  # O Kα lies below the Si K edge: no escape peak
    for bad in ("", "sum", "sum|8:Kα", "escape|x:Kα", "sum|8:Kα+14:nothing", "other|8:Kα"):
        assert identify.artefact_of(bad, 20.0) is None, bad
