"""Element identification helpers, checked against textbook facts (X-ray Data Booklet values, known EDS overlaps),
not against the code that computes them."""

import pytest

from edspresso.core import identify
from edspresso.core import lines as xlines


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
