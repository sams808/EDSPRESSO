"""Peak fit: companion families (Cu L next to Cu K) and light-element K lines with no peak.

Spectra are built from Gaussians of known area at xraylib energies, written out independently of fitnet (the
helpers of tests/test_peak_areas.py): the fit must return those areas, leave the asked families untouched when it
adds a companion, and report a light-element line with no peak as not fitted instead of fitting the curvature of the
spectrum under it."""

import dataclasses

import numpy as np
import xraylib as xrl

from edspresso.core import fitnet
from tests.test_peak_areas import _gauss, _spectrum, template  # noqa: F401  (helpers and fixture)

C, O, SI, K, CU = 6, 8, 14, 19, 29
K_CODES = [xrl.KA_LINE, xrl.KB_LINE]
L_CODES = [xrl.LA_LINE, xrl.LB1_LINE, xrl.LB2_LINE, xrl.LG1_LINE, xrl.LL_LINE]


def _family_peaks(z, family, beam, area):
    """[(energy, area)] of a family with the weights the fit uses, taken here from xraylib directly."""
    out = []
    for code in (K_CODES if family == "K" else L_CODES):
        try:
            e = xrl.LineEnergy(z, code)
            w = xrl.RadRate(z, code) if family == "K" else xrl.CS_FluorLine_Kissel_Cascade(z, code, beam)
        except ValueError:
            continue
        if e > 0.05 and w > 0:
            out.append((e, w))
    tot = sum(w for _, w in out)
    return [(e, area * w / tot) for e, w in out]


def test_the_other_family_of_a_detected_element_is_fitted_and_leaves_the_asked_one_alone(template):
    beam = template.hv_kv
    main = fitnet.default_family(CU, beam)
    other = "L" if main == "K" else "K"
    a_main, a_other, a_si = 4.0e5, 6.0e5, 1.0e6
    peaks = (_family_peaks(CU, main, beam, a_main) + _family_peaks(CU, other, beam, a_other)
             + [(xrl.LineEnergy(SI, xrl.KA_LINE), a_si)])
    sp = _spectrum(template, peaks, "Cu K and L")
    dec = fitnet.decompose(sp, [SI, CU])
    names = [(f.name, f.companion) for f in dec.fit.families]
    assert names == [("Si K", False), (f"Cu {main}", False), (f"Cu {other}", True)]
    comp = dec.fit.families[-1]
    assert abs(comp.net - a_other) < max(3 * comp.sigma, 0.03 * a_other), (comp.net, comp.sigma)
    # the asked families: the numbers of the fit without companions, to the last digit
    alone = fitnet.fit(sp, fitnet.display_families([SI, CU], beam))
    for f in alone.families:
        g = next(x for x in dec.fit.families if (x.z, x.family) == (f.z, f.family))
        assert (g.net, g.sigma) == (f.net, f.sigma)
    assert dec.fit.net_of(CU).family == main  # the element's own entry stays its main family
    assert abs(dec.fit.net_of(CU).net - a_main) < 0.03 * a_main
    # drawn, and named in the record
    assert any(c.family.companion for c, _, _ in fitnet.drawn_segments(dec))
    assert dec.fit.record()["companion_families"]["families"] == [f"Cu {other}"]


def test_no_companion_without_a_peak_and_none_for_a_family_without_its_alpha_line(template):
    beam = template.hv_kv
    main = fitnet.default_family(CU, beam)
    # Cu main family only; potassium K lines with a carbon peak next to where K L l lies (0.26 keV)
    peaks = (_family_peaks(CU, main, beam, 4.0e5) + _family_peaks(K, "K", beam, 5.0e5)
             + [(xrl.LineEnergy(C, xrl.KA_LINE), 5.0e4), (xrl.LineEnergy(SI, xrl.KA_LINE), 1.0e6)])
    sp = _spectrum(template, peaks, "no companion")
    for zs in ([SI, K, CU], [C, SI, K, CU]):
        dec = fitnet.decompose(sp, zs)
        assert [f.name for f in dec.fit.families if f.companion] == []
    c = fitnet.decompose(sp, [C, SI, K, CU]).fit.net_of(C)
    assert abs(c.net - 5.0e4) < max(3 * c.sigma, 0.03 * 5.0e4), (c.net, c.sigma)


def _with_ramp(sp, e_top_kev):
    """The spectrum plus a convex ramp rising to e_top_kev and gone above it (the shape of a low-energy tail)."""
    e = sp.energy_kev
    ramp = np.where(e <= e_top_kev, 4000.0 * np.exp((e - e_top_kev) / 0.12), 0.0)
    return dataclasses.replace(sp, counts=sp.counts + np.round(ramp).astype(np.int64))


def test_a_light_element_line_with_no_peak_is_not_fitted(template):
    e_o = xrl.LineEnergy(O, xrl.KA_LINE)
    a_o, a_si = 1.5e6, 1.0e6
    sp = _with_ramp(_spectrum(template, [(e_o, a_o), (xrl.LineEnergy(SI, xrl.KA_LINE), a_si)], "ramp"), e_o - 0.08)
    r = fitnet.fit(sp, fitnet.display_families([C, O, SI], template.hv_kv))
    c = r.net_of(C)
    assert r.no_peak == [(C, "K")] and c.net == 0 and c.sigma > 0
    assert "C K (no peak at the line)" in r.held_at_zero
    assert all("C K" not in p for p in r.problems)
    # no C K reference in the fit: O K and Si K are the fit without carbon
    alone = fitnet.fit(sp, fitnet.display_families([O, SI], template.hv_kv))
    assert r.net_of(O).net == alone.net_of(O).net and r.net_of(SI).net == alone.net_of(SI).net
    dec = fitnet.decompose(sp, [C, O, SI])
    assert all(seg[0].family.z != C for seg in fitnet.drawn_segments(dec))


def test_a_carbon_peak_far_below_its_line_is_found(template):
    # C K 35 eV below its tabulated energy (incomplete charge collection), O K 10 eV below, on a straight background
    e_c, e_o = xrl.LineEnergy(C, xrl.KA_LINE), xrl.LineEnergy(O, xrl.KA_LINE)
    a_c, a_o, a_si = 6.0e4, 1.5e6, 1.0e6
    sp = _spectrum(template, [(e_c - 0.035, a_c), (e_o - 0.010, a_o), (xrl.LineEnergy(SI, xrl.KA_LINE), a_si)],
                   "C low")
    r = fitnet.fit(sp, fitnet.display_families([C, O, SI], template.hv_kv))
    shifts = {a["line"]: a["shift_ev"] for a in r.refined["low_line_shifts"]}
    assert abs(shifts["C K"] + 35) < 5 and abs(shifts["O K"] + 10) < 3, shifts
    c = r.net_of(C)
    assert abs(c.net - a_c) < max(3 * c.sigma, 0.03 * a_c), (c.net, c.sigma)
    assert r.no_peak == [] and all("search limit" not in p for p in r.problems), r.problems
