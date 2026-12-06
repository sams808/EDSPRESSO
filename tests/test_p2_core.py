"""P2 core: line data, ROI integration, normalization, quant conversions.

Checks are against invariances and closed-form cases (not against the code's own output)."""

from dataclasses import replace

import numpy as np
import pytest

from edspresso.core import lines as xl
from edspresso.core.quant import oxide_formula, quant_table
from edspresso.core.spectrum import ROI, default_roi, fwhm_ev, integrate_roi, normalize, ratio
from edspresso.export.spectrum import read_msa, write_msa, write_spectrum_csv
from edspresso.io.model import QuantResult, Spectrum
from edspresso.io.units import energy_axis_kev


def make_spec(counts, lt=100.0, res=128.0, hv=15.0):
    counts = np.asarray(counts, dtype=np.int32)
    return Spectrum(counts=counts, energy_kev=energy_axis_kev(len(counts), 10.0), ev_per_channel=10.0, offset_ev=0.0,
                    live_time_s=lt, preset_value_s=120.0, count_rate_kcps=counts.sum() / lt / 1000,
                    dead_time_recorded=None, hv_kv=hv, wd_mm=10.0, takeoff_deg=35.0, elevation_deg=35.0,
                    resolution_ev=res, collect_time=None, z_identified=[], peak_ids=[], header={}, source="synthetic",
                    label="synthetic")


def test_line_energies_come_from_xraylib_and_match_edax_peak_ids():
    # EDAX's own peak-ID energies in the reference file (independent table) agree with xraylib within 5 eV
    for z, label, edax in [(8, "Kα", 0.525), (11, "Kα", 1.041), (34, "Lα", 1.379), (16, "Kα", 2.308), (20, "Kα", 3.692)]:
        assert xl.line_by_label(z, label).energy_kev == pytest.approx(edax, abs=0.005)
    assert "xraylib" in xl.SOURCE


def test_excitation_filter():
    # Se K edge 12.66 keV: Kα excited at 15 kV, not at 10 kV
    assert any(ln.label == "Kα" for ln in xl.excited_lines(34, 15.0))
    assert not any(ln.label == "Kα" for ln in xl.excited_lines(34, 10.0))
    assert xl.main_line(34, 15.0).label == "Lα"  # overvoltage of Se K < 2 -> L line by default
    assert xl.main_line(14, 15.0).label == "Kα"


def test_resolution_model_reference_point():
    sp = make_spec(np.zeros(4096))
    mn = xl.line_by_label(25, "Kα").energy_kev
    assert fwhm_ev(sp, mn) == pytest.approx(128.0)
    assert fwhm_ev(sp, 1.0) < 128.0 < fwhm_ev(sp, 8.0)


def test_roi_flat_background_is_removed_exactly():
    # constant continuum 50/channel + 1000 counts in channel 300: net must be exactly 1000
    c = np.full(4096, 50)
    c[300] += 1000
    sp = make_spec(c)
    r = integrate_roi(sp, ROI("x", 2.95, 3.05, (2.7, 2.8), (3.2, 3.3)))
    assert r.n_channels == 11 and r.gross == 11 * 50 + 1000
    assert r.net == pytest.approx(1000.0)
    # sigma^2 = gross + var(bg); bg = 11 * mean, var(mean) = sum/n^2 per window, linear interp
    assert r.net_sigma**2 == pytest.approx(r.gross + r.background_sigma**2)


def test_roi_linear_background_is_removed_exactly():
    e = energy_axis_kev(4096, 10.0)
    c = np.round(1000 + 100 * e).astype(int)  # exactly linear continuum, integer-valued at 10 eV steps
    sp = make_spec(c)
    r = integrate_roi(sp, ROI("x", 4.0, 4.2, (3.5, 3.7), (4.5, 4.7)))
    assert r.net == pytest.approx(0.0, abs=1e-6)
    assert not r.flags


def test_negative_net_is_flagged_not_dropped():
    c = np.full(4096, 50)
    c[260:280] = 500  # bump inside the left background window only
    r = integrate_roi(make_spec(c), ROI("x", 2.95, 3.05, (2.6, 2.8), (3.2, 3.3)))
    assert r.net < 0
    assert any(f.level == "error" and "negative net" in f.message for f in r.flags)


def test_ratio_propagation_and_flags():
    c = np.full(4096, 0)
    c[100] = 400
    c[200] = 100
    sp = make_spec(c)
    a = integrate_roi(sp, ROI("a", 0.99, 1.01))
    b = integrate_roi(sp, ROI("b", 1.99, 2.01))
    r, s, flags = ratio(a, b)
    assert r == pytest.approx(4.0) and s == pytest.approx(4 * np.sqrt(1 / 400 + 1 / 100)) and not flags
    bad = replace(b, net=-5.0)
    assert any(f.level == "error" for f in ratio(a, bad)[2])


def test_default_roi_avoids_lines():
    sp = make_spec(np.full(4096, 10))
    se = xl.line_by_label(34, "Lα")
    roi = default_roi(sp, se, avoid_z=[11, 34])  # Na Kα 1.041 keV and Se's own lines nearby
    for w in (roi.bg_left_kev, roi.bg_right_kev):
        if w is None:
            continue
        for z in (11, 34):
            for ln in xl.excited_lines(z, 15.0):
                if ln.rank <= 2:
                    tol = fwhm_ev(sp, ln.energy_kev) / 1000
                    assert not (w[0] - tol <= ln.energy_kev <= w[1] + tol), (w, ln)
    assert roi.lo_kev < se.energy_kev < roi.hi_kev


def test_normalizations():
    c = np.arange(4096) % 7
    sp = make_spec(c, lt=50.0)
    y, lab, rec = normalize(sp, "live_time")
    assert np.allclose(y, c / 50.0) and "s$^{-1}$" in lab and rec["divisor_live_time_s"] == 50.0
    y, _, _ = normalize(sp, "total")
    assert y.sum() == pytest.approx(1.0)
    y, _, rec = normalize(sp, "window", (1.0, 2.0))
    assert y[(sp.energy_kev >= 1.0) & (sp.energy_kev <= 2.0)].sum() == pytest.approx(1.0)
    assert np.array_equal(sp.counts, c)  # input untouched


def _q(z, wt):
    n = len(z)
    return QuantResult(z=np.array(z), shell=["K"] * n, net_cps=np.ones(n), net_rel_err=np.full(n, 0.01),
                       wt_frac=np.array(wt, dtype=float), wt_rel_unc=np.full(n, 0.05), bg_windows_kev=[], raw={},
                       source="synthetic")


def test_quant_stoichiometric_sio2():
    # pure SiO2 from xraylib weights: at% must be exactly 1/3, 2/3; oxide total 100 %; O stoich = O measured
    a_si, a_o = xl.atomic_weight(14), xl.atomic_weight(8)
    w_si = a_si / (a_si + 2 * a_o)
    t = quant_table(_q([8, 14], [1 - w_si, w_si]), "SiO2", valences={"Si": 4})
    at = {r.symbol: r.at_frac for r in t.rows}
    assert at["Si"] == pytest.approx(1 / 3) and at["O"] == pytest.approx(2 / 3)
    assert t.oxide_sum_unnorm == pytest.approx(1.0)
    assert t.o_stoich_wt_frac == pytest.approx(t.o_measured_wt_frac)
    assert next(r for r in t.rows if r.symbol == "Si").oxide == "SiO2"


def test_quant_na2so4_and_exclusions():
    a_na, a_s, a_o = xl.atomic_weight(11), xl.atomic_weight(16), xl.atomic_weight(8)
    m = 2 * a_na + a_s + 4 * a_o
    t = quant_table(_q([8, 11, 16], [4 * a_o / m, 2 * a_na / m, a_s / m]), "Na2SO4", valences={"Na": 1, "S": 6})
    assert t.oxide_sum_unnorm == pytest.approx(1.0)  # Na2O + SO3 = Na2SO4
    assert t.o_stoich_wt_frac == pytest.approx(t.o_measured_wt_frac)
    t2 = quant_table(_q([6, 8, 14], [0.2, 0.4, 0.4]), "C", valences={"Si": 4, "C": None})
    assert t2.excluded == ["C"] and any("C (20.00 wt%)" in f.message for f in t2.flags)


def test_oxide_formulas():
    assert oxide_formula("Na", 1)[0] == "Na2O" and oxide_formula("B", 3)[0] == "B2O3"
    assert oxide_formula("S", 6)[0] == "SO3" and oxide_formula("Ca", 2)[0] == "CaO" and oxide_formula("Re", 7)[0] == "Re2O7"


def test_msa_and_csv_roundtrip(tmp_path):
    rng = np.random.default_rng(1)
    sp = make_spec(rng.poisson(30, 4096))
    kw, x, y = read_msa(write_msa(sp, tmp_path / "s.msa"))
    assert np.array_equal(y, sp.counts) and x[104] == 1040.0
    assert kw["NPOINTS"] == "4096" and kw["XUNITS"] == "eV" and kw["DATATYPE"] == "XY" and kw["LIVETIME"] == "100"
    assert all(len(l) <= 80 for l in (tmp_path / "s.msa").read_text(encoding="ascii").splitlines())
    p = write_spectrum_csv(sp, tmp_path / "s.csv")
    rows = [l for l in p.read_text(encoding="utf-8").splitlines() if not l.startswith("#")]
    assert rows[0] == "energy_keV,counts"
    data = np.array([[float(v) for v in l.split(",")] for l in rows[1:]])
    assert np.array_equal(data[:, 1], sp.counts) and np.allclose(data[:, 0], sp.energy_kev)
