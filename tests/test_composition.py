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


def make_spectrum(tpl, areas: dict[int, float], shift_ev=0.0, background=3000.0, noise=True, label="synthetic"):
    """K-family peaks of known total areas (counts) on a curved background."""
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
            s = _fwhm_ev(tpl.resolution_ev, e0) / 1000 / 2.3548200450309493
            y = y + area * r / tot * de / (s * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((e - e0 - shift_ev / 1000) / s) ** 2)
    counts = RNG.poisson(y) if noise else np.round(y)
    return dataclasses.replace(tpl, counts=counts.astype(np.int64), label=label, source=f"test::{label}")


NA, MG, SI, P, CA = 11, 12, 14, 15, 20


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
            names, cells = panel.rows()
            seen[panel.basis.currentData()] = names
            assert panel.table.rowCount() == len(names) + 1  # + Total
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
