"""Tools of the Composition tab: mean and scatter over the spectra shown, conductive coat, atoms per formula, oxygen
measured against the oxygen of the oxides, nominal composition.

Independent checks:
- `core.quant.spread` against Python's `statistics` module and a closed form;
- the Mean and SD (n) columns of the tab against `statistics` applied here to the compositions themselves, and
  against the export (what is shown is what is exported);
- the scatter between repeated Poisson realisations of one glass (written here from its composition: Gaussians of
  tests/test_composition, no code shared with the fit) against the counting noise the tab quotes for one spectrum;
- a glass under a gold coat, written here from its composition with the Au M lines added on top: the composition
  must come back, and be that of the same glass with no coat;
- atoms per formula: ideal minerals written from their formulas with xraylib's atomic weights (albite, anorthite,
  forsterite, pyrope) must give back the integers of the formula; in the tab, the cells against the calculation by
  hand (moles, half the valence in oxygens);
- oxygen check: 1 for stoichiometric oxides, n/5 for Na2Si2O5 written with n oxygens, and the numbers of the line
  of the notes by hand from the at % table;
- nominal composition: each basis against closed forms (SiO2, Na2O.2SiO2, albite as its oxides, FeO listed as
  Fe2O3), and in the tab against the glass the spectra were written from, itself written by hand stoichiometry in
  tests/test_matrix_standards: the measured mean must fall on the typed composition within its own noise.
"""

import csv
import dataclasses
import math
import statistics
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import xraylib as xrl

from edspresso.core import composition as C
from edspresso.core import matrix
from edspresso.core import standards as S
from edspresso.core.quant import (atoms_per_oxygens, formula_atoms, load_valences, nominal_in_basis, oxide_units,
                                  oxygen_check, spread)
from edspresso.io import open_project
from edspresso.io.model import QuantResult
from tests.test_composition import _fwhm_ev, make_spectrum
from tests.test_matrix_standards import GLASS, P_REF, _library, _oxide_comp

DATA = Path(__file__).parent / "data"
O, F, NA, MG, AL, SI, P, CA, CR, FE, PD, AU = 8, 9, 11, 12, 13, 14, 15, 20, 24, 26, 46, 79
SYM = {O: "O", NA: "Na", AL: "Al", SI: "Si", CA: "Ca", FE: "Fe"}


@pytest.fixture(scope="module")
def template():
    p = open_project(DATA / "synthetic.edaxh5")
    sp = next(a.spectrum for _, _, a in p.iter_analyses() if a.spectrum is not None)
    yield sp
    p.close()


@pytest.fixture(scope="module")
def app():
    from PySide6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _emitted(template, true: dict, zs, seed: int, label: str, counts_per_cps_na: float = 80.0):
    """A spectrum of a sample of mass fractions `true`: K peak areas written from the composition with the matrix
    factors of core.matrix and the arbitrary pure-element intensities of tests/test_matrix_standards."""
    kv, toa = float(template.hv_kv), float(template.takeoff_deg)
    areas = {z: counts_per_cps_na * P_REF[z] * true[z] * matrix.zaf(true, z, "K", kv, toa).intensity
             / matrix.zaf({z: 1.0}, z, "K", kv, toa).intensity for z in zs if true.get(z)}
    return make_spectrum(template, areas, label=label, rng=np.random.default_rng(seed))


def _calibration(template):
    return S.calibration(_library(float(template.hv_kv), float(template.takeoff_deg)))


def _ratio_calibration(template, a_counts: dict, rel_sd: float = 0.03):
    """A calibration without matrix correction: wt_i = (net_i / a_i) / sum, a = counts per unit weight fraction."""
    return C.Calibration(float(template.hv_kv), {(z, "K"): C.Sensitivity(z, "K", a, rel_sd, 5, float("nan"))
                                                for z, a in a_counts.items()}, [], [], "ratios, test")


def _workspace():
    """What a Composition tab needs of the main window, outside a window: jobs run at once, a silent status bar."""
    return SimpleNamespace(statusBar=lambda: SimpleNamespace(showMessage=lambda *a, **k: None),
                           jobs=SimpleNamespace(run_now=lambda work: work(lambda f: None, lambda: False)))


def _panel(app, results, basis: str = "wt"):
    """A Composition tab outside a window, showing compositions computed here: [(label, Composition)]."""
    from edspresso.gui.composition_panel import CompositionPanel
    panel = CompositionPanel(_workspace(), "test")
    panel.results = [(lab, comp, "") for lab, comp in results]
    panel.basis.setCurrentIndex(panel.basis.findData(basis))
    panel.render()
    return panel


def _column(panel, head: str) -> dict[str, str]:
    """{row name: text} of the column with this header."""
    t = panel.table
    c = [t.horizontalHeaderItem(i).text() for i in range(t.columnCount())].index(head)
    return {t.item(r, 0).text(): (t.item(r, c).text() if t.item(r, c) else "") for r in range(t.rowCount())}


def _tip(panel, head: str, row: str) -> str:
    t = panel.table
    c = [t.horizontalHeaderItem(i).text() for i in range(t.columnCount())].index(head)
    r = [t.item(i, 0).text() for i in range(t.rowCount())].index(row)
    return t.item(r, c).toolTip()


# ------------------------------------------------------------------------------------------------ mean and SD
def test_spread_is_the_mean_and_sample_sd_of_the_statistics_module():
    rng = np.random.default_rng(3)
    for n in (2, 3, 7, 40):
        x = [float(v) for v in rng.normal(12.0, 0.8, n)]
        sig = [float(v) for v in rng.uniform(0.2, 0.9, n)]
        s = spread(x, sig)
        assert s.n == n and s.mean == pytest.approx(statistics.mean(x), rel=1e-12)
        assert s.sd == pytest.approx(statistics.stdev(x), rel=1e-12)
        assert s.sem == pytest.approx(statistics.stdev(x) / math.sqrt(n), rel=1e-12)
        assert s.median_sigma == pytest.approx(statistics.median(sig), rel=1e-12)
        assert s.ratio == pytest.approx(statistics.stdev(x) / statistics.median(sig), rel=1e-12)
    # closed form: 1..5 has mean 3 and variance 10 / 4
    s = spread([1, 2, 3, 4, 5], [0.5] * 5)
    assert (s.mean, s.sd, s.sem, s.ratio) == pytest.approx((3.0, math.sqrt(2.5), math.sqrt(0.5), math.sqrt(10.0)))
    one = spread([4.2], [0.1])
    assert one.n == 1 and one.mean == 4.2 and math.isnan(one.sd) and math.isnan(one.sem) and math.isnan(one.ratio)
    assert spread([]) is None
    # a sigma that is not known is not in the median; none known: no ratio, the mean and the SD stay
    assert spread([1.0, 2.0, 4.0], [0.3, float("nan"), 0.5]).median_sigma == pytest.approx(0.4)
    none = spread([1.0, 2.0], [float("nan"), None])
    assert math.isnan(none.ratio) and none.sd == pytest.approx(statistics.stdev([1.0, 2.0]))
    with pytest.raises(ValueError):
        spread([1.0, float("nan")])


def test_mean_and_sd_columns_are_those_of_the_compositions_and_of_the_export(template, app, tmp_path):
    cal = _calibration(template)
    zs = [O, NA, AL, SI, CA, FE]  # Fe has no reference in this library: a row with no value
    comps = []
    for k in range(5):
        true = dict(GLASS) if k else {z: w for z, w in GLASS.items() if z != CA}  # the first spectrum has no Ca
        sp = _emitted(template, true, [O, NA, AL, SI, CA], 100 + k, f"s{k}")
        comps.append((sp.label, C.compose(sp, zs, cal)))
    assert not comps[0][1].elements[zs.index(CA)].detected and comps[1][1].elements[zs.index(CA)].detected
    panel = _panel(app, comps)
    heads = [panel.table.horizontalHeaderItem(i).text() for i in range(panel.table.columnCount())]
    assert heads[-2:] == ["Mean", "SD (n)"] and len(heads) == 1 + 2 * 5 + 2
    out = panel.export(tmp_path / "composition.csv")
    with out[0].open(encoding="utf-8", newline="") as fh:
        exported = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    assert {r["spectrum"] for r in exported} == {"s0", "s1", "s2", "s3", "s4", "Mean", "SD"}
    from edspresso.core.quant import quant_table
    tables = [{r.z: r for r in quant_table(c.quant, lab).rows} for lab, c in comps]
    of = {"wt": lambda e, r: e.wt_frac, "at": lambda e, r: r.at_frac, "oxwt": lambda e, r: r.oxide_wt_frac,
          "oxmol": lambda e, r: r.oxide_mol_frac}
    column = {"wt": "wt_pct", "at": "at_pct", "oxwt": "oxide_wt_pct", "oxmol": "oxide_mol_pct"}
    for basis in ("wt", "at", "oxwt", "oxmol"):
        panel.basis.setCurrentIndex(panel.basis.findData(basis))
        mean, sd = _column(panel, "Mean"), _column(panel, "SD (n)")
        means = []
        for z in (NA, AL, SI, CA) + ((O,) if basis in ("wt", "at") else ()):
            name = SYM[z] if basis in ("wt", "at") else tables[1][z].oxide
            # the values of the compositions themselves, with the statistics module: nothing of the tab's arithmetic
            vals = [100 * of[basis](e, t[z]) for (lab, c), t in zip(comps, tables) for e in c.elements
                    if e.z == z and e.detected]
            assert len(vals) == (4 if z == CA else 5)
            means.append(statistics.mean(vals))
            assert mean[name] == f"{statistics.mean(vals):.2f}", (basis, name)
            assert sd[name] == f"{statistics.stdev(vals):.2f} ({len(vals)})", (basis, name)
            tip = _tip(panel, "Mean", name)
            assert f"standard error of the mean {statistics.stdev(vals) / math.sqrt(len(vals)):.2g} (SD/√n)" in tip
            assert ("not detected in 1" in tip) == (z == CA)
            # the export carries the same two numbers, in the column of the basis
            (m,) = [r for r in exported if r["spectrum"] == "Mean" and r["element"] == SYM[z]]
            (s,) = [r for r in exported if r["spectrum"] == "SD" and r["element"] == SYM[z]]
            assert f"{float(m[column[basis]]):.2f}" == mean[name] and int(m["n_spectra"]) == len(vals)
            assert f"{float(s[column[basis]]):.2f} ({s['n_spectra']})" == sd[name]
        # Fe is not quantified: no mean, and said; the total of the Mean column is the sum of the means (of the
        # means themselves, not of the cells as rounded: four spectra of 100 % must not read 99.99)
        fe = "Fe" if basis in ("wt", "at") else next(n for n in mean if n.startswith("Fe"))
        assert mean[fe] == "" and sd[fe] == "" and "No value" in _tip(panel, "Mean", fe)
        assert mean["Total"] == f"{sum(means):.2f}", (basis, mean["Total"], sum(means))
    (m,) = [r for r in exported if r["spectrum"] == "Mean" and r["element"] == "Fe"]
    assert m["wt_pct"] == "" and m["n_spectra"] == "0"
    # the copy is the table, the two columns included
    from PySide6.QtGui import QGuiApplication
    panel.basis.setCurrentIndex(panel.basis.findData("wt"))
    panel.copy()
    lines = QGuiApplication.clipboard().text().splitlines()
    assert lines[0].split("\t")[-2:] == ["Mean", "SD (n)"]
    assert lines[1 + panel.rows()[0].index("Si")].split("\t")[-2:] == [_column(panel, "Mean")["Si"],
                                                                        _column(panel, "SD (n)")["Si"]]
    # the Analysed depth basis and a single spectrum have no such columns, and the export of one spectrum no such rows
    panel.basis.setCurrentIndex(panel.basis.findData("depth"))
    assert "Mean" not in [panel.table.horizontalHeaderItem(i).text() for i in range(panel.table.columnCount())]
    assert panel.summary() == []
    single = _panel(app, comps[1:2])
    assert [single.table.horizontalHeaderItem(i).text() for i in range(single.table.columnCount())][1:] == [
        "s1 (wt %)", "± (1σ)"]
    from edspresso.export.tables import composition_rows
    assert {r["spectrum"] for r in composition_rows(comps[1:2])} == {"s1"}


def test_mean_and_sd_leave_out_a_spectrum_that_repeats_counts_of_another(template, app, tmp_path):
    # four spectra and their sum shown together: the sum holds the counts of the four, so Mean and SD (n) are those
    # of the four, the sum keeps its column, and the table says what it left out
    from edspresso.core import stats
    from edspresso.export.tables import composition_rows
    cal = _calibration(template)
    zs = [O, NA, AL, SI, CA]
    spectra = [_emitted(template, dict(GLASS), zs, 300 + k, f"s{k}") for k in range(4)]
    total = stats.add_spectra(spectra, "Sum")
    four = [(sp.label, C.compose(sp, zs, cal)) for sp in spectra]
    five = [("Sum", C.compose(total, zs, cal))] + four
    alone, mixed = _panel(app, four), _panel(app, five)
    assert mixed.repeats() == {0: 1} and alone.repeats() == {}
    for basis in ("wt", "at", "oxwt", "oxmol"):
        for p in (alone, mixed):
            p.basis.setCurrentIndex(p.basis.findData(basis))
        assert _column(mixed, "Mean") == _column(alone, "Mean") and _column(mixed, "SD (n)") == _column(alone, "SD (n)")
    for p in (alone, mixed):
        p.basis.setCurrentIndex(p.basis.findData("wt"))
    vals = [100 * e.wt_frac for _, c in four for e in c.elements if e.z == SI]
    assert _column(mixed, "SD (n)")["Si"] == f"{statistics.stdev(vals):.2f} (4)"
    assert _column(mixed, "Sum (wt %)")["Si"] != ""  # the sum is shown
    assert "Not in the mean: Sum (shares counts with s0)" in _tip(mixed, "Mean", "Si")
    assert "Not in the mean" not in _tip(alone, "Mean", "Si")
    said = mixed.notes_html(five, [])
    assert "Not in Mean, SD (n) and Δ: Sum (shares counts with s0). They are taken over the 4 other spectra." in said
    assert "Not in Mean" not in alone.notes_html(four, [])
    # the difference with a nominal composition is that of the four as well
    for p in (alone, mixed):
        p.nominal.setText("SiO2 70, Na2O 15, CaO 9, Al2O3 6")
        p.nominal.editingFinished.emit()
    assert _column(mixed, "Δ") == _column(alone, "Δ") and _column(alone, "Δ")["Si"] != ""
    assert "Not in the mean: Sum (shares counts with s0)" in _tip(mixed, "Δ", "Si")
    # the export: the rows of the sum, and the Mean and SD of the four
    rows5, rows4 = composition_rows(five), composition_rows(four)
    assert sum(r["spectrum"] == "Sum" for r in rows5) == len(zs)
    for name in ("Mean", "SD"):
        got = {r["element"]: r for r in rows5 if r["spectrum"] == name}
        ref = {r["element"]: r for r in rows4 if r["spectrum"] == name}
        for el, r in ref.items():
            assert got[el]["wt_pct"] == r["wt_pct"] and got[el]["n_spectra"] == r["n_spectra"] == 4, (name, el)
    (m,) = [r for r in rows5 if r["spectrum"] == "Mean" and r["element"] == "Si"]
    assert m["note"].endswith("; not in the mean: Sum (shares counts with s0)")
    # a sum and one of its parts: one measurement, so no Mean and no SD; nothing is said until a difference with a
    # nominal composition is shown, which is then that of the part alone
    two, part = _panel(app, [five[0], four[0]]), _panel(app, four[:1])
    heads = [two.table.horizontalHeaderItem(i).text() for i in range(two.table.columnCount())]
    assert "Mean" not in heads and two.summary() == []
    assert "Not in Mean" not in two.notes_html([five[0], four[0]], [])
    for p in (two, part):
        p.nominal.setText("SiO2 70, Na2O 15, CaO 9, Al2O3 6")
        p.nominal.editingFinished.emit()
    assert _column(two, "Δ") == _column(part, "Δ") and _column(two, "Δ")["Si"] != ""
    assert ("Not in Mean, SD (n) and Δ: Sum (shares counts with s0). Δ is that of the one spectrum left."
            in two.notes_html([five[0], four[0]], []))
    assert {r["spectrum"] for r in composition_rows([five[0], four[0]])} == {"Sum", "s0"}


def _scatter(tip: str, what: str) -> float:
    """The number k of 'Scatter between spectra = k × the <what> of one spectrum' in a tooltip."""
    (line,) = [ln for ln in tip.splitlines() if f"× the {what} of one spectrum" in ln]
    return float(line.split("=")[1].split("×")[0])


def test_scatter_of_repeated_spectra_is_their_counting_noise_and_a_changing_sample_stands_out(template, app):
    # Monte Carlo, nothing in common with the formulas: 30 Poisson realisations of one glass, quantified as ratios
    # (w_i = r_i / sum r, r = net / sensitivity, no matrix correction). The standard deviation between them must be
    # the counting noise of the peaks carried through that normalisation: relative variance
    # (1 - w_i)^2 c_i^2 + sum_j w_j^2 c_j^2 with c the relative counting noise of each peak (a major element
    # scatters less than its own peak). An SD from 30 values is known to 1 / sqrt(58) = 13 %. It must also be far
    # below the full ± of one spectrum, which holds the 3 % spread given to the sensitivities.
    zs = [O, NA, AL, SI, CA]
    a_counts = {z: 80.0 * P_REF[z] for z in zs}  # counts per unit weight fraction
    cal = _ratio_calibration(template, a_counts)

    def spectrum(true, seed, label):
        return make_spectrum(template, {z: true[z] * a_counts[z] for z in zs}, label=label,
                             rng=np.random.default_rng(seed))

    same = [(f"r{k}", C.compose(spectrum(GLASS, 500 + k, f"r{k}"), zs, cal)) for k in range(30)]
    panel = _panel(app, same)
    c = {z: statistics.median(e.sigma / e.net for _, comp in same for e in comp.elements if e.z == z) for z in zs}
    for z in zs:
        tip = _tip(panel, "SD (n)", SYM[z])
        want = math.sqrt((1 - GLASS[z]) ** 2 * c[z] ** 2 + sum(GLASS[j] ** 2 * c[j] ** 2 for j in zs if j != z)) / c[z]
        assert 0.6 < _scatter(tip, "counting noise") / want < 1.5, (SYM[z], want, tip)
        assert _scatter(tip, "uncertainty") < 0.2, (SYM[z], tip)
    # six spectra of that glass and six of a glass with 3 wt % of its SiO2 moved to Na2O: Na and Si now differ by
    # many times the counting noise
    other = _oxide_comp({"Na2O": (NA, 2, 1, 18.0), "Al2O3": (AL, 2, 3, 6.0), "SiO2": (SI, 1, 2, 67.0),
                         "CaO": (CA, 1, 1, 9.0)})
    mixed = same[:6] + [(f"x{k}", C.compose(spectrum(other, 600 + k, f"x{k}"), zs, cal)) for k in range(6)]
    panel = _panel(app, mixed)
    for z in (NA, SI):
        assert _scatter(_tip(panel, "SD (n)", SYM[z]), "counting noise") > 5.0, SYM[z]


# ------------------------------------------------------------------------------------------------ coating
PHOSPHATE = {NA: 0.20, AL: 0.10, SI: 0.25, P: 0.30, CA: 0.15}  # weight fractions of the measured elements
A_COUNTS = {z: 4.0e6 for z in PHOSPHATE}  # counts per unit weight fraction
AU_M_COUNTS = 4.0e5  # a third of the P K peak


def _with_m_family(sp, z: int, area: float, rng, codes=(xrl.MA1_LINE, xrl.MB_LINE, xrl.MG_LINE)):
    """The spectrum with the M alpha, beta and gamma lines of an element added (or the lines `codes`): Gaussians
    written here at xraylib's energies, the area shared out by xraylib's fluorescence cross sections at the beam
    energy, Poisson noise."""
    e, kv = sp.energy_kev, float(sp.hv_kv)
    lines = [(xrl.LineEnergy(z, ln), xrl.CS_FluorLine_Kissel_Cascade(z, ln, kv)) for ln in codes]
    y = np.zeros_like(e)
    for e0, w in lines:
        s = _fwhm_ev(sp.resolution_ev, e0) / 1000 / 2.3548200450309493
        y += (area * w / sum(w for _, w in lines) * (sp.ev_per_channel / 1000) / (s * np.sqrt(2 * np.pi))
              * np.exp(-0.5 * ((e - e0) / s) ** 2))
    return dataclasses.replace(sp, counts=sp.counts + rng.poisson(y))


def _phosphate(template, seed: int, coat_counts: float = 0.0, label: str = "phosphate"):
    rng = np.random.default_rng(seed)
    sp = make_spectrum(template, {z: w * A_COUNTS[z] for z, w in PHOSPHATE.items()}, label=label, rng=rng)
    return _with_m_family(sp, AU, coat_counts, rng) if coat_counts else sp


def test_a_metal_coat_stays_in_the_peak_fit_and_out_of_the_composition(template):
    # a phosphate glass under gold: Au M alpha stands 1.4 FWHM from P K alpha. The spectrum is written from the
    # composition; with Au given as the coat the composition must come back, and Au must have none.
    cal = _ratio_calibration(template, A_COUNTS)
    zs = sorted(PHOSPHATE)
    sp = _phosphate(template, 8, AU_M_COUNTS)
    coated = C.compose(sp, zs, cal, coating=[AU])
    got = {e.z: e for e in coated.elements}
    assert sum(got[z].wt_frac for z in zs) == pytest.approx(1.0, abs=1e-12)
    for z in zs:
        assert abs(got[z].wt_frac / PHOSPHATE[z] - 1) < max(4 * got[z].sigma / got[z].net, 0.005), (z, got[z].wt_frac)
    au = got[AU]
    assert au.coating and au.wt_frac is None and au.rel_unc is None and au.family == "M" and au.detected
    assert abs(au.net - AU_M_COUNTS) < 4 * au.sigma  # the counts written, found by the fit
    assert AU not in coated.quant.z and "Au M" not in [ln.name for ln in coated.depth.lines]
    assert coated.record["coating"]["elements"] == ["Au"]
    said = [f for f in coated.flags if "left out as coating" in f.message]
    assert len(said) == 1 and said[0].level == "info" and said[0].message.startswith("Au left out")
    assert "absorption of the sample's X-rays in the coat is not corrected" in said[0].message
    assert not any("not quantified" in f.message or "not detected" in f.message for f in coated.flags)
    # the spectrum holds the glass and gold and nothing else: with gold stated, the check of what the marks leave
    # out has nothing to say (the search from nothing does not know of the coat and reads Au Mγ as another
    # element); with gold not stated, something that is not marked is in the spectrum, and it says so
    assert C.left_out(sp, zs, [AU]) == [] and C.left_out(sp, zs + [AU]) == []
    assert not any("not marked" in f.message or "no element explains" in f.message for f in coated.flags)
    unstated = C.left_out(sp, zs)
    assert unstated and all(abs(p.energy_kev - 2.3) < 0.4 and not p.covered for p in unstated)  # among the Au M lines
    # why it stays in the fit: with Au out of the fit, its counts move the neighbours (P by several %)
    bare = {e.z: e for e in C.compose(sp, zs, cal).elements}
    assert abs(bare[P].wt_frac / PHOSPHATE[P] - 1) > 0.05 and AU not in bare
    assert any("not marked" in f.message and f.level == "warning" for f in C.compose(sp, zs, cal).flags)
    # the same glass with no gold on it: the coat is looked for, not found, and the composition is that without it
    clean = _phosphate(template, 8)
    none = {e.z: e for e in C.compose(clean, zs, cal, coating=[AU]).elements}
    plain = {e.z: e for e in C.compose(clean, zs, cal).elements}
    assert none[AU].coating and not none[AU].detected and none[AU].wt_frac is None and "no peak found" in none[AU].note
    for z in zs:
        assert abs(none[z].wt_frac - plain[z].wt_frac) < plain[z].wt_frac * plain[z].sigma / plain[z].net, z
        # and under the coat the glass reads as it does bare, within the counting noise of the two spectra
        assert abs(got[z].wt_frac - plain[z].wt_frac) < 4 * plain[z].wt_frac * math.hypot(
            plain[z].sigma / plain[z].net, got[z].sigma / got[z].net), z
    # an element both entered as not measured and given as the coat is refused, as when it is marked
    with pytest.raises(RuntimeError, match="unmark it or remove the entry"):
        C.compose(sp, zs, dataclasses.replace(cal, matrix={"kv": cal.kv, "toa_deg": 35.0}),
                  C.parse_not_measured("Au 2"), coating=[AU])


@pytest.mark.parametrize("kv", [25.0, 30.0])
def test_a_gold_coat_is_fitted_by_its_m_lines_when_its_main_family_is_l(template, kv):
    # From 25 kV on the main line of gold is Au L, and the lines that sit on P K are still Au M. A thin coat shows
    # its M lines and no L line above the noise: the M family must be in the fit all the same (it was not: P read
    # 27 wt % for 30, with no warning).
    from edspresso.core import fitnet
    hot = dataclasses.replace(template, hv_kv=kv)
    assert fitnet.default_family(AU, kv) == "L"
    cal = _ratio_calibration(hot, A_COUNTS)
    zs = sorted(PHOSPHATE)
    sp = _phosphate(hot, 8, AU_M_COUNTS)  # gold written as M lines only
    coated = C.compose(sp, zs, cal, coating=[AU])
    got = {e.z: e for e in coated.elements}
    assert sum(got[z].wt_frac for z in zs) == pytest.approx(1.0, abs=1e-12)
    for z in zs:
        assert abs(got[z].wt_frac / PHOSPHATE[z] - 1) < max(4 * got[z].sigma / got[z].net, 0.005), (z, got[z].wt_frac)
    au = got[AU]
    assert au.coating and au.wt_frac is None and au.family == "L" and au.detected  # seen by its M lines
    assert abs(au.net) < 4 * au.sigma  # no L line was written
    m = next(f for f in fitnet.fit(sp, [(z, "K") for z in zs] + [(AU, "L"), (AU, "M")], known=(AU,)).families
             if (f.z, f.family) == (AU, "M"))
    assert abs(m.net - AU_M_COUNTS) < 4 * m.sigma  # the counts written, found by the fit
    said = coated.record["coating"]["families_in_the_fit"]["Au"]
    assert [w.split()[1] for w in said] == ["L", "M"] and f"Au M {m.net:.0f} ± {m.sigma:.0f} counts" in said
    assert "Au M" in au.note and "no peak found" not in au.note
    # the rule of the peak fit for an element that is searched for, not stated: M is not fitted without its L line
    plain = fitnet.fit(sp, [(z, "K") for z in zs] + [(AU, "L"), (AU, "M")])
    assert any(h.startswith("Au M (main L family not detected") for h in plain.held_at_zero)
    # the same glass with no gold on it: nothing found, and the composition is that without the coat
    clean = _phosphate(hot, 8)
    none = {e.z: e for e in C.compose(clean, zs, cal, coating=[AU]).elements}
    bare = {e.z: e for e in C.compose(clean, zs, cal).elements}
    assert none[AU].coating and not none[AU].detected and "no peak found" in none[AU].note
    for z in zs:
        assert abs(none[z].wt_frac - bare[z].wt_frac) < 2 * bare[z].wt_frac * bare[z].sigma / bare[z].net, z


def test_a_chromium_coat_is_fitted_by_its_l_lines_under_o_k(template):
    # Cr K is the main line at 15 kV; Cr L alpha stands 47 eV above O K alpha. With Cr K alone in the fit the L
    # counts went to oxygen (O 50.5 wt % for 46.5). The L family is fitted too, with or without K lines seen.
    zs = [O, NA, AL, SI, CA]
    a_counts = {z: 80.0 * P_REF[z] for z in zs}
    cal = _ratio_calibration(template, a_counts)
    o_area = GLASS[O] * a_counts[O]
    l_codes, k_codes = (xrl.LA1_LINE, xrl.LB1_LINE, xrl.LL_LINE), (xrl.KA1_LINE, xrl.KA2_LINE, xrl.KB1_LINE)
    for with_k in (True, False):
        rng = np.random.default_rng(21)
        glass = make_spectrum(template, {z: GLASS[z] * a_counts[z] for z in zs}, label="glass", rng=rng)
        sp = _with_m_family(glass, CR, 0.2 * o_area, rng, l_codes)  # Cr L: a fifth of the O K peak
        if with_k:
            sp = _with_m_family(sp, CR, 0.2 * o_area, rng, k_codes)
        comp = C.compose(sp, zs, cal, coating=[CR])
        got = {e.z: e for e in comp.elements}
        total = sum(GLASS[z] for z in zs)
        for z in zs:
            truth = GLASS[z] / total
            assert abs(got[z].wt_frac / truth - 1) < max(4 * got[z].sigma / got[z].net, 0.005), (with_k, z)
        cr = got[CR]
        assert cr.coating and cr.family == "K" and cr.detected and cr.wt_frac is None
        said = comp.record["coating"]["families_in_the_fit"]["Cr"]
        assert said[0].startswith("Cr K ") and said[1].startswith("Cr L ") and "not fitted" not in said[1]
        # why: without the coat's L lines in the fit, oxygen takes their counts
        if with_k:
            bare = {e.z: e for e in C.compose(sp, zs, cal).elements}
            assert bare[O].wt_frac / (GLASS[O] / total) - 1 > 0.05


def test_coating_choice_reads_the_former_setting_and_says_what_is_fitted(app):
    from edspresso.gui.composition_panel import COATINGS, CompositionPanel, coating_setting
    from edspresso.gui.widgets import settings
    st = settings()
    try:
        st.remove("composition/coating")
        st.remove("composition/leave_out_c")
        assert coating_setting() == "C"  # a new installation: carbon left out, as the box was ticked by default
        st.setValue("composition/leave_out_c", "false")
        assert coating_setting() == "None"
        st.setValue("composition/leave_out_c", "true")
        assert coating_setting() == "C"
        st.setValue("composition/coating", "Au-Pd")  # the new key wins over the old one
        assert coating_setting() == "Au-Pd"
        panel = CompositionPanel(_workspace(), "test")
        assert [panel.coating.itemText(i) for i in range(panel.coating.count())] == [
            "None", "C", "Au", "Au-Pd", "Pt", "Ir", "Cr"] == [text for _k, text, *_ in COATINGS]
        assert panel.coating.currentData() == "Au-Pd" and panel.coating.toolTip()
        assert all("absorption" in panel.coating.itemData(i, 3) for i in range(1, panel.coating.count()))  # ToolTipRole
        panel.zs = [6, O, NA, SI, AU]
        assert (panel.used_zs(), panel.coat_zs()) == ([6, O, NA, SI], [AU])  # Pd is not marked: nothing to fit
        seen = []
        panel.inputs_changed.connect(lambda: seen.append(panel.coating.currentData()))
        for key, used, coat in (("C", [O, NA, SI, AU], []), ("None", [6, O, NA, SI, AU], []),
                                ("Au", [6, O, NA, SI], [AU]), ("Pt", [6, O, NA, SI, AU], []),
                                ("Cr", [6, O, NA, SI, AU], [])):
            panel.coating.setCurrentIndex(panel.coating.findData(key))
            assert (panel.used_zs(), panel.coat_zs()) == (used, coat), key
            assert st.value("composition/coating") == key
        assert seen == ["C", "None", "Au", "Pt", "Cr"]  # the map layers computed from the composition follow
        assert st.value("composition/leave_out_c") == "true"  # the old key is left as it was
    finally:
        st.remove("composition/coating")
        st.remove("composition/leave_out_c")


def test_composition_tab_shows_the_coat_as_a_row_without_value_and_exports_it(template, app, tmp_path, monkeypatch):
    import json
    from edspresso.gui import composition_panel as CP
    from edspresso.gui.widgets import settings
    cal = _ratio_calibration(template, A_COUNTS)
    monkeypatch.setattr(CP, "calibration_for", lambda project, kv: cal)
    zs = sorted(PHOSPHATE)
    sp = _phosphate(template, 8, AU_M_COUNTS, "coated")
    panel = CP.CompositionPanel(_workspace(), "test")
    try:
        panel.method.setCurrentIndex(panel.method.findData("file"))
        panel.basis.setCurrentIndex(panel.basis.findData("wt"))
        panel.coating.setCurrentIndex(panel.coating.findData("Au"))
        panel.set_inputs([("coated", sp, object())], zs + [AU])
        panel.refresh(wait=True)
        comp = panel.results[0][1]
        want = C.compose(sp, zs, cal, coating=[AU])  # what the tab computes is this call
        assert [(e.z, e.wt_frac, e.coating) for e in comp.elements] == [(e.z, e.wt_frac, e.coating)
                                                                        for e in want.elements]
        for basis, name_p in (("wt", "P"), ("at", "P"), ("oxwt", "P2O5"), ("oxmol", "P2O5")):
            panel.basis.setCurrentIndex(panel.basis.findData(basis))
            names, cells = panel.rows()
            val, pm, tip = cells[names.index("Au")][0]  # the same row in every basis
            assert (val, pm) == ("—", "coating") and "Au M: net" in tip and "Not corrected" in tip, (basis, tip)
            assert cells[names.index(name_p)][0][0] not in ("", "—", "n.d.")
            assert _column(panel, "coated (" + ("mol %)" if basis == "oxmol" else basis[-2:] + " %)"))["Total"] in (
                "100.00", "99.99", "100.01")
        assert "Au left out as coating" in panel.notes.text() and "not marked" not in panel.notes.text()
        out = panel.export(tmp_path / "coated.csv")
        with out[0].open(encoding="utf-8", newline="") as fh:
            rows = {r["element"]: r for r in csv.DictReader(line for line in fh if not line.startswith("#"))}
        assert rows["Au"]["coating"] == "True" and rows["Au"]["wt_pct"] == "" and float(rows["Au"]["net_counts"]) > 0
        assert rows["P"]["coating"] == "False" and float(rows["P"]["wt_pct"]) == pytest.approx(
            100 * comp.elements[zs.index(P)].wt_frac)
        side = json.loads(out[1].read_text(encoding="utf-8"))
        assert side["spectra"][0]["record"]["coating"]["elements"] == ["Au"]
        # the composition handed to the map layers (depth, calculated BSE) is the same, and follows the coat
        compose, sig_au = panel.composer(object())
        assert [e.wt_frac for e in compose(sp)[0].elements] == [e.wt_frac for e in comp.elements]
        # gold-palladium with Pd not marked: said in plain words, with the way to mark it
        panel.coating.setCurrentIndex(panel.coating.findData("Au-Pd"))
        panel.refresh(wait=True)
        assert "Pd not marked" in panel.notes.text() and f"mark:{PD}" in panel.notes.text()
        assert panel.composer(object())[1] == sig_au  # Pd is not marked: the same fit, the same composition
        # no coat: gold is an element of the sample again, here one with no calibration
        panel.coating.setCurrentIndex(panel.coating.findData("None"))
        panel.basis.setCurrentIndex(panel.basis.findData("wt"))
        panel.refresh(wait=True)
        names, cells = panel.rows()
        assert cells[names.index("Au")][0][:2] == ("—", "") and "Au not quantified" in panel.notes.text()
        assert panel.composer(object())[1] != sig_au
        # carbon: out of the fit and of the table, as the former box did
        panel.coating.setCurrentIndex(panel.coating.findData("C"))
        panel.set_inputs([("coated", sp, object())], [6] + zs)
        panel.refresh(wait=True)
        assert "C" not in panel.rows()[0] and "C left out (coating)" in panel.notes.text()
        assert 6 not in [e.z for e in panel.results[0][1].elements]
    finally:
        settings().remove("composition/coating")
        settings().setValue("composition/basis", "oxwt")
        settings().setValue("composition/method", "file")


# ------------------------------------------------------------------------------------------------ atoms per formula
def _weights(formula: dict[int, int]) -> dict[int, float]:
    """Mass fractions of a formula given as {Z: atoms}, from xraylib's atomic weights."""
    mass = {z: n * xrl.AtomicWeight(z) for z, n in formula.items()}
    return {z: m / sum(mass.values()) for z, m in mass.items()}


def test_atoms_per_formula_of_ideal_minerals_are_their_formulas():
    valences, _ = load_valences()
    assert (valences["Na"], valences["Mg"], valences["Al"], valences["Si"], valences["Ca"], valences["Fe"]) == (
        1, 2, 3, 4, 2, 3)  # the table shipped with the app; the closed forms below are for these
    minerals = [({NA: 1, AL: 1, SI: 3, O: 8}, "albite NaAlSi3O8"), ({CA: 1, AL: 2, SI: 2, O: 8}, "anorthite"),
                ({MG: 2, SI: 1, O: 4}, "forsterite Mg2SiO4"), ({MG: 3, AL: 2, SI: 3, O: 12}, "pyrope Mg3Al2Si3O12")]
    for formula, name in minerals:
        wt = _weights(formula)
        cations = {z: w for z, w in wt.items() if z != O}
        units = oxide_units(wt, valences)
        assert O not in units
        for given in (wt, cations, {z: 7.3 * w for z, w in cations.items()}):  # with or without O, on any scale
            got = atoms_per_oxygens(given, units, formula[O])
            assert set(got) == set(cations), name
            for z in cations:
                assert got[z] == pytest.approx(formula[z], abs=1e-6), (name, z)
        on32 = atoms_per_oxygens(wt, units, 4 * formula[O])  # four formula units
        assert all(on32[z] == pytest.approx(4 * formula[z], abs=1e-6) for z in cations), name
    # an element with no valence (F) is not in the formula and takes nothing from the others
    wt = {**_weights({NA: 1, AL: 1, SI: 3, O: 8}), F: 0.02}
    got = atoms_per_oxygens(wt, oxide_units(wt, valences), 8)
    assert F not in got and (got[NA], got[AL], got[SI]) == pytest.approx((1.0, 1.0, 3.0), abs=1e-6)
    # fayalite Fe2SiO4: with the table's Fe2O3 the charges give 5 oxygens for 2 Fe + Si, so 1.6 Fe and 0.8 Si on
    # 4 O; with FeO entered as the compound (as typed, whatever the table says) the formula comes back
    wt = _weights({FE: 2, SI: 1, O: 4})
    got = atoms_per_oxygens(wt, oxide_units(wt, valences), 4)
    assert (got[FE], got[SI]) == pytest.approx((1.6, 0.8), abs=1e-6)
    units = oxide_units(wt, valences, {FE: ("FeO", 0.5)})
    assert units[FE] == pytest.approx((1.0, 1.0)) and units[SI] == (1.0, 2.0)
    got = atoms_per_oxygens(wt, units, 4)
    assert (got[FE], got[SI]) == pytest.approx((2.0, 1.0), abs=1e-6)
    assert oxide_units([5, 3], valences, {5: ("B2O3", 0.1), 3: ("Li", 0.01)}) == {
        5: pytest.approx((2.0, 3.0)), 3: pytest.approx((1.0, 0.0))}  # an element entered alone brings no oxygen
    # through a quant result (what the tab and the export call)
    wt = _weights({CA: 1, AL: 2, SI: 2, O: 8})
    zs = sorted(wt)
    q = QuantResult(z=np.array(zs), shell=["K"] * len(zs), net_cps=np.ones(len(zs)), net_rel_err=np.zeros(len(zs)),
                    wt_frac=np.array([wt[z] for z in zs]), wt_rel_unc=np.zeros(len(zs)), bg_windows_kev=[], raw={},
                    source="t", processing=[])
    assert formula_atoms(q, 8) == {AL: pytest.approx(2.0, abs=1e-6), SI: pytest.approx(2.0, abs=1e-6),
                                   CA: pytest.approx(1.0, abs=1e-6)}
    # nothing to count on, or no oxygens: refused
    for bad_wt, n in (({F: 1.0}, 8), (wt, 0), (wt, -8), (wt, float("nan"))):
        with pytest.raises(ValueError):
            atoms_per_oxygens(bad_wt, oxide_units(bad_wt, valences), n)


def test_atoms_per_formula_basis_waits_for_the_oxygens_then_gives_the_formula(template, app, tmp_path):
    # albite written from its formula (weights of the atoms, K peaks), O measured too
    zs = [O, NA, AL, SI]
    albite = _weights({NA: 1, AL: 1, SI: 3, O: 8})
    a_counts = {z: 4.0e6 for z in zs}
    cal = _ratio_calibration(template, a_counts)
    comps = [(f"ab{k}", C.compose(make_spectrum(template, {z: albite[z] * a_counts[z] for z in zs}, label=f"ab{k}",
                                                rng=np.random.default_rng(40 + k)), zs, cal)) for k in range(2)]
    panel = _panel(app, comps[:1], "wt")
    assert panel.formula_o.isHidden() and panel.formula_label.isHidden()  # shown in its basis only
    panel.basis.setCurrentIndex(panel.basis.findData("formula"))
    assert not panel.formula_o.isHidden() and panel.formula_o.text() == "" and panel._formula_o is None  # no default
    assert panel.rows() == ([], []) and panel.table.rowCount() == 1
    assert panel.table.item(0, 0).text() == "Enter the number of oxygens of the formula (O per formula)"
    assert "Enter the number of oxygens" in panel.notes.text()
    panel.formula_o.setText("eight")
    panel._formula_o_changed()
    assert "O per formula:" in panel.notes.text() and "not a number of oxygens" in panel.notes.text()
    assert panel.rows() == ([], [])
    panel.formula_o.setText("8,0")  # a decimal comma is read
    panel._formula_o_changed()
    names, cells = panel.rows()
    assert names == ["Na", "Al", "Si"]  # no O row: it is the 8 oxygens of the unit
    assert panel.table.horizontalHeaderItem(0).text() == "Element"
    assert panel.table.horizontalHeaderItem(1).text() == "ab0 (atoms per 8 O)"
    by = {e.z: e for e in comps[0][1].elements}
    # by hand from the weight fractions found: half an oxygen per Na, one and a half per Al, two per Si
    moles = {z: by[z].wt_frac / xrl.AtomicWeight(z) for z in (NA, AL, SI)}
    oxygens = 0.5 * moles[NA] + 1.5 * moles[AL] + 2.0 * moles[SI]
    for name, z, ideal in (("Na", NA, 1.0), ("Al", AL, 1.0), ("Si", SI, 3.0)):
        val, pm, _tip = cells[names.index(name)][0]
        atoms = 8.0 * moles[z] / oxygens
        assert val == f"{atoms:.3f}" and pm == f"{atoms * by[z].rel_unc:.3f}", (name, val, pm)
        assert abs(atoms - ideal) < max(4 * ideal * by[z].sigma / by[z].net, 0.002), (name, val)  # and it is albite
    total = float(_column(panel, "ab0 (atoms per 8 O)")["Total"])
    assert total == pytest.approx(5.0, abs=0.01)  # five cations in a feldspar
    assert "8 oxygens" in panel.notes.text() and "a measured O is not used" in panel.notes.text()
    # two spectra: mean and SD in atoms, three decimals; and the export carries the same numbers
    both = _panel(app, comps, "formula")
    both.formula_o.setText("8")
    both._formula_o_changed()
    mean, sd = _column(both, "Mean"), _column(both, "SD (n)")
    out = both.export(tmp_path / "albite.csv")
    with out[0].open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    for name in ("Na", "Al", "Si"):
        vals = [float(r["atoms_per_formula"]) for r in rows if r["element"] == name and r["spectrum"].startswith("ab")]
        shown = [float(_column(both, f"ab{k} (atoms per 8 O)")[name]) for k in range(2)]
        assert [f"{v:.3f}" for v in vals] == [f"{v:.3f}" for v in shown]
        assert mean[name] == f"{statistics.mean(vals):.3f}" and sd[name] == f"{statistics.stdev(vals):.3f} (2)"
        (m,) = [r for r in rows if r["element"] == name and r["spectrum"] == "Mean"]
        assert f"{float(m['atoms_per_formula']):.3f}" == mean[name] and float(m["o_per_formula"]) == 8.0
    assert all(float(r["o_per_formula"]) == 8.0 for r in rows)
    (o_row,) = [r for r in rows if r["element"] == "O" and r["spectrum"] == "ab0"]
    assert o_row["atoms_per_formula"] == ""  # by stoichiometry: not a measured row
    from edspresso.export.tables import composition_rows
    assert {r["atoms_per_formula"] for r in composition_rows(comps)} == {""}  # no oxygens given: nothing invented
    assert {r["o_per_formula"] for r in composition_rows(comps)} == {""}


# ------------------------------------------------------------------------------------------------ oxygen check
def test_oxygen_check_is_one_for_a_stoichiometric_oxide_and_counts_the_oxygen_atoms():
    valences, _ = load_valences()
    for formula in ({SI: 1, O: 2}, {NA: 2, SI: 2, O: 5}, {NA: 1, AL: 1, SI: 3, O: 8}, {CA: 1, AL: 2, SI: 2, O: 8}):
        wt = _weights(formula)
        ratio, measured, needed = oxygen_check(wt, oxide_units(wt, valences))
        atoms = sum(formula.values())
        assert ratio == pytest.approx(1.0, abs=1e-9)
        assert measured == pytest.approx(formula[O] / atoms, abs=1e-12) == needed
    # Na2Si2O5 written with six and with four oxygens: the ratio is that of the oxygen atoms, 6/5 and 4/5, and the
    # two numbers given are fractions of the atoms measured, so that their quotient is the ratio
    for n_o in (6, 4):
        wt = _weights({NA: 2, SI: 2, O: n_o})
        ratio, measured, needed = oxygen_check(wt, oxide_units(wt, valences))
        assert ratio == pytest.approx(n_o / 5, abs=1e-9)
        assert (measured, needed) == pytest.approx((n_o / (4 + n_o), 5 / (4 + n_o)), abs=1e-12)
        assert ratio == pytest.approx(measured / needed, abs=1e-12)
        # by hand from the at % table: at % of each cation times half its valence
        at = {NA: 2 / (4 + n_o), SI: 2 / (4 + n_o)}
        assert needed == pytest.approx(at[NA] * valences["Na"] / 2 + at[SI] * valences["Si"] / 2, abs=1e-12)
    # wuestite FeO with the table's Fe2O3: two thirds of the oxygen asked for; with FeO entered as typed: one
    wt = _weights({FE: 1, O: 1})
    assert oxygen_check(wt, oxide_units(wt, valences))[0] == pytest.approx(2 / 3, abs=1e-9)
    assert oxygen_check(wt, oxide_units(wt, valences, {FE: ("FeO", 0.5)}))[0] == pytest.approx(1.0, abs=1e-9)
    # nothing said when it cannot be: O not measured, an element with no valence, no cation
    cations = {z: w for z, w in _weights({NA: 2, SI: 2, O: 5}).items() if z != O}
    assert oxygen_check(cations, oxide_units(cations, valences)) is None
    wt = {**_weights({NA: 2, SI: 2, O: 5}), F: 0.01}
    assert oxygen_check(wt, oxide_units(wt, valences)) is None
    assert oxygen_check({O: 1.0}, {}) is None


def test_oxygen_check_is_one_plain_line_of_the_notes_only_when_it_can_be_said(template, app):
    # albite with O measured, written with 10 % more oxygen counts than its formula holds
    zs = [O, NA, AL, SI]
    albite = _weights({NA: 1, AL: 1, SI: 3, O: 8})
    a_counts = {z: 4.0e6 for z in (O, F, NA, AL, SI)}
    cal = _ratio_calibration(template, a_counts)
    areas = {z: albite[z] * a_counts[z] * (1.1 if z == O else 1.0) for z in zs}
    sp = make_spectrum(template, areas, label="ab", rng=np.random.default_rng(61))
    comp = C.compose(sp, zs, cal)
    panel = _panel(app, [("ab", comp)], "wt")
    (line,) = [ln for ln in panel.notes.text().split("<br>") if "O of the oxides" in ln]
    assert "<span" not in line and "color" not in line  # plain text: no tone
    # the numbers of the line, by hand from the composition found (atomic weights of xraylib)
    moles = {e.z: e.wt_frac / xrl.AtomicWeight(e.z) for e in comp.elements}
    needed = 0.5 * moles[NA] + 1.5 * moles[AL] + 2.0 * moles[SI]
    total = sum(moles.values())
    assert line == (f"ab: O measured / O of the oxides = {moles[O] / needed:.2f} (measured "
                    f"{100 * moles[O] / total:.1f} at %, {100 * needed / total:.1f} at % from the valences)")
    assert moles[O] / needed == pytest.approx(1.1, abs=0.01)  # the 10 % written
    panel.basis.setCurrentIndex(panel.basis.findData("at"))  # the measured value is the O cell of the at % basis
    assert f"measured {float(_column(panel, 'ab (at %)')['O']):.1f} at %" in panel.notes.text()
    panel.basis.setCurrentIndex(panel.basis.findData("depth"))
    assert "O of the oxides" not in panel.notes.text()
    # the export carries the sentence in the note of the O row
    from edspresso.export.tables import composition_rows
    rows = {r["element"]: r for r in composition_rows([("ab", comp)])}
    assert rows["O"]["note"] == line[len("ab: "):] and rows["Si"]["note"] == ""
    # several spectra: one line for all
    two = _panel(app, [("ab", comp), ("ab2", comp)], "oxwt")
    (line2,) = [ln for ln in two.notes.text().split("<br>") if "O of the oxides" in ln]
    assert line2.count(f"{moles[O] / needed:.2f} (") == 2 and "ab2 " in line2
    # O not marked, or an element with no valence quantified (F): nothing is said
    no_o = C.compose(sp, [NA, AL, SI], cal)
    assert "O of the oxides" not in _panel(app, [("ab", no_o)], "wt").notes.text()
    with_f = C.compose(make_spectrum(template, {**areas, F: 0.03 * a_counts[F]}, label="f",
                                     rng=np.random.default_rng(62)), zs + [F], cal)
    assert next(e for e in with_f.elements if e.z == F).wt_frac > 0.01
    assert "O of the oxides" not in _panel(app, [("f", with_f)], "wt").notes.text()
    assert {r["element"]: r for r in composition_rows([("f", with_f)])}["O"]["note"] == ""


# ------------------------------------------------------------------------------------------------ nominal composition
def _molar(formula: dict[int, int]) -> float:
    """Molar mass of a formula given as {Z: atoms}, from xraylib's atomic weights."""
    return sum(n * xrl.AtomicWeight(z) for z, n in formula.items())


def _signed(v: float) -> str:
    """A difference as the tab writes it: signed, two decimals, and no sign on a zero."""
    s = f"{v:+.2f}"
    return s if float(s) else "0.00"


def _heads(panel) -> list[str]:
    return [panel.table.horizontalHeaderItem(i).text() for i in range(panel.table.columnCount())]


def test_nominal_composition_in_each_basis_is_the_closed_form():
    valences, _ = load_valences()
    a = xrl.AtomicWeight

    def close(d):
        return {z: pytest.approx(v, abs=1e-12) for z, v in d.items()}

    units = oxide_units([NA, AL, SI, CA, FE], valences)
    m_na2o, m_al2o3, m_sio2 = _molar({NA: 2, O: 1}), _molar({AL: 2, O: 3}), _molar({SI: 1, O: 2})
    # silica: one Si for two O, whatever the weight typed
    assert nominal_in_basis([("SiO2", 100.0)], "wt", [O, SI]) == close({O: 2 * a(O) / m_sio2, SI: a(SI) / m_sio2})
    assert nominal_in_basis([("SiO2", 3.7)], "at", [O, SI]) == close({O: 2 / 3, SI: 1 / 3})
    # sodium disilicate typed as the weights of one mole of Na2O and two of SiO2
    typed = [("Na2O", m_na2o), ("SiO2", 2 * m_sio2)]
    assert nominal_in_basis(typed, "oxmol", [NA, SI], units) == close({NA: 1 / 3, SI: 2 / 3})
    assert nominal_in_basis(typed, "at", [O, NA, SI]) == close({O: 5 / 9, NA: 2 / 9, SI: 2 / 9})
    assert nominal_in_basis(typed, "at", [NA, SI]) == close({NA: 1 / 2, SI: 1 / 2})  # O is no row: over the rows
    assert nominal_in_basis(typed, "wt", [NA, SI]) == close({NA: 2 * a(NA) / (2 * a(NA) + 2 * a(SI)),
                                                              SI: 2 * a(SI) / (2 * a(NA) + 2 * a(SI))})
    # albite as its oxides, Na2O : Al2O3 : SiO2 = 1 : 1 : 6: the mineral of the formula test comes back
    typed = [("Na2O", m_na2o), ("Al2O3", m_al2o3), ("SiO2", 6 * m_sio2)]
    assert nominal_in_basis(typed, "oxmol", [NA, AL, SI], units) == close({NA: 1 / 8, AL: 1 / 8, SI: 6 / 8})
    assert nominal_in_basis(typed, "at", [O, NA, AL, SI]) == close({O: 8 / 13, NA: 1 / 13, AL: 1 / 13, SI: 3 / 13})
    assert nominal_in_basis(typed, "wt", [O, NA, AL, SI]) == close(_weights({NA: 1, AL: 1, SI: 3, O: 8}))
    # typed as the oxides of the table: the oxide wt % are the typed numbers, normalised to 100 whatever their sum
    for scale in (1.0, 2.0, 0.37):
        typed = [("SiO2", 70 * scale), ("Na2O", 15 * scale), ("CaO", 10 * scale), ("Al2O3", 5 * scale)]
        assert nominal_in_basis(typed, "oxwt", [NA, AL, SI, CA], units) == close({NA: 0.15, AL: 0.05, SI: 0.70,
                                                                                   CA: 0.10})
    # iron typed as FeO and listed as Fe2O3 (valence table): the same iron atoms, in the other oxide
    m_feo, m_fe2o3 = _molar({FE: 1, O: 1}), _molar({FE: 2, O: 3})
    typed = [("FeO", 30.0), ("SiO2", 70.0)]
    as_fe2o3 = 30.0 * m_fe2o3 / (2 * m_feo)
    assert nominal_in_basis(typed, "oxwt", [SI, FE], units) == close({SI: 70 / (70 + as_fe2o3),
                                                                      FE: as_fe2o3 / (70 + as_fe2o3)})
    n_fe2o3, n_sio2 = 30.0 / m_feo / 2, 70.0 / m_sio2
    assert nominal_in_basis(typed, "oxmol", [SI, FE], units) == close({SI: n_sio2 / (n_sio2 + n_fe2o3),
                                                                       FE: n_fe2o3 / (n_sio2 + n_fe2o3)})
    as_typed = oxide_units([SI, FE], valences, {FE: ("FeO", 0.3)})  # FeO entered as not measured: listed as typed
    assert nominal_in_basis(typed, "oxwt", [SI, FE], as_typed) == close({SI: 0.70, FE: 0.30})
    # an element of the nominal that is no row is left out and the rows share 100 %; a row it lacks is 0, not absent
    typed = [("SiO2", 60.0), ("B2O3", 20.0), ("Na2O", 20.0)]
    assert nominal_in_basis(typed, "oxwt", [NA, SI], units) == close({NA: 0.25, SI: 0.75})
    assert nominal_in_basis([("SiO2", 100.0)], "wt", [O, SI, CA])[CA] == 0.0
    # oxide bases: no row for an element with no oxide (F) nor for O
    typed = [("SiO2", 90.0), ("NaF", 10.0)]
    with_f = oxide_units([O, F, NA, SI], valences)
    assert set(nominal_in_basis(typed, "oxmol", [O, F, NA, SI], with_f)) == {NA, SI}
    # ... unless it counts in the total (oxide wt % of the whole sample, next to an entered compound)
    m_na, m_f = 10.0 * a(NA) / (a(NA) + a(F)), 10.0 * a(F) / (a(NA) + a(F))
    na2o = m_na * m_na2o / (2 * a(NA))
    got = nominal_in_basis(typed, "oxwt", [NA, SI], units, in_total=[F])
    assert got == close({NA: na2o / (90 + na2o + m_f), SI: 90 / (90 + na2o + m_f)}) and sum(got.values()) < 1
    # nothing in common with the table, or a basis with no nominal: refused
    with pytest.raises(ValueError, match="none of the elements"):
        nominal_in_basis([("TiO2", 100.0)], "wt", [NA, SI])
    with pytest.raises(ValueError):
        nominal_in_basis([("SiO2", 100.0)], "formula", [SI])


def test_nominal_entry_is_read_as_typed_or_refused_with_a_sentence():
    got = C.parse_nominal("SiO2 70, Na2O 15; CaO: 10\nAl2O3=5 wt%")
    assert [(n.formula, n.amount) for n in got] == [("SiO2", 70.0), ("Na2O", 15.0), ("CaO", 10.0), ("Al2O3", 5.0)]
    m_sio2 = _molar({SI: 1, O: 2})
    assert dict(got[0].fractions) == {O: pytest.approx(2 * xrl.AtomicWeight(O) / m_sio2, abs=1e-9),
                                      SI: pytest.approx(xrl.AtomicWeight(SI) / m_sio2, abs=1e-9)}
    assert C.parse_nominal("") == [] and C.parse_nominal(" , ") == []
    assert [n.amount for n in C.parse_nominal("SiO2 700, Na2O 150")] == [700.0, 150.0]  # any scale: no sum is asked
    assert [n.formula for n in C.parse_nominal("Fe 10, CaCO3 90")] == ["Fe", "CaCO3"]  # an element alone, any formula
    for text, says in (("SiO2", "a formula and its wt %"), ("70 SiO2", "a formula and its wt %"),
                       ("SiO2 -5", "a formula and its wt %"), ("Si02 70", "reads as Si alone"),
                       ("sio2 70", "not a formula"), ("SiO2 0", "above 0"), ("SiO2 70, SiO2 5", "twice")):
        with pytest.raises(ValueError, match=says):
            C.parse_nominal(text)


def test_nominal_and_delta_columns_are_the_typed_composition_and_the_distance_to_it(template, app, tmp_path):
    import json
    import re
    from edspresso.core.quant import quant_table
    from edspresso.export.tables import composition_rows
    from edspresso.gui.widgets import settings
    cal = _calibration(template)
    zs = [O, NA, AL, SI, CA]
    # four spectra of the glass of tests/test_matrix_standards: Na2O 15, Al2O3 6, SiO2 70, CaO 9 wt %
    comps = [(f"g{k}", C.compose(_emitted(template, GLASS, zs, 200 + k, f"g{k}"), zs, cal)) for k in range(4)]
    panel = _panel(app, comps, "oxwt")
    assert panel.nominal.text() == "" and "Nominal" not in _heads(panel)  # nothing typed, nothing shown
    assert not [k for k in settings().allKeys() if "nominal" in k.lower()]
    panel.nominal.setText("SiO2 70, Na2O 15, CaO 9, Al2O3 6")
    panel._nominal_changed()
    assert _heads(panel)[-4:] == ["Mean", "SD (n)", "Nominal", "Δ"]
    oxide = {NA: "Na2O", AL: "Al2O3", SI: "SiO2", CA: "CaO"}
    typed = {NA: 15.0, AL: 6.0, SI: 70.0, CA: 9.0}
    molar = {NA: _molar({NA: 2, O: 1}), AL: _molar({AL: 2, O: 3}), SI: _molar({SI: 1, O: 2}), CA: _molar({CA: 1, O: 1})}
    moles = {z: GLASS[z] / xrl.AtomicWeight(z) for z in zs}
    # the nominal in each basis by hand: the typed oxides, their moles, and the elements of the same glass written
    # by hand stoichiometry in tests/test_matrix_standards (GLASS)
    nominal = {"oxwt": typed,
               "oxmol": {z: 100 * typed[z] / molar[z] / sum(typed[k] / molar[k] for k in typed) for z in typed},
               "wt": {z: 100 * GLASS[z] for z in zs},
               "at": {z: 100 * moles[z] / sum(moles.values()) for z in zs}}
    tables = [{r.z: r for r in quant_table(c.quant, lab).rows} for lab, c in comps]
    of = {"wt": lambda e, r: e.wt_frac, "at": lambda e, r: r.at_frac, "oxwt": lambda e, r: r.oxide_wt_frac,
          "oxmol": lambda e, r: r.oxide_mol_frac}
    column = {"wt": "wt_pct", "at": "at_pct", "oxwt": "oxide_wt_pct", "oxmol": "oxide_mol_pct"}
    out = panel.export(tmp_path / "nominal.csv")
    with out[0].open(encoding="utf-8", newline="") as fh:
        exported = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    for basis in ("wt", "at", "oxwt", "oxmol"):
        panel.basis.setCurrentIndex(panel.basis.findData(basis))
        shown, delta = _column(panel, "Nominal"), _column(panel, "Δ")
        assert shown["Total"] == "100.00" and delta["Total"] == ""
        for z, want in nominal[basis].items():
            name = SYM[z] if basis in ("wt", "at") else oxide[z]
            assert shown[name] == f"{want:.2f}", (basis, name)
            # the measured values of the compositions themselves, with the statistics module
            vals = [100 * of[basis](e, t[z]) for (lab, c), t in zip(comps, tables) for e in c.elements if e.z == z]
            mean, sd = statistics.mean(vals), statistics.stdev(vals)
            assert delta[name] == _signed(mean - want), (basis, name)
            # the glass typed is the glass the spectra were written from: the mean is on it, within its own noise
            assert abs(mean - want) < 5 * sd / math.sqrt(len(vals)), (basis, name, mean, want, sd)
            tip = _tip(panel, "Δ", name)
            assert f"Mean of 4 spectra − nominal = {mean - want:+.2f}" in tip
            m = re.search(r"(Higher|Lower) than nominal by [0-9.e+-]+ × the ± of one spectrum", tip)
            assert m and m.group(1) == ("Higher" if mean > want else "Lower"), tip
            m = re.search(r"The 4 spectra agree within SD ([0-9.e+-]+) \S+ ?%?: the difference is ([0-9.e+-]+) × that "
                          r"scatter", tip)
            assert m, tip
            assert float(m.group(1)) == pytest.approx(sd, rel=0.06)  # two significant digits
            assert float(m.group(2)) == pytest.approx(abs(mean - want) / sd, rel=0.06)
            # the export carries the two numbers, in the column of the basis
            (n_row,) = [r for r in exported if r["spectrum"] == "Nominal" and r["element"] == SYM[z]]
            (d_row,) = [r for r in exported if r["spectrum"] == "Delta (mean - nominal)" and r["element"] == SYM[z]]
            assert f"{float(n_row[column[basis]]):.2f}" == shown[name]
            assert _signed(float(d_row[column[basis]])) == delta[name] and d_row["n_spectra"] == "4"
    (o_row,) = [r for r in exported if r["spectrum"] == "Nominal" and r["element"] == "O"]
    assert o_row["oxide_wt_pct"] == "" and o_row["oxide_mol_pct"] == ""  # O has no row in the oxide bases
    assert json.loads(out[1].read_text(encoding="utf-8"))["nominal_entered"] == [
        {"formula": "SiO2", "wt_as_typed": 70.0}, {"formula": "Na2O", "wt_as_typed": 15.0},
        {"formula": "CaO", "wt_as_typed": 9.0}, {"formula": "Al2O3", "wt_as_typed": 6.0}]
    panel.basis.setCurrentIndex(panel.basis.findData("oxwt"))
    (line,) = [ln for ln in panel.notes.text().split("<br>") if ln.startswith("Nominal:")]
    assert "taken as wt % of the compounds, normalised to 100 (typed total 100)" in line and "left out" not in line
    # the copy is the table, the two columns included
    from PySide6.QtGui import QGuiApplication
    panel.copy()
    lines = QGuiApplication.clipboard().text().splitlines()
    assert lines[0].split("\t")[-2:] == ["Nominal", "Δ"]
    assert lines[1 + panel.rows()[0].index("SiO2")].split("\t")[-2:] == ["70.00", _column(panel, "Δ")["SiO2"]]

    # typed on another scale: normalised to 100, and said
    panel.nominal.setText("SiO2 140, Na2O 30, CaO 18, Al2O3 12")
    panel._nominal_changed()
    assert _column(panel, "Nominal") == {"Na2O": "15.00", "Al2O3": "6.00", "SiO2": "70.00", "CaO": "9.00",
                                         "Total": "100.00"}
    assert "normalised to 100 (typed total 200)" in panel.notes.text()
    # with a compound the table has no row for (B2O3 at 10 wt % of the same glass): left out, said, and the rows
    # share 100 % as the measured ones do
    panel.nominal.setText("SiO2 63, Na2O 13.5, CaO 8.1, Al2O3 5.4, B2O3 10")
    panel._nominal_changed()
    assert _column(panel, "Nominal") == {"Na2O": "15.00", "Al2O3": "6.00", "SiO2": "70.00", "CaO": "9.00",
                                         "Total": "100.00"}
    assert "Not rows of the table, so left out: B." in panel.notes.text()
    # another glass than the one measured: the sign and the size of the distance
    panel.nominal.setText("SiO2 60, Na2O 25, CaO 9, Al2O3 6")
    panel._nominal_changed()
    delta = _column(panel, "Δ")
    assert float(delta["SiO2"]) == pytest.approx(10.0, abs=0.3) and float(delta["Na2O"]) == pytest.approx(-10.0, abs=0.3)
    assert "Higher than nominal by" in _tip(panel, "Δ", "SiO2") and "Lower than nominal by" in _tip(panel, "Δ", "Na2O")
    # a row the nominal does not hold is 0 there, and said; a basis with no nominal has no column, and says where
    panel.nominal.setText("SiO2 80, Na2O 20")
    panel._nominal_changed()
    assert _column(panel, "Nominal")["CaO"] == "0.00" and "not in the nominal composition typed" in _tip(
        panel, "Nominal", "CaO")
    mean_cao = statistics.mean(100 * t[CA].oxide_wt_frac for t in tables)
    assert _column(panel, "Δ")["CaO"] == _signed(mean_cao)
    for basis in ("formula", "depth"):
        panel.basis.setCurrentIndex(panel.basis.findData(basis))
        panel.formula_o.setText("8")
        panel._formula_o_changed()
        assert "Nominal" not in _heads(panel) and panel.nominal_columns() == []
        assert "Nominal: shown in the wt %, at % and oxide bases." in panel.notes.text().split("<br>")
        assert panel.nominal.isHidden() and panel.nominal_label.isHidden()  # the field shows where it is used
    panel.basis.setCurrentIndex(panel.basis.findData("oxwt"))
    assert not panel.nominal.isHidden() and panel.nominal.text() == "SiO2 80, Na2O 20"  # and keeps what was typed
    assert _column(panel, "Nominal")["SiO2"] == "80.00"
    # an entry that cannot be read, or that has nothing of the table: no column, one line that says why
    for text, says in (("Si02 70", "reads as Si alone"), ("TiO2 100", "holds none of the elements of the table")):
        panel.nominal.setText(text)
        panel._nominal_changed()
        assert "Nominal" not in _heads(panel) and _heads(panel)[-2:] == ["Mean", "SD (n)"]
        (line,) = [ln for ln in panel.notes.text().split("<br>") if "Nominal:" in ln]
        assert says in line and "No nominal column" in line
    panel.nominal.setText("")  # cleared: the table is as before
    assert panel._nominal == [] and "Nominal" not in _heads(panel) and "Nominal" not in panel.notes.text()
    assert {r["spectrum"] for r in composition_rows(comps)} == {
        "g0", "g1", "g2", "g3", "Mean", "SD"}  # no nominal given: no such rows

    # one spectrum: no mean; the distance is that of the spectrum, in units of its own 1 sigma
    single = _panel(app, comps[:1], "wt")
    single.nominal.setText("SiO2 70, Na2O 15, CaO 9, Al2O3 6")
    single._nominal_changed()
    assert _heads(single) == ["Element", "g0 (wt %)", "± (1σ)", "Nominal", "Δ"]
    for e in comps[0][1].elements:
        want, got = 100 * GLASS[e.z], 100 * e.wt_frac
        assert _column(single, "Nominal")[e.symbol] == f"{want:.2f}"
        assert _column(single, "Δ")[e.symbol] == _signed(got - want)
        tip = _tip(single, "Δ", e.symbol)
        m = re.search(r"(Higher|Lower) than nominal by ([0-9.]+) σ \(σ = 1σ of the spectrum, ([0-9.]+) ", tip)
        assert m and m.group(1) == ("Higher" if got > want else "Lower"), tip
        assert float(m.group(2)) == pytest.approx(abs(got - want) / (got * e.rel_unc), rel=0.06)
        assert float(m.group(3)) == pytest.approx(got * e.rel_unc, rel=0.06)
    rows = composition_rows(comps[:1], nominal=single._nominal)
    assert {r["spectrum"] for r in rows} == {"g0", "Nominal", "Delta (mean - nominal)"}
    # O not marked: the elements share 100 % without it, the nominal likewise, and the notes say O is left out
    no_o = _panel(app, [(lab, C.compose(_emitted(template, GLASS, zs, 300, lab), [NA, AL, SI, CA], cal))
                        for lab in ("h0",)], "wt")
    no_o.nominal.setText("SiO2 70, Na2O 15, CaO 9, Al2O3 6")
    no_o._nominal_changed()
    cations = sum(GLASS[z] for z in (NA, AL, SI, CA))
    assert _column(no_o, "Nominal") == {**{SYM[z]: f"{100 * GLASS[z] / cations:.2f}" for z in (NA, AL, SI, CA)},
                                        "Total": "100.00"}
    assert "Not rows of the table, so left out: O." in no_o.notes.text()
    # per panel, not stored: a new tab knows nothing of it
    assert _panel(app, comps, "oxwt").nominal.text() == ""
    assert not [k for k in settings().allKeys() if "nominal" in k.lower()]
