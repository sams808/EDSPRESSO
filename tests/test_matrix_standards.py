"""XPP matrix correction (core.matrix) and standards-based quantification (core.standards).

Independent checks:
- Pouchou & Pichoir's database of measured binary k-ratios (local file, NIST EPQ PandPdb.csv; key `pap_database` of
  tests/local_paths.json): compositions recomputed from measured k-ratios against the true ones;
- xraylib's own compound parser for the mass absorption coefficient of a compound;
- physical limits (pure element k = 1, absorption grows as the take-off angle falls);
- synthetic spectra whose peak areas are written here from a known composition (Gaussians of tests/test_composition,
  no code shared with the fit), quantified back through composition.compose;
- on the user's standards (key `standards_check`): leave-one-standard-out errors against the certified compositions,
  and a reference glass against its published composition.
"""

import json
from datetime import datetime
from pathlib import Path

import numpy as np
import pytest
import xraylib as xrl

from edspresso.core import composition as C
from edspresso.core import matrix
from edspresso.core import standards as S
from edspresso.core.quant import quant_table
from edspresso.io import open_project
from tests.test_composition import make_spectrum

DATA = Path(__file__).parent / "data"
O, NA, AL, SI, CA = 8, 11, 13, 14, 20


@pytest.fixture(scope="module")
def template():
    p = open_project(DATA / "synthetic.edaxh5")
    sp = next(a.spectrum for _, _, a in p.iter_analyses() if a.spectrum is not None)
    yield sp
    p.close()


def _oxide_comp(oxides_wt: dict[str, tuple[int, int, int, float]]) -> dict[int, float]:
    """{name: (Z, cations, oxygens, wt%)} -> element mass fractions, by hand stoichiometry (xraylib weights)."""
    comp: dict[int, float] = {}
    for z, x, y, wt in oxides_wt.values():
        m = x * xrl.AtomicWeight(z) + y * xrl.AtomicWeight(O)
        comp[z] = comp.get(z, 0.0) + wt / 100 * x * xrl.AtomicWeight(z) / m
        comp[O] = comp.get(O, 0.0) + wt / 100 * y * xrl.AtomicWeight(O) / m
    tot = sum(comp.values())
    return {z: w / tot for z, w in comp.items()}


GLASS = _oxide_comp({"Na2O": (NA, 2, 1, 15.0), "Al2O3": (AL, 2, 3, 6.0), "SiO2": (SI, 1, 2, 70.0),
                     "CaO": (CA, 1, 1, 9.0)})
P_REF = {O: 44000.0, NA: 70000.0, AL: 76000.0, SI: 74000.0, CA: 43000.0}  # arbitrary pure-element intensities


# ------------------------------------------------------------------------------------------------ matrix
def test_pure_element_k_ratio_is_one_and_absorption_grows_at_low_take_off():
    for z, fam in ((SI, "K"), (CA, "K"), (40, "L")):
        assert matrix.k_ratio({z: 1.0}, {z: 1.0}, z, fam, 20.0, 35.0) == pytest.approx(1.0, abs=1e-12)
    f = [matrix.zaf(GLASS, NA, "K", 20.0, toa).f_chi for toa in (60.0, 35.0, 15.0)]
    assert 1.0 > f[0] > f[1] > f[2] > 0.0


def test_compound_mass_absorption_matches_xraylib_compound_parser():
    e_kev = xrl.LineEnergy(NA, xrl.KL3_LINE)
    for formula, comp in (("SiO2", {SI: 0.4674, O: 0.5326}), ("Al2O3", {AL: 0.5293, O: 0.4707})):
        assert matrix.mac(comp, e_kev) == pytest.approx(xrl.CS_Total_CP(formula, e_kev), rel=2e-3)


def test_pap_database_of_measured_k_ratios(local_values):
    path = (local_values.get("pap_database") or {}).get("file")
    if not path or not Path(path).is_file():
        pytest.skip("Pouchou & Pichoir database not configured (tests/local_paths.json: pap_database)")
    fam_of = {0: "K", 12: "L", 72: "M"}  # EPQ transition codes K alpha1, L alpha1, M alpha1
    ratios = {"<1 keV": [], ">=1 keV": []}
    for ln in Path(path).read_text().splitlines():
        if ln.startswith("//") or ln.startswith("A,"):
            continue
        a, line, b, e0, ca, k, toa = (float(v) for v in ln.split(","))
        if int(line) not in fam_of:
            continue
        a, b, fam = int(a), int(b), fam_of[int(line)]
        pure = matrix.zaf({a: 1.0}, a, fam, e0, toa).intensity
        c = min(max(k, 1e-4), 0.9999)
        for _ in range(60):
            c_new = min(max(k * pure / matrix.zaf({a: c, b: 1.0 - c}, a, fam, e0, toa).intensity, 1e-5), 0.99999)
            done = abs(c_new - c) < 1e-7
            c = c_new
            if done:
                break
        ratios["<1 keV" if matrix.line_kev(a, fam) < 1 else ">=1 keV"].append(c / ca)
    hi = np.array(ratios[">=1 keV"])
    # XPP on this database: mean 1.000, SD 1.9 % with PAP's own MACs (EPQ test); xraylib MACs here
    assert hi.size > 600
    assert abs(hi.mean() - 1) < 0.02 and hi.std(ddof=1) < 0.04, (hi.mean(), hi.std(ddof=1))


# ------------------------------------------------------------------------------------------------ standards
def test_quantify_inverts_the_matrix_model_with_and_without_oxygen():
    kv, toa = 20.0, 35.0

    def intensities(zs):
        return {(z, "K"): P_REF[z] * GLASS[z] * matrix.zaf(GLASS, z, "K", kv, toa).intensity
                / matrix.zaf({z: 1.0}, z, "K", kv, toa).intensity for z in zs}

    zs = [O, NA, AL, SI, CA]
    c = S.quantify(intensities(zs), {(z, "K"): P_REF[z] for z in zs}, kv, toa)
    for z in zs:
        assert c[z] == pytest.approx(GLASS[z], rel=1e-4)
    # O not quantified: it enters the matrix by stoichiometry, the cations come back renormalised without it
    cat = [NA, AL, SI, CA]
    ox = {NA: (2, 1), AL: (2, 3), SI: (1, 2), CA: (1, 1)}
    o_per = {z: y * xrl.AtomicWeight(O) / (x * xrl.AtomicWeight(z)) for z, (x, y) in ox.items()}
    c = S.quantify(intensities(cat), {(z, "K"): P_REF[z] for z in cat}, kv, toa, o_by_stoichiometry=o_per)
    tot = sum(GLASS[z] for z in cat)
    for z in cat:
        assert c[z] == pytest.approx(GLASS[z] / tot, rel=1e-4)


def _library(kv, toa, rel_sd=0.03):
    refs = {f"{xrl.AtomicNumberToSymbol(z)} K": S.Reference(z, "K", p, rel_sd, {"A": 1.0, "B": 1.0}, 10)
            for z, p in P_REF.items()}
    return S.Library(kv=kv, toa_deg=toa, refs=refs, built="test", spec="test", n_spectra=20, skipped={})


def test_compose_with_a_standards_library_recovers_a_synthetic_glass(template):
    kv, toa = float(template.hv_kv), float(template.takeoff_deg)
    zs = [O, NA, AL, SI, CA]
    scale = 8.0  # counts per (cps/nA): live time x current of the synthetic acquisition
    areas = {z: scale * P_REF[z] * GLASS[z] * matrix.zaf(GLASS, z, "K", kv, toa).intensity
             / matrix.zaf({z: 1.0}, z, "K", kv, toa).intensity for z in zs}
    sp = make_spectrum(template, areas, label="std-glass", rng=np.random.default_rng(11))
    cal = S.calibration(_library(kv, toa))
    comp = C.compose(sp, zs, cal)
    got = {e.z: e.wt_frac for e in comp.elements}
    for z in zs:
        assert got[z] == pytest.approx(GLASS[z], rel=0.03), (z, got[z], GLASS[z])
    assert comp.record["calibration"]["matrix"] == {"kv": kv, "toa_deg": toa}
    # O left out: oxides by stoichiometry; the cation ratios stay those of the glass
    comp = C.compose(sp, [NA, AL, SI, CA], cal)
    got = {e.z: e.wt_frac for e in comp.elements}
    tot = sum(GLASS[z] for z in (NA, AL, SI, CA))
    for z in (NA, AL, SI, CA):
        assert got[z] == pytest.approx(GLASS[z] / tot, rel=0.03)
    assert any("O not quantified" in f.message for f in comp.flags)


def test_library_round_trip_and_choice_by_beam_energy(tmp_path):
    libs = [_library(20.0, 35.0), _library(15.0, 35.0)]
    path = S.save_libraries(libs, tmp_path / "standards.json")
    back = S.load_libraries(path)
    assert [x.kv for x in back] == [20.0, 15.0]
    assert back[0].refs["Si K"].p_cps_na == P_REF[SI] and back[0].of(SI).standards == {"A": 1.0, "B": 1.0}
    assert S.library_for(19.9, back).kv == 20.0 and S.library_for(10.0, back) is None
    assert S.load_libraries(tmp_path / "none.json") == []


def test_standard_names_and_cup_current():
    names = ["Andradite", "NaCl", "Fluorite"]
    assert S.standard_of("S12_Andradite-3", names, {}) == "Andradite"
    assert S.standard_of("MAC4_nacl area", names, {}) == "NaCl"
    assert S.standard_of("CaF2_amp096", names, {"caf2": "Fluorite"}) == "Fluorite"
    assert S.standard_of("ISG", names, {}) is None
    cup = [(datetime(2025, 1, 2, 10, 0), 800.0), (datetime(2025, 1, 2, 12, 0), 820.0)]
    assert S._current_na(datetime(2025, 1, 2, 11, 0), cup)[0] == pytest.approx(0.8)
    na, src = S._current_na(datetime(2025, 1, 2, 9, 0), cup)
    assert na == pytest.approx(0.8) and "after" in src
    assert S._current_na(datetime(2025, 1, 3, 9, 0), cup)[0] is None


def test_composition_tab_method_menu_uses_the_library(monkeypatch):
    import sys
    from PySide6.QtWidgets import QApplication
    from edspresso.gui.widgets import settings
    app = QApplication.instance() or QApplication([])
    errors = []
    monkeypatch.setattr(sys, "excepthook", lambda *exc: errors.append(exc))
    from edspresso.gui.main_window import MainWindow
    lib_path = S.library_path()
    assert "edspresso_test_cfg_" in str(lib_path)  # the tests' own config folder (conftest), never the user's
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
        panel = mv.composition
        kv = float(panel.items[0][1].hv_kv)
        S.save_libraries([_library(kv, 35.0)], lib_path)
        panel.method.setCurrentIndex(panel.method.findData("standards"))
        panel.refresh(wait=True)
        app.processEvents()
        assert panel.results and panel.results[0][1] is not None, panel.results
        assert panel.results[0][1].record["calibration"]["matrix"]["kv"] == kv
        assert "Standards library" in panel.notes.text()
        # a compound entered as not measured: its row and the record; a wrong entry says why and is not used
        assert panel.not_measured.isEnabled()
        panel.basis.setCurrentIndex(panel.basis.findData("oxwt"))
        assert 5 in panel.zs and 3 not in panel.zs  # B is marked in this file, Li is not
        panel.not_measured.setText("B2O3 17.3")  # entered and marked: refused with the way out
        panel._not_measured_changed()
        w.jobs.wait(60)
        app.processEvents()
        assert panel.results[0][1] is None and "unmark it or remove the entry" in panel.results[0][2]
        panel.not_measured.setText("Li2O 4.2")
        panel._not_measured_changed()
        w.jobs.wait(60)
        app.processEvents()
        assert panel.results[0][1] is not None, panel.results
        assert panel.results[0][1].record["not_measured"] == [{"formula": "Li2O", "wt_pct_of_sample": 4.2}]
        names, cells = panel.rows()
        assert cells[names.index("Li2O")][0][1] == "entered", cells[names.index("Li2O")]
        panel.not_measured.setText("b2o3")
        panel._not_measured_changed()
        w.jobs.wait(60)
        app.processEvents()
        assert "Not measured:" in panel.notes.text() and "Li2O" not in panel.rows()[0]
        assert "not_measured" not in panel.results[0][1].record
        panel.not_measured.clear()  # what the clear button does: no end of edit, applied all the same
        w.jobs.wait(60)
        app.processEvents()
        assert "Not measured:" not in panel.notes.text() and panel._nm == []
        panel.not_measured.setText("Li2O 4.2")  # typed, not confirmed: a copy or an export applies it first
        assert "Li2O" not in panel.rows()[0]
        panel._settle()
        assert panel.results[0][1].record["not_measured"] == [{"formula": "Li2O", "wt_pct_of_sample": 4.2}]
        assert "Li2O" in panel.rows()[0]
        from edspresso.gui.composition_panel import _Results
        shown = list(panel.results)
        panel._done(_Results(panel._gen - 1))  # a computation asked before the last change comes back late
        assert panel.results == shown and "Li2O" in panel.rows()[0]
        S.save_libraries([_library(kv + 5.0, 35.0)], lib_path)  # no library at this beam energy: said so
        panel.refresh(wait=True)
        assert panel.results[0][1] is None and "no standards library" in panel.results[0][2]
        panel.method.setCurrentIndex(panel.method.findData("file"))
        panel.refresh(wait=True)
        assert panel.results[0][1] is not None and not panel.results[0][1].record["calibration"]["matrix"]
        # the entry is still in the (greyed) field: the other method says it leaves it out, and lists no row for it
        assert "not_measured" not in panel.results[0][1].record and "Li2O" not in panel.rows()[0]
        assert "left out here" in panel.notes.text()
        w.jobs.wait(60)
        assert not panel.not_measured.isEnabled() and panel.not_measured.toolTip().startswith("Not available")
    finally:
        settings().setValue("composition/method", "file")
        lib_path.unlink(missing_ok=True)
        w.close()
        w.deleteLater()
        app.processEvents()
    assert not errors, [f"{e[0].__name__}: {e[1]}" for e in errors]


def test_real_standards_leave_one_out_and_a_reference_glass(local_values):
    chk = local_values.get("standards_check") or {}
    spec = chk.get("spec")
    if not spec or not Path(spec).is_file():
        pytest.skip("no standards spec configured (tests/local_paths.json: standards_check)")
    lib, rows = S.build(Path(spec))
    for sym, tol in chk["loso_max"].items():
        ref = lib.refs[f"{sym} K"]
        assert ref.loo_rel_err < tol, (sym, ref.loo_rel_err)
    cal = S.calibration(lib)
    ref_ox = chk["glass_oxides_wt"]
    tot = sum(ref_ox.values())
    with open_project(Path(chk["glass_file"])) as p:
        spectra = [a.spectrum for _s, f, a in p.iter_analyses() if f.name == chk["glass_field"]]
        assert spectra
        for sp in spectra:
            comp = C.compose(sp, [xrl.SymbolToAtomicNumber(s) for s in chk["glass_elements"]], cal)
            ox = {r.oxide: 100 * r.oxide_wt_frac for r in quant_table(comp.quant, sp.label).rows if r.oxide}
            for name, tol in chk["glass_tolerance"].items():
                assert abs(ox[name] / (100 * ref_ox[name] / tot) - 1) < tol, (name, ox[name], json.dumps(ox))
            ent = chk.get("glass_entered")
            if ent:  # a compound entered as not measured: every oxide, not renormalised, against what is published
                comp = C.compose(sp, [xrl.SymbolToAtomicNumber(s) for s in chk["glass_elements"]], cal,
                                 C.parse_not_measured(ent["entry"]))
                ox = {r.oxide: 100 * r.oxide_wt_frac for r in quant_table(comp.quant, sp.label).rows if r.oxide}
                assert sum(ox.values()) == pytest.approx(100.0, abs=1e-6)
                for name, lo in ent["published_min"].items():
                    hi = ent["published_max"][name]
                    assert lo * (1 - ent["tolerance"]) <= ox[name] <= hi * (1 + ent["tolerance"]), (name, ox[name])


def test_quantify_refuses_what_it_cannot_quantify():
    k = {(SI, "K"): 1.0, (CA, "K"): 0.5}
    with pytest.raises(RuntimeError, match="reference intensity"):
        S.quantify(k, {(SI, "K"): 1.0, (CA, "K"): -2.0}, 20.0, 35.0)
    with pytest.raises(RuntimeError, match="nothing to quantify"):
        S.quantify({(SI, "K"): -1.0, (CA, "K"): 0.0}, {(SI, "K"): 1.0, (CA, "K"): 1.0}, 20.0, 35.0)


def test_a_spec_that_cannot_be_used_is_refused_in_plain_words(tmp_path, capsys):
    from edspresso.cli import main as cli_main
    spec = {"kv": 20.0, "toa_deg": 35.0, "files": [], "compositions": {"Quartz": {"Si": 46.74, "O": 53.26}},
            "cup_pa": [["2025-01-15 10:05", 800.0]]}
    out = tmp_path / "lib.json"

    def write(d):
        p = tmp_path / "spec.json"
        p.write_text(json.dumps(d), encoding="utf-8")
        return p

    for broken, word in (({k: v for k, v in spec.items() if k != "cup_pa"}, "cup_pa"),
                         ({**spec, "cup_pa": [["2025-01-15 10:05", 0.0]]}, "above 0 pA"),
                         ({**spec, "leave_out": {"Si": {"Quarz": "a name with a typo"}}}, "Quarz")):
        with pytest.raises(ValueError, match=word):
            S.build(write(broken))
        assert cli_main(["standards", "build", str(write(broken)), "--out", str(out)]) == 2
        said = capsys.readouterr().out
        assert word in said and "Traceback" not in said and not out.exists()
    # a spec with no usable spectrum writes nothing (an empty library would replace a good one)
    assert cli_main(["standards", "build", str(write(spec)), "--out", str(out)]) == 1
    assert not out.exists()


def test_parse_not_measured_reads_formulas_and_refuses_the_rest():
    (e,) = C.parse_not_measured("B2O3 17.3")
    # by hand: two B for three O (atomic weights of xraylib)
    w_b = 2 * xrl.AtomicWeight(5) / (2 * xrl.AtomicWeight(5) + 3 * xrl.AtomicWeight(O))
    fx = C.fixed_fractions([e])
    assert e.z == 5 and fx[5] == pytest.approx(0.173 * w_b, rel=1e-9) and fx[5] + fx[O] == pytest.approx(0.173)
    assert [x.formula for x in C.parse_not_measured("B2O3: 17.3 wt%, Li2O 2")] == ["B2O3", "Li2O"]
    assert C.parse_not_measured("  ") == []
    # no number (must not read as B2O at 3 wt %), wrong case, two elements, 0 %, over 100 %, twice, no formula
    for bad in ("B2O3", "b2o3 17.3", "NaCl 5", "B2O3 0", "B2O3 60, Li2O 45", "B2O3 5, B 1", "17.3"):
        with pytest.raises(ValueError):
            C.parse_not_measured(bad)
    # a zero typed for the letter O reads as the element alone (203 boron atoms): refused, with the element named
    for bad, alone in (("B203 17.3", "B"), ("Si02 5", "Si"), ("H20 3", "H")):
        with pytest.raises(ValueError, match=f"reads as {alone} alone"):
            C.parse_not_measured(bad)
    assert C.fixed_fractions(C.parse_not_measured("Li 2")) == {3: pytest.approx(0.02)}  # an element alone is one


def test_a_compound_entered_as_not_measured_restores_the_composition():
    # intensities emitted by a borosilicate glass, written from its composition; quantified without boron the
    # cations are biased; with B2O3 entered they come back and boron takes its share
    kv, toa = 20.0, 35.0
    ox = {"Na2O": (NA, 2, 1, 12.0), "Al2O3": (AL, 2, 3, 6.0), "SiO2": (SI, 1, 2, 56.0), "CaO": (CA, 1, 1, 5.0),
          "B2O3": (5, 2, 3, 21.0)}
    true = _oxide_comp(ox)
    cations = (NA, AL, SI, CA)

    def k_of(z):
        return true[z] * matrix.zaf(true, z, "K", kv, toa).intensity / matrix.zaf({z: 1.0}, z, "K", kv, toa).intensity

    k = {(z, "K"): k_of(z) for z in cations}
    refs = {key: 1.0 for key in k}
    o_per = {z: y * xrl.AtomicWeight(O) / (x * xrl.AtomicWeight(z)) for z, x, y, _ in ox.values() if z != 5}
    fixed = C.fixed_fractions(C.parse_not_measured("B2O3 21"))
    blind = S.quantify(k, refs, kv, toa, o_by_stoichiometry=o_per)
    got = S.quantify(k, refs, kv, toa, o_by_stoichiometry=o_per, fixed=fixed)
    listed = sum(true[z] for z in (*cations, 5))
    for z in (*cations, 5):
        assert got[z] == pytest.approx(true[z] / listed, rel=1e-4), (z, got[z])
    worst = max(abs(blind[z] / (true[z] / sum(true[c] for c in cations)) - 1) for z in cations)
    assert worst > 0.02, worst  # the bias the entry removes
    # O measured too: the oxygen of the entered compound is not counted twice, the fractions are those of the glass
    k_o = {**k, (O, "K"): k_of(O)}
    got = S.quantify(k_o, {key: 1.0 for key in k_o}, kv, toa, fixed=fixed)
    for z in (O, *cations, 5):
        assert got[z] == pytest.approx(true[z], rel=1e-4), (z, got[z])
    with pytest.raises(RuntimeError, match="keep one"):
        S.quantify({**k, (5, "K"): 0.01}, {**refs, (5, "K"): 1.0}, kv, toa, fixed=fixed)


def _borosilicate_like(entered: tuple[str, int, int, int]) -> tuple[dict, dict]:
    """Oxide wt % written by hand (83 of measured oxides + 17 of the compound entered) and its element fractions."""
    name, z, x, y = entered
    wrote = {"Na2O": (NA, 2, 1, 12.0), "Al2O3": (AL, 2, 3, 6.0), "SiO2": (SI, 1, 2, 60.0), "CaO": (CA, 1, 1, 5.0),
             name: (z, x, y, 17.0)}
    return wrote, _oxide_comp(wrote)


def _emitted(template, true, zs, kv, toa, seed):
    # 80 counts per (cps/nA): the weakest peak (Ca, 5 wt % CaO) is then known to 0.5 % (1 sigma, counting noise)
    areas = {z: 80.0 * P_REF[z] * true[z] * matrix.zaf(true, z, "K", kv, toa).intensity
             / matrix.zaf({z: 1.0}, z, "K", kv, toa).intensity for z in zs}
    return make_spectrum(template, areas, label="entered", rng=np.random.default_rng(seed))


@pytest.mark.parametrize("entered", [("B2O3", 5, 2, 3),  # the oxide of the valence table
                                     ("H2O", 1, 2, 1),   # an element the valence table does not hold
                                     ("Li", 3, 1, 0),    # an element alone: no oxygen comes with it
                                     ("FeO", 26, 1, 1)])  # another oxide than the valence table's (Fe2O3)
def test_compose_with_an_entered_compound_gives_back_the_glass_it_was_written_from(template, entered):
    kv, toa = float(template.hv_kv), float(template.takeoff_deg)
    name, z_ent = entered[0], entered[1]
    wrote, true = _borosilicate_like(entered)
    zs = [NA, AL, SI, CA]
    sp = _emitted(template, true, zs, kv, toa, 12)
    comp = C.compose(sp, zs, S.calibration(_library(kv, toa)), C.parse_not_measured(f"{name} 17"))
    rows = [r for r in quant_table(comp.quant, sp.label).rows if r.oxide]
    ox = {r.oxide: 100 * r.oxide_wt_frac for r in rows}
    assert ox[name] == pytest.approx(17.0, abs=1e-9)  # the row is the compound typed, at the wt % typed
    for oxide, (_z, _x, _y, wt) in wrote.items():
        assert ox[oxide] == pytest.approx(wt, rel=0.02), (oxide, ox)
    # oxide mol %: moles of formula units, by hand from the atomic weights
    mol = {k: wt / (x * xrl.AtomicWeight(z) + y * xrl.AtomicWeight(O)) for k, (z, x, y, wt) in wrote.items()}
    for r in rows:
        assert 100 * r.oxide_mol_frac == pytest.approx(100 * mol[r.oxide] / sum(mol.values()), rel=0.02), r.oxide
    # element fractions: over the measured cations and the entered element (O by stoichiometry is not listed)
    listed = sum(true[z] for z in (*zs, z_ent))
    got = {e.z: e.wt_frac for e in comp.elements}
    for z in (*zs, z_ent):
        assert got[z] == pytest.approx(true[z] / listed, rel=0.02), (z, got[z])
    b = next(e for e in comp.elements if e.z == z_ent)
    assert b.entered and "not measured" in b.note and comp.record["not_measured"][0]["formula"] == name
    assert not any(" not quantified: " in f.message for f in comp.flags)  # no element reported as missing


def test_an_entered_compound_with_oxygen_measured_and_in_the_export(template):
    from edspresso.export.tables import composition_rows
    kv, toa = float(template.hv_kv), float(template.takeoff_deg)
    wrote, true = _borosilicate_like(("B2O3", 5, 2, 3))
    zs = [O, NA, AL, SI, CA]
    sp = _emitted(template, true, zs, kv, toa, 13)
    cal = S.calibration(_library(kv, toa))
    comp = C.compose(sp, zs, cal, C.parse_not_measured("B2O3 17"))
    got = {e.z: e.wt_frac for e in comp.elements}
    assert sum(got.values()) == pytest.approx(1.0, abs=1e-9)
    # boron is the boron of the entry only: its oxygen is in the measured oxygen, not added a second time
    assert got[5] == pytest.approx(0.17 * 2 * xrl.AtomicWeight(5) / (2 * xrl.AtomicWeight(5) + 3 * xrl.AtomicWeight(O)),
                                   rel=1e-9)
    for z in zs:
        assert got[z] == pytest.approx(true[z], rel=0.02), (z, got[z])
    assert any("its oxygen is part of the measured oxygen" in f.message for f in comp.flags)
    ox = {r.oxide: 100 * r.oxide_wt_frac for r in quant_table(comp.quant, sp.label).rows if r.oxide}
    assert ox["B2O3"] == pytest.approx(17.0, abs=1e-9) and sum(ox.values()) == pytest.approx(100.0, abs=1e-9)
    for oxide, (_z, _x, _y, wt) in wrote.items():
        assert ox[oxide] == pytest.approx(wt, rel=0.02), (oxide, ox)
    # the export: an entered row is marked, and carries nothing in the columns of the peak fit
    rows = {r["element"]: r for r in composition_rows([(sp.label, comp)])}
    assert rows["B"]["entered"] is True and rows["B"]["oxide"] == "B2O3"
    assert (rows["B"]["net_counts"], rows["B"]["net_sigma"], rows["B"]["detected"]) == ("", "", "")
    assert rows["B"]["oxide_wt_pct"] == pytest.approx(17.0, abs=1e-9)
    assert rows["Si"]["entered"] is False and rows["Si"]["net_counts"] > 0 and rows["Si"]["detected"] is True
    # entered and marked: refused with the way out; nothing measured: the entry is said to be left out
    with pytest.raises(RuntimeError, match="unmark it or remove the entry"):
        C.compose(sp, [5, *zs], cal, C.parse_not_measured("B2O3 17"))
    empty = C.compose(sp, [79], cal, C.parse_not_measured("B2O3 17"))  # Au: no reference in this library
    assert empty.quant is None and not any(e.entered for e in empty.elements)
    assert any("not listed" in f.message for f in empty.flags)


def test_oxide_rows_with_an_entry_and_a_measured_element_that_is_no_oxide():
    # a glass written by hand: 83 wt % of oxides, 12 of B2O3 (entered), 5 of fluorine (measured, no valence). With
    # an entry the wt % are of the whole sample: the oxides must read what was written, and add up to 95 with B2O3.
    from edspresso.io.model import QuantResult
    wrote = {"Na2O": (NA, 2, 1, 12.0), "Al2O3": (AL, 2, 3, 6.0), "SiO2": (SI, 1, 2, 60.0), "CaO": (CA, 1, 1, 5.0)}
    true = _oxide_comp({**wrote, "B2O3": (5, 2, 3, 12.0), "F": (9, 1, 0, 5.0)})
    val = {"Na": 1, "Al": 3, "Si": 4, "Ca": 2, "B": 3, "F": None}

    def table(zs, entered):
        tot = sum(true[z] for z in zs)
        nan = np.full(len(zs), np.nan)
        q = QuantResult(z=np.array(zs), shell=["K"] * len(zs), net_cps=nan, net_rel_err=nan,
                        wt_frac=np.array([true[z] / tot for z in zs]), wt_rel_unc=nan, bg_windows_kev=[], raw={},
                        source="test", entered=entered)
        return {r.symbol: r for r in quant_table(q, "t", valences=val, valence_files=["test"]).rows}

    rows = table([NA, AL, SI, CA, 9, 5], {5: ("B2O3", 0.12)})
    for name, (z, _x, _y, wt) in wrote.items():
        r = next(r for r in rows.values() if r.z == z)
        assert r.oxide == name and 100 * r.oxide_wt_frac == pytest.approx(wt, abs=1e-9), name
    assert rows["B"].oxide == "B2O3" and 100 * rows["B"].oxide_wt_frac == pytest.approx(12.0, abs=1e-12)
    assert rows["F"].oxide is None and rows["F"].oxide_wt_frac is None
    assert 100 * sum(r.oxide_wt_frac for r in rows.values() if r.oxide) == pytest.approx(95.0, abs=1e-9)
    # without an entry nothing changes: the oxides are normalised among themselves (F is missing from that total)
    rows = table([NA, AL, SI, CA, 9], {})
    assert 100 * sum(r.oxide_wt_frac for r in rows.values() if r.oxide) == pytest.approx(100.0, abs=1e-9)
    assert 100 * rows["Si"].oxide_wt_frac == pytest.approx(100 * 60.0 / 83.0, abs=1e-9)

