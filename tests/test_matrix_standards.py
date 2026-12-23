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
        S.save_libraries([_library(kv + 5.0, 35.0)], lib_path)  # no library at this beam energy: said so
        panel.refresh(wait=True)
        assert panel.results[0][1] is None and "no standards library" in panel.results[0][2]
        panel.method.setCurrentIndex(panel.method.findData("file"))
        panel.refresh(wait=True)
        assert panel.results[0][1] is not None and not panel.results[0][1].record["calibration"]["matrix"]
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
