"""Analysed depth (core.depth).

Independent checks:
- the depth holding a fraction of the emitted X-rays against a quadrature, written here, of the phi(rho z) curve
  (core.depth integrates it in closed form);
- the depth holding 99 % of the generated X-rays against the X-ray range of C.A. Andersen and M.F. Hasler, Proc. 4th
  Int. Conf. on X-ray Optics and Microanalysis (1966) 310: rho R = 0.064 (E0^1.68 - Ec^1.68) um g/cm3, an empirical
  expression with nothing in common with the XPP model;
- the electron range against the expression of Kanaya & Okayama typed here in micrometres, and the mixture rule
  against its own limits;
- physical orderings (absorbed lines come from nearer the surface, depth grows with the beam energy);
- the Composition tab and the export against the numbers of the module;
- the depth map: block sums against sums of the cube read whole, the painting with a composer whose answer is known,
  the map view against compositions computed apart from it for the same pixels.
"""

import math
from pathlib import Path

import numpy as np
import pytest
import xraylib as xrl

from edspresso.core import composition as C
from edspresso.core import depth as D
from edspresso.core import matrix
from edspresso.core import standards as S
from edspresso.io import open_project
from tests.test_composition import make_spectrum
from tests.test_matrix_standards import GLASS, P_REF, _library

DATA = Path(__file__).parent / "data"
O, NA, AL, SI, CA, FE = 8, 11, 13, 14, 20, 26
SIO2 = {SI: 0.4674, O: 0.5326}


@pytest.fixture(scope="module")
def template():
    p = open_project(DATA / "synthetic.edaxh5")
    sp = next(a.spectrum for _, _, a in p.iter_analyses() if a.spectrum is not None)
    yield sp
    p.close()


def _depth_by_quadrature(comp, z, fam, kv, toa, fraction):
    """Depth (ug/cm2) holding `fraction` of the integral of phi(rho z) exp(-chi rho z): trapezoids on the curve."""
    comp = matrix._norm(comp)
    p = matrix.xpp(comp, z, fam, kv)
    chi = 0.0 if toa is None else matrix.mac(comp, matrix.line_kev(z, fam)) / math.sin(math.radians(toa))
    t = np.linspace(0.0, 30.0 / p.b, 60001)  # far past the end of the curve
    y = np.array([p.curve(v) for v in t]) * np.exp(-chi * t)
    cum = np.concatenate([[0.0], np.cumsum((y[1:] + y[:-1]) * np.diff(t) / 2.0)])
    return float(np.interp(fraction * cum[-1], cum, t)) * 1e6


@pytest.mark.parametrize("comp, z, fam", [({SI: 1.0}, SI, "K"), (SIO2, O, "K"), (GLASS, NA, "K"), (GLASS, CA, "K"),
                                          ({FE: 1.0}, FE, "K"), ({29: 1.0}, 29, "L")])
def test_depth_of_a_line_is_the_quadrature_of_its_depth_distribution(comp, z, fam):
    for kv in (20.0, 10.0):
        if kv <= matrix.edge_kev(z, fam):
            continue
        for toa, fraction in ((35.0, 0.90), (None, 0.90), (35.0, 0.50), (None, 0.99)):
            got = D.line_depth_ug_cm2(comp, z, fam, kv, toa, fraction)
            assert got == pytest.approx(_depth_by_quadrature(comp, z, fam, kv, toa, fraction), rel=2e-3), (kv, toa)


def test_generated_depth_agrees_with_the_andersen_hasler_x_ray_range():
    # light matrices, where that expression was established; 99 % of the generated X-rays as "the range"
    for comp, z, fam in (({SI: 1.0}, SI, "K"), (SIO2, SI, "K"), (SIO2, O, "K"), ({AL: 1.0}, AL, "K")):
        for kv in (20.0, 15.0, 10.0, 5.0):
            ec = xrl.EdgeEnergy(z, xrl.K_SHELL)
            want_ug_cm2 = 100.0 * 0.064 * (kv ** 1.68 - ec ** 1.68)  # 1 um g/cm3 = 100 ug/cm2
            got = D.line_depth_ug_cm2(comp, z, fam, kv, None, 0.99)
            assert got == pytest.approx(want_ug_cm2, rel=0.30), (z, kv, got, want_ug_cm2)


def test_physical_orderings_of_the_depths():
    kv, toa = 20.0, 35.0
    o_k, si_k = (D.line_depth_ug_cm2(SIO2, z, "K", kv, toa) for z in (O, SI))
    assert o_k < si_k  # O K is absorbed much more on its way out: it comes from nearer the surface
    for z in (O, SI):
        gen = D.line_depth_ug_cm2(SIO2, z, "K", kv, None)
        em = [D.line_depth_ug_cm2(SIO2, z, "K", kv, a) for a in (10.0, 35.0, 90.0)]
        assert em[0] < em[1] < em[2] < gen  # a grazing exit sees less deep; without absorption: the generated depth
        assert gen < D.electron_range_ug_cm2(SIO2, kv) * 1.05  # X-rays are not made deeper than the electrons go
    d = [D.line_depth_ug_cm2(SIO2, SI, "K", e, toa) for e in (5.0, 10.0, 15.0, 20.0)]
    assert d == sorted(d) and d[0] < d[-1] / 5
    f = [D.line_depth_ug_cm2(SIO2, SI, "K", kv, toa, x) for x in (0.5, 0.9, 0.99)]
    assert f[0] < f[1] < f[2]
    with pytest.raises(ValueError):
        D.line_depth_ug_cm2(SIO2, FE, "K", 5.0, toa)  # beam below the edge


def test_electron_range_and_micrometres():
    # Kanaya & Okayama in its published form, micrometres: 0.0276 A E0^1.67 / (Z^0.889 rho)
    for z, rho in ((SI, 2.33), (FE, 7.87), (AL, 2.70)):
        for kv in (5.0, 20.0):
            want_um = 0.0276 * xrl.AtomicWeight(z) * kv ** 1.67 / (z ** 0.889 * rho)
            assert D.depth_um(D.electron_range_ug_cm2({z: 1.0}, kv), rho) == pytest.approx(want_um, rel=1e-9)
    # a compound lies between its elements, and a "compound" of one element twice is that element
    r_si, r_o, r = (D.electron_range_ug_cm2(c, 15.0) for c in ({SI: 1.0}, {O: 1.0}, SIO2))
    assert min(r_si, r_o) < r < max(r_si, r_o)
    assert 1.0 / r == pytest.approx(SIO2[SI] / r_si + SIO2[O] / r_o, rel=1e-12)
    assert D.depth_um(100.0, 1.0) == pytest.approx(1.0)  # 100 ug/cm2 of a 1 g/cm3 material is 1 um thick
    assert D.depth_um(250.0, 2.5) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        D.depth_um(100.0, 0.0)


def test_matrix_of_a_spectrum_takes_oxygen_by_stoichiometry_when_it_is_not_measured():
    cat = {z: GLASS[z] for z in (NA, AL, SI, CA)}
    comp, notes = D.sample_matrix(cat)
    assert sum(comp.values()) == pytest.approx(1.0) and notes and "stoichiometry" in notes[0]
    for z in GLASS:  # Na2O, Al2O3, SiO2, CaO: the glass the cations came from
        assert comp[z] == pytest.approx(GLASS[z], rel=2e-3)
    comp, notes = D.sample_matrix(GLASS)
    assert notes == [] and comp == pytest.approx(GLASS)
    with pytest.raises(ValueError):
        D.sample_matrix({SI: 0.0})


def test_compose_gives_the_depths_in_the_composition_it_found(template):
    kv, toa = float(template.hv_kv), float(template.takeoff_deg)
    zs = [O, NA, AL, SI, CA]
    areas = {z: 80.0 * P_REF[z] * GLASS[z] * matrix.zaf(GLASS, z, "K", kv, toa).intensity
             / matrix.zaf({z: 1.0}, z, "K", kv, toa).intensity for z in zs}
    sp = make_spectrum(template, areas, label="glass", rng=np.random.default_rng(21))
    cal = S.calibration(_library(kv, toa))
    comp = C.compose(sp, zs, cal)
    d = comp.depth
    assert d is not None and (d.beam_kv, d.toa_deg) == (kv, toa) and [ln.name for ln in d.lines] == [
        "O K", "Na K", "Al K", "Si K", "Ca K"]
    for ln in d.lines:  # the depths of the true glass, within what a composition good to 3 % moves them
        assert ln.emitted_ug_cm2 == pytest.approx(D.line_depth_ug_cm2(GLASS, ln.z, "K", kv, toa), rel=0.02)
        assert ln.emitted_ug_cm2 < ln.generated_ug_cm2 < d.range_ug_cm2
    assert d.range_ug_cm2 == pytest.approx(D.electron_range_ug_cm2(GLASS, kv), rel=0.01)
    rec = comp.record["analysed_depth"]
    assert rec["fraction"] == D.FRACTION and rec["lines"]["Si K"]["emitted_ug_cm2"] == d.of(SI).emitted_ug_cm2
    # O not marked: the matrix still holds it (stoichiometry), the depths stay those of the glass
    comp2 = C.compose(sp, [NA, AL, SI, CA], cal)
    assert comp2.depth.matrix[O] == pytest.approx(GLASS[O], rel=0.03) and comp2.depth.notes
    assert comp2.depth.of(SI).emitted_ug_cm2 == pytest.approx(d.of(SI).emitted_ug_cm2, rel=0.02)
    # export: mass depths always, micrometres with the density given
    from edspresso.export.tables import composition_rows
    rows = {r["element"]: r for r in composition_rows([(sp.label, comp)])}
    assert rows["Si"]["depth_emitted_ug_cm2"] == d.of(SI).emitted_ug_cm2 and rows["Si"]["depth_emitted_um"] == ""
    assert rows["Si"]["electron_range_ug_cm2"] == d.range_ug_cm2 and rows["Si"]["density_g_cm3"] == ""
    rows = {r["element"]: r for r in composition_rows([(sp.label, comp)], 2.5)}
    assert rows["Si"]["depth_emitted_um"] == pytest.approx(d.of(SI).emitted_ug_cm2 / 250.0)
    assert rows["Si"]["electron_range_um"] == pytest.approx(d.range_ug_cm2 / 250.0) and rows["Si"]["density_g_cm3"] == 2.5


def test_composition_tab_shows_the_depths_and_micrometres_with_a_density(monkeypatch, tmp_path):
    import json
    import sys
    from PySide6.QtWidgets import QApplication
    from edspresso.gui.widgets import settings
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
        panel = mv.composition
        lib_path = S.library_path()
        assert "edspresso_test_cfg_" in str(lib_path)  # the tests' own config folder (conftest), never the user's
        S.save_libraries([_library(float(panel.items[0][1].hv_kv), 35.0)], lib_path)
        panel.method.setCurrentIndex(panel.method.findData("standards"))
        panel.basis.setCurrentIndex(panel.basis.findData("depth"))
        panel.refresh(wait=True)
        app.processEvents()
        comp = panel.results[0][1]
        assert comp is not None and comp.depth is not None, panel.results
        names, cells = panel.rows()
        assert names[-1] == "Electron range" and len(names) == len(comp.depth.lines) + 1
        t = panel.table
        assert t.rowCount() == len(names) and t.horizontalHeaderItem(0).text() == "Line"  # no Total row
        assert "µg/cm²" in t.horizontalHeaderItem(1).text() and t.horizontalHeaderItem(2).text() == "µm"
        ln = next(x for x in comp.depth.lines if np.isfinite(x.emitted_ug_cm2))
        row = names.index(ln.name)
        assert cells[row][0][0] == f"{ln.emitted_ug_cm2:.0f}" and cells[row][0][1] == ""  # no density: no micrometres
        assert cells[-1][0][0] == f"{comp.depth.range_ug_cm2:.0f}"
        assert "Mass depth only" in panel.notes.text() and "90 %" in panel.notes.text()
        panel.density.setText("2,5")  # a decimal comma is read
        panel._density_changed()
        names, cells = panel.rows()
        assert cells[row][0][1] == f"{ln.emitted_ug_cm2 / 250.0:.2f}"
        assert cells[-1][0][1] == f"{comp.depth.range_ug_cm2 / 250.0:.2f}"
        assert t.item(row, 2).text() == cells[row][0][1] and "2.5 g/cm³" in panel.notes.text()
        out = panel.export(tmp_path / "composition.csv")
        text = out[0].read_text(encoding="utf-8")
        assert "depth_emitted_um" in text and "electron_range_ug_cm2" in text
        side = json.loads(out[1].read_text(encoding="utf-8"))
        assert side["density_g_cm3_entered"] == 2.5 and "analysed_depth" in side["spectra"][0]["record"]
        panel.density.setText("glass")  # not a density: said, and no micrometres
        panel._density_changed()
        assert "Density:" in panel.notes.text() and panel.rows()[1][row][0][1] == ""
        panel.density.clear()
        assert "Density:" not in panel.notes.text()
        panel.basis.setCurrentIndex(panel.basis.findData("wt"))  # the other bases are as before
        assert panel.table.item(panel.table.rowCount() - 1, 0).text() == "Total"
    finally:
        settings().setValue("composition/basis", "oxwt")
        settings().setValue("composition/method", "file")
        S.library_path().unlink(missing_ok=True)
        w.close()
        w.deleteLater()
        app.processEvents()
    assert not errors, [f"{e[0].__name__}: {e[1]}" for e in errors]


# ------------------------------------------------------------------------------------------------ depth maps
@pytest.fixture()
def map_analysis():
    p = open_project(DATA / "synthetic_maps.edaxh5")
    yield next(a for _, _, a in p.iter_analyses() if a.is_map)
    p.close()


def test_block_spectra_are_the_sums_of_the_pixels_of_each_block(map_analysis):
    from edspresso.core import maptools
    m = map_analysis.map_data
    cube = np.asarray(m.read_block(0, m.n_lines)).astype(np.int64)  # the fixture's cube is small: read whole here
    for edge in (1, 3, 8, 16, 50):
        got = maptools.block_spectra(m, edge)
        nby, nbx = int(np.ceil(m.n_lines / edge)), int(np.ceil(m.n_points / edge))
        assert got.shape == (nby, nbx, m.n_channels)
        for i in range(nby):
            for j in range(nbx):
                want = cube[i * edge:(i + 1) * edge, j * edge:(j + 1) * edge].sum(axis=(0, 1))
                assert np.array_equal(got[i, j], want), (edge, i, j)
        assert np.array_equal(got.sum(axis=(0, 1)), cube.sum(axis=(0, 1)))  # every pixel once
    # several reads of the cube, a block row cut by a read boundary
    reads = [(0, 5), (5, 6), (6, m.n_lines)]
    m.row_blocks = lambda r0=0, r1=None: iter(reads)
    try:
        got = maptools.block_spectra(m, 4)
    finally:
        del m.row_blocks
    assert np.array_equal(got[1, 2], cube[4:8, 8:12].sum(axis=(0, 1)))
    assert np.array_equal(got.sum(axis=(0, 1)), cube.sum(axis=(0, 1)))


def test_block_edge_keeps_the_time_and_the_counts(map_analysis):
    from edspresso.core import maptools

    class Shape:
        n_lines, n_points = 800, 1024

    n_px = 800 * 1024
    edge = maptools.block_edge_px(Shape, 35.0 * n_px, 300)  # 35 counts a pixel: the time decides
    assert (800 / edge) * (1024 / edge) <= 300 < (800 / (edge - 1)) * (1024 / (edge - 1))
    edge = maptools.block_edge_px(Shape, 0.01 * n_px, 300)  # 0.01 count a pixel: the counts decide
    assert 0.01 * edge * edge >= maptools.DEPTH_MIN_COUNTS > 0.01 * (edge - 1) ** 2
    assert maptools.block_edge_px(Shape, 0.0, 300) == 1024  # no counts: one block
    assert maptools.block_edge_px(Shape, 1e12, 10 ** 9) == 1  # never under a pixel


def _fake_composer(depths: dict):
    """Composer whose depth is known from the spectrum's total counts (a Depths with that range, one line)."""
    def compose(sp):
        total = int(np.sum(sp.counts))
        d = depths.get(total)
        if d is None:
            return None, "no composition here"
        return type("Comp", (), {"depth": d})(), ""
    return compose


def test_depth_maps_put_each_composition_in_its_own_pixels(map_analysis):
    from edspresso.core import maptools
    m = map_analysis.map_data
    cube = np.asarray(m.read_block(0, m.n_lines)).astype(np.int64)
    edge = 8  # 16 x 20 px: 2 x 3 blocks, the last column 4 px wide
    totals = {(i, j): int(cube[i * 8:(i + 1) * 8, j * 8:(j + 1) * 8].sum()) for i in range(2) for j in range(3)}
    assert len(set(totals.values())) == 6  # the fake composer tells the blocks apart by their counts
    depths = {t: D.Depths(15.0, 35.0, {SI: 1.0}, 1000.0 + 10 * i + j,
                          [D.LineDepth(SI, "K", 100.0 + 10 * i + j, 120.0)], []) for (i, j), t in totals.items()}
    del depths[totals[(1, 0)]]  # one block without a composition
    seen = []
    dm = maptools.depth_map_blocks(map_analysis, _fake_composer(depths), edge, seen.append)
    assert dm.n_parts == 6 and len(dm.failed) == 1 and "rows 8–15, cols 0–7" in dm.failed[0]
    assert seen == sorted(seen) and seen[-1] == pytest.approx(1.0)
    for (i, j) in totals:
        part = dm.range_ug_cm2[i * 8:(i + 1) * 8, j * 8:(j + 1) * 8]
        line = dm.emitted_ug_cm2["Si K"][i * 8:(i + 1) * 8, j * 8:(j + 1) * 8]
        assert part.shape == (8, 8 if j < 2 else 4)
        if (i, j) == (1, 0):
            assert np.isnan(part).all() and np.isnan(line).all()
        else:
            assert (part == 1000.0 + 10 * i + j).all() and (line == 100.0 + 10 * i + j).all()
    with pytest.raises(maptools.Cancelled):
        maptools.depth_map_blocks(map_analysis, _fake_composer(depths), edge, cancelled=lambda: True)

    # regions: later regions on top, nothing outside, a line a region does not have is NaN in it
    class Sp:
        def __init__(self, total):
            self.counts = np.array([total])

    a = np.zeros((m.n_lines, m.n_points), bool)
    a[2:10, 2:10] = True
    b = np.zeros_like(a)
    b[6:12, 6:14] = True
    c = np.zeros_like(a)
    c[0:2, 15:20] = True
    by = {1: D.Depths(15.0, 35.0, {SI: 1.0}, 500.0, [D.LineDepth(SI, "K", 50.0, 60.0)], []),
          2: D.Depths(15.0, 35.0, {SI: 1.0}, 700.0, [D.LineDepth(CA, "K", 70.0, 80.0)], [])}
    dm = maptools.depth_map_regions(map_analysis, _fake_composer(by), [("R1", a, Sp(1)), ("R2", b, Sp(2)),
                                                                        ("R3", c, Sp(3))])
    assert dm.failed == ["R3: no composition here"] and dm.n_parts == 3
    assert (dm.range_ug_cm2[b] == 700.0).all() and (dm.range_ug_cm2[a & ~b] == 500.0).all()
    assert np.isnan(dm.range_ug_cm2[~(a | b)]).all()
    assert (dm.emitted_ug_cm2["Si K"][a & ~b] == 50.0).all() and np.isnan(dm.emitted_ug_cm2["Si K"][~(a & ~b)]).all()
    assert (dm.emitted_ug_cm2["Ca K"][b] == 70.0).all() and np.isnan(dm.emitted_ug_cm2["Ca K"][~b]).all()


def test_map_view_depth_layer_is_the_depth_of_the_composition_of_each_part(monkeypatch, tmp_path):
    import sys
    import tifffile
    from PySide6.QtWidgets import QApplication
    from edspresso.core import maptools
    from edspresso.core.mapline import map_region_spectrum
    from edspresso.gui.widgets import settings
    app = QApplication.instance() or QApplication([])
    errors = []
    monkeypatch.setattr(sys, "excepthook", lambda *exc: errors.append(exc))
    monkeypatch.setitem(maptools.DEPTH_BLOCKS, "blocks", 6)  # the fixture map is 16 x 20 px: blocks of 8 px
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
        panel = mv.composition
        kv = float(man.spectrum.hv_kv)
        lib_path = S.library_path()
        assert "edspresso_test_cfg_" in str(lib_path)
        S.save_libraries([_library(kv, 35.0)], lib_path)
        panel.method.setCurrentIndex(panel.method.findData("standards"))
        w.jobs.wait(60)
        assert not any(ly.kind == "depth" for ly in mv.layers)  # off until asked for
        mv._fill_display_menu()
        sub = next(a.menu() for a in mv.display_menu.actions() if a.text() == "Analysed depth")
        texts = [a.text() for a in sub.actions() if a.text()]
        assert texts[0] == "Off" and "Electron range" in texts and "Si K" in texts and "By kept region" in texts
        assert all(a.toolTip() for a in sub.actions() if a.text())
        next(a for a in sub.actions() if a.text() == "Electron range").trigger()
        assert mv.layer("depth") is not None and mv.layer("depth").values is None  # being computed
        w.jobs.wait(120)
        app.processEvents()
        ly = mv.layer("depth")
        m = man.map_data
        edge = maptools.block_edge_px(m, float(np.sum(man.spectrum.counts)), 6)
        assert edge >= 8 and ly.values is not None and ly.values.shape == (m.n_lines, m.n_points)
        assert ly.unit == "µg/cm²" and ly.title == "Electron range" and "blocks of" in ly.note
        # each block against the composition of its pixels, computed here from the cube
        cal = S.calibration(_library(kv, 35.0))
        zs = panel.used_zs()
        n_checked = n_without = 0
        for r0 in range(0, m.n_lines, edge):
            for c0 in range(0, m.n_points, edge):
                r1, c1 = min(m.n_lines, r0 + edge), min(m.n_points, c0 + edge)
                comp = C.compose(map_region_spectrum(man, r0, r1, c0, c1), zs, cal)
                if comp.depth is None:  # nothing detected in the few counts of this block: no value, and said
                    assert np.isnan(ly.values[r0:r1, c0:c1]).all()
                    n_without += 1
                else:
                    assert ly.values[r0:r1, c0:c1] == pytest.approx(comp.depth.range_ug_cm2, rel=1e-12)
                n_checked += 1
        assert n_checked == mv._depth.n_parts and n_without == len(mv._depth.failed) < n_checked
        if n_without:
            assert f"{n_without} of {n_checked} without a depth" in mv.note.text()
        assert "depth map: blocks of" in mv.note.text()
        r, c = 3, 4
        assert mv._value_text(ly, r, c) == f"Electron range {ly.values[r, c]:.3g} µg/cm²"
        mass = ly.values.copy()
        # a density in the Composition tab: micrometres, nothing computed again
        sig = mv._depth_sig
        panel.density.setText("2.5")
        panel._density_changed()
        ly = mv.layer("depth")
        assert ly.unit == "µm" and ly.values == pytest.approx(mass / 250.0, nan_ok=True) and mv._depth_sig == sig
        assert "2.5 g/cm³" in ly.note and not w.jobs.busy()
        files = mv.export_data(tmp_path)
        tif = next(f for f in files if f.name.endswith("Electron_range.tif") or "Electron" in f.name and f.suffix == ".tif")
        assert tifffile.imread(tif) == pytest.approx(ly.values.astype(np.float32), nan_ok=True)
        panel.density.clear()
        assert mv.layer("depth").unit == "µg/cm²"
        # a line: the depth of that line; single view shows it with its colour bar
        mv.set_mode("single")
        mv._depth_setter("depth_of", "Si K")()
        assert mv.single_key == "depth" and mv.layer("depth").title == "Depth Si K"
        assert mv.profile_layers() == []  # a depth is not summed across a line as counts are
        w.jobs.wait(120)
        comp = C.compose(map_region_spectrum(man, 0, edge, 0, edge), zs, cal)
        assert mv.layer("depth").values[0, 0] == pytest.approx(comp.depth.of(SI).emitted_ug_cm2, rel=1e-12)
        assert mv.figure_request() is not None
        # by kept region: the depth the Composition tab gives for the region, no value outside
        mv._depth_setter("depth_by", "regions")()
        w.jobs.wait(120)
        assert np.isnan(mv.layer("depth").values).all() and "no kept region yet" in mv.note.text()
        mv.select_box(2, 6, 3, 9, wait=True, keep=True)
        mv.select_mask(np.arange(m.n_lines * m.n_points).reshape(m.n_lines, m.n_points) % 7 == 0, "every 7th pixel",
                       wait=True, keep=True)
        w.jobs.wait(120)
        app.processEvents()
        vals = mv.layer("depth").values
        mask7 = np.arange(m.n_lines * m.n_points).reshape(m.n_lines, m.n_points) % 7 == 0
        box = np.zeros_like(mask7)
        box[2:6, 3:9] = True
        assert np.isnan(vals[~(box | mask7)]).all() and np.isfinite(vals[box | mask7]).all()
        want_box = C.compose(mv.kept[0].spec, zs, cal).depth.of(SI).emitted_ug_cm2
        want_7 = C.compose(mv.kept[1].spec, zs, cal).depth.of(SI).emitted_ug_cm2
        assert vals[box & ~mask7] == pytest.approx(want_box, rel=1e-12) and vals[mask7] == pytest.approx(want_7, rel=1e-12)
        mv.remove_regions([mv.kept[1]])
        w.jobs.wait(120)
        vals = mv.layer("depth").values
        assert np.isnan(vals[~box]).all() and vals[box] == pytest.approx(want_box, rel=1e-12)
        # the elements change: computed again; off: the layer goes
        mv._depth_setter("depth_by", "blocks")()
        w.jobs.wait(120)
        before = mv._depth_sig
        w.elements.remove(next(z for z in zs if z != SI))
        app.processEvents()
        assert mv._depth_sig != before
        w.jobs.wait(120)
        assert mv.layer("depth").values is not None
        # Cancel in the status bar while it is computed: said on the tile, and asking again computes it
        mv._depth_setter("depth_by", "regions")()
        w.jobs.wait(120)
        mv.set_mode("grid")
        mv._depth_setter("depth_by", "blocks")()
        assert mv.layer("depth").values is None
        w.cancel_button.click()
        app.processEvents()
        assert mv._depth_stopped() and "stopped" in mv.canvas.tiles["depth"].spec.pending_text
        assert "depth map stopped" in mv.note.text()
        mv._depth_setter("depth_of", "Si K")()
        w.jobs.wait(120)
        assert mv.layer("depth").values is not None and not mv._depth_stopped()
        mv._depth_setter("depth_of", None)()
        assert mv.layer("depth") is None and mv.single_key != "depth"
    finally:
        settings().setValue("composition/method", "file")
        S.library_path().unlink(missing_ok=True)
        w.close()
        w.deleteLater()
        app.processEvents()
    assert not errors, [f"{e[0].__name__}: {e[1]}" for e in errors]
