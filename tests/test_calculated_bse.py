"""Calculated BSE layer of a map (core.maptools.bse_map, map view Display > Calculated BSE).

Independent checks:
- the backscatter coefficient against Reuter's polynomial fit to Heinrich's measured coefficients of pure elements
  (W. Reuter, Proc. 6th Int. Conf. on X-ray Optics and Microanalysis, Univ. of Tokyo Press 1972, p. 121; coefficients
  as quoted in Goldstein et al., Scanning Electron Microscopy and X-ray Microanalysis): another formula, fitted to
  measurements, with no code in common;
- the map against the definition written out here pixel by pixel, from net counts obtained in the spectrum domain
  (`integrate_roi` on each pixel's spectrum) and oxygen from the valences and atomic weights;
- one element alone: its coefficient everywhere, whatever its map;
- the layer of the map view against `bse_map` called with a composition computed here.
"""
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from edspresso.core import composition as C
from edspresso.core import depth as D
from edspresso.core import lines as xlines
from edspresso.core import maptools, matrix
from edspresso.core import standards as S
from edspresso.core.mapline import map_region_spectrum
from edspresso.core.quant import load_valences
from edspresso.core.spectrum import integrate_roi
from edspresso.io import open_project
from edspresso.io.elements import symbol
from tests.test_matrix_standards import _library

DATA = Path(__file__).parent / "data"
B, O = 5, 8


def _reuter(z: int) -> float:
    return -0.0254 + 0.016 * z - 1.86e-4 * z ** 2 + 8.3e-7 * z ** 3


def _pap(w: dict) -> float:
    """PAP backscatter coefficient of mass fractions of any sum, written out."""
    zp = (sum(x * math.sqrt(z) for z, x in w.items()) / sum(w.values())) ** 2
    return 1.75e-3 * zp + 0.37 * (1.0 - math.exp(-0.015 * zp ** 1.3))


def test_backscatter_coefficient_follows_the_measured_trend_of_pure_elements():
    zs = [6, 13, 14, 26, 29, 47, 79]
    got = [float(matrix.backscatter_coefficient(z)) for z in zs]  # pure element: mean atomic number = Z
    for z, eta in zip(zs, got):
        assert eta == pytest.approx(_reuter(z), abs=0.02), (z, eta, _reuter(z))
    assert got == sorted(got) and 0.05 < got[0] < 0.08 and 0.45 < got[-1] < 0.55
    # the array form is the scalar routine of the matrix correction
    glass = matrix._norm({8: 0.45, 11: 0.1, 14: 0.3, 20: 0.15})
    assert float(matrix.backscatter_coefficient(matrix._mean_zb(glass))) == pytest.approx(matrix._eta(glass), rel=1e-12)
    arr = matrix.backscatter_coefficient(np.array([[14.0, 29.0]]))
    assert arr.shape == (1, 2) and arr[0, 1] == pytest.approx(got[4])


@pytest.fixture()
def an():
    p = open_project(DATA / "synthetic_maps.edaxh5")
    yield next(a for _, _, a in p.iter_analyses() if a.is_map)
    p.close()


def _pixel_nets(an, z, avoid):
    """Net counts of an element's line in every pixel, in the spectrum domain (one integrate_roi per pixel)."""
    m = an.map_data
    line = xlines.main_line(z, float(an.spectrum.hv_kv))
    roi = maptools.element_roi(an, line, avoid)
    return np.array([[integrate_roi(map_region_spectrum(an, r, r + 1, c, c + 1), roi).net
                      for c in range(m.n_points)] for r in range(m.n_lines)])


def _comp(wt: dict, entered=()):
    ref, _ = D.sample_matrix(wt)
    els = [SimpleNamespace(z=z, family=None if z in entered else "K", wt_frac=w, entered=z in entered)
           for z, w in wt.items()]
    return SimpleNamespace(elements=els, depth=SimpleNamespace(matrix=ref)), ref


def _two_mapped_elements(an):
    valences, _ = load_valences()
    kv = float(an.spectrum.hv_kv)
    zs = [z for z in an.spectrum.z_identified
          if z > 10 and valences.get(symbol(z))  # B is the element typed as not measured in the tests below and xlines.main_line(z, kv) is not None
          and xlines.main_line(z, kv).name.startswith(f"{symbol(z)} K")]
    assert len(zs) >= 2, zs
    return zs[0], zs[1]


def test_one_element_alone_has_its_coefficient_wherever_it_has_counts(an):
    z1, _ = _two_mapped_elements(an)
    avoid = list(an.spectrum.z_identified)
    comp = SimpleNamespace(elements=[SimpleNamespace(z=z1, family="K", wt_frac=1.0, entered=False)],
                           depth=SimpleNamespace(matrix={z1: 1.0}))
    bm = maptools.bse_map(an, comp, avoid)
    nets = _pixel_nets(an, z1, avoid)
    assert bm.eta.shape == nets.shape and bm.n_empty == int((nets <= 0).sum()) > 0
    assert np.isnan(bm.eta[nets <= 0]).all()
    assert bm.eta[nets > 0] == pytest.approx(_pap({z1: 1.0}), rel=1e-12)
    assert bm.eta_whole == pytest.approx(_pap({z1: 1.0}), rel=1e-12) and bm.held == []


@pytest.mark.parametrize("bin_px", [1, 2, 4])
def test_calculated_bse_is_its_definition_pixel_by_pixel(an, bin_px):
    m = an.map_data
    z1, z2 = _two_mapped_elements(an)
    avoid = list(an.spectrum.z_identified)
    comp, ref = _comp({z1: 0.30, z2: 0.20, B: 0.05}, entered=(B,))  # B typed as not measured; O by stoichiometry
    assert O in ref and sum(ref.values()) == pytest.approx(1.0)
    seen = []
    bm = maptools.bse_map(an, comp, avoid, bin_px, seen.append)
    assert seen and seen[-1] == pytest.approx(1.0)
    assert bm.held == ["B (entered, not measured)"] and len(bm.scaled) == 2 and "O by stoichiometry" in bm.what
    # the definition, written out: nets from the spectrum domain, summed over the bin with plain loops
    nets = {z: _pixel_nets(an, z, avoid) for z in (z1, z2)}
    nby, nbx = -(-m.n_lines // bin_px), -(-m.n_points // bin_px)
    binned = {z: np.array([[v[i * bin_px:(i + 1) * bin_px, j * bin_px:(j + 1) * bin_px].sum() for j in range(nbx)]
                           for i in range(nby)]) for z, v in nets.items()}
    valences, _ = load_valences()
    a_o = xlines.atomic_weight(O)
    o_per = {z: (int(valences[symbol(z)]) / 2.0) * a_o / xlines.atomic_weight(z) for z in (z1, z2, B)}
    want = np.full((m.n_lines, m.n_points), np.nan)
    n_empty = 0
    for i in range(nby):
        for j in range(nbx):
            c = {z: ref[z] * binned[z][i, j] / binned[z].mean() for z in (z1, z2)}
            c[B] = ref[B] * (c[z1] + c[z2]) / (ref[z1] + ref[z2])
            c[O] = sum(c[z] * o_per[z] for z in (z1, z2, B))
            total = sum(c.values())
            root_z = sum(x * math.sqrt(z) for z, x in c.items()) / total if total > 0 else float("nan")
            if math.sqrt(min(c)) <= root_z <= math.sqrt(max(c)):  # a composition the elements of the map can make
                want[i * bin_px:(i + 1) * bin_px, j * bin_px:(j + 1) * bin_px] = _pap(c)
            else:
                n_empty += 1
    assert bm.eta.shape == want.shape and bm.n_empty == n_empty
    assert bm.eta == pytest.approx(want, rel=1e-9, nan_ok=True)
    assert np.isfinite(bm.eta).sum() > 0.5 * want.size
    assert bm.eta_whole == pytest.approx(_pap(ref), rel=1e-12)
    # the test can fail: other fractions give another image
    other, _ = _comp({z1: 0.05, z2: 0.45, B: 0.05}, entered=(B,))
    assert not np.allclose(maptools.bse_map(an, other, avoid, bin_px).eta, want, equal_nan=True)
    with pytest.raises(maptools.Cancelled):
        maptools.bse_map(an, comp, avoid, bin_px, cancelled=lambda: True)


@pytest.mark.parametrize("bin_px", [1, 2, 4])
def test_no_backscatter_coefficient_outside_the_elements_of_the_map(an, bin_px):
    """Few counts per pixel and many elements: net counts are negative in many pixels. Whatever the noise does, a
    value shown lies between the coefficients of the lightest and the heaviest element (a physical bound, from the
    formula written in this file), and the pixels left without a value are counted and said."""
    valences, _ = load_valences()
    kv = float(an.spectrum.hv_kv)
    zs = [z for z in an.spectrum.z_identified if z != O and valences.get(symbol(z)) and xlines.main_line(z, kv)]
    assert len(zs) >= 8, zs
    comp, ref = _comp({z: 1.0 / len(zs) for z in zs})
    comp.elements = [SimpleNamespace(z=e.z, family=None, wt_frac=e.wt_frac, entered=False) for e in comp.elements]
    for e in comp.elements:  # the family the app would fit for each element at this beam energy
        e.family = xlines.main_line(e.z, kv).name.split()[1][0]
    bm = maptools.bse_map(an, comp, list(an.spectrum.z_identified), bin_px)
    lo, hi = _pap({min(ref): 1.0}), _pap({max(ref): 1.0})
    finite = bm.eta[np.isfinite(bm.eta)]
    assert finite.size and lo - 1e-8 <= finite.min() and finite.max() <= hi + 1e-8, (finite.min(), finite.max(), lo, hi)
    n_nan_bins = int(np.isnan(bm.eta[::bin_px, ::bin_px]).sum())
    assert bm.n_empty == n_nan_bins and (bin_px > 1 or bm.n_empty > 0)  # per pixel, the noise does make some
    if bm.n_empty:
        assert f"{bm.n_empty} {'pixel' if bin_px == 1 else 'bin'}(s) have no value" in bm.what


def test_calculated_bse_says_why_it_has_nothing(an):
    with pytest.raises(ValueError, match="no composition of the whole map"):
        maptools.bse_map(an, SimpleNamespace(elements=[], depth=None), [])
    comp, _ = _comp({B: 1.0}, entered=(B,))
    with pytest.raises(ValueError, match="no element of the composition has a line"):
        maptools.bse_map(an, comp, [])
    with pytest.raises(ValueError, match="bins of 3 px"):
        maptools.bse_map(an, comp, [], 3)


def test_map_view_calculated_bse_layer(monkeypatch, tmp_path):
    import sys
    import tifffile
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
        panel = mv.composition
        kv = float(man.spectrum.hv_kv)
        lib_path = S.library_path()
        assert "edspresso_test_cfg_" in str(lib_path)
        S.save_libraries([_library(kv, 35.0)], lib_path)
        panel.method.setCurrentIndex(panel.method.findData("standards"))
        w.jobs.wait(60)
        assert mv.bse_bin == 0 and mv.layer("bse") is None  # off until asked for
        mv._fill_display_menu()
        sub = next(a.menu() for a in mv.display_menu.actions() if a.text() == "Calculated BSE")
        assert [a.text() for a in sub.actions()] == ["Off", "Per pixel", "Pixels binned 2 × 2", "Pixels binned 4 × 4"]
        assert all(a.toolTip() for a in sub.actions()) and sub.toolTip()
        next(a for a in sub.actions() if a.text() == "Per pixel").trigger()
        ly = mv.layer("bse")
        assert ly is not None and ly.values is None and mv.bse_bin == 1  # being computed
        keys = [x.key for x in mv.layers]
        assert keys.index("bse") == (1 if keys[0] == "electron" else 0)  # next to the electron image
        w.jobs.wait(120)
        app.processEvents()
        ly = mv.layer("bse")
        m = man.map_data
        assert ly.values is not None and ly.values.shape == (m.n_lines, m.n_points)
        # against the routine called here with the composition of the whole map computed here
        zs = panel.used_zs()
        comp = C.compose(man.spectrum, zs, S.calibration(_library(kv, 35.0)))
        want = maptools.bse_map(man, comp, mv._avoid(), 1)
        assert ly.values == pytest.approx(want.eta, rel=1e-12, nan_ok=True) and np.isfinite(ly.values).any()
        assert "calculated BSE: backscatter coefficient per pixel" in mv.note.text()
        assert f"(whole map {want.eta_whole:.3f})" in mv.note.text() and "PAP mean atomic number" in ly.note
        assert mv._cmap_for(ly)[0] == "gray"
        r, c = (int(v[0]) for v in np.nonzero(np.isfinite(ly.values)))
        assert mv._value_text(ly, r, c) == f"Calculated BSE η {ly.values[r, c]:.3f}"
        assert mv.figure_request() is not None
        # a computed layer is not a count map: it is not summed into the profiles of the Line tool
        assert "bse" not in [x.key for x in mv.profile_layers()] and mv.profile_layers()
        files = mv.export_data(tmp_path)
        tif = next(f for f in files if f.name.endswith("calculated_BSE.tif"))
        assert tifffile.imread(tif) == pytest.approx(ly.values.astype(np.float32), nan_ok=True)
        # binned, single view: recomputed, shown large
        mv.set_mode("single")
        mv.set_bse(4)
        assert mv.single_key == "bse"
        w.jobs.wait(120)
        app.processEvents()
        assert mv.layer("bse").values == pytest.approx(maptools.bse_map(man, comp, mv._avoid(), 4).eta, rel=1e-12,
                                                       nan_ok=True)
        assert "bin of 4 × 4 px" in mv.layer("bse").note
        # remembered for the next map; off again: the layer goes
        assert int(settings().value("map/calculated_bse")) == 4
        mv.set_bse(0)
        assert mv.layer("bse") is None and int(settings().value("map/calculated_bse")) == 0
        # nothing to scale on: the tile says why, nothing is raised
        lib_path.unlink()
        mv.set_bse(1)
        w.jobs.wait(120)
        app.processEvents()
        assert mv.layer("bse").values is None and mv._bse_error.startswith("no calculated BSE: ")
        assert mv._pending_text("bse") == mv._bse_error
    finally:
        settings().setValue("map/calculated_bse", 0)
        settings().setValue("composition/method", "file")
        S.library_path().unlink(missing_ok=True)
        w.close()
        w.deleteLater()
        app.processEvents()
    assert not errors, [f"{e[0].__name__}: {e[1]}" for e in errors]
