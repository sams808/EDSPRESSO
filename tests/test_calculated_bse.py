"""Calculated BSE layer of a map (core.maptools.bse_map, map view Display > Calculated BSE).

Independent checks:
- the backscatter coefficient against Reuter's polynomial fit to Heinrich's measured coefficients of pure elements
  (W. Reuter, Proc. 6th Int. Conf. on X-ray Optics and Microanalysis, Univ. of Tokyo Press 1972, p. 121; coefficients
  as quoted in Goldstein et al., Scanning Electron Microscopy and X-ray Microanalysis): another formula, fitted to
  measurements, with no code in common;
- the map against the definition written out here pixel by pixel, from net counts obtained in the spectrum domain
  (`integrate_roi` on each pixel's spectrum) and oxygen from the valences and atomic weights;
- one element alone: its coefficient everywhere, whatever its map;
- an element whose map is counting noise: a map simulated here from three phases of known composition (Poisson
  draws), the mean of each phase against the closed form of its composition; the counting variance of a net map
  against the variance measured on Poisson draws;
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


# ------------------------------------------------------------------ an element whose map is counting noise
SI, CA, TI, FE = 14, 20, 22, 26


def test_counting_variance_of_a_net_map_is_that_of_poisson_draws():
    """`net_variance_from_windows` against the variance measured on Poisson draws (no formula in common)."""
    rng = np.random.default_rng(7)
    energy = np.arange(400) * 0.01
    shape = (400, 500)  # 200 000 draws: the measured variance is known to about 0.3 %
    for windows, rates in (([(100, 125), (60, 72), (150, 170)], (40.0, 9.0, 21.0)),  # two side windows
                           ([(100, 125), (150, 170)], (40.0, 21.0)),  # one side window
                           ([(100, 125)], (40.0,))):  # no background window
        sums = [rng.poisson(r, shape) for r in rates]
        net = maptools.net_from_windows(energy, windows, sums)
        var = maptools.net_variance_from_windows(energy, windows, sums)
        assert var.shape == shape and float(var.mean()) == pytest.approx(float(net.var()), rel=0.015), windows
        if len(windows) > 1:  # the test can fail: the plain sum of the window counts is another number
            assert abs(sum(float(s.mean()) for s in sums) / float(net.var()) - 1) > 0.05, windows


def _oxide(cations: dict) -> dict:
    """Mass fractions of the oxides of these cation masses, oxygen included (valence table, atomic weights)."""
    valences, _ = load_valences()
    a_o = xlines.atomic_weight(O)
    o = sum(w * (int(valences[symbol(z)]) / 2.0) * a_o / xlines.atomic_weight(z) for z, w in cations.items())
    total = sum(cations.values()) + o
    return {**{z: w / total for z, w in cations.items()}, O: o / total}


def _simulated_map(seed: int = 3):
    """A map of 60 x 80 pixels whose pixel spectra are Poisson draws around known intensities, and the true
    composition of its three phases. Each line holds counts proportional to the mass fraction of its element (what
    the calculated BSE assumes), as a Gaussian of the resolution model, on a flat background.
    Matrix and particles: Si and Ca in two proportions. A rare phase (1 pixel in 50) holds iron. Titanium is a
    tenth of the cations everywhere, with a weak line: 0.3 net counts per pixel under a background that gives a
    noise of five (a light element in a glass: several wt %, few counts)."""
    rng = np.random.default_rng(seed)
    n_lines, n_points, n_ch, kv = 60, 80, 1024, 15.0
    energy = np.arange(n_ch) * 0.01
    spec = SimpleNamespace(hv_kv=kv, resolution_ev=130.0, ev_per_channel=10.0, energy_kev=energy,
                           z_identified=[SI, CA, TI, FE])
    phase = np.zeros((n_lines, n_points), dtype=int)  # 0 matrix, 1 particles, 2 rare iron phase
    phase[10:40, 20:50] = 1
    phase.flat[rng.choice(phase.size, phase.size // 50, replace=False)] = 2
    true = [_oxide({SI: 0.63, CA: 0.27, TI: 0.10}), _oxide({SI: 0.27, CA: 0.63, TI: 0.10}),
            _oxide({SI: 0.25, CA: 0.15, TI: 0.10, FE: 0.50})]
    counts_per_fraction = {SI: 900.0, CA: 700.0, TI: 0.3 / true[0][TI], FE: 200.0}
    from edspresso.core.spectrum import fwhm_ev
    expected = np.full((n_lines, n_points, n_ch), 0.5)  # the background: half a count per channel and pixel
    for z, k in counts_per_fraction.items():
        e0 = xlines.main_line(z, kv).energy_kev
        sig = fwhm_ev(spec, e0) / 1000.0 / 2.3548
        shape = np.exp(-0.5 * ((energy - e0) / sig) ** 2)
        w = np.array([t.get(z, 0.0) for t in true])[phase]
        expected += (k * w)[:, :, None] * (shape / shape.sum())[None, None, :]
    cube = rng.poisson(expected)
    assert cube.max() < 256
    m = SimpleNamespace(n_lines=n_lines, n_points=n_points, n_channels=n_ch, energy_kev=energy,
                        row_blocks=lambda r0=0, r1=None: iter([(r0, n_lines if r1 is None else r1)]),
                        read_block=lambda a, b, c0=0, c1=None: cube[a:b, c0:c1])
    an = SimpleNamespace(map_data=m, spectrum=spec, h5path="simulated")
    mean = {z: float(np.mean(np.array([t.get(z, 0.0) for t in true])[phase])) for z in (SI, CA, TI, FE)}
    return an, cube, phase, true, mean


def _nets_written_out(an, cube, z):
    """Net counts per pixel of an element's line and their counting variance, from the cube with the model written
    out: a straight line through the mean count per channel of the two side windows, taken at each ROI channel."""
    m = an.map_data
    roi = maptools.element_roi(an, xlines.main_line(z, float(an.spectrum.hv_kv)), an.spectrum.z_identified)
    inside = lambda lo, hi: np.flatnonzero((m.energy_kev >= lo - 1e-9) & (m.energy_kev <= hi + 1e-9))  # noqa: E731
    ch, left, right = inside(roi.lo_kev, roi.hi_kev), inside(*roi.bg_left_kev), inside(*roi.bg_right_kev)
    el, er = m.energy_kev[left].mean(), m.energy_kev[right].mean()
    net = np.zeros(cube.shape[:2])
    for k in ch:
        t = (m.energy_kev[k] - el) / (er - el)
        net += cube[:, :, k] - (1 - t) * cube[:, :, left].mean(axis=2) - t * cube[:, :, right].mean(axis=2)
    wl = sum(1 - (m.energy_kev[k] - el) / (er - el) for k in ch) / left.size
    wr = sum((m.energy_kev[k] - el) / (er - el) for k in ch) / right.size
    var = cube[:, :, ch].sum(axis=2) + wl ** 2 * cube[:, :, left].sum(axis=2) + wr ** 2 * cube[:, :, right].sum(axis=2)
    return net, var


def test_an_element_whose_map_is_counting_noise_is_kept_in_proportion():
    """Titanium is in the composition of the whole map (several wt %) and its map holds 0.3 net counts per pixel
    under a noise of five: dividing that map by its mean gives shares of about 100 wt % in either direction. It is
    kept in proportion to the others, and the image is then the truth of each phase (closed form, from the
    compositions the map was drawn from). Iron has a low mean too, in one pixel of 50: its map is followed."""
    an, cube, phase, true, mean = _simulated_map()
    avoid = an.spectrum.z_identified
    comp, ref = _comp({z: mean[z] for z in (SI, CA, TI, FE)})
    # what the test is about, measured here on the cube: the titanium map is far inside its noise, the iron map has
    # a low mean too and varies by more than its noise
    net_ti, var_ti = _nets_written_out(an, cube, TI)
    net_fe, var_fe = _nets_written_out(an, cube, FE)
    assert 0 < net_ti.mean() < math.sqrt(var_ti.mean()) / 3 and net_ti.var() < 2 * var_ti.mean()
    assert 0 < net_fe.mean() < math.sqrt(var_fe.mean()) / 3 and net_fe.var() > 2 * var_fe.mean()
    assert maptools.BSE_MIN_MEAN == pytest.approx(1 / 3) and maptools.BSE_STRUCTURE == 2.0

    bm = maptools.bse_map(an, comp, avoid)
    assert bm.held == ["Ti (its map is within its counting noise)"]
    assert bm.scaled == ["Si Kα", "Ca Kα", "Fe Kα"] and "kept in proportion: Ti (its map is within" in bm.what
    assert bm.n_empty < 0.01 * phase.size
    truth = [_pap(t) for t in true]
    assert truth[0] < truth[1] < truth[2]
    # the mean of each phase is its truth, to a tenth of its contrast with the matrix (the matrix: of the particles')
    for k, contrast in ((0, truth[1] - truth[0]), (1, truth[1] - truth[0]), (2, truth[2] - truth[0])):
        assert float(np.nanmean(bm.eta[phase == k])) == pytest.approx(truth[k], abs=0.1 * contrast), k

    # the test can fail: with titanium scaled by its own map (the definition written out), a large part of the
    # pixels has no possible composition
    nets = {z: _nets_written_out(an, cube, z)[0] for z in (SI, CA, TI, FE)}
    valences, _ = load_valences()
    a_o = xlines.atomic_weight(O)
    c = {z: ref[z] * n / n.mean() for z, n in nets.items()}
    c[O] = sum(c[z] * (int(valences[symbol(z)]) / 2.0) * a_o / xlines.atomic_weight(z) for z in nets)
    total = sum(c.values())
    with np.errstate(divide="ignore", invalid="ignore"):
        root_z = sum(x * math.sqrt(z) for z, x in c.items()) / total
    impossible = ~((total > 0) & (root_z >= math.sqrt(O)) & (root_z <= math.sqrt(FE)))
    assert impossible.mean() > 0.2 > 20 * bm.n_empty / phase.size

    # binned 4 x 4 the titanium map is still within its noise: a bin holds 16 times the mean for 4 times the noise
    b4 = maptools.bse_map(an, comp, avoid, 4)
    assert b4.held == bm.held and 16 * net_ti.mean() < math.sqrt(16 * var_ti.mean()) / 3
    # nothing above its noise: said, with what to do
    only_ti, _ = _comp({TI: 1.0})
    with pytest.raises(ValueError, match="no element map stands above its counting noise: bin the pixels"):
        maptools.bse_map(an, only_ti, avoid)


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
