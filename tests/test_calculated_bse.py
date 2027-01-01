"""Calculated BSE layer of a map (core.maptools.bse_map, map view Display > Calculated BSE).

Independent checks:
- the backscatter coefficient against Reuter's polynomial fit to Heinrich's measured coefficients of pure elements
  (W. Reuter, Proc. 6th Int. Conf. on X-ray Optics and Microanalysis, Univ. of Tokyo Press 1972, p. 121; coefficients
  as quoted in Goldstein et al., Scanning Electron Microscopy and X-ray Microanalysis): another formula, fitted to
  measurements, with no code in common;
- the net counts of a pixel (`fitnet.net_weights`, `maptools.weighted_maps`) against the peak fit they come from,
  against the least squares written here with matrices, and against the truth of a simulated map (Poisson draws
  around intensities written here: the mean of each phase, and the counting variance);
- the map against the definition written out here pixel by pixel, from those matrix-form nets and oxygen from the
  valences and atomic weights;
- one element alone: its coefficient wherever it is detected, whatever its map;
- a simulated map of known phases with a hole, lines too close for a background window and an element whose map
  is counting noise: the mean of each phase against the closed form of its composition, at full counts per pixel
  and at a tenth of them binned 4 x 4;
- the layer of the map view against `bse_map` called with a composition computed here.
"""
import math
from dataclasses import replace
from datetime import datetime
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from edspresso.core import composition as C
from edspresso.core import depth as D
from edspresso.core import fitnet, maptools, matrix
from edspresso.core import lines as xlines
from edspresso.core import standards as S
from edspresso.core.quant import load_valences
from edspresso.core.spectrum import fwhm_ev
from edspresso.io import open_project
from edspresso.io.elements import symbol
from edspresso.io.model import Spectrum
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


def _fit_of(spec, zs):
    """The peak fit the composition of a spectrum is computed from: the default family of each element."""
    kv = float(spec.hv_kv)
    return fitnet.fit(spec, [(z, fitnet.default_family(z, kv)) for z in zs if fitnet.default_family(z, kv)])


def _weights_written_out(spec, fit, n: int) -> dict:
    """{(Z, family): g} with net counts = g @ counts for a spectrum of n channels: the least squares of the fit
    written with matrices, G = (A^T W A)^-1 A^T W H. H is the top-hat filter as a matrix, A its product with the
    unit-area references at the fit's refined positions and widths, W = 1 / variance of the filtered sum spectrum,
    all on the fitted channels a spectrum of n channels can filter."""
    h = fitnet.top_hat(spec)
    half = len(h) // 2
    H = np.zeros((n, n))
    for i in range(n):
        for k, hv in enumerate(h):
            if 0 <= i + k - half < n:
                H[i, i + k - half] = hv
    rows = np.flatnonzero(fit.fitted[:n] & (np.arange(n) < n - half))
    fams = [f for f in fit.families if (f.z, f.family) in fit.solved
            and max(f.lines, key=lambda l: l[2])[1] <= spec.energy_kev[rows[-1]]]
    r = fit.refined
    refs = np.stack([fitnet.reference(spec, f.lines, (r["offset_ev"] / 1000, r["gain_rel"]), r["fwhm2_add_ev2"],
                                      fitnet.anchors_of(r), r["low_fwhm2_add_ev2"])[:n] for f in fams], axis=1)
    A = (H @ refs)[rows]
    W = np.diag(1.0 / fit.filtered_var[rows])
    G = np.linalg.solve(A.T @ W @ A, A.T @ W @ H[rows])
    return {(f.z, f.family): G[k] for k, f in enumerate(fams)}


def _cube(m) -> np.ndarray:
    return np.asarray(m.read_block(0, m.n_lines), dtype=np.float64)


def _comp(wt: dict, entered=(), fit=None):
    ref, _ = D.sample_matrix(wt)
    els = [SimpleNamespace(z=z, family=None if z in entered else "K", wt_frac=w, entered=z in entered)
           for z, w in wt.items()]
    return SimpleNamespace(elements=els, depth=SimpleNamespace(matrix=ref), fit=fit), ref


def _two_mapped_elements(fit):
    """Two elements of the fixture whose K peak stands well above its noise in the sum spectrum (its values are
    synthetic: some listed elements have no peak). B is the element typed as not measured in the tests below."""
    valences, _ = load_valences()
    zs = [f.z for f in fit.families
          if f.family == "K" and f.z > 10 and valences.get(symbol(f.z)) and f.net >= 5 * f.sigma]
    assert len(zs) >= 2, zs
    return zs[0], zs[1]


def test_net_counts_of_a_pixel_are_the_peak_fit_as_a_linear_map(an):
    m, spec = an.map_data, an.spectrum
    fit = _fit_of(spec, spec.z_identified)
    assert len(fit.solved) >= 4
    # every channel: the weights give back the nets of the fit and their counting sigma
    fams, w = fitnet.net_weights(spec, fit)
    assert [(f.z, f.family) for f in fams] == fit.solved and w.shape == (len(fams), len(spec.counts))
    counts = np.asarray(spec.counts, dtype=np.float64)
    for f, row in zip(fams, w):
        assert float(row @ counts) == pytest.approx(f.net, rel=1e-9, abs=1e-6), f.name
        assert math.sqrt(float(row ** 2 @ counts)) == pytest.approx(f.sigma, rel=1e-9), f.name
    # the channels of the pixel spectra: the least squares written with matrices
    fams_c, w_c = fitnet.net_weights(spec, fit, m.n_channels)
    want = _weights_written_out(spec, fit, m.n_channels)
    assert [(f.z, f.family) for f in fams_c] == list(want) and w_c.shape == (len(want), m.n_channels)
    for f, row in zip(fams_c, w_c):
        assert row == pytest.approx(want[(f.z, f.family)], rel=1e-7, abs=1e-10), f.name
    # over the cube: one map per row, and the nets of the pixels add up to the net of their summed spectrum
    seen = []
    maps, total = maptools.weighted_maps(m, w_c, seen.append)
    cube = _cube(m)
    assert seen[-1] == pytest.approx(1.0) and maps.shape == (len(fams_c), m.n_lines, m.n_points)
    assert total.dtype == np.int64 and (total == cube.sum(axis=(0, 1))).all()
    assert maps == pytest.approx(np.moveaxis(cube @ w_c.T, 2, 0), rel=1e-9, abs=1e-9)
    assert maps.sum(axis=(1, 2)) == pytest.approx(w_c @ total, rel=1e-9, abs=1e-6)
    # a family whose strongest line lies above the spectra has no weights; the others keep theirs
    top = max(fams, key=lambda f: max(f.lines, key=lambda l: l[2])[1])
    e_top = max(top.lines, key=lambda l: l[2])[1]
    short = int(np.searchsorted(spec.energy_kev, e_top - 0.2))
    assert (top.z, top.family) not in [(f.z, f.family) for f in fitnet.net_weights(spec, fit, short)[0]]
    with pytest.raises(ValueError, match="do not match"):
        maptools.weighted_maps(m, w)  # the weights of every channel, not of the cube's
    with pytest.raises(maptools.Cancelled):
        maptools.weighted_maps(m, w_c, cancelled=lambda: True)


def test_calculated_bse_says_why_it_has_nothing(an):
    assert issubclass(maptools.NoImage, ValueError)
    with pytest.raises(maptools.NoImage, match="no composition of the whole map"):
        maptools.bse_map(an, SimpleNamespace(elements=[], depth=None), [])
    comp, _ = _comp({B: 1.0}, entered=(B,))
    with pytest.raises(maptools.NoImage, match="no element of the composition has a line"):
        maptools.bse_map(an, comp, [])
    with pytest.raises(ValueError, match="bins of 3 px") as wrong:  # a wrong argument is not a reason to show
        maptools.bse_map(an, comp, [], 3)
    assert not isinstance(wrong.value, maptools.NoImage)
    # the fixture holds about 30 counts per pixel: no image at any bin size, and the reason says what to do
    fit = _fit_of(an.spectrum, an.spectrum.z_identified)
    z1, z2 = _two_mapped_elements(fit)
    few, _ = _comp({z1: 0.3, z2: 0.2}, fit=fit)
    with pytest.raises(maptools.NoImage, match="no element map stands above its counting noise: bin the pixels"):
        maptools.bse_map(an, few)
    with pytest.raises(maptools.NoImage, match=r"too few counts per bin: .* stand at \d\.\d sigma of their counting noise, "
                                         r"3 needed for a value$"):
        maptools.bse_map(an, few, None, 4)


# ------------------------------------------------------------------ side windows (no longer used by the image)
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


# ------------------------------------------------------------------ a simulated map: the truth is known
NA, MG, AL, SI, CA, TI, FE = 11, 12, 13, 14, 20, 22, 26
HOLE = 3


def _oxide(cations: dict) -> dict:
    """Mass fractions of the oxides of these cation masses, oxygen included (valence table, atomic weights)."""
    valences, _ = load_valences()
    a_o = xlines.atomic_weight(O)
    o = sum(w * (int(valences[symbol(z)]) / 2.0) * a_o / xlines.atomic_weight(z) for z, w in cations.items())
    total = sum(cations.values()) + o
    return {**{z: w / total for z, w in cations.items()}, O: o / total}


def _simulated_map(seed: int = 3, scale: float = 1.0):
    """A map of 60 x 80 pixels whose pixel spectra are Poisson draws around known intensities (times `scale`: about
    195 counts per pixel at 1), with its sum spectrum and the true composition of its phases. Each K family holds counts proportional to the mass fraction
    of its element (what the calculated BSE assumes), as Gaussians of the resolution model at the tabulated line
    energies and weights.
    Phases: a matrix and particles (Na, Al, Si, Ca in two proportions), a rare phase with iron (1 pixel in 50), and
    a hole with no line at all (a fifth of the background). Titanium is a tenth of the cations of every phase with
    a very weak line. The background is flat, and 150 times higher below 0.43 keV: where the left background
    window of Na lies when the lines of an EDAX list (C, O, F, Ni and Cu L, Mg, P, S, Cl) are kept out of the
    windows, as on real maps of glasses."""
    rng = np.random.default_rng(seed)
    n_lines, n_points, n_ch, kv = 60, 80, 1024, 15.0
    energy = np.arange(n_ch) * 0.01
    spec = Spectrum(counts=np.zeros(n_ch, dtype=np.int64), energy_kev=energy, ev_per_channel=10.0, offset_ev=0.0,
                    live_time_s=1.0, preset_value_s=1.0, count_rate_kcps=0.0, dead_time_recorded=None, hv_kv=kv,
                    wd_mm=10.0, takeoff_deg=35.0, elevation_deg=35.0, resolution_ev=130.0,
                    collect_time=datetime(2026, 1, 1), z_identified=[6, O, 9, NA, MG, AL, SI, 15, 16, 17, CA, TI, FE, 28, 29],
                    peak_ids=[], header={}, source="simulated", label="simulated map")
    phase = np.zeros((n_lines, n_points), dtype=int)  # 0 matrix, 1 particles, 2 rare iron phase, 3 hole
    phase[10:40, 20:50] = 1
    phase.flat[rng.choice(phase.size, phase.size // 50, replace=False)] = 2
    phase[45:, 55:] = HOLE
    true = [_oxide({NA: 0.10, AL: 0.15, SI: 0.55, CA: 0.10, TI: 0.10}),
            _oxide({NA: 0.05, AL: 0.10, SI: 0.25, CA: 0.50, TI: 0.10}),
            _oxide({AL: 0.05, SI: 0.25, CA: 0.10, TI: 0.10, FE: 0.50}), {}]
    counts_per_fraction = {NA: 60.0, AL: 80.0, SI: 150.0, CA: 120.0, TI: 0.05 / true[0][TI], FE: 60.0}
    background = np.where(energy < 0.43, 3.0, 0.02)  # counts per channel and pixel
    expected = np.where(phase == HOLE, 0.2, 1.0)[:, :, None] * background[None, None, :]
    for z, k in counts_per_fraction.items():
        shape = np.zeros(n_ch)
        for _label, e0, weight in fitnet.family_lines(z, "K", kv):
            sig = fwhm_ev(spec, e0) / 1000.0 / 2.3548
            shape += weight * np.exp(-0.5 * ((energy - e0) / sig) ** 2) / (sig * math.sqrt(2 * math.pi)) * 0.01
        w = np.array([t.get(z, 0.0) for t in true])[phase]
        expected += (k * w)[:, :, None] * shape[None, None, :]
    cube = rng.poisson(scale * expected)
    assert cube.max() < 256
    spec.counts = cube.sum(axis=(0, 1))
    m = SimpleNamespace(n_lines=n_lines, n_points=n_points, n_channels=n_ch, energy_kev=energy,
                        row_blocks=lambda r0=0, r1=None: iter([(r0, n_lines if r1 is None else r1)]),
                        read_block=lambda a, b, c0=0, c1=None: cube[a:b, c0:c1])
    an = SimpleNamespace(map_data=m, spectrum=spec, h5path="simulated")
    # the composition of the whole map: each element's mean over the pixels (the hole holds none)
    mean = {z: float(np.mean(np.array([t.get(z, 0.0) for t in true])[phase])) for z in counts_per_fraction}
    return an, cube, phase, true, mean, {z: scale * k for z, k in counts_per_fraction.items()}


def _part(an, cube, n_lines: int, n_points: int, n_channels: int | None = None, block_rows: int = 7):
    """The first rows, columns and channels of a simulated map, read in blocks of block_rows rows: (map, its cube).
    Its sum spectrum is that of the pixels kept, on every channel of the axis (as in a file, where the pixel spectra
    are shorter than the sum spectrum)."""
    m0 = an.map_data
    n_ch = m0.n_channels if n_channels is None else n_channels
    sub = cube[:n_lines, :n_points]

    def row_blocks(r0=0, r1=None):
        r1 = n_lines if r1 is None else r1
        return iter([(a, min(a + block_rows, r1)) for a in range(r0, r1, block_rows)])

    m = SimpleNamespace(n_lines=n_lines, n_points=n_points, n_channels=n_ch, energy_kev=m0.energy_kev[:n_ch],
                        row_blocks=row_blocks, read_block=lambda a, b, c0=0, c1=None: sub[a:b, c0:c1, :n_ch])
    spec = replace(an.spectrum, counts=sub.sum(axis=(0, 1)))
    return SimpleNamespace(map_data=m, spectrum=spec, h5path="simulated"), sub[:, :, :n_ch]


@pytest.mark.parametrize("bin_px", [1, 2, 4])
def test_calculated_bse_is_its_definition_pixel_by_pixel(bin_px, monkeypatch):
    """On 59 x 79 pixels of the simulated map (the fixture holds too few counts for an image): not a multiple of
    the bins, so the last bins are smaller; read in blocks of 7 rows, 4 pixel spectra turned into numbers at a time."""
    whole, whole_cube, _phase, _true, _mean, _per = _simulated_map()
    an, cube = _part(whole, whole_cube, 59, 79)
    monkeypatch.setattr(maptools, "_WEIGHT_CHUNK", 5000)
    m = an.map_data
    assert (m.n_lines % 4, m.n_points % 4, len(list(m.row_blocks())), maptools._WEIGHT_CHUNK // m.n_channels) == (3, 3, 9, 4)
    fit = _fit_of(an.spectrum, [NA, AL, SI, CA, TI, FE])
    z1, z2 = SI, CA
    comp, ref = _comp({z1: 0.30, z2: 0.20, B: 0.05}, entered=(B,), fit=fit)  # B typed as not measured; O by stoichiometry
    assert O in ref and sum(ref.values()) == pytest.approx(1.0)
    seen = []
    bm = maptools.bse_map(an, comp, None, bin_px, seen.append)
    assert seen and seen[-1] == pytest.approx(1.0) and seen == sorted(seen)
    assert bm.held == ["B (entered, not measured)"] and bm.scaled == [f"{symbol(z1)} K", f"{symbol(z2)} K"]
    assert "O by stoichiometry" in bm.what and "peak fit of the whole-map spectrum" in bm.what
    # the definition, written out: nets from the matrix form, summed over the bin with plain loops
    g = _weights_written_out(an.spectrum, fit, m.n_channels)
    cube = cube.astype(np.float64)
    nets = {z: cube @ g[(z, "K")] for z in (z1, z2)}
    nby, nbx = -(-m.n_lines // bin_px), -(-m.n_points // bin_px)
    box = lambda i, j: (slice(i * bin_px, (i + 1) * bin_px), slice(j * bin_px, (j + 1) * bin_px))  # noqa: E731
    binned = {z: np.array([[v[box(i, j)].sum() for j in range(nbx)] for i in range(nby)]) for z, v in nets.items()}
    mean = {z: binned[z].mean() for z in (z1, z2)}
    valences, _ = load_valences()
    a_o = xlines.atomic_weight(O)
    o_per = {z: (int(valences[symbol(z)]) / 2.0) * a_o / xlines.atomic_weight(z) for z in (z1, z2, B)}

    def shares(n1: float, n2: float) -> dict:
        c = {z1: ref[z1] * n1 / mean[z1], z2: ref[z2] * n2 / mean[z2]}
        c[B] = ref[B] * (c[z1] + c[z2]) / (ref[z1] + ref[z2])
        c[O] = sum(c[z] * o_per[z] for z in (z1, z2, B))
        return c

    # the sum of the shares is linear in the two nets, so it is a weighted sum of the counts of the pixel: its
    # Poisson variance is the counts times the squared weights
    w_total = sum(shares(1.0, 0.0).values()) * g[(z1, "K")] + sum(shares(0.0, 1.0).values()) * g[(z2, "K")]
    var_px = cube @ w_total ** 2
    want = np.full((m.n_lines, m.n_points), np.nan)
    n_empty = n_faint = 0
    for i in range(nby):
        for j in range(nbx):
            c = shares(binned[z1][i, j], binned[z2][i, j])
            total = sum(c.values())
            if not (total > 0 and total >= 3.0 * math.sqrt(var_px[box(i, j)].sum())):
                n_faint += 1  # the elements of the composition are not detected in this bin
                n_empty += 1
                continue
            root_z = sum(x * math.sqrt(z) for z, x in c.items()) / total
            if math.sqrt(min(c)) <= root_z <= math.sqrt(max(c)):  # a composition the elements of the map can make
                want[box(i, j)] = _pap(c)
            else:
                n_empty += 1
    assert bm.eta.shape == want.shape and (bm.n_empty, bm.n_faint) == (n_empty, n_faint)
    assert bm.eta == pytest.approx(want, rel=1e-9, nan_ok=True)
    assert np.isfinite(bm.eta).mean() > 0.8 and n_faint > 0  # the sample has values, the hole has none
    assert bm.eta_whole == pytest.approx(_pap(ref), rel=1e-12)
    # the test can fail: other fractions give another image
    other, _ = _comp({z1: 0.05, z2: 0.45, B: 0.05}, entered=(B,), fit=fit)
    assert not np.allclose(maptools.bse_map(an, other, None, bin_px).eta, want, equal_nan=True)
    with pytest.raises(maptools.Cancelled):
        maptools.bse_map(an, comp, None, bin_px, cancelled=lambda: True)


def test_one_element_alone_has_its_coefficient_where_it_is_detected():
    an, cube, phase, _true, _mean, _per = _simulated_map()
    m = an.map_data
    fit = _fit_of(an.spectrum, [NA, AL, SI, CA, TI, FE])
    comp = SimpleNamespace(elements=[SimpleNamespace(z=SI, family="K", wt_frac=1.0, entered=False)],
                           depth=SimpleNamespace(matrix={SI: 1.0}), fit=fit)
    bm = maptools.bse_map(an, comp)
    g = _weights_written_out(an.spectrum, fit, m.n_channels)[(SI, "K")]
    net, var = cube @ g, cube @ g ** 2  # net counts of the element in each pixel and their Poisson variance
    seen = (net > 0) & (net >= 3.0 * np.sqrt(var))
    hole = phase == HOLE
    assert maptools.BSE_SEEN_SIGMA == 3.0 and not seen[hole].any() and 0.8 < seen[~hole].mean() < 1.0
    assert bm.eta.shape == seen.shape and bm.n_empty == bm.n_faint == int((~seen).sum())
    assert np.isnan(bm.eta[~seen]).all()
    assert bm.eta[seen] == pytest.approx(_pap({SI: 1.0}), rel=1e-12)
    assert bm.eta_whole == pytest.approx(_pap({SI: 1.0}), rel=1e-12) and bm.held == [] and bm.left_out == []


@pytest.mark.parametrize("bin_px", [1, 2, 4])
def test_no_backscatter_coefficient_outside_the_elements_of_the_map(bin_px):
    """A composition that is not the map's (its six elements in equal shares): the weak lines weigh much, and the
    shares of many pixels are negative. Whatever the noise does, a value shown lies between the coefficients of
    the lightest and the heaviest element (a physical bound, from the formula written in this file), and the
    pixels left without a value are counted and said."""
    an = _simulated_map()[0]
    zs = [NA, AL, SI, CA, TI, FE]
    comp, ref = _comp({z: 1.0 / len(zs) for z in zs}, fit=_fit_of(an.spectrum, zs))
    bm = maptools.bse_map(an, comp, None, bin_px)
    lo, hi = _pap({min(ref): 1.0}), _pap({max(ref): 1.0})
    finite = bm.eta[np.isfinite(bm.eta)]
    assert finite.size and lo - 1e-8 <= finite.min() and finite.max() <= hi + 1e-8, (finite.min(), finite.max(), lo, hi)
    n_nan_bins = int(np.isnan(bm.eta[::bin_px, ::bin_px]).sum())
    assert bm.n_empty == n_nan_bins and 0 < bm.n_faint <= bm.n_empty
    assert f"{bm.n_empty} {'pixel' if bin_px == 1 else 'bin'}(s) have no value ({bm.n_faint}: " in bm.what


def test_a_map_of_few_counts_has_its_image_once_binned():
    """A tenth of the counts (about 20 per pixel, as real maps of large fields): per pixel the composition is under
    its counting noise and the reason says to bin; binned 4 x 4 the phases have their true coefficient."""
    an, _cube, phase, true, mean, _per = _simulated_map(scale=0.1)
    zs = [NA, AL, SI, CA, TI, FE]
    comp, _ = _comp({z: mean[z] for z in zs}, fit=_fit_of(an.spectrum, zs))
    with pytest.raises(ValueError, match="bin the pixels$"):
        maptools.bse_map(an, comp)
    b4 = maptools.bse_map(an, comp, None, 4)
    hole = phase == HOLE
    assert np.isfinite(b4.eta[~hole]).mean() > 0.97
    truth = [_pap(t) for t in true[:2]]
    contrast = truth[1] - truth[0]
    # the elements that differ between the two phases follow their map, and each phase has its true mean to a tenth
    # of the contrast (the test can fail: with sodium and aluminium kept in proportion the means are a sixth off)
    assert b4.scaled[:4] == ["Na K", "Al K", "Si K", "Ca K"]
    for k in (0, 1):
        assert float(np.nanmean(b4.eta[phase == k])) == pytest.approx(truth[k], abs=0.1 * contrast), k


def test_a_rare_phase_at_few_counts_is_said_to_be_held():
    """A known limit, said and not silent: at a third of the counts the iron map (one pixel in 50) varies by less
    than its counting noise per pixel. Iron is then kept in proportion and named; binned 4 x 4 it is followed."""
    an, _cube, _phase, _true, mean, _per = _simulated_map(scale=0.3)
    zs = [NA, AL, SI, CA, TI, FE]
    comp, _ = _comp({z: mean[z] for z in zs}, fit=_fit_of(an.spectrum, zs))
    b1 = maptools.bse_map(an, comp)
    assert "Fe (its map is within its counting noise)" in b1.held and "Fe K" not in b1.scaled
    assert "kept in proportion: " in b1.what and "Fe (its map is within its counting noise)" in b1.what
    assert "Fe K" in maptools.bse_map(an, comp, None, 4).scaled


def test_a_line_cut_by_the_end_of_the_pixel_spectra_does_not_count_for_its_neighbours():
    """Pixel spectra that end at 1.80 keV, on the Si Kα peak (1.740 keV): the top of the peak is above the channels
    the fit can use, its foot is in them. Silicon has no map, and sodium and aluminium keep their true counts."""
    whole, whole_cube, phase, true, mean, per_fraction = _simulated_map()
    an, cube = _part(whole, whole_cube, 60, 80, n_channels=180, block_rows=60)
    m, spec = an.map_data, an.spectrum
    zs = [NA, AL, SI, CA, TI, FE]
    fit = _fit_of(spec, zs)
    fams, w = fitnet.net_weights(spec, fit, m.n_channels)
    assert [f.z for f in fams] == [NA, AL] and (SI, "K") in fit.solved and w.shape == (2, 180)
    maps, _total = maptools.weighted_maps(m, w)

    def errors(nets, weights):
        """(mean net - true counts) / true counts and its standard error, per family and phase."""
        out = {}
        for f, net, row in zip(fams, nets, weights):
            var = cube @ row ** 2
            for k in (0, 1):
                where = phase == k
                want = per_fraction[f.z] * true[k][f.z]
                out[(f.z, k)] = ((float(net[where].mean()) - want) / want,
                                 math.sqrt(float(var[where].mean()) / where.sum()) / want)
        return out

    for key, (err, se) in errors(maps, w).items():
        assert abs(err) < 5 * se + 0.02, key
    # the test can fail: with silicon out of the least squares, the foot of its peak is counted for aluminium
    without = replace(fit, solved=[k for k in fit.solved if k[0] != SI])
    fams2, w2 = fitnet.net_weights(spec, without, m.n_channels)
    assert [f.z for f in fams2] == [NA, AL]
    wrong = errors(maptools.weighted_maps(m, w2)[0], w2)
    assert wrong[(AL, 0)][0] > 0.1 > 10 * wrong[(AL, 0)][1]
    # in the image (binned: sodium and aluminium alone are too few counts per pixel), silicon is named as having
    # no line in the pixel spectra
    comp, _ = _comp({z: mean[z] for z in zs}, fit=fit)
    bm = maptools.bse_map(an, comp, None, 4)
    assert "Si (line above the pixel spectra)" in bm.held and bm.scaled == ["Na K", "Al K"]


def test_net_counts_of_a_pixel_are_the_truth_of_a_simulated_map():
    """Mean net counts of each phase against the counts the map was drawn from, and the scatter of the hole (where
    every line holds nothing) against the Poisson variance of the weights: no formula in common with the fit."""
    an, cube, phase, true, _mean, per_fraction = _simulated_map()
    m, spec = an.map_data, an.spectrum
    zs = [NA, AL, SI, CA, TI, FE]
    fit = _fit_of(spec, zs)
    assert not fit.problems, fit.problems
    fams, w = fitnet.net_weights(spec, fit, m.n_channels)
    maps, total = maptools.weighted_maps(m, w)
    for f, net, row in zip(fams, maps, w):
        var = cube @ row ** 2
        for k in range(3):
            where = phase == k
            want = per_fraction[f.z] * true[k].get(f.z, 0.0)
            se = math.sqrt(float(var[where].mean()) / where.sum())
            # within 5 standard errors and 2 % (the shapes of the fit are refined on the noisy sum spectrum).
            # Over 40 such maps the deviations of a line with no counts average 0.2 +- 0.16 standard errors with
            # a spread of 1.13: no bias, and tails a little wider than the standard error says (few counts with
            # weights up to 2)
            assert abs(float(net[where].mean()) - want) < 5 * se + 0.02 * want, (f.name, k)
        hole = phase == HOLE
        assert abs(float(net[hole].mean())) < 5 * math.sqrt(float(var[hole].mean()) / hole.sum()), f.name
        assert float(net[hole].var()) == pytest.approx(float(var[hole].mean()), rel=0.2), f.name
    # the test can fail: Na Kα with side windows placed clear of the lines of the list (the former route of the
    # image) has negative net counts in the matrix, where sodium is 4 wt %: its left window lies below 0.43 keV
    na = maptools.net_layer(an, xlines.main_line(NA, float(spec.hv_kv)), spec.z_identified)
    maptools.compute_layers(m, [na])
    na_fit = maps[[f.z for f in fams].index(NA)]
    assert len(na.windows) == 3 and m.energy_kev[na.windows[1][1]] < 0.43
    assert float(na.values[phase == 0].mean()) < 0 < float(na_fit[phase == 0].mean())


def test_simulated_map_with_a_hole_crowded_lines_and_an_element_in_its_noise(monkeypatch):
    """The image against the truth of each phase (closed form, from the compositions the map was drawn from).
    Titanium is in the composition (several wt %) with a map far inside its noise: kept in proportion. Iron has a
    low mean too, in one pixel of 50: its map varies, it is followed. The hole holds no element: no value."""
    an, cube, phase, true, mean, _per = _simulated_map()
    m, spec = an.map_data, an.spectrum
    zs = [NA, AL, SI, CA, TI, FE]
    fit = _fit_of(spec, zs)
    comp, ref = _comp({z: mean[z] for z in zs}, fit=fit)
    assert maptools.BSE_MIN_MEAN == pytest.approx(1 / 3) and maptools.BSE_STRUCTURE == 2.0
    # what the test is about, measured here on the cube: the titanium map is far inside its noise, the iron map has
    # a low mean too and varies by more than its noise
    g = _weights_written_out(spec, fit, m.n_channels)
    net_ti, var_ti = cube @ g[(TI, "K")], cube @ g[(TI, "K")] ** 2
    net_fe, var_fe = cube @ g[(FE, "K")], cube @ g[(FE, "K")] ** 2
    assert 0 < net_ti.mean() < math.sqrt(var_ti.mean()) / 3 and net_ti.var() < 2 * var_ti.mean()
    assert 0 < net_fe.mean() < math.sqrt(var_fe.mean()) / 3 and net_fe.var() > 2 * var_fe.mean()

    bm = maptools.bse_map(an, comp)
    assert bm.held == ["Ti (its map is within its counting noise)"]
    assert bm.scaled == ["Na K", "Al K", "Si K", "Ca K", "Fe K"] and "kept in proportion: Ti (its map is within" in bm.what
    hole = phase == HOLE
    assert np.isnan(bm.eta[hole]).mean() > 0.97 and np.isfinite(bm.eta[~hole]).mean() > 0.97
    assert bm.n_empty == int(np.isnan(bm.eta).sum()) and bm.n_faint >= int(np.isnan(bm.eta[hole]).sum())
    truth = [_pap(t) for t in true[:3]]
    assert truth[0] < truth[1] < truth[2]
    # the mean of each phase is its truth, to a tenth of its contrast with the matrix (the matrix: of the particles')
    for k, contrast in ((0, truth[1] - truth[0]), (1, truth[1] - truth[0]), (2, truth[2] - truth[0])):
        assert float(np.nanmean(bm.eta[phase == k])) == pytest.approx(truth[k], abs=0.1 * contrast), k

    # binned 4 x 4 the titanium map is still within its noise: a bin holds 16 times the mean for 4 times the noise
    b4 = maptools.bse_map(an, comp, None, 4)
    assert b4.held == bm.held and 16 * net_ti.mean() < math.sqrt(16 * var_ti.mean()) / 3
    # nothing above its noise: said, with what to do
    only_ti, _ = _comp({TI: 1.0}, fit=fit)
    with pytest.raises(ValueError, match="no element map stands above its counting noise: bin the pixels"):
        maptools.bse_map(an, only_ti)
    # an element detected in the whole-map spectrum that the method does not quantify is not in the image: named
    partial, _ = _comp({z: mean[z] for z in zs if z != FE}, fit=fit)
    partial.elements.append(SimpleNamespace(z=FE, family="K", wt_frac=None, entered=False, detected=True))
    # oxygen marked, detected and not quantified is in the image all the same: by stoichiometry
    partial.elements.append(SimpleNamespace(z=O, family="K", wt_frac=None, entered=False, detected=True))
    bp = maptools.bse_map(an, partial)
    assert "O by stoichiometry at each pixel" in bp.what
    assert bp.left_out == ["Fe"] and "not in the image: Fe (detected in the whole-map spectrum" in bp.what
    assert "Fe K" not in bp.scaled and bm.left_out == []

    # the second rule on the noise of a map, alone: the counting noise of the titanium map is more than a third
    # of the summed share of an average pixel (written out: its share with its oxygen, over mean / noise of its map)
    valences, _ = load_valences()
    o_per = {z: (int(valences[symbol(z)]) / 2.0) * xlines.atomic_weight(O) / xlines.atomic_weight(z) for z in zs}
    part = {z: ref[z] * (1 + o_per[z]) * math.sqrt(float((cube @ g[(z, "K")] ** 2).mean()))
            / float((cube @ g[(z, "K")]).mean()) for z in zs}
    assert sum(ref.values()) == pytest.approx(1.0) and part[TI] > 1 / 3 > max(v for z, v in part.items() if z != TI)
    with monkeypatch.context() as mp:
        mp.setattr(maptools, "BSE_MIN_MEAN", 0.0)
        capped = maptools.bse_map(an, comp)
        assert capped.held == ["Ti (the counting noise of its map would hide the others)"]
        assert capped.eta == pytest.approx(bm.eta, rel=1e-12, nan_ok=True)
    # the tests can fail. Without the rules on the noise of a map, titanium scaled by its own map leaves a large
    # part of the pixels of the sample without a possible composition
    with monkeypatch.context() as mp:
        mp.setattr(maptools, "BSE_MIN_MEAN", 0.0)
        mp.setattr(maptools, "BSE_SEEN_SIGMA", 1e-9)
        loose = maptools.bse_map(an, comp)
        assert loose.held == [] and np.isnan(loose.eta[~hole]).mean() > 0.2 > 20 * np.isnan(bm.eta[~hole]).mean()
    # without the rule on the pixels where nothing is detected, the hole is filled with values from the lightest
    # to the heaviest element
    with monkeypatch.context() as mp:
        mp.setattr(maptools, "BSE_SEEN_SIGMA", 0.0)
        filled = maptools.bse_map(an, comp).eta[hole]
        assert np.isfinite(filled).mean() > 0.2 and np.nanstd(filled) > 3 * (truth[2] - truth[0]) / 4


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
        # the fixture holds about 30 counts per pixel: with the rules on counting noise it has no image (checked at
        # the end). They are tested on the simulated map above; here they are off until then
        monkeypatch.setattr(maptools, "BSE_SEEN_SIGMA", 1e-9)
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
        # too few counts per pixel: the tile and the note say what to do, nothing is raised
        monkeypatch.setattr(maptools, "BSE_SEEN_SIGMA", 3.0)
        mv.set_bse(2)
        w.jobs.wait(120)
        app.processEvents()
        assert mv.layer("bse").values is None and mv._bse_error.startswith("no calculated BSE: ")
        assert mv._bse_error.endswith(": bin the pixels (Display ▾ > Calculated BSE)")
        assert mv._pending_text("bse") == mv._bse_error and mv._bse_error in mv.note.text()
        mv.set_bse(0)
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
