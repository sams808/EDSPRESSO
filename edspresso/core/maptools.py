"""Map exploration tools (GUI-independent): cube passes with progress and cancel, element windows from line energies,
background-subtracted (net) maps, masked region spectra and line profiles across a map.

Every product is defined by what it sums, and the definition travels with it (`Layer.note`, spectrum header
"derived"). Raw counts are never smoothed, clipped or resampled; a net map can be negative where the background
estimate exceeds the counts, and is shown as such.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Callable

import numpy as np

from ..io.elements import symbol
from ..io.mapline import MapData
from ..io.model import Analysis
from . import lines as xlines
from .mapline import _derived
from .spectrum import ROI, default_roi

log = logging.getLogger("edspresso.core")

Progress = Callable[[float], None] | None
Cancel = Callable[[], bool] | None


class Cancelled(Exception):
    """A cube pass stopped because the user cancelled it."""


def _blocks(m: MapData, r0: int = 0, r1: int | None = None, progress: Progress = None, cancelled: Cancel = None):
    blocks = list(m.row_blocks(r0, r1))
    for i, (a, b) in enumerate(blocks):
        if cancelled is not None and cancelled():
            raise Cancelled()
        yield a, b
        if progress is not None:
            progress((i + 1) / len(blocks))


def window_maps(m: MapData, windows: list[tuple[int, int]], progress: Progress = None,
                cancelled: Cancel = None) -> list[np.ndarray]:
    """Counts per pixel in inclusive channel windows, one pass over the cube (same sums as MapData.window_maps)."""
    for s, e in windows:
        if not (0 <= s <= e < m.n_channels):
            raise ValueError(f"channel window {s}..{e} outside 0..{m.n_channels - 1}")
    outs = [np.empty((m.n_lines, m.n_points), dtype=np.int64) for _ in windows]
    for a, b in _blocks(m, progress=progress, cancelled=cancelled):
        block = m.read_block(a, b)
        for out, (s, e) in zip(outs, windows):
            out[a:b] = block[:, :, s:e + 1].sum(axis=2, dtype=np.int64)
    return outs


_WEIGHT_CHUNK = 2_000_000  # counts turned into float64 at a time in `weighted_maps` (16 MB)


def weighted_maps(m: MapData, weights: np.ndarray, progress: Progress = None,
                  cancelled: Cancel = None) -> tuple[np.ndarray, np.ndarray]:
    """Per pixel, the counts times each row of `weights` (rows x n_channels) summed over the channels: float64
    (rows, n_lines, n_points); and the spectrum summed over the pixels (int64, n_channels). One pass over the cube.
    With the weights of `fitnet.net_weights` a row is the net counts of a line family in every pixel."""
    w = np.asarray(weights, dtype=np.float64)
    if w.ndim != 2 or w.shape[1] != m.n_channels:
        raise ValueError(f"weights of shape {w.shape} do not match the {m.n_channels} channels of the pixel spectra")
    out = np.empty((w.shape[0], m.n_lines, m.n_points))
    total = np.zeros(m.n_channels, dtype=np.int64)
    step = max(1, _WEIGHT_CHUNK // m.n_channels)
    for a, b in _blocks(m, progress=progress, cancelled=cancelled):
        flat = np.asarray(m.read_block(a, b)).reshape(-1, m.n_channels)
        total += flat.sum(axis=0, dtype=np.int64)
        part = np.empty((flat.shape[0], w.shape[0]))
        for i in range(0, flat.shape[0], step):
            part[i:i + step] = flat[i:i + step].astype(np.float64) @ w.T
        out[:, a:b] = part.T.reshape(w.shape[0], b - a, m.n_points)
    return out, total


def mask_sum(m: MapData, mask: np.ndarray, progress: Progress = None, cancelled: Cancel = None) -> np.ndarray:
    """Summed pixel spectra of the pixels where mask is True (int64, n_channels); reads only the rows it needs."""
    if mask.shape != (m.n_lines, m.n_points):
        raise ValueError(f"mask {mask.shape} does not match the {m.n_lines} x {m.n_points} map")
    rows = np.nonzero(mask.any(axis=1))[0]
    total = np.zeros(m.n_channels, dtype=np.int64)
    if rows.size == 0:
        return total
    cols = np.nonzero(mask.any(axis=0))[0]
    r0, r1, c0, c1 = int(rows[0]), int(rows[-1]) + 1, int(cols[0]), int(cols[-1]) + 1
    for a, b in _blocks(m, r0, r1, progress, cancelled):
        block = m.read_block(a, b, c0, c1)
        total += block[mask[a:b, c0:c1]].sum(axis=0, dtype=np.int64)
    return total


def mask_spectrum(an: Analysis, mask: np.ndarray, what: str, counts: np.ndarray | None = None):
    """Spectrum of a masked part of a map (a lasso, a polygon, a phase). Live time nominal: pixels x dwell x frames."""
    m = an.map_data
    n_px = int(mask.sum())
    if counts is None:
        counts = mask_sum(m, mask)
    lt = n_px * m.dwell_us * 1e-6 * m.n_frames
    label = f"{an.label}, {what} ({n_px} px)"
    log.info("map spectrum %s: %s, %d px, %d counts, nominal live time %.6g s", an.h5path, what, n_px,
             int(counts.sum()), lt)
    return _derived(an, counts, m.energy_kev, lt, label, f"{m.source} summed over a {n_px}-pixel mask ({what})",
                    f"sum of SPD pixel spectra over a {n_px}-pixel mask ({what}); live time nominal = {n_px} px x "
                    f"{m.dwell_us:g} us x {m.n_frames} frames")


# ------------------------------------------------------------------------------------------------ element windows
@dataclass
class Layer:
    """One map layer the explorer can show. `values` stays None until computed (cube pass)."""

    key: str  # unique: 'stored:Si K', 'win:Fe Kα', 'net:Fe Kα', 'band:4.510-4.620', 'total', 'electron', 'phases'
    title: str  # short, shown on the tile
    kind: str  # stored | window | net | band | total | electron | phases
    unit: str
    note: str  # what was summed, in words: the record
    z: int | None = None
    windows: list[tuple[int, int]] = field(default_factory=list)  # channel windows read from the cube
    values: np.ndarray | None = None
    weights: np.ndarray | None = None  # per-channel weights on the counts of a pixel (`fit_layers`), not windows
    noise: float | None = None  # counting sigma of the value of a pixel of average counts, when it is known


def channels_of(spec_energy_kev: np.ndarray, lo_kev: float, hi_kev: float, n_cube: int) -> tuple[int, int] | None:
    """Inclusive cube channels whose energies lie in [lo, hi]; None if none of them is inside the cube."""
    idx = np.nonzero((spec_energy_kev >= lo_kev - 1e-9) & (spec_energy_kev <= hi_kev + 1e-9))[0]
    idx = idx[idx < n_cube]
    return (int(idx[0]), int(idx[-1])) if idx.size else None


def element_roi(an: Analysis, line: xlines.Line, avoid_z) -> ROI:
    """ROI of a line for a map: line ± 1 FWHM with automatic background windows (core.spectrum.default_roi) on the
    map's own sum spectrum, restricted to the channels the pixel spectra hold."""
    return default_roi(an.spectrum, line, avoid_z=avoid_z)


def window_layer(an: Analysis, line: xlines.Line, avoid_z) -> Layer:
    m = an.map_data
    roi = element_roi(an, line, avoid_z)
    ch = channels_of(m.energy_kev, roi.lo_kev, roi.hi_kev, m.n_channels)
    if ch is None:
        raise ValueError(f"{line.name} ({line.energy_kev:.3f} keV) lies above the per-pixel spectra "
                         f"(they stop at {m.energy_kev[-1]:.2f} keV)")
    return Layer(f"win:{line.name}", line.name, "window", "counts",
                 f"counts per pixel in channels {ch[0]}–{ch[1]} ({m.energy_kev[ch[0]]:.3f}–{m.energy_kev[ch[1]]:.3f} "
                 f"keV): {line.name} ± 1 FWHM, recomputed from the spectrum cube; background included",
                 z=line.z, windows=[ch])


def band_layer(m: MapData, lo_kev: float, hi_kev: float) -> Layer:
    ch = channels_of(m.energy_kev, lo_kev, hi_kev, m.n_channels)
    if ch is None:
        raise ValueError(f"{lo_kev:.3f}–{hi_kev:.3f} keV holds no channel of the per-pixel spectra "
                         f"(0–{m.energy_kev[-1]:.2f} keV)")
    e0, e1 = m.energy_kev[ch[0]], m.energy_kev[ch[1]]
    return Layer(f"band:{e0:.3f}-{e1:.3f}", f"{e0:.2f}–{e1:.2f} keV", "band", "counts",
                 f"counts per pixel in channels {ch[0]}–{ch[1]} ({e0:.3f}–{e1:.3f} keV), recomputed from the cube; "
                 f"background included", windows=[ch])


def net_layer(an: Analysis, line: xlines.Line, avoid_z) -> Layer:
    """Background-subtracted map of a line: per pixel, the same model as core.spectrum.integrate_roi (straight line
    through the per-channel means of two side windows, or a constant from one). Windows: ROI first, then sides."""
    m = an.map_data
    roi = element_roi(an, line, avoid_z)
    ch = channels_of(m.energy_kev, roi.lo_kev, roi.hi_kev, m.n_channels)
    if ch is None:
        raise ValueError(f"{line.name} lies above the per-pixel spectra (they stop at {m.energy_kev[-1]:.2f} keV)")
    sides = [channels_of(m.energy_kev, *w, m.n_channels) if w is not None else None
             for w in (roi.bg_left_kev, roi.bg_right_kev)]
    windows = [ch] + [s for s in sides if s is not None]
    bg = " and ".join(f"{side} channels {s[0]}–{s[1]}" for side, s in zip(("left", "right"), sides) if s is not None)
    model = {3: "linear between two side windows", 2: "constant from one side window", 1: "none (no line-free window)"}
    return Layer(f"net:{line.name}", f"{line.name} net", "net", "net counts",
                 f"{line.name}: counts in channels {ch[0]}–{ch[1]} minus a background per pixel ({model[len(windows)]}"
                 f"{': ' + bg if bg else ''}; integrate_roi model). Single pixels hold few counts: values scatter "
                 f"around zero off the phase and can be negative; nothing is clipped", z=line.z, windows=windows)


def net_from_windows(energy_kev: np.ndarray, windows: list[tuple[int, int]], sums: list[np.ndarray]) -> np.ndarray:
    """Per-pixel net = gross - background from the window sums of `net_layer` (float64, may be negative)."""
    gross = sums[0].astype(np.float64)
    (s, e) = windows[0]
    if len(windows) == 1:
        return gross
    e_roi = energy_kev[s:e + 1]
    if len(windows) == 2:
        (a, b) = windows[1]
        return gross - (e - s + 1) * sums[1] / (b - a + 1)
    (la, lb), (ra, rb) = windows[1], windows[2]
    nl, nr = lb - la + 1, rb - ra + 1
    el, er = float(energy_kev[la:lb + 1].mean()), float(energy_kev[ra:rb + 1].mean())
    t = (e_roi - el) / (er - el)
    return gross - float(np.sum(1 - t)) / nl * sums[1] - float(np.sum(t)) / nr * sums[2]


def net_variance_from_windows(energy_kev: np.ndarray, windows: list[tuple[int, int]],
                              sums: list[np.ndarray]) -> np.ndarray:
    """Per-pixel counting variance of `net_from_windows`: the counts of each window are Poisson (variance = counts)
    and the net is the ROI sum minus a weighted sum of the side windows, so the variance is the ROI sum plus the
    side sums times their weights squared (float64)."""
    var = sums[0].astype(np.float64)
    (s, e) = windows[0]
    if len(windows) == 1:
        return var
    if len(windows) == 2:
        (a, b) = windows[1]
        return var + ((e - s + 1) / (b - a + 1)) ** 2 * sums[1]
    (la, lb), (ra, rb) = windows[1], windows[2]
    nl, nr = lb - la + 1, rb - ra + 1
    el, er = float(energy_kev[la:lb + 1].mean()), float(energy_kev[ra:rb + 1].mean())
    t = (energy_kev[s:e + 1] - el) / (er - el)
    return var + (float(np.sum(1 - t)) / nl) ** 2 * sums[1] + (float(np.sum(t)) / nr) ** 2 * sums[2]


def compute_layers(m: MapData, layers: list[Layer], progress: Progress = None, cancelled: Cancel = None) -> None:
    """Fill `values` of window, band and net layers in ONE pass over the cube, and those of the layers with
    weights (`fit_layers`) in one more."""
    fitted = [ly for ly in layers if ly.values is None and ly.weights is not None]
    if fitted:
        maps, _ = weighted_maps(m, np.stack([ly.weights for ly in fitted]), progress, cancelled)
        for ly, v in zip(fitted, maps):
            ly.values = v
        log.info("computed %d map(s) from the peak fit in one pass over the cube: %s", len(fitted),
                 ", ".join(ly.title for ly in fitted))
    todo = [ly for ly in layers if ly.values is None and ly.windows]
    if not todo:
        return
    wins = sorted({w for ly in todo for w in ly.windows})
    sums = dict(zip(wins, window_maps(m, wins, progress, cancelled)))
    for ly in todo:
        if ly.kind == "net":
            ly.values = net_from_windows(m.energy_kev, ly.windows, [sums[w] for w in ly.windows])
        else:
            ly.values = sums[ly.windows[0]]
    log.info("computed %d map layer(s) from the cube in one pass: %s", len(todo), ", ".join(ly.title for ly in todo))


# ------------------------------------------------------------------------------------------------ maps from the fit
# Two fitted nets whose counting errors go together at this correlation or more (in absolute value) are lines the
# spectrum of the map cannot tell apart: nearly two thirds of the variance of each (0.8 ** 2) is not knowing the
# other, and each sigma is 1 / sqrt(1 - 0.8 ** 2) = 5 / 3 of what it would be alone. A choice. On a real map, lines
# one detector width apart read up to 0.6, and two elements with lines on the same peak 0.94 to 0.96.
FIT_SHARED = 0.8


@dataclass
class FitMaps:
    """The element maps the peak fit of a map's spectrum can give (`fit_layers`)."""

    layers: list[Layer]  # one per marked element, or per group of lines the fit cannot tell apart; weights set
    skipped: list[str]  # marked elements with no map, each with the reason
    shared: list[list[str]]  # the groups: names of the line families of each


def fit_layers(an: Analysis, zs, beam_kev: float | None = None) -> FitMaps:
    """Maps of the marked elements from the peak fit of the whole-map spectrum: per pixel, the net counts of the
    main line family of each element, by the fit applied to the pixel's spectrum (`fitnet.net_weights`: same line
    positions and widths, overlapping lines separated as in the fit, the top-hat filter in place of a background
    window). The pixels of a map add up to the fitted net of the whole map.

    Lines the fit cannot tell apart (counting errors of their nets correlated at `FIT_SHARED` or more: the
    correlation matrix is that of the weights on the Poisson counts of the sum spectrum) get ONE map, of their
    summed net: the sum is well determined, each part is not (two elements on one peak gave two maps of noise
    four times the noise of either alone). A marked element whose main family the fit does not solve (no peak at
    its line, lines above the pixel spectra) has no map and is named in `skipped`.
    ValueError (from `fitnet.net_weights`) when no family can be solved in the channels of the pixel spectra."""
    from . import fitnet
    m, sp = an.map_data, an.spectrum
    zs = list(zs)
    beam = float(beam_kev or sp.hv_kv)
    fit = fitnet.fit(sp, fitnet.display_families(zs, beam), companions=True)
    fams, w = fitnet.net_weights(sp, fit, m.n_channels)
    counts = np.maximum(np.asarray(sp.counts[:w.shape[1]], dtype=np.float64), 0.0)
    cov = (w * counts) @ w.T
    sd = np.sqrt(np.maximum(np.diag(cov), 0.0))
    rho = cov / np.where(np.outer(sd, sd) > 0, np.outer(sd, sd), np.inf)
    index = {(f.z, f.family): k for k, f in enumerate(fams)}
    no_peak = {tuple(k) for k in fit.no_peak}
    main: dict[int, int] = {}  # row of the weights -> position of its element in the marked list
    skipped = []
    for pos, z in enumerate(zs):
        f = fit.net_of(z)
        if f is None:
            skipped.append(f"{symbol(z)}: no line excited at {beam:g} kV")
        elif (f.z, f.family) in index:
            main[index[(f.z, f.family)]] = pos
        elif (f.z, f.family) in no_peak:
            skipped.append(f"{f.name}: no peak at its line in the spectrum of the whole map")
        elif f.lines and max(f.lines, key=lambda ln: ln[2])[1] > m.energy_kev[-1]:
            skipped.append(f"{f.name}: its lines lie above the per-pixel spectra (they stop at "
                           f"{m.energy_kev[-1]:.2f} keV)")
        else:
            skipped.append(f"{f.name}: not fitted (its main line is not detected in the spectrum of the whole map)")
    # groups: connected lines of the graph "cannot be told apart", over every solved family (a companion family of
    # another element can be the one a main family shares its peak with)
    group = list(range(len(fams)))
    for i in range(len(fams)):
        for j in range(i):
            if abs(rho[i, j]) >= FIT_SHARED:
                a, b = group[i], group[j]
                group = [a if g == b else g for g in group]
    layers, shared, done = [], [], set()
    for k in sorted(main, key=main.get):
        if group[k] in done:
            continue
        done.add(group[k])
        members = [i for i in range(len(fams)) if group[i] == group[k]]
        members.sort(key=lambda i: (main.get(i, len(zs)), i))
        names = [fams[i].name for i in members]
        f = fams[k]
        if len(members) == 1 and f.sigma > 0 and f.net < -fitnet.SECONDARY_MIN_SIGMA * f.sigma:
            # impossible: flagged, not drawn (seen on a real map for a line next to a peak given to two marked
            # elements of which one is not in the sample)
            skipped.append(f"{f.name}: its fitted net over the whole map is negative ({f.net:.0f} ± {f.sigma:.0f} "
                           f"counts): no map. A marked element that is not in the sample, with a line next to it, "
                           f"can cause this")
            continue
        net = float(sum(fams[i].net for i in members))
        how = ("per pixel from the peak fit of the whole-map spectrum applied to the spectrum of each pixel (same "
               "line positions and widths; overlapping lines separated as in the fit, no background window). The "
               f"pixels add up to the fitted net of the map, {net:.0f} counts. Single pixels hold few counts: "
               "values scatter around zero off the phase and can be negative; nothing is clipped")
        if len(members) == 1:
            note = f"{names[0]}: net counts {how}"
        else:
            worst = max(abs(rho[i, j]) for i in members for j in members if i != j)
            shared.append(names)
            note = (f"{' + '.join(names)}: these lines stand in one peak of this map and the fit cannot tell them "
                    f"apart (the counting errors of their nets go together at {worst:.2f}). One map of their summed "
                    f"net counts, {how}. To split the peak, unmark the elements that are not in the sample")
        lead = max((i for i in members if i in main), key=lambda i: abs(fams[i].net))
        ws = w[members].sum(axis=0)
        # Poisson variance of a weighted sum of counts = (w ** 2) @ counts; a pixel of average counts holds the
        # spectrum of the map over the number of pixels
        noise = float(np.sqrt(max(float((ws ** 2) @ counts), 0.0) / (m.n_lines * m.n_points)))
        layers.append(Layer("fit:" + "+".join(names), " + ".join(names), "net", "net counts", note, z=fams[lead].z,
                            weights=ws, noise=noise))
    return FitMaps(layers, skipped, shared)


# ------------------------------------------------------------------------------------------------ line profiles
def line_profile(values: np.ndarray, p0: tuple[float, float], p1: tuple[float, float], width_px: int = 1):
    """Profile of a 2-D array along p0 -> p1 (x = column, y = row, in pixel units, pixel centres at integers + 0.5).

    One sample per pixel step along the line; each sample SUMS the nearest pixels at perpendicular offsets
    -(w-1)/2 .. (w-1)/2 (no interpolation, nothing resampled). Returns (distance_px, sums, n_pixels per sample).
    """
    (x0, y0), (x1, y1) = p0, p1
    length = float(np.hypot(x1 - x0, y1 - y0))
    n = max(2, int(np.floor(length)) + 1)
    t = np.linspace(0.0, 1.0, n)
    xs, ys = x0 + t * (x1 - x0), y0 + t * (y1 - y0)
    ux, uy = ((x1 - x0) / length, (y1 - y0) / length) if length > 0 else (1.0, 0.0)
    nx, ny = -uy, ux
    offs = np.arange(width_px) - (width_px - 1) / 2.0
    rows, cols = values.shape
    sums = np.zeros(n, dtype=np.float64)
    count = np.zeros(n, dtype=np.int64)
    for k in offs:
        c = np.floor(xs + k * nx).astype(int)
        r = np.floor(ys + k * ny).astype(int)
        ok = (r >= 0) & (r < rows) & (c >= 0) & (c < cols)
        sums[ok] += values[r[ok], c[ok]]
        count[ok] += 1
    return t * length, sums, count


# ------------------------------------------------------------------------------------------------ analysed depth
# Fewest counts in a block of pixels for a depth: the depth moves little with the composition, and on the
# developer's glass maps the depths of blocks of about 1 500 counts scatter by under 4 % (light lines) and under
# 1 % (lines above 1.4 keV). Fewer counts than this in a block: the block is made larger.
DEPTH_MIN_COUNTS = 1.0e3
DEPTH_BLOCKS = {"blocks": 300, "fine": 1200}  # blocks in a depth map: one peak fit each (0.1 to 0.2 s)


def block_edge_px(m: MapData, total_counts: float, max_blocks: int, min_counts: float = DEPTH_MIN_COUNTS) -> int:
    """Edge (pixels) of the square blocks a map is cut into: at most about `max_blocks` blocks, and at least
    `min_counts` counts in a block on average."""
    n_px = m.n_lines * m.n_points
    by_time = int(np.ceil(np.sqrt(n_px / max_blocks)))
    per_px = float(total_counts) / n_px
    by_counts = int(np.ceil(np.sqrt(min_counts / per_px))) if per_px > 0 else max(m.n_lines, m.n_points)
    return max(1, min(max(by_time, by_counts), max(m.n_lines, m.n_points)))


def block_spectra(m: MapData, edge_px: int, progress: Progress = None, cancelled: Cancel = None) -> np.ndarray:
    """Summed pixel spectra of every edge x edge block of the map, int64 (rows of blocks, columns of blocks,
    channels), one pass over the cube. The blocks of the last row and column are smaller when the map is not a
    multiple of the edge: every pixel is in one block."""
    if edge_px < 1:
        raise ValueError(f"block edge {edge_px} px")
    nby, nbx = -(-m.n_lines // edge_px), -(-m.n_points // edge_px)
    out = np.zeros((nby, nbx, m.n_channels), dtype=np.int64)
    col_starts = np.arange(0, m.n_points, edge_px)
    for a, b in _blocks(m, progress=progress, cancelled=cancelled):
        by_col = np.add.reduceat(m.read_block(a, b), col_starts, axis=1, dtype=np.int64)  # (rows, nbx, channels)
        starts = np.array([a] + [r for r in range(a + 1, b) if r % edge_px == 0])  # rows where a block row begins
        out[starts // edge_px] += np.add.reduceat(by_col, starts - a, axis=0)  # += : a block row can span two reads
    return out


@dataclass
class DepthMap:
    """Analysed depth over a map, in mass depth (ug/cm2): one value per block of pixels or per region, written in
    every pixel of it. NaN where there is no value (no composition, line not seen, pixel outside every region)."""

    what: str  # how it was cut, in words: the record
    emitted_ug_cm2: dict[str, np.ndarray]  # line name ("Si K") -> (n_lines, n_points)
    range_ug_cm2: np.ndarray  # electron range
    n_parts: int
    failed: list[str] = field(default_factory=list)  # parts without a composition, and why


def _paint(dm: DepthMap, where, depth) -> None:
    dm.range_ug_cm2[where] = depth.range_ug_cm2
    for ln in depth.lines:
        if ln.name not in dm.emitted_ug_cm2:
            dm.emitted_ug_cm2[ln.name] = np.full(dm.range_ug_cm2.shape, np.nan)
        dm.emitted_ug_cm2[ln.name][where] = ln.emitted_ug_cm2


def depth_map_blocks(an: Analysis, composer, edge_px: int, progress: Progress = None,
                     cancelled: Cancel = None) -> DepthMap:
    """Depth of every edge x edge block of a map, from the composition of the block's summed spectrum.
    composer: Spectrum -> (Composition or None, reason), the composition as the Composition tab computes it."""
    m = an.map_data
    cube_part = 0.1  # of the progress: the pass over the cube is short next to the fits
    sums = block_spectra(m, edge_px, (lambda f: progress(cube_part * f)) if progress else None, cancelled)
    nby, nbx = sums.shape[:2]
    dm = DepthMap(f"blocks of {edge_px} × {edge_px} px ({nbx} × {nby} blocks), one composition per block from the "
                  f"summed spectrum of its pixels", {}, np.full((m.n_lines, m.n_points), np.nan), nby * nbx)
    for i in range(nby):
        for j in range(nbx):
            if cancelled is not None and cancelled():
                raise Cancelled()
            r0, c0 = i * edge_px, j * edge_px
            r1, c1 = min(m.n_lines, r0 + edge_px), min(m.n_points, c0 + edge_px)
            n_px = (r1 - r0) * (c1 - c0)
            where = f"rows {r0}–{r1 - 1}, cols {c0}–{c1 - 1}"
            sp = _derived(an, sums[i, j], m.energy_kev, n_px * m.dwell_us * 1e-6 * m.n_frames,
                          f"{an.label}, {where}", f"{m.source}[{r0}:{r1}, {c0}:{c1}] summed over pixels",
                          f"sum of SPD pixel spectra, {where} ({n_px} px)")
            comp, why = composer(sp)
            if comp is None or getattr(comp, "depth", None) is None:
                dm.failed.append(f"{where}: {why or 'no depth'}")
            else:
                _paint(dm, (slice(r0, r1), slice(c0, c1)), comp.depth)
            if progress is not None:
                progress(cube_part + (1 - cube_part) * (i * nbx + j + 1) / (nby * nbx))
    log.info("depth map %s: %s, %d block(s) without a depth", an.h5path, dm.what, len(dm.failed))
    return dm


def depth_map_regions(an: Analysis, composer, regions, progress: Progress = None,
                      cancelled: Cancel = None) -> DepthMap:
    """Depth of each region of a map, from the composition of its summed spectrum. regions: (name, mask, Spectrum)
    in drawing order: where two regions overlap, the later one is shown."""
    m = an.map_data
    dm = DepthMap(f"{len(regions)} kept region(s), one composition per region from its summed spectrum; pixels "
                  f"outside every region have no value", {}, np.full((m.n_lines, m.n_points), np.nan), len(regions))
    for i, (name, mask, sp) in enumerate(regions):
        if cancelled is not None and cancelled():
            raise Cancelled()
        comp, why = composer(sp)
        if comp is None or getattr(comp, "depth", None) is None:
            dm.failed.append(f"{name}: {why or 'no depth'}")
        else:
            for arr in dm.emitted_ug_cm2.values():  # a line this region does not have: no value where it covers
                arr[mask] = np.nan
            _paint(dm, mask, comp.depth)
        if progress is not None:
            progress((i + 1) / len(regions))
    log.info("depth map %s: %s, %d region(s) without a depth", an.h5path, dm.what, len(dm.failed))
    return dm


# ------------------------------------------------------------------------------------------------ calculated BSE
BSE_BINS = {1: "Per pixel", 2: "Pixels binned 2 × 2", 4: "Pixels binned 4 × 4"}
# A pixel (or bin) has a value when the elements of the composition are detected in it: their summed share is at
# least BSE_SEEN_SIGMA x its counting noise (the detection threshold of a peak, composition.DETECT_SIGMA). Below,
# the pixel holds no composition to compute a coefficient from (a hole, a shadow, the mount, or too few counts at
# this bin size): noise divided by noise gave speckles anywhere between the lightest and the heaviest element,
# which also set the grey scale.
BSE_SEEN_SIGMA = 3.0
# An element's share is scaled by its own net map, n / mean(n), only when that map stands above its counting noise
# at the size of a bin; otherwise the element is kept in proportion to the others. Two ways to stand above it:
# - the mean net counts of a bin reach BSE_MIN_MEAN x the counting noise of a bin. Below, the scatter of n / mean
#   is more than 3 times the share it scales;
# - or the map varies from bin to bin by at least its counting noise (observed variance >= BSE_STRUCTURE x the
#   counting variance): an element of a rare phase has a low mean over the map and a map worth following.
# Choices of the method. On simulated maps of known phases (the design of tests/test_calculated_bse.py at 1, 0.3 and
# 0.1 times its counts, bins of 1, 2 and 4) a threshold on the mean of 1/3 or 1 gives the phases their true mean
# within a twentieth of their contrast; 3, or the variance rule alone, holds elements that do differ between the
# phases and puts the means off by a tenth to a sixth of the contrast, for the same error per pixel.
# And in every case the counting noise of the element's map, as a part of the summed share of an average bin, must
# stay under 1 / BSE_SEEN_SIGMA: beyond, that element alone takes the average bin under the pixel rule. (Boron of
# real glass maps binned 4 x 4: a third to a half of its noise per bin, so followed by the first rule, for 12 to
# 32 wt %: its noise was half to two thirds of the summed share and most bins had no value.)
# "Counting noise" is Poisson here. The cubes of real maps are not exactly Poisson: they hold many more counts of 2
# in a channel of a pixel than pairs of photons give (measured on maps of two files: about a quarter of the events
# above 2.6 keV, almost none below 0.25 keV; why is not known), so the variance of a net map with nothing in it
# reads 1.0 to 1.4 times its Poisson variance at every bin size. BSE_STRUCTURE stays above that, and a threshold
# of 3 sigma is 2.5 to 3 true sigma. TODO: need reference for the statistics of the counts APEX stores in a map.
BSE_MIN_MEAN = 1.0 / 3.0
BSE_STRUCTURE = 2.0


class NoImage(ValueError):
    """`bse_map` has no image to give for this map and composition: the message says why, and what to do when
    something can be done. Any other exception of `bse_map` is an error of the program."""


@dataclass
class BseMap:
    """Backscatter coefficient computed over a map (composition contrast of a backscattered-electron image).
    NaN where there is no value (the elements of the composition are not detected in the pixel, or counting noise
    gives no possible composition)."""

    eta: np.ndarray  # (n_lines, n_points)
    what: str  # how it was computed, in words: the record
    eta_whole: float  # of the composition of the whole map
    scaled: list[str]  # line families whose net map carries their element
    held: list[str]  # elements without a map of their own: kept in proportion to the others
    n_empty: int  # pixels (or bins) without a value
    n_faint: int = 0  # of n_empty: the elements of the composition are not detected there (BSE_SEEN_SIGMA)
    left_out: list[str] = field(default_factory=list)  # detected in the whole map, not quantified: not in the image


def _bin_sum(values: np.ndarray, edge_px: int) -> np.ndarray:
    """Sums over edge x edge bins (the last row and column of bins are smaller when the map is not a multiple)."""
    v = np.asarray(values, dtype=np.float64)
    if edge_px == 1:
        return v
    by_row = np.add.reduceat(v, np.arange(0, v.shape[0], edge_px), axis=0)
    return np.add.reduceat(by_row, np.arange(0, v.shape[1], edge_px), axis=1)


def bse_map(an: Analysis, comp, avoid_z=None, bin_px: int = 1, progress: Progress = None,
            cancelled: Cancel = None) -> BseMap:
    """Backscatter coefficient at every pixel of a map, from its spectra.

    comp: the composition of the whole-map spectrum (`core.composition.Composition` with its `depth.matrix`: mass
    fractions of the measured and entered elements, O by stoichiometry when O is not quantified; and its `fit`).
    Net counts of a pixel: the peak fit of the whole-map spectrum applied to the pixel's spectrum
    (`fitnet.net_weights`: same line positions and widths, overlapping lines separated, the top-hat filter in place
    of a background window). The nets of the pixels add up to the net the composition was computed from. Side
    windows (`net_layer`) are not used: between O K and Si K no window is free of a line, and the one found on
    the flank of O K gave Na, Mg and Al negative nets on a real map whose fit holds them at tens of sigma.
    Per pixel (or bin of pixels), each measured element's mass fraction is the whole-map one times its net map over
    that map's mean: intensity taken as proportional to concentration, the whole map being the standard (matrix
    effects between the phases of the map are neglected).
    Elements without a map (entered as not measured, line above the pixel spectra) keep their proportion to the
    measured ones, and so does an element whose map is within its counting noise at this bin size (`BSE_MIN_MEAN`,
    `BSE_STRUCTURE`: dividing such a map by its mean gives noise many times the share) or whose counting noise
    alone would hide the summed share of an average bin; `held` names them.
    An element detected in the whole-map spectrum and not quantified (no standard, no calibration) has no mass
    fraction to scale: it is not in the image, and `left_out` names it.
    O by stoichiometry is recomputed per pixel. The fractions are normalised to 1 and the coefficient
    is that of their PAP mean atomic number (`matrix.backscatter_coefficient`).
    No value (NaN, counted in `n_empty`): where the summed share of the elements is below `BSE_SEEN_SIGMA` times
    its counting noise (Poisson, propagated through the weights: `n_faint`), and where the noise gives a mean
    atomic number outside the range of the elements of the matrix (an impossible composition; negative shares are
    kept up to there, clipping them would bias the mean).
    `NoImage` (a ValueError), with the reason and what to do, when there is no image to give: nothing to scale,
    no element map above its noise, or a summed share under `BSE_SEEN_SIGMA` times its noise on average where the
    map holds the sample (too few counts per pixel: most pixels would have no value).
    avoid_z is not used (it placed the side windows); kept for the callers.
    It holds the composition contrast only: no topography, no channelling, no detector response."""
    from . import depth as xdepth
    from . import fitnet, matrix
    from .quant import Z_O
    if bin_px not in BSE_BINS:
        raise ValueError(f"bins of {bin_px} px")
    m = an.map_data
    ref = dict(getattr(getattr(comp, "depth", None), "matrix", None) or {})
    if not ref:
        raise NoImage("no composition of the whole map to scale the element maps on")
    found = {e.z: e for e in comp.elements if e.wt_frac and e.z in ref}
    measured = {z: e for z, e in found.items() if e.family and not e.entered}
    held = [f"{symbol(z)} (entered, not measured)" if e.entered else f"{symbol(z)} (no line)"
            for z, e in found.items() if z not in measured]
    fit = getattr(comp, "fit", None)
    if not measured or fit is None:
        raise NoImage("no element of the composition has a line in the pixel spectra")
    spec = an.spectrum
    if len(spec.energy_kev) < m.n_channels or not np.allclose(m.energy_kev, spec.energy_kev[:m.n_channels],
                                                               rtol=0.0, atol=1e-9):
        raise NoImage("the pixel spectra and the whole-map spectrum are not on the same energy axis")
    try:
        fams, w = fitnet.net_weights(spec, fit, m.n_channels)
    except ValueError as exc:  # no fitted channel or family in the pixel spectra, families not separable there
        log.warning("calculated BSE %s: no weights from the peak fit: %s", an.h5path, exc)
        raise NoImage(str(exc)) from exc
    row_of = {(f.z, f.family): k for k, f in enumerate(fams)}
    rows: dict[int, int] = {}
    for z, e in measured.items():
        if (z, e.family) in row_of:
            rows[z] = row_of[(z, e.family)]
        else:
            held.append(f"{symbol(z)} (line above the pixel spectra)")
    if not rows:
        raise NoImage("no element of the composition has a line in the pixel spectra")
    zs = list(rows)
    w_el = w[[rows[z] for z in zs]]
    # first pass over the cube: the net map of each measured element
    maps, cube_sum = weighted_maps(m, w_el, (lambda f: progress(0.5 * f)) if progress else None, cancelled)
    stats: dict[int, tuple[np.ndarray, float, float]] = {}  # Z -> net map per bin, its mean, its counting variance
    in_noise = False
    for i, z in enumerate(zs):
        n = _bin_sum(maps[i], bin_px)
        mean = float(n.mean())
        if not mean > 0:
            held.append(f"{symbol(z)} (no net counts in the pixel spectra)")
            continue
        counting_var = float((w_el[i] ** 2) @ cube_sum) / n.size  # mean Poisson variance of the net of a bin
        if mean < BSE_MIN_MEAN * np.sqrt(counting_var) and float(n.var()) < BSE_STRUCTURE * counting_var:
            held.append(f"{symbol(z)} (its map is within its counting noise)")
            in_noise = True
            continue
        stats[z] = (n, mean, counting_var)
    # Everything below is linear in the nets. With c[z] = ref[z] * net[z] / mean[z] for the followed elements, the
    # others at ref[z] * (sum of the followed c) / (sum of their ref), and O by stoichiometry at sum(c[z] * oxygen
    # per mass): total = sum(c) and root = sum(c * sqrt(Z)) are sums of the nets times one factor per followed element.
    o_by_stoichiometry = Z_O in ref and Z_O not in found
    ox = xdepth.oxygen_per_mass if o_by_stoichiometry else (lambda z: 0.0)

    def factors(follow: list[int]) -> tuple[dict, dict, list[int]]:
        others = [z for z in ref if z not in follow and not (z == Z_O and o_by_stoichiometry)]
        s_ref = sum(ref[z] for z in follow)
        more_mass = sum(ref[z] * (1.0 + ox(z)) for z in others) / s_ref
        more_root = sum(ref[z] * (np.sqrt(z) + np.sqrt(Z_O) * ox(z)) for z in others) / s_ref
        per_mean = {z: ref[z] / stats[z][1] for z in follow}  # mass fraction per net count of a bin
        return ({z: per_mean[z] * (1.0 + ox(z) + more_mass) for z in follow},
                {z: per_mean[z] * (np.sqrt(z) + np.sqrt(Z_O) * ox(z) + more_root) for z in follow}, others)

    # an element whose counting noise alone would hide the summed share of an average bin is not followed (the worst
    # first: the elements still followed then carry the share of the held ones, and their noise with it)
    follow = list(stats)
    while follow:
        f_mass, f_root, others = factors(follow)
        whole = sum(f_mass[z] * stats[z][1] for z in follow)  # the summed share of an average bin
        noise = {z: f_mass[z] * np.sqrt(stats[z][2]) / whole for z in follow}
        worst = max(follow, key=lambda z: noise[z])
        if BSE_SEEN_SIGMA * noise[worst] <= 1.0:
            break
        follow.remove(worst)
        held.append(f"{symbol(worst)} (the counting noise of its map would hide the others)")
        in_noise = True
    unit = "pixel" if bin_px == 1 else "bin"
    finer = bin_px < max(BSE_BINS)
    if not follow:
        raise NoImage("no element map stands above its counting noise"
                      + (": bin the pixels" if finer else ": too few counts in the map")
                      if in_noise else "no element map holds net counts")
    nets = {z: stats[z][0] for z in follow}
    scaled = [f"{symbol(z)} {measured[z].family}" for z in follow]
    total = sum(f_mass[z] * nets[z] for z in nets)
    root = sum(f_root[z] * nets[z] for z in nets)
    # second pass: the Poisson variance of `total`, itself a weighted sum of the counts of the pixel
    w_total = sum(f_mass[z] * w_el[zs.index(z)] for z in nets)
    var_total = _bin_sum(weighted_maps(m, (w_total ** 2)[None, :], (lambda f: progress(0.5 + 0.5 * f))
                                       if progress else None, cancelled)[0][0], bin_px)
    sigma = np.sqrt(var_total)
    # How far above its noise the summed share stands where the map holds the sample: the mean of total / sigma
    # weighted by the true share. E[total^2] = true^2 + sigma^2, so sum(total^2 / sigma - sigma) / sum(total) is that
    # mean; the bins that hold nothing (hole, mount) weigh nothing. Under BSE_SEEN_SIGMA most bins of the sample
    # would have no value: no image, and what to do.
    counted = sigma > 0
    share_sum = float(total[counted].sum())
    typical = (float((total[counted] ** 2 / sigma[counted] - sigma[counted]).sum()) / share_sum) if share_sum > 0 else 0.0
    seen = (total > 0) & (total >= BSE_SEEN_SIGMA * sigma)
    if typical < BSE_SEEN_SIGMA or not seen.any():
        raise NoImage(f"too few counts per {unit}: where the map holds the sample its elements stand at "
                      f"{max(typical, 0.0):.1f} sigma of their counting noise, {BSE_SEEN_SIGMA:g} needed for a value"
                      + (": bin the pixels" if finer else ""))
    root_z = np.full(total.shape, np.nan)  # square root of the PAP mean atomic number
    root_z[seen] = root[seen] / total[seen]
    z_all = set(nets) | set(others) | ({Z_O} if o_by_stoichiometry else set())
    with np.errstate(invalid="ignore"):
        # between the lightest and the heaviest element (1e-9: rounding, one element alone sits on both bounds)
        ok = seen & (root_z >= np.sqrt(min(z_all)) * (1 - 1e-9)) & (root_z <= np.sqrt(max(z_all)) * (1 + 1e-9))
    eta = np.full(total.shape, np.nan)
    eta[ok] = matrix.backscatter_coefficient(root_z[ok] ** 2)
    n_empty, n_faint = int((~ok).sum()), int((~seen).sum())
    if bin_px > 1:
        eta = np.repeat(np.repeat(eta, bin_px, axis=0), bin_px, axis=1)[:m.n_lines, :m.n_points]
    eta_whole = float(matrix.backscatter_coefficient(sum(x * np.sqrt(z) for z, x in ref.items()) ** 2))
    left_out = [symbol(e.z) for e in comp.elements
                if e.wt_frac is None and getattr(e, "detected", False) and not getattr(e, "coating", False)
                and not getattr(e, "entered", False) and not (e.z == Z_O and o_by_stoichiometry)]
    what = (f"backscatter coefficient per {'pixel' if bin_px == 1 else f'bin of {bin_px} × {bin_px} px (net counts summed)'}"
            f": mass fractions of the whole-map composition, each scaled by the net map of its line family over "
            f"the map mean ({', '.join(scaled)}); net counts of a pixel from the peak fit of the whole-map spectrum "
            f"applied to its spectrum (same line positions and widths, overlapping lines separated)"
            + (f"; kept in proportion: {', '.join(held)}" if held else "")
            + (f"; not in the image: {', '.join(left_out)} (detected in the whole-map spectrum, not quantified)"
               if left_out else "")
            + ("; O by stoichiometry at each pixel" if o_by_stoichiometry else "")
            + f"; normalised to 1; coefficient of the PAP mean atomic number ({matrix.ETA_SOURCE}); matrix effects "
              f"between phases neglected; composition contrast only (no topography, no detector response); whole "
              f"map: {eta_whole:.3f}"
            + (f"; {n_empty} {unit}(s) have no value ({n_faint}: the elements of the composition are below "
               f"{BSE_SEEN_SIGMA:g} sigma of their counting noise there; {n_empty - n_faint}: counting noise gives a "
               f"composition outside the elements of the map)" if n_empty else ""))
    log.info("calculated BSE %s: bins of %d px, %d element map(s), %d held, %d not quantified, %d without a value "
             "(%d not detected)", an.h5path, bin_px, len(scaled), len(held), len(left_out), n_empty, n_faint)
    return BseMap(eta, what, eta_whole, scaled, held, n_empty, n_faint, left_out)


# ------------------------------------------------------------------------------------------------ RGB suggestions
# Which maps make an informative red-green-blue image. Everything is measured on the maps as they are shown, with
# no model of their noise (the counts of a map cube are not exactly Poisson: see the calculated BSE above).
#   1. Structure. A map is cut into blocks of pixels, and every block into its two interleaved halves (the pixels
#      of even and of odd row + column). The two half maps hold the same sample and independent noise: their
#      covariance over the blocks is the variance S the sample gives, their correlation r = S / (S + N) the share
#      of it in a half, and 2 r / (1 + r) = S / (S + N / 2) the share in the whole map (`reliability`; the
#      Spearman-Brown formula, here the algebra of two halves). A map "has structure" from RGB_MIN_RELIABILITY on,
#      when sqrt(S) is also at least RGB_MIN_CONTRAST of the mean of the map.
#   2. Same picture. Two maps with structure show the same picture when the correlation of their block means,
#      divided by sqrt(reliability a x reliability b) (what the noise takes from a correlation), reaches RGB_SAME.
#      The clearest map of such a group stands for it.
#   3. Combinations. Three pictures at a time, ranked by the product of (1 - r) over the pairs with r > 0, times
#      the lowest reliability of the three: channels that are bright in the same places rank low (not the
#      determinant of the correlations: three phases that exclude each other, the best case for three colours,
#      have none). A picture is in at most RGB_REPEAT combinations, and each time it is shown its weight in the
#      next ones is halved (RGB_SHOWN): without these the map of the mount, bright where nothing else is, was in
#      every combination of a real map (count windows hold the continuum, which is brighter on the whole sample:
#      the maps of a sample all correlate a little). So 3 pictures give 1 combination, 4 give 2, 9 or more give
#      RGB_MAX. With two pictures only, one is red and blue (magenta) and the other green: the two-colour merge
#      that red-green colour-blind readers tell apart.
#   4. Channels. The picture covering the largest area is blue and the smallest green: green carries most of the
#      brightness of a screen and blue the least (luma weights 0.21 / 0.72 / 0.07, ITU-R BT.709), so small
#      features stand out and the widest one makes a calm ground.
# The thresholds are choices of this display, not physical values.
RGB_BLOCKS = 32  # blocks along the longer side: each averages its pixels, the grid still shows phases
RGB_MIN_BLOCKS = 64  # fewer blocks than this: no correlation worth the name
RGB_MIN_RELIABILITY = 0.5  # the sample gives at least as much of the block-to-block variance as the noise
RGB_MIN_CONTRAST = 0.05  # 1 SD between blocks over the mean. A sample that looks uniform reads near 0.01 on real
# maps with millions of counts (shadowing, drift: the spread of `core/homogeneity.py`); five times that
RGB_SAME = 0.9  # correlation from which two maps show the same picture (81 % of the variance in common)
RGB_MAX = 6  # combinations shown side by side
RGB_SHOWN = 0.5  # weight of a picture in the next combinations, each time it has been shown
RGB_REPEAT = 2  # combinations a picture can be in


@dataclass
class RgbPicture:
    """A map with structure, standing for the maps that show the same picture."""

    key: str
    title: str
    reliability: float  # share of the block-to-block variance of the map that is not noise
    contrast: float  # 1 SD between blocks, noise removed, over the mean of the map
    area: float  # share of the blocks brighter than half-way between the darkest and the brightest block
    same: list[str] = field(default_factory=list)  # titles of the other maps of its group


@dataclass
class RgbSuggestion:
    keys: tuple[str | None, str | None, str | None]  # layer keys of red, green, blue
    titles: tuple[str, ...]  # the pictures, in the order of the channels (two pictures: magenta, green)
    score: float
    why: str  # the facts behind it, in words


@dataclass
class RgbSuggestions:
    suggestions: list[RgbSuggestion]
    pictures: list[RgbPicture]  # clearest first
    flat: list[str] = field(default_factory=list)  # maps without structure above their noise
    pending: list[str] = field(default_factory=list)  # maps not computed yet: not looked at
    n_blocks: tuple[int, int] = (0, 0)  # rows and columns of blocks; (0, 0): the map is too small

    @property
    def n_maps(self) -> int:
        return sum(1 + len(p.same) for p in self.pictures) + len(self.flat)

    def summary(self) -> str:
        """One sentence: what is suggested, or why nothing is."""
        wait = f" ({len(self.pending)} map(s) still being computed)" if self.pending else ""
        if not self.n_maps:
            return "No combination to suggest: no element map to look at" + wait + "."
        if self.n_blocks == (0, 0):
            return "No combination to suggest: the map has too few pixels to tell structure from noise."
        if not self.pictures:
            return ("No combination to suggest: no map shows structure above its noise (compared over blocks of "
                    "pixels)" + wait + ".")
        n_struct = self.n_maps - len(self.flat)
        if len(self.pictures) == 1:
            p = self.pictures[0]
            same = f" ({p.title} and {', '.join(p.same)})" if p.same else f" ({p.title})"
            return (f"No combination to suggest: the {n_struct} map(s) with structure show one picture{same}"
                    + wait + ".")
        return (f"{len(self.suggestions)} combination(s) of {len(self.pictures)} different pictures: {n_struct} of "
                f"{self.n_maps} maps show structure above their noise" + wait + ".")

    def details(self) -> list[str]:
        """The pictures and the maps left out, one sentence each."""
        out = []
        for p in self.pictures:
            same = f"; same picture: {', '.join(p.same)}" if p.same else ""
            out.append(f"{p.title}: {100 * p.reliability:.0f} % of its block-to-block variance is not noise, "
                       f"contrast {100 * p.contrast:.0f} % of its mean{same}")
        if self.flat:
            out.append(f"No structure above their noise: {', '.join(self.flat)}")
        return out


def _half_means(values: np.ndarray, rows: np.ndarray, cols: np.ndarray):
    """Block means of the pixels of even row + column, of those of odd row + column, and of all the pixels."""
    v = np.asarray(values, dtype=np.float64)
    even = (np.add.outer(np.arange(v.shape[0]), np.arange(v.shape[1])) % 2) == 0

    def sums(a):
        return np.add.reduceat(np.add.reduceat(a, rows, axis=0), cols, axis=1)

    n_all, n_even = sums(np.ones_like(v)), sums(even.astype(np.float64))
    s_all, s_even = sums(v), sums(np.where(even, v, 0.0))
    return (s_even / n_even).ravel(), ((s_all - s_even) / (n_all - n_even)).ravel(), (s_all / n_all).ravel()


def map_structure(values: np.ndarray, rows: np.ndarray, cols: np.ndarray) -> tuple[float, float, np.ndarray]:
    """(reliability, contrast, block means) of one map: rule 1 of the RGB suggestions."""
    a, b, full = _half_means(values, rows, cols)
    da, db = a - a.mean(), b - b.mean()
    den = float(np.sqrt((da * da).sum() * (db * db).sum()))
    r = float((da * db).sum()) / den if den > 0 else 0.0
    if r <= 0:
        return 0.0, 0.0, full
    signal_sd = float(np.sqrt((da * db).mean()))
    mean = abs(float(np.mean(values)))
    return 2 * r / (1 + r), (signal_sd / mean if mean > 0 else np.inf), full


def rgb_suggestions(layers: list[Layer], pixel_um: tuple[float, float] = (1.0, 1.0),
                    max_n: int = RGB_MAX) -> RgbSuggestions:
    """Red-green-blue combinations of the given map layers worth looking at (rules at the top of this section).
    Layers without values yet are named in `pending`; a layer that is not a finite 2-D map is not looked at."""
    from itertools import combinations

    from .homogeneity import block_bounds, block_grid  # homogeneity imports this module
    pending = [ly.title for ly in layers if ly.values is None]
    maps = [ly for ly in layers if ly.values is not None and ly.values.ndim == 2 and np.isfinite(ly.values).all()]
    if not maps:
        return RgbSuggestions([], [], [], pending)
    n_lines, n_points = maps[0].values.shape
    n_by, n_bx = block_grid(n_lines, n_points, RGB_BLOCKS, pixel_um)
    n_by, n_bx = max(1, min(n_by, n_lines // 2)), max(1, min(n_bx, n_points // 2))  # both halves in every block
    if n_points < 2 or n_by * n_bx < RGB_MIN_BLOCKS:
        return RgbSuggestions([], [], [ly.title for ly in maps], pending)
    rows, cols = block_bounds(n_lines, n_by)[:-1], block_bounds(n_points, n_bx)[:-1]
    found: list[tuple[RgbPicture, np.ndarray]] = []
    flat = []
    for ly in maps:
        rel, contrast, full = map_structure(ly.values, rows, cols)
        if rel >= RGB_MIN_RELIABILITY and contrast >= RGB_MIN_CONTRAST:
            lo, hi = float(full.min()), float(full.max())
            found.append((RgbPicture(ly.key, ly.title, rel, contrast, float(np.mean(full > (lo + hi) / 2))), full))
        else:
            flat.append(ly.title)
    found.sort(key=lambda f: (-f[0].reliability, f[0].title))

    def corr(f, g) -> float:
        x, y = f[1] - f[1].mean(), g[1] - g[1].mean()
        den = float(np.sqrt((x * x).sum() * (y * y).sum()) * np.sqrt(f[0].reliability * g[0].reliability))
        return float(np.clip((x * y).sum() / den, -1.0, 1.0)) if den > 0 else 0.0

    leaders: list[tuple[RgbPicture, np.ndarray]] = []
    for f in found:
        lead = next((g for g in leaders if corr(f, g) >= RGB_SAME), None)
        if lead is None:
            leaders.append(f)
        else:
            lead[0].same.append(f[0].title)
    pics = [f[0] for f in leaders]
    out = RgbSuggestions([], pics, flat, pending, (n_by, n_bx))
    n = len(leaders)
    if n < 2:
        return out
    c = {(i, j): corr(leaders[i], leaders[j]) for i, j in combinations(range(n), 2)}

    def pairs_text(members) -> str:
        return ", ".join(f"{pics[i].title} / {pics[j].title} {c[(i, j)]:+.2f}" for i, j in combinations(members, 2))

    def stands_for(members) -> str:
        return "".join(f" {pics[i].title} shows the same picture as {', '.join(pics[i].same)}."
                       for i in members if pics[i].same)

    if n == 2:
        big, small = sorted((0, 1), key=lambda i: (-pics[i].area, i))
        out.suggestions.append(RgbSuggestion(
            (pics[big].key, pics[small].key, pics[big].key), (pics[big].title, pics[small].title),
            (1 - max(c[(0, 1)], 0.0)) * min(pics[0].reliability, pics[1].reliability),
            f"The two different pictures of this map: {pics[big].title} in magenta (red and blue), "
            f"{pics[small].title} in green; white where both are bright. Correlation between the maps: "
            f"{pairs_text((0, 1))}." + stands_for((0, 1))))
        return out

    def score(t) -> float:
        s = min(pics[i].reliability for i in t)
        for i, j in combinations(t, 2):
            s *= 1 - max(c[(i, j)], 0.0)
        return s

    left = sorted(combinations(range(n), 3), key=lambda t: (-score(t), t))
    chosen: list[tuple[int, int, int]] = []
    shown = [0] * n  # times each picture has been shown
    while len(chosen) < max_n:
        left = [t for t in left if all(shown[i] < RGB_REPEAT for i in t)]
        if not left:
            break
        t = max(left, key=lambda t: score(t) * RGB_SHOWN ** sum(shown[i] for i in t))  # the first of equals
        left.remove(t)
        chosen.append(t)
        for i in t:
            shown[i] += 1
    for t in chosen:
        green, red, blue = sorted(t, key=lambda i: (pics[i].area, i))  # smallest area green, largest blue
        out.suggestions.append(RgbSuggestion(
            (pics[red].key, pics[green].key, pics[blue].key), (pics[red].title, pics[green].title, pics[blue].title),
            score(t), f"Three maps with structure above their noise. Correlation between the maps (+1: bright in "
                      f"the same places, -1: in opposite places): {pairs_text(t)}." + stands_for(t)))
    log.info("RGB suggestions: %d map(s), %d with structure, %d picture(s), %d combination(s), %d x %d blocks",
             len(maps), len(found), n, len(out.suggestions), n_by, n_bx)
    return out
