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
    """Fill `values` of window, band and net layers in ONE pass over the cube."""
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
# An element's share is scaled by its own net map, n / mean(n), only when that map stands above its counting noise
# at the size of a bin; otherwise the element is kept in proportion to the others. Two ways to stand above it:
# - the mean net counts of a bin reach BSE_MIN_MEAN x the counting noise of a bin. Below, the scatter of n / mean
#   is more than 3 times the share it scales: an element found in the sum spectrum at a few sigma (B K of a glass)
#   can then leave a large part of the pixels without a possible composition and the rest as noise (40 % on the
#   simulated map of tests/test_calculated_bse.py);
# - or the map varies from bin to bin by at least its counting noise (observed variance >= BSE_STRUCTURE x the
#   counting variance): an element of a rare phase has a low mean over the map and a map worth following.
# Choices of the method, placed on a survey of the developer's real maps: the maps that carry their element and the
# maps of noise lie on either side of BSE_MIN_MEAN, with few between (numbers in the ignored docs/dumps).
BSE_MIN_MEAN = 1.0 / 3.0
BSE_STRUCTURE = 2.0


@dataclass
class BseMap:
    """Backscatter coefficient computed over a map (composition contrast of a backscattered-electron image).
    NaN where there is no value (no net counts in the pixel)."""

    eta: np.ndarray  # (n_lines, n_points)
    what: str  # how it was computed, in words: the record
    eta_whole: float  # of the composition of the whole map
    scaled: list[str]  # lines whose net map carries their element
    held: list[str]  # elements without a map of their own: kept in proportion to the others
    n_empty: int  # pixels (or bins) without a value: no net counts, or counting noise gives no possible composition


def _bin_sum(values: np.ndarray, edge_px: int) -> np.ndarray:
    """Sums over edge x edge bins (the last row and column of bins are smaller when the map is not a multiple)."""
    v = np.asarray(values, dtype=np.float64)
    if edge_px == 1:
        return v
    by_row = np.add.reduceat(v, np.arange(0, v.shape[0], edge_px), axis=0)
    return np.add.reduceat(by_row, np.arange(0, v.shape[1], edge_px), axis=1)


def bse_map(an: Analysis, comp, avoid_z, bin_px: int = 1, progress: Progress = None,
            cancelled: Cancel = None) -> BseMap:
    """Backscatter coefficient at every pixel of a map, from its spectra.

    comp: the composition of the whole-map spectrum (`core.composition.Composition` with its `depth.matrix`: mass
    fractions of the measured and entered elements, O by stoichiometry when O is not quantified).
    Per pixel (or bin of pixels), each measured element's mass fraction is the whole-map one times its net map
    (window minus side-window background, `net_layer`) over that map's mean: intensity taken as proportional to
    concentration, the whole map being the standard (matrix effects between the phases of the map are neglected).
    Elements without a map (entered as not measured, line above the pixel spectra) keep their proportion to the
    measured ones, and so does an element whose map is within its counting noise at this bin size (`BSE_MIN_MEAN`,
    `BSE_STRUCTURE`: dividing such a map by its mean gives noise many times the share); `held` names them.
    O by stoichiometry is recomputed per pixel. The fractions are normalised to 1 and the coefficient
    is that of their PAP mean atomic number (`matrix.backscatter_coefficient`).
    Net counts of a pixel scatter around zero for an element that is not there: the negative shares are kept (clipping
    them would bias the mean), but a pixel whose mean atomic number then leaves the range of the elements of the
    matrix is an impossible composition and has no value (NaN, counted in `n_empty`).
    It holds the composition contrast only: no topography, no channelling, no detector response."""
    from . import depth as xdepth
    from . import matrix
    from .quant import Z_O
    if bin_px not in BSE_BINS:
        raise ValueError(f"bins of {bin_px} px")
    m = an.map_data
    ref = dict(getattr(getattr(comp, "depth", None), "matrix", None) or {})
    if not ref:
        raise ValueError("no composition of the whole map to scale the element maps on")
    beam_kev = float(an.spectrum.hv_kv)
    found = {e.z: e for e in comp.elements if e.wt_frac and e.z in ref}
    layers: dict[int, Layer] = {}
    held: list[str] = []
    for z, e in found.items():
        line = xlines.main_line(z, beam_kev, family=e.family) if (e.family and not e.entered) else None
        if line is None:
            held.append(f"{symbol(z)} (entered, not measured)" if e.entered else f"{symbol(z)} (no line)")
            continue
        try:
            layers[z] = net_layer(an, line, avoid_z)
        except ValueError:
            held.append(f"{symbol(z)} (line above the pixel spectra)")
    if not layers:
        raise ValueError("no element of the composition has a line in the pixel spectra")
    wins = sorted({w for ly in layers.values() for w in ly.windows})
    sums = dict(zip(wins, window_maps(m, wins, progress, cancelled)))  # one pass over the cube
    c: dict[int, np.ndarray] = {}
    scaled: list[str] = []
    in_noise = False
    for z, ly in layers.items():
        of_layer = [sums[w] for w in ly.windows]
        ly.values = net_from_windows(m.energy_kev, ly.windows, of_layer)
        n = _bin_sum(ly.values, bin_px)
        mean = float(n.mean())
        if not mean > 0:
            held.append(f"{symbol(z)} (no net counts in its window)")
            continue
        counting_var = float(_bin_sum(net_variance_from_windows(m.energy_kev, ly.windows, of_layer), bin_px).mean())
        if mean < BSE_MIN_MEAN * np.sqrt(counting_var) and float(n.var()) < BSE_STRUCTURE * counting_var:
            held.append(f"{symbol(z)} (its map is within its counting noise)")
            in_noise = True
            continue
        c[z] = ref[z] * n / mean
        scaled.append(ly.title.removesuffix(" net"))
    if not c:
        raise ValueError("no element map stands above its counting noise" + (": bin the pixels" if bin_px < 4 else "")
                         if in_noise else "no element map holds net counts")
    share = sum(c.values()) / sum(ref[z] for z in c)  # the measured elements, relative to the whole map
    o_by_stoichiometry = Z_O in ref and Z_O not in found
    for z in ref:
        if z not in c and not (z == Z_O and o_by_stoichiometry):
            c[z] = ref[z] * share
    if o_by_stoichiometry:
        c[Z_O] = sum(c[z] * xdepth.oxygen_per_mass(z) for z in list(c))
    total = sum(c.values())
    root = sum(c[z] * np.sqrt(z) for z in c)
    ok = total > 0
    root_z = np.full(total.shape, np.nan)  # square root of the PAP mean atomic number
    root_z[ok] = root[ok] / total[ok]
    with np.errstate(invalid="ignore"):
        # between the lightest and the heaviest element (1e-9: rounding, one element alone sits on both bounds)
        ok &= (root_z >= np.sqrt(min(c)) * (1 - 1e-9)) & (root_z <= np.sqrt(max(c)) * (1 + 1e-9))
    eta = np.full(total.shape, np.nan)
    eta[ok] = matrix.backscatter_coefficient(root_z[ok] ** 2)
    n_empty = int((~ok).sum())
    if bin_px > 1:
        eta = np.repeat(np.repeat(eta, bin_px, axis=0), bin_px, axis=1)[:m.n_lines, :m.n_points]
    eta_whole = float(matrix.backscatter_coefficient(sum(w * np.sqrt(z) for z, w in ref.items()) ** 2))
    what = (f"backscatter coefficient per {'pixel' if bin_px == 1 else f'bin of {bin_px} × {bin_px} px (net counts summed)'}"
            f": mass fractions of the whole-map composition, each scaled by its net map over the map mean "
            f"({', '.join(scaled)})"
            + (f"; kept in proportion: {', '.join(held)}" if held else "")
            + ("; O by stoichiometry at each pixel" if o_by_stoichiometry else "")
            + f"; normalised to 1; coefficient of the PAP mean atomic number ({matrix.ETA_SOURCE}); matrix effects "
              f"between phases neglected; composition contrast only (no topography, no detector response); whole "
              f"map: {eta_whole:.3f}"
            + (f"; {n_empty} {'pixel' if bin_px == 1 else 'bin'}(s) have no value (no net counts, or counting noise "
               f"gives a composition outside the elements of the map)" if n_empty else ""))
    log.info("calculated BSE %s: bins of %d px, %d element map(s), %d held, %d without a value", an.h5path, bin_px,
             len(scaled), len(held), n_empty)
    return BseMap(eta, what, eta_whole, scaled, held, n_empty)
