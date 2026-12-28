"""Homogeneity test of a spectrum map (GUI-independent): is the share of the spectrum that falls in an element's line
window the same everywhere on the map, within counting statistics, or does it change from place to place (phase
separation, zoning, a corrosion layer)?

Method. The map is cut into blocks of pixels, every pixel in exactly one block, at three scales (`SCALES`). For one
element, a block gives two numbers: the counts in the element's line window (line ± 1 FWHM, the window of the map
tiles: `maptools.element_roi`) and the counts in all the other channels of the same pixel spectra. The table
blocks x [window, rest] is tested with Pearson's chi-square test of homogeneity of a contingency table:

    expected = row total x column total / grand total,   chi2 = sum (observed - expected)^2 / expected,
    degrees of freedom = blocks - 1,   p = P(chi-square >= chi2) (`scipy.stats.chi2.sf`).

Testing the fraction of the block's own counts, not the counts, removes what moves every channel together:
topography, shadowing, a beam-current drift, a thinner or thicker place.

Reported per element and scale: chi2, degrees of freedom, p, and the index sqrt(chi2 / dof) = the scatter of the
blocks over the scatter counting statistics alone would give (1 = uniform). Two more numbers say how much:

- the spread: relative standard deviation of the window fraction between blocks beyond counting statistics, by the
  method of moments (DerSimonian & Laird, Controlled Clinical Trials 7 (1986) 177: the chi-square above is Cochran's
  Q with weights n_i / (f (1 - f)), and E[Q] = dof + tau^2 (S1 - S2 / S1), S1 and S2 the sums of the weights and of
  their squares);
- the sensitivity: the spread this map would have shown as "varies" `POWER` of the time (the test is uniform only
  down to that number). For blocks of equal counts and a normal spread, Q / (1 + lambda) follows a chi-square
  law with lambda = tau^2 n / (f (1 - f)), which gives the spread whose detection probability is `POWER`.

The chi-square law holds when the expected counts are not small: a scale where a block expects fewer than
`MIN_EXPECTED` counts in a cell is reported as "too few counts", never as a number.

What the test cannot see, by construction: a variation smaller than a block (it averages out inside the block), and
a change of the whole spectrum together (the fraction removes it). What a result cannot tell apart: a line window
holds the continuum under the peak and any overlapping line too, so "varies" says that the share of the spectrum in
this window changes, not which of the three changes; and fractions sum to one, so one element that varies moves the
shares of the others.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np

from ..io.elements import symbol
from ..io.model import Analysis
from . import lines as xlines
from . import maptools

log = logging.getLogger("edspresso.core")

SCALES = (4, 8, 16)  # blocks along the longer side of the map at each scale (a choice, recorded in every result)
# Smallest expected count in a cell for the chi-square law to hold: the usual rule (Cochran, Biometrics 10 (1954)
# 417: expected counts of 5 or more).
MIN_EXPECTED = 5.0
P_UNIFORM = 0.01  # p at or above this: "uniform at this scale" (a choice, recorded in every result)
POWER = 0.9  # detection probability that defines the sensitivity (a choice, recorded in every result)

TESTED, TOO_FEW, ONE_BLOCK = "tested", "too few counts", "one block"

METHOD = (f"chi-square test of homogeneity of the table blocks x [counts in the line window, counts in all other "
          f"channels] (expected = row total x column total / total; degrees of freedom = blocks - 1; p from the "
          f"chi-square law); index = sqrt(chi2 / dof); uniform when p >= {P_UNIFORM:g}; a scale is not tested when "
          f"a block expects fewer than {MIN_EXPECTED:g} counts in a cell (Cochran 1954); spread beyond counting by "
          f"the method of moments (DerSimonian & Laird 1986); sensitivity = spread detected {100 * POWER:.0f} % of "
          f"the time; line window = line ± 1 FWHM, continuum and overlapping lines included")


@dataclass
class ScaleTest:
    """One element at one block size."""

    n_by: int  # rows of blocks
    n_bx: int  # columns of blocks
    edge_x_um: float  # mean block edge along x
    edge_y_um: float
    window_counts: int  # counts in the line window, whole map
    total_counts: int  # counts in all channels of the pixel spectra, whole map
    min_expected: float  # smallest expected count in a cell of the table
    status: str = TESTED  # TESTED | TOO_FEW | ONE_BLOCK
    chi2: float | None = None
    dof: int | None = None
    p_value: float | None = None
    index: float | None = None  # sqrt(chi2 / dof): scatter of the blocks over the counting scatter
    spread_rel: float | None = None  # relative SD of the fraction between blocks beyond counting (0: none seen)
    detectable_rel: float | None = None  # relative spread that would be flagged POWER of the time

    @property
    def n_blocks(self) -> int:
        return self.n_by * self.n_bx

    @property
    def uniform(self) -> bool | None:
        """True / False when tested, None when the scale could not be tested."""
        return None if self.status != TESTED else bool(self.p_value >= P_UNIFORM)

    @property
    def spread_measured(self) -> bool | None:
        """True when the line varies and its spread is at or above the detectable one: `spread_rel` is then an
        estimate of it. False when it varies by less: the estimate is selected by the test (a row is flagged when
        its chi-square came out high) and reads about 0.8 x the detectable spread whatever the true one, 0 included
        (simulated), so only "below the detectable spread" can be said. None when not tested or uniform."""
        if self.status != TESTED or self.uniform:
            return None
        return bool(self.spread_rel >= self.detectable_rel)

    def spread_words(self) -> str:
        """The spread as shown, in %: a number when measured, "< detectable" when the line varies by less than the
        map can put a number on, a dash when it does not vary or was not tested."""
        if self.spread_measured is None:
            return "—"
        return f"{100 * self.spread_rel:.2g}" if self.spread_measured else f"< {100 * self.detectable_rel:.2g}"

    def words(self) -> str:
        if self.status == ONE_BLOCK:
            return "one block: nothing to compare"
        if self.status == TOO_FEW:
            return (f"too few counts ({self.min_expected:.1f} expected in the emptiest block, {MIN_EXPECTED:g} "
                    f"needed)")
        if self.uniform:
            return "uniform at this scale (scatter = counting statistics)"
        return f"varies: {self.index:.2f} × the counting scatter" if self.index < 2 else \
            f"varies: {self.index:.1f} × the counting scatter"

    def record(self) -> dict:
        out = {"blocks": [self.n_by, self.n_bx], "block_edge_um": [self.edge_x_um, self.edge_y_um],
               "window_counts": self.window_counts, "total_counts": self.total_counts,
               "min_expected_counts": self.min_expected, "status": self.status, "result": self.words()}
        if self.status == TESTED:
            out.update({"chi2": self.chi2, "dof": self.dof, "p_value": self.p_value, "index": self.index,
                        "spread_rel": self.spread_rel, "detectable_rel": self.detectable_rel,
                        "spread_measured": self.spread_measured})
        return out


@dataclass
class ElementTest:
    z: int
    line: str  # e.g. "Si Kα"
    channels: tuple[int, int]  # inclusive cube channels of the window
    window_kev: tuple[float, float]
    scales: list[ScaleTest] = field(default_factory=list)
    note: str = ""  # e.g. a window shared with another marked element

    def record(self) -> dict:
        return {"element": symbol(self.z), "line": self.line, "channels": list(self.channels),
                "window_kev": list(self.window_kev), "note": self.note, "scales": [s.record() for s in self.scales]}


@dataclass
class Homogeneity:
    """Homogeneity of one map for a set of elements."""

    label: str  # the map
    source: str
    n_lines: int
    n_points: int
    pixel_um: tuple[float, float]
    total_counts: int  # all channels of all pixel spectra
    elements: list[ElementTest] = field(default_factory=list)
    skipped: list[str] = field(default_factory=list)  # elements without a window in the cube, and why
    length_unit: str = "µm"  # "px" when the map has no pixel size: `pixel_um` and the block edges are then in pixels

    @property
    def n_tests(self) -> int:
        return sum(1 for e in self.elements for s in e.scales if s.status == TESTED)

    def summary(self) -> str:
        """One sentence per outcome: which lines vary at one scale or more, which are uniform at every scale that
        could be tested, which could not be tested at all."""
        varies = [e.line for e in self.elements if any(s.uniform is False for s in e.scales)]
        untested = [e.line for e in self.elements if all(s.status != TESTED for s in e.scales)]
        uniform = [e.line for e in self.elements if e.line not in varies and e.line not in untested]
        parts = []
        if varies:
            parts.append(f"Varies at one scale or more: {', '.join(varies)}")
        if uniform:
            parts.append(f"Uniform at every scale tested: {', '.join(uniform)}")
        if untested:
            parts.append(f"Too few counts to test: {', '.join(untested)}")
        if self.skipped:
            parts.append(f"Not in the pixel spectra: {'; '.join(self.skipped)}")
        return ". ".join(parts) + "." if parts else "No marked element has a line in the pixel spectra."

    def record(self) -> dict:
        return {"map": self.label, "source": self.source, "pixels": [self.n_lines, self.n_points],
                "pixel_um": list(self.pixel_um), "length_unit": self.length_unit,
                "total_counts": self.total_counts, "method": METHOD,
                "scales_blocks_along_longer_side": list(SCALES), "p_uniform": P_UNIFORM,
                "min_expected_counts": MIN_EXPECTED, "power": POWER, "line_energies": xlines.SOURCE,
                "elements": [e.record() for e in self.elements], "not_tested": list(self.skipped)}


# ------------------------------------------------------------------------------------------------ blocks
def block_bounds(n_px: int, n_blocks: int) -> np.ndarray:
    """Pixel indices where the blocks begin and end (n_blocks + 1 values from 0 to n_px): blocks of equal size to
    within one pixel, every pixel in one block."""
    if not 1 <= n_blocks <= n_px:
        raise ValueError(f"{n_blocks} blocks in {n_px} pixels")
    return np.floor(np.arange(n_blocks + 1) * n_px / n_blocks + 0.5).astype(int)


def block_grid(n_lines: int, n_points: int, along_longer: int, pixel_um: tuple[float, float] = (1.0, 1.0)
               ) -> tuple[int, int]:
    """(rows of blocks, columns of blocks) for about `along_longer` blocks along the longer side of the map, the
    blocks as square (in micrometres) as whole pixels allow."""
    width_um, height_um = n_points * pixel_um[0], n_lines * pixel_um[1]
    edge_um = max(width_um, height_um) / along_longer
    n_by = int(np.floor(height_um / edge_um + 0.5))
    n_bx = int(np.floor(width_um / edge_um + 0.5))
    return max(1, min(n_lines, n_by)), max(1, min(n_points, n_bx))


def block_sums(values: np.ndarray, n_by: int, n_bx: int) -> np.ndarray:
    """Sums of a (n_lines, n_points) map over n_by x n_bx blocks (`block_bounds` along each axis)."""
    rows = block_bounds(values.shape[0], n_by)[:-1]
    cols = block_bounds(values.shape[1], n_bx)[:-1]
    return np.add.reduceat(np.add.reduceat(values, rows, axis=0), cols, axis=1)


# ------------------------------------------------------------------------------------------------ the test
def chi2_homogeneity(window: np.ndarray, total: np.ndarray) -> tuple[float, int, float, float]:
    """Pearson chi-square test of homogeneity of the table blocks x [window, total - window].

    Returns (chi2, dof, p, smallest expected count of a cell). chi2 and p are NaN when a row or a column of the table
    is empty (an expected count of zero): there is nothing to test."""
    w = np.asarray(window, dtype=np.float64).ravel()
    n = np.asarray(total, dtype=np.float64).ravel()
    if w.shape != n.shape or np.any(w < 0) or np.any(w > n):
        raise ValueError("window counts must lie between 0 and the total counts of each block")
    observed = np.column_stack([w, n - w])
    grand = observed.sum()
    dof = w.size - 1
    if not grand > 0:
        return float("nan"), dof, float("nan"), 0.0
    expected = np.outer(observed.sum(axis=1), observed.sum(axis=0)) / grand
    low = float(expected.min())
    if not low > 0 or dof < 1:
        return float("nan"), dof, float("nan"), low
    from scipy import stats  # here, not at the top: loaded by the first homogeneity test, not by opening a map
    chi2 = float(np.sum((observed - expected) ** 2 / expected))
    return chi2, dof, float(stats.chi2.sf(chi2, dof)), low


def _moment_scale(window: np.ndarray, total: np.ndarray) -> float:
    """tau^2 = (Q - dof) / (S1 - S2 / S1) for the chi-square Q of `chi2_homogeneity`: returns the factor that turns
    (Q - dof) into the squared RELATIVE spread of the fraction, (1 - f) / (f (N - sum n_i^2 / N))."""
    n = np.asarray(total, dtype=np.float64).ravel()
    big_n = n.sum()
    f = float(np.asarray(window, dtype=np.float64).sum() / big_n)
    return (1.0 - f) / (f * (big_n - float(np.sum(n * n)) / big_n))


def scale_test(window_blocks: np.ndarray, total_blocks: np.ndarray, edge_x_um: float, edge_y_um: float) -> ScaleTest:
    """The test of one element at one block size, from the block sums of its window map and of the total map."""
    n_by, n_bx = window_blocks.shape
    chi2, dof, p, low = chi2_homogeneity(window_blocks, total_blocks)
    out = ScaleTest(n_by, n_bx, float(edge_x_um), float(edge_y_um), int(window_blocks.sum()), int(total_blocks.sum()),
                    low)
    if dof < 1:
        out.status = ONE_BLOCK
        return out
    if low < MIN_EXPECTED:
        out.status = TOO_FEW
        return out
    k = _moment_scale(window_blocks, total_blocks)
    out.chi2, out.dof, out.p_value = chi2, dof, p
    out.index = float(np.sqrt(chi2 / dof))
    out.spread_rel = float(np.sqrt(max(0.0, chi2 - dof) * k))
    # Q / (1 + lambda) follows the chi-square law: flagged POWER of the time when (1 + lambda) x its (1 - POWER)
    # quantile reaches the limit of the test
    from scipy import stats
    lam = stats.chi2.isf(P_UNIFORM, dof) / stats.chi2.ppf(1.0 - POWER, dof) - 1.0
    out.detectable_rel = float(np.sqrt(lam * dof * k))
    return out


def element_windows(an: Analysis, wanted: list[tuple[int, str | None]], avoid_z
                    ) -> tuple[list[ElementTest], list[str]]:
    """The line window of each wanted element in the pixel spectra, and the elements left out with the reason.
    wanted: (Z, family or None): the alpha line of that family (the one of a stored map), else the default line."""
    m = an.map_data
    beam = float(an.spectrum.hv_kv)
    found: list[ElementTest] = []
    skipped: list[str] = []
    for z, fam in wanted:
        line = (xlines.main_line(z, beam, family=fam) if fam else None) or xlines.main_line(z, beam)
        if line is None:
            skipped.append(f"{symbol(z)}: no line excited at {beam:g} kV")
            continue
        roi = maptools.element_roi(an, line, avoid_z)
        ch = maptools.channels_of(m.energy_kev, roi.lo_kev, roi.hi_kev, m.n_channels)
        if ch is None:
            skipped.append(f"{line.name} ({line.energy_kev:.3f} keV) lies above the per-pixel spectra (they stop at "
                           f"{m.energy_kev[-1]:.2f} keV)")
            continue
        found.append(ElementTest(z, line.name, ch, (float(m.energy_kev[ch[0]]), float(m.energy_kev[ch[1]]))))
    for e in found:  # two marked elements whose windows share channels: one cannot be told from the other here
        shared = [o.line for o in found if o is not e and o.channels[0] <= e.channels[1]
                  and e.channels[0] <= o.channels[1]]
        if shared:
            e.note = f"its window shares channels with {', '.join(shared)}"
    return found, skipped


def map_homogeneity(an: Analysis, wanted: list[tuple[int, str | None]], avoid_z,
                    pixel_um: tuple[float, float] | None = None, progress: maptools.Progress = None,
                    cancelled: maptools.Cancel = None, length_unit: str = "µm") -> Homogeneity:
    """Homogeneity test of a map for the wanted elements (`element_windows`), at the scales of `SCALES`: one pass
    over the cube for every window and the total, then block sums. length_unit: "px" when the caller has no pixel
    size and gives pixel_um = (1, 1): the block edges are then pixels, and the result says so."""
    m = an.map_data
    if an.spectrum is None:
        raise ValueError("this map stores no sum spectrum: no beam energy, no line windows")
    if pixel_um is None:
        pixel_um = (float(m.pixel_um_x), float(m.pixel_um_y))
    elements, skipped = element_windows(an, wanted, avoid_z)
    windows = sorted({e.channels for e in elements} | {(0, m.n_channels - 1)})
    maps = dict(zip(windows, maptools.window_maps(m, windows, progress, cancelled)))
    total = maps[(0, m.n_channels - 1)]
    grids = []
    for k in SCALES:  # a small map can give the same grid twice: tested once
        g = block_grid(m.n_lines, m.n_points, k, pixel_um)
        if g not in grids:
            grids.append(g)
    out = Homogeneity(an.label, m.source, m.n_lines, m.n_points, (float(pixel_um[0]), float(pixel_um[1])),
                      int(total.sum()), elements, skipped, length_unit)
    for n_by, n_bx in grids:
        total_blocks = block_sums(total, n_by, n_bx)
        edge_x_um, edge_y_um = m.n_points * pixel_um[0] / n_bx, m.n_lines * pixel_um[1] / n_by
        for e in elements:
            e.scales.append(scale_test(block_sums(maps[e.channels], n_by, n_bx), total_blocks, edge_x_um, edge_y_um))
    log.info("homogeneity %s: %d x %d px, %d counts, %d element window(s) x %d scale(s) (%s blocks), %d tested, "
             "%d element(s) left out", an.h5path, m.n_lines, m.n_points, out.total_counts, len(elements), len(grids),
             ", ".join(f"{a} x {b}" for a, b in grids), out.n_tests, len(skipped))
    return out
