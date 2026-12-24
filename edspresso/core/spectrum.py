"""Spectrum processing: normalization, ROI integration with background, ratios.

Every function returns its result together with a processing record (dict) that goes into
exported metadata. Inputs are never modified; counts are never clipped, smoothed or rebinned.
Uncertainties are Poisson (sigma^2 = counts) on the raw channel counts.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import numpy as np

from ..io.model import Spectrum
from . import lines as xlines
from .checks import Flag

NORMALIZATIONS = {
    "none": "Counts",
    "live_time": "Counts s$^{-1}$",
    "live_time_per_kev": "Counts s$^{-1}$ keV$^{-1}$",
    "total": "Fraction of total counts",
    "max": "Counts / highest channel",
    "window": "Counts / counts in window",
}
# "max" looks for the highest channel from this energy up: below it lies the detector's noise peak, not a line (the
# lower limit of the peak fit, fitnet.EMIN_KEV)
NORM_MAX_FROM_KEV = 0.1


def channel_mask(spec: Spectrum, lo_kev: float, hi_kev: float) -> np.ndarray:
    """Channels whose energy lies in [lo, hi] (inclusive)."""
    if hi_kev < lo_kev:
        raise ValueError(f"window {lo_kev}-{hi_kev} keV: upper bound below lower bound")
    return (spec.energy_kev >= lo_kev - 1e-9) & (spec.energy_kev <= hi_kev + 1e-9)


def normalize(spec: Spectrum, mode: str = "none", window_kev: tuple[float, float] | None = None):
    """Return (y float64, y-axis label, processing record). The spectrum itself is untouched."""
    counts = spec.counts.astype(np.float64)
    if mode == "none":
        y, rec = counts, {}
    elif mode == "live_time":
        y, rec = counts / spec.live_time_s, {"divisor_live_time_s": spec.live_time_s}
    elif mode == "live_time_per_kev":
        kev = spec.ev_per_channel / 1000
        y, rec = counts / spec.live_time_s / kev, {"divisor_live_time_s": spec.live_time_s, "divisor_channel_width_kev": kev}
    elif mode == "total":
        tot = counts.sum()
        if tot <= 0:
            raise ValueError(f"{spec.label}: total counts {tot}, cannot normalize")
        y, rec = counts / tot, {"divisor_total_counts": float(tot)}
    elif mode == "max":
        m = spec.energy_kev >= NORM_MAX_FROM_KEV
        top = float(counts[m].max()) if m.any() else 0.0
        if top <= 0:
            raise ValueError(f"{spec.label}: no counts above {NORM_MAX_FROM_KEV:g} keV, cannot normalize")
        i = int(np.nonzero(m)[0][0] + np.argmax(counts[m]))
        y, rec = counts / top, {"divisor_highest_channel_counts": top, "highest_channel": i,
                                "highest_channel_kev": float(spec.energy_kev[i]),
                                "searched_from_kev": NORM_MAX_FROM_KEV}
    elif mode == "window":
        if window_kev is None:
            raise ValueError("window normalization needs window_kev=(lo, hi)")
        m = channel_mask(spec, *window_kev)
        s = counts[m].sum()
        if s <= 0:
            raise ValueError(f"{spec.label}: no counts in normalization window {window_kev} keV")
        y, rec = counts / s, {"window_kev": list(window_kev), "divisor_window_counts": float(s),
                              "window_channels": [int(np.argmax(m)), int(len(m) - 1 - np.argmax(m[::-1]))]}
    else:
        raise ValueError(f"unknown normalization {mode!r}; choose from {list(NORMALIZATIONS)}")
    return y, NORMALIZATIONS[mode], {"step": "normalize", "mode": mode, **rec}


@dataclass
class ROI:
    name: str
    lo_kev: float
    hi_kev: float
    bg_left_kev: tuple[float, float] | None = None
    bg_right_kev: tuple[float, float] | None = None
    line: str = ""  # e.g. "Se Lα", for the record
    note: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class ROIResult:
    roi: ROI
    spectrum: str
    source: str
    live_time_s: float
    channels: tuple[int, int]
    n_channels: int
    gross: float
    background: float
    background_sigma: float
    net: float
    net_sigma: float
    background_model: str
    flags: list[Flag] = field(default_factory=list)

    @property
    def net_cps(self) -> float:
        return self.net / self.live_time_s

    @property
    def net_cps_sigma(self) -> float:
        return self.net_sigma / self.live_time_s

    def to_row(self) -> dict:
        return {
            "spectrum": self.spectrum, "roi": self.roi.name, "line": self.roi.line,
            "lo_kev": self.roi.lo_kev, "hi_kev": self.roi.hi_kev,
            "bg_left_kev": "" if self.roi.bg_left_kev is None else f"{self.roi.bg_left_kev[0]:.3f}-{self.roi.bg_left_kev[1]:.3f}",
            "bg_right_kev": "" if self.roi.bg_right_kev is None else f"{self.roi.bg_right_kev[0]:.3f}-{self.roi.bg_right_kev[1]:.3f}",
            "background_model": self.background_model, "first_channel": self.channels[0], "last_channel": self.channels[1],
            "n_channels": self.n_channels, "gross_counts": self.gross, "background_counts": self.background,
            "background_sigma": self.background_sigma, "net_counts": self.net, "net_sigma": self.net_sigma,
            "live_time_s": self.live_time_s, "net_cps": self.net_cps, "net_cps_sigma": self.net_cps_sigma,
            "flags": "; ".join(f"{f.level}: {f.message}" for f in self.flags), "source": self.source,
        }


def _window(spec, win, what):
    m = channel_mask(spec, *win)
    n = int(m.sum())
    if n == 0:
        raise ValueError(f"{what} window {win} keV contains no channel")
    s = float(spec.counts[m].sum())
    e = float(spec.energy_kev[m].mean())
    return s, n, e


def integrate_roi(spec: Spectrum, roi: ROI, check_z=None, own_z: int | None = None) -> ROIResult:
    """Gross counts in [lo, hi], background from side windows, net = gross - background.

    Background models: two windows -> straight line through the per-channel means of the windows
    (at their mean energies), evaluated at every ROI channel and summed; one window -> constant at its
    per-channel mean; no window -> zero. sigma(net)^2 = gross + var(background), Poisson throughout.
    """
    flags: list[Flag] = interference_flags(spec, roi, check_z, own_z) if check_z else []
    if roi.note:
        flags.append(Flag("warning", spec.label, f"{roi.name}: {roi.note}"))
    e0, e1 = spec.energy_kev[0], spec.energy_kev[-1]
    for nm, w in (("ROI", (roi.lo_kev, roi.hi_kev)), ("left background", roi.bg_left_kev), ("right background", roi.bg_right_kev)):
        if w is not None and (w[0] < e0 or w[1] > e1):
            flags.append(Flag("error", spec.label, f"{roi.name}: {nm} window {w[0]:.3f}-{w[1]:.3f} keV outside acquired range"))
    m = channel_mask(spec, roi.lo_kev, roi.hi_kev)
    if not m.any():
        raise ValueError(f"{roi.name}: ROI {roi.lo_kev}-{roi.hi_kev} keV contains no channel")
    idx = np.nonzero(m)[0]
    gross = float(spec.counts[m].sum())
    e_roi = spec.energy_kev[m]
    n = int(m.sum())
    wins = [w for w in (roi.bg_left_kev, roi.bg_right_kev) if w is not None]
    for w in wins:
        if w[1] >= roi.lo_kev and w[0] <= roi.hi_kev:
            flags.append(Flag("warning", spec.label, f"{roi.name}: background window {w} overlaps the ROI"))
    if len(wins) == 2:
        sl, nl, el = _window(spec, roi.bg_left_kev, "left background")
        sr, nr, er = _window(spec, roi.bg_right_kev, "right background")
        if er == el:
            raise ValueError(f"{roi.name}: background windows have the same mean energy")
        ml, mr = sl / nl, sr / nr
        t = (e_roi - el) / (er - el)
        bg = float(np.sum(ml * (1 - t) + mr * t))
        var_bg = float((np.sum(1 - t)) ** 2 * sl / nl**2 + (np.sum(t)) ** 2 * sr / nr**2)
        model = "linear (two windows)"
    elif len(wins) == 1:
        s1, n1, _ = _window(spec, wins[0], "background")
        bg, var_bg, model = n * s1 / n1, n**2 * s1 / n1**2, "constant (one window)"
    else:
        bg, var_bg, model = 0.0, 0.0, "none"
    net = gross - bg
    if net < 0:
        flags.append(Flag("error", spec.label, f"{roi.name}: negative net counts {net:.1f} ± {np.sqrt(gross + var_bg):.1f}"))
    return ROIResult(roi=roi, spectrum=spec.label, source=spec.source, live_time_s=spec.live_time_s,
                     channels=(int(idx[0]), int(idx[-1])), n_channels=n, gross=gross, background=bg,
                     background_sigma=float(np.sqrt(var_bg)), net=net, net_sigma=float(np.sqrt(gross + var_bg)),
                     background_model=model, flags=flags)



def roi_background_channels(spec: Spectrum, roi: ROI) -> tuple[np.ndarray, np.ndarray]:
    """(channel indices of the ROI, background counts under each of them): the per-channel values of the background
    model integrate_roi sums (straight line through the two side-window means, a constant from one window, or zero).
    For drawing what was integrated; sum(background) equals ROIResult.background."""
    m = channel_mask(spec, roi.lo_kev, roi.hi_kev)
    idx = np.nonzero(m)[0]
    e_roi = spec.energy_kev[m]
    wins = [w for w in (roi.bg_left_kev, roi.bg_right_kev) if w is not None]
    if len(wins) == 2:
        sl, nl, el = _window(spec, roi.bg_left_kev, "left background")
        sr, nr, er = _window(spec, roi.bg_right_kev, "right background")
        t = (e_roi - el) / (er - el)
        bg = sl / nl * (1 - t) + sr / nr * t
    elif len(wins) == 1:
        s1, n1, _ = _window(spec, wins[0], "background")
        bg = np.full(len(idx), s1 / n1)
    else:
        bg = np.zeros(len(idx))
    return idx, np.asarray(bg, dtype=np.float64)


@dataclass
class PeakArea:
    """The integration window of one element's main line in one spectrum, as the Net intensities table uses it."""
    z: int
    line: str  # e.g. "Na Kα"
    channels: np.ndarray  # indices of the ROI channels
    counts: np.ndarray  # raw counts in those channels
    background: np.ndarray  # background counts under each channel
    result: ROIResult


def peak_areas(spec: Spectrum, zs) -> list[PeakArea]:
    """The main-line integration window of every element in zs (default_roi with the others avoided, integrate_roi):
    the same windows and numbers as the Net intensities table. Elements with no excited line or no usable window are
    left out (the table says why)."""
    zs = list(zs)
    out = []
    for z in zs:
        ln = xlines.main_line(z, spec.hv_kv)
        if ln is None:
            continue
        try:
            roi = default_roi(spec, ln, avoid_z=zs)
            res = integrate_roi(spec, roi, check_z=zs, own_z=z)
            idx, bg = roi_background_channels(spec, roi)
        except ValueError:
            continue
        out.append(PeakArea(z, ln.name, idx, np.asarray(spec.counts[idx], dtype=np.float64), bg, res))
    return out

def ratio(a: ROIResult, b: ROIResult, per_live_time: bool = False) -> tuple[float, float, list[Flag]]:
    """a/b of net counts (or net cps) with uncorrelated error propagation.

    Returns (ratio, sigma, flags). Inputs with error flags or a non-positive net make the ratio
    flagged as an error (the number is still returned, never silently dropped).
    For two ROIs of the same spectrum the live times cancel, so per_live_time changes nothing there.
    """
    flags = []
    na, sa, nb, sb = a.net, a.net_sigma, b.net, b.net_sigma
    if per_live_time:
        na, sa, nb, sb = a.net_cps, a.net_cps_sigma, b.net_cps, b.net_cps_sigma
    where = f"{a.spectrum}: {a.roi.name}/{b.roi.name}"
    if any(f.level == "error" for f in a.flags + b.flags):
        flags.append(Flag("error", where, "ratio uses an ROI with error flags"))
    if na <= 0 or nb <= 0:
        flags.append(Flag("error", where, f"non-positive net counts (numerator {na:.4g}, denominator {nb:.4g})"))
    if nb == 0:
        return float("nan"), float("nan"), flags
    r = na / nb
    sig = abs(r) * np.sqrt((sa / na) ** 2 + (sb / nb) ** 2) if na != 0 else abs(sa / nb)
    return float(r), float(sig), flags


# Energy dependence of the detector resolution (Fiori & Newbury 1978, Scanning Electron Microsc.
# 1978/I, 401; as used in Goldstein et al., Scanning Electron Microscopy and X-Ray Microanalysis):
#   FWHM(E)^2 = FWHM_ref^2 + 2.5 eV * (E - E_ref)/eV, energies in eV, reference line Mn Kα.
# Checked on the reference file (FORMAT.md 5): three measured Kα FWHM within 3 % of this model with
# FWHM_ref = SPC.DetectorResoultion; O Kα is 11 % broader than the model.
RESOLUTION_SLOPE_EV = 2.5
RESOLUTION_SOURCE = "Fiori & Newbury (1978), FWHM^2 = FWHM_MnKa^2 + 2.5 (E - E_MnKa), eV; E_MnKa from " + xlines.SOURCE


def fwhm_ev(spec: Spectrum, energy_kev: float) -> float:
    """Expected peak FWHM (eV) at an energy, from the file's detector resolution (taken at Mn Kα)."""
    e_ref = xlines.line_by_label(25, "Kα").energy_kev
    v = spec.resolution_ev ** 2 + RESOLUTION_SLOPE_EV * (energy_kev - e_ref) * 1000
    if v <= 0:
        raise ValueError(f"resolution model undefined at {energy_kev} keV")
    return float(np.sqrt(v))


def _avoid_lines(spec: Spectrum, z_list, max_rank: int) -> list[tuple[float, float]]:
    """(energy keV, half-width keV = 1 FWHM) of the excitable lines to keep out of background windows."""
    out = set()
    for z in z_list or []:
        for ln in xlines.excited_lines(int(z), spec.hv_kv):
            if ln.rank <= max_rank and ln.energy_kev > 0.05:
                out.add((ln.energy_kev, fwhm_ev(spec, max(ln.energy_kev, 0.1)) / 1000))
    return sorted(out)


def _find_window(spec, start_kev, direction, width_kev, avoid, max_search_kev):
    """Slide a window away from the ROI, one channel at a time, until no avoided line lies within its
    half-width of the window. Returns (lo, hi) or None."""
    step = spec.ev_per_channel / 1000
    emin, emax = spec.energy_kev[1], spec.energy_kev[-1]
    moved = 0.0
    while moved <= max_search_kev:
        if direction < 0:
            hi = start_kev - moved
            lo = hi - width_kev
        else:
            lo = start_kev + moved
            hi = lo + width_kev
        if lo < emin or hi > emax:
            return None
        if not any(lo - tol <= e <= hi + tol for e, tol in avoid):
            return (round(lo, 4), round(hi, 4))
        moved += step
    return None


def default_roi(spec: Spectrum, line: xlines.Line, width_kev: float | None = None, avoid_z=None,
                avoid_max_rank: int = 2, max_search_kev: float = 1.0) -> ROI:
    """ROI centred on a line, with background windows placed automatically.

    Defaults (all recorded, all editable): ROI = line ± 1 FWHM(E) (resolution model above);
    background windows 1 FWHM wide, starting 0.5 FWHM from the ROI and sliding outwards until no
    α/β line (rank <= avoid_max_rank) of `avoid_z` lies within 1 FWHM of them. A side with no clear
    window within max_search_kev is left out (one-window or no background) and noted.
    """
    f = fwhm_ev(spec, line.energy_kev) / 1000
    w = width_kev if width_kev is not None else 2 * f
    c = line.energy_kev
    lo, hi = round(c - w / 2, 4), round(c + w / 2, 4)
    avoid = _avoid_lines(spec, avoid_z, avoid_max_rank)  # includes the element's own lines (e.g. Lβ1 next to Lα)
    bw = max(f, 3 * spec.ev_per_channel / 1000)
    left = _find_window(spec, lo - 0.5 * f, -1, bw, avoid, max_search_kev)
    right = _find_window(spec, hi + 0.5 * f, +1, bw, avoid, max_search_kev)
    missing = [side for side, win in (("left", left), ("right", right)) if win is None]
    note = f"no line-free {' or '.join(missing)} background window within {max_search_kev} keV" if missing else ""
    return ROI(name=line.name, lo_kev=lo, hi_kev=hi, bg_left_kev=left, bg_right_kev=right, line=line.name, note=note)


def interference_flags(spec: Spectrum, roi: ROI, z_list, own_z: int | None = None) -> list[Flag]:
    """α/β lines of other elements inside the ROI (within FWHM/2), and of any listed element within
    1 FWHM of a background window."""
    out = []
    for z in z_list or []:
        for ln in xlines.excited_lines(int(z), spec.hv_kv):
            if ln.rank > 2 or ln.energy_kev <= 0.05:
                continue
            tol = fwhm_ev(spec, max(ln.energy_kev, 0.1)) / 1000
            if int(z) != own_z and roi.lo_kev - tol / 2 <= ln.energy_kev <= roi.hi_kev + tol / 2:
                out.append(Flag("warning", spec.label, f"{roi.name}: {ln.name} ({ln.energy_kev:.3f} keV) overlaps the ROI"))
            for w in (roi.bg_left_kev, roi.bg_right_kev):
                if w is not None and w[0] - tol <= ln.energy_kev <= w[1] + tol:
                    out.append(Flag("warning", spec.label, f"{roi.name}: {ln.name} ({ln.energy_kev:.3f} keV) "
                                                            f"near background window {w[0]:.3f}-{w[1]:.3f}"))
    return out
