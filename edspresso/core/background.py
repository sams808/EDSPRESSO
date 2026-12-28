"""Display continuum (background) under the peaks of a spectrum: SNIP, a physical continuum, or a physical continuum
through anchor points (EDAX's stored background points, or points chosen by the user).

The continuum drawn under the fitted peak areas is display only: the net counts of the Net intensities table come
from the top-hat filtered fit (`core.fitnet`), which removes any background that is linear over the filter width, so
no net count depends on the choice made here.

Physical continuum (bremsstrahlung), for 0 < E < E0 (zero above):

    B(E) = a (E0 - E) / E [1 + c (E0 - E) / E0] * A(E) * D(E)

- Generation: Kramers' law, H. A. Kramers, Phil. Mag. 46 (1923) 836-871, with the second term of Lifshin's
  modification (E. Lifshin, Proc. 9th Annual Conference of the Microbeam Analysis Society, 1974), written here as
  b = c a / E0; a >= 0 and c >= -0.95 keep the generated intensity positive.
- Absorption in the sample: A(E) = 1 / (1 + k chi(E)), chi = (mu/rho)_matrix(E) / sin(take-off angle), the
  first-order form of Philibert's absorption factor (J. Philibert, X-ray Optics and X-ray Microanalysis, Academic
  Press, 1963, 379-392); k (g/cm2, a mean depth of generation) is fitted. Its absorption edges (O K, Na K, Si K, ...)
  are the steps the measured continuum shows at those energies.
- Detector window: D(E) = W(E) exp(-(mu/rho)_C(E) m_C - (mu/rho)_Al(E) m_Al). W is the window recorded in the SPC
  header (`window_transmission`): a Si3N4 film of ApThickness and an Al layer of AlThickness, read as um (docs/FORMAT.md:
  hypothesis; 0.04 / 0.03 are the 40 nm Si3N4 + 30 nm Al of the Amptek C2 window as defined in NIST EPQ
  XRayWindowFactory, Si3N4 3.44 g/cm3), on a Si support grid 0.15 mm thick and 78 % open (EPQ, same window). On the
  standards of one Octane Elect this W lowered the Poisson deviance of the joint fit by 21 % against no window; the
  header's AuThickness and SiDeadThickness made it worse and are not used. Without those header fields W = 1. The
  extra carbon and aluminium mass thicknesses m (g/cm2, from 0) are fitted: contamination or ice on the window, or the
  whole window when the header gives none.
- E0 is fitted between 0.3 and 1.02 times the beam energy: an insulating sample that charges lowers the
  Duane-Hunt limit below the beam energy, and the fitted E0 says by how much (`charging_note`, printed beyond
  `CHARGING_REL`, the measured scatter of the fitted limit on spectra that do not charge). A constant floor
  (counts per channel, >= 0, up to the beam energy) takes the counts seen between E0 and the beam energy (stray
  continuum from electrons that land at full energy elsewhere; pile-up). Above the beam energy it is 0.
- The curve may not rise above the measured spectrum anywhere (a background is part of the total): channels where it
  exceeds the counts by more than 3 sigma, peaks included, add a penalty to the fit. Below about 0.5 keV most
  channels of a light-element spectrum belong to a peak, and this is what holds the window absorption there.
- Where the lines leave no peak-free channel within +-3 FWHM(E) (below about 2 keV in a glass with many marked
  elements), the SNIP estimate (`core.fitnet.snip_background`) enters the fit as a loose pseudo-observation
  (20 % uncertainty): the spectrum alone does not fix the continuum there, and SNIP's level between the peaks is the
  best estimate it gives. The window becomes determined once a spectrum with a clean low-energy continuum (a
  standard) calibrates it. Below 0.1 keV (detector noise) the curve is 0.
- Mass attenuation coefficients: xraylib CS_Total (`core.lines.SOURCE`). Matrix: EDAX's weight fractions stored with
  the spectrum (SPC ZAtoms / WeightFraction; for a map region, those of the map), else equal mass fractions of the
  elements given (an approximation, recorded).
- Fitted by maximum Poisson likelihood (scipy least_squares on the deviance residuals; unbiased at a few counts per
  channel, where chi-square weights are not) to the channels free of peaks: every line of the elements given and of
  EDAX's peak identification within +-1.2 FWHM(E) is left out; channels more than 3 sigma above the fitted curve are
  then left out and the fit repeated (at most 5 times), so escape and sum peaks and any peak nobody listed do not
  pull the curve up.

Peaks + continuum fitted together (mode "joint"): the Gaussians of every fitted family (positions and widths of the
top-hat fit's refinement, `core.fitnet.fit`) and this continuum (a, c, k, floor; the Duane-Hunt limit, the window and
the extra layers of the automatic fit are kept) are fitted at once to the raw spectrum from 0.1 keV to the beam energy, by maximum Poisson
likelihood (`fit_joint`). Its net counts replace the top-hat ones where this mode is chosen; the families next to an
element's main family are held >= 0 as in the top-hat fit. Incomplete charge collection tails are not modelled.

Anchor points: the level at an energy is the mean count over the channels within +-0.5 FWHM(E) of it (stated in the
record). A curve "through" n points keeps the automatic fit and refits the first min(n, 5) of (a, c, k, m_C, m_Al) so
the curve passes through the levels (least squares weighted by the Poisson sigma of each level), under the same
"never above the spectrum" penalty; E0 and the floor are kept. A point placed on a peak cannot be met without the
curve rising above the spectrum: the record gives the largest deviation from a point, in sigma.
EDAX's points: SPC.BackgroundChannels[:NumberOfBackgroundPoints], channel numbers of the spectrum; that EDAX drew its
continuum through them is a hypothesis (docs/FORMAT.md), and EDAX's own continuum model is not known.
"""

from __future__ import annotations

import hashlib
import math
import threading
from collections import OrderedDict
from dataclasses import dataclass, field

import numpy as np
import xraylib as xrl

from ..io.elements import symbol
from ..io.model import Spectrum
from . import lines as xlines

MODES = {
    "snip": "SNIP (automatic)",
    "physical": "Physical continuum (automatic)",
    "edax": "Physical, through EDAX's points",
    "manual": "Physical, through my points",
    "joint": "Peaks + physical continuum, fitted together",
}
DEFAULT_MODE = "snip"

PHYSICAL_SOURCE = ("physical continuum: Kramers (1923) with Lifshin's (1974) second term, x first-order Philibert "
                   "(1963) absorption in the sample, x detector window (from the file's header, else none) and fitted "
                   "extra C + Al layers; xraylib CS_Total; fitted to peak-free channels")

EXCLUDE_FWHM = 1.2  # half-width (in FWHM(E)) left out around every listed line: a fitting choice, not a constant
LEVEL_FWHM = 0.5  # half-width (in FWHM(E)) of the channels averaged for the level at a point: a display choice
CLIP_SIGMA = 3.0  # channels this many sigma above the curve are left out of the next pass
CLIP_PASSES = 5
PSEUDO_GAP_FWHM = 3.0  # no peak-free channel within this many FWHM(E): SNIP enters as a pseudo-observation
PSEUDO_REL = 0.20  # relative uncertainty given to those SNIP pseudo-observations (a fitting choice)
# Support grid of the Amptek C2 Si3N4 window as defined in NIST EPQ (XRayWindowFactory.createSi3N4Window): Si, 0.15 mm,
# 78 % open; Si3N4 density 3.44 g/cm3 (EPQ XRayWindow.SILICON_NITRIDE)
GRID_SI_CM = 0.015
GRID_OPEN = 0.78
SI3N4_G_CM3 = 3.44
JOINT_SOURCE = ("peaks + physical continuum fitted together to the raw spectrum (Poisson likelihood); Gaussian "
                "positions and widths from the top-hat refinement; Duane-Hunt limit and extra window layers from the "
                "automatic continuum; no incomplete-charge tails; 1 sigma = counting noise, from the curvature of the "
                "likelihood at the fit, continuum parameters included (misfit not included)")
FIT_EMIN_KEV = 0.1  # below it the detector noise peak at 0 keV dominates (same choice as core.fitnet.EMIN_KEV)
E0_BOUNDS = (0.3, 1.02)  # fitted Duane-Hunt limit, as fractions of the beam energy (search limits)
# A Duane-Hunt limit this far (relative) below the beam energy is reported as probable charging. The threshold sits
# beyond the scatter of the fitted limit on spectra that do not charge: on 226 spectra of coated mineral standards at
# 20 kV whose counts run up to the beam energy, the fitted limit was 0.882 to 1.0 x beam (median 0.967; 3 under 0.90,
# none under 0.88). The model has no detector-thickness term (efficiency falling above ~10 keV), which the fit can
# make up for with a lower limit and a higher floor. TODO: need reference for the unit of the SPC header's
# SiLiveThickness before adding that term.
CHARGING_REL = 0.15
# parameter vector q = (a, c, k, m_C, m_Al, E0, floor): bounds wide enough for SEM targets and windows (search limits)
_LO = (0.0, -0.95, 0.0, 0.0, 0.0)
_HI = (np.inf, 10.0, 1e-2, 1e-3, 1e-3)
_SHAPE = ("a", "c", "k_g_cm2", "m_C_g_cm2", "m_Al_g_cm2")
_NAMES = (*_SHAPE, "E0_kev", "floor_counts")


def charging_note(e0_kev: float, beam_kev: float) -> str:
    """A sentence when the fitted Duane-Hunt limit is well below the beam energy, else ''."""
    if beam_kev > 0 and e0_kev < (1.0 - CHARGING_REL) * beam_kev:
        return (f"Duane-Hunt limit {e0_kev:.2f} keV, below the {beam_kev:g} kV beam: the sample probably charges "
                f"(electrons land {beam_kev - e0_kev:.1f} keV slower), which changes the peak ratios too")
    return ""


@dataclass
class Continuum:
    counts: np.ndarray  # counts per channel, same length as the spectrum
    mode: str  # the mode actually drawn (a mode that could not be applied falls back, with a problem)
    params: dict = field(default_factory=dict)
    anchors: list = field(default_factory=list)  # [(source "edax"|"user", energy keV, level counts, sigma)]
    problems: list = field(default_factory=list)
    matrix: str = ""
    fit_channels: int = 0

    def record(self) -> dict:
        r = {"mode": self.mode, "label": MODES.get(self.mode, self.mode)}
        if self.mode == "snip":
            from .fitnet import SNIP_SOURCE
            r["method"] = SNIP_SOURCE
        else:
            r.update(method=PHYSICAL_SOURCE if self.mode != "joint" else f"{JOINT_SOURCE}; {PHYSICAL_SOURCE}", attenuation=xlines.SOURCE, params=dict(self.params), matrix=self.matrix,
                     fit_channels=self.fit_channels,
                     anchors=[{"source": s, "energy_kev": e, "level_counts": lv, "sigma": sg}
                              for s, e, lv, sg in self.anchors],
                     level_window=f"mean over +-{LEVEL_FWHM} FWHM(E)")
        if self.problems:
            r["problems"] = list(self.problems)
        return r


# ---------------------------------------------------------------------------------------------- inputs
def edax_points_kev(spec: Spectrum) -> tuple[float, ...]:
    """Energies of EDAX's stored background points (SPC.BackgroundChannels[:NumberOfBackgroundPoints])."""
    h = spec.header or {}
    try:
        n = int(h.get("NumberOfBackgroundPoints", 0))
        ch = np.asarray(h.get("BackgroundChannels", []), dtype=np.int64)[:max(n, 0)]
    except (TypeError, ValueError):
        return ()
    e = np.asarray(spec.energy_kev, dtype=np.float64)
    return tuple(float(e[c]) for c in ch if 0 < c < e.size)


def _fwhm_kev(spec: Spectrum, e_kev) -> np.ndarray:
    from .spectrum import RESOLUTION_SLOPE_EV
    e_ref = xlines.line_by_label(25, "Kα").energy_kev
    f2 = spec.resolution_ev ** 2 + RESOLUTION_SLOPE_EV * (np.maximum(np.asarray(e_kev, dtype=np.float64), 0.1)
                                                          - e_ref) * 1000
    return np.sqrt(np.maximum(f2, 1.0)) / 1000.0


def levels_at(spec: Spectrum, points_kev) -> list[tuple[float, float, float]]:
    """(energy keV, mean counts per channel within +-LEVEL_FWHM FWHM(E), its Poisson sigma) of each point inside
    the spectrum."""
    e = np.asarray(spec.energy_kev, dtype=np.float64)
    y = np.asarray(spec.counts, dtype=np.float64)
    out = []
    for p in points_kev:
        p = float(p)
        if not (e[0] < p < e[-1]):
            continue
        w = LEVEL_FWHM * float(_fwhm_kev(spec, p))
        m = (e >= p - w) & (e <= p + w)
        if not m.any():
            m = np.abs(e - p) == np.min(np.abs(e - p))
        n = int(m.sum())
        lv = float(y[m].mean())
        out.append((p, lv, math.sqrt(max(lv, 1.0) / n)))
    return out


def _matrix(spec: Spectrum, zs) -> tuple[dict[int, float], str]:
    h = spec.header or {}
    try:
        nz = int(h.get("NumberofZElements", 0))
        za = [int(z) for z in np.asarray(h.get("ZAtoms", []))[:nz]]
        wf = [float(w) for w in np.asarray(h.get("WeightFraction", []))[:nz]]
    except (TypeError, ValueError):
        za, wf = [], []
    pairs = {z: w for z, w in zip(za, wf) if z > 0 and w > 0 and xlines.has_lines(z)}
    if pairs:
        tot = sum(pairs.values())
        comp = {z: w / tot for z, w in pairs.items()}
        return comp, "EDAX weight fractions stored with the spectrum: " + ", ".join(
            f"{symbol(z)} {w:.3f}" for z, w in sorted(comp.items()))
    zz = sorted({int(z) for z in zs if xlines.has_lines(int(z))})
    if not zz:
        return {}, "no matrix (no element given): sample absorption left out"
    return {z: 1.0 / len(zz) for z in zz}, ("equal mass fractions of " + ", ".join(symbol(z) for z in zz)
                                            + " (approximation: no EDAX composition stored with the spectrum)")


_WINDOW_CACHE: dict = {}


def window_transmission(spec: Spectrum) -> tuple[np.ndarray, str]:
    """Transmission of the detector window recorded in the SPC header (Si3N4 film ApThickness + Al AlThickness, as um,
    on the EPQ C2 support grid) at every channel, and a sentence saying what was used. Ones when not recorded."""
    h = spec.header or {}
    try:
        t_sin_um, t_al_um = float(h.get("ApThickness", 0) or 0), float(h.get("AlThickness", 0) or 0)
    except (TypeError, ValueError):
        t_sin_um = t_al_um = 0.0
    e = np.asarray(spec.energy_kev, dtype=np.float64)
    if not (t_sin_um > 0 or t_al_um > 0):
        return np.ones_like(e), "detector window not recorded: none assumed (extra C and Al layers fitted)"
    key = (t_sin_um, t_al_um, e.size, float(e[0]), float(e[-1]))
    if key not in _WINDOW_CACHE:
        rho_al = xrl.ElementDensity(13)
        rho_si = xrl.ElementDensity(14)
        out = np.zeros_like(e)
        for i, ev in enumerate(e):
            if ev < FIT_EMIN_KEV:
                continue
            tau = (xrl.CS_Total_CP("Si3N4", float(ev)) * SI3N4_G_CM3 * t_sin_um * 1e-4
                   + xrl.CS_Total(13, float(ev)) * rho_al * t_al_um * 1e-4)
            grid = GRID_OPEN + (1.0 - GRID_OPEN) * math.exp(-xrl.CS_Total(14, float(ev)) * rho_si * GRID_SI_CM)
            out[i] = math.exp(-tau) * grid
        _WINDOW_CACHE[key] = out
    text = (f"detector window from the file: Si3N4 {1000 * t_sin_um:g} nm + Al {1000 * t_al_um:g} nm (header "
            f"ApThickness/AlThickness read as um), Si grid {10 * GRID_SI_CM:g} mm {100 * GRID_OPEN:g} % open (NIST EPQ, "
            f"Amptek C2)")
    return _WINDOW_CACHE[key], text


def _mu(z: int, e_kev: np.ndarray) -> np.ndarray:
    out = np.zeros_like(e_kev)
    for i, ev in enumerate(e_kev):
        if ev > 0.01:
            try:
                out[i] = xrl.CS_Total(int(z), float(ev))
            except ValueError:
                out[i] = 0.0
    return out


def _peak_free(spec: Spectrum, zs, beam_kev: float) -> np.ndarray:
    e = np.asarray(spec.energy_kev, dtype=np.float64)
    keep = (e >= FIT_EMIN_KEV) & (e <= E0_BOUNDS[1] * beam_kev)
    allz = sorted({int(z) for z in list(zs) + list(spec.z_identified or []) if xlines.has_lines(int(z))})
    centres = [ln.energy_kev for z in allz for ln in xlines.excited_lines(z, beam_kev, 0.0, beam_kev)]
    for c in centres:
        w = EXCLUDE_FWHM * float(_fwhm_kev(spec, c))
        keep &= ~((e >= c - w) & (e <= c + w))
    return keep


# ---------------------------------------------------------------------------------------------- model
class _Model:
    def __init__(self, spec: Spectrum, comp: dict[int, float]):
        self.e = np.asarray(spec.energy_kev, dtype=np.float64)
        beam = float(spec.hv_kv) if spec.hv_kv and spec.hv_kv > 0 else float(self.e[-1])
        self.below_beam = (self.e >= FIT_EMIN_KEV) & (self.e <= beam)
        pos = self.e > 0.01
        self.pos = pos
        ep = np.where(pos, self.e, 1.0)
        sin_t = math.sin(math.radians(spec.takeoff_deg if spec.takeoff_deg and spec.takeoff_deg > 0 else 35.0))
        self.takeoff_recorded = bool(spec.takeoff_deg and spec.takeoff_deg > 0)
        mu_m = np.zeros_like(ep)
        for z, w in comp.items():
            mu_m += w * _mu(z, ep)
        self.chi = mu_m / sin_t
        self.mu_c = _mu(6, ep)
        self.mu_al = _mu(13, ep)
        self.window, self.window_text = window_transmission(spec)

    def __call__(self, q) -> np.ndarray:
        a, c, k, m_c, m_al, e0, floor = q
        e = self.e
        with np.errstate(divide="ignore", invalid="ignore"):
            gen = np.where(self.pos & (e < e0), a * (e0 - e) / np.where(self.pos, e, 1.0)
                           * (1.0 + c * (e0 - e) / e0), 0.0)
        return (gen / (1.0 + k * self.chi) * self.window * np.exp(-self.mu_c * m_c - self.mu_al * m_al)
                + floor * self.below_beam)


def _gaps(spec: Spectrum, use: np.ndarray, span: np.ndarray, e0_kev: float) -> np.ndarray:
    """Channels of the fitted span (below E0) with no peak-free channel within +-PSEUDO_GAP_FWHM FWHM(E)."""
    e = np.asarray(spec.energy_kev, dtype=np.float64)
    free_e = e[use]
    out = np.zeros_like(use)
    if free_e.size == 0:
        return span & (e < e0_kev)
    idx = np.nonzero(span & ~use & (e < e0_kev))[0]
    w = PSEUDO_GAP_FWHM * _fwhm_kev(spec, e[idx])
    pos = np.searchsorted(free_e, e[idx])
    left = np.abs(e[idx] - free_e[np.clip(pos - 1, 0, free_e.size - 1)])
    right = np.abs(free_e[np.clip(pos, 0, free_e.size - 1)] - e[idx])
    out[idx[np.minimum(left, right) > w]] = True
    return out


def _duane_hunt_start(e: np.ndarray, y: np.ndarray, beam: float) -> tuple[float, float]:
    """Starting values (E0 keV, floor counts per channel) from the data: the floor is the median count of the last
    keV under the beam energy, E0 the highest 0.2 keV bin standing 5 sigma above it."""
    above = (e > beam - 1.0) & (e <= beam)
    floor0 = float(np.median(y[above])) if above.any() else 0.0
    edges = np.arange(FIT_EMIN_KEV, min(beam * E0_BOUNDS[1], float(e[-1])) + 0.2, 0.2)
    e0 = beam
    for lo_, hi_ in zip(edges[:-1][::-1], edges[1:][::-1]):
        m = (e >= lo_) & (e < hi_)
        if not m.any():
            continue
        mean = float(y[m].mean())
        if mean > floor0 + 5.0 * math.sqrt(max(floor0, 1.0) / m.sum()):
            e0 = hi_
            break
    return float(min(max(e0, E0_BOUNDS[0] * beam), E0_BOUNDS[1] * beam)), floor0


def _deviance(y: np.ndarray, m: np.ndarray) -> np.ndarray:
    """Signed Poisson deviance residuals: their squares sum to the likelihood-ratio statistic."""
    m = np.maximum(m, 1e-9)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(y > 0, y * np.log(y / m), 0.0)
    return np.sign(y - m) * np.sqrt(np.maximum(2.0 * (m - y + t), 0.0))


def _fit_auto(spec: Spectrum, zs) -> tuple[Continuum, _Model]:
    from scipy.optimize import least_squares
    beam = float(spec.hv_kv) if spec.hv_kv and spec.hv_kv > 0 else float(spec.energy_kev[-1])
    comp, mtext = _matrix(spec, zs)
    model = _Model(spec, comp)
    y = np.asarray(spec.counts, dtype=np.float64)
    e = model.e
    use = _peak_free(spec, zs, beam)
    problems = []
    if not model.takeoff_recorded:
        problems.append("take-off angle not recorded: 35° assumed for the shape of the sample absorption")
    mid = use & (e > 2.5) & (e < 0.7 * beam)
    if mid.sum() < 5:
        mid = use & (e > 0.5) & (e < 0.9 * beam)
    if use.sum() < 20 or mid.sum() < 1:
        return Continuum(np.zeros_like(y), "physical", problems=problems + [
            f"only {int(use.sum())} peak-free channels: no physical continuum fitted"], matrix=mtext,
            fit_channels=int(use.sum())), model
    e0_0, floor0 = _duane_hunt_start(e, y, beam)
    mid = mid & (e < e0_0)
    if mid.sum() < 1:
        mid = use & (e < e0_0)
    a0 = float(np.median((y[mid] - floor0) * e[mid] / np.maximum(e0_0 - e[mid], 1e-3))) if mid.any() else 1.0
    known_window = bool(np.any(model.window < 1.0))
    q0 = np.array([max(a0, 1e-6), 0.0, 1e-4, 0.0 if known_window else 2e-5, 0.0 if known_window else 1e-5, e0_0,
                   floor0])
    lo = np.array([*_LO, E0_BOUNDS[0] * beam, 0.0])
    hi = np.array([*_HI, E0_BOUNDS[1] * beam, np.inf])
    scale = np.array([max(a0, 1e-6), 1.0, 1e-4, 2e-5, 1e-5, 0.1 * beam, max(floor0, 1.0)])
    span = (e >= FIT_EMIN_KEV) & (e <= E0_BOUNDS[1] * beam)
    y_span = y[span]
    s_span = np.sqrt(np.maximum(y_span, 1.0))
    gap = _gaps(spec, use, span, e0_0)
    snip = None
    if gap.any():
        from .fitnet import snip_background
        snip = snip_background(spec)
        sn_gap = snip[gap]
        sg_gap = PSEUDO_REL * np.maximum(sn_gap, 1.0)
    sel = use.copy()
    res = None
    for _ in range(CLIP_PASSES):
        def resid(q, sel=sel):
            m = model(q)
            over = np.maximum(m[span] - y_span - CLIP_SIGMA * s_span, 0.0) / s_span  # never above the spectrum
            parts = [_deviance(y[sel], m[sel]), over]
            if snip is not None:
                parts.append((m[gap] - sn_gap) / sg_gap)
            return np.concatenate(parts)
        res = least_squares(resid, np.clip(q0, lo, hi), bounds=(lo, hi), x_scale=scale, method="trf", max_nfev=400)
        q0 = res.x
        m = model(q0)
        high = use & (y > m + CLIP_SIGMA * np.sqrt(np.maximum(m, 1.0)))
        new = use & ~high
        if np.array_equal(new, sel) or new.sum() < 20:
            break
        sel = new
    if res is None or not res.success:
        problems.append("the continuum fit did not converge: the curve is the last estimate")
    names = _NAMES
    params = {n: float(v) for n, v in zip(names, q0)}
    for i, n in enumerate(names):
        # a lower limit of 0 (no absorption, no window, no floor) is a result, not a limit hit
        tol = 1e-4 * ((hi[i] - lo[i]) if np.isfinite(hi[i]) else max(abs(q0[i]), 1.0))
        if (np.isfinite(hi[i]) and q0[i] >= hi[i] - tol) or (i in (1, 5) and q0[i] <= lo[i] + tol):
            problems.append(f"{n} at its search limit ({q0[i]:.4g})")
    note = charging_note(params["E0_kev"], beam)
    if note:
        problems.append(note)
    m = model(q0)
    m[e < FIT_EMIN_KEV] = 0.0
    r = _deviance(y[sel], m[sel])
    params["deviance_reduced"] = float(np.sum(r ** 2) / max(int(sel.sum()) - len(q0), 1))
    params["beam_kv"] = beam
    params["snip_pseudo_channels"] = int(gap.sum())
    if gap.any():
        params["snip_pseudo_range_kev"] = [float(e[gap].min()), float(e[gap].max())]
    params["window"] = model.window_text
    return Continuum(m, "physical", params=params, problems=problems, matrix=mtext,
                     fit_channels=int(sel.sum())), model


def fit_joint(spec: Spectrum, zs, families: list[tuple[int, str]], comp: dict[int, float] | None = None):
    """Peaks of `families` + the physical continuum fitted together (module docstring). comp: mass fractions of the
    sample for its absorption (default: as the automatic continuum). Returns (FitResult, Continuum); cached."""
    k = ("joint", _key(spec, zs, "joint", ()), tuple((int(z), str(f)) for z, f in families),
         tuple(sorted(comp.items())) if comp else None)
    with _LOCK:
        if k in _CACHE:
            _CACHE.move_to_end(k)
            return _CACHE[k]
    out = _fit_joint(spec, zs, families, comp)
    with _LOCK:
        _CACHE[k] = out
        while len(_CACHE) > _CACHE_SIZE:
            _CACHE.popitem(last=False)
    return out


def _fit_joint(spec, zs, families, comp):
    from scipy.optimize import least_squares
    from . import fitnet
    r0 = fitnet.fit(spec, families)
    ref = r0.refined
    beam = float(spec.hv_kv) if spec.hv_kv and spec.hv_kv > 0 else float(spec.energy_kev[-1])
    auto, model = _fit_auto(spec, zs)
    mtext = auto.matrix
    if comp:
        model = _Model(spec, comp)
        mtext = "given composition: " + ", ".join(f"{symbol(z)} {w:.3f}" for z, w in sorted(comp.items()))
    e, y = model.e, np.asarray(spec.counts, dtype=np.float64)
    # a light-element K line with no peak (fitnet: FitResult.no_peak) stays out of this fit too
    used = [f for f in r0.families if f.lines and np.isfinite(f.net) and (f.z, f.family) not in r0.no_peak]
    problems = list(r0.problems)
    if not used or "E0_kev" not in auto.params:
        problems.append("joint fit not possible (no fitted family or no automatic continuum): top-hat nets kept")
        return r0, Continuum(auto.counts, "joint", params=dict(auto.params), problems=problems + list(auto.problems),
                             matrix=mtext, fit_channels=auto.fit_channels)
    sh = (ref.get("offset_ev", 0.0) / 1000, ref.get("gain_rel", 0.0))
    cols = np.stack([fitnet.reference(spec, f.lines, sh, ref.get("fwhm2_add_ev2", 0.0),
                                      fitnet.anchors_of(ref), ref.get("low_fwhm2_add_ev2")) for f in used], axis=1)
    sel = (e >= FIT_EMIN_KEV) & (e <= beam)
    main = {(f.z, fitnet.default_family(f.z, beam)) for f in used}
    nonneg = np.array([(f.z, f.family) not in main and (f.z, fitnet.default_family(f.z, beam)) in main
                       for f in used])
    p = auto.params
    # kept from the automatic fit: the extra window layers and the Duane-Hunt limit. The limit is set by where the
    # spectrum ends, which the peak-free channels already give; refitted with the peaks it follows the misfit under
    # the strong low-energy lines instead (measured on standards: limits down to 0.43 x beam on spectra whose counts
    # run up to the beam energy).
    fixed = (p["m_C_g_cm2"], p["m_Al_g_cm2"], p["E0_kev"])
    nj = len(used)

    def cont(q):
        a, c, kk, floor = q
        return model((a, c, kk, fixed[0], fixed[1], fixed[2], floor))

    n0 = np.array([max(f.net, 0.0) if nn else f.net for f, nn in zip(used, nonneg)])
    q0 = np.array([p["a"], p["c"], p["k_g_cm2"], p["floor_counts"]])
    lo = np.concatenate([np.where(nonneg, 0.0, -np.inf), [0.0, -0.95, 0.0, 0.0]])
    hi = np.concatenate([np.full(nj, np.inf), [np.inf, 10.0, 1e-2, np.inf]])
    x0 = np.clip(np.concatenate([n0, q0]), lo, hi)
    scale = np.concatenate([np.maximum(np.abs(n0), 100.0), [max(q0[0], 1e-6), 1.0, 1e-4, max(q0[3], 1.0)]])

    def resid(x):
        return _deviance(y[sel], cols[sel] @ x[:nj] + cont(x[nj:])[sel])

    res = least_squares(resid, x0, bounds=(lo, hi), x_scale=scale, method="trf", max_nfev=400)
    if not res.success:
        problems.append("joint peaks + continuum fit did not converge: the last estimate is shown")
    dof = max(1, int(sel.sum()) - x0.size)
    dev_red = float(np.sum(res.fun ** 2) / dof)
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac)
        # counting noise only, as in the top-hat fit: the reduced deviance is reported, not multiplied in
        sig = np.sqrt(np.clip(np.diag(cov)[:nj], 0, None))
    except np.linalg.LinAlgError:
        sig = np.full(nj, np.nan)
        problems.append("joint fit: references not separable (singular): net counts undetermined")
    nets = res.x[:nj]
    # the bounded solver stops just inside a limit: a family at its lower limit is read from the active set
    held = [f"{f.name}" for f, nn, act in zip(used, nonneg, res.active_mask[:nj]) if nn and act == -1]
    fams_out, it = [], iter(range(nj))
    for f in r0.families:
        if f.lines and np.isfinite(f.net):
            i = next(it)
            fams_out.append(fitnet.FamilyNet(f.z, f.family, float(nets[i]), float(sig[i]), f.lines))
        else:
            fams_out.append(f)
    c_counts = cont(res.x[nj:])
    c_counts[e < FIT_EMIN_KEV] = 0.0
    full = cols @ nets + c_counts
    fr = fitnet.FitResult(r0.spectrum, fams_out, dev_red, r0.kernel_channels, (FIT_EMIN_KEV, beam), e, y,
                          np.maximum(y, 1.0), full, sel, method=f"{JOINT_SOURCE}; {fitnet.SHAPES}",
                          refined=dict(ref), problems=problems, held_at_zero=held)
    params = dict(zip(("a", "c", "k_g_cm2", "floor_counts"), (float(v) for v in res.x[nj:])))
    params.update(m_C_g_cm2=fixed[0], m_Al_g_cm2=fixed[1], E0_kev=fixed[2], deviance_reduced=dev_red, beam_kv=beam,
                  window=model.window_text)
    # the charging sentence, if any, is already among the automatic fit's problems (same Duane-Hunt limit)
    return fr, Continuum(c_counts, "joint", params=params, problems=list(auto.problems), matrix=mtext,
                         fit_channels=int(sel.sum()))


def _through(spec: Spectrum, auto: Continuum, model: _Model, pts: list[tuple[float, float, float]],
             source: str) -> Continuum:
    from scipy.optimize import least_squares
    model_q = [auto.params[n] for n in _NAMES]
    e = np.asarray(spec.energy_kev, dtype=np.float64)
    wins = []
    for p, _, _ in pts:
        w = LEVEL_FWHM * float(_fwhm_kev(spec, p))
        m = (e >= p - w) & (e <= p + w)
        if not m.any():
            m = np.abs(e - p) == np.min(np.abs(e - p))
        wins.append(m)
    lv = np.array([p[1] for p in pts])
    sg = np.array([p[2] for p in pts])
    nfree = min(len(pts), len(_SHAPE))
    q_full = np.array(model_q, dtype=np.float64)
    lo, hi = np.array(_LO[:nfree]), np.array(_HI[:nfree])
    scale = np.array([max(q_full[0], 1e-6), 1.0, 1e-4, 2e-5, 1e-5])[:nfree]

    y = np.asarray(spec.counts, dtype=np.float64)
    beam = float(auto.params.get("beam_kv") or e[-1])
    span = (e >= FIT_EMIN_KEV) & (e <= E0_BOUNDS[1] * beam)
    y_span = y[span]
    s_span = np.sqrt(np.maximum(y_span, 1.0))

    def at_points(m):
        return (np.array([m[w].mean() for w in wins]) - lv) / sg

    def resid(qf):
        q = q_full.copy()
        q[:nfree] = qf
        m = model(q)
        over = np.maximum(m[span] - y_span - CLIP_SIGMA * s_span, 0.0) / s_span  # never above the spectrum
        return np.concatenate([at_points(m), over])

    res = least_squares(resid, np.clip(q_full[:nfree], lo, hi), bounds=(lo, hi), x_scale=scale, method="trf",
                        max_nfev=400)
    q = q_full.copy()
    q[:nfree] = res.x
    problems = list(auto.problems)
    if not res.success:
        problems.append("the fit through the points did not converge: the curve is the last estimate")
    params = {n: float(v) for n, v in zip(_NAMES, q)}
    params["refitted"] = list(_SHAPE[:nfree])
    params["kept_from_automatic_fit"] = [n for n in _NAMES if n not in _SHAPE[:nfree]]
    params["beam_kv"] = auto.params.get("beam_kv")
    rr = at_points(model(q))
    params["max_point_deviation_sigma"] = float(np.max(np.abs(rr))) if rr.size else 0.0
    curve = model(q)
    curve[e < FIT_EMIN_KEV] = 0.0
    if params["max_point_deviation_sigma"] > CLIP_SIGMA:
        problems.append(f"the curve misses a point by {params['max_point_deviation_sigma']:.0f} sigma (a point on a "
                        "peak or its tail cannot be met without rising above the spectrum)")
    return Continuum(curve, "edax" if source == "edax" else "manual", params=params,
                     anchors=[(source, p, l, s) for p, l, s in pts], problems=problems, matrix=auto.matrix,
                     fit_channels=auto.fit_channels)


# ---------------------------------------------------------------------------------------------- entry point
_CACHE: OrderedDict = OrderedDict()
_LOCK = threading.Lock()
_CACHE_SIZE = 256


def _key(spec: Spectrum, zs, mode, points) -> tuple:
    h = hashlib.sha1(np.ascontiguousarray(spec.counts).tobytes()).hexdigest()
    hd = spec.header or {}
    # header fields the model reads: the window and the matrix of the sample
    model_in = tuple(None if hd.get(k) is None else np.asarray(hd.get(k)).tobytes()
                     for k in ("ApThickness", "AlThickness", "ZAtoms", "WeightFraction"))
    return (h, float(spec.hv_kv), float(spec.takeoff_deg), float(spec.resolution_ev), float(spec.ev_per_channel),
            float(spec.offset_ev), tuple(sorted(int(z) for z in zs)), tuple(spec.z_identified or ()), mode,
            tuple(round(float(p), 4) for p in points), tuple(edax_points_kev(spec)), model_in)


def continuum(spec: Spectrum, zs, mode: str = DEFAULT_MODE, points_kev=()) -> Continuum:
    """The display continuum of a spectrum in one of MODES (cached). A mode that cannot be applied (no EDAX points
    stored, no point chosen) draws the automatic physical continuum and says so in `problems`."""
    from .fitnet import snip_background
    mode = mode if mode in MODES else DEFAULT_MODE
    if mode == "snip":
        return Continuum(snip_background(spec), "snip")
    if mode == "joint":
        from .fitnet import display_families
        beam = float(spec.hv_kv) if spec.hv_kv and spec.hv_kv > 0 else float(spec.energy_kev[-1])
        return fit_joint(spec, zs, display_families(zs, beam))[1]
    k = _key(spec, zs, mode, points_kev if mode == "manual" else ())
    with _LOCK:
        if k in _CACHE:
            _CACHE.move_to_end(k)
            return _CACHE[k]
    auto, model = _fit_auto(spec, zs)
    out = auto
    if mode in ("edax", "manual") and "E0_kev" in auto.params:
        pts_kev = edax_points_kev(spec) if mode == "edax" else tuple(points_kev)
        pts = levels_at(spec, pts_kev)
        if pts:
            out = _through(spec, auto, model, pts, mode if mode == "edax" else "user")
        else:
            why = ("no EDAX background point stored with this spectrum" if mode == "edax" else
                   "no background point chosen (Ctrl + click on the spectrum)")
            out = Continuum(auto.counts, "physical", params=dict(auto.params),
                            problems=list(auto.problems) + [why + ": automatic physical continuum shown"],
                            matrix=auto.matrix, fit_channels=auto.fit_channels)
    with _LOCK:
        _CACHE[k] = out
        while len(_CACHE) > _CACHE_SIZE:
            _CACHE.popitem(last=False)
    return out
