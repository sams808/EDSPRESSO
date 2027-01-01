"""Net peak intensities by top-hat filtered linear least squares.

Method: F. H. Schamber, "A modification of the linear least-squares fitting method which provides continuum
suppression", in X-Ray Fluorescence Analysis of Environmental Samples (T. G. Dzubay, ed.), Ann Arbor Science (1977)
241-257; as described in Goldstein et al., Scanning Electron Microscopy and X-Ray Microanalysis, 4th ed. (2018),
chapter 16. The spectrum and one reference shape per element line family are convolved with a zero-area top-hat
kernel, which removes any background that is linear over the kernel width; the filtered spectrum is then fitted as a
linear combination of the filtered references, weighted by the Poisson variance of the filtered spectrum.

Reference shapes (nothing typed in): Gaussians at the xraylib line energies (`core.lines`), FWHM from the file's
detector resolution and the Fiori & Newbury model (`core.spectrum.fwhm_ev`). Relative line weights inside a family:
K family = xraylib radiative rates of Kα and Kβ; L and M families = xraylib photon-excited line cross sections
(CS_FluorLine_Kissel_Cascade) at the beam energy, an approximation for electron excitation (stated in every record).
Each reference has unit area, so a fitted coefficient is the net counts of the whole family.

The fitted net counts of the family are returned with a 1 sigma: the Poisson variance of the counts propagated
through the filter and the least squares (the net counts are linear in the counts once the peak shapes are fixed).
Neighbouring filtered channels share counts, so the diagonal of (A^T W A)^-1 is not that sigma: against the scatter
of repeated noisy spectra it was about 3 times too small, where the propagated one agrees within the precision of
the comparison (tests/test_composition.py). It is counting noise only. How well the model describes the spectrum
is reported apart (reduced chi-square, remarks, negative nets) and is not multiplied into the sigma: one reduced
chi-square for the whole spectrum let a peak left out of the model elsewhere (oxygen taken by stoichiometry, the
carbon coat) enlarge every sigma, and a factor per family made a real but poorly shaped peak (B K) fall below the
detection limit. Not in the sigma either: the scatter of the refined positions and widths. With three or more
separated peaks it adds less than 15 %; for two families that overlap within their width (Si K with Ta M or W M,
P K with Zr L) the split between them scatters 2 to 7 times more than the sigma says. Escape and sum peaks are not
modelled.

Drawing a fit (`decompose`): each family's fitted profile (net counts x its unit-area reference, with the refined
energy axis and width) is stacked on a display continuum: by default SNIP clipping (Ryan, Clayton, Griffin, Sie &
Cousens, Nucl. Instrum. Methods Phys. Res. B 34 (1988) 396-402; LLS transform, clipping half-window 2 FWHM(E)), or one
of the physical continua of `core.background`. The continuum is for display only: the top-hat filter removes the
background from the fit itself, so no net count depends on it.
"""

from __future__ import annotations

import hashlib
import threading
from collections import OrderedDict
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
import xraylib as xrl

from ..io.elements import symbol
from ..io.model import Spectrum
from . import lines as xlines
from .spectrum import fwhm_ev

SHAPES = ("Gaussian references at xraylib line energies, "
          "FWHM from the detector resolution (Fiori & Newbury 1978); K-line weights = xraylib radiative rates, "
          "L/M-line weights = xraylib photon-excited cross sections at the beam energy (approximation); "
          "escape and sum peaks not modelled")
METHOD = (f"top-hat filtered linear least squares (Schamber 1977): {SHAPES}; 1 sigma = counting noise of the "
          f"spectrum propagated through the filter and the fit, peak shapes taken as known (misfit not included)")

# Lowest energy fitted (keV): below it the detector noise peak at 0 keV dominates. A fitting choice, not a constant.
EMIN_KEV = 0.1

_K = [("Kα", xrl.KA_LINE), ("Kβ", xrl.KB_LINE)]
_L = [("Lα", xrl.LA_LINE), ("Lβ1", xrl.LB1_LINE), ("Lβ2", xrl.LB2_LINE), ("Lγ1", xrl.LG1_LINE), ("Ll", xrl.LL_LINE)]
_M = [("Mα", xrl.MA1_LINE), ("Mβ", xrl.MB_LINE), ("Mγ", xrl.MG_LINE)]
_EDGE = {"K": xrl.K_SHELL, "L": xrl.L3_SHELL, "M": xrl.M5_SHELL}


@lru_cache(maxsize=None)
def family_lines(z: int, family: str, beam_kev: float) -> tuple[tuple[str, float, float], ...]:
    """(label, energy keV, relative weight summing to 1) of the lines of one family excited at the beam energy."""
    try:
        if xrl.EdgeEnergy(z, _EDGE[family]) >= beam_kev:
            return ()
    except ValueError:
        return ()
    out = []
    for label, code in {"K": _K, "L": _L, "M": _M}[family]:
        try:
            e = float(xrl.LineEnergy(z, code))
            w = float(xrl.RadRate(z, code)) if family == "K" else float(xrl.CS_FluorLine_Kissel_Cascade(z, code, beam_kev))
        except ValueError:
            continue
        if e > 0.05 and w > 0:
            out.append((label, e, w))
    tot = sum(w for _, _, w in out)
    return tuple((lab, e, w / tot) for lab, e, w in out) if tot > 0 else ()


def default_family(z: int, beam_kev: float) -> str | None:
    """Family of the element's default analytical line (`core.lines.main_line`)."""
    ln = xlines.main_line(z, beam_kev)
    return ln.family if ln is not None else None


@dataclass
class FamilyNet:
    z: int
    family: str
    net: float  # net counts of the whole family (all its lines)
    sigma: float
    lines: tuple  # (label, energy, weight)
    companion: bool = False  # not asked for: another family of a detected element, fitted to what the fit left

    @property
    def name(self) -> str:
        return f"{symbol(self.z)} {self.family}"

    @property
    def significance(self) -> float:
        return self.net / self.sigma if self.sigma > 0 else float("nan")


@dataclass
class FitResult:
    spectrum: str
    families: list[FamilyNet]
    chi2_reduced: float
    kernel_channels: tuple[int, int]  # (centre width, each side width)
    fit_range_kev: tuple[float, float]
    energy_kev: np.ndarray = field(repr=False)
    filtered: np.ndarray = field(repr=False)  # filtered spectrum
    filtered_var: np.ndarray = field(repr=False)
    model: np.ndarray = field(repr=False)  # filtered model
    fitted: np.ndarray = field(repr=False)  # bool mask of the channels fitted
    method: str = METHOD
    refined: dict = field(default_factory=dict)  # per-spectrum energy offset, gain and FWHM^2 addition
    problems: list = field(default_factory=list)  # fit problems in words (refinement not converged, at a limit, singular)
    held_at_zero: list = field(default_factory=list)  # secondary families (L/M next to a main family) held at 0
    no_peak: list = field(default_factory=list)  # (Z, family) of the light-element K lines with no peak: not fitted
    solved: list = field(default_factory=list)  # (Z, family) of the final linear solve: fitted and not held at 0

    def net_of(self, z: int) -> FamilyNet | None:
        return next((f for f in self.families if f.z == z), None)

    def record(self) -> dict:
        out = {"method": self.method, "chi2_reduced": self.chi2_reduced,
               "kernel_channels_centre_side": list(self.kernel_channels), "fit_range_kev": list(self.fit_range_kev),
               "refined": dict(self.refined), "problems": list(self.problems),
               "held_at_zero": list(self.held_at_zero),
               "families": {f.name: {"net_counts": f.net, "sigma": f.sigma} for f in self.families},
               "line_energies": xlines.SOURCE}
        companions = [f.name for f in self.families if f.companion]
        if companions:
            out["companion_families"] = {"families": companions, "method": COMPANION_METHOD}
        return out


def top_hat(spec: Spectrum) -> np.ndarray:
    """Zero-area top-hat kernel: centre lobe = detector FWHM at Mn Kα (odd number of channels), side lobes half as
    wide each (Schamber 1977)."""
    mn = xlines.line_by_label(25, "Kα").energy_kev
    wc = max(3, int(round(fwhm_ev(spec, mn) / spec.ev_per_channel)))
    wc += 1 - wc % 2
    ws = max(1, wc // 2)
    return np.concatenate([np.full(ws, -1.0 / (2 * ws)), np.full(wc, 1.0 / wc), np.full(ws, -1.0 / (2 * ws))])


# Lines below this energy get their own position shifts and width in the refinement. The APEX manual describes
# separate "shift" and incomplete-charge corrections at low energy; on the oxide standards of one detector (20 kV)
# O K sat 9 eV and C K 15 eV below their xraylib energies and O K needed about +3000 eV^2 more FWHM^2 than the
# resolution model, while Na..Si K (1.04 keV and above) were within 1.5 eV: one offset, gain and width cannot
# describe both. Each fitted light-element K alpha below this energy (an "anchor": B, C, N, O, F when their K family
# is fitted) gets its own shift; the other lines below it (L and M lines) take the shift interpolated between the
# anchors, 0 at LOW_LINE_KEV, constant below the lowest anchor. The limit is a fitting choice: with 1.0 keV the
# pure-element references of 28 standards agreed best (O 3.8 % between 16 standards; 6.3 % with 0.7 keV, where
# Fe L at 0.705 keV was left unbroadened next to O K).
LOW_LINE_KEV = 1.0


def low_width_add(e0_kev: float, anchors, width_add_ev2: float, low_width_add_ev2: float | None) -> float:
    """FWHM^2 addition (eV^2) of a line at e0_kev: the low-line addition at and below the highest anchor, going
    linearly to the addition of the other lines at LOW_LINE_KEV."""
    if low_width_add_ev2 is None or e0_kev >= LOW_LINE_KEV or not anchors:
        return width_add_ev2
    return float(np.interp(e0_kev, [anchors[-1][0], LOW_LINE_KEV], [low_width_add_ev2, width_add_ev2]))


def low_shift_kev(e0_kev: float, anchors) -> float:
    """Extra shift (keV) of a line at e0_kev from the anchors ((energy keV, shift keV), sorted by energy)."""
    if not anchors or e0_kev >= LOW_LINE_KEV:
        return 0.0
    return float(np.interp(e0_kev, [a[0] for a in anchors] + [LOW_LINE_KEV], [a[1] for a in anchors] + [0.0]))


def anchors_of(refined: dict) -> tuple:
    """((energy keV, shift keV), ...) from a FitResult.refined record."""
    return tuple((a["energy_kev"], a["shift_ev"] / 1000) for a in refined.get("low_line_shifts", []))


def reference(spec: Spectrum, lines, shift=(0.0, 0.0), width_add_ev2: float = 0.0, anchors=(),
              low_width_add_ev2: float | None = None) -> np.ndarray:
    """Unit-area spectrum (counts per channel) of a family: Gaussians at its lines, FWHM from the resolution model.

    shift = (offset keV, relative gain) of the spectrum's energy axis against the tabulated energies,
    width_add_ev2 an addition to FWHM^2 (eV^2), anchors the extra shifts of lines below LOW_LINE_KEV
    (`low_shift_kev`), low_width_add_ev2 the FWHM^2 addition of those lines (default: width_add_ev2): all refined
    per spectrum by `fit` (refine=True) and recorded."""
    e = spec.energy_kev
    de = spec.ev_per_channel / 1000
    out = np.zeros_like(e, dtype=np.float64)
    for _, e0, w in lines:
        f2 = fwhm_ev(spec, max(e0, 0.1)) ** 2 + low_width_add(e0, anchors, width_add_ev2, low_width_add_ev2)
        s = np.sqrt(max(f2, 100.0)) / 1000 / (2 * np.sqrt(2 * np.log(2)))
        ec = e0 * (1 + shift[1]) + shift[0] + low_shift_kev(e0, anchors)
        out += w * de / (s * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((e - ec) / s) ** 2)
    return out


# Bounds of the per-spectrum refinement (search limits, not physical values): +-30 eV offset, +-1 % gain,
# FWHM^2 addition -1500..+3000 eV^2 (about -10..+20 eV on a 70 eV peak), -50..+30 eV for each low-line anchor
# (incomplete charge collection moves a low-energy peak down only: C K was seen 37 eV below its line on a detector
# whose O K sat 10 eV below).
_REFINE_BOUNDS = [(-0.03, 0.03), (-0.01, 0.01), (-1500.0, 3000.0)]
_ANCHOR_BOUNDS_KEV = (-0.05, 0.03)
_GAIN_MIN_SPAN_KEV = 1.0  # energy span of the refined lines below which the gain is left alone: a fitting choice
_SEEN_STEP_KEV = 0.01  # step of the positions tried by the peak test below: a sixth of a line width, a choice
# A light-element K line needs this much support under its centre to be fitted, and a companion family to be kept
# (`_support`, in counting-noise sigma): thresholds of the tests, not constants.
LIGHT_SEEN_SIGMA = 3.0
COMPANION_MIN_SIGMA = 3.0
COMPANION_METHOD = ("other excited families of an element whose main family is detected (K next to L, L next to M, "
                    "alpha line tabulated and in range), fitted >= 0 to the filtered residual of the fit of the asked "
                    "families and kept when a peak stands under their centre; 1 sigma = counting noise, the first "
                    "fit taken as known")
# FWHM^2 addition of the lines below LOW_LINE_KEV (search limits): incomplete charge collection broadens them well
# beyond the resolution model (O K needed about +3000 eV^2 on one detector)
_LOW_WIDTH_BOUNDS = (-1500.0, 10000.0)
ANCHOR_MIN_SIGMA = 5.0  # an anchor shift at its limit is reported only when its peak is this significant
SECONDARY_MIN_SIGMA = 3.0  # a main family below this many sigma is "not detected": its other families are not fitted


def _support(col, resid, var, fitted, counts, h) -> float:
    """How much of a filtered residual sits under the centre of a filtered reference `col`, in counting-noise
    sigma: the residual summed with the weights col / var over the channels where col is at least half its maximum
    (the centre of its strongest line, not its negative side lobes), divided by the Poisson noise of that sum.
    -inf when the reference has no positive channel in the fitted range."""
    top = float(np.max(col[fitted], initial=0.0))
    if not top > 0:
        return float("-inf")
    m = np.where(fitted & (col >= 0.5 * top), col / var, 0.0)
    g = np.convolve(m, h[::-1], mode="same")
    noise = float(np.sqrt(np.sum(g * g * np.maximum(counts, 0.0))))
    return float(np.sum(m * resid)) / noise if noise > 0 else float("-inf")


def _solve_nonneg(cols, yf, wts, fitted, nonneg, counts, h):
    """`_solve` with the columns in `nonneg` held >= 0 (active set: a negative one is fixed at 0 and the rest
    refitted, until none is negative). Held columns keep the sigma of the free fit. Returns also the held indices."""
    coef, cov, chi2, singular = _solve(cols, yf, wts, fitted, counts, h)
    held: set[int] = set()
    while True:
        neg = [i for i in nonneg if i not in held and coef[i] < 0]
        if not neg:
            return coef, cov, chi2, singular, sorted(held)
        held |= set(neg)
        keep = [i for i in range(len(cols)) if i not in held]
        if not keep:  # every column held at 0: nothing left to fit
            return (np.zeros(len(cols)), np.diag(np.diag(cov)), float(np.sum(yf[fitted] ** 2 * wts)), singular,
                    sorted(held))
        c2, cov2, chi2, singular = _solve([cols[i] for i in keep], yf, wts, fitted, counts, h)
        sig_free = np.diag(cov).copy()
        coef = np.zeros(len(cols))
        coef[keep] = c2
        cov = np.diag(sig_free)
        cov[np.ix_(keep, keep)] = cov2


def _solve(cols, yf, wts, fitted, counts=None, h=None):
    """Weighted least squares of the filtered spectrum on the filtered references: coefficients, their covariance,
    chi-square, and whether the normal matrix was singular.

    With `counts` and the kernel `h`, the covariance is that of the coefficients under Poisson noise of the counts:
    the coefficients are linear in the counts (coef = M (h * counts)), so cov = G diag(counts) G^T with G = M
    correlated with h. Where the channels that determine a coefficient hold no count at all (a sparse map pixel),
    its variance is that of one count in the channel it is most sensitive to, not zero. Without `counts` it is
    (A^T W A)^-1, which takes the filtered channels as independent: enough to compare chi-squares, too small as an
    uncertainty."""
    a = np.stack(cols, axis=1)[fitted]
    aw = a * wts[:, None]
    ata = a.T @ aw
    atb = a.T @ (yf[fitted] * wts)
    singular = False
    try:
        cov = np.linalg.inv(ata)
    except np.linalg.LinAlgError:
        cov, singular = np.linalg.pinv(ata), True
    coef = cov @ atb
    r = yf[fitted] - a @ coef
    chi2 = float(np.sum(r ** 2 * wts))
    if counts is not None:
        m = np.zeros((len(cols), len(yf)))
        m[:, fitted] = cov @ aw.T
        g = np.stack([np.convolve(row, h[::-1], mode="same") for row in m])
        cov = (g * np.maximum(counts, 0.0)) @ g.T
        i = np.diag_indices(len(cols))
        cov[i] = np.maximum(cov[i], np.max(g ** 2, axis=1))
    return coef, cov, chi2, singular


_FIT_CACHE: "OrderedDict[tuple, FitResult]" = OrderedDict()
_FIT_LOCK = threading.Lock()
_FIT_CACHE_SIZE = 256


def _fit_key(spec: Spectrum, families, emin_kev, emax_kev, refine, companions=False, known=()) -> tuple:
    counts = np.ascontiguousarray(spec.counts)
    return (hashlib.sha1(counts.tobytes()).hexdigest(), counts.dtype.str, spec.label, float(spec.ev_per_channel),
            float(spec.offset_ev), float(spec.resolution_ev), float(spec.hv_kv),
            tuple((int(z), str(f)) for z, f in families), float(emin_kev),
            None if emax_kev is None else float(emax_kev), bool(refine), bool(companions),
            tuple(sorted(int(z) for z in known)))


def fit(spec: Spectrum, families: list[tuple[int, str]], emin_kev: float = EMIN_KEV,
        emax_kev: float | None = None, refine: bool = True, companions: bool = False, known=()) -> FitResult:
    """Fit the given (Z, family) references to a spectrum (`_fit`), remembering the last results: the same spectrum
    and families give the same FitResult object (treat it as read-only). Thread-safe."""
    key = _fit_key(spec, families, emin_kev, emax_kev, refine, companions, known)
    with _FIT_LOCK:
        hit = _FIT_CACHE.get(key)
        if hit is not None:
            _FIT_CACHE.move_to_end(key)
            return hit
    r = _fit(spec, families, emin_kev, emax_kev, refine, companions, known)
    with _FIT_LOCK:
        _FIT_CACHE[key] = r
        while len(_FIT_CACHE) > _FIT_CACHE_SIZE:
            _FIT_CACHE.popitem(last=False)
    return r


def _fit(spec: Spectrum, families: list[tuple[int, str]], emin_kev: float = EMIN_KEV,
         emax_kev: float | None = None, refine: bool = True, companions: bool = False, known=()) -> FitResult:
    """Fit the given (Z, family) references to a spectrum. Families with no line in the fitted range are reported
    with net = nan.

    known: elements stated to be there (the conductive coat): their secondary families are fitted, held >= 0,
    whether or not their main family is detected. A thin gold coat at 25 kV can show its M lines at 2.1 keV with
    no L line above the noise; not fitted, those counts went to P K next to them.

    companions: after the fit, also fit the other excited families of the detected elements (Cu L next to Cu K at
    20 kV) to what the fit left, and report the ones seen after the asked families (`FamilyNet.companion`,
    COMPANION_METHOD). The nets of the asked families are the same with and without.

    refine: also fit the energy offset, gain and a FWHM^2 addition of the spectrum (Nelder-Mead on the chi-square
    of the linear fit), so that small calibration and width differences do not leak counts between neighbouring
    peaks: first on the lines at or above LOW_LINE_KEV, then the shift of each light-element K line below it and
    the width of the lines there. The refined values are recorded in the result."""
    beam = spec.hv_kv if spec.hv_kv and spec.hv_kv > 0 else float(spec.energy_kev[-1])
    emax_kev = min(beam, float(spec.energy_kev[-1])) if emax_kev is None else emax_kev
    y = np.asarray(spec.counts, dtype=np.float64)
    h = top_hat(spec)
    half = len(h) // 2
    yf = np.convolve(y, h, mode="same")
    var = np.convolve(np.maximum(y, 0), h ** 2, mode="same")
    n = len(y)
    idx = np.arange(n)
    fitted = (spec.energy_kev >= emin_kev) & (spec.energy_kev <= emax_kev) & (idx >= half) & (idx < n - half)
    # a channel with no counts anywhere under the kernel has zero variance: give it the variance of one count
    var = np.where(var > 0, var, float(np.sum(h ** 2)))
    wts = 1.0 / var[fitted]
    fams = []
    for z, fam in families:
        ls = family_lines(int(z), fam, float(beam))
        ls = tuple(l for l in ls if emin_kev <= l[1] <= emax_kev)
        fams.append((int(z), fam, ls))
    # A secondary family (L or M lines of an element whose main family is fitted too) is fitted only when that main
    # family is detected in a first pass (main families only, no refinement): the L lines of an absent element would
    # otherwise take the counts of a neighbouring peak (K L at 0.26 keV under C K). It is reported with net 0.
    not_fitted: dict[tuple[int, str], tuple] = {}
    main_fams = [(z, fam, ls) for z, fam, ls in fams if ls and fam == default_family(z, beam)]
    main_set = {(z, fam) for z, fam, _ in main_fams}
    if any(ls and (z, fam) not in main_set and (z, default_family(z, beam)) in main_set for z, fam, ls in fams):
        c0, cov0, chi0, sing0 = _solve([np.convolve(reference(spec, ls), h, mode="same") for _, _, ls in main_fams],
                                       yf, wts, fitted, y, h)
        s0 = np.sqrt(np.clip(np.diag(cov0), 0, None))
        seen = {(z, fam): bool(c >= SECONDARY_MIN_SIGMA * s) for (z, fam, _), c, s in zip(main_fams, c0, s0)}
        stated = {int(z) for z in known}
        if not sing0:
            for i, (z, fam, ls) in enumerate(fams):
                mk = (z, default_family(z, beam))
                if ls and (z, fam) not in main_set and mk in main_set and not seen[mk] and z not in stated:
                    not_fitted[(z, fam)] = ls
                    fams[i] = (z, fam, ())
    # A light-element K line (K alpha below LOW_LINE_KEV) is fitted only when a peak stands at its place. Below
    # 1 keV the spectrum under the lines is strongly curved (the low-energy side of O K, the fall of the detector
    # efficiency), and the negative side lobes of a filtered reference fit that curvature as well as a peak does: a
    # C K with no peak came out at 10 sigma and more, at the limit of its position search. The test: the filtered
    # residual of the fit without the family, under the centre of its filtered reference (`_support`), with the
    # line anywhere in its position search range. On 220 standard spectra of one detector every O K and F K of a
    # standard holding the element passed it.
    no_peak: dict[tuple[int, str], tuple[tuple, float]] = {}
    light = [i for i, (_, fam, ls) in enumerate(fams)
             if fam == "K" and ls and max(ls, key=lambda l: l[2])[1] < LOW_LINE_KEV]
    if light:
        live = [i for i, (_, _, ls) in enumerate(fams) if ls]
        cols0 = {i: np.convolve(reference(spec, fams[i][2]), h, mode="same") for i in live}
        cov_all = _solve([cols0[i] for i in live], yf, wts, fitted, y, h)[1]
        for i in light:
            z, fam, ls = fams[i]
            others = [cols0[j] for j in live if j != i]
            left = yf - np.stack(others, axis=1) @ _solve(others, yf, wts, fitted)[0] if others else yf
            e0 = max(ls, key=lambda l: l[2])[1]
            seen = max(_support(np.convolve(reference(spec, ls, anchors=((e0, float(s)),)), h, mode="same"),
                                left, var, fitted, y, h)
                       for s in np.arange(_ANCHOR_BOUNDS_KEV[0], _ANCHOR_BOUNDS_KEV[1] + 1e-9, _SEEN_STEP_KEV))
            if not seen >= LIGHT_SEEN_SIGMA:
                k = live.index(i)
                no_peak[(z, fam)] = (ls, float(np.sqrt(max(cov_all[k, k], 0.0))))
        for i in light:
            if (fams[i][0], fams[i][1]) in no_peak:
                fams[i] = (fams[i][0], fams[i][1], ())
    used = [ls for _, _, ls in fams if ls]

    # anchors of the low-line shifts: K alpha of each fitted K family whose K alpha lies below LOW_LINE_KEV, when
    # the fit also has a line above it (else the offset alone places the lines)
    all_e = [e0 for ls in used for _, e0, _ in ls]
    anchor_fams = []
    if all_e and max(all_e) >= LOW_LINE_KEV:
        for z, fam, ls in fams:
            if fam == "K" and ls and max(ls, key=lambda l: l[2])[1] < LOW_LINE_KEV:
                anchor_fams.append((max(ls, key=lambda l: l[2])[1], z))
    anchor_fams.sort()
    anchor_e = [a[0] for a in anchor_fams]

    def columns(p, which=None):
        """Filtered references for p = (offset, gain, width, low width, *anchor shifts); which: indices of `used`."""
        anchors = tuple(zip(anchor_e, p[4:]))
        return [np.convolve(reference(spec, used[i], (p[0], p[1]), p[2], anchors, p[3]), h, mode="same")
                for i in (range(len(used)) if which is None else which)]

    # An element's other families (L, M lines next to its main K or L family) cannot be negative: held >= 0.
    main = {(z, fam) for z, fam, ls in fams if ls and fam == default_family(z, beam)}
    used_keys = [(z, fam) for z, fam, ls in fams if ls]
    nonneg = [i for i, (z, fam) in enumerate(used_keys)
              if fam != default_family(z, beam) and (z, default_family(z, beam)) in main]

    params = [0.0, 0.0, 0.0, 0.0] + [0.0] * len(anchor_e)
    n_refined = 0
    at_limit: list[int] = []
    problems: list[str] = []
    if used and refine:
        from scipy.optimize import minimize
        e_axis = spec.energy_kev

        def near(lines_ok):
            m = np.zeros(n, dtype=bool)
            for ls in used:
                for _, e0, _ in ls:
                    if lines_ok(e0):
                        m |= np.abs(e_axis - e0) <= 4 * fwhm_ev(spec, max(e0, 0.1)) / 1000
            return fitted & m

        def run(which, sub, idx, scale, bounds, start_steps):
            """Nelder-Mead on params[idx] (others fixed) from their current values, linear fit of the families
            `which` on the channels `sub`: stops when the simplex is within 0.3 steps and chi-square changes by
            < 1e-4 of its starting value. Returns the result and the values reached before clamping to `bounds`."""
            wsub = 1.0 / var[sub]
            scale = np.asarray(scale)
            start = np.array([params[j] for j in idx], dtype=float)

            def full(q):
                pp = list(params)
                for j, v, (lo, hi) in zip(idx, start + q * scale, bounds):
                    pp[j] = min(max(v, lo), hi)
                return pp

            def cost(q):
                return _solve(columns(full(q), which), yf, wsub, sub)[2]

            k = len(idx)
            res = minimize(cost, np.zeros(k), method="Nelder-Mead",
                           options={"xatol": 0.3, "fatol": 1e-4 * cost(np.zeros(k)), "maxiter": 150 + 50 * k,
                                    "initial_simplex": np.vstack([np.zeros(k), np.diag(start_steps)])})
            pp = full(res.x)
            for j in idx:
                params[j] = float(pp[j])
            return res, start + res.x * scale

        # Stage 1: offset, gain and the FWHM^2 addition from the lines at or above LOW_LINE_KEV (all lines when the
        # fit has none there): marking a light element does not move or reshape the other peaks.
        has_high = any(e0 >= LOW_LINE_KEV for ls in used for _, e0, _ in ls)
        hi_ok = (lambda e0: e0 >= LOW_LINE_KEV) if has_high else (lambda e0: True)
        which1 = [i for i, ls in enumerate(used) if any(hi_ok(e0) for _, e0, _ in ls)]
        # One line cannot tell a gain from an offset: the pair drifts together, and every line far from it (a
        # companion family, the low-energy anchors) is then misplaced. The gain is refined only when the lines of
        # this stage span _GAIN_MIN_SPAN_KEV.
        e1 = [e0 for i in which1 for _, e0, _ in used[i] if hi_ok(e0)]
        idx1 = [0, 1, 2] if max(e1) - min(e1) >= _GAIN_MIN_SPAN_KEV else [0, 2]
        # 1 eV, 0.05 % gain, 100 eV^2: steps of similar effect
        res1, raw1 = run(which1, near(hi_ok), idx1, [(0.001, 0.0005, 100.0)[j] for j in idx1],
                         [_REFINE_BOUNDS[j] for j in idx1], [(5.0, 4.0, 5.0)[j] for j in idx1])
        params[3] = params[2]  # the lines below LOW_LINE_KEV take the same width unless stage 2 refines theirs
        n_refined = len(idx1)
        if not res1.success:
            problems.append(f"energy/width refinement did not converge in {res1.nit} iterations")
        names = ("energy offset", "gain", "peak width")
        hit = [names[j] for j, v in zip(idx1, raw1) if v <= _REFINE_BOUNDS[j][0] or v >= _REFINE_BOUNDS[j][1]]
        # Stage 2: the shift of each anchor and one FWHM^2 addition for the lines below LOW_LINE_KEV, on the
        # channels near those lines, stage 1 kept.
        if anchor_e:
            which2 = [i for i, ls in enumerate(used) if any(e0 < LOW_LINE_KEV for _, e0, _ in ls)]
            idx2 = [3] + [4 + i for i in range(len(anchor_e))]
            # the low-line width starts from the stage-1 width (params[3], set above) and is searched around it
            res2, raw2 = run(which2, near(lambda e0: e0 < LOW_LINE_KEV), idx2,
                             [100.0] + [0.001] * len(anchor_e),
                             [_LOW_WIDTH_BOUNDS] + [_ANCHOR_BOUNDS_KEV] * len(anchor_e),
                             [5.0] * len(idx2))
            if params[3] in _LOW_WIDTH_BOUNDS:
                hit.append(f"width of the lines below {LOW_LINE_KEV:g} keV")
            raw2 = raw2[1:]
            n_refined += len(idx2)
            if not res2.success:
                problems.append(f"low-energy line refinement did not converge in {res2.nit} iterations")
            at_limit = [i for i, v in enumerate(raw2) if v <= _ANCHOR_BOUNDS_KEV[0] or v >= _ANCHOR_BOUNDS_KEV[1]]
        if hit:
            problems.append(f"refined {', '.join(hit)} at the search limit: peak positions or shapes poorly described (often overlapping L or M lines); net counts of overlapping elements uncertain")
    out: list[FamilyNet] = []
    model = np.zeros(n)
    chi2r = float("nan")
    if used:
        cols = columns(params)
        coef, cov, chi2, singular, held = _solve_nonneg(cols, yf, wts, fitted, nonneg, y, h)
        model = np.stack(cols, axis=1) @ coef
        dof = max(1, int(fitted.sum()) - len(coef) - (n_refined if refine else 0))
        chi2r = chi2 / dof
        sig = np.sqrt(np.clip(np.diag(cov), 0, None))
        if singular:  # two references the data cannot tell apart: their split, and every sigma, are undetermined
            sig = np.full(len(coef), np.nan)
            problems.append("references not separable (singular fit): net counts undetermined")
        it = iter(range(len(coef)))
        for z, fam, ls in fams:
            if ls:
                i = next(it)
                out.append(FamilyNet(z, fam, float(coef[i]), float(sig[i]), ls))
            else:
                out.append(FamilyNet(z, fam, float("nan"), float("nan"), ls))
    else:
        out = [FamilyNet(z, fam, float("nan"), float("nan"), ls) for z, fam, ls in fams]
    seen_companions: list[FamilyNet] = []
    if companions and used and not singular:
        # the other excited families of the detected elements, fitted to what the fit above left (COMPANION_METHOD).
        # The alpha line must be tabulated and in range: K and Ca have only L l (0.26 and 0.30 keV), which the data
        # cannot tell from C K.
        asked = {(z, fam) for z, fam, _ in fams}
        cand = []
        for f in out:
            if not (f.family == default_family(f.z, beam) and np.isfinite(f.net) and np.isfinite(f.sigma)
                    and f.sigma > 0 and f.net >= SECONDARY_MIN_SIGMA * f.sigma):
                continue
            for fam in ("K", "L", "M"):
                ls = tuple(l for l in family_lines(f.z, fam, float(beam)) if emin_kev <= l[1] <= emax_kev)
                if (f.z, fam) not in asked and any(lab == fam + "α" for lab, _, _ in ls):
                    cand.append((f.z, fam, ls))
        anchors = tuple(zip(anchor_e, params[4:]))
        ccols = [np.convolve(reference(spec, ls, (params[0], params[1]), params[2], anchors, params[3]), h,
                             mode="same") for _, _, ls in cand]
        left = yf - model
        keep = list(range(len(cand)))
        while keep:  # fit, drop the families not seen, fit the rest again
            cc, ccov, _, csing, _ = _solve_nonneg([ccols[i] for i in keep], left, wts, fitted,
                                                  list(range(len(keep))), y, h)
            csig = np.sqrt(np.clip(np.diag(ccov), 0, None))
            part = np.stack([ccols[i] for i in keep], axis=1) * cc
            tot = part.sum(axis=1)
            ok = [not csing and cc[k] >= COMPANION_MIN_SIGMA * csig[k] and csig[k] > 0
                  and _support(ccols[i], left - (tot - part[:, k]), var, fitted, y, h) >= COMPANION_MIN_SIGMA
                  for k, i in enumerate(keep)]
            if all(ok):
                seen_companions = [FamilyNet(cand[i][0], cand[i][1], float(cc[k]), float(csig[k]), cand[i][2], True)
                                   for k, i in enumerate(keep)]
                model = model + tot
                dof = max(1, dof - len(keep))
                chi2r = float(np.sum((yf[fitted] - model[fitted]) ** 2 * wts)) / dof
                break
            keep = [i for i, good in zip(keep, ok) if good]
    r = FitResult(spec.label, out, chi2r, (int(np.sum(h > 0)), int(np.sum(h < 0)) // 2),
                  (float(emin_kev), float(emax_kev)), spec.energy_kev, yf, var, model, fitted)
    r.refined = {"offset_ev": 1000 * params[0], "gain_rel": params[1], "fwhm2_add_ev2": params[2],
                 "low_fwhm2_add_ev2": params[3],
                 "low_line_shifts": [{"line": f"{symbol(z)} K", "energy_kev": e0, "shift_ev": 1000 * s}
                                     for (e0, z), s in zip(anchor_fams, params[4:])]}
    for i in at_limit:
        # the shift of a peak that is not there is undetermined: recorded, but no warning
        f = next(f for f in out if f.z == anchor_fams[i][1] and f.family == "K")
        if np.isfinite(f.net) and np.isfinite(f.sigma) and f.sigma > 0 and f.net >= ANCHOR_MIN_SIGMA * f.sigma:
            problems.append(f"refined position of {f.name} at the search limit ({1000 * params[4 + i]:+.0f} eV): "
                            f"its peak is not where the line is, or it overlaps another line; its net counts are "
                            f"uncertain")
    if used:
        r.held_at_zero = [f"{symbol(used_keys[i][0])} {used_keys[i][1]}" for i in held]
        r.solved = [] if singular else [k for i, k in enumerate(used_keys) if i not in held]
    for i, f in enumerate(r.families):
        if (f.z, f.family) in not_fitted:
            r.families[i] = FamilyNet(f.z, f.family, 0.0, float("nan"), not_fitted[(f.z, f.family)])
            r.held_at_zero.append(f"{f.name} (main {default_family(f.z, beam)} family not detected)")
        elif (f.z, f.family) in no_peak:
            # net 0, with the counting noise the line would have had: "not detected", and a detection limit
            ls, sigma = no_peak[(f.z, f.family)]
            r.families[i] = FamilyNet(f.z, f.family, 0.0, sigma, ls)
            r.held_at_zero.append(f"{f.name} (no peak at the line)")
            r.no_peak.append((f.z, f.family))
    r.families += seen_companions
    r.problems = problems
    return r


# `net_weights`: a family is in the least squares of shortened spectra when its filtered reference reaches into
# their channels with more than this part of its top (a numerical cut, not a physical one: a Gaussian is a
# millionth of its top 5.3 sigma from its centre, and a family wholly above the spectra is exactly out)
_REACH = 1e-6


def net_weights(spec: Spectrum, fit: FitResult, n_channels: int | None = None) -> tuple[list[FamilyNet], np.ndarray]:
    """The linear part of a fit as weights on the counts: (families, w) with w[k] @ counts = net counts of
    families[k], for a spectrum of the same detector and settings as `spec` (a pixel of the map whose sum spectrum
    `spec` was fitted, `fit`).

    The references are those of `fit` at its refined positions and widths, and the weights of the least squares
    are its own (1 / variance of the filtered counts of `spec`): the estimate is linear in the counts, so the nets
    of the pixels of a map add up to the net of their summed spectrum, and the Poisson variance of a net is
    (w[k] ** 2) @ counts. Overlapping lines are separated as in the fit, and the top-hat filter removes the
    background under each line (no side window).
    Families: those of the final linear solve (`FitResult.solved`; a family held at 0 or with no peak at its line
    has no weights). n_channels: the spectra hold only the first n_channels channels of the axis of `spec` (the
    pixel spectra of a map are shorter than its sum spectrum): the least squares is then solved on the channels
    they can filter. A family whose strongest line lies above them has no weights; it stays in the least squares
    when a part of it reaches into those channels (the foot of its peak, a weaker line of the family: left out,
    those counts went to its neighbours, +26 % on Al K next to a cut Si K on a simulated map). With every channel,
    w @ spec.counts is the net of `fit`. ValueError when no family is left or two of them cannot be told apart."""
    n_all = len(spec.counts)
    n = n_all if n_channels is None else min(int(n_channels), n_all)
    h = top_hat(spec)
    fitted = fit.fitted & (np.arange(n_all) < n - len(h) // 2)
    if not fitted.any():
        raise ValueError("no fitted channel in the spectra")
    e_last = float(spec.energy_kev[np.flatnonzero(fitted)[-1]])
    solved = set(fit.solved)
    cand = [f for f in fit.families if (f.z, f.family) in solved and f.lines]
    sh = (fit.refined.get("offset_ev", 0.0) / 1000, fit.refined.get("gain_rel", 0.0))
    cols = [np.convolve(reference(spec, f.lines, sh, fit.refined.get("fwhm2_add_ev2", 0.0), anchors_of(fit.refined),
                                  fit.refined.get("low_fwhm2_add_ev2")), h, mode="same") for f in cand]
    # in the least squares: every family whose filtered reference reaches into the fitted channels
    reach = [k for k, c in enumerate(cols) if np.abs(c[fitted]).max() > _REACH * np.abs(c).max()]
    # with weights of its own: its strongest line is in them
    own = [k for k in reach if max(cand[k].lines, key=lambda l: l[2])[1] <= e_last]
    if not own:
        raise ValueError("no fitted line family in the spectra")
    a = np.stack([cols[k] for k in reach], axis=1)[fitted]
    aw = a / fit.filtered_var[fitted][:, None]
    normal = a.T @ aw
    # solved on columns of unit size: the foot of a cut peak is a column many orders of magnitude below the others
    size = np.sqrt(np.diag(normal))
    try:
        cov = np.linalg.inv(normal / np.outer(size, size)) / np.outer(size, size)
    except np.linalg.LinAlgError:
        raise ValueError("line families not separable in the channels of the spectra") from None
    m = np.zeros((len(own), n_all))
    m[:, fitted] = (cov @ aw.T)[[reach.index(k) for k in own]]
    # coefficient = m @ (h * counts) = (m correlated with h) @ counts, as in `_solve`
    w = np.stack([np.convolve(row, h[::-1], mode="same") for row in m])
    return [cand[k] for k in own], w[:, :n]


# ------------------------------------------------------------------------------------------------ drawing a fit
SNIP_SOURCE = ("SNIP clipping (Ryan, Clayton, Griffin, Sie & Cousens, Nucl. Instrum. Methods Phys. Res. B 34 (1988) "
               "396), LLS transform, half-window 2 FWHM(E): display only")
SNIP_WINDOW_FWHM = 2.0  # clipping half-window in detector FWHM at each energy: a display choice, not a constant


def snip_background(spec: Spectrum, counts: np.ndarray | None = None, n_fwhm: float = SNIP_WINDOW_FWHM) -> np.ndarray:
    """Continuum under the peaks by SNIP clipping (Ryan et al. 1988): log-log-sqrt transform, then each channel is
    replaced by the mean of its neighbours at +-p channels when that is lower, for p = 1 .. n_fwhm x FWHM(E) channels.
    Counts per channel, same length as the spectrum. For display; the fit does not use it."""
    y = np.asarray(spec.counts if counts is None else counts, dtype=np.float64)
    v = np.log(np.log(np.sqrt(np.maximum(y, 0.0) + 1.0) + 1.0) + 1.0)
    e = np.asarray(spec.energy_kev, dtype=np.float64)
    e_ref = xlines.line_by_label(25, "Kα").energy_kev
    from .spectrum import RESOLUTION_SLOPE_EV
    f2 = spec.resolution_ev ** 2 + RESOLUTION_SLOPE_EV * (np.maximum(e, 0.1) - e_ref) * 1000
    m = (n_fwhm * np.sqrt(np.maximum(f2, 1.0)) / spec.ev_per_channel).astype(int)
    n = len(v)
    idx = np.arange(n)
    for p in range(1, int(m.max(initial=0)) + 1):
        ok = (idx - p >= 0) & (idx + p < n) & (m >= p)
        i = idx[ok]
        v[i] = np.minimum(v[i], 0.5 * (v[i - p] + v[i + p]))
    return (np.exp(np.exp(v) - 1.0) - 1.0) ** 2 - 1.0


@dataclass
class Component:
    family: FamilyNet
    profile: np.ndarray  # fitted counts per channel of the family: net x its unit-area reference (refined axis/width)


@dataclass
class Decomposition:
    """A fitted spectrum split into its families, for drawing: model = background + sum of the profiles."""
    fit: FitResult
    background: np.ndarray  # display continuum (core.background; SNIP by default)
    components: list[Component]
    continuum: object = None  # core.background.Continuum that gave `background` (mode, parameters, anchors, problems)

    @property
    def model(self) -> np.ndarray:
        out = np.array(self.background, dtype=np.float64)
        for c in self.components:
            out = out + c.profile
        return out

    def record(self) -> dict:
        bg = self.continuum.record() if self.continuum is not None else {"method": SNIP_SOURCE}
        key = "background (fitted with the peaks)" if bg.get("mode") == "joint" else "background (display only)"
        return {"fit": self.fit.record(), key: bg}


def display_families(zs, beam_kev: float) -> list[tuple[int, str]]:
    """(Z, family) of the default analytical line of each element (`default_family`), elements with none left out."""
    out = []
    for z in sorted({int(z) for z in zs}):
        fam = default_family(z, beam_kev)
        if fam is not None:
            out.append((z, fam))
    return out


def decompose(spec: Spectrum, zs, families: list[tuple[int, str]] | None = None, background: str = "snip",
              points_kev=()) -> Decomposition:
    """Fit the elements zs (their default families, or the given ones) and split the result into one profile per
    family, on the display continuum `background` (a `core.background.MODES` key; points_kev for "manual").
    Families with no line in the fitted range have no component. With the default families, the other families of
    the detected elements that are seen in the spectrum come too (`fit(..., companions=True)`: Cu L next to Cu K).
    In the "joint" mode the peaks and the physical continuum are fitted together (`core.background.fit_joint`), the
    net counts are those of that fit and there are no companion families."""
    from .background import continuum, fit_joint
    beam = spec.hv_kv if spec.hv_kv and spec.hv_kv > 0 else float(spec.energy_kev[-1])
    fams = display_families(zs, beam) if families is None else list(families)
    if background == "joint":
        r, cont = fit_joint(spec, zs, fams)
    else:
        r, cont = fit(spec, fams, companions=families is None), None
    sh = (r.refined.get("offset_ev", 0.0) / 1000, r.refined.get("gain_rel", 0.0))
    comps = [Component(f, f.net * reference(spec, f.lines, sh, r.refined.get("fwhm2_add_ev2", 0.0),
                                            anchors_of(r.refined), r.refined.get("low_fwhm2_add_ev2")))
             for f in r.families if f.lines and np.isfinite(f.net)]
    if cont is None:
        cont = continuum(spec, zs, background, points_kev)
    return Decomposition(r, cont.counts, comps, cont)


DRAW_REL = 0.01  # a family is drawn where its profile is >= this fraction of its own maximum: display only


def drawn_segments(dec: Decomposition, rel: float = DRAW_REL) -> list[tuple[Component, int, int]]:
    """(component, first channel, last channel) of every run of channels where a positive component is drawn: its
    profile >= rel x its maximum (one run per separated line, e.g. Ba Lα and Lγ1). Families with net <= 0 are not
    drawn (their numbers are in the tables). The band of a component is model - profile .. model: it sits on the
    background and on every overlapping family, and its thickness is the family's fitted counts."""
    out = []
    for c in dec.components:
        if not c.family.net > 0:
            continue
        pmax = float(np.max(c.profile))
        if not pmax > 0:
            continue
        on = c.profile >= rel * pmax
        idx = np.nonzero(on)[0]
        if idx.size == 0:
            continue
        cuts = np.nonzero(np.diff(idx) > 1)[0]
        starts = np.concatenate([[idx[0]], idx[cuts + 1]])
        ends = np.concatenate([idx[cuts], [idx[-1]]])
        out += [(c, int(a), int(b)) for a, b in zip(starts, ends)]
    return out
