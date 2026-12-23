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

The fitted net counts of the family are returned with a 1 sigma from the weighted least squares, inflated by the
square root of the reduced chi-square when it exceeds 1. Filtered channels are correlated, so this sigma is
approximate (Schamber 1977); it is stated as such. Escape and sum peaks are not modelled.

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

METHOD = ("top-hat filtered linear least squares (Schamber 1977): Gaussian references at xraylib line energies, "
          "FWHM from the detector resolution (Fiori & Newbury 1978); K-line weights = xraylib radiative rates, "
          "L/M-line weights = xraylib photon-excited cross sections at the beam energy (approximation); "
          "escape and sum peaks not modelled; 1 sigma approximate (filtered channels are correlated)")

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

    def net_of(self, z: int) -> FamilyNet | None:
        return next((f for f in self.families if f.z == z), None)

    def record(self) -> dict:
        return {"method": self.method, "chi2_reduced": self.chi2_reduced,
                "kernel_channels_centre_side": list(self.kernel_channels), "fit_range_kev": list(self.fit_range_kev),
                "refined": dict(self.refined), "problems": list(self.problems),
                "families": {f.name: {"net_counts": f.net, "sigma": f.sigma} for f in self.families},
                "line_energies": xlines.SOURCE}


def top_hat(spec: Spectrum) -> np.ndarray:
    """Zero-area top-hat kernel: centre lobe = detector FWHM at Mn Kα (odd number of channels), side lobes half as
    wide each (Schamber 1977)."""
    mn = xlines.line_by_label(25, "Kα").energy_kev
    wc = max(3, int(round(fwhm_ev(spec, mn) / spec.ev_per_channel)))
    wc += 1 - wc % 2
    ws = max(1, wc // 2)
    return np.concatenate([np.full(ws, -1.0 / (2 * ws)), np.full(wc, 1.0 / wc), np.full(ws, -1.0 / (2 * ws))])


def reference(spec: Spectrum, lines, shift=(0.0, 0.0), width_add_ev2: float = 0.0) -> np.ndarray:
    """Unit-area spectrum (counts per channel) of a family: Gaussians at its lines, FWHM from the resolution model.

    shift = (offset keV, relative gain) of the spectrum's energy axis against the tabulated energies, and
    width_add_ev2 an addition to FWHM^2 (eV^2): both refined per spectrum by `fit` (refine=True) and recorded."""
    e = spec.energy_kev
    de = spec.ev_per_channel / 1000
    out = np.zeros_like(e, dtype=np.float64)
    for _, e0, w in lines:
        f2 = fwhm_ev(spec, max(e0, 0.1)) ** 2 + width_add_ev2
        s = np.sqrt(max(f2, 100.0)) / 1000 / (2 * np.sqrt(2 * np.log(2)))
        ec = e0 * (1 + shift[1]) + shift[0]
        out += w * de / (s * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((e - ec) / s) ** 2)
    return out


# Bounds of the per-spectrum refinement (search limits, not physical values): +-30 eV offset, +-1 % gain,
# FWHM^2 addition -1500..+3000 eV^2 (about -10..+20 eV on a 70 eV peak).
_REFINE_BOUNDS = [(-0.03, 0.03), (-0.01, 0.01), (-1500.0, 3000.0)]


def _solve(cols, yf, wts, fitted):
    a = np.stack(cols, axis=1)[fitted]
    ata = a.T @ (a * wts[:, None])
    atb = a.T @ (yf[fitted] * wts)
    singular = False
    try:
        cov = np.linalg.inv(ata)
    except np.linalg.LinAlgError:
        cov, singular = np.linalg.pinv(ata), True
    coef = cov @ atb
    r = yf[fitted] - a @ coef
    return coef, cov, float(np.sum(r ** 2 * wts)), singular


_FIT_CACHE: "OrderedDict[tuple, FitResult]" = OrderedDict()
_FIT_LOCK = threading.Lock()
_FIT_CACHE_SIZE = 256


def _fit_key(spec: Spectrum, families, emin_kev, emax_kev, refine) -> tuple:
    counts = np.ascontiguousarray(spec.counts)
    return (hashlib.sha1(counts.tobytes()).hexdigest(), counts.dtype.str, spec.label, float(spec.ev_per_channel),
            float(spec.offset_ev), float(spec.resolution_ev), float(spec.hv_kv),
            tuple((int(z), str(f)) for z, f in families), float(emin_kev),
            None if emax_kev is None else float(emax_kev), bool(refine))


def fit(spec: Spectrum, families: list[tuple[int, str]], emin_kev: float = EMIN_KEV,
        emax_kev: float | None = None, refine: bool = True) -> FitResult:
    """Fit the given (Z, family) references to a spectrum (`_fit`), remembering the last results: the same spectrum
    and families give the same FitResult object (treat it as read-only). Thread-safe."""
    key = _fit_key(spec, families, emin_kev, emax_kev, refine)
    with _FIT_LOCK:
        hit = _FIT_CACHE.get(key)
        if hit is not None:
            _FIT_CACHE.move_to_end(key)
            return hit
    r = _fit(spec, families, emin_kev, emax_kev, refine)
    with _FIT_LOCK:
        _FIT_CACHE[key] = r
        while len(_FIT_CACHE) > _FIT_CACHE_SIZE:
            _FIT_CACHE.popitem(last=False)
    return r


def _fit(spec: Spectrum, families: list[tuple[int, str]], emin_kev: float = EMIN_KEV,
         emax_kev: float | None = None, refine: bool = True) -> FitResult:
    """Fit the given (Z, family) references to a spectrum. Families with no line in the fitted range are reported
    with net = nan.

    refine: also fit the energy offset, gain and a FWHM^2 addition of the spectrum (Nelder-Mead on the chi-square
    of the linear fit), so that small calibration and width differences do not leak counts between neighbouring
    peaks. The refined values are recorded in the result."""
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
    used = [ls for _, _, ls in fams if ls]

    def columns(p):
        return [np.convolve(reference(spec, ls, (p[0], p[1]), p[2]), h, mode="same") for ls in used]

    params = (0.0, 0.0, 0.0)
    problems: list[str] = []
    if used and refine:
        from scipy.optimize import minimize
        # only channels near a fitted line change with the refinement: fit those (faster, same optimum)
        near = np.zeros(n, dtype=bool)
        for ls in used:
            for _, e0, _ in ls:
                near |= np.abs(spec.energy_kev - e0) <= 4 * fwhm_ev(spec, max(e0, 0.1)) / 1000
        sub = fitted & near
        wsub = 1.0 / var[sub]
        scale = np.array([0.001, 0.0005, 100.0])  # 1 eV, 0.05 % gain, 100 eV^2: steps of similar effect

        def clip(q):
            return [min(max(v, lo), hi) for v, (lo, hi) in zip(q * scale, _REFINE_BOUNDS)]

        def cost(q):
            return _solve(columns(clip(q)), yf, wsub, sub)[2]

        # stop when the simplex is within 0.3 steps and chi-square changes by < 1e-4 of its starting value
        res = minimize(cost, np.zeros(3), method="Nelder-Mead",
                       options={"xatol": 0.3, "fatol": 1e-4 * cost(np.zeros(3)), "maxiter": 150,
                                "initial_simplex": np.array([[0, 0, 0], [5, 0, 0], [0, 4, 0], [0, 0, 5.0]])})
        params = tuple(float(v) for v in clip(res.x))
        if not res.success:
            problems.append(f"energy/width refinement did not converge in {res.nit} iterations")
        names = ("energy offset", "gain", "peak width")
        hit = [nm for nm, v, (lo, hi) in zip(names, res.x * scale, _REFINE_BOUNDS) if v <= lo or v >= hi]
        if hit:
            problems.append(f"refined {', '.join(hit)} at the search limit: peak positions or shapes poorly described (often overlapping L or M lines); net counts of overlapping elements uncertain")
    out: list[FamilyNet] = []
    model = np.zeros(n)
    chi2r = float("nan")
    if used:
        cols = columns(params)
        coef, cov, chi2, singular = _solve(cols, yf, wts, fitted)
        model = np.stack(cols, axis=1) @ coef
        dof = max(1, int(fitted.sum()) - len(coef) - (3 if refine else 0))
        chi2r = chi2 / dof
        sig = np.sqrt(np.clip(np.diag(cov), 0, None) * max(1.0, chi2r))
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
    r = FitResult(spec.label, out, chi2r, (int(np.sum(h > 0)), int(np.sum(h < 0)) // 2),
                  (float(emin_kev), float(emax_kev)), spec.energy_kev, yf, var, model, fitted)
    r.refined = {"offset_ev": 1000 * params[0], "gain_rel": params[1], "fwhm2_add_ev2": params[2]}
    r.problems = problems
    return r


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
        return {"fit": self.fit.record(), "background (display only)": bg}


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
    Families with no line in the fitted range have no component."""
    from .background import continuum
    beam = spec.hv_kv if spec.hv_kv and spec.hv_kv > 0 else float(spec.energy_kev[-1])
    fams = display_families(zs, beam) if families is None else list(families)
    r = fit(spec, fams)
    sh = (r.refined.get("offset_ev", 0.0) / 1000, r.refined.get("gain_rel", 0.0))
    comps = [Component(f, f.net * reference(spec, f.lines, sh, r.refined.get("fwhm2_add_ev2", 0.0)))
             for f in r.families if f.lines and np.isfinite(f.net)]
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
