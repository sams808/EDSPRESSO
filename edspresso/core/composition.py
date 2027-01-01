"""Composition of any spectrum (a pixel, a box, a lasso, a phase, a stored analysis), calibrated on EDAX's own
quantifications stored in the same file.

EDAX stores, for each quantified analysis, its weight fractions but not its k-ratios or ZAF factors (docs/FORMAT.md).
This module therefore works as a ratio (Cliff-Lorimer type) quantification whose sensitivity factors are taken from
EDAX's results:

1. Net counts of each element family in a spectrum: `core.fitnet` (top-hat filtered least squares).
2. Calibration, per beam energy: for every analysis EDAX quantified, s(element, analysis) = net / wt. A least-squares
   fit of log s = log a(element) + log b(analysis) gives one relative sensitivity a per element line family (b absorbs
   live time, beam current and solid angle). The spread of the fit residuals per element is its calibration
   uncertainty; a leave-one-out pass predicts each calibration analysis from the others and reports the error
   against EDAX, per element: the accuracy of this method on the user's own data.
3. Composition of a spectrum: wt_i proportional to net_i / a_i, normalized to 1 over the chosen elements.

What this is not: a matrix (ZAF) correction of its own. The sensitivities carry EDAX's ZAF for the matrices it
quantified; a region whose composition differs strongly from them (a crystal in a glass) inherits that error. The
leave-one-out error tells how large it was across the analyses of the file; it is measured on the calibration
elements (>= MIN_CAL_WT and >= MIN_CAL_SIGNIFICANCE), so minor elements have no accuracy estimate of their own.
Left out of the calibration: analyses whose EDAX list misses a strong peak (`unexplained_peaks`: their weight fractions
are not trustworthy), whose peak fit reports a problem, with no recorded beam energy, or sharing no element line with
the main group (the scale between unlinked groups is undetermined). A listed element without a peak
(`absent_elements`) drops only that element from the analysis's calibration points.
"""

from __future__ import annotations

import logging
import re
import threading
from collections import OrderedDict
from dataclasses import dataclass, field

import numpy as np

from ..io.elements import symbol
from ..io.model import QuantResult, Spectrum
from . import fitnet
from . import lines as xlines
from .checks import Flag
from .spectrum import fwhm_ev

log = logging.getLogger("edspresso.core")

# Calibration choices (fitting conventions, not physical constants), recorded in every result.
MIN_CAL_WT = 0.005  # element weight fractions below 0.5 % are too noisy to calibrate on
MIN_CAL_SIGNIFICANCE = 10.0  # net / sigma below this is not used for calibration
KV_TOLERANCE = 0.25  # analyses within this beam energy (kV) share a calibration
# Peak search for the checks: a residual peak must exceed this significance and this share of the spectrum's
# total counts to be reported (calm checks: model-shape wiggles under huge peaks must not raise anything).
UNEXPLAINED_SIGMA = 8.0
UNEXPLAINED_MIN_SHARE = 0.002
# ... and exceed this fraction of the largest fitted (filtered) peak within 3 FWHM: the flanks of a huge peak keep a
# residual of a few % of it (incomplete charge collection, line shape), which is not a missing element.
UNEXPLAINED_REL_NEIGHBOUR = 0.10
# Below this energy the background under the light-element peaks is not linear over the kernel width (detector
# window absorption edges), so residuals and absent-peak tests are not reliable there: no check is made.
COMPANION_SIGMA = 4.0  # filtered residual above this at another family's alpha line counts as "also seen" (a choice)
CHECK_EMIN_KEV = 0.6
ABSENT_SIGMA = 3.0
ABSENT_WARN_WT = 0.01  # listed-without-peak elements holding this much of EDAX's result in total: amber, else info
# Escape and sum peaks are small fractions of their parent peaks: one can explain a residual peak only up to this
# fraction of its weaker parent (a threshold for the check, not a detector constant).
ARTEFACT_MAX_SHARE = 0.02


# ------------------------------------------------------------------------------------------------ checks on a spectrum
@dataclass
class UnexplainedPeak:
    energy_kev: float
    net: float
    sigma: float
    candidates: list[str]  # "Ca Kα", ...
    message: str = ""  # the sentence of `left_out` (an element found, or a peak nothing explains)
    covered: str = ""  # `left_out`: the line of a marked element the peak is fitted as ("" = in no fit)

    def text(self) -> str:
        if self.message:
            return self.message
        c = ", ".join(self.candidates[:3]) if self.candidates else "no line within FWHM/2"
        return f"peak at {self.energy_kev:.2f} keV not explained by the listed elements ({c})"


_SEEN: "OrderedDict[tuple, object]" = OrderedDict()
_SEEN_LOCK = threading.Lock()
_SEEN_SIZE = 64


def auto_id_of(spec: Spectrum):
    """Auto ID of one spectrum searched from nothing (`core.autoid.identify(spec)`: what the Auto ID button gives
    for that spectrum), remembering the last results: about 2 s for a spectrum of a dozen elements. Thread-safe;
    treat the result as read-only."""
    from . import autoid
    # with the live time: the search sizes sum peaks with it, which `fitnet._fit_key` has no use for
    key = (fitnet._fit_key(spec, (), 0.0, None, True), float(spec.live_time_s or 0.0))
    with _SEEN_LOCK:
        hit = _SEEN.get(key)
        if hit is not None:
            _SEEN.move_to_end(key)
            return hit
    seen = autoid.identify(spec)
    with _SEEN_LOCK:
        _SEEN[key] = seen
        while len(_SEEN) > _SEEN_SIZE:
            _SEEN.popitem(last=False)
    return seen


def _main_line_at(spec: Spectrum, energy_kev: float, zs, beam: float) -> str:
    """Name of the alpha or beta line of one of the elements zs within half a detector width of the energy (the
    nearest), or "": the lines that hold most of a family's counts, so the peak there is in the fit under that
    name."""
    half = fwhm_ev(spec, max(energy_kev, 0.1)) / 2000
    near = [(abs(ln.energy_kev - energy_kev), ln.name) for z in zs for ln in xlines.excited_lines(int(z), beam)
            if ln.rank <= 2 and abs(ln.energy_kev - energy_kev) <= half]
    return min(near, default=(0.0, ""))[1]


def left_out(spec: Spectrum, zs, not_checked=()) -> list[UnexplainedPeak]:
    """What Auto ID finds in a spectrum beyond the elements zs: one entry per element of its list that is not among
    them, and one per peak that it leaves unexplained. The one check of the app: the Elements panel (Auto ID) and
    the Composition tab read the same search (`auto_id_of`: searched from nothing, as the Auto ID button does), so
    one cannot list what the other passes over, and marking everything Auto ID finds leaves nothing here. The
    tab's former search, `unexplained_peaks`, started at four times the share of the counts; the search with zs
    taken as known is not used either: it explains each peak once, so with the marks given it searched again the
    residual between two marked overlapping lines and named a third element that Auto ID itself does not list
    (run on a real map; numbers in the ignored notes).
    The search from nothing does not know what the user knows, so an element of its list that is not marked is
    judged against the fit of zs and not_checked: does that fit leave, where the element's line is, a peak for
    the search to explain (`autoid._peaks`: its own list, thresholds and rules; the place is matched as the
    search matches a candidate line)? The elements are taken in the order of the search, each with those
    reported before it added to the fit, as the search found them: next to a stronger unmarked peak a line is
    a shoulder, not a maximum of the residual (S Kα and Cl Kα beside an unmarked Bi Mα on a real map). The
    fit leaves the peak: reported, the element is not in the composition (said with the marked line when one
    stands there and does not account for the peak: on a synthetic glass a S K family of 20 000 counts fitted
    as Mo L leaves peaks of 9 to 15 sigma, one of 5 000 counts leaves none). It does not, the marked elements
    explain the peak: `covered` when it
    stands at an alpha or beta line of one of them (S Kα against a marked Mo Lα: the peak is in the fit under
    the other name, which of the two is the user's call), and not reported otherwise (a weaker line of a
    marked family in its proportion: with gold as the coat, the search from nothing read Au Mγ as Bi Mα and
    named bismuth, then chlorine in the residual that bismuth's own family left, on a synthetic gold-coated
    glass). Not judged by a second search with the marks taken as known: on a real map that search read the
    peak of an unmarked sulfur as Mo, also unmarked, and sulfur would have gone without a word.
    A peak Auto ID leaves unexplained is not reported when an element of zs has a line there (a mark the search
    did not make) and the fit of the marks takes the peak. A line there is not enough: a marked element that
    is not in the sample has weak lines all over the axis, and a peak of 1.5 % of the counts at 5.00 keV went
    unreported once Sm (Sm Ll at 4.99 keV, fitted at nothing) was marked on a synthetic glass.
    not_checked: elements known to be there and left out on purpose (the coat, the compounds entered as not
    measured): not reported. Not for the hundreds of blocks of a map."""
    from . import autoid
    seen = auto_id_of(spec)
    beam = autoid._beam(spec)
    zs = sorted({int(z) for z in zs})
    have = set(zs) | {int(z) for z in not_checked}
    known = sorted(z for z in have if fitnet.default_family(z, beam) is not None)  # what the user states
    out = []
    for f in seen.found:
        if f.z in have:
            continue
        said = f"{symbol(f.z)} is seen in the spectrum ({f.line}, {f.significance:.0f} sigma) and is not marked"
        r = fitnet.fit(spec, fitnet.display_families(known, beam), companions=True)
        half = fwhm_ev(spec, max(f.energy_kev, 0.1)) / 2000  # the window of `autoid._candidates`
        reach = half + (autoid.LOW_SEARCH_KEV if f.energy_kev < fitnet.LOW_LINE_KEV else 0.0)
        still = any(-half <= f.energy_kev - ek <= reach
                    for _significance, ek, _share in autoid._peaks(spec, r, known, beam))
        main = _main_line_at(spec, f.energy_kev, zs, beam)
        if still:
            known = sorted({*known, f.z})
            said += (f": the fit of {main}, which is marked, leaves a peak there" if main
                     else ": it is not in the composition")
        elif main:
            said += f": its peak is fitted as {main}, which is marked (one of the two, or both)"
        else:
            continue
        out.append(UnexplainedPeak(f.energy_kev, f.net, f.sigma, [f.line], said, covered="" if still else main))
    open_at: list[float] | None = None  # peaks the fit of the marks and of the elements reported leaves
    for e, _where in seen.left:
        marked_line = autoid._shared_with(spec, e, zs, beam)
        if marked_line is not None:
            if open_at is None:
                r = fitnet.fit(spec, fitnet.display_families(known, beam), companions=True)
                open_at = [ek for _significance, ek, _share in autoid._peaks(spec, r, known, beam)]
            if not any(abs(ek - e) <= fwhm_ev(spec, max(e, 0.1)) / 2000 for ek in open_at):
                continue
        at = seen.left_at.get(round(e, 3), "")
        out.append(UnexplainedPeak(e, float("nan"), float("nan"), [],
                                   f"peak at {e:.2f} keV that no element explains"
                                   + (f" (where {at} falls)" if at else "")
                                   + (f": {marked_line[0]}, which is marked, is there and the fit leaves "
                                      f"the peak" if marked_line is not None else "")))
    return out


def _explained_energies(spec: Spectrum, zs, beam: float, fit: fitnet.FitResult) -> list[tuple[float, float, float]]:
    """(energy, tolerance, largest area it can explain) of every line, escape and sum peak of the listed elements.

    A line explains any residual near it. An escape or sum peak explains only a residual smaller than
    ARTEFACT_MAX_SHARE of its weaker parent family's net counts: artefacts are a small fraction of their parents, so a
    large peak that merely falls near one (Ca Kα at 3.69 keV, next to the Si Kα + P Kα sum at 3.75 keV) is still
    reported."""
    from .identify import escape_peaks, sum_peaks
    out = []
    for z in zs:
        for ln in xlines.excited_lines(int(z), beam):
            out.append((ln.energy_kev, 1.5 * fwhm_ev(spec, max(ln.energy_kev, 0.1)) / 1000, float("inf")))
    for a in escape_peaks(zs, beam) + sum_peaks(zs, beam):
        nets = [fit.net_of(ln.z) for ln in a.parents]
        parent = min((f.net for f in nets if f is not None and np.isfinite(f.net)), default=0.0)
        out.append((a.energy_kev, 1.5 * fwhm_ev(spec, max(a.energy_kev, 0.1)) / 1000,
                    ARTEFACT_MAX_SHARE * max(parent, 0.0)))
    return out


def unexplained_peaks(spec: Spectrum, zs, fit: fitnet.FitResult | None = None) -> list[UnexplainedPeak]:
    """Peaks left in the filtered residual after fitting the listed elements, away from every line, escape and sum
    peak of those elements. Candidates: alpha lines within FWHM/2 (`core.identify.candidates`)."""
    from .identify import candidates
    beam = spec.hv_kv if spec.hv_kv and spec.hv_kv > 0 else float(spec.energy_kev[-1])
    zs = sorted({int(z) for z in zs})
    if fit is None:
        fit = fitnet.fit(spec, [(z, fitnet.default_family(z, beam)) for z in zs if fitnet.default_family(z, beam)])
    e = fit.energy_kev
    res = np.where(fit.fitted, fit.filtered - fit.model, 0.0)
    sig = np.sqrt(fit.filtered_var)
    total = float(np.sum(spec.counts))
    explained = _explained_energies(spec, zs, beam, fit)
    # a peak of area A filtered by the top-hat peaks at about A / (centre width): area ~ filtered height x width
    wc = fit.kernel_channels[0]
    out: list[UnexplainedPeak] = []
    i = 0
    n = len(e)
    ok = fit.fitted & (e >= CHECK_EMIN_KEV)
    while i < n:
        if not ok[i] or res[i] <= UNEXPLAINED_SIGMA * sig[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and ok[j + 1] and res[j + 1] > UNEXPLAINED_SIGMA * sig[j + 1]:
            j += 1
        k = i + int(np.argmax(res[i:j + 1]))
        ek = float(e[k])
        i = j + 1
        area = float(res[k]) * wc  # order of magnitude only: used for the thresholds and the message
        if any(abs(ek - ex) <= tol and area <= cap for ex, tol, cap in explained):
            continue
        near = np.abs(e - ek) <= 3 * fwhm_ev(spec, max(ek, 0.1)) / 1000
        if res[k] <= UNEXPLAINED_REL_NEIGHBOUR * float(np.max(fit.model[near], initial=0.0)):
            continue
        if not area > UNEXPLAINED_MIN_SHARE * total:
            continue
        tol = fwhm_ev(spec, max(ek, 0.1)) / 2000

        def other_family_seen(c) -> bool:
            """The alpha line of another family of the candidate's element is a peak of the residual too (Zr Kα for a
            peak at Zr Lα; Pt Lα for the same peak read as Pt Mα): the highest residual within 1.5 FWHM of that line
            lies within FWHM/2 of it (the flank of a neighbouring peak does not count) and stands out."""
            for ln in c.companions:
                if ln.family == c.line.family or ln.rank != 1 or ln.energy_kev < CHECK_EMIN_KEV:
                    continue
                kc = int(np.argmin(np.abs(e - ln.energy_kev)))
                half = fwhm_ev(spec, ln.energy_kev) / 2 / spec.ev_per_channel
                w = max(2, int(round(3 * half)))
                lo = max(0, kc - w)
                seg = np.where(ok[lo:kc + w + 1], res[lo:kc + w + 1], -np.inf)
                km = lo + int(np.argmax(seg))
                if abs(km - kc) <= max(1.0, half) and res[km] > COMPANION_SIGMA * sig[km] and ok[km]:
                    return True
            return False

        # the order stays a reading aid: an element with a second family in the spectrum first, then as listed
        found = sorted((c for c in candidates(ek, beam, tol) if c.line.rank <= 2),
                       key=lambda c: not other_family_seen(c))
        out.append(UnexplainedPeak(ek, area, float(sig[k]) * wc, [c.line.name for c in found]))
    return out


def absent_elements(fit: fitnet.FitResult) -> list[fitnet.FamilyNet]:
    """Fitted families whose net counts are within ABSENT_SIGMA standard deviations of zero: listed, but no peak.
    A strongly negative net is a misfit, not an absence, and is not reported here. Families whose lines all lie below
    CHECK_EMIN_KEV (B, C K) are not judged."""
    return [f for f in fit.families if np.isfinite(f.net) and np.isfinite(f.sigma) and f.sigma > 0
            and abs(f.net) < ABSENT_SIGMA * f.sigma and max(e for _, e, _ in f.lines) >= CHECK_EMIN_KEV]


def list_check(spec: Spectrum, q: QuantResult) -> tuple[list[UnexplainedPeak], list[fitnet.FamilyNet], fitnet.FitResult]:
    """Is EDAX's element list complete and real for this spectrum?"""
    fams = [(int(z), sh) for z, sh in zip(q.z, q.shell) if sh in ("K", "L", "M")]
    fit = fitnet.fit(spec, fams)
    return unexplained_peaks(spec, [z for z, _ in fams], fit), absent_elements(fit), fit


def list_flags(spec: Spectrum, q: QuantResult, where: str) -> list[Flag]:
    """One flag per unexplained peak (amber), and one line for the listed elements without a peak: amber when EDAX
    gave them ABSENT_WARN_WT or more in total (they change its result), info otherwise."""
    up, absent, _ = list_check(spec, q)
    out = []
    for p in up:
        out.append(Flag("warning", where, f"EDAX quant: {p.text()}; its weight fractions leave that element out"))
    if absent:
        wt = {int(z): float(w) for z, w in zip(q.z, q.wt_frac)}
        tot = sum(wt.get(f.z, 0.0) for f in absent)
        names = ", ".join(f"{symbol(f.z)} ({100 * wt.get(f.z, 0.0):.2g} wt%)" for f in absent)
        out.append(Flag("warning" if tot >= ABSENT_WARN_WT else "info", where,
                        f"EDAX quant lists element(s) with no peak in the spectrum: {names}"))
    return out


_LIST_CACHE: dict[str, list[Flag]] = {}
_LIST_LOCK = __import__("threading").Lock()


def edax_list_flags(an) -> list[Flag]:
    """`list_flags` of an analysis's EDAX quant against its own sum spectrum, cached per analysis (one refined fit,
    about 0.3 s): run it in the background in the GUI. No quant or no spectrum: no flag."""
    sp, q = an.spectrum, an.quant
    if sp is None or q is None or not q.z.size:
        return []
    key = sp.source
    with _LIST_LOCK:
        hit = _LIST_CACHE.get(key)
    if hit is None:
        try:
            hit = list_flags(sp, q, an.h5path)
        except Exception as exc:  # a fit that cannot run is a note, never a crash of the checks
            log.warning("EDAX list check failed for %s: %s", an.h5path, exc)
            hit = [Flag("info", an.h5path, f"EDAX element list not checked: {exc}")]
        with _LIST_LOCK:
            _LIST_CACHE[key] = hit
    return list(hit)


# ------------------------------------------------------------------------------------------------ calibration
@dataclass
class Sensitivity:
    z: int
    family: str
    a: float  # relative sensitivity: net counts per unit weight fraction, in the scale of the fit
    log_sd: float  # spread of log(s) about the fit, nan if one calibration analysis only
    n: int  # number of calibration analyses
    loo_rel_err: float  # median |wt_pred / wt_EDAX - 1| in leave-one-out, nan if not computable

    @property
    def name(self) -> str:
        return f"{symbol(self.z)} {self.family}"


@dataclass
class Calibration:
    kv: float
    sens: dict[tuple[int, str], Sensitivity]
    used: list[str]  # analyses used (labels)
    left_out: list[tuple[str, str]]  # (label, reason)
    method: str = ""
    # set for a standards library (core.standards): {"kv", "toa_deg"}; a is then the pure-element intensity and
    # compose applies the XPP matrix correction. A library converted from another beam energy adds
    # {"converted_from_kv", "conversion_factors", "near_threshold"} (standards.converted)
    matrix: dict | None = None

    def of(self, z: int) -> Sensitivity | None:
        return next((s for (zz, _), s in self.sens.items() if zz == z), None)

    def record(self) -> dict:
        return {"beam_kv": self.kv, "method": self.method, "matrix": self.matrix, "analyses_used": self.used,
                "analyses_left_out": [f"{a}: {r}" for a, r in self.left_out],
                "left_out_reasons": [r for _, r in self.left_out],
                "sensitivities": {s.name: {"a": s.a, "log_sd": s.log_sd, "n": s.n,
                                           "leave_one_out_median_rel_err": s.loo_rel_err}
                                  for s in self.sens.values()}}


@dataclass
class _CalPoint:
    label: str
    nets: dict  # (z, fam) -> net
    wts: dict  # (z, fam) -> wt


def _solve(points: list[_CalPoint]) -> tuple[dict, dict, dict]:
    """log s_ic = log a_i + log b_c, least squares with sum(log b) = 0. Returns (a, log_sd, n)."""
    keys = sorted({k for p in points for k in p.nets})
    rows, rhs = [], []
    for c, p in enumerate(points):
        for k in p.nets:
            r = np.zeros(len(keys) + len(points))
            r[keys.index(k)] = 1
            r[len(keys) + c] = 1
            rows.append(r)
            rhs.append(np.log(p.nets[k] / p.wts[k]))
    if not rows:
        return {}, {}, {}
    gauge = np.zeros(len(keys) + len(points))
    gauge[len(keys):] = 1
    a_mat = np.vstack(rows + [gauge])
    b = np.array(rhs + [0.0])
    sol, *_ = np.linalg.lstsq(a_mat, b, rcond=None)
    res = a_mat[:-1] @ sol - b[:-1]
    out_a, out_sd, out_n = {}, {}, {}
    i = 0
    for c, p in enumerate(points):
        for k in p.nets:
            out_sd.setdefault(k, []).append(res[i])
            i += 1
    for j, k in enumerate(keys):
        r = np.array(out_sd[k])
        out_a[k] = float(np.exp(sol[j]))
        out_n[k] = len(r)
        # residual spread with the degrees of freedom of one fitted parameter per element
        out_sd[k] = float(np.sqrt(np.sum(r ** 2) / (len(r) - 1))) if len(r) > 1 else float("nan")
    return out_a, out_sd, out_n


def _linked(points: list[_CalPoint]) -> tuple[list[_CalPoint], list[_CalPoint]]:
    """The largest group of analyses connected through shared element lines, and the rest: the relative scale of two
    groups with no line in common is not determined by the data."""
    parent = list(range(len(points)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    first: dict = {}
    for c, p in enumerate(points):
        for k in p.nets:
            if k in first:
                parent[root(c)] = root(first[k])
            else:
                first[k] = c
    groups: dict = {}
    for c in range(len(points)):
        groups.setdefault(root(c), []).append(c)
    if not groups:
        return [], []
    main = max(groups.values(), key=len)
    keep = set(main)
    return [points[c] for c in main], [p for c, p in enumerate(points) if c not in keep]


def calibrate(analyses, kv: float) -> Calibration:
    """Sensitivities from every EDAX quantification at this beam energy (analyses: iterable of Analysis)."""
    points: list[_CalPoint] = []
    left: list[tuple[str, str]] = []
    for an in analyses:
        sp, q = an.spectrum, an.quant
        if sp is None or q is None or not q.z.size or not (sp.hv_kv and sp.hv_kv > 0) \
                or abs(sp.hv_kv - kv) > KV_TOLERANCE:
            continue
        label = an.label
        try:
            up, absent, fit = list_check(sp, q)
        except Exception as exc:  # a broken spectrum must not stop the calibration; it is reported
            left.append((label, f"fit failed: {exc}"))
            continue
        if up:
            left.append((label, "EDAX list misses a peak: " + "; ".join(p.text() for p in up)))
            continue
        if fit.problems:
            left.append((label, "peak fit: " + "; ".join(fit.problems)))
            continue
        bad = {(f.z, f.family) for f in absent}
        # EDAX's weight fraction of each fitted (element, shell): paired by key, never by position (list_check fits
        # only the K/L/M entries of the list)
        wt_of = {(int(z), sh): float(w) for z, sh, w in zip(q.z, q.shell, q.wt_frac)}
        nets, wts = {}, {}
        for f in fit.families:
            k = (f.z, f.family)
            wt = wt_of.get(k)
            if wt is None or k in bad or not np.isfinite(f.net) or f.net <= 0 or wt < MIN_CAL_WT \
                    or not (np.isfinite(f.sigma) and f.sigma > 0) or f.significance < MIN_CAL_SIGNIFICANCE:
                continue
            nets[k], wts[k] = f.net, wt
        if len(nets) >= 2:
            points.append(_CalPoint(label, nets, wts))
        else:
            left.append((label, "fewer than two usable elements"))
    points, unlinked = _linked(points)
    left += [(p.label, "shares no element line with the other calibration analyses (scale undetermined)")
             for p in unlinked]
    a, sd, n = _solve(points)
    # leave one out: predict each analysis from the others, compare with EDAX (renormalized over shared elements)
    errs: dict = {}
    if len(points) >= 3:
        for c in range(len(points)):
            rest = points[:c] + points[c + 1:]
            ar, _, _ = _solve(rest)
            p = points[c]
            ks = [k for k in p.nets if k in ar]
            if len(ks) < 2:
                continue
            raw = np.array([p.nets[k] / ar[k] for k in ks])
            ref = np.array([p.wts[k] for k in ks])
            pred, ref = raw / raw.sum(), ref / ref.sum()
            for k, pr, rf in zip(ks, pred, ref):
                errs.setdefault(k, []).append(abs(pr / rf - 1))
    sens = {k: Sensitivity(k[0], k[1], a[k], sd[k], n[k],
                           float(np.median(errs[k])) if k in errs else float("nan")) for k in a}
    method = (f"ratio quantification; sensitivities = EDAX weight fractions of {len(points)} analyses at "
              f"{kv:g} kV in this file (log s = log a + log b, least squares); net counts by {fitnet.METHOD}; "
              f"calibration uses wt >= {MIN_CAL_WT}, net/sigma >= {MIN_CAL_SIGNIFICANCE}")
    log.info("composition calibration at %g kV: %d analyses used, %d left out, %d element families",
             kv, len(points), len(left), len(sens))
    return Calibration(kv, sens, [p.label for p in points], left, method)


# ------------------------------------------------------------------------------------------------ composition
# An element whose fitted net counts are below this many standard deviations is reported "not detected" and given
# 0 in the normalization (a detection convention, not a physical constant).
DETECT_SIGMA = 3.0
# Below this many counts in the whole spectrum the composition is dominated by counting noise: amber note.
FEW_COUNTS = 1e4


@dataclass
class ElementResult:
    z: int
    family: str | None
    net: float  # fitted net counts (nan: not fitted)
    sigma: float
    sens: Sensitivity | None
    wt_frac: float | None  # normalized; None: not quantified; 0.0 with detected=False: below detection
    rel_unc: float | None  # relative 1 sigma of wt_frac (counting + calibration spread)
    detected: bool
    note: str = ""  # why not quantified / not detected
    entered: bool = False  # typed by the user as known and not measured: in the matrix and the total, no peak
    coating: bool = False  # of the conductive coat: in the peak fit, not in the composition (no wt_frac)

    @property
    def symbol(self) -> str:
        return symbol(self.z)


@dataclass(frozen=True)
class NotMeasured:
    """A compound known to be in the sample that the spectrum cannot give (B2O3, Li2O ...)."""
    formula: str
    wt_pct: float  # of the whole sample
    fractions: tuple[tuple[int, float], ...]  # (Z, mass fraction of the compound), from the formula

    @property
    def z(self) -> int:
        """Its element other than oxygen."""
        return next(z for z, _ in self.fractions if z != 8)


# a formula, then a space or a colon, then a number: without the separator "B2O3" would read as B2O at 3 wt %
_NOT_MEASURED = re.compile(r"([A-Za-z][A-Za-z0-9()]*)(?:\s*[:=]\s*|\s+)([0-9]*\.?[0-9]+)\s*(?:wt\s*)?%?")


def parse_not_measured(text: str) -> list[NotMeasured]:
    """'B2O3 17.3' or 'B2O3 17.3, Li2O 2' -> entries (wt % of the whole sample). A formula holds one element, alone
    or with oxygen. ValueError with a sentence for the user otherwise."""
    out: list[NotMeasured] = []
    for part in re.split(r"[,;\n]+", text or ""):
        part = part.strip()
        if not part:
            continue
        m = _NOT_MEASURED.fullmatch(part)
        if not m:
            raise ValueError(f"'{part}': write a formula and its wt %, for example B2O3 17.3")
        formula, wt = m.group(1), float(m.group(2))
        try:
            fr = xlines.compound_mass_fractions(formula)
        except ValueError as exc:
            raise ValueError(f"'{formula}' is not a formula that can be read (capital letters matter: B2O3)") from exc
        if len([z for z in fr if z != 8]) != 1:
            raise ValueError(f"'{formula}': one element, alone or as its oxide (B2O3, Li2O, H2O)")
        if len(fr) == 1 and formula != symbol(next(iter(fr))):  # "B203": a zero typed for the letter O
            only = symbol(next(iter(fr)))
            raise ValueError(f"'{formula}' reads as {only} alone: write {only}, or its oxide with the letter O")
        if not 0.0 < wt < 100.0:
            raise ValueError(f"'{part}': the wt % must be above 0 and below 100")
        out.append(NotMeasured(formula, wt, tuple(sorted(fr.items()))))
    zs = [e.z for e in out]
    twice = sorted({symbol(z) for z in zs if zs.count(z) > 1})
    if twice:
        raise ValueError(f"{', '.join(twice)} is entered twice")
    if sum(e.wt_pct for e in out) >= 100.0:
        raise ValueError("the entered compounds add up to 100 wt % or more")
    return out


def fixed_fractions(entries) -> dict[int, float]:
    """{Z: mass fraction of the whole sample} of the atoms of the entered compounds (their oxygen included)."""
    out: dict[int, float] = {}
    for e in entries or []:
        for z, f in e.fractions:
            out[z] = out.get(z, 0.0) + f * e.wt_pct / 100.0
    return out


@dataclass(frozen=True)
class Nominal:
    """A compound of the nominal composition of the sample (batched, certified, expected), as typed."""
    formula: str
    amount: float  # as typed: wt of the compound, on the scale of the entries (normalised to 100 over them)
    fractions: tuple[tuple[int, float], ...]  # (Z, mass fraction of the compound), from the formula


def parse_nominal(text: str) -> list[Nominal]:
    """'SiO2 70, Na2O 15, CaO 10, Al2O3 5' -> the compounds of a nominal composition with their amounts, taken as
    wt % of the compounds (the caller normalises them to 100 and says so). Any formula xraylib reads, an element
    alone included. ValueError with a sentence for the user otherwise."""
    out: list[Nominal] = []
    for part in re.split(r"[,;\n]+", text or ""):
        part = part.strip()
        if not part:
            continue
        m = _NOT_MEASURED.fullmatch(part)
        if not m:
            raise ValueError(f"'{part}': write a formula and its wt %, for example SiO2 70")
        formula, amount = m.group(1), float(m.group(2))
        try:
            fr = xlines.compound_mass_fractions(formula)
        except ValueError as exc:
            raise ValueError(f"'{formula}' is not a formula that can be read (capital letters matter: SiO2)") from exc
        if len(fr) == 1 and formula != symbol(next(iter(fr))):  # "Si02": a zero typed for the letter O
            only = symbol(next(iter(fr)))
            raise ValueError(f"'{formula}' reads as {only} alone: write {only}, or its oxide with the letter O")
        if not amount > 0.0:
            raise ValueError(f"'{part}': the amount must be above 0")
        out.append(Nominal(formula, amount, tuple(sorted(fr.items()))))
    twice = sorted({e.formula for e in out if [x.formula for x in out].count(e.formula) > 1})
    if twice:
        raise ValueError(f"{', '.join(twice)} is entered twice")
    return out


NOMINAL_BASES = ("wt", "at", "oxwt", "oxmol")  # the bases of the Composition tab a nominal composition is given in


def nominal_values(nominal: list[Nominal], comps, basis: str,
                   valences: dict | None = None) -> tuple[dict[int, float], list[int]]:
    """A nominal composition in a basis of the Composition tab (NOMINAL_BASES), over the rows the compositions
    `comps` have in that basis: ({Z: fraction}, the elements of the nominal that are not among those rows).

    The rows are the elements with a weight fraction in at least one composition (quantified, not detected or
    entered; not the coat, not an element without calibration): the nominal is normalised to 1 over them, as the
    measured compositions are, so that an element the spectra cannot give (B, Li) does not shift every other row;
    it is returned in the second list for the caller to name. In the oxide bases the rows are those written as an
    oxide, each as the oxide of the measured table (valence table, or the compound entered as not measured, as
    typed), whatever compound the nominal was typed with (`quant.nominal_in_basis`); with an entered compound the
    oxide wt % are of the whole sample, and the measured elements that are no oxide count in the total as they do
    in `quant.quant_table`. ValueError when the nominal holds none of the rows."""
    from .quant import Z_O, load_valences, nominal_in_basis, oxide_units
    if valences is None:
        valences, _ = load_valences()
    zs: list[int] = []
    entered: dict[int, tuple[str, float]] = {}
    for comp in comps:
        zs += [e.z for e in comp.elements if e.wt_frac is not None and not e.coating and e.z not in zs]
        if comp.quant is not None:
            entered.update(comp.quant.entered)
    units, in_total = None, []
    if basis in ("oxwt", "oxmol"):
        units = oxide_units(zs, valences, entered)
        if basis == "oxwt" and entered:
            in_total = [z for z in zs if z != Z_O and z not in units]
        zs = [z for z in zs if z in units]
    compounds = [(n.formula, n.amount) for n in nominal]
    held = {z for n in nominal for z, _ in n.fractions}
    # the oxygen of the nominal is in its oxides: not a missing row of an oxide basis
    missing = sorted(z for z in held if z not in zs and not (units is not None and z == Z_O))
    return nominal_in_basis(compounds, basis, zs, units, in_total), missing


@dataclass
class Composition:
    """wt fractions of the chosen elements in one spectrum; `quant` (detected elements only) goes to
    `core.quant.quant_table` for at%, oxide wt% and oxide mol%."""
    label: str
    source: str
    total_counts: float
    elements: list[ElementResult]
    quant: QuantResult | None  # detected, quantified elements; wt_frac normalized; None if none
    unexplained: list[UnexplainedPeak]
    flags: list[Flag] = field(default_factory=list)
    record: dict = field(default_factory=dict)
    depth: object | None = None  # core.depth.Depths in the composition found (None: nothing quantified, no beam energy)
    fit: object | None = None  # core.fitnet.FitResult the net counts come from (read-only: shared with the fit cache)


def _matrix_corrected(use: list[ElementResult], cal: Calibration, flags: list[Flag], where: str,
                      fixed: dict[int, float] | None = None) -> tuple[np.ndarray, dict[int, float]]:
    """Normalised wt fractions with the XPP matrix correction (core.standards.quantify); O enters the matrix by
    stoichiometry (valence table) when it is not quantified. fixed: atoms entered as not measured (mass fractions of
    the sample). Returns the fractions of `use` and those of the entered elements, normalised together."""
    from .quant import Z_O, load_valences, oxide_formula
    from .standards import quantify
    o_stoich = None
    if all(r.z != Z_O for r in use):
        valences, _ = load_valences()
        o_stoich, a_o = {}, xlines.atomic_weight(Z_O)
        for r in use:
            v = valences.get(symbol(r.z))
            if v:
                _, x, y = oxide_formula(symbol(r.z), int(v))
                o_stoich[r.z] = y * a_o / (x * xlines.atomic_weight(r.z))
    c = quantify({(r.z, r.family): r.net for r in use}, {(r.z, r.family): r.sens.a for r in use},
                 cal.matrix["kv"], cal.matrix["toa_deg"], o_by_stoichiometry=o_stoich, fixed=fixed)
    if o_stoich is not None:
        flags.append(Flag("info", where, "matrix correction: O not quantified, taken by stoichiometry from the "
                                         "valence table for the matrix only"))
    mine = {r.z for r in use}
    return np.array([c[r.z] for r in use]), {z: w for z, w in c.items() if z not in mine}


def compose(spec: Spectrum, zs, cal: Calibration, not_measured: list[NotMeasured] | None = None,
            coating=(), check: bool = True, not_checked=()) -> Composition:
    """Composition of a spectrum over the elements zs, with the sensitivities of `cal` (same beam energy).
    check: look for what the spectrum holds beyond zs and the coat (`left_out`: an element Auto ID finds that is
    not marked, a peak nothing explains; one amber flag each, a plain note when the peak is fitted under the
    name of a marked element). False for the many spectra of a map, whose flags nobody reads.
    not_checked: elements not to report there (a carbon coat left out of the fit).
    not_measured: compounds known to be in the sample that the spectrum cannot give (`parse_not_measured`); used
    with a calibration that has a matrix correction (standards), where they enter the matrix and the total.
    coating: elements of the conductive coat (Au, Pd, Pt ...). Their lines stay in the peak fit, because they
    overlap lines of the sample (Au M with P K, Zr L and S K: left out, their counts would go to the neighbours),
    and they are left out of the composition: not in the matrix correction, not in the normalisation, no weight
    fraction. Every excited family of a coat element is fitted, not its main one alone: the family that sits on a
    line of the sample is often another one (Cr L on O K when Cr K is the main line; Au M on P K from 25 kV on,
    where Au L is the main line). A second family is held at or above 0 and fitted whether or not the main one is
    detected (`fitnet.fit(..., known=)`): the coat is stated, not searched for. The absorption of the sample's
    X-rays in the coat is not corrected."""
    beam = spec.hv_kv if spec.hv_kv and spec.hv_kv > 0 else float(spec.energy_kev[-1])
    coat = {int(z) for z in coating or ()}
    zs = sorted({int(z) for z in zs} | coat)
    fams, results = [], {}
    coat_more: dict[int, list[str]] = {}  # the other families of a coat element: in the fit, no row of their own
    for z in zs:
        s = cal.of(z)
        fam = s.family if s is not None else fitnet.default_family(z, beam)
        if fam is None:
            results[z] = ElementResult(z, None, float("nan"), float("nan"), None, None, None, False,
                                       f"no line excited at {beam:g} kV", coating=z in coat)
            continue
        fams.append((z, fam))
        if z in coat:
            for other in ("K", "L", "M"):  # as for the companion families of the fit: the alpha line must be tabulated
                if other != fam and any(lab == other + "α" for lab, _, _ in fitnet.family_lines(z, other, float(beam))):
                    fams.append((z, other))
                    coat_more.setdefault(z, []).append(other)
    fit = fitnet.fit(spec, fams, known=tuple(sorted(coat_more)))
    where = spec.label
    flags: list[Flag] = []
    not_measured = list(not_measured or [])
    if not_measured and cal.matrix is None:
        flags.append(Flag("info", where, "compounds entered as not measured are used with the standards library "
                                         "method only: left out here"))
        not_measured = []
    clash = sorted(symbol(e.z) for e in not_measured if e.z in zs)
    if clash:
        raise RuntimeError(f"{', '.join(clash)} is entered as not measured and marked: unmark it or remove the entry")
    total = float(np.sum(spec.counts))
    coat_fitted: dict[int, list[str]] = {}  # per coat element, the families the fit holds, in words
    for f in fit.families:
        if f.z in coat:
            held = [h for h in fit.held_at_zero if h.startswith(f"{f.name} (")]
            coat_fitted.setdefault(f.z, []).append(
                f"{f.name} not fitted{held[0][len(f.name):]}" if held else f"{f.name} lines outside the fitted range"
                if not np.isfinite(f.net) else f"{f.name} {f.net:.0f} ± {f.sigma:.0f} counts")
            if f.family in coat_more.get(f.z, ()):
                continue  # in the fit so that its counts go to no neighbour; the row of the element is its main family
        s = cal.sens.get((f.z, f.family))
        detected = bool(np.isfinite(f.net) and np.isfinite(f.sigma) and f.sigma > 0
                        and f.net >= DETECT_SIGMA * f.sigma)
        if not np.isfinite(f.net):
            note = f"{f.family} lines outside the fitted range"
        elif not (np.isfinite(f.sigma) and f.sigma > 0):
            note = "net counts undetermined (peak fit problem)"
        elif f.z in coat:
            note = "coating: in the peak fit, left out of the composition"  # completed below with every family
        elif s is None and cal.matrix is not None:
            note = f"no standard for {symbol(f.z)} {f.family} at {cal.kv:g} kV in the standards library"
        elif s is None:
            note = (f"no EDAX quantification with {symbol(f.z)} {f.family} at {cal.kv:g} kV in this file to "
                    f"calibrate on")
        elif not detected and (f.z, f.family) in fit.no_peak:
            note = f"not detected: no peak at the line (not fitted; a peak under {f.sigma:.0f} counts would not show)"
        elif not detected:
            note = f"not detected: net {f.net:.0f} ± {f.sigma:.0f} counts (< {DETECT_SIGMA:g} sigma)"
        else:
            note = ""
        results[f.z] = ElementResult(f.z, f.family, f.net, f.sigma, s, None, None, detected, note,
                                     coating=f.z in coat)
    for z, words in coat_fitted.items():  # the row of a coat element says what each of its families holds
        r = results.get(z)
        if r is not None and r.note.startswith("coating:"):
            # the coat is seen when any of its families is: at 25 kV a thin gold coat shows its M lines, not its L
            r.detected = any(np.isfinite(f.net) and np.isfinite(f.sigma) and f.sigma > 0
                             and f.net >= DETECT_SIGMA * f.sigma for f in fit.families if f.z == z)
            r.note = (f"coating: in the peak fit ({'; '.join(words)}), left out of the composition"
                      + ("" if r.detected else " (no peak found)"))
    use = [r for r in results.values() if r.sens is not None and r.detected and not r.coating]
    q = None
    entered: dict[int, float] = {}
    if use:
        raw = np.array([r.net / r.sens.a for r in use])
        wt = raw / raw.sum()
        if cal.matrix is not None:
            wt, entered = _matrix_corrected(use, cal, flags, where, fixed_fractions(not_measured))
        for r, w in zip(use, wt):
            # one calibration analysis: its spread is unknown, so is the uncertainty (nan, shown as unknown)
            r.wt_frac, r.rel_unc = float(w), float(np.hypot(r.sigma / r.net, r.sens.log_sd))
        for r in results.values():
            if r.sens is not None and not r.detected and np.isfinite(r.net) and not r.coating:
                r.wt_frac = 0.0
        live = spec.live_time_s if spec.live_time_s > 0 else float("nan")
        for e in not_measured:  # the entered elements: rows of the tables, no peak, no uncertainty of ours
            results[e.z] = ElementResult(e.z, None, float("nan"), float("nan"), None, float(entered[e.z]), None, True,
                                         f"entered: {e.formula} {e.wt_pct:g} wt % of the sample, not measured",
                                         entered=True)
            own_o = any(z == 8 for z, _ in e.fractions) and any(r.z == 8 for r in use)
            flags.append(Flag("info", where, f"{e.formula} {e.wt_pct:g} wt % entered, not measured: included in "
                                             f"the matrix correction and in the total"
                                             + ("; its oxygen is part of the measured oxygen" if own_o else "")))
        nan = float("nan")
        ent = [results[e.z] for e in not_measured]
        q = QuantResult(z=np.array([r.z for r in use + ent]), shell=[r.family or "" for r in use + ent],
                        net_cps=np.array([r.net / live for r in use] + [nan] * len(ent)),
                        net_rel_err=np.array([r.sigma / r.net for r in use] + [nan] * len(ent)),
                        wt_frac=np.concatenate([wt, [r.wt_frac for r in ent]]),
                        wt_rel_unc=np.array([r.rel_unc for r in use] + [nan] * len(ent)), bg_windows_kev=[], raw={},
                        source=spec.source, processing=[],
                        entered={e.z: (e.formula, e.wt_pct / 100.0) for e in not_measured})
    elif not_measured:
        flags.append(Flag("info", where, "compounds entered as not measured are not listed: no measured element "
                                         "to complete them"))
    if cal.matrix is not None and abs(spec.takeoff_deg - cal.matrix["toa_deg"]) > 1.0:
        flags.append(Flag("warning", where, f"take-off angle {spec.takeoff_deg:g} deg, standards measured at "
                                            f"{cal.matrix['toa_deg']:g} deg: the references may not apply"))
    if cal.matrix is not None and cal.matrix.get("converted_from_kv") is not None:
        weak = [n for n in cal.matrix.get("near_threshold", [])
                if any(r.sens is not None and f"{r.symbol} {r.family}" == n for r in results.values())]
        # the conversion is applied without asking and said as a note (the owner's choice, 2026-12-23: "just
        # signal it, not too heavily"); only a line it makes fragile is a check
        flags.append(Flag("info", where,
                          f"standards measured at {cal.matrix['converted_from_kv']:g} kV, converted to "
                          f"{cal.kv:g} kV by calculation (an estimate, not in ±)"))
        if weak:
            flags.append(Flag("warning", where,
                              f"{', '.join(weak)} close to the excitation threshold at {cal.kv:g} kV: weak, and very "
                              f"sensitive to the exact beam energy (references converted from "
                              f"{cal.matrix['converted_from_kv']:g} kV)"))
    if total < FEW_COUNTS:
        flags.append(Flag("warning", where, f"{int(total):,} counts in this spectrum: the composition is dominated "
                                            f"by counting noise (see ±)"))
    if coat:
        flags.append(Flag("info", where, f"{', '.join(symbol(z) for z in sorted(coat))} left out as coating: in the "
                                         f"peak fit, not in the composition; the absorption of the sample's X-rays "
                                         f"in the coat is not corrected"))
    nq = [r for r in results.values() if r.sens is None and not r.entered and not r.coating]
    for r in nq:
        flags.append(Flag("warning", where, f"{r.symbol} not quantified: {r.note}"))
    nd = [r.symbol for r in results.values() if r.sens is not None and not r.detected and not r.coating]
    if nd:
        flags.append(Flag("info", where, f"not detected (peak below {DETECT_SIGMA:g} sigma): {', '.join(nd)}; "
                                         f"counted as 0"))
    neg = [f for f in fit.families if np.isfinite(f.net) and np.isfinite(f.sigma) and f.sigma > 0
           and f.net < -DETECT_SIGMA * f.sigma]
    for f in neg:
        flags.append(Flag("warning", where, f"{symbol(f.z)} {f.family}: negative net counts ({f.net:.0f} ± "
                                            f"{f.sigma:.0f}): the fit does not describe the spectrum there (an "
                                            f"overlap or an unlisted element?); counted as 0"))
    for p in fit.problems:
        flags.append(Flag("warning", where, f"peak fit: {p}"))
    unc = [r.symbol for r in results.values() if r.wt_frac and r.rel_unc is not None and not np.isfinite(r.rel_unc)]
    if unc:
        why = "one standard only" if cal.matrix is not None else "calibrated on a single EDAX analysis"
        flags.append(Flag("info", where, f"± unknown for {', '.join(unc)}: {why}"))
    up = left_out(spec, zs, {*(not_checked or ()), *coat, *(e.z for e in not_measured)}) if check else []
    for p in up:
        flags.append(Flag("info" if p.covered else "warning", where, f"{p.text()}"))
    rec = {"method": cal.method, "fit": fit.record(), "calibration": cal.record(),
           "elements": [symbol(z) for z in zs], "detection": f"net >= {DETECT_SIGMA:g} sigma"}
    shown = [e for e in not_measured if e.z in results and results[e.z].entered]
    if shown:
        rec["not_measured"] = [{"formula": e.formula, "wt_pct_of_sample": e.wt_pct} for e in shown]
    if coat:
        rec["coating"] = {"elements": [symbol(z) for z in sorted(coat)],
                          "families_in_the_fit": {symbol(z): v for z, v in sorted(coat_fitted.items())},
                          "treatment": "every excited family in the peak fit, left out of the composition; "
                                       "absorption in the coat not corrected"}
    out = Composition(spec.label, spec.source, total,
                      [results[z] for z in zs if z in results] + [results[e.z] for e in shown], q, up, flags, rec,
                      fit=fit)
    # analysed depth, in the matrix just found (measured and entered elements; O by stoichiometry when not measured)
    wt_found = {e.z: e.wt_frac for e in out.elements if e.wt_frac}
    if wt_found:
        from . import depth as _depth
        try:
            # no depth for a line of the coat: it is not made in the sample
            out.depth = _depth.analysed(wt_found, [(e.z, e.family) for e in out.elements if e.family and not e.coating],
                                        float(spec.hv_kv or 0.0), float(spec.takeoff_deg))
            rec["analysed_depth"] = out.depth.record()
        except ValueError as exc:
            rec["analysed_depth"] = {"not_computed": str(exc)}
    return out
