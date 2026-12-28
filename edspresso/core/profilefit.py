"""Numbers from a profile along a line (GUI-independent): the fit of a step (an interface: a corrosion front, a
diffusion profile, a phase boundary) and the statistics of a stretch.

Step model: a level `left` far before x0, a level `right` far after it, joined by a normal cumulative curve of
standard deviation s centred on x0:

    y(x) = left + (right - left) / 2 * erfc(-(x - x0) / (sqrt(2) s))

A falling step has right < left (the mirror of a rising one: the sign comes from the data). The 10-90 % width, the
distance over which the profile goes from 10 % to 90 % of the step, is 2 z s with z the 0.9 quantile of the normal
law (norm.ppf(0.9), computed by `statistics.NormalDist().inv_cdf`, never typed).

scipy is imported inside the functions, as in the other core modules: opening a line scan does not load it.

Fit: weighted least squares with the 1 sigma of every point (`scipy.optimize.curve_fit`, absolute_sigma=True), started
from the best point of a grid over (x0, s) on which the two levels are solved exactly (they enter linearly). The
uncertainties are those of the covariance matrix: counting statistics only. For a profile of counts
(`fit_step_counts`) the weights are those of the fitted model, iterated: the maximum-likelihood fit of Poisson counts
(weights from the measured counts pull each level down by about one count, since a point that fell low weighs more).
A ratio of two profiles (`fit_step_ratio`) is weighted the same way, from the fitted ratio (`ratio_sigma`).

What is reported instead of numbers:
- fewer than `MIN_POINTS` points: "too few points";
- the height of the best step under `step_threshold` of its own sigma: "no step detected". The threshold is
  `STEP_SIGMA` after allowing for the n - 1 places the step could sit at (the best of many tries is larger than one
  try: Bonferroni);
- the fit fails, its covariance is not finite, x0 leaves the fitted range, or a level is held by fewer than
  `MIN_LEVEL_POINTS` points (a step cut by the edge of the range): "not converged", no curve;
- the fitted 10-90 % width is below the point spacing, or a step with no width fits the points nearly as well
  (`_sharp_chi2`: its chi-square is less than `RESOLVED_CHI2` above the fit): "not resolved". One point on the
  transition does not give a width: a sharp step centred near that point passes through it too, so x0 and the
  width cannot both be read (a width was given for 40 % of sharp steps with a point at mid-height, 0.23 to
  0.30 um for a true 0.02 um, before this rule). The rule holds at every width: giving a width from two spacings
  on, whatever the sharp step does, gave one to 10 % of sharp steps at 40 to 120 counts per point (noise makes a
  broad fit, with a sigma far too small). With few counts a broad step is therefore often "not resolved": it is
  not 3 sigma away from a sharp one. The width then gets an upper bound (`BOUND_LEVEL`, profile of chi-square
  over s) and x0 the interval over which chi-square rises by less than 1.

The width is that of the measured profile: the true one widened by the size of the volume the X-rays come from.
"""

from __future__ import annotations

import logging
import warnings
from dataclasses import dataclass, field
from statistics import NormalDist

import numpy as np

log = logging.getLogger("edspresso.core")

MIN_POINTS = 8  # fewest points for four parameters and a residual worth reading (a choice)
MIN_LEVEL_POINTS = 3  # fewest points beyond the 10-90 % stretch on each side: one point is not a level (a choice)
STEP_SIGMA = 3.0  # a step is detected when its height reaches this many sigma, places allowed for (a choice)
RESOLVED_CHI2 = 9.0  # a width is given when the best step with no width is this much worse in chi-square than the
#                      fit: a sharp step excluded at 3 sigma (a choice, as STEP_SIGMA)
BOUND_LEVEL = 0.95  # confidence of the upper bound on a width that is not resolved (a choice)
P_CHECK = 0.01  # chi-square probability under which the model is said not to describe the points (a choice)
RATIO_MIN_DEN = 20.0  # denominator counts under which a point ratio is said to read high: E[N / D] is about
#                       (n / d) (1 + 1 / d) for Poisson D, 5 % at 20 counts (a choice)
WIDTH_PER_S = 2.0 * NormalDist().inv_cdf(0.9)  # 10-90 % width of a normal cumulative curve, in units of s

FITTED, NOT_RESOLVED, NO_STEP, TOO_FEW, NOT_CONVERGED = ("fitted", "not resolved", "no step", "too few points",
                                                         "not converged")
UNRESOLVED_WORDS = "not resolved: a step with no width fits these points as well"
METHOD = ("step y = left + (right - left) / 2 erfc(-(x - x0) / (sqrt(2) s)) fitted by weighted least squares "
          "(scipy.optimize.curve_fit, absolute_sigma=True; 1 sigma of each point = counting statistics); 10-90 % "
          "width = 2 norm.ppf(0.9) s; uncertainties from the covariance matrix (counting statistics only); a width "
          f"is given when the best step with no width has a chi-square {RESOLVED_CHI2:g} above the fit and the width "
          "is not below the point spacing, otherwise its upper bound")


def step_model(x_um, x0_um, s_um, left, right):
    """The step at x (see the module text). s enters as |s|; s = 0 is a sharp step."""
    from scipy.special import erfc
    s = max(abs(float(s_um)), np.finfo(float).tiny)
    return left + (right - left) * 0.5 * erfc(-(np.asarray(x_um, dtype=np.float64) - x0_um) / (np.sqrt(2) * s))


def step_threshold(n_points: int) -> float:
    """Sigmas the height of a step must reach to be called a step among n points: the one-sided tail of
    `STEP_SIGMA` shared between the n - 1 places it could sit at."""
    from scipy import stats
    return float(stats.norm.isf(stats.norm.sf(STEP_SIGMA) / max(1, n_points - 1)))


def with_sigma(value: float, sigma: float) -> tuple[str, str]:
    """A value and its sigma as text, both to the decimal place of the sigma's second significant digit."""
    if not (np.isfinite(value) and np.isfinite(sigma) and sigma > 0):
        return f"{value:.6g}", "?"
    d = max(0, 1 - int(np.floor(np.log10(sigma))))
    return f"{value:.{d}f}", f"{sigma:.{d}f}"


@dataclass
class StepFit:
    """Result of `fit_step`. Numbers that a status does not have stay None."""

    status: str  # FITTED | NOT_RESOLVED | NO_STEP | TOO_FEW | NOT_CONVERGED
    reason: str = ""  # why, for the statuses without a fit
    n_points: int = 0  # points fitted
    n_dropped: int = 0  # points left out (no value, or no sigma)
    x_range_um: tuple[float, float] = (float("nan"), float("nan"))  # first and last fitted point
    spacing_um: float = float("nan")  # median distance between fitted points
    x0_um: float | None = None
    x0_sigma_um: float | None = None
    x0_bounds_um: tuple[float, float] | None = None  # NOT_RESOLVED: 1 sigma interval of x0 (chi-square within 1)
    s_um: float | None = None
    s_sigma_um: float | None = None
    width_um: float | None = None  # 10-90 %
    width_sigma_um: float | None = None
    width_bound_um: float | None = None  # NOT_RESOLVED: upper bound at BOUND_LEVEL
    left: float | None = None  # level before the step
    left_sigma: float | None = None
    right: float | None = None  # level after the step
    right_sigma: float | None = None
    height: float | None = None  # right - left
    height_sigma: float | None = None
    significance: float | None = None  # |height| / its sigma, of the best step
    threshold: float | None = None  # `step_threshold` of the fit
    chi2: float | None = None
    dof: int | None = None
    x_um: np.ndarray = field(default_factory=lambda: np.zeros(0))  # the fitted points
    residual: np.ndarray = field(default_factory=lambda: np.zeros(0))  # y - model at the fitted points
    residual_sigma: np.ndarray = field(default_factory=lambda: np.zeros(0))  # the same over the sigma of each point
    checks: list[str] = field(default_factory=list)  # things to look at (amber), in sentences
    notes: list[str] = field(default_factory=list)  # what was done to the input, in sentences

    @property
    def drawn(self) -> bool:
        """A curve exists and may be drawn."""
        return self.status in (FITTED, NOT_RESOLVED)

    @property
    def lo(self) -> float | None:
        return None if self.left is None else min(self.left, self.right)

    @property
    def hi(self) -> float | None:
        return None if self.left is None else max(self.left, self.right)

    @property
    def chi2_reduced(self) -> float | None:
        return None if self.chi2 is None or not self.dof else self.chi2 / self.dof

    def curve(self, x_um) -> np.ndarray:
        if not self.drawn:
            raise ValueError(f"no curve: {self.words()}")
        return step_model(x_um, self.x0_um, self.s_um, self.left, self.right)

    def words(self, unit: str = "") -> str:
        """The result in one sentence (the levels in `unit`)."""
        u = f" {unit}" if unit else ""
        if self.status == TOO_FEW:
            return f"too few points: {self.n_points} in the range, {MIN_POINTS} needed"
        if self.status == NOT_CONVERGED:
            return f"not converged: {self.reason}"
        if self.status == NO_STEP:
            return (f"no step detected: the best step is {self.significance:.1f} sigma of its height, "
                    f"{self.threshold:.1f} needed ({STEP_SIGMA:g} sigma once the {self.n_points - 1} places it could "
                    f"sit at are allowed for)")
        levels = "from {} ± {} to {} ± {}{}".format(*with_sigma(self.left, self.left_sigma),
                                                      *with_sigma(self.right, self.right_sigma), u)
        fit = f"reduced chi-square {self.chi2_reduced:.2f} ({self.dof} degrees of freedom)"
        if self.status == NOT_RESOLVED:
            return (f"step between {self.x0_bounds_um[0]:.4g} and {self.x0_bounds_um[1]:.4g} µm (1 sigma interval), "
                    f"{UNRESOLVED_WORDS} (point spacing {self.spacing_um:.3g} µm); 10–90 % width below "
                    f"{self.width_bound_um:.2g} µm ({100 * BOUND_LEVEL:.0f} % bound); {levels}; {fit}")
        return ("step at x0 = {} ± {} µm, 10–90 % width {} ± {} µm, {}; {}".format(
            *with_sigma(self.x0_um, self.x0_sigma_um), *with_sigma(self.width_um, self.width_sigma_um), levels, fit))

    def record(self) -> dict:
        out = {"method": METHOD, "status": self.status, "result": self.words(), "n_points": self.n_points,
               "n_points_left_out": self.n_dropped, "x_range_um": list(self.x_range_um),
               "point_spacing_um": self.spacing_um, "notes": list(self.notes), "checks": list(self.checks)}
        if self.significance is not None:
            out.update({"step_significance_sigma": self.significance, "step_threshold_sigma": self.threshold})
        if self.drawn:
            out.update({"left": self.left, "left_sigma": self.left_sigma, "right": self.right,
                        "right_sigma": self.right_sigma, "height": self.height, "height_sigma": self.height_sigma,
                        "chi2": self.chi2, "dof": self.dof, "chi2_reduced": self.chi2_reduced,
                        "x_um": [float(v) for v in self.x_um], "residual": [float(v) for v in self.residual]})
        if self.status == FITTED:
            out.update({"x0_um": self.x0_um, "x0_sigma_um": self.x0_sigma_um, "s_um": self.s_um,
                        "s_sigma_um": self.s_sigma_um, "width_10_90_um": self.width_um,
                        "width_10_90_sigma_um": self.width_sigma_um})
        if self.status == NOT_RESOLVED:
            out.update({"x0_bounds_um": list(self.x0_bounds_um), "width_10_90_upper_bound_um": self.width_bound_um,
                        "upper_bound_confidence": BOUND_LEVEL})
        return out


# ------------------------------------------------------------------------------------------------ the two levels
def _levels(x, y, w, x0s, s: float):
    """For every x0 of `x0s` at one s: the two levels that fit best (weighted linear least squares on the basis
    1 - b, b with b the normal cumulative curve), their 2 x 2 covariance terms and chi-square.
    Returns (left, right, var_left, var_right, cov, chi2); chi2 = inf where the points lie on one level only."""
    from scipy.special import erfc
    b = 0.5 * erfc(-(x[None, :] - x0s[:, None]) / (np.sqrt(2) * max(s, np.finfo(float).tiny)))
    a = 1.0 - b
    saa, sab, sbb = (w * a * a).sum(1), (w * a * b).sum(1), (w * b * b).sum(1)
    say, sby = (w * a * y).sum(1), (w * b * y).sum(1)
    det = saa * sbb - sab * sab
    ok = det > 1e-12 * saa * sbb
    det = np.where(ok, det, 1.0)
    left, right = (say * sbb - sby * sab) / det, (sby * saa - say * sab) / det
    chi2 = (w * (y[None, :] - left[:, None] * a - right[:, None] * b) ** 2).sum(1)
    return left, right, sbb / det, saa / det, -sab / det, np.where(ok, chi2, np.inf)


def _grid(x, y, w, x0s, ss):
    """chi-square of the best levels on a grid, shape (x0, s)."""
    return np.column_stack([_levels(x, y, w, x0s, float(s))[5] for s in ss])


def _sharp_chi2(x, y, w) -> float:
    """Smallest chi-square of a step with no width: two levels (weighted means), the step between two points, or on
    one point. A point the step sits on can take any value between the two levels (a sharp step centred a fraction
    of its width away passes through it): it costs nothing unless it lies outside them."""
    n = int(x.size)
    cw, cwy, cwyy = (np.concatenate([[0.0], np.cumsum(v)]) for v in (w, w * y, w * y * y))

    def side(a, b):  # (weighted mean, weighted squared deviation from it) of the points a .. b - 1
        sw, swy = cw[b] - cw[a], cwy[b] - cwy[a]
        mean = swy / sw
        return mean, np.maximum((cwyy[b] - cwyy[a]) - swy * mean, 0.0)

    j = np.arange(1, n)  # the step between points j - 1 and j
    best = float(np.min(side(0, j)[1] + side(j, n)[1]))
    if n > 2:
        k = np.arange(1, n - 1)  # the step on point k
        (lo, dev_lo), (hi, dev_hi) = side(0, k), side(k + 1, n)
        outside = np.maximum(np.minimum(lo, hi) - y[k], 0.0) + np.maximum(y[k] - np.maximum(lo, hi), 0.0)
        best = min(best, float(np.min(dev_lo + dev_hi + w[k] * outside * outside)))
    return best


def _start(x, y, w, spacing: float, length: float) -> tuple[float, float]:
    """(x0, s) of the smallest chi-square on a grid: x0 at every point and between every two points, s from an
    eighth of the spacing to the length of the range. On a long profile the places are first tried one in several
    (chi-square falls steadily towards the step, whatever its width), then all of them around the best."""
    x0s = np.sort(np.concatenate([x, 0.5 * (x[:-1] + x[1:])]))
    ss = np.geomspace(spacing / 8.0, length, 24)
    thin = max(1, int(np.ceil(x0s.size / 240)))
    chi2 = _grid(x, y, w, x0s[::thin], ss)
    j, k = np.unravel_index(int(np.argmin(chi2)), chi2.shape)
    if thin > 1:
        near = x0s[max(0, (j - 1) * thin):(j + 1) * thin + 1]
        chi2 = _grid(x, y, w, near, ss)
        j, k = np.unravel_index(int(np.argmin(chi2)), chi2.shape)
        return float(near[j]), float(ss[k])
    return float(x0s[j]), float(ss[k])


def fit_step(x_um, y, sigma, start: tuple[float, float] | None = None, fast: bool = False) -> StepFit:
    """Fit a step to a profile (see the module text). x_um increasing, sigma the 1 sigma of each y.
    Points whose x, y or sigma is not finite, or whose sigma is not above 0, are left out and counted.
    start: (x0, s) to start from in place of the grid search.
    fast: leave out the bound and the interval of a step that is not resolved (between the rounds of
    `fit_step_counts`, which end with a full fit)."""
    from scipy import optimize, stats
    x_all, y_all, sg_all = (np.asarray(v, dtype=np.float64) for v in (x_um, y, sigma))
    if not (x_all.shape == y_all.shape == sg_all.shape and x_all.ndim == 1):
        raise ValueError("x, y and sigma must be one-dimensional and of the same length")
    ok = np.isfinite(x_all) & np.isfinite(y_all) & np.isfinite(sg_all) & (sg_all > 0)
    x, yv, sg = x_all[ok], y_all[ok], sg_all[ok]
    n = int(x.size)
    out = StepFit(TOO_FEW, n_points=n, n_dropped=int((~ok).sum()))
    if out.n_dropped:
        out.notes.append(f"{out.n_dropped} point(s) without a value or without a sigma left out")
    if n:
        out.x_range_um = (float(x[0]), float(x[-1]))
    if n < MIN_POINTS:
        return out
    if np.any(np.diff(x) <= 0):
        raise ValueError("x must increase along the profile")
    out.spacing_um = spacing = float(np.median(np.diff(x)))
    out.threshold = step_threshold(n)
    w = 1.0 / (sg * sg)
    length = float(x[-1] - x[0])

    # ---- where to start: the best point of a grid over (x0, s), the levels solved exactly at each
    x0, s = _start(x, yv, w, spacing, length) if start is None else (float(start[0]), abs(float(start[1])))
    left, right, var_l, var_r, cov, chi2_start = (float(v[0]) for v in _levels(x, yv, w, np.array([x0]), s))
    if not np.isfinite(chi2_start):
        out.status, out.reason = NOT_CONVERGED, "the points lie on one level only"
        return out
    # the sigma of the height with x0 and s held is the smallest it can be: under the threshold here, under it after
    out.significance = abs(right - left) / np.sqrt(var_l + var_r - 2 * cov)
    if out.significance < out.threshold:
        out.status = NO_STEP
        return out

    # ---- the fit
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", optimize.OptimizeWarning)  # a covariance that is not finite is read below
            popt, pcov = optimize.curve_fit(step_model, x, yv, p0=[x0, s, left, right], sigma=sg, absolute_sigma=True,
                                            maxfev=4000)
    except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
        out.status, out.reason = NOT_CONVERGED, f"the least-squares fit stopped ({exc})"
        return out
    x0, s, left, right = float(popt[0]), abs(float(popt[1])), float(popt[2]), float(popt[3])
    if not np.all(np.isfinite(popt)):
        out.status, out.reason = NOT_CONVERGED, "the fit gave a value that is not a number"
        return out
    if not x[0] <= x0 <= x[-1]:
        out.status, out.reason = NOT_CONVERGED, (f"the step would lie at {x0:.4g} µm, outside the fitted range "
                                                 f"({x[0]:.4g}–{x[-1]:.4g} µm)")
        return out
    half = 0.5 * WIDTH_PER_S * s
    fewest = int(min(np.sum(x < x0 - half), np.sum(x > x0 + half)))
    if fewest < MIN_LEVEL_POINTS:
        out.status, out.reason = NOT_CONVERGED, (f"the fitted range does not hold both levels of the step ({fewest} "
                                                 f"point(s) beyond its 10–90 % stretch on one side, "
                                                 f"{MIN_LEVEL_POINTS} needed)")
        return out
    model = step_model(x, x0, s, left, right)
    resid = yv - model
    chi2 = float(np.sum(w * resid * resid))

    chi2_sharp = _sharp_chi2(x, yv, w)
    if WIDTH_PER_S * s < spacing or chi2_sharp - chi2 < RESOLVED_CHI2:
        # ---- not resolved: a step with no width fits nearly as well (at most one point on the transition, or too
        # few counts to tell): the covariance of x0 and s is not a measure of the width
        if not fast:
            bound = _unresolved(x, yv, w, x0, s, min(chi2, chi2_sharp), spacing, length)
            if bound is None:
                out.status, out.reason = NOT_CONVERGED, "the width of the step is not determined by these points"
                return out
            out.width_bound_um, out.x0_bounds_um = bound
        # the levels do not depend on where between two points the step sits: their sigma with x0 and s held
        _, _, var_l, var_r, cov, _ = (float(v[0]) for v in _levels(x, yv, w, np.array([x0]), s))
        out.significance = float(abs(right - left) / np.sqrt(var_l + var_r - 2 * cov))
        out.status = NOT_RESOLVED
        out.checks.append(f"{UNRESOLVED_WORDS} (point spacing {spacing:.3g} µm)")
    else:
        if not np.all(np.isfinite(pcov)) or np.any(np.diag(pcov) <= 0):
            out.status, out.reason = NOT_CONVERGED, "the covariance of the parameters is not defined"
            return out
        var_l, var_r, cov = float(pcov[2, 2]), float(pcov[3, 3]), float(pcov[2, 3])
        out.significance = float(abs(right - left) / np.sqrt(var_l + var_r - 2 * cov))
        if out.significance < out.threshold:
            out.status = NO_STEP
            return out
        out.status = FITTED
        out.x0_sigma_um, out.s_sigma_um = float(np.sqrt(pcov[0, 0])), float(np.sqrt(pcov[1, 1]))
        out.width_um, out.width_sigma_um = WIDTH_PER_S * s, WIDTH_PER_S * out.s_sigma_um
    out.x0_um, out.s_um = x0, s
    out.left, out.left_sigma, out.right, out.right_sigma = left, float(np.sqrt(var_l)), right, float(np.sqrt(var_r))
    out.height, out.height_sigma = right - left, float(np.sqrt(var_l + var_r - 2 * cov))
    out.x_um = x
    out.residual = resid
    out.residual_sigma = resid / sg
    out.chi2, out.dof = chi2, n - 4
    if stats.chi2.sf(out.chi2, out.dof) < P_CHECK:
        # a bound from a chi-square that rises by a few units means little when chi-square itself is far off: two
        # interfaces in view read "not resolved" with a bound far under a transition plain to see (real line scan)
        out.checks.append(f"the step shape does not describe these points within their sigma (reduced chi-square "
                          f"{out.chi2_reduced:.2f}): the ± hold counting statistics only"
                          + ("; the bound on the width and the interval of x0 too, and are not to be relied on"
                             if out.status == NOT_RESOLVED else ""))
    if not fast:
        log.info("step fit: %d point(s) over %.4g-%.4g um, %s", n, x[0], x[-1], out.words())
    return out


def _unresolved(x, y, w, x0: float, s: float, chi2_fit: float, spacing: float, length: float):
    """For a step that is not resolved: (upper bound of the 10-90 % width at BOUND_LEVEL, (lowest,
    highest x0 within 1 of the smallest chi-square)). Chi-square is followed as s grows from the fitted step, the
    levels solved exactly and x0 free within three spacings of the fit (one place every spacing / 25, the points
    themselves and the fitted x0), until it has risen by the quantile of the bound; the s where it crosses is then
    closed in on. The interval of x0 is widened by one place of the grid on each side, which is what a grid can say:
    for a sharp step centred on a point the dip of chi-square is narrower than the grid, and the interval read
    from the grid alone had no width and missed the point (found by simulation).
    None when chi-square never rises that much: the width is not determined."""
    from scipy import stats
    step = spacing / 25
    x0s = np.arange(max(x[0], x0 - 3 * spacing), min(x[-1], x0 + 3 * spacing) + spacing / 50, step)
    x0s = np.unique(np.concatenate([x0s, x[(x >= x0s[0]) & (x <= x0s[-1])], [x0]]))
    rows = []  # chi-square along x0 at every s tried

    def lowest(s_try: float) -> float:
        rows.append(_levels(x, y, w, x0s, s_try)[5])
        return float(rows[-1].min())

    sharp = spacing / 200  # under this every step is the same sharp step
    s_in = max(s, sharp)
    best = min(chi2_fit, lowest(sharp), lowest(s_in))
    # one-sided bound: chi-square rises by the two-sided quantile of the same tail
    limit = best + float(stats.chi2.ppf(2 * BOUND_LEVEL - 1, 1))
    s_out = s_in
    while True:
        s_out *= 1.5
        if s_out > length / 2:
            return None
        if lowest(s_out) > limit:
            break
        s_in = s_out
    for _ in range(12):  # s_in stays inside the limit, s_out outside: 1.5^(1/4096) apart at the end
        mid = float(np.sqrt(s_in * s_out))
        if lowest(mid) > limit:
            s_out = mid
        else:
            s_in = mid
    for s_try in np.geomspace(sharp, s_out, 16):  # x0 is asked at every width up to the bound, not only those tried
        lowest(float(s_try))
    inside = np.flatnonzero(np.min(rows, axis=0) <= best + 1.0)  # 1: the rise at 1 sigma for one parameter
    lo, hi = (float(x0s[inside[0]]), float(x0s[inside[-1]])) if inside.size else (x0, x0)
    return WIDTH_PER_S * s_out, (max(float(x[0]), lo - step), min(float(x[-1]), hi + step))


def fit_step_counts(x_um, counts, unit_per_count: float = 1.0, max_rounds: int = 12) -> StepFit:
    """Step fit of a profile of Poisson counts, in the unit shown (y = counts x unit_per_count, e.g. 1 / dwell for
    counts per second): the sigma of each point is the square root of the fitted model's counts, the fit repeated
    until the levels stop moving (the maximum-likelihood fit). The first round takes the measured counts; a point
    holding less than one count is given the sigma of one count, and that is noted."""
    x = np.asarray(x_um, dtype=np.float64)
    c = np.asarray(counts, dtype=np.float64)
    u = float(unit_per_count)
    sigma = np.sqrt(np.maximum(c, 1.0)) * u
    fit = fit_step(x, c * u, sigma, fast=True)
    if not fit.drawn:
        return fit_step(x, c * u, sigma) if fit.status == NOT_CONVERGED else fit  # said once, in the log
    rounds, settled, floored = 1, False, 0
    while fit.drawn and rounds < max_rounds and not settled:
        model = fit.curve(x) / u
        floored = int(np.sum(model < 1.0))
        sigma = np.sqrt(np.maximum(model, 1.0)) * u
        new = fit_step(x, c * u, sigma, start=(fit.x0_um, fit.s_um), fast=True)
        rounds += 1
        settled = (new.drawn and abs(new.left - fit.left) < 1e-3 * new.left_sigma
                   and abs(new.right - fit.right) < 1e-3 * new.right_sigma
                   and (new.status != FITTED or fit.status != FITTED
                        or (abs(new.x0_um - fit.x0_um) < 1e-3 * new.x0_sigma_um
                            and abs(new.s_um - fit.s_um) < 1e-3 * new.s_sigma_um)))
        fit = new
    if fit.drawn:  # the same weights once more, with the bounds of a step that is not resolved
        fit = fit_step(x, c * u, sigma, start=(fit.x0_um, fit.s_um))
    if fit.drawn:
        fit.notes.append(f"sigma of each point = square root of the fitted counts ({rounds} rounds)"
                         + ("" if u == 1.0 else f"; counts = value × {1.0 / u:g}"))
        if floored:
            fit.notes.append(f"sigma of one count taken at {floored} point(s) where the model holds less than one "
                             f"count")
        if not settled:
            fit.checks.append(f"the weights were still moving after {rounds} rounds")
    return fit


def ratio_sigma(den_counts, ratio, floor: float = 0.0) -> np.ndarray:
    """1 sigma of a point of a ratio N / D of two independent Poisson counts whose expected ratio is `ratio` (r):

        sigma^2 = (r / D) [(1 + 3 / D) + r (1 + 6 / D)]

    From var(N / D) = E[N^2] E[1 / D^2] - E[N]^2 E[1 / D]^2 with the moments of a Poisson count of mean d,
    E[1 / D] = 1/d + 1/d^2 + 2/d^3 and E[1 / D^2] = 1/d^2 + 3/d^3 + 11/d^4 (series in 1 / d), the measured D taken
    for d; the first order alone, (r / D)(1 + r), is 5 to 10 % too small in variance at 50 counts (checked against
    simulated ratios in the tests). The expected numerator, r x D, stands in place of the measured one: with the
    measured numerator a point that fell low gets a sigma that is too small (levels of a step 12 % low at 10 to 30
    counts per point, in simulation) and a numerator of 0 a sigma of 0.
    `floor`: smallest ratio taken (a level of 0 would give a sigma of 0). NaN where D is not above 0: the ratio
    has no value there."""
    d = np.asarray(den_counts, dtype=np.float64)
    r = np.maximum(np.broadcast_to(np.asarray(ratio, dtype=np.float64), d.shape), floor)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(d > 0, np.sqrt(r / d * ((1.0 + 3.0 / d) + r * (1.0 + 6.0 / d))), np.nan)


def point_ratio(num_counts, den_counts) -> np.ndarray:
    """N / D point by point; NaN where D is not above 0 (0 where N is 0: a value, not a gap)."""
    n, d = np.asarray(num_counts, dtype=np.float64), np.asarray(den_counts, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(d > 0, n / d, np.nan)


def fit_step_ratio(x_um, num_counts, den_counts, max_rounds: int = 12) -> StepFit:
    """Step fit of the ratio of two profiles of Poisson counts, N / D point by point. The sigma of each point is
    `ratio_sigma` of the fitted ratio (first round: the ratio of the summed counts, the same for every point, which
    is the right sigma if there is no step), the fit repeated until the levels stop moving. With these weights a
    level is close to the ratio of the summed counts of its points. Points where D is 0 have no value and are left
    out; a numerator of 0 is a value."""
    x = np.asarray(x_um, dtype=np.float64)
    n, d = np.asarray(num_counts, dtype=np.float64), np.asarray(den_counts, dtype=np.float64)
    y = point_ratio(n, d)
    has = d > 0
    total_d = float(d[has].sum())
    if not total_d > 0:
        return StepFit(TOO_FEW, n_points=0, n_dropped=int(x.size),
                       notes=["the denominator holds no counts in this range"])
    floor = 1.0 / total_d  # one count of the numerator over the whole range
    sigma = ratio_sigma(d, float(n[has].sum()) / total_d, floor)
    fit = fit_step(x, y, sigma, fast=True)
    if not fit.drawn:
        return fit_step(x, y, sigma) if fit.status == NOT_CONVERGED else fit
    rounds, settled = 1, False
    while fit.drawn and rounds < max_rounds and not settled:
        sigma = ratio_sigma(d, fit.curve(x), floor)
        new = fit_step(x, y, sigma, start=(fit.x0_um, fit.s_um), fast=True)
        rounds += 1
        settled = (new.drawn and abs(new.left - fit.left) < 1e-3 * new.left_sigma
                   and abs(new.right - fit.right) < 1e-3 * new.right_sigma
                   and (new.status != FITTED or fit.status != FITTED
                        or (abs(new.x0_um - fit.x0_um) < 1e-3 * new.x0_sigma_um
                            and abs(new.s_um - fit.s_um) < 1e-3 * new.s_sigma_um)))
        fit = new
    if fit.drawn:  # the same weights once more, with the bounds of a step that is not resolved
        fit = fit_step(x, y, sigma, start=(fit.x0_um, fit.s_um))
    if fit.drawn:
        fit.notes.append(f"sigma of each point from the fitted ratio r and the denominator counts D, sigma² = (r / D)(1 + r) to first order "
                         f"({rounds} rounds)")
        low = int(np.sum(d[has] < RATIO_MIN_DEN))
        if low:
            fit.checks.append(f"{low} point(s) with fewer than {RATIO_MIN_DEN:g} counts in the denominator: a ratio "
                              f"of few counts reads high (by about 1 / counts)")
        if not settled:
            fit.checks.append(f"the weights were still moving after {rounds} rounds")
    return fit


# ------------------------------------------------------------------------------------------------ statistics
@dataclass
class StretchStats:
    """Statistics of the points of a profile over a stretch."""

    n: int
    n_dropped: int  # points without a value, left out
    mean: float
    sem: float  # standard error of the mean: sd / sqrt(n)
    sd: float  # sample standard deviation (n - 1)
    counting_sigma: float | None = None  # root mean square of the points' counting sigma
    ratio: float | None = None  # sd / counting_sigma: 1 = flat within counting statistics
    p_flat: float | None = None  # chance of an sd this large from counting statistics alone

    def words(self) -> str:
        if self.n < 2:
            return "too few points"
        if self.ratio is None:
            return ""
        if self.p_flat >= P_CHECK:
            return "flat within counting statistics"
        return f"varies: {self.ratio:.2f} × the counting scatter" if self.ratio < 2 else \
            f"varies: {self.ratio:.1f} × the counting scatter"

    def record(self) -> dict:
        return {"n_points": self.n, "n_points_left_out": self.n_dropped, "mean": self.mean,
                "standard_error": self.sem, "sd": self.sd, "counting_sigma_rms": self.counting_sigma,
                "sd_over_counting_sigma": self.ratio, "p_flat": self.p_flat, "result": self.words()}


def stretch_stats(y, sigma=None) -> StretchStats:
    """n, mean, standard error (sd / sqrt(n)), sample standard deviation, and that deviation over the counting sigma
    of the points (root mean square of `sigma`): 1 when the stretch is flat within counting statistics.
    p_flat: for a flat stretch (n - 1) sd^2 / sigma^2 follows the chi-square law with n - 1 degrees of freedom (the
    index of dispersion of Poisson counts when sigma^2 = counts).
    Points whose y (or sigma, when given) is not finite are left out and counted."""
    yv = np.asarray(y, dtype=np.float64)
    ok = np.isfinite(yv)
    sg = None
    if sigma is not None:
        sg = np.asarray(sigma, dtype=np.float64)
        if sg.shape != yv.shape:
            raise ValueError("y and sigma must have the same length")
        ok &= np.isfinite(sg)
        sg = sg[ok]
    yv = yv[ok]
    n = int(yv.size)
    nan = float("nan")
    if n == 0:
        return StretchStats(0, int((~ok).sum()), nan, nan, nan)
    mean = float(yv.mean())
    if n < 2:
        return StretchStats(n, int((~ok).sum()), mean, nan, nan)
    sd = float(yv.std(ddof=1))
    out = StretchStats(n, int((~ok).sum()), mean, sd / np.sqrt(n), sd)
    if sg is not None:
        counting = float(np.sqrt(np.mean(sg * sg)))
        if counting > 0:
            from scipy import stats
            out.counting_sigma, out.ratio = counting, sd / counting
            out.p_flat = float(stats.chi2.sf((n - 1) * out.ratio ** 2, n - 1))
    return out
